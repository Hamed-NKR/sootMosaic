function report = TEST_INV_GRID_COORDINATES()
% "TEST_INV_GRID_COORDINATES" checks multi-scan grids and coordinate masks.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     report: Named cases and pass flags. Any failure raises...
%         ...sootMosaic:QA:InvGridCoordinatesFailed. Fixtures are synthetic...
%         ...and no measured instrument files are read
% ----------------------------------------------------------------------- %
% Method: Sipkens et al. (2020, part I, Sec. 2.2, Eqs. 23 and 28);...
%     ...Johnson et al. (2018, Eqs. 1 and 7); Tavakoli and Olfert (2014,...
%     ...Eqs. 3-5 and 7); Sipkens and Corbin (2025, Eqs. 10, 27 and 28);...
%     ...grid and convergence rules of config/main_inv/DEFAULTS.md, section 7.

try
    cfg = configuration();
    old_warning = warning('off', 'sootMosaic:CHARGE_FRAC:OutsideRange');
    restore_warning = onCleanup(@() warning(old_warning));
    rho = @(dm) 510*(dm/100e-9).^(-0.65);
    tests = {@union_support, @identical_scans, @aerodynamic_grid, ...
        @density_grid, @separated_extents, @differing_states, @grid_refusals, @convergence_masks, ...
        @fixed_comparison, @convergence_refusals, @limited_trajectory_span};
    names = {'Union of the supports of two scans', ...
        'Identical scans give the single-scan grid', ...
        'Aerodynamic grid mask follows the density bounds', ...
        'Density grid mask follows the bounds and the AAC span', ...
        'Separated AAC extents leave the gap between them empty', ...
        'Scans with different AAC states combine their masks', ...
        'Multi-scan refusals', ...
        'Caller and coordinate masks on refined and extended grids', ...
        'Fixed comparison coordinates reach every evaluation', ...
        'Convergence option refusals', ...
        'Limited-trajectory AAC span follows its own support'};
    pass = false(size(tests));
    for k = 1:numel(tests)
        tests{k}();
        pass(k) = true;
    end
    report = struct('name', names(:), 'pass', num2cell(pass(:)));
catch err
    error('sootMosaic:QA:InvGridCoordinatesFailed', '%s (%s)', ...
        err.message, err.identifier);
end

    function union_support()
        ppd = cfg.grid.points_per_decade;
        oa = scan(20, 700);
        ob = scan(40, 300);
        cb = cfg;
        cb.si.scan.window_min_nm = 40e-9;
        cb.si.scan.window_max_nm = 300e-9;
        ga = INV.GRID_RULE(oa, cfg, rho);
        gb = INV.GRID_RULE(ob, cb, rho);
        [gm, info] = INV.GRID_RULE({oa, ob}, {cfg, cb}, rho);
        edges = gm.edges{1};
        check(edges(1) <= min(ga.edges{1}(1), gb.edges{1}(1))*(1+1e-9), ...
            'Lower end covers both scans.');
        check(edges(end) >= max(ga.edges{1}(end), gb.edges{1}(end))*(1-1e-9), ...
            'Upper end covers both scans.');
        near(diff(log10(edges)), repmat(1/ppd, 1, numel(edges)-1), 1e-10);
        check(numel(info.scans) == 2, 'Every scan result is kept.');
        near(info.window_band_m, [20e-9, 700e-9], 1e-20);
        near(info.support_centers_nm, ...
            [min(cellfun(@(s) s.support_centers_nm(1), info.scans)), ...
            max(cellfun(@(s) s.support_centers_nm(2), info.scans))], 0);
        check(isempty(info.mask) && strcmp(info.coordinates, 'da_dm'), ...
            'A 1D grid carries no 2D mask.');
        check(numel(info.d50_relative_difference_1) == 2, 'One D50 check per scan.');
    end

    function identical_scans()
        oa = scan(20, 700);
        single = INV.GRID_RULE(oa, cfg, rho);
        [multi, info] = INV.GRID_RULE({oa, oa}, {cfg, cfg}, rho);
        check(multi.Ne == single.Ne, 'Same cell count.');
        near(log10(multi.edges{1}), log10(single.edges{1}), 1e-10);
        check(numel(info.sensitivity_cases) == 4, 'The impactor cases stay.');
        [~, one] = INV.GRID_RULE(oa, cfg, rho);
        near(info.window_band_m, one.window_band_m, 0);
        near(info.above_window_band_m, one.above_window_band_m, 0);
        near(info.tail_band_m, one.tail_band_m, 1e-20);
    end

    function aerodynamic_grid()
        oa = scan(20, 700);
        sp = [60, 100, 160]*1e-9;
        [p, info] = INV.GRID_RULE(oa, cfg, rho, struct(), sp);
        check(isa(p, 'INV.PartialGrid') && p.dim == 2, 'A partial 2D grid.');
        s = cfg.si.scan;
        d = INV.RHO_EFF(p.elements(:, 1)*1e-9, p.elements(:, 2)*1e-9, ...
            s.aac_temperature_deg_c, s.aac_pressure_kpa, cfg);
        check(all(d >= 20 & d <= 3000), 'Retained cells lie inside the bounds.');
        full = INV.Grid(p.edges);
        keep = info.mask(full);
        near(find(keep), p.retained, 0);
        check(~all(keep), 'Some cells fall outside the density bounds.');
        check(strcmp(info.coordinates, 'da_dm') && numel(info.da_span_m) == 2, ...
            'Coordinates and AAC span are reported.');
        check(info.da_span_m(1) < 60e-9 && info.da_span_m(2) > 160e-9, ...
            'The AAC span exceeds the setpoints.');
        % The default coordinates equal the explicit choice
        q = INV.GRID_RULE(oa, cfg, rho, struct(), sp, ...
            struct('coordinates', 'da_dm'));
        near(q.elements, p.elements, 0);
        % Two identical scans with setpoint cells give the same partial grid
        r = INV.GRID_RULE({oa, oa}, {cfg, cfg}, rho, struct(), {sp, sp});
        check(r.Ne == p.Ne, 'Identical scans keep the same cells.');
    end

    function density_grid()
        oa = scan(20, 700);
        sp = [60, 100, 160]*1e-9;
        opts = struct('coordinates', 'rho_dm');
        [p, info] = INV.GRID_RULE(oa, cfg, rho, struct(), sp, opts);
        check(strcmp(info.coordinates, 'rho_dm'), 'Coordinates are reported.');
        near(p.edges{1}([1, end]), [20, 3000], 1e-9);
        check(all(p.elements(:, 1) >= 20*(1-1e-9) & ...
            p.elements(:, 1) <= 3000*(1+1e-9)), 'Densities inside the bounds.');
        check(p.Ne < prod(p.ne), 'The AAC span removes cells without response.');
        full = INV.Grid(p.edges);
        near(find(info.mask(full)), p.retained, 0);
        % Independent aerodynamic diameter of the retained and removed cells
        s = cfg.si.scan;
        span = info.da_span_m;
        keep = info.mask(full);
        for j = [p.retained(1), p.retained(end), find(~keep, 1), ...
                find(~keep, 1, 'last')]
            r = full.elements(j, 1);
            m = full.elements(j, 2)*1e-9;
            f = @(u) INV.RHO_EFF(10^u, m, s.aac_temperature_deg_c, ...
                s.aac_pressure_kpa, cfg) - r;
            u0 = log10(m*sqrt(r/1000));
            da = 10^fzero(f, [u0-1, u0+1], optimset('TolX', 1e-14));
            inside = da >= span(1) && da <= span(2);
            check(inside == keep(j), 'The mask follows the aerodynamic diameter.');
        end
        % The same mobility lattice as the aerodynamic grid
        q = INV.GRID_RULE(oa, cfg, rho, struct(), sp);
        near(log10(p.edges{2}), log10(q.edges{2}), 1e-12);
    end

    function separated_extents()
        oa = scan(20, 700);
        opts = struct('coordinates', 'rho_dm');
        [p, info] = INV.GRID_RULE({oa, oa}, {cfg, cfg}, rho, struct(), ...
            {40e-9, 400e-9}, opts);
        spans = info.da_spans_m;
        check(isequal(size(spans), [2, 2]) && spans(1, 2) < spans(2, 1), ...
            'The two extents are separated.');
        check(info.da_span_m(1) == spans(1, 1) && info.da_span_m(2) == spans(2, 2), ...
            'The envelope bounds the rectangle.');
        full = INV.Grid(p.edges);
        keep = info.mask(full);
        near(find(keep), p.retained, 0);
        s = cfg.si.scan;
        % Bisection of the density relation for all cells at once
        r = full.elements(:, 1);
        m = full.elements(:, 2)*1e-9;
        lo = m.*sqrt(r/1000)/10;
        hi = m.*sqrt(r/1000)*10;
        for iteration = 1:70
            mid = sqrt(lo.*hi);
            below = INV.RHO_EFF(mid, m, s.aac_temperature_deg_c, ...
                s.aac_pressure_kpa, cfg) < r;
            lo(below) = mid(below);
            hi(~below) = mid(~below);
        end
        da = sqrt(lo.*hi);
        in_one = (da >= spans(1, 1) & da <= spans(1, 2)) | ...
            (da >= spans(2, 1) & da <= spans(2, 2));
        in_gap = da > spans(1, 2) & da < spans(2, 1);
        check(any(in_gap), 'The rectangle holds cells between the extents.');
        check(~any(keep(in_gap)), 'No retained cell lies between the extents.');
        check(isequal(keep, in_one), ...
            'Retained cells are those inside the extent of at least one scan.');
    end

    function differing_states()
        oa = scan(20, 700);
        cb = cfg;
        cb.si.scan.aac_temperature_deg_c = cfg.si.scan.aac_temperature_deg_c+30;
        cb.si.scan.aac_pressure_kpa = cfg.si.scan.aac_pressure_kpa*0.9;
        opts = struct('coordinates', 'rho_dm');
        [~, ia] = INV.GRID_RULE(oa, cfg, rho, struct(), 100e-9, opts);
        [~, ib] = INV.GRID_RULE(oa, cb, rho, struct(), 250e-9, opts);
        [p, im] = INV.GRID_RULE({oa, oa}, {cfg, cb}, rho, struct(), ...
            {100e-9, 250e-9}, opts);
        full = INV.Grid(p.edges);
        ma = ia.mask(full);
        mb = ib.mask(full);
        mu = im.mask(full);
        check(isequal(mu, ma | mb), 'The combined mask is the union of the scan masks.');
        check(any(ma & ~mb) && any(mb & ~ma), 'Each scan contributes cells.');
        check(~isequal(ma, mb), 'The states and setpoints give different masks.');
        near(find(mu), p.retained, 0);
    end

    function grid_refusals()
        oa = scan(20, 700);
        expect(@() INV.GRID_RULE({oa, oa}, {cfg}, rho), ...
            'sootMosaic:GRID_RULE:Scans');
        expect(@() INV.GRID_RULE({oa, oa}, {cfg, cfg}, rho, ...
            repmat(struct(), 3, 1)), 'sootMosaic:GRID_RULE:Draw');
        expect(@() INV.GRID_RULE({oa, oa}, {cfg, cfg}, rho, struct(), ...
            {100e-9, []}), 'sootMosaic:GRID_RULE:AACRange');
        expect(@() INV.GRID_RULE({oa, oa}, {cfg, cfg}, rho, struct(), ...
            {100e-9}), 'sootMosaic:GRID_RULE:AACRange');
        expect(@() INV.GRID_RULE(oa, cfg, rho, struct(), [], ...
            struct('coordinates', 'rho')), 'sootMosaic:GRID_RULE:Options');
        [~, info] = INV.GRID_RULE(oa, cfg, rho, struct(), 100e-9);
        partial = INV.GRID_RULE(oa, cfg, rho, struct(), 100e-9);
        expect(@() info.mask(partial), 'sootMosaic:GRID_RULE:Mask');
        cb = cfg;
        cb.grid.points_per_decade = 16;
        expect(@() INV.GRID_RULE({oa, oa}, {cfg, cb}, rho), ...
            'sootMosaic:GRID_RULE:Scans');
    end

    function convergence_masks()
        g = density_base();
        evaluate = @(gg, source) struct('value', [1; 2], 'sd', [1; 1]);
        free = INV.GRID_CONVERGE(g, evaluate, cfg, ...
            struct('coordinates', 'rho_dm'));
        check(free.pass, 'A constant statistic converges.');
        for h = {free.fine_grid, free.wide_grid}
            check(all(h{1}.elements(:, 1) >= 20 & h{1}.elements(:, 1) <= 3000), ...
                'Density coordinate mask on the refined and extended grids.');
        end
        check(max(free.wide_grid.elements(:, 2)) > max(g.elements(:, 2)), ...
            'The extended grid reaches larger mobility diameters.');
        limit = 300;
        caller = INV.GRID_CONVERGE(g, evaluate, cfg, struct('coordinates', ...
            'rho_dm', 'mask', @(gg) gg.elements(:, 2) <= limit));
        check(all(caller.fine_grid.elements(:, 2) <= limit) && ...
            all(caller.wide_grid.elements(:, 2) <= limit), ...
            'The caller mask is evaluated on the new grids.');
        check(max(g.elements(:, 2)) > limit, 'The base grid keeps its cells.');
        check(caller.fine_grid.Ne < free.fine_grid.Ne, 'The mask removes cells.');
        % Aerodynamic coordinates keep the density relation of the AAC state
        ga = INV.Grid({midpoint_centers(40, 400, 8), midpoint_centers(40, 400, 8)});
        s = cfg.si.scan;
        keep = INV.RHO_EFF(ga.elements(:, 1)*1e-9, ga.elements(:, 2)*1e-9, ...
            s.aac_temperature_deg_c, s.aac_pressure_kpa, cfg);
        gp = ga.partial(keep >= 20 & keep <= 3000);
        r = INV.GRID_CONVERGE(gp, evaluate, cfg);
        d = INV.RHO_EFF(r.fine_grid.elements(:, 1)*1e-9, ...
            r.fine_grid.elements(:, 2)*1e-9, s.aac_temperature_deg_c, ...
            s.aac_pressure_kpa, cfg);
        check(all(d >= 20 & d <= 3000), 'Density mask in aerodynamic coordinates.');
    end

    function fixed_comparison()
        g = density_base();
        comparison = [60; 120; 240];
        evaluate = @(gg, source, c) struct('value', log10(c), 'sd', ones(size(c)));
        r = INV.GRID_CONVERGE(g, evaluate, cfg, struct('coordinates', 'rho_dm', ...
            'comparison', comparison));
        check(r.pass && isequal(r.comparison, comparison), ...
            'The comparison vector is reported.');
        near(r.comparisons{1}.base.value, log10(comparison), 0);
        near(r.comparisons{2}.resolution.value, log10(comparison), 0);
        short = @(gg, source, c) struct('value', [1; 2], 'sd', [1; 1]);
        expect(@() INV.GRID_CONVERGE(g, short, cfg, struct('coordinates', ...
            'rho_dm', 'comparison', comparison)), ...
            'sootMosaic:GRID_CONVERGE:StatisticShape');
    end

    function convergence_refusals()
        g = density_base();
        evaluate = @(gg, source) struct('value', [1; 2], 'sd', [1; 1]);
        expect(@() INV.GRID_CONVERGE(g, evaluate, cfg, ...
            struct('coordinates', 'x')), 'sootMosaic:GRID_CONVERGE:Options');
        expect(@() INV.GRID_CONVERGE(g, evaluate, cfg, struct('mask', 1)), ...
            'sootMosaic:GRID_CONVERGE:Options');
        expect(@() INV.GRID_CONVERGE(g, evaluate, cfg, struct('unknown', 1)), ...
            'sootMosaic:GRID_CONVERGE:Options');
        expect(@() INV.GRID_CONVERGE(g, evaluate, cfg, ...
            struct('comparison', [1, NaN])), 'sootMosaic:GRID_CONVERGE:Options');
        expect(@() INV.GRID_CONVERGE(g, evaluate, cfg, struct('coordinates', ...
            'rho_dm', 'mask', @(gg) ones(gg.Ne, 1))), ...
            'sootMosaic:GRID_CONVERGE:Mask');
        expect(@() INV.GRID_CONVERGE(g, evaluate, cfg, struct('coordinates', ...
            'rho_dm', 'mask', @(gg) true(3, 1))), 'sootMosaic:GRID_CONVERGE:Mask');
    end

    function limited_trajectory_span()
        % Tavakoli and Olfert (2013, Eqs. 9 and 11) reach zero at...
            % ...tau/tau_set of about 0.8998847 and 1.1004363 for radii...
            % ...0.056/0.060 m and flow ratio 0.1, not at 1 -/+ 0.1
        c = cfg;
        c.transfer.aac.model = 'tavakoli2013_limited_trajectory';
        geom = c.si.geometry;
        radius_ratio = (geom.aac_inner_radius_m/geom.aac_outer_radius_m)^2;
        ratio = 0.3/3;
        rate = 4*(geom.aac_outer_radius_m^2-geom.aac_inner_radius_m^2)/ ...
            ((1+ratio)*(geom.aac_inner_radius_m+geom.aac_outer_radius_m)^2);
        ends = [log((1+ratio-ratio*(1-radius_ratio))/(ratio+radius_ratio)), ...
            -log(radius_ratio)]/rate;
        near(ends, [0.8998847, 1.1004363], 1e-7);
        oa = scan(20, 700);
        sp = [60, 160]*1e-9;
        [~, info] = INV.GRID_RULE(oa, c, rho, struct(), sp);
        near(relaxation(info.da_span_m, c)./relaxation(sp, c), ends, 1e-12);
        % A cell of rho = 1100.2 kg/m3 at dm = da* = 100 nm sits at 1.1002...
            % ...of the setpoint relaxation time and keeps its response
        [~, info] = INV.GRID_RULE(oa, c, rho, struct(), 100e-9, ...
            struct('coordinates', 'rho_dm'));
        probe = INV.Grid({[900, 1100.2], [100, 140]});
        keep = info.mask(probe);
        check(keep(2), 'The cell inside the limited-trajectory support is kept.');
        % The default model keeps 1 -/+ beta over its width factor
        [~, info] = INV.GRID_RULE(oa, cfg, rho, struct(), sp);
        for j = 1:2
            [~, meta] = INV.TFER_AAC(relaxation(sp(j), cfg), sp(j), sp(j), ...
                cfg, 'span');
            near(relaxation(info.da_span_m(j), cfg)/relaxation(sp(j), cfg), ...
                1+(2*j-3)*0.1/meta.width_factor, 1e-12);
        end
    end

    function tau = relaxation(d, c)
        % Relaxation time at the AAC gas state of the scan (s)
        s = c.si.scan;
        [mu, ~, cc, params] = INV.GAS(s.aac_temperature_deg_c, ...
            s.aac_pressure_kpa, d, c);
        tau = params.constants.rho_aero_ref_kg_m3*d.^2.*cc/(18*mu);
    end

    function g = density_base()
        g = INV.Grid({midpoint_centers(20, 3000, 12), midpoint_centers(40, 400, 8)});
    end

    function o = scan(low, high)
        n = ceil(24*log10(high/low))+1;
        ds = logspace(log10(low), log10(high), n).';
        o = struct('route', 'A', 'reduced', false, 'quantity', 'raw counts', ...
            'source_kind', 'smps_database', 'values', zeros(n, 1), ...
            'voltage_v', voltage(ds*1e-9), 'sample_volume_cm3', ones(n, 1));
    end

    function v = voltage(dm)
        [mu, ~, cc, params] = INV.GAS(296.15, 101325, dm, cfg);
        z = params.constants.e_c*cc./(3*pi*mu*dm);
        geom = cfg.si.geometry;
        v = cfg.si.scan.dma_sheath_flow_lpm*log(geom.dma_outer_radius_m/ ...
            geom.dma_inner_radius_m)./(2*pi*geom.dma_length_m*z);
    end
end

function cfg = configuration()
root = fileparts(fileparts(mfilename('fullpath')));
file = fullfile(root, 'config', 'main_inv', 'main_inv_config.example.json');
data.scan = struct('dma_aerosol_flow_lpm', 0.3, ...
    'dma_sheath_flow_lpm', 2.5, 'dma_excess_flow_lpm', 2.5, ...
    'dma_temperature_deg_c', 23, 'dma_pressure_kpa', 101.325, ...
    'aac_temperature_deg_c', 23, 'aac_pressure_kpa', 101.325, ...
    'aac_sample_flow_lpm', 0.3, 'aac_sheath_flow_lpm', 3, ...
    'aac_setpoint_nm', 100, 'aac_speed_rad_s', 362.77443708913876, ...
    'neutralizer_on', true, 'particle_polarity', 'positive', ...
    'delay_s', 0.1, 'delay_adjustment_s', 0, 'bin_time_s', 0.02, ...
    'low_hold_s', 1, 'up_time_s', 120, 'high_hold_s', 2, ...
    'voltage_low_v', 10, 'voltage_high_v', 10000, ...
    'window_min_nm', 20, 'window_max_nm', 700, 'impactor_d50_nm', 1384);
data.instruments = struct('impactor_nozzle_cm', 0.071, 'impactor_flow_lpm', 0.3);
data.penetration.tubes = {struct('id', 'synthetic zero external path', ...
    'length_m', 0, 'bore_mm', 4, 'flow_lpm', 0.3)};
cfg = UTILS.LOAD_MAIN_INV_CONFIG(file, data);
% The cases are written for a 2D grid of 12 cells per decade
cfg.grid.grid2d_points_per_decade = 12;
cfg.cpc.unity_bound_citation = 'Synthetic bound for QA only';
cfg.cpc.unity_bound_max_deficit = 0.02;
cfg.si.cpc.unity_bound_max_deficit = 0.02;
cfg.cpc.unity_bound_min_diameter_nm = 1;
cfg.si.cpc.unity_bound_min_diameter_nm = 1e-9;
cfg.scan_response.enabled = false;
cfg.grid.points_per_decade = 12;
end

function d = midpoint_centers(low, high, n)
h = log10(high/low)/n;
d = 10.^(log10(low)+h*((1:n)-0.5));
end

function near(actual, expected, tolerance)
check(isequal(size(actual), size(expected)), 'Array shapes differ.');
check(all(isfinite(actual(:))) && ...
    all(abs(actual(:)-expected(:)) <= tolerance), 'Numeric comparison failed.');
end

function expect(fn, identifier)
try
    fn();
catch err
    check(strcmp(err.identifier, identifier), ['Unexpected identifier ' err.identifier]);
    return;
end
error('sootMosaic:QA:InvGridCoordinatesFailed', 'Expected refusal did not occur.');
end

function check(condition, message)
if ~isscalar(condition) || ~condition
    error('sootMosaic:QA:InvGridCoordinatesFailed', '%s', message);
end
end
