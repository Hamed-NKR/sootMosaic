function report = TEST_INV_KERNEL_DRAWS()
% "TEST_INV_KERNEL_DRAWS" checks per-observation draws and density coordinates.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     report: Named cases and pass flags. Any failure raises...
%         ...sootMosaic:QA:InvKernelDrawsFailed. Fixtures are synthetic and...
%         ...no measured instrument files are read
% ----------------------------------------------------------------------- %
% Method: Sipkens et al. (2020, part I, Eqs. 23 and 28); Johnson et al....
%     ...(2018, Eqs. 1, 2 and 12-15); Tavakoli and Olfert (2014, Eqs. 3-5 and...
%     ...7); Sipkens and Corbin (2025, Eqs. 10, 27 and 28).

try
    cfg = configuration();
    old_warning = warning('off', 'sootMosaic:CHARGE_FRAC:OutsideRange');
    restore_warning = onCleanup(@() warning(old_warning));
    imp = struct('d50_m', 1384e-9, 'cut_factor_1', 1, ...
        'sharpness_1', 9, 'rho_kg_m3', 1000);
    draw = struct('charge_e', 1, 'diffusing_1', false);
    tests = {@observation_draws, @common_fields, @state_terms, ...
        @scale_terms, @sizing_term, @setpoint_time_scale, ...
        @density_coordinates, @recorded_speed, @draw_refusals};
    names = {'Each observation uses its own draw and configuration', ...
        'Charge model, charge states and diffusion must be common', ...
        'AAC state offset and pressure scale', ...
        'Transmission and amplitude scales', ...
        'DMA sizing scale shifts the classified diameter', ...
        'Sheath scale moves the classified setpoint time', ...
        'Density coordinates equal the aerodynamic cell kernel', ...
        'Speed check only for a recorded speed', 'Draw refusals'};
    pass = false(size(tests));
    for k = 1:numel(tests)
        tests{k}();
        pass(k) = true;
    end
    report = struct('name', names(:), 'pass', num2cell(pass(:)));
catch err
    error('sootMosaic:QA:InvKernelDrawsFailed', '%s (%s)', err.message, err.identifier);
end

    function observation_draws()
        g = small_grid();
        o1 = observation(8, 1);
        o2 = observation(8, 1.4);
        c2 = cfg;
        c2.si.scan.aac_temperature_deg_c = c2.si.scan.aac_temperature_deg_c+2;
        d = repmat(draw, 2, 1);
        d(1).aac_sheath_scale_1 = 1;
        d(1).aac_width_scale_1 = 1;
        d(1).dma_sheath_scale_1 = 1;
        d(2).aac_sheath_scale_1 = 1.2;
        d(2).aac_width_scale_1 = 1.1;
        d(2).dma_sheath_scale_1 = 0.95;
        [a, info] = INV.KERNEL_2D(g, {o1, o2}, {cfg, c2}, {imp, imp}, d);
        rows = info.row_bounds;
        one = INV.KERNEL_2D(g, {o1}, {cfg}, {imp}, d(1));
        two = INV.KERNEL_2D(g, {o2}, {c2}, {imp}, d(2));
        near(a(rows(1, 1):rows(1, 2), :), one, 0);
        near(a(rows(2, 1):rows(2, 2), :), two, 0);
        check(isequal(size(info.draw), [2, 1]), 'The draws are kept.');
        check(info.steps{2}.draw.aac_sheath_scale_1 == 1.2 && ...
            info.steps{1}.draw.aac_sheath_scale_1 == 1, ...
            'Each step reports its draw.');
        % A scalar draw is common to all observations
        common = INV.KERNEL_2D(g, {o1, o2}, {cfg, c2}, {imp, imp}, d(2));
        both = [INV.KERNEL_2D(g, {o1}, {cfg}, {imp}, d(2)); two];
        near(common, both, 0);
    end

    function common_fields()
        g = small_grid();
        o = observation(6, 1);
        d = repmat(draw, 2, 1);
        d(2).charge_e = [1, 2];
        expect(@() INV.KERNEL_2D(g, {o, o}, {cfg, cfg}, {imp, imp}, d), ...
            'sootMosaic:KERNEL_2D:Draw');
        d = repmat(draw, 2, 1);
        d(2).diffusing_1 = true;
        expect(@() INV.KERNEL_2D(g, {o, o}, {cfg, cfg}, {imp, imp}, d), ...
            'sootMosaic:KERNEL_2D:Draw');
        d = repmat(draw, 2, 1);
        d(1).charge_model = 'kr85_wiedensohler';
        d(2).charge_model = 'soft_xray_3082_tableB3';
        expect(@() INV.KERNEL_2D(g, {o, o}, {cfg, cfg}, {imp, imp}, d), ...
            'sootMosaic:KERNEL_2D:Draw');
        d = repmat(draw, 3, 1);
        expect(@() INV.KERNEL_2D(g, {o, o}, {cfg, cfg}, {imp, imp}, d), ...
            'sootMosaic:KERNEL_2D:Draw');
    end

    function state_terms()
        g = small_grid();
        o = observation(6, 1);
        base = INV.KERNEL_2D(g, {o}, {cfg}, {imp}, draw);
        d = draw;
        d.aac_temperature_offset_k = 3;
        moved = INV.KERNEL_2D(g, {o}, {cfg}, {imp}, d);
        c = cfg;
        c.si.scan.aac_temperature_deg_c = cfg.si.scan.aac_temperature_deg_c+3;
        state = INV.KERNEL_2D(g, {o}, {c}, {imp}, draw);
        near(moved, state, 1e-14*max(abs(state(:))));
        check(max(abs(moved(:)-base(:))) > 1e-6*max(abs(base(:))), ...
            'The temperature offset changes the kernel.');
        d = draw;
        d.aac_pressure_scale_1 = 0.98;
        moved = INV.KERNEL_2D(g, {o}, {cfg}, {imp}, d);
        c = cfg;
        c.si.scan.aac_pressure_kpa = cfg.si.scan.aac_pressure_kpa*0.98;
        state = INV.KERNEL_2D(g, {o}, {c}, {imp}, draw);
        near(moved, state, 1e-14*max(abs(state(:))));
        c = cfg;
        c.si.scan.aac_temperature_deg_c = [];
        d = draw;
        d.aac_temperature_offset_k = 1;
        expect(@() INV.KERNEL_2D(g, {o}, {c}, {imp}, d), ...
            'sootMosaic:KERNEL_2D:Draw');
        d.aac_temperature_offset_k = -1e4;
        expect(@() INV.KERNEL_2D(g, {o}, {cfg}, {imp}, d), ...
            'sootMosaic:KERNEL_2D:Draw');
    end

    function scale_terms()
        g = small_grid();
        o = observation(6, 1);
        base = INV.KERNEL_2D(g, {o}, {cfg}, {imp}, draw);
        d = draw;
        d.aac_transmission_scale_1 = 0.8;
        near(INV.KERNEL_2D(g, {o}, {cfg}, {imp}, d), 0.8*base, ...
            1e-13*max(abs(base(:))));
        d = draw;
        d.amplitude_scale_1 = 1.3;
        near(INV.KERNEL_2D(g, {o}, {cfg}, {imp}, d), 1.3*base, ...
            1e-13*max(abs(base(:))));
        g1 = INV.Grid({midpoint_centers(50, 200, 20)});
        a = INV.KERNEL_1D(g1, o, cfg, imp, draw);
        near(INV.KERNEL_1D(g1, o, cfg, imp, d), 1.3*a, 1e-13*max(abs(a(:))));
        d = draw;
        d.cpc_diameter_scale_1 = 0.5;
        near(INV.KERNEL_1D(g1, o, cfg, imp, d), a, 0);
    end

    function sizing_term()
        g = INV.Grid({midpoint_centers(40, 400, 200)});
        o = observation(1, 1);
        a = INV.KERNEL_1D(g, o, cfg, imp, draw);
        d = draw;
        d.dma_sizing_scale_1 = 1.1;
        b = INV.KERNEL_1D(g, o, cfg, imp, d);
        [~, i1] = max(a);
        [~, i2] = max(b);
        shift = g.elements(i2)/g.elements(i1);
        check(abs(log10(shift/1.1)) < 0.02, ...
            'The response peak moves by the sizing scale.');
        d.dma_sizing_scale_1 = 1;
        near(INV.KERNEL_1D(g, o, cfg, imp, d), a, 0);
    end

    function setpoint_time_scale()
        [mu, ~, cc, params] = INV.GAS(cfg.si.scan.aac_temperature_deg_c, ...
            cfg.si.scan.aac_pressure_kpa, 100e-9, cfg);
        tau0 = params.constants.rho_aero_ref_kg_m3*100e-9^2*cc/(18*mu);
        omega = INV.TFER_AAC(tau0*linspace(0.9, 1.1, 41), 100e-9, 100e-9, ...
            cfg, 'unscaled');
        scaled = INV.TFER_AAC(1.2*tau0*linspace(0.9, 1.1, 41), 100e-9, 100e-9, ...
            cfg, 'scaled', 1, 1, 1.2);
        near(scaled, omega, 1e-14);
        [~, meta] = INV.TFER_AAC(tau0, 100e-9, 100e-9, cfg, 'scaled', 1, 1, ...
            1.2, 0.7);
        near(meta.tau_set_s/tau0, 1.2, 1e-13);
        near(meta.transmission_scale_ratio, 0.7, 0);
        near(INV.TFER_AAC(tau0, 100e-9, 100e-9, cfg, 'half', 1, 1, 1, 0.5), ...
            0.5*INV.TFER_AAC(tau0, 100e-9, 100e-9, cfg, 'full'), 1e-15);
        [t1, d1] = INV.AAC_SETPOINT(cfg, 'unscaled');
        [t2, d2] = INV.AAC_SETPOINT(cfg, 'scaled', 1.2);
        near(t2/t1, 1.2, 1e-9);
        check(d2 > d1, 'A larger sheath flow classifies a larger diameter.');
        [t3, d3] = INV.AAC_SETPOINT(cfg, 'unit', 1);
        near([t3, d3], [t1, d1], 0);
        expect(@() INV.AAC_SETPOINT(cfg, 'bad', 0), ...
            'sootMosaic:AAC_SETPOINT:InvalidScale');
        expect(@() INV.TFER_AAC(tau0, 100e-9, 100e-9, cfg, 'bad', 1, 1, 0), ...
            'sootMosaic:TFER_AAC:InvalidInput');
    end

    function density_coordinates()
        rho = [200; 600];
        dm = [90; 160];
        gr = INV.Grid({rho.', dm.'});
        o = observation(6, 1);
        a = INV.KERNEL_2D(gr, {o}, {cfg}, {imp}, draw, ...
            struct('coordinates', 'rho_dm'));
        w = gr.dr();
        check(isequal(size(a), [6, 4]), 'One column per density cell.');
        for j = 1:gr.Ne
            r = gr.elements(j, 1);
            m = gr.elements(j, 2);
            da_nm = da_of(r, m*1e-9)*1e9;
            ga = INV.Grid({[da_nm, 1.05*da_nm], [m, 1.05*m]});
            b = INV.KERNEL_2D(ga, {o}, {cfg}, {imp}, draw);
            wa = ga.dr();
            near(a(:, j)/w(j), b(:, 1)/wa(1), 1e-8*max(abs(b(:, 1))/wa(1)));
        end
        [~, info] = INV.KERNEL_2D(gr, {o}, {cfg}, {imp}, draw, ...
            struct('coordinates', 'rho_dm'));
        check(strcmp(info.coordinates, 'rho_dm') && ...
            contains(info.distribution_unit, 'log10(rho)'), ...
            'The distribution unit names the density axis.');
        expect(@() INV.KERNEL_2D(gr, {o}, {cfg}, {imp}, draw, ...
            struct('coordinates', 'dm_rho')), 'sootMosaic:KERNEL_2D:Options');
    end

    function recorded_speed()
        g = small_grid();
        o = observation(6, 1);
        saved = warning('on', 'sootMosaic:AAC_SETPOINT:SetpointMismatch');
        restore = onCleanup(@() warning(saved));
        c = cfg;
        c.si.scan.aac_speed_rad_s = [];
        lastwarn('');
        a = INV.KERNEL_2D(g, {o}, {c}, {imp}, draw);
        [~, id] = lastwarn;
        check(~strcmp(id, 'sootMosaic:AAC_SETPOINT:SetpointMismatch'), ...
            'No speed, no comparison.');
        near(a, INV.KERNEL_2D(g, {o}, {cfg}, {imp}, draw), 0);
        c.si.scan.aac_speed_rad_s = 2*cfg.si.scan.aac_speed_rad_s;
        lastwarn('');
        INV.KERNEL_2D(g, {o}, {c}, {imp}, draw);
        [~, id] = lastwarn;
        check(strcmp(id, 'sootMosaic:AAC_SETPOINT:SetpointMismatch'), ...
            'A recorded speed that disagrees warns.');
    end

    function draw_refusals()
        g = small_grid();
        o = observation(6, 1);
        for field = {'aac_pressure_scale_1', 'aac_transmission_scale_1', ...
                'dma_sizing_scale_1', 'amplitude_scale_1', 'cpc_diameter_scale_1'}
            d = draw;
            d.(field{1}) = 0;
            expect(@() INV.KERNEL_2D(g, {o}, {cfg}, {imp}, d), ...
                'sootMosaic:KERNEL_2D:Draw');
        end
        d = draw;
        d.aac_temperature_offset_k = NaN;
        expect(@() INV.KERNEL_2D(g, {o}, {cfg}, {imp}, d), ...
            'sootMosaic:KERNEL_2D:Draw');
        d = draw;
        d.aac_temperature_offset_k = 'hot';
        expect(@() INV.KERNEL_2D(g, {o}, {cfg}, {imp}, d), ...
            'sootMosaic:KERNEL_2D:Draw');
    end

    function g = small_grid()
        g = INV.Grid({midpoint_centers(70, 140, 4), midpoint_centers(60, 180, 4)});
    end

    function o = observation(n, scale)
        dm = logspace(log10(70), log10(160), max(n, 2))';
        dm = dm(1:n);
        o = struct('route', 'A', 'reduced', false, 'quantity', 'raw counts', ...
            'source_kind', 'smps_database', 'values', zeros(n, 1), ...
            'voltage_v', scale*voltage(dm*1e-9), ...
            'sample_volume_cm3', ones(n, 1));
    end

    function v = voltage(dm)
        [mu, ~, cc, params] = INV.GAS(296.15, 101325, dm, cfg);
        z = params.constants.e_c*cc./(3*pi*mu*dm);
        geom = cfg.si.geometry;
        v = cfg.si.scan.dma_sheath_flow_lpm*log(geom.dma_outer_radius_m/ ...
            geom.dma_inner_radius_m)./(2*pi*geom.dma_length_m*z);
    end

    function da = da_of(rho, dm)
        % Root of the density relation in log da, independent of the kernel
        s = cfg.si.scan;
        f = @(u) INV.RHO_EFF(10^u, dm, s.aac_temperature_deg_c, ...
            s.aac_pressure_kpa, cfg) - rho;
        start = log10(dm*sqrt(rho/1000));
        da = 10^fzero(f, [start-1, start+1], optimset('TolX', 1e-14));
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
    'window_min_nm', 17, 'window_max_nm', 800, 'impactor_d50_nm', 1384);
data.instruments = struct('impactor_nozzle_cm', 0.071, 'impactor_flow_lpm', 0.3);
data.penetration.tubes = {struct('id', 'synthetic zero external path', ...
    'length_m', 0, 'bore_mm', 4, 'flow_lpm', 0.3)};
cfg = UTILS.LOAD_MAIN_INV_CONFIG(file, data);
cfg.cpc.unity_bound_citation = 'Synthetic bound for QA only';
cfg.cpc.unity_bound_max_deficit = 0.02;
cfg.si.cpc.unity_bound_max_deficit = 0.02;
cfg.cpc.unity_bound_min_diameter_nm = 1;
cfg.si.cpc.unity_bound_min_diameter_nm = 1e-9;
cfg.scan_response.enabled = false;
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
error('sootMosaic:QA:InvKernelDrawsFailed', 'Expected refusal did not occur.');
end

function check(condition, message)
if ~isscalar(condition) || ~condition
    error('sootMosaic:QA:InvKernelDrawsFailed', '%s', message);
end
end
