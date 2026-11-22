function report = TEST_INV_EXPORT_SPACE()
% "TEST_INV_EXPORT_SPACE" checks the export-space fit of an MCC-off export.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     report: Named cases and pass flags. Any failure raises...
%         ...sootMosaic:QA:InvExportSpaceFailed. Fixtures are synthetic and...
%         ...no measured instrument files are read
% ----------------------------------------------------------------------- %
% Method: SMPS software manual (2019, version 11, pp. 4-4, 4-12 and A-1) for...
%     ...the reduction order; Sipkens et al. (2020, part I, Eqs. 23 and 28);...
%     ...Sipkens et al. (2023, Eqs. 5 and 6) for the bin variance. The model...
%     ...is E[y] = f D R C A x with covariance f^2 D R C S C' R' D'.

try
    cfg = configuration();
    old_warning = warning('off', 'sootMosaic:CHARGE_FRAC:OutsideRange');
    restore_warning = onCleanup(@() warning(old_warning));
    tests = {@noise_free_recovery, @channel_covariance, @dilution_once, ...
        @variance_function, @refusals};
    names = {'Noise-free export recovers the population', ...
        'Channel covariance against a Monte Carlo of the reduction', ...
        'Dilution enters once', 'Supplied count variance', ...
        'Representation, correction state and shape refusals'};
    pass = false(size(tests));
    for k = 1:numel(tests)
        tests{k}();
        pass(k) = true;
    end
    report = struct('name', names(:), 'pass', num2cell(pass(:)));
catch err
    error('sootMosaic:QA:InvExportSpaceFailed', '%s (%s)', err.message, err.identifier);
end

    function noise_free_recovery()
        m = model();
        r = INV.PEAK_FIT(m.obs, m.grid, cfg, m.imp, m.opt);
        near(r.CMD_nm, 180, 0.05);
        near(r.GSD_1, 1.3, 1e-3);
        near(r.N_cm3_inv, 3000, 30);
        check(r.one_population.information_resolved_1, 'Identified peak.');
        check(strcmp(r.variance_first.source, 'export-space count covariance'), ...
            'The count covariance replaces the observation variance.');
        check(~isempty(r.forward.covariance_function), 'Covariance is kept.');
        % The weighted and unweighted sensitivity fits agree on a noise-free export
        near(r.weighted_sensitivity.CMD_nm, 180, 0.05);
        near(r.unweighted_sensitivity.CMD_nm, 180, 0.05);
    end

    function channel_covariance()
        m = model();
        r = INV.PEAK_FIT(m.obs, m.grid, cfg, m.imp, m.opt);
        mu = m.counts;
        x = m.x;
        expected = zeros(m.nc);
        operator = m.f*diag(m.D)*full(m.R)*diag(m.C);
        for i = 1:m.nb
            expected = expected + operator(:, i)*operator(:, i)'*max(mu(i), 1);
        end
        actual = r.forward.covariance_function(x);
        near(actual, expected, 1e-12*max(abs(expected(:))));
        % Monte Carlo of the reduction with Gaussian bin counts
        old = rng;
        restore = onCleanup(@() rng(old));
        rng(7, 'twister');
        draws = 20000;
        counts = mu + sqrt(max(mu, 1)).*randn(m.nb, draws);
        y = operator*counts;
        sample = cov(y.');
        scale = sqrt(diag(expected));
        error_matrix = abs(sample - expected)./(scale*scale.');
        check(max(error_matrix(:)) < 0.06, ...
            'The channel covariance matches the reduction of random counts.');
        % Neighboring channels share split bins, so they correlate
        check(abs(expected(1, 2)) > 0 && abs(expected(1, 3)) == 0, ...
            'Only channels that share a bin are correlated.');
    end

    function dilution_once()
        m = model();
        r1 = INV.PEAK_FIT(m.obs, m.grid, cfg, m.imp, m.opt);
        o = m.obs;
        o.dilution_factor_ratio = 2*m.f;
        r2 = INV.PEAK_FIT(o, m.grid, cfg, m.imp, m.opt);
        near(r2.N_cm3_inv, r1.N_cm3_inv/2, 1e-3*r1.N_cm3_inv);
        near(r2.CMD_nm, r1.CMD_nm, 1e-3);
    end

    function variance_function()
        m = model();
        opt = m.opt;
        opt.reduction_model.count_variance_counts2 = @(mu) 4*max(mu, 1);
        r = INV.PEAK_FIT(m.obs, m.grid, cfg, m.imp, opt);
        a = INV.PEAK_FIT(m.obs, m.grid, cfg, m.imp, m.opt);
        near(r.forward.covariance_function(m.x), ...
            4*a.forward.covariance_function(m.x), ...
            1e-12*max(max(abs(a.forward.covariance_function(m.x)))));
        opt.reduction_model.count_variance_counts2 = @(mu) -mu;
        expect(@() INV.PEAK_FIT(m.obs, m.grid, cfg, m.imp, opt), ...
            'sootMosaic:PEAK_FIT:Reduction');
        opt.reduction_model.count_variance_counts2 = 3;
        expect(@() INV.PEAK_FIT(m.obs, m.grid, cfg, m.imp, opt), ...
            'sootMosaic:PEAK_FIT:Reduction');
    end

    function refusals()
        m = model();
        o = m.obs;
        o = rmfield(o, 'representation');
        expect(@() INV.PEAK_FIT(o, m.grid, cfg, m.imp, m.opt), ...
            'sootMosaic:PEAK_FIT:Representation');
        o.representation = 'efficiency_replaced';
        expect(@() INV.PEAK_FIT(o, m.grid, cfg, m.imp, m.opt), ...
            'sootMosaic:PEAK_FIT:Representation');
        o = m.obs;
        o.mcc_on = true;
        expect(@() INV.PEAK_FIT(o, m.grid, cfg, m.imp, m.opt), ...
            'sootMosaic:PEAK_FIT:MCC');
        opt = m.opt;
        opt = rmfield(opt, 'raw_observation');
        expect(@() INV.PEAK_FIT(m.obs, m.grid, cfg, m.imp, opt), ...
            'sootMosaic:PEAK_FIT:Reduction');
        opt = m.opt;
        opt.reduction_model.channel_map_1 = m.R(:, 1:end-1);
        expect(@() INV.PEAK_FIT(m.obs, m.grid, cfg, m.imp, opt), ...
            'sootMosaic:PEAK_FIT:Reduction');
        opt = m.opt;
        opt.reduction_model.dead_time_factor_1(3) = 0;
        expect(@() INV.PEAK_FIT(m.obs, m.grid, cfg, m.imp, opt), ...
            'sootMosaic:PEAK_FIT:Reduction');
        opt = m.opt;
        opt.reduction_model = rmfield(opt.reduction_model, 'channel_factor_cm3_inv_per_count');
        expect(@() INV.PEAK_FIT(m.obs, m.grid, cfg, m.imp, opt), ...
            'sootMosaic:PEAK_FIT:Reduction');
        o = m.obs;
        o.dilution_factor_ratio = 0;
        expect(@() INV.PEAK_FIT(o, m.grid, cfg, m.imp, m.opt), ...
            'sootMosaic:PEAK_FIT:Reduction');
    end

    function m = model()
        % Raw bins, a channel map that splits bins, dead-time factors and channel
        % factors chosen independently of any instrument record
        m.nb = 120;
        m.nc = 30;
        m.grid = midpoint_grid(5, 3000, 384);
        fine = midpoint_grid(5, 3000, 1536);
        m.imp = struct('d50_m', 1384e-9, 'cut_factor_1', 1, ...
            'sharpness_1', 9, 'rho_kg_m3', 1000);
        bins = logspace(log10(16), log10(690), m.nb)';
        raw = raw_scan(cfg, bins);
        draw = struct('charge_e', 1:3, 'diffusing_1', true);
        probe = INV.KERNEL_1D(fine, raw, cfg, m.imp, draw);
        x_fine = phantom(fine, 3000, 180, 1.3);
        raw.sample_volume_cm3(:) = 4e4/sum(probe*x_fine);
        a = INV.KERNEL_1D(m.grid, raw, cfg, m.imp, draw);
        m.x = phantom(m.grid, 3000, 180, 1.3);
        m.counts = a*m.x;
        m.f = 12;
        i = (1:m.nb)';
        m.C = 1 + 0.04*(1 + cos(i/7));
        m.D = 2.5e-3*(1 + 0.3*(1:m.nc)'/m.nc);
        edges = 4*(0:m.nc)' + 0.5;
        m.R = zeros(m.nc, m.nb);
        for ch = 1:m.nc
            for bn = 1:m.nb
                m.R(ch, bn) = max(0, min(bn, edges(ch+1)) - max(bn-1, edges(ch)));
            end
        end
        m.R = sparse(m.R);
        % Noise-free export values from the model
        y = m.f*(m.D.*(m.R*(m.C.*m.counts)));
        diameters = exp(m.R*log(bins)./sum(m.R, 2));
        m.obs = struct('values', y, 'quantity', 'dN/dlog10Dm', ...
            'unit', 'cm^-3', 'reduced', true, 'route', 'B', ...
            'source_kind', 'smps_export', 'mode', 'smps_1d', ...
            'mcc_on', false, 'dlc_on', true, 'representation', 'export', ...
            'diameter_nm', diameters, 'dilution_factor_ratio', m.f, ...
            'campaign_id', 'synthetic', 'condition_id', 'target', ...
            'source_id', 'synthetic export', 'scan_index', 1, ...
            'dilution_applied', true, 'dilution_known', true);
        m.opt = struct('kernel_draw', draw, 'bootstrap_max_count', 0, ...
            'profile_check_1', false, 'raw_observation', raw, ...
            'reduction_model', struct('dead_time_factor_1', m.C, ...
            'channel_map_1', m.R, 'channel_factor_cm3_inv_per_count', m.D));
    end
end

function o = raw_scan(c, diameter)
% Route A raw count rows at singly charged channel diameters (nm)
diameter = diameter(:);
n = numel(diameter);
[mu, ~, cc, params] = INV.GAS(296.15, 101325, diameter*1e-9, c);
z = params.constants.e_c*cc./(3*pi*mu*diameter*1e-9);
geometry = c.si.geometry;
voltage = c.si.scan.dma_sheath_flow_lpm*log(geometry.dma_outer_radius_m/ ...
    geometry.dma_inner_radius_m)./(2*pi*geometry.dma_length_m*z);
o = struct('route', 'A', 'reduced', false, 'quantity', 'raw counts', ...
    'unit', 'counts', 'source_kind', 'smps_database', ...
    'values', zeros(n, 1), 'voltage_v', voltage, ...
    'sample_volume_cm3', ones(n, 1), 'diameter_nm', diameter, ...
    'mode', 'smps_1d', 'campaign_id', 'synthetic', ...
    'condition_id', 'one', 'source_id', 'synthetic scan', 'scan_index', 1, ...
    'time_s', (0:n-1)'*0.02, 'classifier_time_s', (0:n-1)'*0.02, ...
    'bin_time_s', 0.02, 'dilution_applied', true, 'dilution_known', true);
end

function cfg = configuration()
root = fileparts(fileparts(mfilename('fullpath')));
path = fullfile(root, 'config', 'main_inv', 'main_inv_config.example.json');
data.scan = struct('dma_aerosol_flow_lpm', 0.3, ...
    'dma_sheath_flow_lpm', 2.5, 'dma_excess_flow_lpm', 2.5, ...
    'dma_temperature_deg_c', 23, 'dma_pressure_kpa', 101.325, ...
    'aac_temperature_deg_c', 23, 'aac_pressure_kpa', 101.325, ...
    'neutralizer_on', true, 'particle_polarity', 'positive', ...
    'delay_s', 0.3, 'delay_adjustment_s', 0, 'bin_time_s', 0.02, ...
    'low_hold_s', 1, 'up_time_s', 120, 'high_hold_s', 2, ...
    'voltage_low_v', 10, 'voltage_high_v', 10000, ...
    'window_min_nm', 15, 'window_max_nm', 700);
data.instruments = struct('impactor_nozzle_cm', 0.071, 'impactor_flow_lpm', 0.3);
data.penetration.tubes = {struct('id', 'synthetic path', ...
    'length_m', 0, 'bore_mm', 4, 'flow_lpm', 0.3)};
cfg = UTILS.LOAD_MAIN_INV_CONFIG(path, data);
cfg.cpc.unity_bound_citation = 'Synthetic efficiency bound';
cfg.cpc.unity_bound_max_deficit = 0.02;
cfg.si.cpc.unity_bound_max_deficit = 0.02;
cfg.cpc.unity_bound_min_diameter_nm = 1;
cfg.si.cpc.unity_bound_min_diameter_nm = 1e-9;
cfg.scan_response.enabled = false;
cfg.mode = 'smps_1d';
cfg.peak_fit.max_populations = 1;
cfg.rng_seed = 31;
end

function g = midpoint_grid(lo, hi, n)
h = log10(hi/lo)/n;
g = INV.Grid({10.^(log10(lo)+h*((1:n)-0.5))});
end

function x = phantom(g, n, median, gsd)
% Independent midpoint subquadrature within each cell
edges = log10(g.nodes{1}(:));
t = edges(1:end-1)+diff(edges)*(((1:32)-0.5)/32);
s = log10(gsd);
x = mean(n/(sqrt(2*pi)*s)*exp(-0.5*((t-log10(median))/s).^2), 2);
end

function near(actual, expected, tolerance)
check(isequal(size(actual), size(expected)) && ...
    all(isfinite(actual(:))) && ...
    all(abs(actual(:)-expected(:)) <= tolerance), 'Numerical comparison.');
end

function expect(fun, identifier)
caught = false;
try
    fun();
catch err
    caught = strcmp(err.identifier, identifier);
end
check(caught, 'Expected refusal.');
end

function check(condition, message)
if ~isscalar(condition) || ~condition
    error('sootMosaic:QA:InvExportSpaceFailed', '%s', message);
end
end
