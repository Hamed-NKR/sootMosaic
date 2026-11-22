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
    scratch = tempname;
    mkdir(scratch);
    scratch_cleanup = onCleanup(@() rmdir(scratch, 's'));
    old_warning = warning('off', 'sootMosaic:CHARGE_FRAC:OutsideRange');
    restore_warning = onCleanup(@() warning(old_warning));
    tests = {@noise_free_recovery, @channel_covariance, @dilution_once, ...
        @variance_function, @refusals, @soot_equivalent_form, ...
        @soot_representation, @soot_two_draws, @soot_pipelines, @soot_diagonal};
    names = {'Noise-free export recovers the population', ...
        'Channel covariance against a Monte Carlo of the reduction', ...
        'Dilution enters once', 'Supplied count variance', ...
        'Representation, correction state and shape refusals', ...
        'Soot counter efficiency, transformed export-space fit', ...
        'Soot counter efficiency, replaced representation refused', ...
        'Soot counter efficiency, two draws and stale draw', ...
        'Soot counter efficiency, both MCC pipelines', ...
        'Soot counter efficiency, diagonal consumers and covariance space'};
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

    function sc = soot_cfg(window, model)
        % Soot_fit counter efficiency, measured-data defaults, JSON overlay
        if nargin < 1, window = [15, 700]; end
        if nargin < 2, model = 'soot_fit'; end
        root_folder = fileparts(fileparts(mfilename('fullpath')));
        folder = scratch;
        table_file = fullfile(folder, 'software_efficiency.csv');
        d_tab = logspace(log10(5), 3.5, 60);
        write_table(table_file, [d_tab(:), soft_curve(d_tab(:))]);
        raw = struct('extends', fullfile(root_folder, 'config', 'main_inv', ...
            'main_inv_config.example.json'));
        raw.cpc.efficiency_model = model;
        raw.cpc.unity_bound_min_diameter_nm = 1;
        raw.cpc.unity_bound_max_deficit = 0.10;
        raw.cpc.unity_bound_citation = 'Synthetic deficit bound for QA only';
        raw.cpc.internal_equivalent_length_m = 0.25;
        raw.observation.route_b_software_efficiency_file = table_file;
        raw.observation.route_b_software_efficiency_file_sha256 = ...
            UTILS.FILE_SHA256(table_file);
        raw.scan_response.enabled = false;
        raw.mode = 'smps_1d';
        raw.smps_1d.route = 'B';
        raw.peak_fit.max_populations = 1;
        raw.rng_seed = 31;
        data = struct('scan', struct('dma_aerosol_flow_lpm', 0.3, ...
            'dma_sheath_flow_lpm', 2.5, 'dma_excess_flow_lpm', 2.5, ...
            'dma_temperature_deg_c', 23, 'dma_pressure_kpa', 101.325, ...
            'aac_temperature_deg_c', 23, 'aac_pressure_kpa', 101.325, ...
            'neutralizer_on', true, 'particle_polarity', 'positive', ...
            'delay_s', 0.3, 'delay_adjustment_s', 0, 'bin_time_s', 0.02, ...
            'low_hold_s', 1, 'up_time_s', 120, 'high_hold_s', 2, ...
            'voltage_low_v', 10, 'voltage_high_v', 10000, ...
            'window_min_nm', window(1), 'window_max_nm', window(2), ...
            'counting_flow_lpm', 0.3, 'cpc_detector_mode', '2nm', ...
            'aerosol_material_class', 'low_organic_carbon_soot', ...
            'dilution_factor', 12));
        data.instruments = struct('impactor_nozzle_cm', 0.071, 'impactor_flow_lpm', 0.3);
        data.penetration.tubes = {struct('id', 'synthetic path', ...
            'length_m', 0, 'bore_mm', 4, 'flow_lpm', 0.3)};
        fid = fopen(fullfile(folder, 'soot.json'), 'wb');
        fwrite(fid, jsonencode(raw), 'char');
        fclose(fid);
        sc = UTILS.LOAD_MAIN_INV_CONFIG(fullfile(folder, 'soot.json'), data);
    end

    function e = software_efficiency(d_nm)
        % The synthetic software array as read back from its table file
        d_tab = logspace(log10(5), 3.5, 60);
        e = interp1(log(d_tab), soft_curve(d_tab), log(d_nm), 'linear');
    end

    function s = synthetic_scan(m, values, mcc)
        % Route B export scan whose channels are the given values (dW/dlogDp)
        s = struct('source_kind', 'smps_export', 'scan_index', 1, ...
            'flags', {{}}, 'dilution_applied', false);
        s.channels = struct('diameter_nm', m.obs.diameter_nm, ...
            'values', values(:)/m.f, 'quantity', 'dW/dlogDp', ...
            'weight', 'Number', 'unit', 'synthetic');
        s.data.scan = struct('weight', 'Number', 'mcc_on', mcc, ...
            'dlc_on', true, 'software_dilution_factor', 1);
        s.software_statistics = struct('mode_nm', 181.5);
    end

    function soot_equivalent_form()
        sc = soot_cfg();
        m = model(sc, @software_efficiency);
        draw = m.opt.kernel_draw;
        eta_cpc = INV.CPC_EFF(m.obs.diameter_nm*1e-9, sc, draw);
        factor = software_efficiency(m.obs.diameter_nm)./eta_cpc;
        check(max(factor) - min(factor) > 0.2, 'The factor must vary with size.');
        r1 = INV.PEAK_FIT(m.obs, m.grid, sc, m.imp, m.opt);
        near(r1.CMD_nm, 180, 0.05);
        % Fit of F y with the same transformation of A and of the covariance
        o2 = m.obs;
        o2.values = factor.*m.obs.values;
        opt2 = m.opt;
        opt2.reduction_model.channel_factor_cm3_inv_per_count = factor.*m.D;
        r2 = INV.PEAK_FIT(o2, m.grid, sc, m.imp, opt2);
        near(r2.CMD_nm/r1.CMD_nm, 1, 1e-8);
        near(r2.GSD_1/r1.GSD_1, 1, 1e-8);
        near(r2.N_cm3_inv/r1.N_cm3_inv, 1, 1e-8);
        % The finite CMD interval endpoints agree as well
        e1 = r1.interval(2, :);
        e2 = r2.interval(2, :);
        check(all(isfinite(e1)) && all(isfinite(e2)), 'The CMD interval must be finite.');
        near(e2./e1, ones(1, 2), 1e-8);
        c1 = r1.forward.covariance_function(m.x);
        c2 = r2.forward.covariance_function(m.x);
        near(c2, c1.*(factor*factor.'), 1e-10*max(abs(c2(:))));
        % Negative control, F y with A and the covariance left untransformed.
        % The fit succeeds and its CMD moves beyond the tolerance (nm)
        o3 = m.obs;
        o3.values = factor.*m.obs.values;
        r3 = INV.PEAK_FIT(o3, m.grid, sc, m.imp, m.opt);
        check(abs(r3.CMD_nm - r1.CMD_nm) > 0.5, ...
            'The mismatched transformation must shift the CMD.');
    end

    function soot_representation()
        % The library refuses the replaced representation in export space
        sc = soot_cfg();
        m = model(sc, @software_efficiency);
        o3 = m.obs;
        o3.representation = 'efficiency_replaced';
        expect(@() INV.PEAK_FIT(o3, m.grid, sc, m.imp, m.opt), ...
            'sootMosaic:PEAK_FIT:Representation');
    end

    function soot_two_draws()
        sc = soot_cfg();
        m = model(sc, @software_efficiency);
        d1 = m.opt.kernel_draw;
        d2 = d1;
        d2.cpc_diameter_scale_1 = 1.4;
        d2.cpc_scale_1 = 0.9;
        a1 = INV.KERNEL_1D(m.grid, m.opt.raw_observation, sc, m.imp, d1);
        a2 = INV.KERNEL_1D(m.grid, m.opt.raw_observation, sc, m.imp, d2);
        check(max(abs(a2(:) - 0.9*a1(:)))/max(a1(:)) > 1e-4, ...
            'A must be rebuilt for the diameter-scale draw.');
        e1 = INV.CPC_EFF(m.obs.diameter_nm*1e-9, sc, d1);
        e2 = INV.CPC_EFF(m.obs.diameter_nm*1e-9, sc, d2);
        check(max(abs(e2./e1 - 0.9)) > 1e-3, 'F must differ between draws.');
        opt2 = m.opt;
        opt2.kernel_draw = d2;
        r1 = INV.PEAK_FIT(m.obs, m.grid, sc, m.imp, m.opt);
        r2 = INV.PEAK_FIT(m.obs, m.grid, sc, m.imp, opt2);
        near(r2.N_cm3_inv/r1.N_cm3_inv, 1/0.9, 0.02);
        % A diagonal fit refuses an observation built for another draw
        [o, ~] = distribution_observation(m, sc, d1);
        sd = soot_cfg([min(m.obs.diameter_nm), max(m.obs.diameter_nm)]);
        gd = INV.Grid({m.obs.diameter_nm(:).'});
        opt3 = struct('kernel_draw', d2, 'bootstrap_max_count', 0, ...
            'profile_check_1', false, 'variance_space', 'replacement', ...
            'variance_function', @(~) struct('n_scans', 1, ...
            'variance_mean_cm6_inv', ones(m.nc, 1)));
        expect(@() INV.PEAK_FIT(o, gd, sd, [], opt3), 'sootMosaic:PEAK_FIT:Efficiency');
        opt3.kernel_draw = d1;
        opt3.variance_draw = d2;
        expect(@() INV.PEAK_FIT(o, gd, sd, [], opt3), 'sootMosaic:PEAK_FIT:Efficiency');
    end

    function [o, dist] = distribution_observation(m, sc, draw)
        % MCC-on export whose efficiency-replaced channels are a lognormal
        d = m.obs.diameter_nm;
        s = log10(1.3);
        dist = 3000/(sqrt(2*pi)*s)*exp(-0.5*((log10(d) - log10(180))/s).^2);
        eta_cpc = INV.CPC_EFF(d*1e-9, sc, draw);
        values = dist.*eta_cpc./software_efficiency(d);
        o = INV.OBSERVATION(synthetic_scan(m, values, true), sc, struct(), draw);
    end

    function soot_pipelines()
        sc = soot_cfg();
        m = model(sc, @software_efficiency);
        draw = m.opt.kernel_draw;
        eta_cpc = INV.CPC_EFF(m.obs.diameter_nm*1e-9, sc, draw);
        eta_sw = software_efficiency(m.obs.diameter_nm);
        channel_counts = m.R*(m.C.*m.counts);
        % Multiple-charge subtraction with clipping runs before the division
        subtract = zeros(m.nc, 1);
        subtract(1:end-3) = 0.3*channel_counts(4:end);
        subtract(1:2) = 2*channel_counts(1:2);
        corrected = max(0, channel_counts - subtract);
        check(any(corrected == 0) && any(corrected > 0), 'Clipping must act.');
        pipelines = {false, m.f*m.D0.*channel_counts./eta_sw, ...
            m.f*m.D0.*channel_counts./eta_cpc; ...
            true, m.f*m.D0.*corrected./eta_sw, m.f*m.D0.*corrected./eta_cpc};
        for ip = 1:size(pipelines, 1)
            o = INV.OBSERVATION(synthetic_scan(m, pipelines{ip, 2}, ...
                pipelines{ip, 1}), sc, struct(), draw);
            near(o.values, pipelines{ip, 2}, 1e-12*max(pipelines{ip, 2}));
            near(o.efficiency_replaced, pipelines{ip, 3}, ...
                1e-12*max(pipelines{ip, 3}));
            near(o.software_mode, 181.5, 0);
            check(o.mcc_on == pipelines{ip, 1} && o.efficiency_replaced_applied, ...
                'Export flags and applied flag.');
        end
        % A synthetic scan with the software array equal to the counter...
        check(max(abs(o.efficiency_factor - eta_sw./eta_cpc)) < 1e-12, ...
            'Factor against the independent computation.');
    end

    function soot_diagonal()
        sc = soot_cfg();
        m = model(sc, @software_efficiency);
        draw = m.opt.kernel_draw;
        [o, dist] = distribution_observation(m, sc, draw);
        near(o.efficiency_replaced, dist, 1e-12*max(dist));
        sd = soot_cfg([min(o.diameter_nm), max(o.diameter_nm)]);
        gd = INV.Grid({o.diameter_nm(:).'});
        variance = (0.05*dist + 1).^2;
        make = @(space, extra) struct('kernel_draw', draw, ...
            'bootstrap_max_count', 0, 'profile_check_1', false, ...
            'variance_function', @(~) struct('n_scans', 1, ...
            'variance_mean_cm6_inv', variance), 'variance_space', space);
        opt = make('export', []);
        r = INV.PEAK_FIT(o, gd, sd, [], opt);
        near(r.CMD_nm, 180, 0.5);
        near(r.variance_first.variance_mean_cm6_inv(:), ...
            variance.*o.efficiency_factor(:).^2, 1e-12*max(variance));
        % The same values as a plain distribution give the same fit
        plain = o;
        plain.values = dist;
        plain = rmfield(plain, {'efficiency_replaced', 'efficiency_replaced_applied', ...
            'efficiency_replaced_applications', 'efficiency_draw', 'efficiency_factor', ...
            'efficiency_software_sha256'});
        optp = opt;
        optp.variance_function = @(~) struct('n_scans', 1, ...
            'variance_mean_cm6_inv', variance.*o.efficiency_factor(:).^2);
        optp = rmfield(optp, 'variance_space');
        c_unity = soot_cfg([min(o.diameter_nm), max(o.diameter_nm)], 'unity');
        rp = INV.PEAK_FIT(plain, gd, c_unity, [], optp);
        near(r.CMD_nm/rp.CMD_nm, 1, 1e-8);
        % Unspecified or mismatched space stops
        opt_missing = rmfield(opt, 'variance_space');
        expect(@() INV.PEAK_FIT(o, gd, sd, [], opt_missing), ...
            'sootMosaic:PEAK_FIT:Variance');
        opt_bad = make('replacement', []);
        opt_bad.variance_draw = struct('cpc_scale_1', 0.9);
        expect(@() INV.PEAK_FIT(o, gd, sd, [], opt_bad), ...
            'sootMosaic:PEAK_FIT:Efficiency');
        % Moments with an export covariance, the replacement-space form and
        % a negative control with the wrong space
        % Constant variance so that every channel, small ones included, counts
        sigma = 400*eye(numel(variance));
        window = [o.diameter_nm(2), o.diameter_nm(end-1)];
        f = o.efficiency_factor(:);
        a = INV.MOMENTS(gd, o, sigma, window, sc, struct('covariance_space', 'export'));
        b = INV.MOMENTS(gd, o, sigma.*(f*f.'), window, sc, ...
            struct('covariance_space', 'replacement', 'covariance_draw', draw));
        c = INV.MOMENTS(gd, o, sigma, window, sc, ...
            struct('covariance_space', 'replacement', 'covariance_draw', draw));
        near(a.interval(1, :), b.interval(1, :), 1e-9*abs(a.N_cm3_inv));
        width = @(r) r.interval(1, 2) - r.interval(1, 1);
        check(abs(width(a) - width(c)) > 0.02*width(a), ...
            'The wrong space must change the interval.');
        expect(@() INV.MOMENTS(gd, o, sigma, window, sc), ...
            'sootMosaic:MOMENTS:EfficiencyReplaced');
    end

    function e = soft_curve(d)
        e = 0.65 + 0.35*(1 - exp(-d/60));
    end

    function m = model(c, soft)
        % Raw bins, a channel map that splits bins, dead-time factors and channel
        % factors chosen independently of any instrument record. Optional input...
        % c is a configuration and soft the software efficiency at diameters (nm)
        if nargin < 1, c = cfg; end
        if nargin < 2, soft = @(d) ones(size(d)); end
        m.nb = 120;
        m.nc = 30;
        m.grid = midpoint_grid(5, 3000, 384);
        fine = midpoint_grid(5, 3000, 1536);
        m.imp = struct('d50_m', 1384e-9, 'cut_factor_1', 1, ...
            'sharpness_1', 9, 'rho_kg_m3', 1000);
        bins = logspace(log10(16), log10(690), m.nb)';
        raw = raw_scan(c, bins);
        draw = struct('charge_e', 1:3, 'diffusing_1', true);
        probe = INV.KERNEL_1D(fine, raw, c, m.imp, draw);
        x_fine = phantom(fine, 3000, 180, 1.3);
        raw.sample_volume_cm3(:) = 4e4/sum(probe*x_fine);
        a = INV.KERNEL_1D(m.grid, raw, c, m.imp, draw);
        m.x = phantom(m.grid, 3000, 180, 1.3);
        m.counts = a*m.x;
        m.f = 12;
        i = (1:m.nb)';
        m.C = 1 + 0.04*(1 + cos(i/7));
        m.D0 = 2.5e-3*(1 + 0.3*(1:m.nc)'/m.nc);
        edges = 4*(0:m.nc)' + 0.5;
        m.R = zeros(m.nc, m.nb);
        for ch = 1:m.nc
            for bn = 1:m.nb
                m.R(ch, bn) = max(0, min(bn, edges(ch+1)) - max(bn-1, edges(ch)));
            end
        end
        m.R = sparse(m.R);
        diameters = exp(m.R*log(bins)./sum(m.R, 2));
        % The software divides each channel by its own counter efficiency
        m.D = m.D0./soft(diameters);
        % Noise-free export values from the model
        y = m.f*(m.D.*(m.R*(m.C.*m.counts)));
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

function write_table(file, rows)
fid = fopen(file, 'w');
check(fid >= 0, 'Cannot write synthetic table.');
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, 'diameter_nm,efficiency%s', newline);
fprintf(fid, ['%.12g,%.12g' newline], rows.');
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
