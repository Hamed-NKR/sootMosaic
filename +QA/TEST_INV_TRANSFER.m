function report = TEST_INV_TRANSFER()
% "TEST_INV_TRANSFER" checks transfer functions and losses on synthetic data.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     report: Case names and pass flags. Any failure raises...
%         ...sootMosaic:QA:InvTransferFailed
% ----------------------------------------------------------------------- %
% Method: Stolzenburg (2018, Eqs. 18, 30, 34, A2-A5); Johnson et al....
%     ...(2018, Eqs. 7, 12-15); Tavakoli and Olfert (2013, Eqs. 4-11);...
%     ...Karlsson and Martinsson (2003, Eqs. 13-14, Table 6).

try
    root = fileparts(fileparts(mfilename('fullpath')));
    config_file = fullfile(root, 'config', 'main_inv', ...
        'main_inv_config.example.json');
    data.scan = struct('dma_aerosol_flow_lpm', 2, ...
        'dma_sheath_flow_lpm', 20, 'dma_excess_flow_lpm', 20, ...
        'dma_temperature_deg_c', 23, 'dma_pressure_kpa', 101.325, ...
        'aac_sample_flow_lpm', 0.3, 'aac_sheath_flow_lpm', 3, ...
        'aac_temperature_deg_c', 23, 'aac_pressure_kpa', 101.325);
    cfg = UTILS.LOAD_MAIN_INV_CONFIG(config_file, data);
    [mu, ~, cc, params] = INV.GAS(296.15, 101325, 20e-9, cfg);
    z20 = params.constants.e_c*cc/(3*pi*mu*20e-9);
    voltage = dma_voltage(cfg, z20);
    tests = {@dma_nondiffusing, @dma_geometry, @dma_diffusion, ...
        @dma_voltage_vector, @dma_flows, @aac_branches, @aac_width_transmission, ...
        @aac_scales, @aac_state, @aac_limited, @tube_losses, ...
        @internal_losses, @cpc_unity, @refusals, @recorded_inputs, ...
        @soot_curve, @soot_loss, @soot_sd, @soot_draw, @soot_refusals, ...
        @table_model};
    names = {'DMA area and log FWHM', 'DMA geometry at each flow ratio', ...
        'DMA diffusion width and independent convolution', ...
        'DMA voltage vector and stacked scalar calls', ...
        'DMA sheath and unequal flows', 'AAC deposition branches', ...
        'AAC width and mobility diffusion', 'AAC scale arguments', ...
        'AAC recorded gas state', 'AAC limited trajectories', ...
        'Tube penetration and leading coefficient', ...
        'Software paths and DMA proxy', 'CPC sourced efficiency bound', ...
        'Input refusals', 'recorded transfer inputs', ...
        'Soot counting efficiency curve and join', ...
        'Soot internal losses and flags', 'Soot diameter-scale prior sd', ...
        'Soot diameter-scale draw', 'Soot efficiency refusals', ...
        'Tabulated counting efficiency'};
    pass = false(size(tests));
    for k = 1:numel(tests)
        tests{k}();
        pass(k) = true;
    end
    report = struct('name', names(:), 'pass', num2cell(pass(:)));
catch err
    error('sootMosaic:QA:InvTransferFailed', '%s (%s)', ...
        err.message, err.identifier);
end

    function dma_nondiffusing()
        z = linspace(0.8, 1.2, 4001);
        [response, meta] = INV.TFER_DMA(z*z20, voltage, 1, cfg, false);
        near(trapz(z, response), meta.beta, 1e-12);
        fn = @(x) INV.TFER_DMA(exp(x)*z20, voltage, 1, cfg, false)-0.5;
        left = fzero(fn, log([0.9, 1]));
        right = fzero(fn, log([1, 1.1]));
        near(right-left, log((1+meta.beta/2)/(1-meta.beta/2)), 1e-10);
        near(meta.sigma_z_ratio, zeros(size(z)), 0);
    end

    function dma_geometry()
        [~, a] = INV.TFER_DMA(z20, voltage, 1, cfg);
        near(a.g_dma, 3.026, 1e-3);
        near([a.xa_ratio, a.xs_ratio, a.ic_difference_ratio], ...
            [0.881161319040852, 0.306010409492049, 0.653011913836782], 2e-12);
        c = cfg;
        c.si.scan.dma_aerosol_flow_lpm = 2.4/60000;
        [~, b] = INV.TFER_DMA(z20, voltage, 1, c);
        near(b.beta, 0.12, 1e-14);
        near(b.g_dma, 3.105853495387849, 2e-11);
        check(b.g_dma > a.g_dma, 'Geometry must change with flow ratio.');
    end

    function dma_diffusion()
        ratios = [0.85, 0.95, 1, 1.05, 1.15];
        [response, meta] = INV.TFER_DMA(ratios*z20, voltage, 1, cfg);
        near(voltage, 163.503159479169, 1e-10);
        near(meta.sigma_z_ratio, sqrt(ratios)*0.0217311900637359, 2e-12);
        independent_response = zeros(size(ratios));
        for j = 1:numel(ratios)
            sig = 0.0217311900637359*sqrt(ratios(j));
            density = @(u) max(0, 1-abs(u-1)/0.1).* ...
                exp(-(ratios(j)-u).^2/(2*sig^2))/(sqrt(2*pi)*sig);
            independent = integral(density, 0.9, 1.1, ...
                'Waypoints', 1, 'AbsTol', 1e-12, 'RelTol', 1e-11);
            independent_response(j) = independent;
            near(response(j), independent, 2e-10);
        end
        population = [1, 2, 4, 2, 1]/10;
        kernel_result = response*population.';
        reference_result = independent_response*population.';
        check(abs(kernel_result/reference_result-1) < 0.01, ...
            'Synthetic kernel row must agree within one percent.');
        check(dma_width(cfg) >= log(1.05/0.95), ...
            'Diffusion cannot narrow the balanced response in this fixture.');
    end

    function dma_voltage_vector()
        volts = voltage*[0.8, 0.9, 1, 1.07, 1.2, 1.5];
        ratios = [0.5, 0.9, 1, 1.1, 2];
        for diffusing = [true, false]
            for charge = [1, 2, 3]
                [response, meta] = INV.TFER_DMA(ratios.'*charge*z20, ...
                    volts, charge, cfg, diffusing);
                check(isequal(size(response), [numel(volts), numel(ratios)]) ...
                    && isequal(size(meta.zstar_m2_v_s), [numel(volts), 1]) ...
                    && isequal(size(meta.sigma_z_ratio), size(response)), ...
                    'Vector voltage must give one row per voltage.');
                stacked = zeros(size(response));
                zstar = zeros(numel(volts), 1);
                sigma = zeros(size(response));
                for j = 1:numel(volts)
                    [one, info] = INV.TFER_DMA(ratios.'*charge*z20, ...
                        volts(j), charge, cfg, diffusing);
                    stacked(j, :) = one(:).';
                    zstar(j) = info.zstar_m2_v_s;
                    sigma(j, :) = info.sigma_z_ratio(:).';
                end
                check(isequaln(response, stacked) && ...
                    isequaln(meta.zstar_m2_v_s, zstar) && ...
                    isequaln(meta.sigma_z_ratio, sigma), ...
                    'Vector voltage must equal stacked scalar calls.');
                check(isequaln(INV.TFER_DMA(ratios.'*charge*z20, volts.', ...
                    charge, cfg, diffusing), response), ...
                    'Column voltage must equal row voltage.');
            end
        end
        % Scalar voltage keeps the shape of zp and the class of the voltage
        grid = z20*[0.9, 1; 1.1, 1.2];
        for diffusing = [true, false]
            [response, meta] = INV.TFER_DMA(grid, voltage, -2, cfg, diffusing);
            check(isequal(size(response), size(grid)) && ...
                isequal(size(meta.sigma_z_ratio), size(grid)) && ...
                isscalar(meta.zstar_m2_v_s) && isa(response, 'double') && ...
                isa(meta.zstar_m2_v_s, 'double'), ...
                'Scalar voltage must keep the shape of zp.');
            sigma_class = 'double';
            if diffusing, sigma_class = 'single'; end
            [response_s, meta_s] = INV.TFER_DMA(grid, single(voltage), -2, ...
                cfg, diffusing);
            check(isa(response_s, 'single') && ...
                isa(meta_s.zstar_m2_v_s, 'single') && ...
                isequal(size(response_s), size(grid)) && ...
                isa(meta_s.sigma_z_ratio, sigma_class), ...
                'Single voltage must give single results.');
            pair = voltage*[1, 1.1];
            [rows, rows_meta] = INV.TFER_DMA(grid, pair, -2, cfg, diffusing);
            for j = 1:2
                one = INV.TFER_DMA(grid, pair(j), -2, cfg, diffusing);
                check(isequaln(rows(j, :), one(:).') && ...
                    isequal(size(rows_meta.sigma_z_ratio), [2, numel(grid)]), ...
                    'Columns must follow the elements of zp.');
            end
        end
        expect(@() INV.TFER_DMA(z20, realmin*eps, 1, cfg, false), ...
            'TFER_DMA:NumericRange', 'range');
        expect(@() INV.TFER_DMA(z20, [voltage, voltage; voltage, voltage], ...
            1, cfg), 'TFER_DMA:InvalidInput', 'voltage');
        expect(@() INV.TFER_DMA(z20, zeros(1, 0), 1, cfg), ...
            'TFER_DMA:InvalidInput', 'voltage');
        expect(@() INV.TFER_DMA(z20, [voltage, -voltage], 1, cfg), ...
            'TFER_DMA:InvalidInput', 'voltage');
    end

    function dma_flows()
        recorded = data;
        recorded.scan.dma_aerosol_flow_lpm = 0.3;
        recorded.scan.dma_sheath_flow_lpm = 2.5;
        recorded.scan.dma_excess_flow_lpm = 2.5;
        a = UTILS.LOAD_MAIN_INV_CONFIG(config_file, recorded);
        recorded.scan.dma_sheath_flow_lpm = 7;
        recorded.scan.dma_excess_flow_lpm = 7;
        b = UTILS.LOAD_MAIN_INV_CONFIG(config_file, recorded);
        check(dma_width(a) > dma_width(b), ...
            'Sheath flow must narrow the response.');
        recorded.scan.dma_sheath_flow_lpm = 3;
        recorded.scan.dma_excess_flow_lpm = 3.05;
        a = UTILS.LOAD_MAIN_INV_CONFIG(config_file, recorded);
        near(a.scan.dma_excess_flow_lpm, 3.05, 0);
        v = dma_voltage(a, z20);
        z = linspace(0.8, 1.2, 4841);
        [response, meta] = INV.TFER_DMA(z*z20, v, 1, a, false);
        near(meta.delta, -1/11, 1e-13);
        near(max(response), 5/6, 1e-13);
        near(trapz(z, response), meta.beta*(1+meta.delta), 1e-12);
    end

    function aac_branches()
        [~, detail] = INV.PENETRATION(50e-9, 296.15, 101325, ...
            0.3/60000, cfg, 'tube', 1);
        len = 0.007*(0.3/60000)/detail.diffusivity_m2_s;
        [at_join, detail] = INV.PENETRATION(50e-9, 296.15, 101325, ...
            0.3/60000, cfg, 'tube', len);
        near(detail.lower_branch, 0.8262, 5e-5);
        near(detail.upper_branch, 0.8246, 5e-5);
        check(abs(detail.lower_branch-detail.upper_branch) < 0.002, ...
            'Published branch gap tolerance is 0.002 without smoothing.');
        near(detail.delta_dep, 0.007, 2e-18);
        near(at_join, detail.upper_branch, 0.002);
        above = INV.PENETRATION(50e-9, 296.15, 101325, ...
            0.3/60000, cfg, 'tube', len*(1+1e-8));
        near(above, detail.upper_branch, 2e-9);
        below = INV.PENETRATION(50e-9, 296.15, 101325, ...
            0.3/60000, cfg, 'tube', len*(1-1e-8));
        near(below, detail.lower_branch, 2e-9);
    end

    function aac_width_transmission()
        diameters = [100, 500]*1e-9;
        expected = [0.503294457001331, 0.577461419269024];
        for j = 1:2
            tau = relaxation(diameters(j), 296.15, 101325);
            [response, meta] = INV.TFER_AAC(tau, diameters(j), ...
                50e-9, cfg, 'synthetic width');
            near(meta.width_factor, expected(j), 2e-14);
            near(meta.diffusional, 0.658, 0.001);
            near(meta.transmission, 0.526, 0.001);
            near(response, meta.height, 2e-14);
            near(meta.width_error_percent, [-12.8; 17.4], 0);
            x = linspace(1-0.1/expected(j), 1+0.1/expected(j), 2001);
            y = INV.TFER_AAC(x*tau, diameters(j), 50e-9, cfg, 'area');
            near(trapz(x, y), 0.1*meta.transmission, 1e-12);
        end
        tau = relaxation(100e-9, 296.15, 101325);
        [~, a] = INV.TFER_AAC(tau, 100e-9, 20e-9, cfg, 'dm 20');
        [~, b] = INV.TFER_AAC(tau, 100e-9, 50e-9, cfg, 'dm 50');
        near(a.diffusivity_m2_s, 1.378300209822590e-8, 2e-20);
        near(b.diffusivity_m2_s, 2.383598029701685e-9, 2e-21);
        check(a.transmission < b.transmission, 'Diffusion must use dm.');
        near(a.width_factor, b.width_factor, 0);
    end

    function aac_scales()
        tau = relaxation(100e-9, 296.15, 101325);
        x = [0.9, 1, 1.1]*tau;
        [a, ma] = INV.TFER_AAC(x, 100e-9, 50e-9, cfg, 'scales');
        [b, mb] = INV.TFER_AAC(x, 100e-9, 50e-9, cfg, 'scales', 1, 1);
        check(isequal(a, b) && isequal(ma, mb), 'Unit scales must be exact.');
        [peak_value, wide] = INV.TFER_AAC(tau, 100e-9, 50e-9, ...
            cfg, 'width draw', 1, 1.1);
        near(wide.width_factor, 1.1*ma.width_factor, 1e-14);
        near(peak_value, 1.1*ma.height, 1e-14);
        scaled_tau = relaxation(110e-9, 296.15, 101325);
        [peak, shifted] = INV.TFER_AAC(scaled_tau, 100e-9, 50e-9, ...
            cfg, 'sizing draw', 1.1, 1);
        near(shifted.tau_set_s, scaled_tau, 1e-20);
        near(peak, shifted.height, 1e-14);
        near(shifted.transmission, ma.transmission, 0);
    end

    function aac_state()
        c = cfg;
        c.si.scan.aac_temperature_deg_c = 310;
        c.si.scan.aac_pressure_kpa = 90000;
        tau = relaxation(100e-9, 310, 90000);
        [peak, meta] = INV.TFER_AAC(tau, 100e-9, 50e-9, c, 'warm row');
        near(peak, meta.height, 1e-14);
        near(meta.temperature_k, 310, 0);
        near(meta.pressure_pa, 90000, 0);
        [~, expected] = INV.PENETRATION(50e-9, 310, 90000, ...
            0.3/60000, c, 'aac');
        near(meta.diffusivity_m2_s, expected.diffusivity_m2_s, 0);
        c.si.scan.aac_pressure_kpa = [];
        expect(@() INV.TFER_AAC(tau, 100e-9, 50e-9, c, 'missing step'), ...
            'TFER_AAC:MissingInput', 'missing step');
        c = cfg;
        index = strcmp({c.reading.path}, 'scan.aac_pressure_kpa');
        c.reading(index).source = 'config';
        expect(@() INV.TFER_AAC(tau, 100e-9, 50e-9, c, 'unlogged step'), ...
            'TFER_AAC:MissingRecordedInput', 'scan.aac_pressure_kpa');
    end

    function aac_limited()
        c = cfg;
        c.transfer.aac.model = 'tavakoli2013_limited_trajectory';
        tau = relaxation(100e-9, 296.15, 101325);
        x = [0.5, 0.95, 1, 1.05, 1.5];
        response = INV.TFER_AAC(x*tau, 100e-9, 50e-9, c, 'trajectories');
        r1sq = 0.056^2;
        r2sq = 0.060^2;
        growth = exp(4*(r2sq-r1sq)/(1.1*(0.056+0.060)^2)*x);
        radius_ratio = r1sq/r2sq;
        flow_ratio = 0.1;
        % Evaluating Tavakoli and Olfert (2013, Eqs. 9 and 11, p. 919)
        f1 = ((1+flow_ratio) - ...
            (1+flow_ratio-flow_ratio*(1-radius_ratio))./growth) / ...
            (flow_ratio*(1-radius_ratio)) - 1/flow_ratio;
        f2 = (1+flow_ratio)/flow_ratio * ...
            (1-(1-1./growth)/(1-radius_ratio));
        % Taking the limiting fraction with balanced flows, f3 = 1
        near(response, max(0, min(1, min(f1, f2))), 1e-13);
        unit = INV.TFER_AAC(x*tau, 100e-9, 50e-9, c, 'trajectories', 1, 1);
        check(isequal(response, unit), 'Limited-trajectory unit scales.');
        % Support where f1 and f2 reach zero, about 0.8998847 and 1.1004363...
            % ...and not 1 -/+ 0.1. At 1.1002, rho = 1100.2 kg/m3 with...
            % ...dm = da = 100 nm, the response is about 0.0022029
        rate = 4*(r2sq-r1sq)/(1.1*(0.056+0.060)^2);
        low = log((1+flow_ratio-flow_ratio*(1-radius_ratio))/ ...
            (flow_ratio+radius_ratio))/rate;
        high = -log(radius_ratio)/rate;
        near([low, high], [0.8998847, 1.1004363], 1e-7);
        [edge_value, meta] = INV.TFER_AAC(1.1002*tau, 100e-9, 50e-9, c, ...
            'support');
        near(meta.support_ratio, [low, high], 1e-12);
        stretch = exp(rate*1.1002);
        expected = (1+flow_ratio)/flow_ratio* ...
            (1-(1-1/stretch)/(1-radius_ratio));
        near(edge_value, expected, 1e-13);
        near(edge_value, 0.0022029, 1e-7);
        outside = INV.TFER_AAC([low, high].*[1-1e-9, 1+1e-9]*tau, 100e-9, ...
            50e-9, c, 'support');
        inside = INV.TFER_AAC([low, high].*[1+1e-6, 1-1e-6]*tau, 100e-9, ...
            50e-9, c, 'support');
        check(all(outside == 0) && all(inside > 0), 'Support ends.');
        % The width scale stretches the support about one
        [~, wide] = INV.TFER_AAC(tau, 100e-9, 50e-9, c, 'support', 1, 2);
        near(wide.support_ratio, 1+([low, high]-1)/2, 1e-12);
        % The default model ends at 1 -/+ beta over the width factor
        [~, fit] = INV.TFER_AAC(tau, 100e-9, 50e-9, cfg, 'support');
        near(fit.support_ratio, 1+[-1, 1]*0.1/fit.width_factor, 1e-15);
    end

    function tube_losses()
        [eta, meta] = INV.PENETRATION([20, 50]*1e-9, 296.15, ...
            101325, 0.5/60000, cfg, 'tube', 1.88);
        near(eta, [0.895, 0.965], 0.001);
        near(eta, [0.894921626131680, 0.965692806824127], 2e-13);
        exact_leading = 8*0.749/7.312;
        near(exact_leading, 0.8195, 5e-5);
        near(meta.graetz_leading_coefficient_ratio, exact_leading, 0.001);
        len = 0.8*(0.5/60000)/meta.diffusivity_m2_s(1);
        asymptotic = INV.PENETRATION(20e-9, 296.15, 101325, ...
            0.5/60000, cfg, 'tube', len);
        near(asymptotic*exp(11.5*0.8), exact_leading, 0.001);
        near(INV.PENETRATION([20, 50]*1e-9, 296.15, 101325, ...
            0.5/60000, cfg, 'tube', 0), [1, 1], 0);
    end

    function internal_losses()
        d = [20, 50, 100]*1e-9;
        [software, meta] = INV.PENETRATION(d, 296.15, 101325, ...
            0.3/60000, cfg, 'software');
        expected = [0.425807282439650, 0.769616110385197, ...
            0.891741466011662];
        near(software, expected, 2e-13);
        near(meta.length_m, [9.1, 2.1, 1.51, 0.33, 0.25], 0);
        ref = zeros(3, 5);
        diffusivity = [1.378300209822590e-8; ...
            2.383598029701685e-9; 6.813809258593193e-10];
        for j = 1:5
            ref(:, j) = ...
                reference_tube(diffusivity*meta.length_m(j)/(0.3/60000));
        end
        near(meta.components, ref, 2e-13);
        internal = INV.PENETRATION(d, 296.15, 101325, ...
            0.3/60000, cfg, 'internal');
        near(internal, prod(ref(:, 2:5), 2).', 2e-13);
        [proxy, detail] = INV.PENETRATION(d, 296.15, 101325, ...
            0.3/60000, cfg, 'dma_proxy');
        near(proxy, [0.666046375093707, 0.871403064199928, ...
            0.930923130192840], 2e-13);
        near(proxy, (0.98*reference_tube( ...
            diffusivity*7.1/(0.3/60000))).', 2e-13);
        check(detail.dma_proxy && contains(detail.provenance, 'proxy'), ...
            'DMA loss must identify the cylindrical proxy.');
        check(strcmp(detail.endpoint, 'counter inlet'), ...
            'Penetration endpoint.');
    end

    function cpc_unity()
        d = [14, 20, 50, 100]*1e-9;
        expect(@() INV.CPC_EFF(d, cfg), ...
            'CPC_EFF:UncharacterizedEfficiency', 'sourced bound');
        folder = tempname; mkdir(folder);
        cleanup = onCleanup(@() rmdir(folder, 's'));
        raw = struct('extends', config_file);
        raw.cpc.unity_bound_min_diameter_nm = 14;
        raw.cpc.unity_bound_max_deficit = 0.02;
        raw.cpc.unity_bound_citation = 'Synthetic efficiency bound for QA only';
        file = fullfile(folder, 'bound.json');
        write_config(file, raw);
        c = UTILS.LOAD_MAIN_INV_CONFIG(file, data);
        [eta, meta] = INV.CPC_EFF(d, c);
        near(eta, ones(size(d)), 0);
        check(meta.approximation && meta.margin_quantified, 'Bound must be reported.');
        near(meta.unity_margin_ratio, 0.02, 0);
        near(meta.start_m, 14e-9, 1e-23);
        check(strcmp(meta.citation, raw.cpc.unity_bound_citation), 'Bound source.');
        expect(@() INV.CPC_EFF(13e-9, c), ...
            'CPC_EFF:UncharacterizedEfficiency', 'sourced bound');
        keys = {'unity_bound_min_diameter_nm', 'unity_bound_max_deficit', ...
            'unity_bound_citation'};
        for j = 1:numel(keys)
            missing = raw;
            missing.cpc = rmfield(missing.cpc, keys{j});
            write_config(file, missing);
            c = UTILS.LOAD_MAIN_INV_CONFIG(file, data);
            expect(@() INV.CPC_EFF(d, c), ...
                'CPC_EFF:UncharacterizedEfficiency', 'sourced bound');
        end
    end

    function [c, folder] = soot_cfg(edit_raw, edit_data, measured)
        % Loading the example through a JSON overlay in a temporary folder.
        % A synthetic fixture is declared to the loader, measured runs are not
        if nargin < 3, measured = false; end
        folder = tempname; mkdir(folder);
        raw = struct('extends', config_file);
        raw.cpc.efficiency_model = 'soot_fit';
        raw.cpc.unity_bound_max_deficit = 0.10;
        raw.cpc.unity_bound_citation = 'Synthetic deficit bound for QA only';
        raw.cpc.internal_equivalent_length_m = 0.25;
        d = data;
        d.scan.counting_flow_lpm = 0.3;
        d.scan.cpc_detector_mode = '2nm';
        d.scan.aerosol_material_class = 'low_organic_carbon_soot';
        if nargin > 0 && ~isempty(edit_raw), raw = edit_raw(raw); end
        if nargin > 1 && ~isempty(edit_data), d = edit_data(d); end
        write_config(fullfile(folder, 'soot.json'), raw);
        c = UTILS.LOAD_MAIN_INV_CONFIG(fullfile(folder, 'soot.json'), d, ...
            struct(), struct('TestFixture', ~measured));
        rmdir(folder, 's');
    end

    function modes = example_modes()
        raw = jsondecode(fileread(config_file));
        modes = raw.cpc.soot_fit.mode_sets;
    end

    function soot_curve()
        % Eq. 1 against the printed cut points of Weber et al. (2023)
        cases = [0.92, 1.2, 5.9, 3.2, 8.0, 19.0; 0.93, 1.4, 5.9, 3.6, 8.7, 19.7; ...
            1.0, 2, 0.1, 4.1, 4.6, 12.3];
        for j = 1:size(cases, 1)
            p = cases(j, :);
            near([eq1_quantile(p(1), p(2), p(3), p(4), 0.5), ...
                eq1_quantile(p(1), p(2), p(3), p(4), 0.9)], p(5:6), 0.15);
        end
        near(eq1_quantile(0.92, 1.2, 5.9, 3.2, 0.5), 7.881, 5e-4);
        near(eq1_quantile(0.93, 1.4, 5.9, 3.6, 0.9), 19.657, 5e-4);
        % The adopted entries at the central scale of each mode
        c = soot_cfg();
        e2 = c.cpc.soot_fit.mode_sets{1};
        e7 = c.cpc.soot_fit.mode_sets{2};
        d50 = eq1_quantile(1, e2.eq1_b_1, e2.eq1_d1_nm, e2.eq1_d2_nm, 0.5);
        d90 = eq1_quantile(1, e2.eq1_b_1, e2.eq1_d1_nm, e2.eq1_d2_nm, 0.9);
        near([d50, d90], [8.8512, 17.1747], 1e-3);
        near([e2.diameter_scale_mode_1*[d50, d90], ...
            e7.diameter_scale_mode_1*[d50, d90]], ...
            [4.5286, 8.7871, 14.409, 27.959], 1e-3);
        % The activation reported by CPC_EFF is the joined Eq. 1 curve
        d = [5, 8, 14, 20, 29, 30, 60]*1e-9;
        [~, info] = INV.CPC_EFF(d, c);
        s = info.diameter_scale_1;
        near(s, e2.diameter_scale_mode_1, 0);
        a = @(x) max(0, 1 - e2.eq1_b_1./(1 + exp((x/s - e2.eq1_d1_nm)/e2.eq1_d2_nm)));
        expected = a(d*1e9)./a(30);
        expected(d >= 30e-9) = 1;
        near(info.activation, expected, 1e-12);
        % Continuity at the join and monotone bounded efficiency
        sets = {'none', 'rising_above_join', 'falling_from_join'};
        rng(7, 'twister');
        for mode = {'2nm', '7nm'}
            em = c.cpc.soot_fit.mode_sets{strcmp(cellfun(@(x) x.detector_mode, ...
                c.cpc.soot_fit.mode_sets, 'UniformOutput', false), mode{1}) };
            scales = [em.diameter_scale_min_1, em.diameter_scale_mode_1, ...
                em.diameter_scale_max_1, em.diameter_scale_min_1 + ...
                rand(1, 20)*(em.diameter_scale_max_1 - em.diameter_scale_min_1)];
            for ik = 1:numel(sets)
                cp = soot_cfg(@(r) set_nested(r, {'cpc', 'deficit_profile'}, ...
                    sets{ik}), @(x) set_nested(x, {'scan', 'cpc_detector_mode'}, ...
                    mode{1}));
                join = em.join_diameter_nm*1e-9;
                for s_value = scales
                    for g = [1, 0.9]
                        draw_k = struct('cpc_diameter_scale_1', ...
                            s_value/em.diameter_scale_mode_1, 'cpc_scale_1', g);
                        below = INV.CPC_EFF(join*(1 - 1e-12), cp, draw_k);
                        at = INV.CPC_EFF(join, cp, draw_k);
                        check(abs(below/at - 1) < 1e-9, 'Curve continuity at the join.');
                    end
                end
            end
        end
        grid_d = logspace(0, 3, 2000)*1e-9;
        for s_value = [e2.diameter_scale_min_1, e2.diameter_scale_max_1]
            eta = INV.CPC_EFF(grid_d, c, struct('cpc_diameter_scale_1', ...
                s_value/e2.diameter_scale_mode_1));
            check(all(diff(eta) >= -1e-14) && all(eta >= 0 & eta <= 1), ...
                'Efficiency must rise within zero and one.');
        end
        % A join well below the activation tail is refused
        modes = example_modes();
        modes(1).join_diameter_nm = 20;
        c = soot_cfg(@(r) set_nested(r, {'cpc', 'soot_fit', 'mode_sets'}, modes));
        expect(@() INV.CPC_EFF(d, c), 'CPC_EFF:JoinStep', '');
    end

    function soot_loss()
        c = soot_cfg();
        d = [10, 14, 20, 30, 40, 100]*1e-9;
        [eta, info] = INV.CPC_EFF(d, c);
        sc = c.si.scan;
        p = INV.PENETRATION(d, sc.dma_temperature_deg_c, ...
            sc.dma_pressure_kpa, sc.counting_flow_lpm, c, 'tube', 0.25);
        near(info.internal_penetration, p, 1e-14);
        above = d >= 30e-9;
        near(eta(above), p(above), 1e-12);
        check(~info.internal_loss_flag && ~info.approximation && ...
            info.provisional_cpc_curve, 'Soot_fit info flags.');
        check(all(info.extrapolated == (d < info.diameter_scale_1*4.25e-9)), ...
            'Extrapolation flag.');
        check(strcmp(info.detector_mode, '2nm') && ...
            info.unity_margin_ratio == 0.10 && info.deficit_bound == 0.10, ...
            'Mode and deficit in info.');
        zero = soot_cfg(@(r) set_nested(r, {'cpc', 'internal_equivalent_length_m'}, 0));
        [eta0, info0] = INV.CPC_EFF(d, zero);
        near(eta0, info0.activation, 0);
        check(info0.internal_loss_flag, 'Zero length must set the flag.');
        % Unity and table models never read the key
        unity = soot_cfg(@(r) set_nested(set_nested(set_nested(set_nested(r, ...
            {'cpc', 'efficiency_model'}, 'unity'), ...
            {'cpc', 'unity_bound_min_diameter_nm'}, 1), ...
            {'cpc', 'unity_bound_max_deficit'}, 0.02), ...
            {'cpc', 'internal_equivalent_length_m'}, NaN));
        check(isempty(unity.cpc.internal_equivalent_length_m), 'Key stays empty.');
        near(INV.CPC_EFF(d, unity), ones(size(d)), 0);
    end

    function soot_sd()
        c = soot_cfg();
        e = c.cpc.soot_fit.mode_sets{1};
        d = [14, 20, 25, 30, 40]*1e-9;
        [eta, info] = INV.CPC_EFF(d, c);
        near(info.eta_sd(1), 0.036965, 5e-4);
        near(info.eta_sd(2), 0.00802, 3e-4);
        near(info.eta_sd(4:5), [0, 0], 0);
        % Monte Carlo over the triangular prior with fixed seed
        rng(11, 'twister');
        n = 1e5;
        u = rand(n, 1);
        cut = (e.diameter_scale_mode_1 - e.diameter_scale_min_1)/ ...
            (e.diameter_scale_max_1 - e.diameter_scale_min_1);
        s = zeros(n, 1);
        lo = u < cut;
        range = e.diameter_scale_max_1 - e.diameter_scale_min_1;
        s(lo) = e.diameter_scale_min_1 + sqrt(u(lo)*range* ...
            (e.diameter_scale_mode_1 - e.diameter_scale_min_1));
        s(~lo) = e.diameter_scale_max_1 - sqrt((1 - u(~lo))*range* ...
            (e.diameter_scale_max_1 - e.diameter_scale_mode_1));
        sd = zeros(1, 3);
        act = @(x) max(0, 1 - e.eq1_b_1./(1 + exp((x - e.eq1_d1_nm)/e.eq1_d2_nm)));
        for j = 1:3
            values = info.internal_penetration(j)*act(d(j)*1e9./s)./ ...
                act(e.join_diameter_nm./s);
            sd(j) = std(values, 1);
        end
        near(sd, info.eta_sd(1:3), 1e-3);
        check(all(eta > 0), 'Positive efficiency.');
    end

    function soot_draw()
        c = soot_cfg();
        e = c.cpc.soot_fit.mode_sets{1};
        d = 20e-9;
        [~, info] = INV.CPC_EFF(d, c);
        near(info.diameter_scale_1, e.diameter_scale_mode_1, 0);
        ratio = e.diameter_scale_max_1/e.diameter_scale_mode_1;
        [~, info] = INV.CPC_EFF(d, c, struct('cpc_diameter_scale_1', ratio));
        near(info.diameter_scale_1, e.diameter_scale_max_1, 1e-12);
        [~, info] = INV.CPC_EFF(d, c, struct('cpc_diameter_scale_1', ...
            e.diameter_scale_min_1/e.diameter_scale_mode_1));
        near(info.diameter_scale_1, e.diameter_scale_min_1, 1e-12);
        bad = {1.01*ratio, 0.99*e.diameter_scale_min_1/e.diameter_scale_mode_1, ...
            NaN, Inf, -1, 0, [1 2]};
        for ik = 1:numel(bad)
            expect(@() INV.CPC_EFF(d, c, struct('cpc_diameter_scale_1', bad{ik})), ...
                'CPC_EFF:EfficiencyDraw', '');
        end
        expect(@() INV.CPC_EFF(d, c, 1), 'CPC_EFF:InvalidDraw', '');
        % The amplitude draw acts at every diameter, inside the bound only
        wide = [10, 20, 30, 60]*1e-9;
        [eta_1, info_1] = INV.CPC_EFF(wide, c);
        [eta_9, info_9] = INV.CPC_EFF(wide, c, struct('cpc_scale_1', 0.9));
        near(eta_9, 0.9*eta_1, 1e-14);
        near(info_9.eta_sd, 0.9*info_1.eta_sd, 1e-14);
        near(info_9.amplitude_1, 0.9, 0);
        for ik = 1:numel({0.89, 1.01, NaN, Inf, -1, [1 1]})
            values = {0.89, 1.01, NaN, Inf, -1, [1 1]};
            expect(@() INV.CPC_EFF(d, c, struct('cpc_scale_1', values{ik})), ...
                'CPC_EFF:EfficiencyDraw', '');
        end
        % Unity ignores both draw fields
        unity = soot_cfg(@(r) set_nested(set_nested(set_nested(r, ...
            {'cpc', 'efficiency_model'}, 'unity'), ...
            {'cpc', 'unity_bound_min_diameter_nm'}, 1), ...
            {'cpc', 'internal_equivalent_length_m'}, NaN));
        near(INV.CPC_EFF(wide, unity, struct('cpc_scale_1', 0.9)), ones(size(wide)), 0);
    end

    function soot_refusals()
        d = [14, 20, 40]*1e-9;
        edit = @(path, value) @(r) set_nested(r, path, value);
        id = 'CPC_EFF:';
        expect(@() INV.CPC_EFF(d, soot_cfg(edit({'cpc', 'efficiency_model'}, 'power'))), ...
            [id 'InvalidModel'], '');
        expect(@() INV.CPC_EFF(d, soot_cfg(edit({'cpc', 'efficiency_file'}, 'x.csv'))), ...
            [id 'InvalidModel'], '');
        for mode = {'Custom', '2NM', '2 nm'}
            c = soot_cfg([], @(x) set_nested(x, {'scan', 'cpc_detector_mode'}, mode{1}));
            expect(@() INV.CPC_EFF(d, c), [id 'UnknownDetectorMode'], '');
        end
        c = soot_cfg([], @(x) rmfield_scan(x, 'cpc_detector_mode'));
        expect(@() INV.CPC_EFF(d, c), [id 'UnrecordedDetectorMode'], '');
        modes = example_modes();
        invalid = {'eq1_b_1', 0; 'eq1_d2_nm', 0; 'reference_seed_d50_nm', 0; ...
            'sibling_seed_d50_nm', 0; 'diameter_scale_min_1', 0.6; ...
            'diameter_scale_max_1', 0.4; 'join_diameter_nm', 0};
        for ik = 1:size(invalid, 1)
            m = modes;
            m(1).(invalid{ik, 1}) = invalid{ik, 2};
            c = soot_cfg(edit({'cpc', 'soot_fit', 'mode_sets'}, m));
            expect(@() INV.CPC_EFF(d, c), [id 'InvalidParameters'], '');
        end
        c = soot_cfg(edit({'cpc', 'soot_fit', 'join_tolerance_1'}, 0));
        expect(@() INV.CPC_EFF(d, c), [id 'InvalidParameters'], '');
        % Nonfinite entry values never pass the loader
        for name = {'eq1_d1_nm', 'reference_seed_d50_nm'}
            raw = struct('extends', config_file);
            raw.cpc.soot_fit.mode_sets = modes;
            text = regexprep(jsonencode(raw), ['(?<="' name{1} '":)[^,}]*'], ...
                '1e999', 'once');
            folder = tempname; mkdir(folder);
            fid = fopen(fullfile(folder, 'bad.json'), 'wb');
            fwrite(fid, text, 'char');
            fclose(fid);
            dd = data;
            caught = '';
            try
                UTILS.LOAD_MAIN_INV_CONFIG(fullfile(folder, 'bad.json'), dd);
            catch err
                caught = err.identifier;
            end
            rmdir(folder, 's');
            check(startsWith(caught, 'sootMosaic:'), 'Nonfinite entry must not load.');
        end
        m = modes;
        m(1).diameter_scale_mode_1 = 0.5217;
        c = soot_cfg(edit({'cpc', 'soot_fit', 'mode_sets'}, m));
        expect(@() INV.CPC_EFF(d, c), [id 'ScaleMismatch'], '');
        c = soot_cfg([], @(x) rmfield_scan(x, 'aerosol_material_class'));
        expect(@() INV.CPC_EFF(d, c), [id 'MaterialOutsideCondition'], '');
        c = soot_cfg([], @(x) set_nested(x, {'scan', 'aerosol_material_class'}, 'organic_rich'));
        expect(@() INV.CPC_EFF(d, c), [id 'MaterialOutsideCondition'], '');
        c = soot_cfg(edit({'cpc', 'unity_bound_max_deficit'}, NaN));
        expect(@() INV.CPC_EFF(d, c), [id 'UncharacterizedEfficiency'], '');
        c = soot_cfg(edit({'cpc', 'unity_bound_citation'}, NaN));
        expect(@() INV.CPC_EFF(d, c), [id 'UncharacterizedEfficiency'], '');
        % Deficit profiles
        c = soot_cfg(edit({'cpc', 'deficit_profile'}, 'sideways'));
        expect(@() INV.CPC_EFF(d, c), [id 'InvalidModel'], '');
        r15 = @(r) set_nested(set_nested(r, {'cpc', 'deficit_profile'}, ...
            'rising_above_join'), {'cpc', 'unity_bound_max_deficit'}, NaN);
        expect(@() INV.CPC_EFF(d, soot_cfg(r15)), [id 'InvalidModel'], '');
        % A run is measured unless the loader was told it reads a fixture, with
        % or without a time stamp, and then needs loss and gas state
        for stamped = [false, true]
            data_edit = @(x) x;
            if stamped
                data_edit = @(x) set_nested(x, {'scan', 'timestamp'}, ...
                    '01/03/2024 12:00:00');
            end
            c = soot_cfg(edit({'cpc', 'internal_equivalent_length_m'}, NaN), ...
                data_edit, true);
            expect(@() INV.CPC_EFF(d, c), [id 'UnrecordedInternalLoss'], '');
            c = soot_cfg(edit({'cpc', 'internal_equivalent_length_m'}, 0), ...
                data_edit, true);
            [~, info] = INV.CPC_EFF(d, c);
            check(info.internal_loss_flag, 'Zero length is accepted and flagged.');
            c = soot_cfg([], @(x) set_nested(data_edit(x), ...
                {'scan', 'dma_pressure_kpa'}, 70), true);
            expect(@() INV.CPC_EFF(d, c), [id 'OperatingCondition'], '');
            c = soot_cfg([], @(x) set_nested(data_edit(x), ...
                {'scan', 'dma_temperature_deg_c'}, 40), true);
            expect(@() INV.CPC_EFF(d, c), [id 'OperatingCondition'], '');
            c = soot_cfg([], @(x) set_nested(data_edit(x), ...
                {'scan', 'dma_pressure_kpa'}, 99), true);
            INV.CPC_EFF(d, c);
        end
        % The same cases under a declared fixture load and run
        c = soot_cfg(edit({'cpc', 'internal_equivalent_length_m'}, NaN));
        [~, info] = INV.CPC_EFF(d, c);
        check(info.internal_loss_flag, 'A fixture without a length is flagged.');
        c = soot_cfg([], @(x) set_nested(x, {'scan', 'dma_pressure_kpa'}, 70));
        INV.CPC_EFF(d, c);
        % Diameters
        c = soot_cfg();
        for bad = {0, -1e-9, NaN, Inf}
            expect(@() INV.CPC_EFF(bad{1}, c), [id 'OutsideRange'], '');
        end
        % An empty request checks the configuration and the draw alone
        [eta, info] = INV.CPC_EFF(zeros(0, 1), c);
        check(isempty(eta) && isempty(info.activation) && ...
            isempty(info.eta_sd) && isempty(info.extrapolated) && ...
            strcmp(info.model, 'soot_fit'), 'Empty efficiency diagnostics.');
        expect(@() INV.CPC_EFF(zeros(0, 1), c, struct('cpc_scale_1', 0.5)), ...
            [id 'EfficiencyDraw'], '');
        c = soot_cfg([], @(x) set_nested(x, {'scan', 'dma_pressure_kpa'}, 70), true);
        expect(@() INV.CPC_EFF(zeros(0, 1), c), [id 'OperatingCondition'], '');
        % Empty and nonempty requests run the same internal-loss checks:...
            % ...counting flow, internal length, penetration model and...
            % ...coefficients, gas model and gas state
        paired = {{'si', 'scan', 'counting_flow_lpm'}, 0, 'InvalidInput'; ...
            {'si', 'cpc', 'internal_equivalent_length_m'}, -1, 'InvalidLength'; ...
            {'penetration', 'model'}, 'other', 'InvalidModel'; ...
            {'si', 'transfer', 'aac', 'deposition_upper_weights'}, [1, 2], ...
            'InvalidCoefficients'; ...
            {'model', 'slip_correction'}, 'other', 'InvalidGasState'; ...
            {'si', 'scan', 'dma_temperature_deg_c'}, -5, 'InvalidGasState'};
        for ik = 1:size(paired, 1)
            c = set_nested(soot_cfg(), paired{ik, 1}, paired{ik, 2});
            for request = {zeros(0, 1), 100e-9}
                expect(@() INV.CPC_EFF(request{1}, c), ...
                    ['PENETRATION:' paired{ik, 3}], '');
            end
        end
        % A zero length applies no internal loss, so no flow is needed
        c = set_nested(set_nested(soot_cfg(), ...
            {'si', 'cpc', 'internal_equivalent_length_m'}, 0), ...
            {'si', 'scan', 'counting_flow_lpm'}, 0);
        [~, info] = INV.CPC_EFF(zeros(0, 1), c);
        check(info.internal_loss_flag && isempty(info.internal_penetration), ...
            'Empty request with zero length.');
        [~, info] = INV.CPC_EFF(100e-9, c);
        check(info.internal_loss_flag && info.internal_penetration == 1, ...
            'Nonempty request with zero length.');
    end

    function table_model()
        folder = tempname; mkdir(folder);
        guard = onCleanup(@() rmdir(folder, 's'));
        file = fullfile(folder, 'table.csv');
        write_table(file, [5, 0.2; 10, 0.6; 20, 0.9; 50, 1]);
        digest = UTILS.FILE_SHA256(file);
        tbl = @(f, h) @(r) set_nested(set_nested(set_nested(r, {'cpc', 'efficiency_model'}, ...
            'table'), {'cpc', 'efficiency_file'}, f), {'cpc', 'efficiency_file_sha256'}, h);
        c = soot_cfg(tbl(file, digest));
        d = [7, 15, 30]*1e-9;
        [eta, info] = INV.CPC_EFF(d, c);
        expected = interp1(log([5, 10, 20, 50]), [0.2, 0.6, 0.9, 1], log(d*1e9));
        near(eta, expected, 1e-14);
        check(strcmp(info.file_sha256, digest), 'Digest in info.');
        id = 'CPC_EFF:';
        expect(@() INV.CPC_EFF(d, soot_cfg(tbl(file, ['0' digest(2:end)]))), ...
            [id 'DigestMismatch'], '');
        expect(@() INV.CPC_EFF(d, soot_cfg(tbl(fullfile(folder, 'none.csv'), digest))), ...
            [id 'InvalidModel'], '');
        expect(@() INV.CPC_EFF([4, 20]*1e-9, c), [id 'OutsideRange'], '');
        expect(@() INV.CPC_EFF(60e-9, c), [id 'OutsideRange'], '');
        % A grid center at the 50 nm end comes back as 50 + 1 ulp after the...
            % ...nm to m to nm round trip and is read at the end
        ends = [5, 50]*1e-9;
        check(ends(2)*1e9 > 50, 'The round trip lands above the end.');
        near(INV.CPC_EFF(ends, c), [0.2, 1], 1e-14);
        expect(@() INV.CPC_EFF(50*(1+1e-12)*1e-9, c), [id 'OutsideRange'], '');
        expect(@() INV.CPC_EFF(5*(1-1e-12)*1e-9, c), [id 'OutsideRange'], '');
        % Four units in the last place below the 5 nm end are read at the end
        below = (5-4*eps(5))*1e-9;
        check(below*1e9 < 5, 'The request lies below the end.');
        near(INV.CPC_EFF(below, c), 0.2, 1e-15);
        bad = {[5, 0.2; 5, 0.4; 20, 0.9], [0, 0.2; 10, 0.6], [-5, 0.2; 10, 0.6], ...
            [5, 0.2; 10, 1.2], [10, 0.6; 5, 0.2]};
        for ik = 1:numel(bad)
            f = fullfile(folder, sprintf('bad%d.csv', ik));
            write_table(f, bad{ik});
            expect(@() INV.CPC_EFF(d, soot_cfg(tbl(f, UTILS.FILE_SHA256(f)))), ...
                [id 'InvalidTable'], '');
        end
    end

    function recorded_inputs()
        dma = {'dma_aerosol_flow_lpm', 'dma_sheath_flow_lpm', ...
            'dma_excess_flow_lpm', 'dma_temperature_deg_c', 'dma_pressure_kpa'};
        aac = {'aac_sample_flow_lpm', 'aac_sheath_flow_lpm', ...
            'aac_temperature_deg_c', 'aac_pressure_kpa'};
        for group = 1:2
            if group == 1, keys = dma; caller = 'TFER_DMA';
            else, keys = aac; caller = 'TFER_AAC'; end
            for j = 1:numel(keys)
                c = cfg;
                index = strcmp({c.reading.path}, ['scan.' keys{j}]);
                for source = {'config', 'registry'}
                    c.reading(index).source = source{1};
                    expect(@() transfer_call(c, group), ...
                        [caller ':MissingRecordedInput'], ['scan.' keys{j}]);
                end
                c.reading(index) = [];
                expect(@() transfer_call(c, group), ...
                    [caller ':MissingRecordedInput'], ['scan.' keys{j}]);
            end
        end
        campaign.values.scan = rmfield(data.scan, 'dma_excess_flow_lpm');
        keys = fieldnames(campaign.values.scan);
        for j = 1:numel(keys)
            campaign.reasons.scan.(keys{j}) = 'Synthetic recorded scan';
        end
        recorded.scan.dma_excess_flow_lpm = data.scan.dma_excess_flow_lpm;
        c = UTILS.LOAD_MAIN_INV_CONFIG(config_file, recorded, campaign);
        near(transfer_call(c, 1), transfer_call(cfg, 1), 0);
        near(transfer_call(c, 2), transfer_call(cfg, 2), 0);
    end

    function response = transfer_call(c, group)
        if group == 1
            response = INV.TFER_DMA(z20, voltage, 1, c);
        else
            response = INV.TFER_AAC(1e-7, 100e-9, 50e-9, c, 'synthetic source');
        end
    end

    function refusals()
        expect(@() INV.TFER_DMA(z20, voltage, 0, cfg), ...
            'TFER_DMA:InvalidInput', 'charge');
        c = cfg;
        c.si.scan.dma_excess_flow_lpm = 30/60000;
        expect(@() INV.TFER_DMA(z20, voltage, 1, c), ...
            'TFER_DMA:InvalidFlows', 'sample');
        expect(@() INV.PENETRATION(20e-9, 296.15, 101325, ...
            0.3/60000, cfg, 'tube', -1), ...
            'PENETRATION:InvalidLength', 'length');
        expect(@() INV.TFER_AAC(1e-7, 100e-9, 50e-9, ...
            cfg, 'bad scale', 0), ...
            'TFER_AAC:InvalidInput', 'bad scale');
        c = cfg;
        c.transfer.aac.flow_balance = 'unbalanced';
        expect(@() INV.TFER_AAC(1e-7, 100e-9, 50e-9, c, 'unbalanced'), ...
            'TFER_AAC:InvalidFlows', 'balanced');
    end

    function tau = relaxation(d, temp, pressure)
        [viscosity, ~, slip, constants] = INV.GAS(temp, pressure, d, cfg);
        tau = constants.constants.rho_aero_ref_kg_m3*d^2*slip/(18*viscosity);
    end

    function fwhm_ln = dma_width(c)
        v = dma_voltage(c, z20);
        fn = @(x) INV.TFER_DMA(exp(x)*z20, v, 1, c);
        center = fminbnd(@(x) -fn(x), log(0.8), log(1.2));
        half = fn(center)/2;
        left = fzero(@(x) fn(x)-half, [log(0.4), center]);
        right = fzero(@(x) fn(x)-half, [center, log(1.6)]);
        fwhm_ln = right-left;
    end
end

function voltage = dma_voltage(cfg, mobility)
% "dma_voltage" sets the voltage for a chosen centroid mobility.
s = cfg.si.scan;
g = cfg.si.geometry;
voltage = (s.dma_sheath_flow_lpm+s.dma_excess_flow_lpm) * ...
    log(g.dma_outer_radius_m/g.dma_inner_radius_m) / ...
    (4*pi*g.dma_length_m*mobility);
end

function eta = reference_tube(x)
% "reference_tube" evaluates the published branches independently.
eta = 1 - 5.50*x.^(2/3) + 3.77*x + 0.814*x.^(4/3);
mask = x >= 0.007;
eta(mask) = 0.819*exp(-11.5*x(mask)) + ...
    0.0975*exp(-70.1*x(mask)) + 0.0325*exp(-179*x(mask));
end

function q = eq1_quantile(plateau, b, d1, d2, level)
% Diameter at which Eq. 1 of Weber et al. (2023) reaches a given efficiency (nm)
q = d1 + d2*log(b/(plateau - level) - 1);
end

function r = set_nested(r, path, value)
if isscalar(path)
    r.(path{1}) = value;
else
    if ~isfield(r, path{1}), r.(path{1}) = struct(); end
    r.(path{1}) = set_nested(r.(path{1}), path(2:end), value);
end
end

function x = rmfield_scan(x, name)
x.scan = rmfield(x.scan, name);
end

function write_table(file, rows)
fid = fopen(file, 'w');
check(fid >= 0, 'Cannot write synthetic table.');
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, 'diameter_nm,efficiency\n');
fprintf(fid, '%.10g,%.10g\n', rows.');
end

function near(actual, expected, tolerance)
% "near" checks absolute error with an explicit tolerance.
check(isequal(size(actual), size(expected)) && ...
    all(isfinite(actual(:))) && ...
    all(abs(actual(:)-expected(:)) <= tolerance), ...
    'Numeric reference mismatch.');
end

function expect(fn, identifier, fragment)
% "expect" checks a refusal and its diagnostic text.
try
    fn();
catch err
    check(strcmp(err.identifier, ['sootMosaic:' identifier]) && ...
        contains(err.message, fragment), 'Unexpected input refusal.');
    return
end
check(false, 'Expected an input refusal.');
end

function check(condition, message)
% "check" reports a failed synthetic transfer test.
if ~condition, error('sootMosaic:QA:InvTransferFailed', '%s', message); end
end

function write_config(file, raw)
fid = fopen(file, 'w');
check(fid >= 0, 'Cannot write synthetic configuration.');
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, '%s', jsonencode(raw));
end
