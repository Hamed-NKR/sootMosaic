function report = TEST_INV_KERNEL()
% "TEST_INV_KERNEL" checks grids and forward kernels with synthetic inputs.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     report: Named cases and pass flags. Any failure raises...
%         ...sootMosaic:QA:InvKernelFailed. Step fitting uses 200 fixed-seed...
%         ...Poisson realizations; no measured instrument files are read
% ----------------------------------------------------------------------- %
% Method: Sipkens et al. (2020, part I, Sec. 2.2, Eqs. 23 and 28);
%     ...Chen et al. (2024, Eqs. 2, 5, 22-26, 36-39);
%     ...Collins et al. (2002, Eqs. 9-14); grid and impactor rules of...
%     ...config/main_inv/DEFAULTS.md, sections 7 and 12, and the scan...
%     ...clock of its section 5 against counts generated in the test from...
%     ...a transit average integrated numerically. The checks cover...
%     ...grid mechanics and conditional amplitude. Refits of the...
%     ...distribution and regularization with N, GM and GSD posterior...
%     ...comparisons are outside this test.

try
    root = fileparts(fileparts(mfilename('fullpath')));
    file = fullfile(root, 'config', 'main_inv', 'main_inv_config.example.json');
    data.scan = struct('dma_aerosol_flow_lpm', 0.3, ...
        'dma_sheath_flow_lpm', 2.5, 'dma_excess_flow_lpm', 2.5, ...
        'dma_temperature_deg_c', 23, 'dma_pressure_kpa', 101.325, ...
        'aac_temperature_deg_c', 23, 'aac_pressure_kpa', 101.325, ...
        'aac_sample_flow_lpm', 0.3, 'aac_sheath_flow_lpm', 3, ...
        'aac_setpoint_nm', 100, 'aac_speed_rad_s', 362.77443708913876, ...
        'neutralizer_on', true, ...
        'particle_polarity', 'positive', 'delay_s', 0.1, ...
        'delay_adjustment_s', 0, 'bin_time_s', 0.02, ...
        'low_hold_s', 1, 'up_time_s', 120, 'high_hold_s', 2, ...
        'voltage_low_v', 10, 'voltage_high_v', 10000, ...
        'window_min_nm', 14, 'window_max_nm', 960, ...
        'impactor_d50_nm', 1384);
    data.instruments = struct('impactor_nozzle_cm', 0.071, 'impactor_flow_lpm', 0.3);
    data.penetration.tubes = {struct('id', 'synthetic zero external path', ...
        'length_m', 0, 'bore_mm', 4, 'flow_lpm', 0.3)};
    cfg = UTILS.LOAD_MAIN_INV_CONFIG(file, data);
    % The synthetic scans record no tube to the counter
    cfg.dma_scan.split_length_cm = [];
    cfg.dma_scan.tee_length_cm = [];
    % Declaring a synthetic efficiency characterization for these fixtures
    cfg.cpc.unity_bound_citation = 'Synthetic bound for QA only';
    cfg.cpc.unity_bound_max_deficit = 0.02;
    cfg.si.cpc.unity_bound_max_deficit = 0.02;
    cfg.cpc.unity_bound_min_diameter_nm = 1;
    cfg.si.cpc.unity_bound_min_diameter_nm = 1e-9;
    cfg.scan_response.enabled = false;
    imp = struct('d50_m', 1384e-9, 'cut_factor_1', 1, ...
        'sharpness_1', 9, 'rho_kg_m3', 1000);
    draw = struct('charge_e', 1, 'diffusing_1', false);
    old_rng = rng;
    rng_cleanup = onCleanup(@() rng(old_rng));
    old_warning = warning('off', 'sootMosaic:CHARGE_FRAC:OutsideRange');
    warning_cleanup = onCleanup(@() warning(old_warning));
    rng(25, 'twister');
    tests = {@grids, @partial_grid, @reduced_guard, @hand_forward, ...
        @quadrature, @travel, @interval_operator, @step_fit, ...
        @desmearing, @exposure_order, @scan_cmd, @tandem_integral, ...
        @aac_marginal, @support_rule, @convergence, @refusals_and_draws, ...
        @soot_kernel, @tight_table_support, @recorded_command, ...
        @bin_convergence, @forward_counts, @closed_loop_excess, ...
        @scan_area_interior, @scan_area_convergence, @scan_area_cells, ...
        @scan_area_assembly};
    names = {'Grid centers boundaries and widths', 'Partial density mask', ...
        'Reduced observation refusal', 'Hand forward distribution', ...
        'Lognormal independent quadrature and two refinements', ...
        'Travel density normalization and mean', 'Delay and interval averaging', ...
        'Analytical step and repeated Poisson fit', ...
        'Derivative and causal de-smearing', 'Unequal exposures after smearing', ...
        'Forward and de-smeared CMD on up and down histories', ...
        'Tandem independent integral', 'Ideal AAC marginal identity', ...
        'Impactor and charge-dependent grid support', ...
        'Point and SD grid convergence', 'Recorded inputs and kernel draws', ...
        'Soot counting efficiency in the kernel', ...
        'Support search with a table that covers only the response', ...
        'Recorded command, one path, draw envelope, streamed rows', ...
        'Bin integral of the recorded command converges', ...
        'Independent detector-clock counts, recovery and stretched-ramp bias', ...
        'Closed-loop excess flow follows the drawn sheath flow', ...
        'Up-scan area factor in the ramp interior', ...
        'Area quadrature against an adaptive calculation', ...
        'Area factor on the source cells and streamed rows', ...
        'Area assembly check with a matched generator'};
    pass = false(size(tests));
    for k = 1:numel(tests)
        tests{k}();
        pass(k) = true;
    end
    report = struct('name', names(:), 'pass', num2cell(pass(:)));
catch err
    error('sootMosaic:QA:InvKernelFailed', '%s (%s)', err.message, err.identifier);
end

    function grids()
        g = INV.Grid([0.01, 100; 10, 1000], [10, 12]);
        check(isequal(g.ne, [10, 12]) && g.Ne == 120, 'Upstream demo shape.');
        near(g.edges{1}, 10.^(-2+(0:9)*4/9), 1e-11);
        [area, w1, w2] = g.dr();
        near(w1, repmat(4/9, 120, 1), 3e-15);
        near(w2, repmat(2/11, 120, 1), 3e-15);
        near(area, repmat(8/99, 120, 1), 3e-15);
        g = INV.Grid({[10, 100, 1000]});
        near(g.nodes{1}, sqrt(10)*[1, 10, 100, 1000], 1e-11);
        near(g.dr(), ones(3, 1), 1e-14);
        g = INV.Grid({[1, 2, 4]}, [], 'linear');
        near(g.nodes{1}, [0.5, 1.5, 3, 5], 0);
        near(g.dr(), [1; 1.5; 2], 0);
        g = INV.Grid({[10, 20], [30, 40, 50]});
        near(g.elements, [10,30;20,30;10,40;20,40;10,50;20,50], 0);
        near(g.vectorize(g.reshape((1:6).')), (1:6).', 0);
        near(full(g.l1()*ones(6, 1)), zeros(7, 1), 0);
    end

    function partial_grid()
        g = INV.Grid({[20, 50, 100, 250, 1000], [20, 80, 300, 1000]});
        rho = INV.RHO_EFF(g.elements(:, 1)*1e-9, ...
            g.elements(:, 2)*1e-9, 296.15, 101325, cfg);
        keep = rho >= 20 & rho <= 3000;
        near(find(keep), [1;2;6;7;8;11;12;13;14;18;19;20], 0);
        p = g.partial(keep);
        near(p.elements, g.elements(keep, :), 0);
        w = g.dr();
        near(p.dr(), w(keep), 0);
        near(full(p.adj), full(g.adj(keep, keep)), 0);
        x = [(1:g.Ne).', (g.Ne:-1:1).'];
        restored = p.partial2full(p.full2partial(x));
        near(restored(keep, :), x(keep, :), 0);
        near(restored(~keep, :), zeros(nnz(~keep), 2), 0);
        near(p.retained, find(keep), 0);
        v = (1:p.Ne).';
        near(p.vectorize(p.reshape(v)), v, 0);
    end

    function reduced_guard()
        g = INV.Grid({[50, 100, 200]});
        o = observation(voltage(100e-9), 1);
        for label = {'dW', 'dW/dlogDp', 'dN/dlog10Dm'}
            reduced = o;
            reduced.quantity = label{1};
            reduced.reduced = true;
            reduced.route = 'B';
            expect(@() INV.KERNEL_1D(g, reduced, cfg, imp), ...
                'sootMosaic:KERNEL_1D:ReducedObservation');
            g2 = INV.Grid({[50, 100], [50, 100]});
            expect(@() INV.KERNEL_2D(g2, {reduced}, {cfg}, {imp}), ...
                'sootMosaic:KERNEL_2D:ReducedObservation');
        end
        o.quantity = 'dW';
        expect(@() INV.KERNEL_1D(g, o, cfg, imp), ...
            'sootMosaic:KERNEL_1D:ReducedObservation');
    end

    function hand_forward()
        g = INV.Grid({[50, 100, 200]});
        o = observation(voltage(100e-9), 2);
        [a, meta] = INV.KERNEL_1D(g, o, cfg, imp, draw);
        f1 = 10^(-2.35889+0.45169*2+0.99798*4-0.48173*8+0.02631*16+0.00804*32);
        loss = 0.98;
        for length_m = [7.1, 2.1, 1.51, 0.33, 0.25]
            u = 6.813809258593193e-10*length_m/(0.3/60000);
            loss = loss*(1-5.5*u^(2/3)+3.77*u+0.814*u^(4/3));
        end
        expected = 2*f1*loss/(1+(100/1384)^9)*log10(2)*1000;
        near(a*[0; 1000; 0], expected, 2e-9);
        near(meta.concentration_kernel(1, [1, 3]), [0, 0], 0);
        o.quantity = 'raw concentration';
        b = INV.KERNEL_1D(g, o, cfg, imp, draw);
        near(a, 2*b, 1e-14);
    end

    function quadrature()
        o = observation(voltage(100e-9), 1);
        d = struct('charge_e', [1, 2, 3]);
        f = @(u) direct(10.^u*1e-9, o.voltage_v, [1, 2, 3]).*lognormal(u, 120, 1.5);
        reference = integral(f, log10(40), log10(400), ...
            'Waypoints', log10([80, 100, 150, 200, 300]), ...
            'AbsTol', 1e-8, 'RelTol', 1e-8);
        values = zeros(1, 3);
        for j = 1:3
            n = 256*2^(j-1);
            g = midpoint_grid(40, 400, n);
            a = INV.KERNEL_1D(g, o, cfg, imp, d);
            values(j) = a*lognormal(log10(g.elements), 120, 1.5);
        end
        check(all(abs(diff(values))/reference < 1e-3), 'Two reconstruction refinements.');
        check(abs(values(end)/reference-1) < 1e-3, 'Independent forward quadrature.');
    end

    function travel()
        s = struct('time_s', linspace(0.17, 0.17+40*0.23, 20001).', ...
            'tp_s', 0.17, 'tau_s_s', 0.23);
        [e, meta] = INV.SCAN_RESPONSE('travel', s);
        near(trapz(s.time_s, e), 1, 4e-7);
        near(trapz(s.time_s, s.time_s.*e), 0.4, 4e-7);
        near(meta.mean_s, 0.4, 1e-15);
        s.tau_s_s = 0;
        [e, meta] = INV.SCAN_RESPONSE('travel', s);
        near(e, zeros(size(e)), 0);
        near([meta.atom_mass_1, meta.atom_time_s], [1, 0.17], 0);
    end

    function interval_operator()
        s = struct('source_edges_s', (0:3).', 'bin_start_s', [0.5; 1; 2], ...
            'bin_end_s', [1.5; 2; 3], 'tp_s', 0.5, 'tau_s_s', 0, ...
            'initial_steady_1', false);
        h = INV.SCAN_RESPONSE('operator', s);
        near(full(h), [1,0,0;0.5,0.5,0;0,0.5,0.5], 1e-14);
        s.tp_s = 0;
        s.tau_s_s = 1;
        s.bin_start_s = (0:2).';
        s.bin_end_s = (1:3).';
        h = INV.SCAN_RESPONSE('operator', s);
        r = exp(-1);
        reference = [r,0,0;(1-r)^2,r,0;(1-r)^2*r,(1-r)^2,r];
        near(full(h), reference, 2e-15);
        s.initial_steady_1 = true;
        h = INV.SCAN_RESPONSE('operator', s);
        near(full(sum(h, 2)), ones(3, 1), 2e-15);
    end

    function step_fit()
        s = struct('bin_start_s', (0:0.02:1.98).', ...
            'bin_end_s', (0.02:0.02:2).', 'step_time_s', 0.2, ...
            'tp_s', 0.1, 'tau_s_s', 0.233);
        response = INV.SCAN_RESPONSE('step', s);
        after = s.bin_start_s >= 0.3+1e-12;
        expected = 0.233/0.02*(1-exp(-0.02/0.233))* ...
            exp(-(s.bin_start_s(after)-0.3)/0.233);
        near(response(after), expected, 2e-14);
        near(response(s.bin_end_s < 0.3), ones(nnz(s.bin_end_s < 0.3), 1), 1e-14);
        s.volume_cm3 = ones(size(response));
        s.plateau_cm3_inv = 80;
        s.initial_s = [0.08, 0.2];
        fitted = zeros(200, 2);
        for j = 1:200
            s.counts = poisson(80*response);
            fitted(j, :) = INV.SCAN_RESPONSE('fit_step', s);
        end
        check(abs(mean(fitted(:, 1))-0.1) < 0.01, 'Repeated delay recovery.');
        check(abs(mean(fitted(:, 2))-0.233) < 0.01, 'Repeated mixing recovery.');
    end

    function desmearing()
        dt = 0.002;
        edges = (0:dt:2).';
        t = (edges(1:end-1)+edges(2:end))/2;
        source = 1+0.1*t+0.05*t.^2;
        s = struct('source_edges_s', edges, 'bin_start_s', edges(1:end-1), ...
            'bin_end_s', edges(2:end), 'tp_s', 0, 'tau_s_s', 0.1, ...
            'initial_steady_1', false);
        h = INV.SCAN_RESPONSE('operator', s);
        y = h*source;
        back = INV.SCAN_RESPONSE('backsub', struct('operator_1', h, 'values', y));
        near(back, source, 2e-10);
        bad = eye(3);
        bad(1, 2) = eps;
        expect(@() INV.SCAN_RESPONSE('backsub', ...
            struct('operator_1', bad, 'values', ones(3, 1))), ...
            'sootMosaic:SCAN_RESPONSE:Causality');
        expect(@() INV.SCAN_RESPONSE('backsub', ...
            struct('operator_1', zeros(3), 'values', ones(3, 1))), ...
            'sootMosaic:SCAN_RESPONSE:Causality');
        expect(@() INV.SCAN_RESPONSE('backsub', ...
            struct('operator_1', ones(3, 2), 'values', ones(3, 1))), ...
            'sootMosaic:SCAN_RESPONSE:Causality');
        % Using explicit synthetic derivative settings, independent of defaults
        ds = struct('time_s', edges(2:end), 'values', y, 'tau_s_s', 0.1, ...
            'window_count', 7, 'order_count', 2);
        recovered = INV.SCAN_RESPONSE('desmear', ds);
        near(recovered(5:end-4), source(5:end-4), 5e-4);
        ramp = struct('voltage_low_v', 10, 'voltage_high_v', 1000, ...
            'duration_s', 120, 'direction_sign_1', 1, 'tau_s_s', 0.233);
        [up, meta] = INV.SCAN_RESPONSE('ramp', ramp);
        near(up, 120/log(100), 1e-13);
        near(meta.tau_s_over_abs_tau_v_1, 0.233*log(100)/120, 1e-15);
        ramp.direction_sign_1 = -1;
        near(INV.SCAN_RESPONSE('ramp', ramp), -up, 0);
    end

    function exposure_order()
        g = INV.Grid({[50, 100, 200]});
        o = observation(voltage([50; 100; 200]*1e-9), [1; 2; 4]);
        o.time_s = (0:2).';
        o.bin_time_s = 1;
        o.history_edges_s = (0:3).';
        o.history_voltage_v = o.voltage_v;
        % Explicit cells are steady before the first one only when declared
        expect(@() INV.KERNEL_1D(g, o, steady_config(), imp, ...
            struct('charge_e', 1, 'diffusing_1', false, 'tau_s_s', 1)), ...
            'sootMosaic:KERNEL_1D:History');
        o.history_initial_steady_1 = true;
        c = cfg;
        c.scan_response.enabled = true;
        c.si.scan.delay_s = 1;
        c.si.scan.bin_time_s = 1;
        d = struct('charge_e', 1, 'diffusing_1', false, 'tau_s_s', 1);
        [a, meta] = INV.KERNEL_1D(g, o, c, imp, d);
        r = exp(-1);
        h = [1,0,0;1-r,r,0;r*(1-r),(1-r)^2,r];
        near(a, diag([1,2,4])*h*meta.concentration_kernel, 2e-14);
        check(norm(a-h*diag([1,2,4])*meta.concentration_kernel, 'fro') > 1e-3, ...
            'Exposures must not be mixed.');
        d.tau_s_s = 0;
        c.si.scan.delay_s = 0.5;
        [a, meta] = INV.KERNEL_1D(g, o, c, imp, d);
        h = [1,0,0;0.5,0.5,0;0,0.5,0.5];
        near(a, diag([1,2,4])*h*meta.concentration_kernel, 2e-14);
    end

    function scan_cmd()
        g = midpoint_grid(60, 180, 12);
        truth = lognormal(log10(g.elements), 105, 1.2);
        dt = 0.02;
        n = 401;
        c = cfg;
        c.scan_response.enabled = true;
        d = struct('charge_e', 1, 'tau_s_s', 0.04);
        medians = zeros(2, 4);
        for delay_case = 1:2
            delay_bins = (delay_case-1)*2;
            tp = delay_bins*dt;
            c.si.scan.delay_s = d.tau_s_s+tp;
            for direction = 1:2
                apparent = logspace(log10(50), log10(220), n).';
                if direction == 2, apparent = flipud(apparent); end
                o = observation(voltage(apparent*1e-9), ones(n, 1));
                o.time_s = (0:n-1)'*dt;
                o.bin_time_s = dt;
                o.history_edges_s = (0:n)'*dt;
                o.history_voltage_v = o.voltage_v;
                o.history_initial_steady_1 = true;
                [a, meta] = INV.KERNEL_1D(g, o, c, imp, d);
                % Integrating constant source cells using Chen et al....
                %     ...(2024, Eqs. 2 and 5) and a steady initial history
                independent_kernel = zeros(n, g.Ne);
                u = zeros(n, 1);
                for row = 1:n
                    response = direct(g.elements*1e-9, ...
                        o.history_voltage_v(row), 1);
                    independent_kernel(row, :) = (response.*g.dr()).';
                    u(row) = sum(response.*truth.*g.dr());
                end
                z = u(max(1, (1:n).'-delay_bins));
                r = exp(-dt/d.tau_s_s);
                cavg = d.tau_s_s/dt*(1-r);
                state = z(1);
                y = zeros(n, 1);
                for row = 1:n
                    y(row) = (1-cavg)*z(row) + cavg*state;
                    state = r*state + (1-r)*z(row);
                end
                y = y.*o.sample_volume_cm3;
                fit_forward = a\y;
                near(meta.timing.tp_s, tp, 0);
                % Shifting the source onto detector cells before removing mixing
                source_rows = max(1, (1:n).'-delay_bins);
                delayed_kernel = independent_kernel(source_rows, :);
                response = struct('source_edges_s', o.history_edges_s, ...
                    'bin_start_s', o.time_s, 'bin_end_s', o.time_s+dt, ...
                    'tp_s', 0, 'tau_s_s', d.tau_s_s, 'initial_steady_1', true);
                mixing = INV.SCAN_RESPONSE('operator', response);
                check(nnz(triu(mixing, 1)) == 0 && all(diag(mixing) > 0), ...
                    'Aligned mixing must be causal with positive diagonal.');
                if tp == 0
                    near(meta.operator_1, mixing, 0);
                else
                    expect(@() INV.SCAN_RESPONSE('backsub', ...
                        struct('operator_1', meta.operator_1, 'values', y)), ...
                        'sootMosaic:SCAN_RESPONSE:Causality');
                end
                back = INV.SCAN_RESPONSE('backsub', ...
                    struct('operator_1', mixing, ...
                    'values', y./o.sample_volume_cm3));
                near(back, z, 1e-6);
                fit_back = delayed_kernel\back;
                near(fit_forward, truth, 1e-6);
                near(fit_back, truth, 1e-6);
                medians(delay_case, 2*direction-1:2*direction) = ...
                    [cmd(g, fit_forward), cmd(g, fit_back)];
                ds = struct('time_s', o.time_s+dt, ...
                    'values', y./o.sample_volume_cm3, ...
                    'tau_s_s', 0.04, 'window_count', 7, 'order_count', 2);
                y0 = INV.SCAN_RESPONSE('desmear', ds);
                use = 5:n-4;
                fit_ds = delayed_kernel(use, :)\y0(use);
                check(abs(cmd(g, fit_ds)/cmd(g, truth)-1) < 0.01, 'Derivative CMD recovery.');
            end
        end
        near(medians, repmat(cmd(g, truth), 2, 4), 1e-6);
    end

    function tandem_integral()
        g = INV.Grid({midpoint_centers(70, 140, 160), midpoint_centers(50, 200, 200)});
        o = observation(voltage(100e-9), 1);
        d = struct('charge_e', [1, 2]);
        a = INV.KERNEL_2D(g, {o}, {cfg}, {imp}, d);
        x = lognormal(log10(g.elements(:, 1)), 100, 1.15).* ...
            lognormal(log10(g.elements(:, 2)), 100, 1.2)/1000;
        value = a*x;
        reference = integral2(@integrand2, log10(70), log10(140), ...
            log10(50), log10(200), 'AbsTol', 1e-6, 'RelTol', 2e-5);
        check(abs(value/reference-1) < 1e-3, 'Full tandem quadrature.');
        keep = INV.RHO_EFF(g.elements(:, 1)*1e-9, ...
            g.elements(:, 2)*1e-9, 296.15, 101325, cfg);
        mask = keep >= 20 & keep <= 3000;
        partial = INV.KERNEL_2D(g.partial(mask), {o}, {cfg}, {imp}, d);
        near(partial, a(:, mask), 1e-14);
    end

    function value = integrand2(u, v)
        shape = size(u);
        da = 10.^u(:)*1e-9;
        dm = 10.^v(:)*1e-9;
        base = direct(dm, voltage(100e-9), [1, 2]);
        % Replacing the 1D unit-density impactor with the aerodynamic axis
        base = base.*(1+(dm/imp.d50_m).^9)./(1+(da/imp.d50_m).^9);
        [mu, ~, cc, params] = INV.GAS(296.15, 101325, da, cfg);
        tau = params.constants.rho_aero_ref_kg_m3*da.^2.*cc/(18*mu);
        aa = INV.TFER_AAC(tau, 100e-9, dm, cfg, 'synthetic integral');
        value = reshape(base.*aa.*lognormal(u(:), 100, 1.15).* ...
            lognormal(v(:), 100, 1.2)/1000, shape);
    end

    function aac_marginal()
        % The ideal factor identity uses unit DMA and charge factors
        g = INV.Grid({[70, 100, 140], [98, 100, 102]});
        [~, wa, wm] = g.dr();
        da = g.elements(:, 1)*1e-9;
        dm = g.elements(:, 2)*1e-9;
        [mu, ~, cc, params] = INV.GAS(296.15, 101325, da, cfg);
        tau = params.constants.rho_aero_ref_kg_m3*da.^2.*cc/(18*mu);
        [aa, meta] = INV.TFER_AAC(tau, 100e-9, dm, cfg, 'ideal marginal');
        aa = aa./meta.transmission;
        o = observation(voltage(100e-9), 1);
        actual = INV.KERNEL_2D(g, {o}, {cfg}, {imp}, draw);
        gm = INV.Grid({[98, 100, 102]});
        [~, one] = INV.KERNEL_1D(gm, o, cfg, imp, draw);
        base = one.concentration_kernel./(gm.dr().'.*one.impactor_1.');
        base = repelem(base, 3).';
        removed = base.*meta.transmission./(1+(da/imp.d50_m).^9);
        ideal_kernel = actual./removed.';
        x = reshape(1:9, [], 1);
        near(ideal_kernel, (aa.*wa.*wm).', 1e-13);
        marginal = sum(reshape(x.*wm, 3, 3), 2);
        near(ideal_kernel*x, (aa(1:3).*wa(1:3)).'*marginal, 1e-13);
    end

    function support_rule()
        ds = logspace(log10(14), log10(960), ...
            ceil(128*log10(960/14))+1).';
        o = observation(voltage(ds*1e-9), ones(size(ds)));
        rho = @(dm) 510*(dm/100e-9).^(-0.65);
        [g, rule] = INV.GRID_RULE(o, cfg, rho);
        near(rule.impactor.d50_m*1e9, 1384, 1);
        check(rule.outside_nozzle_range_1, 'Out-of-range impactor flow flag.');
        check(numel(rule.sensitivity_cases) == 4, 'Separate impactor cases.');
        near([rule.sensitivity_cases.cut_factor_1], [0.69, 1.3, 1, 1], 0);
        near([rule.sensitivity_cases.sharpness_1], [9, 9, 3, 9], 0);
        p = rule.probe_centers_nm;
        first = find(rule.relative_column_sum_1 > cfg.grid.support_threshold, 1);
        near(g.edges{1}(1), p(first-1), 1e-10);
        check(abs(log10(rule.support_centers_nm(2)/16800)) <= 1/cfg.grid.points_per_decade, ...
            'Soft x-ray support must lie within one cell of 16.8 um.');
        near(rule.window_band_m(1), 14e-9, 1e-23);
        near(rule.above_window_band_m, [960, 1400]*1e-9, 1e-21);
        check(g.edges{1}(end) > 1400, 'The reporting cap must not truncate the kernel.');
        c = cfg;
        c.si.report.d_floor_nm = 20e-9;
        [gf, rf] = INV.GRID_RULE(o, c, rho);
        near(gf.elements, g.elements, 0);
        near(rf.article_floor_m, 14e-9, 1e-23);
        near(rf.window_band_m(1), 20e-9, 0);
    end

    function convergence()
        g = midpoint_grid(40, 400, 32);
        good = INV.GRID_CONVERGE(g, @stable_statistic, cfg);
        check(good.pass, 'Converged point values and SDs.');
        bad = INV.GRID_CONVERGE(g, @unstable_sd, cfg);
        check(~bad.pass, 'An unconverged SD must fail.');
        bad = INV.GRID_CONVERGE(g, @unstable_value, cfg);
        check(~bad.pass, 'An unconverged point value must fail.');
        near(good.fine_grid.nodes{1}([1,end]), g.nodes{1}([1,end]), 1e-10);
        check(good.wide_grid.edges{1}(1) < g.edges{1}(1), 'Lower extent widens.');
        check(log10(good.wide_grid.edges{1}(end)/g.edges{1}(end)) >= 0.15, ...
            'Upper extent widens by at least 0.15 decades.');
        % Checking grid convergence on the P1 and P2 shapes with an exact...
            % ...scalar Gaussian amplitude posterior
        gp = midpoint_grid(10, 30000, 1024);
        for phantom = 1:2
            volts = voltage([60; 120; 300]*1e-9);
            expected = zeros(3, 1);
            for row = 1:3
                expected(row) = integral(@(u) direct(10.^u*1e-9, ...
                    volts(row), [1, 2, 3]).*phantom_shape(u, phantom), ...
                    1, log10(30000), 'RelTol', 1e-7, 'AbsTol', 1e-7);
            end
            evaluator = @(gg, source) amplitude_posterior(gg, source, ...
                phantom, volts, expected);
            result = INV.GRID_CONVERGE(gp, evaluator, cfg);
            check(result.pass, 'P1/P2 conditional amplitude grid convergence.');
        end
    end

    function result = amplitude_posterior(g, source, phantom, volts, expected)
        o = observation(volts, 1);
        a = INV.KERNEL_1D(g, o, cfg, imp, struct('charge_e', [1, 2, 3]));
        response = a*phantom_shape(log10(g.elements), phantom);
        y = expected;
        if strcmp(source, 'measured'), y = round(expected); end
        precision = sum(response.^2./expected)+1e-4;
        result = struct('value', sum(response.*y./expected)/precision, ...
            'sd', 1/sqrt(precision));
    end

    function result = stable_statistic(g, source)
        check(any(strcmp(source, {'expected', 'measured'})), 'Fixed data source label.');
        % A known P1-type lognormal evaluated on each reconstruction grid
        x = lognormal(log10(g.elements), 120, 1.5);
        w = g.dr();
        total = sum(w.*x);
        gm = exp(sum(w.*x.*log(g.elements))/total);
        result = struct('value', [total; gm], 'sd', [100; 10]);
    end

    function result = unstable_sd(g, source)
        result = stable_statistic(g, source);
        result.sd = result.sd*(g.Ne/32);
    end

    function result = unstable_value(g, source)
        result = stable_statistic(g, source);
        result.value = result.value + result.sd*(g.Ne/32);
    end

    function closed_loop_excess()
        % An excess flow that stands in for the sheath flow of a closed loop...
        %     ...follows each drawn sheath flow, so the aerosol over sample...
        %     ...flow of the kernel stays one at the low ends, inside and at...
        %     ...the high ends of the example flow terms, at 2.5/0.3 and...
        %     ...15/0.3 L/min. A recorded excess flow keeps its own scale, so...
        %     ...the low ends at 2.5/0.3 L/min give 0.285/0.235
        g = INV.Grid({[50, 100, 200]});
        o = observation(voltage(100e-9), 1);
        c = cfg;
        c.stand_ins = struct('dma_excess_flow_lpm', 'dma_sheath_flow_lpm');
        for sheath = [2.5, 15]
            c.si.scan.dma_sheath_flow_lpm = sheath/60000;
            c.si.scan.dma_excess_flow_lpm = sheath/60000;
            for pair = [0.98, 0.95; 0.99, 0.97; 1.02, 1.05]'
                d = struct('charge_e', 1, 'diffusing_1', false, ...
                    'dma_sheath_scale_1', pair(1), 'dma_aerosol_scale_1', pair(2));
                [~, meta] = INV.KERNEL_1D(g, o, c, imp, d);
                check(meta.draw.dma_excess_scale_1 == pair(1) && ...
                    abs(meta.components.aerosol_over_sample_flow_1-1) < 1e-12, ...
                    'The closed loop keeps the sample flow.');
            end
        end
        d = struct('charge_e', 1, 'diffusing_1', false, ...
            'dma_sheath_scale_1', 0.98, 'dma_aerosol_scale_1', 0.95);
        [~, meta] = INV.KERNEL_1D(g, o, cfg, imp, d);
        near(meta.components.aerosol_over_sample_flow_1, 0.285/0.235, 1e-12);
        d = struct('dma_excess_scale_1', 1.01);
        expect(@() INV.KERNEL_1D(g, o, c, imp, d), 'sootMosaic:KERNEL_1D:Draw');
    end

    function refusals_and_draws()
        g = INV.Grid({[50, 100, 200]});
        o = observation(voltage(100e-9), 1);
        c = cfg;
        idx = strcmp({c.reading.path}, 'scan.dma_sheath_flow_lpm');
        c.reading(idx).source = 'config';
        expect(@() INV.KERNEL_1D(g, o, c, imp, draw), ...
            'sootMosaic:TFER_DMA:MissingRecordedInput');
        c = cfg;
        c.si.cpc.unity_bound_min_diameter_nm = [];
        expect(@() INV.KERNEL_1D(g, o, c, imp, draw), ...
            'sootMosaic:CPC_EFF:UncharacterizedEfficiency');
        d = draw;
        d.cpc_scale_1 = 0.99;
        a = INV.KERNEL_1D(g, o, cfg, imp, draw);
        b = INV.KERNEL_1D(g, o, cfg, imp, d);
        near(b, 0.99*a, 1e-14);
        d = struct('charge_e', [1, 2, 3]);
        [~, meta] = INV.KERNEL_1D(g, o, cfg, imp, d);
        near(meta.components.charge.charge_e, [1, 2, 3], 0);
        d.impactor_cut_factor_1 = 0.69;
        expect(@() INV.KERNEL_1D(g, o, cfg, imp, d), ...
            'sootMosaic:KERNEL_1D:Draw');
        c = cfg;
        c.si.scan.dma_excess_flow_lpm = 2.55/60000;
        [~, meta] = INV.KERNEL_1D(g, o, c, imp, draw);
        near(meta.components.aerosol_over_sample_flow_1, 1.2, 1e-13);
        c = cfg;
        c.si.scan.aac_speed_rad_s = [];
        g2 = INV.Grid({[50, 100], [50, 100]});
        expect(@() INV.AAC_SETPOINT(c, 'synthetic step'), ...
            'sootMosaic:AAC_SETPOINT:MissingInput');
        % Without a recorded speed the kernel uses the recorded setpoint only
        near(INV.KERNEL_2D(g2, {o}, {c}, {imp}, draw), ...
            INV.KERNEL_2D(g2, {o}, {cfg}, {imp}, draw), 0);
        [~, setpoint] = INV.AAC_SETPOINT(cfg, 'synthetic recorded step');
        near(setpoint, 100e-9, 1e-20);
        % Checking recorded consistency independently of the sheath-flow draw
        saved = warning('on', 'sootMosaic:AAC_SETPOINT:SetpointMismatch');
        restore = onCleanup(@() warning(saved));
        d = draw;
        d.aac_sheath_scale_1 = 1.2;
        lastwarn('');
        INV.KERNEL_2D(g2, {o}, {cfg}, {imp}, d);
        [~, identifier] = lastwarn;
        check(~strcmp(identifier, 'sootMosaic:AAC_SETPOINT:SetpointMismatch'), ...
            'A sheath-flow draw must not change the recorded setpoint check.');
        c = cfg;
        c.si.scan.aac_speed_rad_s = 2*c.si.scan.aac_speed_rad_s;
        lastwarn('');
        INV.KERNEL_2D(g2, {o}, {c}, {imp}, draw);
        [~, identifier] = lastwarn;
        check(strcmp(identifier, 'sootMosaic:AAC_SETPOINT:SetpointMismatch'), ...
            'Inconsistent recorded speed must warn.');
    end

    function c = soot_load(mode, model, table_file)
        % Loading the example through a JSON overlay in a temporary folder
        folder = tempname; mkdir(folder);
        raw = struct('extends', file);
        raw.cpc.efficiency_model = model;
        raw.scan_response.enabled = false;
        if strcmp(model, 'soot_fit')
            raw.cpc.unity_bound_max_deficit = 0.10;
            raw.cpc.internal_equivalent_length_m = 0.25;
        else
            raw.cpc.unity_bound_min_diameter_nm = 1;
            raw.cpc.unity_bound_max_deficit = 0.10;
        end
        raw.cpc.unity_bound_citation = 'Synthetic bound for QA only';
        if strcmp(model, 'table')
            % Digest-checked table file, the deficit bound keeps the amplitude check
            raw.cpc.efficiency_file = table_file;
            raw.cpc.efficiency_file_sha256 = UTILS.FILE_SHA256(table_file);
        end
        d = data;
        d.scan.counting_flow_lpm = 0.3;
        d.scan.aerosol_material_class = 'low_organic_carbon_soot';
        if ~isempty(mode), d.scan.cpc_detector_mode = mode; end
        fid = fopen(fullfile(folder, 'soot.json'), 'wb');
        fwrite(fid, jsonencode(raw), 'char');
        fclose(fid);
        c = UTILS.LOAD_MAIN_INV_CONFIG(fullfile(folder, 'soot.json'), d, ...
            struct(), struct('TestFixture', true));
        rmdir(folder, 's');
    end

    function soot_kernel()
        g = INV.Grid({[15, 22, 40]});
        o = observation(voltage(22e-9), 1);
        nodes = reshape(g.elements, 1, []);
        unity = soot_load('', 'unity');
        base = INV.KERNEL_1D(g, o, unity, imp, draw);
        % Kernel equals the manual product with a fixed draw
        for mode = {'2nm', '7nm'}
            c = soot_load(mode{1}, 'soot_fit');
            entry = c.cpc.soot_fit.mode_sets{strcmp(cellfun(@(x) x.detector_mode, ...
                c.cpc.soot_fit.mode_sets, 'UniformOutput', false), mode{1})};
            ratio = triangle_quantile(0.3, entry.diameter_scale_min_1, ...
                entry.diameter_scale_mode_1, entry.diameter_scale_max_1)/ ...
                entry.diameter_scale_mode_1;
            d = draw;
            d.cpc_diameter_scale_1 = ratio;
            for amplitude = [1, 0.95, 0.9]
                d.cpc_scale_1 = amplitude;
                [a, meta] = INV.KERNEL_1D(g, o, c, imp, d);
                eta = INV.CPC_EFF(nodes*1e-9, c, d);
                % Soot_fit carries the amplitude, the kernel applies it once
                near(a, base.*eta, 1e-13*max(abs(base(:))));
                near(meta.components.cpc.amplitude_1, amplitude, 0);
            end
            d_unit = d;
            d_unit.cpc_scale_1 = 1;
            near(a, 0.9*INV.KERNEL_1D(g, o, c, imp, d_unit), 1e-13*max(abs(a(:))));
            near(meta.components.cpc.diameter_scale_1, ...
                entry.diameter_scale_mode_1*ratio, 1e-14);
            check(strcmp(meta.components.cpc.detector_mode, mode{1}), ...
                'Per-scan detector mode.');
        end
        % The table model applies the amplitude draw once, in the kernel
        folder = tempname; mkdir(folder);
        guard = onCleanup(@() rmdir(folder, 's'));
        table_file = fullfile(folder, 'table.csv');
        fid = fopen(table_file, 'w');
        fprintf(fid, ['diameter_nm,efficiency' newline]);
        fprintf(fid, ['%.10g,%.10g' newline], [5, 0.2; 12, 0.6; 25, 0.9; 100, 1].');
        fclose(fid);
        ct = soot_load('2nm', 'table', table_file);
        d_t = draw;
        d_t.cpc_scale_1 = 1;
        a_t1 = INV.KERNEL_1D(g, o, ct, imp, d_t);
        d_t.cpc_scale_1 = 0.9;
        a_t9 = INV.KERNEL_1D(g, o, ct, imp, d_t);
        near(a_t9, 0.9*a_t1, 1e-13*max(abs(a_t1(:))));
        near(a_t1, base.*INV.CPC_EFF(nodes*1e-9, ct), 1e-13*max(abs(base(:))));
        % An omitted draw gives the central scale of the mode
        c = soot_load('2nm', 'soot_fit');
        [~, meta] = INV.KERNEL_1D(g, o, c, imp, draw);
        near(meta.components.cpc.diameter_scale_1, ...
            c.cpc.soot_fit.mode_sets{1}.diameter_scale_mode_1, 0);
        % Draw limits through the real kernel
        top = c.cpc.soot_fit.mode_sets{1}.diameter_scale_max_1/ ...
            c.cpc.soot_fit.mode_sets{1}.diameter_scale_mode_1;
        d = draw;
        d.cpc_diameter_scale_1 = top;
        INV.KERNEL_1D(g, o, c, imp, d);
        d.cpc_diameter_scale_1 = 1.01*top;
        expect(@() INV.KERNEL_1D(g, o, c, imp, d), 'sootMosaic:CPC_EFF:EfficiencyDraw');
        for bad = {NaN, Inf}
            d.cpc_diameter_scale_1 = bad{1};
            expect(@() INV.KERNEL_1D(g, o, c, imp, d), 'sootMosaic:KERNEL_1D:Draw');
        end
        d = draw;
        d.cpc_scale_1 = 0.89;
        expect(@() INV.KERNEL_1D(g, o, c, imp, d), 'sootMosaic:CPC_EFF:EfficiencyDraw');
        d.cpc_scale_1 = 0.9;
        INV.KERNEL_1D(g, o, c, imp, d);
        % A scan without a recorded mode stops
        c = soot_load('', 'soot_fit');
        expect(@() INV.KERNEL_1D(g, o, c, imp, draw), ...
            'sootMosaic:CPC_EFF:UnrecordedDetectorMode');
    end

    function tight_table_support()
        % A 100-200 nm window, one charge, a nondiffusing classifier at...
            % ...flow ratio 0.1 and an efficiency table over 80-260 nm. The...
            % ...classifier passes about 94.67-214.46 nm while the support...
            % ...search starts at 50.12 and ends at 771.79 nm
        folder = tempname; mkdir(folder);
        guard = onCleanup(@() rmdir(folder, 's'));
        tight = fullfile(folder, 'tight.csv');
        short = fullfile(folder, 'short.csv');
        for name = {tight, short}
            fid = fopen(name{1}, 'w');
            fprintf(fid, ['diameter_nm,efficiency' newline]);
            low = 80;
            if strcmp(name{1}, short), low = 100; end
            fprintf(fid, ['%.10g,%.10g' newline], [low, 0.9; 260, 1].');
            fclose(fid);
        end
        c = tight_config(soot_load('', 'table', tight));
        ds = logspace(2, log10(200), 40).';
        o = observation(classifier_voltage(ds*1e-9, c), 1);
        d = struct('charge_e', 1, 'diffusing_1', false);
        [g, rule] = INV.GRID_RULE(o, c, 1000, d);
        % Mobility limits of the response, Z = 1.1 Z(100 nm) and...
            % ...Z = 0.9 Z(200 nm), by bisection on the slip relation
        limits = [mobility_root(1.1*mobility(100e-9, c), c), ...
            mobility_root(0.9*mobility(200e-9, c), c)]*1e9;
        near(limits, [94.67, 214.46], 0.01);
        p = rule.probe_centers_nm;
        near(p([1, end]), 10.^[1.7, 2.8875], 1e-9);
        check(p(1) < 80 && p(end) > 260, 'The search reaches beyond the table.');
        passed = rule.relative_column_sum_1 > 0;
        check(isequal(passed, p > limits(1) & p < limits(2)), ...
            'Only columns inside the classifier response carry signal.');
        check(all(g.edges{1} > 80 & g.edges{1} < 260), ...
            'The selected cells lie inside the table.');
        a = INV.KERNEL_1D(g, o, c, imp, d);
        check(all(isfinite(a(:))) && any(a(:) > 0), 'Kernel on the grid.');
        % A table that misses part of the response is still refused
        short_cfg = tight_config(soot_load('', 'table', short));
        expect(@() INV.GRID_RULE(o, short_cfg, 1000, d), ...
            'sootMosaic:CPC_EFF:OutsideRange');
        % Ten bins at the voltage of 5 nm pass nothing on a 50-800 nm grid....
            % ...Streamed in blocks of 40 bins they form a block without...
            % ...response, which reads no efficiency and gives the kernel of...
            % ...the whole history
        wide = INV.Grid({10.^(1.7:1/32:2.9)});
        held = observation([classifier_voltage(ds*1e-9, c); ...
            repmat(classifier_voltage(5e-9, c), 10, 1)], 1);
        [whole, one] = INV.KERNEL_1D(wide, held, c, imp, d);
        [blocked, parts] = INV.KERNEL_1D(wide, held, c, imp, d, ...
            struct('row_block_bins', 40));
        check(numel(parts.row_blocks) == 2 && all(whole(41:end, :) == 0, 'all'), ...
            'The second block has no response.');
        near(blocked, whole, 1e-15*max(whole(:)));
        check(any(one.components.cpc_reach_1) && ...
            ~all(one.components.cpc_reach_1), 'Efficiency read on the response only.');
        silent = observation(repmat(classifier_voltage(5e-9, c), 10, 1), 1);
        [none, quiet] = INV.KERNEL_1D(wide, silent, c, imp, d);
        check(all(none(:) == 0) && ~any(quiet.components.cpc_reach_1) && ...
            all(quiet.components.loss_1 == 0) && ...
            strcmpi(quiet.components.cpc.file_sha256, ...
            UTILS.FILE_SHA256(tight)), ...
            'A history without response reads no efficiency.');
        % It still checks the table digest and the amplitude draw
        bad = c;
        bad.cpc.efficiency_file_sha256 = repmat('0', 1, 64);
        expect(@() INV.KERNEL_1D(wide, silent, bad, imp, d), ...
            'sootMosaic:CPC_EFF:DigestMismatch');
        low = d;
        low.cpc_scale_1 = 0.85;
        expect(@() INV.KERNEL_1D(wide, silent, c, imp, low), ...
            'sootMosaic:KERNEL_1D:EfficiencyDraw');
        % With diffusion the response reaches a 93.0 nm column beyond the...
            % ...nondiffusing limit of 94.67 nm, so a 94-216 nm table that...
            % ...covers the nondiffusing response is refused
        edge = fullfile(folder, 'edge.csv');
        fid = fopen(edge, 'w');
        fprintf(fid, ['diameter_nm,efficiency' newline]);
        fprintf(fid, ['%.10g,%.10g' newline], [94, 0.9; 216, 1].');
        fclose(fid);
        edge_cfg = tight_config(soot_load('', 'table', edge));
        INV.KERNEL_1D(wide, o, edge_cfg, imp, d);
        diffusing = struct('charge_e', 1, 'diffusing_1', true);
        column = INV.KERNEL_1D(INV.Grid({10.^[1.96875, 2]}), o, c, imp, ...
            diffusing);
        check(near_limit(10^1.96875, limits(1)) && any(column(:, 1) > 0), ...
            'The diffusion tail reaches the 93.0 nm column.');
        expect(@() INV.KERNEL_1D(wide, o, edge_cfg, imp, diffusing), ...
            'sootMosaic:CPC_EFF:OutsideRange');
    end

    function yes = near_limit(d_nm, limit_nm)
        % A column below the nondiffusing limit by less than one cell
        yes = d_nm < limit_nm && log10(limit_nm/d_nm) < 1/32;
    end

    function c = tight_config(c)
        % Balanced 3 L/min sheath and excess flows and a 100-200 nm window
        c.scan.dma_sheath_flow_lpm = 3;
        c.scan.dma_excess_flow_lpm = 3;
        c.si.scan.dma_sheath_flow_lpm = 3/60000;
        c.si.scan.dma_excess_flow_lpm = 3/60000;
        c.scan.window_min_nm = 100;
        c.scan.window_max_nm = 200;
        c.si.scan.window_min_nm = 100e-9;
        c.si.scan.window_max_nm = 200e-9;
    end

    function z = mobility(dm, c)
        % Single-charge mobility at the classifier gas state (m2/(V s))
        [mu, ~, cc, params] = INV.GAS(296.15, 101325, dm, c);
        z = params.constants.e_c*cc./(3*pi*mu*dm);
    end

    function dm = mobility_root(target, c)
        % Diameter of a given single-charge mobility, by bisection (m)
        lo = 1e-9;
        hi = 1e-5;
        for iteration = 1:100
            dm = sqrt(lo*hi);
            if mobility(dm, c) > target, lo = dm; else, hi = dm; end
        end
        dm = sqrt(lo*hi);
    end

    function v = classifier_voltage(dm, c)
        % Centroid voltage of balanced flows for the given diameters (V)
        geom = c.si.geometry;
        v = c.si.scan.dma_sheath_flow_lpm*log(geom.dma_outer_radius_m/ ...
            geom.dma_inner_radius_m)./(2*pi*geom.dma_length_m*mobility(dm, c));
    end

    function out = direct(dm, v, charges)
        shape = size(dm);
        dm = dm(:);
        [mu, ~, cc, params] = INV.GAS(296.15, 101325, dm, cfg);
        f = INV.CHARGE_FRAC(dm, charges, 296.15, 101325, struct('Config', cfg));
        out = zeros(size(dm));
        for q = 1:numel(charges)
            z = charges(q)*params.constants.e_c*cc./(3*pi*mu*dm);
            out = out + f(:, q).*INV.TFER_DMA(z, v, charges(q), cfg);
        end
        internal = INV.PENETRATION(dm, 296.15, 101325, 0.3/60000, cfg, 'internal');
        proxy = INV.PENETRATION(dm, 296.15, 101325, 0.3/60000, cfg, 'dma_proxy');
        out = out.*internal.*proxy.*INV.CPC_EFF(dm, cfg)./(1+(dm/imp.d50_m).^9);
        out = reshape(out, shape);
    end

    function c = steady_config()
        % Configuration of the three explicit cells of one second each
        c = cfg;
        c.scan_response.enabled = true;
        c.si.scan.delay_s = 1;
        c.si.scan.bin_time_s = 1;
    end

    function recorded_command()
        % Count array of 60 s in bins of 0.1 s, a low hold of 14 s, a ramp...
        %     ...of 40 s from 100 V to 3 kV and a high hold of 6 s, delay 1 s
        g = midpoint_grid(40, 400, 60);
        d = struct('charge_e', 1, 'diffusing_1', false);
        [on, c] = command_observation(0.1, true, 'plug_transit_average');
        [off, c_off] = command_observation(0.1, false, 'plug_transit_average');
        volume = pi*(0.01961^2-0.00937^2)*0.44369;
        transit = volume/(2.8/60000);
        % One mask for every draw, here over the mixing times 0.233 s to...
        %     ...0.39 s of the configured terms
        check(on.masked_bins == 167 && off.masked_bins == 99 && ...
            on.mask.envelope.mixing_max_s == 0.39 && ...
            on.mask.uncovered_response_max_1 == 1e-8, 'Mask of the envelope.');
        % Streamed and unstreamed rows agree to the rounding of the operator
        [a, meta] = INV.KERNEL_1D(g, on, c, imp, d);
        b = INV.KERNEL_1D(g, on, c, imp, d, struct('row_block_bins', 90));
        near(b, a, 1e-10*max(abs(a(:))));
        check(strcmp(meta.timing.transit_model, 'plug_transit_average') && ...
            meta.timing.uncovered_max_1 <= 1e-8 && ...
            ~meta.timing.initial_steady_1, 'Covered at the recorded settings.');
        near(meta.timing.column_transit_s, transit, 1e-12);
        near(meta.timing.tau_v_s, 40/log(30), 1e-12);
        near(meta.timing.source_edges_s([1, end]), [transit; 60], 1e-12);
        near(meta.timing.tp_s, 1-0.233, 1e-12);
        % The response before the cells is left out of a row, never added
        sums = full(sum(meta.operator_1, 2));
        check(all(sums <= 1+1e-9) && all(sums >= 1-1e-8-1e-9), 'Row sums.');
        % Response off is the same path without mixing. Its rows equal...
        %     ...those of the response with zero mixing, and a second delay...
        %     ...would move them by ten bins
        d0 = d;
        d0.tau_s_s = 0;
        a_on = INV.KERNEL_1D(g, on, c, imp, d0);
        [a_off, meta_off] = INV.KERNEL_1D(g, off, c_off, imp, d);
        [~, at] = ismember(on.record_bins, off.record_bins);
        check(all(at > 0) && meta_off.timing.tp_s == 1, 'Common bins.');
        near(a_on, a_off(at, :), 1e-12*max(abs(a_off(:))));
        check(max(max(abs(a_on(11:end, :)-a_off(at(1:end-10), :)))) > ...
            0.1*max(abs(a_off(:))), 'Shifted rows differ.');
        b_off = INV.KERNEL_1D(g, off, c_off, imp, d, struct('row_block_bins', 90));
        near(b_off, a_off, 1e-10*max(abs(a_off(:))));
        % The longest mixing time of the envelope keeps every bin covered,...
        %     ...a longer one and an undeclared flow draw are refused
        d1 = d;
        d1.tau_s_s = 0.39;
        [~, meta] = INV.KERNEL_1D(g, on, c, imp, d1);
        check(meta.timing.uncovered_max_1 > 0 && ...
            meta.timing.uncovered_max_1 <= 1e-8, 'Upper mixing time.');
        d1.tau_s_s = 0.45;
        expect(@() INV.KERNEL_1D(g, on, c, imp, d1), ...
            'sootMosaic:KERNEL_1D:DrawEnvelope');
        % Draws far outside the envelope are refused as such, a mixing...
        %     ...time above the delay of 1 s and flows near zero
        d1.tau_s_s = 5;
        expect(@() INV.KERNEL_1D(g, on, c, imp, d1), ...
            'sootMosaic:KERNEL_1D:DrawEnvelope');
        d1.tau_s_s = 0.233;
        d1.dma_sheath_scale_1 = 1e-6;
        d1.dma_excess_scale_1 = 1e-6;
        d1.dma_aerosol_scale_1 = 1e-6;
        expect(@() INV.KERNEL_1D(g, on, c, imp, d1), ...
            'sootMosaic:KERNEL_1D:DrawEnvelope');
        d2 = d;
        d2.dma_sheath_scale_1 = 0.97;
        d2.dma_excess_scale_1 = 0.97;
        expect(@() INV.KERNEL_1D(g, on, c, imp, d2), ...
            'sootMosaic:KERNEL_1D:DrawEnvelope');
        % With the flow term declared the mask covers the draw, and the...
        %     ...transit time follows its flows
        terms = {struct('field', 'dma_sheath_scale_1', 'level', 'campaign', ...
            'distribution', 'uniform', 'parameters', [0.95, 1.05])};
        [wide, c_wide] = command_observation(0.1, true, ...
            'plug_transit_average', [], terms);
        near(wide.mask.longest_transit_s, volume/((0.95*2.5+0.3)/60000), 1e-12);
        [~, meta] = INV.KERNEL_1D(g, wide, c_wide, imp, d2);
        near(meta.timing.column_transit_s, ...
            volume/((0.97*2.5+0.3)/60000), 1e-12);
        check(meta.timing.uncovered_max_1 <= 1e-8, 'Declared flow draw.');
        % Scan of 120 s in bins of 0.02 s, holds of 12 s, response off. A...
        %     ...sheath draw of 0.9973305 lengthens the transit from 8.8638 s...
        %     ...to 8.885 s. The center of the first bin, 8.89 s, stays...
        %     ...covered, a quarter of its interval from 8.88 s does not
        [first, c_first] = command_observation(0.02, false, ...
            'plug_transit_average', [120, 12, 96, 400, 9600]);
        longer = volume/((0.9973305*2.5+0.3)/60000);
        check(first.masked_bins == 494 && abs(first.bin_start_s(1)-9.88) < 1e-9 && ...
            abs(longer-8.885) < 1e-6 && first.classifier_time_s(1) > longer && ...
            abs((longer+1-first.bin_start_s(1))/0.02-0.25) < 1e-3, ...
            'First interval a quarter uncovered.');
        slow = d;
        slow.dma_sheath_scale_1 = 0.9973305;
        expect(@() INV.KERNEL_1D(midpoint_grid(90, 110, 2), first, c_first, ...
            imp, slow), 'sootMosaic:KERNEL_1D:DrawEnvelope');
        % Without the saved envelope the interval check alone refuses it
        expect(@() INV.KERNEL_1D(midpoint_grid(90, 110, 2), ...
            rmfield(first, 'mask'), c_first, imp, slow), ...
            'sootMosaic:KERNEL_1D:DrawEnvelope');
        % Bins that reach before the count array, another classifier model,...
        %     ...a bound outside [0, 1) and mixing without a command
        early = on;
        early.time_s = early.time_s-6;
        expect(@() INV.KERNEL_1D(g, early, c, imp, d), ...
            'sootMosaic:KERNEL_1D:DrawEnvelope');
        early = off;
        early.time_s = early.time_s-6;
        expect(@() INV.KERNEL_1D(g, early, c_off, imp, d), ...
            'sootMosaic:KERNEL_1D:DrawEnvelope');
        other = c;
        other.dma_scan.model = 'static';
        expect(@() INV.KERNEL_1D(g, on, other, imp, d), ...
            'sootMosaic:KERNEL_1D:TransitModel');
        other = c;
        other.dma_scan.uncovered_response_max_1 = 1;
        expect(@() INV.KERNEL_1D(g, on, other, imp, d), ...
            'sootMosaic:KERNEL_1D:UncoveredResponse');
        bare = rmfield(on, 'history');
        expect(@() INV.KERNEL_1D(g, bare, c, imp, d), ...
            'sootMosaic:KERNEL_1D:History');
    end

    function bin_convergence()
        % Counts of a bin of 0.2 s and of 0.4 s against the sum over the...
        %     ...bins of 0.1 s inside it, as the largest difference over the...
        %     ...bins relative to the largest count. The source cells are as...
        %     ...wide as the bins
        g = midpoint_grid(40, 400, 60);
        x = lognormal(log10(g.elements), 150, 1.5);
        widths = [0.1, 0.2, 0.4];
        gap = zeros(2, 2);
        for smooth = 1:2
            d = struct('charge_e', 1, 'diffusing_1', smooth == 1);
            y = cell(1, 3);
            bins = cell(1, 3);
            for j = 1:3
                [o, c] = command_observation(widths(j), true, ...
                    'plug_transit_average');
                y{j} = INV.KERNEL_1D(g, o, c, imp, d)*x;
                bins{j} = o.record_bins;
            end
            % Counts of the bins of 0.1 s on the whole record
            whole = zeros(600, 1);
            whole(bins{1}) = y{1};
            for j = 2:3
                m = round(widths(j)/widths(1));
                fine = sum(reshape(whole, m, []), 1)';
                % Wide bins whose fine bins are all kept
                use = (bins{j}-1)*m+1 >= bins{1}(1);
                check(nnz(use) > 0.9*numel(use), 'Most wide bins compare.');
                gap(smooth, j-1) = max(abs(y{j}(use)-fine(bins{j}(use))))/ ...
                    max(fine);
            end
        end
        % The diffusing transfer function is smooth, so the difference falls...
        %     ...at least with the square of the width
        check(gap(1, 1) < 2e-3 && gap(1, 2) < 1e-2 && ...
            gap(1, 1) < gap(1, 2)/3, 'Second order with diffusion.');
        % The nondiffusing triangle has corners, where the difference falls...
        %     ...with the width without a fixed order
        check(gap(2, 1) < gap(2, 2) && gap(2, 2) < 3e-2, ...
            'Falling difference without diffusion.');
    end

    function forward_counts()
        % Counts of 2000 cm^-3 in a lognormal at 100 nm, GSD 1.3, generated...
        %     ...here on the full detector clock of 600 bins of 0.1 s with...
        %     ...0.5 cm3 each. A bin is the integral over its detector...
        %     ...interval, by four Gauss points, of the static response of...
        %     ...singly charged particles at the voltage averaged over the...
        %     ...transit that ends a delay of 1 s earlier. Command, transit...
        %     ...time and average are written out here, with 100 V before...
        %     ...the count array
        truth = [2000, 100, 1.3];
        transit = pi*(0.01961^2-0.00937^2)*0.44369/(2.8/60000);
        tau_r = 40/log(30);
        primitive = @(t) 100*min(t, 14)+100*tau_r*expm1(min(40, ...
            max(0, t-14))/tau_r)+3000*max(0, t-54);
        averaged = @(t) (primitive(t)-primitive(t-transit))/transit;
        fine = midpoint_grid(30, 450, 600);
        dm = fine.elements*1e-9;
        [mu, ~, cc, params] = INV.GAS(296.15, 101325, dm, cfg);
        z = params.constants.e_c*cc./(3*pi*mu*dm);
        factor = INV.CHARGE_FRAC(dm, 1, 296.15, 101325, struct('Config', cfg)).* ...
            INV.PENETRATION(dm, 296.15, 101325, 0.3/60000, cfg, 'internal').* ...
            INV.PENETRATION(dm, 296.15, 101325, 0.3/60000, cfg, 'dma_proxy').* ...
            INV.CPC_EFF(dm, cfg)./(1+(dm/imp.d50_m).^9);
        number = truth(1)*lognormal(log10(fine.elements), truth(2), truth(3))/ ...
            1000.*fine.dr().*factor;
        nodes = [-0.861136311594053, -0.339981043584856, ...
            0.339981043584856, 0.861136311594053];
        weights = [0.347854845137454, 0.652145154862546, ...
            0.652145154862546, 0.347854845137454]/2;
        counts = zeros(600, 1);
        for j = 1:600
            for q = 1:4
                t = (j-0.5)*0.1+0.05*nodes(q);
                v = averaged(t-1);
                counts(j) = counts(j)+0.5*weights(q)* ...
                    sum(number.*INV.TFER_DMA(z, v, 1, cfg));
            end
        end
        [top, peak] = max(counts);
        check(top > 0 && peak > 200 && peak < 500 && counts(end) < 1e-3*top, ...
            'The peak lies inside the record.');
        % The kernel of the recorded command gives back number, median and GSD
        [o, c] = command_observation(0.1, false, 'plug_transit_average');
        near(o.sample_volume_cm3, 0.5*ones(numel(o.values), 1), 1e-12);
        g = midpoint_grid(30, 450, 150);
        d = struct('charge_e', 1);
        y = counts(o.record_bins);
        found = fit_lognormal(g, INV.KERNEL_1D(g, o, c, imp, d), y);
        check(all(abs(found./truth-1) < 1e-4), ...
            'Recovered number, median and GSD.');
        % A ramp stretched from the start to the end of the count array,...
        %     ...without transit, reads the same counts more than 30 percent...
        %     ...too large, near the diameter of its voltage in the peak bin
        stretched = 100*exp(log(30)*o.classifier_time_s/60);
        old = observation(stretched, o.sample_volume_cm3);
        biased = fit_lognormal(g, INV.KERNEL_1D(g, old, c, imp, d), y);
        expected = interp1(log(z), fine.elements, ...
            log((2.5/60000)*log(0.01961/0.00937)/(2*pi*0.44369* ...
            stretched(o.record_bins == peak))));
        check(log(biased(2)/truth(2)) > 0.3 && ...
            abs(log(biased(2)/expected)) < 0.05 && ...
            biased(1) < 0.7*truth(1) && biased(3) < 0.95*truth(3), ...
            'Median, number and width under the stretched ramp.');
        % The static diagnostic on the right clock still misses the lag
        [s, c_static] = command_observation(0.1, false, 'static');
        lagging = fit_lognormal(g, INV.KERNEL_1D(g, s, c_static, imp, d), ...
            counts(s.record_bins));
        check(log(lagging(2)/truth(2)) > 0.15 && lagging(2) < biased(2), ...
            'Median under the static classifier.');
    end

    function found = fit_lognormal(g, a, y)
        % Number (cm^-3), median (nm) and GSD of the lognormal whose kernel...
        %     ...counts lie closest to y in least squares
        logd = log10(g.elements);
        shape = @(p) exp(-0.5*((logd-p(1))/exp(p(2))).^2)/(sqrt(2*pi)*exp(p(2)));
        score = (a'*y)./max(sqrt(sum(a.^2, 1))', realmin);
        [~, at] = max(score);
        p = fminsearch(@(p) misfit(a*shape(p), y), [logd(at), log(log10(1.2))], ...
            optimset('Display', 'off', 'TolX', 1e-10, 'TolFun', 1e-14, ...
            'MaxIter', 4000, 'MaxFunEvals', 4000));
        m = a*shape(p);
        found = [(m'*y)/(m'*m), 10^p(1), 10^exp(p(2))];
    end

    function value = misfit(m, y)
        % Squared distance of y from the best multiple of m
        value = sum((y-m*((m'*y)/(m'*m))).^2);
    end

    function scan_area_interior()
        % Up-scan area factor of the ramp interior. Rows are sheath and...
        %     ...aerosol flow (L/min), t_f/tau_r and the time-area excess...
        %     ...(percent) of an independent laminar trajectory simulation...
        %     ...(forward trajectories of nondiffusing particles in fully...
        %     ...developed annular flow, counted at the exit) at the 83...
        %     ...interior settings of the recorded scans. The factor of the...
        %     ...observation agrees within 0.05 percentage points. The...
        %     ...method is Collins et al. (2004, Eq. 9), evaluated from the...
        %     ...trajectories of Mamakos et al. (2008, Eqs. 10a, 11a-11b)
        rows = [2.5, 0.3, 0.308204, 1.95977; 2.5, 0.3035, 0.293470, 1.84313; 2.5, 0.299, 0.280703, 1.75866; ...
            2.5, 0.305, 0.276245, 1.71449; 2.5, 0.305, 0.264907, 1.63300; 2.5, 0.305, 0.251977, 1.54189; ...
            3, 0.2975, 0.276508, 1.82636; 3, 0.2995, 0.259043, 1.68794; 3, 0.304, 0.251379, 1.62294; ...
            3, 0.304, 0.244083, 1.56783; 3, 0.2995, 0.242758, 1.56538; 3, 0.301, 0.235525, 1.50910; ...
            3, 0.3105, 0.229919, 1.45503; 4, 0.307, 0.181237, 1.20152; 4, 0.307, 0.173817, 1.14718; ...
            4, 0.2995, 0.163375, 1.07620; 4.5, 0.3025, 0.176722, 1.20582; 4.5, 0.306, 0.161796, 1.08983; ...
            4.5, 0.303, 0.145936, 0.97371; 5, 0.3045, 0.129006, 0.86994; 6, 0.2985, 0.131195, 0.92457; ...
            6, 0.2995, 0.099751, 0.68581; 8, 0.299, 0.070159, 0.49699; 9, 0.3, 0.088166, 0.64676; ...
            10, 0.307, 0.060294, 0.43756; 10, 0.3045, 0.053777, 0.38854; 12, 0.305, 0.065504, 0.49160; ...
            12, 0.307, 0.053481, 0.39658; 15, 0.308, 0.056891, 0.43638; 15, 0.308, 0.054285, 0.41568; ...
            15, 0.3075, 0.048112, 0.36614; 15, 0.305, 0.049253, 0.37563; 2.5, 0.301, 0.215402, 1.29329; ...
            2.5, 0.3015, 0.202568, 1.20633; 2.5, 0.301, 0.192032, 1.13661; 2.5, 0.3015, 0.181114, 1.06382; ...
            2.5, 0.303, 0.175988, 1.02905; 2.5, 0.298, 0.172625, 1.01208; 2.5, 0.302, 0.170334, 0.99307; ...
            2.5, 0.299, 0.163926, 0.95511; 2.5, 0.296, 0.155517, 0.90376; 2.5, 0.308, 0.148037, 0.84653; ...
            3, 0.314, 0.185069, 1.13439; 3, 0.3, 0.171813, 1.05718; 3, 0.2985, 0.161296, 0.98686; ...
            3, 0.31, 0.151521, 0.91179; 3, 0.314, 0.145492, 0.86905; 3, 0.307, 0.142882, 0.85717; ...
            4, 0.297, 0.129351, 0.83371; 4, 0.324, 0.101373, 0.62738; 4.5, 0.3, 0.122344, 0.80430; ...
            4.5, 0.303, 0.111645, 0.72663; 4.5, 0.307, 0.102119, 0.65814; 4.5, 0.302, 0.094916, 0.61074; ...
            4.5, 0.303, 0.092026, 0.59043; 5, 0.319, 0.085357, 0.55152; 6, 0.3, 0.094468, 0.64654; ...
            6, 0.299, 0.088884, 0.60613; 6, 0.303, 0.083905, 0.56837; 6, 0.301, 0.076026, 0.51256; ...
            6, 0.294, 0.064567, 0.43325; 7, 0.3145, 0.056702, 0.38433; 7, 0.3, 0.054729, 0.37360; ...
            9, 0.302, 0.056846, 0.40544; 9, 0.301, 0.053011, 0.37716; 9, 0.298, 0.049817, 0.35402; ...
            9, 0.2985, 0.044460, 0.31434; 9, 0.302, 0.042434, 0.29879; 9, 0.3065, 0.039782, 0.27881; ...
            11, 0.318, 0.027197, 0.19333; 12, 0.2985, 0.045955, 0.33980; 12, 0.3, 0.042246, 0.31093; ...
            12, 0.303, 0.039336, 0.28834; 12, 0.3025, 0.034007, 0.24812; 15, 0.299, 0.041838, 0.31738; ...
            15, 0.302, 0.035188, 0.26490; 15, 0.3, 0.035268, 0.26578; 15, 0.305, 0.037808, 0.28503; ...
            15, 0.298, 0.034521, 0.26032; 15, 0.3, 0.027876, 0.20844; 15, 0.301, 0.029243, 0.21901; ...
            15, 0.304, 0.026992, 0.20121; 15, 0.303, 0.025068, 0.18662];
        worst = 0;
        for j = 1:size(rows, 1)
            o = area_observation(rows(j, 1), rows(j, 2), rows(j, 3), ...
                'laminar_lag_average');
            worst = max(worst, abs(100*(o.area_factor_1-1)-rows(j, 4)));
        end
        check(worst < 0.05, 'Area factor against the trajectory simulation.');
        % Interior time-area benchmarks, 1.938710 percent and 0.380053...
        %     ...percent
        o = area_observation(2.5, 0.3, 0.3082036, 'laminar_lag_average');
        check(abs(100*(o.area_factor_1-1)-1.938710) < 1e-3, ...
            'Area excess at 2.5/0.3 L/min.');
        o = area_observation(15, 0.3, 0.05, 'laminar_lag_average');
        check(abs(100*(o.area_factor_1-1)-0.380053) < 1e-3, ...
            'Area excess at 15/0.3 L/min.');
        % First order in t_f/tau_r, 0.0520485 and 0.0728363
        o = area_observation(2.5, 0.3, 1e-3, 'laminar_lag_average');
        check(abs((o.area_factor_1-1)/1e-3-0.0520485) < 2e-4, ...
            'First-order coefficient at 2.5/0.3 L/min.');
        o = area_observation(15, 0.3, 1e-3, 'laminar_lag_average');
        check(abs((o.area_factor_1-1)/1e-3-0.0728363) < 2e-4, ...
            'First-order coefficient at 15/0.3 L/min.');
        % Plug flow and the static diagnostic leave the area as it is
        o = area_observation(2.5, 0.3, 0.3, 'plug_transit_average');
        check(o.area_factor_1 == 1, 'Plug area.');
        o = area_observation(2.5, 0.3, 0.3, 'static');
        check(o.area_factor_1 == 1, 'Static area.');
    end

    function scan_area_convergence()
        % The fixed quadrature of the factor against a separate adaptive...
        %     ...calculation (integral and fzero) over the flow and ramp...
        %     ...envelope of the recorded scans, flows scaled by 0.98 and...
        %     ...1.02 (sheath) and 0.95 and 1.05 (aerosol), within 2e-5. The...
        %     ...method is Collins et al. (2004, Eq. 9), evaluated from the...
        %     ...trajectories of Mamakos et al. (2008, Eqs. 10a, 11a-11b)
        g = (0.00937/0.01961)^2;
        settings = [2.5*0.98, 0.244*0.95, 0.7; 2.5*1.02, 0.32*1.05, 0.31; ...
            3, 0.3, 0.15; 9, 0.3, 0.06; 15*0.98, 0.32*1.05, 0.025; ...
            15*1.02, 0.244*0.95, 0.07];
        for j = 1:size(settings, 1)
            o = area_observation(settings(j, 1), settings(j, 2), ...
                settings(j, 3), 'laminar_lag_average');
            reference = adaptive_area(g, ...
                settings(j, 2)/sum(settings(j, 1:2)), settings(j, 3));
            check(abs(o.area_factor_1-reference) < 2e-5, ...
                'Area factor against the adaptive calculation.');
        end
    end

    function f = adaptive_area(g, inlet, a)
        % Area factor of a balanced classifier by adaptive quadrature and...
        %     ...root finding. The method is Collins et al. (2004, Eq. 9),...
        %     ...evaluated from the trajectories of Mamakos et al. (2008,...
        %     ...Eqs. 10a, 11a-11b)
        lg = log(g);
        part = @(w) w-w.^2/2-(1-g)/lg*(w.*log(w)-w);
        total = part(1)-part(g);
        u = @(w) max(0, 1-w-(1-g)*log(min(1, max(g, w)))/lg)*(1-g)/total;
        position = @(q) fzero(@(w) (part(1)-part(w))/total-q, [g, 1], ...
            optimset('TolX', 1e-15));
        edge = position(inlet);
        f = integral(@width, 1-inlet, 1, 'RelTol', 1e-10)/ ...
            integral(@(q) log(q./(q-inlet)), 1-inlet, 1, 'RelTol', 1e-12);

        function v = width(q)
            % Log width of the transmitted mobility band at outlet fraction...
                % ...q, from the edge-path roots (Mamakos et al. 2008, Eqs....
                % ...10a, 11a-11b)
            v = zeros(size(q));
            for node = 1:numel(q)
                wo = position(q(node));
                v(node) = log(root(1, wo)/root(edge, wo));
            end
        end

        function p = root(wi, wo)
            % Path parameter whose axial travel equals the column transit,...
                % ...by root finding (Mamakos et al. 2008, Eqs. 10a, 11a-11b)
            axial = @(p) integral(@(s) u(wo+p*(1-exp(-s))), 0, ...
                -log(1-(wi-wo)/p), 'AbsTol', 1e-13, 'RelTol', 1e-12)-a;
            low = (wi-wo)*(1+1e-12);
            high = 2*max(wi-wo, (1-g)/a);
            while axial(high) > 0, high = 2*high; end
            p = fzero(axial, [low, high], optimset('TolX', 1e-15));
        end
    end

    function scan_area_cells()
        % Source cells take the area factor of the mobility they classify...
        %     ...only with dma_scan.area_correction. Cells well inside the...
        %     ...ramp take the interior f within 1e-5, the computed paths meet...
        %     ...it within 1e-6, and streamed rows equal the full operator....
        %     ...With the key false or absent the kernel is the same, also for...
        %     ...a ramp too fast for the factor. The method is Collins et al....
        %     ...(2004, Eq. 9), evaluated from the trajectories of Mamakos et...
        %     ...al. (2008, Eqs. 10a, 11a-11b)
        shape = [80, 14, 40, 100, 3000];
        [o, c] = command_observation(0.1, true, 'laminar_lag_average', shape);
        g = midpoint_grid(30, 450, 60);
        d = struct('charge_e', 1);
        c.dma_scan.area_correction = false;
        [a_off, info_off] = INV.KERNEL_1D(g, o, c, imp, d);
        check(all(info_off.timing.area_scale_1 == 1) && ...
            info_off.timing.area_factor_1 > 1, 'Switch off, cells unchanged.');
        c_absent = c;
        c_absent.dma_scan = rmfield(c_absent.dma_scan, 'area_correction');
        [a_absent, info_absent] = INV.KERNEL_1D(g, o, c_absent, imp, d);
        check(isequal(a_absent, a_off) && isequal(info_absent.operator_1, ...
            info_off.operator_1), 'Key false and key absent give one kernel.');
        streamed_off = INV.KERNEL_1D(g, o, c, imp, d, struct('row_block_bins', 37));
        streamed_absent = INV.KERNEL_1D(g, o, c_absent, imp, d, ...
            struct('row_block_bins', 37));
        check(isequal(streamed_off, streamed_absent), ...
            'Streamed rows with the key false and absent are equal.');
        c.dma_scan.area_correction = true;
        [a_on, info_on] = INV.KERNEL_1D(g, o, c, imp, d);
        t = info_on.timing;
        edges = t.source_edges_s;
        centers = (edges(1:end-1)+edges(2:end))/2;
        transit = t.column_transit_s;
        inside = centers > 14+3*transit & centers <= 54-transit;
        check(any(inside) && ...
            all(abs(t.area_scale_1(inside)-t.area_factor_1) < 1e-5) && ...
            t.area_profile_gap_1 < 1e-6 && all(isfinite(t.area_scale_1)), ...
            'Cell factors in the interior and across the record.');
        near(full(info_on.operator_1), full(info_off.operator_1* ...
            spdiags(t.area_scale_1, 0, numel(centers), numel(centers))), 1e-15);
        check(norm(a_on-a_off, 1) > 0, 'The kernel follows the cells.');
        streamed = INV.KERNEL_1D(g, o, c, imp, d, struct('row_block_bins', 37));
        near(streamed, a_on, 1e-10*max(abs(a_on(:))));
        % A ramp too fast for the wall path (t_f/tau_r 3.4) leaves the...
        %     ...factor undefined, and the switch refuses the scan
        [q, cq] = command_observation(0.1, false, 'laminar_lag_average', ...
            [36, 12, 12, 100, 10000]);
        check(isnan(q.area_factor_1), 'Undefined area of a fast ramp.');
        cq.dma_scan.area_correction = false;
        a_fast_off = INV.KERNEL_1D(g, q, cq, imp, d);
        cq_absent = cq;
        cq_absent.dma_scan = rmfield(cq_absent.dma_scan, 'area_correction');
        a_fast_absent = INV.KERNEL_1D(g, q, cq_absent, imp, d);
        check(all(isfinite(a_fast_off(:))) && ...
            isequal(a_fast_off, a_fast_absent), ...
            'A fast ramp runs with the key false and absent.');
        cq.dma_scan.area_correction = true;
        expect(@() INV.KERNEL_1D(g, q, cq, imp, d), ...
            'sootMosaic:KERNEL_1D:ScanArea');
    end

    function scan_area_assembly()
        % Assembly check, not a physical validation, of the method of...
        %     ...Collins et al. (2004, Eq. 9) as evaluated here. Counts...
        %     ...computed here under the same window and the cell factors the...
        %     ...kernel...
        %     ...reports give back the number with the switch on and read...
        %     ...it high by about f with the switch off
        truth = [2000, 100, 1.3];
        [o, c] = command_observation(0.1, false, 'laminar_lag_average');
        tau_r = 40/log(30);
        w = o.transit_window_s;
        f = o.area_factor_1;
        primitive = @(t) 100*min(t, 14)+100*tau_r*expm1(min(40, ...
            max(0, t-14))/tau_r)+3000*max(0, t-54);
        averaged = @(t) (primitive(t)-primitive(t-w))/w;
        c.dma_scan.area_correction = true;
        [~, made] = INV.KERNEL_1D(midpoint_grid(30, 450, 20), o, c, imp, ...
            struct('charge_e', 1));
        c.dma_scan.area_correction = false;
        edges = made.timing.source_edges_s;
        profile = @(t) interp1((edges(1:end-1)+edges(2:end))/2, ...
            made.timing.area_scale_1, t, 'linear', 1);
        fine = midpoint_grid(30, 450, 600);
        dm = fine.elements*1e-9;
        [mu, ~, cc, params] = INV.GAS(296.15, 101325, dm, cfg);
        z = params.constants.e_c*cc./(3*pi*mu*dm);
        factor = INV.CHARGE_FRAC(dm, 1, 296.15, 101325, struct('Config', cfg)).* ...
            INV.PENETRATION(dm, 296.15, 101325, 0.3/60000, cfg, 'internal').* ...
            INV.PENETRATION(dm, 296.15, 101325, 0.3/60000, cfg, 'dma_proxy').* ...
            INV.CPC_EFF(dm, cfg)./(1+(dm/imp.d50_m).^9);
        number = truth(1)*lognormal(log10(fine.elements), truth(2), truth(3))/ ...
            1000.*fine.dr().*factor;
        nodes = [-0.861136311594053, -0.339981043584856, ...
            0.339981043584856, 0.861136311594053];
        weights = [0.347854845137454, 0.652145154862546, ...
            0.652145154862546, 0.347854845137454]/2;
        counts = zeros(600, 1);
        for j = 1:600
            for q = 1:4
                t = (j-0.5)*0.1+0.05*nodes(q)-1;
                counts(j) = counts(j)+0.5*weights(q)*profile(t)* ...
                    sum(number.*INV.TFER_DMA(z, averaged(t), 1, cfg));
            end
        end
        y = counts(o.record_bins);
        g = midpoint_grid(30, 450, 150);
        d = struct('charge_e', 1);
        off = fit_lognormal(g, INV.KERNEL_1D(g, o, c, imp, d), y);
        c.dma_scan.area_correction = true;
        on = fit_lognormal(g, INV.KERNEL_1D(g, o, c, imp, d), y);
        check(all(abs(on./truth-1) < 1e-3), ...
            'Number, median and GSD with the switch.');
        check(off(1)/truth(1) > 1+0.8*(f-1) && off(1)/truth(1) < f+1e-3, ...
            'Number high by about f without the switch.');
    end

    function o = area_observation(sheath, aerosol, ratio, model)
        % Observation of a 120 s record with 12 s holds at the given flows...
        %     ...(L/min, excess equal to sheath) and t_f/tau_r, for the area...
        %     ...factor of Collins et al. (2004, Eq. 9)
        transit = pi*(0.01961^2-0.00937^2)*0.44369/((sheath+aerosol)/60000);
        fields = data;
        fields.scan = rmfield(fields.scan, 'up_time_s');
        fields.scan.dma_sheath_flow_lpm = sheath;
        fields.scan.dma_excess_flow_lpm = sheath;
        fields.scan.dma_aerosol_flow_lpm = aerosol;
        fields.scan.counting_flow_lpm = 0.3;
        fields.scan.delay_s = 1;
        fields.scan.bin_time_s = 0.5;
        fields.scan.scan_mode = 'wide_range';
        fields.scan.history_source = 'synthetic';
        fields.scan.count_duration_s = 120;
        fields.scan.ramp_start_s = 12;
        fields.scan.ramp_duration_s = 96;
        fields.scan.low_hold_s = 12;
        fields.scan.high_hold_s = 12;
        fields.scan.voltage_low_v = 5;
        fields.scan.voltage_high_v = 5*exp(96*ratio/transit);
        oc = UTILS.LOAD_MAIN_INV_CONFIG(file, fields);
        oc.mode = 'smps_1d';
        oc.smps_1d.route = 'A';
        oc.scan_response.enabled = false;
        oc.dma_scan.model = model;
        oc.dma_scan.split_length_cm = [];
        oc.dma_scan.tee_length_cm = [];
        oc.uncertainty.kernel_term_ranges = {};
        scan = struct('source_kind', 'smps_database', 'scan_index', 1, ...
            'flags', {{}}, 'dead_time', struct('values', zeros(240, 1)));
        scan.channels = struct('values', zeros(240, 1), ...
            'quantity', 'raw counts', 'time_s', (0:239)'*0.5);
        scan.data = fields;
        o = INV.OBSERVATION(scan, oc);
    end

    function [o, c] = command_observation(dt, enabled, model, shape, terms)
        % Route A observation of a count array with a low hold, a ramp and a...
        %     ...high hold to its end, a delay of 1 s and its resolved...
        %     ...configuration. shape is the count duration, the low hold and...
        %     ...the ramp duration (s) with the low and high voltage (V), by...
        %     ...default 60 s, 14 s, 40 s, 100 V and 3 kV. terms replaces the...
        %     ...drawn kernel terms of the configuration
        if nargin < 4 || isempty(shape), shape = [60, 14, 40, 100, 3000]; end
        n = round(shape(1)/dt);
        fields = data;
        fields.scan = rmfield(fields.scan, 'up_time_s');
        fields.scan.counting_flow_lpm = 0.3;
        fields.scan.delay_s = 1;
        fields.scan.bin_time_s = dt;
        fields.scan.scan_mode = 'wide_range';
        fields.scan.history_source = 'synthetic';
        fields.scan.count_duration_s = shape(1);
        fields.scan.ramp_start_s = shape(2);
        fields.scan.ramp_duration_s = shape(3);
        fields.scan.low_hold_s = shape(2);
        fields.scan.high_hold_s = shape(1)-shape(2)-shape(3);
        fields.scan.voltage_low_v = shape(4);
        fields.scan.voltage_high_v = shape(5);
        c = UTILS.LOAD_MAIN_INV_CONFIG(file, fields);
        c.cpc.unity_bound_citation = 'Synthetic bound for QA only';
        c.cpc.unity_bound_max_deficit = 0.02;
        c.si.cpc.unity_bound_max_deficit = 0.02;
        c.cpc.unity_bound_min_diameter_nm = 1;
        c.si.cpc.unity_bound_min_diameter_nm = 1e-9;
        c.mode = 'smps_1d';
        c.smps_1d.route = 'A';
        c.scan_response.enabled = enabled;
        c.dma_scan.model = model;
        c.dma_scan.split_length_cm = [];
        c.dma_scan.tee_length_cm = [];
        % The declared terms of the case, or the mixing term of the example...
            % ...alone
        if nargin > 4
            c.uncertainty.kernel_term_ranges = terms;
        else
            terms = c.uncertainty.kernel_term_ranges;
            if isstruct(terms), terms = num2cell(terms); end
            c.uncertainty.kernel_term_ranges = ...
                terms(cellfun(@(t) strcmp(t.field, 'tau_s_s'), terms));
        end
        scan = struct('source_kind', 'smps_database', 'scan_index', 1, ...
            'flags', {{}}, 'dead_time', struct('values', zeros(n, 1)));
        scan.channels = struct('values', zeros(n, 1), 'quantity', 'raw counts', ...
            'time_s', (0:n-1)'*dt);
        scan.data = fields;
        o = INV.OBSERVATION(scan, c);
    end

    function v = voltage(dm)
        [mu, ~, cc, params] = INV.GAS(296.15, 101325, dm, cfg);
        z = params.constants.e_c*cc./(3*pi*mu*dm);
        geom = cfg.si.geometry;
        v = cfg.si.scan.dma_sheath_flow_lpm*log(geom.dma_outer_radius_m/ ...
            geom.dma_inner_radius_m)./(2*pi*geom.dma_length_m*z);
    end
end

function s = triangle_quantile(u, lo, mode, hi)
% Quantile of the triangular prior of a diameter scale
cut = (mode - lo)/(hi - lo);
if u < cut
    s = lo + sqrt(u*(hi - lo)*(mode - lo));
else
    s = hi - sqrt((1 - u)*(hi - lo)*(hi - mode));
end
end

function o = observation(voltage_v, volume)
n = numel(voltage_v);
if isscalar(volume), volume = repmat(volume, n, 1); end
o = struct('route', 'A', 'reduced', false, 'quantity', 'raw counts', ...
    'source_kind', 'smps_database', 'values', zeros(n, 1), ...
    'voltage_v', voltage_v(:), 'sample_volume_cm3', volume(:));
end

function g = midpoint_grid(low, high, n)
g = INV.Grid({midpoint_centers(low, high, n)});
end

function d = midpoint_centers(low, high, n)
h = log10(high/low)/n;
d = 10.^(log10(low)+h*((1:n)-0.5));
end

function x = lognormal(logd, median_nm, gsd)
sigma = log10(gsd);
x = 1000/(sqrt(2*pi)*sigma)*exp(-0.5*((logd-log10(median_nm))/sigma).^2);
end

function x = phantom_shape(logd, phantom)
if phantom == 1
    x = 20*lognormal(logd, 120, 1.7);
else
    x = 3*lognormal(logd, 60, 1.5)+2*lognormal(logd, 300, 1.6);
end
end

function median_nm = cmd(g, x)
w = g.dr();
logd = log(g.elements);
a = [ones(size(logd)), logd, logd.^2];
% Fitting the latent lognormal at positive cells
use = x > max(x)*1e-8 & w > 0;
coef = a(use, :)\log(x(use));
median_nm = exp(-coef(2)/(2*coef(3)));
end

function y = poisson(mean_value)
% Inverting the Poisson CDF at the modest means of the step fixture
y = zeros(size(mean_value));
for j = 1:numel(y)
    p = exp(-mean_value(j));
    total = p;
    u = rand;
    k = 0;
    while u > total
        k = k+1;
        p = p*mean_value(j)/k;
        total = total+p;
        if k > 1000
            error('sootMosaic:QA:InvKernelFailed', 'Poisson fixture exceeded its range.');
        end
    end
    y(j) = k;
end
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
error('sootMosaic:QA:InvKernelFailed', 'Expected refusal did not occur.');
end

function check(condition, message)
if ~isscalar(condition) || ~condition
    error('sootMosaic:QA:InvKernelFailed', '%s', message);
end
end
