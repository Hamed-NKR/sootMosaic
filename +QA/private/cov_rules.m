function rows = cov_rules()
% "cov_rules" defines the rows of the suite that apply a fixed numerical rule.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     rows: Rule rows. Each run(level) returns pass, the draws used, the...
%         ...draws of the release level and a summary of the checked...
%         ...numbers. Rows are the exact evidence against a dense Gaussian...
%         ...marginal likelihood, the accuracy of the selected penalty...
%         ...scale, the bias of the number concentration at low counts,...
%         ...the convergence of reported statistics with grid resolution...
%         ...and extent, and the convergence of kernel-draw mixtures when...
%         ...the draw count doubles
% ----------------------------------------------------------------------- %
% Method: Sipkens et al. (2020, part I, p. 8; part II, Eqs. 30-34) for the...
%     ...evidence and the phantom design; Golub et al. (1979) for the...
%     ...generalized cross-validation score; McKay et al. (1979) for Latin...
%     ...hypercube draws. A narrow tandem peak is judged by the...
%     ...latent-population fit and not by a whole-window inversion, so it is...
%     ...not part of the penalty accuracy row.
% Reimplementation from the published methods. Synthetic values only.

lib = cov_lib();
% Lognormal dN/dlog10(d) of count n, median cmd and GSD gsd
ln = @(d, n, cmd, gsd) n/(sqrt(2*pi)*log10(gsd))* ...
    exp(-(log10(d)-log10(cmd)).^2/(2*log10(gsd)^2));
% Shared scenario settings
base = struct('window_nm', [15, 700], 'sheath_lpm', 2.5, ...
    'cells_per_decade', 32, 'grid_nm', [5, 3000], 'count', 1e5);
% Broad phantoms by name
broad = struct( ...
    'unimodal_high', @(d) ln(d, 1, 120, 1.7), ...
    'bimodal', @(d) ln(d, 0.6, 60, 1.5)+ln(d, 0.4, 300, 1.6), ...
    'skewed_soot', @(d) ln(d, 0.67, 90, 1.55)+ln(d, 0.33, 220, 1.8));
% Screen result of one resolved population with nothing above the top
stub = struct('population_test', struct('resolved_1', true, ...
    'rejected_1', false), 'one_population', ...
    struct('above_top_fraction_1', 0));

% Rows of the five rules, each with its run function
r1 = lib.row('evidence_exact', ...
    'Evidence equals the dense Gaussian marginal likelihood', 'both', 'rule');
r1.run = @evidence_exact;
% Exact formulas, so a failure counts at every level
r1.evidence = 'deterministic';
% Accuracy of the selected penalty scale
r2 = lib.row('penalty_scale_accuracy', ...
    'Selected penalty scale against the error-optimal scale', 'both', 'rule');
r2.run = @penalty_accuracy;
% Bias of N at low counts
r3 = lib.row('low_count_bias', ...
    'Bias of the number concentration near 800 counts', 'both', 'rule');
r3.run = @low_count_bias;
% Convergence with the grid
r4 = lib.row('grid_convergence', ...
    'Reported statistics and SDs against the next finer grid', 'both', 'rule');
r4.run = @grid_convergence;
% Convergence of the kernel-draw mixture
r5 = lib.row('kernel_draw_doubling', ...
    'Kernel-draw mixture SD when the draw count doubles', 'both', 'rule');
r5.run = @kernel_doubling;
% All rule rows of the file
rows = [r1, r2, r3, r4, r5];

% ------------------------------------------------------------------ %
    function out = evidence_exact(~)
        % Relative tolerance of the evidence against the dense formula (-)
        tolerance = 1e-8;
        % Largest relative error and number of checked lambdas
        worst = 0;
        points = 0;
        % Two problem shapes of m data and n unknowns
        shapes = [40, 24; 14, 30];
        % Evidence curve of BAYESF against the exact Gaussian marginal...
            % ...likelihood
        for k = 1:2
            [a, b] = smooth_problem(shapes(k, 1), shapes(k, 2), k);
            n = shapes(k, 2);
            m = shapes(k, 1);
            % Second difference prior and the evidence curve of the problem
            l = INV.TIKHONOV_LPR(2, n);
            result = INV.BAYESF(a, b, n, struct('families_1', {{'tk2'}}));
            curve = result.curves_1{1};
            % Prior covariance of the data from the kernel and the prior
            sigma0 = a*((l'*l)\a');
            sigma0 = (sigma0+sigma0')/2;
            % Every seventh lambda of the curve
            for j = 1:7:numel(curve.lambda_cm3)
                % Marginal covariance of the data at this lambda
                sigma = eye(m)+sigma0/curve.lambda_cm3(j)^2;
                sigma = (sigma+sigma')/2;
                % Ill-conditioned covariances are skipped
                if rcond(sigma) < 1e-11, continue; end
                % Log density through the Cholesky factor
                factor = chol(sigma);
                exact = -0.5*(b'*(sigma\b))-sum(log(diag(factor))) ...
                    -m*log(2*pi)/2;
                % Relative error against the exact value (-)
                err = abs(curve.log_evidence_1(j)-exact)/max(1, abs(exact));
                worst = max(worst, err);
                points = points+1;
            end
        end
        % Residual and GCV score of LAMBDA_XCHECK against the direct...
            % ...Tikhonov formulas at three penalty scales
        [a, b] = smooth_problem(40, 20, 3);
        l = INV.TIKHONOV_LPR(2, 20);
        scales = [1e-2; 1e-1; 1];
        check = INV.LAMBDA_XCHECK(a, b, l, scales);
        residual_err = 0;
        gcv_err = 0;
        for j = 1:numel(scales)
            % Influence matrix of the penalized least squares solution
            h = a*((a'*a+scales(j)^2*(l'*l))\a');
            residual = norm(b-h*b)^2;
            % GCV score of Golub et al. (1979) for 40 data
            gcv = 40*residual/trace(eye(40)-h)^2;
            residual_err = max(residual_err, ...
                abs(check.residual2_1(j)-residual)/residual);
            gcv_err = max(gcv_err, abs(check.gcv_1(j)-gcv)/gcv);
        end
        % Summary of the errors
        summary = struct('evidence_max_rel_error', worst, ...
            'evidence_points', points, 'residual_rel_error', residual_err, ...
            'gcv_rel_error', gcv_err, 'tolerance', tolerance);
        % Passes when every error is under the tolerance and at least 20...
            % ...lambdas were checked
        out = struct('pass', worst < tolerance && points >= 20 && ...
            residual_err < tolerance && gcv_err < tolerance, ...
            'draws', 1, 'release_draws', 1, 'summary', summary);
    end

    function [a, b] = smooth_problem(m, n, index)
        % Seeding with the stream of the row and restoring the generator...
            % ...afterwards
        saved = rng;
        restore = onCleanup(@() rng(saved));
        rng(lib.seed('evidence_exact', index, 1), 'twister');
        % Width of the smooth kernel in relative position, wider for the...
            % ...third problem
        width = 0.15+0.1*(index == 3);
        % Smooth kernel of m rows and n columns
        a = exp(-((((1:m)'-0.5)/m-((1:n)-0.5)/n)/width).^2);
        % Smooth truth and data with noise of 0.01
        truth = exp(-(((1:n)'-0.5)/n-0.4).^2/0.02);
        b = a*truth+0.01*randn(m, 1);
    end

% ------------------------------------------------------------------ %
    function out = penalty_accuracy(lv)
        % Release data sets per phantom and the data sets of the level
        release = 200;
        n = max(2, ceil(release*lv.fraction));
        % Broad phantoms by name
        names = fieldnames(broad);
        % Median offset and error ratio per phantom
        offset = zeros(numel(names), 1);
        ratio = zeros(numel(names), 1);
        pass = true;
        % Each phantom is prepared once and drawn repeatedly
        for p = 1:numel(names)
            spec = base;
            spec.shape = broad.(names{p});
            sc = lib.prepare(spec, lv);
            % Truth on the inversion grid, averaged over four fine cells
            truth = mean(reshape(sc.x_fine, 4, []), 1)';
            % Cells inside the window
            inside = sc.grid.elements(:) >= sc.window_nm(1) & ...
                sc.grid.elements(:) <= sc.window_nm(2);
            % Offset (decades) and errors of the selected and the optimal scale
            shift = zeros(n, 1);
            err_sel = zeros(n, 1);
            err_opt = zeros(n, 1);
            % Each draw is inverted and the scale of least error is searched
            for k = 1:n
                o = lib.draw(sc, lib.seed(['penalty_' names{p}], k, 1));
                r = lib.invert(sc, o);
                sel = r.selected;
                aw = sc.a./r.sd;
                bw = o.values(:)./r.sd;
                % Relative error inside the window
                relative = @(x) norm(x(inside)-truth(inside))/ ...
                    norm(truth(inside));
                % Solution at a given log10 penalty scale with the whitened...
                    % ...kernel
                solve = @(t) INV.TIKHONOV(aw, bw, 10^t, 2, sc.grid, 1);
                score = @(t) relative(solve(t));
                % Coarse scan around the selected scale (decades), then a...
                    % ...bounded search near the minimum
                coarse = log10(sel.lambda_cm3)+(-3:0.5:3);
                values = arrayfun(score, coarse);
                [~, at] = min(values);
                low = coarse(max(at-1, 1));
                high = coarse(min(at+1, numel(coarse)));
                [t_opt, e_opt] = fminbnd(score, low, high, ...
                    optimset('TolX', 0.01));
                % Offset of the selected scale from the optimal scale (decades)
                shift(k) = log10(sel.lambda_cm3)-t_opt;
                err_sel(k) = relative(sel.map_cm3_inv);
                err_opt(k) = e_opt;
            end
            % Median offset and ratio of the 90 percent quantiles of the...
                % ...errors (-)
            offset(p) = median(shift);
            ratio(p) = quantile_90(err_sel)/quantile_90(err_opt);
            % Passes with a median offset of at most 0.5 decades and an...
                % ...error ratio of at most 1.3
            pass = pass && abs(offset(p)) <= 0.5 && ratio(p) <= 1.3;
        end
        % Summary of the phantoms
        summary = struct('phantoms', {names'}, 'median_offset_decades', ...
            offset', 'p90_error_ratio', ratio', 'draws_each', n);
        out = struct('pass', pass, 'draws', n*numel(names), ...
            'release_draws', release*numel(names), 'summary', summary);
    end

    function q = quantile_90(x)
        % 90 percent quantile of the sorted sample
        x = sort(x(:));
        q = x(min(numel(x), ceil(0.9*numel(x))));
    end

% ------------------------------------------------------------------ %
    function out = low_count_bias(lv)
        % Release data sets and the data sets of the level
        release = 200;
        n = max(2, ceil(release*lv.fraction));
        % Scenario of about 800 counts
        spec = base;
        spec.count = 800;
        spec.shape = broad.unimodal_high;
        sc = lib.prepare(spec, lv);
        % Relative bias of N for each draw (-)
        bias = zeros(n, 1);
        for k = 1:n
            o = lib.draw(sc, lib.seed('low_count_bias', k, 1));
            r = lib.invert(sc, o);
            % Moments of the inversion in the window
            m = INV.MOMENTS(sc.grid, r.selected.map_cm3_inv, [], ...
                sc.window_nm, sc.cfg);
            bias(k) = m.N_cm3_inv/sc.truth.N-1;
        end
        % Median bias and its limit of 0.02 (-)
        summary = struct('median_bias', median(bias), 'draws', n, ...
            'limit', 0.02);
        % Passes when the median bias is below 2 percent
        out = struct('pass', abs(median(bias)) < 0.02, 'draws', n, ...
            'release_draws', release, 'summary', summary);
    end

% ------------------------------------------------------------------ %
    function out = grid_convergence(lv)
        % Release data sets (-)
        release = 20;
        % Data sets of the level
        n = lib.rule_draws(max(2, ceil(release*lv.fraction)), lv);
        % Phantoms of the rule
        names = {'unimodal_high', 'bimodal'};
        pass = true;
        % Largest shifts and SD change of each phantom
        expected_shift = zeros(1, numel(names));
        measured_shift = zeros(1, numel(names));
        sd_change = zeros(1, numel(names));
        passes = zeros(1, numel(names));
        % Each phantom and data set
        for p = 1:numel(names)
            spec = base;
            spec.shape = broad.(names{p});
            sc = lib.prepare(spec, lv);
            % Cache of kernels by grid
            cache = struct('key', {}, 'a', {}, 'expected', {});
            for k = 1:n
                o = lib.draw(sc, lib.seed(['grid_' names{p}], k, 1));
                % Convergence report with the inversion evaluated on each grid
                report = INV.GRID_CONVERGE(sc.grid, @evaluate, sc.cfg);
                % Shift of the first comparison on the first data set
                if k == 1
                    expected_shift(p) = max(report.comparisons{1} ...
                        .resolution.shift_sd);
                    expected_shift(p) = max(expected_shift(p), ...
                        max(report.comparisons{1}.extent.shift_sd));
                end
                % Largest shift and SD change of the second comparison over...
                    % ...the data sets
                measured_shift(p) = max([measured_shift(p); ...
                    report.comparisons{2}.resolution.shift_sd; ...
                    report.comparisons{2}.extent.shift_sd]);
                sd_change(p) = max([sd_change(p); ...
                    report.comparisons{2}.resolution.sd_change_1; ...
                    report.comparisons{2}.extent.sd_change_1; ...
                    report.comparisons{1}.resolution.sd_change_1; ...
                    report.comparisons{1}.extent.sd_change_1]);
                % Data sets that pass
                passes(p) = passes(p)+report.pass;
                pass = pass && report.pass;
            end
        end
        % Summary of the shifts
        summary = struct('phantoms', {names}, ...
            'max_shift_sd_expected', expected_shift, ...
            'max_shift_sd_measured', measured_shift, ...
            'max_sd_change', sd_change, 'data_sets_passed', passes, ...
            'data_sets_each', n);
        % Passes when every data set passes
        out = struct('pass', pass, 'draws', n*numel(names), ...
            'release_draws', release*numel(names), 'summary', summary);

        function result = evaluate(g, source)
            % Key of the grid from its cell count and first edge
            key = sprintf('%d_%.6g', g.Ne, g.edges{1}(1));
            % The kernel of each grid is built once
            slot = find(strcmp({cache.key}, key), 1);
            if isempty(slot)
                cache(end+1).key = key;
                cache(end).a = lib.kernel(g, sc.obs, sc.cfg, ...
                    sc.impactor, sc.kernel_draw);
                slot = numel(cache);
            end
            % Observed counts or the expected counts for the comparison
            data = o;
            if strcmp(source, 'expected'), data.values = sc.expected; end
            % Inversion on this grid with its kernel
            local = sc;
            local.a = cache(slot).a;
            local.grid = g;
            fit = lib.invert(local, data);
            % Statistics of the inversion on this grid
            result = reported(g, fit.selected, sc);
        end
    end

    function result = reported(g, selected, sc)
        % Moments with a one-population screen
        m = INV.MOMENTS(g, selected.map_cm3_inv, ...
            selected.covariance_cm6_inv, sc.window_nm, sc.cfg, ...
            struct('peak_fit', stub));
        result = statistics_of(m);
    end

    function result = statistics_of(m)
        % z of the 95 percent two-sided normal interval (-)
        z = 1.959963984540054;
        % Interval of N, GM and GSD
        iv = m.interval(1:3, :);
        % Values with GM and GSD in log10 units
        value = [m.N_cm3_inv; log10(m.GM_nm); log10(m.GSD_1)];
        % SD from the half width of the 95 percent interval
        sd = [diff(iv(1, :)); diff(log10(iv(2, :))); ...
            diff(log10(iv(3, :)))]/(2*z);
        result = struct('value', value, 'sd', sd);
    end

% ------------------------------------------------------------------ %
    function out = kernel_doubling(lv)
        % Release data sets (-)
        release = 200;
        n = lib.rule_draws(max(2, ceil(release*lv.fraction)), lv);
        % Starting draw count, smaller at the lower levels
        unit = 20;
        if lv.fraction < 0.15, unit = 4; end
        if lv.fraction < 0.03, unit = 2; n = lib.rule_draws(2, lv); end
        % Tolerance of the SD change when the draw count doubles (-)
        tol = 0.05;
        spec = base;
        spec.shape = broad.unimodal_high;
        % Channels per decade of the scan
        spec.channels_per_decade = 48;
        sc = lib.prepare(spec, lv);
        % One data set shared by all kernel draws
        o = lib.draw(sc, lib.seed('kernel_doubling_data', 1, 1));
        % Relative SD change of N, GM and GSD at the first and second...
            % ...doubling (-)
        change = zeros(n, 6);
        % Each randomization draws kernels at one, two and four times the...
            % ...start count
        for k = 1:n
            sds = zeros(3, 3);
            for s = 1:3
                % Draw count of the step
                count = unit*2^(s-1);
                % Kernel draws of this step
                draws = lib.kernel_draws(count, ...
                    lib.seed('kernel_doubling', k, s), sc.kernel_draw);
                % Solutions and covariances of every kernel draw
                states = zeros(sc.grid.Ne, count);
                covs = zeros(sc.grid.Ne, sc.grid.Ne, count);
                for j = 1:count
                    local = sc;
                    % Inversion with the kernel of this draw
                    local.a = INV.KERNEL_1D(sc.grid, sc.obs, sc.cfg, ...
                        sc.impactor, draws(j));
                    fit = lib.invert(local, o);
                    states(:, j) = fit.selected.map_cm3_inv;
                    covs(:, :, j) = fit.selected.covariance_cm6_inv;
                end
                % Mixture of the draws with equal weights
                m = INV.MOMENTS(sc.grid, states, covs, sc.window_nm, ...
                    sc.cfg, struct('peak_fit', stub, ...
                    'weights_1', ones(count, 1)/count));
                sds(:, s) = statistics_of(m).sd;
            end
            % Relative change of the SDs from step to step
            change(k, :) = [abs(sds(:, 2)./sds(:, 1)-1)', ...
                abs(sds(:, 3)./sds(:, 2)-1)'];
        end
        % Median over the randomizations
        med = median(change, 1);
        % Summary of the changes
        summary = struct('median_sd_change_first_doubling', med(1:3), ...
            'median_sd_change_second_doubling', med(4:6), ...
            'draws_start', unit, 'randomizations', n, 'tolerance', tol);
        % Passes when every median change is below the tolerance
        out = struct('pass', all(med < tol), 'draws', n, ...
            'release_draws', release, 'summary', summary);
    end
end
