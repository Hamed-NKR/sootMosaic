function report = TEST_INV_DIAGNOSE()
% "TEST_INV_DIAGNOSE" checks the diagnostics of an inversion on synthetic data.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     report: Struct array with name and pass, one entry per executed...
%         ...case. Any failure raises sootMosaic:QA:InvDiagnoseFailed....
%         ...Fixtures are synthetic and no measured files are read
% ----------------------------------------------------------------------- %
% Method: Gelman et al. (1996), posterior predictive checks. Gelman et al....
%     ...(2013, Sects. 11.4 and 11.5), split R-hat. Wald and Wolfowitz...
%     ...(1940), runs test. Hand-computed values are used where possible.
% Reimplementation from the published methods.

try
    % Configuration of the example and a fixed seed for the random fixtures
    cfg = configuration();
    saved = rng;
    restore = onCleanup(@() rng(saved));
    rng(7305, 'twister');
    % Checks to run, in the order of their names
    tests = {@lambda_edges, @lambda_spread, @structure_test, ...
        @predictive_checks, @noise_reference, @replicate_moments, ...
        @forwarded_options, @constrained_draws, ...
        @crosscheck, @family_change, @grid_wrap, ...
        @bound_share, @sampler, @paired, @tail_and_aac, @nuisance, ...
        @impactor, @variants, @terms, @profiles, @all_checks, ...
        @release_decisions};
    % Entry names in the order of the checks
    names = {'Evidence maximum near a grid edge', 'Lambda posterior width', ...
        'Runs test and lag-one autocorrelation', ...
        'Global and draw predictive checks', ...
        'Predictive reference with the noise model and floor of the fit', ...
        'Replicate means, variances and covariance of the noise model', ...
        'Options of the run reach every refit', ...
        'Posterior draws restricted to nonnegative values', ...
        'Lambda cross-checks', ...
        'Prior family sensitivity', 'Grid sensitivity report', ...
        'Active bound share', 'Sampler agreement and split R-hat', ...
        'Up and down and route agreement', 'Tail bound and AAC distance', ...
        'Nuisance at a bound', 'Impactor flow and cut', ...
        'Variant agreement', 'Term response', 'Scan profile departure', ...
        'All checks on present fields', 'Release decisions'};
    % Running each check and recording that it passed
    report = repmat(struct('name', '', 'pass', false), numel(tests), 1);
    for k = 1:numel(tests)
        tests{k}();
        report(k) = struct('name', names{k}, 'pass', true);
    end
% A failure becomes the suite error with the original message and identifier
catch err
    error('sootMosaic:QA:InvDiagnoseFailed', '%s (%s)', err.message, ...
        err.identifier);
end

    function lambda_edges()
        % Evidence curve with its maximum at point 10 of 21, nine points...
            % ...from each edge
        e = -(((1:21)-10).^2);
        r = INV.DIAGNOSE('lambda_grid_edge', struct( ...
            'log_evidence_1', e, 'log10_lambda_1', 1:21), cfg);
        check(~r.flag && r.index == 10 && r.points_from_edge == 9);
        % A maximum at one of the first or last two points is flagged
        for i = [1 2 20 21]
            e = zeros(1, 21);
            e(i) = 1;
            r = INV.DIAGNOSE('lambda_grid_edge', struct( ...
                'log_evidence_1', e, 'log10_lambda_1', 1:21), cfg);
            check(r.flag);
        end
        % A maximum at point 3 is far enough from the edge
        e = zeros(1, 21);
        e(3) = 1;
        r = INV.DIAGNOSE('lambda_grid_edge', struct( ...
            'log_evidence_1', e, 'log10_lambda_1', 1:21), cfg);
        check(~r.flag);
        % A selected entry carries its own edge flag
        check(INV.DIAGNOSE('lambda_grid_edge', ...
            struct('d1_flag_1', true), cfg).flag);
    end

    function lambda_spread()
        % Spread of 0.5 decades is at the limit and 0.51 decades is above it
        check(~INV.DIAGNOSE('lambda_width', ...
            struct('lambda_sd_decades', 0.5), cfg).flag);
        check(INV.DIAGNOSE('lambda_width', ...
            struct('lambda_sd_decades', 0.51), cfg).flag);
    end

    function structure_test()
        % Alternating signs give the largest possible number of runs
        alternating = repmat([1; -1], 10, 1);
        r = INV.DIAGNOSE('residual_structure', ...
            struct('standardized_residual', alternating), cfg);
        % Twenty runs, ten of each sign, mean 11 and variance 900/190
        near(r.runs, 20, 0);
        near(r.runs_z, 9/sqrt(900/190), 1e-12);
        check(r.flag);
        % Two blocks of equal sign give the smallest number of runs
        blocks = [ones(10, 1); -ones(10, 1)];
        r = INV.DIAGNOSE('residual_structure', ...
            struct('standardized_residual', blocks), cfg);
        near(r.runs, 2, 0);
        check(r.flag);
        % Independent residuals pass both tests
        r = INV.DIAGNOSE('residual_structure', ...
            struct('standardized_residual', randn(400, 1)), cfg);
        check(~r.flag && r.runs_p > 0.01 && r.lag_one_p > 0.01);
        % A random walk has strong lag-one correlation
        smooth = cumsum(randn(400, 1));
        check(INV.DIAGNOSE('residual_structure', ...
            struct('standardized_residual', smooth), cfg).flag);
    end

    function predictive_checks()
        % Fit of 30 bins from the helper, with 40 replicates and a fixed seed
        [fit, mu] = small_fit(false);
        o = struct('replicates', 40, 'seed', 5);
        % Both reference modes give a valid p value and an ordered interval
        for mode = {'fixed_weight_reselect', 'full'}
            o.reference = mode{1};
            r = INV.DIAGNOSE('global_predictive', fit, cfg, o);
            check(~r.flag && r.p_value >= 0 && r.p_value <= 1 && ...
                numel(r.reference) == 40 && r.quantiles(1) <= r.quantiles(2));
        end
        % The same seed gives the same reference
        r2 = INV.DIAGNOSE('global_predictive', fit, cfg, o);
        check(isequal(r2.reference, r.reference));
        % Posterior draws give a p value away from 0 and 1
        r = INV.DIAGNOSE('draw_predictive', fit, cfg, ...
            struct('replicates', 400, 'seed', 5));
        check(~r.flag && r.p_value > 0.005 && r.p_value < 0.995);
        % A fit with inflated noise is flagged by both checks
        [bad, ~] = small_fit(true);
        o.reference = 'fixed_weight_reselect';
        check(INV.DIAGNOSE('global_predictive', bad, cfg, o).flag);
        check(INV.DIAGNOSE('draw_predictive', bad, cfg, ...
            struct('replicates', 400, 'seed', 5)).flag);
        % Size of the fitted mean and the refusal of an unknown reference mode
        check(numel(mu) == 30);
        expect(@() INV.DIAGNOSE('global_predictive', fit, cfg, ...
            struct('reference', 'other', 'replicates', 3)), ...
            'sootMosaic:DIAGNOSE:Reference');
    end

    function noise_reference()
        % Mean of 100 counts in each of 30 bins and a within-scan variance...
            % ...of 400 counts^2, so a bin has variance 100 + 400 = 500
        n = 30;
        t = linspace(-1, 1, n)';
        a = exp(-((t-t').^2)/(2*0.15^2));
        a = 40*a./sum(a, 2);
        mu = a*(2.5*ones(n, 1));
        near(mu, 100*ones(n, 1), 1e-12);
        y = round(mu+sqrt(500)*randn(n, 1));
        fit = fit_of(a, y, sqrt(500)*ones(n, 1));
        noisy = fit;
        noisy.extra_variance_counts2 = @(m) 400*ones(size(m));
        o = struct('replicates', 100, 'seed', 3, ...
            'reference', 'fixed_weight_reselect');
        plain = INV.DIAGNOSE('global_predictive', fit, cfg, o);
        model = INV.DIAGNOSE('global_predictive', noisy, cfg, o);
        check(strcmp(plain.noise_model, 'poisson') && ...
            strcmp(model.noise_model, 'poisson_gaussian'));
        % Before the refit, at the true mean and with the unfloored model...
            % ...variance, each standardized squared residual has expectation...
            % ...500/500 = 1 under the model and 100/500 = 0.2 for Poisson...
            % ...replicates. The refit removes part of each sum, so the...
            % ...reference sums differ by a factor near 5, not exactly 5
        ratio = mean(model.reference)/mean(plain.reference);
        check(ratio > 4 && ratio < 6);
        % The fit of correctly specified noise passes against its own model...
            % ...and is flagged against a Poisson reference
        check(~model.flag && plain.flag);
        % A common scale is drawn and invalid noise models are refused
        scaled = noisy;
        scaled.between_ratio2 = 0.01;
        o.replicates = 5;
        check(numel(INV.DIAGNOSE('global_predictive', scaled, cfg, ...
            o).reference) == 5);
        bad = fit;
        bad.between_ratio2 = -1;
        expect(@() INV.DIAGNOSE('global_predictive', bad, cfg, o), ...
            'sootMosaic:DIAGNOSE:NoiseModel');
        bad = fit;
        bad.extra_variance_counts2 = @(m) -ones(size(m));
        expect(@() INV.DIAGNOSE('global_predictive', bad, cfg, o), ...
            'sootMosaic:DIAGNOSE:NoiseModel');
        % A count floor above every count gives the full reference weights of...
            % ...100 counts in both passes, those of a fixed weight of 100
        [f, ~] = small_fit(false);
        f = fit_of(f.a, f.counts, 100*ones(numel(f.counts), 1));
        floored = cfg;
        floored.variance.floor_counts = 1e4;
        o = struct('replicates', 20, 'seed', 4, ...
            'reference', 'fixed_weight_reselect');
        fixed = INV.DIAGNOSE('global_predictive', f, floored, o);
        o.reference = 'full';
        full = INV.DIAGNOSE('global_predictive', f, floored, o);
        near(full.reference, fixed.reference, 1e-9*max(fixed.reference));
        % A floor of one count weights by the counts and changes the reference
        one = INV.DIAGNOSE('global_predictive', f, cfg, o);
        check(max(abs(one.reference-fixed.reference)) > ...
            1e-3*max(fixed.reference));
    end

    function replicate_moments()
        % Two bins of means 50 and 200 counts, within-scan variance 0.1 m^2 at...
            % ...the scaled mean m and a common scale of variance 0.04. With...
            % ...E[S] = 1 and E[S^2] = 1.04 the means stay 50 and 200, the...
            % ...variances are 50 + 0.1*2500*1.04 + 2500*0.04 = 410 and...
            % ...200 + 0.1*40000*1.04 + 40000*0.04 = 5960, the covariance is...
            % ...50*200*0.04 = 400
        fit = replicate_fit([50; 200]);
        fit.extra_variance_counts2 = @(m) 0.1*m.^2;
        fit.between_ratio2 = 0.04;
        y = INV.DIAGNOSE('predictive_replicates', fit, cfg, ...
            struct('replicates', 40000, 'seed', 21)).counts;
        c = cov(y');
        % Tolerances of about six standard errors of 40000 replicates
        near(mean(y, 2), [50; 200], [0.6; 2]);
        near([c(1, 1); c(2, 2)], [410; 5960], [25; 360]);
        near(c(1, 2), 400, 50);
        % A scale of variance 1 on 10^4 counts gives mean 10^4 and variance...
            % ...10^4 + 10^8. The clipped scale max(1 + Z, 0) has mean...
            % ...Phi(1) + phi(1) and variance 2 Phi(1) + phi(1) - mean^2
        big = (1+erf(1/sqrt(2)))/2;
        density = exp(-1/2)/sqrt(2*pi);
        clipped_mean = big+density;
        near(clipped_mean, 1.083315, 1e-5);
        near(2*big+density-clipped_mean^2, 0.751088, 1e-5);
        fit = replicate_fit(1e4);
        fit.between_ratio2 = 1;
        y = INV.DIAGNOSE('predictive_replicates', fit, cfg, ...
            struct('replicates', 40000, 'seed', 22)).counts;
        near(mean(y), 1e4, 300);
        near(var(y), 1e8+1e4, 8e6);
        % One bin of mean 50 over several replicates draws a row of Poisson...
            % ...counts of mean and variance 50
        y = INV.DIAGNOSE('predictive_replicates', replicate_fit(50), cfg, ...
            struct('replicates', 4000, 'seed', 23)).counts;
        check(isequal(size(y), [1, 4000]) && all(y == fix(y)));
        near(mean(y), 50, 0.6);
        near(var(y), 50, 6);
    end

    function forwarded_options()
        % A run with the prior family tk1 and a narrow relative lambda grid....
            % ...Every refit of the reference uses them, so the reference is...
            % ...the residual sum of refits with those options of the...
            % ...replicates of the same seed
        [f, ~] = small_fit(false);
        sd = sqrt(f.variance_counts2);
        options = struct('families_1', {{'tk1'}}, ...
            'lambda_ratio_1', logspace(-3, 1, 41));
        b = INV.BAYESF(f.a./sd, f.counts./sd, f.grid, options);
        f.bayes = b;
        f.selected = b.selected_1{1};
        o = struct('replicates', 4, 'seed', 6, ...
            'reference', 'fixed_weight_reselect');
        r = INV.DIAGNOSE('global_predictive', f, cfg, o);
        y = INV.DIAGNOSE('predictive_replicates', f, cfg, o).counts;
        expected = zeros(4, 1);
        other = zeros(4, 1);
        for j = 1:4
            bj = INV.BAYESF(f.a./sd, y(:, j)./sd, f.grid, options);
            expected(j) = sum(((y(:, j)-f.a*bj.selected_1{1}.map_cm3_inv) ...
                ./sd).^2);
            bd = INV.BAYESF(f.a./sd, y(:, j)./sd, f.grid, ...
                struct('families_1', {{'tk2'}}));
            other(j) = sum(((y(:, j)-f.a*bd.selected_1{1}.map_cm3_inv) ...
                ./sd).^2);
        end
        near(r.reference, expected, 1e-9*max(expected));
        check(max(abs(other-expected)) > 1e-6*max(expected));
    end

    function constrained_draws()
        % One cell on the bound with unit precision and unconstrained...
            % ...location 0. The half-normal posterior has mean sqrt(2/pi)...
            % ...and no mass at zero, a unit Gaussian clipped at zero has...
            % ...mean 1/sqrt(2*pi) and half of its draws at zero
        half_normal = sqrt(2/pi);
        clipped = 1/sqrt(2*pi);
        near(half_normal, 0.797885, 5e-7);
        near(clipped, 0.398942, 5e-7);
        % The selected solution of the fit is the posterior, with the zero...
            % ...counts, unit weight and kernel giving the rhs 0
        fit = struct('a', 1, 'counts', 0, 'variance_counts2', 1, ...
            'selected', struct('map_cm3_inv', 0, 'covariance_cm6_inv', 1, ...
            'precision_cm6', 1));
        o = struct('replicates', 2000, 'seed', 9);
        r = INV.DIAGNOSE('draw_predictive', fit, cfg, o);
        % The chance that the replicate deviance reaches the observed one,...
            % ...integrated over the posterior, is 0.61687836535 for the...
            % ...half-normal and 0.80843918268 for the clipped Gaussian. Over...
            % ...2000 independent draws its Monte Carlo SD is at most...
            % ...sqrt(0.617*0.383/2000) = 0.011, so 0.05 is above four SD and...
            % ...far below the gap of 0.19
        check(abs(r.p_value-0.61687836535) < 0.05 && ...
            abs(r.p_value-0.80843918268) > 0.14);
        % Monte Carlo SD of the mean of 2000 draws is 0.0135
        check(abs(r.posterior_mean_cm3_inv-clipped) > 0.3 && ...
            abs(r.posterior_mean_cm3_inv-half_normal) < 0.05 && ...
            r.zero_draw_share == 0 && r.sampler_resolved && ...
            strcmp(r.status, 'checked'));
        % The result names its source and conditioning
        check(strcmp(r.posterior_source, 'selected precision') && ...
            contains(r.conditioning, 'selected lambda and prior family') && ...
            contains(r.conditioning, 'weights fixed'));
        % Supplied nodes need their conditioning text, which the result keeps
        scope = 'unit test nodes, fixed weights';
        fit.posterior = struct('precision_cm6', 1, 'rhs_cm3', 5);
        expect(@() INV.DIAGNOSE('draw_predictive', fit, cfg, o), ...
            'sootMosaic:DIAGNOSE:Scope');
        fit.posterior_scope = scope;
        % Far from the bound the draws keep the Gaussian mean of 5
        r = INV.DIAGNOSE('draw_predictive', fit, cfg, o);
        check(abs(r.posterior_mean_cm3_inv-5) < 0.1 && ...
            strcmp(r.posterior_source, 'supplied nodes') && ...
            strcmp(r.conditioning, scope));
        % Two lambda nodes of probabilities 1/4 and 3/4 mix their means
        fit.posterior = struct('precision_cm6', {1, 1}, 'rhs_cm3', {0, 5});
        fit.weights_1 = [1 3];
        r = INV.DIAGNOSE('draw_predictive', fit, cfg, o);
        check(abs(r.posterior_mean_cm3_inv-(half_normal+3*5)/4) < 0.05);
        % Supplied draws need their conditioning and count only when marked...
            % ...resolved
        given = struct('a', 1, 'counts', 0, 'variance_counts2', 1, ...
            'draws_cm3_inv', abs(randn(1, 50)));
        expect(@() INV.DIAGNOSE('draw_predictive', given, cfg, o), ...
            'sootMosaic:DIAGNOSE:Scope');
        given.posterior_scope = scope;
        r = INV.DIAGNOSE('draw_predictive', given, cfg, o);
        check(strcmp(r.status, 'unresolved') && r.flag && ~r.sampler_resolved);
        given.draws_resolved_1 = true;
        r = INV.DIAGNOSE('draw_predictive', given, cfg, o);
        check(strcmp(r.status, 'checked') && r.replicates == 50 && ...
            strcmp(r.posterior_source, 'supplied draws') && ...
            strcmp(r.conditioning, scope));
        given.draws_cm3_inv(1) = -1;
        expect(@() INV.DIAGNOSE('draw_predictive', given, cfg, o), ...
            'sootMosaic:DIAGNOSE:Draws');
        % The draw check compares Poisson deviances only
        noisy = fit;
        noisy.extra_variance_counts2 = @(m) m;
        expect(@() INV.DIAGNOSE('draw_predictive', noisy, cfg, o), ...
            'sootMosaic:DIAGNOSE:NoiseModel');
    end

    function crosscheck()
        % Statistic with a known dependence on lambda and fixed SD
        statistic = @(l) deal([log10(l); 2], [0.1; 1]);
        x = struct('gcv_lambda_cm3', 100, 'lcurve_lambda_cm3', NaN, ...
            'discrepancy_lambda_cm3', 1.5);
        in = struct('xcheck', x, 'lambda_cm3', 1, 'statistic', statistic);
        r = INV.DIAGNOSE('lambda_crosscheck', in, cfg);
        % Two decades and 20 SD for gcv, half a decade for discrepancy
        check(r.flag && isequal(r.method_flags, [true false false]));
        % A statistic that does not move with lambda is not flagged
        statistic = @(l) deal([0; 2], [10; 10]);
        in.statistic = statistic;
        check(~INV.DIAGNOSE('lambda_crosscheck', in, cfg).flag);
    end

    function family_change()
        % Changes of 1 SD or less pass and a change of 1.5 SD is flagged
        in = struct('value', [10; 20], 'sd', [1; 2], ...
            'alternatives', [10.5 9; 21 22]);
        r = INV.DIAGNOSE('family_sensitivity', in, cfg);
        check(~r.flag);
        in.alternatives(2, 2) = 23;
        check(INV.DIAGNOSE('family_sensitivity', in, cfg).flag);
    end

    function grid_wrap()
        % The grid report carries its own pass value
        check(~INV.DIAGNOSE('grid_sensitivity', struct('pass', true), cfg).flag);
        check(INV.DIAGNOSE('grid_sensitivity', struct('pass', false), cfg).flag);
    end

    function bound_share()
        % Three of ten bins are on the bound
        x = [0 0 1 2 0 3 4 5 6 7];
        r = INV.DIAGNOSE('active_bound_share', struct('x', x), cfg);
        near(r.share, 0.3, 1e-15);
        check(r.flag);
        % A window that leaves out the bound bins gives a share of 0
        r = INV.DIAGNOSE('active_bound_share', struct('x', x, ...
            'window_1', [false false true true false true true true true true]), cfg);
        near(r.share, 0, 1e-15);
        check(~r.flag);
        % One of five bins on the bound is below the limit
        r = INV.DIAGNOSE('active_bound_share', struct('x', [0 1 1 1 1]), cfg);
        near(r.share, 0.2, 1e-15);
        check(~r.flag);
    end

    function sampler()
        % Four independent chains agree and lie inside the interval
        chains = randn(2000, 4);
        in = struct('chains', chains, 'delta_interval', [-3 3]);
        r = INV.DIAGNOSE('sampler_agreement', in, cfg);
        check(r.rhat < 1.01 && strcmp(r.status, 'checked') && ...
            r.inside_delta && ~r.flag);
        % A narrower interval flags the sampler
        in.delta_interval = [-1 1];
        r = INV.DIAGNOSE('sampler_agreement', in, cfg);
        check(r.flag && ~r.inside_delta);
        % Two chains shifted by 2 are unresolved and flagged
        shifted = chains+[0 0 2 2];
        r = INV.DIAGNOSE('sampler_agreement', struct('chains', shifted, ...
            'delta_interval', [-9 9]), cfg);
        check(r.rhat > 1.01 && strcmp(r.status, 'unresolved') && r.flag);
        % The report policy leaves an unresolved sampler unflagged
        cfg2 = cfg;
        cfg2.diagnostics.sampler_unresolved_policy = 'report';
        r = INV.DIAGNOSE('sampler_agreement', struct('chains', shifted, ...
            'delta_interval', [-9 9]), cfg2);
        check(~r.flag && strcmp(r.status, 'unresolved'));
    end

    function paired()
        % Up and down pairs, with one scan 6 SD apart
        up = struct('value', [100 100], 'sd', [1 1]);
        down = struct('value', [101 106], 'sd', [1 1]);
        r = INV.DIAGNOSE('up_down', struct('up', up, 'down', down), cfg);
        near(r.critical_z, 1.959963984540054, 1e-9);
        check(r.flag && isequal(r.scan_flags(:)', [false true]));
        % Route pair within the interval
        r = INV.DIAGNOSE('route_agreement', struct('route_a', up, ...
            'route_b', struct('value', [100 101], 'sd', [1 1])), cfg);
        check(~r.flag);
        % A disabled comparison is not run
        cfg2 = cfg;
        cfg2.diagnostics.route_check = false;
        r = INV.DIAGNOSE('route_agreement', struct('route_a', up, ...
            'route_b', down), cfg2);
        check(~r.flag && strcmp(r.status, 'disabled'));
    end

    function tail_and_aac()
        % Tail value below the bound, above the bound and with no bound
        r = INV.DIAGNOSE('tail_parametric_vs_bound', ...
            struct('parametric_FN', 0.02, 'bound_FN', 0.05), cfg);
        check(~r.flag);
        r = INV.DIAGNOSE('tail_parametric_vs_bound', ...
            struct('parametric_FN', 0.08, 'bound_FN', 0.05), cfg);
        check(r.flag);
        r = INV.DIAGNOSE('tail_parametric_vs_bound', ...
            struct('parametric_FN', 0.08, 'bound_FN', 1.2), cfg);
        check(~r.flag && strcmp(r.status, 'no bound'));
        % The distance to the comparison is reported only
        r = INV.DIAGNOSE('aac_comparison', struct('distance', 0.4), cfg);
        check(~r.flag && strcmp(r.status, 'reported') && r.distance == 0.4);
    end

    function nuisance()
        % Value inside its range, with a small nuisance share
        in = struct('value', [10 1.4], 'lower', [5 1.1], 'upper', [16 1.8], ...
            'nuisance_number', 0.5, 'window_number', 100, ...
            'corrected', [1 2], 'uncorrected', [3 4]);
        r = INV.DIAGNOSE('nuisance_at_bound', in, cfg);
        check(~r.flag && ~any(r.at_bound));
        % A value on its upper bound is flagged
        in.value(1) = 16;
        r = INV.DIAGNOSE('nuisance_at_bound', in, cfg);
        check(r.flag && isequal(r.at_bound(:)', [true false]) && ...
            isequal(r.moments_side_by_side.corrected, [1 2]));
        % A nuisance share of 2 percent is flagged
        in.value(1) = 10;
        in.nuisance_number = 2;
        check(INV.DIAGNOSE('nuisance_at_bound', in, cfg).flag);
    end

    function impactor()
        % Flow of 1 L/min and a cut within 5 percent
        in = struct('flow_lpm', 1, 'logged_d50_nm', 100, 'model_d50_nm', 105);
        check(~INV.DIAGNOSE('impactor_range', in, cfg).flag);
        % Flows of 0.6 and 2.1 L/min are inside the range
        in.flow_lpm = 0.6;
        check(~INV.DIAGNOSE('impactor_range', in, cfg).flag);
        in.flow_lpm = 2.1;
        check(~INV.DIAGNOSE('impactor_range', in, cfg).flag);
        % A flow of 0.3 L/min is outside the range
        in.flow_lpm = 0.3;
        r = INV.DIAGNOSE('impactor_range', in, cfg);
        check(r.flag && r.outside_flow_range && ~r.d50_mismatch);
        % A cut 12 percent from the logged cut is flagged
        in.flow_lpm = 1;
        in.model_d50_nm = 112;
        r = INV.DIAGNOSE('impactor_range', in, cfg);
        check(r.flag && r.d50_mismatch && ~r.outside_flow_range);
        % The relative difference can be given directly
        r = INV.DIAGNOSE('impactor_range', struct('flow_lpm', 1, ...
            'logged_d50_nm', 1, 'd50_relative_difference_1', 0.02), cfg);
        check(~r.flag);
    end

    function variants()
        % A difference of 1.5 SD is flagged and of 1 SD is not
        r = INV.DIAGNOSE('variant_agreement', ...
            struct('difference', [0.5 -1.5], 'sd', [1 1]), cfg);
        check(r.flag && isequal(r.column_flags(:)', [false true]));
        r = INV.DIAGNOSE('variant_agreement', ...
            struct('difference', [0.5 -1], 'sd', [1 1]), cfg);
        check(~r.flag);
    end

    function terms()
        % Terms with a known dependence on a random sample
        n = 200;
        v = randn(n, 1);
        % Constructor of one term with the expected behavior
        make = @(name, values, stat, expected) struct('name', name, ...
            'values', values, 'statistic', stat, 'expected', expected, ...
            'sign', []);
        % A term that moves its statistic is not flagged
        t = make('linear', v, 2*v+0.1*randn(n, 1), 'moves');
        r = INV.DIAGNOSE('term_response', struct('terms', t), cfg);
        check(~r.flag && r.correlation > 0.99 && r.p_value < 1e-10);
        % A term that does not move its statistic is flagged
        nullterm = make('inert', v, randn(n, 1), 'moves');
        r = INV.DIAGNOSE('term_response', struct('terms', nullterm), cfg);
        check(r.flag && r.term_flags);
        % A term only reported is never flagged
        reported = make('amplitude', v, randn(n, 1), 'reported');
        r = INV.DIAGNOSE('term_response', struct('terms', reported), cfg);
        check(~r.flag);
        % A term with the wrong sign is flagged
        wrong = make('signed', v, -2*v, 'moves');
        wrong.sign = 1;
        check(INV.DIAGNOSE('term_response', struct('terms', wrong), cfg).flag);
        % A constant term has no correlation and is flagged
        constant = make('fixed', ones(n, 1), randn(n, 1), 'moves');
        check(INV.DIAGNOSE('term_response', struct('terms', constant), cfg).flag);
    end

    function profiles()
        % Profile of 10^4 counts in each of 100 bins, one Poisson SD is 100...
            % ...counts
        n = 100;
        volume = ones(n, 1);
        profile = 1e4*ones(n, 1);
        % Exact chance that a bin leaves the band of one SD, one minus the...
            % ...Poisson mass of 9900 to 10100 counts summed in log form
        j = (9900:10100)';
        p = 1-sum(exp(-1e4+j*log(1e4)-gammaln(j+1)));
        % Normal value 2(1-Phi(1)) = 0.31731, the exact value within the...
            % ...continuity correction
        near(erfc(1/sqrt(2)), 0.317311, 5e-7);
        check(abs(p-0.31731) < 0.005);
        % Binomial mass of the departing count, expected 31.7 with SD 4.65
        hits = (0:n)';
        pmf = exp(gammaln(n+1)-gammaln(hits+1)-gammaln(n-hits+1)+ ...
            hits*log(p)+(n-hits)*log1p(-p));
        near(n*p, 31.7, 0.5);
        near(sqrt(n*p*(1-p)), 4.65, 0.05);
        % A limit of 5 departing bins in 100 flags almost every scan
        check(1-sum(pmf(1:6)) > 1-1e-10);
        % Scans with a given number of bins at 1.5 SD, the others on the profile
        scan = @(count) struct('concentration_cm3_inv', ...
            [(1e4+150)*ones(count, 1); 1e4*ones(n-count, 1)], ...
            'profile_cm3_inv', profile, 'sample_volume_cm3', volume);
        % The expected 32 departing bins are not flagged, the tail of the...
            % ...count is the binomial tail
        r = INV.DIAGNOSE('scan_profile_departure', scan(32), cfg);
        near(r.share, 0.32, 1e-15);
        near(r.expected_share, p, 1e-9);
        near(r.p_value, sum(pmf(33:end)), 1e-9);
        check(~r.flag && r.departing_bins == 32);
        % Under Poisson noise the scan is flagged with a chance of at most 0.05
        flagged = false(n+1, 1);
        for count = 0:n
            flagged(count+1) = INV.DIAGNOSE('scan_profile_departure', ...
                scan(count), cfg).flag;
        end
        rate = sum(pmf(flagged));
        check(rate <= 0.05 && rate > 0.01);
        % 45 departing bins lie far above the noise and are flagged
        check(flagged(46) && ~flagged(33));
        % A low profile of 0.5 counts uses the floor of one count, a bin...
            % ...departs at 2 counts or more
        r = INV.DIAGNOSE('scan_profile_departure', struct( ...
            'concentration_cm3_inv', zeros(n, 1), 'profile_cm3_inv', ...
            0.5*ones(n, 1), 'sample_volume_cm3', volume), cfg);
        near(r.expected_share, 1-1.5*exp(-0.5), 1e-12);
        check(~r.flag && r.departing_bins == 0);
        % Means of 0.5 and 2 counts with both bins departing. The chances...
            % ...p1 = 1 - 1.5 exp(-0.5) (2 counts or more) and p2 = exp(-2) +...
            % ...1 - exp(-2)(1 + 2 + 2 + 4/3) (0 or at least 4 counts) give a...
            % ...tail p1 p2, not the square of their mean
        p1 = 1-1.5*exp(-0.5);
        p2 = exp(-2)+1-exp(-2)*(1+2+2+4/3);
        near(p1*p2, 0.02509582216, 1e-11);
        near(((p1+p2)/2)^2, 0.03393255653, 1e-11);
        r = INV.DIAGNOSE('scan_profile_departure', struct( ...
            'concentration_cm3_inv', [2; 0], 'profile_cm3_inv', [0.5; 2], ...
            'sample_volume_cm3', [1; 1]), cfg);
        near(r.p_value, p1*p2, 1e-12);
        check(r.departing_bins == 2 && r.flag);
        % Five and six of 100 bins at 4 SD lie within the Poisson noise
        volume = ones(100, 1);
        profile = 100*ones(100, 1);
        c = profile;
        c(1:5) = 140;
        r = INV.DIAGNOSE('scan_profile_departure', struct( ...
            'concentration_cm3_inv', c, 'profile_cm3_inv', profile, ...
            'sample_volume_cm3', volume), cfg);
        near(r.share, 0.05, 1e-15);
        check(~r.flag);
        c(6) = 140;
        r = INV.DIAGNOSE('scan_profile_departure', struct( ...
            'concentration_cm3_inv', c, 'profile_cm3_inv', profile, ...
            'sample_volume_cm3', volume), cfg);
        near(r.share, 0.06, 1e-15);
        check(~r.flag);
    end

    function all_checks()
        % Two diagnostics given, one flagged and one not
        in = struct('lambda_width', struct('lambda_sd_decades', 0.9), ...
            'variant_agreement', struct('difference', 0, 'sd', 1));
        r = INV.DIAGNOSE('all', in, cfg);
        check(r.any_flag && isequal(r.flagged, {'lambda_width'}) && ...
            r.flags.variant_agreement == false);
        % Unknown fields and names are refused
        expect(@() INV.DIAGNOSE('all', struct('other', 1), cfg), ...
            'sootMosaic:DIAGNOSE:Inputs');
        expect(@() INV.DIAGNOSE('unknown', struct(), cfg), ...
            'sootMosaic:DIAGNOSE:Check');
    end

    function release_decisions()
        % Digests of the current code and configuration
        root = fileparts(fileparts(which('INV.RELEASE_GATE')));
        d = INV.RELEASE_GATE('digest', root, cfg);
        run = struct('dependency_digest', d.dependency_digest, ...
            'configuration_digest', d.configuration_digest);
        % Gate arithmetic on constructed tables, with the manifest of each...
            % ...table given to the predicate directly
        decide = @(record, table) INV.RELEASE_GATE('predicate', record, ...
            run, root, cfg, 'tandem', manifest_of(table));
        good = gate_results(195, 200, [], []);
        record = INV.RELEASE_GATE('record', good, cfg, root, 'full');
        r = decide(record, good);
        check(r.releasable && strcmp(r.message, 'releasable'));
        % A short record is not a full run
        r = decide(INV.RELEASE_GATE('record', good, cfg, root, 'short'), good);
        check(~r.releasable && any(contains(r.reasons, 'not a full run')));
        % A record with another dependency digest is not releasable
        wrong = record;
        wrong.dependency_digest = repmat('0', 1, 64);
        r = decide(wrong, good);
        check(~r.releasable && any(contains(r.reasons, 'dependency digest')));
        % A record with another configuration digest is not releasable
        other = record;
        other.configuration_digest = repmat('1', 1, 64);
        r = decide(other, good);
        check(~r.releasable && any(contains(r.reasons, 'configuration digest')));
        % A failed first stage with a failed confirmation blocks
        failing = gate_results(150, 200, 380, 400);
        r = decide(INV.RELEASE_GATE('record', failing, cfg, root, 'full'), ...
            failing);
        check(~r.releasable && any(contains(r.reasons, 'case failed')));
        % A case that fails the first stage and passes the confirmation does...
            % ...not block
        both = gate_results(170, 200, 390, 400);
        both.cases(2) = good.cases(1);
        both.cases(2).case_key = 'two';
        check(decide(INV.RELEASE_GATE('record', both, cfg, root, 'full'), ...
            both).releasable);
        % A pending row blocks with its own message
        pending = good;
        pending.pending = struct('row', 'driver_rows', 'name', 'x', ...
            'product', 'tandem', 'needs', 'driver', 'inputs', '', ...
            'acceptance', '');
        r = decide(INV.RELEASE_GATE('record', pending, cfg, root, 'full'), ...
            pending);
        check(~r.releasable && strcmp(r.message, 'not releasable, pending'));
        % The release test reads the manifest of the installed catalog only....
            % ...A run record without a gate record is not releasable
        run.gate_record = [];
        r = INV.DIAGNOSE('release', run, cfg);
        check(~r.releasable && any(contains(r.reasons, 'no gate record')));
        % The passing one-case record is refused against the catalog
        run.gate_record = record;
        r = INV.DIAGNOSE('release', run, cfg);
        check(~r.releasable && any(contains(r.reasons, 'missing result')));
        % A reduced manifest supplied by the caller does not replace it
        r = INV.DIAGNOSE('release', run, cfg, struct('manifest', ...
            manifest_of(good)));
        check(~r.releasable && any(contains(r.reasons, ...
            'supplied manifest differs from the catalog')));
        % A record read from a MAT file reaches the predicate and a missing...
            % ...file gives no gate record
        file = [tempname '.mat'];
        cleanup = onCleanup(@() delete(file));
        save(file, 'record');
        run.gate_record = file;
        r = INV.DIAGNOSE('release', run, cfg);
        check(~r.releasable && any(contains(r.reasons, 'missing result')));
        run.gate_record = [file 'missing'];
        r = INV.DIAGNOSE('release', run, cfg);
        check(~r.releasable && any(contains(r.reasons, 'no gate record')));
    end

    function [fit, mu] = small_fit(misfit)
        % Kernel with a Gaussian response and a smooth profile, so the mean...
            % ...counts are known
        n = 30;
        t = linspace(-1, 1, n)';
        a = exp(-((t-t').^2)/(2*0.15^2));
        a = 40*a./sum(a, 2);
        x = 20*exp(-(t/0.5).^2);
        mu = a*x;
        % Counts of Poisson-like noise, or of four times the noise for a misfit
        y = max(round(mu+sqrt(mu).*randn(n, 1)), 0);
        if misfit, y = max(round(mu+4*sqrt(mu).*randn(n, 1)), 0); end
        sd = sqrt(max(y, 1));
        % Inversion of the counts with one prior family and counts based...
            % ...weights
        bayes = INV.BAYESF(a./sd, y./sd, n, struct('families_1', {{'tk2'}}));
        fit = struct('a', a, 'counts', y, 'variance_counts2', sd.^2, ...
            'bayes', bayes, 'selected', bayes.selected_1{1}, 'grid', n);
    end

    function fit = fit_of(a, y, sd)
        % Inversion of the counts y with the weight SD sd and one prior family
        n = size(a, 2);
        bayes = INV.BAYESF(a./sd, y./sd, n, struct('families_1', {{'tk2'}}));
        fit = struct('a', a, 'counts', y, 'variance_counts2', sd.^2, ...
            'bayes', bayes, 'selected', bayes.selected_1{1}, 'grid', n);
    end
end

function fit = replicate_fit(mu)
% Fit of one cell per bin whose fitted mean counts are mu
fit = struct('a', eye(numel(mu)), 'selected', struct('map_cm3_inv', mu(:)));
end

function cfg = configuration()
% Configuration of the example file
root = fileparts(fileparts(which('INV.RELEASE_GATE')));
path = fullfile(root, 'config', 'main_inv', 'main_inv_config.example.json');
cfg = UTILS.LOAD_MAIN_INV_CONFIG(path);
end

function results = gate_results(x1, n1, x2, n2)
% Results of one case with the given counts and empty rule and pending rows
case_entry = struct('row', 'synthetic_row', 'case_key', 'one', ...
    'name', 'synthetic', 'statistic', 'N', 'product', 'both', ...
    'kind', 'interval', 'x1', x1, 'n1', n1, 'x2', x2, 'n2', n2, ...
    'withheld_share', 0, 'draws_used', n1, 'status', 'executed', ...
    'seconds', 0, 'info', []);
% Results with empty rule and pending rows
results = struct('level', 'full', 'cases', case_entry, ...
    'rules', struct('row', {}, 'name', {}, 'product', {}, 'executed', {}, ...
    'pass', {}, 'draws', {}, 'release_draws', {}, 'summary', {}, ...
    'seconds', {}), 'pending', struct('row', {}, 'name', {}, ...
    'product', {}, 'needs', {}, 'inputs', {}, 'acceptance', {}));
end

function m = manifest_of(results)
% Manifest that requires exactly the cases and pending rows of a table
m = struct('level', 'full', 'cases', struct('row', {}, 'product', {}, ...
    'kind', {}, 'case_key', {}, 'statistic', {}), ...
    'rules', struct('row', {}, 'product', {}), ...
    'pending', struct('row', {}, 'product', {}));
for k = 1:numel(results.cases)
    e = results.cases(k);
    m.cases(end+1) = struct('row', e.row, 'product', e.product, ...
        'kind', e.kind, 'case_key', e.case_key, 'statistic', e.statistic);
end
for k = 1:numel(results.pending)
    m.pending(end+1) = struct('row', results.pending(k).row, ...
        'product', results.pending(k).product);
end
end

function near(actual, expected, tolerance)
% Fails unless every value is within the tolerance of the expected one
check(all(abs(actual(:)-expected(:)) <= tolerance));
end

function expect(fun, identifier)
% Passes when the function raises the given identifier
caught = false;
try
    fun();
catch err
    caught = strcmp(err.identifier, identifier);
end
check(caught);
end

function check(condition)
% Fails with the name and line of the calling check
if ~isscalar(condition) || ~condition
    where = dbstack(1);
    error('sootMosaic:QA:InvDiagnoseFailed', 'Check failed in %s line %d.', ...
        where(1).name, where(1).line);
end
end
