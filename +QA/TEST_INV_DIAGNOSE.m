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
        @predictive_checks, @crosscheck, @family_change, @grid_wrap, ...
        @bound_share, @sampler, @paired, @tail_and_aac, @nuisance, ...
        @impactor, @variants, @terms, @profiles, @all_checks, ...
        @release_decisions};
    % Entry names in the order of the checks
    names = {'Evidence maximum near a grid edge', 'Lambda posterior width', ...
        'Runs test and lag-one autocorrelation', ...
        'Global and draw predictive checks', 'Lambda cross-checks', ...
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
        % Profile of 100 on 100 bins, with 5 bins at 140
        volume = ones(100, 1);
        profile = 100*ones(100, 1);
        c = profile;
        c(1:5) = 140;
        r = INV.DIAGNOSE('scan_profile_departure', struct( ...
            'concentration_cm3_inv', c, 'profile_cm3_inv', profile, ...
            'sample_volume_cm3', volume), cfg);
        near(r.share, 0.05, 1e-15);
        check(~r.flag);
        % A sixth departing bin lifts the share above the limit
        c(6) = 140;
        r = INV.DIAGNOSE('scan_profile_departure', struct( ...
            'concentration_cm3_inv', c, 'profile_cm3_inv', profile, ...
            'sample_volume_cm3', volume), cfg);
        near(r.share, 0.06, 1e-15);
        check(r.flag);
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
