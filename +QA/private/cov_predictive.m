function [rows, outcome] = cov_predictive()
% "cov_predictive" defines the false-flag rows of the predictive checks.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     rows: Rule rows. Each test data set is a new Poisson draw from a...
%         ...phantom and its reference is simulated from the fitted model...
%         ...of that data set, so the flag rate measures the calibration...
%         ...of the whole procedure. The rate must lie inside the central...
%         ...99 percent exact binomial interval about its nominal value....
%         ...Release counts are 20 data sets per phantom and 2000...
%         ...replicates per data set. An unresolved diagnostic is not a...
%         ...trial and leaves its row incomplete. The posterior check is...
%         ...conditional on the selected lambda and family of each fit
%     outcome: Handle of the rule outcome from a cell of diagnostic results,...
%         ...outcome(results, nominal, release_draws, replicates)
% ----------------------------------------------------------------------- %
% Method: Gelman et al. (1996), realized discrepancy and posterior...
%     ...predictive checks. Exact binomial limits for the flag counts....
%     ...Phantoms follow Sipkens et al. (2020, part I, p. 8).
% Reimplementation from the published methods. Synthetic values only.

lib = cov_lib();
% Lognormal dN/dlog10(d) of count n, median cmd and GSD gsd
ln = @(d, n, cmd, gsd) n/(sqrt(2*pi)*log10(gsd))* ...
    exp(-(log10(d)-log10(cmd)).^2/(2*log10(gsd)^2));
% Shared scenario settings
base = struct('window_nm', [15, 700], 'sheath_lpm', 2.5, ...
    'cells_per_decade', 32, 'grid_nm', [5, 3000], 'count', 1e5);
% Phantoms as key and number distribution over diameter (nm)
phantoms = {
    'unimodal_high', @(d) ln(d, 1, 120, 1.7)
    'bimodal', @(d) ln(d, 0.6, 60, 1.5)+ln(d, 0.4, 300, 1.6)
    'skewed_soot', @(d) ln(d, 0.67, 90, 1.55)+ln(d, 0.33, 220, 1.8)};
% One scenario per phantom
specs = cell(size(phantoms, 1), 1);
for q = 1:size(phantoms, 1)
    specs{q} = base;
    specs{q}.shape = phantoms{q, 2};
end
% Release data sets per phantom and replicates per data set
release_sets = 20;
release_replicates = 2000;

% Rate of the global check at a nominal rate of 0.002
a = lib.row('global_predictive_false_flag', ...
    'False-flag rate of the global predictive check', 'both', 'rule');
a.run = @(lv) false_flag(lv, 'global_predictive', 0.002);
% Rate of the posterior check at a nominal rate of 0.01
b = lib.row('draw_predictive_false_flag', ...
    ['False-flag rate of the posterior predictive check at the selected ' ...
    'lambda and family'], 'both', 'rule');
b.run = @(lv) false_flag(lv, 'draw_predictive', 0.01);
% Agreement of the fixed-weight reference with the full reference
c = lib.row('predictive_reference_fixed_weight', ...
    'Fixed-weight predictive reference against the full reference', ...
    'both', 'rule');
c.run = @reference_agreement;
rows = [a, b, c];
outcome = @flag_outcome;

    function [n_sets, n_rep] = counts(lv)
        % Data sets and replicates scaled by the level fraction
        n_sets = max(2, ceil(release_sets*lv.fraction));
        n_rep = max(20, ceil(release_replicates*lv.fraction));
        % Replicates limited at reduced levels
        n_rep = min(n_rep, lib.level_value(lv, 'rule_replicates', Inf));
        % The single draw level runs one data set of 10 replicates
        if lv.single, n_sets = 1; n_rep = 10; end
        % The full level uses the release counts
        if lv.full, n_sets = release_sets; n_rep = release_replicates; end
    end

    function fit = make_fit(sc, key, index)
        % Counts of the draw and their inversion
        o = lib.draw(sc, lib.seed(key, index, 1));
        r = lib.invert(sc, o);
        % Fit structure that the diagnostic expects
        fit = struct('a', sc.a, 'counts', o.values(:), ...
            'variance_counts2', r.sd(:).^2, 'bayes', r.bayes, ...
            'selected', r.selected, 'grid', sc.grid);
    end

    function out = false_flag(lv, check, nominal)
        % Configuration and counts of the level
        cfg = lib.configuration([], [], lv);
        [n_sets, n_rep] = counts(lv);
        % Diagnostic results of every phantom and data set
        results = cell(0, 1);
        for k = 1:numel(specs)
            sc = lib.prepare(specs{k}, lv);
            for j = 1:n_sets
                key = [phantoms{k, 1} '_' check];
                fit = make_fit(sc, key, j);
                % Diagnostic with the replicates and a seed of the stage
                results{end+1, 1} = INV.DIAGNOSE(check, fit, cfg, struct( ...
                    'replicates', n_rep, 'seed', lib.seed(key, j, 2))); %#ok<AGROW>
            end
        end
        out = flag_outcome(results, nominal, numel(specs)*release_sets, n_rep);
    end

    function out = reference_agreement(lv)
        cfg = lib.configuration([], [], lv);
        [n_sets, n_rep] = counts(lv);
        % Largest quantile shift and the flag counters
        worst = 0;
        flags = 0;
        full_flags = 0;
        tests = 0;
        for k = 1:numel(specs)
            sc = lib.prepare(specs{k}, lv);
            for j = 1:n_sets
                % Same data set under both references
                key = [phantoms{k, 1} '_reference'];
                fit = make_fit(sc, key, j);
                o = struct('replicates', n_rep, 'seed', lib.seed(key, j, 2));
                o.reference = 'fixed_weight_reselect';
                fixed = INV.DIAGNOSE('global_predictive', fit, cfg, o);
                o.reference = 'full';
                full = INV.DIAGNOSE('global_predictive', fit, cfg, o);
                % Largest quantile shift as a share of the full interval
                span = full.quantiles(2)-full.quantiles(1);
                worst = max(worst, max(abs(fixed.quantiles- ...
                    full.quantiles))/span);
                flags = flags+fixed.flag;
                full_flags = full_flags+full.flag;
                tests = tests+1;
            end
        end
        % Flag count of the fixed-weight reference inside the limits at the...
            % ...nominal rate 0.002
        [lo, hi] = binomial_limits(tests, 0.002);
        % Quantile shifts of at most 10 percent of the interval width
        within = worst <= 0.10;
        % Result with the quantile shift and the flag counts of both references
        out = struct('pass', within && flags >= lo && flags <= hi, ...
            'draws', tests, 'release_draws', numel(specs)*release_sets, ...
            'summary', struct('largest_quantile_shift_over_range', worst, ...
            'fixed_weight_flags', flags, 'full_flags', full_flags, ...
            'tests', tests, 'lower_count', lo, 'upper_count', hi, ...
            'replicates', n_rep));
    end
end

function out = flag_outcome(results, nominal, release, n_rep)
% Rule outcome of a false-flag row from the diagnostic results of its data...
%     ...sets. Only checked results are trials. An unresolved result is...
%     ...never counted, it leaves the row incomplete with its count and...
%     ...reasons. The posterior source and conditioning of the results are...
%     ...kept in the summary
status = cellfun(@(d) d.status, results, 'UniformOutput', false);
checked = strcmp(status, 'checked');
flags = sum(cellfun(@(d) d.flag, results(checked)));
tests = sum(checked);
p_values = cellfun(@(d) d.p_value, results(checked));
% Pass when every result is a trial and the flag count lies inside the...
    % ...exact binomial limits of the nominal rate
[lo, hi] = binomial_limits(tests, nominal);
summary = struct('flags', flags, 'tests', tests, ...
    'unresolved', sum(~checked), 'nominal', nominal, 'lower_count', lo, ...
    'upper_count', hi, 'replicates', n_rep, 'min_p', min(p_values), ...
    'reference', text_of(results, 'mode'), ...
    'posterior_source', text_of(results, 'posterior_source'), ...
    'conditioning', text_of(results, 'conditioning'));
out = struct('pass', all(checked) && flags >= lo && flags <= hi, ...
    'draws', tests, 'release_draws', release, 'summary', summary);
if ~all(checked)
    out.incomplete = true;
    out.incomplete_reason = sprintf(['%d of %d predictive checks ' ...
        'unresolved and not counted (%s)'], sum(~checked), numel(results), ...
        strjoin(unique(status(~checked)), ', '));
end
end

function text = text_of(results, name)
% Distinct texts of one field over the results, joined, empty when none...
%     ...carries the field
texts = {};
for k = 1:numel(results)
    if isfield(results{k}, name), texts{end+1} = results{k}.(name); end %#ok<AGROW>
end
text = strjoin(unique(texts, 'stable'), '; ');
end

function [lo, hi] = binomial_limits(n, p)
% Central 99 percent exact binomial limits of a count
k = (0:n)';
% Binomial mass of counts 0 to n in log form
pmf = exp(gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)+k*log(p)+ ...
    (n-k)*log1p(-p));
% Smallest count with cumulative mass above 0.005 and largest with upper...
    % ...tail above 0.005
cdf = cumsum(pmf);
lo = k(find(cdf > 0.005, 1, 'first'));
upper_tail = 1-[0; cdf(1:end-1)];
hi = k(find(upper_tail > 0.005, 1, 'last'));
end
