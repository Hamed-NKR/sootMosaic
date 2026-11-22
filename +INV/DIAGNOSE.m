function out = DIAGNOSE(check, input, cfg, opts)
% "DIAGNOSE" evaluates one diagnostic of an inversion and the release test.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     check: Name of a diagnostic, 'all' or 'release'. Names are...
%         ...lambda_grid_edge, lambda_width, global_predictive,...
%         ...residual_structure, draw_predictive, lambda_crosscheck,...
%         ...family_sensitivity, grid_sensitivity, active_bound_share,...
%         ...sampler_agreement, up_down, route_agreement,...
%         ...tail_parametric_vs_bound, aac_comparison, nuisance_at_bound,...
%         ...impactor_range, variant_agreement, term_response and...
%         ...scan_profile_departure
%     input: Structure holding the quantities of that diagnostic. For...
%         ...'all' a structure whose field names are diagnostic names. For...
%         ...'release' the run record with a gate_record field, a record...
%         ...structure or the path of a MAT file holding one
%     cfg: Resolved +INV configuration. Only cfg.diagnostics, cfg.checks...
%         ...and, for 'release', the gate and digest sections are read
%     opts: Optional structure. seed and replicates for the simulated...
%         ...references, root, product and manifest for 'release'. The...
%         ...manifest of required results is always that of the installed...
%         ...catalog, QA.TEST_INV_COVERAGE('manifest'), and a supplied one...
%         ...that differs from it blocks the release
% Outputs:
%     out: Structure with flag (true marks a flag), status text and the...
%         ...numbers the diagnostic used. A diagnostic never changes a...
%         ...result and never removes a scan. 'all' returns checks, flags,...
%         ...flagged names and any_flag. 'release' returns releasable,...
%         ...message, reasons and pending rows
% ----------------------------------------------------------------------- %
% Method: Gelman et al. (1996), realized discrepancy and posterior...
%     ...predictive checks. Gelman et al. (2013, Sects. 11.4 and 11.5),...
%     ...split R-hat. Wald and Wolfowitz (1940), runs test. Sipkens et al....
%     (2020, part II, Eq. 26 caveat), active bound share. Golub et al....
%     (1979), Hansen (2000) and Groetsch (1984) through LAMBDA_XCHECK.
% Reimplementation from the published methods. Thresholds are the...
%     ...project defaults of config/main_inv/DEFAULTS.md, section 13.

% Filling the optional inputs and checking that the name is text
if nargin < 3, cfg = struct(); end
if nargin < 4 || isempty(opts), opts = struct(); end
if ~(ischar(check) || (isstring(check) && isscalar(check)))
    fail('Check', 'Expected a diagnostic name.');
end
check = char(check);
% Dispatching to the diagnostic of that name
switch check
    case 'all'
        out = run_all(input, cfg, opts);
    case 'release'
        out = release(input, cfg, opts);
    % Diagnostics of the scale posterior
    case 'lambda_grid_edge', out = lambda_grid_edge(input);
    case 'lambda_width', out = lambda_width(input, cfg);
    % Diagnostics of the fit to the counts
    case 'global_predictive', out = global_predictive(input, cfg, opts);
    case 'residual_structure', out = residual_structure(input, cfg);
    case 'draw_predictive', out = draw_predictive(input, cfg, opts);
    % Sensitivity of the statistics to the scale, the family and the grid
    case 'lambda_crosscheck', out = lambda_crosscheck(input, cfg);
    case 'family_sensitivity', out = family_sensitivity(input, cfg);
    case 'grid_sensitivity', out = grid_sensitivity(input);
    % Bound share and sampler agreement
    case 'active_bound_share', out = active_bound_share(input, cfg);
    case 'sampler_agreement', out = sampler_agreement(input, cfg);
    % Up and down scans and the two routes share one comparison
    case 'up_down', out = paired_agreement(input, cfg, 'updown_check');
    case 'route_agreement', out = paired_agreement(input, cfg, 'route_check');
    % Diagnostics of the tail, the instruments and the variants
    case 'tail_parametric_vs_bound', out = tail_check(input);
    case 'aac_comparison', out = aac_comparison(input);
    case 'nuisance_at_bound', out = nuisance_check(input, cfg);
    case 'impactor_range', out = impactor_range(input, cfg);
    case 'variant_agreement', out = variant_agreement(input, cfg);
    case 'term_response', out = term_response(input, cfg);
    case 'scan_profile_departure', out = profile_departure(input, cfg);
    % Any other name is rejected
    otherwise, fail('Check', ['Unknown diagnostic: ' check]);
end
end

function names = check_names()
% Names of all single diagnostics, in the order of the header
names = {'lambda_grid_edge', 'lambda_width', 'global_predictive', ...
    'residual_structure', 'draw_predictive', 'lambda_crosscheck', ...
    'family_sensitivity', 'grid_sensitivity', 'active_bound_share', ...
    'sampler_agreement', 'up_down', 'route_agreement', ...
    'tail_parametric_vs_bound', 'aac_comparison', 'nuisance_at_bound', ...
    'impactor_range', 'variant_agreement', 'term_response', ...
    'scan_profile_departure'};
end

function out = run_all(inputs, cfg, opts)
% Running every diagnostic that has a field in the input structure
if ~isstruct(inputs) || ~isscalar(inputs)
    fail('Inputs', 'Expected a structure with one field per diagnostic.');
end
% Rejecting field names that are not diagnostics
given = fieldnames(inputs)';
unknown = setdiff(given, check_names());
if ~isempty(unknown)
    fail('Inputs', ['Unknown diagnostic field: ' unknown{1}]);
end
% Running each diagnostic and collecting its result and its flag
checks = struct();
flags = struct();
flagged = {};
for k = 1:numel(given)
    r = INV.DIAGNOSE(given{k}, inputs.(given{k}), cfg, opts);
    checks.(given{k}) = r;
    flags.(given{k}) = r.flag;
    if r.flag, flagged{end+1} = given{k}; end %#ok<AGROW>
end
% Result with the names of all flagged diagnostics
out = struct('checks', checks, 'flags', flags, 'flagged', {flagged}, ...
    'any_flag', ~isempty(flagged));
end

function out = release(run_record, cfg, opts)
% Release test of one product against its gate record
if ~isfield(opts, 'root') || isempty(opts.root)
    opts.root = fileparts(fileparts(which('INV.RELEASE_GATE')));
end
if ~isfield(opts, 'product') || isempty(opts.product)
    opts.product = 'tandem';
end
% Taking the gate record from the run record or from a file
record = [];
if isstruct(run_record) && isfield(run_record, 'gate_record')
    record = run_record.gate_record;
end
if ischar(record) || isstring(record)
    record = read_record(char(record));
end
% A run without a gate record is not releasable
if isempty(record)
    out = struct('releasable', false, 'message', 'not releasable', ...
        'reasons', {{'no gate record'}}, 'pending', {{}}, ...
        'product', opts.product, 'flag', true, 'status', 'no gate record');
    return;
end
% Required results from the installed catalog of the validation suite at...
%     ...the full level. A missing catalog group is an error
manifest = QA.TEST_INV_COVERAGE('manifest');
% Evaluating the release predicate and mapping it to the flag
out = INV.RELEASE_GATE('predicate', record, run_record, opts.root, cfg, ...
    opts.product, manifest);
% A manifest supplied by the caller is accepted only when it equals the...
%     ...catalog
if isfield(opts, 'manifest') && ~isequal(opts.manifest, manifest)
    out.releasable = false;
    out.reasons{end+1} = 'supplied manifest differs from the catalog';
    out.message = 'not releasable';
end
out.flag = ~out.releasable;
out.status = out.message;
end

function record = read_record(file)
% Reading a gate record from a MAT file or a JSON file
record = [];
if ~isfile(file), return; end
[~, ~, ext] = fileparts(file);
% Choosing the reader from the file extension
if strcmpi(ext, '.mat')
    data = load(file);
    if isfield(data, 'record'), record = data.record; end
elseif strcmpi(ext, '.json')
    record = jsondecode(fileread(file));
end
end

% ---------------------------------------------------------------------- %
function out = lambda_grid_edge(input)
% The evidence maximum must keep two grid points from each end
if isfield(input, 'log_evidence_1') && isfield(input, 'log10_lambda_1')
    e = input.log_evidence_1(:);
    n = numel(e);
    [~, i] = max(e);
    inside = i >= 3 && i <= n-2; % Two points from each end (-)
    out = result(~inside, 'checked');
    % Reporting the position of the maximum and its distance from the edge
    out.index = i;
    out.grid_points = n;
    out.points_from_edge = min(i-1, n-i);
% A selected entry carries the edge flag of its evidence maximum
elseif isfield(input, 'd1_flag_1')
    out = result(logical(input.d1_flag_1), 'checked');
else
    fail('Input', 'Expected an evidence curve or a selected entry.');
end
if out.flag, out.status = 'evidence maximum near the grid edge'; end
end

function out = lambda_width(input, cfg)
% Standard deviation of log10 lambda against its limit (decades)
limit = cfg.diagnostics.lambda_width_max_decades;
w = input.lambda_sd_decades;
out = result(w > limit, 'checked');
out.lambda_sd_decades = w;
out.limit_decades = limit;
end

function out = global_predictive(fit, cfg, opts)
% Weighted residual sum of the fit against a simulated reference
d = cfg.diagnostics;
n_rep = option(opts, 'replicates', d.predictive_replicates);
mode = option(opts, 'reference', d.predictive_reference);
level = d.predictive_level;
% Seeding the generator for the replicates and restoring it afterwards
saved = rng;
restore = onCleanup(@() rng(saved));
rng(option(opts, 'seed', 1), 'twister');
% Observed weighted residual sum of squares of the fitted counts
sd = sqrt(fit.variance_counts2(:));
x = fit.selected.map_cm3_inv;
mu = max(fit.a*x, 0);
observed = sum(((fit.counts(:)-mu)./sd).^2);
% One simulated set of Poisson counts per replicate at the fitted mean
y = poisson_matrix(repmat(mu, 1, n_rep));
reference = zeros(n_rep, 1);
families = fit.bayes.families_1;
% Residual sum of squares of each simulated set after the refit
for r = 1:n_rep
    if strcmp(mode, 'fixed_weight_reselect')
        % Refit with the weights of the run and the stored factorization
        b = INV.BAYESF(fit.a./sd, y(:, r)./sd, fit.grid, ...
            struct('families_1', {families}, ...
            'factorization_1', fit.bayes.factorization_1));
        xr = b.selected_1{1}.map_cm3_inv;
        reference(r) = sum(((y(:, r)-fit.a*xr)./sd).^2);
    elseif strcmp(mode, 'full')
        % Weights from the replicate counts, then from the first fit (counts)
        s1 = sqrt(max(y(:, r), 1));
        b = INV.BAYESF(fit.a./s1, y(:, r)./s1, fit.grid, ...
            struct('families_1', {families}));
        s2 = sqrt(max(fit.a*b.selected_1{1}.map_cm3_inv, 1));
        b = INV.BAYESF(fit.a./s2, y(:, r)./s2, fit.grid, ...
            struct('families_1', {families}));
        % Residual sum of squares of the second fit with its own weights
        reference(r) = sum(((y(:, r)- ...
            fit.a*b.selected_1{1}.map_cm3_inv)./s2).^2);
    else
        fail('Reference', 'Unknown predictive reference mode.');
    end
end
% Reference interval of the central level and two-sided tail probability
tail = (1-level)/2;
q = quantile_of(reference, [tail, 1-tail]);
below = mean(reference <= observed);
p = 2*min(below, 1-mean(reference < observed)); % Two-sided p value (-)
out = result(observed < q(1) || observed > q(2), 'checked');
% Reporting the observed sum, the reference and the interval
out.observed = observed;
out.reference = reference;
out.quantiles = q;
out.p_value = min(1, p);
out.replicates = n_rep;
out.mode = mode;
end

function out = residual_structure(input, cfg)
% Runs test of the residual signs and lag-one autocorrelation
alpha = cfg.diagnostics.residual_alpha;
z = input.standardized_residual(:);
z = z(z ~= 0);
n = numel(z);
positive = z > 0;
n1 = sum(positive);
n2 = n-n1;
% Number of runs of equal sign with the Wald and Wolfowitz mean and variance...
    % ...for n1 positive and n2 negative residuals
runs = 1+sum(diff(positive) ~= 0);
mean_runs = 2*n1*n2/n+1; % Expected runs (-)
var_runs = 2*n1*n2*(2*n1*n2-n)/(n^2*(n-1)); % Variance of runs (-)
if var_runs > 0
    z_runs = (runs-mean_runs)/sqrt(var_runs);
else
    z_runs = 0;
end
% Lag-one autocorrelation and its normal score, with two-sided p values
r1 = sum(z(1:end-1).*z(2:end))/sum(z.^2);
z_lag = r1*sqrt(n);
p_runs = erfc(abs(z_runs)/sqrt(2)); % Two-sided normal tail (-)
p_lag = erfc(abs(z_lag)/sqrt(2)); % Two-sided normal tail (-)
out = result(p_runs < alpha || p_lag < alpha, 'checked');
% Reporting the two tests and their p values
out.runs = runs;
out.runs_z = z_runs;
out.runs_p = p_runs;
out.lag_one = r1;
out.lag_one_p = p_lag;
out.alpha = alpha;
end

function out = draw_predictive(fit, cfg, opts)
% Realized discrepancy against posterior draws (Gelman et al. 1996)
d = cfg.diagnostics;
n_draw = option(opts, 'replicates', d.predictive_replicates);
bounds = d.predictive_p_bounds;
saved = rng;
restore = onCleanup(@() rng(saved));
rng(option(opts, 'seed', 1), 'twister');
% Posterior draws from the Gaussian covariance, cut at zero (cm^-3)
x = fit.selected.map_cm3_inv(:);
c = fit.selected.covariance_cm6_inv;
[v, e] = eig((c+c')/2);
root = v*diag(sqrt(max(diag(e), 0)));
xs = max(x+root*randn(numel(x), n_draw), 0);
% Replicated counts and the deviance of observed and replicated counts
mu = max(fit.a*xs, eps);
yrep = poisson_matrix(mu);
y = fit.counts(:);
dev_obs = poisson_deviance(repmat(y, 1, n_draw), mu);
dev_rep = poisson_deviance(yrep, mu);
p = mean(dev_rep >= dev_obs);
out = result(p < bounds(1) || p > bounds(2), 'checked');
out.p_value = p;
% Reporting the bounds and the replicate count
out.bounds = bounds;
out.replicates = n_draw;
end

function out = lambda_crosscheck(input, cfg)
% Cross-check lambdas far from the evidence lambda that move a statistic
d = cfg.diagnostics;
% Alternative lambdas from the three cross-check methods
names = {'gcv_lambda_cm3', 'lcurve_lambda_cm3', 'discrepancy_lambda_cm3'};
[ref, ref_sd] = input.statistic(input.lambda_cm3);
flagged = false(1, 3);
decades = nan(1, 3);
change = nan(1, 3);
% Distance of each alternative lambda from the evidence lambda (decades)
for k = 1:3
    l = input.xcheck.(names{k});
    if ~isfinite(l), continue; end
    decades(k) = log10(l/input.lambda_cm3);
    [value, ~] = input.statistic(l);
    % Largest shift over the elements of the statistic in SD units
    change(k) = max(abs(value(:)-ref(:))./ref_sd(:));
    % Flagged when both the distance and the shift pass their limits
    flagged(k) = abs(decades(k)) > d.lambda_difference_decades && ...
        change(k) > d.statistic_difference_sd;
end
out = result(any(flagged), 'checked');
% Reporting the methods and their flags
out.methods = {'gcv', 'lcurve', 'discrepancy'};
out.method_flags = flagged;
out.decades_from_evidence = decades;
out.change_in_sd = change;
end

function out = family_sensitivity(input, cfg)
limit = cfg.diagnostics.statistic_difference_sd;
% Largest change of a statistic between prior families in SD units
change = abs(input.alternatives-input.value(:))./input.sd(:);
out = result(any(change(:) > limit), 'checked');
out.change_in_sd = change;
out.limit_sd = limit;
end

function out = grid_sensitivity(input)
% Grid refinement check, which carries its own pass value
out = result(~logical(input.pass), 'checked');
out.report = input;
end

function out = active_bound_share(input, cfg)
% Share of bins on the nonnegativity bound inside the window
x = input.x(:);
mask = true(size(x));
if isfield(input, 'window_1') && ~isempty(input.window_1)
    mask = logical(input.window_1(:));
end
tol = option(input, 'tolerance_1', 0);
% A bin is active when it is at or below the tolerance times the maximum
active = x(mask) <= tol*max(x);
share = mean(active);
out = result(share > cfg.diagnostics.active_bound_share_max, 'checked');
out.share = share;
out.limit = cfg.diagnostics.active_bound_share_max;
end

function out = sampler_agreement(input, cfg)
% Constrained sampler inside the delta interval, chains converged
d = cfg.diagnostics;
chains = input.chains;
level = d.agreement_level;
tails = [(1-level)/2, (1+level)/2];
[n, m] = size(chains);
if m ~= d.sampler_chains
    fail('Chains', 'The chain count differs from the configuration.');
end
rhat = split_rhat(chains);
% Pooled interval and its half width over all chains
pooled = quantile_of(chains(:), tails);
half = (pooled(2)-pooled(1))/2;
per_chain = zeros(m, 2);
% Interval of each chain and the Monte Carlo error of its limits
for k = 1:m, per_chain(k, :) = quantile_of(chains(:, k), tails); end
mc_error = std(per_chain, 0, 1)/sqrt(m);
% Resolved with R-hat below its limit and errors under 5 percent of half width
resolved = rhat < d.sampler_rhat_max && all(mc_error < 0.05*half);
inside = pooled(1) >= input.delta_interval(1) && ...
    pooled(2) <= input.delta_interval(2);
if ~resolved
    % An unresolved sampler is flagged only when the policy asks for it
    flag = strcmp(d.sampler_unresolved_policy, 'flag');
    out = result(flag, 'unresolved');
else
    out = result(~inside, 'checked');
end
% Reporting the chain statistics and the interval
out.rhat = rhat;
out.sampler_interval = pooled;
out.mc_error = mc_error;
out.inside_delta = inside;
out.draws_per_chain = n;
end

function out = paired_agreement(input, cfg, key)
% Difference of two estimates against their combined interval
if isfield(cfg.diagnostics, key) && ~cfg.diagnostics.(key)
    out = result(false, 'disabled');
    return;
end
[a, sa, b, sb] = pair_fields(input);
level = cfg.diagnostics.agreement_level;
% Critical z of the two-sided normal interval at the agreement level
crit = sqrt(2)*erfinv(level);
z = (a(:)-b(:))./sqrt(sa(:).^2+sb(:).^2);
out = result(any(abs(z) > crit), 'checked');
out.difference = a(:)-b(:);
out.z = z;
out.critical_z = crit;
out.scan_flags = abs(z) > crit;
end

function [a, sa, b, sb] = pair_fields(input)
% Picks the two estimates and their SD from an up and down pair or a route pair
if isfield(input, 'up')
    a = input.up.value; sa = input.up.sd;
    b = input.down.value; sb = input.down.sd;
else
    a = input.route_a.value; sa = input.route_a.sd;
    b = input.route_b.value; sb = input.route_b.sd;
end
end

function out = tail_check(input)
% Compares the parametric tail value with the bound
bound = input.bound_FN;
parametric = input.parametric_FN;
% A bound of one or more, or an undefined bound, leaves nothing to compare
if ~isfinite(bound) || bound >= 1
    out = result(false, 'no bound');
else
    out = result(parametric > bound, 'checked');
    if out.flag
        out.status = ['parametric value above the bound, neither is ' ...
            'adjusted, either may be wrong'];
    end
end
% Reporting both tail values
out.parametric_FN = parametric;
out.bound_FN = bound;
end

function out = aac_comparison(input)
% A model-conditional distance, reported and never a pass or fail
out = result(false, 'reported');
out.distance = input.distance;
end

function out = nuisance_check(input, cfg)
% Nuisance parameters at a bound and their share of the window
limit = cfg.diagnostics.nuisance_share_max;
span = input.upper(:)-input.lower(:);
% A value is at a bound when within the fraction tol of the range
tol = option(input, 'bound_tolerance_1', 1e-3);
at_bound = abs(input.value(:)-input.lower(:)) <= tol*span | ...
    abs(input.upper(:)-input.value(:)) <= tol*span;
share = input.nuisance_number/input.window_number;
out = result(any(at_bound) || share > limit, 'checked');
% Reporting the bound hits and the share
out.at_bound = at_bound;
out.share = share;
out.share_limit = limit;
if out.flag
    % A flag adds both sets of moments to the report
    out.moments_side_by_side = struct('corrected', input.corrected, ...
        'uncorrected', input.uncorrected);
    out.status = 'corrected and uncorrected moments reported side by side';
end
end

function out = impactor_range(input, cfg)
% Flow inside the stated nozzle range and the Eq. B-1 cut near the logged...
%     ...one. The model cut comes from GRID_RULE (3082 manual, Eq. B-1)
range = cfg.diagnostics.impactor_flow_range_lpm;
tol = cfg.checks.impactor_d50_rel_tol;
% Flow outside the nozzle range (L/min)
outside = input.flow_lpm < range(1) || input.flow_lpm > range(2);
% Relative cut difference, given or from the model and the logged cut
if isfield(input, 'd50_relative_difference_1')
    rel = input.d50_relative_difference_1;
else
    rel = input.model_d50_nm/input.logged_d50_nm-1;
end
% Mismatch when the difference passes the tolerance
mismatch = abs(rel) > tol;
out = result(outside || mismatch, 'checked');
% Reporting the range check and the cut difference
out.outside_flow_range = outside;
out.d50_mismatch = mismatch;
out.d50_relative_difference = rel;
end

function out = variant_agreement(input, cfg)
% Largest difference between variants in SD units
limit = cfg.diagnostics.variant_difference_sd;
ratio = abs(input.difference(:))./input.sd(:);
out = result(any(ratio > limit), 'checked');
out.ratio = ratio;
out.column_flags = ratio > limit;
out.limit_sd = limit;
end

function out = term_response(input, cfg)
% Correlation of each drawn term with its statistic (t test)
level = cfg.diagnostics.term_response_level;
terms = input.terms;
n_terms = numel(terms);
r = zeros(n_terms, 1);
p = zeros(n_terms, 1);
bad = false(n_terms, 1);
% Correlation and p value of each term
for k = 1:n_terms
    v = terms(k).values(:);
    s = terms(k).statistic(:);
    n = numel(v);
    % A constant term or statistic has no correlation
    if std(v) == 0 || std(s) == 0
        r(k) = 0;
        p(k) = 1;
    else
        % Correlation of the term with its statistic and the two-sided t...
            % ...test p value
        c = corrcoef(v, s);
        r(k) = c(1, 2);
        t2 = r(k)^2*(n-2)/max(1-r(k)^2, eps); % Squared t score (-)
        p(k) = betainc((n-2)/(n-2+t2), (n-2)/2, 0.5);
    end
    % A term moves when the p value is below one minus the level
    moves = p(k) < 1-level;
    % A term expected to move must correlate with its statistic and, when a...
        % ...sign is given, with that sign
    if strcmp(terms(k).expected, 'moves')
        bad(k) = ~moves;
        if isfield(terms, 'sign') && ~isempty(terms(k).sign) && moves
            bad(k) = bad(k) || sign(r(k)) ~= sign(terms(k).sign);
        end
    end
end
out = result(any(bad), 'checked');
% Reporting the correlation of each term
out.names = {terms.name};
out.correlation = r;
out.p_value = p;
out.term_flags = bad;
end

function out = profile_departure(input, cfg)
% Share of the profile that departs from the observed concentrations
d = cfg.diagnostics;
v = input.sample_volume_cm3(:);
profile = input.profile_cm3_inv(:);
% Poisson SD of a concentration from its sample volume (cm^-3)
sd = sqrt(max(profile.*v, 1))./v;
depart = abs(input.concentration_cm3_inv(:)-profile) > ...
    d.profile_departure_sd*sd;
share = mean(depart);
out = result(share > d.profile_departure_share_max, 'checked');
out.share = share;
out.limit = d.profile_departure_share_max;
end

% ---------------------------------------------------------------------- %
function r = split_rhat(chains)
% Split R-hat, Gelman et al. (2013, Sect. 11.4)
n = floor(size(chains, 1)/2);
parts = [chains(1:n, :), chains(n+1:2*n, :)];
w = mean(var(parts, 0, 1));
b = n*var(mean(parts, 1), 0);
r = sqrt(((n-1)/n*w+b/n)/w); % R-hat (-)
end

function q = quantile_of(x, p)
% Empirical quantiles by linear interpolation of the sorted sample
x = sort(x(:));
n = numel(x);
pos = min(max(p(:)'*n+0.5, 1), n); % Position in the sorted sample (-)
lo = floor(pos);
hi = min(lo+1, n);
q = x(lo)'.*(1-(pos-lo))+x(hi)'.*(pos-lo);
end

function d = poisson_deviance(y, mu)
% Poisson deviance of counts y with means mu, summed over rows
t = y.*log(max(y, eps)./mu);
t(y == 0) = 0;
d = 2*sum(t-(y-mu), 1);
end

function y = poisson_matrix(mu)
% Exact Poisson counts by inversion of the cumulative sum below 10 and...
%     ...transformed rejection above (Hoermann 1993)
y = zeros(size(mu));
small = mu > 0 & mu < 10;
if any(small(:))
    m = mu(small);
    u = rand(size(m));
    % Probability of zero counts starts the cumulative sum
    pmf = exp(-m);
    cdf = pmf;
    k = zeros(size(m));
    % Inversion of the cumulative sum for means below 10
    for j = 1:60
        more = u > cdf;
        if ~any(more), break; end
        % Draws still above the sum take one more count
        k(more) = k(more)+1;
        pmf = pmf.*m/j;
        cdf = cdf+pmf;
    end
    y(small) = k;
end
big = find(mu >= 10)';
% Transformed rejection for the larger means
for i = big
    y(i) = ptrs(mu(i));
end
end

function k = ptrs(m)
% Transformed rejection draw for a mean of at least 10
b = 0.931+2.53*sqrt(m);
a = -0.059+0.02483*b;
inv_alpha = 1.1239+1.1328/(b-3.4);
vr = 0.9277-3.6224/(b-2);
while true
    u = rand-0.5;
    v = rand;
    us = 0.5-abs(u);
    % Candidate count and its acceptance tests
    k = floor((2*a/us+b)*u+m+0.43);
    if us >= 0.07 && v <= vr, return; end
    if k < 0 || (us < 0.013 && v > us), continue; end
    % Squeeze test of the acceptance in logarithms
    if log(v)+log(inv_alpha)-log(a/us^2+b) <= -m+k*log(m)-gammaln(k+1)
        return;
    end
end
end

function out = result(flag, status)
% Result structure with the flag and the status text
out = struct('flag', logical(flag), 'status', status);
end

function value = option(s, name, default)
% Option value with a default for a missing or empty field
if isfield(s, name) && ~isempty(s.(name)), value = s.(name); else, value = default; end
end

function fail(id, message)
% Raises a package error with the diagnostic identifier
error(['sootMosaic:DIAGNOSE:' id], '%s', message);
end
