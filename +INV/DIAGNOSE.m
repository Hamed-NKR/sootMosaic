function out = DIAGNOSE(check, input, cfg, opts)
% "DIAGNOSE" evaluates one diagnostic of an inversion and the release test.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     check: Name of a diagnostic, 'all', 'release', 'data_failure' or...
%         ...'predictive_replicates', which returns the replicate counts of...
%         ...the global predictive reference of a fit without refitting...
%         ...them, for inspection. Names are...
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
%         ...structure or the path of a MAT file holding one. A fit of the...
%         ...predictive checks may carry its noise model...
%         ...(extra_variance_counts2, between_ratio2) and its posterior...
%         ...draws or nodes with their posterior_scope, described at...
%         ...noise_model and posterior_draws. data_failure takes error,...
%         ...stage and scan_key and rethrows errors outside known data failures
%     cfg: Resolved +INV configuration. Only cfg.diagnostics, cfg.checks,...
%         ...cfg.variance.floor_counts and, for 'release', the gate and...
%         ...digest sections are read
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
%         ...message, reasons and pending rows. data_failure returns stage,...
%         ...scan_key and a fixed reason without the caught message
% ----------------------------------------------------------------------- %
% Method: Gelman et al. (1996), realized discrepancy and posterior...
%     ...predictive checks. Gelman et al. (2013, Sects. 11.4 and 11.5),...
%     ...split R-hat. Wald and Wolfowitz (1940), runs test. Sipkens et al....
%     (2020, part II, Eq. 26 caveat), active bound share. Golub et al....
%     (1979), Hansen (2000) and Groetsch (1984) through LAMBDA_XCHECK....
%     ...Bardsley and Fox (2012) through TGIBBS, nonnegative posterior...
%     ...draws. Sipkens et al. (2023, Eqs. 5 and 6), repeat noise terms....
%     ...Marsaglia and Tsang (2000), gamma draws of the common scale.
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
    case 'data_failure'
        out = failure_detail(input.error, input.stage, input.scan_key, true);
    case 'all'
        out = run_all(input, cfg, opts);
    case 'release'
        out = release(input, cfg, opts);
    case 'predictive_replicates'
        out = predictive_replicates(input, cfg, opts);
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
% Weighted residual sum of the fit against a simulated reference. The...
%     ...replicates follow the noise model of the fit, see replicate_counts....
%     ...Refits use the options of the run and its weighting rule with the...
%     ...count floor variance.floor_counts. The reference is conditional on...
%     ...the fitted mean and the declared noise model
d = cfg.diagnostics;
n_rep = option(opts, 'replicates', d.predictive_replicates);
mode = option(opts, 'reference', d.predictive_reference);
level = d.predictive_level;
floor_counts = cfg.variance.floor_counts;
% Seeding the generator for the replicates and restoring it afterwards
saved = rng;
restore = onCleanup(@() rng(saved));
rng(option(opts, 'seed', 1), 'twister');
% Observed weighted residual sum of squares of the fitted counts
sd = sqrt(fit.variance_counts2(:));
x = fit.selected.map_cm3_inv;
mu = max(fit.a*x, 0);
observed = sum(((fit.counts(:)-mu)./sd).^2);
% One simulated set of counts per replicate from the noise model of the fit
[extra, between] = noise_model(fit);
y = replicate_counts(mu, n_rep, extra, between);
reference = zeros(n_rep, 1);
% Options of the run for every refit, the stored factorization only with...
%     ...the weights of the run
fixed = run_options(fit);
fixed.factorization_1 = fit.bayes.factorization_1;
free = run_options(fit);
free.factorization_1 = [];
% Residual sum of squares of each simulated set after the refit
for r = 1:n_rep
    if strcmp(mode, 'fixed_weight_reselect')
        % Refit with the weights of the run and the stored factorization
        b = INV.BAYESF(fit.a./sd, y(:, r)./sd, fit.grid, fixed);
        xr = b.selected_1{1}.map_cm3_inv;
        reference(r) = sum(((y(:, r)-fit.a*xr)./sd).^2);
    elseif strcmp(mode, 'full')
        % Weights from the replicate counts, then from the first fit, each...
            % ...the floored Poisson variance plus the within-scan terms
        s1 = weight_sd(y(:, r), floor_counts, extra);
        b = INV.BAYESF(fit.a./s1, y(:, r)./s1, fit.grid, free);
        s2 = weight_sd(fit.a*b.selected_1{1}.map_cm3_inv, floor_counts, ...
            extra);
        b = INV.BAYESF(fit.a./s2, y(:, r)./s2, fit.grid, free);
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
out.noise_model = 'poisson';
if ~isempty(extra) || between > 0, out.noise_model = 'poisson_gaussian'; end
% Conditioning of the reference
if strcmp(mode, 'full')
    out.conditioning = ['fitted mean and declared noise model, weights ' ...
        're-estimated by the two-pass rule, lambda and family reselected'];
else
    out.conditioning = ['fitted mean and declared noise model, weights ' ...
        'fixed at the run, lambda and family reselected'];
end
end

function out = predictive_replicates(fit, cfg, opts)
% Replicate counts of the global predictive reference of a fit, one column...
%     ...per replicate, drawn as global_predictive draws them before any refit
n_rep = option(opts, 'replicates', cfg.diagnostics.predictive_replicates);
saved = rng;
restore = onCleanup(@() rng(saved));
rng(option(opts, 'seed', 1), 'twister');
mu = max(fit.a*fit.selected.map_cm3_inv, 0);
[extra, between] = noise_model(fit);
out = struct('counts', replicate_counts(mu, n_rep, extra, between), ...
    'mean_counts', mu);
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
% Realized discrepancy against posterior draws (Gelman et al. 1996). The...
%     ...draws are those supplied with the fit or truncated Gibbs draws of...
%     ...the nonnegative posterior, see posterior_draws. Replicates are...
%     ...Poisson counts, so a fit with a non-Poisson noise model is refused
d = cfg.diagnostics;
n_draw = option(opts, 'replicates', d.predictive_replicates);
bounds = d.predictive_p_bounds;
seed = option(opts, 'seed', 1);
[extra, between] = noise_model(fit);
if ~isempty(extra) || between > 0
    fail('NoiseModel', 'The draw check compares Poisson deviances only.');
end
% Posterior draws (cm^-3), their probabilities, source and conditioning
[xs, w, resolved, source, scope] = posterior_draws(fit, n_draw, seed);
saved = rng;
restore = onCleanup(@() rng(saved));
rng(seed, 'twister');
% Replicated counts and the deviance of observed and replicated counts
mu = max(fit.a*xs, eps);
yrep = poisson_matrix(mu);
y = fit.counts(:);
dev_obs = poisson_deviance(repmat(y, 1, size(xs, 2)), mu);
dev_rep = poisson_deviance(yrep, mu);
p = sum(w(:)'.*(dev_rep >= dev_obs));
if resolved
    out = result(p < bounds(1) || p > bounds(2), 'checked');
else
    % Draws of an unresolved sampler give no check, flagged when the...
        % ...policy asks for it
    out = result(strcmp(d.sampler_unresolved_policy, 'flag'), 'unresolved');
end
out.p_value = p;
% Reporting the bounds, the replicate count and the draws used
out.bounds = bounds;
out.replicates = size(xs, 2);
out.sampler_resolved = resolved;
out.posterior_source = source;
out.conditioning = scope;
out.posterior_mean_cm3_inv = xs*w(:);
out.zero_draw_share = sum(w(:)'.*any(xs <= 0, 1));
end

function [xs, w, resolved, source, scope] = posterior_draws(fit, n_draw, seed)
% Posterior draws of a fit (cm^-3) with their probabilities, their source...
%     ...and their conditioning. Draws supplied as draws_cm3_inv count only...
%     ...with draws_resolved_1 true, and draw_weights_1 gives their...
%     ...probabilities. Otherwise each posterior node, a precision_cm6 and a...
%     ...whitened rhs_cm3 in fit.posterior with probabilities weights_1, is...
%     ...sampled by TGIBBS, the Gaussian restricted to nonnegative values...
%     ...(Bardsley and Fox 2012). Supplied draws and nodes need the text...
%     ...posterior_scope that states what they are conditional on. Without...
%     ...nodes the selected solution and the weights of the run make one...
%     ...node, so the draws are conditional on the selected lambda and family
if (isfield(fit, 'draws_cm3_inv') && ~isempty(fit.draws_cm3_inv)) || ...
        (isfield(fit, 'posterior') && ~isempty(fit.posterior))
    scope = option(fit, 'posterior_scope', '');
    if ~(ischar(scope) || (isstring(scope) && isscalar(scope))) || ...
            isempty(strtrim(char(scope)))
        fail('Scope', 'Supplied draws or nodes need their posterior_scope text.');
    end
    scope = char(scope);
end
if isfield(fit, 'draws_cm3_inv') && ~isempty(fit.draws_cm3_inv)
    source = 'supplied draws';
    xs = fit.draws_cm3_inv;
    if ~isnumeric(xs) || ~isreal(xs) || ~ismatrix(xs) || ...
            size(xs, 1) ~= size(fit.a, 2) || any(~isfinite(xs(:)) | xs(:) < 0)
        fail('Draws', 'Supplied draws must be finite and nonnegative, one row per cell.');
    end
    w = probabilities(option(fit, 'draw_weights_1', ones(size(xs, 2), 1)), ...
        size(xs, 2), 'Draws');
    resolved = isequal(option(fit, 'draws_resolved_1', false), true);
    return;
end
% Posterior nodes, by default the selected solution with the weights of the run
if isfield(fit, 'posterior') && ~isempty(fit.posterior)
    source = 'supplied nodes';
    nodes = fit.posterior;
else
    source = 'selected precision';
    scope = ['selected lambda and prior family, observation weights ' ...
        'fixed at the run'];
    sd = sqrt(fit.variance_counts2(:));
    nodes = struct('precision_cm6', fit.selected.precision_cm6, ...
        'rhs_cm3', (fit.a./sd)'*(fit.counts(:)./sd));
end
p = probabilities(option(fit, 'weights_1', ones(numel(nodes), 1)), ...
    numel(nodes), 'Posterior');
% Sampler convergence is judged on the deviance and the total expected counts
statistic = @(x) [poisson_deviance(fit.counts(:), max(fit.a*x, eps)); ...
    sum(fit.a*x)];
blocks = cell(numel(nodes), 1);
weights = cell(numel(nodes), 1);
resolved = true;
for k = 1:numel(nodes)
    q = nodes(k).precision_cm6;
    [draws, info] = INV.TGIBBS((q+q')/2, nodes(k).rhs_cm3(:), ...
        struct('seed_1', mod(seed+k-1, 2^32)), statistic);
    resolved = resolved && info.resolved_1;
    % Draws of all chains thinned evenly to the share of the node
    draws = reshape(draws, size(draws, 1), []);
    pick = unique(round(linspace(1, size(draws, 2), ...
        max(1, round(n_draw*p(k))))));
    blocks{k} = draws(:, pick);
    weights{k} = repmat(p(k)/numel(pick), numel(pick), 1);
end
xs = [blocks{:}];
w = vertcat(weights{:});
end

function p = probabilities(p, n, id)
% Probabilities from nonnegative weights with a positive sum, one per item
if ~isnumeric(p) || ~isreal(p) || numel(p) ~= n || ...
        any(~isfinite(p(:)) | p(:) < 0) || sum(p(:)) <= 0
    fail(id, 'Weights must be nonnegative with a positive sum, one per item.');
end
p = p(:)/sum(p(:));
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
% Bins of a scan that depart from the profile of its repeat group, against...
%     ...the number that Poisson noise alone gives. A bin departs when its...
%     ...concentration lies more than profile_departure_sd Poisson SD from...
%     ...the profile. The scan is flagged when the chance of at least its...
%     ...number of departing bins, a Poisson-binomial tail from the exact...
%     ...Poisson exceedance probability of each bin, is below...
%     ...profile_departure_tail_probability_max. The profile is taken as...
%     ...known and the bins as independent counts
d = cfg.diagnostics;
v = input.sample_volume_cm3(:);
profile = input.profile_cm3_inv(:);
k = d.profile_departure_sd;
% Expected counts of each bin and their Poisson SD, at least one count
m = profile.*v;
s = sqrt(max(m, 1));
% A bin departs by more than k Poisson SD of its concentration (cm^-3)
depart = abs(input.concentration_cm3_inv(:)-profile) > k*s./v;
% Chance that Poisson counts of mean m leave the band m -/+ k*s, the counts...
%     ...above floor(m+k*s) and those below ceil(m-k*s)
above = gammainc(m, floor(m+k*s)+1, 'lower');
below = poisson_cdf(ceil(m-k*s)-1, m);
p = min(above+below, 1);
% Upper tail of the number of departing bins, a sum of independent...
%     ...Bernoulli bins
count = sum(depart);
mass = 1;
for j = 1:numel(p)
    mass = conv(mass, [1-p(j); p(j)]);
end
tail = min(1, sum(mass(count+1:end)));
out = result(tail < d.profile_departure_tail_probability_max, 'checked');
% Reporting the departing share, its chance value and the expected share
out.share = mean(depart);
out.departing_bins = count;
out.expected_share = mean(p);
out.p_value = tail;
out.limit = d.profile_departure_tail_probability_max;
end

function f = poisson_cdf(j, m)
% Probability of at most j counts at Poisson mean m, zero below j = 0
f = zeros(size(m));
inside = j >= 0;
f(inside) = gammainc(m(inside), j(inside)+1, 'upper');
end

% ---------------------------------------------------------------------- %
function [extra, between] = noise_model(fit)
% Noise model of a fit beyond Poisson counts. extra_variance_counts2 maps a...
%     ...column of expected counts to the variance of the Gaussian...
%     ...within-scan terms of each bin (counts^2), between_ratio2 is the...
%     ...relative variance of a scale common to all bins of a scan...
%     ...(Sipkens et al. 2023, Eqs. 5 and 6). Both are absent for Poisson...
%     ...counts
extra = option(fit, 'extra_variance_counts2', []);
if ~isempty(extra) && ~isa(extra, 'function_handle')
    fail('NoiseModel', 'extra_variance_counts2 must be a function handle.');
end
between = option(fit, 'between_ratio2', 0);
if ~isnumeric(between) || ~isreal(between) || ~isscalar(between) || ...
        ~isfinite(between) || between < 0
    fail('NoiseModel', 'between_ratio2 must be a nonnegative scalar.');
end
end

function v = extra_variance(extra, m)
% Within-scan variance of the bins at expected counts m (counts^2), zero...
%     ...for Poisson counts
v = zeros(size(m));
if isempty(extra), return; end
v = extra(m);
if ~isnumeric(v) || ~isreal(v) || ~isequal(size(v), size(m)) || ...
        any(~isfinite(v(:)) | v(:) < 0)
    fail('NoiseModel', 'The within-scan variance must be finite and nonnegative per bin.');
end
end

function y = replicate_counts(mu, n_rep, extra, between)
% Replicate counts, one column each. A scale S common to the bins of a...
%     ...replicate, Poisson counts at the scaled mean S mu and Gaussian...
%     ...within-scan terms of variance extra(S mu). S is gamma with shape...
%     ...1/between and scale between, nonnegative with mean one and...
%     ...variance between (project default, the simplest nonnegative law...
%     ...with exactly these two moments). Bin i then has mean mu_i and...
%     ...variance mu_i + E[extra_i(S mu)] + mu_i^2 between, and two bins...
%     ...covary by mu_i mu_j between. Without the scale and the...
%     ...within-scan terms the draws are the Poisson draws alone
m = repmat(mu, 1, n_rep);
if between > 0
    m = m.*gamma_draw(1/between, n_rep)*between;
end
y = poisson_matrix(m);
if ~isempty(extra)
    for r = 1:n_rep
        y(:, r) = y(:, r)+sqrt(extra_variance(extra, m(:, r))).* ...
            randn(numel(mu), 1);
    end
end
end

function g = gamma_draw(shape, n)
% Row of n unit-scale gamma draws of the given shape, Marsaglia and Tsang...
%     ...(2000), with the draw of shape + 1 times U^(1/shape) below shape 1
boost = shape < 1;
a = shape+boost;
d = a-1/3;
c = 1/sqrt(9*d);
g = zeros(1, n);
for j = 1:n
    while true
        z = randn;
        v = (1+c*z)^3;
        if v <= 0, continue; end
        % Squeeze and full acceptance tests of the transformed normal draw
        u = rand;
        if u < 1-0.0331*z^4 || log(u) < z^2/2+d*(1-v+log(v))
            g(j) = d*v;
            break;
        end
    end
end
if boost, g = g.*rand(1, n).^(1/shape); end
end

function s = weight_sd(m, floor_counts, extra)
% Weight SD of the two-pass rule, the Poisson variance of the counts or...
%     ...fitted counts m above the count floor plus the within-scan terms
s = sqrt(max(m, floor_counts)+extra_variance(extra, max(m, 0)));
end

function o = run_options(fit)
% BAYESF options of the run, or its prior families when none are stored
if isfield(fit.bayes, 'options_1') && isstruct(fit.bayes.options_1)
    o = fit.bayes.options_1;
else
    o = struct('families_1', {fit.bayes.families_1});
end
end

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
big = find(mu >= 10);
% Transformed rejection for the larger means, one element at a time for a...
%     ...mean of any shape
for i = big(:)'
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
