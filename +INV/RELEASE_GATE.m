function out = RELEASE_GATE(action, varargin)
% "RELEASE_GATE" holds the arithmetic and the predicate of the validation gate.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     action: Text selecting the operation, with the remaining arguments:
%     'pass_probability', p, settings: Exact two-stage pass and failure...
%         ...probability of one interval case of true coverage p
%     'case', x1, n1, x2, n2, settings: Count rule of one case. x2 and n2...
%         ...are empty when no confirmation stage was run
%     'pooled', x, n, settings: Pooled empirical proportion rule of a row
%     'pooled_one_sided', x, n, settings: Pooled rule of a one-sided row
%     'wilson', x, n: Wilson (1927) 95 percent score limits
%     'characteristics', case_count, p, pooled_draws, settings: Failure...
%         ...probabilities of the interval count rule over case_count...
%         ...independent cases and of one pooled rule. Not the failure...
%         ...probability of the whole predicate
%     'row_characteristics', results, p, settings, manifest: Failure...
%         ...probabilities per product and per row from the eligible cases...
%         ...and their actual draw counts. The row failure is the joint...
%         ...probability of the count rules and the pooled rule over the...
%         ...shared first-stage counts, the components are listed apart
%     'digest', root, cfg, settings: Dependency and configuration digests....
%         ...The dependency digest always hashes the package, the code of...
%         ...other packages it calls and the files that code reads....
%         ...gate.dependency_files of cfg and dependency_files of settings...
%         ...add patterns to that set and never remove one. A separate...
%         ...validation digest hashes the validation suite (the coverage...
%         ...runner and its private files). A gate record holds both, the...
%         ...numerical checkpoints only the dependency digest
%     'configuration', cfg: Configuration digest alone, the files not read
%     'hash', value: SHA-256 of a typed encoding of a value (class, size,...
%         ...the bits of every number, sparse indices, field names and...
%         ...container boundaries). Equal values give equal hashes. Values...
%         ...of other classes, function handles included, are refused with...
%         ...sootMosaic:RELEASE_GATE:Hash
%     'evaluate', results, settings, manifest: Decisions of every case and...
%         ...row from their counts, never from stored flags. Expected...
%         ...withholding comes from the manifest, none without it. The kind...
%         ...and product of a statistic listed in the manifest and the...
%         ...release_draws it declares for a rule row replace the stored...
%         ...ones. Counts that are not finite whole numbers fail or leave a...
%         ...rule incomplete
%     'record', results, cfg, root, mode: Gate record. cfg is the...
%         ...procedure configuration as supplied, before the synthetic...
%         ...overrides of the suite
%     'predicate', record, run_record, root, cfg, product, manifest:...
%         ...Release decision. manifest lists the required rows, cases,...
%         ...statistics and expected withholding of the catalog at the...
%         ...full level. Without it nothing is releasable. INV.DIAGNOSE...
%         ...release builds it from the installed catalog. A stored kind or...
%         ...product that differs from the manifest, or a rule row whose...
%         ...release_draws the manifest does not declare, blocks the release
%     settings: Optional scalar structure with first_stage_draws,...
%         ...confirmation_draws, first_stage_pass_count,...
%         ...combined_pass_count, pooled_min, pooled_max,...
%         ...wilson_upper_min and withholding_draw_factor. Defaults are...
%         ...cfg.gate of the example configuration, resolved here when...
%         ...settings is empty
% Outputs:
%     out: Scalar structure or number, depending on the action
% ----------------------------------------------------------------------- %
% Method: Wilson (1927) score interval; exact binomial probabilities of the...
%     ...two-stage rule, X ~ Bin(n1, p) and Y ~ Bin(n2, p), pass when X >= a...
%     ...or X + Y >= b, with the pooled proportion tested directly....
%     ...SHA-256 (FIPS 180-4) digests over newline-normalized files.
% Reimplementation from the published methods. Rules and counts are the...
%     ...project defaults of config/main_inv/DEFAULTS.md, section 17.

% Checking the action name
if nargin < 1 || ~(ischar(action) || (isstring(action) && isscalar(action)))
    fail('Action', 'Expected an action name.');
end
action = char(action);
% Dispatching each action to its function
switch action
    case 'pass_probability'
        out = pass_probability(varargin{1}, arg(varargin, 2));
    case 'case'
        out = case_rule(varargin{1:4}, arg(varargin, 5));
    % Pooled rules of a row and the Wilson limits
    case 'pooled'
        out = pooled_rule(varargin{1}, varargin{2}, arg(varargin, 3));
    case 'pooled_one_sided'
        out = pooled_one_sided(varargin{1}, varargin{2}, arg(varargin, 3));
    case 'wilson'
        [out.lower, out.upper] = wilson(varargin{1}, varargin{2});
    case 'characteristics'
        out = characteristics(varargin{1}, varargin{2}, varargin{3}, ...
            arg(varargin, 4));
    case 'row_characteristics'
        out = row_characteristics(varargin{1}, varargin{2}, ...
            arg(varargin, 3), arg(varargin, 4));
    % Digests, decisions, the gate record and the release decision
    case 'digest'
        out = digests(varargin{1}, varargin{2}, arg(varargin, 3));
    case 'configuration'
        out = configuration_digest(varargin{1});
    case 'hash'
        out = value_hash(varargin{1});
    case 'evaluate'
        out = evaluate(varargin{1}, arg(varargin, 2), arg(varargin, 3));
    case 'record'
        out = make_record(varargin{:});
    case 'predicate'
        out = predicate(varargin{:});
    % Any other action is rejected
    otherwise
        fail('Action', ['Unknown action: ' action]);
end
end

function value = arg(list, index)
% Argument at the index of the list, empty when absent
if numel(list) >= index, value = list{index}; else, value = []; end
end

function s = default_settings(s)
% Filling the settings that are not given with the project defaults
base = struct('first_stage_draws', 200, 'confirmation_draws', 400, ...
    'first_stage_pass_count', 180, 'combined_pass_count', 552, ...
    'pooled_min', 0.90, 'pooled_max', 0.99, 'wilson_upper_min', 0.95, ...
    'one_sided_case_min', 0.90, 'withholding_draw_factor', 4);
% withholding_draw_factor is the draw cap of the full level as a multiple...
%     ...of the first-stage draws. Withholding counts only after that many...
%     ...draws
% Copying every default that the settings do not give
if isempty(s), s = struct(); end
for name = fieldnames(base)'
    if ~isfield(s, name{1}), s.(name{1}) = base.(name{1}); end
end
end

function [lower, upper] = wilson(x, n)
% Wilson (1927) score limits at the 95 percent level
z = 1.959963984540054; % 95 percent two-sided normal limit (-)
p = x./n;
% Center and half width of the score interval
center = (p+z^2./(2*n))./(1+z^2./n);
half = z*sqrt(p.*(1-p)./n+z^2./(4*n.^2))./(1+z^2./n);
lower = center-half;
upper = center+half;
end

function p = binomial_pmf(n, p_true)
% Binomial mass of 0 to n successes, exact at coverage 0 and 1
k = (0:n)';
if p_true <= 0
    p = double(k == 0);
elseif p_true >= 1
    p = double(k == n);
else
    % Log form of the binomial mass keeps the range of small values
    p = exp(gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)+k*log(p_true)+ ...
        (n-k)*log1p(-p_true));
end
end

function out = pass_probability(p_true, s)
% Failure is summed directly, so small failure probabilities keep their...
%     ...relative precision
s = default_settings(s);
% Rejecting a coverage outside 0 to 1
if ~isscalar(p_true) || ~isfinite(p_true) || p_true < 0 || p_true > 1
    fail('Probability', 'Expected a coverage between 0 and 1.');
end
% Draws of both stages and the pass counts of the first and combined stages
n1 = s.first_stage_draws;
n2 = s.confirmation_draws;
a = s.first_stage_pass_count;
b = s.combined_pass_count;
% Binomial masses of both stages and the cumulative mass of the second
px = binomial_pmf(n1, p_true);
py = binomial_pmf(n2, p_true);
below_cdf = cumsum(py);
failure = 0;
% Summing the failure over every first-stage count x below a
for x = 0:a-1
    need = b-x;
    % More successes are needed than the confirmation draws allow
    if need > n2
        failure = failure+px(x+1);
    % Fewer than b-x confirmation successes fail the combined count
    elseif need >= 1
        failure = failure+px(x+1)*below_cdf(need);
    end
end
% Probability of passing at the first stage (X at least a)
first_stage = sum(px(a+1:end));
out = struct('failure', failure, 'pass', 1-failure, ...
    'first_stage_pass', first_stage, 'p', p_true);
end

function out = case_rule(x1, n1, x2, n2, s)
% Count rule of one case with its first stage and optional confirmation
s = default_settings(s);
% Checking the counts against the draws of the rule
if ~isscalar(x1) || ~isscalar(n1) || x1 < 0 || x1 > n1 || x1 ~= fix(x1)
    fail('Counts', 'Expected whole first-stage successes within the draws.');
end
if n1 ~= s.first_stage_draws
    fail('Counts', 'First-stage draws differ from the rule.');
end
% A case needs confirmation below the first-stage pass count
needs = x1 < s.first_stage_pass_count;
out = struct('needs_confirmation', needs, 'stage', 'first', ...
    'pass', ~needs, 'status', 'passed');
% A first-stage pass carries no confirmation counts
if ~needs
    if ~isempty(x2) || ~isempty(n2)
        fail('Counts', 'A case that passed the first stage has no confirmation.');
    end
    return;
end
% Missing confirmation counts leave the case unpassed
if isempty(x2) || isempty(n2)
    out.stage = 'first';
    out.pass = false;
    out.status = 'confirmation missing';
    return;
end
% Checking the confirmation counts, then the combined pass count
if n2 ~= s.confirmation_draws || x2 < 0 || x2 > n2 || x2 ~= fix(x2)
    fail('Counts', 'Confirmation counts differ from the rule.');
end
out.stage = 'confirmed';
out.pass = x1+x2 >= s.combined_pass_count;
out.status = char(ternary(out.pass, 'passed', 'failed'));
end

function value = ternary(condition, a, b)
% Value a when the condition holds and b otherwise
if condition, value = a; else, value = b; end
end

function out = pooled_rule(x, n, s)
% Plain empirical proportion, 0.90 <= p_hat <= 0.99, no interval
s = default_settings(s);
if n < 1, fail('Counts', 'Expected pooled draws.'); end
p = x/n;
out = struct('p_hat', p, 'pass', p >= s.pooled_min && p <= s.pooled_max);
end

function out = pooled_one_sided(x, n, s)
% 95 percent Wilson upper limit of the pooled proportion at least 0.95
s = default_settings(s);
[~, upper] = wilson(x, n);
out = struct('p_hat', x/n, 'wilson_upper', upper, ...
    'pass', upper >= s.wilson_upper_min);
end

function out = characteristics(case_count, p_true, pooled_draws, s)
% Failure of the interval count rule over case_count independent cases of...
%     ...coverage p_true, and of one pooled range rule on pooled_draws
s = default_settings(s);
one = pass_probability(p_true, s);
f = one.failure;
% Failure over case_count cases, independent and as the union bound (-)
out = struct('case_count', case_count, 'coverage', p_true, ...
    'per_case_failure', f, 'independent_failure', ...
    -expm1(case_count*log1p(-f)), 'union_bound', min(1, case_count*f));
% Pooled failure is the mass outside the allowed pooled range
if nargin >= 3 && ~isempty(pooled_draws)
    n = pooled_draws;
    % Largest failing count below the range (lo) and the largest allowed...
        % ...count (hi)
    lo = ceil(s.pooled_min*n)-1;
    hi = floor(s.pooled_max*n);
    pmf = binomial_pmf(n, p_true);
    % Mass of the counts 0 to lo and above hi (-)
    out.pooled_failure = sum(pmf(1:lo+1))+sum(pmf(hi+2:end));
    out.pooled_draws = n;
end
end

function out = row_characteristics(results, p_true, s, manifest)
% Failure probabilities of the coverage rules per product and per row for a...
%     ...correct method of coverage p_true. Only cases scored by the count...
%     ...rule enter, with their actual first-stage draw counts. Rule rows,...
%     ...withheld and incomplete statistics are listed but carry no...
%     ...probability
s = default_settings(s);
if isempty(p_true), p_true = 0.95; end
if nargin < 4, manifest = []; end
decided = evaluate(results, s, manifest);
f = pass_probability(p_true, s).failure;
products = {'tandem', 'standalone'};
out = struct('coverage', p_true, 'per_case_failure', f, 'assumption', ...
    ['Statistics, cases and rows are taken as independent. The count rules ' ...
    'and the pooled rule of a row share the first-stage counts and their ' ...
    'joint probability is computed exactly. Statistics of one realization ' ...
    'are correlated and the selection of reported intervals is not ' ...
    'modelled, so the figures describe the coverage rules alone and not ' ...
    'the rule rows.'], 'products', struct([]));
% One entry per product with its rows
for p = 1:numel(products)
    rows = struct('row', {}, 'kind', {}, 'eligible_cases', {}, ...
        'pooled_draws', {}, 'case_failure', {}, 'pooled_failure', {}, ...
        'row_failure', {}, 'row_failure_bound', {}, 'not_scored', {});
    keep = arrayfun(@(r) applies(r.product, products{p}), decided.rows);
    for r = decided.rows(keep)
        % Statistics of the row scored by the count rule
        members = decided.cases(strcmp({decided.cases.row}, r.row));
        scored = members([members.coverage]);
        k = numel(scored);
        n = sum([scored.n1]);
        % Count rule over k independent cases and the pooled rule alone (-)
        case_failure = -expm1(k*log1p(-f));
        pooled_failure = 0;
        if n > 0, pooled_failure = pooled_mass_failure(n, p_true, r.kind, s); end
        % Joint failure over the shared first-stage counts and the union...
            % ...bound of the two components
        row_failure = 0;
        if k > 0, row_failure = joint_row_failure(k, p_true, r.kind, s); end
        rows(end+1) = struct('row', r.row, 'kind', r.kind, ...
            'eligible_cases', k, 'pooled_draws', n, ...
            'case_failure', case_failure, 'pooled_failure', pooled_failure, ...
            'row_failure', row_failure, 'row_failure_bound', ...
            min(1, case_failure+pooled_failure), ...
            'not_scored', numel(members)-k); %#ok<AGROW>
    end
    % Product failure over its independent rows (-)
    failure = 0;
    if ~isempty(rows), failure = 1-prod(1-[rows.row_failure]); end
    entry = struct('product', products{p}, 'rows', rows, ...
        'coverage_rule_failure', failure, 'rule_rows', ...
        {{decided.rules(arrayfun(@(r) applies(r.product, products{p}), ...
        decided.rules)).row}});
    if p == 1, out.products = entry; else, out.products(p) = entry; end
end
end

function f = joint_row_failure(k, p_true, kind, s)
% Failure of a row of k independent statistics. Each first-stage count x...
%     ...passes its case with probability q(x) (1 at the first-stage pass...
%     ...count, the confirmation probability below it), the pooled rule...
%     ...reads the sum of the k counts. The distribution of the sum over...
%     ...rows whose every case passes is built by convolution
n1 = s.first_stage_draws;
px = binomial_pmf(n1, p_true);
py = binomial_pmf(s.confirmation_draws, p_true);
% Probability that the confirmation stage rescues a first-stage count x
upper_tail = flipud(cumsum(flipud(py)));
q = ones(n1+1, 1);
for x = 0:s.first_stage_pass_count-1
    need = s.combined_pass_count-x;
    if need > s.confirmation_draws
        q(x+1) = 0;
    else
        q(x+1) = upper_tail(max(need, 0)+1);
    end
end
% Mass of every pooled sum with all cases passing (-)
w = px.*q;
mass = 1;
for j = 1:k
    mass = conv(mass, w);
end
% Pooled acceptance of each sum
n = k*n1;
x = (0:n)';
if strcmp(kind, 'bound')
    [~, upper] = wilson(x, n);
    accept = upper >= s.wilson_upper_min;
else
    accept = x/n >= s.pooled_min & x/n <= s.pooled_max;
end
f = max(0, 1-sum(mass(accept)));
end

function f = pooled_mass_failure(n, p_true, kind, s)
% Binomial mass of the pooled counts that fail the pooled rule of a row kind
x = (0:n)';
pmf = binomial_pmf(n, p_true);
% A bound row fails below the Wilson upper limit and the others outside the...
%     ...pooled range
if strcmp(kind, 'bound')
    [~, upper] = wilson(x, n);
    fails = upper < s.wilson_upper_min;
else
    fails = x/n < s.pooled_min | x/n > s.pooled_max;
end
f = sum(pmf(fails));
end

% ---------------------------------------------------------------------- %
function out = evaluate(results, s, manifest)
% Decisions from counts. results.cases holds one entry per statistic...
%     ...of a case, results.rules one entry per rule row, results.pending...
%     ...the rows whose code is not built. The expected withholding, the...
%     ...kind and the product of each statistic and the release draws of...
%     ...each rule row are read from the manifest when it lists them, never...
%     ...from the results
s = default_settings(s);
if nargin < 3, manifest = []; end
% Judging each case from its counts and its withholding reasons
cases = catalog_cases(results.cases, manifest);
merged = struct('row', {}, 'validation', {}, 'pass', {}, ...
    'coverage', {}, 'decision', {});
if isstruct(cases) && ~isempty(cases)
    decisions = repmat(struct('validation', '', 'pass', false, ...
        'coverage', false, 'decision', ''), size(cases));
    for k = 1:numel(cases)
        decisions(k) = judge_case(cases(k), s, declared(manifest, cases(k)));
    end
    % Case entries with their decision fields
    merged = cases;
    for name = {'validation', 'pass', 'coverage', 'decision'}
        [merged.(name{1})] = decisions.(name{1});
    end
end
cases = merged;
% One row decision per row key. Only cases scored by the count rule enter...
%     ...the pooled rule
row_keys = unique({cases.row}, 'stable');
rows = struct('row', {}, 'product', {}, 'kind', {}, 'x', {}, 'n', {}, ...
    'pooled', {}, 'pass', {}, 'case_pass', {}, 'validation', {}, ...
    'evaluated_cases', {});
for k = 1:numel(row_keys)
    members = merged(strcmp({merged.row}, row_keys{k}));
    scored = members([members.coverage]);
    % Successes and draws pooled over the scored cases of the row
    x = sum([scored.x1]);
    n = sum([scored.n1]);
    % A row without scored cases has no pooled proportion
    if n == 0
        pooled = struct('p_hat', NaN, 'pass', false);
    elseif strcmp(members(1).kind, 'bound')
        % A bound row uses the one-sided Wilson rule
        pooled = pooled_one_sided(x, n, s);
    else
        % Other rows use the pooled range
        pooled = pooled_rule(x, n, s);
    end
    % Row validation. An incomplete case makes the row incomplete, a row...
    %     ...whose every case is withheld as expected is withheld, and...
    %     ...otherwise the pooled rule and every case decide
    states = {members.validation};
    if any(strcmp(states, 'incomplete'))
        validation = 'incomplete';
    elseif isempty(scored) && all(strcmp(states, 'withheld'))
        validation = 'withheld';
    elseif pooled.pass && all([members.pass])
        validation = 'passed';
    else
        validation = 'failed';
    end
    rows(end+1) = struct('row', row_keys{k}, ...
        'product', members(1).product, 'kind', members(1).kind, 'x', x, ...
        'n', n, 'pooled', pooled, 'pass', any(strcmp(validation, ...
        {'passed', 'withheld'})), 'case_pass', all([members.pass]), ...
        'validation', validation, 'evaluated_cases', numel(scored)); %#ok<AGROW>
end
% Rules judged from their stored outcome and draws against the release...
%     ...draws of the manifest, pending rows passed on
rules = results.rules;
for k = 1:numel(rules)
    rules(k).validation = judge_rule(rules(k), ...
        rule_minimum(rules(k), manifest));
end
out = struct('cases', merged, 'rows', rows, 'rules', rules, ...
    'pending', results.pending);
end

function d = judge_case(c, s, expected)
% Decision of one statistic. Exactly the rule draws go to the count rule....
%     ...Fewer reported intervals are withheld as expected only after the...
%     ...full draw budget and when every recorded reason is one the catalog...
%     ...expects. A failed first stage without its complete confirmation...
%     ...stage, and every other shortfall, is incomplete
d = struct('validation', 'incomplete', 'pass', false, 'coverage', false, ...
    'decision', '');
observed = text_list(c, 'withheld_reason');
budget = s.withholding_draw_factor*s.first_stage_draws;
used = NaN;
if isfield(c, 'draws_used') && ~isempty(c.draws_used), used = c.draws_used; end
needs = c.n1 == s.first_stage_draws && c.x1 < s.first_stage_pass_count;
% A confirmation stage counts when its draw count is given and finite
confirmed = ~isempty(c.n2) && all(isfinite(c.n2(:)));
if ~whole_count(c.x1) || ~whole_count(c.n1) || c.x1 > c.n1 || ...
        (confirmed && (~whole_count(c.x2) || ~whole_count(c.n2) || ...
        c.x2 > c.n2))
    % Counts that are not whole numbers within their draws
    d.validation = 'failed';
    d.decision = 'counts are not whole numbers within their draws';
elseif c.n1 > s.first_stage_draws
    % More scored draws than the rule allows
    d.validation = 'failed';
    d.decision = 'draw count differs';
elseif needs && (isempty(c.n2) || ~isfinite(c.n2) || ...
        c.n2 < s.confirmation_draws)
    % Confirmation stage missing or with too few reported intervals
    reported = 0;
    if ~isempty(c.n2) && isfinite(c.n2), reported = c.n2; end
    d.decision = sprintf('confirmation stage reported %d of %d draws', ...
        reported, s.confirmation_draws);
elseif needs && c.n2 > s.confirmation_draws
    % More confirmation draws than the rule allows
    d.validation = 'failed';
    d.decision = 'confirmation draw count differs';
elseif c.n1 == s.first_stage_draws
    % Count rule on the stored counts
    r = case_rule(c.x1, c.n1, c.x2, c.n2, s);
    d.validation = char(ternary(r.pass, 'passed', 'failed'));
    d.pass = r.pass;
    d.coverage = true;
    d.decision = r.status;
elseif ~isempty(observed) && all(ismember(observed, expected)) && ...
        used >= budget
    % Withholding assertion, not counted as coverage
    d.validation = 'withheld';
    d.pass = true;
    d.decision = ['withheld: ' strjoin(observed, ', ')];
elseif ~isempty(observed) && all(ismember(observed, expected))
    % Withholding stopped before the draw budget
    d.decision = sprintf('withheld after %g of %d draws', used, budget);
else
    % Too few intervals without an expected reason
    d.decision = sprintf('%d of %d draws reported', c.n1, ...
        s.first_stage_draws);
end
end

function list = declared(manifest, c)
% Expected withholding reasons of one statistic in the manifest, none when...
%     ...the manifest does not list it
list = {};
if ~isstruct(manifest) || ~isfield(manifest, 'cases') || ...
        isempty(manifest.cases) || ...
        ~isfield(manifest.cases, 'expected_withholding')
    return;
end
k = find(strcmp({manifest.cases.row}, c.row) & ...
    strcmp({manifest.cases.case_key}, c.case_key) & ...
    strcmp({manifest.cases.statistic}, c.statistic), 1);
if ~isempty(k), list = text_list(manifest.cases(k), 'expected_withholding'); end
end

function v = judge_rule(r, minimum)
% Validation of a rule row from its stored outcome and draw count against...
%     ...the minimum draws. A count that is not a finite whole number is...
%     ...incomplete
if isfield(r, 'incomplete') && ~isempty(r.incomplete) && r.incomplete
    v = 'incomplete';
elseif ~r.executed || ~r.pass
    v = 'failed';
elseif ~isfield(r, 'draws') || ~whole_count(r.draws) || ...
        ~whole_count(minimum) || minimum < 1 || r.draws < minimum
    v = 'incomplete';
else
    v = 'passed';
end
end

function n = rule_minimum(r, manifest)
% Release draws of a rule row, those the manifest declares for the row and...
%     ...the stored ones only when the manifest declares none
n = declared_draws(manifest, r.row);
if isempty(n)
    n = NaN;
    if isfield(r, 'release_draws'), n = r.release_draws; end
end
end

function n = declared_draws(manifest, row)
% Release draws that the manifest declares for a rule row, empty when it...
%     ...declares none
n = [];
if ~isstruct(manifest) || ~isfield(manifest, 'rules') || ...
        isempty(manifest.rules) || ~isfield(manifest.rules, 'release_draws')
    return;
end
k = find(strcmp({manifest.rules.row}, row), 1);
if ~isempty(k) && whole_count(manifest.rules(k).release_draws) && ...
        manifest.rules(k).release_draws >= 1
    n = manifest.rules(k).release_draws;
end
end

function [rules, reasons] = catalog_rules(rules, manifest, product)
% Rule rows with the product that the manifest lists for them, a reason...
%     ...for every stored product that differs and one for every rule row...
%     ...of the product whose release draws the manifest does not declare
reasons = {};
if ~isstruct(manifest) || ~isfield(manifest, 'rules') || ...
        isempty(manifest.rules)
    return;
end
listed = {manifest.rules.row};
for k = 1:numel(rules)
    j = find(strcmp(listed, rules(k).row), 1);
    if isempty(j), continue; end
    if ~isequal(rules(k).product, manifest.rules(j).product)
        reasons{end+1} = ['rule product differs from the catalog: ' ...
            rules(k).row]; %#ok<AGROW>
    end
    rules(k).product = manifest.rules(j).product;
end
for j = 1:numel(listed)
    if applies(manifest.rules(j).product, product) && ...
            isempty(declared_draws(manifest, listed{j}))
        reasons{end+1} = ['release draws not declared by the catalog: ' ...
            listed{j}]; %#ok<AGROW>
    end
end
end

function [cases, reasons] = catalog_cases(cases, manifest)
% Statistics with the kind and the product that the manifest lists for...
%     ...them, and a reason for every stored kind or product that differs
reasons = {};
if isempty(cases) || ~isstruct(cases) || ~isstruct(manifest) || ...
        ~isfield(manifest, 'cases') || isempty(manifest.cases)
    return;
end
key = @(c) [c.row '/' c.case_key '/' c.statistic];
listed = arrayfun(key, manifest.cases, 'UniformOutput', false);
for k = 1:numel(cases)
    j = find(strcmp(listed, key(cases(k))), 1);
    if isempty(j), continue; end
    for name = {'kind', 'product'}
        if ~isfield(manifest.cases, name{1}), continue; end
        given = manifest.cases(j).(name{1});
        if ~isfield(cases, name{1}) || ~isequal(cases(k).(name{1}), given)
            reasons{end+1} = ['case ' name{1} ' differs from the catalog: ' ...
                key(cases(k))]; %#ok<AGROW>
        end
        cases(k).(name{1}) = given;
    end
end
end

function tf = whole_count(x)
% True for a finite nonnegative whole number
tf = isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x) && ...
    x >= 0 && x == fix(x);
end

function list = text_list(s, name)
% Field of a structure as a cell row of texts, empty when absent
list = {};
if isfield(s, name) && ~isempty(s.(name)), list = cellstr(s.(name)); end
list = list(:)';
end

% ---------------------------------------------------------------------- %
function out = digests(root, cfg, s)
% Dependency digest over listed files and configuration digest over the...
%     ...listed sections, line endings normalized
if isempty(s), s = struct(); end
% Mandatory file patterns of the dependency digest, relative to the root
patterns = mandatory_files();
% Files listed by the configuration or the settings add to the mandatory...
%     ...patterns and never remove one
if isfield(cfg, 'gate') && isfield(cfg.gate, 'dependency_files') && ...
        ~isempty(cfg.gate.dependency_files)
    patterns = [patterns, reshape(cellstr(cfg.gate.dependency_files), 1, [])];
end
if isfield(s, 'dependency_files') && ~isempty(s.dependency_files)
    patterns = [patterns, reshape(cellstr(s.dependency_files), 1, [])];
end
patterns = unique(patterns, 'stable');
sections = configuration_sections(cfg);
% The classifier-scan settings belong to every full digest, also under a...
%     ...configured list that leaves them out
if ~any(strcmp(sections, 'dma_scan')), sections{end+1} = 'dma_scan'; end
[dependency, files] = files_digest(root, patterns);
% The validation code has its own digest, so that a change of the suite...
%     ...binds the gate record and leaves the numerical checkpoints valid
[validation, validation_files] = files_digest(root, validation_patterns());
out = struct('dependency_digest', dependency, 'files', files, ...
    'configuration_digest', text_hash(canonical(select(cfg, sections))), ...
    'sections', {sections}, 'validation_digest', validation, ...
    'validation_files', validation_files);
end

function [digest, files] = files_digest(root, patterns)
% SHA-256 over one hash line per file of the patterns, relative to the root
files = struct('path', {}, 'sha256', {});
% Listing the files of each pattern
for k = 1:numel(patterns)
    listing = dir(fullfile(root, strrep(patterns{k}, '/', filesep)));
    listing = listing(~[listing.isdir]);
    % Folder part of the pattern, kept in the recorded path
    folder = fileparts(strrep(patterns{k}, '', '/'));
    % Hashing each file under its path relative to the root
    for j = 1:numel(listing)
        full = fullfile(listing(j).folder, listing(j).name);
        rel = [folder '/' listing(j).name];
        files(end+1) = struct('path', rel, 'sha256', file_hash(full)); %#ok<AGROW>
    end
end
% Sorting by path so that the digest does not depend on the listing order,...
%     ...a file that two patterns list counted once
[~, order] = unique({files.path});
files = files(order);
% Text of one path and hash line per file
text = '';
for k = 1:numel(files)
    text = [text sprintf('%s\t%s\n', files(k).path, files(k).sha256)]; %#ok<AGROW>
end
digest = text_hash(text);
end

function patterns = validation_patterns()
% Files of the validation suite whose results a gate record holds, the...
%     ...runner and its catalog, scenarios and rules
patterns = {'+QA/TEST_INV_COVERAGE.m', '+QA/private/cov_*.m'};
end

function patterns = mandatory_files()
% File patterns that every dependency digest hashes. The package itself, the...
%     ...numerical code of other packages that it calls (slip correction and...
%     ...gas properties), the code that resolves its configuration and...
%     ...model profiles, the validation sources, and the dictionaries,...
%     ...example, instrument, profile and calibration-source files that this...
%     ...code reads
patterns = {'+INV/*.m', '+INV/private/*.m', '+INV/@Grid/*.m', ...
    '+INV/@PartialGrid/*.m', '+TRANSP/CUNNINGHAM.m', '+TRANSP/FLPROPS.m', ...
    '+UTILS/LOAD_MAIN_INV_CONFIG.m', '+UTILS/CONFIG_READ.m', ...
    '+UTILS/CONFIG_MERGE.m', '+UTILS/CONFIG_DATA_RULE.m', ...
    '+UTILS/MODEL_PROFILE.m', '+UTILS/MODEL_DEFAULTS.m', ...
    '+UTILS/CALL_DEFAULTS.m', '+UTILS/FILE_SHA256.m', ...
    '+UTILS/LOAD_DATASET_SOURCE.m', '+UTILS/LOAD_VALIDATION_SOURCE.m', ...
    '+UTILS/RUN_MAIN_VALIDATION.m', 'config/main_inv/main_inv.keys.json', ...
    'config/main_inv/main_inv_config.example.json', ...
    'config/instruments/*.json', 'config/profiles/*.json', ...
    'config/sources/*.json'};
end

function sections = configuration_sections(cfg)
% Configuration sections of the configuration digest, the counter,...
%     ...scan-response, classifier-scan and penetration settings included. A list of...
%     ...gate.configuration_sections replaces the default sections. The...
%     ...full digest adds dma_scan to a list without it
sections = {'grid', 'inversion', 'variance', 'observation', 'peak_fit', ...
    'moments', 'averaging', 'report', 'uncertainty', 'diagnostics', ...
    'gas', 'geometry', 'op_range', 'transfer', 'charging', 'calibration', ...
    'exclusion', 'nuisance', 'gate', 'checks', 'tandem', 'cpc', ...
    'scan_response', 'dma_scan', 'penetration'};
if isfield(cfg, 'gate') && isfield(cfg.gate, 'configuration_sections') && ...
        ~isempty(cfg.gate.configuration_sections)
    sections = cellstr(cfg.gate.configuration_sections);
end
end

function out = configuration_digest(cfg)
% Configuration digest over the listed sections alone, without the files
sections = configuration_sections(cfg);
out = struct('configuration_digest', ...
    text_hash(canonical(select(cfg, sections))), 'sections', {sections});
end

function sub = select(cfg, sections)
% Configuration sections that exist, as one structure
sub = struct();
for k = 1:numel(sections)
    if isfield(cfg, sections{k}), sub.(sections{k}) = cfg.(sections{k}); end
end
% Sample tubes describe the sampling line of a data set and the charging...
%     ...temperature follows its scan, neither belongs to the procedure
if isfield(sub, 'penetration') && isstruct(sub.penetration) && ...
        isfield(sub.penetration, 'tubes')
    sub.penetration = rmfield(sub.penetration, 'tubes');
end
if isfield(sub, 'charging') && isstruct(sub.charging) && ...
        isfield(sub.charging, 'temperature_deg_c')
    sub.charging = rmfield(sub.charging, 'temperature_deg_c');
end
end

function text = canonical(value)
% Deterministic text of a configuration value, fields sorted
if isstruct(value)
    % Structure arrays list the sorted fields of every element
    names = sort(fieldnames(value));
    parts = cell(1, 0);
    for e = 1:numel(value)
        for k = 1:numel(names)
            parts{end+1} = [names{k} '=' canonical(value(e).(names{k}))]; %#ok<AGROW>
        end
        % Separator between the elements of a structure array
        parts{end+1} = ';'; %#ok<AGROW>
    end
    text = ['{' strjoin(parts, ',') '}'];
elseif iscell(value)
    % Cell arrays list their items in order
    parts = cellfun(@canonical, value(:)', 'UniformOutput', false);
    text = ['[' strjoin(parts, ',') ']'];
elseif ischar(value)
    text = ['"' value '"'];
elseif isstring(value)
    text = ['"' strjoin(cellstr(value(:)'), '","') '"'];
% Numbers at full double precision (17 digits) with the size
elseif islogical(value) || isnumeric(value)
    text = ['(' mat2str(double(value(:)'), 17) ')' mat2str(size(value))];
elseif isa(value, 'function_handle')
    text = ['@' func2str(value)];
% Any other class is listed by its name
else
    text = ['<' class(value) '>'];
end
end

function h = file_hash(file)
% SHA-256 hash of a file with the carriage returns of text files removed
fid = fopen(file, 'r');
if fid < 0, fail('File', ['Cannot read ' file]); end
bytes = fread(fid, Inf, '*uint8');
fclose(fid);
[~, ~, ext] = fileparts(file);
% Normalizing the line endings so that the hash does not depend on the platform
if any(strcmpi(ext, {'.m', '.json', '.md', '.csv', '.txt'}))
    bytes = bytes(bytes ~= 13);
end
h = bytes_hash(bytes);
end

function h = value_hash(value)
% SHA-256 of the typed encoding of a value
chunks = encode(value, {});
h = bytes_hash([chunks{:}]);
end

function chunks = encode(value, chunks)
% Typed encoding. Every item gives its class name and its size, a...
%     ...structure its field names and then each element field by field, a...
%     ...cell its elements in order, a number the bits of its class...
%     ...(typecast), a sparse matrix its row and column indices and values...
%     ...(find). Names carry their length, so item boundaries stay unique
chunks{end+1} = tagged(unicode2native(class(value), 'UTF-8'));
dims = size(value);
chunks{end+1} = typecast(uint64([numel(dims), dims]), 'uint8');
if isstruct(value)
    % Field names, then every element field by field
    names = fieldnames(value);
    chunks{end+1} = typecast(uint64(numel(names)), 'uint8');
    for k = 1:numel(names)
        chunks{end+1} = tagged(unicode2native(names{k}, 'UTF-8')); %#ok<AGROW>
    end
    for e = 1:numel(value)
        for k = 1:numel(names)
            chunks = encode(value(e).(names{k}), chunks);
        end
    end
elseif iscell(value)
    % Elements in linear order
    for e = 1:numel(value)
        chunks = encode(value{e}, chunks);
    end
elseif ischar(value)
    % Character codes as 16-bit units
    chunks{end+1} = typecast(uint16(value(:)'), 'uint8');
elseif isstring(value)
    % Each string as text, a missing string as an empty marker
    for e = 1:numel(value)
        if ismissing(value(e))
            chunks{end+1} = uint8(0); %#ok<AGROW>
        else
            chunks{end+1} = uint8(1); %#ok<AGROW>
            chunks = encode(char(value(e)), chunks);
        end
    end
elseif (isnumeric(value) || islogical(value)) && issparse(value)
    % Sparse matrix as its nonzero count, indices and values
    [i, j, v] = find(value);
    chunks{end+1} = tagged(uint8('sparse'));
    chunks{end+1} = typecast(uint64([numel(i); i(:); j(:)])', 'uint8');
    chunks = number_bits(v, chunks);
elseif isnumeric(value) || islogical(value)
    chunks = number_bits(value, chunks);
else
    % Other classes have no defined encoding. Function handles are among...
    %     ...them, since their text does not carry the captured values
    fail('Hash', ['No encoding for a value of class ' class(value) '.']);
end
end

function chunks = number_bits(value, chunks)
% Bits of every element in its own class, real and imaginary parts apart
value = value(:)';
if islogical(value), value = uint8(value); end
chunks{end+1} = uint8(~isreal(value));
chunks{end+1} = typecast(real(value), 'uint8');
if ~isreal(value), chunks{end+1} = typecast(imag(value), 'uint8'); end
end

function bytes = tagged(bytes)
% Bytes preceded by their count
bytes = [typecast(uint64(numel(bytes)), 'uint8'), reshape(bytes, 1, [])];
end

function h = text_hash(text)
% SHA-256 hash of a text
h = bytes_hash(uint8(char(text)));
end

function h = bytes_hash(bytes)
% SHA-256 hash of bytes as lowercase hexadecimal text
digest = java.security.MessageDigest.getInstance('SHA-256');
if ~isempty(bytes), digest.update(typecast(uint8(bytes(:)), 'int8')); end
raw = typecast(digest.digest(), 'uint8');
% Hexadecimal text of the 32 digest bytes
h = lower(reshape(dec2hex(raw, 2).', 1, []));
end

% ---------------------------------------------------------------------- %
function record = make_record(results, cfg, root, mode)
% Gate record with the results, the decisions and the digests of code and...
%     ...configuration
if nargin < 4, mode = 'full'; end
settings = gate_settings(cfg);
d = digests(root, cfg, []);
% Manifest of the catalog the run used, for the stored decisions only. The...
%     ...release predicate reads the manifest of the installed catalog
manifest = [];
if isfield(results, 'manifest'), manifest = results.manifest; end
decided = evaluate(results, settings, manifest);
% Record fields, with the decisions recomputed from the counts
record = struct('format_version', 1, 'mode', mode, ...
    'created_utc', char(datetime('now', 'TimeZone', 'UTC', ...
    'Format', 'yyyy-MM-dd''T''HH:mm:ss''Z''')), ...
    'dependency_digest', d.dependency_digest, ...
    'configuration_digest', d.configuration_digest, ...
    'validation_digest', d.validation_digest, ...
    'files', d.files, 'settings', settings, 'results', results, ...
    'decisions', decided);
% Failure of the coverage rules per product and row for a correct method of...
%     ...0.95 coverage
record.characteristics = row_characteristics(results, 0.95, settings, ...
    manifest);
% Identifier from the content, without the creation time and the decisions
record.record_id = text_hash(canonical(rmfield(record, ...
    {'created_utc', 'decisions'})));
end

function s = gate_settings(cfg)
% Gate settings of the configuration, with the defaults for missing entries
s = struct();
if isfield(cfg, 'gate')
    % Taking the entries that the configuration gives
    for name = {'first_stage_draws', 'confirmation_draws', ...
            'first_stage_pass_count', 'combined_pass_count', ...
            'pooled_min', 'pooled_max', 'wilson_upper_min', ...
            'one_sided_case_min'}
        if isfield(cfg.gate, name{1}), s.(name{1}) = cfg.gate.(name{1}); end
    end
end
% Missing entries take the defaults
s = default_settings(s);
end

function out = predicate(record, run_record, root, cfg, product, manifest)
% True only when a full gate record exists for the same dependency digest,...
%     ...configuration digest and validation code digest, holds exactly the...
%     ...results the manifest...
%     ...requires and every applicable row passed
if nargin < 5 || isempty(product), product = 'tandem'; end
if nargin < 6, manifest = []; end
% Collecting the reasons that block the release
reasons = {};
pending = {};
releasable = false;
if isempty(record) || ~isstruct(record)
    reasons{end+1} = 'no gate record';
else
    % Only a full run record can release
    if ~isfield(record, 'mode') || ~strcmp(record.mode, 'full')
        reasons{end+1} = 'gate record is not a full run';
    end
    % The digests of the current code and configuration must equal the...
        % ...recorded ones
    d = digests(root, cfg, []);
    if ~strcmp(record.dependency_digest, d.dependency_digest)
        reasons{end+1} = 'dependency digest differs from the code';
    end
    if ~strcmp(record.configuration_digest, d.configuration_digest)
        reasons{end+1} = 'configuration digest differs';
    end
    % The validation code that produced the results must be the current one
    if ~isfield(record, 'validation_digest') || ...
            ~strcmp(record.validation_digest, d.validation_digest)
        reasons{end+1} = 'validation code digest differs';
    end
    % A run record must carry the digests of the gate record
    if ~isempty(run_record)
        % Dependency digest of the run record
        if isfield(run_record, 'dependency_digest') && ...
                ~strcmp(run_record.dependency_digest, record.dependency_digest)
            reasons{end+1} = 'run record carries another dependency digest';
        end
        % Configuration digest of the run record
        if isfield(run_record, 'configuration_digest') && ...
                ~strcmp(run_record.configuration_digest, ...
                record.configuration_digest)
            reasons{end+1} = 'run record carries another configuration digest';
        end
    end
    % Gate settings of the checked configuration, not of the record
    settings = gate_settings(cfg);
    results = record.results;
    cases = list_of(results, 'cases');
    rules = list_of(results, 'rules');
    pending_rows = list_of(results, 'pending');
    % Kind and product of every statistic and rule row come from the...
        % ...manifest, and stored values that differ block the release
    [cases, differ] = catalog_cases(cases, manifest);
    reasons = [reasons, differ];
    [rules, differ] = catalog_rules(rules, manifest, product);
    reasons = [reasons, differ];
    if ~isempty(cases)
        cases = cases(arrayfun(@(c) applies(c.product, product), cases));
    end
    if ~isempty(rules)
        rules = rules(arrayfun(@(r) applies(r.product, product), rules));
    end
    % A run limited to part of the catalog is never released
    if isfield(results, 'partial') && ~isempty(results.partial) && ...
            results.partial
        reasons{end+1} = 'partial run, rows or cases were selected';
    end
    % Completeness against the manifest of required results
    reasons = [reasons, completeness(manifest, product, cases, rules, ...
        pending_rows)];
    % Withholding declarations stored with the results must be those of the...
        % ...manifest
    for k = 1:numel(cases)
        stored = text_list(cases(k), 'expected_withholding');
        if ~isempty(setxor(stored, declared(manifest, cases(k))))
            reasons{end+1} = ['withholding declaration differs from the ' ...
                'catalog: ' cases(k).row '/' cases(k).case_key '/' ...
                cases(k).statistic]; %#ok<AGROW>
        end
    end
    % Decisions recomputed from the counts of the applicable rows, with the...
        % ...expected withholding of the manifest
    trimmed = struct('cases', cases, 'rules', rules, ...
        'pending', pending_rows);
    decided = evaluate(trimmed, settings, manifest);
    % Listing every failed and every incomplete case
    for k = 1:numel(decided.cases)
        c = decided.cases(k);
        if ~c.pass
            reasons{end+1} = ['case ' c.validation ': ' c.row '/' ...
                c.case_key '/' c.statistic ', ' c.decision]; %#ok<AGROW>
        end
    end
    % Listing every failed pooled rule and every row without a decision
    for k = 1:numel(decided.rows)
        row = decided.rows(k);
        if row.evaluated_cases > 0 && ~row.pooled.pass
            reasons{end+1} = ['pooled rule failed: ' row.row]; %#ok<AGROW>
        elseif ~row.pass && row.evaluated_cases == 0
            reasons{end+1} = ['row ' row.validation ': ' row.row]; %#ok<AGROW>
        end
    end
    % Rules not executed, failed, incomplete or run below the release draws
    for k = 1:numel(decided.rules)
        r = decided.rules(k);
        if strcmp(r.validation, 'failed')
            reasons{end+1} = ['rule failed: ' r.row]; %#ok<AGROW>
        elseif strcmp(r.validation, 'incomplete')
            reasons{end+1} = ['rule incomplete at ' num2str(r.draws) ...
                ' draws: ' r.row]; %#ok<AGROW>
        end
    end
    % Pending rows of the product, from the record and from the manifest
    for k = 1:numel(pending_rows)
        if applies(pending_rows(k).product, product)
            pending{end+1} = pending_rows(k).row; %#ok<AGROW>
        end
    end
    if isstruct(manifest) && isfield(manifest, 'pending')
        for k = 1:numel(manifest.pending)
            if applies(manifest.pending(k).product, product)
                pending{end+1} = manifest.pending(k).row; %#ok<AGROW>
            end
        end
    end
    pending = unique(pending, 'stable');
    if ~isempty(pending)
        reasons{end+1} = ['pending: ' strjoin(pending, ', ')];
    end
    % Releasable when no reason was collected
    releasable = isempty(reasons);
end
out = struct('releasable', releasable, 'reasons', {reasons}, ...
    'pending', {pending}, 'product', product);
% The message separates pending rows from failures
if releasable
    out.message = 'releasable';
elseif ~isempty(pending) && all(contains(reasons, 'pending'))
    out.message = 'not releasable, pending';
else
    out.message = 'not releasable';
end
end

function list = list_of(results, name)
% Structure array of a results field, empty when absent or not a structure
list = struct([]);
if isstruct(results) && isfield(results, name) && isstruct(results.(name))
    list = results.(name);
end
end

function reasons = completeness(manifest, product, cases, rules, pending)
% Reasons that block the release because a required result is missing,...
%     ...repeated or not required. The manifest has cases (row, case_key,...
%     ...statistic, product), rules (row, product) and pending (row,...
%     ...product) of the catalog at the full level
reasons = {};
if ~isstruct(manifest) || ~all(isfield(manifest, {'cases', 'rules', 'pending'}))
    reasons{1} = 'no manifest of required results';
    return;
end
% Keys of the required statistics of the product and of the stored ones
need = manifest.cases;
if ~isempty(need)
    need = need(arrayfun(@(c) applies(c.product, product), need));
end
case_key = @(c) [c.row '/' c.case_key '/' c.statistic];
required = arrayfun(case_key, need, 'UniformOutput', false);
stored = arrayfun(case_key, cases, 'UniformOutput', false);
reasons = [reasons, key_reasons(required, stored, 'result')];
% Rule rows of the product, each exactly once
need = manifest.rules;
if ~isempty(need)
    need = need(arrayfun(@(r) applies(r.product, product), need));
end
stored = {};
if ~isempty(rules), stored = {rules.row}; end
reasons = [reasons, key_reasons({need.row}, stored, 'rule row')];
% Pending rows of the product must be listed in the record
need = manifest.pending;
if ~isempty(need)
    need = need(arrayfun(@(p) applies(p.product, product), need));
end
stored = {};
if ~isempty(pending), stored = {pending.row}; end
missing = setdiff({need.row}, stored, 'stable');
for k = 1:numel(missing)
    reasons{end+1} = ['missing pending row: ' missing{k}]; %#ok<AGROW>
end
end

function reasons = key_reasons(required, stored, label)
% Missing, repeated and unexpected keys of one kind of result
reasons = {};
required = cellstr(required);
stored = cellstr(stored);
% Required keys that are absent from the stored results
missing = setdiff(required, stored, 'stable');
for k = 1:numel(missing)
    reasons{end+1} = ['missing ' label ': ' missing{k}]; %#ok<AGROW>
end
% Keys stored more than once
[unique_keys, ~, index] = unique(stored);
counts = accumarray(index(:), 1, [numel(unique_keys), 1]);
repeated = unique_keys(counts > 1);
for k = 1:numel(repeated)
    reasons{end+1} = ['duplicate ' label ': ' repeated{k}]; %#ok<AGROW>
end
% Stored keys that the manifest does not require
extra = setdiff(stored, required, 'stable');
for k = 1:numel(extra)
    reasons{end+1} = [label ' outside the manifest: ' extra{k}]; %#ok<AGROW>
end
end

function tf = applies(row_product, product)
% A row applies to the product when it is for both or for that product
tf = strcmp(row_product, 'both') || strcmp(row_product, product);
end

function fail(id, message)
% Raises a package error with the gate identifier
error(['sootMosaic:RELEASE_GATE:' id], '%s', message);
end
