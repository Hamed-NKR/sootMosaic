function report = TEST_INV_COVERAGE(level, varargin)
% "TEST_INV_COVERAGE" runs the synthetic validation suite of the +INV package.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     level: Optional text. 'list' returns the catalog and 'manifest' the...
%         ...required rows, cases and statistics of the full level, both...
%         ...without running anything. 'smoke' (default) runs the first...
%         ...case of a fixed subset of rows with 3 draws, one row or more...
%         ...from every catalog group and every pending row. 'short' runs...
%         ...every case with 10 draws and a confirmation stage of 20 draws...
%         ...in about 20 minutes. It scans at most 48 channels per decade...
%         ...on 0.75 of the inversion cells, uses 4 kernels for the kernel...
%         ...Monte Carlo, screens for latent populations once per case on...
%         ...the expected counts with 2 bootstrap replicates (an execution...
%         ...check of the screen, not the production screen), limits costly...
%         ...cases to 4 draws, the rule rows to 2 and their predictive...
%         ...replicates to 20. 'standard' runs 30 draws with the configured...
%         ...screen on every draw. 'full' applies the release counts, 200...
%         ...first-stage draws and a confirmation stage of 400 fresh draws,...
%         ...the pooled rules and the exact pass probability of...
%         ...config/main_inv/DEFAULTS.md, section 17. A logical true selects...
%         ...'full'
%     Name-value options: Rows, cell vector of row keys to run, or 'all'...
%         ...for every row at the smoke level, Cases, text a case key must...
%         ...contain, Output, MAT file receiving the results and the gate...
%         ...record, Config, JSON file of the procedure configuration that...
%         ...every case and rule row uses, Quiet, true to suppress progress...
%         ...lines, Catalog, handle that returns the rows to run in place of...
%         ...the built-in catalog. A selection of rows or cases marks the...
%         ...results as partial, and a partial record never releases
% Outputs:
%     report: Struct array with name, pass, status and detail, one entry...
%         ...per row. status is the validation status of the row, passed,...
%         ...failed, incomplete (too few reported intervals, unresolved...
%         ...tests or fewer draws than the rule), withheld (every case...
%         ...withheld for an expected reason), insufficient evidence (the...
%         ...counts of the level cannot judge a statistical check) or...
%         ...pending. pass is false when a row failed or is incomplete....
%         ...Deterministic checks fail at every level. Detail holds the...
%         ...counts, withholding reasons, times and the rule summaries
% ----------------------------------------------------------------------- %
% Method: Wilson (1927) score interval for coverage counts. Phantoms are...
%     ...generated on a finer grid than the one inverted and carry Poisson...
%     ...counts (Sipkens et al. 2020, part I, p. 8). Each draw has its own...
%     ...seed, so a draw does not depend on the order of the draws and the...
%     ...suite can be split over processes by row.
% Reimplementation from the published methods. Synthetic values only.

% Reading the level and the options
if nargin < 1 || isempty(level), level = 'smoke'; end
if islogical(level), level = char(ternary(level, 'full', 'smoke')); end
options = parse_options(varargin);
lib = cov_lib();
% Silencing the out-of-range charge warning for the run
old_warning = warning('off', 'sootMosaic:CHARGE_FRAC:OutsideRange');
restore_warning = onCleanup(@() warning(old_warning));
% Procedure configuration from the option, the package example by default....
%     ...The gate record certifies it as supplied. The execution...
%     ...configurations of the cases load the same file with a synthetic...
%     ...scan and the listed overrides
config_path = options.Config;
if isempty(config_path), config_path = lib.example_path(); end
source = struct('config_path', config_path);
cfg = lib.procedure(source);
[effective, scan_only] = lib.configuration([], [], source);
% The synthetic scan must leave every certified section unchanged
root = fileparts(fileparts(which('INV.RELEASE_GATE')));
if ~strcmp(INV.RELEASE_GATE('digest', root, cfg).configuration_digest, ...
        INV.RELEASE_GATE('digest', root, scan_only).configuration_digest)
    error('sootMosaic:QA:CoverageConfig', ...
        'The synthetic scan changes a certified procedure setting.');
end
settings = cfg.gate;
% Rows of the built-in catalog or of the option
if isempty(options.Catalog), rows = cov_catalog(); else, rows = options.Catalog(); end
% The list and manifest levels return without running anything
if strcmp(level, 'list')
    report = list_rows(rows, settings);
    return;
end
if strcmp(level, 'manifest')
    report = manifest_of(rows, false);
    return;
end
% Level settings with the procedure file that every case and rule reads
lv = levels(level, settings);
lv.config_path = config_path;
lv.procedure_cfg = cfg;
% Rows to run. A selection, the smoke subset and a case filter are partial
selected = rows;
partial = ~isempty(options.Cases);
if ~isempty(options.Rows) && ~isequal(options.Rows, {'all'})
    selected = rows(ismember({rows.key}, options.Rows));
    partial = true;
    if isempty(selected)
        error('sootMosaic:QA:CoverageRow', 'No row matches the selection.');
    end
elseif strcmp(lv.name, 'smoke') && isempty(options.Rows) && ...
        isempty(options.Catalog)
    % The smoke subset keeps every pending row and the listed rows
    keep = ismember({rows.key}, smoke_rows()) | strcmp({rows.kind}, 'pending');
    selected = rows(keep);
    partial = true;
end
% Result containers, the manifest of the level and the settings the...
%     ...synthetic scans replace
results = struct('level', lv.name, 'cases', empty_cases(), ...
    'rules', empty_rules(), 'pending', empty_pending(), ...
    'partial', partial, 'manifest', manifest_of(rows, lv.single), ...
    'synthetic_overrides', [lib.overrides(cfg, effective), ...
    level_overrides(cfg, lv)], 'case_overrides', empty_overrides());
report = repmat(struct('name', '', 'pass', false, 'status', '', ...
    'detail', []), numel(selected), 1);
% Running each row by its kind
for r = 1:numel(selected)
    row = selected(r);
    started = tic;
    switch row.kind
        case {'interval', 'bound'}
            % Interval and bound rows run the draws of each case
            [new_cases, recorded] = run_interval_row(row, lv, lib, options);
            results.cases = [results.cases, new_cases];
            results.case_overrides = [results.case_overrides, recorded];
            [status, ok] = interval_status(new_cases);
            detail = new_cases;
        case 'rule'
            % Rule rows run their own function
            rule = run_rule_row(row, lv);
            results.rules = [results.rules, rule];
            status = rule.validation;
            ok = ~any(strcmp(status, {'failed', 'incomplete'}));
            detail = rule;
        case 'pending'
            % A pending row is recorded and blocks only the full level
            item = struct('row', row.key, 'name', row.name, ...
                'product', row.product, 'needs', row.needs, ...
                'inputs', row.inputs, 'acceptance', row.acceptance);
            results.pending = [results.pending, item];
            status = 'pending';
            ok = ~lv.full;
            detail = item;
        otherwise
            error('sootMosaic:QA:CoverageRow', 'Unknown row kind.');
    end
    % Progress line with the status and the time of the row (s)
    if ~options.Quiet
        fprintf('coverage row %s (%s) %s, %.1f s\n', row.key, row.kind, ...
            status, toc(started));
    end
    report(r) = struct('name', row.name, 'pass', ok, 'status', status, ...
        'detail', detail);
end
% At the full level the decisions come from the counts of the gate
if lv.full
    decided = INV.RELEASE_GATE('evaluate', results, settings, ...
        results.manifest);
    for r = 1:numel(selected)
        [report(r).status, report(r).pass] = row_decision(selected(r), ...
            decided, report(r));
    end
end
% Saving the results and the gate record when an output file is given
results.rows = {selected.key};
if ~isempty(options.Output)
    record = INV.RELEASE_GATE('record', results, cfg, root, lv.name);
    save(options.Output, 'results', 'record', 'report');
end
if nargout == 0, clear report; end
end

% ---------------------------------------------------------------------- %
function keys = smoke_rows()
% Rows of the smoke level, at least one from every catalog group. It leaves...
%     ...out the other rows of each group, among them the bound and rule...
%     ...rows that repeat the population screen
keys = {'in_window_statistics', 'structured_phantoms', ...
    'kernel_monte_carlo', 'global_predictive_false_flag', ...
    'evidence_exact', 'row_grouping', 'shared_calibration_campaign', ...
    'tandem_peak_misspecified', 'recorded_scan_clock', ...
    'recorded_scan_clock_laminar'};
end

function report = list_rows(rows, settings)
% Catalog summary without running anything
report = repmat(struct('name', '', 'pass', true, 'status', 'listed', ...
    'detail', []), numel(rows), 1);
% One report entry per row with its sizes and release draws
for r = 1:numel(rows)
    row = rows(r);
    detail = struct('key', row.key, 'kind', row.kind, 'product', row.product, ...
        'cases', numel(row.cases), 'statistics', 0, 'release_draws', 0, ...
        'needs', row.needs, 'acceptance', row.acceptance, ...
        'case_keys', {{row.cases.key}});
    % Interval, bound and rule rows carry the release draws of the gate
    if any(strcmp(row.kind, {'interval', 'bound'}))
        % Statistics counted over the cases of the row
        detail.statistics = sum(arrayfun(@(c) numel(c.statistics), row.cases));
        detail.release_draws = settings.first_stage_draws;
    elseif strcmp(row.kind, 'rule')
        detail.release_draws = settings.first_stage_draws;
    end
    % Report entry of the row, nothing was run
    report(r) = struct('name', row.name, 'pass', true, 'status', 'listed', ...
        'detail', detail);
end
end

function m = manifest_of(rows, single)
% Required results of the catalog. Interval and bound rows list every...
%     ...statistic of every case (the first case only when single is true)...
%     ...with the withholding reasons the case expects, rule and pending...
%     ...rows their key
cases = struct('row', {}, 'product', {}, 'kind', {}, 'case_key', {}, ...
    'statistic', {}, 'expected_withholding', {});
rules = struct('row', {}, 'product', {});
pending = struct('row', {}, 'product', {});
for r = 1:numel(rows)
    row = rows(r);
    switch row.kind
        case {'interval', 'bound'}
            % Every statistic of every case of the row
            list = row.cases;
            if single && ~isempty(list), list = list(1); end
            for c = list(:)'
                for s = 1:numel(c.statistics)
                    cases(end+1) = struct('row', row.key, 'product', ...
                        row.product, 'kind', row.kind, 'case_key', c.key, ...
                        'statistic', c.statistics{s}, ...
                        'expected_withholding', ...
                        {expected_reasons(c, c.statistics{s})}); %#ok<AGROW>
                end
            end
        case 'rule'
            rules(end+1) = struct('row', row.key, 'product', row.product); %#ok<AGROW>
        case 'pending'
            pending(end+1) = struct('row', row.key, 'product', row.product); %#ok<AGROW>
    end
end
m = struct('level', char(ternary(single, 'smoke', 'full')), ...
    'cases', cases, 'rules', rules, 'pending', pending);
end

function [status, ok] = row_decision(row, decided, entry)
% Status and pass flag of one row from the evaluated gate. A row without a...
%     ...decision is incomplete
status = 'incomplete';
switch row.kind
    case {'interval', 'bound'}
        % An interval row takes the validation of its pooled row
        k = find(strcmp({decided.rows.row}, row.key));
        if ~isempty(k), status = decided.rows(k).validation; end
    case 'rule'
        % A rule row takes the validation of its stored outcome
        k = find(strcmp({decided.rules.row}, row.key));
        if ~isempty(k), status = decided.rules(k).validation; end
    otherwise
        status = entry.status;
end
ok = any(strcmp(status, {'passed', 'withheld'}));
end

function lv = levels(name, settings)
% Settings of each level. The fields first and confirm are the draws of the...
%     ...first and the confirmation stage and cap is the draw cap as a...
%     ...multiple of the target (-). The other fields reduce the cost of the...
%     ...levels below full. Only smoke and short replace the population...
%     ...screen (screen_once, replicates, screen_replicates), standard and...
%     ...full screen every draw with the configured threshold
table = struct( ...
    'smoke', struct('first', 3, 'confirm', 0, 'fraction', 0.015, ...
        'replicates', 3, 'single', true, 'full', false, 'cap', 1, ...
        'channels', 48, 'cell_scale', 0.75, 'pool', 2, 'screen_once', true, ...
        'fine_pool', true, 'heavy_draws', 2, 'rule_draws', 1, ...
        'rule_replicates', 20, 'screen_replicates', 2, 'peak_replicates', 2), ...
    'short', struct('first', 10, 'confirm', 20, 'fraction', 0.05, ...
        'replicates', 3, 'single', false, 'full', false, 'cap', 1.5, ...
        'channels', 48, 'cell_scale', 0.75, 'pool', 4, 'screen_once', true, ...
        'fine_pool', true, 'heavy_draws', 4, 'rule_draws', 2, ...
        'rule_replicates', 20, 'screen_replicates', 2, 'peak_replicates', 2), ...
    'standard', struct('first', 30, 'confirm', 60, 'fraction', 0.15, ...
        'replicates', [], 'single', false, 'full', false, 'cap', 2, ...
        'channels', [], 'cell_scale', 1, 'pool', 20, 'screen_once', false, ...
        'fine_pool', false, 'heavy_draws', Inf, 'rule_draws', Inf, ...
        'rule_replicates', Inf, 'screen_replicates', [], 'peak_replicates', []), ...
    'full', struct('first', settings.first_stage_draws, ...
        'confirm', settings.confirmation_draws, 'fraction', 1, ...
        'replicates', [], 'single', false, 'full', true, 'cap', 4, ...
        'channels', [], 'cell_scale', 1, 'pool', 20, 'screen_once', false, ...
        'fine_pool', false, 'heavy_draws', Inf, 'rule_draws', Inf, ...
        'rule_replicates', Inf, 'screen_replicates', [], 'peak_replicates', []));
% Rejecting an unknown level name
if ~isfield(table, name)
    error('sootMosaic:QA:CoverageLevel', 'Unknown level %s.', name);
end
% Selected level with its name, the draw cap factor and the gate settings
lv = table.(name);
lv.name = name;
lv.cap_factor = lv.cap;
lv.settings = settings;
end

function options = parse_options(list)
% Name-value options with their defaults
options = struct('Rows', [], 'Cases', '', 'Output', '', 'Config', '', ...
    'Quiet', false, 'Catalog', []);
% Options come in pairs
if mod(numel(list), 2) ~= 0
    error('sootMosaic:QA:CoverageOption', 'Options come in name-value pairs.');
end
% Checking each name and storing its value
for k = 1:2:numel(list)
    if ~isfield(options, list{k})
        error('sootMosaic:QA:CoverageOption', 'Unknown option %s.', list{k});
    end
    options.(list{k}) = list{k+1};
end
% A single row key is wrapped into a cell
if ischar(options.Rows), options.Rows = {options.Rows}; end
end

function c = empty_cases()
% Empty structure array of case results
c = struct('row', {}, 'case_key', {}, 'name', {}, 'statistic', {}, ...
    'product', {}, 'kind', {}, 'x1', {}, 'n1', {}, 'x2', {}, 'n2', {}, ...
    'withheld_share', {}, 'draws_used', {}, 'status', {}, ...
    'validation', {}, 'withheld_reason', {}, 'expected_withholding', {}, ...
    'seconds', {}, 'prepare_seconds', {}, 'confirm_draws_used', {}, ...
    'seconds_per_draw', {}, 'info', {});
end

function r = empty_rules()
% Empty structure array of rule results
r = struct('row', {}, 'name', {}, 'product', {}, 'evidence', {}, ...
    'executed', {}, 'pass', {}, 'incomplete', {}, 'incomplete_reason', {}, ...
    'validation', {}, 'draws', {}, 'release_draws', {}, 'summary', {}, ...
    'seconds', {});
end

function o = empty_overrides()
% Empty structure array of the settings replaced by a case
o = struct('row', {}, 'case_key', {}, 'path', {}, 'supplied', {}, ...
    'effective', {}, 'scope', {});
end

function list = level_overrides(cfg, lv)
% Population-test settings that the level replaces, with the supplied...
%     ...values of the procedure
test = cfg.peak_fit.population_test;
list = struct('path', {}, 'supplied', {}, 'effective', {}, 'scope', {});
% Replicates of every prepared scenario, rule rows included
if ~isempty(lv.replicates)
    list(end+1) = struct('path', 'peak_fit.population_test.replicates', ...
        'supplied', test.replicates, 'effective', lv.replicates, 'scope', ...
        ['every scenario prepared at the ' lv.name ' level']);
    list(end+1) = struct('path', 'peak_fit.population_test.alpha', ...
        'supplied', test.alpha, 'effective', max(0.01, 2/(lv.replicates+1)), ...
        'scope', ['every scenario prepared at the ' lv.name ' level']);
end
% Replicates of the shared screen and of the tandem peak fits
if ~isempty(lv.screen_replicates)
    list(end+1) = struct('path', 'peak_fit.population_test.replicates', ...
        'supplied', test.replicates, 'effective', lv.screen_replicates, ...
        'scope', 'shared screen of a case');
end
if ~isempty(lv.peak_replicates)
    list(end+1) = struct('path', 'peak_fit.population_test.replicates', ...
        'supplied', test.replicates, 'effective', lv.peak_replicates, ...
        'scope', 'tandem peak fits');
end
end

function p = empty_pending()
% Empty structure array of pending rows
p = struct('row', {}, 'name', {}, 'product', {}, 'needs', {}, ...
    'inputs', {}, 'acceptance', {});
end

% ---------------------------------------------------------------------- %
function [out, recorded] = run_interval_row(row, lv, lib, options)
% Runs the draws of every case of an interval or bound row and records the...
%     ...counts, the withholding reasons and the validation of each...
%     ...statistic. recorded lists the settings each case replaced
out = empty_cases();
recorded = empty_overrides();
cases = row.cases;
% Cases limited to those whose key contains the option text
if ~isempty(options.Cases)
    cases = cases(contains({cases.key}, options.Cases));
end
% The single draw level runs the first case only
if lv.single && ~isempty(cases), cases = cases(1); end
for k = 1:numel(cases)
    c = cases(k);
    started = tic;
    % Preparing the case and timing the preparation (s)
    state = c.prepare(lv);
    prepare_s = toc(started);
    % Settings the case replaced, with its row and case key
    if isstruct(state) && isfield(state, 'overrides')
        for e = state.overrides(:)'
            recorded(end+1) = struct('row', row.key, 'case_key', c.key, ...
                'path', e.path, 'supplied', {e.supplied}, ...
                'effective', {e.effective}, 'scope', e.scope); %#ok<AGROW>
        end
    end
    n_stat = numel(c.statistics);
    % A state may limit the draws of an expensive case at reduced levels
    n_first = lv.first;
    if isstruct(state) && isfield(state, 'draw_limit')
        n_first = min(n_first, state.draw_limit);
    end
    % Confirmation draws, at most twice the first-stage draws
    n_confirm = min(lv.confirm, 2*n_first);
    % First-stage draws with the number of reported intervals and of hits...
        % ...per statistic, and the reasons of the draws not reported
    [h1, info1, used1, raw1, reasons] = collect(c, state, lib, lv, n_first, 1);
    reported1 = sum(~isnan(h1), 1);
    x1 = sum(h1 == 1, 1);
    need = zeros(1, n_stat);
    % A statistic is withheld when fewer than n_first intervals were reported
    withheld = reported1 < n_first;
    if lv.confirm > 0
        % Pass count scaled to the draws used, rounded up with a rounding...
            % ...tolerance (-)
        need = ~withheld & x1 < ceil(lv.settings.first_stage_pass_count/ ...
            lv.settings.first_stage_draws*n_first-1e-9);
    end
    % Confirmation draws for the statistics that need them, with their own...
        % ...seeds
    x2 = nan(1, n_stat);
    n2 = nan(1, n_stat);
    used2 = 0;
    if any(need)
        [h2, ~, used2] = collect(c, state, lib, lv, n_confirm, 2);
        % Hits and reported intervals of the confirmation draws per statistic
        for s = find(need)
            n2(s) = nnz(~isnan(h2(:, s)));
            x2(s) = nnz(h2(:, s) == 1);
        end
    end
    % Total time of the case (s)
    elapsed = toc(started);
    % One record per statistic, with the time shared over the statistics (s)
    for s = 1:n_stat
        expected = expected_reasons(c, c.statistics{s});
        % Counts, withholding and the timing of the statistic
        entry = struct('row', row.key, 'case_key', c.key, 'name', c.name, ...
            'statistic', c.statistics{s}, 'product', row.product, ...
            'kind', row.kind, 'x1', x1(s), 'n1', reported1(s), ...
            'x2', [], 'n2', [], 'withheld_share', ...
            1-raw1(s)/used1, 'draws_used', used1, ...
            'status', 'executed', 'validation', '', ...
            'withheld_reason', reasons(s), ...
            'expected_withholding', {expected}, 'seconds', elapsed/n_stat, ...
            'prepare_seconds', prepare_s, 'confirm_draws_used', used2, ...
            'seconds_per_draw', (elapsed-prepare_s)/(used1+used2), ...
            'info', info1);
        % A withheld statistic has no confirmation and the others store...
            % ...theirs when needed
        if withheld(s)
            entry.status = 'withheld';
        elseif need(s)
            entry.x2 = x2(s);
            entry.n2 = n2(s);
        end
        % A count that is not finite is an execution failure
        if ~isfinite(entry.x1) || ~isfinite(entry.n1)
            error('sootMosaic:QA:CoverageCount', ...
                'Case %s/%s gave counts that are not finite.', row.key, c.key);
        end
        entry.validation = reduced_validation(entry, lv);
        out(end+1) = entry; %#ok<AGROW>
    end
end
end

function list = expected_reasons(c, statistic)
% Reasons for which the case expects the statistic to be withheld
list = {};
if isfield(c, 'withholding') && ~isempty(c.withholding) && ...
        any(strcmp(c.withholding.statistics, statistic))
    list = cellstr(c.withholding.reasons);
end
end

function v = reduced_validation(entry, lv)
% Validation of one statistic below the full level. Coverage counts are too...
%     ...few to judge. Withholding is judged by its reason only where the...
%     ...level screens every draw with the configured threshold
if lv.full
    v = '';
elseif strcmp(entry.status, 'executed') || lv.screen_once
    v = 'insufficient evidence';
elseif ~isempty(entry.withheld_reason) && ...
        all(ismember(entry.withheld_reason, entry.expected_withholding)) && ...
        entry.draws_used >= lv.cap_factor*lv.first
    % Expected reasons after the full draw budget of the level
    v = 'withheld';
else
    v = 'incomplete';
end
end

function [status, ok] = interval_status(entries)
% Status of an interval row below the full level from its statistics. The...
%     ...full level replaces it by the gate decision
states = {entries.validation};
if isempty(states)
    status = 'incomplete';
elseif any(strcmp(states, 'incomplete'))
    status = 'incomplete';
elseif all(strcmp(states, 'withheld'))
    status = 'withheld';
elseif all(strcmp(states, ''))
    status = 'executed';
else
    status = 'insufficient evidence';
end
ok = ~strcmp(status, 'incomplete');
end

function [h, info, used, raw, reasons] = collect(c, state, lib, lv, target, stage)
% Draws until every statistic has target reported intervals or the cap...
%     ...of cap_factor times the target is reached. reasons lists per...
%     ...statistic the distinct reasons of the draws that did not report it
n_stat = numel(c.statistics);
% Draw cap of cap_factor times the target (draws)
cap = lv.cap_factor*target;
h = nan(0, n_stat);
info = [];
reasons = repmat({{}}, 1, n_stat);
k = 0;
% Drawing with a seed from the case, the draw number and the stage
while k < cap
    k = k+1;
    seed = lib.seed(c.key, k, stage);
    [hits, one] = c.run(state, seed, lv);
    h(end+1, :) = hits(:)'; %#ok<AGROW>
    % Keeping the information of the first draw
    if k == 1, info = one; end
    % Reason of the draw for the statistics it did not report
    why = 'not reported';
    if isstruct(one) && isfield(one, 'withheld_reason') && ...
            ~isempty(one.withheld_reason)
        why = one.withheld_reason;
    end
    for s = find(isnan(hits(:)'))
        reasons{s} = unique([reasons{s}, {why}]);
    end
    % Stopping when every statistic has the target number of reported intervals
    if all(sum(~isnan(h), 1) >= target), break; end
end
used = k;
raw = sum(~isnan(h), 1);
if size(h, 1) > 0
    % Stop counting at the target so every statistic uses exactly target
    for s = 1:n_stat
        idx = find(~isnan(h(:, s)));
        if numel(idx) > target, h(idx(target+1:end), s) = NaN; end
    end
end
end

function rule = run_rule_row(row, lv)
% Runs one rule row. A deterministic rule fails at every level, a...
%     ...statistical rule is judged at the full level only
started = tic;
r = row.run(lv);
evidence = 'statistical';
if isfield(row, 'evidence') && ~isempty(row.evidence), evidence = row.evidence; end
% Incomplete outcome of the rule, when it reports one
incomplete = isfield(r, 'incomplete') && r.incomplete;
reason = '';
if isfield(r, 'incomplete_reason'), reason = r.incomplete_reason; end
rule = struct('row', row.key, 'name', row.name, 'product', row.product, ...
    'evidence', evidence, 'executed', true, 'pass', logical(r.pass), ...
    'incomplete', incomplete, 'incomplete_reason', reason, ...
    'validation', '', 'draws', r.draws, 'release_draws', r.release_draws, ...
    'summary', r.summary, 'seconds', toc(started));
% Validation of the rule at this level
if strcmp(evidence, 'deterministic') || lv.full
    if incomplete
        rule.validation = 'incomplete';
    elseif rule.pass
        rule.validation = 'passed';
    else
        rule.validation = 'failed';
    end
elseif incomplete && ~lv.screen_once
    % Unresolved tests count where the level screens with the configured...
        % ...threshold
    rule.validation = 'incomplete';
else
    rule.validation = 'insufficient evidence';
end
end

function value = ternary(condition, a, b)
% Value a when the condition holds and b otherwise
if condition, value = a; else, value = b; end
end
