function [sweeps, info, details] = campaign_steps(config_path, cfg, model, options)
% "campaign_steps" reads a campaign table into resolved tandem sweeps.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     config_path: Procedure configuration file, resolved once more for...
%         ...every scan with the values of its record and its table row
%     cfg: Procedure configuration with campaigns.table, the manifest,...
%         ...ledger and schema of inputs.campaign_manifest,...
%         ...inputs.campaign_ledger and inputs.campaign_schema,...
%         ...inputs.databases and inputs.exports_dir
%     model: Variance model with gamma2_cm6_inv (cm^-6), tau_within2_ratio2...
%         ...and tau_between2_ratio2 (-), which enter the SD of the sweep trend,...
%         ...or empty when options.trend is false
%     options: Optional structure, absent or empty for the full reading....
%         ...With trend false the bracket records and the sweep trend are...
%         ...skipped and the trend stays NaN (default true). With excluded...
%         ...set to keep a scan excluded in the campaign table takes its route...
%         ...and keeps that reason, and with exclude such a scan leaves the...
%         ...analysis set (default). With fallback false a scan without a...
%         ...complete record is listed with its reason and no export is read...
%         ...(default true). With failed set to keep a scan whose row or...
%         ...record cannot be read into an observation stays in its sweep on...
%         ...route A with readable counts and no configuration, with a fixed...
%         ...reason as its flag, and with stop such an error ends the reading...
%         ...(default). With keep, a record the table calls incomplete keeps...
%         ...its readable counts the same way with record_incomplete as its...
%         ...flag and is not counted as a failed scan. With stop, such a...
%         ...record without an export keeps its readable counts and the flag...
%         ...record_incomplete beside the route and reason of its row, and...
%         ...its time stays out of the sweep. With keep, bracket...
%         ...failures retain the observations...
%         ...with bracket_failed and the reason. Successful record reads...
%         ...remain available after a failed batch. Differing bracket lists...
%         ...retain observations with bracket_failed under either policy....
%         ...With masses true the export of a fallback scan is read for...
%         ...its masses alone. Under soot_fit without the software...
%         ...efficiency array its channels then stay as exported with the...
%         ...flag efficiency_as_exported, since only the efficiency...
%         ...replacement needs that array (default false)
% Outputs:
%     sweeps: Structure array in the sweep contract of main_inv_tandem,...
%         ...with key, condition_id, campaign_id, day, use, trend_per_s,...
%         ...trend_sd_per_s (1/s, NaN without a bracket on both sides),...
%         ...trend_brackets and scans. trend_brackets holds keys, the scan...
%         ...keys of the bracket scans of the trend, loading, the derivative...
%         ...of the trend on the log total of each (1/s), and variance, the...
%         ...variance of each log total as the fit weights it, all 1-by-k and...
%         ...empty without a trend. A scan also carries exclusion, the reason...
%         ...it left the...
%         ...analysis set, flags, the stand-ins and sources of its state,...
%         ...and dilution, the table ratio, the software dilution and their...
%         ...product, the total dilution passed to its observation
%     info: File names and SHA-256 digests of the table, manifest, ledger,...
%         ...schema, databases and exports, the row count, one entry per...
%         ...sweep and one entry per table row, bracket rows included, with...
%         ...its disposition, route, reason, selected state, flags and the...
%         ...reasons of its campaign values, without any path, and...
%         ...tube_records, one entry per campaign with a scan of configured...
%         ...split geometry, in order of first appearance, with campaign_id,...
%         ...the distinct recorded tube lengths (cm), the distinct values of...
%         ...the recorded delay less the transit of the whole tube at the...
%         ...counter inlet flow, rounded to 0.001 s, each with its scan...
%         ...count, and several_lengths. A scan takes the tubes of...
%         ...penetration.tubes whose scan_kind is absent or equal to its...
%         ...kind, sweep or bracket. With dma_scan.tee_length_cm alone it...
%         ...adds dma_to_tee and tee_to_counter from its recorded tube...
%         ...length and its flows
%     details: Data failure rows with fixed reasons and empty message...
%         ...fields. info.diagnostics omits the message fields
% ----------------------------------------------------------------------- %
% Method: Sweeps are assembled from the recorded identities of the table...
%     ...(sweep key, block, step order, disposition), never from the...
%     ...setpoint sequence. Exposure is the live time of each bin, SMPS...
%     ...3789 counter manual (p. 5-2). The sweep trend is the weighted...
%     ...least-squares slope on time of the log total of the bracketing...
%     ...scans, the bin rates of a scan summed on weights common to the...
%     ...scans of the sweep. The bracket scans must have equal settings and...
%     ...a bounded spread of gas state. Each total carries the bin variance...
%     ...of Sipkens et al. (2023, Eqs. 5 and 6) propagated over its bins plus...
%     ...log(1+t) of the scan multiplier. Rules and stand-ins are described...
%     ...in config/main_inv/DEFAULTS.md, section 18.

if nargin < 4, options = []; end
options = step_options(options);
details = struct('stage', {}, 'scan_key', {}, 'reason', {}, 'message', {});
files = input_files(cfg);
manifest = read_manifest(files);
every = read_table(files.table.path);
if numel(every) ~= manifest.row_count
    fail('Manifest', 'The campaign table and its manifest differ in row count.');
end
bracket = strcmp({every.disposition}, 'bracket');
brackets = every(bracket);
rows = every(~bracket);
if isempty(rows), fail('CampaignTable', 'The campaign table names no sweep scan.'); end
check_identities(rows, every);
% Disposition and route of every row before any record is read
n = numel(rows);
plan = struct('disposition', cell(n, 1), 'route', '', 'reason', '');
broken = cell(n, 1);
declared = cell(n, 1);
keep = strcmp(options.failed, 'keep');
for k = 1:n
    try
        plan(k) = row_plan(rows(k), cfg, options);
    catch err
        if ~keep, rethrow(err); end
        plan(k) = struct('disposition', rows(k).disposition, 'route', 'A', ...
            'reason', 'scan_unreadable');
        details(end+1) = failure_detail(err, 'scan', rows(k).scan_key);
        broken{k} = details(end).reason;
    end
end
keys = unique({rows.tandem_run_key}, 'stable');
named = cell(size(keys));
bracket_flags = cell(size(keys));
for s = 1:numel(keys)
    mine = rows(strcmp({rows.tandem_run_key}, keys{s}));
    if numel(unique({mine.bracketing_scan_keys})) > 1
        named{s} = {};
        bracket_flags{s} = {'bracket_failed bracket_mismatch'};
        err = MException('sootMosaic:campaign_steps:Brackets', ...
            'The rows of the sweep name different bracketing scans.');
        details(end+1) = failure_detail(err, 'bracket', keys{s});
        continue
    end
    try
        named{s} = bracket_keys(rows(find(strcmp({rows.tandem_run_key}, ...
            keys{s}), 1)), brackets);
    catch err
        if ~keep, rethrow(err); end
        named{s} = {};
        details(end+1) = failure_detail(err, 'bracket', keys{s});
        bracket_flags{s} = {['bracket_failed ' details(end).reason]};
    end
end
% Records of every database named by the table
% Bracket records are read only for the sweep trend
if options.trend
    read_brackets = brackets;
else
    read_brackets = brackets([]);
end
if keep
    [records, databases, broken, bracket_broken, caught] = read_kept( ...
        rows, read_brackets, plan, cfg, broken);
    details = [details, caught];
    for k = 1:numel(rows)+numel(read_brackets)
        if k <= numel(rows), row = rows(k);
        else, row = read_brackets(k-numel(rows)); end
        key = record_key(row.db_file_sha256, str2double(row.db_record_id));
        if ~isKey(records, key), continue; end
        record = records(key);
        if ~isfield(record, 'failure_detail'), continue; end
        detail = record.failure_detail;
        % A record the table calls incomplete retains its counts and flag...
            % ...and is no failed read
        if k <= numel(rows) && strcmp(detail.reason, 'record_incomplete') && ...
                ~flag(row.raw_arrays_complete, 'raw_arrays_complete')
            declared{k} = detail.reason;
            continue
        end
        detail.scan_key = row.scan_key;
        detail.message = '';
        details(end+1) = detail;
        if k <= numel(rows), broken{k} = detail.reason;
        else, bracket_broken{k-numel(rows)} = detail.reason; end
    end
else
    [records, databases] = read_databases(rows, read_brackets, plan, cfg);
    bracket_broken = cell(size(read_brackets));
end
good = cellfun(@isempty, broken);
check_chronology(rows(good), plan(good), records);
if options.trend
    [totals, caught] = bracket_totals(brackets, records, config_path, cfg, model, ...
        keep, bracket_broken);
    details = [details, caught];
else
    totals = unread_totals(brackets);
end
exports = struct('name', {}, 'sha256', {});
sweeps = [];
summary = [];
saved = cell(n, 1);
geometry = cell(n, 1);
for s = 1:numel(keys)
    ids = find(strcmp({rows.tandem_run_key}, keys{s}));
    if keep
        % A step order that is no number goes last, in the order of the table
        [~, order] = sort(str2double({rows(ids).step_order}));
    else
        [~, order] = sort(cellfun(@(x) integer(x, 'step_order'), ...
            {rows(ids).step_order}));
    end
    ids = ids(order);
    if options.trend && ~isempty(named{s})
        at = ismember({brackets.scan_key}, named{s});
        bracket_flags{s} = [bracket_flags{s}, totals(at).flags];
        bracket_flags{s} = bracket_flags{s}(startsWith( ...
            bracket_flags{s}, 'bracket_failed '));
        if ~isempty(bracket_flags{s}), named{s} = {}; end
    end
    scans = [];
    stamps = NaT(1, numel(ids), 'TimeZone', 'UTC');
    for j = 1:numel(ids)
        text = broken{ids(j)};
        if isempty(text) && isempty(declared{ids(j)})
            try
                [one, stamps(j), used, geometry{ids(j)}] = resolve_scan( ...
                    rows(ids(j)), plan(ids(j)), records, config_path, cfg, ...
                    options.masses);
            catch err
                if ~keep, rethrow(err); end
                detail = failure_detail(err, 'scan', rows(ids(j)).scan_key, true);
                detail.message = '';
                details(end+1) = detail;
                text = details(end).reason;
            end
        end
        broken{ids(j)} = text;
        if isempty(text), text = declared{ids(j)}; end
        if ~isempty(text)
            % Retain readable counts without assigning a reduction...
                % ...configuration
            bare = plan(ids(j));
            bare.route = '';
            row = rows(ids(j));
            row.step_order = '0';
            [one, stamps(j), used] = resolve_scan(row, bare, records, config_path, cfg);
            one.step_order = str2double(rows(ids(j)).step_order);
            one.route = 'A';
            one.flags = {text};
            [one, stamp] = retained_counts(one, row, records, cfg, text);
            if ~isnat(stamp), stamps(j) = stamp; end
            plan(ids(j)).route = one.route;
            plan(ids(j)).reason = text;
        elseif ~keep && isempty(one.observation) && ...
                incomplete_record(rows(ids(j)), records)
            % Under the stop policy a record the table calls incomplete...
                % ...keeps its readable counts and flag beside the route and...
                % ...reason of its row, and its time stays out of the sweep
            one.flags{end+1} = 'record_incomplete';
            one = retained_counts(one, rows(ids(j)), records, cfg, ...
                'record_incomplete');
        end
        one.flags = [one.flags, bracket_flags{s}];
        exports = [exports, used]; %#ok<AGROW>
        scans = [scans, one]; %#ok<AGROW>
        [state, reasons] = saved_state(one.config, one.dilution);
        saved{ids(j)} = row_entry(rows(ids(j)), plan(ids(j)), state, ...
            one.flags, reasons);
    end
    % Scan times from the first analysis scan of the sweep (s)
    timed = ~isnat(stamps);
    trend = NaN;
    trend_sd = NaN;
    sides = [0, 0];
    loads = struct('keys', {{}}, 'loading', [], 'variance', []);
    if any(timed)
        first = min(stamps(timed));
        scans = scan_times(scans, stamps, first);
        if options.trend
            try
                [trend, trend_sd, sides, loads] = sweep_trend(keys{s}, named{s}, ...
                    totals, first, max(stamps(timed)), model);
            catch err
                if ~keep, rethrow(err); end
                details(end+1) = failure_detail(err, 'bracket', keys{s});
                reason = ['bracket_failed ' details(end).reason];
                for j = 1:numel(ids)
                    scans(j).flags{end+1} = reason;
                    saved{ids(j)}.flags{end+1} = reason;
                end
            end
        end
    end
    head = rows(ids(1));
    sweep = struct('key', keys{s}, 'condition_id', head.condition_id, ...
        'campaign_id', head.campaign_id, 'day', head.day, 'use', head.run_use, ...
        'trend_per_s', trend, 'trend_sd_per_s', trend_sd, ...
        'trend_brackets', loads, 'scans', scans);
    sweeps = [sweeps, sweep]; %#ok<AGROW>
    routes = {plan(ids).route};
    one = struct('key', keys{s}, 'condition_id', head.condition_id, ...
        'campaign_id', head.campaign_id, 'day', head.day, 'use', head.run_use, ...
        'steps', numel(unique({rows(ids).block_key})), ...
        'route_a_scans', nnz(strcmp(routes, 'A')), ...
        'fallback_scans', nnz(strcmp(routes, 'B')), ...
        'excluded_scans', nnz(strcmp({plan(ids).disposition}, 'excluded')), ...
        'failed_scans', nnz(~cellfun(@isempty, broken(ids))), ...
        'bracket_failed_scans', nnz(arrayfun(@(v) any(startsWith( ...
        v.flags, 'bracket_failed ')), scans)), ...
        'brackets_before', sides(1), 'brackets_after', sides(2), ...
        'trend_per_s', trend, 'trend_sd_per_s', trend_sd);
    summary = [summary, one]; %#ok<AGROW>
end
% One saved entry for every row in the order of the table, bracket rows...
    % ...included
entries = cell(numel(every), 1);
entries(~bracket) = saved;
held = cell(numel(every), 1);
held(~bracket) = geometry;
at = find(bracket);
for k = 1:numel(brackets)
    entries{at(k)} = row_entry(brackets(k), struct('disposition', 'bracket', ...
        'route', 'A', 'reason', ''), totals(k).state, totals(k).flags, ...
        totals(k).reasons);
    held{at(k)} = totals(k).geometry;
end
listing = [entries{:}];
info = struct('table', public(files.table), 'manifest', public(files.manifest), ...
    'ledger', public(files.ledger), 'schema', public(files.schema), ...
    'databases', databases, 'exports', exports, 'row_count', manifest.row_count, ...
    'sweeps', summary, 'scans', listing, ...
    'tube_records', tube_records(every, held), ...
    'diagnostics', rmfield(details, 'message'));
end

% ---------------------------------------------------------------------- %
% Files and the manifest

function files = input_files(cfg)
% Table, manifest, ledger and schema of the campaign with their digests
keys = {'table', 'campaigns', 'table'; ...
    'manifest', 'inputs', 'campaign_manifest'; ...
    'ledger', 'inputs', 'campaign_ledger'; ...
    'schema', 'inputs', 'campaign_schema'};
files = struct();
for k = 1:size(keys, 1)
    path = '';
    if isfield(cfg.(keys{k, 2}), keys{k, 3})
        path = char(cfg.(keys{k, 2}).(keys{k, 3}));
    end
    if isempty(path) || ~isfile(path)
        fail('CampaignInput', ['Set ' keys{k, 2} '.' keys{k, 3} ...
            ' to an existing file.']);
    end
    files.(keys{k, 1}) = struct('path', path, 'name', file_name(path), ...
        'sha256', UTILS.FILE_SHA256(path));
end
end

function manifest = read_manifest(files)
% Manifest of the campaign table, checked against the bytes of the table,...
    % ...the ledger and the schema. A changed cell, another table and a...
    % ...ledger or schema changed after the table was built all stop here
try
    manifest = jsondecode(fileread(files.manifest.path));
catch
    fail('Manifest', 'The manifest is not a readable JSON file.');
end
needed = {'table', 'row_count', 'output_sha256', 'ledger_sha256', 'schema_sha256'};
if ~isstruct(manifest) || ~isscalar(manifest) || ...
        any(~isfield(manifest, needed)) || ~isstruct(manifest.output_sha256)
    fail('Manifest', ['The manifest needs table, row_count, output_sha256, ' ...
        'ledger_sha256 and schema_sha256.']);
end
digest = struct2cell(manifest.output_sha256);
if ~strcmp(manifest.table, files.table.name) || numel(digest) ~= 1 || ...
        ~strcmpi(digest{1}, files.table.sha256)
    fail('Manifest', 'The campaign table is not the table of its manifest.');
end
if ~strcmpi(manifest.ledger_sha256, files.ledger.sha256)
    fail('Manifest', 'The ledger differs from the one the table was built from.');
end
if ~strcmpi(manifest.schema_sha256, files.schema.sha256)
    fail('Manifest', 'The schema differs from the one the table was built from.');
end
end

function rows = read_table(file)
% Rows of the campaign table as text fields under the column names
lines = regexp(fileread(file), '\r\n|\n|\r', 'split');
lines = lines(~cellfun(@(x) isempty(strtrim(x)), lines));
if numel(lines) < 2, fail('CampaignTable', 'The campaign table has no row.'); end
names = csv_row(lines{1});
needed = {'tandem_run_key', 'disposition', 'step_order', 'run_use', ...
    'condition_id', 'campaign_id', 'day', 'block_key', 'aac_setpoint_nm', ...
    'aac_sheath_flow_lpm', 'aac_aerosol_flow_lpm', 'scan_key', ...
    'scan_number', 'link_result', 'db_file_sha256', ...
    'db_record_id', 'route_a_eligible', ...
    'export_file', 'export_sha256', 'export_mcc_on', 'counting_flow_lpm', ...
    'dilution_factor_ratio', 'cpc_detector_mode', 'bracketing_scan_keys'};
absent = needed(~ismember(needed, names));
if ~isempty(absent)
    fail('CampaignTable', ['The campaign table lacks the column ' absent{1} '.']);
end
if numel(unique(names)) ~= numel(names) || ...
        any(~cellfun(@isvarname, names))
    fail('CampaignTable', 'Column names must be distinct identifiers.');
end
values = cell(numel(lines)-1, numel(names));
for k = 2:numel(lines)
    row = csv_row(lines{k});
    if numel(row) ~= numel(names)
        fail('CampaignTable', sprintf('Row %d has %d fields, %d expected.', ...
            k-1, numel(row), numel(names)));
    end
    values(k-1, :) = row;
end
rows = cell2struct(values, names, 2)';
% Defaulting the optional completeness claim for linked records
if ~isfield(rows, 'raw_arrays_complete')
    [rows.raw_arrays_complete] = deal('');
end
for k = 1:numel(rows)
    if isempty(strtrim(rows(k).raw_arrays_complete))
        rows(k).raw_arrays_complete = 'false';
        if strcmp(rows(k).link_result, 'linked') && ...
                ~isempty(strtrim(rows(k).db_record_id))
            rows(k).raw_arrays_complete = 'true';
        end
    end
end
end

function row = csv_row(line)
% Fields of one delimited line, quoted fields with doubled quotes inside
row = {};
field = '';
quoted = false;
k = 1;
while k <= numel(line)
    ch = line(k);
    if quoted
        if ch == '"' && k < numel(line) && line(k+1) == '"'
            field(end+1) = '"'; %#ok<AGROW>
            k = k+1;
        elseif ch == '"'
            quoted = false;
        else
            field(end+1) = ch; %#ok<AGROW>
        end
    elseif ch == '"'
        quoted = true;
    elseif ch == ','
        row{end+1} = field; %#ok<AGROW>
        field = '';
    else
        field(end+1) = ch; %#ok<AGROW>
    end
    k = k+1;
end
row{end+1} = field;
end

% ---------------------------------------------------------------------- %
% Identities, dispositions and routes

function check_identities(rows, every)
% Recorded identities of the sweeps. A scan key twice in the table,...
    % ...bracket rows included, a block named by two sweeps and a sweep...
    % ...with two conditions, campaigns, days or uses are conflicts that...
    % ...stop the run
[keys, ~, member] = unique({every.scan_key});
if numel(keys) ~= numel(every)
    twice = keys{find(accumarray(member(:), 1) > 1, 1)};
    fail('Membership', ['The scan ' twice ' is assigned twice.']);
end
blocks = unique({rows.block_key});
for b = 1:numel(blocks)
    mine = rows(strcmp({rows.block_key}, blocks{b}));
    if numel(unique({mine.tandem_run_key})) > 1
        fail('Membership', ['The block ' blocks{b} ' is assigned to two sweeps.']);
    end
    if numel(unique({mine.step_order})) > 1 || ...
            numel(unique({mine.aac_setpoint_nm})) > 1
        fail('Membership', ['The block ' blocks{b} ...
            ' has two step orders or setpoints.']);
    end
end
sweeps = unique({rows.tandem_run_key});
for s = 1:numel(sweeps)
    mine = rows(strcmp({rows.tandem_run_key}, sweeps{s}));
    for name = {'condition_id', 'campaign_id', 'day', 'run_use'}
        if numel(unique({mine.(name{1})})) > 1 || isempty(mine(1).(name{1}))
            fail('Membership', ['The sweep ' sweeps{s} ' needs one ' ...
                name{1} '.']);
        end
    end
    [~, first] = unique({mine.block_key});
    orders = {mine(first).step_order};
    if numel(unique(orders)) ~= numel(orders)
        fail('Membership', ['Two blocks of the sweep ' sweeps{s} ...
            ' share one step order.']);
    end
end
end

function p = row_plan(row, cfg, options)
% Disposition and route of one table row. Route A takes a complete record...
    % ...and route B takes an eligible export. A scan without either keeps...
    % ...route none and its reason. Excluded scans retain their disposition
analysis = {'member', 'member_workbook_only', 'revisit'};
known = ismember(row.disposition, [analysis, {'excluded'}]);
p = struct('disposition', row.disposition, 'route', 'none', 'reason', '');
if ~known || isempty(row.tandem_run_key)
    fail('Disposition', ['The sweep scan ' row.scan_key ...
        ' has no sweep or no known disposition.']);
end
prefix = '';
if strcmp(row.disposition, 'excluded')
    p.reason = 'excluded in the campaign table';
    kept = strcmp(options.excluded, 'keep');
    if ~kept, return; end
    prefix = [p.reason ', '];
end
complete = strcmp(row.link_result, 'linked') && ~isempty(row.db_record_id) && ...
    flag(row.route_a_eligible, 'route_a_eligible') && ...
    flag(row.raw_arrays_complete, 'raw_arrays_complete');
if ~any(strcmp(row.link_result, {'linked', 'no_record'}))
    p.reason = [prefix 'link_unresolved'];
    return
end
if complete
    p.route = 'A';
elseif options.fallback && ~isempty(row.export_file) && ...
        ~flag(row.export_mcc_on, 'export_mcc_on')
    if ~isfield(cfg.inputs, 'exports_dir') || isempty(cfg.inputs.exports_dir)
        fail('CampaignInput', ['Set inputs.exports_dir, the scan ' ...
            row.scan_key ' has no complete record and needs its export.']);
    end
    p.route = 'B';
    p.reason = [prefix 'F3: no complete raw record, MCC-off export as fallback'];
elseif ~options.fallback && ~isempty(row.export_file)
    p.disposition = 'excluded';
    p.reason = [prefix 'no complete raw record, export not read'];
else
    p.disposition = 'excluded';
    p.reason = [prefix 'X6: no complete raw record and no MCC-off export'];
end
end

% ---------------------------------------------------------------------- %
% Database records

function [records, databases] = read_databases(rows, brackets, plan, cfg, keep)
% Complete records of every database the table names, keyed by database...
    % ...digest and record id. Each listed database is matched by its...
    % ...SHA-256 before it is read. A record the table calls complete must...
    % ...be complete in the database, and a record it calls incomplete...
    % ...must not be. Retained failures carry their readable counts
if nargin < 5, keep = false; end
if ~strcmp(cfg.inputs.database_reader, 'sqlite')
    fail('Database', ['A campaign run reads database files, which are ' ...
        'matched by their digest. Set inputs.database_reader to sqlite.']);
end
listed = {};
if isfield(cfg.inputs, 'databases') && ~isempty(cfg.inputs.databases)
    listed = cellstr(cfg.inputs.databases);
end
digests = cell(size(listed));
for k = 1:numel(listed)
    if ~isfile(listed{k})
        fail('DatabaseMissing', ['The database ' file_name(listed{k}) ' does not exist.']);
    end
    digests{k} = UTILS.FILE_SHA256(listed{k});
end
% Wanted records, the route A scans, the bracketing scans and the linked...
    % ...records the table calls incomplete
linked = strcmp({rows.link_result}, 'linked') & ...
    ~cellfun(@isempty, {rows.db_record_id});
claimed = false(size(rows));
for k = find(linked)
    claimed(k) = flag(rows(k).raw_arrays_complete, 'raw_arrays_complete');
end
wanted = [rows(strcmp({plan.route}, 'A')), rows(linked & ~claimed), brackets(:)'];
complete = [true(1, nnz(strcmp({plan.route}, 'A'))), ...
    false(1, nnz(linked & ~claimed)), true(1, numel(brackets))];
% A fallback scan takes its export, so its incomplete record is no failure
exported = [false(1, nnz(strcmp({plan.route}, 'A'))), ...
    strcmp({plan(linked & ~claimed).route}, 'B'), false(1, numel(brackets))];
records = containers.Map('KeyType', 'char', 'ValueType', 'any');
databases = struct('name', {}, 'sha256', {});
names = unique(lower({wanted.db_file_sha256}), 'stable');
for d = 1:numel(names)
    hit = find(strcmpi(digests, names{d}), 1);
    if isempty(hit)
        fail('DatabaseMissing', ['No database of inputs.databases has the digest ' ...
            'the campaign table names.']);
    end
    mine = strcmpi({wanted.db_file_sha256}, names{d});
    ids = cellfun(@(x) integer(x, 'db_record_id'), {wanted(mine).db_record_id});
    reader = cfg;
    reader.inputs.record_ids = unique(ids);
    result = INV.READ_SMPS_DB(listed{hit}, reader, keep);
    found = cellfun(@(x) x.record_id, result.scans);
    state = complete(mine);
    fallback = exported(mine);
    scans = wanted(mine);
    for k = 1:numel(ids)
        at = find(found == ids(k), 1);
        excluded = find([result.excluded.record_id] == ids(k), 1);
        % A failed record is kept with its counts where the reading keeps...
            % ...failures, and otherwise where the table calls it incomplete
        if (keep || ~state(k)) && ~fallback(k) && isempty(at) && ...
                ~isempty(excluded) && ~isempty(result.excluded(excluded).scan)
            record = result.excluded(excluded).scan;
            if ~isfield(record, 'failure_detail')
                reason = 'record_incomplete';
                if any(strcmp(record.flags, 'record_invalid'))
                    reason = 'record_invalid';
                end
                record.failure_detail = struct('stage', 'database_scan', ...
                    'scan_key', scans(k).scan_key, 'reason', reason);
            end
            records(record_key(names{d}, ids(k))) = record;
            continue
        end
        if state(k) && isempty(at)
            fail('Record', sprintf(['The record %d of the scan %s is not a ' ...
                'complete valid record in its database.'], ids(k), ...
                scans(k).scan_key));
        elseif ~state(k) && ~isempty(at)
            fail('Record', sprintf(['The record %d of the scan %s is ' ...
                'complete in its database, the table calls it incomplete.'], ...
                ids(k), scans(k).scan_key));
        elseif state(k)
            records(record_key(names{d}, ids(k))) = result.scans{at};
        end
    end
    databases(end+1) = struct('name', file_name(listed{hit}), ...
        'sha256', digests{hit}); %#ok<AGROW>
end
end

function [records, databases, broken, bracket_broken, details] = read_kept( ...
        rows, brackets, plan, cfg, broken)
% Records of the rows that can be read. A failed batch is read one row at a...
    % ...time, with each result retained and each failure named
good = cellfun(@isempty, broken);
bracket_broken = cell(size(brackets));
details = struct('stage', {}, 'scan_key', {}, 'reason', {}, 'message', {});
try
    [records, databases] = read_databases(rows(good), brackets, plan(good), cfg, true);
    return
catch err
    details(end+1) = failure_detail(err, 'database_batch', '');
end
% Index readable files once and pass only the matching file to each retry
listed = {};
if isfield(cfg.inputs, 'databases'), listed = cellstr(cfg.inputs.databases); end
digests = cell(size(listed));
for j = 1:numel(listed)
    try
        digests{j} = UTILS.FILE_SHA256(listed{j});
    catch err
        details(end+1) = failure_detail(err, 'database_index', '');
        digests{j} = '';
    end
end
records = containers.Map('KeyType', 'char', 'ValueType', 'any');
databases = struct('name', {}, 'sha256', {});
ids = find(good)';
for j = 1:numel(ids)+numel(brackets)
    try
        if j <= numel(ids)
            k = ids(j);
            row = rows(k);
        else
            k = j-numel(ids);
            row = brackets(k);
        end
        reader = cfg;
        hit = find(strcmpi(digests, row.db_file_sha256) & ...
            ~cellfun(@isempty, digests), 1);
        reader.inputs.databases = listed(hit);
        if j <= numel(ids)
            [one, sources] = read_databases(row, brackets([]), plan(k), reader, true);
        else
            [one, sources] = read_databases(rows([]), row, plan([]), reader, true);
        end
        for key = keys(one)
            records(key{1}) = one(key{1});
        end
        for source = sources
            if ~any(strcmp({databases.sha256}, source.sha256))
                databases(end+1) = source; %#ok<AGROW>
            end
        end
    catch err
        details(end+1) = failure_detail(err, 'database_scan', row.scan_key);
        if j <= numel(ids)
            broken{k} = details(end).reason;
        else
            bracket_broken{k} = details(end).reason;
        end
    end
end
end

function key = record_key(digest, id)
% Key of one record, the database digest and the record id
key = sprintf('%s:%d', lower(digest), id);
end

function yes = incomplete_record(row, records)
% True for a row the table calls incomplete whose record was read with...
    % ...the reason record_incomplete
yes = false;
if flag(row.raw_arrays_complete, 'raw_arrays_complete'), return; end
key = record_key(row.db_file_sha256, str2double(row.db_record_id));
if ~isKey(records, key), return; end
record = records(key);
yes = isfield(record, 'failure_detail') && ...
    strcmp(record.failure_detail.reason, 'record_incomplete');
end

function [one, stamp] = retained_counts(one, row, records, cfg, text)
% Readable counts of the record of a row in the observation of its scan,...
    % ...with the reason text as their flag and the recorded day. stamp is...
    % ...the record time, NaT without a record
stamp = NaT('TimeZone', 'UTC');
key = record_key(row.db_file_sha256, str2double(row.db_record_id));
if ~isKey(records, key), return; end
record = records(key);
counts = record.channels.values;
one.observation = struct('values', counts, ...
    'record_bins', (1:numel(counts))', 'recorded_day', '', ...
    'flags', {{text}});
stamp = record.timestamp;
if ~isnat(stamp)
    local = stamp;
    local.TimeZone = cfg.campaigns.time_zone;
    one.observation.recorded_day = ...
        char(datetime(local, 'Format', 'yyyy-MM-dd'));
end
end

function check_chronology(rows, plan, records)
% Time span of every sweep, first to last record of its route A scans....
    % ...Two sweeps of one day and condition that overlap in time stop the...
    % ...run, since their identities then contradict the record times
keys = unique({rows.tandem_run_key}, 'stable');
span = NaT(numel(keys), 2, 'TimeZone', 'UTC');
heads = cell(numel(keys), 1);
for s = 1:numel(keys)
    mine = find(strcmp({rows.tandem_run_key}, keys{s}));
    heads{s} = rows(mine(1));
    mine = mine(strcmp({plan(mine).route}, 'A'));
    stamps = NaT(1, numel(mine), 'TimeZone', 'UTC');
    for j = 1:numel(mine)
        stamps(j) = records(record_key(rows(mine(j)).db_file_sha256, ...
            integer(rows(mine(j)).db_record_id, 'db_record_id'))).timestamp;
    end
    if ~isempty(stamps), span(s, :) = [min(stamps), max(stamps)]; end
end
for a = 1:numel(keys)
    for b = a+1:numel(keys)
        same = strcmp(heads{a}.day, heads{b}.day) && ...
            strcmp(heads{a}.condition_id, heads{b}.condition_id);
        if same && ~any(isnat(span([a, b], 1))) && ...
                span(a, 1) <= span(b, 2) && span(b, 1) <= span(a, 2)
            fail('Chronology', ['The sweeps ' keys{a} ' and ' keys{b} ...
                ' of one day and condition overlap in time.']);
        end
    end
end
end

% ---------------------------------------------------------------------- %
% Scans

function [scan, stamp, used, geometry] = resolve_scan(row, p, records, ...
        config_path, cfg, masses)
% One scan of a sweep with its observation and its resolved configuration....
    % ...With masses true a fallback export is read for its masses alone
if nargin < 6, masses = false; end
scan = struct('scan_key', row.scan_key, 'step_key', row.block_key, ...
    'step_order', integer(row.step_order, 'step_order'), 'setpoint_nm', NaN, ...
    'disposition', p.disposition, 'time_s', NaN, 'detector_mode', '', ...
    'route', p.route, 'observation', [], 'config', [], 'export', [], ...
    'reduction_model', [], 'exclusion', p.reason, 'flags', {{}}, ...
    'dilution', struct('table_ratio', NaN, 'software', NaN, 'total', NaN));
stamp = NaT('TimeZone', 'UTC');
used = struct('name', {}, 'sha256', {});
geometry = [];
% Setpoint of the table also for a scan without a route, NaN when blank
scan.setpoint_nm = str2double(row.aac_setpoint_nm);
if isempty(p.route) || strcmp(p.route, 'none'), return; end
scan.setpoint_nm = number(row.aac_setpoint_nm, 'aac_setpoint_nm');
if strcmp(p.route, 'A')
    record = records(record_key(row.db_file_sha256, ...
        integer(row.db_record_id, 'db_record_id')));
    [scan.observation, scan.config, scan.flags, scan.dilution, geometry] = ...
        record_observation(record, row, config_path, cfg);
    stamp = record.timestamp;
else
    % Fallback scan, the MCC-off export checked against its digest
    file = fullfile(char(cfg.inputs.exports_dir), row.export_file);
    if ~isfile(file)
        fail('Export', ['The export of the scan ' row.scan_key ' does not exist.']);
    end
    digest = UTILS.FILE_SHA256(file);
    if ~strcmpi(digest, row.export_sha256)
        fail('Export', ['The export of the scan ' row.scan_key ...
            ' differs from its digest in the campaign table.']);
    end
    result = INV.READ_SMPS(file);
    at = 1;
    if numel(result.scans) > 1
        at = find(cellfun(@(x) x.scan_index, result.scans) == ...
            integer(row.scan_number, 'scan_number'), 1);
        if isempty(at)
            fail('Export', ['The export of the scan ' row.scan_key ...
                ' does not hold its scan number.']);
        end
    end
    one = result.scans{at};
    scan.dilution = dilution_factors(row, one.data);
    [data, scan.flags, links] = prepare_scan(one);
    [campaign, sources] = campaign_values(row, cfg);
    data = followed_flows(data, links, scan.flags, campaign, cfg);
    scan.config = UTILS.LOAD_MAIN_INV_CONFIG(config_path, data, campaign);
    scan.config.stand_ins = links;
    scan.flags = [scan.flags, sources];
    one.campaign_dilution_factor = scan.dilution.total;
    scan.export = export_observation(one, scan.config, masses);
    if scan.export.mcc_on
        fail('Export', ['The export of the scan ' row.scan_key ...
            ' has the multiple charge correction on.']);
    end
    used = struct('name', file_name(file), 'sha256', digest);
end
if isfield(scan.config.scan, 'cpc_detector_mode') && ...
        ~isempty(scan.config.scan.cpc_detector_mode)
    scan.detector_mode = char(scan.config.scan.cpc_detector_mode);
end
end

function obs = export_observation(one, c, masses)
% Observation of a fallback export. Under soot_fit the observation carries...
    % ...the channels with the counter efficiency of CPC_EFF, which needs...
    % ...the efficiency array of the instrument software. An export read...
    % ...for its masses alone without that array keeps its channels as...
    % ...exported, with the software array, and the flag...
    % ...efficiency_as_exported. The replacement is the only use of the...
    % ...counter model on an export, so the reading leaves out only that step
absent = masses && isfield(c, 'cpc') && ...
    strcmp(c.cpc.efficiency_model, 'soot_fit') && ...
    isempty(c.observation.route_b_software_efficiency_file);
if ~absent
    obs = INV.OBSERVATION(one, c);
    return
end
reading = c;
reading.cpc.efficiency_model = 'unity';
obs = INV.OBSERVATION(one, reading);
obs.flags{end+1} = 'efficiency_as_exported';
end

function scans = scan_times(scans, stamps, first)
% Time of every scan with a record from the first one of its sweep (s)
timed = ~isnat(stamps);
elapsed = num2cell(seconds(stamps(timed)-first));
[scans(timed).time_s] = elapsed{:};
end

function [obs, c, flags, d, geometry] = record_observation(record, row, ...
        config_path, cfg)
% Route A observation of one complete record with live-time exposure and...
    % ...the configuration resolved from its record and its table row. The...
    % ...counts stay in the observation and the time stamp in the sweep, so...
    % ...scans with equal settings resolve to equal configurations. With...
    % ...dma_scan.tee_length_cm alone the two tubes between the classifier...
    % ...and the counter are added to the sample tubes of the scan from its...
    % ...recorded tube length, so the delay and the loss start from one...
    % ...nominal geometry....
    % ...geometry holds the recorded tube length and the recorded delay less...
    % ...the transit of the whole tube
d = dilution_factors(row, record.data);
[data, flags, links] = prepare_scan(record);
[campaign, sources, tubes] = campaign_values(row, cfg);
data = followed_flows(data, links, flags, campaign, cfg);
c = UTILS.LOAD_MAIN_INV_CONFIG(config_path, data, campaign);
g = split_geometry(c.dma_scan, data.scan, 'campaign_steps');
[listed, added] = downstream_tubes(tubes, g, c, row);
if ~isempty(added)
    % Second reading with the generated tubes beside those of the scan
    campaign.values.penetration.tubes = listed;
    campaign.reasons.penetration.tubes = ['Sample tubes of the campaign ' ...
        'configuration, downstream tubes from the recorded tube length'];
    c = UTILS.LOAD_MAIN_INV_CONFIG(config_path, data, campaign);
end
c.stand_ins = links;
flags = [flags, sources];
% Tubes of the scan when they differ from the list of the procedure
procedure_ids = cell(1, 0);
if isfield(cfg, 'penetration') && isfield(cfg.penetration, 'tubes')
    procedure_ids = tube_ids(cfg.penetration.tubes);
end
if ~isequal(tube_ids(listed), procedure_ids)
    flags{end+1} = ['sample tubes ' strjoin(tube_ids(listed), ', ')];
end
if ~strcmp(c.mode, 'tandem')
    fail('Mode', 'A campaign run needs the mode tandem.');
end
record.campaign_dilution_factor = d.total;
obs = INV.OBSERVATION(record, c);
if g.derived && ~(isequal(obs.split_flow.classifier_tee_m, ...
        added{1}.length_m) && isequal(obs.split_flow.tee_counter_m, ...
        added{2}.length_m))
    fail('Geometry', ['The delay and the tubes of the scan ' row.scan_key ...
        ' use different tube segments.']);
end
geometry = struct('configured', g.configured, ...
    'tube_length_cm', g.tube_length_cm, ...
    'counter_part_s', obs.split_flow.counter_part_s);
if obs.provisional
    fail('DeadTimeUnit', ['Set observation.dead_time_unit, a campaign run ' ...
        'needs the live time of every bin.']);
end
% Bins the observation leaves out, saved with the row of the scan
flags{end+1} = sprintf(['%d of %d bins before the covered voltage ' ...
    'history left out, record bins %d to %d kept, uncovered response at ' ...
    'most %g'], obs.mask.masked_bins, obs.mask.record_bin_count, ...
    obs.mask.first_record_bin, obs.mask.last_record_bin, ...
    obs.mask.uncovered_response_max_1);
end

function data = followed_flows(data, links, stand_ins, campaign, cfg)
% Values that stand in for a flow of the record follow the flow of a...
    % ...calibrator where campaigns.calibrated_flows puts it first. The excess...
    % ...flow keeps the closed sheath loop, and the impactor carries the...
    % ...aerosol flow
named = cfg.campaigns.calibrated_flows;
if isempty(named), return; end
value = campaign.values.scan;
if any(strcmp(named, 'dma_sheath_flow_lpm')) && ...
        isfield(value, 'dma_sheath_flow_lpm') && isfield(links, 'dma_excess_flow_lpm')
    data.scan.dma_excess_flow_lpm = value.dma_sheath_flow_lpm;
end
if any(strcmp(named, 'dma_aerosol_flow_lpm')) && ...
        isfield(value, 'dma_aerosol_flow_lpm') && ...
        any(strcmp(stand_ins, 'impactor_flow_lpm from dma_aerosol_flow_lpm'))
    data.instruments.impactor_flow_lpm = value.dma_aerosol_flow_lpm;
end
end

function [campaign, flags, tubes] = campaign_values(row, cfg)
% Campaign values of one table row at their dictionary paths, each with...
    % ...the row and the ledger ids it came from as its reason. The dilution...
    % ...goes to the observation, which applies it once. The sample tubes of...
    % ...the campaign configuration are a record of the campaign, are passed...
    % ...as one and are flagged on the scan. A tube with a scan_kind goes to...
    % ...the scans of that kind only. tubes is the list of the scan
map = {'aac_setpoint_nm', 'aac_setpoint_nm', true; ...
    'aac_sheath_flow_lpm', 'aac_sheath_flow_lpm', true; ...
    'aac_aerosol_flow_lpm', 'aac_sample_flow_lpm', true; ...
    'dma_sheath_flow_lpm', 'dma_sheath_flow_lpm', true; ...
    'dma_aerosol_flow_lpm', 'dma_aerosol_flow_lpm', true; ...
    'counting_flow_lpm', 'counting_flow_lpm', true; ...
    'cpc_detector_mode', 'cpc_detector_mode', false};
values = struct('scan', struct());
reasons = struct('scan', struct());
for k = 1:size(map, 1)
    column = map{k, 1};
    if ~isfield(row, column) || isempty(row.(column)), continue; end
    value = row.(column);
    if map{k, 3}, value = number(value, column); end
    reason = ['Campaign table, scan ' row.scan_key];
    ids = [column '_ledger_ids'];
    if isfield(row, ids) && ~isempty(row.(ids))
        reason = [reason ', ledger ids ' row.(ids)]; %#ok<AGROW>
    end
    values.scan.(map{k, 2}) = value;
    reasons.scan.(map{k, 2}) = reason;
end
flags = {};
tubes = {};
if isfield(cfg, 'penetration') && isfield(cfg.penetration, 'tubes') && ...
        ~isempty(cfg.penetration.tubes)
    kind = 'sweep';
    if strcmp(row.disposition, 'bracket'), kind = 'bracket'; end
    tubes = scan_tubes(cfg.penetration.tubes, kind, 'campaign_steps');
    values.penetration.tubes = tubes;
    reasons.penetration.tubes = 'Sample tubes of the campaign configuration';
    flags = {'penetration.tubes from the campaign configuration'};
end
campaign = struct('values', values, 'reasons', reasons);
end

function [list, added] = downstream_tubes(list, g, c, row)
% Sample tubes of a scan with the two tubes between the classifier and the...
    % ...counter. With dma_scan.tee_length_cm alone they are added from the...
    % ...recorded tube length, at the aerosol flow and at the counter inlet...
    % ...flow of the scan, and the ids cannot be configured. With both...
    % ...lengths a configured tube with one of the ids must have the length...
    % ...of its segment. added holds the two generated tubes
names = {'dma_to_tee', 'tee_to_counter'};
segments = [g.classifier_tee_m, g.tee_counter_m];
added = {};
if ~g.configured, return; end
held = tube_ids(list);
if g.derived
    reserved = held(ismember(held, names));
    if ~isempty(reserved)
        fail('Tubes', sprintf(['The tube id %s is generated from the ' ...
            'recorded tube length and cannot be configured with ' ...
            'dma_scan.tee_length_cm alone.'], reserved{1}));
    end
    flows = NaN(1, 2);
    fields = {'dma_aerosol_flow_lpm', 'counter_inlet_flow_lpm'};
    for k = 1:2
        if isfield(c.scan, fields{k}) && isnumeric(c.scan.(fields{k})) && ...
                isreal(c.scan.(fields{k})) && isscalar(c.scan.(fields{k}))
            flows(k) = c.scan.(fields{k});
        end
    end
    if any(~isfinite(flows)) || any(flows <= 0)
        fail('Tubes', ['The downstream tubes of the scan ' row.scan_key ...
            ' need its aerosol flow and its counter inlet flow.']);
    end
    for k = 1:2
        added{k} = struct('id', names{k}, 'length_m', segments(k), ...
            'bore_mm', 1000*g.bore_m, 'flow_lpm', flows(k)); %#ok<AGROW>
    end
    list = [list(:); added(:)];
    return;
end
for k = 1:2
    for j = find(strcmp(held, names{k}))
        length_m = list{j}.length_m;
        % Project numerical default of 1e-9 m, a numerical agreement...
        %     ...check between two configured lengths. It lies seven orders...
        %     ...above the double-precision rounding of a length of order 1...
        %     ...m, near 1e-16 m, and six below a millimetre, the physical...
        %     ...scale to which a tube segment is known. Lengths that agree...
        %     ...to rounding pass, and a difference of physical size is...
        %     ...refused
        if abs(length_m-segments(k)) > 1e-9
            fail('Tubes', sprintf(['The tube %s of %g m differs from the ' ...
                'segment of dma_scan, %g m.'], names{k}, length_m, ...
                segments(k)));
        end
    end
end
end

function records = tube_records(every, held)
% Recorded tube lengths and recorded delays less the whole-tube transit...
    % ...per campaign with their scan counts, from the scans of configured...
    % ...split geometry in the order of the table, bracket rows included
records = struct('campaign_id', {}, 'tube_length_cm', {}, ...
    'tube_length_scans', {}, 'counter_part_s', {}, 'counter_part_scans', {}, ...
    'several_lengths', {});
use = find(~cellfun(@isempty, held));
use = use(cellfun(@(x) x.configured, held(use)));
if isempty(use), return; end
names = {every(use).campaign_id};
for name = unique(names, 'stable')
    mine = held(use(strcmp(names, name{1})));
    [lengths, ~, at] = unique(cellfun(@(x) x.tube_length_cm, mine));
    % Project numerical default of 0.001 s, the decimal to which the...
    %     ...recorded delay less the whole-tube transit is rounded before...
    %     ...scans are counted together. For scale, at a fixed recorded...
    %     ...delay, a bore of 0.483 cm and a flow of 0.6 L/min, one...
    %     ...centimetre of tube changes the transit by about 0.018 s. The...
    %     ...values are rounded to that decimal, so two values on either...
    %     ...side of a rounding boundary are counted apart however close...
    %     ...they are
    [parts, ~, in] = unique(round(cellfun(@(x) x.counter_part_s, mine), 3));
    one = struct('campaign_id', name{1}, ...
        'tube_length_cm', reshape(lengths, 1, []), ...
        'tube_length_scans', reshape(accumarray(at(:), 1), 1, []), ...
        'counter_part_s', reshape(parts, 1, []), ...
        'counter_part_scans', reshape(accumarray(in(:), 1), 1, []), ...
        'several_lengths', numel(lengths) > 1);
    records(end+1) = one; %#ok<AGROW>
end
end

function d = dilution_factors(row, data)
% Dilution of one scan. The table ratio is the total dilution over the...
    % ...software dilution of the scan, so the total that the observation...
    % ...applies is the ratio times the software dilution of the record or...
    % ...the export
ratio = number(row.dilution_factor_ratio, 'dilution_factor_ratio');
if ~isfield(data.scan, 'software_dilution_factor')
    fail('Dilution', ['The record or export of the scan ' row.scan_key ...
        ' holds no software dilution.']);
end
software = data.scan.software_dilution_factor;
if ratio <= 0 || ~isnumeric(software) || ~isscalar(software) || ...
        ~isfinite(software) || software <= 0
    fail('Dilution', ['The scan ' row.scan_key ' needs a positive ' ...
        'dilution ratio and a positive software dilution.']);
end
d = struct('table_ratio', ratio, 'software', software, 'total', ratio*software);
end

function [state, reasons] = saved_state(c, d)
% Selected state of one resolved scan and the paths and reasons of the...
    % ...campaign values its configuration took. Mobility flows retain their...
    % ...selected sources. An unresolved scan has NaN flows and source...
    % ...unavailable
paths = {'scan', 'aac_temperature_deg_c'; 'scan', 'aac_pressure_kpa'; ...
    'scan', 'dma_aerosol_flow_lpm'; 'scan', 'dma_sheath_flow_lpm'; ...
    'scan', 'dma_excess_flow_lpm'; 'instruments', 'impactor_flow_lpm'; ...
    'instruments', 'impactor_nozzle_cm'; 'scan', 'neutralizer_on'};
state = struct();
for k = 1:size(paths, 1)
    value = NaN;
    if ~isempty(c) && isfield(c.(paths{k, 1}), paths{k, 2}) && ...
            ~isempty(c.(paths{k, 1}).(paths{k, 2}))
        value = c.(paths{k, 1}).(paths{k, 2});
    end
    state.(paths{k, 2}) = value;
end
for name = {'dma_aerosol_flow_lpm', 'dma_sheath_flow_lpm'}
    source = 'unavailable';
    if ~isempty(c)
        r = c.reading(strcmp({c.reading.path}, ['scan.' name{1}]));
        if ~isempty(r)
            source = r.source;
            if strcmp(source, 'data')
                source = 'instrument_record';
            elseif strcmp(source, 'campaign') && ...
                    any(strcmp(c.campaigns.calibrated_flows, name{1}))
                source = 'calibrator';
            end
        end
    end
    state.([name{1} '_source']) = source;
end
state.dilution_table_ratio = d.table_ratio;
state.software_dilution_factor = d.software;
state.total_dilution_factor = d.total;
reasons = struct('path', {}, 'reason', {});
if ~isempty(c)
    r = c.reading(strcmp({c.reading.source}, 'campaign'));
    reasons = struct('path', {r.path}, 'reason', {r.reason});
end
end

function entry = row_entry(row, p, state, flags, reasons)
% Saved entry of one table row, its identities, disposition, route and...
    % ...reason with the selected state of its scan, the flags of its...
    % ...stand-ins and sources and the reasons of its campaign values
entry = struct('scan_key', row.scan_key, 'tandem_run_key', ...
    row.tandem_run_key, 'step_key', row.block_key, 'step_order', ...
    row.step_order, 'table_disposition', row.disposition, ...
    'disposition', p.disposition, 'route', p.route, 'reason', p.reason, ...
    'state', state, 'flags', {flags}, 'campaign_reasons', {reasons});
end

% ---------------------------------------------------------------------- %
% Sweep trend

function keys = bracket_keys(row, brackets)
% Bracketing scans a sweep names, each one a bracket row of the table
keys = {};
if isempty(row.bracketing_scan_keys), return; end
try
    keys = jsondecode(row.bracketing_scan_keys);
catch
    fail('Brackets', ['The bracketing scans of the sweep ' ...
        row.tandem_run_key ' are not a JSON list.']);
end
if isempty(keys), keys = {}; end
keys = cellstr(keys);
if numel(unique(keys)) ~= numel(keys)
    fail('Brackets', ['The sweep ' row.tandem_run_key ...
        ' names one bracketing scan twice.']);
end
absent = keys(~ismember(keys, {brackets.scan_key}));
if ~isempty(absent)
    fail('Brackets', ['The bracketing scan ' absent{1} ...
        ' has no bracket row in the campaign table.']);
end
end

function [totals, details] = bracket_totals(brackets, records, config_path, cfg, model, ...
        keep, broken)
% Time, total with its variance, settings, gas state and saved state of...
    % ...every bracket scan, an SMPS-only scan with a complete record. The...
    % ...total is the sum of the bin rates c/V, V the live-time volume of a...
    % ...bin, on weights fixed by the settings alone, the nominal bin...
    % ...volumes without dead time normalized to one. For an unchanged size...
    % ...distribution and response it follows the source amplitude, whatever...
    % ...the dead times of the bins are (cm^-3)
none = struct('table_ratio', NaN, 'software', NaN, 'total', NaN);
[state, reasons] = saved_state([], none);
totals = struct('scan_key', {brackets.scan_key}, 'stamp', [], 'total', [], ...
    'variance', [], 'settings', '', 'gas', [], 'state', state, ...
    'flags', {{}}, 'reasons', {reasons}, 'geometry', []);
details = struct('stage', {}, 'scan_key', {}, 'reason', {}, 'message', {});
if isempty(brackets), return; end
gamma2 = coefficient(model, 'gamma2_cm6_inv');
tau2 = coefficient(model, 'tau_within2_ratio2');
for k = 1:numel(brackets)
    if ~isempty(broken{k})
        totals(k).flags = {['bracket_failed ' broken{k}]};
        continue
    end
    try
        b = brackets(k);
        record = records(record_key(b.db_file_sha256, ...
            integer(b.db_record_id, 'db_record_id')));
        [obs, c, flags, d, totals(k).geometry] = record_observation(record, b, ...
            config_path, cfg);
        [totals(k).state, totals(k).reasons] = saved_state(c, d);
        counts = obs.values(:);
        volume = obs.sample_volume_cm3(:);
        rate = counts./volume;
        if any(~(volume > 0)) || any(~isfinite(rate))
            fail('Brackets', ['The bracket scan ' b.scan_key ...
                ' has a bin without a finite rate.']);
        end
        % Weights of the nominal bin volumes, flow times bin time over dilution
        nominal = repmat(c.scan.counting_flow_lpm*1000/60*obs.bin_time_s/ ...
            obs.dilution_factor_ratio, size(counts));
        weights = nominal/sum(nominal);
        totals(k).stamp = record.timestamp;
        totals(k).total = sum(weights.*rate);
        % Variance of the total, the bin variance of scan_variance with the...
            % ...counts in place of their expectation, the bins independent...
            % ...(cm^-6)
        totals(k).variance = sum(weights.^2.*(max(counts, ...
            c.variance.floor_counts)+gamma2*volume.^2+tau2*counts.^2)./volume.^2);
        totals(k).settings = settings_key(c, obs, weights);
        totals(k).gas = gas_state(c);
        totals(k).flags = flags;
    catch err
        if ~keep, rethrow(err); end
        details(end+1) = failure_detail(err, 'bracket', brackets(k).scan_key);
        totals(k).flags = {['bracket_failed ' details(end).reason]};
    end
end
end

function key = settings_key(c, obs, weights)
% Digest of the settings of one bracket scan, its resolved configuration...
    % ...without the reasons of its values and without the logged gas state...
    % ...and the charging temperature taken from it, with its voltage...
    % ...command, classifier model, transit time, classifying voltages,...
    % ...total dilution and bin weights. Counts and time stamp are...
    % ...not part of the configuration. The gas state is bounded apart, in...
    % ...check_gas
gas = {'dma_temperature_deg_c', 'dma_pressure_kpa', 'aac_temperature_deg_c', ...
    'aac_pressure_kpa', 'logged_viscosity_pa_s', 'logged_mean_free_path_nm'};
c.scan = rmfield(c.scan, intersect(fieldnames(c.scan), gas));
if isfield(c, 'charging')
    c.charging = rmfield(c.charging, intersect(fieldnames(c.charging), ...
        {'temperature_deg_c'}));
end
if isfield(c, 'si')
    if isfield(c.si, 'scan')
        c.si.scan = rmfield(c.si.scan, intersect(fieldnames(c.si.scan), gas));
    end
    if isfield(c.si, 'charging')
        c.si.charging = rmfield(c.si.charging, ...
            intersect(fieldnames(c.si.charging), {'temperature_deg_c'}));
    end
end
c = rmfield(c, intersect(fieldnames(c), {'reading', 'provenance', 'pending'}));
key = INV.RELEASE_GATE('hash', {c, obs.history, obs.transit_model, ...
    obs.column_transit_s, obs.voltage_v, obs.dilution_factor_ratio, weights});
end

function gas = gas_state(c)
% Logged DMA gas state of one scan and its AAC copies, NaN where absent
names = {'dma_temperature_deg_c', 'dma_pressure_kpa', ...
    'aac_temperature_deg_c', 'aac_pressure_kpa'};
gas = struct();
for k = 1:numel(names)
    value = NaN;
    if isfield(c.scan, names{k}) && ~isempty(c.scan.(names{k}))
        value = c.scan.(names{k});
    end
    gas.(names{k}) = value;
end
end

function check_gas(key, mine)
% Gas state of the bracket scans of one sweep. Temperatures within 2 K...
    % ...and pressures within 1 percent of each other keep the diameter of a...
    % ...voltage bin within about one percent, see DEFAULTS.md section 18....
    % ...A wider spread stops the run
% Largest spread between the bracket scans of one sweep (K and -)
TEMPERATURE_SPREAD_K = 2;
PRESSURE_SPREAD_RATIO = 0.01;
names = fieldnames(mine(1).gas);
for k = 1:numel(names)
    values = arrayfun(@(m) m.gas.(names{k}), mine);
    if all(isnan(values)), continue; end
    if any(isnan(values))
        fail('Brackets', ['A bracketing scan of the sweep ' key ...
            ' has no ' names{k} '.']);
    end
    [low, at_low] = min(values);
    [high, at_high] = max(values);
    if endsWith(names{k}, 'temperature_deg_c')
        over = high-low > TEMPERATURE_SPREAD_K;
        spread = sprintf('%.3g K', high-low);
    else
        % A spread on the bound itself is inside, whatever the rounding
        over = high/low > 1+PRESSURE_SPREAD_RATIO+ ...
            8*eps(1+PRESSURE_SPREAD_RATIO);
        spread = sprintf('%.3g percent', 100*(high/low-1));
    end
    if over
        fail('Brackets', sprintf(['The bracketing scans %s and %s of the ' ...
            'sweep %s differ by %s in %s.'], mine(at_high).scan_key, ...
            mine(at_low).scan_key, key, spread, names{k}));
    end
end
end

function [trend, sd, sides, used] = sweep_trend(key, named, totals, first, ...
        last, model)
% Trend of the log source amplitude over one sweep (1/s) from the totals...
    % ...of the SMPS-only scans before and after it, their bin rates on...
    % ...common weights. The bracket scans of a sweep must resolve to equal...
    % ...settings and a gas state within the bounds of check_gas, and the...
    % ...trend assumes an unchanged size distribution and response within...
    % ...those bounds. Without a scan on both sides the trend stays NaN, and...
    % ...the draw tree then takes the trends of the bracketed sweeps of the...
    % ...campaign as its prior. used holds the bracket scan keys, the...
    % ...loading of the trend on the log total of each (1/s) and the variance...
    % ...of each log total as the fit weights it, so that the trend is...
    % ...loading*y' and its variance sum(loading.^2.*variance). They stay...
    % ...empty without a trend
trend = NaN;
sd = NaN;
sides = [0, 0];
used = struct('keys', {{}}, 'loading', [], 'variance', []);
if isempty(named), return; end
[~, at] = ismember(named, {totals.scan_key});
mine = totals(at);
if ~all(strcmp({mine.settings}, mine(1).settings))
    fail('Brackets', ['The bracketing scans of the sweep ' key ...
        ' differ in their settings.']);
end
check_gas(key, mine);
t = seconds([mine.stamp]-first);
t = t(:);
total = [mine.total]';
sides = [nnz(t < 0), nnz(t > seconds(last-first))];
if any(sides == 0) || any(total <= 0), return; end
% Weighted line of the log totals. The variance of a log total is the...
    % ...variance of the total over its square plus log(1+t) of the scan...
    % ...multiplier
y = log(total);
w = 1./([mine.variance]'./total.^2+ ...
    log(1+coefficient(model, 'tau_between2_ratio2')));
t_bar = sum(w.*t)/sum(w);
y_bar = sum(w.*y)/sum(w);
sxx = sum(w.*(t-t_bar).^2);
trend = sum(w.*(t-t_bar).*(y-y_bar))/sxx;
sd = sqrt(1/sxx);
% Loading of the slope on each log total, w (t - t_bar)/Sxx (1/s)
used = struct('keys', {named(:)'}, 'loading', (w.*(t-t_bar)/sxx)', ...
    'variance', (1./w)');
end

% ---------------------------------------------------------------------- %
% Helpers

function options = step_options(options)
% Reading options with their defaults, which give the full reading
defaults = struct('trend', true, 'excluded', 'exclude', 'fallback', true, ...
    'failed', 'stop', 'masses', false);
if isempty(options), options = struct(); end
if ~isstruct(options) || ~isscalar(options) || ...
        any(~ismember(fieldnames(options), fieldnames(defaults)))
    fail('Options', ['Use a scalar options structure with trend, excluded, ' ...
        'fallback, failed and masses.']);
end
for key = fieldnames(defaults)'
    if ~isfield(options, key{1}), options.(key{1}) = defaults.(key{1}); end
end
if ~islogical(options.trend) || ~isscalar(options.trend) || ...
        ~islogical(options.fallback) || ~isscalar(options.fallback) || ...
        ~islogical(options.masses) || ~isscalar(options.masses) || ...
        ~(ischar(options.excluded) && ...
        any(strcmp(options.excluded, {'exclude', 'keep'}))) || ...
        ~any(strcmp(options.failed, {'stop', 'keep'}))
    fail('Options', ['trend, fallback and masses must be logical, ' ...
        'excluded must be exclude or keep and failed stop or keep.']);
end
end

function totals = unread_totals(brackets)
% Entries of unread bracket rows with unavailable state values and...
    % ...empty flags and reasons
none = struct('table_ratio', NaN, 'software', NaN, 'total', NaN);
[state, reasons] = saved_state([], none);
totals = repmat(struct('state', state, 'flags', {{}}, 'reasons', reasons, ...
    'geometry', []), numel(brackets), 1);
end

function value = number(text, label)
% Finite number of one table field
value = str2double(text);
if ~isfinite(value)
    fail('CampaignTable', ['The column ' label ' needs a number.']);
end
end

function value = integer(text, label)
% Whole number of one table field
value = number(text, label);
if value ~= fix(value)
    fail('CampaignTable', ['The column ' label ' needs a whole number.']);
end
end

function value = coefficient(model, name)
% Nonnegative finite variance coefficient of the variance model
value = model.(name);
if ~isnumeric(value) || ~isscalar(value) || ~isfinite(value) || value < 0
    fail('VarianceModel', ['The variance model needs a nonnegative ' name '.']);
end
end

function value = flag(text, label)
% Logical value of one table field written as true, false, 1 or 0
switch lower(strtrim(text))
    case {'true', '1'}, value = true;
    case {'false', '0'}, value = false;
    otherwise
        fail('CampaignTable', ['The column ' label ' needs true or false.']);
end
end

function name = file_name(path)
% File name of a path without its folder
[~, name, ext] = fileparts(strrep(char(path), '\', '/'));
name = [name ext];
end

function out = public(file)
% File name and digest of one input, without its folder
out = struct('name', file.name, 'sha256', file.sha256);
end

function fail(reason, message)
error(['sootMosaic:campaign_steps:' reason], '%s', message);
end
