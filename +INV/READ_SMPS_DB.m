function result = READ_SMPS_DB(file, cfg, keep_failed)
% "READ_SMPS_DB" reads named raw records and preserves unresolved exposure.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     file: Database file, unused for the configured csv fallback
%     keep_failed: Optional logical retaining decoded counts after failure
%     cfg: Resolved import configuration from LOAD_MAIN_INV_CONFIG....
%         ...inputs.record_ids limits the returned records to the listed ids, the...
%         ...timing units do not depend on the selection. si.geometry and...
%         ...instruments.dma give the column of the transit time
% ----------------------------------------------------------------------- %
%
% Outputs:
%     result: Valid scans and excluded record indices with reasons. The...
%         ...scan data hold the scan mode and the times of the count array...
%         ...in seconds, count_duration_s (whole array), ramp_start_s,...
%         ...ramp_duration_s (count duration less both holds), low_hold_s,...
%         ...high_hold_s, tube_length_cm (the tube from the classifier to...
%         ...the counter in the run header, whose transit the recorded delay...
%         ...holds) and column_transit_s (annulus...
%         ...volume over the...
%         ...sheath plus aerosol flow of the record), with the terms of the...
%         ...transit time in column_transit. channels hold bin_start_s and...
%         ...bin_end_s, the detector interval of every count. hold_check...
%         ...compares each recorded hold with the transit time plus 3 s...
%         ...rounded up, an acquisition convention of the instrument that...
%         ...is checked and reported, not a physical law. The recorded...
%         ...holds are always the ones used. Only the wide-range scan mode...
%         ...is read. Without inputs.record_ids a record of the normal scan...
%         ...mode goes to excluded with reason X7 and its scan_mode. A...
%         ...normal-mode record named in inputs.record_ids, a record without...
%         ...a known scan mode and a complete record with a nonzero delay...
%         ...adjustment, without a ramp or with voltage limits that do not...
%         ...rise are refused. Text...
%         ...count lists are decoded, with one trailing separator allowed;...
%         ...binary layouts are refused. Dead time values retain unknown...
%         ...units and are never subtracted. Record, run_header and device...
%         ...retain all named fields, with NaN for missing numbers and empty...
%         ...text for missing text. Incomplete records (empty or short...
%         ...arrays, unequal lengths) go to excluded with reason X6, with...
%         ...their array lengths, partial arrays and scan fields. The scan...
%         ...data carry cpc_detector_mode from the run header. Record and...
%         ...header identities, timing, voltages and delays must be finite....
%         ...A null optional value (flows, gas state, logged and reference...
%         ...gas properties, window, impactor cut, dilution, correction...
%         ...flags) is left out of the scan data, for the stage that uses it...
%         ...to take another source or stop. A value that is present but not...
%         ...a finite number (text that does not convert, binary storage or...
%         ...an infinity) is refused with its table and field when the reader...
%         ...uses it. Missing columns stop the read
% ----------------------------------------------------------------------- %
% Method: SMPS software manual (2019, version 11, pp. 4-7 to 4-9, A-1,...
%     ...D-1 and D-2); Wiedensohler et al. (2012, Appendix A5.1). In the...
%     ...wide-range scan mode the count array spans a low-voltage hold, the...
%     ...ramp and a high-voltage hold, and the stored scan time is the...
%     ...duration of the whole array. The scan parameters follow the 3082...
%     ...manual (2016, Appendix C, Table C-2). The normal scan mode has...
%     ...another layout, see config/main_inv/DEFAULTS.md, section 5.

if nargin < 3, keep_failed = false; end
if ~islogical(keep_failed) || ~isscalar(keep_failed)
    fail('Options', 'keep_failed must be a logical scalar.');
end
tables = {'CatenaDataRecord', 'CatenaHeaderRecord', 'CatenaDeviceRecord'};
columns = {
    {'id', 'timestamp', 'dataIndex', 'parentId', 'tLow', 'tUp', 'tHigh', ...
    'tDown', 'vLow', 'vHigh', 'purgeTime', 'samplesPerSecond', ...
    'sheathFlow', 'aerosolFlow', 'gasTemperature', 'gasPressure', ...
    'gasViscosity', 'meanFreePath', 'timeDelay', 'lowerSize', 'upperSize', ...
    'countsData', 'deadTimeData', 'timeDelayAdjustment', 'd50', ...
    'isValid', 'neutralizerXray', 'detectorInletFlow', 'hvPolarity', ...
    'dilution', 'wideRangeScanMode'};
    {'id', 'parentId', 'multiChargeCorrection', 'diffusionLossCorrection', ...
    'refGasTemperature', 'refGasPressure', 'refGasViscosity', ...
    'refMeanFreePath', 'sutherlandConstant', 'tubeLength', 'tubeDiameter', ...
    'dmaInnerRadius', 'dmaOuterRadius', 'dmaLength'};
    {'id', 'parentId', 'model', 'dmaModel', 'cpcModel', 'neutralizerModel', ...
    'impactorModel'}};
text_columns = {
    {'timestamp', 'name', 'description', 'countsData', 'deadTimeData', 'hvPolarity'};
    {'name', 'description', 'start', 'end', 'interval', 'status', ...
    'nanoEnhancer', 'cpcD50Setting', 'location', 'timezone', 'waterCpcDetMode'};
    {'name', 'model', 'serialNumber', 'firmwareVersion', 'productRevision', ...
    'calibrationDate', 'config', 'dmaModel', 'cpcModel', 'impactorModel', ...
    'neutralizerModel', 'dmaSerial', 'cpcSerial', 'impactorSerial', ...
    'neutralizerSerial', 'rhtModel', 'rhtSerial'}};
reader = cfg.inputs.database_reader;
if strcmp(reader, 'sqlite')
    if exist('sqlite', 'file') == 0
        fail('MissingInterface', ...
            'Select csv and supply the three externally exported tables.');
    end
    try
        db = sqlite(file, 'readonly');
    catch err
        fail('OpenDatabase', err.message);
    end
    cleanup = onCleanup(@() close(db));
elseif ~strcmp(reader, 'csv')
    fail('InvalidReader', 'database_reader must be sqlite or csv.');
end
records = cell(3, 1);
for t = 1:3
    if strcmp(reader, 'sqlite')
        try
            info = fetch(db, ['SELECT COALESCE(name, '''') AS name FROM ' ...
                'pragma_table_info(''' tables{t} ''') ORDER BY cid']);
            if istable(info), info = table2cell(info); end
            names = cellstr(string(info(:, 1)))';
        catch err
            fail('Schema', [tables{t} ': ' err.message]);
        end
        require_columns(names, columns{t}, tables{t});
        values = read_nullable(db, tables{t}, names, text_columns{t});
    else
        path = fullfile(cfg.inputs.csv_fallback_dir, [tables{t} '.csv']);
        try
            opts = detectImportOptions(path, 'VariableNamingRule', 'preserve');
            opts = setvartype(opts, opts.VariableNames, 'string');
            tab = readtable(path, opts);
        catch err
            fail('ReadCsv', [tables{t} ': ' err.message]);
        end
        names = tab.Properties.VariableNames;
        require_columns(names, columns{t}, tables{t});
        values = table2cell(tab);
        for n = 1:numel(names)
            for j = 1:size(values, 1)
                value = string(values{j, n});
                if any(strcmp(names{n}, text_columns{t}))
                    if ismissing(value), value = ""; end
                    values{j, n} = char(value);
                elseif ismissing(value) || strlength(strtrim(value)) == 0
                    % An empty cell is a missing number
                    values{j, n} = NaN;
                else
                    % Text that is not a number stays text, refused where...
                        % ...the number is used
                    values{j, n} = str2double(value);
                    if isnan(values{j, n}), values{j, n} = char(value); end
                end
            end
        end
        [~, order] = sort(cellfun(@numeric, values(:, strcmp(names, 'id'))));
        values = values(order, :);
    end
    record_names = names;
    counting = strcmp(record_names, 'Detector Counting Flow (L/min)');
    if any(counting)
        if any(strcmp(record_names, 'detectorCountingFlow'))
            fail('DuplicateCountingFlow', 'Counting flow has two column labels.');
        end
        record_names{find(counting, 1)} = 'detectorCountingFlow';
    end
    records{t} = cell(size(values, 1), 1);
    for j = 1:size(values, 1)
        records{t}{j} = cell2struct(values(j, :), record_names, 2);
        if t == 2
            % Header identities must be finite, the other listed header...
                % ...numbers keep NaN for a null so that a header that is...
                % ...not used never stops the read
            for n = 1:numel(columns{t})
                key = columns{t}{n};
                field = [tables{t} '.' key];
                if any(strcmp(key, {'id', 'parentId'}))
                    records{t}{j}.(key) = numeric(records{t}{j}.(key), field);
                else
                    records{t}{j}.(key) = ...
                        optional_number(records{t}{j}.(key), field);
                end
            end
        elseif t == 3
            records{t}{j}.id = numeric(records{t}{j}.id, [tables{t} '.id']);
            records{t}{j}.parentId = numeric(records{t}{j}.parentId, ...
                [tables{t} '.parentId']);
        end
    end
end
result = struct('source_kind', 'smps_database', 'scans', {{}}, ...
    'excluded', struct('scan_index', {}, 'record_id', {}, 'reason', {}, ...
    'run_id', {}, 'counts_length', {}, 'dead_length', {}, ...
    'expected_length', {}, 'counts_partial', {}, 'dead_partial', {}, ...
    'timing_scale_s', {}, 'scan', {}, 'scan_mode', {}), ...
    'report', {{'Dead-time units and count correction remain unresolved.'}});
% Record fields with their scan names, scale and whether the acquisition...
    % ...needs them. A null optional value is left out of the scan data, so...
    % ...the stage that uses it applies its own source or stops
map = {
    'sheathFlow', 'dma_sheath_flow_lpm', 1, false;
    'aerosolFlow', 'dma_aerosol_flow_lpm', 1, false;
    'detectorInletFlow', 'counter_inlet_flow_lpm', 1, false;
    'gasTemperature', 'dma_temperature_deg_c', 1, false;
    'gasPressure', 'dma_pressure_kpa', 1, false;
    'gasViscosity', 'logged_viscosity_pa_s', 1, false;
    'meanFreePath', 'logged_mean_free_path_nm', 1e9, false;
    'vLow', 'voltage_low_v', 1, true;
    'vHigh', 'voltage_high_v', 1, true;
    'timeDelay', 'delay_s', 1, true;
    'timeDelayAdjustment', 'delay_adjustment_s', 1, true;
    'lowerSize', 'window_min_nm', 1, false;
    'upperSize', 'window_max_nm', 1, false;
    'd50', 'impactor_d50_nm', 1, false;
    'dilution', 'software_dilution_factor', 1, false};
refmap = {
    'refGasTemperature', 'reference_temperature_k', 1, false;
    'refGasPressure', 'reference_pressure_kpa', 1, false;
    'refGasViscosity', 'reference_viscosity_pa_s', 1, false;
    'refMeanFreePath', 'reference_mean_free_path_nm', 1e9, false;
    'sutherlandConstant', 'reference_sutherland_k', 1, false;
    'tubeLength', 'tube_length_cm', 1, false};
wanted = selected_records(records{1}, cfg);
% Records named by their ids, against the read of a whole database
explicit = isfield(cfg.inputs, 'record_ids') && ~isempty(cfg.inputs.record_ids);
parsed = cell(numel(records{1}), 1);
scales = struct('parent', num2cell(NaN(numel(records{1}), 1)), ...
    'scale', num2cell(NaN(numel(records{1}), 1)));
% The units of a selected record do not depend on which records are...
    % ...selected. Timing evidence of the other records is read only when a...
    % ...selected record is incomplete and needs it. Records that are not...
    % ...selected and cannot be read are skipped, those of another scan mode...
    % ...included
tried = false(numel(records{1}), 1);
failed = cell(size(tried));
decoded = cell(size(tried));
for k = wanted(:)'
    tried(k) = true;
    try
        if keep_failed
            decoded{k} = series(records{1}{k}.countsData, 'countsData');
        end
        p = parse_record(records{1}{k});
    catch err
        if ~keep_failed, rethrow(err); end
        failed{k} = failure_detail(err, 'database_scan', '', true);
        continue
    end
    if isempty(p), continue; end
    if p.complete
        scales(k) = struct('parent', p.parent, 'scale', p.scale);
    end
    parsed{k} = p;
end
for k = wanted(:)'
    raw = records{1}{k};
    if ~isempty(failed{k})
        result.excluded(end+1) = failed_record(k, raw, decoded{k}, failed{k});
        continue
    end
    try
    valid = logical_field(raw.isValid, 'isValid');
    if ~valid
        entry = excluded_entry(k, ...
            numeric(raw.id, 'CatenaDataRecord.id'), 'X1: isValid false');
        if keep_failed
            entry.counts_partial = series(raw.countsData, 'countsData');
            entry.dead_partial = series(raw.deadTimeData, 'deadTimeData');
            entry.counts_length = numel(entry.counts_partial);
            entry.dead_length = numel(entry.dead_partial);
            stamp = NaT(1, 'TimeZone', 'UTC');
            try
                stamp = datetime(char(string(raw.timestamp)), ...
                    'InputFormat', 'yyyy-MM-dd''T''HH:mm:ss.SSS''Z''', ...
                    'TimeZone', 'UTC');
            catch
                % Keep the counts when the recorded date cannot be read
            end
            entry.scan = struct('timestamp', stamp, ...
                'record_id', entry.record_id, ...
                'flags', {{'record_invalid'}}, ...
                'channels', struct('values', entry.counts_partial));
        end
        result.excluded(end+1) = entry;
        continue
    end
    p = parsed{k};
    if strcmp(p.mode, 'normal')
        % The normal scan mode has another layout of the count array. A...
            % ...record of it is refused when it was asked for by its id,...
            % ...and set aside when the whole database is read
        if explicit
            fail('UnsupportedScanMode', ['Record ' char(string(raw.id)) ...
                ': the normal scan mode has another layout of the ' ...
                'count array and is not read.']);
        end
        entry = excluded_entry(k, numeric(raw.id, 'CatenaDataRecord.id'), ...
            'X7: normal scan mode, layout of the count array not read');
        entry.run_id = p.parent;
        entry.scan_mode = 'normal';
        result.excluded(end+1) = entry;
        continue
    end
    parent = p.parent;
    head = parent_record(records{2}, parent, tables{2});
    device = parent_record(records{3}, parent, tables{3});
    if p.complete
        % The reduction of the wide-range mode has no use for a recorded...
            % ...delay adjustment, so a nonzero one has no reading here
        if numeric(raw.timeDelayAdjustment, ...
                'CatenaDataRecord.timeDelayAdjustment') ~= 0
            fail('DelayAdjustment', ['Record ' char(string(raw.id)) ...
                ': a nonzero delay adjustment has no reading in the ' ...
                'wide-range scan mode.']);
        end
        scan = build_scan(k, raw, head, device, p.counts, p.dead, ...
            p.scale, numel(p.counts) / p.rate, map, refmap, cfg);
        if ~(scan.data.scan.ramp_duration_s > 0) || ...
                scan.data.scan.low_hold_s < 0 || scan.data.scan.high_hold_s < 0
            fail('RampDuration', ['Record ' char(string(raw.id)) ...
                ': the two holds leave no ramp in the count array.']);
        end
        if ~(scan.data.scan.voltage_low_v > 0) || ...
                ~(scan.data.scan.voltage_high_v > scan.data.scan.voltage_low_v)
            fail('VoltageRange', ['Record ' char(string(raw.id)) ...
                ': the high voltage must exceed a positive low voltage.']);
        end
        result.scans{end+1, 1} = scan;
        continue
    end
    [parsed, scales, tried] = read_timing(records{1}, parsed, scales, ...
        tried, parent);
    if ~any([scales.parent] == parent & ~isnan([scales.scale]))
        [parsed, scales, tried] = read_timing(records{1}, parsed, scales, ...
            tried, NaN);
    end
    scale = known_scale(scales, parent);
    expected = NaN;
    if isfinite(scale)
        expected = p.total * scale * p.rate;
        if abs(expected - round(expected)) > 1e-9 * max(1, expected)
            fail('UndocumentedBinLayout', ...
                ['Record ' char(string(raw.id)) ': the recorded scan ' ...
                'time does not give a whole number of counting bins.']);
        end
        expected = round(expected);
    elseif numel(p.counts) == numel(p.dead) && ~isempty(p.counts)
        fail('UndocumentedBinLayout', ...
            ['Record ' char(string(raw.id)) ': sample count does not ' ...
            'establish the wide-range layout in seconds or milliseconds.']);
    end
    scan = build_scan(k, raw, head, device, p.counts, p.dead, scale, ...
        p.total * scale, map, refmap, cfg);
    scan.flags{end+1} = 'Incomplete raw record.';
    entry = excluded_entry(k, numeric(raw.id, 'CatenaDataRecord.id'), ...
        'X6: incomplete raw record');
    entry.run_id = parent;
    entry.counts_length = numel(p.counts);
    entry.dead_length = numel(p.dead);
    entry.expected_length = expected;
    entry.counts_partial = p.counts;
    entry.dead_partial = p.dead;
    entry.timing_scale_s = scale;
    entry.scan = scan;
    entry.scan_mode = 'wide_range';
    result.excluded(end+1) = entry;
    catch err
        if ~keep_failed, rethrow(err); end
        detail = failure_detail(err, 'database_scan', '', true);
        result.excluded(end+1) = failed_record(k, raw, decoded{k}, detail);
    end
end
end

function entry = failed_record(index, raw, counts, detail)
% "failed_record" retains decoded counts with a fixed failure reason.
entry = excluded_entry(index, numeric(raw.id, 'CatenaDataRecord.id'), ...
    detail.reason);
entry.counts_partial = counts;
entry.counts_length = numel(counts);
stamp = NaT(1, 'TimeZone', 'UTC');
try
    stamp = datetime(char(string(raw.timestamp)), ...
        'InputFormat', 'yyyy-MM-dd''T''HH:mm:ss.SSS''Z''', 'TimeZone', 'UTC');
catch
    % Retain counts without assigning a day
end
entry.scan = struct('timestamp', stamp, ...
    'record_id', entry.record_id, 'flags', {{detail.reason}}, ...
    'channels', struct('values', counts), 'failure_detail', detail);
end

function [parsed, scales, tried] = read_timing(data_records, parsed, ...
        scales, tried, parent)
% Parse the records not read yet, those of one run or all when parent is NaN
for k = find(~tried)'
    if ~isnan(parent)
        try
            same = numeric(data_records{k}.parentId) == parent;
        catch
            same = false;
        end
        if ~same, continue, end
    end
    tried(k) = true;
    try
        p = parse_record(data_records{k});
    catch
        continue
    end
    if isempty(p), continue; end
    if p.complete
        scales(k) = struct('parent', p.parent, 'scale', p.scale);
    end
    parsed{k} = p;
end
end

function p = parse_record(raw)
% Arrays, sampling rate and units of one valid record, empty if not valid....
    % ...The scan mode is read first, since the layout of the count array...
    % ...and the meaning of the stored scan time follow from it
p = [];
if ~logical_field(raw.isValid, 'isValid'), return; end
mode = scan_mode(raw);
if strcmp(mode, 'normal')
    p = struct('mode', mode, ...
        'parent', numeric(raw.parentId, 'CatenaDataRecord.parentId'), ...
        'complete', false);
    return
end
p = struct('mode', mode, 'counts', series(raw.countsData, 'countsData'), ...
    'dead', series(raw.deadTimeData, 'deadTimeData'));
rate = numeric(raw.samplesPerSecond, 'CatenaDataRecord.samplesPerSecond');
if rate <= 0, fail('SampleRate', 'samplesPerSecond must be positive.'); end
% Stored scan time, the duration of the whole count array in this mode
total = numeric(raw.tUp, 'CatenaDataRecord.tUp');
p.rate = rate;
p.total = total;
p.parent = numeric(raw.parentId, 'CatenaDataRecord.parentId');
p.scale = NaN;
p.complete = false;
if numel(p.counts) == numel(p.dead) && ~isempty(p.counts)
    duration_s = numel(p.counts) / rate;
    candidates = [1, 0.001];
    matches = abs(total * candidates - duration_s) <= ...
        16 * eps(max(1, duration_s));
    if sum(matches) == 1
        p.scale = candidates(matches);
        p.complete = true;
    end
end
end

function mode = scan_mode(raw)
% Scan mode of one record, wide_range for the flag 1 and normal for the...
    % ...flag 0. A missing or unknown flag is refused
flag = raw.wideRangeScanMode;
if ~isnumeric(flag), flag = str2double(string(flag)); end
label = ['Record ' char(string(raw.id))];
mode = '';
if ~isscalar(flag) || ~isfinite(flag)
    fail('ScanMode', [label ': the scan mode is not recorded.']);
elseif flag == 1
    mode = 'wide_range';
elseif flag == 0
    mode = 'normal';
else
    fail('ScanMode', [label ': unknown scan mode.']);
end
end

function scan = build_scan(k, raw, head, device, counts, dead, scale, ...
        duration_s, map, refmap, cfg)
% Assembling one scan from a database record, its header and its device
dt = 1 / numeric(raw.samplesPerSecond, 'CatenaDataRecord.samplesPerSecond');
total = numeric(raw.tUp, 'CatenaDataRecord.tUp');
low = numeric(raw.tLow, 'CatenaDataRecord.tLow');
high = numeric(raw.tHigh, 'CatenaDataRecord.tHigh');
low_s = low * scale;
high_s = high * scale;
parent = numeric(raw.parentId, 'CatenaDataRecord.parentId');
scan = struct('source_kind', 'smps_database', 'scan_index', k, ...
    'record_id', numeric(raw.id, 'CatenaDataRecord.id'), 'run_id', parent, ...
    'run_scan_index', numeric(raw.dataIndex, 'CatenaDataRecord.dataIndex'), ...
    'flags', ...
    {{'Provisional exposure; dead-time semantics unresolved.'}}, ...
    'dilution_applied', false);
scan.timestamp_text = char(string(raw.timestamp));
if isempty(scan.timestamp_text)
    fail('Timestamp', 'Expected a UTC timestamp ending in Z.');
end
try
    scan.timestamp = datetime(scan.timestamp_text, ...
        'InputFormat', 'yyyy-MM-dd''T''HH:mm:ss.SSS''Z''', ...
        'TimeZone', 'UTC');
catch
    fail('Timestamp', 'Expected a UTC timestamp ending in Z.');
end
if isnat(scan.timestamp)
    fail('Timestamp', 'Expected a UTC timestamp ending in Z.');
end
starts = (0:numel(counts)-1)' * dt;
scan.channels = struct('values', counts, 'quantity', 'raw counts', ...
    'unit', 'counts', 'time_s', starts, 'bin_start_s', starts, ...
    'bin_end_s', starts + dt);
scan.dead_time = struct('values', dead, 'quantity', 'deadTimeData', ...
    'unit', 'unknown', 'used_in_exposure', false);
retrace = numeric(raw.tDown, 'CatenaDataRecord.tDown');
scan.raw_timing = struct('tLow', low, 'tUp', total, 'tHigh', high, ...
    'tDown', retrace);
scan.timing_scale_s = scale;
scan.timing_reason = ...
    'Time scale checked against list length and samplesPerSecond.';
scan.purge_time_s = numeric(raw.purgeTime, 'CatenaDataRecord.purgeTime');
% Times of the count array (s), low hold from zero, ramp, high hold to...
    % ...the end. The ramp lasts the count duration less both holds
scan.data.scan = struct('valid', true, 'counts', counts, ...
    'timestamp', scan.timestamp_text, 'bin_time_s', dt, ...
    'scan_mode', 'wide_range', ...
    'history_source', 'recorded command parameters', ...
    'count_duration_s', duration_s, 'ramp_start_s', low_s, ...
    'ramp_duration_s', duration_s - low_s - high_s, ...
    'low_hold_s', low_s, 'high_hold_s', high_s, ...
    'retrace_time_s', retrace * scale, ...
    'purge_time_s', scan.purge_time_s);
% Correction flags of the run header, left out when the header holds none
flags = {'multiChargeCorrection', 'mcc_on', 'MCC'; ...
    'diffusionLossCorrection', 'dlc_on', 'DLC'};
for j = 1:size(flags, 1)
    if isfinite(head.(flags{j, 1}))
        scan.data.scan.(flags{j, 2}) = logical_field(head.(flags{j, 1}), ...
            flags{j, 3});
    end
end
% Acquisition values must be finite, optional values enter when present
for j = 1:size(map, 1)
    scan.data.scan = put_value(scan.data.scan, map(j, :), ...
        raw.(map{j, 1}), 'CatenaDataRecord');
end
for j = 1:size(refmap, 1)
    scan.data.scan = put_value(scan.data.scan, refmap(j, :), ...
        head.(refmap{j, 1}), 'CatenaHeaderRecord');
end
% Transit time of the column from the registry geometry and the recorded...
    % ...flows (L/min to m3/s). A record without two positive flows, a null...
    % ...flow included, has no transit time and its holds are not checked,...
    % ...which is not a disagreement
flows = [NaN, NaN];
names = {'dma_sheath_flow_lpm', 'dma_aerosol_flow_lpm'};
for j = 1:2
    if isfield(scan.data.scan, names{j})
        flows(j) = scan.data.scan.(names{j});
    end
end
scan.column_transit = struct('value_s', NaN, 'column_volume_m3', NaN, ...
    'dma_registry_id', cfg.instruments.dma, ...
    'sheath_flow_lpm', flows(1), 'aerosol_flow_lpm', flows(2), ...
    'reason', 'No transit time, a recorded flow is not positive.');
scan.hold_check = struct('checked', false, 'convention_hold_s', NaN, ...
    'low_hold_s', low_s, 'high_hold_s', high_s, ...
    'low_hold_agrees', false, 'high_hold_agrees', false, ...
    'reason', 'Not checked, a recorded flow is not positive.');
if all(flows > 0)
    transit = scan_history('transit', cfg.si.geometry, ...
        flows(1)/60000, flows(2)/60000, 'READ_SMPS_DB');
    scan.data.scan.column_transit_s = transit.column_transit_s;
    scan.column_transit.value_s = transit.column_transit_s;
    scan.column_transit.column_volume_m3 = transit.column_volume_m3;
    scan.column_transit.reason = ...
        'Annulus volume over the recorded sheath plus aerosol flow.';
    % Holds of the transit time plus 3 s, rounded up to a whole second, are...
        % ...an acquisition convention of the instrument in this scan mode....
        % ...It is checked and reported here and is not a physical law. The...
        % ...recorded holds stay the ones that are used
    expected_s = ceil(transit.column_transit_s + 3);
    agree = abs([low_s, high_s] - expected_s) <= 1e-9 * max(1, expected_s);
    scan.hold_check = struct('checked', true, ...
        'convention_hold_s', expected_s, ...
        'low_hold_s', low_s, 'high_hold_s', high_s, ...
        'low_hold_agrees', agree(1), 'high_hold_agrees', agree(2), ...
        'reason', ['Checked acquisition convention, hold equal to the ' ...
        'column transit time plus 3 s rounded up. The recorded holds are used.']);
    if ~all(agree)
        scan.flags{end+1} = ['A recorded hold differs from the column ' ...
            'transit time plus 3 s rounded up.'];
    end
end
if isfield(head, 'waterCpcDetMode') && ~isempty(head.waterCpcDetMode)
    scan.data.scan.cpc_detector_mode = char(string(head.waterCpcDetMode));
end
scan.neutralizer_xray = logical_field(raw.neutralizerXray, ...
    'neutralizerXray');
neutralizer = regexp(device.neutralizerModel, '^\d+', 'match', 'once');
if ~isempty(neutralizer), scan.data.scan.neutralizer_id = neutralizer; end
if isempty(raw.hvPolarity)
    fail('MissingField', 'hvPolarity is required.');
end
scan.data.scan.high_voltage_polarity = lower(char(string(raw.hvPolarity)));
scan.data.scan.particle_polarity = ...
    particle_polarity(scan.data.scan.high_voltage_polarity);
key = 'detectorCountingFlow';
if isfield(raw, key)
    flow = optional_number(raw.(key), ...
        'CatenaDataRecord.Detector Counting Flow (L/min)');
    if isfinite(flow), scan.data.scan.counting_flow_lpm = flow; end
end
scan.record = raw;
scan.run_header = head;
scan.device = device;
scan.geometry_reason = ...
    'Database geometry and tube fields retained without inferred units.';
end

function entry = excluded_entry(k, id, reason)
% Excluded record with the fields every exclusion carries
entry = struct('scan_index', k, 'record_id', id, 'reason', reason, ...
    'run_id', NaN, 'counts_length', NaN, 'dead_length', NaN, ...
    'expected_length', NaN, 'counts_partial', [], 'dead_partial', [], ...
    'timing_scale_s', NaN, 'scan', [], 'scan_mode', '');
end

function scale = known_scale(scales, parent)
% Time scale of the complete records of one run, else of all complete records
scale = NaN;
scales = scales(~isnan([scales.scale]));
if isempty(scales), return; end
own = [scales([scales.parent] == parent).scale];
if ~isempty(own) && all(own == own(1))
    scale = own(1);
elseif isempty(own) && all([scales.scale] == scales(1).scale)
    scale = scales(1).scale;
end
end

function wanted = selected_records(data_records, cfg)
% Record ids named in cfg.inputs.record_ids, or every record when empty
wanted = 1:numel(data_records);
if ~isfield(cfg.inputs, 'record_ids') || isempty(cfg.inputs.record_ids)
    return
end
ids = cfg.inputs.record_ids;
if ~isnumeric(ids) || ~isreal(ids) || any(~isfinite(ids(:))) || ...
        any(ids(:) ~= fix(ids(:))) || numel(unique(ids(:))) ~= numel(ids)
    fail('RecordIds', 'record_ids must hold distinct integer record ids.');
end
available = cellfun(@(r) numeric(r.id), data_records);
[found, where] = ismember(ids(:)', available(:)');
if ~all(found)
    fail('UnknownRecord', 'A requested record id is not in the database.');
end
wanted = sort(where);
end

function values = read_nullable(db, table_name, names, text_names)
% Fetching nonnull values with explicit null and storage-type markers. A...
%     ...number column keeps NaN for a null only, text stored in it is...
%     ...converted or kept as text, refused where the number is used, and...
%     ...binary storage stays binary
expressions = cell(1, 4*numel(names));
is_text = ismember(names, text_names);
for n = 1:numel(names)
    quoted = ['"' strrep(names{n}, '"', '""') '"'];
    kind = ['typeof(' quoted ')'];
    if is_text(n)
        value = ['CASE WHEN ' kind ' = ''blob'' THEN '''' ELSE ' ...
            'COALESCE(CAST(' quoted ' AS TEXT), '''') END'];
    else
        value = ['CASE WHEN ' kind ' IN (''integer'', ''real'') THEN ' ...
            quoted ' ELSE 0 END'];
    end
    stored = ['CASE WHEN ' kind ' = ''text'' THEN ' quoted ' ELSE '''' END'];
    expressions(4*n-3:4*n) = {value, [quoted ' IS NULL'], kind, stored};
end
rows = fetch(db, ['SELECT ' strjoin(expressions, ',') ' FROM "' ...
    table_name '" ORDER BY "id"']);
if istable(rows), rows = table2cell(rows); end
values = cell(size(rows, 1), numel(names));
for n = 1:numel(names)
    for j = 1:size(rows, 1)
        kind = char(string(rows{j, 4*n-1}));
        is_null = logical(rows{j, 4*n-2});
        if strcmp(kind, 'blob')
            values{j, n} = uint8([]);
        elseif is_text(n)
            % An empty text comes back as a missing value, like a null
            text = string(rows{j, 4*n-3});
            if is_null || ismissing(text), values{j, n} = '';
            else, values{j, n} = char(text);
            end
        elseif is_null
            values{j, n} = NaN;
        elseif strcmp(kind, 'text')
            % Text in a number column, converted when it is a number
            text = string(rows{j, 4*n});
            values{j, n} = str2double(text);
            if ismissing(text), text = ""; end
            if isnan(values{j, n}), values{j, n} = char(text); end
        else
            values{j, n} = double(rows{j, 4*n-3});
        end
    end
end
end

function row = parent_record(records, parent, name)
match = cellfun(@(r) numeric(r.parentId) == parent, records);
if sum(match) ~= 1
    fail('ParentRecord', [name ' must have one row for each parentId.']);
end
row = records{find(match, 1)};
end

function require_columns(available, required, name)
for k = 1:numel(required)
    if ~any(strcmp(available, required{k}))
        fail('MissingColumn', [name '.' required{k} ' is missing.']);
    end
end
end

function value = logical_field(raw, label)
value = numeric(raw, label);
if ~ismember(value, [0 1]), fail('InvalidFlag', label); end
value = logical(value);
end

function value = numeric(raw, label)
% Finite number of a required database field, refused with its name when it...
%     ...is null, missing or not a finite number
if nargin < 2, label = 'a database field'; end
value = optional_number(raw, label);
if isnan(value)
    fail('InvalidNumber', ['Expected a finite number in ' label '.']);
end
end

function value = optional_number(raw, label)
% Number of an optional database field. The decoders turn a null and an...
%     ...empty csv cell into a real NaN, the missing value, given back as...
%     ...NaN. Anything else must be a finite real number. Text, empty or...
%     ...not, that does not convert, binary storage, a complex value or an...
%     ...infinity is refused with its name
if nargin < 2, label = 'a database field'; end
if isnumeric(raw) && isscalar(raw) && isreal(raw) && isnan(raw)
    value = NaN;
    return
end
value = NaN(2, 1);
if isnumeric(raw) && isscalar(raw)
    value = double(raw);
elseif ischar(raw) || (isstring(raw) && isscalar(raw))
    value = str2double(string(raw));
end
if ~isscalar(value) || ~isreal(value) || ~isfinite(value)
    fail('InvalidNumber', [label ' holds a value that is not a finite number.']);
end
end

function data = put_value(data, entry, raw, table_name)
% Scan value of one mapped field, entry holding the record name, the scan...
%     ...name, the scale and whether the value is required
label = [table_name '.' entry{1}];
if entry{4}
    data.(entry{2}) = numeric(raw, label) * entry{3};
else
    value = optional_number(raw, label);
    if isfinite(value), data.(entry{2}) = value * entry{3}; end
end
end

function value = series(raw, label)
% Counts or dead times as a column, an empty text giving an empty column
if ~(ischar(raw) || (isstring(raw) && isscalar(raw)))
    fail('UndocumentedBlob', [label ' binary representation is undocumented.']);
end
text = strtrim(char(raw));
if isempty(text)
    value = zeros(0, 1);
    return
end
if isempty(regexp(text, '^\d+(\s*,\s*\d+)*\s*,?$', 'once'))
    fail('UndocumentedBlob', ...
        [label ' must be a comma-separated nonnegative integer list.']);
end
if text(end) == ','
    text = strtrim(text(1:end-1));
end
value = str2double(strsplit(text, ','))';
if any(~isfinite(value) | value > flintmax)
    fail('InvalidCounts', [label ' exceeds exact integer representation.']);
end
end

function fail(reason, message)
error(['sootMosaic:READ_SMPS_DB:' reason], '%s', message);
end

function value = particle_polarity(hv)
switch lower(hv)
    case 'negative'
        value = 'positive';
    case 'positive'
        value = 'negative';
    otherwise
        fail('InvalidPolarity', ...
            'Recorded voltage polarity must be positive or negative.');
end
end
