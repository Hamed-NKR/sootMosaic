function report = TEST_INV_DB_RECORDS()
% "TEST_INV_DB_RECORDS" checks database records and live-time exposure.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     report: One structure per case with name and pass fields. Fixtures...
%         ...are synthetic CSV tables under tempname and are removed on...
%         ...exit. Any failed case raises sootMosaic:QA:InvDbRecordsFailed
% ----------------------------------------------------------------------- %
% Method: SMPS software manual (2019, version 11, pp. 4-7, 4-9, A-1, D-1 and...
%     ...D-2); SMPS 3789 counter manual, live-time correction (p. 5-2).

folder = tempname;
[ok, message] = mkdir(folder);
if ~ok, error('sootMosaic:QA:InvDbRecordsFailed', '%s', message); end
cleanup = onCleanup(@() rmdir(folder, 's'));
config_file = fullfile(fileparts(fileparts(mfilename('fullpath'))), ...
    'config', 'main_inv', 'main_inv_config.example.json');
cfg = UTILS.LOAD_MAIN_INV_CONFIG(config_file, ...
    struct('scan', struct('counting_flow_lpm', 0.3)));
cfg.inputs.database_reader = 'csv';
cfg.inputs.csv_fallback_dir = folder;
write_fixture(folder);
tests = {@trailing_separator, @incomplete_records, @record_selection, ...
    @selection_keeps_timing, @selection_matches_whole, @detector_mode, ...
    @detector_mode_sources, @live_time_exposure, @dead_time_refusals};
names = {'Trailing separator and unit-specific tUp', ...
    'Empty, short and unequal records to X6', ...
    'Record id selection', 'Selection leaves the timing units unchanged', ...
    'Selected read equals the same records of the whole read', ...
    'Detector mode copied from the run header', ...
    'Detector mode from campaign, data or configuration', ...
    'Live time from microsecond dead time', ...
    'Dead time unit and range refusals'};
pass = false(size(tests));
for k = 1:numel(tests)
    try
        tests{k}();
        pass(k) = true;
    catch err
        fprintf('FAIL %s (%s) %s\n', names{k}, err.identifier, err.message);
    end
    if pass(k), label = 'PASS'; else, label = 'FAIL'; end
    fprintf('%s %s\n', label, names{k});
end
report = struct('name', names(:), 'pass', num2cell(pass(:)));
if ~all(pass)
    error('sootMosaic:QA:InvDbRecordsFailed', '%d cases failed.', sum(~pass));
end

    function trailing_separator()
        r = INV.READ_SMPS_DB('', cfg);
        ids = cellfun(@(s) s.record_id, r.scans);
        check(isequal(ids(:)', [1 2 6]));
        near(r.scans{1}.channels.values, [1; 3; 5; 7]);
        near(r.scans{1}.dead_time.values, [0; 1; 0; 2]);
        near(r.scans{1}.timing_scale_s, 0.001);
        near(r.scans{3}.timing_scale_s, 1);
        near(r.scans{1}.data.scan.count_duration_s, 0.08);
        near(r.scans{3}.data.scan.count_duration_s, 0.08);
        expect(@() INV.READ_SMPS_DB('', with_series(cfg, '1,,3,5')), ...
            'READ_SMPS_DB:UndocumentedBlob');
    end

    function incomplete_records()
        r = INV.READ_SMPS_DB('', cfg);
        check(numel(r.excluded) == 3);
        check(all(startsWith({r.excluded.reason}, 'X6')));
        short = r.excluded([r.excluded.record_id] == 3);
        check(short.counts_length == 2 && short.dead_length == 2);
        check(short.expected_length == 4);
        near(short.counts_partial, [9; 9]);
        near(short.timing_scale_s, 0.001);
        empty = r.excluded([r.excluded.record_id] == 4);
        check(empty.counts_length == 0 && empty.dead_length == 0);
        check(isempty(empty.counts_partial) && empty.expected_length == 4);
        unequal = r.excluded([r.excluded.record_id] == 5);
        check(unequal.counts_length == 3 && unequal.dead_length == 4);
        near(unequal.dead_partial, [0; 1; 0; 2]);
        % The header and run fields of the scan stay available
        s = short.scan.data.scan;
        near([s.dma_sheath_flow_lpm, s.dma_aerosol_flow_lpm, s.delay_s, ...
            s.bin_time_s, s.voltage_low_v, s.voltage_high_v], ...
            [4, 0.6, 0.005, 0.02, 10, 100]);
        check(s.mcc_on && ~s.dlc_on);
        near([s.count_duration_s, s.ramp_start_s, s.ramp_duration_s], ...
            [0.08, 0.02, 0.04]);
        check(strcmp(s.scan_mode, 'wide_range'));
        check(short.scan.run_id == 1 && ~isempty(short.scan.run_header));
        check(any(strcmp(short.scan.flags, 'Incomplete raw record.')));
    end

    function record_selection()
        c = cfg;
        c.inputs.record_ids = [2 6];
        r = INV.READ_SMPS_DB('', c);
        check(numel(r.scans) == 2 && isempty(r.excluded));
        check(isequal(cellfun(@(s) s.record_id, r.scans)', [2 6]));
        c.inputs.record_ids = [4 2];
        r = INV.READ_SMPS_DB('', c);
        check(isscalar(r.scans) && isscalar(r.excluded));
        c.inputs.record_ids = 99;
        expect(@() INV.READ_SMPS_DB('', c), 'READ_SMPS_DB:UnknownRecord');
        c.inputs.record_ids = [2 2];
        expect(@() INV.READ_SMPS_DB('', c), 'READ_SMPS_DB:RecordIds');
    end

    function selection_keeps_timing()
        all_records = INV.READ_SMPS_DB('', cfg);
        full3 = all_records.excluded([all_records.excluded.record_id] == 3);
        full4 = all_records.excluded([all_records.excluded.record_id] == 4);
        for ids = {3, 4, [3 6]}
            c = cfg;
            c.inputs.record_ids = ids{1};
            r = INV.READ_SMPS_DB('', c);
            check(numel(r.excluded) == nnz(ismember(ids{1}, [3 4])));
            for x = r.excluded(:)'
                want = full3;
                if x.record_id == 4, want = full4; end
                check(x.expected_length == 4 && x.timing_scale_s == 0.001);
                near(x.scan.data.scan.count_duration_s, 0.08);
                check(isequaln(x.counts_partial, want.counts_partial));
                check(x.counts_length == want.counts_length);
            end
            if any(ids{1} == 6)
                check(isscalar(r.scans) && r.scans{1}.timing_scale_s == 1);
                near(r.scans{1}.data.scan.count_duration_s, 0.08);
            else
                check(isempty(r.scans));
            end
        end
        % Unreadable records that are not selected do not stop the read
        broken = fullfile(folder, 'broken');
        mkdir(broken);
        write_fixture(broken);
        text = fileread(fullfile(broken, 'CatenaDataRecord.csv'));
        text = strrep(text, '"2,4,6,8","0,0,0,0"', '"2,x,6,8","0,0,0,0"');
        fid = fopen(fullfile(broken, 'CatenaDataRecord.csv'), 'wb');
        fwrite(fid, text, 'char');
        fclose(fid);
        c = cfg;
        c.inputs.csv_fallback_dir = broken;
        c.inputs.record_ids = 3;
        r = INV.READ_SMPS_DB('', c);
        check(isscalar(r.excluded) && r.excluded.expected_length == 4);
        c.inputs.record_ids = [];
        expect(@() INV.READ_SMPS_DB('', c), 'READ_SMPS_DB:UndocumentedBlob');
    end

    function selection_matches_whole()
        % A selected read gives the records of the whole read, whichever...
        %     ...records give the timing units of an incomplete one
        stock = {folder};
        sets = {{1, 3, [3 6], [1 2 3 4 5 6]}};
        % Siblings of the run disagree on the unit, no unit is known
        d = edited('sib_disagree', {2, 'tLow', 0.02; 2, 'tUp', 0.08; ...
            2, 'tHigh', 0.02; 2, 'tDown', 0.04; 3, 'countsData', ''; ...
            3, 'deadTimeData', ''});
        stock{end+1} = d;
        sets{end+1} = {3, 4, [4 5], [3 5 6]};
        % No complete record in the run, the complete records of the...
        %     ...database agree on the unit
        d = edited('db_agree', {1, 'countsData', '1,3'; ...
            1, 'deadTimeData', '0,1'; 2, 'countsData', '2'; ...
            2, 'deadTimeData', '0'});
        stock{end+1} = d;
        sets{end+1} = {1, 3, [1 4], [2 3 5 6]};
        % No complete record in the run, the complete records of the...
        %     ...database disagree on the unit
        d = edited('db_disagree', {1, 'countsData', ''; 1, 'deadTimeData', ''; ...
            2, 'countsData', ''; 2, 'deadTimeData', ''; ...
            3, 'countsData', ''; 3, 'deadTimeData', ''; 5, 'parentId', 2; ...
            5, 'countsData', '1,2,3,4'; 5, 'deadTimeData', '0,1,0,2'});
        stock{end+1} = d;
        sets{end+1} = {1, 3, [2 4], [1 2 3 4 5 6]};
        for j = 1:numel(stock)
            whole = INV.READ_SMPS_DB('', with_dir(cfg, stock{j}));
            for ids = sets{j}
                c = with_dir(cfg, stock{j});
                c.inputs.record_ids = ids{1};
                r = INV.READ_SMPS_DB('', c);
                check(same_records(whole, r, ids{1}));
            end
        end
        % An unreadable record of another run, or one without a readable...
        %     ...run, does not stop a read of the others
        whole = INV.READ_SMPS_DB('', cfg);
        for d = {edited('other_run', {6, 'countsData', '2,x'}), ...
                edited('no_run', {6, 'parentId', 'x'})}
            for ids = {3, [3 4], [1 2 5]}
                c = with_dir(cfg, d{1});
                c.inputs.record_ids = ids{1};
                check(same_records(whole, INV.READ_SMPS_DB('', c), ids{1}));
            end
        end
        % A selected record that cannot be read stops the read
        c = with_dir(cfg, edited('selected_broken', {2, 'countsData', '2,x'}));
        for ids = {2, [3 2], [1 2 3 4 5 6], []}
            c.inputs.record_ids = ids{1};
            expect(@() INV.READ_SMPS_DB('', c), 'READ_SMPS_DB:UndocumentedBlob');
        end
        % Of two selected records that cannot be read, the one earlier in...
        %     ...the database stops the read, whatever the order of the ids
        c = with_dir(cfg, edited('two_broken', {2, 'countsData', '2,x'; ...
            4, 'deadTimeData', '0,x'}));
        for ids = {[2 4], [4 2]}
            c.inputs.record_ids = ids{1};
            expect(@() INV.READ_SMPS_DB('', c), ...
                'READ_SMPS_DB:UndocumentedBlob', 'countsData');
        end
        % A record that cannot be read is reported before a refusal of an...
        %     ...earlier selected record
        c = with_dir(cfg, edited('refusal_first', {1, 'timeDelayAdjustment', ...
            0.1; 2, 'countsData', '2,x'}));
        c.inputs.record_ids = [1 2];
        expect(@() INV.READ_SMPS_DB('', c), ...
            'READ_SMPS_DB:UndocumentedBlob', 'countsData');
        c.inputs.record_ids = 1;
        expect(@() INV.READ_SMPS_DB('', c), 'READ_SMPS_DB:DelayAdjustment');
    end

    function out = edited(name, edits)
        out = fullfile(folder, name);
        mkdir(out);
        write_fixture(out, '1,3,5,7,', edits);
    end

    function detector_mode()
        r = INV.READ_SMPS_DB('', cfg);
        check(strcmp(r.scans{1}.data.scan.cpc_detector_mode, '2nm'));
        check(strcmp(r.scans{3}.data.scan.cpc_detector_mode, '7nm'));
        check(strcmp(r.excluded(1).scan.data.scan.cpc_detector_mode, '2nm'));
        c = cfg;
        c.inputs.csv_fallback_dir = no_mode_fixture();
        q = INV.READ_SMPS_DB('', c);
        check(~isfield(q.scans{1}.data.scan, 'cpc_detector_mode'));
        resolved = UTILS.LOAD_MAIN_INV_CONFIG(config_file, r.scans{3}.data);
        check(strcmp(resolved.scan.cpc_detector_mode, '7nm'));
    end

    function detector_mode_sources()
        r = INV.READ_SMPS_DB('', cfg);
        data = r.scans{1}.data;
        none = rmfield(data.scan, 'cpc_detector_mode');
        campaign = struct('values', struct('scan', struct( ...
            'cpc_detector_mode', 'Seven nm')), 'reasons', struct('scan', ...
            struct('cpc_detector_mode', 'Synthetic campaign record')));
        % Database text is kept exactly
        d = struct('scan', struct('cpc_detector_mode', ' 2nm-X '));
        resolved = UTILS.LOAD_MAIN_INV_CONFIG(config_file, d);
        check(strcmp(resolved.scan.cpc_detector_mode, ' 2nm-X '));
        % Campaign fallback when the database holds no mode
        resolved = UTILS.LOAD_MAIN_INV_CONFIG(config_file, ...
            struct('scan', none), campaign);
        check(strcmp(resolved.scan.cpc_detector_mode, 'Seven nm'));
        % The campaign record ranks first, then the database, then the file
        old = warning('off', 'all');
        restore = onCleanup(@() warning(old));
        resolved = UTILS.LOAD_MAIN_INV_CONFIG(config_file, data, campaign);
        check(strcmp(resolved.scan.cpc_detector_mode, 'Seven nm'));
        overlay = fullfile(folder, 'overlay_mode.json');
        fid = fopen(overlay, 'wb');
        fwrite(fid, jsonencode(struct('extends', config_file, 'scan', ...
            struct('cpc_detector_mode', 'File mode'))), 'char');
        fclose(fid);
        resolved = UTILS.LOAD_MAIN_INV_CONFIG(overlay, struct('scan', none));
        check(strcmp(resolved.scan.cpc_detector_mode, 'File mode'));
        resolved = UTILS.LOAD_MAIN_INV_CONFIG(overlay, data);
        check(strcmp(resolved.scan.cpc_detector_mode, '2nm'));
        % Unresolved when no source gives a mode
        resolved = UTILS.LOAD_MAIN_INV_CONFIG(config_file, struct('scan', none));
        check(isempty(resolved.scan.cpc_detector_mode));
    end

    function live_time_exposure()
        r = INV.READ_SMPS_DB('', cfg);
        scan = r.scans{1};
        c = UTILS.LOAD_MAIN_INV_CONFIG(config_file, scan.data);
        c.mode = 'smps_1d';
        c.smps_1d.route = 'A';
        c.scan.dilution_factor = 20;
        % The scan of 80 ms is shorter than any column transit or mixing...
        %     ...time, so its bins take the commanded voltage without mixing...
        %     ...and without delay, and all four stay in the observation
        c.dma_scan.model = 'static';
        c.dma_scan.split_length_cm = [];
        c.dma_scan.tee_length_cm = [];
        c.scan_response.enabled = false;
        scan.data.scan.delay_s = 0;
        nominal = INV.OBSERVATION(scan, c);
        check(nominal.provisional && ~nominal.dead_time.used_in_exposure);
        near(nominal.sample_volume_cm3, 0.005*ones(4, 1));
        c.observation.dead_time_unit = 'microsecond';
        o = INV.OBSERVATION(scan, c);
        live = 0.02 - [0; 1; 0; 2]*1e-6;
        near(o.live_time_s, live);
        near(o.sample_volume_cm3, 0.3*1000/60*live/20);
        near(o.raw_concentration_cm3_inv, o.values./o.sample_volume_cm3);
        check(~o.provisional && o.dead_time.used_in_exposure);
        check(strcmp(o.dead_time.unit, 'microsecond'));
        check(~any(startsWith(o.flags, 'Provisional exposure')));
        near(o.bin_time_s, 0.02);
        % The volume equals flow times live time over dilution at each bin
        near(o.sample_volume_cm3(1)/nominal.sample_volume_cm3(1), 1);
        near(o.sample_volume_cm3(4)/nominal.sample_volume_cm3(4), ...
            (0.02-2e-6)/0.02);
    end

    function dead_time_refusals()
        r = INV.READ_SMPS_DB('', cfg);
        scan = r.scans{1};
        c = UTILS.LOAD_MAIN_INV_CONFIG(config_file, scan.data);
        c.mode = 'smps_1d';
        c.smps_1d.route = 'A';
        c.scan.dilution_factor = 20;
        % The scan of 80 ms is shorter than any column transit or mixing...
        %     ...time, so its bins take the commanded voltage without mixing...
        %     ...and without delay, and all four stay in the observation
        c.dma_scan.model = 'static';
        c.dma_scan.split_length_cm = [];
        c.dma_scan.tee_length_cm = [];
        c.scan_response.enabled = false;
        scan.data.scan.delay_s = 0;
        c.observation.dead_time_unit = 'microsecond';
        late = scan;
        late.dead_time.values(2) = 20000;
        expect(@() INV.OBSERVATION(late, c), 'OBSERVATION:DeadTimeRange');
        negative = scan;
        negative.dead_time.values(2) = -1;
        expect(@() INV.OBSERVATION(negative, c), 'OBSERVATION:DeadTime');
        short = scan;
        short.dead_time.values = short.dead_time.values(1:3);
        expect(@() INV.OBSERVATION(short, c), 'OBSERVATION:DeadTime');
        c.observation.dead_time_unit = 'seconds';
        expect(@() INV.OBSERVATION(scan, c), 'OBSERVATION:DeadTimeUnit');
    end

    function folder_out = no_mode_fixture()
        folder_out = fullfile(folder, 'no_mode');
        mkdir(folder_out);
        write_fixture(folder_out);
        text = fileread(fullfile(folder_out, 'CatenaHeaderRecord.csv'));
        text = strrep(text, ',waterCpcDetMode', ',other');
        text = strrep(text, ',"2nm"', ',""');
        text = strrep(text, ',"7nm"', ',""');
        fid = fopen(fullfile(folder_out, 'CatenaHeaderRecord.csv'), 'wb');
        fwrite(fid, text, 'char');
        fclose(fid);
    end

    function c = with_series(c, text)
        fixture = fullfile(folder, 'variant');
        mkdir(fixture);
        write_fixture(fixture, text);
        c.inputs.csv_fallback_dir = fixture;
    end
end

function write_fixture(folder, first_counts, edits)
% Three synthetic tables. Records 1 to 5 belong to run 1 with tUp in ms,...
    % ...record 6 belongs to run 2 with tUp in seconds
if nargin < 2, first_counts = '1,3,5,7,'; end
if nargin < 3, edits = cell(0, 3); end
data_names = {'id', 'timestamp', 'dataIndex', 'parentId', 'tLow', 'tUp', ...
    'tHigh', 'tDown', 'vLow', 'vHigh', 'purgeTime', 'samplesPerSecond', ...
    'sheathFlow', 'aerosolFlow', 'gasTemperature', 'gasPressure', ...
    'gasViscosity', 'meanFreePath', 'timeDelay', 'lowerSize', 'upperSize', ...
    'countsData', 'deadTimeData', 'timeDelayAdjustment', 'd50', 'isValid', ...
    'neutralizerXray', 'detectorInletFlow', 'hvPolarity', 'dilution', ...
    'name', 'description', 'aerosolRH', 'aerosolTemp', ...
    'Detector Counting Flow (L/min)', 'wideRangeScanMode'};
base = {1, '2024-03-01T12:00:00.000Z', 1, 1, 20, 80, 20, 40, 10, 100, ...
    9, 50, 4, 0.6, 24, 99, 1.9e-5, 7e-8, 0.005, 10, 1000, ...
    '1,3,5,7,', '0,1,0,2,', 0, 900, 1, 1, 0.9, 'Negative', 2, ...
    '', '', '', '', 0.3, 1};
rows = repmat({base}, 6, 1);
counts = {first_counts, '2,4,6,8', '9,9', '', '1,2,3', '2,4,6,8'};
dead = {'0,1,0,2,', '0,0,0,0', '0,0', '', '0,1,0,2', '0,0,0,0'};
for k = 1:6
    rows{k}{1} = k;
    rows{k}{3} = k;
    rows{k}{2} = sprintf('2024-03-01T12:00:%02d.000Z', k);
    rows{k}{22} = counts{k};
    rows{k}{23} = dead{k};
end
rows{6}{4} = 2;
for j = [5, 6, 7, 8]
    rows{6}{j} = rows{6}{j}/1000;
end
head_names = {'id', 'parentId', 'multiChargeCorrection', ...
    'diffusionLossCorrection', 'refGasTemperature', 'refGasPressure', ...
    'refGasViscosity', 'refMeanFreePath', 'sutherlandConstant', ...
    'tubeLength', 'tubeDiameter', 'dmaInnerRadius', 'dmaOuterRadius', ...
    'dmaLength', 'waterCpcDetMode'};
head = {{11, 1, 1, 0, 290, 100, 1.8e-5, 6e-8, 110, 30, 0.5, 0, 0, 0, '2nm'}; ...
    {12, 2, 0, 1, 290, 100, 1.8e-5, 6e-8, 110, 30, 0.5, 0, 0, 0, '7nm'}};
device_names = {'id', 'parentId', 'model', 'dmaModel', 'cpcModel', ...
    'neutralizerModel', 'impactorModel'};
device = {{1, 1, '3082', '3081', '3789', '3088', ''}; ...
    {2, 2, '3082', '3081', '3789', '3088', ''}};
% Values replaced after the rows are built, as record id, column and value
for e = 1:size(edits, 1)
    rows{edits{e, 1}}{strcmp(data_names, edits{e, 2})} = edits{e, 3};
end
write_table(fullfile(folder, 'CatenaDataRecord.csv'), data_names, rows);
write_table(fullfile(folder, 'CatenaHeaderRecord.csv'), head_names, head);
write_table(fullfile(folder, 'CatenaDeviceRecord.csv'), device_names, device);
end

function write_table(file, names, rows)
lines = cell(numel(rows)+1, 1);
lines{1} = strjoin(names, ',');
for r = 1:numel(rows)
    values = cell(size(names));
    for j = 1:numel(names)
        value = rows{r}{j};
        if isnumeric(value)
            if isnan(value), value = ''; else, value = sprintf('%.17g', value); end
        end
        values{j} = ['"' strrep(value, '"', '""') '"'];
    end
    lines{r+1} = strjoin(values, ',');
end
fid = fopen(file, 'wb');
closer = onCleanup(@() fclose(fid));
fwrite(fid, [strjoin(lines, newline) newline], 'char');
end

function c = with_dir(c, folder)
c.inputs.csv_fallback_dir = folder;
end

function same = same_records(whole, part, ids)
% The records of a selected read against the same ids in the whole read
scan_ids = cellfun(@(s) s.record_id, whole.scans);
a = whole.scans(ismember(scan_ids, ids));
b = part.scans;
x = whole.excluded(ismember([whole.excluded.record_id], ids));
y = part.excluded;
same = numel(a) == numel(b) && numel(x) == numel(y) && ...
    (isempty(a) || isequaln(a(:), b(:))) && ...
    (isempty(x) || isequaln(x(:), y(:)));
end

function near(actual, expected)
check(isequal(size(actual), size(expected)) && ...
    all(abs(actual(:)-expected(:)) <= 1e-12*max(1, abs(expected(:)))));
end

function expect(fun, identifier, text)
caught = false;
try
    fun();
catch err
    caught = strcmp(err.identifier, ['sootMosaic:' identifier]);
    if nargin > 2, caught = caught && contains(err.message, text); end
end
check(caught);
end

function check(condition)
if ~isscalar(condition) || ~condition
    error('sootMosaic:QA:InvDbRecordsFailed', 'A check failed.');
end
end
