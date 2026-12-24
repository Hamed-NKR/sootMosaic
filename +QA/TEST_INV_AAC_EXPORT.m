function report = TEST_INV_AAC_EXPORT()
% "TEST_INV_AAC_EXPORT" checks export layouts and explicit scan days.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     report: Case names and pass flags for synthetic input files
% ----------------------------------------------------------------------- %

folder = tempname;
[ok, message] = mkdir(folder);
if ~ok, error('sootMosaic:QA:InvAACExportFailed', '%s', message); end
cleanup = onCleanup(@() rmdir(folder, 's'));
reference_file = fullfile(folder, 'aac_tab_lf_test.txt');
files = {fullfile(folder, 'aac_comma_cr_test.csv'), ...
    fullfile(folder, 'aac_tab_cr_test.txt'), ...
    fullfile(folder, 'aac_comma_crlf_test.csv')};
partial_file = fullfile(folder, 'total_mass_aac_test.txt');
aac_fixture(reference_file, 'tab_lf');
aac_fixture(files{1}, 'comma_cr');
aac_fixture(files{2}, 'tab_cr');
aac_fixture(files{3}, 'comma_crlf');
aac_fixture(partial_file, 'partial');
report = struct('name', {}, 'pass', {});
reference = INV.READ_AAC(reference_file);
record('shared tab header', numel(reference.scans) == 4);
bytes = fixture_bytes(reference_file);
record('LF bytes without byte-order mark', ...
    any(bytes == 10) && ~any(bytes == 13) && bytes(1) == double('A'));
for k = 1:numel(files)
    bytes = fixture_bytes(files{k});
    if k < 3
        record(sprintf('CR bytes and byte-order mark %d', k), ...
            any(bytes == 13) && ~any(bytes == 10) && ...
            isequal(bytes(1:3), uint8([239 187 191])));
    else
        cr = find(bytes == 13);
        lf = find(bytes == 10);
        record('CRLF bytes without byte-order mark', ...
            ~isempty(cr) && isequal(cr+1, lf) && bytes(1) == double('A'));
    end
    data = INV.READ_AAC(files{k});
    record(['four scans ' files{k}], numel(data.scans) == 4);
    for j = 1:4
        a = reference.scans{j};
        b = data.scans{j};
        same = {'channels', 'corrected_spectrum', 'spectra', ...
            'conditions', 'counter_cm3_inv', 'time_s', 'row_spacing_s', ...
            'readings_per_row', 'scan_constant_s', 'speed_limits_rad_s', ...
            'window_nm', 'sampling_period_s', 'delay_s', 'lag_warning'};
        equal = all(cellfun(@(key) isequaln(a.(key), b.(key)), same));
        record(sprintf('numeric fields %d %d', k, j), equal);
        day = '2006-01-01';
        if j == 4, day = '2006-01-02'; end
        stamp = datetime([day sprintf(' 12:%02d:00', j)], ...
            'InputFormat', 'yyyy-MM-dd HH:mm:ss');
        record(sprintf('scan header %d %d', k, j), ...
            b.timestamp == stamp && strcmp(b.recorded_header_date, day) && ...
            abs(b.data.scan.aac_sample_flow_lpm-(0.6+j/10)) < 1e-14);
        record(sprintf('known spectrum %d %d', k, j), ...
            isequal(b.channels.diameter_nm, [100; 200; 300]) && ...
            isequal(b.channels.values, j*[10; 20; 30]) && ...
            isequal(b.corrected_spectrum.values, j*[100; 200; 300]));
    end
end
record('tab decimal commas', ...
    reference.scans{1}.sampling_period_s == 0.7 && ...
    isequal(reference.scans{1}.time_s, [0.7; 2.8; 4.9]));
summary_file = fullfile(folder, 'aac_summary_cr_test.txt');
aac_fixture(summary_file, 'summary_cr');
summary = INV.READ_AAC(summary_file, true);
kept = cellfun(@(s) ~any(strcmp(s.flags, 'aac_block_failed')), summary.scans);
record('summary after each scan keeps the file header', ...
    numel(summary.scans) == 4 && all(kept) && ...
    all(cellfun(@(s) s.data.scan.aac_sample_flow_lpm == 0.7 && ...
    s.timestamp == reference.scans{1}.timestamp, summary.scans)));
record('summary layout keeps measured values', all(arrayfun(@(j) ...
    isequaln(summary.scans{j}.channels, reference.scans{j}.channels) && ...
    isequaln(summary.scans{j}.corrected_spectrum, ...
    reference.scans{j}.corrected_spectrum), 1:4)));

path = fullfile(folder, 'total_mass_aac_config_test.json');
root = fileparts(fileparts(mfilename('fullpath')));
raw = struct('extends', fullfile(root, 'config', 'main_inv', ...
    'main_inv_config.example.json'));
raw.total_mass.aerodynamic = {struct('condition_id', 'low', ...
    'file', files{1}, 'expected_scans', 4, 'recorded_day', '2025-02-08'), ...
    struct('condition_id', 'high', 'file', reference_file, ...
    'expected_scans', 4)};
write_config(path, raw);
cfg = UTILS.LOAD_MAIN_INV_CONFIG(path);
entries = cfg.total_mass.aerodynamic;
if isstruct(entries), entries = num2cell(entries); end
record('registered export day', ...
    strcmp(entries{1}.recorded_day, '2025-02-08'));
options = struct('PeakResult', struct('mass_sweeps', struct([]), ...
    'files', {{}}), 'Mobility', []);
result = main_total_mass(path, [], options);
low = result.aerodynamic(strcmp({result.aerodynamic.condition}, 'low'));
high = result.aerodynamic(strcmp({result.aerodynamic.condition}, 'high'));
record('configured day on every scan', numel(low) == 4 && ...
    all(strcmp({low.day}, '2025-02-08')) && all([low.in_total_1]) && ...
    ~any([low.missing_1]));
record('header days retained', isequal({low.recorded_header_date}, ...
    {'2006-01-01', '2006-01-01', '2006-01-01', '2006-01-02'}));
record('header mismatch flags', all(arrayfun(@(r) ...
    any(strcmp(r.flags, 'aac_header_date_mismatch')), low)));
record('absent day uses header and retains scans', numel(high) == 4 && ...
    all(strcmp({high.day}, '2006-01-01')) && ~any([high.in_total_1]) && ...
    ~any([high.missing_1]) && all(arrayfun(@(r) ...
    ~any(strcmp(r.flags, 'aac_header_date_mismatch')), high)));
for j = 1:4
    record(sprintf('retained measured values %d', j), ...
        isequal(low(j).values, j*[100; 200; 300]) && ...
        isequal(high(j).values, low(j).values));
end
raw.total_mass.aac_spectrum = 'uncorrected';
write_config(path, raw);
named = main_total_mass(path, [], options);
named = named.aerodynamic(strcmp({named.aerodynamic.condition}, 'low'));
record('uncorrected column read when it is named', numel(named) == 4 && ...
    all(arrayfun(@(j) isequal(named(j).values, j*[10; 20; 30]), 1:4)));
raw.total_mass = rmfield(raw.total_mass, 'aac_spectrum');
write_config(path, raw);

entry = entries{1};
entry.recorded_day = '';
empty_day = main_total_mass(path, entry, options);
rows = empty_day.aerodynamic;
record('empty day uses each header', ...
    isequal({rows.day}, {rows.recorded_header_date}) && ...
    ~any([rows.in_total_1]) && ~any([rows.missing_1]));
entry.recorded_day = '2006-01-01';
matching = main_total_mass(path, entry, options);
rows = matching.aerodynamic;
record('matching header has no mismatch flag', ...
    ~any(strcmp(rows(1).flags, 'aac_header_date_mismatch')) && ...
    any(strcmp(rows(4).flags, 'aac_header_date_mismatch')));
record('outside day retains all values', numel(rows) == 4 && ...
    ~any([rows.in_total_1]) && ~any([rows.missing_1]) && ...
    isequal(vertcat(rows.values), vertcat(low.values)));

entry.file = partial_file;
entry.condition_id = 'high';
entry.expected_scans = 3;
entry.recorded_day = '2025-02-06';
partial = main_total_mass(path, entry, options);
record('failed block keeps supplied day', ...
    numel(partial.aerodynamic) == 3 && ...
    all(strcmp({partial.aerodynamic.day}, '2025-02-06')) && ...
    all([partial.aerodynamic.in_total_1]) && ...
    strcmp(partial.aerodynamic(2).recorded_header_date, '2025-02-08') && ...
    partial.aerodynamic(2).missing_1);
for value = {'2025-02-30', '2025-2-8', 'not a day', 20250208}
    entry.recorded_day = value{1};
    failed = false;
    try
        main_total_mass(path, entry, options);
    catch err
        failed = strcmp(err.identifier, 'sootMosaic:MassInputs:RecordedDay');
    end
    record('invalid configured day', failed);
end

if ~all([report.pass])
    error('sootMosaic:QA:InvAACExportFailed', ...
        '%d of %d cases failed.', nnz(~[report.pass]), numel(report));
end

    function record(name, pass)
        report(end+1) = struct('name', name, 'pass', pass);
    end
end

function bytes = fixture_bytes(file)
% "fixture_bytes" reads the stored separators and byte-order mark.
% ----------------------------------------------------------------------- %
fid = fopen(file, 'rb');
if fid < 0
    error('sootMosaic:QA:InvAACExportFailed', 'Fixture unavailable.');
end
closer = onCleanup(@() fclose(fid));
bytes = fread(fid, Inf, '*uint8')';
end

function write_config(file, raw)
% "write_config" writes the synthetic configuration with a final newline.
% ----------------------------------------------------------------------- %
fid = fopen(file, 'wb');
if fid < 0
    error('sootMosaic:QA:InvAACExportFailed', 'Cannot write configuration.');
end
closer = onCleanup(@() fclose(fid));
bytes = unicode2native([jsonencode(raw) char(10)], 'UTF-8');
count = fwrite(fid, bytes, 'uint8');
if count ~= numel(bytes)
    error('sootMosaic:QA:InvAACExportFailed', 'Incomplete configuration write.');
end
end
