function row = failure_detail(err, stage, key, data_only)
% "failure_detail" retains data failures and propagates other errors.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     err: Caught or constructed exception with an identifier and message
%     stage: Reading or fitting stage
%     key: Scan or sweep key, empty for a database batch
%     data_only: Optional true to omit the empty message field
% Outputs:
%     row: Stage, key and fixed reason, with an optional empty message field
% ----------------------------------------------------------------------- %
if nargin < 4, data_only = false; end
% Classify every caller by the same set of data failure identifiers
    groups = {'READ_AAC', {'ReadFile', 'NoScans', 'Format', 'MissingHeader', ...
        'DuplicateHeader', 'RowWidth', 'IncompleteScan', 'ScanIndex', ...
        'Diameter', 'Timestamp', 'TimeOrder', 'MissingColumn', ...
        'InvalidNumber', 'MissingMetadata', 'InvalidMetadata'}; ...
        'READ_SMPS_DB', {'OpenDatabase', 'ReadCsv', 'UnknownRecord', 'Schema', ...
        'MissingColumn', 'DuplicateCountingFlow', ...
        'UnsupportedScanMode', 'DelayAdjustment', 'RampDuration', ...
        'VoltageRange', 'UndocumentedBinLayout', 'SampleRate', 'ScanMode', ...
        'Timestamp', 'MissingField', 'ParentRecord', 'InvalidFlag', ...
        'InvalidNumber', 'UndocumentedBlob', 'InvalidCounts', 'InvalidPolarity', ...
        'IncompleteRecord', 'InvalidRecord'}; ...
        'READ_SMPS', {'ReadFile', 'NoScans', 'MissingHeader', ...
        'DuplicateHeader', 'MissingChannels', 'DuplicateDiameter', ...
        'UnsupportedUnits', 'ShortRow', 'LongRow', 'InvalidChannels', ...
        'InvalidTimestamp', 'ScanIndex', 'DuplicateMetadata', 'InvalidFlag', ...
        'QuotedField', 'InvalidPolarity'}; ...
        'main_peak_tandem', {'Timing'}; ...
        'campaign_steps', {'Export', 'DatabaseMissing', 'Record', 'Brackets'}; ...
        'FILE_SHA256', {'MissingFile', 'OpenFailed'}; ...
        'PEAK_FIT', {'ScanValues', 'Convergence'}; ...
        'OBSERVATION', {'Counts', 'TimingSupport', 'DelayAdjustment', ...
        'DeadTime', 'DeadTimeRange', 'History', 'VoltageRange', 'ScanMode', ...
        'MissingSoftwareEfficiency'}};
    known = false;
    for k = 1:size(groups, 1)
        identifiers = strcat(['sootMosaic:' groups{k, 1} ':'], groups{k, 2});
        known = known || any(strcmp(err.identifier, identifiers));
    end
    if ~known
        if isempty(err.stack)
            throw(err);
        else
            rethrow(err);
        end
    end
reason = 'scan_unreadable';
switch stage
    case {'database_batch', 'database_scan', 'database_index'}
        reason = 'database_unreadable';
        if endsWith(err.identifier, {':Record', ':UnknownRecord'})
            reason = 'record_missing';
        elseif endsWith(err.identifier, ':InvalidRecord')
            reason = 'record_invalid';
        elseif endsWith(err.identifier, ':IncompleteRecord')
            reason = 'record_incomplete';
        end
    case 'bracket'
        reason = 'bracket_mismatch';
    case 'smooth'
        reason = 'smooth_failed';
    case 'aac_block'
        reason = 'aac_block_unreadable';
    case 'aac_file'
        reason = 'aac_file_unreadable';
end
if startsWith(err.identifier, 'sootMosaic:PEAK_FIT:')
    reason = 'mobility_fit_failed';
    if endsWith(err.identifier, ':ScanValues'), reason = 'scan_values_invalid'; end
elseif startsWith(err.identifier, 'sootMosaic:OBSERVATION:')
    reason = 'observation_data_invalid';
end
row = struct('stage', stage, 'scan_key', key, 'reason', reason, ...
    'message', '');
if data_only, row = rmfield(row, 'message'); end
end
