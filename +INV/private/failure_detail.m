function row = failure_detail(err, stage, key)
% "failure_detail" records a fixed failure reason and its in-memory message.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     err: Caught failure with an identifier and message
%     stage: Reading or fitting stage
%     key: Scan or sweep key, empty for a database batch
% Outputs:
%     row: Stage, key, fixed reason and full message. Exports omit message
% ----------------------------------------------------------------------- %
reason = 'scan_unreadable';
switch stage
    case {'database_batch', 'database_scan', 'database_index'}
        reason = 'database_unreadable';
        if endsWith(err.identifier, {':Record', ':UnknownRecord'})
            reason = 'record_missing';
        end
    case 'bracket'
        reason = 'bracket_mismatch';
    case 'smooth'
        reason = 'smooth_failed';
end
row = struct('stage', stage, 'scan_key', key, 'reason', reason, ...
    'message', err.message);
end
