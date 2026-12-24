function [data, flags, links] = prepare_scan(scan)
% "prepare_scan" supplies instrument stand-ins from one reader scan.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     scan: Raw database scan or exported scan in recorded units
% Outputs:
%     data: Per-scan configuration values without raw counts or timestamps...
%         ...for a database scan
%     flags: Sources of the nozzle and substituted state values
%     links: Scan fields linked to another field of the same record
% ----------------------------------------------------------------------- %
data = scan.data;
flags = {};
raw = strcmp(scan.source_kind, 'smps_database');
if raw
    data.scan = rmfield(data.scan, intersect(fieldnames(data.scan), ...
        {'counts', 'timestamp'}));
    % Reading the impactor nozzle from the device record (cm)
    token = regexp(scan.device.impactorModel, ...
        '^\s*([0-9]+(?:\.[0-9]+)?)\s+cm(?:\s+cm)?\s*$', 'tokens', 'once');
    if ~isempty(token)
        data.instruments.impactor_nozzle_cm = str2double(token{1});
        flags = {'impactor_nozzle_cm from the impactor model of the device record'};
    end
end
% Using the sheath gas state for the AAC and closing the sheath flow loop
links = struct();
s = data.scan;
pairs = {'aac_temperature_deg_c', 'dma_temperature_deg_c'; ...
    'aac_pressure_kpa', 'dma_pressure_kpa'; ...
    'dma_excess_flow_lpm', 'dma_sheath_flow_lpm'};
for k = 1:size(pairs, 1)
    if ~isfield(s, pairs{k, 1}) && isfield(s, pairs{k, 2})
        s.(pairs{k, 1}) = s.(pairs{k, 2});
        flags{end+1} = [pairs{k, 1} ' from ' pairs{k, 2}]; %#ok<AGROW>
        links.(pairs{k, 1}) = pairs{k, 2};
    end
end
data.scan = s;
if (~isfield(data, 'instruments') || ...
        ~isfield(data.instruments, 'impactor_flow_lpm')) && ...
        isfield(s, 'dma_aerosol_flow_lpm')
    data.instruments.impactor_flow_lpm = s.dma_aerosol_flow_lpm;
    flags{end+1} = 'impactor_flow_lpm from dma_aerosol_flow_lpm';
end
if raw && ~isfield(data.scan, 'neutralizer_on')
    data.scan.neutralizer_on = scan.neutralizer_xray;
    flags{end+1} = 'neutralizer_on from the x-ray flag of the record';
end
end
