function [live_s, known] = live_exposure(scan, cfg, caller)
% "live_exposure" gives the live time of every raw database bin of a scan.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     scan: Reader scan with channels.values, dead_time.values and...
%         ...data.scan.bin_time_s (s)
%     cfg: Resolved configuration, observation.dead_time_unit is read
%     caller: Function name used in the error identifiers
% Outputs:
%     live_s: Live time of each bin, shaped as the counts (s)
%     known: True when the dead-time unit is declared. With the unit...
%         ...unknown the live time is the nominal bin time, an upper bound...
%         ...of the true live time
% ----------------------------------------------------------------------- %
% Method: SMPS 3789 counter manual, live-time correction (p. 5-2), the...
%     ...live time of a bin is its bin time less its dead time.

counts = scan.channels.values;
dt = scan.data.scan.bin_time_s;
if ~isnumeric(dt) || ~isscalar(dt) || ~isfinite(dt) || dt <= 0
    error(['sootMosaic:' caller ':PositiveValue'], ...
        'Expected a positive bin time.');
end
% Declared unit of the dead time, unknown when the configuration gives none
unit = 'unknown';
if isfield(cfg, 'observation') && isfield(cfg.observation, 'dead_time_unit')
    unit = cfg.observation.dead_time_unit;
end
known = strcmp(unit, 'microsecond');
live_s = repmat(dt, size(counts));
if known
    % Live time is the bin time less the recorded dead time (s)
    d = scan.dead_time.values(:);
    if numel(d) ~= numel(counts) || any(~isfinite(d) | d < 0)
        error(['sootMosaic:' caller ':DeadTime'], ...
            'Require one nonnegative dead time per bin.');
    end
    if any(d*1e-6 >= dt)
        error(['sootMosaic:' caller ':DeadTimeRange'], ...
            'A dead time at or above the bin time leaves no live time.');
    end
    live_s = reshape(dt-d*1e-6, size(counts));
elseif ~strcmp(unit, 'unknown')
    error(['sootMosaic:' caller ':DeadTimeUnit'], ...
        'Expected unknown or microsecond.');
end
end
