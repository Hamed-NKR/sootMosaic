function g = split_geometry(dma_scan, scan_data, caller)
% "split_geometry" gives the tube segments of the classifier-to-counter line.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     dma_scan: dma_scan structure of a resolved configuration with...
%         ...split_length_cm, tee_length_cm and split_bore_cm (cm). A...
%         ...missing field counts as empty
%     scan_data: Scan data structure of a reader, with the recorded...
%         ...tube_length_cm (cm). Numeric entries of any class are read as...
%         ...doubles
%     caller: Function name used in the error identifiers
% Outputs:
%     g: Structure with configured and derived (logical), classifier_tee_m,...
%         ...the tube from the classifier outlet to the make-up tee, and...
%         ...tee_counter_m, the tube from the tee to the counter inlet, and...
%         ...bore_m (m), and tube_length_cm, the recorded tube length (cm)....
%         ...With both lengths set the segments are those of the...
%         ...configuration and must sum to the recorded tube length. With...
%         ...tee_length_cm alone the segment before the tee is the recorded...
%         ...tube length less the tee length (derived). With both empty...
%         ...nothing is configured and the recorded delay stays as it is
% ----------------------------------------------------------------------- %
% Method: Plug transit of a tube split at the make-up tee, SMPS software...
%     ...manual (2019, version 11, pp. 4-8 to 4-9). See...
%     ...config/main_inv/DEFAULTS.md, section 5.

% Half the centimetre to which the tube length is entered (cm)
LENGTH_TOLERANCE_CM = 0.5;
g = struct('configured', false, 'derived', false, 'classifier_tee_m', 0, ...
    'tee_counter_m', NaN, 'bore_m', NaN, 'tube_length_cm', NaN);
if ~isstruct(dma_scan), dma_scan = struct(); end
names = {'split_length_cm', 'tee_length_cm', 'split_bore_cm'};
values = {[], [], []};
for k = 1:3
    if isfield(dma_scan, names{k})
        values{k} = dma_scan.(names{k});
    end
end
if isempty(values{1}) && isempty(values{2}), return; end
if isempty(values{2})
    fail(caller, ['Set dma_scan.tee_length_cm, alone or with ' ...
        'dma_scan.split_length_cm. A split length needs both.']);
end
for k = 1:2
    if ~isempty(values{k}) && ~plain_scalar(values{k}, true)
        fail(caller, sprintf(['dma_scan.%s must be a real finite scalar ' ...
            'that is not negative.'], names{k}));
    end
end
if ~plain_scalar(values{3}, false) || ~(values{3} > 0)
    fail(caller, ['The split-flow delay needs dma_scan.split_bore_cm, a ' ...
        'real finite positive scalar.']);
end
% Integer-class entries are read as doubles
values = cellfun(@double, values, 'UniformOutput', false);
if ~isstruct(scan_data) || ~isfield(scan_data, 'tube_length_cm') || ...
        ~plain_scalar(scan_data.tube_length_cm, true)
    fail(caller, ['The split-flow delay needs the recorded tube_length_cm ' ...
        'of the scan, a real finite scalar that is not negative.']);
end
recorded = double(scan_data.tube_length_cm);
derived = isempty(values{1});
if derived
    if recorded < values{2}
        fail(caller, sprintf(['The recorded tube of %g cm is shorter than ' ...
            'dma_scan.tee_length_cm of %g cm.'], recorded, values{2}));
    end
    before = recorded-values{2};
else
    before = values{1};
    total = values{1}+values{2};
    if abs(total-recorded) > LENGTH_TOLERANCE_CM
        fail(caller, sprintf(['The tube segments of dma_scan sum to %g cm, ' ...
            'the recorded tube is %g cm.'], total, recorded));
    end
end
g = struct('configured', true, 'derived', derived, ...
    'classifier_tee_m', before/100, 'tee_counter_m', values{2}/100, ...
    'bore_m', values{3}/100, 'tube_length_cm', recorded);
end

function ok = plain_scalar(value, allow_zero)
% True for a real finite numeric scalar, not negative when allow_zero...
    % ...is set
ok = isnumeric(value) && isreal(value) && isscalar(value) && ...
    isfinite(value) && value >= 0;
if ok && ~allow_zero, ok = value > 0; end
end

function fail(caller, message)
error(['sootMosaic:' caller ':SplitDelay'], '%s', message);
end
