function r = smooth_scan(o, c)
% "smooth_scan" reads the size of one scan at the highest point of the...
%     ...smooth curve through its counts.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     o: Route A observation of OBSERVATION with its voltage history. No...
%         ...input gives the empty result of a scan that was not read
%     c: Resolved configuration of the scan
% ----------------------------------------------------------------------- %
%
% Outputs:
%     r: Structure with record_counts, every count of the record, counts,...
%         ...those of the rows, omitted_seconds_1 and omitted_counts_1, the...
%         ...seconds of the ramp without a covered voltage history and...
%         ...their counts, size_nm, the highest point of the curve, kept...
%         ...where flag names a reason why it is no peak, flag also...
%         ...no_counts for a record without any count and...
%         ...no_usable_counts for one without counts on usable seconds,...
%         ...strength_1, strength_index_1, strength_count_1 and...
%         ...optimality_1 of PEAK_CURVE, first_channel_nm and...
%         ...last_channel_nm, the diameters of one charge at both ends of...
%         ...the ramp, two_charges_nm, the diameter that has two charges at...
%         ...its end, tail_share_1, the counts in the last tenth of the...
%         ...rows over those in the fullest tenth, dm_nm, the cells,...
%         ...curve_1, the number per cell of ln dm (arbitrary unit), and...
%         ...rows, the time of each row after the start of the ramp (s),...
%         ...its counts, its volume (cm3), its voltages and its response...
%         ...per cell
% ----------------------------------------------------------------------- %
% Method: Counts of whole seconds on the ramp, the time base of OBSERVATION...
%     ...and the response of a classifier with ten charges, Sipkens et al....
%     ...(2020, part I, Eqs. 23 and 28), without losses and counting...
%     ...efficiency. Curve and highest point after Sapkota et al. (2026,...
%     ...Supplement S3) in PEAK_CURVE. Constants are described in...
%     ...config/main_inv/DEFAULTS.md, section 18.

CELLS = 1000;       % cells of the curve
TOP_NM = 2500*(1-1e-9);     % upper end of the cells (nm)
BELOW_DECADES = 0.15;   % lower end below the first channel (decades)

r = struct('record_counts', NaN, 'counts', NaN, 'omitted_seconds_1', NaN, ...
    'omitted_counts_1', NaN, 'size_nm', NaN, 'flag', 'scan_failed', ...
    'strength_1', NaN, 'strength_index_1', NaN, 'strength_count_1', NaN, ...
    'optimality_1', NaN, 'first_channel_nm', NaN, 'last_channel_nm', NaN, ...
    'two_charges_nm', NaN, 'tail_share_1', NaN, 'dm_nm', [], 'curve_1', [], ...
    'rows', []);
if nargin == 0, return; end
if ~isfield(o, 'history') || ~isfield(o, 'transit_window_s') || ...
        ~isfield(o, 'record_bins')
    error('sootMosaic:main_peak_tandem:Timing', ...
        'The smooth curve needs the voltage history of every scan.');
end
bins = round(1/o.bin_time_s);
if bins < 1 || abs(bins*o.bin_time_s-1) > 1e-9
    error('sootMosaic:main_peak_tandem:Timing', ...
        'The smooth curve needs a whole number of bins per second.');
end
% Whole record, the bins that the covered history leaves out included
last = o.record_bins(end);
left_out = [];
if isfield(o, 'mask') && isfield(o.mask, 'left_out_counts')
    left_out = o.mask.left_out_counts(:);
    last = o.mask.record_bin_count;
end
held = false(last, 1);
held(o.record_bins) = true;
counts = zeros(last, 1);
counts(held) = o.values(:);
if ~isempty(left_out), counts(~held) = left_out; end
volume = zeros(last, 1);
volume(held) = o.sample_volume_cm3(:);
r.record_counts = sum(counts);
if ~(r.record_counts > 0), r.flag = 'no_counts'; return; end
% Time after the start of the ramp at which the particles of a bin left the...
    % ...classifier, less half the window over which the column averages
h = o.history;
bin_time = o.classifier_time_s(:)-o.transit_window_s/2-h.ramp_start_s;
% Rows of whole seconds of the record whose center lies on the ramp
seconds = floor(last/bins);
by_second = @(v) sum(reshape(v(1:seconds*bins), bins, seconds), 1)';
time = bin_time(1)+((1:seconds)'-0.5)*bins*o.bin_time_s- ...
    (o.record_bins(1)-0.5)*o.bin_time_s;
on_ramp = time >= 0.5 & time <= h.ramp_duration_s-0.5;
usable = on_ramp & by_second(held) == bins;
n = by_second(counts);
r.omitted_seconds_1 = nnz(on_ramp & ~usable);
r.omitted_counts_1 = sum(n(on_ramp & ~usable));
r.counts = sum(n(usable));
if ~(r.counts > 0), r.flag = 'no_usable_counts'; return; end
first = time(find(on_ramp, 1));
time = time(usable);
n = n(usable);
volume = by_second(volume);
volume = volume(usable);

% Cells from below the first diameter of the ramp, whose voltage is that of the...
    % ...command since no used bin has to cover it
s = c.si.scan;
state = {s.dma_temperature_deg_c, s.dma_pressure_kpa, c};
diameter = @(v, q) 1e9*INV.DM_FROM_Z(classified(v, c), q, state{:});
r.first_channel_nm = diameter(h.voltage_low_v*(h.voltage_high_v/ ...
    h.voltage_low_v)^(first/h.ramp_duration_s), 1);
r.dm_nm = logspace(log10(r.first_channel_nm)-BELOW_DECADES, log10(TOP_NM), CELLS)';
[response, v] = smooth_response(o, c, bin_time, time, r.dm_nm);
r.rows = struct('time_s', time, 'counts', n, 'volume_cm3', volume, ...
    'voltage_v', v, 'response', response);
% Diameters of one and of two charges at the voltage of the last row
r.last_channel_nm = diameter(v(end, ceil(end/2)), 1);
r.two_charges_nm = diameter(v(end, ceil(end/2)), 2);
r.tail_share_1 = tail_share(n);
[x, found] = INV.PEAK_CURVE(volume.*r.rows.response, n);
r.flag = found.flag;
if isempty(x), return; end
r.curve_1 = x;
r.size_nm = r.dm_nm(found.cell);
r.strength_1 = found.strength;
r.strength_index_1 = found.strength_index;
r.strength_count_1 = found.strength_count;
r.optimality_1 = found.optimality_1;
end

function z = classified(v, c)
% Mobility that the classifier passes at the voltage v (m2/(V s))
[~, info] = INV.TFER_DMA(1e-8, v, 1, c, false);
z = info.zstar_m2_v_s;
end

function share = tail_share(n)
% Counts in the last tenth of the rows over those in the fullest tenth. The...
    % ...first tenths hold one row more where the rows do not divide evenly
rows = numel(n);
size_of = floor(rows/10)+((1:10) <= mod(rows, 10));
tenth = repelem(1:10, size_of)';
total = accumarray(tenth, n, [10, 1]);
share = 0;
if any(total), share = total(10)/max(total); end
end
