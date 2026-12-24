function [obs, cfg] = OBSERVATION(scan, cfg, correction, draw)
% "OBSERVATION" builds route-specific data and applies dilution once.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     scan: One reader scan, optionally carrying campaign dilution metadata
%     cfg: Resolved per-scan configuration from LOAD_MAIN_INV_CONFIG, or...
%         ...a procedure file for a raw direct mobility scan. A file uses...
%         ...the recorded nozzle and state stand-ins and passes the sample...
%         ...tubes of penetration.tubes for a scan of kind bracket as a...
%         ...campaign record, flagged as from the procedure when it names...
%         ...no campaign table, then selects smps_1d...
%         ...route A. The resolved configuration is returned as cfg....
%         ...observation.dead_time_unit microsecond sets the live time of...
%         ...each raw bin to the bin time less its dead time, and the bin...
%         ...volume to flow times live time over dilution. dma_scan.model...
%         ...selects the voltage that classifies a bin, the average over the...
%         ...laminar window 2 c t_f (laminar_lag_average), over the column...
%         ...transit (plug_transit_average, a diagnostic) or the commanded...
%         ...voltage (static, a diagnostic). scan_response,...
%         ...dma_scan.uncovered_response_max_1 and the flow, mixing and...
%         ...delay terms of uncertainty.kernel_term_ranges select the bins...
%         ...that are used
%     correction: AAC route B factors beta_ideal_ratio, beta_nonideal_ratio,
%         ...software_efficiency_ratio, counting_efficiency_ratio and...
%         ...tube_penetration_ratio, derived by the classifier model
%     draw: Optional scalar kernel draw in force. Route B under the...
%         ...soot_fit counting efficiency passes it to CPC_EFF
% ----------------------------------------------------------------------- %
%
% Outputs:
%     obs: Labeled values, exposure and route restrictions. AAC route A...
%         ...variants retain both row operations when unresolved. Raw...
%         ...database counts use provisional nominal exposure only until...
%         ...the dead-time unit is declared. They carry history, the voltage...
%         ...command on the clock of the count array, classifier_time_s,...
%         ...the exit time of each bin (bin center less the downstream...
%         ...delay delay_s), commanded_voltage_v at that time and voltage_v,...
%         ...the voltage that classifies the bin under transit_model, with...
%         ...the transit time column_transit_s and the averaging window...
%         ...transit_window_s (both zero under static), and area_factor_1,...
%         ...the up-scan time area over the fixed-voltage one in the ramp...
%         ...interior (one unless laminar). The downstream delay...
%         ...is the recorded delay plus the split-flow delay of split_flow...
%         ...(the tube segments before and after the tee of the make-up...
%         ...flow and their bore) and the mean delay offset. With...
%         ...dma_scan.tee_length_cm alone the segment before the tee is the...
%         ...recorded tube length less the tee length. The two...
%         ...voltages are
%         ...diagnostics, a kernel integrates the command over each detector...
%         ...interval. Bins whose response reaches before the count array...
%         ...at any draw of the envelope are left out....
%         ...bin_start_s and bin_end_s are the detector intervals of the...
%         ...bins that are kept, record_bins their indices in the record,...
%         ...masked_bins the number left out and mask the bound, the kept...
%         ...range, the counts of the bins left out, the longest transit and...
%         ...the envelope....
%         ...Route B keeps the diameter axis of its export, on which no...
%         ...scan timing is applied. Route B SMPS exports carry...
%         ...representation export and the printed mode (software_mode)...
%         ...and header flags (export_flags). Under soot_fit they also...
%         ...carry efficiency_replaced, the channels multiplied by the ratio...
%         ...of the software efficiency array to CPC_EFF at the channel...
%         ...diameters, with the draw in force, the factor and the flag...
%         ...efficiency_replaced_applied. values stay as exported
%     cfg: Resolved per-scan configuration with its stand-in links
% ----------------------------------------------------------------------- %
% Method: Kiasadegh et al. (2026, Sec. 3.3, p. 703); Wiedensohler et al....
%     ...(2012, Appendix A5.1); Sipkens et al. (2020, part I, Eq. 23);...
%     ...Johnson et al. (2018, Eqs. 9-11); AAC manual (2023, Sec. 2.3.4);...
%     ...SMPS 3789 counter manual, live-time correction (p. 5-2). Counts at...
%     ...detector time t left the classifier at t less the delay, 3082...
%     ...manual (2016, Eq. B-9). The voltage that classifies a bin is the...
%     ...command averaged over the preceding window, Wang and Flagan (1990,...
%     ...Eqs. 19-20), with the laminar window after Collins et al. (2004,...
%     ...Eq. 7) and Mamakos et al. (2008), see scan_history. The draw...
%     ...envelope is the support of each term, which the project requires...
%     ...to be finite on the fields that move the covered history. See...
%     ...config/main_inv/DEFAULTS.md, section 5.

if nargin < 3, correction = struct(); end
if nargin < 4, draw = struct(); end
if ischar(cfg) || (isstring(cfg) && isscalar(cfg))
    if ~strcmp(scan.source_kind, 'smps_database')
        fail('RawSource', 'A procedure file requires a raw database scan.');
    end
    [data, flags, links] = prepare_scan(scan);
    procedure = cfg;
    cfg = UTILS.LOAD_MAIN_INV_CONFIG(procedure, data);
    % The sample tubes of the campaign configuration are a record of the...
        % ...campaign, those of a scan with the mobility classifier alone
    if ~isempty(cfg.penetration.tubes)
        tubes = scan_tubes(cfg.penetration.tubes, 'bracket', 'OBSERVATION');
        reason = 'Sample tubes of the campaign configuration';
        note = 'penetration.tubes from the campaign configuration';
        if isempty(cfg.campaigns.table)
            reason = 'Sample tubes of the procedure, no campaign table';
            note = 'penetration.tubes from the procedure without a campaign table';
        end
        campaign = struct('values', struct('penetration', ...
            struct('tubes', {tubes})), 'reasons', struct('penetration', ...
            struct('tubes', reason)));
        cfg = UTILS.LOAD_MAIN_INV_CONFIG(procedure, data, campaign);
        flags{end+1} = note;
    end
    cfg.mode = 'smps_1d';
    cfg.smps_1d.route = 'A';
    cfg.stand_ins = links;
    scan.flags = [scan.flags, flags];
end
if isfield(scan, 'dilution_applied') && scan.dilution_applied
    fail('AlreadyDiluted', 'An observation cannot be diluted twice.');
end
mode = cfg.mode;
if ~any(strcmp(mode, {'tandem', 'smps_1d', 'aac_1d'}))
    fail('Mode', 'Expected tandem, smps_1d or aac_1d.');
end
is_aac = strcmp(scan.source_kind, 'aac_export');
if is_aac ~= strcmp(mode, 'aac_1d')
    fail('InstrumentMode', 'Scan instrument and observation mode differ.');
end
if strcmp(mode, 'tandem'), route = cfg.observation.route;
else, route = cfg.(mode).route;
end
if strcmpi(route, 'auto')
    if is_aac
        route = scan.preferred_route;
    elseif strcmp(scan.source_kind, 'smps_database')
        route = 'A';
    else
        route = 'B';
    end
end
route = upper(route);
if ~any(strcmp(route, {'A', 'B'})), fail('Route', 'Expected A, B or auto.'); end
obs = struct('mode', mode, 'route', route, 'scan_index', scan.scan_index, ...
    'source_kind', scan.source_kind, 'reduced', strcmp(route, 'B'), ...
    'dilution_applied', true, 'flags', {scan.flags}, ...
    'allowed_consumers', {{}}, 'provisional', false, 'report', {{}});
obs.recorded_day = '';
if isfield(scan, 'timestamp') && ~isnat(scan.timestamp)
    stamp = scan.timestamp;
    stamp.TimeZone = cfg.campaigns.time_zone;
    obs.recorded_day = char(datetime(stamp, 'Format', 'yyyy-MM-dd'));
end
[factor, known] = dilution(scan, cfg);
obs.dilution_factor_ratio = factor;
obs.dilution_known = known;
if ~known
    obs.flags{end+1} = 'Campaign dilution unresolved; values remain unconverted.';
end
if is_aac
    obs.diameter_nm = scan.channels.diameter_nm;
    obs.conditions = scan.conditions;
    if strcmp(route, 'A')
        o = scan.counter_cm3_inv;
        if isempty(o) || any(~isfinite(o) | o < 0)
            fail('CounterSeries', 'Route A requires a complete counter series.');
        end
        r = cfg.reading(strcmp({cfg.reading.path}, 'aac_1d.counting_flow_lpm'));
        if numel(r) ~= 1 || ~any(strcmp(r.source, {'data', 'campaign', 'registry'}))
            fail('MissingRecordedInput', 'AAC counting flow requires a source.');
        end
        flow = positive(cfg.aac_1d.counting_flow_lpm, 'counting flow') * 1000/60;
        obs.counting_flow_source = r.source;
        if strcmp(r.source, 'registry')
            obs.report{end+1} = ...
                'aac_1d.counting_flow_lpm came from the instrument registry.';
        end
        if strcmp(scan.format, 'aacs')
            operations = {'step_average'};
            exposures = positive(scan.averaging_period_s, 'averaging period');
        else
            tc = positive(scan.sampling_period_s, 'sampling period');
            operation = cfg.aac_1d.row_operation;
            if strcmp(operation, 'both')
                operations = {'averaged', 'subsampled'};
            elseif any(strcmp(operation, {'averaged', 'subsampled'}))
                operations = {operation};
            else
                fail('RowOperation', 'Expected both, averaged or subsampled.');
            end
            exposures = zeros(1, numel(operations));
            for k = 1:numel(operations)
                if strcmp(operations{k}, 'averaged')
                    nr = positive(scan.readings_per_row, 'readings per row');
                    if abs(nr-round(nr)) > 64*eps(max(1, nr))
                        fail('RowSpacing', 'Averaging requires an integer row ratio.');
                    end
                    exposures(k) = nr * tc;
                else
                    exposures(k) = tc;
                end
            end
        end
        obs.values = factor * o;
        obs.quantity = 'counter concentration';
        obs.unit = 'cm^-3';
        obs.variance_model = cfg.variance.aac_model;
        obs.counts_are_approximate = true;
        obs.variants = cell(numel(operations), 1);
        for k = 1:numel(operations)
            exposure = exposures(k);
            obs.variants{k} = struct('row_operation', operations{k}, ...
                'exposure_s', exposure, 'forward_average_s', exposure, ...
                'approximate_counts', o * flow * exposure, ...
                'sample_volume_cm3', flow * exposure / factor, ...
                'poisson_variance_cm6_inv', factor^2 * o / (flow * exposure));
        end
        obs.time_s = scan.time_s;
        obs.allowed_consumers = {'KERNEL_AAC'};
        obs.provisional = numel(operations) > 1;
    else
        names = {'beta_ideal_ratio', 'beta_nonideal_ratio', ...
            'software_efficiency_ratio', 'counting_efficiency_ratio', ...
            'tube_penetration_ratio'};
        for k = 1:numel(names)
            if ~isfield(correction, names{k})
                fail('MissingCorrection', ['AAC route B requires ' names{k}]);
            end
            value = correction.(names{k});
            if ~isnumeric(value) || any(~isfinite(value(:)) | value(:) <= 0) || ...
                    ~(isscalar(value) || numel(value) == numel(obs.diameter_nm))
                fail('CorrectionShape', names{k});
            end
            correction.(names{k}) = value(:);
        end
        gain = correction.beta_ideal_ratio ./ correction.beta_nonideal_ratio .* ...
            correction.software_efficiency_ratio ./ ...
            correction.counting_efficiency_ratio ./ correction.tube_penetration_ratio;
        obs.values = scan.channels.values .* gain * factor;
        obs.quantity = 'dN/dlog10Da';
        obs.unit = 'cm^-3';
        obs.correction = correction;
        obs.comparison = scan.corrected_spectrum;
        obs.allowed_consumers = {'PEAK_FIT', 'MOMENTS', 'DIST_DA_TO_DM'};
    end
elseif strcmp(route, 'A')
    if ~strcmp(scan.source_kind, 'smps_database') || ...
            ~strcmp(scan.channels.quantity, 'raw counts')
        fail('RawSource', ...
            'Route A requires time-bin database counts, not mapped export channels.');
    end
    counts = scan.channels.values;
    if any(~isfinite(counts) | counts < 0 | counts ~= fix(counts))
        fail('Counts', 'Time-bin counts must be nonnegative integers.');
    end
    dt = positive(scan.data.scan.bin_time_s, 'bin time');
    require_recorded(cfg, {'scan.counting_flow_lpm'}, 'OBSERVATION');
    flow = positive(cfg.scan.counting_flow_lpm, 'recorded counting flow');
    r = cfg.reading(strcmp({cfg.reading.path}, 'scan.counting_flow_lpm'));
    obs.counting_flow_source = r.source;
    obs.dead_time = scan.dead_time;
    % Live time of each bin, shared with the range check of SELECT_SCANS (s)
    [live_s, known] = live_exposure(scan, cfg, 'OBSERVATION');
    obs.provisional = ~known;
    if known
        obs.dead_time.unit = 'microsecond';
        obs.dead_time.used_in_exposure = true;
        obs.flags = obs.flags(~startsWith(obs.flags, 'Provisional exposure'));
    end
    volume = flow * 1000/60 * live_s / factor;
    obs.values = counts;
    obs.quantity = 'raw counts';
    obs.unit = 'counts';
    obs.sample_volume_cm3 = volume;
    obs.live_time_s = live_s;
    obs.raw_concentration_cm3_inv = counts ./ volume;
    obs.time_s = scan.channels.time_s;
    obs.bin_time_s = dt;
    obs.charge_components = true;
    obs.allowed_consumers = {'KERNEL_1D', 'KERNEL_2D', 'PEAK_FIT'};
    obs.exposure_reason = ...
        'Nominal bin exposure; no dead-time or coincidence correction inferred.';
    if ~obs.provisional
        obs.exposure_reason = ...
            'Live time of each bin is the bin time less its recorded dead time.';
    end
    % Voltage command on the clock of the count array, the classifier exit...
        % ...time of each bin and the voltage that classifies it
    data = scan.data.scan;
    history = scan_history('build', data, numel(counts), dt, 'OBSERVATION');
    [model, mixing_s, limit] = scan_models(cfg);
    if ~isfield(data, 'delay_s') || ~isnumeric(data.delay_s) || ...
            ~isscalar(data.delay_s) || ~isfinite(data.delay_s)
        fail('TimingSupport', 'Require the recorded delay of the scan.');
    end
    if isfield(data, 'delay_adjustment_s') && ...
            ~isequal(data.delay_adjustment_s, 0)
        fail('DelayAdjustment', ['A nonzero delay adjustment has no ' ...
            'reading in the wide-range scan mode.']);
    end
    % Envelope of the kernel draws, the smallest flows, the range of the...
        % ...mixing time and the range of the downstream delay. One mask...
        % ...holds for every draw inside it
    envelope = draw_envelope(cfg, mixing_s, cfg.scan_response.enabled);
    [envelope, split] = delay_range(envelope, data, cfg);
    s = cfg.si.scan;
    excess = [];
    if isfield(s, 'dma_excess_flow_lpm'), excess = s.dma_excess_flow_lpm; end
    made = scan_history('window', model, cfg.si.geometry, ...
        s.dma_sheath_flow_lpm, s.dma_aerosol_flow_lpm, excess, 'OBSERVATION');
    longest_s = 0;
    if ~strcmp(model, 'static')
        slowest = scan_history('transit', cfg.si.geometry, ...
            s.dma_sheath_flow_lpm*envelope.sheath_scale_min_1, ...
            s.dma_aerosol_flow_lpm*envelope.aerosol_scale_min_1, ...
            'OBSERVATION');
        longest_s = slowest.column_transit_s;
    end
    start = obs.time_s(:);
    exit_s = start + dt/2 - split.total_delay_s;
    if any(start + dt - envelope.delay_min_s > history.count_duration_s* ...
            (1 + 1e-9))
        fail('TimingSupport', ...
            'Delayed bin times exceed the recorded voltage history.');
    end
    % A bin is used when at most the share dma_scan.uncovered_response_max_1...
        % ...of its detector interval left the classifier before the covered...
        % ...history, at the longest transit, the longest delay and every...
        % ...mixing time of the envelope
    uncovered = zeros(size(start));
    for mixing = unique([envelope.mixing_min_s, mixing_s, envelope.mixing_max_s])
        uncovered = max(uncovered, scan_history('uncovered', start, ...
            start + dt, longest_s, envelope.delay_max_s - mixing, mixing));
    end
    keep = uncovered <= limit;
    if ~any(keep)
        fail('TimingSupport', 'No counting bin has a covered voltage history.');
    end
    obs.bin_start_s = start;
    obs.bin_end_s = start + dt;
    left_out = obs.values(~keep);
    names = {'values', 'sample_volume_cm3', 'live_time_s', ...
        'raw_concentration_cm3_inv', 'time_s', 'bin_start_s', 'bin_end_s'};
    for k = 1:numel(names)
        obs.(names{k}) = obs.(names{k})(keep);
    end
    if isstruct(obs.dead_time) && isfield(obs.dead_time, 'values') && ...
            numel(obs.dead_time.values) == numel(keep)
        obs.dead_time.values = obs.dead_time.values(keep);
    end
    exit_s = exit_s(keep);
    obs.classifier_time_s = exit_s;
    obs.commanded_voltage_v = scan_history('voltage', history, exit_s);
    obs.voltage_v = scan_history('average', history, exit_s, made.window_s);
    obs.outside_ramp = exit_s < history.ramp_start_s | ...
        exit_s > history.ramp_start_s + history.ramp_duration_s;
    obs.history = history;
    obs.transit_model = model;
    obs.column_transit_s = made.column_transit_s;
    obs.transit_window_s = made.window_s;
    obs.lag_factor_1 = made.lag_factor_1;
    area = scan_history('area', model, cfg.si.geometry, ...
        s.dma_sheath_flow_lpm, s.dma_aerosol_flow_lpm, excess, ...
        history.ramp_duration_s/log(history.voltage_high_v/ ...
        history.voltage_low_v), 'OBSERVATION');
    obs.area_factor_1 = area.area_factor_1;
    obs.delay_s = split.total_delay_s;
    obs.split_flow = rmfield(split, 'total_delay_s');
    obs.record_bins = find(keep);
    obs.masked_bins = nnz(~keep);
    obs.mask = struct('uncovered_response_max_1', limit, ...
        'record_bin_count', numel(keep), 'masked_bins', nnz(~keep), ...
        'left_out_counts', left_out, ...
        'first_record_bin', find(keep, 1), ...
        'last_record_bin', find(keep, 1, 'last'), ...
        'longest_transit_s', longest_s, 'envelope', envelope);
    if any(obs.outside_ramp)
        obs.flags{end+1} = 'Some delayed classifier times lie within recorded voltage holds.';
    end
    if obs.masked_bins > 0
        obs.flags{end+1} = sprintf(['%d bins before the covered voltage ' ...
            'history are not used.'], obs.masked_bins);
    end
else
    if ~strcmp(scan.source_kind, 'smps_export')
        fail('ReducedSource', 'Route B requires a labeled reduced export.');
    end
    require_recorded(cfg, {'scan.counting_flow_lpm'}, 'OBSERVATION');
    data = scan.data.scan;
    if ~isfield(data, 'weight') || ~strcmpi(data.weight, 'Number')
        fail('Weight', 'Route B requires Number weight.');
    end
    if ~islogical(data.mcc_on) || ~isscalar(data.mcc_on) || ...
            ~islogical(data.dlc_on) || ~isscalar(data.dlc_on)
        fail('CorrectionFlags', 'Route B requires MCC and DLC flags.');
    end
    values = scan.channels.values;
    switch scan.channels.quantity
        case 'dW/dlogDp'
        case 'dW'
            if ~isfield(data, 'channels_per_decade')
                fail('Resolution', 'dW requires Channels/Decade.');
            end
            values = values * positive(data.channels_per_decade, 'Channels/Decade');
        otherwise
            fail('ReducedUnits', 'Route B accepts only dW or dW/dlogDp.');
    end
    if ~isfield(data, 'software_dilution_factor')
        fail('SoftwareDilution', 'Missing export Dilution Factor.');
    end
    software = positive(data.software_dilution_factor, 'software dilution');
    if software ~= 1 && ~campaign_factor_present(scan, cfg)
        fail('MissingCampaignDilution', sprintf( ...
            'Scan %d has software dilution without a campaign factor.', scan.scan_index));
    end
    obs.values = values * factor / software;
    obs.diameter_nm = scan.channels.diameter_nm;
    obs.quantity = 'dN/dlog10Dm';
    obs.unit = 'cm^-3';
    obs.representation = 'export';
    obs.mcc_on = data.mcc_on;
    obs.dlc_on = data.dlc_on;
    obs.charge_components = ~data.mcc_on;
    obs.charge_weight = 'f_n(true diameter) / f_1(apparent diameter)';
    obs.software_dilution_factor_ratio = software;
    obs.allowed_consumers = {'PEAK_FIT', 'MOMENTS'};
    obs.comparison = scan.software_statistics;
    obs.software_mode = NaN;
    if isfield(scan.software_statistics, 'mode_nm')
        obs.software_mode = scan.software_statistics.mode_nm;
    end
    obs.export_flags = export_flags(data, scan.channels);
    if isfield(cfg, 'cpc') && isfield(cfg.cpc, 'efficiency_model') && ...
            strcmp(cfg.cpc.efficiency_model, 'soot_fit')
        obs = replace_efficiency(obs, cfg, draw);
    end
end
if any(isinf(obs.values(:)))
    fail('Overflow', 'Observation conversion produced infinite values.');
end
end

function flags = export_flags(data, channels)
% Header settings of the export that define its channel values
flags = struct('units', '', 'weight', data.weight, ...
    'channels_per_decade', [], 'mcc_on', data.mcc_on, 'dlc_on', data.dlc_on);
if isfield(channels, 'unit'), flags.units = channels.unit; end
if isfield(data, 'channels_per_decade')
    flags.channels_per_decade = data.channels_per_decade;
end
end

function obs = replace_efficiency(obs, cfg, draw)
% Channels as the software would print them with CPC_EFF in place of its own
% counter efficiency array, F = eta_software/eta_CPC_EFF at channel midpoints
% The software array is a digest-checked table, read by the table model
file = cfg.observation.route_b_software_efficiency_file;
if isempty(file)
    fail('MissingSoftwareEfficiency', ...
        'Route B under soot_fit needs the software efficiency file.');
end
% An imported observation always carries the measured-data checks
cfg.test_fixture = false;
table_cfg = cfg;
table_cfg.cpc.efficiency_model = 'table';
table_cfg.cpc.efficiency_file = file;
table_cfg.cpc.efficiency_file_sha256 = ...
    cfg.observation.route_b_software_efficiency_file_sha256;
% Both efficiencies at the channel diameters (m)
d_m = obs.diameter_nm(:)*1e-9;
eta_software = INV.CPC_EFF(d_m, table_cfg);
eta_cpc = INV.CPC_EFF(d_m, cfg, draw);
% A zero or non-finite efficiency cannot be divided out
if any(~isfinite(eta_software) | eta_software <= 0 | ...
        ~isfinite(eta_cpc) | eta_cpc <= 0)
    fail('ZeroDenominator', 'A counter efficiency is zero or not finite.');
end
% F is the software efficiency over the counter efficiency (-)
factor = eta_software./eta_cpc;
obs.efficiency_factor = reshape(factor, size(obs.values));
obs.efficiency_replaced = obs.values.*obs.efficiency_factor;
% Flags that let a consumer refuse a second application of F
obs.efficiency_replaced_applied = true;
obs.efficiency_replaced_applications = 1;
obs.efficiency_draw = draw;
obs.efficiency_software_sha256 = UTILS.FILE_SHA256(file);
obs.report{end+1} = ...
    'efficiency_replaced holds the channels with the counter efficiency of CPC_EFF.';
end

function envelope = draw_envelope(cfg, mixing_s, enabled)
% Envelope of the kernel draws that move the covered history, from the...
    % ...terms of uncertainty.kernel_term_ranges. The smallest scales of...
    % ...the sheath and aerosol flow and the largest aerosol scale (-), the...
    % ...range of the mixing time (s) and the range and mean of the delay...
    % ...offset (s). Each term gives its support, uniform, truncated_normal...
    % ...with its stated limits, or trapezoid for the delay offset. Any...
    % ...other distribution has no finite support on these fields and is...
    % ...refused
envelope = struct('sheath_scale_min_1', 1, 'aerosol_scale_min_1', 1, ...
    'aerosol_scale_max_1', 1, 'mixing_min_s', mixing_s, ...
    'mixing_max_s', mixing_s, 'delay_offset_s', [0, 0], ...
    'delay_offset_mean_s', 0, 'delay_min_s', NaN, 'delay_max_s', NaN);
terms = {};
if isfield(cfg, 'uncertainty') && ...
        isfield(cfg.uncertainty, 'kernel_term_ranges')
    terms = cfg.uncertainty.kernel_term_ranges;
end
if isstruct(terms), terms = num2cell(terms); end
fields = {'dma_sheath_scale_1', 'dma_aerosol_scale_1', 'tau_s_s', ...
    'delay_offset_s'};
bounded = {'uniform', 'truncated_normal'};
for k = 1:numel(terms)
    term = terms{k};
    moves = strcmp(term.field, fields);
    % Without the downstream response the mixing time is not used. With...
        % ...it, a drawn mixing time counts also when the configured one is zero
    if ~any(moves) || (moves(3) && ~enabled), continue; end
    if ~any(strcmp(term.distribution, bounded)) && ...
            ~(moves(4) && strcmp(term.distribution, 'trapezoid'))
        fail('DrawEnvelope', ['The term ' term.field ' needs a ' ...
            'distribution of finite support, uniform, truncated_normal ' ...
            'with its limits, or trapezoid for delay_offset_s.']);
    end
    [~, info] = bounded_term(term);
    limits = info.support;
    % A flow scale stays positive, a mixing time may reach zero
    if (any(moves([1, 2])) && limits(1) <= 0) || (moves(3) && limits(1) < 0)
        fail('DrawEnvelope', ['The term ' term.field ' needs a positive ' ...
            'lower end for a flow scale and a nonnegative one for the ' ...
            'mixing time.']);
    end
    if moves(1)
        envelope.sheath_scale_min_1 = ...
            envelope.sheath_scale_min_1*min(1, limits(1));
    elseif moves(2)
        envelope.aerosol_scale_min_1 = ...
            envelope.aerosol_scale_min_1*min(1, limits(1));
        envelope.aerosol_scale_max_1 = ...
            envelope.aerosol_scale_max_1*max(1, limits(2));
    elseif moves(3)
        envelope.mixing_min_s = min(envelope.mixing_min_s, limits(1));
        envelope.mixing_max_s = max(envelope.mixing_max_s, limits(2));
    else
        envelope.delay_offset_s = [min(0, limits(1)), max(0, limits(2))];
        envelope.delay_offset_mean_s = info.mean;
    end
end
end

function [envelope, split] = delay_range(envelope, data, cfg)
% Downstream delays of the envelope (s) and the split-flow record of the...
    % ...observation. split_geometry reads dma_scan.split_length_cm,...
    % ...dma_scan.tee_length_cm and dma_scan.split_bore_cm and the recorded...
    % ...tube length. The tube before the tee of the make-up flow runs at...
    % ...the classifier aerosol flow, and the delay adds its transit at that...
    % ...flow less its transit at the counter inlet flow. With both lengths...
    % ...the segments are those of the configuration. With the tee length...
    % ...alone the segment before the tee is the recorded tube length less...
    % ...the tee length, DEFAULTS.md section 5. counter_part_s is the...
    % ...recorded delay less the transit of the whole tube at the counter...
    % ...inlet flow. The range takes both ends of the aerosol scale and of...
    % ...the offset
split = struct('configured', false, 'derived', false, ...
    'classifier_tee_m', 0, 'tee_counter_m', NaN, 'bore_m', NaN, ...
    'tube_transit_s', NaN, 'counter_transit_s', NaN, 'delay_s', 0, ...
    'counter_part_s', NaN, 'total_delay_s', NaN);
extra = [0, 0];
dma_scan = struct();
if isfield(cfg, 'dma_scan'), dma_scan = cfg.dma_scan; end
g = split_geometry(dma_scan, data, 'OBSERVATION');
if g.configured
    s = cfg.si.scan;
    counter = NaN;
    if isfield(s, 'counter_inlet_flow_lpm') && ~isempty(s.counter_inlet_flow_lpm)
        counter = s.counter_inlet_flow_lpm;
    end
    split = struct('configured', true, 'derived', g.derived, ...
        'classifier_tee_m', g.classifier_tee_m, ...
        'tee_counter_m', g.tee_counter_m, 'bore_m', g.bore_m, ...
        'tube_transit_s', NaN, 'counter_transit_s', NaN, 'delay_s', 0, ...
        'counter_part_s', NaN, 'total_delay_s', NaN);
    delay = @(scale) scan_history('tube_delay', struct( ...
        'classifier_tee_m', split.classifier_tee_m, ...
        'tee_counter_m', split.tee_counter_m, 'bore_m', split.bore_m, ...
        'aerosol_m3_s', s.dma_aerosol_flow_lpm*scale, ...
        'counter_m3_s', counter), 'OBSERVATION');
    ends = [delay(envelope.aerosol_scale_min_1), ...
        delay(envelope.aerosol_scale_max_1)];
    extra = sort([ends.extra_s]);
    made = delay(1);
    split.tube_transit_s = made.tube_transit_s;
    split.counter_transit_s = made.counter_transit_s;
    split.delay_s = made.extra_s;
    split.counter_part_s = data.delay_s-made.counter_transit_s;
end
envelope.delay_min_s = data.delay_s+extra(1)+envelope.delay_offset_s(1);
envelope.delay_max_s = data.delay_s+extra(2)+envelope.delay_offset_s(2);
split.total_delay_s = data.delay_s+split.delay_s+envelope.delay_offset_mean_s;
end

function [model, mixing_s, limit] = scan_models(cfg)
% Classifier model of the scan, the mixing time of the downstream...
    % ...response, zero when that response is off (s), and the largest...
    % ...share of a bin response that may lie before the covered history (-)
if ~isfield(cfg, 'dma_scan') || ~isfield(cfg.dma_scan, 'model') || ...
        ~any(strcmp(cfg.dma_scan.model, {'laminar_lag_average', ...
        'plug_transit_average', 'static'}))
    fail('TransitModel', ['dma_scan.model must be laminar_lag_average, ' ...
        'plug_transit_average or static.']);
end
if ~isfield(cfg.dma_scan, 'prehistory') || ...
        ~strcmp(cfg.dma_scan.prehistory, 'mask')
    fail('Prehistory', 'dma_scan.prehistory must be mask.');
end
limit = [];
if isfield(cfg.dma_scan, 'uncovered_response_max_1')
    limit = cfg.dma_scan.uncovered_response_max_1;
end
if ~isnumeric(limit) || ~isscalar(limit) || ~(limit >= 0 && limit < 1)
    fail('UncoveredResponse', ...
        'dma_scan.uncovered_response_max_1 must lie in [0, 1).');
end
model = cfg.dma_scan.model;
mixing_s = 0;
if cfg.scan_response.enabled, mixing_s = cfg.scan_response.tau_s_s; end
end

function [value, known] = dilution(scan, cfg)
if isfield(scan, 'campaign_dilution_factor')
    value = scan.campaign_dilution_factor;
else
    value = cfg.scan.dilution_factor;
end
known = ~isempty(value) && isscalar(value) && isfinite(value);
if ~known
    value = 1;
else
    value = positive(value, 'campaign dilution');
end
end

function present = campaign_factor_present(scan, cfg)
present = isfield(scan, 'campaign_dilution_factor') && ...
    isscalar(scan.campaign_dilution_factor) && ...
    isfinite(scan.campaign_dilution_factor);
if ~present && isfield(cfg, 'reading')
    for k = 1:numel(cfg.reading)
        r = cfg.reading(k);
        if strcmp(r.path, 'scan.dilution_factor') && strcmp(r.source, 'campaign')
            present = true;
        end
    end
end
end

function value = positive(value, label)
if ~isnumeric(value) || ~isscalar(value) || ~isfinite(value) || value <= 0
    fail('PositiveValue', ['Expected a positive ' label '.']);
end
end

function fail(reason, message)
error(['sootMosaic:OBSERVATION:' reason], '%s', message);
end
