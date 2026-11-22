function obs = OBSERVATION(scan, cfg, correction, draw)
% "OBSERVATION" builds route-specific data and applies dilution once.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     scan: One reader scan, optionally carrying campaign dilution metadata
%     cfg: Resolved per-scan configuration from LOAD_MAIN_INV_CONFIG....
%         ...observation.dead_time_unit microsecond sets the live time of...
%         ...each raw bin to the bin time less its dead time, and the bin...
%         ...volume to flow times live time over dilution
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
%         ...the dead-time unit is declared. Route B SMPS exports carry...
%         ...representation export and the printed mode (software_mode)...
%         ...and header flags (export_flags). Under soot_fit they also...
%         ...carry efficiency_replaced, the channels multiplied by the ratio...
%         ...of the software efficiency array to CPC_EFF at the channel...
%         ...diameters, with the draw in force, the factor and the flag...
%         ...efficiency_replaced_applied. values stay as exported
% ----------------------------------------------------------------------- %
% Method: Kiasadegh et al. (2026, Sec. 3.3, p. 703); Wiedensohler et al....
%     ...(2012, Appendix A5.1); Sipkens et al. (2020, part I, Eq. 23);...
%     ...Johnson et al. (2018, Eqs. 9-11); AAC manual (2023, Sec. 2.3.4);...
%     ...SMPS 3789 counter manual, live-time correction (p. 5-2).

if nargin < 3, correction = struct(); end
if nargin < 4, draw = struct(); end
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
    live_s = repmat(dt, size(counts));
    obs.dead_time = scan.dead_time;
    obs.provisional = true;
    unit = 'unknown';
    if isfield(cfg.observation, 'dead_time_unit')
        unit = cfg.observation.dead_time_unit;
    end
    if strcmp(unit, 'microsecond')
        % Live time is the bin time less the recorded dead time (s)
        d = scan.dead_time.values(:);
        if numel(d) ~= numel(counts) || any(~isfinite(d) | d < 0)
            fail('DeadTime', 'Require one nonnegative dead time per bin.');
        end
        if any(d*1e-6 >= dt)
            fail('DeadTimeRange', ...
                'A dead time at or above the bin time leaves no live time.');
        end
        live_s = dt - d*1e-6;
        obs.dead_time.unit = 'microsecond';
        obs.dead_time.used_in_exposure = true;
        obs.provisional = false;
        obs.flags = obs.flags(~startsWith(obs.flags, 'Provisional exposure'));
    elseif ~strcmp(unit, 'unknown')
        fail('DeadTimeUnit', 'Expected unknown or microsecond.');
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
    obs.classifier_time_s = obs.time_s + dt/2 - ...
        scan.data.scan.delay_s - scan.data.scan.delay_adjustment_s;
    up = positive(scan.data.scan.up_time_s, 'up-scan time');
    low = positive(scan.data.scan.voltage_low_v, 'low voltage');
    high = positive(scan.data.scan.voltage_high_v, 'high voltage');
    if high <= low, fail('VoltageRange', 'High voltage must exceed low voltage.'); end
    t = obs.classifier_time_s;
    holds = [scan.data.scan.low_hold_s, scan.data.scan.high_hold_s];
    if any(~isfinite(holds) | holds < 0) || ...
            any(t < -holds(1) | t > up + holds(2))
        fail('TimingSupport', ...
            'Delayed bin times exceed the recorded voltage history.');
    end
    obs.outside_ramp = t < 0 | t > up;
    ramp_time = min(up, max(0, t));
    obs.voltage_v = low * exp(log(high/low) * ramp_time / up);
    if any(obs.outside_ramp)
        obs.flags{end+1} = 'Some delayed classifier times lie within recorded voltage holds.';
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
