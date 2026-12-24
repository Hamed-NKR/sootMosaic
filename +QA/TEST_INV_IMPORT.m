function report = TEST_INV_IMPORT()
% "TEST_INV_IMPORT" checks synthetic import, selection and observation data.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     report: One structure per case with name and pass fields....
%         ...Fixtures are created under tempname and removed on exit....
%         ...Any failed case raises sootMosaic:QA:InvImportFailed
% ----------------------------------------------------------------------- %
% Method: Wiedensohler et al. (2012, Appendices A4 and A5.1); Johnson et...
%     ...al. (2018, Eqs. 9-11); pooled variance identity. Scan clock of...
%     ...config/main_inv/DEFAULTS.md, section 5, with voltages integrated...
%     ...numerically beforehand and diameters by the slip law of Kim et al....
%     ...(2005).

folder = tempname;
[ok, message] = mkdir(folder);
if ~ok, error('sootMosaic:QA:InvImportFailed', '%s', message); end
cleanup = onCleanup(@() rmdir(folder, 's'));
config_file = fullfile(fileparts(fileparts(mfilename('fullpath'))), ...
    'config', 'main_inv', 'main_inv_config.example.json');
cfg = UTILS.LOAD_MAIN_INV_CONFIG(config_file, ...
    struct('scan', struct('counting_flow_lpm', 0.3)));
cfg.mode = 'smps_1d';
cfg.smps_1d.route = 'B';
cfg.scan.dilution_factor = 20;
tests = {@smps_headers, @variable_window, @impactor_missing, ...
    @reduced_routes, @weight_errors, @dilution_rules, @selection_groups, ...
    @single_and_missing, @pooling, @selection_errors, @exclusion_rules, ...
    @aac_headers, @aac_fallback, @aac_exposure, @aac_cancellation, ...
    @aac_step, @database_roundtrip, @database_errors, @nullable_metadata, ...
    @malformed_metadata, @null_consumers, ...
    @raw_observation, ...
    @data_precedence, @route_contract, @aac_distinct_nodes, ...
    @counting_sources, @polarity_signs, @voltage_holds, @counter_range, ...
    @route_b_efficiency, @scan_modes, @scan_clock, @export_convention, ...
    @slow_ramp, @route_b_axis, @three_segments, @bound_loading, ...
    @laminar_window, @split_flow_delay, @split_derived, @bounded_terms, ...
    @export_masses, @campaign_days};
names = {'SMPS labels and shifts', '235-channel variable window', ...
    'impactor availability', 'reduced quantities and flags', ...
    'weight and resolution refusals', 'dilution once and missing factor', ...
    'interior case exclusion and groups', 'single scan and finite counts', ...
    'successive pooled variance', 'selection validation', ...
    'exclusion codes and retained flags', 'AAC shuffled bidirectional scans', ...
    'AAC missing counter fallback', 'AAC row exposures and variance', ...
    'AAC route B factor cancellation', 'AACS step header', ...
    'database and csv identity', 'database schema and layout refusals', ...
    'null optional metadata kept out of the scan data', ...
    'malformed metadata refused with its field', ...
    'null metadata at the stages that use it', ...
    'raw exposure and route A refusal', 'instrument source precedence', ...
    'reduced consumer contract', 'AAC distinct diameter nodes', ...
    'recorded counting flow and AAC registry flag', 'recorded polarity signs', ...
    'delayed bins in voltage holds', 'detector single-count range', ...
    'route B soot_fit efficiency representations', ...
    'scan mode and layout refusals', 'hold, ramp and transit average', ...
    'four settings against tabulated diameters', 'slow ramp limit', ...
    'route B keeps the export axis', ...
    'transit across both holds and the ramp', ...
    'uncovered response bound at loading', ...
    'laminar window against trajectory lags', ...
    'split-flow delay of the counter tube', ...
    'tube before the tee from the recorded tube length', ...
    'bounded draw terms at loading and in the envelope', ...
    'export masses under soot_fit with either counter efficiency', ...
    'recorded days in the time zone of the campaign'};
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
    error('sootMosaic:QA:InvImportFailed', '%d cases failed.', sum(~pass));
end

    function smps_headers()
        a = smps_fixture('a.csv', 'dW/dlogDp', 'Number', 3, false, false);
        b = smps_fixture('b.csv', 'dW/dlogDp', 'Number', 3, true, false);
        check(isequaln(a.scans{1}.channels, b.scans{1}.channels));
        check(isequaln(a.scans{1}.data, b.scans{1}.data));
        d = a.scans{1}.data.scan;
        near([d.counting_flow_lpm d.counter_inlet_flow_lpm ...
            d.dma_sheath_flow_lpm d.dma_temperature_deg_c d.dma_pressure_kpa ...
            d.logged_mean_free_path_nm d.logged_viscosity_pa_s], ...
            [0.3 0.9 4 24 99 70 1.9e-5]);
        check(~isfield(d, 'dma_aerosol_flow_lpm'));
        check(d.mcc_on == false && d.dlc_on == true);
        near(a.scans{1}.data.instruments.impactor_nozzle_cm, 0.071);
        near(a.scans{1}.data.instruments.impactor_flow_lpm, 0.8);
        near(d.impactor_d50_nm, 900);
        check(a.scans{1}.impactor_available);
        near([d.up_time_s d.retrace_time_s d.delay_s d.column_transit_s ...
            d.low_hold_s], [8 2 0.4 1.2 1]);
        check(isempty(a.scans{1}.purge_time_s));
    end

    function variable_window()
        a = smps_fixture('wide.csv', 'dW/dlogDp', 'Number', 235, true, false);
        check(numel(a.scans{1}.channels.values) == 235);
        check(a.scans{1}.data.scan.channels_per_decade == 128);
        near(a.scans{1}.channels.values, (1:235)');
        b = smps_fixture('narrow.csv', 'dW/dlogDp', 'Number', 7, false, false);
        check(numel(b.scans{1}.channels.values) == 7);
    end

    function impactor_missing()
        smps_fixture('impactor.csv', 'dW/dlogDp', 'Number', 3, false, false);
        file = fullfile(folder, 'impactor.csv');
        text = fileread(file);
        write(file, strrep(text, '0.071 cm cm', 'unknown'));
        a = INV.READ_SMPS(file);
        check(~a.scans{1}.impactor_available);
        check(~isempty(a.scans{1}.impactor_reason));
        write(file, strrep(text, 'Impactor Flow (L/min)', 'Absent Flow'));
        a = INV.READ_SMPS(file);
        check(~isfield(a.scans{1}.data.instruments, 'impactor_flow_lpm'));
        check(~a.scans{1}.impactor_available);
        write(file, strrep(text, 'Impactor D50 (nm)', 'Absent Cut'));
        a = INV.READ_SMPS(file);
        check(~a.scans{1}.impactor_available);
    end

    function reduced_routes()
        a = smps_fixture('reduced.csv', 'dW/dlogDp', 'Number', 3, false, false);
        b = smps_fixture('interval.csv', 'Concentration (dW)', 'Number', 3, false, false);
        sa = a.scans{1}; sb = b.scans{1};
        oa = INV.OBSERVATION(sa, cfg); ob = INV.OBSERVATION(sb, cfg);
        near(oa.values, ob.values);
        check(oa.reduced && oa.charge_components && ~oa.mcc_on && oa.dlc_on);
        check(~ob.mcc_on && ~ob.dlc_on);
        near(sb.channels.values, [1; 2; 3]/128);
        c = smps_fixture('mcc.csv', 'dW/dlogDp', 'Number', 3, false, true);
        oc = INV.OBSERVATION(c.scans{1}, cfg);
        check(~oc.charge_components && oc.mcc_on && oc.dlc_on);
        raw = smps_fixture('raw.csv', 'Raw Counts', 'Number', 3, false, false);
        check(strcmp(raw.scans{1}.channels.quantity, 'raw counts'));
        expect(@() INV.OBSERVATION(raw.scans{1}, cfg), 'OBSERVATION:ReducedUnits');
    end

    function [scfg, table_file] = soot_route_b_cfg(values, edit_raw)
        % Soot_fit configuration with a synthetic software efficiency array
        table_file = fullfile(folder, 'software_efficiency.csv');
        rows = arrayfun(@(a, b) sprintf('%.10g,%.10g', a, b), ...
            [5 8 12 20 40 100 1000], values, 'UniformOutput', false);
        write(table_file, strjoin([{'diameter_nm,efficiency'}, rows], newline));
        raw = struct('extends', config_file);
        raw.cpc.efficiency_model = 'soot_fit';
        raw.cpc.unity_bound_max_deficit = 0.10;
        raw.cpc.unity_bound_citation = 'Synthetic deficit bound for QA only';
        raw.cpc.internal_equivalent_length_m = 0.25;
        raw.mode = 'smps_1d';
        raw.smps_1d.route = 'B';
        raw.observation.route_b_software_efficiency_file = table_file;
        raw.observation.route_b_software_efficiency_file_sha256 = ...
            UTILS.FILE_SHA256(table_file);
        if nargin > 1, raw = edit_raw(raw); end
        fid = fopen(fullfile(folder, 'efficiency.json'), 'wb');
        fwrite(fid, jsonencode(raw), 'char');
        fclose(fid);
        scan_data = struct('scan', struct('counting_flow_lpm', 0.3, ...
            'dma_temperature_deg_c', 24, 'dma_pressure_kpa', 99, ...
            'cpc_detector_mode', '2nm', 'dilution_factor', 20, ...
            'aerosol_material_class', 'low_organic_carbon_soot'));
        scfg = UTILS.LOAD_MAIN_INV_CONFIG(fullfile(folder, 'efficiency.json'), scan_data);
    end

    function route_b_efficiency()
        software = [0.3 0.55 0.8 0.92 0.97 0.99 1];
        scfg = soot_route_b_cfg(software);
        for mcc = [false, true]
            a = smps_fixture('efficiency.csv', 'dW/dlogDp', 'Number', 3, false, mcc);
            scan = a.scans{1};
            plain = INV.OBSERVATION(scan, cfg);
            check(~isfield(plain, 'efficiency_replaced'));
            near(plain.software_mode, 30);
            check(plain.export_flags.mcc_on == mcc && ...
                strcmp(plain.export_flags.weight, 'Number'));
            o = INV.OBSERVATION(scan, scfg);
            near(o.values, plain.values);
            check(strcmp(o.representation, 'export') && o.efficiency_replaced_applied);
            check(o.efficiency_replaced_applications == 1 && isempty(fieldnames(o.efficiency_draw)));
            near(o.software_mode, 30);
            d = o.diameter_nm(:)*1e-9;
            eta_cpc = INV.CPC_EFF(d, scfg);
            eta_software = interp1(log([5 8 12 20 40 100 1000]), software, ...
                log(o.diameter_nm(:)), 'linear');
            near(o.efficiency_factor(:), eta_software./eta_cpc);
            near(o.efficiency_replaced, o.values.*o.efficiency_factor);
            % Rerunning the reduction with the counter efficiency in place
            counts = [100; 250; 400];
            rerun = scan;
            rerun.channels.values = counts./eta_software/128;
            r = INV.OBSERVATION(rerun, scfg);
            near(r.efficiency_replaced, 20*counts./eta_cpc/128);
        end
        % A drawn diameter scale changes the factor and is stored
        a = smps_fixture('efficiency.csv', 'dW/dlogDp', 'Number', 3, false, false);
        scan = a.scans{1};
        o = INV.OBSERVATION(scan, scfg);
        draw_in_force = struct('cpc_diameter_scale_1', 1.5);
        o2 = INV.OBSERVATION(scan, scfg, struct(), draw_in_force);
        check(isequal(o2.efficiency_draw, draw_in_force) && ...
            all(abs(o2.efficiency_factor - o.efficiency_factor) > 1e-3));
        % The amplitude draw reaches the factor, 1/0.9 at every channel
        o9 = INV.OBSERVATION(scan, scfg, struct(), struct('cpc_scale_1', 0.9));
        near(o9.efficiency_factor, o.efficiency_factor/0.9);
        expect(@() INV.OBSERVATION(scan, scfg, struct(), struct('cpc_scale_1', 0.8)), ...
            'CPC_EFF:EfficiencyDraw', '');
        expect(@() INV.OBSERVATION(scan, scfg, struct(), struct('cpc_scale_1', NaN)), ...
            'CPC_EFF:EfficiencyDraw', '');
        % Imported observations keep the measured-data checks
        expect(@() INV.OBSERVATION(scan, soot_route_b_cfg(software, @(r) ...
            setfield(r, 'cpc', setfield(r.cpc, 'internal_equivalent_length_m', NaN)))), ...
            'CPC_EFF:UnrecordedInternalLoss', '');
        % Consumers read the replaced channels once and for the draw in force
        expect(@() INV.MOMENTS([], o2, [], [10, 10.4], scfg), ...
            'MOMENTS:EfficiencyReplaced', 'draw');
        sigma = 4*eye(3);
        expect(@() INV.MOMENTS([], o, sigma, [10, 10.4], scfg), ...
            'MOMENTS:EfficiencyReplaced', 'covariance_space');
        expect(@() INV.MOMENTS([], o, sigma, [10, 10.4], scfg, struct( ...
            'covariance_space', 'replacement', 'covariance_draw', draw_in_force)), ...
            'MOMENTS:EfficiencyReplaced', 'another efficiency draw');
        expect(@() INV.MOMENTS([], o, sigma, [10, 10.4], scfg, struct( ...
            'covariance_space', 'sideways')), ...
            'MOMENTS:EfficiencyReplaced', 'covariance_space');
        expect(@() INV.MOMENTS([], o2, [], [10, 10.4], scfg, ...
            struct('efficiency_draw', struct())), 'MOMENTS:EfficiencyReplaced', 'draw');
        twice = o;
        twice.efficiency_replaced_applications = 2;
        expect(@() INV.MOMENTS([], twice, [], [10, 10.4], scfg), ...
            'MOMENTS:EfficiencyReplaced', 'exactly once');
        bare = rmfield(o, {'efficiency_replaced', 'efficiency_replaced_applied'});
        expect(@() INV.MOMENTS([], bare, [], [10, 10.4], scfg), ...
            'MOMENTS:EfficiencyReplaced', 'efficiency_replaced');
        % Refusals
        expect(@() INV.OBSERVATION(scan, soot_route_b_cfg(software, @(r) ...
            setfield(r, 'observation', setfield(r.observation, ...
            'route_b_software_efficiency_file', NaN)))), ...
            'OBSERVATION:MissingSoftwareEfficiency', '');
        expect(@() INV.OBSERVATION(scan, soot_route_b_cfg(zeros(1, 7))), ...
            'OBSERVATION:ZeroDenominator', '');
        expect(@() INV.OBSERVATION(scan, soot_route_b_cfg(software, @(r) ...
            setfield(r, 'observation', setfield(r.observation, ...
            'route_b_software_efficiency_file_sha256', ['0' repmat('a', 1, 63)])))), ...
            'CPC_EFF:DigestMismatch', '');
    end

    function export_masses()
        % A fallback scan whose export carries the soot_fit replacement.
            % ...replaced takes the replaced channels, printed the channels...
            % ...as exported, each the mean of an export with those channels
        scfg = soot_route_b_cfg([0.3 0.55 0.8 0.92 0.97 0.99 1]);
        scfg.calibration.k_dm.enabled = false;
        scfg.si.calibration.k_dm.enabled = false;
        scfg.si.scan.aac_temperature_deg_c = 296.15;
        scfg.si.scan.aac_pressure_kpa = 101325;
        a = smps_fixture('masses.csv', 'dW/dlogDp', 'Number', 3, false, false);
        o = INV.OBSERVATION(a.scans{1}, scfg);
        check(isfield(o, 'efficiency_replaced') && ...
            numel(unique(round(o.efficiency_factor, 12))) == 3);
        scan = struct('scan_key', 'export_1', 'setpoint_nm', 10, ...
            'route', 'B', 'observation', [], 'config', scfg, ...
            'exclusion', 'F3: no complete raw record, MCC-off export as fallback', ...
            'export', o);
        chosen = scfg;
        chosen.total_mass.export_efficiency = 'replaced';
        replaced = INV.MASS(scan, [], struct('form', 'tandem'), chosen);
        chosen.total_mass.export_efficiency = 'printed';
        printed = INV.MASS(scan, [], struct('form', 'tandem'), chosen);
        plain_export = rmfield(o, {'efficiency_replaced', ...
            'efficiency_replaced_applied', 'efficiency_replaced_applications'});
        as_replaced = scan;
        as_replaced.export = plain_export;
        as_replaced.export.values = o.efficiency_replaced;
        reference = INV.MASS(as_replaced, [], struct('form', 'tandem'), chosen);
        as_printed = scan;
        as_printed.export = plain_export;
        exported = INV.MASS(as_printed, [], struct('form', 'tandem'), chosen);
        near(replaced.mean_mass_kg/reference.mean_mass_kg, 1);
        near(printed.mean_mass_kg/exported.mean_mass_kg, 1);
        check(isfinite(replaced.mean_mass_kg) && ...
            abs(replaced.mean_mass_kg/printed.mean_mass_kg-1) > 1e-6);
        check(all(ismember({'export_route', 'efficiency_replaced'}, replaced.flags)) && ...
            ~any(strcmp(replaced.flags, 'efficiency_as_exported')));
        check(all(ismember({'export_route', 'efficiency_as_exported'}, printed.flags)) && ...
            ~any(strcmp(printed.flags, 'efficiency_replaced')));
        % Without a replacement the export keeps its channels in both cases
        chosen.total_mass.export_efficiency = 'replaced';
        bare = INV.MASS(as_printed, [], struct('form', 'tandem'), chosen);
        near(bare.mean_mass_kg/exported.mean_mass_kg, 1);
        check(any(strcmp(bare.flags, 'efficiency_as_exported')));
        % A second application of the factor and an unknown choice stop
        twice = scan;
        twice.export.efficiency_replaced_applications = 2;
        expect(@() INV.MASS(twice, [], struct('form', 'tandem'), chosen), ...
            'MASS:ExportEfficiency', 'once');
        chosen.total_mass.export_efficiency = 'software';
        expect(@() INV.MASS(scan, [], struct('form', 'tandem'), chosen), ...
            'MASS:ExportEfficiency', 'replaced or printed');
    end

    function campaign_days()
        % Three repeats of one setpoint, 16:53 to 17:01 local time on 26 Jul...
            % ...2024, as the instrument database stores them in UTC. The...
            % ...campaign zone gives them one day, UTC splits them over two
        a = smps_fixture('days.csv', 'dW/dlogDp', 'Number', 3, false, false);
        scan = a.scans{1};
        local = cfg;
        local.campaigns.time_zone = 'America/Vancouver';
        utc = cfg;
        utc.campaigns.time_zone = 'UTC';
        stamps = datetime({'2024-07-26 23:53:18', '2024-07-26 23:57:23', ...
            '2024-07-27 00:01:29'}, 'InputFormat', 'yyyy-MM-dd HH:mm:ss', ...
            'TimeZone', 'UTC');
        in_zone = cell(1, 3);
        in_utc = cell(1, 3);
        for j = 1:3
            scan.timestamp = stamps(j);
            o = INV.OBSERVATION(scan, local);
            in_zone{j} = o.recorded_day;
            o = INV.OBSERVATION(scan, utc);
            in_utc{j} = o.recorded_day;
        end
        check(all(strcmp(in_zone, '2024-07-26')));
        check(isequal(in_utc, {'2024-07-26', '2024-07-26', '2024-07-27'}));
        % An export stamp is the clock of the instrument computer, so it...
            % ...falls on the day of its database repeats in UTC, 01:52 and...
            % ...01:55 on the next day
        scan.timestamp = datetime(2025, 2, 12, 17, 58, 8);
        o = INV.OBSERVATION(scan, local);
        exported = o.recorded_day;
        repeats = datetime(2025, 2, 13, [1 1], [52 55], 0, 'TimeZone', 'UTC');
        recorded = cell(1, 2);
        for j = 1:2
            scan.timestamp = repeats(j);
            o = INV.OBSERVATION(scan, local);
            recorded{j} = o.recorded_day;
        end
        check(strcmp(exported, '2025-02-12') && all(strcmp(recorded, '2025-02-12')));
    end

    function weight_errors()
        for weight = {'Surface', 'Volume', 'Mass', ''}
            a = smps_fixture('weight.csv', 'dW/dlogDp', weight{1}, 3, false, false);
            expect(@() INV.OBSERVATION(a.scans{1}, cfg), 'OBSERVATION:Weight');
        end
        a = smps_fixture('resolution.csv', 'Concentration (dW)', 'Number', 3, false, false);
        scan = a.scans{1};
        scan.data.scan = rmfield(scan.data.scan, 'channels_per_decade');
        expect(@() INV.OBSERVATION(scan, cfg), 'OBSERVATION:Resolution');
    end

    function dilution_rules()
        a = smps_fixture('dilution.csv', 'dW/dlogDp', 'Number', 3, false, false);
        scan = a.scans{1};
        scan.data.scan.software_dilution_factor = 2;
        scan.campaign_dilution_factor = 20;
        obs = INV.OBSERVATION(scan, cfg);
        near(obs.values, [10; 20; 30]);
        near(scan.channels.values, [1; 2; 3]);
        expect(@() INV.OBSERVATION(obs, cfg), 'OBSERVATION:AlreadyDiluted');
        scan = rmfield(scan, 'campaign_dilution_factor');
        expect(@() INV.OBSERVATION(scan, cfg), 'OBSERVATION:MissingCampaignDilution');
        scan.campaign_dilution_factor = NaN;
        scan.data.scan.software_dilution_factor = 1;
        obs = INV.OBSERVATION(scan, cfg);
        check(~obs.dilution_known);
        near(obs.values, scan.channels.values);
    end

    function selection_groups()
        a = smps_fixture('select.csv', 'dW/dlogDp', 'Number', 3, false, false);
        cases = repmat(case_row(1, [1 2], 'g1'), 1, 3);
        cases(2).group = 'removed'; cases(2).exclude = true;
        cases(2).reason = 'campaign exclusion'; cases(3).group = 'g2';
        out = INV.SELECT_SCANS(a, cases, cfg);
        check(isequal(out.case_indices, [1 3]));
        check(isequal(out.group_labels, {'g1', 'g2'}));
        check(isequal(out.group_members, {1, 2}));
        near(out.cases{1}.summary.mean, [2; 3; 4]);
        near(out.cases{1}.summary.variance, [2; 2; 2]);
        near(out.cases{1}.summary.n, [2; 2; 2]);
        near(out.cases{1}.scans{1}.campaign_dilution_factor, 20);
        check(~out.cases{1}.summary.dilution_applied);
    end

    function single_and_missing()
        a = smps_fixture('single.csv', 'dW/dlogDp', 'Number', 3, false, false);
        out = INV.SELECT_SCANS(a, case_row(1, 1, 'g'), cfg);
        near(out.cases{1}.summary.variance, zeros(3, 1));
        a.scans{2}.channels.values = [1; NaN; 3];
        out = INV.SELECT_SCANS(a, case_row(1, [1 2], 'g'), cfg);
        near(out.cases{1}.summary.n, [2; 1; 2]);
        near(out.cases{1}.summary.std, zeros(3, 1));
        a.scans{1}.channels.values(2) = NaN;
        out = INV.SELECT_SCANS(a, case_row(1, [1 2], 'g'), cfg);
        check(out.cases{1}.summary.n(2) == 0);
        check(isnan(out.cases{1}.summary.mean(2)));
    end

    function pooling()
        a = summary([10 20 30], [1 2 3; 3 4 5]);
        b = summary([20 30 40], [6 7 8]);
        c = summary([20 30 50], [8 9 10; 10 11 12]);
        ab = INV.POOL_SCANS({a, b});
        abc = INV.POOL_SCANS({ab, c});
        combined = INV.POOL_SCANS({a, b, c});
        near(ab.diameter_nm, [20; 30]);
        near(ab.mean, [4; 5]); near(ab.variance, [4; 4]);
        near(abc.mean, [6; 7]); near(abc.variance, [10; 10]);
        near(abc.n, [5; 5]); near(combined.variance, abc.variance);
        b.n(1) = 0; b.mean(1) = NaN; b.variance(1) = NaN;
        pooled = INV.POOL_SCANS({a, b});
        near(pooled.diameter_nm, 30);
        b.group = 'other';
        expect(@() INV.POOL_SCANS({a, b}), 'POOL_SCANS:Incompatible');
        b.group = 'g'; b.diameter_nm = [60; 70; 80];
        expect(@() INV.POOL_SCANS({a, b}), 'POOL_SCANS:CommonSupport');
    end

    function selection_errors()
        a = smps_fixture('errors.csv', 'dW/dlogDp', 'Number', 3, false, false);
        c = case_row(1, [1 1], 'g');
        expect(@() INV.SELECT_SCANS(a, c, cfg), 'SELECT_SCANS:Indices');
        c.indices = '1:2';
        expect(@() INV.SELECT_SCANS(a, c, cfg), 'SELECT_SCANS:Indices');
        c.indices = [1 2]; c.expected_count = 3;
        expect(@() INV.SELECT_SCANS(a, c, cfg), 'SELECT_SCANS:ScanCount');
        c.expected_count = []; c.indices = 8;
        expect(@() INV.SELECT_SCANS(a, c, cfg), 'SELECT_SCANS:MissingScan');
    end

    function exclusion_rules()
        a = smps_fixture('exclude.csv', 'dW/dlogDp', 'Number', 3, false, false);
        a.scans{1}.data.scan.valid = false;
        a.scans{2}.flags = {'diagnostic flag'};
        out = INV.SELECT_SCANS(a, case_row(1, [1 2], 'g'), cfg);
        check(out.cases{1}.accepted_count == 1);
        check(startsWith(out.excluded(1).reason, 'X1'));
        check(any(strcmp(out.cases{1}.scans{1}.flags, 'diagnostic flag')));
        a.scans{1}.data.scan.valid = true;
        c = case_row(1, [1 2], 'g');
        c.flow_checks = struct('field', 'dma_sheath_flow_lpm', 'setpoint_lpm', 4);
        a.scans{1}.data.scan.dma_sheath_flow_lpm = 4.4;
        out = INV.SELECT_SCANS(a, c, cfg);
        check(startsWith(out.excluded(1).reason, 'X2'));
        a.scans{1}.data.scan.dma_sheath_flow_lpm = 4;
        a.scans{1}.charger_concentration_cm3_inv = 2e6;
        out = INV.SELECT_SCANS(a, c, cfg);
        check(startsWith(out.excluded(1).reason, 'X3'));
        a.scans{1} = rmfield(a.scans{1}, 'charger_concentration_cm3_inv');
        a.scans{1}.timestamp = datetime(2025, 2, 4);
        out = INV.SELECT_SCANS(a, c, cfg);
        check(startsWith(out.excluded(1).reason, 'X4'));
    end

    function aac_headers()
        a = aac_fixture('a.sass', false, false, false);
        b = aac_fixture('b.sass', true, false, false);
        check(numel(a.scans) == 2);
        for j = 1:2
            near(a.scans{j}.channels.values, b.scans{j}.channels.values);
            near(a.scans{j}.conditions.aac_speed_rad_s, ...
                b.scans{j}.conditions.aac_speed_rad_s);
            near(a.scans{j}.row_spacing_s, 2.1);
            near(a.scans{j}.readings_per_row, 3);
        end
        near(a.scans{1}.channels.diameter_nm, [300; 200; 100]);
        near(a.scans{2}.channels.diameter_nm, [100; 200; 300]);
        near([a.scans{1}.scan_constant_s a.scans{2}.scan_constant_s], [10 -10]);
        check(a.scans{2}.lag_warning && ~a.scans{1}.lag_warning);
        near(a.scans{1}.lag_percent, [1; 2; 4]);
    end

    function aac_fallback()
        a = aac_fixture('missing.sass', false, true, false);
        check(strcmp(a.scans{1}.preferred_route, 'B'));
        check(~isempty(a.report));
        acfg = aac_config(); acfg.aac_1d.route = 'auto';
        expect(@() INV.OBSERVATION(a.scans{1}, acfg), 'OBSERVATION:MissingCorrection');
    end

    function aac_exposure()
        a = aac_fixture('exposure.sass', false, false, false);
        acfg = aac_config(); acfg.aac_1d.route = 'A';
        o = INV.OBSERVATION(a.scans{1}, acfg);
        near(o.values, [40; 80; 120]);
        near(o.variants{1}.approximate_counts, [21; 42; 63]);
        near(o.variants{2}.approximate_counts, [7; 14; 21]);
        near(o.variants{1}.sample_volume_cm3, 0.525);
        near(o.variants{2}.sample_volume_cm3, 0.175);
        near(o.variants{1}.poisson_variance_cm6_inv, 400*[2; 4; 6]/10.5);
        near(o.variants{2}.poisson_variance_cm6_inv, 400*[2; 4; 6]/3.5);
        acfg.aac_1d.row_operation = 'subsampled';
        single = INV.OBSERVATION(a.scans{1}, acfg);
        check(isscalar(single.variants));
        near(single.variants{1}.approximate_counts, [7; 14; 21]);
        readings = [1 2 3; 3 4 5; 5 6 7];
        near(mean(readings, 2), [2; 4; 6]);
        near(readings(:, 3), [3; 5; 7]);
    end

    function aac_cancellation()
        a = aac_fixture('factors.sass', false, false, false);
        acfg = aac_config(); acfg.aac_1d.route = 'B';
        factors = struct('beta_ideal_ratio', 0.2, 'beta_nonideal_ratio', 0.1, ...
            'software_efficiency_ratio', 0.8, 'counting_efficiency_ratio', 0.5, ...
            'tube_penetration_ratio', 0.25);
        source = [100; 200; 300];
        scan = a.scans{1};
        scan.channels.values = source * 0.5 * 0.25 * 0.1 / (0.8 * 0.2);
        o = INV.OBSERVATION(scan, acfg, factors);
        near(o.values, 20 * source);
        check(~isequal(o.values, scan.corrected_spectrum.values));
        bad = factors; bad.beta_nonideal_ratio = 0;
        expect(@() INV.OBSERVATION(scan, acfg, bad), 'OBSERVATION:CorrectionShape');
    end

    function aac_step()
        a = aac_fixture('step.aacs', true, false, true);
        near(a.scans{1}.averaging_period_s, 2);
        check(isempty(a.scans{1}.scan_constant_s));
        check(isempty(a.scans{1}.readings_per_row));
        acfg = aac_config(); acfg.aac_1d.route = 'A';
        o = INV.OBSERVATION(a.scans{1}, acfg);
        near(o.variants{1}.approximate_counts, [20; 40; 60]);
    end

    function database_roundtrip()
        [path, dbcfg] = database_fixture('roundtrip');
        a = INV.READ_SMPS_DB(path, dbcfg);
        dbcfg.inputs.database_reader = 'csv';
        b = INV.READ_SMPS_DB('', dbcfg);
        check(numel(a.scans) == 2 && isscalar(a.excluded));
        for j = 1:2
            scan = a.scans{j};
            check(isempty(scan.record.name) && isempty(scan.record.description));
            check(isnan(scan.record.aerosolRH) && isnan(scan.record.aerosolTemp));
            check(isnan(scan.run_header.errorCode));
            for key = {'description', 'interval', 'cpcD50Setting', 'location'}
                check(isempty(scan.run_header.(key{1})));
            end
            for key = {'name', 'productRevision', 'calibrationDate', ...
                    'impactorModel', 'rhtModel', 'rhtSerial'}
                check(isempty(scan.device.(key{1})));
            end
        end
        near(a.scans{1}.channels.values, [1; 3; 5; 7]);
        near(a.scans{1}.dead_time.values, [0; 1; 0; 2]);
        check(strcmp(a.scans{1}.dead_time.unit, 'unknown'));
        near(a.scans{1}.data.scan.bin_time_s, 0.02);
        % The stored scan time of 80 ms is the whole count array, so the...
        %     ...two holds of 20 ms leave a ramp of 40 ms that starts at 20 ms
        d = a.scans{1}.data.scan;
        near([d.low_hold_s d.count_duration_s d.ramp_start_s ...
            d.ramp_duration_s d.high_hold_s d.retrace_time_s], ...
            [0.02 0.08 0.02 0.04 0.02 0.04]);
        check(strcmp(d.scan_mode, 'wide_range') && ~isfield(d, 'up_time_s'));
        near(a.scans{1}.raw_timing.tUp, 80);
        % Annulus volume of the registry column over 4 plus 0.6 L/min (s)
        near(d.column_transit_s, pi*(0.01961^2-0.00937^2)*0.44369/(4.6/60000));
        near(a.scans{1}.column_transit.value_s, d.column_transit_s);
        check(strcmp(a.scans{1}.column_transit.dma_registry_id, '3081a'));
        % Detector interval of every count, and the hold convention of the...
        %     ...instrument, the transit time of 5.4 s plus 3 s rounded up....
        %     ...The recorded holds of 20 ms differ from it and stay in use
        near(a.scans{1}.channels.bin_start_s, [0; 0.02; 0.04; 0.06]);
        near(a.scans{1}.channels.bin_end_s, [0.02; 0.04; 0.06; 0.08]);
        hold = a.scans{1}.hold_check;
        check(hold.checked && hold.convention_hold_s == 9 && ~hold.low_hold_agrees && ...
            ~hold.high_hold_agrees && hold.low_hold_s == d.low_hold_s);
        check(any(contains(a.scans{1}.flags, 'A recorded hold differs')));
        check(strcmp(a.scans{1}.timestamp.TimeZone, 'UTC'));
        check(isequaln(a.scans{1}.data, b.scans{1}.data));
        check(isequaln(a, b));
        near(a.scans{1}.channels.values, b.scans{1}.channels.values);
        check(a.scans{1}.data.scan.mcc_on && ~a.scans{1}.data.scan.dlc_on);
        near(a.scans{1}.data.scan.software_dilution_factor, 2);
        check(a.scans{1}.neutralizer_xray);
        check(a.scans{2}.run_id == 2 && a.scans{2}.scan_index == 3);
        check(~a.scans{2}.data.scan.mcc_on && a.scans{2}.data.scan.dlc_on);
        near(a.scans{2}.channels.values, [2; 4; 6; 8]);
        out = INV.SELECT_SCANS(a, case_row(1, [1 2], 'g'), cfg);
        check(out.cases{1}.accepted_count == 1 && numel(out.excluded) == 2);
    end

    function database_errors()
        required_nulls = {
            'CatenaDataRecord', 'tUp', 'InvalidNumber';
            'CatenaDataRecord', 'isValid', 'InvalidNumber';
            'CatenaDataRecord', 'wideRangeScanMode', 'ScanMode';
            'CatenaDataRecord', 'timestamp', 'Timestamp';
            'CatenaDataRecord', 'hvPolarity', 'MissingField';
            'CatenaDataRecord', 'vLow', 'InvalidNumber';
            'CatenaDataRecord', 'timeDelay', 'InvalidNumber';
            'CatenaHeaderRecord', 'parentId', 'InvalidNumber';
            'CatenaDeviceRecord', 'parentId', 'InvalidNumber'};
        for j = 1:size(required_nulls, 1)
            [null_path, null_cfg] = database_fixture(sprintf('null_%d', j), ...
                required_nulls{j, 1}, required_nulls{j, 2});
            suffix = ['READ_SMPS_DB:' required_nulls{j, 3}];
            expect(@() INV.READ_SMPS_DB(null_path, null_cfg), suffix);
            null_cfg.inputs.database_reader = 'csv';
            expect(@() INV.READ_SMPS_DB('', null_cfg), suffix);
        end
        [path, dbcfg] = database_fixture('db_errors');
        db = sqlite(path, 'connect');
        close_db = onCleanup(@() close(db));
        exec(db, 'UPDATE CatenaDataRecord SET countsData = X''0102'' WHERE id=1');
        expect(@() INV.READ_SMPS_DB(path, dbcfg), 'READ_SMPS_DB:UndocumentedBlob');
        exec(db, 'UPDATE CatenaDataRecord SET countsData = X''312C332C352C37'' WHERE id=1');
        expect(@() INV.READ_SMPS_DB(path, dbcfg), 'READ_SMPS_DB:UndocumentedBlob');
        exec(db, 'UPDATE CatenaDataRecord SET countsData = ''1,2'' WHERE id=1');
        short = INV.READ_SMPS_DB(path, dbcfg);
        check(isscalar(short.scans) && numel(short.excluded) == 2);
        x6 = short.excluded(startsWith({short.excluded.reason}, 'X6'));
        check(isscalar(x6) && x6.counts_length == 2 && x6.dead_length == 4);
        check(x6.expected_length == 4);
        exec(db, 'UPDATE CatenaDataRecord SET countsData = ''1,3,5,7'', tUp=90 WHERE id=1');
        expect(@() INV.READ_SMPS_DB(path, dbcfg), 'READ_SMPS_DB:UndocumentedBinLayout');
        exec(db, 'ALTER TABLE CatenaDataRecord RENAME COLUMN sheathFlow TO missingFlow');
        expect(@() INV.READ_SMPS_DB(path, dbcfg), 'READ_SMPS_DB:MissingColumn', 'sheathFlow');
        dbcfg.inputs.database_reader = 'csv';
        csv = fullfile(dbcfg.inputs.csv_fallback_dir, 'CatenaDataRecord.csv');
        write(csv, strrep(fileread(csv), 'sheathFlow', 'missingFlow'));
        expect(@() INV.READ_SMPS_DB('', dbcfg), 'READ_SMPS_DB:MissingColumn', 'sheathFlow');
    end

    function nullable_metadata()
        % A null optional value of the first run leaves both scans readable...
            % ...from the database and from the csv tables. The scan data omit...
            % ...the value, the raw record and run header keep NaN
        optional = {
            'CatenaHeaderRecord', 'refMeanFreePath', 'reference_mean_free_path_nm';
            'CatenaHeaderRecord', 'refGasTemperature', 'reference_temperature_k';
            'CatenaHeaderRecord', 'tubeLength', '';
            'CatenaHeaderRecord', 'multiChargeCorrection', 'mcc_on';
            'CatenaDataRecord', 'gasViscosity', 'logged_viscosity_pa_s';
            'CatenaDataRecord', 'sheathFlow', 'dma_sheath_flow_lpm'};
        for j = 1:size(optional, 1)
            [null_path, null_cfg] = database_fixture(sprintf('optional_%d', j), ...
                optional{j, 1}, optional{j, 2});
            for reader = {'sqlite', 'csv'}
                null_cfg.inputs.database_reader = reader{1};
                a = INV.READ_SMPS_DB(null_path, null_cfg);
                check(numel(a.scans) == 2);
                raw = a.scans{1}.record;
                if strcmp(optional{j, 1}, 'CatenaHeaderRecord')
                    raw = a.scans{1}.run_header;
                end
                check(isnan(raw.(optional{j, 2})));
                if ~isempty(optional{j, 3})
                    check(~isfield(a.scans{1}.data.scan, optional{j, 3}) && ...
                        isfield(a.scans{2}.data.scan, optional{j, 3}));
                end
            end
        end
        % The reference mean free path of 60 nm reaches the configuration of...
            % ...the second scan, the first stays unresolved
        [null_path, null_cfg] = database_fixture('optional_mfp', ...
            'CatenaHeaderRecord', 'refMeanFreePath');
        a = INV.READ_SMPS_DB(null_path, null_cfg);
        first = UTILS.LOAD_MAIN_INV_CONFIG(config_file, a.scans{1}.data);
        second = UTILS.LOAD_MAIN_INV_CONFIG(config_file, a.scans{2}.data);
        check(isempty(first.scan.reference_mean_free_path_nm));
        near(second.scan.reference_mean_free_path_nm, 60);
    end

    function null_consumers()
        % Null metadata reaches the production consumers as an absent value....
            % ...The DMA transfer stops on a null sheath flow or gas...
            % ...temperature by name, and a campaign value of the same...
            % ...quantity gives the transfer of the complete record. A null...
            % ...impactor cut or window limit stops the support construction...
            % ...by name
        nozzle = struct('impactor_nozzle_cm', 0.071, 'impactor_flow_lpm', 0.6);
        z = logspace(-10, -6, 400);
        [full_path, full_cfg] = database_fixture('consumer_full');
        % The database holds no excess flow, an instrument record of 4 L/min...
            % ...is added to every scan
        data = INV.READ_SMPS_DB(full_path, full_cfg).scans{1}.data;
        data.scan.dma_excess_flow_lpm = 4;
        expected = INV.TFER_DMA(z, 1000, 1, ...
            UTILS.LOAD_MAIN_INV_CONFIG(config_file, data));
        check(any(expected > 0));
        nulls = {'sheathFlow', 'scan.dma_sheath_flow_lpm', ...
            'dma_sheath_flow_lpm', 4; 'gasTemperature', ...
            'scan.dma_temperature_deg_c', 'dma_temperature_deg_c', 24};
        for j = 1:size(nulls, 1)
            [null_path, null_cfg] = database_fixture(['consumer_' ...
                nulls{j, 1}], 'CatenaDataRecord', nulls{j, 1});
            data = INV.READ_SMPS_DB(null_path, null_cfg).scans{1}.data;
            data.scan.dma_excess_flow_lpm = 4;
            c = UTILS.LOAD_MAIN_INV_CONFIG(config_file, data);
            expect(@() INV.TFER_DMA(z, 1000, 1, c), ...
                'TFER_DMA:MissingRecordedInput', nulls{j, 2});
            filled = campaign_of(nulls(j, 3), nulls{j, 4});
            c = UTILS.LOAD_MAIN_INV_CONFIG(config_file, data, filled);
            check(strcmp(reading(c, nulls{j, 2}).source, 'campaign'));
            check(isequal(INV.TFER_DMA(z, 1000, 1, c), expected));
        end
        % The support construction names the first null input it needs
        for field = {'d50', 'scan.impactor_d50_nm'; ...
                'lowerSize', 'scan.window_min_nm'}'
            [null_path, null_cfg] = database_fixture(['consumer_' field{1}], ...
                'CatenaDataRecord', field{1});
            data = INV.READ_SMPS_DB(null_path, null_cfg).scans{1}.data;
            data.instruments = nozzle;
            c = UTILS.LOAD_MAIN_INV_CONFIG(config_file, data);
            expect(@() INV.GRID_RULE(struct(), c, 1000), ...
                'GRID_RULE:MissingRecordedInput', field{2});
        end
    end

    function row = reading(c, path)
        % Reading record of one resolved path
        row = c.reading(strcmp({c.reading.path}, path));
    end

    function campaign = campaign_of(keys, values)
        % Campaign record of scan values with a synthetic reason each
        campaign = struct('values', struct('scan', struct()), ...
            'reasons', struct('scan', struct()));
        for m = 1:numel(keys)
            campaign.values.scan.(keys{m}) = values(m);
            campaign.reasons.scan.(keys{m}) = 'Synthetic campaign record';
        end
    end

    function malformed_metadata()
        % A value that is present but not a finite number is refused with...
            % ...its field by the database and by the csv tables. A null of...
            % ...the same fields is omitted, see nullable_metadata
        targets = {'CatenaHeaderRecord', 'refMeanFreePath', 'id=11';
            'CatenaDataRecord', 'gasViscosity', 'id=1'};
        for j = 1:size(targets, 1)
            [db_path, dbcfg] = database_fixture(sprintf('malformed_%d', j));
            db = sqlite(db_path, 'connect');
            close_db = onCleanup(@() close(db));
            % Text that does not convert, empty or blank text, complex text,...
                % ...text and real infinities and binary storage
            for value = {'''abc''', '''''', '''   ''', '''1+2i''', ...
                    '''Inf''', '9e999', 'X''01'''}
                exec(db, ['UPDATE ' targets{j, 1} ' SET "' targets{j, 2} ...
                    '" = ' value{1} ' WHERE ' targets{j, 3}]);
                expect(@() INV.READ_SMPS_DB(db_path, dbcfg), ...
                    'READ_SMPS_DB:InvalidNumber', targets{j, 2});
            end
            delete(close_db);
            csvcfg = dbcfg;
            csvcfg.inputs.database_reader = 'csv';
            csv = fullfile(csvcfg.inputs.csv_fallback_dir, ...
                [targets{j, 1} '.csv']);
            original = fileread(csv);
            for value = {'abc', '1+2i', 'Inf'}
                write(csv, with_cell(original, targets{j, 2}, value{1}));
                expect(@() INV.READ_SMPS_DB('', csvcfg), ...
                    'READ_SMPS_DB:InvalidNumber', targets{j, 2});
            end
            % A blank csv cell is a missing value and the import goes on
            write(csv, with_cell(original, targets{j, 2}, '   '));
            a = INV.READ_SMPS_DB('', csvcfg);
            check(numel(a.scans) == 2);
            % A number written as text in the csv table is read
            write(csv, with_cell(original, targets{j, 2}, '7e-8'));
            a = INV.READ_SMPS_DB('', csvcfg);
            check(numel(a.scans) == 2);
        end
    end

    function text = with_cell(text, column, value)
        % Csv text with the cell of the first data row in the named column...
            % ...replaced by value
        rows = strsplit(strrep(text, sprintf('\r\n'), newline), newline);
        header = strsplit(rows{1}, ',');
        cells = regexp(rows{2}, '"(?:[^"]|"")*"', 'match');
        cells{strcmp(header, column)} = ['"' value '"'];
        rows{2} = strjoin(cells, ',');
        text = strjoin(rows, newline);
    end

    function raw_observation()
        [path, dbcfg] = database_fixture('raw');
        a = INV.READ_SMPS_DB(path, dbcfg);
        acfg = route_a(UTILS.LOAD_MAIN_INV_CONFIG(config_file, a.scans{1}.data));
        acfg.scan.dilution_factor = 20;
        acfg.scan.counter_inlet_flow_lpm = 0.9;
        acfg.scan.dma_aerosol_flow_lpm = 0.6;
        o = INV.OBSERVATION(a.scans{1}, acfg);
        near(o.sample_volume_cm3, 0.005*ones(4, 1));
        near(o.raw_concentration_cm3_inv, [200; 600; 1000; 1400]);
        check(o.provisional && o.charge_components && ~o.dead_time.used_in_exposure);
        near(o.values, [1; 3; 5; 7]);
        b = smps_fixture('refuse.csv', 'Raw Counts', 'Number', 3, false, false);
        expect(@() INV.OBSERVATION(b.scans{1}, acfg), 'OBSERVATION:RawSource');
        acfg.mode = 'tandem'; acfg.observation.route = 'A';
        tandem = INV.OBSERVATION(a.scans{1}, acfg);
        near(tandem.raw_concentration_cm3_inv, o.raw_concentration_cm3_inv);
    end

    function data_precedence()
        a = smps_fixture('precedence.csv', 'dW/dlogDp', 'Number', 3, false, false);
        campaign.values.scan.dma_sheath_flow_lpm = 8;
        campaign.reasons.scan.dma_sheath_flow_lpm = 'Synthetic recorded setpoint.';
        resolved = UTILS.LOAD_MAIN_INV_CONFIG(config_file, a.scans{1}.data, campaign);
        near(resolved.scan.dma_sheath_flow_lpm, 4);
        check(~isempty(resolved.reading));
    end

    function route_contract()
        a = smps_fixture('contract.csv', 'dW/dlogDp', 'Number', 3, false, true);
        o = INV.OBSERVATION(a.scans{1}, cfg);
        check(o.reduced && any(strcmp(o.allowed_consumers, 'MOMENTS')));
        check(~any(strcmp(o.allowed_consumers, 'KERNEL_1D')));
        acfg = cfg; acfg.smps_1d.route = 'A';
        expect(@() INV.OBSERVATION(a.scans{1}, acfg), 'OBSERVATION:RawSource');
    end

    function aac_distinct_nodes()
        a = aac_fixture('distinct.sass', false, false, false);
        a.scans{2}.channels.diameter_nm = [110; 210; 310];
        check(isempty(intersect(a.scans{1}.channels.diameter_nm, ...
            a.scans{2}.channels.diameter_nm)));
        out = INV.SELECT_SCANS(a, case_row(1, [1 2], 'g'), cfg);
        check(out.cases{1}.accepted_count == 2 && isempty(out.cases{1}.summary));
        check(numel(out.cases{1}.scans) == 2);
    end

    function counting_sources()
        [path, dbcfg] = database_fixture('counting');
        a = INV.READ_SMPS_DB(path, dbcfg);
        scan = a.scans{1};
        c = route_a(UTILS.LOAD_MAIN_INV_CONFIG(config_file, scan.data));
        c.scan.dilution_factor = 20;
        o = INV.OBSERVATION(scan, c);
        near(o.sample_volume_cm3, 0.005*ones(4, 1));
        check(strcmp(o.counting_flow_source, 'data'));
        campaign.values.scan.counting_flow_lpm = 0.6;
        campaign.reasons.scan.counting_flow_lpm = 'Synthetic per-scan record';
        c = UTILS.LOAD_MAIN_INV_CONFIG(config_file, scan.data, campaign);
        near(c.scan.counting_flow_lpm, 0.3);
        scan.data.scan = rmfield(scan.data.scan, 'counting_flow_lpm');
        c = route_a(UTILS.LOAD_MAIN_INV_CONFIG(config_file, scan.data, campaign));
        c.scan.dilution_factor = 20;
        o = INV.OBSERVATION(scan, c);
        near(o.sample_volume_cm3, 0.01*ones(4, 1));
        check(strcmp(o.counting_flow_source, 'campaign'));
        c = UTILS.LOAD_MAIN_INV_CONFIG(config_file, scan.data);
        c.mode = 'smps_1d'; c.smps_1d.route = 'A';
        check(isempty(c.scan.counting_flow_lpm));
        expect(@() INV.OBSERVATION(scan, c), 'OBSERVATION:MissingRecordedInput');
        c.scan.counting_flow_lpm = 0.3;
        expect(@() INV.OBSERVATION(scan, c), 'OBSERVATION:MissingRecordedInput');
        reduced = smps_fixture('missing_flow.csv', 'dW/dlogDp', 'Number', 3, false, false);
        c.smps_1d.route = 'B';
        expect(@() INV.OBSERVATION(reduced.scans{1}, c), ...
            'OBSERVATION:MissingRecordedInput');
        a = aac_fixture('counting.sass', false, false, false);
        scan = a.scans{1};
        c = UTILS.LOAD_MAIN_INV_CONFIG(config_file, scan.data);
        c.mode = 'aac_1d'; c.aac_1d.route = 'A'; c.scan.dilution_factor = 20;
        o = INV.OBSERVATION(scan, c);
        near(o.variants{1}.approximate_counts, [21; 42; 63]);
        check(strcmp(o.counting_flow_source, 'registry'));
        check(any(contains(o.report, 'aac_1d.counting_flow_lpm')) && ...
            any(contains(o.report, 'instrument registry')));
        c = UTILS.LOAD_MAIN_INV_CONFIG(config_file, scan.data, campaign);
        c.mode = 'aac_1d'; c.aac_1d.route = 'A';
        o = INV.OBSERVATION(scan, c);
        near(o.variants{1}.approximate_counts, [42; 84; 126]);
        check(strcmp(o.counting_flow_source, 'campaign') && isempty(o.report));
        scan.data.scan.counting_flow_lpm = 0.9;
        c = UTILS.LOAD_MAIN_INV_CONFIG(config_file, scan.data, campaign);
        c.mode = 'aac_1d'; c.aac_1d.route = 'A';
        o = INV.OBSERVATION(scan, c);
        near(o.variants{1}.approximate_counts, [63; 126; 189]);
        check(strcmp(o.counting_flow_source, 'data') && isempty(o.report));
    end

    function polarity_signs()
        smps_fixture('polarity.csv', 'dW/dlogDp', 'Number', 3, false, false);
        file = fullfile(folder, 'polarity.csv');
        original = fileread(file);
        [path, dbcfg] = database_fixture('polarity');
        db = sqlite(path, 'connect');
        close_db = onCleanup(@() close(db));
        csv = fullfile(dbcfg.inputs.csv_fallback_dir, 'CatenaDataRecord.csv');
        original_csv = fileread(csv);
        hv = {'Negative', 'Positive'}; particle = {'positive', 'negative'};
        for j = 1:2
            write(file, strrep(original, 'HV Polarity,Negative', ['HV Polarity,' hv{j}]));
            a = INV.READ_SMPS(file);
            exec(db, ['UPDATE CatenaDataRecord SET hvPolarity = ' ...
                char(39) hv{j} char(39)]);
            b = INV.READ_SMPS_DB(path, dbcfg);
            write(csv, strrep(original_csv, 'Negative', hv{j}));
            csvcfg = dbcfg; csvcfg.inputs.database_reader = 'csv';
            d = INV.READ_SMPS_DB('', csvcfg);
            for imported = {a, b, d}
                scan = imported{1}.scans{1};
                check(strcmp(scan.data.scan.particle_polarity, particle{j}));
                c = UTILS.LOAD_MAIN_INV_CONFIG(config_file, scan.data);
                check(strcmp(c.scan.particle_polarity, particle{j}));
            end
        end
    end

    function voltage_holds()
        [path, dbcfg] = database_fixture('holds');
        a = INV.READ_SMPS_DB(path, dbcfg); scan = a.scans{1};
        c = route_a(UTILS.LOAD_MAIN_INV_CONFIG(config_file, scan.data));
        % Four bins of 20 ms on the clock of the count array, one in the low...
        %     ...hold, two on the ramp of 40 ms from 10 V to 100 V and one in...
        %     ...the high hold
        o = INV.OBSERVATION(scan, c);
        near(o.classifier_time_s, [0.01; 0.03; 0.05; 0.07]);
        near(o.voltage_v, [10; 10*10^0.25; 10*10^0.75; 100]);
        near(o.commanded_voltage_v, o.voltage_v);
        check(isequal(o.outside_ramp, [true; false; false; true]));
        check(any(contains(o.flags, 'recorded voltage holds')));
        check(o.masked_bins == 0 && isequal(o.record_bins, (1:4)'));
        % A delay of one bin moves the first bin before the count array,...
        %     ...where no voltage is recorded, so that bin is left out
        scan.data.scan.delay_s = 0.02;
        o = INV.OBSERVATION(scan, c);
        near(o.classifier_time_s, [0.01; 0.03; 0.05]);
        near(o.voltage_v, [10; 10*10^0.25; 10*10^0.75]);
        check(o.masked_bins == 1 && isequal(o.record_bins, [2; 3; 4]) && ...
            isequal(o.values, [3; 5; 7]) && isequal(o.time_s, [0.02; 0.04; 0.06]));
        check(any(contains(o.flags, '1 bins before the covered voltage history')));
        % Bins that leave the classifier after the array, or all before it
        scan.data.scan.delay_s = -0.02;
        expect(@() INV.OBSERVATION(scan, c), 'OBSERVATION:TimingSupport', 'exceed');
        scan.data.scan.delay_s = 0.1;
        expect(@() INV.OBSERVATION(scan, c), 'OBSERVATION:TimingSupport', ...
            'No counting bin');
        % The column transit of 5.4 s is longer than this scan of 80 ms
        scan.data.scan.delay_s = 0;
        plug = c; plug.dma_scan.model = 'plug_transit_average';
        expect(@() INV.OBSERVATION(scan, plug), 'OBSERVATION:TimingSupport', ...
            'No counting bin');
        other = c; other.dma_scan.model = 'laminar';
        expect(@() INV.OBSERVATION(scan, other), 'OBSERVATION:TransitModel');
        other = c; other.dma_scan.prehistory = 'steady';
        expect(@() INV.OBSERVATION(scan, other), 'OBSERVATION:Prehistory');
        adjusted = scan; adjusted.data.scan.delay_adjustment_s = 0.1;
        expect(@() INV.OBSERVATION(adjusted, c), 'OBSERVATION:DelayAdjustment');
        unlabeled = scan;
        unlabeled.data.scan = rmfield(unlabeled.data.scan, 'scan_mode');
        expect(@() INV.OBSERVATION(unlabeled, c), 'OBSERVATION:ScanMode');
        uneven = scan; uneven.data.scan.ramp_duration_s = 0.05;
        expect(@() INV.OBSERVATION(uneven, c), 'OBSERVATION:History');
    end

    function counter_range()
        near(cfg.exclusion.counter_limit_cm3_inv, 200000);
        a = aac_fixture('range.sass', false, false, false);
        a.scans{1}.counter_cm3_inv = [199999; 200000; 1];
        a.scans{2}.counter_cm3_inv = [200001; 1; 1];
        c = case_row(1, [1 2], 'g'); c.dilution_factor = 100;
        out = INV.SELECT_SCANS(a, c, cfg);
        check(out.cases{1}.accepted_count == 1);
        check(out.cases{1}.scans{1}.scan_index == 1);
        check(startsWith(out.excluded(1).reason, 'X3'));
        [path, dbcfg] = database_fixture('range');
        a = INV.READ_SMPS_DB(path, dbcfg);
        a.scans{1}.channels.values = [19999; 20000; 1; 1];
        a.scans{2}.channels.values = [20001; 1; 1; 1];
        c.indices = [1 3];
        out = INV.SELECT_SCANS(a, c, cfg);
        check(out.cases{1}.accepted_count == 1);
        check(out.cases{1}.scans{1}.scan_index == 1);
        check(any(startsWith({out.excluded.reason}, 'X3')));
        check(any(contains(out.report, 'X3 counter check unresolved')));
        % 15000 counts in a 0.020 s bin with 10000 us dead time at 0.3 L/min,...
            % ...5 cm^3/s. Nominal time gives 150000 cm^-3, below the limit,...
            % ...the live time of 0.010 s gives 300000 cm^-3, above it
        q = 0.3*1000/60;
        nominal = 15000/(q*0.020);
        live = 15000/(q*(0.020-10000e-6));
        near([q, nominal, live], [5, 150000, 300000]);
        check(nominal < 200000 && live > 200000);
        dead = a;
        dead.scans{1}.channels.values = [15000; 1; 1; 1];
        dead.scans{1}.dead_time.values = [10000; 0; 0; 0];
        out = INV.SELECT_SCANS(dead, c, cfg);
        check(out.cases{1}.accepted_count == 1 && any(contains(out.report, ...
            'Case 1 scan 1: X3 counter check unresolved')));
        live_cfg = cfg;
        live_cfg.observation.dead_time_unit = 'microsecond';
        out = INV.SELECT_SCANS(dead, c, live_cfg);
        check(isempty(out.cases) && ...
            sum(startsWith({out.excluded.reason}, 'X3')) == 2);
        % The observation uses the same live time, its detector concentration...
            % ...is the dilution-corrected value times the dilution
        ocfg = UTILS.LOAD_MAIN_INV_CONFIG(config_file, dead.scans{1}.data);
        ocfg = route_a(ocfg);
        ocfg.scan.dilution_factor = 20;
        ocfg.observation.dead_time_unit = 'microsecond';
        o = INV.OBSERVATION(dead.scans{1}, ocfg);
        near(o.raw_concentration_cm3_inv(1)/o.dilution_factor_ratio, live);
        a.scans{1}.data.scan = rmfield(a.scans{1}.data.scan, 'counting_flow_lpm');
        campaign.values.scan.counting_flow_lpm = 0.3;
        campaign.reasons.scan.counting_flow_lpm = 'Synthetic scan record';
        resolved = UTILS.LOAD_MAIN_INV_CONFIG(config_file, struct(), campaign);
        out = INV.SELECT_SCANS(a, c, resolved);
        check(out.cases{1}.accepted_count == 1);
        resolved = UTILS.LOAD_MAIN_INV_CONFIG(config_file);
        expect(@() INV.SELECT_SCANS(a, c, resolved), 'SELECT_SCANS:MissingRecordedInput');
    end

    function scan_modes()
        % A record of the normal scan mode with holds of 0.5 s and 3.5 s, a...
        %     ...ramp of 180 s and 9200 bins is refused, never read on the...
        %     ...wide-range clock
        [path, dbcfg] = database_fixture('modes');
        db = sqlite(path, 'connect');
        close_db = onCleanup(@() close(db));
        list = strjoin(repmat({'0'}, 1, 9200), ',');
        exec(db, ['UPDATE CatenaDataRecord SET tLow=500, tUp=180000, ' ...
            'tHigh=3500, countsData=''' list ''', deadTimeData=''' list ...
            ''', wideRangeScanMode=0 WHERE id=1']);
        % A read of the whole database sets it aside with its mode and...
        %     ...reason and reads the wide-range records beside it
        r = INV.READ_SMPS_DB(path, dbcfg);
        check(isscalar(r.scans) && r.scans{1}.record_id == 3 && ...
            numel(r.excluded) == 2);
        x7 = r.excluded(startsWith({r.excluded.reason}, 'X7'));
        check(isscalar(x7) && x7.record_id == 1 && strcmp(x7.scan_mode, 'normal') && ...
            contains(x7.reason, 'normal scan mode') && isempty(x7.scan));
        near(r.scans{1}.data.scan.count_duration_s, 0.08);
        % Asked for by its id it is refused, the others stay readable
        named = dbcfg; named.inputs.record_ids = 1;
        expect(@() INV.READ_SMPS_DB(path, named), ...
            'READ_SMPS_DB:UnsupportedScanMode', 'normal scan mode');
        named.inputs.record_ids = [1 3];
        expect(@() INV.READ_SMPS_DB(path, named), ...
            'READ_SMPS_DB:UnsupportedScanMode');
        named.inputs.record_ids = 3;
        r = INV.READ_SMPS_DB(path, named);
        check(isscalar(r.scans) && r.scans{1}.record_id == 3 && isempty(r.excluded));
        % An unknown mode
        exec(db, 'UPDATE CatenaDataRecord SET wideRangeScanMode=2 WHERE id=1');
        expect(@() INV.READ_SMPS_DB(path, dbcfg), 'READ_SMPS_DB:ScanMode', ...
            'unknown scan mode');
        % A nonzero delay adjustment and holds that leave no ramp
        exec(db, ['UPDATE CatenaDataRecord SET tLow=20, tUp=80, tHigh=20, ' ...
            'countsData=''1,3,5,7'', deadTimeData=''0,1,0,2'', ' ...
            'wideRangeScanMode=1, timeDelayAdjustment=0.1 WHERE id=1']);
        expect(@() INV.READ_SMPS_DB(path, dbcfg), 'READ_SMPS_DB:DelayAdjustment');
        exec(db, ['UPDATE CatenaDataRecord SET timeDelayAdjustment=0, ' ...
            'tLow=40, tHigh=40 WHERE id=1']);
        expect(@() INV.READ_SMPS_DB(path, dbcfg), 'READ_SMPS_DB:RampDuration');
        % Voltage limits that do not rise
        exec(db, 'UPDATE CatenaDataRecord SET tLow=20, tHigh=20, vHigh=5 WHERE id=1');
        expect(@() INV.READ_SMPS_DB(path, dbcfg), 'READ_SMPS_DB:VoltageRange');
        exec(db, 'UPDATE CatenaDataRecord SET vHigh=100 WHERE id=1');
        % A record without a positive flow is read, without a transit time...
        %     ...and without a hold check
        exec(db, 'UPDATE CatenaDataRecord SET sheathFlow=0 WHERE id=3');
        r = INV.READ_SMPS_DB(path, dbcfg);
        zero = r.scans{cellfun(@(s) s.record_id, r.scans) == 3};
        check(~zero.hold_check.checked && isnan(zero.column_transit.value_s) && ...
            ~isfield(zero.data.scan, 'column_transit_s') && ...
            ~any(contains(zero.flags, 'A recorded hold differs')));
        check(r.scans{1}.hold_check.checked);
        % A table without the mode column
        exec(db, ['ALTER TABLE CatenaDataRecord RENAME COLUMN ' ...
            'wideRangeScanMode TO otherMode']);
        expect(@() INV.READ_SMPS_DB(path, dbcfg), 'READ_SMPS_DB:MissingColumn', ...
            'wideRangeScanMode');
    end

    function scan_clock()
        % Count array of 120 s in 6000 bins, holds of 12 s, a ramp of 96 s...
        %     ...from 400 V to 9600 V, delay 1 s, flows 2.5 and 0.3 L/min. The...
        %     ...voltages below were integrated numerically beforehand
        [scan, c] = clock_fixture(120, 12, 0.02, [400, 9600], 1, [2.5, 0.3]);
        c.scan_response.enabled = false;
        o = INV.OBSERVATION(scan, c);
        tf = pi*(0.01961^2-0.00937^2)*0.44369/(2.8/60000);
        relative(o.column_transit_s, tf, 1e-13);
        relative(tf, 8.863822897322, 1e-12);
        % Bins that start before the transit time plus the delay are left out
        check(o.masked_bins == 494 && o.record_bins(1) == 495 && ...
            numel(o.values) == 5506 && abs(o.time_s(1)-9.88) < 1e-12);
        % Zero-based bins before, inside and after each end of the ramp
        bins = [550, 649, 650, 900, 1100, 3000, 5449, 5450, 5700, 5900, 5999];
        commanded = [400, 400, 400.1324408, 472.1606233, 539.0121654, ...
            1896.409769, 9596.822472, 9600, 9600, 9600, 9600];
        averaged = [400, 400, 400.0000747, 419.8298114, 467.1292598, ...
            1643.503706, 8316.985897, 8322.492559, 9344.718195, 9600, 9600];
        [~, at] = ismember(bins+1, o.record_bins);
        near(o.classifier_time_s(at), (bins'+0.5)*0.02-1);
        relative(o.commanded_voltage_v(at), commanded', 2e-9);
        relative(o.voltage_v(at), averaged', 2e-9);
        % A transit inside a hold sees a constant voltage
        relative(o.voltage_v(at([1, 2, 10, 11])), [400; 400; 9600; 9600], 1e-14);
        check(isequal(o.outside_ramp(at)', bins < 650 | bins >= 5450));
        % Inside the ramp the average equals the commanded voltage a lag...
        %     ...of tau_r ln(a/(1-exp(-a))) earlier, below half the transit time
        tau_r = 96/log(24);
        a = tf/tau_r;
        lag = tau_r*log(a/(1-exp(-a)));
        relative(lag, 4.323616148779, 1e-11);
        check(lag < tf/2 && lag > 0.97*tf/2);
        relative(o.voltage_v(at(6)), 400*exp((59.01-lag-12)/tau_r), 1e-12);
        % No step at either end of the ramp, and never faster than the ramp
        steps = diff(log(o.voltage_v));
        check(all(steps >= -1e-15) && max(steps) <= 0.02/tau_r*(1+1e-9));
        check(strcmp(o.transit_model, 'plug_transit_average') && ...
            isequal(o.history.ramp_start_s, 12) && ...
            isequal(o.history.ramp_duration_s, 96));
        % Detector intervals and the mask record of the bins that are kept
        near(o.bin_start_s(1), 9.88);
        near(o.bin_end_s-o.bin_start_s, 0.02*ones(5506, 1));
        check(o.mask.masked_bins == 494 && o.mask.record_bin_count == 6000 && ...
            o.mask.first_record_bin == 495 && o.mask.last_record_bin == 6000 && ...
            o.mask.uncovered_response_max_1 == 1e-8);
        relative(o.mask.longest_transit_s, tf, 1e-13);
        % With the mixing response on, a bin is used when at most 1e-8 of...
        %     ...its response lies before the count array at every mixing...
        %     ...time of the drawn terms, here 0.233 s to 0.39 s
        c.scan_response.enabled = true;
        near(c.scan_response.tau_s_s, 0.233);
        on = INV.OBSERVATION(scan, c);
        check(on.masked_bins == 833 && on.record_bins(1) == 834 && ...
            on.mask.envelope.mixing_min_s == 0.233 && ...
            on.mask.envelope.mixing_max_s == 0.39);
        near(on.voltage_v, o.voltage_v(340:end));
        % Without a mixing term the configured mixing time alone, then a...
        %     ...bound of 1e-3 and a bound outside [0, 1)
        plain = c; plain.uncertainty.kernel_term_ranges = {};
        one = INV.OBSERVATION(scan, plain);
        check(one.masked_bins == 696);
        loose = c; loose.dma_scan.uncovered_response_max_1 = 1e-3;
        one = INV.OBSERVATION(scan, loose);
        check(one.masked_bins == 608 && one.mask.uncovered_response_max_1 == 1e-3);
        loose.dma_scan.uncovered_response_max_1 = 1;
        expect(@() INV.OBSERVATION(scan, loose), 'OBSERVATION:UncoveredResponse');
        % Flow terms give the longest transit of the envelope. A uniform...
        %     ...term gives its lower limit, a truncated normal its stated...
        %     ...lower limit, and two terms multiply
        c.scan_response.enabled = false;
        term = struct('field', 'dma_sheath_scale_1', 'level', 'campaign', ...
            'distribution', 'uniform', 'parameters', [0.99, 1.01]);
        c.uncertainty.kernel_term_ranges = {term};
        one = INV.OBSERVATION(scan, c);
        check(one.masked_bins == 498);
        relative(one.mask.longest_transit_s, ...
            pi*(0.01961^2-0.00937^2)*0.44369/((0.99*2.5+0.3)/60000), 1e-13);
        relative(one.column_transit_s, tf, 1e-13);
        % A plain normal has no finite support and is refused, a normal...
        %     ...truncated at stated limits gives those limits
        term.distribution = 'normal'; term.parameters = [1, 0.005];
        c.uncertainty.kernel_term_ranges = {term};
        expect(@() INV.OBSERVATION(scan, c), 'OBSERVATION:DrawEnvelope');
        term.distribution = 'truncated_normal';
        term.parameters = [1, 0.005, 0.98, 1.02];
        c.uncertainty.kernel_term_ranges = {term};
        one = INV.OBSERVATION(scan, c);
        check(one.masked_bins == 502 && ...
            abs(one.mask.envelope.sheath_scale_min_1-0.98) < 1e-14);
        term.distribution = 'uniform'; term.parameters = [0.99, 1.01];
        second = term; second.field = 'dma_aerosol_scale_1';
        second.parameters = [0.95, 1];
        c.uncertainty.kernel_term_ranges = {term, second};
        one = INV.OBSERVATION(scan, c);
        check(one.masked_bins == 500);
        term.distribution = 'mode_triangle';
        c.uncertainty.kernel_term_ranges = {term};
        expect(@() INV.OBSERVATION(scan, c), 'OBSERVATION:DrawEnvelope');
        term.distribution = 'uniform'; term.parameters = [0, 1];
        c.uncertainty.kernel_term_ranges = {term};
        expect(@() INV.OBSERVATION(scan, c), 'OBSERVATION:DrawEnvelope');
        % Response on with a configured mixing time of zero. The drawn...
        %     ...mixing times still set the mask, 0.233 s to 0.39 s and then...
        %     ...0 to 0.39 s, whose lower end may be zero
        c.scan_response.enabled = true;
        c.scan_response.tau_s_s = 0;
        mixing = struct('field', 'tau_s_s', 'level', 'campaign', ...
            'distribution', 'uniform', 'parameters', [0.233, 0.39]);
        c.uncertainty.kernel_term_ranges = {mixing};
        one = INV.OBSERVATION(scan, c);
        check(one.masked_bins == 833 && one.mask.envelope.mixing_min_s == 0 && ...
            one.mask.envelope.mixing_max_s == 0.39);
        mixing.parameters = [0, 0.39];
        c.uncertainty.kernel_term_ranges = {mixing};
        one = INV.OBSERVATION(scan, c);
        check(one.masked_bins == 833 && one.mask.envelope.mixing_min_s == 0);
        mixing.distribution = 'cpc_deficit';
        c.uncertainty.kernel_term_ranges = {mixing};
        expect(@() INV.OBSERVATION(scan, c), 'OBSERVATION:DrawEnvelope');
        % Without a mixing term the zero mixing time alone, as with the...
        %     ...response off
        c.uncertainty.kernel_term_ranges = {};
        one = INV.OBSERVATION(scan, c);
        check(one.masked_bins == 494 && one.mask.envelope.mixing_max_s == 0);
        c.scan_response.enabled = false;
        c.scan_response.tau_s_s = 0.233;
        % The static diagnostic takes the commanded voltage at the exit time
        c.scan_response.enabled = false;
        c.dma_scan.model = 'static';
        s = INV.OBSERVATION(scan, c);
        check(s.masked_bins == 50 && s.column_transit_s == 0);
        near(s.voltage_v, s.commanded_voltage_v);
        [~, at] = ismember(bins+1, s.record_bins);
        relative(s.voltage_v(at), commanded', 2e-9);
    end

    function export_convention()
        % Four settings with the diameters of the instrument export at 10,...
        %     ...50 and 90 percent of the count array. Columns are sheath and...
        %     ...aerosol flow (L/min), count duration and each hold (s), low...
        %     ...and high voltage (V), delay (s), viscosity (Pa s), mean free...
        %     ...path (m), the three diameters of the export (nm) and the...
        %     ...three of a ramp stretched over the whole array (nm)
        rows = [15, 0.298, 180, 5, 123.357041, 9900.29597, 0.923633303, ...
            1.84863678e-5, 6.86218190e-8, 23.421, 62.316, 184.504, ...
            24.974, 63.046, 175.094; ...
            2.5, 0.301, 180, 12, 224.108317, 9941.55274, 1.10685813, ...
            1.85006072e-5, 6.86409604e-8, 72.383, 202.838, 758.881, ...
            86.659, 218.051, 683.358; ...
            2.5, 0.305, 120, 12, 412.581871, 9945.20476, 0.969544267, ...
            1.85053522e-5, 6.83988580e-8, 100.003, 241.557, 828.620, ...
            118.632, 267.876, 717.595; ...
            15, 0.312, 120, 5, 71.1762109, 3378.04095, 1.06371902, ...
            1.83053976e-5, 6.70520419e-8, 16.582, 39.651, 99.776, ...
            18.105, 40.316, 93.727];
        % Diameters of the transit average integrated beforehand, and of a...
        %     ...ramp stretched over the whole array, to six decimals (nm)
        direct = [23.411310, 62.288707, 184.408832; ...
            72.382468, 202.825054, 758.819006; ...
            100.002697, 241.564335, 828.652928; ...
            16.583284, 39.653609, 99.784543];
        earlier = [24.973962, 63.045309, 175.093379; ...
            86.658219, 218.049941, 683.352923; ...
            118.631274, 267.874709, 717.590283; ...
            18.104679, 40.315847, 93.726116];
        transit = [1.622349596, 8.860658376, 8.848022857, 1.620866256];
        share = [0.1, 0.5, 0.9];
        for j = 1:4
            v = rows(j, :);
            [scan, c] = clock_fixture(v(3), v(4), 0.02, v(5:6), v(7), v(1:2));
            c.scan_response.enabled = false;
            o = INV.OBSERVATION(scan, c);
            check(abs(o.column_transit_s/transit(j)-1) < 1e-9);
            for p = 1:3
                bin = floor(share(p)*v(3)/0.02);
                at = find(o.record_bins == bin+1);
                check(isscalar(at));
                % Tight check against the independent integral. The...
                %     ...fixture inputs carry nine digits
                d = mobility_diameter(o.voltage_v(at), v(1), v(8), v(9));
                check(abs(d/direct(j, p)-1) < 2e-6);
                % Loose relative check against the export. Its diameters...
                %     ...follow its channel map and are given to 0.001 nm....
                %     ...The direct average differs from them by up to...
                %     ...5.2e-4 of the diameter, 0.095 nm at most
                check(abs(d/v(9+p)-1) < 1e-3);
                % The ramp stretched from the start to the end of the array,...
                %     ...without transit, is off by 1 to 18 percent
                t = o.classifier_time_s(at);
                stretched = v(5)*exp(log(v(6)/v(5))*t/v(3));
                old = mobility_diameter(stretched, v(1), v(8), v(9));
                check(abs(old/earlier(j, p)-1) < 2e-6 && ...
                    abs(old/v(12+p)-1) < 1e-3 && abs(log(old/d)) > 0.011);
                check(sign(log(old/d)) == sign(2-p+0.5));
            end
        end
        % In the third setting the bin at 10 percent leaves the column in...
        %     ...the low hold, before the first size channel of the export
        v = rows(3, :);
        [scan, c] = clock_fixture(v(3), v(4), 0.02, v(5:6), v(7), v(1:2));
        c.scan_response.enabled = false;
        o = INV.OBSERVATION(scan, c);
        at = find(o.record_bins == 601);
        check(o.outside_ramp(at) && abs(o.voltage_v(at)/v(5)-1) < 1e-14);
    end

    function slow_ramp()
        % A ramp far slower than the transit, 2000 s for a factor of two in...
        %     ...voltage with a transit of 1.6 s. The average tends to the...
        %     ...commanded voltage half a transit time earlier
        [scan, c] = clock_fixture(2020, 10, 1, [1000, 2000], 0, [15, 0.3]);
        c.scan_response.enabled = false;
        o = INV.OBSERVATION(scan, c);
        tf = o.column_transit_s;
        tau_r = 2000/log(2);
        inside = o.classifier_time_s > 10+tf & o.classifier_time_s < 2010;
        check(nnz(inside) > 1900);
        t = o.classifier_time_s(inside);
        half = 1000*exp((t-tf/2-10)/tau_r);
        % The difference is (tf/tau_r)^2/24 of the voltage, 1.3e-8 here
        check(max(abs(o.voltage_v(inside)./half-1)) < 2e-8);
        check(max(abs(o.voltage_v(inside)./o.commanded_voltage_v(inside)-1)) > 2e-4);
    end

    function route_b_axis()
        % An export keeps its diameter axis whatever the classifier model...
        %     ...and its scan timing fields say, so no timing is applied twice
        a = smps_fixture('axis.csv', 'dW/dlogDp', 'Number', 5, false, false);
        scan = a.scans{1};
        o = INV.OBSERVATION(scan, cfg);
        relative(o.diameter_nm, 10*10.^((0:4)'/128), 1e-9);
        near(o.values, 20*(1:5)');
        check(~isfield(o, 'history') && ~isfield(o, 'voltage_v') && ...
            ~isfield(o, 'masked_bins'));
        static = cfg; static.dma_scan.model = 'static';
        check(isequaln(o, INV.OBSERVATION(scan, static)));
        near([scan.data.scan.up_time_s, scan.data.scan.column_transit_s, ...
            scan.data.scan.delay_s, scan.data.scan.low_hold_s], [8, 1.2, 0.4, 1]);
        timed = scan;
        timed.data.scan.up_time_s = 80;
        timed.data.scan.column_transit_s = 7;
        timed.data.scan.delay_s = 2;
        timed.data.scan.low_hold_s = 9;
        p = INV.OBSERVATION(timed, cfg);
        check(isequaln(p.diameter_nm, o.diameter_nm) && isequaln(p.values, o.values));
    end

    function three_segments()
        % A transit of 6 s that spans the low hold, the whole ramp and the...
        %     ...high hold. Low hold 2 s, ramp 3 s from 100 V to 1 kV, exit...
        %     ...time 7 s. The average is 100 V for 1 s, the ramp integral...
        %     ...3/ln(10) times 900 V s and 1 kV for 2 s, over 6 s
        flows = [pi*(0.01961^2-0.00937^2)*0.44369/6*60000-0.3, 0.3];
        scan = struct('source_kind', 'smps_database', 'scan_index', 1, ...
            'flags', {{}}, 'dead_time', struct('values', zeros(400, 1)));
        scan.channels = struct('values', zeros(400, 1), 'quantity', ...
            'raw counts', 'time_s', (0:399)'*0.02);
        scan.data.scan = struct('bin_time_s', 0.02, 'scan_mode', 'wide_range', ...
            'history_source', 'recorded command parameters', ...
            'count_duration_s', 8, 'ramp_start_s', 2, 'ramp_duration_s', 3, ...
            'low_hold_s', 2, 'high_hold_s', 3, 'voltage_low_v', 100, ...
            'voltage_high_v', 1000, 'delay_s', 0.01, 'delay_adjustment_s', 0, ...
            'dma_sheath_flow_lpm', flows(1), 'dma_aerosol_flow_lpm', flows(2), ...
            'counting_flow_lpm', 0.3);
        c = UTILS.LOAD_MAIN_INV_CONFIG(config_file, scan.data);
        c.mode = 'smps_1d'; c.smps_1d.route = 'A';
        c = plug_settings(c);
        c.scan_response.enabled = false;
        o = INV.OBSERVATION(scan, c);
        relative(o.column_transit_s, 6, 1e-12);
        at = find(o.record_bins == 351);
        near(o.classifier_time_s(at), 7);
        relative(o.voltage_v(at), 545.432516856, 1e-11);
        relative(o.voltage_v(at), (100+900*3/log(10)+2000)/6, 1e-13);
    end

    function bound_loading()
        % The bound on the uncovered response lies in [0, 1) when a...
        %     ...configuration is loaded. Zero and a half load, one does not
        file = fullfile(folder, 'bound.json');
        for value = [0, 0.5, 1]
            write(file, jsonencode(struct('extends', config_file, 'dma_scan', ...
                struct('uncovered_response_max_1', value))));
            if value < 1
                loaded = UTILS.LOAD_MAIN_INV_CONFIG(file);
                check(loaded.dma_scan.uncovered_response_max_1 == value && ...
                    strcmp(loaded.dma_scan.model, 'laminar_lag_average'));
            else
                expect(@() UTILS.LOAD_MAIN_INV_CONFIG(file), ...
                    'LOAD_MAIN_INV_CONFIG:InvalidSource', 'below one');
            end
        end
    end

    function c = route_a(c)
        % Route A settings of the four-bin fixture, whose scan of 80 ms is...
        %     ...shorter than any column transit or mixing time. The bins...
        %     ...take the commanded voltage without mixing
        c.mode = 'smps_1d'; c.smps_1d.route = 'A';
        c.dma_scan.model = 'static';
        c.dma_scan.split_length_cm = [];
        c.dma_scan.tee_length_cm = [];
        c.scan_response.enabled = false;
    end

    function laminar_window()
        % Laminar factor c of the 3081A at three flow settings, c = 0.3893...
        %     ...at 2.5/0.25 L/min, 0.3856 at 2.5/0.3 and 0.4181 at 15/0.3,...
        %     ...and 1/2 - c at 10:1 against the constant term of Collins...
        %     ...et al. (2004, Eq. 7, Table 3), 0.9909 s of 9.00 s
        flows = [2.5, 0.25; 2.5, 0.3; 15, 0.3];
        expected = [0.3893, 0.3856, 0.4181];
        for j = 1:3
            [scan, c] = clock_fixture(120, 12, 0.02, [400, 9600], 1, flows(j, :));
            c.dma_scan.model = 'laminar_lag_average';
            c.scan_response.enabled = false;
            o = INV.OBSERVATION(scan, c);
            check(abs(o.lag_factor_1-expected(j)) < 1e-4);
            relative(o.transit_window_s, 2*o.lag_factor_1*o.column_transit_s, 1e-14);
            if j == 1
                check(abs((0.5-o.lag_factor_1)/(0.9909/9.00)-1) < 0.01);
            end
            % The voltage is the plug average over the window, here in the...
            %     ...ramp interior against the closed form
            tau_r = 96/log(24);
            w = o.transit_window_s;
            at = find(o.classifier_time_s > 12+w+1 & ...
                o.classifier_time_s < 108-1, 1);
            t = o.classifier_time_s(at);
            relative(o.voltage_v(at), 400*tau_r/w*(exp((t-12)/tau_r)- ...
                exp((t-w-12)/tau_r)), 1e-12);
            % The longest transit of the mask is the full nominal column transit
            relative(o.mask.longest_transit_s, o.column_transit_s, 1e-13);
        end
        % Centroid lags of an independent laminar trajectory calculation...
        %     ...in the ramp interior at seven recorded settings. Columns are...
        %     ...sheath and aerosol flow (L/min), ramp time constant tau_r...
        %     ...(s) and centroid lag (s). The lag read from the observation,...
        %     ...exit time less the time where the command equals the...
        %     ...averaged voltage, agrees within 0.01 s
        rows = [2.5, 0.3, 35.9495433421389, 3.35768763916245; ...
            3, 0.2975, 33.3305, 2.8828; 4, 0.307, 37.4058, 2.2471; ...
            6, 0.2985, 34.0018, 1.5730; 9, 0.3, 33.6319, 1.0870; ...
            15, 0.308, 31.0889, 0.6741; 2.5, 0.308, 68.8905, 3.3711];
        for j = 1:size(rows, 1)
            tau_r = rows(j, 3);
            [scan, c] = clock_fixture(120, 12, 0.02, ...
                [400, 400*exp(96/tau_r)], 1, rows(j, 1:2));
            c.dma_scan.model = 'laminar_lag_average';
            c.scan_response.enabled = false;
            o = INV.OBSERVATION(scan, c);
            at = find(o.classifier_time_s > 60, 1);
            t = o.classifier_time_s(at);
            lag = t-(12+tau_r*log(o.voltage_v(at)/400));
            check(abs(lag-rows(j, 4)) < 0.01);
        end
    end

    function split_flow_delay()
        % Tube of 42 cm from the classifier to the counter, 29 cm before the...
        %     ...tee of the make-up flow at the classifier aerosol flow of...
        %     ...0.3 L/min and 13 cm after it at the counter inlet flow of...
        %     ...0.6 L/min. At a bore of 5 mm the tube transit is 1.394 s, the...
        %     ...value of the recorded transit calculation (1.394081 s), and...
        %     ...42 cm at 0.6 L/min take 0.8247 s
        [scan, c] = split_fixture(29, 13, 0.5);
        o = INV.OBSERVATION(scan, c);
        check(abs(o.split_flow.tube_transit_s-1.394081) < 1e-6);
        check(abs(o.split_flow.counter_transit_s-0.8247) < 5e-5);
        relative(o.split_flow.delay_s, o.split_flow.tube_transit_s- ...
            o.split_flow.counter_transit_s, 1e-12);
        % At the bore of 0.483 cm the delay grows by 29 cm times the bore...
        %     ...area times 1/(5 cm3/s) - 1/(10 cm3/s), 0.531 s
        [scan, c] = split_fixture(29, 13, 0.483);
        o = INV.OBSERVATION(scan, c);
        extra = 29*pi*0.483^2/4*(1/5-1/10);
        relative(o.split_flow.delay_s, extra, 1e-12);
        check(abs(extra-0.5314) < 1e-4);
        relative(o.delay_s, 1+extra, 1e-14);
        [~, at] = ismember(4001, o.record_bins);
        near(o.classifier_time_s(at), 4000.5*0.02-1-extra);
        % A zero length before the tee reproduces the recorded delay exactly
        [scan, c] = split_fixture(0, 42, 0.483);
        zero = INV.OBSERVATION(scan, c);
        plain = c; plain.dma_scan.split_length_cm = [];
        plain.dma_scan.tee_length_cm = [];
        base = INV.OBSERVATION(scan, plain);
        check(zero.delay_s == 1 && zero.split_flow.delay_s == 0 && ...
            isequal(zero.classifier_time_s, base.classifier_time_s) && ...
            isequal(zero.voltage_v, base.voltage_v) && ...
            isequal(zero.record_bins, base.record_bins));
        % An aerosol flow term widens the delay range and the mask takes...
        %     ...its longest delay, response off
        [scan, c] = split_fixture(29, 13, 0.483);
        c.uncertainty.kernel_term_ranges = {struct('field', ...
            'dma_aerosol_scale_1', 'level', 'campaign', 'distribution', ...
            'uniform', 'parameters', [0.95, 1.05])};
        o = INV.OBSERVATION(scan, c);
        area = pi*0.483^2/4;
        relative(o.mask.envelope.delay_max_s, 1+29*area*(1/(0.95*5)-1/10), 1e-12);
        relative(o.mask.envelope.delay_min_s, 1+29*area*(1/(1.05*5)-1/10), 1e-12);
        tf = pi*(0.01961^2-0.00937^2)*0.44369/((2.5+0.95*0.3)/60000);
        first = ceil((o.mask.envelope.delay_max_s+tf)/0.02-1e-6);
        check(o.record_bins(1) == first+1);
        % Refusals, segments that do not sum to the recorded tube, one...
        %     ...segment alone, no bore and no recorded tube
        [scan, c] = split_fixture(29, 12, 0.483);
        expect_exact(@() INV.OBSERVATION(scan, c), 'OBSERVATION:SplitDelay', ...
            'The tube segments of dma_scan sum to 41 cm, the recorded tube is 42 cm.');
        [scan, c] = split_fixture(29, 13.4, 0.483);
        check(isfinite(INV.OBSERVATION(scan, c).delay_s));
        [scan, c] = split_fixture(29, 13, 0.483);
        one = c; one.dma_scan.tee_length_cm = [];
        expect(@() INV.OBSERVATION(scan, one), 'OBSERVATION:SplitDelay', 'both');
        one = c; one.dma_scan.split_bore_cm = [];
        expect(@() INV.OBSERVATION(scan, one), 'OBSERVATION:SplitDelay', 'bore');
        bare = scan; bare.data.scan = rmfield(bare.data.scan, 'tube_length_cm');
        expect(@() INV.OBSERVATION(bare, c), 'OBSERVATION:SplitDelay', ...
            'tube_length_cm');
        % The reader takes the tube length of the run header (cm)
        [path, dbcfg] = database_fixture('tube');
        r = INV.READ_SMPS_DB(path, dbcfg);
        near(r.scans{1}.data.scan.tube_length_cm, 30);
    end

    function split_derived()
        % With dma_scan.tee_length_cm alone the tube before the tee is the...
        %     ...recorded tube length less the tee length. At a bore of 0.483...
        %     ...cm, 0.6 and 0.3 L/min, a recorded tube of 34 cm has 21 cm...
        %     ...before the tee. The whole tube at the counter flow takes...
        %     ...0.622964 s, the 21 cm add 0.384772 s, and the two parts at...
        %     ...their flows take 1.007736 s. At 44 cm the values are 31 cm,...
        %     ...0.806189 s, 0.567997 s and 1.374186 s
        expected = [34, 0.21, 0.622964, 0.384772, 1.007736, 0.377036; ...
            44, 0.31, 0.806189, 0.567997, 1.374186, 0.193811];
        for j = 1:size(expected, 1)
            [scan, c] = derived_fixture(expected(j, 1));
            o = INV.OBSERVATION(scan, c);
            f = o.split_flow;
            check(f.configured && f.derived);
            near(f.classifier_tee_m, expected(j, 2));
            near(f.tee_counter_m, 0.13);
            check(abs(f.counter_transit_s-expected(j, 3)) < 5e-7 && ...
                abs(f.delay_s-expected(j, 4)) < 5e-7 && ...
                abs(f.tube_transit_s-expected(j, 5)) < 5e-7 && ...
                abs(f.counter_part_s-expected(j, 6)) < 5e-7);
            relative(o.delay_s, 1+f.delay_s, 1e-14);
        end
        % At the recorded 42 cm of the explicit segments the observation is...
        %     ...the same, and only the mode differs
        [scan, c] = derived_fixture(42);
        o = INV.OBSERVATION(scan, c);
        [scan, c] = split_fixture(29, 13, 0.483);
        explicit = INV.OBSERVATION(scan, c);
        check(isequal(o.classifier_time_s, explicit.classifier_time_s) && ...
            isequal(o.voltage_v, explicit.voltage_v) && ...
            isequal(o.record_bins, explicit.record_bins) && ...
            o.split_flow.derived && ~explicit.split_flow.derived);
        % A recorded tube as long as the tee keeps the recorded delay, a...
        %     ...shorter one stops
        [scan, c] = derived_fixture(13);
        o = INV.OBSERVATION(scan, c);
        check(o.split_flow.classifier_tee_m == 0 && ...
            o.split_flow.delay_s == 0 && o.delay_s == 1);
        [scan, c] = derived_fixture(12);
        expect(@() INV.OBSERVATION(scan, c), 'OBSERVATION:SplitDelay', 'shorter');
        % Refusals, no recorded tube, a negative tee, a bad bore, no counter...
        %     ...inlet flow and a split length without a tee length
        [scan, c] = derived_fixture(NaN);
        expect(@() INV.OBSERVATION(scan, c), 'OBSERVATION:SplitDelay', ...
            'tube_length_cm');
        [scan, c] = derived_fixture(34);
        bare = scan; bare.data.scan = rmfield(bare.data.scan, 'tube_length_cm');
        expect(@() INV.OBSERVATION(bare, c), 'OBSERVATION:SplitDelay', ...
            'tube_length_cm');
        c.dma_scan.tee_length_cm = -1;
        expect(@() INV.OBSERVATION(scan, c), 'OBSERVATION:SplitDelay', ...
            'not negative');
        [scan, c] = derived_fixture(34);
        c.dma_scan.split_bore_cm = 0;
        expect(@() INV.OBSERVATION(scan, c), 'OBSERVATION:SplitDelay', 'bore');
        c.dma_scan.split_bore_cm = [1, 1];
        expect(@() INV.OBSERVATION(scan, c), 'OBSERVATION:SplitDelay', 'bore');
        [scan, ~] = derived_fixture(34);
        scan.data.scan = rmfield(scan.data.scan, 'counter_inlet_flow_lpm');
        c = UTILS.LOAD_MAIN_INV_CONFIG(config_file, scan.data);
        c.mode = 'smps_1d'; c.smps_1d.route = 'A';
        c = plug_settings(c);
        c.uncertainty.kernel_term_ranges = {};
        c.scan_response.enabled = false;
        c.dma_scan.split_length_cm = [];
        c.dma_scan.tee_length_cm = 13;
        c.dma_scan.split_bore_cm = 0.483;
        expect(@() INV.OBSERVATION(scan, c), 'OBSERVATION:SplitDelay', 'flows');
        [scan, c] = split_fixture(29, 13, 0.483);
        c.dma_scan.tee_length_cm = [];
        expect_exact(@() INV.OBSERVATION(scan, c), 'OBSERVATION:SplitDelay', ...
            ['Set dma_scan.tee_length_cm, alone or with ' ...
            'dma_scan.split_length_cm. A split length needs both.']);
        % Integer-class entries are read as doubles, a zero tee length puts...
        %     ...the whole recorded tube before the tee
        [scan, c] = derived_fixture(34);
        scan.data.scan.tube_length_cm = uint8(34);
        c.dma_scan.tee_length_cm = int8(13);
        o = INV.OBSERVATION(scan, c);
        check(isa(o.split_flow.classifier_tee_m, 'double') && ...
            o.split_flow.classifier_tee_m == 0.21);
        [scan, c] = derived_fixture(34);
        c.dma_scan.tee_length_cm = 0;
        o = INV.OBSERVATION(scan, c);
        check(o.split_flow.classifier_tee_m == 0.34 && ...
            o.split_flow.tee_counter_m == 0);
        % Both lengths set, the sum may differ from the recorded tube by 0.5...
        %     ...cm at most, and the checks run in their order
        [scan, c] = split_fixture(29, 13.5, 0.483);
        check(isfinite(INV.OBSERVATION(scan, c).delay_s));
        [scan, c] = split_fixture(29, 13.6, 0.483);
        expect_exact(@() INV.OBSERVATION(scan, c), 'OBSERVATION:SplitDelay', ...
            'The tube segments of dma_scan sum to 42.6 cm, the recorded tube is 42 cm.');
        [scan, c] = derived_fixture(12);
        expect_exact(@() INV.OBSERVATION(scan, c), 'OBSERVATION:SplitDelay', ...
            'The recorded tube of 12 cm is shorter than dma_scan.tee_length_cm of 13 cm.');
        [scan, c] = split_fixture(0, 0, 0.483);
        scan.data.scan.tube_length_cm = -0.1;
        expect_exact(@() INV.OBSERVATION(scan, c), 'OBSERVATION:SplitDelay', ...
            ['The split-flow delay needs the recorded tube_length_cm of the ' ...
            'scan, a real finite scalar that is not negative.']);
        [scan, c] = split_fixture(29, 13, 0.483);
        c.dma_scan.split_length_cm = -1;
        c.dma_scan.split_bore_cm = [];
        expect_exact(@() INV.OBSERVATION(scan, c), 'OBSERVATION:SplitDelay', ...
            'dma_scan.split_length_cm must be a real finite scalar that is not negative.');
        c.dma_scan.split_length_cm = 29;
        expect_exact(@() INV.OBSERVATION(scan, c), 'OBSERVATION:SplitDelay', ...
            ['The split-flow delay needs dma_scan.split_bore_cm, a real ' ...
            'finite positive scalar.']);
        % Each input of the tube delay is checked alone, so a structure, a...
        %     ...text, an empty value, a complex value and a vector refuse...
        %     ...with the flow message
        [hist, restore] = private_copy('scan_history'); %#ok<ASGLU>
        t = struct('classifier_tee_m', 0.21, 'tee_counter_m', 0.13, ...
            'bore_m', 0.00483, 'aerosol_m3_s', 5e-6, 'counter_m3_s', 1e-5);
        check(isfinite(hist('tube_delay', t, 'QA').extra_s));
        for bad = {struct(), 'ab', [], 1+1i, [1e-5, 1e-5]}
            for field = {'aerosol_m3_s', 'counter_m3_s', 'bore_m', ...
                    'classifier_tee_m'}
                u = t;
                u.(field{1}) = bad{1};
                expect_exact(@() hist('tube_delay', u, 'QA'), 'QA:SplitDelay', ...
                    ['The split-flow delay needs nonnegative tube lengths, a ' ...
                    'positive bore and both flows.']);
            end
        end
        % An integer class on one input leaves the others as they are
        u = t;
        u.classifier_tee_m = uint8(0);
        made = hist('tube_delay', u, 'QA');
        check(made.extra_s == 0 && abs(made.tube_transit_s- ...
            pi*0.00483^2/4*0.13/1e-5) < 1e-12 && ...
            abs(made.counter_transit_s-made.tube_transit_s) < 1e-12);
        u = t;
        u.classifier_tee_m = int8(1);
        u.tee_counter_m = uint8(0);
        made = hist('tube_delay', u, 'QA');
        check(abs(made.counter_transit_s-pi*0.00483^2/4/1e-5) < 1e-12 && ...
            abs(made.extra_s-pi*0.00483^2/4*(1/5e-6-1/1e-5)) < 1e-12);
    end

    function [scan, c] = derived_fixture(tube_cm)
        % Split fixture with the tube before the tee left empty and the...
        %     ...given recorded tube (cm)
        [scan, c] = split_fixture(29, 13, 0.483);
        c.dma_scan.split_length_cm = [];
        scan.data.scan.tube_length_cm = tube_cm;
    end

    function bounded_terms()
        % The loader refuses a plain normal on the fields that move the...
        %     ...covered history and keeps it on other fields
        file = fullfile(folder, 'terms.json');
        term = @(field, kind, p) struct('field', field, 'level', 'campaign', ...
            'distribution', kind, 'parameters', p);
        refused = {term('dma_sheath_scale_1', 'normal', [1, 0.01]), ...
            term('tau_s_s', 'normal', [0.3, 0.02]), ...
            term('dma_aerosol_scale_1', 'trapezoid', [0.95, 1, 0, 0.05]), ...
            term('delay_offset_s', 'normal', [0, 0.05]), ...
            term('dma_sheath_scale_1', 'uniform', [1.02, 0.98]), ...
            term('dma_sheath_scale_1', 'truncated_normal', [1, 0.01, 1.02, 0.98])};
        for j = 1:numel(refused)
            write(file, jsonencode(struct('extends', config_file, ...
                'uncertainty', struct('kernel_term_ranges', {refused(j)}))));
            expect(@() UTILS.LOAD_MAIN_INV_CONFIG(file), ...
                'LOAD_MAIN_INV_CONFIG:InvalidSource', 'kernel_term_ranges');
        end
        kept = {term('dma_sheath_scale_1', 'truncated_normal', [1, 0.01, 0.98, 1.02]), ...
            term('delay_offset_s', 'trapezoid', [0, 0.1, 0, 0.2]), ...
            term('aac_width_scale_1', 'normal', [1, 0.05])};
        write(file, jsonencode(struct('extends', config_file, ...
            'uncertainty', struct('kernel_term_ranges', {kept}))));
        loaded = UTILS.LOAD_MAIN_INV_CONFIG(file);
        check(numel(loaded.uncertainty.kernel_term_ranges) == 3);
        % In the envelope a trapezoid offset gives the sum of its parts and...
        %     ...the observation takes its mean, 0.15 s
        [scan, c] = clock_fixture(120, 12, 0.02, [400, 9600], 1, [2.5, 0.3]);
        c.scan_response.enabled = false;
        c.uncertainty.kernel_term_ranges = kept(2);
        o = INV.OBSERVATION(scan, c);
        near(o.mask.envelope.delay_offset_s, [0, 0.3]);
        near([o.mask.envelope.delay_min_s, o.mask.envelope.delay_max_s, ...
            o.delay_s], [1, 1.3, 1.15]);
        c.uncertainty.kernel_term_ranges = {term('delay_offset_s', ...
            'cpc_deficit', [])};
        expect(@() INV.OBSERVATION(scan, c), 'OBSERVATION:DrawEnvelope');
        % Truncated normals far in the tails and around the parent mean....
        %     ...Mean and sd integrated beforehand: [0, 1, 8, 9] gives...
        %     ...8.121188993 and 0.118947647, [0, 1, 9, 10] gives 9.108456288...
        %     ...and 0.106999093, its mirror image [0, 1, -9, -8] the negated...
        %     ...mean, and the asymmetric [1, 2, -1, 6] gives 1.537499691 and...
        %     ...1.530442603. Tolerance 2e-9, four times the rounding of the...
        %     ...nine printed decimals. The quantile 0.3 has the integrated...
        %     ...probability 0.3 below it, and the quantiles 0 and 1 give the...
        %     ...limits
        [bounded, restore] = private_copy('bounded_term'); %#ok<ASGLU>
        rows = [0, 1, 8, 9, 8.121188993, 0.118947647; ...
            0, 1, 9, 10, 9.108456288, 0.106999093; ...
            0, 1, -9, -8, -8.121188993, 0.118947647; ...
            1, 2, -1, 6, 1.537499691, 1.530442603];
        for j = 1:size(rows, 1)
            p = rows(j, 1:4);
            one = term('dma_sheath_scale_1', 'truncated_normal', p);
            [~, info] = bounded(one);
            check(abs(info.mean-rows(j, 5)) < 2e-9 && ...
                abs(info.sd-rows(j, 6)) < 2e-9 && isequal(info.support, p(3:4)));
            x = bounded(one, 0.3);
            alpha = (p(3)-p(1))/p(2);
            beta = (p(4)-p(1))/p(2);
            % Density scaled at the limit nearest the parent mean
            near_end = min(max(0, alpha), beta)*(alpha > 0 || beta < 0);
            density = @(z) exp(-(z.^2-near_end^2)/2);
            total = integral(density, alpha, beta, 'RelTol', 1e-12, 'AbsTol', 0);
            below = integral(density, alpha, (x-p(1))/p(2), 'RelTol', 1e-12, ...
                'AbsTol', 0);
            check(abs(below/total-0.3) < 1e-9 && abs(bounded(one, 0)-p(3)) < 1e-9 && ...
                abs(bounded(one, 1)-p(4)) < 1e-9);
        end
        % Intervals narrow on the scale of the parent density, against...
        %     ...integrals of the density about the interval centre....
        %     ...[0, 1, -1e-9, 1e-9] gives mean 0 and sd 5.773502692e-10,...
        %     ...[0, 1, 1, 1.000001] the midpoint less 8.333337497e-14 and sd...
        %     ...2.886751346e-7. Two intervals about 37 parent sd above the...
        %     ...mean with half-widths 0.1/37 (1 -/+ 1e-10) give the midpoint...
        %     ...less 9.0029999579e-5 and 9.0029999615e-5 and sd...
        %     ...1.5588466652169e-3 and 1.5588466655318e-3, and half-widths...
        %     ...4/37 (1 -/+ 1e-10), on both sides of the switch to the closed...
        %     ...forms, the midpoint less 8.1113649962e-2 and 8.1113649984e-2...
        %     ...and sd 2.6757274945561e-2 and 2.6757274945927e-2. Tolerance...
        %     ...1e-9 of the width, at least twenty times the rounding of the...
        %     ...printed digits, plus 4 eps of...
        %     ...the limits, the spacing of the values themselves. The...
        %     ...quantile 0.3 has the probability 0.3 below it within 1e-9,...
        %     ...about four times the probability of one rounding step of the...
        %     ...value near 1
        low = 0.1/37*(1-1e-10);
        high = 0.1/37*(1+1e-10);
        rows = [0, 1, -1e-9, 1e-9, 0, 5.773502692e-10; ...
            0, 1, 1, 1.000001, -8.333337497e-14, 2.886751346e-7; ...
            0, 1, 37-low, 37+low, -9.0029999579e-5, 1.5588466652169e-3; ...
            0, 1, 37-high, 37+high, -9.0029999615e-5, 1.5588466655318e-3; ...
            0, 1, 37-40*low, 37+40*low, -8.1113649962e-2, 2.6757274945561e-2; ...
            0, 1, 37-40*high, 37+40*high, -8.1113649984e-2, 2.6757274945927e-2];
        for j = 1:size(rows, 1)
            p = rows(j, 1:4);
            one = term('dma_sheath_scale_1', 'truncated_normal', p);
            [~, info] = bounded(one);
            middle = (p(3)+p(4))/2;
            tol = 1e-9*(p(4)-p(3))+4*eps(max(abs(p(3:4))));
            check(abs(info.mean-middle-rows(j, 5)) <= tol && ...
                abs(info.sd-rows(j, 6)) <= tol && isequal(info.support, p(3:4)));
            % Standardized density about the centre of the interval,...
                % ...scaled by exp(centre^2/2), over the half-width
            centre = (middle-p(1))/p(2);
            half = (p(4)-p(3))/(2*p(2));
            density = @(z) exp(-centre*z-z.^2/2);
            total = integral(density, -half, half, 'RelTol', 1e-12, 'AbsTol', 0);
            x = bounded(one, 0.3);
            below = integral(density, -half, (x-middle)/p(2), 'RelTol', 1e-12, ...
                'AbsTol', 0);
            check(abs(below/total-0.3) <= 1e-9 && ...
                abs(bounded(one, 0)-p(3)) <= tol && abs(bounded(one, 1)-p(4)) <= tol);
        end
    end

    function [f, restore] = private_copy(name)
        % Handle to a copy of a private helper of the package in the...
        %     ...temporary folder. The caller keeps restore until the case...
        %     ...ends, which takes the copy off the path and deletes it, also...
        %     ...when the case fails
        target = fullfile(folder, 'private_copy');
        if ~isfolder(target), mkdir(target); end
        copyfile(fullfile(fileparts(fileparts(mfilename('fullpath'))), ...
            '+INV', 'private', [name '.m']), target);
        addpath(target);
        restore = onCleanup(@() remove_copy(target));
        f = str2func(name);
    end

    function remove_copy(target)
        % Taking the copied helpers off the path before deleting them
        rmpath(target);
        rmdir(target, 's');
    end

    function c = plug_settings(c)
        % The plug convention of the export, no split-flow tube and the...
        %     ...mixing term alone, the settings the tabulated values of...
        %     ...the clock cases were integrated for
        c.dma_scan.model = 'plug_transit_average';
        c.dma_scan.split_length_cm = [];
        c.dma_scan.tee_length_cm = [];
        terms = c.uncertainty.kernel_term_ranges;
        if isstruct(terms), terms = num2cell(terms); end
        keep = cellfun(@(t) strcmp(t.field, 'tau_s_s'), terms);
        c.uncertainty.kernel_term_ranges = terms(keep);
    end

    function [scan, c] = split_fixture(before_cm, after_cm, bore_cm)
        % Clock fixture of 120 s at 2.5/0.3 L/min with a recorded tube of...
        %     ...42 cm, a counter inlet flow of 0.6 L/min and the given...
        %     ...segments and bore, plug convention, response off
        [scan, ~] = clock_fixture(120, 12, 0.02, [400, 9600], 1, [2.5, 0.3]);
        scan.data.scan.tube_length_cm = 42;
        scan.data.scan.counter_inlet_flow_lpm = 0.6;
        c = UTILS.LOAD_MAIN_INV_CONFIG(config_file, scan.data);
        c.mode = 'smps_1d'; c.smps_1d.route = 'A';
        c = plug_settings(c);
        c.uncertainty.kernel_term_ranges = {};
        c.scan_response.enabled = false;
        c.dma_scan.split_length_cm = before_cm;
        c.dma_scan.tee_length_cm = after_cm;
        c.dma_scan.split_bore_cm = bore_cm;
    end

    function [scan, c] = clock_fixture(total, hold, dt, volts, delay, flows)
        % Route A scan of the wide-range mode with zero counts, equal holds...
        %     ...and its resolved configuration
        n = round(total/dt);
        scan = struct('source_kind', 'smps_database', 'scan_index', 1, ...
            'flags', {{}}, 'dead_time', struct('values', zeros(n, 1)));
        scan.channels = struct('values', zeros(n, 1), 'quantity', 'raw counts', ...
            'time_s', (0:n-1)'*dt);
        scan.data.scan = struct('bin_time_s', dt, 'scan_mode', 'wide_range', ...
            'history_source', 'recorded command parameters', ...
            'count_duration_s', total, 'ramp_start_s', hold, ...
            'ramp_duration_s', total-2*hold, 'low_hold_s', hold, ...
            'high_hold_s', hold, 'voltage_low_v', volts(1), ...
            'voltage_high_v', volts(2), 'delay_s', delay, ...
            'delay_adjustment_s', 0, 'dma_sheath_flow_lpm', flows(1), ...
            'dma_aerosol_flow_lpm', flows(2), 'counting_flow_lpm', 0.3);
        c = UTILS.LOAD_MAIN_INV_CONFIG(config_file, scan.data);
        c.mode = 'smps_1d'; c.smps_1d.route = 'A';
        c = plug_settings(c);
    end

    function d_nm = mobility_diameter(voltage_v, sheath_lpm, viscosity, path_m)
        % Diameter of a singly charged particle at the centroid mobility of...
        %     ...a voltage, Z = Q_sheath ln(r2/r1)/(2 pi L V), with the slip...
        %     ...law of Kim et al. (2005) at a given viscosity (Pa s) and...
        %     ...mean free path (m), solved by bisection in log diameter (nm)
        z = sheath_lpm/60000*log(0.01961/0.00937)/(2*pi*0.44369*voltage_v);
        slip = @(d) 1+2*path_m./d.*(1.165+0.483*exp(-0.997*d/(2*path_m)));
        mobility = @(d) 1.602176634e-19*slip(d)./(3*pi*viscosity*d);
        low = log(1e-9);
        high = log(5e-6);
        for step = 1:60
            mid = (low+high)/2;
            if mobility(exp(mid)) > z, low = mid; else, high = mid; end
        end
        d_nm = 1e9*exp((low+high)/2);
    end

    function relative(a, b, tolerance)
        check(isequal(size(a), size(b)) && ...
            all(abs(a(:)-b(:)) <= tolerance*abs(b(:))));
    end

    function acfg = aac_config()
        acfg = cfg; acfg.mode = 'aac_1d';
        acfg.aac_1d.counting_flow_lpm = 0.3;
        acfg.aac_1d.row_operation = 'both';
    end

    function c = case_row(file_index, indices, group)
        c = struct('file_index', file_index, 'indices', indices, 'group', group, ...
            'dilution_factor', 20, 'exclude', false, 'reason', '', 'expected_count', []);
    end

    function p = summary(d, values)
        p = struct('diameter_nm', d(:), 'mean', mean(values, 1)', ...
            'variance', var(values, 0, 1)', 'n', size(values, 1)*ones(numel(d), 1), ...
            'quantity', 'dW/dlogDp', 'unit', 'cm^-3', 'group', 'g', ...
            'dilution_applied', false);
    end

    function check(value)
        if ~isscalar(value) || ~value
            error('sootMosaic:QA:InvImportFailed', 'Unexpected fixture result.');
        end
    end

    function near(a, b)
        check(isequal(size(a), size(b)) && ...
            all(abs(a(:)-b(:)) <= 1e-12 * max(1, max(abs(b(:))))));
    end

    function expect_exact(action, suffix, message)
        % Same as expect, with the whole message required
        caught = ''; text = '';
        try
            action();
        catch err
            caught = err.identifier;
            text = err.message;
        end
        if ~strcmp(caught, ['sootMosaic:' suffix]) || ~strcmp(text, message)
            error('sootMosaic:QA:InvImportFailed', ...
                'Expected sootMosaic:%s (%s); got %s: %s', ...
                suffix, message, caught, text);
        end
    end

    function expect(action, suffix, detail)
        if nargin < 3, detail = ''; end
        caught = ''; message = '';
        try
            action();
        catch err
            caught = err.identifier;
            message = err.message;
        end
        if ~strcmp(caught, ['sootMosaic:' suffix]) || ~contains(message, detail)
            error('sootMosaic:QA:InvImportFailed', ...
                'Expected sootMosaic:%s (%s); got %s: %s', ...
                suffix, detail, caught, message);
        end
    end

    function result = smps_fixture(name, units, weight, count, shuffled, mcc)
        dlc = ~strcmp(units, 'Concentration (dW)');
        meta = {'Units', units; 'Weight', weight; 'Channels/Decade', '128'; ...
            'Multiple Charge Correction', lower(mat2str(mcc)); ...
            'Diffusion Loss Correction', lower(mat2str(dlc)); 'HV Polarity', 'Negative'; ...
            'Neutralizer Model', '3088'; 'Tube Length (cm)', '30'; ...
            'Tube Diameter (cm)', '0.5'; 'Reference Gas Viscosity (Pa*s)', '1.8e-5'; ...
            'Reference Mean Free Path (m)', '6e-8'; 'Reference Gas Temperature (K)', '290'; ...
            'Reference Gas Pressure (kPa)', '100'; 'Sutherland Constant (K)', '110'};
        meta_count = size(meta, 1);
        lines = cell(meta_count+5, 1);
        for j = 1:meta_count, lines{j} = strjoin(meta(j, :), ','); end
        lines{meta_count+1} = 'Impactor Model,0.071 cm cm,Impactor S/N,synthetic';
        labels = {'Scan Number', 'DateTime Sample Start', 'Detector Status', ...
            'Classifier Errors', 'Communication Status', 'Neutralizer Status', ...
            'Detector Inlet Flow (L/min)', 'Detector Counting Flow (L/min)', ...
            'Impactor Flow (L/min)', 'Impactor D50 (nm)', 'Sheath Flow (L/min)', ...
            'Sheath Temp (C)', 'Sheath Pressure (kPa)', 'Mean Free Path (m)', ...
            'Gas Viscosity (Pa*s)', 'Low Voltage (V)', 'High Voltage (V)', ...
            'Lower Size (nm)', 'Upper Size (nm)', 'Scan Time (s)', 'Retrace Time (s)', ...
            'DMA Column transit time Tf (s)', 'DMA Exit to Optical Detector Td (s)', ...
            'DMA at Low Voltage (TLOW) (s)', 'Adjustment (s)', 'Dilution Factor', ...
            'Mode (nm)', 'Geo. Mean (nm)', 'Geo. Std. Dev', 'Total Concentration (#/cm3)'};
        values = {'1', '01/03/2024 12:00:00', 'Normal Scan', 'Normal Scan', ...
            '0', 'ON', '0.9', '0.3', '0.8', '900', '4', '24', '99', '7e-8', ...
            '1.9e-5', '10', '100', '10', '1000', '8', '2', '1.2', '0.4', ...
            '1', '0', '1', '30', '35', '1.5', '123'};
        channel_labels = arrayfun(@(j) sprintf('%.10g', 10*10^((j-1)/128)), ...
            1:count, 'UniformOutput', false);
        labels = [labels, channel_labels];
        order = 1:numel(labels);
        if shuffled, order = [2:2:numel(labels), 1:2:numel(labels)]; end
        lines{meta_count+2} = ',,,,Particle Conc. by Midpt (nm)';
        lines{meta_count+3} = [strjoin(labels(order), ',') ','];
        for j = 1:2
            channel_values = (1:count)+2*(j-1);
            if strcmp(units, 'Concentration (dW)'), channel_values = channel_values/128; end
            row = [values, arrayfun(@(v) sprintf('%.17g', v), channel_values, ...
                'UniformOutput', false)];
            row{1} = num2str(j);
            lines{meta_count+3+j} = strjoin(row(order), ',');
        end
        file = fullfile(folder, name);
        write(file, strjoin(lines, newline));
        result = INV.READ_SMPS(file);
    end

    function result = aac_fixture(name, shuffled, missing_counter, stepped)
        tab = char(9);
        kind = 'AAC SASS Scan';
        timing = {'Scan Time (s):', '7', 'Transit time (s):', '1', ...
            'Delay time (s):', '0.4', 'CPC Sampling period (s):', '0.7'};
        if stepped
            kind = 'AAC Step Scan';
            timing = {'Size class/dec:', '12', 'Transit time (s):', '1', ...
                'Extra delay time (s):', '0.4', 'Averaging period (s):', '2'};
        end
        lines = {kind; strjoin({'Time:', '12:00:00', 'Date:', '2024-03-01 (yyyy-mm-dd)'}, tab); ...
            strjoin({'Cylinder Temperature (C):', '20', 'Sample Flow (lpm):', '0.8', ...
            'Sheath Temperature (C):', '25', 'Sheath Pressure (Pa):', '100000', ...
            'Ambient Temperature (C):', '23', 'Ambient Humidity (%):', '30', ...
            'Mass-Mobility Prefactor:', '1000', 'Mass-Mobility Exponent:', '3'}, tab); ...
            strjoin(timing, tab); strjoin({'Start size (nm):', '100', ...
            'End size< (nm):', '300', 'Start tau (ns):', '20', 'End tau< (ns):', '80'}, tab)};
        blocks = cell(2, 1);
        for s = 1:2
            scan_lines = cell(8, 1);
            line_count = 1;
            scan_lines{line_count} = strjoin({'SCAN', num2str(s), 'of', '2'}, tab);
            if ~stepped
                line_count = line_count + 1;
                scan_lines{line_count} = strjoin({'Size Class/dec:', '12', 'Start Speed (rad/s):', ...
                    '100', 'End Speed (rad/s):', '200', 'Scan Constant:', num2str(30-20*s)}, tab);
            end
            labels = {'Scan Time (s)', 'Real Time', 'Size (nm)', ...
                'Size Spectral Density (dN/dLog(Da)/cc)', ...
                'Corrected Size Spectral Density (dN/dLog(Da)/cc)', 'Tau (ns)', ...
                'Tau Spectral Density (dN/dLog(Tp)/cc)', ...
                'Corrected Tau Spectral Density (dN/dLog(Tp)/cc)', ...
                'Serial Detector (#/cc)', 'Speed (rad/s)', 'Sheath (lpm)', ...
                'Sheath Temp (C)', 'Classifier Pressure (Pa)', ...
                'Scan Ramp Time (s)', 'Scan Ramp Speed (rad/s)', 'Speed Error (%)'};
            if stepped, labels(1:2) = {'Datum#', 'Time'}; end
            order = 1:numel(labels);
            if missing_counter, order(order == 9) = []; end
            if stepped, order(order >= 14) = []; end
            if shuffled, order = fliplr(order); end
            line_count = line_count + 1;
            scan_lines{line_count} = strjoin(labels(order), tab);
            for j = 1:3
                d = 400-100*j;
                if s == 2, d = 100*j; end
                time = 0.7 + (j-1)*2.1;
                if stepped, time = j; end
                row = {num2str(time), sprintf('12:00:%02d', j), num2str(d), ...
                    num2str(10*j), num2str(100*j), num2str(20*j), ...
                    num2str(5*j), num2str(50*j), num2str(2*j), ...
                    num2str(100+j), '4', '25', '100000', num2str(time), ...
                    num2str(100+j), num2str(2^(j-1))};
                line_count = line_count + 1;
                scan_lines{line_count} = strjoin(row(order), tab);
            end
            line_count = line_count + 1;
            scan_lines{line_count} = strjoin({'END OF SCAN', num2str(s), 'of', '2'}, tab);
            if s == 2
                line_count = line_count + 1;
                scan_lines{line_count} = 'WARNING speed feedback lag.';
            end
            blocks{s} = scan_lines(1:line_count);
        end
        lines = [lines; vertcat(blocks{:}); {'END OF FILE'}];
        file = fullfile(folder, name);
        write(file, strjoin(lines, newline));
        result = INV.READ_AAC(file);
    end

    function [path, dbcfg] = database_fixture(name, missing_table, missing_column)
        if nargin < 2, missing_table = ''; missing_column = ''; end
        sub = fullfile(folder, name); mkdir(sub);
        path = fullfile(sub, 'fixture.db');
        dbcfg = cfg; dbcfg.inputs.database_reader = 'sqlite';
        dbcfg.inputs.csv_fallback_dir = sub;
        db = sqlite(path, 'create');
        close_db = onCleanup(@() close(db));
        data_names = {'id', 'timestamp', 'dataIndex', 'parentId', 'tLow', 'tUp', ...
            'tHigh', 'tDown', 'vLow', 'vHigh', 'purgeTime', 'samplesPerSecond', ...
            'sheathFlow', 'aerosolFlow', 'gasTemperature', 'gasPressure', ...
            'gasViscosity', 'meanFreePath', 'timeDelay', 'lowerSize', 'upperSize', ...
            'countsData', 'deadTimeData', 'timeDelayAdjustment', 'd50', 'isValid', ...
            'neutralizerXray', 'detectorInletFlow', 'hvPolarity', 'dilution', ...
            'name', 'description', 'aerosolRH', 'aerosolTemp', ...
            'Detector Counting Flow (L/min)', 'wideRangeScanMode'};
        missing_text = string(missing);
        data = {1, '2024-03-01T12:00:00.000Z', 1, 1, 20, 80, 20, 40, 10, 100, ...
            9, 50, 4, 0.6, 24, 99, 1.9e-5, 7e-8, 0, 10, 1000, ...
            '1,3,5,7', '0,1,0,2', 0, 900, 1, 1, 0.9, 'Negative', 2, ...
            missing_text, missing_text, NaN, NaN, 0.3, 1};
        invalid = data; invalid{1} = 2; invalid{3} = 2; invalid{26} = 0;
        invalid{22} = 'undocumented invalid scan';
        invalid{5} = NaN;
        second = data; second{1} = 3; second{4} = 2;
        second{22} = '2,4,6,8';
        head_names = {'id', 'parentId', 'multiChargeCorrection', 'diffusionLossCorrection', ...
            'refGasTemperature', 'refGasPressure', 'refGasViscosity', 'refMeanFreePath', ...
            'sutherlandConstant', 'tubeLength', 'tubeDiameter', 'dmaInnerRadius', ...
            'dmaOuterRadius', 'dmaLength', 'description', 'interval', ...
            'errorCode', 'cpcD50Setting', 'location'};
        head = {11, 1, 1, 0, 290, 100, 1.8e-5, 6e-8, 110, 30, 0.5, 0, 0, 0, ...
            missing_text, missing_text, NaN, missing_text, missing_text};
        second_head = head; second_head(1:4) = {5, 2, 0, 1};
        device_names = {'id', 'parentId', 'model', 'dmaModel', 'cpcModel', ...
            'neutralizerModel', 'impactorModel', 'name', 'productRevision', ...
            'calibrationDate', 'rhtModel', 'rhtSerial'};
        device = {1, 1, '3082', '3081', '3789', '3088', missing_text, ...
            missing_text, missing_text, missing_text, missing_text, missing_text};
        second_device = device; second_device(1:2) = {2, 2};
        make_table('CatenaDataRecord', data_names, [data; invalid; second]);
        make_table('CatenaHeaderRecord', head_names, [head; second_head]);
        make_table('CatenaDeviceRecord', device_names, [device; second_device]);

        function make_table(table_name, columns, rows)
            if strcmp(table_name, missing_table)
                j = find(strcmp(columns, missing_column));
                if isnumeric(rows{1, j}), rows{1, j} = NaN;
                else, rows{1, j} = missing_text;
                end
            end
            types = cell(size(columns));
            integer_columns = {'id', 'dataIndex', 'parentId', 'isValid', ...
                'neutralizerXray', 'multiChargeCorrection', ...
                'diffusionLossCorrection', 'aerosolRH', 'errorCode', ...
                'wideRangeScanMode'};
            for j = 1:numel(columns)
                if any(strcmp(columns{j}, integer_columns)), kind = ' INTEGER';
                elseif isnumeric(rows{1, j}), kind = ' REAL';
                else, kind = ' TEXT';
                end
                types{j} = ['"' columns{j} '"' kind];
            end
            exec(db, ['CREATE TABLE ' table_name ' (' strjoin(types, ',') ')']);
            csv_lines = cell(size(rows, 1)+1, 1);
            csv_lines{1} = strjoin(columns, ',');
            for r = 1:size(rows, 1)
                sql_values = cell(size(columns)); csv_values = cell(size(columns));
                for j = 1:numel(columns)
                    value = rows{r, j};
                    if isscalar(value) && ismissing(value)
                        sql_values{j} = 'NULL';
                        value = '';
                    elseif isnumeric(value)
                        value = sprintf('%.17g', value); sql_values{j} = value;
                    else
                        sql_values{j} = ['''' strrep(value, '''', '''''') ''''];
                    end
                    csv_values{j} = ['"' strrep(value, '"', '""') '"'];
                end
                exec(db, ['INSERT INTO ' table_name ' VALUES (' strjoin(sql_values, ',') ')']);
                csv_lines{r+1} = strjoin(csv_values, ',');
            end
            write(fullfile(sub, [table_name '.csv']), strjoin(csv_lines, newline));
        end
    end

    function write(file, text)
        fid = fopen(file, 'wb');
        if fid < 0, error('sootMosaic:QA:InvImportFailed', 'Cannot write fixture.'); end
        closer = onCleanup(@() fclose(fid));
        fwrite(fid, [strrep(text, sprintf('\r\n'), newline) newline], 'char');
    end
end
