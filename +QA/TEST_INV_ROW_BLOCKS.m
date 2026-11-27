function report = TEST_INV_ROW_BLOCKS()
% "TEST_INV_ROW_BLOCKS" checks row groups and streamed blocks of the kernels.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     report: Named cases and pass flags. Any failure raises...
%         ...sootMosaic:QA:InvRowBlocksFailed. Fixtures are synthetic and no...
%         ...measured instrument files are read
% ----------------------------------------------------------------------- %
% Method: Sipkens et al. (2020, part I, Eqs. 23 and 28); Chen et al. (2024,...
%     ...Eqs. 2 and 5). A group row is the sum of its exposure-weighted bin...
%     ...rows, and a streamed block keeps the source cells within 40 mixing...
%     ...times of its first bin.

try
    cfg = configuration();
    old_warning = warning('off', 'sootMosaic:CHARGE_FRAC:OutsideRange');
    restore_warning = onCleanup(@() warning(old_warning));
    imp = struct('d50_m', 1384e-9, 'cut_factor_1', 1, ...
        'sharpness_1', 9, 'rho_kg_m3', 1000);
    draw = struct('charge_e', 1, 'diffusing_1', false);
    tests = {@group_sums, @group_sizes, @tandem_groups, @history_window, ...
        @streamed_blocks, @streamed_groups, @option_refusals};
    names = {'Group rows equal summed exposure-weighted bin rows', ...
        'Group sizes one and five with a short final group', ...
        'Tandem groups per observation', ...
        'Scan response over a bounded history window', ...
        'Streamed blocks equal the full operator', ...
        'Streamed blocks with groups across block edges', ...
        'Option refusals'};
    pass = false(size(tests));
    for k = 1:numel(tests)
        tests{k}();
        pass(k) = true;
    end
    report = struct('name', names(:), 'pass', num2cell(pass(:)));
catch err
    error('sootMosaic:QA:InvRowBlocksFailed', '%s (%s)', err.message, err.identifier);
end

    function group_sums()
        g = grid_1d();
        n = 32;
        o = observation(n);
        a = INV.KERNEL_1D(g, o, cfg, imp, draw);
        groups = {1:5, 6:10, 11:15, 16:20, 21:25, 26:30, 31:32};
        b = INV.KERNEL_1D(g, o, cfg, imp, draw, struct('row_groups', {groups}));
        expected = zeros(numel(groups), g.Ne);
        for j = 1:numel(groups)
            expected(j, :) = sum(a(groups{j}, :), 1);
        end
        near(b, expected, 1e-12);
        % Unequal volumes enter before the sum, so a scaled volume scales its bins
        o2 = o;
        o2.sample_volume_cm3(3) = 3*o.sample_volume_cm3(3);
        c = INV.KERNEL_1D(g, o2, cfg, imp, draw, struct('row_groups', {groups}));
        a3 = a(3, :);
        near(c(1, :)-b(1, :), 2*a3, 1e-12);
        near(c(2:end, :), b(2:end, :), 0);
        [~, info] = INV.KERNEL_1D(g, o, cfg, imp, draw, ...
            struct('row_groups', {groups}));
        check(size(info.concentration_kernel, 1) == n, ...
            'The concentration kernel keeps one row per source cell.');
    end

    function group_sizes()
        g = grid_1d();
        n = 32;
        o = observation(n);
        a = INV.KERNEL_1D(g, o, cfg, imp, draw);
        one = num2cell(1:n);
        near(INV.KERNEL_1D(g, o, cfg, imp, draw, struct('row_groups', {one})), ...
            a, 0);
        five = arrayfun(@(s) s:min(n, s+4), 1:5:n, 'UniformOutput', false);
        b = INV.KERNEL_1D(g, o, cfg, imp, draw, struct('row_groups', {five}));
        check(size(b, 1) == 7 && isequal(five{end}, 31:32), 'Short final group.');
        near(b(7, :), sum(a(31:32, :), 1), 1e-12);
        % The same solution gives group counts that add to the bin counts
        x = ones(g.Ne, 1);
        near(sum(b*x), sum(a*x), 1e-12*sum(a*x));
    end

    function tandem_groups()
        g2 = INV.Grid({midpoint_centers(60, 160, 5), midpoint_centers(60, 160, 5)});
        o1 = observation(12);
        o2 = observation(12);
        o2.voltage_v = 1.5*o2.voltage_v;
        a = INV.KERNEL_2D(g2, {o1, o2}, {cfg, cfg}, {imp, imp}, draw);
        groups = {{1:4, 5:8, 9:12}, {}};
        [b, info] = INV.KERNEL_2D(g2, {o1, o2}, {cfg, cfg}, {imp, imp}, draw, ...
            struct('row_groups', {groups}));
        check(isequal(info.row_bounds, [1 3; 4 15]), 'Row bounds follow groups.');
        near(b(1, :), sum(a(1:4, :), 1), 1e-12);
        near(b(3, :), sum(a(9:12, :), 1), 1e-12);
        near(b(4:15, :), a(13:24, :), 0);
        bad = {{1:4, 4:8}, {}};
        expect(@() INV.KERNEL_2D(g2, {o1, o2}, {cfg, cfg}, {imp, imp}, draw, ...
            struct('row_groups', {bad})), 'sootMosaic:kernel_product:Groups');
        expect(@() INV.KERNEL_2D(g2, {o1, o2}, {cfg, cfg}, {imp, imp}, draw, ...
            struct('row_groups', {{{1:4}}})), 'sootMosaic:KERNEL_2D:Options');
    end

    function history_window()
        dt = 0.02;
        edges = (-1:dt:17).';
        response = struct('source_edges_s', edges, ...
            'bin_start_s', (700:749).'*dt, 'bin_end_s', (701:750).'*dt, ...
            'tp_s', 0.1, 'tau_s_s', 0.233, 'initial_steady_1', true);
        full = INV.SCAN_RESPONSE('operator', response);
        check(issparse(full), 'The operator is sparse.');
        response.history_window_s = 40*0.233;
        [part, info] = INV.SCAN_RESPONSE('operator', response);
        check(issparse(part) && isequal(size(part), size(full)), 'Same shape.');
        range = info.column_range;
        check(range(1) > 1 && range(2) < size(full, 2), ...
            'The window drops early and late cells.');
        near(part(:, range(1):range(2)), full(:, range(1):range(2)), 0);
        check(nnz(part(:, [1:range(1)-1, range(2)+1:end])) == 0, 'Dropped columns.');
        check(max(abs(info.row_sum_1-1)) < 1e-10, 'Row sums stay at one.');
        response.history_window_s = 0.5;
        [~, info] = INV.SCAN_RESPONSE('operator', response);
        check(max(abs(info.row_sum_1-1)) > 1e-3, ...
            'A short window shows its truncated mass in the row sums.');
        response.history_window_s = -1;
        expect(@() INV.SCAN_RESPONSE('operator', response), ...
            'sootMosaic:SCAN_RESPONSE:Scalar');
    end

    function streamed_blocks()
        g = grid_1d();
        n = 600;
        o = observation(n);
        c = cfg;
        c.scan_response.enabled = true;
        c.si.scan.delay_s = 0.35;
        % The 600 bins start at 14 s of the count array, after the column...
        %     ...transit of 8.9 s, the delay and 18 mixing times
        o.history = command_history();
        o.time_s = 14+(0:n-1)'*0.02;
        o.bin_time_s = 0.02;
        o.sample_volume_cm3 = linspace(0.6, 1.4, n)';
        [a, full_info] = INV.KERNEL_1D(g, o, c, imp, draw);
        [b, info] = INV.KERNEL_1D(g, o, c, imp, draw, ...
            struct('row_block_bins', 100));
        near(b, a, 1e-12*max(abs(a(:))));
        check(isempty(info.operator_1) && ~isempty(full_info.operator_1), ...
            'Streamed blocks form no full operator.');
        check(isempty(info.concentration_kernel), ...
            'Streamed blocks form no full concentration kernel.');
        cells = size(full_info.operator_1, 2);
        blocks = info.row_blocks;
        check(numel(blocks) == 6, 'Six blocks of 100 bins.');
        widths = arrayfun(@(b) diff(b.columns)+1, blocks);
        check(all(widths < cells) && max(widths) < 0.7*cells, ...
            'Each block keeps part of the history.');
        % Block size one bin and a block larger than the scan
        near(INV.KERNEL_1D(g, o, c, imp, draw, struct('row_block_bins', 1000)), ...
            a, 1e-12*max(abs(a(:))));
    end

    function streamed_groups()
        g = grid_1d();
        n = 600;
        o = observation(n);
        c = cfg;
        c.scan_response.enabled = true;
        c.si.scan.delay_s = 0.35;
        o.history = command_history();
        o.time_s = 14+(0:n-1)'*0.02;
        o.bin_time_s = 0.02;
        groups = arrayfun(@(s) s:min(n, s+4), 1:5:n, 'UniformOutput', false);
        full = INV.KERNEL_1D(g, o, c, imp, draw, struct('row_groups', {groups}));
        streamed = INV.KERNEL_1D(g, o, c, imp, draw, ...
            struct('row_groups', {groups}, 'row_block_bins', 98));
        near(streamed, full, 1e-12*max(abs(full(:))));
        check(size(streamed, 1) == 120, 'One row per group.');
    end

    function option_refusals()
        g = grid_1d();
        o = observation(10);
        expect(@() INV.KERNEL_1D(g, o, cfg, imp, draw, struct('rows', 1)), ...
            'sootMosaic:KERNEL_1D:Options');
        expect(@() INV.KERNEL_1D(g, o, cfg, imp, draw, ...
            struct('row_block_bins', 0)), 'sootMosaic:KERNEL_1D:Options');
        expect(@() INV.KERNEL_1D(g, o, cfg, imp, draw, ...
            struct('row_block_bins', 2.5)), 'sootMosaic:KERNEL_1D:Options');
        expect(@() INV.KERNEL_1D(g, o, cfg, imp, draw, ...
            struct('row_groups', {{1:3, 3:5}})), 'sootMosaic:kernel_product:Groups');
        expect(@() INV.KERNEL_1D(g, o, cfg, imp, draw, ...
            struct('row_groups', {{1:11}})), 'sootMosaic:kernel_product:Groups');
        expect(@() INV.KERNEL_1D(g, o, cfg, imp, draw, ...
            struct('coordinates', 'rho_dm')), 'sootMosaic:KERNEL_1D:Options');
    end

    function h = command_history()
        % Voltage command of a count array of 30 s, a low hold of 10 s, a...
        %     ...ramp of 18 s from 10 V to 10 kV and a high hold of 2 s
        h = struct('scan_mode', 'wide_range', 'history_source', 'synthetic', ...
            'count_duration_s', 30, 'ramp_start_s', 10, ...
            'ramp_duration_s', 18, 'low_hold_s', 10, 'high_hold_s', 2, ...
            'voltage_low_v', 10, 'voltage_high_v', 10000);
    end

    function g = grid_1d()
        g = INV.Grid({midpoint_centers(40, 400, 36)});
    end

    function o = observation(n)
        dm = logspace(log10(60), log10(250), n)';
        o = struct('route', 'A', 'reduced', false, 'quantity', 'raw counts', ...
            'source_kind', 'smps_database', 'values', zeros(n, 1), ...
            'voltage_v', voltage(dm*1e-9), ...
            'sample_volume_cm3', linspace(0.5, 1.5, n)');
    end

    function v = voltage(dm)
        [mu, ~, cc, params] = INV.GAS(296.15, 101325, dm, cfg);
        z = params.constants.e_c*cc./(3*pi*mu*dm);
        geom = cfg.si.geometry;
        v = cfg.si.scan.dma_sheath_flow_lpm*log(geom.dma_outer_radius_m/ ...
            geom.dma_inner_radius_m)./(2*pi*geom.dma_length_m*z);
    end
end

function cfg = configuration()
root = fileparts(fileparts(mfilename('fullpath')));
file = fullfile(root, 'config', 'main_inv', 'main_inv_config.example.json');
data.scan = struct('dma_aerosol_flow_lpm', 0.3, ...
    'dma_sheath_flow_lpm', 2.5, 'dma_excess_flow_lpm', 2.5, ...
    'dma_temperature_deg_c', 23, 'dma_pressure_kpa', 101.325, ...
    'aac_temperature_deg_c', 23, 'aac_pressure_kpa', 101.325, ...
    'aac_sample_flow_lpm', 0.3, 'aac_sheath_flow_lpm', 3, ...
    'aac_setpoint_nm', 100, 'aac_speed_rad_s', 362.77443708913876, ...
    'neutralizer_on', true, 'particle_polarity', 'positive', ...
    'delay_s', 0.1, 'delay_adjustment_s', 0, 'bin_time_s', 0.02, ...
    'low_hold_s', 1, 'up_time_s', 120, 'high_hold_s', 2, ...
    'voltage_low_v', 10, 'voltage_high_v', 10000, ...
    'window_min_nm', 17, 'window_max_nm', 800, 'impactor_d50_nm', 1384);
data.instruments = struct('impactor_nozzle_cm', 0.071, 'impactor_flow_lpm', 0.3);
data.penetration.tubes = {struct('id', 'synthetic zero external path', ...
    'length_m', 0, 'bore_mm', 4, 'flow_lpm', 0.3)};
cfg = UTILS.LOAD_MAIN_INV_CONFIG(file, data);
cfg.dma_scan.split_length_cm = [];
cfg.dma_scan.tee_length_cm = [];
cfg.cpc.unity_bound_citation = 'Synthetic bound for QA only';
cfg.cpc.unity_bound_max_deficit = 0.02;
cfg.si.cpc.unity_bound_max_deficit = 0.02;
cfg.cpc.unity_bound_min_diameter_nm = 1;
cfg.si.cpc.unity_bound_min_diameter_nm = 1e-9;
cfg.scan_response.enabled = false;
end

function d = midpoint_centers(low, high, n)
h = log10(high/low)/n;
d = 10.^(log10(low)+h*((1:n)-0.5));
end

function near(actual, expected, tolerance)
check(isequal(size(actual), size(expected)), 'Array shapes differ.');
check(all(isfinite(actual(:))) && ...
    all(abs(actual(:)-expected(:)) <= tolerance), 'Numeric comparison failed.');
end

function expect(fn, identifier)
try
    fn();
catch err
    check(strcmp(err.identifier, identifier), ['Unexpected identifier ' err.identifier]);
    return;
end
error('sootMosaic:QA:InvRowBlocksFailed', 'Expected refusal did not occur.');
end

function check(condition, message)
if ~isscalar(condition) || ~condition
    error('sootMosaic:QA:InvRowBlocksFailed', '%s', message);
end
end
