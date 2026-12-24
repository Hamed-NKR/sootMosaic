function result = main_total_mass(config_path, aerodynamic, options)
% "main_total_mass" computes condition totals from tandem and direct scans.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     config_path: Procedure configuration for the recorded tandem sweeps
%     aerodynamic: Optional structure with condition_id and file, one entry...
%         ...per direct AAC export. Optional recorded_day sets every scan...
%         ...day. Every scan of each file is retained
%     options: Optional Sweeps in the main_peak_tandem contract and...
%         ...Uncertainty with the setpoint_mean options of MASS. Mobility...
%         ...contains reduced direct runs and their inverse diameter laws....
%         ...PeakResult accepts a result of main_peak_tandem with Mass true....
%         ...Absent inputs come from cfg.total_mass and the package readers....
%         ...SizeRelation holds the inputs of total_mass.relation...
%         ...size_power_law, see SIZE_POINTS
% Outputs:
%     result: Totals for low and high agglomeration, all scan and setpoint...
%         ...rows, direct scan masses and uncertainty components (ug/m3)
% ----------------------------------------------------------------------- %
% Method: Full-curve particle means, arithmetic repeat means, one line in...
%     ...logarithms and the integral of supplement Eq. S10. Covariance...
%     ...propagation follows JCGM 100:2008, section 5.

if nargin < 1, config_path = ''; end
if nargin < 2, aerodynamic = []; end
if nargin < 3, options = struct(); end
if ~isstruct(options) || ~isscalar(options) || ...
        any(~ismember(fieldnames(options), ...
        {'Sweeps', 'Uncertainty', 'Mobility', 'PeakResult', ...
        'SizeRelation'}))
    error('sootMosaic:main_total_mass:Options', 'Unknown total mass option.');
end
cfg = UTILS.LOAD_MAIN_INV_CONFIG(config_path);
if isempty(cfg.outputs.root), cfg.outputs.root = 'data'; end
if ~isfolder(cfg.outputs.root), mkdir(cfg.outputs.root); end
uncertainty = get_option(options, 'Uncertainty', cfg.total_mass.uncertainty);
INV.MASS_UNCERTAINTY([], uncertainty);
if any(~ismember(fieldnames(uncertainty), {'FitCovariance', 'FormScale', ...
        'TailScale', 'PartCorrelation', 'FormDistribution', ...
        'TailDistribution', 'CorrelationModel'}))
    error('sootMosaic:MASS:Options', 'Unknown setpoint mass option.');
end
if isempty(aerodynamic), aerodynamic = cfg.total_mass.aerodynamic; end
peak = get_option(options, 'PeakResult', []);
if isempty(peak)
    peak = INV.main_peak_tandem(config_path, struct('Mass', true, ...
        'OutputDir', cfg.outputs.root, ...
        'Sweeps', get_option(options, 'Sweeps', [])));
end
sweeps = MASS_TANDEM_INPUTS(peak, cfg);
if isempty(sweeps)
    error('sootMosaic:main_total_mass:Sweeps', 'No recorded sweeps supplied.');
end
% One set of calibration variables holds for all sweeps and conditions
labels = {'level', 'slope', 'aac_resolution', 'dma_resolution', 'ends'};
if ~isempty(cfg.calibration.k_dm.data_file)
    labels = {'parameter_1', 'parameter_2', 'parameter_3', 'unused', 'unused'};
elseif ~isempty(cfg.calibration.k_dm.uncertainty)
    labels = {'combined', 'unused', 'unused', 'unused', 'unused'};
end
scans = struct([]);
points = struct([]);
for k = 1:numel(sweeps)
    sweep = sweeps(k);
    condition = condition_name(sweep.condition_id);
    local = struct([]);
    for j = 1:numel(sweep.scans)
        % A saved export row takes the counter efficiency chosen here
        scan = INV.EXPORT_EFFICIENCY(sweep.scans(j), cfg);
        % The median follows the saved curve. A row without one keeps its own
        median_source = 'saved';
        if ~isempty(scan.curve_1)
            curve = INV.MASS(INV.Grid({scan.curve_dm_nm(:)'}), ...
                scan.curve_1(:), struct('form', 'median'));
            scan.median_dm_nm = curve.median_dm_nm;
            median_source = 'curve';
        end
        sweeps(k).scans(j) = scan;
        row = scan;
        row.median_source = median_source;
        row.condition = condition;
        row.sweep = sweep.key;
        row.step = scan.step_key;
        row.day = get_option(scan, 'recorded_day', '');
        row.in_total_1 = eligible_day(row.day);
        if isempty(row.day)
            row.flags = union(row.flags, {'record_day_unresolved'}, 'stable');
        elseif ~row.in_total_1
            row.flags = union(row.flags, {'outside_total_days'}, 'stable');
        end
        row.calibration_sensitivity_kg = row.k_sensitivity_kg;
        local = [local; row]; %#ok<AGROW>
    end
    if isempty(local)
        row = INV.MASS(struct('scan_key', '', 'setpoint_nm', NaN, ...
            'observation', [], 'config', []), [], struct('form', 'tandem'), cfg);
        row.step_key = 'missing_sweep';
        row.median_source = 'saved';
        row.condition = condition;
        row.sweep = sweep.key;
        row.step = 'missing_sweep';
        row.day = '';
        row.in_total_1 = false;
        row.calibration_sensitivity_kg = NaN(1, numel(labels));
        row.flags = [row.flags, {'empty_sweep', 'record_day_unresolved'}];
        local = row;
    end
    scans = [scans; local]; %#ok<AGROW>
    if isempty(local), continue; end
    steps = unique({local.step}, 'stable');
    for j = 1:numel(steps)
        rows = local(strcmp({local.step}, steps{j}));
        all_rows = rows;
        missing_day = cellfun(@isempty, {rows.day});
        rows = rows([rows.in_total_1]);
        % The mean of a setpoint takes the repeats that have one, a...
            % ...repeat without a mean stays listed and counted in n_missing
        valued = rows(isfinite([rows.mean_mass_kg]));
        point_day = '';
        if numel(unique({rows.day})) == 1, point_day = rows(1).day; end
        point = struct('da_nm', all_rows(1).da_nm, ...
            'mean_mass_kg', mean([valued.mean_mass_kg]), ...
            'mean_mass_without_k_kg', mean([valued.mean_mass_without_k_kg]), ...
            'median_dm_nm', mean([valued.median_dm_nm]), ...
            'calibration_sensitivity_kg', ...
            mean(vertcat(valued.calibration_sensitivity_kg), 1), ...
            'alternative_mass_kg', alternative_mean(valued), ...
            'dm_nm', repeat_mean(rows, 1), 'gsd_1', repeat_mean(rows, 2), ...
            'sweep', sweep.key, 'day', point_day, 'step', steps{j}, ...
            'condition', condition, ...
            'in_total_1', ~isempty(rows) || any(missing_day), ...
            'n_scans', numel(all_rows), 'n_repeats', numel(valued), ...
            'n_missing_days', nnz(missing_day), ...
            'day_resolved_1', ~any(missing_day) && ~isempty(point_day), ...
            'complete_1', ~any(missing_day) && ~isempty(valued), ...
            'n_missing', nnz(~isfinite([all_rows.mean_mass_kg]) & ...
            ([all_rows.in_total_1] | missing_day)), ...
            'n_flagged', nnz(~cellfun(@isempty, {rows.flags})), ...
            'n_peak_above_top', nnz([rows.peak_above_top_1]), ...
            'n_omitted_seconds', sum([valued.omitted_seconds_1]), ...
            'omitted_counts', sum([valued.omitted_counts_1]));
        if isempty(valued)
            point.calibration_sensitivity_kg = NaN(1, numel(labels));
            point.alternative_mass_kg = NaN(1, 4);
        end
        if any([rows.da_nm] ~= point.da_nm)
            point.mean_mass_kg = NaN;
            point.n_missing = numel(rows);
        end
        points = [points; point]; %#ok<AGROW>
    end
end
sweep_rows = struct([]);
for k = 1:numel(sweeps)
    scan_rows = scans(strcmp({scans.sweep}, sweeps(k).key));
    point_rows = points(strcmp({points.sweep}, sweeps(k).key));
    entry = struct('sweep', sweeps(k).key, 'day', sweeps(k).day, ...
        'condition', condition_name(sweeps(k).condition_id), ...
        'in_total_1', any([scan_rows.in_total_1]), ...
        'n_scans', numel(scan_rows), 'n_setpoints', numel(point_rows), ...
        'n_missing_scans', nnz(~isfinite([scan_rows.mean_mass_kg])), ...
        'empty_1', isempty(scan_rows));
    sweep_rows = [sweep_rows; entry]; %#ok<AGROW>
end
direct = MASS_AAC_INPUTS(aerodynamic, cfg);
relation_form = 'mean_mass';
if isfield(cfg.total_mass, 'relation')
    relation_form = char(cfg.total_mass.relation);
end
if ~any(strcmp(relation_form, {'mean_mass', 'size_power_law'}))
    error('sootMosaic:main_total_mass:Relation', ...
        'total_mass.relation must be mean_mass or size_power_law.');
end
totals = struct();
for condition = {'low', 'high'}
    key = condition{1};
    selected = strcmp({points.condition}, key) & [points.in_total_1];
    p = points(selected);
    held = strcmp({direct.condition}, key) & [direct.in_total_1];
    records = direct(held);
    if strcmp(relation_form, 'size_power_law')
        relation = SIZE_POINTS(p, key, ...
            get_option(options, 'SizeRelation', struct()));
        plain = relation;
        plain.calibrated_1 = true;
    else
        relation = struct('form', 'setpoint_mean', 'points', p);
        without_k = p;
        for j = 1:numel(without_k)
            without_k(j).mean_mass_kg = without_k(j).mean_mass_without_k_kg;
        end
        plain = struct('form', 'setpoint_mean', 'points', without_k);
    end
    totals.(key) = condition_total(records, relation, cfg, uncertainty);
    totals.(key).relation = relation_form;
    uncorrected = condition_total(records, plain, cfg, struct());
    totals.(key).mass_without_k_ugm3 = uncorrected.mass_ugm3;
    totals.(key).k_correction_percent = ...
        100*(uncorrected.mass_ugm3/totals.(key).mass_ugm3-1);
    totals.(key).calibration_labels = labels;
    totals.(key).tail_case_names = {'weaker', 'stronger', 'free_ends', 'to_top'};
    totals.(key).n_sweeps = numel(unique({p.sweep}));
    totals.(key).n_setpoints = numel(p);
    totals.(key).n_missing_setpoints = nnz(~isfinite([p.mean_mass_kg]));
    totals.(key).n_missing_scans = sum([p.n_missing]);
    if strcmp(key, 'low'), expected = 51; else, expected = 45; end
    totals.(key).n_expected_setpoints = expected;
    totals.(key).setpoint_count_matches_1 = numel(p) == expected;
    totals.(key).complete_1 = totals.(key).complete_1 && ...
        totals.(key).setpoint_count_matches_1 && numel(records) == 4 && ...
        all([p.complete_1]);
    totals.(key).n_missing_days = sum([p.n_missing_days]);
    if any([p.n_missing_days] > 0)
        totals.(key).uncertainty_complete_1 = false;
        totals.(key).u_total_ugm3 = NaN;
    end
    totals.(key).n_scans = sum([p.n_scans]);
    totals.(key).n_flagged_scans = sum([p.n_flagged]);
    totals.(key).n_peak_above_top = sum([p.n_peak_above_top]);
    totals.(key).n_omitted_seconds = sum([p.n_omitted_seconds]);
    totals.(key).omitted_counts = sum([p.omitted_counts]);
    totals.(key).n_outside_day_setpoints = nnz(strcmp({points.condition}, key) & ...
        ~[points.in_total_1]);
    if any([p.n_omitted_seconds] > 0) || any(~isfinite([p.n_omitted_seconds]))
        totals.(key).u_total_ugm3 = NaN;
        totals.(key).uncertainty_complete_1 = false;
        totals.(key).count_coverage_note = ...
            'Unmeasured voltage histories have no quantified mass uncertainty';
    else
        totals.(key).count_coverage_note = '';
    end
end
result = struct('totals', totals, 'sweeps', sweep_rows, ...
    'scans', scans, 'points', points, ...
    'aerodynamic', direct, 'n_sweeps', numel(sweeps), ...
    'n_sweeps_outside_days', nnz(~[sweep_rows.in_total_1]), ...
    'n_scans', numel(scans), ...
    'n_saved_medians', nnz(strcmp({scans.median_source}, 'saved') & ...
    isfinite([scans.median_dm_nm])), ...
    'n_scans_outside_days', nnz(~[scans.in_total_1]), ...
    'n_setpoints', numel(points), ...
    'n_setpoints_outside_days', nnz(~[points.in_total_1]), ...
    'n_missing_direct_scans', nnz([direct.missing_1]), ...
    'n_flagged_direct_scans', nnz(~cellfun(@isempty, {direct.flags})), ...
    'n_direct_scans_outside_days', nnz(~[direct.in_total_1]));
result.mobility = mobility_mass(get_option(options, 'Mobility', []), cfg);
if ~isfield(options, 'Mobility')
    result.mobility = MASS_MOBILITY_INPUTS(config_path, cfg, sweeps);
end
result.inputs_complete_1 = totals.low.complete_1 && totals.high.complete_1 && ...
    ~isempty(result.mobility) && all(cellfun(@(r) r.complete_1, result.mobility)) && ...
    numel(result.mobility) == cfg.total_mass.expected_mobility_runs;
result.n_missing_mobility_runs = nnz(cellfun(@(r) ~r.complete_1, result.mobility));
result.uncertainty_complete_1 = result.inputs_complete_1 && ...
    totals.low.uncertainty_complete_1 && ...
    totals.high.uncertainty_complete_1 && ...
    all(cellfun(@(r) r.uncertainty_complete_1, result.mobility));
result.high_over_low = totals.high.mass_ugm3/totals.low.mass_ugm3;
result.u_log_ratio_calibration = NaN;
if isfield(totals.high, 'calibration_sensitivity_ugm3') && ...
        isfield(totals.low, 'calibration_sensitivity_ugm3')
    result.u_log_ratio_calibration = norm( ...
        totals.high.calibration_sensitivity_ugm3/totals.high.mass_ugm3 - ...
        totals.low.calibration_sensitivity_ugm3/totals.low.mass_ugm3);
end
if nargout == 0
    total_mass = result;
    save(fullfile(cfg.outputs.root, 'total_mass.mat'), 'total_mass');
    for mass_condition = {'low', 'high'}
        disp(mass_condition{1});
        disp(result.totals.(mass_condition{1}));
    end
end
end

function rows = mobility_mass(runs, cfg)
% "mobility_mass" applies the SI inverse diameter approximation to each run.
rows = cell(numel(runs), 1);
for k = 1:numel(runs)
    run = runs(k);
    required = {'grid', 'states_cm3_inv', 'relation', 'dilution', ...
        'day', 'condition_id', 'resolution', 'window_nm'};
    if ~all(isfield(run, required)) || ...
            ~strcmp(run.relation.form, 'mobility_inverse')
        error('sootMosaic:main_total_mass:Mobility', ...
            'Supply reduced mobility runs with inverse diameter relations.');
    end
    if ~isscalar(run.dilution) || ~isfinite(run.dilution) || run.dilution <= 0
        error('sootMosaic:main_total_mass:Mobility', 'Invalid dilution ratio.');
    end
    o = get_option(run, 'uncertainty', struct());
    o.resolution = run.resolution;
    if isfield(run, 'covariance_cm6')
        o.covariance_cm6 = run.covariance_cm6*run.dilution^2;
    end
    r = INV.MASS(run.grid, run.states_cm3_inv*run.dilution, run.relation, cfg, o);
    in_window = run.grid.elements(:) >= run.window_nm(1) & ...
        run.grid.elements(:) <= run.window_nm(2);
    r.window_mass_ugm3 = sum(r.cell_mass_ugm3(in_window));
    r.above_top_mass_share = sum(r.cell_mass_ugm3( ...
        run.grid.elements(:) > run.window_nm(2)))/r.mass_ugm3;
    r.n_cells_outside_window = nnz(~in_window);
    r.condition = condition_name(run.condition_id);
    r.day = run.day;
    r.in_total_1 = eligible_day(run.day);
    r.approximation = 'Inverse conditional median diameter relation';
    r.complete_1 = isfinite(r.mass_ugm3);
    rows{k} = r;
end
end

function r = condition_total(records, relation, cfg, options)
% "condition_total" averages the direct scans on their own recorded grids.
r = struct('mass_ugm3', NaN, 'u_total_ugm3', NaN, ...
    'N_cm3_inv', NaN, 'mean_particle_mass_fg', NaN, ...
    'u_fit_ugm3', NaN, 'u_form_ugm3', NaN, 'u_calibration_ugm3', NaN, ...
    'u_tail_ugm3', NaN, ...
    'uncertainty_complete_1', false, 'n_direct_scans', numel(records), ...
    'n_failed_direct_scans', 0, 'scan_mass_ugm3', NaN(numel(records), 1), ...
    'scan_number_cm3', NaN(numel(records), 1), ...
    'scan_flags', {repmat({{}}, numel(records), 1)}, ...
    'complete_1', false, 'n_expected_direct_scans', 4, ...
    'direct_scan_count_matches_1', numel(records) == 4);
if isempty(records), return; end
% A union grid with exact per-scan quadrature weights preserves every bin
diameters = [];
weights = [];
for k = 1:numel(records)
    s = records(k);
    r.scan_flags{k} = s.flags;
    if s.missing_1 || numel(s.diameter_nm) < 2 || ...
            numel(s.diameter_nm) ~= numel(s.values) || ...
            any(~isfinite(s.diameter_nm) | s.diameter_nm <= 0) || ...
            numel(unique(s.diameter_nm)) ~= numel(s.diameter_nm) || ...
            any(~isfinite(s.values) | s.values < 0)
        r.n_failed_direct_scans = r.n_failed_direct_scans+1;
        r.scan_flags{k}{end+1} = 'direct_spectrum_unavailable';
        continue
    end
    [d, order] = sort(s.diameter_nm(:));
    grid = INV.Grid({d'});
    n = s.values(order)*s.dilution;
    one = INV.MASS(grid, n, relation, cfg, options);
    r.scan_mass_ugm3(k) = one.mass_ugm3;
    r.scan_number_cm3(k) = one.N_cm3_inv;
    if ~isfinite(one.mass_ugm3)
        r.n_failed_direct_scans = r.n_failed_direct_scans+1;
        r.scan_flags{k}{end+1} = 'setpoint_relation_unavailable';
    end
    [~, w] = grid.dr();
    diameters = [diameters; d]; %#ok<AGROW>
    weights = [weights; n.*w/numel(records)]; %#ok<AGROW>
end
if r.n_failed_direct_scans > 0, return; end
[d, ~, index] = unique(diameters);
grid = INV.Grid({d'});
[~, w] = grid.dr();
state = accumarray(index, weights)./w;
scan_masses = r.scan_mass_ugm3;
scan_numbers = r.scan_number_cm3;
scan_flags = r.scan_flags;
options.NumberStandardUncertainty = NaN;
if numel(scan_masses) > 1
    options.NumberStandardUncertainty = std(scan_masses)/sqrt(numel(scan_masses));
end
r = INV.MASS(grid, state, relation, cfg, options);
r.n_direct_scans = numel(records);
r.n_failed_direct_scans = 0;
r.scan_mass_ugm3 = scan_masses;
r.scan_number_cm3 = scan_numbers;
r.scan_flags = scan_flags;
r.number_degrees_of_freedom = numel(scan_masses)-1;
r.number_source = 'JCGM 100:2008, 4.2';
r.scan_number_range_cm3 = [min(scan_numbers), max(scan_numbers)];
r.mean_particle_mass_fg = 1e3*r.mass_ugm3/r.N_cm3_inv;
r.scan_range_ugm3 = [min(scan_masses), max(scan_masses)];
r.scan_sd_ugm3 = std(scan_masses);
r.n_expected_direct_scans = 4;
r.direct_scan_count_matches_1 = numel(records) == 4;
end

function yes = eligible_day(day)
% "eligible_day" identifies the recorded operating days of the totals.
if isempty(day), yes = false; return; end
d = datetime(day, 'InputFormat', 'yyyy-MM-dd');
yes = (year(d) == 2024 && ismember(month(d), [7 8])) || ...
    (year(d) == 2025 && month(d) == 2 && d >= datetime(2025, 2, 6));
end

function value = alternative_mean(rows)
% "alternative_mean" averages the curve comparisons of the repeats of one...
%     ...setpoint. A comparison that a repeat lacks takes the mean shift of...
%     ...the repeats that have it, added to the mean of all repeats.
value = NaN(1, 4);
if isempty(rows), return; end
cases = vertcat(rows.alternative_mass_kg);
nominal = [rows.mean_mass_kg]';
for k = 1:size(cases, 2)
    have = isfinite(cases(:, k));
    if all(have)
        value(k) = mean(cases(:, k));
    elseif any(have)
        value(k) = mean(nominal)+mean(cases(have, k)-nominal(have));
    end
end
end

function value = repeat_mean(rows, which)
% "repeat_mean" gives the geometric mean over the repeats of a setpoint of...
%     ...the highest point of the curve (which 1, nm) or of its half-height...
%     ...width as a geometric standard deviation (which 2, -). A repeat...
%     ...without a value leaves the mean to the others.
values = NaN(1, numel(rows));
for k = 1:numel(rows)
    if ~isfield(rows, 'curve_1') || isempty(rows(k).curve_1), continue; end
    if which == 1
        values(k) = rows(k).peak_dm_nm;
    else
        values(k) = half_height_gsd(rows(k).curve_dm_nm, rows(k).curve_1);
    end
end
values = values(isfinite(values) & values > 0);
value = NaN;
if ~isempty(values), value = exp(mean(log(values))); end
end

function gsd = half_height_gsd(d, y)
% "half_height_gsd" reads the width of a curve at half its height. For a...
%     ...lognormal the full width in ln(d) is 2 sqrt(2 ln 2) = 2.3548 ln(gsd).
gsd = NaN;
x = log(d(:));
y = y(:);
[height, top] = max(y);
low = find(y(1:top) < height/2, 1, 'last');
high = top-1+find(y(top:end) < height/2, 1);
if isempty(low) || isempty(high), return; end
left = interp1(y(low:low+1), x(low:low+1), height/2);
right = interp1(y(high-1:high), x(high-1:high), height/2);
gsd = exp((right-left)/(2*sqrt(2*log(2))));
end

function relation = SIZE_POINTS(points, condition, inputs)
% "SIZE_POINTS" gives the inputs of the mobility size power law.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     points: Setpoint rows with da_nm, dm_nm and gsd_1 of their curves
%     condition: low or high
%     inputs: Optional points with condition, da_nm, dm_nm, gsd_1 and...
%         ...sweep, which replace the sizes and widths of the curves, for...
%         ...sizes from another reduction, and optional temperature_k and...
%         ...pressure_pa of the classifier
% Outputs:
%     relation: Relation of form size_power_law for MASS
% ----------------------------------------------------------------------- %
% Method: DEFAULTS.md, section 19. 296.15 K and 101325 Pa are the reference...
%     ...state of the mean free path of Kim et al. (2005).
if ~isstruct(inputs) || ~isscalar(inputs) || any(~ismember( ...
        fieldnames(inputs), {'points', 'temperature_k', 'pressure_pa'}))
    error('sootMosaic:main_total_mass:Options', 'Unknown size relation input.');
end
if isfield(inputs, 'points')
    points = inputs.points(strcmp({inputs.points.condition}, condition));
end
relation = struct('form', 'size_power_law', 'points', points, ...
    'calibrated_1', false, ...
    'temperature_k', get_option(inputs, 'temperature_k', 296.15), ...
    'pressure_pa', get_option(inputs, 'pressure_pa', 101325));
end

function name = condition_name(value)
% "condition_name" reads the two recorded condition labels.
if any(strcmp(value, {'low', 'Lo-Aglom'})), name = 'low';
elseif any(strcmp(value, {'high', 'Hi-Aglom'})), name = 'high';
else
    error('sootMosaic:main_total_mass:Condition', 'Unknown condition label.');
end
end

function value = get_option(s, key, fallback)
% "get_option" reads a supplied value or its stated absence.
value = fallback;
if isfield(s, key), value = s.(key); end
end



function sweeps = MASS_TANDEM_INPUTS(peak, cfg)
% "MASS_TANDEM_INPUTS" retains the expected identities beside peak results.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     peak: Result of main_peak_tandem with Mass enabled
%     cfg: Procedure with the expected tandem scan inventory
% Outputs:
%     sweeps: Mass scans with a missing row for every absent identity
% ----------------------------------------------------------------------- %

sweeps = peak.mass_sweeps;
for k = 1:numel(sweeps)
    if ~isempty(sweeps(k).scans) && ~isfield(sweeps(k).scans, 'recorded_day')
        [sweeps(k).scans.recorded_day] = deal('');
    end
    for name = {'counts', 'record_bins', 'curve_dm_nm', 'curve_1', ...
            'peak_dm_nm', 'export_variants'}
        if ~isempty(sweeps(k).scans) && ~isfield(sweeps(k).scans, name{1})
            for j = 1:numel(sweeps(k).scans)
                sweeps(k).scans(j).(name{1}) = [];
            end
        end
    end
end
path = cfg.total_mass.tandem_inventory;
if isempty(path), return; end
expected = jsondecode(fileread(path));
if iscell(expected), expected = [expected{:}]; end
for k = 1:numel(expected)
    e = expected(k);
    at = [];
    if ~isempty(sweeps), at = find(strcmp({sweeps.key}, e.key)); end
    if numel(at) > 1
        error('sootMosaic:MassInputs:Identity', 'Repeated sweep identity.');
    end
    if isempty(at)
        if isempty(sweeps)
            sweep = rmfield(e, 'scans');
            sweep.scans = struct([]);
            sweeps = sweep;
        else
            sweep = sweeps(1);
            sweep.key = e.key; sweep.day = e.day;
            sweep.condition_id = e.condition_id;
            sweep.campaign_id = e.campaign_id;
            sweep.scans = struct([]);
            sweeps(end+1) = sweep;
        end
        at = numel(sweeps);
    end
    for j = 1:numel(e.scans)
        s = e.scans(j);
        rows = sweeps(at).scans;
        if ~isempty(rows) && any(strcmp({rows.scan}, s.scan_key)), continue; end
        scan = struct('scan_key', s.scan_key, 'setpoint_nm', s.setpoint_nm, ...
            'observation', [], 'config', []);
        row = INV.MASS(scan, [], struct('form', 'tandem'), cfg);
        row.step_key = s.step_key;
        row.flags{end+1} = 'expected_scan_missing';
        sweeps(at).scans = [rows; row];
    end
end
end

function rows = MASS_AAC_INPUTS(entries, cfg)
% "MASS_AAC_INPUTS" keeps every direct scan and every failed input slot.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     entries: AAC files with condition_id, file, expected_scans and...
%         ...optional recorded_day in yyyy-MM-dd form
%     cfg: Configuration with total_mass.aac_spectrum, corrected for the...
%         ...column that the instrument corrected for classifier losses and...
%         ...broadening, uncorrected for the column without it
% Outputs:
%     rows: Number spectra with day membership and failure flags. spectrum...
%         ...names the column. A scan without the chosen column keeps its...
%         ...row with aac_spectrum_unavailable
% ----------------------------------------------------------------------- %

if isempty(entries)
    entries = struct('condition_id', {'low', 'high'}, ...
        'file', {'', ''}, 'expected_scans', {4, 4});
end
if isstruct(entries), entries = num2cell(entries); end
spectrum = 'corrected';
if isfield(cfg.total_mass, 'aac_spectrum')
    spectrum = char(cfg.total_mass.aac_spectrum);
end
if ~any(strcmp(spectrum, {'corrected', 'uncorrected'}))
    error('sootMosaic:MassInputs:Spectrum', ...
        'total_mass.aac_spectrum must be corrected or uncorrected.');
end
rows = struct([]);
for k = 1:numel(entries)
    e = entries{k};
    recorded_day = aac_recorded_day(e);
    if any(strcmp(e.condition_id, {'low', 'Lo-Aglom'}))
        condition = 'low'; day = '2025-02-08'; dilution = 20;
    elseif any(strcmp(e.condition_id, {'high', 'Hi-Aglom'}))
        condition = 'high'; day = '2025-02-06'; dilution = 4;
    else
        error('sootMosaic:MassInputs:Condition', 'Unknown condition.');
    end
    expected = 4;
    if isfield(e, 'expected_scans'), expected = e.expected_scans; end
    validateattributes(expected, {'numeric'}, ...
        {'scalar', 'integer', 'positive', 'finite'});
    base = struct('condition', condition, 'day', '', 'expected_day', day, ...
        'recorded_header_date', '', ...
        'scan_index', NaN, 'scan_index_text', '', ...
        'file_index', k, 'in_total_1', true, ...
        'dilution', dilution, 'spectrum', spectrum, ...
        'diameter_nm', [], 'values', [], ...
        'missing_1', true, 'flags', {{}}, 'bad_rows', [], 'row_indices', []);
    failure = '';
    try
        data = INV.READ_AAC(e.file, true);
    catch err
        detail = INV.DIAGNOSE('data_failure', struct( ...
            'error', err, 'stage', 'aac_file', 'scan_key', ''));
        data = struct('scans', {{}});
        failure = detail.reason;
    end
    for j = 1:max(expected, numel(data.scans))
        row = base;
        row.scan_index = j;
        if j > numel(data.scans)
            row.flags = {'missing_aac_scan', failure};
        else
            scan = data.scans{j};
            row.scan_index = scan.scan_index;
            row.scan_index_text = get_option(scan, 'scan_index_text', '');
            row.diameter_nm = scan.channels.diameter_nm;
            row.values = scan.channels.values;
            row.flags = scan.flags;
            if any(strcmp(scan.flags, 'aac_block_failed'))
                % An unreadable block keeps the values that were parsed
                row.spectrum = 'uncorrected';
            elseif strcmp(spectrum, 'corrected')
                corrected = get_option(scan, 'corrected_spectrum', ...
                    struct('values', []));
                row.values = corrected.values;
                if isempty(row.values)
                    row.flags{end+1} = 'aac_spectrum_unavailable';
                end
            end
            row.bad_rows = get_option(scan, 'bad_rows', []);
            row.row_indices = get_option(scan, 'row_indices', []);
            row = aac_scan_day(row, scan, recorded_day);
            if ~isempty(row.day)
                row.in_total_1 = strcmp(row.day, day);
                if ~row.in_total_1
                    row.flags{end+1} = 'outside_total_days';
                end
            end
            row.missing_1 = isempty(row.day) || isempty(row.values) || ...
                any(strcmp(scan.flags, 'aac_block_failed'));
            if isempty(row.day)
                row.in_total_1 = true;
                row.flags{end+1} = 'aac_day_unresolved';
            end
            if any(~isfinite(row.values) | row.values < 0)
                row.flags{end+1} = 'number_unresolved';
            end
        end
        rows = [rows; row]; %#ok<AGROW>
    end
end
end

function day = aac_recorded_day(entry)
% "aac_recorded_day" validates an optional configured export day.
% ----------------------------------------------------------------------- %
day = get_option(entry, 'recorded_day', '');
if isstring(day) && isscalar(day), day = char(day); end
if isempty(day), day = ''; return; end
valid = ischar(day) && isrow(day) && ...
    ~isempty(regexp(day, '^\d{4}-\d{2}-\d{2}$', 'once'));
if valid
    try
        stamp = datetime(day, 'InputFormat', 'yyyy-MM-dd', ...
            'Format', 'yyyy-MM-dd');
        valid = ~isnat(stamp) && strcmp(char(stamp), day);
    catch
        valid = false;
    end
end
if ~valid
    error('sootMosaic:MassInputs:RecordedDay', ...
        'recorded_day must be a calendar day in yyyy-MM-dd form.');
end
end

function row = aac_scan_day(row, scan, day)
% "aac_scan_day" assigns a scan day and retains its header date.
% ----------------------------------------------------------------------- %
row.recorded_header_date = get_option(scan, 'recorded_header_date', '');
if ~isnat(scan.timestamp)
    row.day = char(datetime(scan.timestamp, 'Format', 'yyyy-MM-dd'));
end
if isempty(day), return; end
row.day = day;
if ~isempty(row.recorded_header_date) && ...
        ~strcmp(day, row.recorded_header_date)
    row.flags{end+1} = 'aac_header_date_mismatch';
end
end

function runs = MASS_MOBILITY_INPUTS(config_path, cfg, sweeps)
% "MASS_MOBILITY_INPUTS" reduces named raw records through package methods.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     config_path: Procedure file used to resolve each recorded scan
%     cfg: Procedure with total_mass.mobility run specifications
%     sweeps: Full-curve mass results saved by main_peak_tandem
% Outputs:
%     runs: Run means, every record result and missing-record counts
% ----------------------------------------------------------------------- %

entries = cfg.total_mass.mobility;
if iscell(entries), entries = [entries{:}]; end
runs = cell(max(numel(entries), cfg.total_mass.expected_mobility_runs), 1);
for k = 1:numel(entries)
    e = entries(k);
    required = {'key', 'condition_id', 'day', 'record_ids', ...
        'sweep_keys', 'dilution'};
    if ~all(isfield(e, required))
        error('sootMosaic:MassInputs:Run', 'Incomplete mobility run specification.');
    end
    database = cfg.inputs.database;
    if isfield(e, 'database'), database = e.database; end
    [ids, identities, selection_flags] = resolve_ids(e, cfg, database);
    known = ids(isfinite(ids));
    if numel(unique(known)) ~= numel(known) || any(known ~= fix(known))
        error('sootMosaic:MassInputs:Ids', 'Record ids must be distinct integers.');
    end
    validateattributes(e.dilution, {'numeric'}, {'scalar', 'positive', 'finite'});
    expected = numel(ids);
    if isfield(e, 'expected_scans'), expected = e.expected_scans; end
    validateattributes(expected, {'numeric'}, {'scalar', 'integer', 'nonnegative'});
    n = max([1, expected, numel(ids)]);
    row = struct('record_id', NaN, 'source_identity', '', 'mass_ugm3', NaN, ...
        'window_mass_ugm3', NaN, 'N_cm3_inv', NaN, 'window_N_cm3_inv', NaN, ...
        'complete_1', false, 'flags', {{}}, 'fit', [], 'mass', [], ...
        'counts', [], 'record_bins', [], 'used_counts', [], ...
        'used_record_bins', [], 'uncovered_counts', [], ...
        'uncovered_record_bins', [], 'voltage_v', [], 'day', '', ...
        'in_total_1', false, 'provisional', true, ...
        'coverage_complete_1', false, 'failure_detail', struct([]));
    records = repmat(row, n, 1);
    uncertainty = get_option(e, 'uncertainty', struct());
    INV.MASS_UNCERTAINTY([], uncertainty);
    if any(~ismember(fieldnames(uncertainty), {'FitCovariance', 'FormScale', ...
            'TailScale', 'PartCorrelation', 'FormDistribution', ...
            'TailDistribution', 'CorrelationModel', 'FormShiftUgM3', 'TailShiftUgM3'}))
        error('sootMosaic:MASS:Options', 'Unknown raw mobility uncertainty option.');
    end
    [law, relation_flag] = inverse_law(sweeps, e.sweep_keys, uncertainty);
    draws = get_option(e, 'propagation_draws', []);
    if ~isempty(draws) && (~isnumeric(draws) || ~isreal(draws) || ...
            size(draws, 1) < 2 || any(~isfinite(draws(:))) || ...
            size(draws, 2) < 3 || any(draws(:, 2) <= 0))
        error('sootMosaic:MASS:Options', 'Invalid joint propagation draws.');
    end
    for j = 1:n
        if j > numel(ids)
            records(j).flags = {'missing_record_selection'};
            continue
        end
        records(j).record_id = ids(j);
        records(j).source_identity = identities{j};
        records(j).flags = selection_flags{j};
        if ~isfinite(ids(j)), continue; end
        try
            c = cfg;
            c.inputs.record_ids = ids(j);
            data = INV.READ_SMPS_DB(database, c, true);
            if isempty(data.scans)
                records(j).flags{end+1} = 'incomplete_database_record';
                if ~isempty(data.excluded) && ...
                        isfield(data.excluded, 'counts_partial')
                    records(j).counts = data.excluded(1).counts_partial;
                end
                if isempty(data.excluded) || isempty(data.excluded(1).scan)
                    records(j).record_bins = (1:numel(records(j).counts))';
                    error('sootMosaic:READ_SMPS_DB:IncompleteRecord', ...
                        'The recorded scan is incomplete.');
                end
                scan = data.excluded(1).scan;
            else
                scan = data.scans{1};
            end
            records(j).counts = scan.channels.values;
            records(j).record_bins = (1:numel(records(j).counts))';
            records(j).flags = [records(j).flags, scan.flags];
            stamp = scan.timestamp;
            stamp.TimeZone = cfg.campaigns.time_zone;
            if ~isnat(stamp)
                records(j).day = char(datetime(stamp, 'Format', 'yyyy-MM-dd'));
                records(j).in_total_1 = eligible_day(records(j).day);
            end
            if ~records(j).in_total_1
                records(j).flags{end+1} = 'outside_total_days';
            end
            if isempty(records(j).day)
                records(j).flags{end+1} = 'record_day_unresolved';
            end
            if ~strcmp(records(j).day, e.day)
                records(j).flags{end+1} = 'record_day_mismatch';
            end
            if isfield(scan, 'failure_detail')
                records(j).failure_detail = scan.failure_detail;
                continue
            end
            if isempty(data.scans)
                if any(strcmp(scan.flags, 'record_invalid'))
                    error('sootMosaic:READ_SMPS_DB:InvalidRecord', ...
                        'The record carries an invalid flag.');
                end
                error('sootMosaic:READ_SMPS_DB:IncompleteRecord', ...
                    'The recorded scan is incomplete.');
            end
            if ~records(j).in_total_1, continue; end
            scan.campaign_dilution_factor = e.dilution;
            [obs, c] = INV.OBSERVATION(scan, config_path);
            % The labels that the count variance asks of every record
            obs.campaign_id = e.key;
            obs.condition_id = e.condition_id;
            obs.source_id = identities{j};
            records(j).flags = [records(j).flags, ...
                obs.flags(~ismember(obs.flags, scan.flags))];
            records(j).used_counts = obs.values;
            records(j).used_record_bins = obs.record_bins;
            uncovered = true(numel(records(j).counts), 1);
            uncovered(obs.record_bins) = false;
            records(j).uncovered_record_bins = find(uncovered);
            records(j).uncovered_counts = obs.mask.left_out_counts;
            records(j).provisional = obs.provisional;
            records(j).coverage_complete_1 = ~obs.provisional && ...
                obs.masked_bins == 0 && obs.mask.record_bin_count == ...
                numel(records(j).counts);
            if obs.provisional
                records(j).flags{end+1} = 'dead_time_unresolved';
            end
            if obs.masked_bins > 0
                records(j).flags{end+1} = 'uncovered_history';
            end
            records(j).voltage_v = obs.voltage_v;
            if ~isempty(relation_flag)
                records(j).flags{end+1} = relation_flag;
                continue
            end
            relation = law;
            relation.temperature_k = c.si.scan.dma_temperature_deg_c;
            relation.pressure_pa = c.si.scan.dma_pressure_kpa;
            [mass, fit, grid] = mobility_refit(obs, c, relation, uncertainty);
            try
                mass = mobility_propagation(mass, obs, c, relation, ...
                    uncertainty, draws);
            catch err
                detail = INV.DIAGNOSE('data_failure', struct('error', err, ...
                    'stage', 'database_scan', 'scan_key', identities{j}));
                records(j).flags{end+1} = detail.reason;
                records(j).failure_detail = detail;
                mass.relation_sensitivity_ugm3(:) = NaN;
                mass.calibration_sensitivity_ugm3(:) = NaN;
                mass.refit_resolved_1 = false;
                mass.refit_step_difference_ugm3 = NaN(1, ...
                    2+numel(mass.calibration_sensitivity_ugm3));
                mass.mass_draws_ugm3 = NaN(size(draws, 1), 1);
                for name = {'u_fit', 'u_fit_independent', 'u_fit_sweep', ...
                        'u_fit_day', 'u_fit_supplied', 'u_relation', ...
                        'u_calibration', 'u_total'}
                    mass.([name{1} '_ugm3']) = NaN;
                end
                mass.uncertainty_complete_1 = false;
            end
            window = [c.scan.window_min_nm, c.scan.window_max_nm];
            inside = grid.elements(:) >= window(1) & ...
                grid.elements(:) <= window(2);
            [~, width] = grid.dr();
            records(j).mass_ugm3 = mass.mass_ugm3;
            records(j).window_mass_ugm3 = sum(mass.cell_mass_ugm3(inside));
            records(j).N_cm3_inv = mass.N_cm3_inv;
            records(j).window_N_cm3_inv = ...
                sum(fit.one_population.latent_cm3_inv(inside).*width(inside));
            records(j).fit = struct('one_population', fit.one_population);
            records(j).mass = mass;
            records(j).complete_1 = isfinite(mass.mass_ugm3);
        catch err
            detail = INV.DIAGNOSE('data_failure', struct('error', err, ...
                'stage', 'database_scan', 'scan_key', identities{j}));
            records(j).flags{end+1} = detail.reason;
            records(j).failure_detail = detail;
        end
    end
    run = struct('key', e.key, 'condition', e.condition_id, 'day', e.day, ...
        'records', records, 'n_expected', expected, ...
        'n_records', nnz(isfinite(ids)), 'n_record_slots', numel(ids), ...
        'n_missing', nnz(~[records.complete_1]), ...
        'n_flagged', nnz(~cellfun(@isempty, {records.flags})), ...
        'complete_1', all([records.complete_1]) && numel(ids) == expected, ...
        'uncertainty_complete_1', false, 'relation', law, ...
        'in_total_1', any([records.in_total_1]), ...
        'approximation', 'Inverse full-curve conditional median');
    selected = records([records.in_total_1]);
    run.n_outside_days = nnz(~[records.in_total_1]);
    unknown_day = cellfun(@isempty, {records.day});
    run.n_missing = nnz(~[records.complete_1] & ...
        ([records.in_total_1] | unknown_day));
    run.complete_1 = ~isempty(selected) && all([selected.complete_1]) && ...
        numel(ids) == expected && ~any(unknown_day);
    for field = {'mass_ugm3', 'window_mass_ugm3', 'N_cm3_inv', 'window_N_cm3_inv'}
        run.(field{1}) = mean([selected.(field{1})]);
        if any(unknown_day), run.(field{1}) = NaN; end
    end
    run.u_total_ugm3 = NaN;
    if run.complete_1
        masses = [selected.mass];
        budget = struct('mass_ugm3', run.mass_ugm3, ...
            'form_shift_ugm3', masses(1).form_shift_ugm3, ...
            'tail_shift_ugm3', masses(1).tail_shift_ugm3);
        j = mean(vertcat(masses.relation_sensitivity_ugm3), 1);
        for name = {'independent', 'sweep', 'day', 'supplied'}
            covariance = law.fit.(name{1});
            value = NaN;
            if all(isfinite(covariance(:)))
                value = sqrt(max(j*covariance*j', 0));
            end
            budget.(['u_fit_' name{1} '_ugm3']) = value;
        end
        choice = get_option(uncertainty, 'FitCovariance', '');
        if isnumeric(choice) && ~isempty(choice), choice = 'supplied'; end
        budget.u_fit_ugm3 = NaN;
        if ~isempty(choice)
            budget.u_fit_ugm3 = budget.(['u_fit_' choice '_ugm3']);
        end
        budget.calibration_sensitivity_ugm3 = ...
            mean(vertcat(masses.calibration_sensitivity_ugm3), 1);
        budget.u_calibration_ugm3 = norm(budget.calibration_sensitivity_ugm3);
        uncertainty.NumberStandardUncertainty = NaN;
        if numel(selected) > 1
            uncertainty.NumberStandardUncertainty = ...
                std([selected.mass_ugm3])/sqrt(numel(selected));
        end
        budget = INV.MASS_UNCERTAINTY(budget, uncertainty);
        run.uncertainty = budget;
        run.u_total_ugm3 = budget.u_total_ugm3;
        run.uncertainty_complete_1 = budget.uncertainty_complete_1;
        run.number_degrees_of_freedom = numel(selected)-1;
        if ~all([selected.coverage_complete_1]) || ~all([masses.refit_resolved_1])
            run.u_total_ugm3 = NaN;
            run.uncertainty_complete_1 = false;
            run.uncertainty.u_total_ugm3 = NaN;
            run.uncertainty.uncertainty_complete_1 = false;
        end
        run.propagation = struct('linear', run.uncertainty, ...
            'monte_carlo', struct('mass_draws_ugm3', [], ...
            'mean_mass_ugm3', NaN, 'u_law_calibration_ugm3', NaN, ...
            'u_total_ugm3', NaN, 'includes_number_discrepancy_1', false));
        if ~isempty(draws)
            sampled = mean(horzcat(masses.mass_draws_ugm3), 2);
            run.propagation.monte_carlo.u_law_calibration_ugm3 = std(sampled);
            n_parameters = 2+numel(budget.calibration_sensitivity_ugm3);
            if size(draws, 2) == n_parameters+3
                sampled = sampled+sum(draws(:, n_parameters+(1:3)), 2);
                run.propagation.monte_carlo.u_total_ugm3 = std(sampled);
                run.propagation.monte_carlo.includes_number_discrepancy_1 = true;
            end
            run.propagation.monte_carlo.mass_draws_ugm3 = sampled;
            run.propagation.monte_carlo.mean_mass_ugm3 = mean(sampled);
            % Keep both propagation results without selecting a total
            run.u_total_ugm3 = NaN;
            run.uncertainty_complete_1 = false;
        end
    end
    runs{k} = run;
end
for k = numel(entries)+1:numel(runs)
    runs{k} = struct('key', sprintf('unidentified_run_%d', k), ...
        'condition', '', 'day', '', 'records', struct([]), ...
        'n_expected', NaN, 'n_records', 0, 'n_missing', NaN, 'n_flagged', 1, ...
        'complete_1', false, 'uncertainty_complete_1', false, ...
        'in_total_1', false, 'mass_ugm3', NaN, 'N_cm3_inv', NaN, ...
        'window_mass_ugm3', NaN, 'window_N_cm3_inv', NaN, ...
        'flags', {{'missing_run_selection'}});
end
end

function [ids, identities, flags] = resolve_ids(entry, cfg, database)
% "resolve_ids" matches every exported start to the existing database reader.
ids = entry.record_ids(:);
identities = cellstr(string(ids));
flags = repmat({{}}, numel(ids), 1);
if ~isempty(ids)
    if any(~isfinite(ids))
        error('sootMosaic:MassInputs:Ids', 'Explicit record ids must be finite.');
    end
    return
end
if ~isfield(entry, 'export_file') || isempty(entry.export_file), return; end
try
    exports = INV.READ_SMPS(fullfile(cfg.inputs.smps_dir, entry.export_file));
catch err
    detail = INV.DIAGNOSE('data_failure', struct( ...
        'error', err, 'stage', 'export', 'scan_key', ''));
    ids = NaN;
    identities = {'export_scan_unavailable'};
    flags = {{'export_identity_unavailable', detail.reason}};
    return
end
n = numel(exports.scans);
ids = NaN(n, 1); identities = cell(n, 1);
flags = repmat({{'database_identity_unavailable'}}, n, 1);
for j = 1:n
    scan = exports.scans{j};
    identities{j} = sprintf('export_scan_%d', scan.scan_index);
end
try
    c = cfg; c.inputs.record_ids = [];
    data = INV.READ_SMPS_DB(database, c, true);
catch err
    detail = INV.DIAGNOSE('data_failure', struct( ...
        'error', err, 'stage', 'database_index', 'scan_key', ''));
    for j = 1:n, flags{j}{end+1} = detail.reason; end
    return
end
candidates = data.scans;
for j = 1:numel(data.excluded)
    scan = data.excluded(j).scan;
    if ~isempty(scan) && isfield(scan, 'timestamp')
        candidates{end+1} = scan; %#ok<AGROW>
    end
end
for j = 1:n
    stamp = exports.scans{j}.timestamp;
    stamp.TimeZone = cfg.campaigns.time_zone;
    stamp.TimeZone = 'UTC';
    match = find(cellfun(@(s) isequal(s.timestamp, stamp), candidates));
    if numel(match) == 1
        ids(j) = candidates{match}.record_id;
        flags{j} = {};
    elseif numel(match) > 1
        flags{j} = {'ambiguous_database_identity'};
    end
end
end

function [law, flag] = inverse_law(sweeps, keys, options)
% "inverse_law" fits the mean conditional median of each setpoint. Every...
%     ...repeat stays listed, and one without a median leaves the mean to...
%     ...the others. A setpoint without any median leaves the law open.
law = struct('form', 'mobility_inverse', 'a', NaN, 'q', NaN, ...
    'calibrated_1', false);
law.selection = struct('scan', {}, 'day', {}, 'in_fit_1', {}, ...
    'record_counts', {}, 'flags', {});
law.points = struct('sweep', {}, 'step', {}, 'median_dm_nm', {}, ...
    'n_repeats', {}, 'n_missing', {}, ...
    'n_missing_days', {}, 'day_resolved_1', {}, 'complete_1', {});
law.complete_1 = false;
choice = get_option(options, 'FitCovariance', '');
law.fit = INV.MASS_FIT([], [], {}, {}, choice);
flag = 'median_relation_unavailable';
keys = cellstr(keys);
if isempty(keys) || any(~ismember(keys, {sweeps.key})), return; end
d = []; m = []; sweep_labels = {}; days = {}; missing_sweep = false;
missing_day = false;
for k = find(ismember({sweeps.key}, keys))
    scans = sweeps(k).scans;
    if isempty(scans), missing_sweep = true; continue; end
    keep = false(1, numel(scans));
    for j = 1:numel(scans)
        day = get_option(scans(j), 'recorded_day', '');
        keep(j) = ~isempty(day) && eligible_day(day);
        scans(j).day = day;
        flags = {};
        if ~keep(j), flags = {'outside_total_days'}; end
        if isempty(day), flags = {'record_day_unresolved'}; end
        valued = isfinite(scans(j).median_dm_nm);
        if ~valued, flags{end+1} = 'median_unavailable'; end %#ok<AGROW>
        law.selection(end+1) = struct('scan', scans(j).scan, ...
            'day', day, 'in_fit_1', keep(j) && valued, ...
            'record_counts', scans(j).record_counts, 'flags', {flags});
    end
    steps = unique({scans.step_key}, 'stable');
    for j = 1:numel(steps)
        member = strcmp({scans.step_key}, steps{j});
        undated = member & cellfun(@isempty, {scans.day});
        p = scans(member & keep);
        % A repeat without a median leaves the setpoint and its day to the...
            % ...others
        finite_median = isfinite([scans.median_dm_nm]);
        valued = scans(member & keep & finite_median);
        n_failed = nnz(member & (keep | undated) & ~finite_median);
        if ~isempty(valued), undated = undated & finite_median; end
        n_missing = nnz(undated);
        missing_day = missing_day || n_missing > 0;
        law.points(end+1) = struct('sweep', sweeps(k).key, ...
            'step', steps{j}, 'median_dm_nm', mean([valued.median_dm_nm]), ...
            'n_repeats', numel(valued), 'n_missing', n_failed, ...
            'n_missing_days', n_missing, ...
            'day_resolved_1', n_missing == 0 && numel(unique({valued.day})) == 1, ...
            'complete_1', n_missing == 0 && ~isempty(valued));
        if isempty(p), continue; end
        d(end+1, 1) = p(1).da_nm; %#ok<AGROW>
        m(end+1, 1) = mean([valued.median_dm_nm]); %#ok<AGROW>
        sweep_labels{end+1} = sweeps(k).key; %#ok<AGROW>
        point_days = {valued.day};
        if numel(unique(point_days)) == 1
            days{end+1} = point_days{1}; %#ok<AGROW>
        else
            days{end+1} = ''; %#ok<AGROW>
        end
    end
end
if missing_sweep || numel(d) < 3 || ...
        any(~isfinite(d+m) | d <= 0 | m <= 0), return; end
a = [ones(size(d)), log(d/100)];
if rank(a) < 2, return; end
law.fit = INV.MASS_FIT(log(d/100), log(m), sweep_labels, days, choice);
b = law.fit.coefficients;
if b(2) <= 0, return; end
law.a = b(1); law.q = b(2);
flag = '';
law.complete_1 = ~missing_day;
if missing_day, flag = 'median_relation_incomplete'; end
end

function rho = density(dm, law, cfg, calibration, sampled)
% "density" maps the inverse diameter law onto the grid support test.
if nargin < 4, calibration = []; end
if nargin < 5, sampled = false; end
da = 100e-9*exp((log(dm*1e9)-law.a)/law.q);
rho = INV.RHO_EFF(da, dm, law.temperature_k, law.pressure_pa, cfg);
[factor, ~] = INV.CALIB_K(dm, cfg);
rho = rho./factor;
if ~isempty(calibration)
    rho = rho.*calibration_factor(dm, cfg, [], calibration, sampled);
end
end

function factor = calibration_factor(dm, cfg, resolution, displacement, sampled)
% "calibration_factor" applies shared standardized calibration coordinates.
if nargin < 5, sampled = true; end
if all(displacement == 0), factor = ones(size(dm)); return; end
[nominal, u, in_range, ~, provenance, parts] = ...
    INV.CALIB_K(dm, cfg, resolution);
if ~isempty(provenance.relative_parameter_basis)
    basis = provenance.relative_parameter_basis;
elseif all(isfinite(parts(:)))
    basis = parts.*sqrt(provenance.part_variances);
else
    basis = u(:);
end
if size(basis, 2) ~= numel(displacement)
    error('sootMosaic:MASS:Options', ...
        'Joint draws require one coordinate per calibration component.');
end
if sampled && ~isempty(provenance.parameter_basis)
    parameters = [provenance.offset; provenance.coefficient; ...
        provenance.exponent]+provenance.parameter_basis*displacement(:);
    drawn = cfg;
    drawn.si.calibration.k_dm.offset = parameters(1);
    drawn.si.calibration.k_dm.coefficient = parameters(2);
    drawn.si.calibration.k_dm.exponent = parameters(3);
    drawn.si.calibration.k_dm.data_file = '';
    drawn.si.calibration.k_dm.uncertainty = [];
    sampled_k = INV.CALIB_K(dm, drawn, resolution);
    if any(~in_range(:))
        % Enlarge parameter displacements outside the calibrated range
        shift = provenance.out_of_range_uncertainty_factor * ...
            provenance.parameter_basis*displacement(:);
        drawn.si.calibration.k_dm.offset = provenance.offset+shift(1);
        drawn.si.calibration.k_dm.coefficient = provenance.coefficient+shift(2);
        drawn.si.calibration.k_dm.exponent = provenance.exponent+shift(3);
        outside_k = INV.CALIB_K(dm(~in_range), drawn);
        sampled_k(~in_range) = outside_k;
    end
    factor = nominal./sampled_k;
elseif sampled
    relative = 1+basis*displacement(:);
    if any(~isfinite(relative) | relative <= 0)
        error('sootMosaic:CALIB_K:FactorRange', ...
            'The drawn calibration factor must be positive and finite.');
    end
    factor = 1./relative;
else
    factor = exp(-basis*displacement(:));
end
factor = reshape(factor, size(dm));
end

function [mass, fit, grid] = mobility_refit(obs, cfg, law, options, calibration, sampled)
% "mobility_refit" repeats support selection, the count fit and quadrature.
if nargin < 5, calibration = []; end
if nargin < 6, sampled = false; end
rho = @(dm) density(dm, law, cfg, calibration, sampled);
[grid, support] = INV.GRID_RULE(obs, cfg, rho, struct(), [], ...
    struct('cover_window', true));
% The mass reads the fitted population alone, which PEAK_FIT solves first....
    % ...The test for a second population, the profile check and the...
    % ...interval bootstrap leave it unchanged and are not repeated here
single = cfg;
single.peak_fit.max_populations = 1;
fit = INV.PEAK_FIT(obs, grid, single, support.impactor, ...
    struct('profile_check_1', false, 'bootstrap_max_count', 0));
resolution = [NaN, cfg.scan.dma_sheath_flow_lpm / ...
    cfg.scan.dma_aerosol_flow_lpm];
options.resolution = resolution;
mass = INV.MASS(grid, fit.one_population.latent_cm3_inv, law, cfg, options);
if ~isempty(calibration)
    factor = calibration_factor(grid.elements(:)*1e-9, cfg, ...
        resolution, calibration, sampled);
    mass.particle_mass_kg = mass.particle_mass_kg.*factor;
    mass.cell_mass_ugm3 = mass.cell_mass_ugm3.*factor;
    mass.mass_ugm3 = sum(mass.cell_mass_ugm3);
end
end

function mass = mobility_propagation(mass, obs, cfg, law, options, draws)
% "mobility_propagation" carries the fitted distribution through each input.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     mass: Nominal integral and calibration components
%     obs, cfg, law: Count observation, scan settings and inverse law
%     options: Uncertainty laws and covariance selection
%     draws: Joint draws of a, q and standardized calibration coordinates
% Outputs:
%     mass: Refit sensitivities, linear budget and sampled mass integrals
% ----------------------------------------------------------------------- %
% Method: JCGM 100 (2008), section 5, and JCGM 101 (2008), sections 6 and 7.
n = numel(mass.calibration_sensitivity_ugm3);
theta = [law.a, law.q, zeros(1, n)];
evaluate = @(x) mobility_value(x, obs, cfg, law);
active = [true true isfinite(mass.calibration_sensitivity_ugm3)];
step = 1e-3*max(1, abs(theta));
step(2) = min(step(2), law.q/4);
[sensitivity, difference] = refit_sensitivity(evaluate, theta, active, step);
mass.relation_sensitivity_ugm3 = sensitivity(1:2);
mass.calibration_sensitivity_ugm3 = sensitivity(3:end);
mass.refit_step_difference_ugm3 = difference;
mass.refit_resolved_1 = all(isfinite(sensitivity)) && ...
    all(abs(difference) <= 0.05*max(abs(sensitivity), ...
    1e-8*mass.mass_ugm3));
mass.u_calibration_ugm3 = norm(sensitivity(3:end));
for name = {'independent', 'sweep', 'day', 'supplied'}
    covariance = law.fit.(name{1});
    value = NaN;
    if all(isfinite(covariance(:)))
        j = sensitivity(1:2);
        value = sqrt(max(j*covariance*j', 0));
    end
    mass.(['u_fit_' name{1} '_ugm3']) = value;
end
choice = get_option(options, 'FitCovariance', '');
if isnumeric(choice) && ~isempty(choice), choice = 'supplied'; end
mass.u_fit_ugm3 = NaN;
if ~isempty(choice), mass.u_fit_ugm3 = mass.(['u_fit_' choice '_ugm3']); end
mass.u_relation_ugm3 = mass.u_fit_ugm3;
mass = INV.MASS_UNCERTAINTY(mass, options);
mass.mass_draws_ugm3 = [];
if ~isempty(draws)
    if ~ismember(size(draws, 2), [numel(theta), numel(theta)+3])
        error('sootMosaic:MASS:Options', ...
            ['Joint draws require a, q and all calibration coordinates, ' ...
            'with optional number, form and tail mass displacements.']);
    end
    mass.mass_draws_ugm3 = zeros(size(draws, 1), 1);
    for k = 1:size(draws, 1)
        mass.mass_draws_ugm3(k) = mobility_value( ...
            draws(k, 1:numel(theta)), obs, cfg, law, true);
    end
end
end

function value = mobility_value(theta, obs, cfg, law, sampled)
% "mobility_value" evaluates one joint relation and calibration state.
if nargin < 5, sampled = false; end
law.a = theta(1);
law.q = theta(2);
mass = mobility_refit(obs, cfg, law, struct(), theta(3:end), sampled);
value = mass.mass_ugm3;
end

function [sensitivity, difference] = refit_sensitivity(evaluate, theta, active, h)
% "refit_sensitivity" checks central differences at two step sizes.
if nargin < 3, active = true(size(theta)); end
if nargin < 4, h = 1e-3*max(1, abs(theta)); end
sensitivity = NaN(size(theta));
difference = NaN(size(theta));
for k = find(active)
    coarse = NaN;
    for scale = [1, 0.5]
        upper = theta; lower = theta;
        upper(k) = upper(k)+scale*h(k);
        lower(k) = lower(k)-scale*h(k);
        value = (evaluate(upper)-evaluate(lower))/(2*scale*h(k));
        if scale == 1, coarse = value; end
    end
    sensitivity(k) = value;
    difference(k) = value-coarse;
end
end
