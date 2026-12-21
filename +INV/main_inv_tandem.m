function result = main_inv_tandem(config_path, opts)
% "main_inv_tandem" re-processes tandem AAC-SMPS sweeps into effective density.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     config_path: Procedure configuration file, or empty for the...
%         ...environment selector and the local file beside the example
%     opts: Optional structure with the fields
%     Stage: all (default), two2d, one1d, routeb, paired, combine or...
%         ...write. A later stage
%         ...reads the checkpoints of the earlier ones
%     RunKeys: Sweep keys to process, empty for every sweep
%     Resume: true reuses the sweep checkpoints of an earlier run and the...
%         ...finished inversions saved under checkpoints/solves of the...
%         ...output folder, unless they come from another software version
%     Synthetic: Structure with sweeps (see below) and variance_model,...
%         ...the pooled variance coefficients gamma2_cm6_inv,...
%         ...tau_within2_ratio2 and tau_between2_ratio2. A synthetic run is...
%         ...never releasable. Without it the sweeps come from the campaign...
%         ...table of campaigns.table, checked against its manifest, with...
%         ...the records of inputs.databases
%     VarianceModel: Variance coefficients of a campaign run, the fields...
%         ...of Synthetic.variance_model. A campaign run stops without them
%     Release: true stops the run before any inversion unless it is...
%         ...releasable, which needs a passing gate record
%     GateRecord: Gate record of the validation suite, a MAT or JSON file...
%         ...or a structure, passed to the release check
%     OutputDir: Output folder, outputs.root of the configuration by default
%     A sweep holds key, condition_id, campaign_id, day, use,...
%         ...trend_per_s, trend_sd_per_s and scans, a structure array with...
%         ...scan_key, step_key, step_order, setpoint_nm, disposition,...
%         ...time_s, detector_mode, route (A for a complete record, B for...
%         ...the fallback of an incomplete one), observation (route A...
%         ...counts) and config (the resolved configuration of that scan)....
%         ...Optional export (MCC-off export, required for route B) and...
%         ...reduction_model (dead_time_factor_1, channel_map_1 and...
%         ...channel_factor_cm3_inv_per_count) bring a complete scan into...
%         ...the route B gate
% Outputs:
%     result: Sweep results per variant, the 1D checks of every sweep (peak...
%         ...fit and full-kernel inversion per setpoint, when...
%         ...tandem.variants lists them), route B gates per campaign, run...
%         ...combinations per condition,...
%         ...the validation table effective_density_data, metadata, the...
%         ...run record and the release decision
% ----------------------------------------------------------------------- %
% Method: Indirect 2D inversion on a (da, dm) grid with the ridge centroid...
%     ...per mobility column turned into rho_eff(dm), Sipkens et al. (2020,...
%     ...parts I and II); direct inversion on a (rho, dm) grid, Sipkens and...
%     ...Corbin (2025, Eqs. 27 and 28); k(dm) applied once, Kiasadegh et...
%     ...al. (2026, Eqs. 33 and 34); run combination, Jackson and Riley...
%     ...(2014); average over prior families, Kass and Raftery (1995, Eqs....
%     ...16 and 18); 1D checks per setpoint, the peak fit of Kiasadegh et...
%     ...al. (2026, Sec. 3.3) and the full-kernel inversion of Sipkens et...
%     ...al. (2020, parts I and II), with the density relation of Tavakoli...
%     ...and Olfert (2014). Procedure defaults are described in...
%     ...config/main_inv/DEFAULTS.md, section 18.

if nargin < 1, config_path = ''; end
if nargin < 2 || isempty(opts), opts = struct(); end
opts = read_options(opts);
clock_start = tic;
% Plain procedure configuration, kept apart from any campaign value
procedure = procedure_source(config_path);
cfg = procedure.cfg;
% The procedure file names the curve of k(dm) before anything is read
calibration_labels(cfg, 'main_inv_tandem', procedure.path);
% Campaign input. The sweeps of the campaign table and the variance model...
    % ...given with them take the place of the synthetic ones, and...
    % ...opts.Synthetic.given stays false
campaign_input = [];
if ~opts.Synthetic.given
    [opts.Synthetic, campaign_input] = campaign_source(procedure, opts);
end
sweeps = select_sweeps(opts.Synthetic.sweeps, opts.RunKeys, cfg);
% Certified sections of every scan configuration against the procedure
projection = certified_projection(procedure, sweeps);
if ~isempty(projection.differences) && opts.Release
    fail('CertifiedSection', ['Campaign data changes a certified section (' ...
        strjoin(unique({projection.differences.section}), ', ') ').']);
end
out_dir = output_folder(cfg, opts);
% Store of the finished long inversions, saved beside the checkpoints and...
    % ...read back on resume
opts.Store = solve_store(procedure, cfg, opts, out_dir);
stages = stage_list(opts.Stage);
check_calibration(sweeps, cfg);
check_charges(sweeps);
check_settings(cfg);
% The 2D stages read tandem.variants as the 2D variants, the 1D checks of...
    % ...stage one1d are kept apart
[cfg.tandem.variants, checks] = split_variants(cfg.tandem.variants);
check_route_model(sweeps, opts.Synthetic.variance_model);
timing = struct('stage', {}, 'seconds', {});
% A release request is decided before any inversion, from the digests alone
record = run_record(procedure, sweeps, opts, projection, timing, 0);
record.campaign_input = campaign_input;
if opts.Release
    release = release_check(procedure, record, projection, opts);
    if ~release.releasable
        fail('NotReleasable', ['The run is not releasable (' ...
            strjoin(release.reasons, '; ') ').']);
    end
end
% Checkpoints bound to code, procedure, inputs and draw plan
digests = checkpoint_digests(procedure, sweeps, cfg, opts);
% Stage two2d, the primary and the direct 2D estimates of every sweep
results = cell(numel(sweeps), 1);
if any(strcmp(stages, 'two2d'))
    t0 = tic;
    results = two2d_stage(sweeps, cfg, opts, out_dir, digests);
    timing(end+1) = struct('stage', 'two2d', 'seconds', toc(t0));
else
    for s = 1:numel(sweeps)
        results{s} = read_checkpoint(out_dir, sweeps(s).key, 'two2d', ...
            digests{s});
        if isempty(results{s})
            fail('Checkpoint', ['No checkpoint of sweep ' sweeps(s).key '.']);
        end
    end
end
% Fallback scans always come from the current inputs
for s = 1:numel(sweeps), results{s}.fallback = sweeps(s).fallback; end
% Stage one1d, the per-setpoint 1D checks beside the 2D estimates. It needs...
    % ...the primary fit of each sweep, so it follows two2d
run_checks = any(strcmp(stages, 'one1d'));
t0 = tic;
checked = one1d_checks(sweeps, results, checks, cfg, opts, out_dir, digests, ...
    run_checks);
if run_checks && ~isempty(checks)
    timing(end+1) = struct('stage', 'one1d', 'seconds', toc(t0));
end
% Stage routeb, the route B gate per campaign and the fallback scans, kept...
    % ...as a checkpoint bound to every input including the exports
route_digest = INV.RELEASE_GATE('hash', {digests, input_digest(sweeps)});
if any(strcmp(stages, 'routeb'))
    t0 = tic;
    routes = routeb_stage(sweeps, cfg, opts.Synthetic.variance_model);
    write_checkpoint(out_dir, 'all sweeps', 'routeb', routes, cfg, route_digest);
    timing(end+1) = struct('stage', 'routeb', 'seconds', toc(t0));
else
    routes = read_checkpoint(out_dir, 'all sweeps', 'routeb', route_digest);
    if isempty(routes), routes = empty_routes(); end
end
% Stage paired, the variant difference by the paired bootstrap
if any(strcmp(stages, 'paired')) && ...
        all(ismember({'indirect_2d', 'direct_2d'}, cellstr(cfg.tandem.variants)))
    t0 = tic;
    for s = 1:numel(sweeps)
        results{s}.paired = paired_stage(sweeps, s, results{s}, cfg, opts);
        write_checkpoint(out_dir, sweeps(s).key, 'two2d', results{s}, cfg, ...
            digests{s});
    end
    timing(end+1) = struct('stage', 'paired', 'seconds', toc(t0));
end
% Stage combine, the run combination of every condition and variant, kept...
    % ...as a checkpoint so that the write stage reads it
all_digest = INV.RELEASE_GATE('hash', digests);
if any(strcmp(stages, 'combine'))
    t0 = tic;
    [combined, campaigns] = combine_stage(sweeps, results, cfg);
    write_checkpoint(out_dir, 'all sweeps', 'combine', ...
        struct('combined', combined, 'campaigns', campaigns), cfg, all_digest);
    timing(end+1) = struct('stage', 'combine', 'seconds', toc(t0));
else
    saved = read_checkpoint(out_dir, 'all sweeps', 'combine', all_digest);
    if isempty(saved)
        fail('Checkpoint', 'No checkpoint of the run combination.');
    end
    combined = saved.combined;
    campaigns = saved.campaigns;
end
% Validation table, metadata and run record
[table_out, metadata] = output_table(sweeps, results, combined, campaigns, ...
    routes, cfg);
[table_out, metadata.checks] = check_rows(sweeps, checked, table_out, cfg);
% Limit that every result of one calibration shares, saved with the...
    % ...products and the run record
metadata.calibration_transfer = calibration_transfer(cfg);
metadata.calibration = calibration_labels(cfg, 'main_inv_tandem');
record.calibration = metadata.calibration;
record.stages = timing;
record.wall_time_s = toc(clock_start);
release = release_check(procedure, record, projection, opts);
record.release = release;
metadata.release = release;
metadata.campaign_input = campaign_input;
if any(strcmp(stages, 'write'))
    write_outputs(out_dir, table_out, metadata, record, cfg);
end
% Inversions read back, computed and found unreadable in this run. They are...
    % ...set after the products are written, so that the scientific results...
    % ...and the product contents are those of an uninterrupted run, the...
    % ...execution records (time stamps, timings, memory, these counts) aside
metadata.solve_store = solve_counts(opts.Store);
result = struct('sweeps', {results}, 'checks', {checked}, ...
    'combined', combined, 'routes', routes, ...
    'effective_density_data', table_out, 'metadata', metadata, ...
    'run_record', record, 'release', release, 'output_dir', out_dir);
end

% ---------------------------------------------------------------------- %
% Configuration, sweeps and the certified projection

function opts = read_options(opts)
% Driver options with their defaults
if ~isstruct(opts) || ~isscalar(opts)
    fail('Options', 'Use a scalar options structure.');
end
defaults = struct('Stage', 'all', 'RunKeys', {{}}, 'Resume', false, ...
    'Synthetic', [], 'Release', false, 'OutputDir', '', 'GateRecord', [], ...
    'VarianceModel', []);
names = fieldnames(opts);
if any(~ismember(names, fieldnames(defaults)))
    fail('Options', 'Unknown driver option.');
end
for key = fieldnames(defaults)'
    if ~isfield(opts, key{1}), opts.(key{1}) = defaults.(key{1}); end
end
synthetic = opts.Synthetic;
given = isstruct(synthetic) && isscalar(synthetic) && isfield(synthetic, 'sweeps');
if given && ~isfield(synthetic, 'variance_model')
    fail('Options', 'Synthetic input needs its variance_model.');
end
if given
    synthetic.given = true;
else
    synthetic = struct('given', false);
end
if given && ~isempty(opts.VarianceModel)
    fail('Options', ['VarianceModel belongs to campaign input, synthetic ' ...
        'input carries its own variance_model.']);
end
opts.Synthetic = synthetic;
if ~islogical(opts.Resume) || ~islogical(opts.Release)
    fail('Options', 'Resume and Release must be logical.');
end
opts.RunKeys = cellstr(opts.RunKeys);
opts.GateRecord = gate_record(opts.GateRecord);
end

function gate = gate_record(value)
% Gate record from a MAT or JSON file or a structure, with its file name,...
    % ...SHA-256 and record id
gate = struct('record', [], 'file', '', 'sha256', '', 'id', '');
if isempty(value), return; end
if ischar(value) || isstring(value)
    file = char(value);
    if ~isfile(file), fail('GateRecord', 'The gate record file does not exist.'); end
    [~, name, ext] = fileparts(file);
    if strcmpi(ext, '.mat')
        data = load(file);
        if ~isfield(data, 'record'), fail('GateRecord', 'No record in the file.'); end
        record = data.record;
    else
        record = jsondecode(fileread(file));
    end
    gate.file = [name ext];
    gate.sha256 = UTILS.FILE_SHA256(file);
elseif isstruct(value) && isscalar(value)
    record = value;
else
    fail('GateRecord', 'Pass a gate record file or structure.');
end
gate.record = record;
if isfield(record, 'record_id'), gate.id = record.record_id; end
end

function procedure = procedure_source(config_path)
% Procedure configuration loaded without data, with its source file and...
    % ...its digests
if isempty(config_path)
    config_path = getenv('SOOTMOSAIC_MAIN_INV_CONFIG');
    folder = fullfile(package_root(), 'config', 'main_inv');
    if isempty(config_path)
        config_path = fullfile(folder, 'main_inv_config.local.json');
        if ~isfile(config_path)
            config_path = fullfile(folder, 'main_inv_config.example.json');
        end
    end
end
cfg = UTILS.LOAD_MAIN_INV_CONFIG(config_path);
[~, name, ext] = fileparts(config_path);
digest = INV.RELEASE_GATE('digest', package_root(), cfg, []);
procedure = struct('cfg', cfg, 'file', [name ext], 'path', config_path, ...
    'sha256', UTILS.FILE_SHA256(config_path), ...
    'dependency_digest', digest.dependency_digest, ...
    'configuration_digest', digest.configuration_digest, ...
    'sections', {digest.sections});
end

function root = package_root()
% Repository root above the package folder
root = fileparts(fileparts(mfilename('fullpath')));
end

function [source, input] = campaign_source(procedure, opts)
% Sweeps of the campaign table with the variance model of the run, in the...
    % ...structure a synthetic run passes. The variance coefficients of a...
    % ...measured campaign are an input of the run and are never assumed
model = opts.VarianceModel;
needed = {'gamma2_cm6_inv', 'tau_within2_ratio2', 'tau_between2_ratio2'};
if ~isstruct(model) || ~isscalar(model) || any(~isfield(model, needed))
    fail('VarianceModel', ['A campaign run needs opts.VarianceModel with ' ...
        'gamma2_cm6_inv, tau_within2_ratio2 and tau_between2_ratio2.']);
end
[sweeps, input] = campaign_steps(procedure.path, procedure.cfg, model);
check_counter(sweeps);
source = struct('given', false, 'sweeps', sweeps, 'variance_model', model);
end

function check_counter(sweeps)
% Unity counting efficiency of a measured scan holds from its sourced...
    % ...bound upwards only, so a scan window that starts below the bound...
    % ...stops the run before any kernel
for s = 1:numel(sweeps)
    for j = 1:numel(sweeps(s).scans)
        c = sweeps(s).scans(j).config;
        if isempty(c) || ~strcmp(c.cpc.efficiency_model, 'unity'), continue; end
        bound = c.cpc.unity_bound_min_diameter_nm;
        if isempty(bound) || c.scan.window_min_nm < bound
            fail('CounterBound', ['The window of scan ' ...
                sweeps(s).scans(j).scan_key ' starts below the bound of ' ...
                'the unity counting efficiency.']);
        end
    end
end
end

function sweeps = select_sweeps(sweeps, keys, cfg)
% Selected sweeps, the analysis set of every sweep and the count check
if ~isstruct(sweeps) || isempty(sweeps)
    fail('Sweeps', 'Require at least one sweep.');
end
expected = cfg.tandem.expected_run_count;
if isempty(keys) && ~isempty(expected) && numel(sweeps) ~= expected
    fail('RunCount', sprintf('The campaign yields %d sweeps, %d expected.', ...
        numel(sweeps), expected));
end
if ~isempty(keys)
    known = ismember(keys, {sweeps.key});
    if ~all(known)
        fail('RunKeys', ['Unknown sweep ' keys{find(~known, 1)} '.']);
    end
    sweeps = sweeps(ismember({sweeps.key}, keys));
end
% The scans with a sweep disposition form the analysis set, route A takes...
    % ...the complete records and route B their fallback scans
analysis = {'member', 'member_workbook_only', 'revisit'};
for s = 1:numel(sweeps)
    scans = sweeps(s).scans;
    % Scans with a sweep disposition form the analysis set
    unknown = ~ismember({scans.disposition}, [analysis, {'excluded'}]);
    if any(unknown)
        fail('Disposition', ['A scan of sweep ' sweeps(s).key ...
            ' has no known disposition.']);
    end
    scans = scans(ismember({scans.disposition}, analysis));
    if isempty(scans)
        fail('EmptySweep', ['Sweep ' sweeps(s).key ' has no analysis scan.']);
    end
    % Route A for complete records, the fallback scans of incomplete...
        % ...records kept apart with flag F3, never in a 2D kernel
    routes = {scans.route};
    if any(~ismember(routes, {'A', 'B'}))
        fail('Route', ['A scan of sweep ' sweeps(s).key ' has no route.']);
    end
    fallback = scans(strcmp(routes, 'B'));
    for j = 1:numel(fallback)
        if ~isfield(fallback(j), 'export') || isempty(fallback(j).export)
            fail('Route', ['The fallback scan ' fallback(j).scan_key ...
                ' has no export.']);
        end
    end
    scans = scans(strcmp(routes, 'A'));
    if isempty(scans)
        fail('EmptySweep', ['Sweep ' sweeps(s).key ' has no route A scan.']);
    end
    % One detector mode per sweep, the family evidence is pooled per mode
    modes = unique({scans.detector_mode});
    if numel(modes) ~= 1
        fail('DetectorMode', ['Sweep ' sweeps(s).key ' mixes detector modes.']);
    end
    sweeps(s).detector_mode = modes{1};
    sweeps(s).scans = scans;
    sweeps(s).fallback = struct('scan_key', {fallback.scan_key}, ...
        'step_key', {fallback.step_key}, 'flag', 'F3');
    sweeps(s).gap_flag = gap_flag(scans, cfg);
end
end

function check_charges(sweeps)
% Charge states of the adaptive tail at the window top of every scan...
    % ...configuration. A tail tolerance at or above the charged fraction of...
    % ...the recorded polarity gives no charge state at all in CHARGE_FRAC,...
    % ...and the kernel would be zero, so such a configuration stops here
for s = 1:numel(sweeps)
    for j = 1:numel(sweeps(s).scans)
        c = sweeps(s).scans(j).config;
        opts = struct('Model', c.charging.model, ...
            'RangePolicy', c.charging.range_policy, ...
            'TailPolarity', c.scan.particle_polarity, ...
            'TailTolerance_frac', c.charging.tail_tol, 'Config', c);
        if ~isempty(c.charging.max_charge)
            opts.MaxCharge_e = c.charging.max_charge;
        end
        sc = c.si.scan;
        [~, info] = INV.CHARGE_FRAC(sc.window_max_nm, [], ...
            sc.dma_temperature_deg_c, sc.dma_pressure_kpa, opts);
        if isempty(info.charge_e)
            fail('ChargeStates', ['charging.tail_tol leaves no charge ' ...
                'state at the window top of scan ' ...
                sweeps(s).scans(j).scan_key '.']);
        end
    end
end
end

function flag = gap_flag(scans, cfg)
% Flag for a gap between consecutive steps above tandem.sweep_gap_max_min
steps = unique([scans.step_order]);
starts = arrayfun(@(k) min([scans([scans.step_order] == k).time_s]), steps);
flag = any(diff(sort(starts)) > 60*cfg.tandem.sweep_gap_max_min);
end

function out = certified_projection(procedure, sweeps)
% Sections of the configuration digest compared between every scan...
    % ...configuration and the plain procedure. The digest leaves out the...
    % ...sample tubes and the charging temperature, which follow the data set
sections = procedure.sections;
reference = cell(numel(sections), 1);
for k = 1:numel(sections)
    reference{k} = section_digest(procedure.cfg, sections{k});
end
differences = struct('sweep', {}, 'scan', {}, 'section', {});
for s = 1:numel(sweeps)
    for j = 1:numel(sweeps(s).scans)
        c = sweeps(s).scans(j).config;
        for k = 1:numel(sections)
            if ~strcmp(section_digest(c, sections{k}), reference{k})
                differences(end+1) = struct('sweep', sweeps(s).key, ...
                    'scan', sweeps(s).scans(j).scan_key, ...
                    'section', sections{k}); %#ok<AGROW>
            end
        end
    end
end
out = struct('sections', {sections}, 'differences', differences, ...
    'needs_separate_validation', ~isempty(differences));
end

function d = section_digest(cfg, section)
% Configuration digest of one section through the gate digest rule
one = struct();
if isfield(cfg, section), one.(section) = cfg.(section); end
one.gate.configuration_sections = {section};
if strcmp(section, 'gate') && isfield(cfg, 'gate')
    one.gate = cfg.gate;
    one.gate.configuration_sections = {section};
end
digest = INV.RELEASE_GATE('configuration', one);
d = digest.configuration_digest;
end

function check_calibration(sweeps, cfg)
% A measured density needs the campaign uncertainty of k(dm) before any run....
    % ...The driver propagates one common relative error of k by the delta...
    % ...method, so the coefficient covariance of a calibration data file is...
    % ...refused here, and the five parts of the curve santovac_dos do not...
    % ...stand in for a configured value
if ~cfg.calibration.k_dm.enabled, return; end
if ~isempty(cfg.calibration.k_dm.data_file)
    fail('Calibration', ['A calibration data file with a coefficient ' ...
        'covariance is not propagated by this driver, set ' ...
        'calibration.k_dm.uncertainty instead.']);
end
windows = arrayfun(@(s) s.scans(1).config.si.scan.window_min_nm, sweeps);
[~, u_rel] = INV.CALIB_K(windows(:), cfg);
if any(~isfinite(u_rel))
    fail('Calibration', ['Set calibration.k_dm.uncertainty for the ' ...
        'campaign, the only form of it that this driver carries.']);
end
end

function check_settings(cfg)
% Inversion settings that the driver implements, every other choice stops
g = cfg.inversion.lambda_grid;
supported = strcmp(cfg.inversion.method, 'tikhonov') && ...
    cfg.inversion.stages == 1 && cfg.inversion.nonnegative && ...
    cfg.inversion.prior_mean == 0 && ...
    strcmp(cfg.inversion.family_rule, 'pooled_evidence') && ...
    strcmp(g.scale, 'lambda_ref') && g.edge_points == 2 && ...
    g.widen_decades == 2 && g.tail_decades == 1 && ...
    strcmp(cfg.uncertainty.kernel_draws.method, 'lhs');
if ~supported
    fail('Settings', ['The tandem driver runs the single-stage nonnegative ' ...
        'Tikhonov inversion with pooled family evidence, the lambda grid ' ...
        'scaled by lambda_ref with two edge points, two-decade widening and ' ...
        'one tail decade, and Latin hypercube kernel draws.']);
end
% Variants of this driver and a primary 2D variant among them
known = {'indirect_2d', 'direct_2d', 'peak_fit_1d', 'full_kernel_1d'};
variants = cellstr(cfg.tandem.variants);
if isempty(variants) || any(~ismember(variants, known)) || ...
        numel(unique(variants)) ~= numel(variants) || ...
        ~ismember(cfg.tandem.primary_variant, split_variants(variants))
    fail('Variants', ['tandem.variants takes distinct entries of ' ...
        'indirect_2d, direct_2d, peak_fit_1d and full_kernel_1d and holds ' ...
        'the primary variant, one of the 2D variants.']);
end
% The full-kernel check inverts with the Tikhonov families of the 1D list
if ismember('full_kernel_1d', variants) && ...
        ~any(startsWith(cellstr(cfg.inversion.prior_families), 'tk'))
    fail('Settings', ['The full-kernel check needs a Tikhonov family in ' ...
        'inversion.prior_families.']);
end
end

function [two_d, checks] = split_variants(variants)
% 2D variants and 1D checks of tandem.variants, each in the listed order
variants = cellstr(variants);
one_d = ismember(variants, {'peak_fit_1d', 'full_kernel_1d'});
two_d = variants(~one_d);
checks = variants(one_d);
end

function stages = stage_list(stage)
% Stages run by this call, a later stage reads the earlier checkpoints
order = {'two2d', 'one1d', 'routeb', 'paired', 'combine', 'write'};
if strcmp(stage, 'all'), stages = order; return; end
k = find(strcmp(order, stage));
if isempty(k)
    fail('Stage', ['Unknown stage ' char(stage) '.']);
end
stages = order(k:end);
end

function folder = output_folder(cfg, opts)
% Output folder, created when absent
folder = opts.OutputDir;
if isempty(folder), folder = cfg.outputs.root; end
if isempty(folder)
    fail('Output', 'Set outputs.root or opts.OutputDir.');
end
if ~isfolder(folder), mkdir(folder); end
end

% ---------------------------------------------------------------------- %
% Stage two2d

function campaign = campaign_structure(sweeps, campaign_id, synthetic)
% Observation structure of every sweep of one campaign for the draw tree
members = sweeps(strcmp({sweeps.campaign_id}, campaign_id));
obs = struct('campaign_id', {}, 'sweep_key', {}, 'step_key', {}, ...
    'detector_mode', {}, 'time_s', {}, 'exposure_cm3', {});
for s = 1:numel(members)
    for j = 1:numel(members(s).scans)
        scan = members(s).scans(j);
        obs(end+1) = struct('campaign_id', campaign_id, ...
            'sweep_key', members(s).key, 'step_key', scan.step_key, ...
            'detector_mode', scan.detector_mode, 'time_s', scan.time_s, ...
            'exposure_cm3', sum(scan.observation.sample_volume_cm3)); %#ok<AGROW>
    end
end
trend = struct('key', {members.key}, 'campaign_id', campaign_id, ...
    'trend_per_s', {members.trend_per_s}, ...
    'trend_sd_per_s', {members.trend_sd_per_s});
% Bracket loadings of the trends, so that sweeps sharing a bracket scan...
    % ...draw their trends jointly
if isfield(members, 'trend_brackets')
    [trend.trend_brackets] = members.trend_brackets;
end
campaign = struct('id', campaign_id, 'obs', obs, 'sweeps', trend, ...
    'donors', trend_donors(synthetic.sweeps, campaign_id), ...
    'model', synthetic.variance_model, ...
    'index', find(strcmp(unique({sweeps.campaign_id}, 'stable'), campaign_id)));
end

function donors = trend_donors(sweeps, campaign_id)
% Sweeps of one campaign with a finite trend, taken from the whole input...
    % ...before any selection by RunKeys. They are the empirical prior of a...
    % ...sweep of that campaign without a trend of its own
members = sweeps(strcmp({sweeps.campaign_id}, campaign_id));
members = members(arrayfun(@(w) isfinite(w.trend_per_s), members));
donors = struct('key', {members.key}, 'campaign_id', campaign_id, ...
    'trend_per_s', {members.trend_per_s}, ...
    'trend_sd_per_s', {members.trend_sd_per_s});
end

function text = no_trend_reason()
% Reason of a sweep whose campaign has no finite trend for its drift
text = 'no finite source trend in the campaign, the drift is not drawn';
end

function text = unresolved_lambda_reason()
% Reason of a sweep whose lambda evidence was not integrated to its tolerance
text = 'the lambda evidence integration is unresolved';
end

function setup = sweep_setup(sweep, cfg, variant, level)
% Grid, row groups, grouped counts and kernel settings of one sweep. level...
    % ...counts the refinements of the grid by grid.refine_factor
if nargin < 4, level = 0; end
direct = strcmp(variant, 'direct_2d');
coordinates = 'da_dm';
if direct, coordinates = 'rho_dm'; end
scans = sweep.scans;
n = numel(scans);
obs = {scans.observation};
configs = {scans.config};
setpoints = arrayfun(@(x) x.setpoint_nm*1e-9, scans, 'UniformOutput', false);
% Widening the density bounds of the uncorrected coordinate by k(dm)
window = [min(arrayfun(@(x) x.config.si.scan.window_min_nm, scans)), ...
    max(arrayfun(@(x) x.config.si.scan.window_max_nm, scans))];
k_edge = INV.CALIB_K(logspace(log10(window(1)), log10(window(2)), 64), cfg);
grid_cfg = configs;
for j = 1:n
    bounds = cfg.grid.rho_bounds_kg_m3(:)'.*[min(k_edge), max(k_edge)];
    grid_cfg{j}.grid.rho_bounds_kg_m3 = bounds;
    if direct
        grid_cfg{j}.grid.grid2d_points_per_decade = ...
            cfg.tandem.direct.points_per_decade;
    end
    grid_cfg{j}.grid.grid2d_points_per_decade = ceil( ...
        cfg.grid.refine_factor^level*grid_cfg{j}.grid.grid2d_points_per_decade);
end
% In (da, dm) coordinates scans with equal settings apart from the AAC...
    % ...setpoint share one support search, their setpoints passed together....
    % ...The lattice and the density mask are the same as with one search...
    % ...per scan. In (rho, dm) the mask follows the extent of each scan, so...
    % ...every scan keeps its own search
if direct
    member = 1:n;
    first = 1:n;
else
    [member, first] = support_groups(scans);
end
group_setpoints = arrayfun(@(g) [setpoints{member == g}], 1:numel(first), ...
    'UniformOutput', false);
[grid, info] = INV.GRID_RULE(obs(first), grid_cfg(first), min(bounds), ...
    struct(), group_setpoints, struct('coordinates', coordinates));
if numel(first) > 1
    impactors = cellfun(@(c) c.impactor, info.scans(member), ...
        'UniformOutput', false);
else
    impactors = repmat({info.impactor}, 1, n);
end
% Analysis rows of tandem.row_group_bins acquisition bins
groups = cell(n, 1);
counts = cell(n, 1);
parts = repmat(struct('sample_volume_cm3', [], 'groups', []), n, 1);
for j = 1:n
    bins = numel(obs{j}.values);
    starts = 1:cfg.tandem.row_group_bins:bins;
    groups{j} = arrayfun(@(b) (b:min(bins, b+cfg.tandem.row_group_bins-1))', ...
        starts, 'UniformOutput', false);
    counts{j} = cellfun(@(g) sum(obs{j}.values(g)), groups{j})';
    parts(j) = struct('sample_volume_cm3', obs{j}.sample_volume_cm3(:), ...
        'groups', groups(j));
end
% Reference AAC state of the ridge, the mean over the scans of the sweep
reference = configs{1};
reference.si.scan.aac_temperature_deg_c = mean(arrayfun(@(x) ...
    x.config.si.scan.aac_temperature_deg_c, scans));
reference.si.scan.aac_pressure_kpa = mean(arrayfun(@(x) ...
    x.config.si.scan.aac_pressure_kpa, scans));
families = cfg.inversion.prior_families_2d;
if direct, families = cfg.tandem.direct.prior_families; end
setup = struct('variant', variant, 'coordinates', coordinates, ...
    'grid', grid, 'grid_info', info, 'observations', {obs}, ...
    'configs', {configs}, 'impactors', {impactors}, 'groups', {groups}, ...
    'counts', vertcat(counts{:}), 'parts', parts, 'reference', reference, ...
    'families', {cellstr(families)}, 'sweep_key', sweep.key, ...
    'scan_keys', {{scans.scan_key}}, 'grid_level', level, ...
    'cells_per_decade', grid_cfg{1}.grid.grid2d_points_per_decade);
end

function [member, first] = support_groups(scans)
% Groups of scans whose configuration and exposure agree apart from the...
    % ...AAC setpoint, by a digest of everything the support search reads
keys = cell(1, numel(scans));
for j = 1:numel(scans)
    c = scans(j).config;
    c.scan.aac_setpoint_nm = [];
    c.si.scan.aac_setpoint_nm = [];
    for field = {'reading', 'provenance', 'pending'}
        if isfield(c, field{1}), c = rmfield(c, field{1}); end
    end
    o = scans(j).observation;
    % Voltage command and classifier model of an observation that holds them
    command = {};
    if isfield(o, 'history')
        command = {o.history, o.transit_model, o.column_transit_s, ...
            o.classifier_time_s};
    end
    keys{j} = INV.RELEASE_GATE('hash', {c, o.voltage_v, ...
        o.sample_volume_cm3, command});
end
[~, first, member] = unique(keys, 'stable');
member = member(:)';
first = first(:)';
end

function results = two2d_stage(sweeps, cfg, opts, out_dir, digests)
% Primary and direct estimates of every sweep. The sweeps of one campaign...
    % ...share their outer draws and double together
n = numel(sweeps);
results = cell(n, 1);
% Finished sweeps of a resumed run. A campaign counts as finished when every...
    % ...sweep of it has its checkpoint, since its sweeps stop together
if opts.Resume
    for s = 1:n
        results{s} = read_checkpoint(out_dir, sweeps(s).key, 'two2d', digests{s});
    end
end
names = unique({sweeps.campaign_id}, 'stable');
finished = false(n, 1);
for c = 1:numel(names)
    ids = strcmp({sweeps.campaign_id}, names{c});
    finished(ids) = all(~cellfun(@isempty, results(ids)));
end
prepared = family_preparation(sweeps, cfg, opts, results, finished);
for c = 1:numel(names)
    ids = find(strcmp({sweeps.campaign_id}, names{c}));
    if all(finished(ids)), continue; end
    results(ids) = campaign_draws(sweeps, ids, cfg, opts, out_dir, ...
        prepared(ids), digests(ids));
end
end

function prepared = family_preparation(sweeps, cfg, opts, results, finished)
% Grid, prior family and nominal solution of every sweep and variant. The...
    % ...family of a campaign, detector mode and variant is the one with the...
    % ...largest summed evidence. The grid check runs on the solution with...
    % ...that family, the estimator the sweep reports, and a failed...
    % ...resolution check refines the grid of the sweep. The evidence is...
    % ...summed again on the grids the sweeps ended on, and a sweep whose...
    % ...family changes there is solved and checked once more
variants = cellstr(cfg.tandem.variants);
n = numel(sweeps);
nv = numel(variants);
part = cell(n, nv);
% First pass, every family on the starting grid of each sweep
for s = 1:n
    for v = 1:nv
        if finished(s)
            done = results{s}.variants.(variants{v});
            part{s, v} = struct('setup', [], 'nominal', [], 'grid_check', [], ...
                'families', {done.families}, 'scores', done.family_evidence, ...
                'resolved', done.family_evidence_resolved);
            continue
        end
        setup = with_store(sweep_setup(sweeps(s), cfg, variants{v}, 0), opts);
        one = nominal_solution(setup, sweeps, s, cfg, opts, []);
        part{s, v} = struct('setup', setup, 'nominal', one, 'grid_check', ...
            struct('status', 'not run'), 'families', {one.families}, ...
            'scores', one.family_log_evidence, 'resolved', one.lambda_resolved);
    end
end
family = pooled_family(sweeps, variants, part);
% Second pass, the grid check of the pooled-family solution and the...
    % ...refinement of the grid while its resolution part fails
for s = find(~finished(:))'
    campaign = campaign_structure(sweeps, sweeps(s).campaign_id, opts.Synthetic);
    for v = 1:nv
        p = part{s, v};
        if ~strcmp(p.nominal.family, family{s, v})
            p.nominal = nominal_solution(p.setup, sweeps, s, cfg, opts, family{s, v});
        end
        level = 0;
        while cfg.tandem.grid_check
            p.grid_check = grid_check(p.setup, p.nominal, campaign, cfg);
            if resolution_passed(p.grid_check) || level >= cfg.tandem.grid_refine_max
                break
            end
            level = level+1;
            p.setup = with_store(sweep_setup(sweeps(s), cfg, variants{v}, level), ...
                opts);
            p.nominal = nominal_solution(p.setup, sweeps, s, cfg, opts, family{s, v});
        end
        if level > 0
            % Evidence of every family on the grid the sweep ended on
            every = nominal_solution(p.setup, sweeps, s, cfg, opts, []);
            p.families = every.families;
            p.scores = every.family_log_evidence;
            p.resolved = every.lambda_resolved;
        end
        part{s, v} = p;
    end
end
% Evidence summed again on the final grids
[final, evidence] = pooled_family(sweeps, variants, part);
prepared = cell(n, 1);
for s = 1:n
    for v = 1:nv
        p = part{s, v};
        if ~finished(s) && ~strcmp(final{s, v}, family{s, v})
            campaign = campaign_structure(sweeps, sweeps(s).campaign_id, ...
                opts.Synthetic);
            p.nominal = nominal_solution(p.setup, sweeps, s, cfg, opts, final{s, v});
            if cfg.tandem.grid_check
                p.grid_check = grid_check(p.setup, p.nominal, campaign, cfg);
            end
        end
        prepared{s}.(variants{v}) = p;
        prepared{s}.family.(variants{v}) = final{s, v};
        prepared{s}.evidence.(variants{v}) = evidence{s, v};
    end
end
end

function one = nominal_solution(setup, sweeps, s, cfg, opts, family)
% Solution of one sweep on the nominal kernel, with every family of the...
    % ...setup for an empty family
campaign = campaign_structure(sweeps, sweeps(s).campaign_id, opts.Synthetic);
mine = strcmp({campaign.obs.sweep_key}, sweeps(s).key);
d0 = draw_tree(cfg, nominal_structure(campaign), 0);
one = invert_draw(setup, d0(mine), campaign.model, cfg, family);
end

function [family, evidence] = pooled_family(sweeps, variants, part)
% Family of every sweep and variant by the evidence summed over the sweeps...
    % ...of its campaign, detector mode and variant, with that evidence
n = numel(sweeps);
nv = numel(variants);
family = cell(n, nv);
evidence = cell(n, nv);
for v = 1:nv
    done = false(n, 1);
    for s = 1:n
        if done(s), continue; end
        % Group identified by its exact campaign and mode
        ids = find(strcmp({sweeps.campaign_id}, sweeps(s).campaign_id) & ...
            strcmp({sweeps.detector_mode}, sweeps(s).detector_mode));
        names = part{s, v}.families;
        scores = 0*part{s, v}.scores;
        resolved = true;
        for j = ids
            if ~isequal(part{j, v}.families, names)
                fail('Families', 'The sweeps of one group report other families.');
            end
            scores = scores+part{j, v}.scores;
            resolved = resolved && part{j, v}.resolved;
        end
        [~, best] = max(scores);
        % The ranking holds only when the evidence of every family of every...
            % ...sweep of the group was integrated to its tolerance
        group = struct('campaign_id', sweeps(s).campaign_id, ...
            'mode', sweeps(s).detector_mode, 'variant', variants{v}, ...
            'names', {names}, 'scores', scores, 'resolved', resolved);
        family(ids, v) = names(best);
        evidence(ids, v) = {group};
        done(ids) = true;
    end
end
end

function passed = resolution_passed(check)
% True when a grid check found nothing that a finer grid could mend. A...
    % ...check without a comparison and a failed extent stay as they are
passed = ~strcmp(check.status, 'evaluated') || ...
    all(cellfun(@(c) c.resolution.pass, check.comparisons));
end

function text = grid_status(check)
% Status text of a grid check for the rows of a sweep
text = check.status;
if strcmp(check.status, 'evaluated')
    text = 'failed';
    if check.pass, text = 'passed'; end
end
end

function s = nominal_structure(campaign)
% Draw-tree structure of the nominal kernel
s = struct('obs', campaign.obs, 'sweeps', campaign.sweeps, ...
    'donors', campaign.donors, 'tau_between2_ratio2', 0, 'nominal', true);
end

function out = campaign_draws(sweeps, ids, cfg, opts, out_dir, prepared, digests)
% Outer Monte Carlo draws of every sweep and variant of one campaign around...
    % ...their nominal solutions. One draw is one draw tree of the campaign,...
    % ...so equal indices are paired across its sweeps and variants. The...
    % ...first block is a pilot, and the whole campaign doubles until the...
    % ...reported SDs of every sweep and the derived quantities of the...
    % ...campaign covariance settle
campaign = campaign_structure(sweeps, sweeps(ids(1)).campaign_id, opts.Synthetic);
variants = cellstr(cfg.tandem.variants);
settings = cfg.uncertainty.kernel_draws;
n = numel(ids);
nv = numel(variants);
[d0, nominal_info] = draw_tree(cfg, nominal_structure(campaign), 0);
state = cell(n, nv);
for j = 1:n
    mine = strcmp({campaign.obs.sweep_key}, sweeps(ids(j)).key);
    for v = 1:nv
        setup = prepared{j}.(variants{v}).setup;
        nominal = prepared{j}.(variants{v}).nominal;
        family = prepared{j}.family.(variants{v});
        % The prepared solution already uses the pooled family, the one...
            % ...its grid check describes
        if ~strcmp(nominal.family, family)
            fail('Families', ['The nominal solution of sweep ' ...
                sweeps(ids(j)).key ' does not use the pooled family.']);
        end
        % Support of the ridge from the nominal kernel, fixed before any fit
        support = struct('dm_nm', nominal.ridge.dm_nm, 'supported', ...
            measured_columns(setup, d0(mine), nominal, nominal.ridge.dm_nm, cfg));
        state{j, v} = struct('setup', setup, 'nominal', nominal, ...
            'family', family, 'mine', mine, 'support', support, ...
            'draws', [], 'summary', [], 'history', zeros(0, 2));
    end
end
% Draws of an interrupted run of this campaign
factors = struct('values', {{}}, 'names', {{}});
done = 0;
if opts.Resume
    [state, factors, done] = read_progress(state, out_dir, sweeps(ids), ...
        digests, variants);
end
count = max(settings.start, done);
while true
    for d = done+1:count
        [dk, info, model] = planned_draw(campaign, cfg, d);
        own = strcmp(info.factors.campaigns, campaign.id);
        factors.values{d} = reshape(info.factors.values(own), [], 1);
        factors.names = info.factors.names(own);
        for j = 1:n
            for v = 1:nv
                st = state{j, v};
                one = invert_draw(st.setup, dk(st.mine), model, cfg, st.family);
                state{j, v}.draws = [st.draws, draw_record(one, dk(st.mine), model)];
            end
        end
    end
    done = count;
    % Reported SDs of every sweep, half of the draws against all of them
    stable = true;
    for j = 1:n
        for v = 1:nv
            summary = ridge_summary(state{j, v}.draws, state{j, v}.support, ...
                cfg, sweeps(ids(j)).key);
            state{j, v}.summary = summary;
            state{j, v}.history(end+1, :) = [count, summary.convergence.change];
            stable = stable && sweep_stable(summary, settings);
        end
    end
    % Derived quantities and span of the campaign covariance
    for v = 1:nv
        block = campaign_covariance(campaign_members(sweeps(ids), ...
            cellfun(@(st) st.summary, state(:, v), 'UniformOutput', false)), ...
            struct('variant', variants{v}, 'campaign_id', campaign.id), cfg);
        stable = stable && block.parameters_complete && block.points_complete;
    end
    write_progress(out_dir, sweeps(ids), state, factors, variants, cfg, digests);
    step = draw_plan('step', settings, count, stable);
    if step.done, break; end
    count = step.next_count;
end
% Results of every sweep with the status of its own reported SDs
out = cell(n, 1);
for j = 1:n
    sweep = sweeps(ids(j));
    res = struct('key', sweep.key, 'condition_id', sweep.condition_id, ...
        'campaign_id', sweep.campaign_id, 'day', sweep.day, 'use', sweep.use, ...
        'n_scans', numel(sweep.scans), 'gap_flag', sweep.gap_flag, ...
        'fallback', sweep.fallback, 'variants', struct());
    for v = 1:nv
        st = state{j, v};
        r = st.summary;
        own = draw_plan('step', settings, count, sweep_stable(r, settings));
        r.convergence.status = own.status;
        if r.convergence.point_set_changed
            % A change of the used columns is named, it is not a change of...
                % ...the covariance
            r.convergence.status = [own.status '; the used columns differ ' ...
                'between half and all outer draws'];
        end
        % A sweep without a trend in its campaign has no drift term in its...
            % ...uncertainty, which is then incomplete with that reason
        r.trend_source = nominal_info.trend_source{strcmp( ...
            {campaign.sweeps.key}, sweep.key)};
        if strcmp(r.trend_source, 'none')
            r.convergence.status = with_reason(r.convergence.status, ...
                no_trend_reason());
        end
        % Evidence integration of the lambda posterior. The reported...
            % ...solution, every outer draw and the family ranking of the...
            % ...campaign each need an interior maximum and a refinement...
            % ...within inversion.lambda_grid.refine_tol_sd, otherwise the...
            % ...numbers stay and the uncertainty is incomplete
        r.family_evidence_resolved = prepared{j}.(variants{v}).resolved;
        r.lambda_resolution = struct('nominal', st.nominal.lambda_resolved, ...
            'unresolved_draws', nnz(~[st.draws.lambda_resolved]), ...
            'family_ranking', prepared{j}.evidence.(variants{v}).resolved);
        if ~r.lambda_resolution.nominal || ...
                r.lambda_resolution.unresolved_draws > 0 || ...
                ~r.lambda_resolution.family_ranking
            r.convergence.status = with_reason(r.convergence.status, ...
                unresolved_lambda_reason());
        end
        r.family = st.family;
        r.factor_values = [factors.values{:}];
        r.factor_names = factors.names;
        r.draw_digests = {st.draws.digest};
        r.aac_state = [st.draws.aac_state];
        % Grid resolution and extent check of the nominal solution with the...
            % ...pooled family, the refinements the grid took, its cells...
            % ...per decade and the ridge window and edge distance (decades)
        r.grid_check = prepared{j}.(variants{v}).grid_check;
        r.grid_level = st.setup.grid_level;
        r.grid_cells_per_decade = st.setup.cells_per_decade;
        r.ridge_window_decades = st.nominal.ridge.window_decades;
        r.ridge_edge_decades_min = st.nominal.ridge.edge_decades_min;
        % Sensitivity rows on the nominal kernel
        r.sensitivity = sensitivity_rows(st.setup, st.nominal, r, campaign, cfg);
        % Lambda diagnostics of the nominal solution and the change of the...
            % ...fit under the prior-family rows, a flag never changes a result
        checks = struct('lambda_grid_edge', ...
            struct('d1_flag_1', st.nominal.lambda_edge_flag), 'lambda_width', ...
            struct('lambda_sd_decades', st.nominal.lambda_sd_decades));
        hit = strncmp({r.sensitivity.name}, 'prior_family:', 13) & ...
            strcmp({r.sensitivity.status}, 'evaluated');
        if any(hit)
            rows = r.sensitivity(hit);
            checks.family_sensitivity = struct('value', ...
                rows(1).theta-rows(1).delta, 'sd', ...
                sqrt(diag(r.fit.covariance)), 'alternatives', [rows.theta]);
        end
        r.diagnostics = INV.DIAGNOSE('all', checks, cfg);
        r.nominal = st.nominal;
        r.draws_count = count;
        r.draw_history = st.history;
        r.grid = st.setup.grid;
        r.coordinates = st.setup.coordinates;
        r.families = prepared{j}.(variants{v}).families;
        r.family_evidence = prepared{j}.(variants{v}).scores;
        r.pooled_evidence = prepared{j}.evidence.(variants{v});
        r.pooled_family = st.family;
        res.variants.(variants{v}) = r;
    end
    write_checkpoint(out_dir, sweep.key, 'two2d', res, cfg, digests{j});
    out{j} = res;
end
end

function status = with_reason(status, reason)
% Status text with one more reason, a converged status becoming incomplete
if strcmp(status, 'converged')
    status = ['incomplete, ' reason];
else
    status = [status '; ' reason];
end
end

function stable = sweep_stable(summary, settings)
% True when the reported SDs of a sweep changed by less than the tolerance...
    % ...between half and all outer draws on the same used columns
stable = summary.convergence.change < settings.sd_rel_tol && ...
    ~summary.convergence.point_set_changed;
end

function [dk, info, model] = planned_draw(campaign, cfg, d)
% Draw tree and variance coefficients of outer draw d of a campaign, the...
    % ...nominal kernel for d = 0. The 2D stage and the paired stage both...
    % ...take their draws here, so equal indices give equal kernels
if d == 0
    [dk, info] = draw_tree(cfg, nominal_structure(campaign), 0);
    model = campaign.model;
    return
end
base = sweep_seed(cfg, campaign.index, 0);
structure = draw_structure(campaign, d);
% Latin hypercube block of this draw within the doubling sequence, its...
    % ...permutations seeded by the first draw of the block
structure.block = draw_plan('block', cfg.uncertainty.kernel_draws, d, base);
[dk, info] = draw_tree(cfg, structure, sweep_seed(cfg, campaign.index, d));
model = model_draw(campaign.model, d);
end

function r = draw_record(one, draws, model)
% Ridge of one outer draw, the AAC state of its density conversion (deg C...
    % ...and kPa) and a digest of the kernel draw and variance coefficients
s = one.reference.si.scan;
r = struct('dm_nm', one.ridge.dm_nm, 'column_index', one.ridge.column_index, ...
    'log10_rho', one.ridge.log10_rho, ...
    'covariance', one.ridge.covariance, 'use', one.ridge.use, ...
    'edge_ok', ~one.ridge.edge_flag, 'linear_ok', ~one.ridge.invalid_flag, ...
    'lambda_resolved', one.lambda_resolved, ...
    'window_mass_ratio', min(one.ridge.window_mass_ratio, [], 2), ...
    'aac_state', [s.aac_temperature_deg_c; s.aac_pressure_kpa], ...
    'digest', draw_digest(draws, model));
end

function digest = draw_digest(draws, model)
% Digest of the kernel draw of a sweep and its variance coefficients
digest = INV.RELEASE_GATE('hash', {sanitized(draws), sanitized(model)});
end

function members = campaign_members(sweeps, summaries)
% Sweeps of one campaign with their summaries of one variant
members = struct('key', {sweeps.key}, 'condition_id', {sweeps.condition_id}, ...
    'summary', reshape(summaries, 1, []));
end

function write_progress(folder, sweeps, state, factors, variants, cfg, digests)
% Draws done so far of every sweep of a campaign, so an interrupted run...
    % ...continues from its last finished block
for j = 1:numel(sweeps)
    res = struct('factors', factors, 'variants', struct());
    for v = 1:numel(variants)
        res.variants.(variants{v}) = struct('draws', state{j, v}.draws);
    end
    write_checkpoint(folder, sweeps(j).key, 'draws', res, cfg, digests{j});
end
end

function [state, factors, done] = read_progress(state, folder, sweeps, ...
        digests, variants)
% Draws of an interrupted run, used when every sweep of the campaign has...
    % ...them, cut to the count that all sweeps and variants reached
factors = struct('values', {{}}, 'names', {{}});
done = 0;
n = numel(sweeps);
saved = cell(n, 1);
counts = zeros(n, numel(variants));
for j = 1:n
    saved{j} = read_checkpoint(folder, sweeps(j).key, 'draws', digests{j});
    if isempty(saved{j}), return; end
    for v = 1:numel(variants)
        counts(j, v) = numel(saved{j}.variants.(variants{v}).draws);
    end
end
done = min([counts(:); cellfun(@(s) numel(s.factors.values), saved)]);
if done == 0, return; end
for j = 1:n
    for v = 1:numel(variants)
        state{j, v}.draws = saved{j}.variants.(variants{v}).draws(1:done);
    end
end
factors = saved{1}.factors;
factors.values = factors.values(1:done);
end

function measured = measured_columns(setup, draws, one, dm_nm, cfg)
% True where the counts inform the ridge of a column, false where the prior...
    % ...alone places it between the AAC extents of the setpoints. The...
    % ...kernel is summed over the rows at the two points of a fixed...
    % ...lattice next to the ridge centroid of every column (multiples of...
    % ...1/96 decade in the first coordinate, see support_lattice),...
    % ...interpolated to the centroid and compared with...
    % ...grid.support_threshold of the largest value along the ridge. A...
    % ...cell of the inversion grid is wider than the transfer function of...
    % ...one setpoint, so its own column sum would also count a ridge that...
    % ...lies beside that function
grid = setup.grid;
[~, ids] = ismember(dm_nm, one.ridge.dm_nm);
measured = false(numel(dm_nm), 1);
centroid = NaN(numel(dm_nm), 1);
centroid(ids > 0) = one.ridge.centroid_log10(ids(ids > 0));
lattice = support_lattice(centroid);
if isempty(lattice.points), return; end
known = find(ids(:)' > 0);
columns = zeros(numel(dm_nm), 1);
keep = false(numel(lattice.points), grid.ne(2));
for m = known
    columns(m) = find(abs(grid.edges{2}-dm_nm(m)) <= 1e-9*dm_nm(m), 1);
    keep(lattice.index(m, :), columns(m)) = true;
end
fine = INV.Grid({10.^lattice.points, grid.edges{2}});
fine = fine.partial(keep(:));
setup.grid = fine;
if isfield(setup, 'kernel'), setup = rmfield(setup, 'kernel'); end
sensitivity = zeros(size(keep));
sensitivity(fine.retained) = full(sum(sweep_kernel(setup, draws, cfg), 1));
% Kernel at every centroid by linear interpolation between its two points
value = zeros(numel(dm_nm), 1);
for m = known
    value(m) = lattice.weight(m, :)*sensitivity(lattice.index(m, :), columns(m));
end
measured = value > cfg.grid.support_threshold*max(value);
end

function rows = sensitivity_rows(setup, nominal, summary, campaign, cfg)
% Sensitivity rows on the nominal kernel, each a rerun of the nominal...
    % ...solution with one setting changed and the same family. The...
    % ...prior-family rows change the family alone. The change is taken...
    % ...against the unperturbed nominal fit on the same columns with the...
    % ...same covariance. A row whose ridge lacks or flags one of those...
    % ...columns is not evaluated, with the diameters
mine = strcmp({campaign.obs.sweep_key}, setup.sweep_key);
d0 = draw_tree(cfg, nominal_structure(campaign), 0);
d0 = d0(mine);
% A case reruns the reported family with its own weights unless it names...
    % ...another family and the row SDs to hold
cases = struct('name', {}, 'setup', {}, 'draws', {}, 'unweighted', {}, ...
    'family', {}, 'sd', {});
names = cellstr(cfg.tandem.sensitivity_rows);
for k = 1:numel(names)
    switch names{k}
        case 'tau_s_upper'
            % Upper end of the mixing-time range of the drawn terms
            terms = cfg.uncertainty.kernel_term_ranges;
            if iscell(terms), terms = [terms{:}]; end
            hit = ~isempty(terms) && any(strcmp({terms.field}, 'tau_s_s'));
            if ~hit, continue; end
            term = terms(find(strcmp({terms.field}, 'tau_s_s'), 1));
            d = d0;
            [d.tau_s_s] = deal(max(term.parameters));
            cases(end+1) = struct('name', names{k}, 'setup', setup, ...
                'draws', d, 'unweighted', false, 'family', nominal.family, ...
                'sd', []); %#ok<AGROW>
        case 'charge_models'
            % Every sensitivity charge model of the configuration
            models = cellstr(cfg.charging.sensitivity_models);
            for j = 1:numel(models)
                d = d0;
                [d.charge_model] = deal(models{j});
                cases(end+1) = struct('name', [names{k} ':' models{j}], ...
                    'setup', setup, 'draws', d, 'unweighted', false, ...
                    'family', nominal.family, 'sd', []); %#ok<AGROW>
            end
        case 'impactor_cases'
            % Cut factor and sharpness cases of a nozzle outside its range
            cases_k = setup.grid_info.sensitivity_cases;
            for j = 1:numel(cases_k)
                s = setup;
                s.impactors = repmat({cases_k(j)}, size(setup.impactors));
                cases(end+1) = struct('name', sprintf('%s:%d', names{k}, j), ...
                    'setup', s, 'draws', d0, 'unweighted', false, ...
                    'family', nominal.family, 'sd', []); %#ok<AGROW>
            end
        case 'unweighted'
            % Unit weights in place of the count variances
            cases(end+1) = struct('name', names{k}, 'setup', setup, ...
                'draws', d0, 'unweighted', true, 'family', nominal.family, ...
                'sd', []); %#ok<AGROW>
        case 'prior_family'
            % Every other family of the sweep on the nominal kernel with the...
                % ...row SDs of the reported solution, so that the evidences...
                % ...of the families share one whitening, then the average...
                % ...over the families (a case without a family)
            fixed = setup;
            fixed.kernel = sweep_kernel(setup, d0, cfg);
            others = setdiff(setup.families, {nominal.family}, 'stable');
            for j = 1:numel(others)
                cases(end+1) = struct('name', [names{k} ':' others{j}], ...
                    'setup', fixed, 'draws', d0, 'unweighted', false, ...
                    'family', others{j}, 'sd', nominal.sd); %#ok<AGROW>
            end
            cases(end+1) = struct('name', [names{k} ':average'], ...
                'setup', [], 'draws', [], 'unweighted', false, ...
                'family', '', 'sd', []); %#ok<AGROW>
        otherwise
            fail('Sensitivity', ['Unknown sensitivity row ' names{k} '.']);
    end
end
rows = struct('name', {}, 'theta', {}, 'delta', {}, 'delta_sd', {}, ...
    'status', {}, 'evidence_share', {});
% Base fit on the used columns of the reported result. A nominal ridge that...
    % ...lacks one of them leaves every row not evaluated
[baseline, gap] = sensitivity_fit(nominal.ridge, summary, cfg);
base_status = '';
if ~isempty(gap)
    base_status = ['not evaluated, the nominal ridge lacks or flags ' ...
        diameter_list(gap)];
end
sd = sqrt(diag(summary.fit.covariance));
% Log evidence of the reported family of this sweep, then of every other...
    % ...family in the order of its row, with the place of that row. The...
    % ...average needs every family row on the complete set of columns
score = nominal.family_log_evidence(strcmp(nominal.families, nominal.family));
place = zeros(1, 0);
complete = true;
% Model-domain refusals that a row reports, every other error stops the run
documented = {'sootMosaic:CHARGE_FRAC:MissingIonMobilityRatio', ...
    'sootMosaic:CHARGE_FRAC:TailNotConverged', ...
    'sootMosaic:CHARGE_FRAC:TailUnavailable', ...
    'sootMosaic:CHARGE_FRAC:DiameterRange'};
for k = 1:numel(cases)
    status = 'evaluated';
    share = NaN;
    theta = NaN(2, 1);
    if ~isempty(base_status)
        status = base_status;
    elseif isempty(cases(k).family)
        % Average of the fits over the families, each weighted by its share...
            % ...of the evidence of this sweep. The fit is linear in the...
            % ...ridge at fixed columns and covariance, so this is the fit...
            % ...of the averaged ridge
        if complete && nominal.lambda_resolved
            p = exp(score-max(score));
            p = p/sum(p);
            theta = baseline+[zeros(2, 0), rows(place).delta]*p(2:end)';
            share = p(1);
            for j = 1:numel(place), rows(place(j)).evidence_share = p(j+1); end
        elseif complete
            status = ['not evaluated, the evidence of the reported family ' ...
                'is unresolved'];
        else
            status = 'not evaluated, a family row is not evaluated';
        end
        score = score(1);
        place = zeros(1, 0);
        complete = true;
    else
        try
            one = invert_draw(cases(k).setup, cases(k).draws, campaign.model, ...
                cfg, cases(k).family, struct('unweighted', ...
                cases(k).unweighted, 'sd', cases(k).sd));
            % Unit weights give the posterior no noise scale, so the...
                % ...covariance bound of an unweighted ridge says nothing...
                % ...and only its edge flag is judged
            ridge = one.ridge;
            if cases(k).unweighted, ridge.use = ~ridge.edge_flag; end
            [theta, gap] = sensitivity_fit(ridge, summary, cfg);
            if ~isempty(gap)
                status = ['not evaluated, the ridge lacks or flags ' ...
                    diameter_list(gap)];
            elseif ~one.lambda_resolved
                % The fit stays, but neither the row nor its evidence...
                    % ...enters a family comparison or the average
                status = ['incomplete, ' unresolved_lambda_reason()];
            end
        catch err
            if ~any(strcmp(err.identifier, documented)), rethrow(err); end
            theta = NaN(2, 1);
            status = ['not evaluated, ' err.identifier];
        end
        if ~isempty(cases(k).sd)
            if strcmp(status, 'evaluated')
                score(end+1) = one.family_log_evidence; %#ok<AGROW>
                place(end+1) = numel(rows)+1; %#ok<AGROW>
            else
                complete = false;
            end
        end
    end
    rows(end+1) = struct('name', cases(k).name, 'theta', theta, ...
        'delta', theta-baseline, 'delta_sd', (theta-baseline)./sd, ...
        'status', status, 'evidence_share', share); %#ok<AGROW>
end
end

function text = diameter_list(dm_nm)
% Text of the used columns that a ridge lacks or flags (nm)
text = ['the used columns at ' strjoin(arrayfun(@(d) sprintf('%.4g', d), ...
    dm_nm(:)', 'UniformOutput', false), ', ') ' nm'];
end

function report = grid_check(setup, nominal, campaign, cfg)
% Resolution and extent check of the nominal solution on a refined and an...
    % ...extended grid. The compared statistics are log10 rho_ref and Dm...
    % ...fitted on the eligible columns of each grid, and the ridge at the...
    % ...fixed diameters of tandem.ridge.comparison_dm_nm that have eligible...
    % ...support on every checked grid. The other diameters are listed
comparison = cfg.tandem.ridge.comparison_dm_nm(:);
mine = strcmp({campaign.obs.sweep_key}, setup.sweep_key);
d0 = draw_tree(cfg, nominal_structure(campaign), 0);
% Expected counts of the nominal solution stay fixed across the grids
expected = max(nominal.fitted_counts, 0);
% One inversion per grid and source, kept for the second pass
solved = containers.Map('KeyType', 'char', 'ValueType', 'any');
solve = @(g, source) grid_solution(solved, g, source, setup, d0(mine), ...
    expected, campaign.model, cfg, nominal.family);
options = struct('coordinates', setup.coordinates, 'mask', setup.grid_info.mask);
try
    % First pass, the fitted parameters on every grid
    report = INV.GRID_CONVERGE(setup.grid, @(g, source) ...
        grid_statistics(solve(g, source), zeros(0, 1)), setup.reference, options);
catch err
    if ~strcmp(err.identifier, 'sootMosaic:main_inv_tandem:GridComparison')
        rethrow(err);
    end
    report = struct('status', 'unsupported comparison', 'pass', false, ...
        'comparison', comparison, 'message', err.message);
    return
end
% Fixed diameters with eligible support on every checked grid
solutions = values(solved);
supported = true(numel(comparison), 1);
for q = 1:numel(solutions)
    s = solutions{q};
    [~, ~, ~, ok] = ridge_interpolation(s.dm_nm, s.log10_rho, s.covariance, ...
        s.eligible, comparison, s.column_index);
    supported = supported & ok;
end
if any(supported)
    % Second pass with the supported diameters, from the kept inversions
    report = INV.GRID_CONVERGE(setup.grid, @(g, source) ...
        grid_statistics(solve(g, source), comparison(supported)), ...
        setup.reference, options);
end
report = rmfield(report, intersect(fieldnames(report), ...
    {'fine_grid', 'wide_grid', 'comparison'}));
report.status = 'evaluated';
report.statistics = [{'log10_rho_ref'; 'Dm'}; arrayfun(@(d) ...
    sprintf('ridge at %g nm', d), comparison(supported), 'UniformOutput', false)];
report.comparison = comparison;
report.unsupported_dm_nm = comparison(~supported);
% Evidence of every inversion of the check, integrated to its tolerance
solutions = values(solved);
report.lambda_resolved = all(cellfun(@(s) s.lambda_resolved, solutions));
% A fixed diameter without support on a checked grid fails the check, as...
    % ...does an unresolved lambda evidence on a checked grid
report.pass = report.pass && all(supported) && report.lambda_resolved;
end

function s = grid_solution(solved, g, source, setup, draws, expected, model, ...
        cfg, family)
% Ridge and power-law fit of the nominal counts or their expected values...
    % ...on grid g, computed once. The ridge window and the edge distance...
    % ...are widths in decades, so every grid is judged by the same rule
key = sprintf('%s %d %d %.12g %.12g', source, g.ne(1), g.ne(2), ...
    g.edges{1}(1), g.edges{2}(1));
if isKey(solved, key)
    s = solved(key);
    return
end
setup.grid = g;
if strcmp(source, 'expected'), setup.counts = expected; end
one = invert_draw(setup, draws, model, cfg, family);
r = one.ridge;
% Eligible columns, inside the edge distance and informed by the counts
eligible = r.use & measured_columns(setup, draws, one, r.dm_nm, cfg);
if nnz(eligible) < 2
    fail('GridComparison', sprintf(['A checked grid of sweep %s has ' ...
        'fewer than two eligible ridge columns.'], setup.sweep_key));
end
% Power law of the eligible columns with the posterior and k(dm) parts
dm = r.dm_nm(eligible);
[k, u_rel] = INV.CALIB_K(dm*1e-9, cfg);
posterior = r.covariance(eligible, eligible);
loading = -u_rel(:)/log(10);
total = posterior+loading*loading';
fit = INV.POWER_FIT(dm, 10.^(r.log10_rho(eligible)-log10(k(:))), ...
    (total+total')/2, cfg);
s = struct('dm_nm', r.dm_nm, 'column_index', r.column_index, ...
    'log10_rho', r.log10_rho, ...
    'covariance', r.covariance, 'eligible', eligible, 'theta', fit.theta, ...
    'theta_sd', sqrt(diag(fit.operator*posterior*fit.operator')), ...
    'lambda_resolved', one.lambda_resolved);
solved(key) = s; %#ok<NASGU> The map is a handle shared with the caller
end

function out = grid_statistics(s, diameters)
% Fitted parameters and the ridge at the given diameters on one grid
value = zeros(0, 1);
sd = zeros(0, 1);
if ~isempty(diameters)
    [value, sd] = ridge_interpolation(s.dm_nm, s.log10_rho, s.covariance, ...
        s.eligible, diameters, s.column_index);
end
out = struct('value', [s.theta; value], 'sd', [s.theta_sd; sd]);
end

function s = draw_structure(campaign, d)
% Draw-tree structure of one outer draw with its scan multiplier variance
t = campaign.model.tau_between2_ratio2;
if isfield(campaign.model, 'tau_between2_ratio2_draws') && ...
        ~isempty(campaign.model.tau_between2_ratio2_draws)
    list = campaign.model.tau_between2_ratio2_draws;
    t = list(1+mod(d-1, numel(list)));
end
s = struct('obs', campaign.obs, 'sweeps', campaign.sweeps, ...
    'donors', campaign.donors, 'tau_between2_ratio2', max(t, 0), ...
    'nominal', false);
end

function m = model_draw(model, d)
% One joint draw of the variance coefficients, the pooled values without...
    % ...bootstrap draws
m = model;
for key = {'gamma2_cm6_inv', 'tau_within2_ratio2'}
    name = [key{1} '_draws'];
    if isfield(model, name) && ~isempty(model.(name))
        list = model.(name);
        m.(key{1}) = max(list(1+mod(d-1, numel(list))), 0);
    end
end
end

function seed = sweep_seed(cfg, campaign_index, offset)
% Seed of one campaign at an offset within its draw sequence, below 2^30
seed = draw_plan('outer', cfg.uncertainty.kernel_draws, ...
    [campaign_index, offset], cfg.rng_seed);
end

function store = solve_store(procedure, cfg, opts, out_dir)
% Store of the finished inversions of the 2D stage, empty when they are...
    % ...neither saved nor read. Files are saved beside the checkpoints...
    % ...(run.checkpoint) and read back on resume. The binding ties them to...
    % ...the dependency digest and the configuration digest of the procedure....
    % ...The counts are shared by every setup that carries the store
store = [];
write = logical(cfg.run.checkpoint);
if ~write && ~opts.Resume, return; end
store = struct('folder', fullfile(out_dir, 'checkpoints', 'solves'), ...
    'read', opts.Resume, 'write', write, 'binding', ...
    [procedure.dependency_digest ' ' procedure.configuration_digest], ...
    'counts', containers.Map({'reused', 'computed', 'unreadable'}, [0, 0, 0]));
end

function setup = with_store(setup, opts)
% Setup of a sweep with the solve store of the run, unchanged without one
if ~isempty(opts.Store), setup.store = opts.Store; end
end

function counts = solve_counts(store)
% Stored inversions read back, computed and found unreadable in this run
counts = struct('reused', 0, 'computed', 0, 'unreadable', 0);
if isempty(store), return; end
counts = struct('reused', store.counts('reused'), ...
    'computed', store.counts('computed'), ...
    'unreadable', store.counts('unreadable'));
end

function [one, a] = invert_draw(setup, draws, model, cfg, family, mode)
% Kernel, weights, lambda nodes and ridge of one kernel draw. mode may hold...
    % ...unweighted (unit weights) or sd (frozen row SDs of a fitted...
    % ...solution). The grouped kernel a is returned for reuse. A setup that...
    % ...carries a solve store and builds its own kernel is saved under the...
    % ...key of everything the inversion reads and read back on resume, with...
    % ...the reference of the current setup. A setup without the store, or...
    % ...with a prebuilt kernel, is solved as it is
if nargin < 6, mode = struct(); end
if ~isfield(setup, 'store') || isfield(setup, 'kernel')
    [one, a] = invert_core(setup, draws, model, cfg, family, mode);
    return
end
store = setup.store;
counts = store.counts;
key = solve_key(setup, draws, model, cfg, family, mode);
file = fullfile(store.folder, [key(1:32) '.mat']);
if store.read
    [one, found] = read_solve(file, key);
    if ~isempty(one)
        counts('reused') = counts('reused')+1; %#ok<NASGU> Handle shared by the run
        one.reference = drawn_reference(setup, draws);
        a = [];
        if nargout > 1, a = sweep_kernel(setup, draws, cfg); end
        return
    elseif found
        counts('unreadable') = counts('unreadable')+1;
    end
end
[one, a] = invert_core(setup, draws, model, cfg, family, mode);
counts('computed') = counts('computed')+1; %#ok<NASGU> Handle shared by the run
if store.write, write_solve(file, key, one); end
end

function key = solve_key(setup, draws, model, cfg, family, mode)
% SHA-256 of everything an inversion reads, the store binding, the setup,...
    % ...the kernel draw, the variance model, the family, the mode and the...
    % ...resolved configuration. The density mask is a function handle that...
    % ...the hash cannot encode, it enters through the cells of the grid, to...
    % ...which the retained cells and the centers are added. Fields enter in...
    % ...sorted order, so that equal contents give equal keys
store = setup.store;
setup = rmfield(setup, 'store');
if isfield(setup, 'grid_info') && isfield(setup.grid_info, 'mask')
    setup.grid_info = rmfield(setup.grid_info, 'mask');
end
grid = struct('edges', {setup.grid.edges}, 'ne', setup.grid.ne, 'retained', []);
if isa(setup.grid, 'INV.PartialGrid'), grid.retained = setup.grid.retained; end
key = INV.RELEASE_GATE('hash', ordered({store.binding, sanitized(setup), ...
    grid, sanitized(draws), sanitized(model), sanitized(family), ...
    sanitized(mode), sanitized(cfg)}));
end

function value = ordered(value)
% Copy of a value with the fields of every structure in sorted order, so...
    % ...that equal contents give equal keys
if isstruct(value)
    value = orderfields(value);
    for k = 1:numel(value)
        for name = fieldnames(value)'
            value(k).(name{1}) = ordered(value(k).(name{1}));
        end
    end
elseif iscell(value)
    for k = 1:numel(value), value{k} = ordered(value{k}); end
end
end

function [one, found] = read_solve(file, key)
% Saved inversion, empty when the file is absent, with found true when a...
    % ...file exists. A file is accepted when it loads, its binding holds the...
    % ...key, the version of the running software and a digest, the solution...
    % ...has the fields of invert_core and the digest of its content equals...
    % ...the saved one. Anything else is read as absent, since floating-point...
    % ...results are not guaranteed to agree across versions and a damaged...
    % ...payload must never be used
one = [];
found = isfile(file);
if ~found, return; end
try
    data = load(file, 'one', 'binding');
    if isfield(data, 'one') && isfield(data, 'binding') && ...
            isstruct(data.binding) && ...
            all(isfield(data.binding, {'key', 'version', 'digest'})) && ...
            strcmp(data.binding.key, key) && ...
            strcmp(data.binding.version, version) && ...
            valid_solution(data.one) && ...
            strcmp(data.binding.digest, solution_digest(data.one))
        one = data.one;
    end
catch
end
end

function ok = valid_solution(one)
% True for a scalar solution with the fields of invert_core and a scalar...
    % ...ridge with the fields of its list. The check guards against a file of...
    % ...another code state whose key happens to match, which the dependency...
    % ...digest in the key already makes unreachable. The content of the...
    % ...solution is protected by its digest
ok = isstruct(one) && isscalar(one) && ...
    isequal(sort(fieldnames(one)), sort(solution_fields()));
if ~ok, return; end
ok = isstruct(one.ridge) && isscalar(one.ridge) && ...
    isequal(sort(fieldnames(one.ridge)), sort(ridge_fields()));
end

function text = solution_digest(one)
% SHA-256 of the content of a solution as it is, fields in sorted order,...
    % ...without the text and type reductions of the key. The reference is...
    % ...left out, since a hit rebuilds it from the current setup. The hash...
    % ...enters class, size and orientation of every array and the exact...
    % ...text of every name, so that a changed class, a transposed array or...
    % ...an edited name changes it. A type that the hash does not support...
    % ...stops it with an error
one = rmfield(one, 'reference');
text = INV.RELEASE_GATE('hash', ordered(one));
end

function names = solution_fields()
% Fields of the solution that invert_core returns, in their order. The...
    % ...list is the one place that a saved solution is checked against, and...
    % ...invert_core stops when its solution differs from it
names = {'ridge'; 'family'; 'families'; 'family_log_evidence'; ...
    'lambda_nodes_cm3'; 'lambda_weights_1'; 'states'; 'sd'; ...
    'fitted_counts'; 'lambda_sd_decades'; 'lambda_edge_flag'; ...
    'lambda_width_flag'; 'lambda_resolved'; 'kernel_rows'; 'column_sum'; ...
    'reference'};
end

function names = ridge_fields()
% Fields of the ridge that invert_core returns in its solution. invert_core...
    % ...stops when its ridge differs from this list
names = {'coordinates'; 'dm_nm'; 'column_index'; 'log10_rho'; ...
    'covariance'; 'node_values'; 'node_covariances'; 'weights_1'; ...
    'edge_flag'; 'invalid_flag'; 'use'; 'centroid_log10'; 'centroid_sd'; ...
    'window_half_width'; 'window_mass_ratio'; 'conditional_gsd_1'; ...
    'undefined_dm_nm'; 'window_decades'; 'edge_decades_min'};
end

function write_solve(file, key, one)
% Inversion saved with its key, the version of the running software and...
    % ...the digest of its content, which a later read compares. It is saved...
    % ...under a temporary name of...
    % ...its own, unique to this save, and moved into place. A failed save...
    % ...removes the temporary file and stops the run, naming the file by...
    % ...its name only
folder = fileparts(file);
[~, name] = fileparts(file);
[~, token] = fileparts(tempname);
temporary = fullfile(folder, [name '_' token '.partial']);
try
    if ~isfolder(folder)
        [made, text] = mkdir(folder);
        if ~made, error('sootMosaic:main_inv_tandem:Folder', '%s', text); end
    end
    binding = struct('key', key, 'version', version, 'digest', ...
        solution_digest(one));
    save(temporary, 'one', 'binding', '-v7.3');
    movefile(temporary, file, 'f');
catch err
    % Best effort, the error below is the one that is raised
    try
        if isfile(temporary), delete(temporary); end
    catch
    end
    cause = strrep(err.message, [folder filesep], '');
    cause = strrep(cause, folder, '');
    fail('SolveStore', sprintf('The solve file %s.mat could not be saved (%s).', ...
        name, cause));
end
end

function [one, a] = invert_core(setup, draws, model, cfg, family, mode)
% Kernel, weights, lambda nodes and ridge of one kernel draw. mode may hold...
    % ...unweighted (unit weights) or sd (frozen row SDs of a fitted...
    % ...solution). The grouped kernel a is returned for reuse
if nargin < 6, mode = struct(); end
unweighted = isfield(mode, 'unweighted') && mode.unweighted;
[a, bins] = sweep_kernel(setup, draws, cfg);
b = setup.counts;
families = setup.families;
if ~isempty(family), families = {family}; end
options = bayes_options(cfg, families);
if isfield(mode, 'sd') && ~isempty(mode.sd)
    % Weights held at the fitted solution, lambda and family reselected
    sd = mode.sd;
elseif unweighted
    sd = ones(size(b));
else
    % First pass with the counts as variance, floored (counts)
    sd = sqrt(max(b, cfg.variance.floor_counts));
    bayes = INV.BAYESF(a./sd, b./sd, setup.grid, options);
    x = bayes.selected_1{1}.map_cm3_inv;
    % Second pass with the variance of the fitted counts of every bin
    fitted = cellfun(@(k) k*x, bins, 'UniformOutput', false);
    sd = sqrt(scan_variance(setup.parts, fitted, model, cfg));
end
bayes = INV.BAYESF(a./sd, b./sd, setup.grid, options);
chosen = bayes.selected_family_1;
[lambda, weights] = lambda_nodes(bayes);
% Reduced system with the same least-squares solutions and precision
[q, r] = qr(a./sd, 0);
y = q'*(b./sd);
order = str2double(chosen(end));
states = zeros(setup.grid.Ne, numel(lambda));
covariances = zeros(setup.grid.Ne, setup.grid.Ne, numel(lambda));
for k = 1:numel(lambda)
    [states(:, k), last_l] = INV.TIKHONOV(r, y, lambda(k), order, ...
        setup.grid, 1);
    covariances(:, :, k) = INV.POSTERIOR(r, last_l);
end
% Ridge density at the AAC state of this draw
reference = drawn_reference(setup, draws);
ridge = INV.RIDGE_DENSITY(setup.grid, states, covariances, reference, ...
    struct('coordinates', setup.coordinates, 'weights_1', weights));
selected = bayes.selected_1{1};
one = struct('ridge', ridge, 'family', chosen, 'families', ...
    {bayes.families_1}, 'family_log_evidence', bayes.family_log_evidence_1, ...
    'lambda_nodes_cm3', lambda, 'lambda_weights_1', weights, ...
    'states', states, 'sd', sd, 'fitted_counts', a*states*weights(:), ...
    'lambda_sd_decades', selected.lambda_sd_decades, ...
    'lambda_edge_flag', selected.d1_flag_1, ...
    'lambda_width_flag', selected.d2_flag_1, ...
    'lambda_resolved', bayes.pooled_resolved_1, 'kernel_rows', size(a, 1), ...
    'column_sum', full(sum(a, 1))', 'reference', reference);
% The saved solutions are checked against the same list
if ~isequal(fieldnames(one), solution_fields()) || ...
        ~isequal(sort(fieldnames(ridge)), sort(ridge_fields()))
    fail('Solution', 'The solution fields differ from the saved list.');
end
end

function [a, bins] = sweep_kernel(setup, draws, cfg)
% Grouped kernel rows of a sweep from the acquisition-bin rows of each...
    % ...scan, which also give the fitted counts of every bin
if isfield(setup, 'kernel')
    a = setup.kernel;
    bins = {};
    return
end
n = numel(setup.observations);
bins = cell(n, 1);
parts = cell(n, 1);
kopts = struct('coordinates', setup.coordinates, ...
    'row_block_bins', cfg.tandem.row_block_bins);
for j = 1:n
    one = struct();
    if ~isempty(draws), one = draws(j); end
    bins{j} = INV.KERNEL_2D(setup.grid, setup.observations(j), ...
        setup.configs(j), setup.impactors(j), one, kopts);
    g = setup.groups{j};
    rows = repelem((1:numel(g))', cellfun(@numel, g));
    selector = sparse(rows, vertcat(g{:}), 1, numel(g), size(bins{j}, 1));
    parts{j} = selector*bins{j};
end
a = vertcat(parts{:});
end

function options = bayes_options(cfg, families)
% Regularization options of BAYESF from the inversion settings
g = cfg.inversion.lambda_grid;
widen = 0;
if g.auto_widen, widen = 6; end
options = struct('families_1', {families}, 'lambda_ratio_1', ...
    logspace(log10(g.min), log10(g.max), g.n), 'max_widen_count', widen, ...
    'posterior_tol_1', g.refine_tol_sd, ...
    'width_flag_decades', cfg.diagnostics.lambda_width_max_decades);
end

function reference = drawn_reference(setup, draws)
% AAC state of the ridge conversion, the mean over the scans of the sweep...
    % ...with the drawn temperature offset and pressure scale of each scan
reference = setup.reference;
n = numel(setup.configs);
t = zeros(n, 1);
p = zeros(n, 1);
for j = 1:n
    s = setup.configs{j}.si.scan;
    t(j) = s.aac_temperature_deg_c;
    p(j) = s.aac_pressure_kpa;
    if ~isempty(draws) && isfield(draws, 'aac_temperature_offset_k') && ...
            ~isempty(draws(j).aac_temperature_offset_k)
        t(j) = t(j)+draws(j).aac_temperature_offset_k;
    end
    if ~isempty(draws) && isfield(draws, 'aac_pressure_scale_1') && ...
            ~isempty(draws(j).aac_pressure_scale_1)
        p(j) = p(j)*draws(j).aac_pressure_scale_1;
    end
end
reference.si.scan.aac_temperature_deg_c = mean(t);
reference.si.scan.aac_pressure_kpa = mean(p);
end

function [lambda, weights] = lambda_nodes(bayes)
% Nine equal-probability nodes of the lambda posterior of the selected...
    % ...family at the levels (i - 0.5)/9. The piecewise-linear density...
    % ...that BAYESF integrated is inverted cell by cell, so every node lies...
    % ...within the integrated support
c = bayes.curves_1{1, bayes.selected_family_index_1};
lambda = 10.^INV.BAYESF('quantiles', c, ((1:9)-0.5)/9);
weights = ones(1, 9)/9;
end

% ---------------------------------------------------------------------- %
% Stage one1d

function checked = one1d_checks(sweeps, results, checks, cfg, opts, out_dir, ...
        digests, run)
% Per-setpoint 1D checks of every sweep, with one checkpoint per sweep bound...
    % ...to the digest of its 2D stage. Without run, or for a resumed run,...
    % ...the checkpoints of an earlier run are read
n = numel(sweeps);
checked = cell(n, 1);
if isempty(checks), return; end
% Full-kernel inversion over the Tikhonov families of the 1D list, the...
    % ...inversion this driver runs in every stage
families = cellstr(cfg.inversion.prior_families);
bayes = bayes_options(cfg, families(startsWith(families, 'tk')));
primary = cfg.tandem.primary_variant;
for s = 1:n
    if ~run || opts.Resume
        checked{s} = read_checkpoint(out_dir, sweeps(s).key, 'one1d', digests{s});
    end
    if ~isempty(checked{s}), continue; end
    if ~run
        fail('Checkpoint', ['No checkpoint of the 1D checks of sweep ' ...
            sweeps(s).key '.']);
    end
    % Relation of the primary 2D fit, its covariance without the k(dm) term
    fit = results{s}.variants.(primary).fit;
    relation = struct('variant', primary, 'theta', fit.theta, ...
        'covariance', fit.draw_covariance, 'k_loading', fit.k_loading);
    sweep = sweeps(s);
    % Scans with equal settings apart from the AAC setpoint share the...
        % ...support search of their 1D grid
    member = support_groups(sweep.scans);
    for j = 1:numel(sweep.scans)
        sweep.scans(j).observation = labeled(sweep.scans(j), cfg);
        sweep.scans(j).support_group = member(j);
    end
    checked{s} = one1d_stage(sweep, relation, checks, cfg, bayes, ...
        opts.Synthetic.variance_model);
    write_checkpoint(out_dir, sweeps(s).key, 'one1d', checked{s}, cfg, digests{s});
end
end

function [t, blocks] = check_rows(sweeps, checked, t, cfg)
% Rows and blocks of the 1D checks, added to the table of the private file....
    % ...A row is one setpoint step of a sweep with the columns of the 2D...
    % ...rows. The validation file keeps the primary 2D variant only
blocks = struct('tandem_run_key', {}, 'variant', {}, 'row_id', {}, ...
    'campaign_id', {}, 'result', {});
for s = 1:numel(sweeps)
    if isempty(checked{s}), continue; end
    names = fieldnames(checked{s});
    for v = 1:numel(names)
        r = checked{s}.(names{v});
        ids = find(r.use);
        n = numel(ids);
        row_id = arrayfun(@(m) sprintf('%s:%s:%03d', sweeps(s).key, ...
            names{v}, m), ids, 'UniformOutput', false);
        blocks(end+1) = struct('tandem_run_key', sweeps(s).key, ...
            'variant', names{v}, 'row_id', {row_id}, ...
            'campaign_id', sweeps(s).campaign_id, 'result', r); %#ok<AGROW>
        % Every column is set below, the first 2D row gives the layout. A...
            % ...table without a 2D row has none, and the checks then stay...
            % ...in their blocks
        if isempty(t), continue; end
        part = repmat(t(1, :), n, 1);
        part.condition_id(:) = {sweeps(s).condition_id};
        part.mobility_mode_nm = r.dm_nm(ids);
        part.effective_density_kg_m3 = 10.^r.log10_rho(ids);
        part.row_id = row_id;
        part.tandem_run_key(:) = {sweeps(s).key};
        part.campaign_id(:) = {sweeps(s).campaign_id};
        part.day(:) = {sweeps(s).day};
        part.variant(:) = names(v);
        part.point_kind(:) = {'setpoint'};
        part.aac_setpoint_nm = r.setpoint_nm(ids);
        part.rho_raw_kg_m3 = 10.^r.log10_rho_raw(ids);
        part.k_dm = r.k_dm(ids);
        part.k_in_range = r.k_in_range(ids);
        part.k_flagged_share(:) = r.k_flagged_share;
        part.u_rel_posterior = log(10)*r.sd_log10_rho(ids);
        part.u_rel_outer_and_k = log(10)*abs(r.k_loading(ids));
        part.route(:) = {'A'};
        part.charge_model(:) = {cfg.charging.model};
        part.uncertainty_status(:) = {r.status};
        part.combination_status(:) = {'not run'};
        part.variant_comparison_status(:) = {r.agreement.status};
        part.grid_check(:) = {'not run'};
        part.n_scans = r.n_scans(ids);
        t = [t; part]; %#ok<AGROW>
    end
end
end

% ---------------------------------------------------------------------- %
% Stage routeb

function check_route_model(sweeps, model)
% Repeat terms of the variance model are not carried by the gate fits, so a...
    % ...run with exports and nonzero repeat terms stops
exports = any(arrayfun(@(w) any(arrayfun(@(x) isfield(x, 'export') && ...
    ~isempty(x.export), w.scans)), sweeps));
if exports && (model.gamma2_cm6_inv > 0 || model.tau_within2_ratio2 > 0 || ...
        model.tau_between2_ratio2 > 0)
    fail('RouteVarianceModel', ['The route B gate supports the Poisson ' ...
        'count model only, the variance model has nonzero repeat terms.']);
end
end

function routes = empty_routes()
% Route results without any campaign
routes = struct('campaign_id', {}, 'scan_keys', {}, 'delta', {}, ...
    'gate', {}, 'route_row', {}, 'fallback', {}, 'status', {}, ...
    'restrictions', {});
end

function routes = routeb_stage(sweeps, cfg, model)
% Route B gate of every campaign over its complete scans with an export,...
    % ...the route row of the route A baseline and the state of the...
    % ...fallback scans
campaigns = unique({sweeps.campaign_id}, 'stable');
routes = empty_routes();
settings = cfg.tandem.route_b_gate;
% Restrictions of the provisional gate, stated with every result
restrictions = {'one population per fit', ['Poisson replicate counts ' ...
    'and the count variance max(mu, floor)'], ['validation of the ' ...
    'physical mismatches, multi-population reductions and fallback ' ...
    'coverage pending']};
check_route_model(sweeps, model);
for c = 1:numel(campaigns)
    members = sweeps(strcmp({sweeps.campaign_id}, campaigns{c}));
    fallback = [members.fallback];
    keys = {};
    delta = [];
    null = [];
    points = zeros(0, 2);
    for s = 1:numel(members)
        for j = 1:numel(members(s).scans)
            scan = members(s).scans(j);
            if ~isfield(scan, 'export') || isempty(scan.export), continue; end
            seed = sweep_seed(cfg, c, 31*(numel(keys)+1));
            [d, n, cmd] = route_pair(scan, cfg, settings.paired_replicates, seed);
            keys{end+1} = scan.scan_key; %#ok<AGROW>
            delta(end+1, 1) = d; %#ok<AGROW>
            null(end+1, :) = n; %#ok<AGROW>
            % Setpoint densities of both routes at their fitted CMD
            sc = scan.config.si.scan;
            rho = INV.RHO_EFF(scan.setpoint_nm*1e-9, cmd*1e-9, ...
                sc.aac_temperature_deg_c, sc.aac_pressure_kpa, scan.config);
            points(end+1, :) = [cmd(1), log10(rho(1)/rho(2))]; %#ok<AGROW>
        end
    end
    one = struct('campaign_id', campaigns{c}, 'scan_keys', {keys}, ...
        'delta', delta, 'gate', [], 'route_row', [], ...
        'fallback', fallback, 'status', 'no complete scan with an export', ...
        'restrictions', {restrictions});
    if ~isempty(keys)
        one.gate = route_gate(delta, null, settings.null_level, ...
            settings.null_realizations, sweep_seed(cfg, c, 17));
        one.route_row = route_row(points, cfg);
        one.status = 'provisional, validation pending';
    end
    % Fallback scans stay out of every reported mean, and a pass of this...
        % ...provisional diagnostic does not permit their numbers
    for j = 1:numel(one.fallback)
        one.fallback(j).gate_passed = ~isempty(one.gate) && one.gate.pass;
        one.fallback(j).numbers_permitted = false;
        one.fallback(j).in_reported_means = false;
    end
    routes(end+1) = one; %#ok<AGROW>
end
end

function [delta, null, cmd] = route_pair(scan, cfg, replicates, seed)
% Route A and export-space route B fits of one complete scan and their...
    % ...paired null from replicate counts of the route A fit
% One-population fits, the population screen belongs to the reported...
    % ...per-setpoint fit and not to the comparison of the two routes
c = scan.config;
c.peak_fit.max_populations = 1;
raw = labeled(scan, cfg);
[grid, info] = INV.GRID_RULE(raw, c, min(c.grid.rho_bounds_kg_m3));
model = scan.reduction_model;
opt = struct('kernel_draw', struct(), 'bootstrap_max_count', 0, ...
    'profile_check_1', false);
export_opt = opt;
export_opt.raw_observation = raw;
export_opt.reduction_model = model;
fit_a = INV.PEAK_FIT(raw, grid, c, info.impactor, opt);
fit_b = INV.PEAK_FIT(scan.export, grid, c, info.impactor, export_opt);
cmd = [fit_a.CMD_nm, fit_b.CMD_nm];
delta = log10(cmd(1)/cmd(2));
% Replicate counts of the route A fit reduced in the order of the software
mu = max(fit_a.one_population.expected(:), 0);
f = scan.export.dilution_factor_ratio;
null = zeros(1, replicates);
saved = rng;
restore = onCleanup(@() rng(saved));
rng(seed, 'twister');
for r = 1:replicates
    counts = poissrnd(mu);
    ra = raw;
    ra.values = counts;
    rb = scan.export;
    rb.values = f*(model.channel_factor_cm3_inv_per_count(:).* ...
        (model.channel_map_1*(model.dead_time_factor_1(:).*counts)));
    export_opt.raw_observation = ra;
    a = INV.PEAK_FIT(ra, grid, c, info.impactor, opt);
    b = INV.PEAK_FIT(rb, grid, c, info.impactor, export_opt);
    null(r) = log10(a.CMD_nm/b.CMD_nm);
end
end

function raw = labeled(scan, cfg)
% Route A observation with the labels of a single-scan peak fit
raw = scan.observation;
n = numel(raw.values);
s = scan.config.si.scan;
raw.unit = 'counts';
raw.mode = cfg.mode;
raw.campaign_id = 'route check';
raw.condition_id = scan.step_key;
raw.source_id = scan.scan_key;
raw.scan_index = 1;
if ~isfield(raw, 'bin_time_s'), raw.bin_time_s = s.bin_time_s; end
if ~isfield(raw, 'time_s'), raw.time_s = (0:n-1)'*s.bin_time_s; end
if ~isfield(raw, 'classifier_time_s'), raw.classifier_time_s = raw.time_s; end
raw.dilution_applied = true;
raw.dilution_known = true;
end

function row = route_row(points, cfg)
% Route difference of the setpoint densities pushed to log10 rho_ref and Dm...
    % ...by a straight line in log10(dm/dm_ref), the route row of the output
dm_ref = cfg.tandem.power_law.reference_dm_nm;
x = log10(points(:, 1)/dm_ref);
y = points(:, 2);
shift = [mean(y); 0];
if numel(y) >= 2 && max(x)-min(x) > 0
    shift = [ones(numel(x), 1), x]\y;
end
row = struct('log10_rho_difference_mean', mean(y), ...
    'log10_rho_difference_sd', std(y), 'theta_shift', shift, ...
    'parameter_names', {{'log10_rho_ref'; 'Dm'}}, 'scans', numel(y));
end

% ---------------------------------------------------------------------- %
% Stage paired

function out = paired_stage(sweeps, s, res, cfg, opts)
% Difference between the variants from paired replicates of the counts,...
    % ...on the nominal kernels and on the kernels of the outer draws that...
    % ...the sweep used, with the weights of each fitted solution held
sweep = sweeps(s);
campaign = campaign_structure(sweeps, sweep.campaign_id, opts.Synthetic);
both = {res.variants.indirect_2d, res.variants.direct_2d};
% Grids of the 2D stage, at the refinement each variant ended on
setups = {with_store(sweep_setup(sweep, cfg, 'indirect_2d', ...
    both{1}.grid_level), opts), with_store(sweep_setup(sweep, cfg, ...
    'direct_2d', both{2}.grid_level), opts)};
mine = strcmp({campaign.obs.sweep_key}, sweep.key);
families = {both{1}.pooled_family, both{2}.pooled_family};
% Fixed physical window per mobility column from the direct nominal ridge
window = physical_window(both{2}.nominal, setups{2}.grid, cfg);
% Reported parameter estimator of each variant, the operator of its...
    % ...generalized least-squares fit on its own supported columns
estimators = cell(1, 2);
for v = 1:2
    r = both{v};
    estimators{v} = struct('dm_nm', r.dm_nm(r.use), ...
        'operator', r.fit.operator, 'log10_k', log10(r.k_dm(r.use)));
end
% Columns of the common statistic that both variants support, the indirect...
    % ...variant at the diameter of the column by its own or both...
    % ...neighbouring columns
eligible = paired_summary('eligible', window.dm_nm, ...
    struct('dm_nm', both{2}.dm_nm, 'use', both{2}.use), ...
    struct('dm_nm', both{1}.dm_nm, 'use', both{1}.use, ...
    'column_index', both{1}.column_index));
x_line = [ones(numel(window.dm_nm), 1), log10(window.dm_nm(:)/ ...
    cfg.tandem.power_law.reference_dm_nm)];
% k(dm) part of the parameter difference. Each estimator loads the one...
    % ...common calibration factor through its own columns, so the...
    % ...difference keeps (l1 - l2)(l1 - l2)'. The common statistic compares...
    % ...one diameter in both variants and needs no such part
loading = both{1}.fit.k_loading-both{2}.fit.k_loading;
k_covariance = loading*loading';
% The replicate counts are Poisson. Within-bin excess terms of the...
    % ...variance model have no simulator here, so the intervals of a run...
    % ...with them are not evaluated
excess = excess_terms(campaign.model);
% Outer draws of the 2D stage, the nominal kernel first
outer = min(both{1}.draws_count, both{2}.draws_count);
plan = 0:outer;
start = cfg.tandem.paired.replicates;
cap = 8*start;
tolerance = 0.1;
% Seeds of the replicate counts, one range per sweep, kernel and replicate
seeds = @(d, r) draw_plan('replicate', cfg.uncertainty.kernel_draws, ...
    [s, d, r], struct('rng_seed', cfg.rng_seed, 'cap', cap));
columns = cell(1, numel(plan));
thetas = cell(1, numel(plan));
self = zeros(1, numel(plan));
frozen = true;
lambda = [];
count = start;
% Evidence resolution of the inversions of every kernel, its fitted...
    % ...solutions, replicates and identical estimators
nominal_ok = true(1, numel(plan));
replicate_ok = repmat({true(1, 0)}, 1, numel(plan));
identical_ok = true(1, numel(plan));
% Replicates double until the variance of the difference of every eligible...
    % ...column and of both parameters changes by less than 10 percent...
    % ...against the first half, at most three doublings
while true
    for p = 1:numel(plan)
        d = plan(p);
        % The kernel draw of the 2D stage, checked by its digest
        [dk, ~, model] = planned_draw(campaign, cfg, d);
        dk = dk(mine);
        if d > 0 && ~(strcmp(draw_digest(dk, model), both{1}.draw_digests{d}) && ...
                strcmp(draw_digest(dk, model), both{2}.draw_digests{d}))
            fail('DrawPlan', sprintf(['Outer draw %d of sweep %s differs ' ...
                'from the draw of the 2D stage.'], d, sweep.key));
        end
        % Kernels, fitted solutions and frozen weights of this draw
        nominals = cell(1, 2);
        kernels = setups;
        for v = 1:2
            [nominals{v}, kernels{v}.kernel] = invert_draw(setups{v}, dk, ...
                model, cfg, families{v});
        end
        nominal_ok(p) = nominals{1}.lambda_resolved && nominals{2}.lambda_resolved;
        % Overlap operator from the indirect to the direct grid at this state
        r0 = nominals{1}.reference;
        s0 = r0.si.scan;
        map = @(da, dm) deal(INV.RHO_EFF(da*1e-9, dm*1e-9, ...
            s0.aac_temperature_deg_c, s0.aac_pressure_kpa, r0), dm);
        t = INV.TRANSFORM_2D(setups{1}.grid, setups{2}.grid, map);
        mu = max(nominals{1}.fitted_counts, 0);
        known = size(columns{p}, 2);
        for r = known+1:count
            counts = replicate_counts(seeds(d, r), mu);
            [difference, theta, resolved] = replicate_difference(kernels, ...
                nominals, counts, dk, model, cfg, window, t, estimators);
            columns{p}(:, r) = difference;
            thetas{p}(:, r) = theta;
            replicate_ok{p}(r) = resolved;
        end
        if known == 0
            % Identical estimators on the first replicate of this kernel,...
                % ...the indirect variant twice through the same pipeline...
                % ...with lambda and family reselected each time
            twice = kernels{1};
            twice.counts = replicate_counts(seeds(d, 1), mu);
            held = struct('sd', nominals{1}.sd);
            first = invert_draw(twice, dk, model, cfg, [], held);
            second = invert_draw(twice, dk, model, cfg, [], held);
            gap = common_statistic(first, twice, setups{2}.grid, window, t)- ...
                common_statistic(second, twice, setups{2}.grid, window, t);
            self(p) = max([0; abs(gap(isfinite(gap)))]);
            frozen = frozen && isequal(first.sd, nominals{1}.sd) && ...
                isequal(second.sd, nominals{1}.sd);
            identical_ok(p) = first.lambda_resolved && second.lambda_resolved;
            if d == 0, lambda = first.lambda_nodes_cm3; end
        end
    end
    summary = paired_summary(columns, eligible);
    parameters = with_calibration(paired_summary(thetas), thetas, k_covariance);
    judged = eligible & ~summary.undefined;
    known_theta = ~parameters.undefined;
    stable = count >= 4 && all(summary.change(judged) <= tolerance) && ...
        all(parameters.change(known_theta) <= tolerance);
    % Without evaluated intervals more replicates add nothing
    if stable || excess || count < 4 || count >= cap, break; end
    count = 2*count;
end
z = 1.959963984540054;
mean_d = summary.mean;
variance = summary.variance;
defined = all(isfinite(summary.draw_means), 2) & variance > 0;
compared = defined & eligible;
agreement = struct('flag', false, 'status', 'no defined column');
if any(compared) && ~excess
    agreement = INV.DIAGNOSE('variant_agreement', struct('difference', ...
        mean_d(compared), 'sd', sqrt(variance(compared))), cfg);
end
% Unweighted line through the compared column differences, a diagnostic...
    % ...beside the difference of the reported parameter estimates
projection = struct('mean', NaN(2, 1), 'variance', NaN(2, 1));
if nnz(compared) >= 2
    projection = paired_summary(cellfun(@(c) x_line(compared, :)\ ...
        c(compared, :), columns, 'UniformOutput', false));
end
% Status of the variance of the difference with its reasons
reasons = {};
if count < 4
    reasons{end+1} = 'fewer than four replicates';
elseif ~stable && ~excess
    reasons{end+1} = 'replicate cap reached';
end
if outer < 2
    reasons{end+1} = 'fewer than two outer draws for the between-draw variance';
elseif outer < 4
    reasons{end+1} = ['fewer than four outer draws, the between-draw ' ...
        'variance is not checked'];
elseif any(summary.outer_change(judged) > tolerance) || ...
        any(parameters.outer_change(known_theta) > tolerance)
    reasons{end+1} = ['the variance changes by more than 10 percent ' ...
        'between half and all outer draws'];
end
if ~all(cellfun(@(r) strcmp(r.convergence.status, 'converged'), both))
    reasons{end+1} = 'outer draws of the 2D stage incomplete';
end
if ~all(known_theta)
    reasons{end+1} = 'a replicate ridge misses a fitted column';
end
if any(summary.undefined)
    reasons{end+1} = sprintf(['%d eligible columns have an undefined ' ...
        'replicate difference'], nnz(summary.undefined));
end
% An inversion of the paired stage whose lambda evidence is unresolved...
    % ...leaves the result incomplete, never converged
unresolved = nnz(~nominal_ok)+nnz(~identical_ok)+ ...
    sum(cellfun(@(x) nnz(~x), replicate_ok));
if unresolved > 0
    reasons{end+1} = sprintf(['%d paired inversions have an unresolved ' ...
        'lambda evidence'], unresolved);
end
status = 'converged';
if ~isempty(reasons), status = ['incomplete, ' strjoin(reasons, '; ')]; end
theta_d = parameters.mean;
sd_d = sqrt(variance);
sd_theta = sqrt(parameters.variance);
sd_projection = sqrt(projection.variance);
% Parts of the parameter difference, the replicate and outer-draw variance...
    % ...and the k(dm) covariance
parts = struct('draw_variance', parameters.draw_variance, ...
    'k_covariance', k_covariance);
% Intervals without the noise of the variance model are not evaluated, the...
    % ...mean differences stay as point estimates
if excess
    reasons = [{['the replicate counts are Poisson only, the variance ' ...
        'model has within-bin excess terms']}, reasons];
    status = ['not evaluated, ' strjoin(reasons, '; ')];
    sd_d(:) = NaN;
    sd_theta(:) = NaN;
    sd_projection(:) = NaN;
    parts.draw_variance(:) = NaN;
    agreement = struct('flag', false, 'status', status);
end
out = struct('outer_draws', outer, 'status', status, 'reasons', {reasons}, ...
    'dm_nm', window.dm_nm, ...
    'difference_mean', mean_d, 'difference_sd', sd_d, ...
    'difference_interval', mean_d+z*sd_d*[-1, 1], ...
    'replicates', count, 'replicate_cap', cap, 'defined', defined, ...
    'eligible', eligible, 'undefined', summary.undefined, ...
    'parameter_names', {{'log10_rho_ref'; 'Dm'}}, ...
    'parameter_estimator', ['generalized least squares of each variant ' ...
    'on its supported columns, with the k(dm) part of the difference'], ...
    'parameter_difference_mean', theta_d, ...
    'parameter_difference_sd', sd_theta, ...
    'parameter_difference_interval', theta_d+z*sd_theta*[-1, 1], ...
    'parameter_difference_parts', parts, ...
    'projection_difference_mean', projection.mean, ...
    'projection_difference_sd', sd_projection, ...
    'convergence', struct('tolerance', tolerance, ...
    'change', summary.change, 'outer_change', summary.outer_change, ...
    'parameter_change', parameters.change, ...
    'parameter_outer_change', parameters.outer_change), ...
    'nominal_replicates', columns{1}, 'agreement', agreement, ...
    'draws_equal_2d', true, 'identical_difference', max(self), ...
    'identical_weights_held', frozen, 'identical_lambda_cm3', lambda, ...
    'unresolved_inversions', unresolved);
end

function [d, theta, resolved] = replicate_difference(setups, nominals, ...
        counts, draws, model, cfg, window, t, estimators)
% Common statistic and parameters of both variants on one replicate, weights...
    % ...held at the fitted solution of the draw, lambda and family...
    % ...reselected. The parameters of each variant come from its reported...
    % ...estimator applied to its own ridge at the state of the draw....
    % ...resolved is true when the lambda evidence of both is resolved
values = cell(2, 1);
thetas = NaN(2, 2);
resolved = true;
for v = 1:2
    setup = setups{v};
    setup.counts = counts;
    one = invert_draw(setup, draws, model, cfg, [], struct('sd', nominals{v}.sd));
    resolved = resolved && one.lambda_resolved;
    values{v} = common_statistic(one, setup, setups{2}.grid, window, t);
    e = estimators{v};
    [hit, at] = ismember(e.dm_nm, one.ridge.dm_nm);
    if all(hit)
        thetas(:, v) = e.operator*(one.ridge.log10_rho(at)-e.log10_k)+[0; 3];
    end
end
d = values{1}-values{2};
theta = thetas(:, 1)-thetas(:, 2);
end

function window = physical_window(direct, grid, cfg)
% log10(rho) window per dm column about the direct nominal ridge
bounds = NaN(grid.ne(2), 2);
step = diff(log10(grid.edges{1}(1:2)));
half = cfg.tandem.ridge.window_decades+step/2;
for m = 1:numel(direct.ridge.dm_nm)
    column = find(abs(grid.edges{2}-direct.ridge.dm_nm(m)) < ...
        1e-9*direct.ridge.dm_nm(m), 1);
    bounds(column, :) = direct.ridge.log10_rho(m)+[-half, half];
end
window = struct('bounds', bounds, 'dm_nm', direct.ridge.dm_nm);
end

function value = common_statistic(one, setup, target, window, t)
% Centroid of log rho inside the fixed window, the indirect solution...
    % ...mapped to the direct grid by the overlap operator t first
x = one.states*one.lambda_weights_1(:);
if strcmp(setup.coordinates, 'da_dm'), x = t*x; end
r = INV.RIDGE_DENSITY(target, x, zeros(target.Ne), setup.reference, ...
    struct('coordinates', 'rho_dm', 'physical_window', window.bounds));
[hit, ids] = ismember(window.dm_nm, r.dm_nm);
value = NaN(numel(window.dm_nm), 1);
value(hit) = r.log10_rho(ids(hit));
end

function n = replicate_counts(seed, mu)
% Poisson counts of one replicate with the generator restored afterwards
saved = rng;
restore = onCleanup(@() rng(saved));
rng(seed, 'twister');
n = poissrnd(mu);
clear restore
end

function excess = excess_terms(model)
% True when the variance model holds a within-bin excess term, gamma2 or...
    % ...tau_within2, in its pooled value or in any of its draws
excess = false;
for key = {'gamma2_cm6_inv', 'tau_within2_ratio2'}
    values = model.(key{1});
    name = [key{1} '_draws'];
    if isfield(model, name), values = [values(:); model.(name)(:)]; end
    excess = excess || any(values > 0);
end
end

function p = with_calibration(p, thetas, k_covariance)
% Paired parameter differences with the k(dm) part added to the variance,...
    % ...its half-sample value and the variance from the first half of the...
    % ...outer draws, so the reported SDs and both convergence changes...
    % ...include it. k_covariance is the outer product of the difference of...
    % ...the k(dm) loadings of the two estimators, and draw_variance keeps...
    % ...the replicate and outer-draw part alone
k = diag(k_covariance);
p.draw_variance = p.variance;
p.variance = p.variance+k;
p.half_variance = p.half_variance+k;
p.change = variance_change(p.half_variance, p.variance);
outer = numel(thetas)-1;
if outer >= 4
    first = paired_summary(thetas(1:1+floor(outer/2)));
    p.outer_change = variance_change(first.variance+k, p.variance);
end
end

function c = variance_change(part, full)
% Relative change of a variance against the full-sample variance
c = abs(part(:)-full(:))./full(:);
c(full(:) == 0 & part(:) == 0) = 0;
end

% ---------------------------------------------------------------------- %
% Stage combine and the outputs

function [combined, campaigns] = combine_stage(sweeps, results, cfg)
% Run combination of every condition and variant. The outer-draw...
    % ...covariance of the sweeps of one campaign comes from their paired...
    % ...draws and enters as shared factors, the posterior part stays...
    % ...within each sweep, k(dm) adds one factor per campaign. The...
    % ...combination is computed from all outer draws and from their first...
    % ...half, across every campaign of the condition, and the difference...
    % ...sets its status. This check drives no further draws
combined = struct('condition_id', {}, 'variant', {}, 'result', {}, ...
    'combination_status', {}, 'reasons', {}, 'change', {}, 'sd', {}, ...
    'half_sd', {}, 'variant_comparison_status', {});
conditions = unique({sweeps.condition_id}, 'stable');
variants = cellstr(cfg.tandem.variants);
campaigns = campaign_factors(sweeps, results, variants, cfg);
for v = 1:numel(variants)
    variant = variants{v};
    blocks = campaigns(strcmp({campaigns.variant}, variant));
    for c = 1:numel(conditions)
        ids = find(strcmp({sweeps.condition_id}, conditions{c}));
        entries = struct('key', {sweeps(ids).key}, ...
            'campaign_id', {sweeps(ids).campaign_id}, 'theta', [], ...
            'within', [], 'half', [], 'status', '', 'grid', '');
        for j = 1:numel(ids)
            r = results{ids(j)}.variants.(variant);
            entries(j).theta = r.fit.theta;
            entries(j).within = r.fit.posterior_covariance;
            if ~isempty(r.half)
                entries(j).half = struct('theta', r.half.theta, ...
                    'within', r.half.theta_posterior);
            end
            entries(j).status = r.convergence.status;
            % A grid check that was switched off is stated in the rows and...
                % ...in the readiness of the validation file
            entries(j).grid = grid_status(r.grid_check);
            if strcmp(entries(j).grid, 'not run'), entries(j).grid = ''; end
        end
        out = condition_combination(entries, blocks, ...
            struct('condition_id', conditions{c}), cfg);
        combined(end+1) = struct('condition_id', conditions{c}, ...
            'variant', variant, 'result', out.result, ...
            'combination_status', out.status, 'reasons', {out.reasons}, ...
            'change', out.change, 'sd', out.sd, 'half_sd', out.half_sd, ...
            'variant_comparison_status', {arrayfun(@(s) ...
            comparison_status(results{s}), ids, 'UniformOutput', false)}); %#ok<AGROW>
    end
end
end

function text = comparison_status(result)
% Status of the variant comparison of one sweep, not run without the...
    % ...paired stage
text = 'not run';
if isfield(result, 'paired') && ~isempty(result.paired)
    text = result.paired.status;
end
end

function campaigns = campaign_factors(sweeps, results, variants, cfg)
% Shared factors of each campaign and variant from the paired outer draws...
    % ...of its sweeps. The stacked parameters and the stacked ridge points...
    % ...of all sweeps of the campaign give one covariance each, factored as...
    % ...U sqrt(L) with the identity as factor covariance, plus the k(dm)...
    % ...factor of the campaign, each with its precision checks
campaigns = [];
names = unique({sweeps.campaign_id}, 'stable');
for v = 1:numel(variants)
    for c = 1:numel(names)
        ids = strcmp({sweeps.campaign_id}, names{c});
        summaries = cellfun(@(r) r.variants.(variants{v}), results(ids), ...
            'UniformOutput', false);
        block = campaign_covariance(campaign_members(sweeps(ids), summaries), ...
            struct('variant', variants{v}, 'campaign_id', names{c}), cfg);
        campaigns = [campaigns, block]; %#ok<AGROW>
    end
end
end

function [t, metadata] = output_table(sweeps, results, combined, campaigns, ...
        routes, cfg)
% Rows of every variant for the private file and the validation rows of...
    % ...the primary variant, with their covariance blocks by row id
primary = cfg.tandem.primary_variant;
labels = calibration_labels(cfg, 'main_inv_tandem');
rows = {};
blocks = struct('tandem_run_key', {}, 'variant', {}, 'row_id', {}, ...
    'validation', {}, 'posterior_covariance_log10', {}, ...
    'outer_covariance_log10', {}, 'k_loading', {}, 'fit', {}, ...
    'campaign_id', {}, 'convergence', {}, 'uncertainty_status', {}, ...
    'combination_status', {}, 'variant_comparison_status', {}, ...
    'sensitivity', {}, 'grid_check', {}, 'diagnostics', {}, 'paired', {}, ...
    'diagnostic_columns', {});
for s = 1:numel(sweeps)
    names = fieldnames(results{s}.variants);
    for v = 1:numel(names)
        r = results{s}.variants.(names{v});
        ids = find(r.use);
        % Three statuses, each named for what it covers. The uncertainty...
            % ...of the ridge points (the sweep and the point covariance of...
            % ...its campaign), the run combination of the condition, and...
            % ...the variant comparison of the sweep
        block = campaigns(strcmp({campaigns.variant}, names{v}) & ...
            strcmp({campaigns.campaign_id}, sweeps(s).campaign_id));
        status = block.primary_status{strcmp(block.sweep_keys, sweeps(s).key)};
        pooled = combined(strcmp({combined.variant}, names{v}) & ...
            strcmp({combined.condition_id}, sweeps(s).condition_id));
        compared = comparison_status(results{s});
        row_id = arrayfun(@(m) sprintf('%s:%s:%03d', sweeps(s).key, ...
            names{v}, m), ids, 'UniformOutput', false);
        paired = [];
        if isfield(results{s}, 'paired'), paired = results{s}.paired; end
        % Unsupported, edge and invalid columns stay as diagnostics only,...
            % ...each with its reason
        other = find(~r.use);
        diagnostic = struct('dm_nm', r.dm_nm(other), ...
            'log10_rho', r.log10_rho(other), 'supported', r.supported(other), ...
            'edge_ok', r.edge_ok(other), 'linear_ok', r.linear_ok(other), ...
            'window_mass_ratio', r.window_mass_ratio(other));
        blocks(end+1) = struct('tandem_run_key', sweeps(s).key, ...
            'variant', names{v}, 'row_id', {row_id}, ...
            'validation', strcmp(names{v}, primary), ...
            'posterior_covariance_log10', r.posterior_covariance(ids, ids), ...
            'outer_covariance_log10', r.outer_covariance(ids, ids), ...
            'k_loading', r.k_loading(ids), 'fit', r.fit, ...
            'campaign_id', sweeps(s).campaign_id, ...
            'convergence', r.convergence, 'uncertainty_status', status, ...
            'combination_status', pooled.combination_status, ...
            'variant_comparison_status', compared, ...
            'sensitivity', r.sensitivity, ...
            'grid_check', r.grid_check, 'diagnostics', r.diagnostics, ...
            'paired', paired, 'diagnostic_columns', diagnostic); %#ok<AGROW>
        n = numel(ids);
        sd_posterior = sqrt(diag(r.posterior_covariance(ids, ids)));
        sd_outer = sqrt(diag(r.outer_covariance(ids, ids))+r.k_loading(ids).^2);
        rows{end+1} = table(repmat({sweeps(s).condition_id}, n, 1), ...
            r.dm_nm(ids), 10.^r.log10_rho(ids), row_id, ...
            repmat({sweeps(s).key}, n, 1), ...
            repmat({sweeps(s).campaign_id}, n, 1), ...
            repmat({sweeps(s).day}, n, 1), repmat(names(v), n, 1), ...
            repmat({'ridge'}, n, 1), NaN(n, 1), 10.^r.log10_rho_raw(ids), ...
            r.k_dm(ids), r.k_in_range(ids), ...
            repmat(r.k_flagged_share, n, 1), repmat({labels.curve}, n, 1), ...
            repmat(double(labels.enabled), n, 1), ...
            repmat({labels.uncertainty_mode}, n, 1), log(10)*sd_posterior, ...
            log(10)*sd_outer, repmat({'A'}, n, 1), ...
            repmat({cfg.charging.model}, n, 1), ...
            repmat({status}, n, 1), ...
            repmat({pooled.combination_status}, n, 1), ...
            repmat({compared}, n, 1), ...
            repmat({grid_status(r.grid_check)}, n, 1), ...
            repmat(results{s}.n_scans, n, 1), ...
            'VariableNames', {'condition_id', 'mobility_mode_nm', ...
            'effective_density_kg_m3', 'row_id', 'tandem_run_key', ...
            'campaign_id', 'day', 'variant', 'point_kind', ...
            'aac_setpoint_nm', 'rho_raw_kg_m3', 'k_dm', 'k_in_range', ...
            'k_flagged_share', 'k_curve', 'k_enabled_1', ...
            'k_uncertainty_mode', 'u_rel_posterior', 'u_rel_outer_and_k', ...
            'route', 'charge_model', 'uncertainty_status', ...
            'combination_status', 'variant_comparison_status', ...
            'grid_check', 'n_scans'}); %#ok<AGROW>
    end
end
t = vertcat(rows{:});
metadata = struct('primary_variant', primary, 'blocks', blocks, ...
    'campaign_factors', campaigns, 'combined', combined, 'routes', routes, ...
    'factor_covariance', ['parameter_omega and point_omega of each ' ...
    'campaign block, indexed by its factor identifiers'], ...
    'rng_seed', cfg.rng_seed, 'units', ['log10 rho (kg/m3) with dm in ' ...
    'nm, u_rel as relative standard deviations'], ...
    'not_recorded', {{'commit id', 'peak memory per stage'}});
end

function record = run_record(procedure, sweeps, opts, projection, timing, wall)
% Digests of code, procedure and inputs, seeds and times of the run
memory_mb = NaN;
try
    m = memory;
    memory_mb = m.MaxPossibleArrayBytes/2^20;
catch
end
gate = opts.GateRecord;
record = struct('format_version', 1, ...
    'created_utc', char(datetime('now', 'TimeZone', 'UTC', ...
    'Format', 'yyyy-MM-dd''T''HH:mm:ss''Z''')), ...
    'procedure_file', procedure.file, 'procedure_sha256', procedure.sha256, ...
    'dependency_digest', procedure.dependency_digest, ...
    'configuration_digest', procedure.configuration_digest, ...
    'input_digest', input_digest(sweeps), 'synthetic', opts.Synthetic.given, ...
    'rng_seed', procedure.cfg.rng_seed, 'matlab_version', version, ...
    'stages', timing, 'wall_time_s', wall, ...
    'memory_available_mb', memory_mb, ...
    'certified_differences', projection.differences, ...
    'needs_separate_validation', projection.needs_separate_validation, ...
    'gate_record', gate.record, 'gate_record_file', gate.file, ...
    'gate_record_sha256', gate.sha256, 'gate_record_id', gate.id, ...
    'calibration_transfer', calibration_transfer(procedure.cfg));
end

function text = calibration_transfer(cfg)
% Calibration-transfer limit of the results, empty without the calibration...
    % ...factor. k(dm) is applied unchanged to the diameters of this...
    % ...package, see config/main_inv/DEFAULTS.md, section 6
text = '';
if ~cfg.calibration.k_dm.enabled, return; end
[~, ~, ~, ~, factor] = INV.CALIB_K(100e-9, cfg);
text = sprintf(['Calibration transfer, curve %s, source %s. k(dm) is applied ' ...
    'unchanged, a conditional assumption. Its size is unresolved and is ' ...
    'not shown to be covered by the calibration uncertainty. It is ' ...
    'shared by every result of this calibration.'], ...
    factor.curve, char(factor.source_id));
end

function digest = input_digest(sweeps)
% Digest of the resolved inputs, numerical scan configurations included,...
    % ...with local paths reduced to their file names
digest = INV.RELEASE_GATE('hash', sanitized(sweeps));
end

function value = sanitized(value)
% Copy of a value with path text reduced to the file name, function...
    % ...handles to their text and grids to their nodes and cells
if isstruct(value)
    for k = 1:numel(value)
        for name = fieldnames(value)'
            value(k).(name{1}) = sanitized(value(k).(name{1}));
        end
    end
elseif iscell(value)
    for k = 1:numel(value), value{k} = sanitized(value{k}); end
elseif isstring(value)
    value = sanitized(char(value));
elseif ischar(value)
    if any(value == '/' | value == '\')
        [~, name, ext] = fileparts(strrep(value, '\', '/'));
        value = [name ext];
    end
elseif isa(value, 'function_handle')
    value = func2str(value);
elseif isa(value, 'INV.Grid')
    value = struct('nodes', {value.nodes}, 'elements', value.elements);
elseif ~(isnumeric(value) || islogical(value))
    value = class(value);
end
end

function out = release_check(procedure, record, projection, opts)
% Release decision from the plain procedure configuration
gate = INV.DIAGNOSE('release', record, procedure.cfg);
reasons = gate.reasons;
if opts.Synthetic.given
    reasons{end+1} = 'synthetic input';
end
if projection.needs_separate_validation
    reasons{end+1} = ['campaign data changes certified sections (' ...
        strjoin(unique({projection.differences.section}), ', ') ...
        '), separate validation needed'];
end
out = struct('releasable', gate.releasable && isempty(reasons), ...
    'reasons', {reasons}, 'gate', gate, ...
    'procedure_file', procedure.file, 'procedure_sha256', procedure.sha256, ...
    'configuration_digest', procedure.configuration_digest, ...
    'gate_record_id', record.gate_record_id);
end

function write_outputs(folder, effective_density_data, metadata, record, cfg)
% Validation file, private file, CSV twin and the run record
validation = effective_density_data;
private_meta = metadata;
% The 1D checks stay in the private file
metadata.checks = [];
if ~isempty(validation)
    keep = strcmp(validation.variant, cfg.tandem.primary_variant);
    if ~isempty(cfg.outputs.validation_conditions)
        keep = keep & ismember(validation.condition_id, ...
            cellstr(cfg.outputs.validation_conditions));
    end
    % Rows of a grid whose check failed or had no supported comparison are...
        % ...withheld. They stay in the private file with their grid_check...
        % ...value, since their intervals hold no term for the grid
    withheld = keep & ismember(validation.grid_check, ...
        {'failed', 'unsupported comparison'});
    metadata.readiness = validation_readiness(validation(keep, :), withheld(keep));
    private_meta.readiness = metadata.readiness;
    validation = validation(keep & ~withheld, :);
    % Covariance blocks of the validation rows only, matched by row id
    metadata.blocks = metadata.blocks([metadata.blocks.validation]);
    for b = 1:numel(metadata.blocks)
        [hit, ids] = ismember(metadata.blocks(b).row_id, validation.row_id);
        metadata.blocks(b).row_id = metadata.blocks(b).row_id(hit);
        metadata.blocks(b).posterior_covariance_log10 = ...
            metadata.blocks(b).posterior_covariance_log10(hit, hit);
        metadata.blocks(b).outer_covariance_log10 = ...
            metadata.blocks(b).outer_covariance_log10(hit, hit);
        metadata.blocks(b).k_loading = metadata.blocks(b).k_loading(hit);
        metadata.blocks(b).validation_rows = ids(hit);
    end
    metadata.blocks = metadata.blocks(arrayfun(@(b) ~isempty(b.row_id), ...
        metadata.blocks));
    % Campaign point covariance of the validation rows only, by row id
    factors = metadata.campaign_factors;
    factors = factors(strcmp({factors.variant}, cfg.tandem.primary_variant));
    for b = 1:numel(factors)
        hit = ismember(factors(b).point_row_ids, validation.row_id);
        factors(b).point_row_ids = factors(b).point_row_ids(hit);
        factors(b).point_covariance = factors(b).point_covariance(hit, hit);
        factors(b).point_loadings = factors(b).point_loadings(hit, :);
    end
    metadata.campaign_factors = factors;
end
file = fullfile(folder, 'inv_tandem_effective_density.mat');
save_pair(file, validation, metadata);
private = cfg.outputs.private_file;
if isempty(private), private = 'inv_tandem_private.mat'; end
save_pair(fullfile(folder, private), effective_density_data, private_meta);
if ~isempty(effective_density_data)
    writetable(effective_density_data, fullfile(folder, ...
        'inv_tandem_private.csv'));
end
text = jsonencode(rmfield(record, 'gate_record'), 'PrettyPrint', true);
fid = fopen(fullfile(folder, 'run_record.json'), 'w');
fwrite(fid, text, 'char');
fclose(fid);
end

function readiness = validation_readiness(rows, withheld)
% Readiness of the validation file with the reasons a reader must check....
    % ...It is false when a row was withheld, when the grid check of a row...
    % ...was not run, or when the uncertainty of a kept row is incomplete,...
    % ...and it names the sweeps without a source trend and those with an...
    % ...unresolved lambda evidence
reasons = {};
if any(withheld)
    reasons{end+1} = sprintf(['%d rows withheld, the grid check of %s ' ...
        'did not pass'], nnz(withheld), strjoin(unique( ...
        rows.tandem_run_key(withheld), 'stable')', ', '));
end
kept = rows(~withheld, :);
unchecked = strcmp(kept.grid_check, 'not run');
if any(unchecked)
    reasons{end+1} = sprintf('the grid check of %s was not run', ...
        strjoin(unique(kept.tandem_run_key(unchecked), 'stable')', ', '));
end
open = ~strcmp(kept.uncertainty_status, 'converged');
if any(open)
    reasons{end+1} = sprintf('the uncertainty of %s is incomplete', ...
        strjoin(unique(kept.tandem_run_key(open), 'stable')', ', '));
end
% A sweep without a source trend is named apart, its drift is not drawn
trendless = contains(kept.uncertainty_status, no_trend_reason());
if any(trendless)
    reasons{end+1} = sprintf('the source trend of %s is unknown', ...
        strjoin(unique(kept.tandem_run_key(trendless), 'stable')', ', '));
end
% So is a sweep whose lambda evidence was not integrated to its tolerance
unresolved = contains(kept.uncertainty_status, unresolved_lambda_reason());
if any(unresolved)
    reasons{end+1} = sprintf('the lambda evidence of %s is unresolved', ...
        strjoin(unique(kept.tandem_run_key(unresolved), 'stable')', ', '));
end
if isempty(kept)
    reasons{end+1} = 'no validation row';
end
readiness = struct('ready', isempty(reasons), 'reasons', {reasons}, ...
    'withheld_row_ids', {rows.row_id(withheld)}, ...
    'withheld_run_keys', {unique(rows.tandem_run_key(withheld), 'stable')});
end

function save_pair(file, effective_density_data, metadata)
% Saving one table with its metadata
save(file, 'effective_density_data', 'metadata', '-v7.3');
end

function write_checkpoint(folder, key, stage, res, cfg, digest)
% Checkpoint of one sweep and stage bound to the digests of the run, written...
    % ...under a temporary name and moved into place
if ~cfg.run.checkpoint, return; end
target = fullfile(folder, 'checkpoints');
if ~isfolder(target), mkdir(target); end
file = checkpoint_file(folder, key, stage);
binding = struct('key', key, 'stage', stage, 'digest', digest);
temporary = [file '.partial'];
save(temporary, 'res', 'binding', '-v7.3');
movefile(temporary, file, 'f');
end

function res = read_checkpoint(folder, key, stage, digest)
% Checkpoint of one sweep and stage, empty when absent. A checkpoint of...
    % ...other code, procedure, inputs, stage or draw plan stops the run
res = [];
file = checkpoint_file(folder, key, stage);
if ~isfile(file), return; end
data = load(file, 'res', 'binding');
if ~isfield(data, 'binding') || ~strcmp(data.binding.key, key) || ...
        ~strcmp(data.binding.stage, stage) || ...
        ~strcmp(data.binding.digest, digest)
    fail('Checkpoint', ['The checkpoint of ' key ' belongs to other code, ' ...
        'inputs or settings.']);
end
res = data.res;
end

function file = checkpoint_file(folder, key, stage)
% Collision-resistant checkpoint name from the digest of the key and stage
name = INV.RELEASE_GATE('hash', {key, stage});
file = fullfile(folder, 'checkpoints', [name(1:32) '_' stage '.mat']);
end

function digests = checkpoint_digests(procedure, sweeps, cfg, opts)
% Digest binding every sweep checkpoint to the dependency digest, the...
    % ...procedure, the resolved inputs of all sweeps and the draw plan
plan = struct('rng_seed', cfg.rng_seed, 'draws', cfg.uncertainty.kernel_draws, ...
    'terms', sanitized(cfg.uncertainty.kernel_term_ranges), ...
    'model', sanitized(opts.Synthetic.variance_model));
% Trend donors of every campaign of the run, which may come from sweeps...
    % ...that RunKeys leaves out
donors = cellfun(@(id) trend_donors(opts.Synthetic.sweeps, id), ...
    unique({sweeps.campaign_id}, 'stable'), 'UniformOutput', false);
% The 2D stages read the route A scans only, so exports, reduction models...
    % ...and fallback scans stay out of this digest
for s = 1:numel(sweeps)
    sweeps(s).scans = rmfield(sweeps(s).scans, intersect(fieldnames( ...
        sweeps(s).scans), {'export', 'reduction_model'}));
end
sweeps = rmfield(sweeps, intersect(fieldnames(sweeps), {'fallback'}));
common = INV.RELEASE_GATE('hash', {procedure.dependency_digest, ...
    procedure.configuration_digest, procedure.sha256, ...
    input_digest(sweeps), plan, sanitized(donors)});
digests = cellfun(@(key) INV.RELEASE_GATE('hash', {common, key}), ...
    {sweeps.key}, 'UniformOutput', false);
end

function fail(reason, message)
error(['sootMosaic:main_inv_tandem:' reason], '%s', message);
end
