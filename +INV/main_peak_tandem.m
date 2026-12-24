function result = main_peak_tandem(config_path, opts)
% "main_peak_tandem" gives one effective density per tandem scan from its peak.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     config_path: Procedure configuration file, or empty for the...
%         ...environment selector and the local file beside the example
%     opts: Optional structure with the fields
%     RunKeys: Sweep keys to process, empty for every sweep
%     OutputDir: Output folder, outputs.root of the configuration by default
%     Mass: Optional logical, writing full-curve scan masses and medians...
%         ...to inv_peak_mass.mat for main_total_mass. The campaign table is...
%         ...then read with the export of an incomplete record (route B)...
%         ...where inputs.exports_dir is set, and that scan has no peak....
%         ...That export is read for its masses alone, so under soot_fit...
%         ...it needs no software efficiency array, see campaign_steps
%     Sweeps: Sweeps in the contract of main_inv_tandem (key, condition_id,...
%         ...campaign_id, day, use and scans with scan_key, step_key,...
%         ...step_order, setpoint_nm, disposition, route, observation, config,...
%         ...exclusion and flags), which replace the campaign table....
%         ...Every supplied scan retains its row and setpoint
% Outputs:
%     result: Structure with rows, the scan and setpoint rows of every sweep...
%         ...as one table, every logged scan of a campaign table included,...
%         ...fits, the power laws as...
%         ...one table, doubtful, the scans with a quality flag and its...
%         ...reasons, record, the run record, files,...
%         ...the names of the files written, and output_dir. Each sweep writes...
%         ...<day>_<sweep name>_peak.csv, the run writes inv_peak_fits.csv,...
%         ...inv_peak_doubtful.csv and inv_peak_run.json. diagnostics, the...
%         ...diagnostic table and the run record carry fixed data failure...
%         ...reasons. Configuration and calculation errors stop the run
% ----------------------------------------------------------------------- %
% Method: Every scan is one lognormal population in mobility diameter, its...
%     ...count median taken as the mobility diameter of the setpoint,...
%     ...Kiasadegh et al. (2026, Sec. 3.3 and Eqs. 29 to 31). The counts of...
%     ...the ramp are fitted through all charges together, with the charge...
%     ...fractions, transfer function, losses and counting efficiency of the...
%     ...inversion kernel, Sipkens et al. (2020, part I, Eqs. 23 and 28), as in...
%     ...PEAK_FIT without the scan mixing and the impactor. Density and mass...
%     ...from both slip corrections, Tavakoli and Olfert (2014, Eqs. 3 to 5 and...
%     ...7). k(dm), Kiasadegh et al. (2026, Eqs. 33 and 34). Poisson fit with...
%     ...the dispersion scaling of McCullagh and Nelder (1989, Sec. 12.3)....
%     ...Power law, Olfert and Rogak (2019). The uncertainty of the charge...
%     ...fractions is not included. Two populations are fitted beside the...
%     ...one and compared by the Bayesian information criterion (Schwarz...
%     ...1978, Keribin 2000). With tandem.peak_curve smooth the size is the...
%     ...highest point of a smooth curve through the counts, Sapkota et al....
%     ...(2026, Supplement S3), see PEAK_CURVE, the sizes of a setpoint have...
%     ...the limits of smooth_size, no lognormal population is fitted, and...
%     ...the power laws are unweighted lines through every setpoint with a...
%     ...size, with the cluster interval of Liang and Zeger (1986) over the...
%     ...sweeps....
%     ...Rules and stand-ins are described in...
%     ...config/main_inv/DEFAULTS.md, section 18.

if nargin < 1, config_path = ''; end
if nargin < 2 || isempty(opts), opts = struct(); end
opts = read_options(opts);
config_path = procedure_path(config_path);
cfg = UTILS.LOAD_MAIN_INV_CONFIG(config_path);
labels = calibration_labels(cfg, 'main_peak_tandem', config_path, [18, 18]);
input = [];
diagnostics = struct('stage', {}, 'scan_key', {}, 'reason', {}, 'message', {});
if isempty(opts.Sweeps)
    reader = struct('trend', false, 'excluded', 'keep', 'fallback', false);
    if is_smooth(cfg) || opts.Mass, reader.failed = 'keep'; end
    % The masses take the export of an incomplete record where the...
        % ...procedure names the folder of the exports
    reader.fallback = opts.Mass && isfield(cfg.inputs, 'exports_dir') && ...
        ~isempty(cfg.inputs.exports_dir);
    reader.masses = reader.fallback;
    [sweeps, input, diagnostics] = campaign_steps(config_path, cfg, [], reader);
else
    sweeps = opts.Sweeps;
end
if ~isempty(opts.RunKeys)
    if any(~ismember(opts.RunKeys, {sweeps.key}))
        fail('RunKeys', 'A sweep key of RunKeys is not in the input.');
    end
    sweeps = sweeps(ismember({sweeps.key}, opts.RunKeys));
end
folder = opts.OutputDir;
if isempty(folder), folder = cfg.outputs.root; end
if isempty(folder), fail('Output', 'Set outputs.root or opts.OutputDir.'); end
if ~isfolder(folder), mkdir(folder); end
% The cells reach past the diameter range of the charge fractions, whose...
    % ...extension is the one of section 3 of the defaults
state = warning('off', 'sootMosaic:CHARGE_FRAC:OutsideRange');
restore = onCleanup(@() warning(state));
% Scan rows, setpoint rows and power laws of every sweep
tables = cell(numel(sweeps), 1);
fits = cell(numel(sweeps), 1);
files = {};
mass_sweeps = struct([]);
if opts.Mass
    for s = 1:numel(sweeps)
        mass_rows = struct([]);
        for j = 1:numel(sweeps(s).scans)
            scan = sweeps(s).scans(j);
            row = INV.MASS(scan, [], struct('form', 'tandem'), cfg);
            row.step_key = scan.step_key;
            mass_rows = [mass_rows; row]; %#ok<AGROW>
        end
        one = struct('key', sweeps(s).key, ...
            'condition_id', sweeps(s).condition_id, ...
            'campaign_id', sweeps(s).campaign_id, 'day', sweeps(s).day, ...
            'scans', mass_rows);
        mass_sweeps = [mass_sweeps; one]; %#ok<AGROW>
    end
end
for s = 1:numel(sweeps)
    [scan_rows, peaks, larger] = scan_table(sweeps(s), cfg);
    if ~isempty(peaks), diagnostics = [diagnostics, peaks.diagnostic]; end
    [point_rows, points] = setpoint_table(scan_rows, peaks, cfg);
    [~, larger_points] = setpoint_table(scan_rows, larger, cfg);
    listed = [scan_rows(:); point_rows(:)];
    if isempty(listed)
        tables{s} = empty_rows(sweeps(s), cfg);
    else
        tables{s} = struct2table(listed, 'AsArray', true);
    end
    tables{s} = labelled(tables{s}, labels, 'flags');
    if ~is_smooth(cfg)
        fits{s} = labelled(fit_table(sweeps(s), points, larger_points, cfg), labels, '');
    end
    files{end+1} = [sweep_stem(sweeps(s)) '_peak.csv']; %#ok<AGROW>
    writetable(tables{s}, fullfile(folder, files{end}));
end
rows = vertcat(tables{:});
fit_rows = vertcat(fits{:});
if is_smooth(cfg), fit_rows = labelled(line_table(rows, cfg), labels, ''); end
writetable(fit_rows, fullfile(folder, 'inv_peak_fits.csv'));
doubtful = labelled(doubtful_table(rows, cfg), labels, '');
writetable(doubtful, fullfile(folder, 'inv_peak_doubtful.csv'));
record = run_record(cfg, input, rows, sweeps, labels);
record.diagnostics = rmfield(diagnostics, 'message');
if ~isempty(diagnostics)
    files{end+1} = 'inv_peak_diagnostics.csv';
    writetable(struct2table(record.diagnostics), fullfile(folder, files{end}));
end
fid = fopen(fullfile(folder, 'inv_peak_run.json'), 'w');
fwrite(fid, jsonencode(record, 'PrettyPrint', true), 'char');
fclose(fid);
files = [files, {'inv_peak_fits.csv', 'inv_peak_doubtful.csv', 'inv_peak_run.json'}];
result = struct('rows', rows, 'fits', fit_rows, 'doubtful', doubtful, 'record', record, ...
    'files', {files}, 'output_dir', folder, 'diagnostics', diagnostics);
if opts.Mass
    result.mass_sweeps = mass_sweeps;
    save(fullfile(folder, 'inv_peak_mass.mat'), 'mass_sweeps');
    result.files{end+1} = 'inv_peak_mass.mat';
end
end

% ---------------------------------------------------------------------- %
% Options and files

function opts = read_options(opts)
% Driver options with their defaults
defaults = struct('RunKeys', {{}}, 'OutputDir', '', 'Sweeps', [], 'Mass', false);
if ~isstruct(opts) || ~isscalar(opts) || ...
        any(~ismember(fieldnames(opts), fieldnames(defaults)))
    fail('Options', 'Use a scalar options structure with known fields.');
end
for key = fieldnames(defaults)'
    if ~isfield(opts, key{1}), opts.(key{1}) = defaults.(key{1}); end
end
if ~islogical(opts.Mass) || ~isscalar(opts.Mass)
    fail('Options', 'Mass must be a logical scalar.');
end
if isempty(opts.RunKeys), opts.RunKeys = {}; else, opts.RunKeys = cellstr(opts.RunKeys); end
end

function t = labelled(t, labels, before)
% Table with the curve of k(dm), its switch and the form of its uncertainty...
    % ...in every row, before the named column or at the end
n = height(t);
values = {repmat({labels.curve}, n, 1), repmat(double(labels.enabled), n, 1), ...
    repmat({labels.uncertainty_mode}, n, 1)};
names = {'k_curve', 'k_enabled_1', 'k_uncertainty_mode'};
if isempty(before)
    t = addvars(t, values{:}, 'NewVariableNames', names);
else
    t = addvars(t, values{:}, 'Before', before, 'NewVariableNames', names);
end
end

function path = procedure_path(path)
% Procedure file, by default the environment selector or the local file...
    % ...beside the example
if ~isempty(path), return; end
path = getenv('SOOTMOSAIC_MAIN_INV_CONFIG');
if ~isempty(path), return; end
folder = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'config', 'main_inv');
path = fullfile(folder, 'main_inv_config.local.json');
if ~isfile(path), path = fullfile(folder, 'main_inv_config.example.json'); end
end

function stem = sweep_stem(sweep)
% File stem of a sweep, its day and its key without a leading date, in...
    % ...lower case
name = regexprep(sweep.key, '^\d{1,2}[A-Za-z]{3}\d{2}_', '');
stem = regexprep(lower([sweep.day '_' name]), '[^a-z0-9_-]', '_');
end

% ---------------------------------------------------------------------- %
% Scans

function [rows, peaks, larger] = scan_table(sweep, cfg)
% One row per scan and its peak, in the order of the sweep, and the peak with...
    % ...the values of the population of larger number where two are...
    % ...supported. Every scan with...
    % ...a record has a row, and a scan excluded in the campaign table...
    % ...carries that note. A scan without a complete record has a row with...
    % ...the flag no_record
rows = struct([]);
peaks = struct([]);
larger = struct([]);
z = sqrt(2)*erfinv(cfg.averaging.interval_level);
for j = 1:numel(sweep.scans)
    scan = sweep.scans(j);
    if strcmp(scan.route, 'A')
        p = peak_scan(scan, cfg);
    else
        p = empty_peak();
        p.flags = {'no_record'};
    end
    if is_smooth(cfg) && strcmp(scan.route, 'A') && isempty(p.smooth)
        p.ok = false;
        p.flags{end+1} = 'scan_failed';
        p.note = strtrim([p.note ' smooth_missing']);
    end
    given = reshape(cellstr(get_field(scan, 'flags', {})), 1, []);
    bracket = given(startsWith(given, 'bracket_failed '));
    if ~isempty(bracket)
        p.flags{end+1} = 'bracket_failed';
        reasons = {'bracket_mismatch', 'database_unreadable', 'record_missing', ...
            'scan_unreadable'};
        flags = cellfun(@(r) ['bracket_failed ' r], reasons, 'UniformOutput', false);
        reasons = reasons(ismember(flags, bracket));
        if isempty(reasons), reasons = {'bracket_mismatch'}; end
        p.note = strtrim(strjoin([{p.note}, reasons], ' '));
    end
    if contains(char(get_field(scan, 'exclusion', '')), 'link_unresolved')
        p.note = strtrim([p.note ' link_unresolved']);
    end
    peaks = [peaks, p]; %#ok<AGROW>
    if ~isempty(p.larger), p = p.larger; end
    larger = [larger, p]; %#ok<AGROW>
    p = peaks(end);
    rows = [rows; scan_row(sweep, scan, p, z, cfg)]; %#ok<AGROW>
end
end

function yes = is_smooth(cfg)
% True where the size is the highest point of a smooth curve
yes = strcmp(cfg.tandem.peak_curve, 'smooth');
end

function p = peak_scan(scan, cfg)
% Peak of one scan, its diameter, density and uncertainty. Rows are the...
    % ...ramp bins in groups of tandem.row_group_bins, at the volume-weighted...
    % ...mean of ln V, all of them fitted. The particles of the setpoint are...
    % ...one lognormal population in mobility diameter, seen through the...
    % ...charge fractions, transfer function, losses and counting efficiency...
    % ...of the inversion kernel at every charge (row_response). The cells x...
    % ...in ln(dm/nm) start one transfer half width, beta, below the smallest...
    % ...diameter of the ramp and cover the ramp and every larger diameter...
    % ...down to the lowest density of the grid (grid.rho_bounds_kg_m3). Their...
    % ...step is a quarter of beta, at most half the smallest width...
    % ...peak_fit.first_width_min. The median is searched over the density...
    % ...range of the grid, up to the diameter that appears with two charges...
    % ...at the end of the ramp. A scan...
    % ...without ramp bins or counts, or whose fit is refused, is...
    % ...not_converged. A fit whose standard error of ln dm exceeds the...
    % ...distance ln(d/d2) to the position of the same...
    % ...particles with two charges leaves open which charge the counts...
    % ...carry, the scan is flat_fit with no value. Scans with few counts and...
    % ...large peaks are flagged and keep their values
if is_smooth(cfg), p = kept_peak(scan, cfg); return; end
p = empty_peak();
o = scan.observation;
c = scan.config;
if isempty(o) || isempty(c)
    p.flags = {'no_record'};
    return
end
s = c.si.scan;
keep = true(numel(o.values), 1);
if isfield(o, 'outside_ramp'), keep = ~o.outside_ramp(:); end
at = find(keep);
if isempty(at), p.flags = {'not_converged'}; return; end
group = ceil((1:numel(at))'/cfg.tandem.row_group_bins);
counts = o.values(:);
volume = o.sample_volume_cm3(:);
n = accumarray(group, counts(at));
vol = accumarray(group, volume(at));
lnv = log(o.voltage_v(:));
v = exp(accumarray(group, volume(at).*lnv(at))./vol);
limit = flag_limits();
p.counts = sum(n);
if p.counts < limit.counts, p.flags = {'weak_scan'}; end
[~, info] = INV.TFER_DMA(1e-8, v, 1, c, false);
z = info.zstar_m2_v_s(:);
at_state = {s.dma_temperature_deg_c, s.dma_pressure_kpa, c};
ramp = log(1e9*INV.DM_FROM_Z([max(z), min(z)], 1, at_state{:}));
top = log(1e9*INV.DM_FROM_Z(min(z), 2, at_state{:}));
least = cfg.peak_fit.first_width_min;
% Diameters up to 10 um, which only encloses the density range
x = (ramp(1)-info.beta:min(info.beta/4, least/2):log(1e4))';
rho = INV.RHO_EFF(scan.setpoint_nm*1e-9, 1e-9*exp(x), ...
    s.aac_temperature_deg_c, s.aac_pressure_kpa, c);
bounds = cfg.grid.rho_bounds_kg_m3;
inside = x(rho >= bounds(1) & rho <= bounds(2) & x <= top);
x = x(rho >= bounds(1) | x <= ramp(2)+info.beta);
if isempty(inside), p.flags{end+1} = 'not_converged'; return; end
rows = struct('x', x, 'n', n, 'vol', vol, 'least', least, ...
    'limits', [inside(1), inside(end)], 'k', row_response(x, v, vol, c));
fit = population_fit(rows);
if ~fit.ok, p.flags{end+1} = 'not_converged'; return; end
dm = 1e-9*exp(fit.mu);
var_fit = fit.var_mu*max(1, fit.dispersion);
[mu, ~, cc, gas] = INV.GAS(s.dma_temperature_deg_c, s.dma_pressure_kpa, dm, c);
d2 = INV.DM_FROM_Z(2*gas.constants.e_c*cc/(3*pi*mu*dm), 1, at_state{:});
if ~(sqrt(var_fit) <= log(dm/d2))
    p.flags{end+1} = 'flat_fit';
    return
end
% A median off the ramp, or a median or width at a limit of the search...
    % ...(within 1e-6, far above the tolerance of the search)
if fit.mu < ramp(1) || fit.mu > ramp(2) || ...
        any(abs(fit.mu-rows.limits) < 1e-6) || fit.q(2) < log(least)+1e-6
    p.flags{end+1} = 'clipped';
end
level = cfg.averaging.interval_level;
if fit.dof > 0 && fit.deviance > 2*gammaincinv(level, fit.dof/2)
    p.flags{end+1} = 'dispersion';
end
if 1e9*dm > limit.dm_nm, p.flags{end+1} = 'large_peak'; end
p.dm_ls_nm = exp(unweighted_peak(rows, fit));
p = peak_values(p, fit, dm, var_fit, scan, cfg);
% Change of ln rho with the delay, from the ramp rate
p = delay_response(p, o, c, at, group, dm);
if p.dm_nm < counter_join_nm(cfg, scan), p.flags{end+1} = 'below_counter_plateau'; end
p = population_values(p, two_population_fit(rows, fit), scan, cfg);
end

function p = kept_peak(scan, cfg)
% Peak of one scan from its smooth curve with a fixed reason for a failure....
    % ...A record the campaign table calls incomplete is no failure. It...
    % ...keeps its counts and the flag record_incomplete and gives no curve
given = cellstr(get_field(scan, 'flags', {}));
reasons = {'scan_unreadable', 'database_unreadable', 'record_missing', ...
    'record_invalid', 'record_incomplete'};
note = strjoin(reasons(ismember(reasons, given)), ' ');
if isempty(note), note = 'smooth_missing'; end
diagnostic = struct('stage', {}, 'scan_key', {}, 'reason', {}, 'message', {});
if isempty(scan.config) && strcmp(note, 'record_incomplete')
    p = empty_peak();
    p.smooth = smooth_scan();
    p.smooth.flag = '';
    if isstruct(scan.observation) && isfield(scan.observation, 'values')
        p.smooth.record_counts = sum(scan.observation.values);
    end
    p.flags = {'record_incomplete'};
    p.note = note;
    return
end
if ~isempty(scan.observation) && ~isempty(scan.config)
    try
        p = smooth_peak(scan, cfg);
        return
    catch err
        diagnostic = failure_detail(err, 'smooth', scan.scan_key);
        note = diagnostic.reason;
    end
end
p = empty_peak();
p.smooth = smooth_scan();
if isstruct(scan.observation) && isfield(scan.observation, 'values')
    p.smooth.record_counts = sum(scan.observation.values);
end
p.flags = {p.smooth.flag};
p.note = note;
p.diagnostic = diagnostic;
end

function p = smooth_peak(scan, cfg)
% Peak of one scan at the highest point of its smooth curve (smooth_scan)....
    % ...Width, number, dispersion and the interval belong to the lognormal...
    % ...population and stay empty. A highest point that is no peak leaves...
    % ...the scan without a value, with its reason as the flag
p = empty_peak();
o = scan.observation;
c = scan.config;
s = c.si.scan;
p.smooth = smooth_scan(o, c);
p.smooth.rows = [];
p.counts = p.smooth.counts;
limit = flag_limits();
if p.counts < limit.counts, p.flags = {'weak_scan'}; end
if ~isempty(p.smooth.flag), p.flags{end+1} = p.smooth.flag; return; end
dm = 1e-9*p.smooth.size_nm;
if 1e9*dm > limit.dm_nm, p.flags{end+1} = 'large_peak'; end
none = struct('sigma', NaN, 'number', NaN, 'dispersion', NaN);
p = peak_values(p, none, dm, NaN, scan, cfg);
% Density after k(dm) at any diameter (m), for the limits of the setpoint
p.density = @(d) INV.RHO_EFF(scan.setpoint_nm*1e-9, d, s.aac_temperature_deg_c, ...
    s.aac_pressure_kpa, c)./INV.CALIB_K(d, cfg);
% The delay response takes the rows of the population fit
at = find(~o.outside_ramp(:));
group = ceil((1:numel(at))'/cfg.tandem.row_group_bins);
p = delay_response(p, o, c, at, group, dm);
if p.dm_nm < counter_join_nm(cfg, scan), p.flags{end+1} = 'below_counter_plateau'; end
end

function limit = flag_limits()
% Counts on the ramp below which a scan is weak_scan and diameter (nm) above...
    % ...which it is large_peak, reasons in config/main_inv/DEFAULTS.md,...
    % ...section 18
limit = struct('counts', 500, 'dm_nm', 900);
end

function p = peak_values(p, fit, dm, var_fit, scan, cfg)
% Diameter, density, mass and k(dm) at the fitted median dm (m) and their...
    % ...variances, var_fit of ln dm from the fit
c = scan.config;
s = c.si.scan;
da = scan.setpoint_nm*1e-9;
p.dm_nm = 1e9*dm;
p.gsd = exp(fit.sigma);
p.number_cm3 = fit.number;
p.dispersion = fit.dispersion;
p.var_lndm = var_fit;
p.rho_raw = INV.RHO_EFF(da, dm, s.aac_temperature_deg_c, s.aac_pressure_kpa, c);
% The uncertainty of k(dm) stands in columns of its own (scan_factor) and...
    % ...does not enter the intervals, the run record states it
[p.k, ~, in_range] = INV.CALIB_K(dm, cfg);
p.rho = p.rho_raw/p.k;
p.mass_fg = 1e18*pi/6*p.rho_raw*dm^3;
% Slopes of ln rho in ln dm, before and after k(dm), by central difference...
    % ...as the 1D checks take them (step 1e-4 in ln dm)
step = 1e-4;
dd = dm*exp(step*[-1, 1]);
lr = log(INV.RHO_EFF(da, dd, s.aac_temperature_deg_c, s.aac_pressure_kpa, c));
lk = log(INV.CALIB_K(dd, cfg));
p.slope_raw = diff(lr)/(2*step);
p.slope_k = diff(lr-lk)/(2*step);
p.delay_s = get_field(scan.observation, 'delay_s', NaN);
sp = get_field(scan.observation, 'split_flow', struct());
p.tube_length_cm = 100*(get_field(sp, 'classifier_tee_m', NaN)+ ...
    get_field(sp, 'tee_counter_m', NaN));
if ~in_range, p.flags{end+1} = 'k_out_of_range'; end
p.ok = true;
end

function names = population_columns()
% Columns of the comparison of one and two populations, a the population of...
    % ...larger number and b the other
names = {'populations_1', 'two_gain_1', 'two_dispersion_1', 'dm_a_nm', ...
    'gsd_a_1', 'share_a_1', 'rho_raw_a_kg_m3', 'rho_a_kg_m3', 'dm_b_nm', ...
    'gsd_b_1', 'share_b_1', 'rho_raw_b_kg_m3', 'rho_b_kg_m3', ...
    'charge_position_e', 'charge_error_ratio_1'};
end

function p = population_values(p, two, scan, cfg)
% Values of both populations of a scan where two are supported, two.gain > 0,...
    % ...and the peak p.larger with the diameter and density of the one of...
    % ...larger number. Its flags are those of the one-population fit
p.populations.populations_1 = 1;
p.populations.two_gain_1 = two.gain;
p.populations.two_dispersion_1 = two.dispersion;
if ~(two.gain > 0), return; end
p.populations.populations_1 = 2;
for k = [2, 1]
    part = struct('sigma', two.sigma(k), 'number', two.number*two.share(k), ...
        'dispersion', two.dispersion);
    v = peak_values(p, part, 1e-9*exp(two.mu(k)), ...
        two.var_mu(k)*max(1, two.dispersion), scan, cfg);
    v.flags = p.flags;
    name = char('a'+k-1);
    p.populations.(['dm_' name '_nm']) = v.dm_nm;
    p.populations.(['gsd_' name '_1']) = v.gsd;
    p.populations.(['share_' name '_1']) = two.share(k);
    p.populations.(['rho_raw_' name '_kg_m3']) = v.rho_raw;
    p.populations.(['rho_' name '_kg_m3']) = v.rho;
end
[p.populations.charge_position_e, p.populations.charge_error_ratio_1] = ...
    charge_position(two, scan.config);
p.larger = v;
end

function [q, ratio] = charge_position(two, c)
% Charge q at which the larger particles of two populations appear within...
    % ...one width of their own around the smaller ones, NaN when they do at...
    % ...none. There a wrong fraction of charge q looks like the smaller...
    % ...population, and ratio is the size of that error, the singly charged...
    % ...number of the smaller population over the number of the larger one...
    % ...with q charges
s = c.si.scan;
[mu, order] = sort(two.mu);
share = two.share(order);
d = 1e-9*exp(mu);
[viscosity, ~, cc, gas] = INV.GAS(s.dma_temperature_deg_c, s.dma_pressure_kpa, d, c);
z = gas.constants.e_c*cc./(3*pi*viscosity*d);
q = max(2, round(z(1)/z(2)));
ratio = NaN;
at = INV.DM_FROM_Z(q*z(2), 1, s.dma_temperature_deg_c, s.dma_pressure_kpa, c);
if abs(log(d(1)/at)) > two.sigma(order(2)), q = NaN; return; end
charges = [1, q];
if strcmp(c.scan.particle_polarity, 'negative'), charges = -charges; end
f = INV.CHARGE_FRAC(d, charges, s.dma_temperature_deg_c, s.dma_pressure_kpa, ...
    struct('Model', c.charging.model, 'RangePolicy', c.charging.range_policy, ...
    'Config', c));
ratio = share(1)*f(1, 1)/(share(2)*f(2, 2));
end

function p = delay_response(p, o, c, at, group, dm)
% Change of ln rho per second of delay (1/s). A longer delay assigns a...
    % ...bin the earlier and lower voltage, so it moves ln Z by the ramp rate...
    % ...of ln V, taken as the slope of ln V on the classifier time over the...
    % ...rows, and ln dm by its slope in ln Z (step 1e-4)
if ~isfield(o, 'classifier_time_s'), return; end
t = o.classifier_time_s(:);
v = log(o.voltage_v(:));
t = accumarray(group, t(at))./accumarray(group, 1);
v = accumarray(group, v(at))./accumarray(group, 1);
if numel(unique(t)) < 2, return; end
t = t-mean(t);
rate = sum(t.*v)/sum(t.^2);
s = c.si.scan;
step = 1e-4;
[mu, ~, cc, gas] = INV.GAS(s.dma_temperature_deg_c, s.dma_pressure_kpa, dm, c);
z = gas.constants.e_c*cc/(3*pi*mu*dm);
dd = INV.DM_FROM_Z(z*exp(step*[-1, 1]), 1, s.dma_temperature_deg_c, ...
    s.dma_pressure_kpa, c);
p.dlnrho_per_s = p.slope_raw*diff(log(dd))/(2*step)*rate;
end

function k = row_response(x, v, vol, c)
% Expected counts of the rows at voltages v (V) and volumes vol (cm3) per...
    % ...number concentration (1/cm3) at the diameters exp(x) nm, the charge...
    % ...fractions of the recorded polarity, transfer function, losses and...
    % ...counting efficiency of the inversion kernel (kernel_dma)
[c, draw] = kernel_settings(c, struct(), 'main_peak_tandem');
k = vol.*kernel_dma(1e-9*exp(x), v, c, draw, 'main_peak_tandem');
end

function f = population_fit(r)
% Lognormal population of number N, median exp(mu) nm and width sigma in ln...
    % ...dm, E[n] = N k phi dx on the rows r, by the Poisson likelihood. N...
    % ...follows from the total counts at each (mu, sigma), and the simplex...
    % ...search of the base language runs on q = [mu; ln sigma], from the...
    % ...best of a lattice of medians one width apart over the whole range, at...
    % ...five widths that double from the smallest one. The variance of mu...
    % ...is the middle element of the inverse Fisher information of (ln N,...
    % ...mu, ln sigma), the deviance is the Poisson one of pooled rows. The...
    % ...fit is refused without that inverse
f = struct('ok', false);
if numel(r.n) <= 3 || sum(r.n) <= 0, return; end
q = [];
best = Inf;
for point = lattice(r)
    value = population_loss(point, r);
    if value < best, best = value; q = point; end
end
if isempty(q), return; end
for restart = 1:2
    [q, value, flag] = fminsearch(@(t) population_loss(t, r), q, search_options());
end
if flag <= 0 || ~isfinite(value) || any(~isfinite(q)), return; end
sigma = exp(q(2));
u = (r.x-q(1))/sigma;
phi = lognormal(q, r.x)*(r.x(2)-r.x(1))/(sqrt(2*pi)*sigma);
[inverse, e, number] = information_inverse(r.k*[phi, phi.*u/sigma, ...
    phi.*(u.^2-1)], r.n);
if isempty(inverse), return; end
[deviance, dof] = pooled_deviance(r.n, e, 3);
f = struct('ok', true, 'q', q, 'mu', q(1), 'sigma', sigma, 'number', number, ...
    'var_mu', inverse(2, 2), 'deviance', deviance, 'dof', dof, ...
    'dispersion', deviance/max(dof, 1), 'loss', value);
end

function points = lattice(r)
% Starting values [mu; ln sigma], one column each
points = [];
for width = r.least*2.^(0:4)
    mu = r.limits(1):width:r.limits(2);
    points = [points, [mu; repmat(log(width), size(mu))]]; %#ok<AGROW>
end
end

function [inverse, e, number] = information_inverse(g, n)
% Inverse Fisher information of Poisson counts n, g their expected values per...
    % ...unit number (first column, ln N) and its derivatives in the other...
    % ...parameters, with the expected counts e and the number at its maximum....
    % ...Empty when the information matrix I, scaled to unit diagonal as...
    % ...S^-1/2 I S^-1/2 with S its diagonal, has a reciprocal condition...
    % ...number below the machine epsilon, where it is singular to working...
    % ...precision. The scaling removes the units of the parameters, whose...
    % ...information can differ by many orders of magnitude for a well-posed...
    % ...fit, and for a positive definite matrix it gives a 2-norm condition...
    % ...number within a factor of the order of the matrix of the smallest any...
    % ...diagonal scaling can give (van der Sluis 1969, Theorem 4.1). rcond...
    % ...estimates the reciprocal 1-norm condition number, which lies within...
    % ...the same factor of the 2-norm one. The inverse is taken of the scaled...
    % ...matrix and scaled back
inverse = [];
number = sum(n)/sum(g(:, 1));
g = number*g;
e = g(:, 1);
seen = e > 0;
information = g(seen, :)'*(g(seen, :)./e(seen));
scale = sqrt(diag(information));
if ~all(isfinite(information(:))) || ~all(scale > 0), return; end
scaled = information./(scale*scale');
if rcond(scaled) < eps, return; end
inverse = inv(scaled)./(scale*scale');
if ~all(diag(inverse) > 0), inverse = []; end
end

function f = two_population_fit(r, one)
% Two lognormal populations on the rows r, q = [mu1; ln sigma1; mu2; ln...
    % ...sigma2; logit of the number share of the first], from the best pair...
    % ...of the lattice. gain is the fall of the Bayesian information...
    % ...criterion from the one population of the fit one to these two, D/c +...
    % ...K ln N with D the deviance, K the parameters, N the counts and c the...
    % ...dispersion of the two populations, at least one. Two populations are...
    % ...supported when it is positive. The population of larger number comes...
    % ...first. NaN when the search does not converge or the information of...
    % ...the six parameters is refused
f = struct('gain', NaN, 'dispersion', NaN);
q = two_population_start(r);
if isempty(q), return; end
% Tolerances of the search in five parameters, numerical settings
options = optimset(search_options(), 'TolX', 1e-4, 'TolFun', 1e-4);
for restart = 1:2
    [q, value, flag] = fminsearch(@(t) two_population_loss(t, r), q, options);
end
if flag <= 0 || ~isfinite(value) || any(~isfinite(q)), return; end
mu = q([1, 3])';
sigma = exp(q([2, 4]))';
share = [1, exp(-q(5))]/(1+exp(-q(5)));
u = (r.x-mu)./sigma;
p = share.*exp(-u.^2/2)./(sqrt(2*pi)*sigma)*(r.x(2)-r.x(1));
g = r.k*[sum(p, 2), p(:, 1).*u(:, 1)/sigma(1), p(:, 1).*(u(:, 1).^2-1), ...
    p(:, 2).*u(:, 2)/sigma(2), p(:, 2).*(u(:, 2).^2-1), ...
    p(:, 1)*share(2)-p(:, 2)*share(1)];
[inverse, e, number] = information_inverse(g, r.n);
if isempty(inverse), return; end
[deviance, dof] = pooled_deviance(r.n, e, 6);
dispersion = deviance/max(dof, 1);
[share, order] = sort(share, 'descend');
var_mu = [inverse(2, 2), inverse(4, 4)];
f = struct('gain', 2*(one.loss-value)/max(1, dispersion)-3*log(sum(r.n)), ...
    'dispersion', dispersion, 'mu', mu(order), 'sigma', sigma(order), ...
    'share', share, 'number', number, 'var_mu', var_mu(order));
end

function q = two_population_start(r)
% Best pair of lattice populations, each pair at the shares of ten steps of...
    % ...expectation and maximization, on about 150 sums of consecutive rows....
    % ...Starting values only
q = [];
points = lattice(r);
width = exp(points(2, :));
sums = ceil((1:numel(r.n))/max(1, floor(numel(r.n)/150)));
add = sparse(sums, 1:numel(r.n), 1);
p = add*(r.k*(exp(-(r.x-points(1, :)).^2./(2*width.^2))./width));
n = add*r.n;
total = sum(p, 1);
hit = n > 0;
p = full(p(hit, :)./total);
n = full(n(hit));
best = Inf;
for i = 1:size(p, 2)-1
    rest = p(:, i+1:end);
    s = 0.5*ones(1, size(rest, 2));
    for pass = 1:10
        s = s.*(n'*(p(:, i)./max(s.*p(:, i)+(1-s).*rest, realmin)))/sum(n);
    end
    s = min(max(s, 1e-4), 1-1e-4);
    [value, j] = min(-n'*log(max(s.*p(:, i)+(1-s).*rest, realmin)));
    if value < best
        best = value;
        j_all = i+j;
        q = [points(:, i); points(:, j_all); ...
            log(s(j)/total(i))-log((1-s(j))/total(j_all))];
    end
end
end

function value = two_population_loss(q, r)
% Negative Poisson log-likelihood of two populations with N at its maximum,...
    % ...up to the constant of population_loss, infinite outside the limits
value = Inf;
if ~allowed(q(1:2), r) || ~allowed(q(3:4), r), return; end
e = r.k*(lognormal(q(1:2), r.x)/exp(q(2))+ ...
    exp(-q(5))*lognormal(q(3:4), r.x)/exp(q(4)));
e = e/sum(e);
hit = r.n > 0;
if all(e(hit) > 0), value = -sum(r.n(hit).*log(e(hit))); end
end

function [deviance, dof] = pooled_deviance(n, e, parameters)
% Poisson deviance of consecutive rows pooled to at least five expected...
    % ...counts (Cochran 1954), with the pools less the parameters as...
    % ...its degrees of freedom. Rows that expect almost no counts add no...
    % ...deviance and would count as degrees of freedom
pool = zeros(size(e));
last = 1;
total = 0;
for j = 1:numel(e)
    pool(j) = last;
    total = total+e(j);
    if total >= 5, last = last+1; total = 0; end
end
% Rows after the last full pool join it
pool = min(pool, max(1, last-1));
n = accumarray(pool, n);
e = accumarray(pool, e);
hit = n > 0;
deviance = 2*sum(n(hit).*log(n(hit)./e(hit)))-2*sum(n-e);
dof = numel(e)-parameters;
end

function value = population_loss(q, r)
% Negative Poisson log-likelihood at q = [mu; ln sigma] with N at its...
    % ...maximum, up to a constant, infinite outside the limits of the search
value = Inf;
if ~allowed(q, r), return; end
e = r.k*lognormal(q, r.x);
e = e/sum(e);
hit = r.n > 0;
if all(e(hit) > 0), value = -sum(r.n(hit).*log(e(hit))); end
end

function mu = unweighted_peak(r, fit)
% Median of the same population by least squares of the unweighted residuals...
    % ...of the rates n/vol, the estimator of Kiasadegh et al. (2026), from...
    % ...the Poisson fit. NaN when the search does not converge
[q, ~, flag] = fminsearch(@(t) squares(t, r), fit.q, search_options());
mu = q(1);
if flag <= 0, mu = NaN; end
end

function value = squares(q, r)
% Sum of squared residuals of the rates at q = [mu; ln sigma], N free
value = Inf;
if ~allowed(q, r), return; end
rate = r.n./r.vol;
e = (r.k*lognormal(q, r.x))./r.vol;
value = sum((rate-(sum(rate.*e)/sum(e.^2))*e).^2);
end

function shape = lognormal(q, x)
% Lognormal of median q(1) and ln width q(2) at x, one at its peak
shape = exp(-(x-q(1)).^2/(2*exp(2*q(2))));
end

function yes = allowed(q, r)
% Median inside its limits and width not below the smallest one
yes = q(1) >= r.limits(1) && q(1) <= r.limits(2) && q(2) >= log(r.least);
end

function options = search_options()
% Tolerances and evaluation limit of the search, numerical settings
options = optimset('TolX', 1e-10, 'TolFun', 1e-14, 'MaxFunEvals', 4000, ...
    'MaxIter', 4000, 'Display', 'off');
end

function join = counter_join_nm(cfg, scan)
% Join diameter of the soot counting curve of the scan (nm), the smallest...
    % ...of the listed modes when the scan names none. Below it the unity...
    % ...counting efficiency of the pass is not supported
join = Inf;
try
    sets = cfg.cpc.soot_fit.mode_sets;
catch
    return
end
if isstruct(sets), sets = num2cell(sets); end
joins = cellfun(@(m) m.join_diameter_nm, sets);
modes = cellfun(@(m) m.detector_mode, sets, 'UniformOutput', false);
hit = strcmp(modes, get_field(scan, 'detector_mode', ''));
if any(hit), join = joins(find(hit, 1)); else, join = min(joins); end
end

function p = empty_peak()
% Peak of a scan without a value
p = struct('ok', false, 'dm_nm', NaN, 'dm_ls_nm', NaN, 'gsd', NaN, ...
    'number_cm3', NaN, 'counts', NaN, 'dispersion', NaN, 'var_lndm', NaN, ...
    'mass_fg', NaN, 'rho_raw', NaN, 'k', NaN, ...
    'rho', NaN, 'slope_raw', NaN, 'slope_k', NaN, 'dlnrho_per_s', NaN, ...
    'delay_s', NaN, 'tube_length_cm', NaN, 'larger', [], 'populations', ...
    cell2struct(num2cell(NaN(numel(population_columns()), 1)), ...
    population_columns()', 1), 'smooth', [], 'density', [], 'note', '', 'flags', {{}}, ...
    'diagnostic', struct('stage', {}, 'scan_key', {}, 'reason', {}, 'message', {}));
end

function [names, scan_names] = smooth_columns(cfg)
% Columns of the smooth curve, none for the lognormal population. The first...
    % ...ones belong to a scan, the omitted seconds and counts to a setpoint...
    % ...as their sums, and the others to a setpoint (smooth_size)
names = {};
scan_names = {};
if is_smooth(cfg)
    scan_names = {'strength_1', 'strength_index_1', 'optimality_1', ...
        'last_channel_nm', 'two_charges_nm', 'tail_share_1', ...
        'omitted_seconds_1', 'omitted_counts_1'};
    names = [scan_names, {'n_failed_1', 'n_empty_1', 'claim_95_1', ...
        'size_own_rel', 'size_part_table_rel', 'size_part_soot_rel', ...
        'size_part_width_rel', 'size_part_loss_rel', 'size_bias_rel'}];
end
end

function names = part_columns()
% Columns of the uncertainty of k(dm), its relative SD and the coefficients...
    % ...of its five parts in the order of INV.CALIB_K
names = {'k_sd_rel', 'k_part_level_1', 'k_part_slope_1', 'k_part_aac_1', ...
    'k_part_dma_1', 'k_part_ends_1'};
end

function [row, flag] = scan_factor(row, cfg)
% Uncertainty of k(dm) at the diameter and the two resolutions of a scan,...
    % ...empty without a diameter. A resolution that is not recorded or not...
    % ...positive and finite leaves its part and the SD empty, with the flag...
    % ...k_resolution_missing when the curve needs it
flag = {};
resolution = [row.aac_resolution_1, row.dma_resolution_1];
resolution(~(resolution > 0 & isfinite(resolution))) = NaN;
if ~isfinite(row.dm_nm), return; end
[~, u_rel, ~, ~, source, parts] = INV.CALIB_K(1e-9*row.dm_nm, cfg, resolution);
names = part_columns();
values = [u_rel, parts];
for k = 1:numel(names), row.(names{k}) = values(k); end
if strcmp(source.uncertainty_source, 'curve_parts') && any(isnan(resolution))
    flag = {'k_resolution_missing'};
end
end

function row = step_factor(row, scans, cfg)
% Approximate uncertainty of k(dm) of a step from its scans. Every variable...
    % ...perturbs the factor of each scan at its own diameter and...
    % ...resolutions, and the perturbed densities are averaged as the density...
    % ...of the step is, by the mean of their logarithms. The coefficient is...
    % ...half the difference between the variable at +1 and at -1, for one...
    % ...scan its own coefficient. Several variables at once leave terms of...
    % ...second order, which a sampler over the scan rows keeps. A single...
    % ...configured value can reach one or more, where 1 - c has no...
    % ...logarithm, so it takes the mean over the scans, the same response to...
    % ...first order
names = part_columns();
table_of = @(list) cell2mat(arrayfun(@(s) cellfun(@(n) s.(n), list), ...
    scans(:), 'UniformOutput', false));
response = @(c) (exp(mean(log(1+c), 1))-exp(mean(log(1-c), 1)))/2;
[~, ~, ~, ~, source] = INV.CALIB_K(100e-9, cfg, [18, 18]);
if strcmp(source.uncertainty_source, 'curve_parts')
    parts = response(table_of(names(2:end)));
    row.k_sd_rel = sqrt(parts.^2*source.part_variances(:));
    for k = 1:numel(parts), row.(names{k+1}) = parts(k); end
else
    row.k_sd_rel = mean(table_of(names(1)));
end
end

function row = scan_row(sweep, scan, p, z, cfg)
% Table row of one scan, with its interval from the fit alone, z the normal...
    % ...quantile of the interval level
row = blank_row(sweep, scan, cfg);
row.row = 'scan';
row.n_scans = 1;
row.time_s = scan.time_s;
row.counts_on_ramp = p.counts;
if ~isempty(p.smooth)
    [~, names] = smooth_columns(cfg);
    for name = names, row.(name{1}) = p.smooth.(name{1}); end
end
for name = population_columns(), row.(name{1}) = p.populations.(name{1}); end
if p.ok
    u = sqrt(p.var_lndm);
    row.dm_nm = p.dm_nm;
    row.dm_lo_nm = p.dm_nm*exp(-z*u);
    row.dm_hi_nm = p.dm_nm*exp(z*u);
    row.dm_unweighted_nm = p.dm_ls_nm;
    row.gsd_1 = p.gsd;
    row.number_cm3 = p.number_cm3;
    row.dispersion_1 = p.dispersion;
    row.mass_fg = p.mass_fg;
    row.rho_raw_kg_m3 = p.rho_raw;
    row.k_1 = p.k;
    row.rho_kg_m3 = p.rho;
    row.rho_lo_kg_m3 = p.rho*exp(-z*abs(p.slope_k)*u);
    row.rho_hi_kg_m3 = p.rho*exp(z*abs(p.slope_k)*u);
    row.rho_sd_fit_rel = abs(p.slope_k)*sqrt(p.var_lndm);
    row.dlnrho_per_s = p.dlnrho_per_s;
    row.delay_s = p.delay_s;
    row.tube_length_cm = p.tube_length_cm;
end
c = scan.config;
missing = {};
if ~isempty(c)
    row.dma_sheath_lpm = get_field(c.scan, 'dma_sheath_flow_lpm', NaN);
    row.aac_sheath_lpm = get_field(c.scan, 'aac_sheath_flow_lpm', NaN);
    % Resolutions, the sheath over the aerosol flow of each classifier
    row.dma_resolution_1 = row.dma_sheath_lpm/ ...
        get_field(c.scan, 'dma_aerosol_flow_lpm', NaN);
    row.aac_resolution_1 = row.aac_sheath_lpm/ ...
        get_field(c.scan, 'aac_sample_flow_lpm', NaN);
    [row, missing] = scan_factor(row, cfg);
end
% The missing resolution concerns the uncertainty of k(dm) alone, so it stays...
    % ...out of the flags that choose the points of the power laws
row.flags = strjoin([p.flags, missing], ' ');
given = reshape(cellstr(get_field(scan, 'flags', {})), 1, []);
stand_in = startsWith(given, {'aac_temperature_deg_c from', ...
    'aac_pressure_kpa from', 'dma_excess_flow_lpm from'});
marks = {};
if strcmp(get_field(scan, 'disposition', ''), 'excluded') || ...
        contains(char(get_field(scan, 'exclusion', '')), 'excluded in the campaign table')
    marks = {'excluded in the campaign table'};
end
if ~isempty(p.note), marks{end+1} = p.note; end
row.notes = strjoin([marks, given(stand_in)], ' | ');
end

function row = blank_row(sweep, scan, cfg)
% Row with every column of the tables, empty
row = struct('row', '', 'sweep_key', sweep.key, 'day', sweep.day, ...
    'condition_id', sweep.condition_id, 'campaign_id', sweep.campaign_id, ...
    'use', sweep.use, 'step_order', scan.step_order, 'step_key', scan.step_key, ...
    'setpoint_nm', scan.setpoint_nm, 'scan_key', scan.scan_key);
for name = [{'n_scans', 'dm_nm', 'dm_lo_nm', 'dm_hi_nm', ...
        'dm_unweighted_nm', 'gsd_1', 'number_cm3', 'counts_on_ramp', ...
        'dispersion_1', 'mass_fg', 'rho_raw_kg_m3', 'k_1', 'rho_kg_m3', ...
        'rho_lo_kg_m3', 'rho_hi_kg_m3', 'rho_sd_fit_rel', ...
        'rho_sd_repeat_rel', 'dlnrho_per_s', ...
        'delay_s', 'tube_length_cm', 'dma_sheath_lpm', 'aac_sheath_lpm', ...
        'time_s', 'dma_resolution_1', 'aac_resolution_1'}, part_columns(), ...
        population_columns(), smooth_columns(cfg)]
    row.(name{1}) = NaN;
end
if is_smooth(cfg), row.size_class = ''; row.coverage_note = ''; end
row.flags = '';
row.notes = '';
end

function t = empty_rows(sweep, cfg)
% Table of no rows with every column of the tables, built from two blank...
    % ...rows as a table of scans is, so the column types agree
scan = struct('step_order', NaN, 'step_key', '', 'setpoint_nm', NaN, ...
    'scan_key', '');
row = blank_row(sweep, scan, cfg);
t = struct2table([row; row], 'AsArray', true);
t(1:2, :) = [];
end

% ---------------------------------------------------------------------- %
% Setpoints

function [rows, points] = setpoint_table(scan_rows, peaks, cfg)
% One row per step from all scans of the step, and the points of the power...
    % ...laws
rows = struct([]);
points = struct('row', {}, 'slope_raw', {}, 'slope_k', {}, 'u_lndm', {}, ...
    'flags', {});
if isempty(scan_rows), return; end
keys = unique({scan_rows.step_key}, 'stable');
for k = 1:numel(keys)
    use = find(strcmp({scan_rows.step_key}, keys{k}));
    [row, point] = step_row(scan_rows(use(1)), scan_rows(use), peaks(use), cfg);
    if is_smooth(cfg), [row, point] = smooth_step(row, point, peaks(use)); end
    rows = [rows; row]; %#ok<AGROW>
    points(end+1) = point; %#ok<AGROW>
end
end

function [row, point] = step_row(first, scan_rows, peaks, cfg)
% Setpoint row of one step. The variance of ln dm of the step is the...
    % ...larger of the repeat term (sample SD over the root of the scan...
    % ...count, with the Student interval of INV.GROUP_AVG) and the mean fit...
    % ...variance over the scan count, and likewise for ln rho. A step of one...
    % ...scan keeps its fit variance and the normal interval
row = first;
row.row = 'setpoint';
row.scan_key = '';
known = [scan_rows.setpoint_nm];
known = known(isfinite(known));
if ~isempty(known), row.setpoint_nm = known(1); end
used = [peaks.ok];
row.n_scans = nnz(used);
flags = reshape(unique([peaks.flags]), 1, []);
point = struct('row', row, 'slope_raw', NaN, 'slope_k', NaN, ...
    'u_lndm', NaN, 'flags', {flags});
for name = [{'dm_nm', 'dm_lo_nm', 'dm_hi_nm', 'dm_unweighted_nm', 'gsd_1', ...
        'number_cm3', 'counts_on_ramp', 'dispersion_1', 'mass_fg', ...
        'rho_raw_kg_m3', 'k_1', 'rho_kg_m3', 'rho_lo_kg_m3', 'rho_hi_kg_m3', ...
        'rho_sd_fit_rel', 'rho_sd_repeat_rel', 'dlnrho_per_s', 'delay_s', ...
        'tube_length_cm', 'dma_sheath_lpm', 'aac_sheath_lpm', 'time_s', ...
        'dma_resolution_1', 'aac_resolution_1'}, part_columns(), ...
        population_columns(), smooth_columns(cfg)]
    row.(name{1}) = NaN;
end
if ~any(used)
    row.flags = strjoin(flags, ' ');
    notes = unique({scan_rows.notes}, 'stable');
    row.notes = strjoin(notes(~cellfun(@isempty, notes)), ' | ');
    point.row = row;
    return
end
ok = peaks(used);
n = numel(ok);
x = [log([ok.dm_nm]'), log([ok.rho_raw]'), log([ok.rho]')];
squares_of = [ones(n, 1), [ok.slope_raw]'.^2, [ok.slope_k]'.^2];
fit_u = sqrt(mean([ok.var_lndm]'.*squares_of, 1))/sqrt(n);
repeat_u = zeros(1, 3);
factor = sqrt(2)*erfinv(cfg.averaging.interval_level);
if n > 1
    average = INV.GROUP_AVG(x, cfg);
    repeat_u = average.independent.u;
    factor = average.independent.factor(1);
else
    flags = [flags, {'single_scan'}];
end
u = max(repeat_u, fit_u);
half = factor*u;
m = mean(x, 1);
row.dm_nm = exp(m(1));
row.dm_lo_nm = exp(m(1)-half(1));
row.dm_hi_nm = exp(m(1)+half(1));
row.dm_unweighted_nm = exp(mean(log([ok.dm_ls_nm])));
row.gsd_1 = exp(mean(log([ok.gsd])));
row.number_cm3 = mean([ok.number_cm3]);
row.counts_on_ramp = sum([ok.counts]);
row.dispersion_1 = mean([ok.dispersion]);
row.rho_raw_kg_m3 = exp(m(2));
row.rho_kg_m3 = exp(m(3));
row.k_1 = row.rho_raw_kg_m3/row.rho_kg_m3;
row.mass_fg = 1e18*pi/6*row.rho_raw_kg_m3*(1e-9*row.dm_nm)^3;
row.rho_lo_kg_m3 = exp(m(3)-half(3));
row.rho_hi_kg_m3 = exp(m(3)+half(3));
row.rho_sd_fit_rel = fit_u(3);
row.rho_sd_repeat_rel = repeat_u(3);
row.dlnrho_per_s = mean([ok.dlnrho_per_s]);
row.delay_s = mean([ok.delay_s]);
row.tube_length_cm = mean([ok.tube_length_cm]);
row.dma_sheath_lpm = mean([scan_rows(used).dma_sheath_lpm]);
row.aac_sheath_lpm = mean([scan_rows(used).aac_sheath_lpm]);
row.dma_resolution_1 = mean([scan_rows(used).dma_resolution_1]);
row.aac_resolution_1 = mean([scan_rows(used).aac_resolution_1]);
row = step_factor(row, scan_rows(used), cfg);
row.time_s = mean([scan_rows(used).time_s]);
missing = {};
if any(contains({scan_rows(used).flags}, 'k_resolution_missing'))
    missing = {'k_resolution_missing'};
end
row.flags = strjoin([flags, missing], ' ');
notes = unique({scan_rows.notes}, 'stable');
notes = notes(~cellfun(@isempty, notes));
if n > 1 && isfinite(row.k_part_level_1)
    notes{end+1} = 'k_sd_rel and k_part approximate, from the mean over the scans';
elseif numel(unique([scan_rows(used).k_sd_rel])) > 1 && isfinite(row.k_sd_rel)
    % One value, doubled for a part of the scans
    notes{end+1} = 'k_sd_rel approximate, from the mean over the scans';
end
row.notes = strjoin(notes, ' | ');
point = struct('row', row, 'slope_raw', mean([ok.slope_raw]), ...
    'slope_k', mean([ok.slope_k]), 'u_lndm', u(1), 'flags', {flags});
end

function [row, point] = smooth_step(row, point, peaks)
% Setpoint row with the class, the limits and the parts of smooth_size. Only a...
    % ...record without any count is empty. Failed scans retain their flags...
    % ...and leave the size from healthy scans in place. Scans without a...
    % ...record contribute no curve to the class or uncertainty. A record...
    % ...the table calls incomplete is no failure, since only a read that...
    % ...failed is one. Like a record without any count it is empty. The...
    % ...density limits are the mean over the scans of the density at the...
    % ...limits of the size, with zero where the size has no upper limit
has_record = arrayfun(@(p) ~any(strcmp(p.flags, 'no_record')), peaks);
peaks = peaks(has_record);
missing = arrayfun(@(p) isempty(p.smooth), peaks);
for k = find(missing)
    peaks(k).smooth = smooth_scan();
    peaks(k).ok = false;
end
if any(missing)
    row.flags = strtrim(strjoin(unique([strsplit(row.flags), {'scan_failed'}], ...
        'stable'), ' '));
    if ~contains(row.notes, 'smooth_missing')
        row.notes = strtrim([row.notes ' smooth_missing']);
    end
    point.flags = unique([point.flags, {'scan_failed'}], 'stable');
end
empty = arrayfun(@(p) strcmp(p.smooth.flag, 'no_counts') || ...
    any(strcmp(p.flags, 'record_incomplete')), peaks);
failed = ~[peaks(~empty).ok];
read = peaks(~empty);
r = smooth_size([read.smooth], failed, nnz(empty));
row.n_failed_1 = nnz(failed);
row.n_empty_1 = nnz(empty);
row.size_class = r.class;
row.claim_95_1 = r.claim_95_1;
row.coverage_note = r.coverage_note;
row.dm_lo_nm = r.lo_nm;
row.dm_hi_nm = r.hi_nm;
if ~isempty(read)
    smooth = [read.smooth];
    row.omitted_seconds_1 = sum([smooth.omitted_seconds_1]);
    row.omitted_counts_1 = sum([smooth.omitted_counts_1]);
end
row.size_own_rel = r.own_rel;
row.size_part_table_rel = r.shared_rel(1);
row.size_part_soot_rel = r.shared_rel(2);
row.size_part_width_rel = r.shared_rel(3);
row.size_part_loss_rel = r.shared_rel(4);
row.size_bias_rel = r.bias_rel;
row.rho_lo_kg_m3 = NaN;
row.rho_hi_kg_m3 = NaN;
row.rho_sd_fit_rel = abs(point.slope_k)*r.own_rel;
if isfinite(r.size_nm)
    at = @(nm) exp(mean(arrayfun(@(p) log(p.density(1e-9*nm)), read)));
    row.rho_lo_kg_m3 = 0;
    if isfinite(r.hi_nm)
        row.rho_lo_kg_m3 = row.rho_kg_m3*at(r.hi_nm)/at(r.size_nm);
    end
    row.rho_hi_kg_m3 = row.rho_kg_m3*at(r.lo_nm)/at(r.size_nm);
end
point.row = row;
end

% ---------------------------------------------------------------------- %
% Power laws

function t = fit_table(sweep, points, larger_points, cfg)
% Power laws of the steps of one sweep, on the raw and the k(dm) densities,...
    % ...on the values of one population per scan (population one) and on...
    % ...those of the population of larger number where two are supported...
    % ...(larger), on all steps and on the steps without a flag
t = struct('sweep_key', {}, 'day', {}, 'condition_id', {}, 'density', {}, ...
    'population', {}, 'flag_set', {}, 'n_points', {}, 'log10_rho_ref', {}, ...
    'log10_rho_ref_sd', {}, 'rho_ref_kg_m3', {}, 'Dm', {}, 'Dm_sd', {}, ...
    'log10_rho_ref_Dm_cov', {}, 'rho_100_kg_m3', {}, 'chi2', {}, 'dof', {}, ...
    'converged', {});
sets = {'one', points; 'larger', larger_points};
for density = {'raw', 'k'}
    for j = 1:2
        for flag_set = {'all', 'unflagged'}
            at = sets{j, 2};
            use = at(arrayfun(@(p) ~isnan(p.row.dm_nm) && ...
                (strcmp(flag_set{1}, 'all') || isempty(p.flags)), at));
            t(end+1) = one_fit(sweep, use, density{1}, sets{j, 1}, ...
                flag_set{1}, cfg); %#ok<AGROW>
        end
    end
end
t = struct2table(t(:), 'AsArray', true);
end

function t = line_table(rows, cfg)
% Power laws of the smooth curve, one line per sweep and one per condition over...
    % ...its sweeps, on the raw and the k(dm) densities. Every setpoint with a...
    % ...size takes part with the same weight, whatever its class or flags....
    % ...A setpoint with only a limit stands in the table. n_without_size...
    % ...counts those without a size, and without_size names each with its...
    % ...sweep, setpoint, class and limits
t = struct([]);
point = rows(strcmp(rows.row, 'setpoint'), :);
keys = unique(point.sweep_key, 'stable')';
conditions = unique(point.condition_id, 'stable')';
groups = [repmat({'sweep'}, 1, numel(keys)), repmat({'condition'}, 1, ...
    numel(conditions)); keys, conditions];
for k = 1:size(groups, 2)
    of = point.sweep_key;
    if strcmp(groups{1, k}, 'condition'), of = point.condition_id; end
    use = point(strcmp(of, groups{2, k}), :);
    for density = {'raw', 'k'}
        rho = use.rho_kg_m3;
        if strcmp(density{1}, 'raw'), rho = use.rho_raw_kg_m3; end
        line = one_line(use.dm_nm, rho, use.sweep_key, cfg);
        line.without_size = limits_text(use(isnan(use.dm_nm), :));
        names = {groups{1, k}, strjoin(unique(use.sweep_key, 'stable')', ' '), ...
            use.condition_id{1}, density{1}};
        line = cell2struct([names'; struct2cell(line)], [{'scope'; ...
            'sweep_key'; 'condition_id'; 'density'}; fieldnames(line)], 1);
        t = [t; line]; %#ok<AGROW>
    end
end
t = struct2table(t, 'AsArray', true);
end

function text = limits_text(rows)
% Setpoints without a size, each with what is known about it
text = cell(height(rows), 1);
for k = 1:height(rows)
    text{k} = sprintf('%s %g nm %s %.4g to %.4g nm', rows.sweep_key{k}, ...
        rows.setpoint_nm(k), rows.size_class{k}, rows.dm_lo_nm(k), rows.dm_hi_nm(k));
end
text = strjoin(text, ' | ');
end

function r = one_line(dm, rho, sweep, cfg)
% Unweighted line of log10 rho on log10 dm. Dm_lo and Dm_hi are the interval of...
    % ...independent points (Student t on n - 2), Dm_sweep_lo and Dm_sweep_hi...
    % ...the one over the sweeps as clusters (Liang and Zeger 1986) with the...
    % ...factor G/(G-1) (n-1)/(n-2) and t on G - 1 degrees of freedom...
    % ...(Cameron and Miller 2015), for two sweeps or more, and likewise for...
    % ...the density at the reference diameter. They hold the scatter of the...
    % ...points alone. The shared parts of the size and of k(dm) stand in the...
    % ...setpoint rows
ref = cfg.tandem.power_law.reference_dm_nm;
has = isfinite(dm) & isfinite(rho);
r = struct('n_points', nnz(has), 'n_without_size', nnz(~has), 'n_sweeps', ...
    numel(unique(sweep(has))), 'Dm', NaN, 'Dm_lo', NaN, 'Dm_hi', NaN, ...
    'Dm_sweep_lo', NaN, 'Dm_sweep_hi', NaN, 'rho_ref_kg_m3', NaN, ...
    'rho_ref_lo_kg_m3', NaN, 'rho_ref_hi_kg_m3', NaN, ...
    'rho_ref_sweep_lo_kg_m3', NaN, 'rho_ref_sweep_hi_kg_m3', NaN, ...
    'rho_100_kg_m3', NaN);
n = r.n_points;
x = [ones(n, 1), log10(dm(has)/ref)];
y = log10(rho(has));
if n < 2 || rank(x) < 2, return; end
b = x\y;
r.Dm = b(2)+3;
r.rho_ref_kg_m3 = 10^b(1);
r.rho_100_kg_m3 = 10^(b(1)+b(2)*log10(100/ref));
if n < 3, return; end
bread = inv(x'*x);
e = y-x*b;
level = cfg.averaging.interval_level;
half = student(level, n-2)*sqrt(diag(bread)*sum(e.^2)/(n-2));
r.Dm_lo = r.Dm-half(2);
r.Dm_hi = r.Dm+half(2);
r.rho_ref_lo_kg_m3 = 10^(b(1)-half(1));
r.rho_ref_hi_kg_m3 = 10^(b(1)+half(1));
g = r.n_sweeps;
if g < 2, return; end
[~, ~, cluster] = unique(sweep(has));
score = [accumarray(cluster, x(:, 1).*e), accumarray(cluster, x(:, 2).*e)];
cover = g/(g-1)*(n-1)/(n-2)*bread*(score'*score)*bread;
half = student(level, g-1)*sqrt(diag(cover));
r.Dm_sweep_lo = r.Dm-half(2);
r.Dm_sweep_hi = r.Dm+half(2);
r.rho_ref_sweep_lo_kg_m3 = 10^(b(1)-half(1));
r.rho_ref_sweep_hi_kg_m3 = 10^(b(1)+half(1));
end

function t = student(level, dof)
% Two-sided Student quantile from the incomplete beta function
y = betaincinv(1-level, dof/2, 0.5);
t = sqrt(dof*(1-y)/y);
end

function r = one_fit(sweep, use, density, population, flag_set, cfg)
% Power law of one density, weighted by the effective variance (s - b)^2...
    % ...var(log10 dm) iterated in the slope b, where s is the slope of ln...
    % ...rho in ln dm along the density relation of the setpoint. A step...
    % ...whose variance is zero keeps the variance s^2 var(log10 dm). A fit...
    % ...that INV.POWER_FIT refuses, or whose iteration does not settle...
    % ...within 100 steps, gives converged 0 and no parameters. A fit not...
    % ...attempted, with fewer than two steps, gives converged NaN
r = struct('sweep_key', sweep.key, 'day', sweep.day, 'condition_id', ...
    sweep.condition_id, 'density', density, 'population', population, ...
    'flag_set', flag_set, 'n_points', numel(use), 'log10_rho_ref', NaN, ...
    'log10_rho_ref_sd', NaN, 'rho_ref_kg_m3', NaN, 'Dm', NaN, 'Dm_sd', NaN, ...
    'log10_rho_ref_Dm_cov', NaN, 'rho_100_kg_m3', NaN, 'chi2', NaN, ...
    'dof', NaN, 'converged', NaN);
if numel(use) < 2, return; end
rows = [use.row];
dm = [rows.dm_nm]';
rho = [rows.rho_kg_m3]';
slope = [use.slope_k]';
if strcmp(density, 'raw')
    rho = [rows.rho_raw_kg_m3]';
    slope = [use.slope_raw]';
end
var_dm = ([use.u_lndm]'/log(10)).^2;
b = 0;
converged = false;
for iteration = 1:100
    v = (slope-b).^2.*var_dm;
    zero = ~(v > 0);
    v(zero) = slope(zero).^2.*var_dm(zero);
    try
        fit = INV.POWER_FIT(dm, rho, diag(v), cfg);
    catch err
        % A refused fit was attempted, so it is recorded as not converged
        if startsWith(err.identifier, 'sootMosaic:POWER_FIT')
            r.converged = 0;
            return
        end
        rethrow(err);
    end
    moved = abs(fit.theta(2)-3-b);
    b = fit.theta(2)-3;
    % Change of the slope below which the iteration stops, numerical
    if moved <= 1e-10, converged = true; break; end
end
r.converged = double(converged);
if ~converged, return; end
sd = sqrt(diag(fit.covariance));
r.log10_rho_ref = fit.theta(1);
r.log10_rho_ref_sd = sd(1);
r.rho_ref_kg_m3 = fit.rho_ref_kg_m3;
r.Dm = fit.theta(2);
r.Dm_sd = sd(2);
r.log10_rho_ref_Dm_cov = fit.covariance(1, 2);
r.rho_100_kg_m3 = fit.rho_100_kg_m3;
r.chi2 = fit.chi2;
r.dof = fit.dof;
end

% ---------------------------------------------------------------------- %
% Doubtful scans and run record

function names = quality_flags(cfg)
% Flags that list a scan as doubtful, with the reasons of PEAK_CURVE for a...
    % ...highest point that is no peak where the smooth curve is in use
names = {'clipped', 'dispersion', 'not_converged', 'flat_fit', 'weak_scan', ...
    'large_peak', 'below_counter_plateau', 'k_out_of_range', 'no_record'};
if is_smooth(cfg)
    names = [names, {'strength_at_end', 'highest_at_lower_end', ...
        'highest_at_upper_end', 'no_counts', 'no_usable_counts', 'scan_failed', ...
        'bracket_failed', 'record_incomplete'}];
end
end

function t = doubtful_table(rows, cfg)
% Scans that carry a quality flag with the flags as their reasons. They keep...
    % ...their rows, the list is for a second look
names = quality_flags(cfg);
scan = rows(strcmp(rows.row, 'scan'), :);
reasons = cellfun(@(f) strjoin(reshape(intersect(strsplit(f, ' '), names, ...
    'stable'), 1, []), ' '), scan.flags, 'UniformOutput', false);
keep = ~cellfun(@isempty, reasons);
t = table(scan.sweep_key(keep), scan.day(keep), scan.setpoint_nm(keep), ...
    scan.scan_key(keep), scan.dm_nm(keep), scan.rho_kg_m3(keep), ...
    reasons(keep), 'VariableNames', {'sweep_key', 'day', 'setpoint_nm', ...
    'scan_key', 'dm_nm', 'rho_kg_m3', 'reasons'});
end

function record = run_record(cfg, input, rows, sweeps, labels)
% Settings read, input digests, the number of scan rows per flag (setpoint...
    % ...rows for single_scan, which only a step carries), the charge laws...
    % ...and recorded particle polarities, the curve of k(dm) and the...
    % ...source of its uncertainty, which the intervals leave out
names = [quality_flags(cfg), {'single_scan', 'k_resolution_missing'}];
counts = zeros(size(names));
for k = 1:numel(names)
    kind = 'scan';
    if strcmp(names{k}, 'single_scan'), kind = 'setpoint'; end
    text = rows.flags(strcmp(rows.row, kind));
    counts(k) = nnz(cellfun(@(f) any(strcmp(strsplit(f, ' '), names{k})), text));
end
settings = struct('rho_bounds_kg_m3', cfg.grid.rho_bounds_kg_m3, ...
    'row_group_bins', cfg.tandem.row_group_bins, ...
    'interval_level', cfg.averaging.interval_level, ...
    'reference_dm_nm', cfg.tandem.power_law.reference_dm_nm, ...
    'tee_length_cm', cfg.dma_scan.tee_length_cm, ...
    'split_length_cm', cfg.dma_scan.split_length_cm, ...
    'dead_time_unit', cfg.observation.dead_time_unit, ...
    'flag_limits', flag_limits());
[settings.charge_models, settings.particle_polarities] = charging_settings(sweeps);
settings.cpc_efficiency_model = cfg.cpc.efficiency_model;
scan = strcmp(rows.row, 'scan');
populations = struct('scans_compared', nnz(isfinite(rows.two_gain_1(scan))), ...
    'two_supported', nnz(rows.populations_1(scan) == 2), ...
    'two_at_charge_position', nnz(isfinite(rows.charge_position_e(scan))));
% One diameter and resolution, only the source of the uncertainty is read
[~, ~, ~, ~, k_source] = INV.CALIB_K(100e-9, cfg, [18, 18]);
settings.k_curve = labels.curve;
settings.k_enabled = labels.enabled;
settings.k_uncertainty_mode = labels.uncertainty_mode;
settings.k_uncertainty_source = k_source.uncertainty_source;
settings.k_part_names = k_source.part_names;
settings.k_part_variables = k_source.part_variables;
settings.k_part_variances = k_source.part_variances;
settings.k_uncertainty_applied = false;
notes = {['The AAC transfer function, scan mixing, impactor and size ' ...
    'distribution across the setpoint are not used.'], ...
    'The uncertainty of the charge fractions is not included.'};
if any(strcmp(k_source.uncertainty_source, {'none', 'disabled'}))
    notes{end+1} = 'No uncertainty of k(dm) is configured, none enters the intervals.';
elseif strcmp(k_source.uncertainty_source, 'curve_parts')
    notes{end+1} = ['The columns k_sd_rel and k_part hold the uncertainty of ' ...
        'k(dm), with variables shared by every row. Those of a setpoint with ' ...
        'several scans are approximate, the scan rows are exact. The intervals ' ...
        'and power laws hold the fit and repeat terms only.'];
else
    notes{end+1} = ['An uncertainty of k(dm) is configured and not applied, ' ...
        'the intervals and power laws hold the fit and repeat terms only. ' ...
        'k_sd_rel of a setpoint whose scans differ in it is approximate.'];
end
if is_smooth(cfg)
    settings.peak_curve = cfg.tandem.peak_curve;
    point = strcmp(rows.row, 'setpoint');
    settings.setpoints_without_size = nnz(isnan(rows.dm_nm(point)));
    settings.omitted_seconds = sum(rows.omitted_seconds_1(scan), 'omitnan');
    settings.omitted_counts = sum(rows.omitted_counts_1(scan), 'omitnan');
    notes{2} = ['The limits of a setpoint hold two alternatives of the charge ' ...
        'fractions, another table and the shares measured on soot from 70 to ' ...
        '309 nm, held constant outside.'];
    notes = regexprep(notes, ['[.,] [Tt]he intervals and power laws hold the ' ...
        'fit and repeat terms only'], '');
    notes{end+1} = ['The size is the highest point of a smooth curve whose ends ' ...
        'are drawn to zero. Losses and counting efficiency are not used. The ' ...
        'intervals of the power laws hold the scatter of the points alone, and ' ...
        'the shared parts of the size and of k(dm) stand in the setpoint rows. ' ...
        'A single scan has no interval.'];
end
record = struct('sweeps', {{sweeps.key}}, 'scan_rows', nnz(strcmp(rows.row, 'scan')), ...
    'setpoint_rows', nnz(strcmp(rows.row, 'setpoint')), 'flag_names', {names}, ...
    'flag_counts', counts, 'populations', populations, 'settings', settings, ...
    'notes', {notes}, ...
    'input', input_digests(input));
end

function [models, polarities] = charging_settings(sweeps)
% Charge laws and particle polarities of the scans with a record, each...
    % ...listed once
models = {};
polarities = {};
for s = 1:numel(sweeps)
    for j = 1:numel(sweeps(s).scans)
        c = sweeps(s).scans(j).config;
        if isempty(c), continue; end
        models = union(models, {c.charging.model});
        polarities = union(polarities, {c.scan.particle_polarity});
    end
end
end

function out = input_digests(input)
% Campaign input digests and scan states, empty for supplied sweeps
out = struct('table', [], 'manifest', [], 'ledger', [], 'schema', [], ...
    'databases', [], 'exports', [], 'scans', []);
if isempty(input), return; end
for name = {'table', 'manifest', 'ledger', 'schema', 'databases', 'exports'}
    out.(name{1}) = input.(name{1});
end
flows = {'dma_aerosol_flow_lpm', 'dma_sheath_flow_lpm', ...
    'dma_excess_flow_lpm', 'impactor_flow_lpm', ...
    'dma_aerosol_flow_lpm_source', 'dma_sheath_flow_lpm_source'};
out.scans = repmat(struct('scan_key', '', 'state', struct(), 'reason', ''), ...
    size(input.scans));
for k = 1:numel(input.scans)
    scan = input.scans(k);
    out.scans(k).scan_key = scan.scan_key;
    for name = flows
        value = scan.state.(name{1});
        if endsWith(name{1}, '_source') && ~any(strcmp(value, ...
                {'instrument_record', 'calibrator', 'campaign', ...
                'default', 'config', 'derived', 'registry', 'profile', ...
                'unavailable'}))
            value = 'unavailable';
        end
        out.scans(k).state.(name{1}) = value;
    end
    switch scan.reason
        case ''
            reason = '';
        case 'excluded in the campaign table'
            reason = 'excluded in the campaign table';
        case 'link_unresolved'
            reason = 'link unresolved';
        case 'F3: no complete raw record, MCC-off export as fallback'
            reason = 'no complete raw record, uncorrected export used';
        case 'no complete raw record, export not read'
            reason = 'no complete raw record, export not read';
        case 'X6: no complete raw record and no MCC-off export'
            reason = 'no complete raw record or uncorrected export';
        otherwise
            reason = 'scan unavailable';
    end
    out.scans(k).reason = reason;
end
end

% ---------------------------------------------------------------------- %
% Helpers

function value = get_field(s, name, default)
% Field of a structure, the default when absent or empty
value = default;
if isstruct(s) && isfield(s, name) && ~isempty(s.(name)), value = s.(name); end
end

function fail(reason, message)
error(['sootMosaic:main_peak_tandem:' reason], '%s', message);
end
