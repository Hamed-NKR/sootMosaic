function [grid, info] = GRID_RULE(obs, cfg, rho_kg_m3, draw, ...
        aac_setpoints_m, opts)
% "GRID_RULE" selects diameter support from expected-count kernel columns.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     obs: Route A observation with sample_volume_cm3 for the support test,...
%         ...or a cell of such observations, one per accepted scan
%     cfg: Resolved scan settings, nozzle registry and grid rules, or a...
%         ...cell with one configuration per observation
%     rho_kg_m3: Condition density, scalar or function of mobility size (m)
%     draw: Optional physical kernel draw, as for KERNEL_1D, or a structure...
%         ...array with one element per observation
%     aac_setpoints_m: Optional aerodynamic setpoints for a 2D partial grid,...
%         ...one vector or a cell with one vector per observation
%     opts: Optional structure. coordinates is da_dm (default) for a grid...
%         ...in [da dm] (nm) or rho_dm for a grid in [rho dm] with rho in...
%         ...kg/m3 and dm in nm. cover_window true adds cells at the...
%         ...support spacing down to and up to the recorded scan window...
%         ...where the support ends inside it, as for a record whose first...
%         ...bins are left out of its voltage history (default false)
% Outputs:
%     grid: Log grid (nm), or partial 2D grid with density bounds. Several...
%         ...scans give the union of their mobility supports on one lattice
%     info: Impactor, separate cut and sharpness cases, support diagnostic...
%         ...and reporting bands (m). A floor never removes kernel cells....
%         ...Several scans keep every scan result in info.scans and report...
%         ...the probe and impactor fields of the first. For a 2D grid,...
%         ...info.mask is a function of a full 2D grid that returns the...
%         ...cells inside the density bounds. In rho_dm coordinates the...
%         ...mask also requires, for at least one scan, an aerodynamic...
%         ...diameter inside the AAC span of that scan, so gaps between the...
%         ...spans of separate scans stay empty. info.da_span_m is the...
%         ...envelope of the spans and bounds the grid, and info.da_spans_m...
%         ...holds the span of each scan
% ----------------------------------------------------------------------- %
% Method: Sipkens et al. (2020, part I, Sec. 2.2, Eqs. 23 and 28);...
%     ...Johnson et al. (2018, Eqs. 1 and 7); 3082 manual (2016, Eq. B-1,...
%     ...Table 2-10); Sipkens and Corbin (2025, Eqs. 10, 27 and 28) for the...
%     ...rho_dm coordinates. Support and convergence rules are described in...
%     ...config/main_inv/DEFAULTS.md, sections 7 and 12.

if nargin < 4, draw = struct(); end
if nargin < 5, aac_setpoints_m = []; end
if nargin < 6, opts = struct(); end
cover = false;
if isstruct(opts) && isscalar(opts) && isfield(opts, 'cover_window')
    cover = opts.cover_window;
    opts = rmfield(opts, 'cover_window');
    if ~islogical(cover) || ~isscalar(cover)
        fail('Options', 'cover_window must be a logical scalar.');
    end
end
opts = kernel_options(opts, {'coordinates'}, 'GRID_RULE');
many = iscell(obs);
if ~many, obs = {obs}; cfg = {cfg}; end
n = numel(obs);
if ~iscell(cfg) || numel(cfg) ~= n
    fail('Scans', 'Require one configuration for each observation.');
end
if ~isstruct(draw) || ~(isscalar(draw) || numel(draw) == n)
    fail('Draw', 'Require one kernel draw or one draw for each observation.');
end
if iscell(aac_setpoints_m)
    if numel(aac_setpoints_m) ~= n
        fail('AACRange', 'Require one setpoint vector for each observation.');
    end
else
    aac_setpoints_m = repmat({aac_setpoints_m}, n, 1);
end
two_d = ~isempty(aac_setpoints_m{1});
cores = cell(n, 1);
singles = cell(n, 1);
cs = cell(n, 1);
draws = cell(n, 1);
for i = 1:n
    one = draw(1);
    if ~isscalar(draw), one = draw(i); end
    [singles{i}, cores{i}, cs{i}, draws{i}] = mobility_support( ...
        obs{i}, cfg{i}, rho_kg_m3, one, two_d, cover);
    if isempty(aac_setpoints_m{i}) == two_d
        fail('AACRange', 'Every observation needs setpoints, or none.');
    end
end
grid = singles{1};
info = cores{1};
if n > 1
    [grid, info] = combine_scans(singles, cores, cfg, two_d);
end
info.tail_band_m = [info.window_band_m(2), grid.edges{1}(end)*1e-9];
density = [];
mask = [];
if two_d
    [grid, density, mask, da_span, spans] = grid_2d(grid, aac_setpoints_m, ...
        cs, draws, cfg{1}, opts.coordinates);
    info.da_span_m = da_span;
    info.da_spans_m = spans;
end
info.full_density_kg_m3 = density;
info.mask = mask;
info.coordinates = opts.coordinates;
if n > 1, info.scans = cores; end
end

function [grid, core, c, physical_draw] = mobility_support(obs, cfg, ...
        rho_kg_m3, draw, two_d, cover)
% Mobility support of one scan from its expected-count kernel columns
require_recorded(cfg, {'instruments.impactor_nozzle_cm', ...
    'instruments.impactor_flow_lpm', 'scan.impactor_d50_nm', ...
    'scan.window_min_nm', 'scan.window_max_nm', ...
    'scan.dma_temperature_deg_c', 'scan.dma_pressure_kpa'}, 'GRID_RULE');
if ~strcmp(cfg.grid.range_rule, 'kernel_support') || ...
        ~isempty(cfg.grid.d_min_nm) || ~isempty(cfg.grid.d_max_nm)
    fail('RangeRule', 'Grid limits are selected from kernel support.');
end
[c, physical_draw] = kernel_settings(cfg, draw, 'GRID_RULE');
nozzle_m = positive(c.si.instruments.impactor_nozzle_cm, 'nozzle');
flow = positive(c.si.instruments.impactor_flow_lpm, 'impactor flow');
logged = positive(c.si.scan.impactor_d50_nm, 'logged impactor D50');
t = positive(c.si.scan.dma_temperature_deg_c, 'temperature');
p = positive(c.si.scan.dma_pressure_kpa, 'pressure');
if ~isfield(c.si, 'impactor_entry') || isempty(c.si.impactor_entry)
    fail('Nozzle', 'The recorded nozzle has no complete registry entry.');
end
entry = c.si.impactor_entry.constants;
if ~isscalar(entry.nozzle_cm) || abs(entry.nozzle_cm-nozzle_m) > 1e-12
    fail('Nozzle', 'The resolved nozzle and registry entry disagree.');
end
if ~isfield(entry, 'stk50') || numel(entry.flow_range_lpm) ~= 2 || ...
        any(~isfinite(entry.flow_range_lpm)) || any(entry.flow_range_lpm <= 0)
    fail('Nozzle', 'Require the published nozzle flow range and Stk50.');
end
[mu, ~, ~, params] = INV.GAS(t, p, [], c);
% Solving Eq. B-1 with slip at the aerodynamic diameter
target = 9*pi*mu*nozzle_m^3*entry.stk50 / ...
    (4*params.constants.rho_aero_ref_kg_m3*flow);
lo = 1e-10;
hi = 1e-2;
for k = 1:80
    mid = sqrt(lo*hi);
    [~, ~, cc] = INV.GAS(t, p, mid, c);
    if mid^2*cc < target, lo = mid; else, hi = mid; end
end
d50 = sqrt(lo*hi);
sharpness = positive(cfg.penetration.impactor_sharpness_1, 'impactor sharpness');
impactor = struct('d50_m', d50, 'cut_factor_1', 1, ...
    'sharpness_1', sharpness, 'rho_kg_m3', rho_kg_m3);
outside = flow < entry.flow_range_lpm(1) || flow > entry.flow_range_lpm(2);
cases = repmat(impactor, 1, 4*outside);
if outside
    cut = cfg.penetration.impactor_cut_factor_range;
    sharp = cfg.penetration.impactor_sharpness_range;
    if numel(cut) ~= 2 || numel(sharp) ~= 2 || ...
            any(~isfinite([cut(:); sharp(:)])) || any([cut(:); sharp(:)] <= 0)
        fail('Sensitivity', 'Require two positive cut and sharpness endpoints.');
    end
    cases(1).cut_factor_1 = cut(1);
    cases(2).cut_factor_1 = cut(2);
    cases(3).sharpness_1 = sharp(1);
    cases(4).sharpness_1 = sharp(2);
end
window = [positive(cfg.si.scan.window_min_nm, 'window minimum'), ...
    positive(cfg.si.scan.window_max_nm, 'window maximum')];
if window(2) <= window(1), fail('Window', 'Window limits must increase.'); end
ppd = positive(cfg.grid.points_per_decade, 'grid resolution');
if two_d
    ppd = positive(cfg.grid.grid2d_points_per_decade, '2D resolution');
end
tol = positive(cfg.grid.support_threshold, 'support threshold');
if tol >= 1, fail('Threshold', 'Support threshold must be below one.'); end
if ~isfield(obs, 'sample_volume_cm3') || ...
        numel(obs.sample_volume_cm3) ~= numel(obs.values)
    fail('Exposure', 'The support test requires the original bin exposures.');
end
probe_obs = obs;
% Preserving the raw-route guard before using expected-count support
if ~isfield(obs, 'reduced') || ~isequal(obs.reduced, false) || ...
        ~isfield(obs, 'route') || ~strcmp(obs.route, 'A') || ...
        ~any(strcmp(obs.quantity, {'raw counts', 'raw concentration'}))
    fail('ReducedObservation', 'Kernel support requires a raw route A observation.');
end
probe_obs.quantity = 'raw counts';
probe_obs.values = zeros(size(obs.values));
support_impactor = impactor;
% The lowest density bound gives the widest support of a 2D grid
if two_d
    support_impactor.rho_kg_m3 = min(cfg.grid.rho_bounds_kg_m3);
end
low_log = floor(log10(window(1)*1e9)*ppd)/ppd-0.3;
high_log = ceil(log10(window(2)*1e9)*ppd)/ppd+0.6;
resolved = false;
for attempt = 1:12
    centers = 10.^(low_log:(1/ppd):high_log);
    candidate = INV.Grid({centers});
    a = INV.KERNEL_1D(candidate, probe_obs, cfg, support_impactor, draw);
    signal = sum(a, 1);
    peak = max(signal);
    if ~isfinite(peak) || peak <= 0
        fail('NoSupport', 'The expected-count kernel has no positive support.');
    end
    signals = zeros(numel(cases)+1, numel(signal));
    signals(1, :) = signal;
    nominal = kernel_impactor(candidate.elements*1e-9, [], c, ...
        support_impactor, 'GRID_RULE');
    for j = 1:numel(cases)
        variant = cases(j);
        variant.rho_kg_m3 = support_impactor.rho_kg_m3;
        penetration = kernel_impactor(candidate.elements*1e-9, [], c, ...
            variant, 'GRID_RULE');
        signals(j+1, :) = signal.*(penetration./nominal).';
    end
    active = signal > tol*peak;
    first = find(active, 1);
    last = find(active, 1, 'last');
    pad = max(2, ceil(0.3*ppd));
    lower_ok = first >= 3;
    upper_ok = last <= numel(centers)-pad;
    for j = 2:size(signals, 1)
        case_peak = max(signals(j, :));
        if ~isfinite(case_peak) || case_peak <= 0
            fail('NoSupport', 'An impactor case has no finite positive support.');
        end
        use = signals(j, :) > tol*case_peak;
        lower_ok = lower_ok && find(use, 1) >= 3;
        upper_ok = upper_ok && find(use, 1, 'last') <= numel(centers)-pad;
    end
    if lower_ok && upper_ok
        resolved = true;
        break;
    end
    if ~lower_ok, low_log = low_log-0.3; end
    if ~upper_ok, high_log = high_log+0.6; end
end
if ~resolved, fail('SupportSearch', 'Support did not close within the search range.'); end
selected = first-1:last+1;
if cover
    % Cells of the candidate lattice down to and up to the window edges (nm)
    selected = min(selected(1), find(centers <= window(1)*1e9, 1, 'last')): ...
        max(selected(end), find(centers >= window(2)*1e9, 1, 'first'));
end
grid = INV.Grid({centers(selected)});
support_nm = centers([first, last]);
case_grids = cell(numel(cases), 1);
for j = 1:numel(cases)
    use = signals(j+1, :) > tol*max(signals(j+1, :));
    ids = find(use, 1)-1:find(use, 1, 'last')+1;
    case_grids{j} = INV.Grid({centers(ids)});
end
floor_m = cfg.si.report.d_floor_nm;
if isempty(floor_m), floor_m = window(1); end
if ~isscalar(floor_m) || ~isfinite(floor_m) || ...
        floor_m < window(1) || floor_m >= window(2)
    fail('Floor', 'The reporting floor must lie inside the scan window.');
end
cap = positive(cfg.si.report.d_cap_nm, 'reporting cap');
core = struct('impactor', impactor, 'sensitivity_cases', cases, ...
    'sensitivity_mobility_grids', {case_grids}, ...
    'outside_nozzle_range_1', outside, 'd50_relative_difference_1', d50/logged-1, ...
    'd50_mismatch_1', abs(d50/logged-1) > cfg.checks.impactor_d50_rel_tol, ...
    'support_centers_nm', support_nm, 'probe_centers_nm', centers, ...
    'relative_column_sum_1', signal/peak, ...
    'window_band_m', [floor_m, window(2)], ...
    'above_window_band_m', [window(2), max(window(2), cap)], ...
    'article_floor_m', window(1));
end

function [grid, info] = combine_scans(grids, cores, cfg, two_d)
% Union of the mobility supports of several scans on one lattice
ppd = cfg{1}.grid.points_per_decade;
if two_d, ppd = cfg{1}.grid.grid2d_points_per_decade; end
for i = 2:numel(cfg)
    other = cfg{i}.grid.points_per_decade;
    if two_d, other = cfg{i}.grid.grid2d_points_per_decade; end
    if other ~= ppd
        fail('Scans', 'All scans must use one grid resolution.');
    end
end
if any(cellfun(@(c) numel(c.sensitivity_cases), cores) ~= ...
        numel(cores{1}.sensitivity_cases))
    fail('Scans', 'All scans must have the same impactor sensitivity cases.');
end
info = cores{1};
grid = union_lattice(grids, ppd);
for j = 1:numel(info.sensitivity_mobility_grids)
    parts = cellfun(@(c) c.sensitivity_mobility_grids{j}, cores, ...
        'UniformOutput', false);
    info.sensitivity_mobility_grids{j} = union_lattice(parts, ppd);
end
supports = cell2mat(cellfun(@(c) c.support_centers_nm(:).', cores, ...
    'UniformOutput', false));
info.support_centers_nm = [min(supports(:, 1)), max(supports(:, 2))];
bands = cell2mat(cellfun(@(c) c.window_band_m, cores, 'UniformOutput', false));
info.window_band_m = [min(bands(:, 1)), max(bands(:, 2))];
bands = cell2mat(cellfun(@(c) c.above_window_band_m, cores, ...
    'UniformOutput', false));
info.above_window_band_m = [min(bands(:, 1)), max(bands(:, 2))];
info.article_floor_m = min(cellfun(@(c) c.article_floor_m, cores));
info.outside_nozzle_range_1 = any(cellfun(@(c) c.outside_nozzle_range_1, cores));
info.d50_relative_difference_1 = cellfun(@(c) c.d50_relative_difference_1, cores);
info.d50_mismatch_1 = any(cellfun(@(c) c.d50_mismatch_1, cores));
end

function g = union_lattice(grids, ppd)
% One log lattice with the given resolution covering all supports
first = min(cellfun(@(g) log10(g.edges{1}(1)), grids));
last = max(cellfun(@(g) log10(g.edges{1}(end)), grids));
count = ceil((last-first)*ppd-1e-9)+1;
g = INV.Grid({10.^(first+(0:count-1)/ppd)});
end

function [grid, density, mask, da_span, spans] = grid_2d(dm_grid, setpoints, cs, ...
        draws, cfg, coordinates)
% Partial grid in [da dm] or [rho dm] from the AAC extent and density bounds
if any(cellfun(@(v) ~isnumeric(v) || ~isreal(v) || isempty(v) || ...
        any(~isfinite(v(:)) | v(:) <= 0), setpoints))
    fail('AACRange', 'Require positive aerodynamic setpoints.');
end
ppd = positive(cfg.grid.grid2d_points_per_decade, '2D resolution');
spans = zeros(numel(cs), 2);
for i = 1:numel(cs)
    spans(i, :) = aac_extent(setpoints{i}(:), cs{i}, draws{i});
end
da_span = [min(spans(:, 1)), max(spans(:, 2))];
bounds = cfg.grid.rho_bounds_kg_m3;
if numel(bounds) ~= 2 || any(~isfinite(bounds)) || ...
        bounds(1) <= 0 || bounds(2) <= bounds(1)
    fail('DensityBounds', 'Require positive increasing density bounds.');
end
mask = @(g) support_mask(g, coordinates, cs, bounds, spans);
if strcmp(coordinates, 'da_dm')
    na = max(2, ceil(log10(da_span(2)/da_span(1))*ppd)+1);
    full = INV.Grid({logspace(log10(da_span(1)*1e9), ...
        log10(da_span(2)*1e9), na), dm_grid.edges{1}});
    s = cs{1}.si.scan;
    density = INV.RHO_EFF(full.elements(:, 1)*1e-9, ...
        full.elements(:, 2)*1e-9, s.aac_temperature_deg_c, s.aac_pressure_kpa, cs{1});
else
    nr = max(2, ceil(log10(bounds(2)/bounds(1))*ppd)+1);
    full = INV.Grid({logspace(log10(bounds(1)), log10(bounds(2)), nr), ...
        dm_grid.edges{1}});
    density = full.elements(:, 1);
end
grid = full.partial(mask(full));
end

function keep = support_mask(g, coordinates, cs, bounds, spans)
% Cells of a full 2D grid with a density inside the bounds, in rho_dm...
    % ...coordinates also with an aerodynamic diameter inside the AAC span
if ~isa(g, 'INV.Grid') || isa(g, 'INV.PartialGrid') || g.dim ~= 2
    fail('Mask', 'The support mask takes a full two-dimensional grid.');
end
keep = false(g.Ne, 1);
dm = g.elements(:, 2)*1e-9;
for i = 1:numel(cs)
    s = cs{i}.si.scan;
    if strcmp(coordinates, 'da_dm')
        rho = INV.RHO_EFF(g.elements(:, 1)*1e-9, dm, s.aac_temperature_deg_c, ...
            s.aac_pressure_kpa, cs{i});
        ok = rho >= bounds(1) & rho <= bounds(2);
    else
        rho = g.elements(:, 1);
        ok = rho >= bounds(1)*(1-1e-12) & rho <= bounds(2)*(1+1e-12);
        da = nan(g.Ne, 1);
        da(ok) = da_from_rho(rho(ok), dm(ok), s.aac_temperature_deg_c, ...
            s.aac_pressure_kpa, cs{i});
        ok = ok & da >= spans(i, 1) & da <= spans(i, 2);
    end
    keep = keep | ok;
end
end

function span = aac_extent(setpoints, c, draw)
% Mapping the support of the transfer model in relaxation time to diameter
require_recorded(c, {'scan.aac_temperature_deg_c', 'scan.aac_pressure_kpa', ...
    'scan.aac_sample_flow_lpm', 'scan.aac_sheath_flow_lpm'}, 'GRID_RULE');
s = c.si.scan;
ends = [min(setpoints), max(setpoints)]*draw.aac_sizing_scale_1;
span = zeros(1, 2);
for j = 1:2
    [mu, ~, cc, params] = INV.GAS(s.aac_temperature_deg_c, ...
        s.aac_pressure_kpa, ends(j), c);
    tau = params.constants.rho_aero_ref_kg_m3*ends(j)^2*cc/(18*mu);
    [~, meta] = INV.TFER_AAC(tau, ends(j), ends(j), c, 'grid extent', ...
        1, draw.aac_width_scale_1, draw.aac_sheath_scale_1, ...
        draw.aac_transmission_scale_1);
    target = meta.tau_set_s*meta.support_ratio(j);
    if target <= 0, fail('AACRange', 'AAC lower support reaches zero relaxation time.'); end
    lo = ends(j)/100;
    hi = ends(j)*100;
    for k = 1:80
        mid = sqrt(lo*hi);
        [~, ~, cm] = INV.GAS(s.aac_temperature_deg_c, s.aac_pressure_kpa, mid, c);
        value = params.constants.rho_aero_ref_kg_m3*mid^2*cm/(18*mu);
        if value < target, lo = mid; else, hi = mid; end
    end
    span(j) = sqrt(lo*hi);
end
end

function value = positive(value, label)
if ~isnumeric(value) || ~isreal(value) || ~isscalar(value) || ...
        ~isfinite(value) || value <= 0
    fail('Input', ['Require a positive ' label '.']);
end
end

function fail(reason, message)
error(['sootMosaic:GRID_RULE:' reason], '%s', message);
end
