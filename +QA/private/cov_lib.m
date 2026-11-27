function lib = cov_lib()
% "cov_lib" returns handles to synthetic scan helpers of the coverage suite.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     none
% Outputs:
%     lib: Struct of function handles. configuration builds a resolved...
%         ...+INV configuration, grid a midpoint log grid, population...
%         ...and shape a distribution on a grid, poisson exact Poisson...
%         ...counts, wilson Wilson (1927) score limits and prepare, draw...
%         ...and invert the synthetic scan chain used by every case
% ----------------------------------------------------------------------- %
% Method: Wilson (1927) score interval; Sipkens et al. (2020, part I, p. 8)...
%     ...for data generated on a finer grid than the one inverted;...
%     ...Hoermann (1993) transformed rejection for Poisson counts.
% Reimplementation from the published methods. Synthetic values only.

% Handles of every helper by name
lib = struct('configuration', @configuration, 'grid', @midpoint_grid, ...
    'population', @population, 'shape', @shape, 'poisson', @poisson, ...
    'wilson', @wilson, 'impactor', @impactor, 'raw_scan', @raw_scan, ...
    'prepare', @prepare, 'draw', @draw_counts, 'invert', @invert, ...
    'seed', @case_seed, 'row', @row, 'case', @case_entry, ...
    'analyze', @analyze, 'cover', @cover, 'kernel_draws', @kernel_draws, ...
    'add_pool', @add_pool, 'draw_kernel_error', @draw_kernel_error, ...
    'mc_statistics', @mc_statistics, 'screen', @screen, ...
    'level_value', @level_value, 'with_screen', @with_screen, ...
    'kernel', @kernel, 'limit', @limit, 'rule_draws', @rule_draws, ...
    'example_path', @example_path, 'overrides', @overrides, ...
    'procedure', @procedure, 'changes', @changes, ...
    'screen_reason', @screen_reason, ...
    'population_decision', @population_decision);
end

function r = row(key, name, product, kind)
% Row of the catalog. kind is interval, bound, rule or pending. Interval...
%     ...and bound rows carry cases (prepare and run handles), rule rows...
%     ...a run handle, pending rows the text of what they wait for. evidence...
%     ...of a rule row is statistical (a rate or a median that reduced...
%     ...draws cannot judge) or deterministic (failures count at every level)
r = struct('key', key, 'name', name, 'product', product, 'kind', kind, ...
    'cases', struct('key', {}, 'name', {}, 'statistics', {}, ...
    'prepare', {}, 'run', {}, 'withholding', {}), 'run', [], ...
    'needs', '', 'inputs', '', 'acceptance', '', 'evidence', 'statistical');
end

function c = case_entry(key, name, statistics, prepare, run, withholding)
% One scenario of an interval row. prepare(level) returns the shared...
%     ...state and run(state, seed, level) one draw, hits per statistic...
%     ...(1 covered, 0 missed, NaN not reported) and an info structure...
%     ...whose field withheld_reason names why intervals were not reported....
%     ...withholding is optional, a structure with the statistics whose...
%     ...withholding is expected and the reasons accepted for it
if nargin < 6 || isempty(withholding)
    withholding = struct('statistics', {{}}, 'reasons', {{}});
end
c = struct('key', key, 'name', name, 'statistics', {statistics}, ...
    'prepare', prepare, 'run', run, 'withholding', withholding);
end

function reason = screen_reason(pf, cfg)
% Reason why the window moments withhold the GM and GSD intervals of a...
%     ...scan, in the order of the checks of INV.MOMENTS, empty when none
reason = '';
if ~pf.population_test.resolved_1
    reason = 'screen unresolved';
elseif pf.population_test.rejected_1
    reason = 'second population';
elseif pf.one_population.above_top_fraction_1 > cfg.moments.edge_fraction_max
    reason = 'tail above top';
end
end

function out = population_decision(scenes)
% Decision of a population-test rule from its scenes, a struct array with...
%     ...key, kind (false or detect), required, rejected and unresolved...
%     ...counts and draws. Required scenes need every test resolved before...
%     ...a rate is judged. False rejection at most 0.02, detection at least...
%     ...0.90 of the draws
out = struct('pass', true, 'incomplete', false, 'incomplete_reason', '');
missing = {};
for k = 1:numel(scenes)
    s = scenes(k);
    if ~s.required, continue; end
    % An unresolved required test leaves the rule undecided
    if s.unresolved > 0
        missing{end+1} = sprintf('%s %d of %d unresolved', s.key, ...
            s.unresolved, s.draws); %#ok<AGROW>
        continue;
    end
    rate = s.rejected/s.draws;
    if strcmp(s.kind, 'false')
        out.pass = out.pass && rate <= 0.02;
    else
        out.pass = out.pass && rate >= 0.90;
    end
end
% Incomplete rules do not pass
if ~isempty(missing)
    out.incomplete = true;
    out.pass = false;
    out.incomplete_reason = strjoin(missing, ', ');
end
end

function path = example_path()
% Example configuration file of the package
root = fileparts(fileparts(which('INV.GAS')));
path = fullfile(root, 'config', 'main_inv', 'main_inv_config.example.json');
end

function cfg = procedure(lv)
% Procedure configuration as supplied, resolved without the synthetic scan...
%     ...and without any override. The gate record certifies this one
path = level_value(lv, 'config_path', '');
if isempty(path), path = example_path(); end
cfg = UTILS.LOAD_MAIN_INV_CONFIG(path);
end

function list = overrides(supplied, effective)
% Settings the suite replaces, each with its supplied value, its effective...
%     ...value at the reference synthetic scan and its scope. supplied is...
%     ...the procedure configuration, effective the execution configuration...
%     ...of the reference scan. Settings that change per case or per stage...
%     ...are listed again with the case (results.case_overrides)
data = synthetic_data(2.5, [15, 700]);
% Acquisition of the synthetic scan, one entry per setting
scan = strcat('scan.', fieldnames(data.scan))';
per_case = {'scan.dma_sheath_flow_lpm', 'scan.dma_excess_flow_lpm', ...
    'scan.window_min_nm', 'scan.window_max_nm'};
paths = [scan, {'instruments.impactor_nozzle_cm', ...
    'instruments.impactor_flow_lpm', 'penetration.tubes', ...
    'charging.temperature_deg_c', 'scan_response.enabled', ...
    'cpc.unity_bound_citation', 'cpc.unity_bound_max_deficit', ...
    'cpc.unity_bound_min_diameter_nm', 'mode', 'rng_seed', ...
    'peak_fit.max_populations'}];
list = struct('path', {}, 'supplied', {}, 'effective', {}, 'scope', {});
for k = 1:numel(paths)
    % Scope of the setting
    scope = 'every case';
    if any(strcmp(paths{k}, per_case))
        scope = 'reference scan, set per case';
    elseif strcmp(paths{k}, 'charging.temperature_deg_c')
        scope = 'every case, from the scan temperature';
    elseif strcmp(paths{k}, 'peak_fit.max_populations')
        scope = 'reference scan, set per case and stage';
    end
    list(end+1) = struct('path', paths{k}, 'supplied', ...
        {value_at(supplied, paths{k})}, 'effective', ...
        {value_at(effective, paths{k})}, 'scope', scope); %#ok<AGROW>
end
end

function list = changes(supplied, effective, paths, scope, every)
% Entries of the settings whose effective value differs from the supplied...
%     ...one, with their scope. With every true each listed setting is...
%     ...recorded, as the values of one execution stage
if nargin < 5, every = false; end
list = struct('path', {}, 'supplied', {}, 'effective', {}, 'scope', {});
for k = 1:numel(paths)
    a = value_at(supplied, paths{k});
    b = value_at(effective, paths{k});
    if every || ~isequaln(a, b)
        list(end+1) = struct('path', paths{k}, 'supplied', {a}, ...
            'effective', {b}, 'scope', scope); %#ok<AGROW>
    end
end
end

function v = value_at(s, path)
% Value at a dotted field path, empty when a field is absent
v = [];
parts = strsplit(path, '.');
for k = 1:numel(parts)
    if ~isstruct(s) || ~isfield(s, parts{k}), return; end
    s = s.(parts{k});
end
v = s;
end

function data = synthetic_data(sheath_lpm, window_nm, record)
% Acquisition of the synthetic scan, instruments and sample tube. record is...
%     ...optional, the scan fields of a recorded count array (mode, holds,...
%     ...ramp, voltages, delay, bin time and counting flow)
% Synthetic scan with its flows, temperatures, pressures, timing and voltage...
    % ...limits
data.scan = struct('dma_aerosol_flow_lpm', 0.3, ...
    'dma_sheath_flow_lpm', sheath_lpm, ...
    'dma_excess_flow_lpm', sheath_lpm, ...
    'dma_temperature_deg_c', 23, 'dma_pressure_kpa', 101.325, ...
    'aac_temperature_deg_c', 23, 'aac_pressure_kpa', 101.325, ...
    'neutralizer_on', true, 'particle_polarity', 'positive', ...
    'delay_s', 0.3, 'delay_adjustment_s', 0, 'bin_time_s', 0.02, ...
    'low_hold_s', 1, 'up_time_s', 120, 'high_hold_s', 2, ...
    'voltage_low_v', 10, 'voltage_high_v', 10000, ...
    'window_min_nm', window_nm(1), 'window_max_nm', window_nm(2));
% A recorded count array states its own holds and ramp, so its fields...
%     ...replace the sweep time and the timing of the synthetic scan
if nargin > 2 && ~isempty(record)
    data.scan = rmfield(data.scan, 'up_time_s');
    names = fieldnames(record);
    for k = 1:numel(names)
        data.scan.(names{k}) = record.(names{k});
    end
end
% Impactor settings of the synthetic instrument
data.instruments = struct('impactor_nozzle_cm', 0.071, ...
    'impactor_flow_lpm', 0.3);
% One synthetic sample tube of zero length
data.penetration.tubes = {struct('id', 'synthetic path', ...
    'length_m', 0, 'bore_mm', 4, 'flow_lpm', 0.3)};
end

function [cfg, scan_only] = configuration(sheath_lpm, window_nm, lv, record)
% Execution configuration of a case. The procedure file (level field...
%     ...config_path, the example configuration when it is absent) is...
%     ...loaded with a synthetic scan and only the settings listed by...
%     ...overrides() are replaced. scan_only is the loaded configuration...
%     ...before those replacements. record is optional, the scan fields of...
%     ...a recorded count array that the synthetic scan then carries
% Defaults of the sheath flow (L/min) and the size window (nm)
if nargin < 1 || isempty(sheath_lpm), sheath_lpm = 2.5; end
if nargin < 2 || isempty(window_nm), window_nm = [15, 700]; end
if nargin < 3, lv = []; end
if nargin < 4, record = []; end
% Procedure configuration file of the level or of the package example
path = level_value(lv, 'config_path', '');
if isempty(path), path = example_path(); end
% Synthetic scan, instruments and sample tube of the case
data = synthetic_data(sheath_lpm, window_nm, record);
% Loading the configuration with the synthetic scan, instruments and tube
cfg = UTILS.LOAD_MAIN_INV_CONFIG(path, data);
% The loaded configuration before the overrides, for the check against the...
%     ...certified procedure
if nargout > 1, scan_only = cfg; end
% Efficiency bound of the synthetic counter when the procedure gives none,...
%     ...in nm and in the SI copy in m
% The synthetic scan records no tube to the counter, so the split-flow...
%     ...segments of the procedure do not apply
cfg.dma_scan.split_length_cm = [];
cfg.dma_scan.tee_length_cm = [];
if isempty(cfg.cpc.unity_bound_citation)
    cfg.cpc.unity_bound_citation = 'Synthetic efficiency bound';
    cfg.cpc.unity_bound_max_deficit = 0.02;
    cfg.si.cpc.unity_bound_max_deficit = 0.02;
    cfg.cpc.unity_bound_min_diameter_nm = 1;
    cfg.si.cpc.unity_bound_min_diameter_nm = 1e-9;
end
% Scan response off, one population at most, and the seed of the suite
cfg.scan_response.enabled = false;
cfg.mode = 'smps_1d';
cfg.peak_fit.max_populations = 1;
cfg.rng_seed = 29019;
end

function g = midpoint_grid(lo, hi, n)
% Log grid with n cells between lo and hi (nm)
h = log10(hi/lo)/n; % Cell width (decades)
g = INV.Grid({10.^(log10(lo)+h*((1:n)-0.5))});
end

function x = population(g, n, median, gsd)
% Lognormal dN/dlog10(d) by midpoint subquadrature inside each cell
edges = log10(g.nodes{1}(:));
% 32 midpoints inside each cell (log10 of nm)
t = edges(1:end-1)+diff(edges)*(((1:32)-0.5)/32);
s = log10(gsd);
% Lognormal density of count n, median and GSD, averaged over the midpoints
x = mean(n/(sqrt(2*pi)*s)*exp(-0.5*((t-log10(median))/s).^2), 2);
end

function x = shape(g, fun)
% Distribution from a function of diameter (nm), cell averaged
edges = log10(g.nodes{1}(:));
% 16 midpoints inside each cell (log10 of nm)
t = edges(1:end-1)+diff(edges)*(((1:16)-0.5)/16);
x = mean(fun(10.^t), 2);
end

function y = poisson(mu)
% Exact Poisson counts from arrival times below 10 and transformed rejection...
%     ...above (Hoermann 1993)
% Counts of every element of the mean
y = zeros(size(mu));
for k = 1:numel(mu)
    m = mu(k);
    % A zero mean gives zero counts, small means count arrival times and...
        % ...larger means use transformed rejection
    if m <= 0
        y(k) = 0;
    elseif m < 10
        n = 0;
        % Counting unit rate arrival times that fall before the mean
        arrival = -log(rand);
        while arrival <= m
            n = n+1;
            arrival = arrival-log(rand);
        end
        y(k) = n;
    else
        % Larger means use transformed rejection
        y(k) = ptrs(m);
    end
end
end

function k = ptrs(m)
% Transformed rejection draw for a mean of at least 10 (Hoermann 1993)
% Constants of the transformed rejection that follow from the mean
b = 0.931+2.53*sqrt(m);
a = -0.059+0.02483*b;
inv_alpha = 1.1239+1.1328/(b-3.4);
vr = 0.9277-3.6224/(b-2);
while true
    % Proposal from two uniform draws and its acceptance tests
    u = rand-0.5;
    v = rand;
    us = 0.5-abs(u);
    % Candidate count
    k = floor((2*a/us+b)*u+m+0.43);
    if us >= 0.07 && v <= vr, return; end
    % Rejection of impossible candidates, then the exact acceptance test
    if k < 0 || (us < 0.013 && v > us), continue; end
    if log(v)+log(inv_alpha)-log(a/us^2+b) <= -m+k*log(m)-gammaln(k+1)
        return;
    end
end
end

function [lower, upper] = wilson(hits, n, z)
% Wilson (1927) score limits of binomial rates
% z of the 95 percent two-sided normal interval (-)
if nargin < 3, z = 1.959963984540054; end
p = hits./n;
% Center and half width of the score interval
center = (p+z^2./(2*n))./(1+z^2./n);
half = z*sqrt(p.*(1-p)./n+z^2./(4*n.^2))./(1+z^2./n);
lower = center-half;
upper = center+half;
end

function imp = impactor(d50_nm)
% Impactor with the cut diameter (m), a cut factor of 1, sharpness 9 and a...
%     ...density of 1000 (kg/m^3)
imp = struct('d50_m', d50_nm*1e-9, 'cut_factor_1', 1, ...
    'sharpness_1', 9, 'rho_kg_m3', 1000);
end

function o = raw_scan(c, diameter)
% Route A raw count rows at singly charged channel diameters (nm)
% Channel diameters as a column (nm)
diameter = diameter(:);
n = numel(diameter);
% Air viscosity and slip correction at 296.15 K and 101325 Pa
[mu, ~, cc, params] = INV.GAS(296.15, 101325, diameter*1e-9, c);
% Electrical mobility of a singly charged particle (m^2/(V s))
z = params.constants.e_c*cc./(3*pi*mu*diameter*1e-9);
% DMA voltage that classifies each mobility (V)
geometry = c.si.geometry;
voltage = c.si.scan.dma_sheath_flow_lpm*log(geometry.dma_outer_radius_m/ ...
    geometry.dma_inner_radius_m)./(2*pi*geometry.dma_length_m*z);
% Route A observation with zero counts, the channel diameters and the scan...
    % ...timing
o = struct('route', 'A', 'reduced', false, 'quantity', 'raw counts', ...
    'unit', 'counts', 'source_kind', 'smps_database', ...
    'values', zeros(n, 1), 'voltage_v', voltage, ...
    'sample_volume_cm3', ones(n, 1), 'diameter_nm', diameter, ...
    'mode', 'smps_1d', 'campaign_id', 'synthetic', ...
    'condition_id', 'one', 'source_id', 'synthetic scan', 'scan_index', 1, ...
    'time_s', (0:n-1)'*0.02, 'classifier_time_s', (0:n-1)'*0.02, ...
    'bin_time_s', 0.02, 'dilution_applied', true, 'dilution_known', true);
end

function sc = prepare(spec, lv)
% Scenario shared by all draws, with the kernels on a fine and an inversion...
%     ...grid, the expected counts and the true statistics inside the...
%     ...window. The spec fields are window_nm, sheath_lpm, count, shape (a...
%     ...function of d or population rows of share, CMD and GSD),...
%     ...cells_per_decade and charges
% Defaults of the charge states, the channels per decade and the impactor...
    % ...cut (nm)
if ~isfield(spec, 'charges'), spec.charges = 1:3; end
if ~isfield(spec, 'channels_per_decade'), spec.channels_per_decade = 128; end
if ~isfield(spec, 'impactor_nm'), spec.impactor_nm = 1384; end
% Reduced levels thin the scan channels (level field channels, per decade)...
%     ...and the inversion cells (cell_scale). Release levels keep the...
%     ...specified values
cap = level_value(lv, 'channels', []);
if ~isempty(cap)
    spec.channels_per_decade = min(spec.channels_per_decade, cap);
end
% Inversion cells per decade scaled by the level, at least 8
spec.cells_per_decade = max(8, round(spec.cells_per_decade* ...
    level_value(lv, 'cell_scale', 1)));
% Procedure configuration of the level with the sheath flow and the window...
%     ...of the scenario
c = configuration(spec.sheath_lpm, spec.window_nm, lv);
c.peak_fit.max_populations = 1;
% Number of populations that the screen may fit
if isfield(spec, 'max_populations'), c.peak_fit.max_populations = spec.max_populations; end
% A level sets the replicates of the population test and its matching level (-)
if nargin > 1 && ~isempty(lv) && ~isempty(lv.replicates)
    c.peak_fit.population_test.replicates = lv.replicates;
    c.peak_fit.population_test.alpha = max(0.01, 2/(lv.replicates+1));
end
% A scenario can set the replicates of the population test as well
if isfield(spec, 'replicates')
    c.peak_fit.population_test.replicates = spec.replicates;
    c.peak_fit.population_test.alpha = max(0.01, 2/(spec.replicates+1));
end
% Settings of this case that differ from the supplied procedure (level...
%     ...field procedure_cfg), and the population limit of the draw...
%     ...analysis, which screens up to two populations
recorded = struct('path', {}, 'supplied', {}, 'effective', {}, 'scope', {});
supplied = level_value(lv, 'procedure_cfg', []);
if isstruct(supplied)
    recorded = changes(supplied, c, {'scan.dma_sheath_flow_lpm', ...
        'scan.dma_excess_flow_lpm', 'scan.window_min_nm', ...
        'scan.window_max_nm', 'charging.temperature_deg_c', ...
        'peak_fit.max_populations', 'peak_fit.population_test.replicates', ...
        'peak_fit.population_test.alpha'}, 'case fits and inversions');
    recorded = [recorded, struct('path', 'peak_fit.max_populations', ...
        'supplied', {value_at(supplied, 'peak_fit.max_populations')}, ...
        'effective', 2, 'scope', ...
        'population screen of the draw analysis, when the case screens')];
end
% Inversion grid and a fine grid with four times the cells for the phantom
lo = spec.grid_nm(1);
hi = spec.grid_nm(2);
g = midpoint_grid(lo, hi, round(spec.cells_per_decade*log10(hi/lo)));
fine = midpoint_grid(lo, hi, 4*g.Ne);
% Scan channel diameters in the window, equally spaced in log10 (nm)
diameter = 10.^(log10(spec.window_nm(1)):1/spec.channels_per_decade: ...
    log10(spec.window_nm(2)))';
% Raw scan, impactor and kernel settings of the draws
o = raw_scan(c, diameter);
imp = impactor(spec.impactor_nm);
kernel_draw = struct('charge_e', spec.charges, 'diffusing_1', true);
% Phantom on the fine grid, from a function of diameter or from population rows
if isa(spec.shape, 'function_handle')
    x = shape(fine, spec.shape);
else
    x = zeros(fine.Ne, 1);
    for k = 1:size(spec.shape, 1)
        x = x+population(fine, spec.shape(k, 1), spec.shape(k, 2), ...
            spec.shape(k, 3));
    end
end
% Expected counts from the fine kernel, scaled to the scenario count (counts)
expected = kernel(fine, o, c, imp, kernel_draw)*x;
scale = spec.count/sum(expected);
o.sample_volume_cm3(:) = scale;
% Scenario structure with the expected counts
sc = struct('spec', spec, 'cfg', c, 'grid', g, 'fine', fine, 'obs', o, ...
    'impactor', imp, 'kernel_draw', kernel_draw, 'x_fine', x, ...
    'expected', expected*scale, 'window_nm', spec.window_nm, ...
    'overrides', recorded);
% Kernel of the inversion grid
sc.a = kernel(g, o, c, imp, kernel_draw);
% True statistics of the phantom inside the window
truth = INV.MOMENTS(fine, x, [], spec.window_nm, c);
sc.truth = struct('N', truth.N_cm3_inv, 'GM', truth.GM_nm, 'GSD', truth.GSD_1);
end

function a = kernel(g, o, c, imp, draw)
% Kernel of INV.KERNEL_1D with the bin volume taken out and cached. A raw...
%     ...count row is linear in its sample volume, so one build at unit...
%     ...volume serves every scan whose other inputs are identical. The key...
%     ...is INV.RELEASE_GATE('hash') of the complete inputs (the grid nodes...
%     ...and edges, the observation without its counts and volumes, the...
%     ...resolved configuration, the impactor and the draw). The two...
%     ...fields left out of the key are checked before any lookup
if nargin < 5, draw = struct(); end
% Inputs that the cache does not support go to KERNEL_1D directly, which...
%     ...also raises its own refusals
if ~cacheable(o)
    a = INV.KERNEL_1D(g, o, c, imp, draw);
    return;
end
volume = o.sample_volume_cm3(:);
% Cache of kernels at unit volume, shared by all calls
persistent store
if isempty(store), store = containers.Map('KeyType', 'char', 'ValueType', 'any'); end
% Key over every input that the kernel reads. A value without a defined...
%     ...encoding is not cached
inputs = struct('grid_class', class(g), 'nodes', {g.nodes}, ...
    'edges', {g.edges}, 'obs', rmfield(o, {'values', 'sample_volume_cm3'}), ...
    'cfg', c, 'impactor', imp, 'draw', draw);
try
    key = INV.RELEASE_GATE('hash', inputs);
catch err
    if ~strcmp(err.identifier, 'sootMosaic:RELEASE_GATE:Hash'), rethrow(err); end
    a = INV.KERNEL_1D(g, o, c, imp, draw);
    return;
end
% Building the kernel at unit volume on first use
if ~isKey(store, key)
    unit = o;
    unit.sample_volume_cm3(:) = 1;
    store(key) = INV.KERNEL_1D(g, unit, c, imp, draw);
end
% The kernel is linear in the sample volume
a = store(key)*volume(1);
end

function ok = cacheable(o)
% True for a raw count observation whose counts and volumes are real...
%     ...finite double vectors of one length per bin, whole nonnegative...
%     ...counts and one common positive volume
ok = isstruct(o) && isscalar(o) && ...
    all(isfield(o, {'quantity', 'reduced', 'values', 'sample_volume_cm3'}));
if ~ok, return; end
v = o.values;
w = o.sample_volume_cm3;
% Type, shape and length of both fields
ok = strcmp(o.quantity, 'raw counts') && isequal(o.reduced, false) && ...
    isa(v, 'double') && isa(w, 'double') && isreal(v) && isreal(w) && ...
    ~issparse(v) && ~issparse(w) && isvector(v) && isvector(w) && ...
    ~isempty(v) && numel(v) == numel(w);
% One count and one volume per channel of the scan
if ok && isfield(o, 'voltage_v'), ok = numel(o.voltage_v) == numel(v); end
if ok && isfield(o, 'diameter_nm'), ok = numel(o.diameter_nm) == numel(v); end
% Values of both fields
ok = ok && all(isfinite(v)) && all(v >= 0 & v == fix(v)) && ...
    all(isfinite(w)) && all(w > 0) && all(w == w(1));
end

function sc = limit(sc, lv)
% Draw limit of an expensive case, read by the runner at reduced levels
sc.draw_limit = level_value(lv, 'heavy_draws', Inf);
end

function n = rule_draws(n, lv)
% Draws of a rule row, capped at the reduced levels
n = max(1, min(n, level_value(lv, 'rule_draws', Inf)));
end

function v = level_value(lv, name, default)
% Field of a level structure, the default when the level is empty or lacks it
v = default;
if isstruct(lv) && isfield(lv, name), v = lv.(name); end
end

function sc = with_screen(sc, lv)
% Latent-population screen shared by all draws of a case when the level asks...
%     ...for it (screen_once). It is computed once, on the noise-free...
%     ...expected counts (rounded), because the screen bootstrap dominates...
%     ...the cost of a draw. Release levels leave sc unchanged and screen...
%     ...every draw
if ~level_value(lv, 'screen_once', false), return; end
% Expected counts rounded to whole counts as an observation (counts)
o = sc.obs;
o.values = round(sc.expected);
% Inversion of the noise-free counts
r = invert(sc, o);
c = sc.cfg;
% Screening for up to two populations with the replicates of the level
c.peak_fit.max_populations = 2;
reps = level_value(lv, 'screen_replicates', []);
if ~isempty(reps)
    c.peak_fit.population_test.replicates = reps;
    c.peak_fit.population_test.alpha = max(0.01, 2/(reps+1));
end
% Settings of the shared screen against the supplied procedure
supplied = level_value(lv, 'procedure_cfg', []);
if isstruct(supplied) && isfield(sc, 'overrides')
    sc.overrides = [sc.overrides, changes(supplied, c, ...
        {'peak_fit.max_populations', 'peak_fit.population_test.replicates', ...
        'peak_fit.population_test.alpha'}, ...
        'shared screen of the case, once on the expected counts', true)];
end
% Peak fit without bootstrap or profile check, using the evidence inversion
opt = struct('kernel_draw', sc.kernel_draw, 'bootstrap_max_count', 0, ...
    'profile_check_1', false, 'evidence_inversion', r.selected);
sc.screen = INV.PEAK_FIT(o, sc.grid, c, sc.impactor, opt);
end

function o = draw_counts(sc, seed)
% One Poisson realization of the scenario
% Seeding the draw and restoring the generator afterwards
saved = rng;
restore = onCleanup(@() rng(saved));
rng(seed, 'twister');
o = sc.obs;
o.values = poisson(sc.expected);
end

function r = invert(sc, o, families, a)
% Evidence-selected inversion with the Poisson variance in two passes...
%     ...(counts with a floor of one, then the expected counts of the...
%     ...first solution), nonnegative mode and its Gaussian covariance
% Defaults of the prior family and the kernel
if nargin < 3 || isempty(families), families = {'tk2'}; end
if nargin < 4 || isempty(a), a = sc.a; end
% First pass with the counts as variance, floored at one (counts)
sd = sqrt(max(o.values(:), 1));
bayes = INV.BAYESF(a./sd, o.values(:)./sd, sc.grid, ...
    struct('families_1', {families}));
% Second pass with the variance from the expected counts of the first...
    % ...solution (counts)
x = bayes.selected_1{1}.map_cm3_inv;
sd = sqrt(max(a*x, 1));
bayes = INV.BAYESF(a./sd, o.values(:)./sd, sc.grid, ...
    struct('families_1', {families}));
r = struct('bayes', bayes, 'selected', bayes.selected_1{1}, 'sd', sd);
end

function sc = add_pool(sc, count, seed, fine)
% Fixed Latin hypercube pool of kernels for the kernel Monte Carlo. With...
%     ...fine true, a second pool on the fine grid, from other draws,...
%     ...supplies the kernel error of the simulated counts, so that a draw...
%     ...does not build a kernel of its own
if nargin < 4, fine = false; end
% Kernel draws and their kernels on the inversion grid
draws = kernel_draws(count, seed, sc.kernel_draw);
pool = cell(count, 1);
for k = 1:count
    pool{k} = kernel(sc.grid, sc.obs, sc.cfg, sc.impactor, draws(k));
end
sc.pool = pool;
sc.pool_draws = draws;
% Second pool on the fine grid from the next seed
if fine
    % Kernels for the simulated counts on the fine grid
    data_draws = kernel_draws(count, seed+1, sc.kernel_draw);
    sc.fine_pool = cell(count, 1);
    for k = 1:count
        sc.fine_pool{k} = kernel(sc.fine, sc.obs, sc.cfg, sc.impactor, ...
            data_draws(k));
    end
end
end

function o = draw_kernel_error(sc, seed)
% Counts simulated with a kernel drawn from the synthetic term ranges
% Expected counts from a pooled fine kernel or from a new kernel draw
if isfield(sc, 'fine_pool')
    expected = sc.fine_pool{1+mod(seed, numel(sc.fine_pool))}*sc.x_fine;
else
    d = kernel_draws(1, seed, sc.kernel_draw);
    expected = INV.KERNEL_1D(sc.fine, sc.obs, sc.cfg, sc.impactor, d)*sc.x_fine;
end
% Seeding the counts and restoring the generator afterwards
saved = rng;
restore = onCleanup(@() rng(saved));
rng(seed+1, 'twister');
o = sc.obs;
o.values = poisson(expected);
end

function s = screen(rejected, tail)
% Population screen of a scan known to hold one population
s = struct('population_test', struct('resolved_1', true, ...
    'rejected_1', rejected), 'one_population', ...
    struct('above_top_fraction_1', tail));
end

function out = mc_statistics(sc, o, peak_fit)
% Intervals of N, GM and GSD mixed over the kernel pool by the law of total...
%     ...variance, GM and GSD in log10 units. NaN when the screen withholds
% Center and variance of N, GM and log10 GSD for each kernel of the pool
count = numel(sc.pool);
centers = zeros(3, count);
variances = zeros(3, 1, count);
withheld = false;
for k = 1:count
    r = invert(sc, o, {'tk2'}, sc.pool{k});
    % Window moments of the inversion with this kernel
    m = INV.MOMENTS(sc.grid, r.selected.map_cm3_inv, ...
        r.selected.covariance_cm6_inv, sc.window_nm, sc.cfg, ...
        struct('peak_fit', peak_fit));
    withheld = withheld || m.interval_withheld_1;
    % Statistics with GM and GSD in log10 units
    value = [m.N_cm3_inv, log10(m.GM_nm), log10(m.GSD_1)];
    iv = m.interval(1:3, :);
    % SD from the half width of the 95 percent interval, which is 2 times...
        % ...1.96 SD
    half = [diff(iv(1, :)), diff(log10(iv(2, :))), diff(log10(iv(3, :)))]/ ...
        (2*1.959963984540054);
    centers(:, k) = value(:);
    variances(:, 1, k) = half(:).^2;
end
% Mixing the kernels with equal weights by the law of total variance
interval = nan(3, 2);
for s = 1:3
    if ~all(isfinite(centers(s, :))) || ~all(isfinite(variances(s, 1, :)))
        continue;
    end
    [c, v] = INV.POST_MIX(centers(s, :), variances(s, 1, :), ones(1, count));
    % 95 percent interval from the normal quantile 1.96
    interval(s, :) = c+1.959963984540054*sqrt(v)*[-1, 1];
end
% Back to GM and GSD units
interval(2:3, :) = 10.^interval(2:3, :);
if withheld, interval(2:3, :) = NaN; end
out = struct('interval', interval, 'withheld', withheld);
end

function a = analyze(sc, o, families, populations)
% Inversion, latent-population screen and window moments of one scan
if nargin < 3 || isempty(families), families = {'tk2'}; end
if nargin < 4 || isempty(populations), populations = 2; end
% Inversion of the scan
r = invert(sc, o, families);
c = sc.cfg;
c.peak_fit.max_populations = populations;
% A stored screen is reused, otherwise the screen runs on this scan
if isfield(sc, 'screen')
    pf = sc.screen;
else
    opt = struct('kernel_draw', sc.kernel_draw, 'bootstrap_max_count', 0, ...
        'profile_check_1', false, 'evidence_inversion', r.selected);
    pf = INV.PEAK_FIT(o, sc.grid, c, sc.impactor, opt);
end
% Window moments with the screen result
m = INV.MOMENTS(sc.grid, r.selected.map_cm3_inv, ...
    r.selected.covariance_cm6_inv, sc.window_nm, c, struct('peak_fit', pf));
a = struct('inversion', r, 'peak_fit', pf, 'moments', m);
end

function h = cover(interval, truth)
% 1 when the interval holds the truth, 0 when not, NaN when withheld
if any(~isfinite(interval)), h = NaN; return; end
h = double(interval(1) <= truth && truth <= interval(2));
end

function draws = kernel_draws(count, seed, base)
% Latin hypercube draws of two synthetic kernel terms, the DMA sheath flow...
%     ...scale (normal, 2 percent) and the DMA sizing scale (uniform, plus...
%     ...or minus 5 percent), on top of the struct base (McKay et al. 1979)
if nargin < 3, base = struct('charge_e', 1:3, 'diffusing_1', true); end
% Seeding the draws and restoring the generator afterwards
saved = rng;
restore = onCleanup(@() rng(saved));
rng(seed, 'twister');
% One stratified sample per term, with the order of each column permuted
u = ((0:count-1)'+rand(count, 2))/count;
u(:, 1) = u(randperm(count), 1);
u(:, 2) = u(randperm(count), 2);
draws = repmat(base, count, 1);
for k = 1:count
    % Normal scale of 2 percent from the inverse of the normal distribution
    draws(k).dma_sheath_scale_1 = 1+0.02*sqrt(2)*erfinv(2*u(k, 1)-1);
    draws(k).dma_sizing_scale_1 = 0.95+0.1*u(k, 2);
end
end

function s = case_seed(case_key, draw_index, stage)
% Reproducible stream per case, draw and stage (1 first, 2 confirmation)
% Hash of the case key by multiplication with 33
h = uint32(5381);
for ch = double(case_key(:))'
    % Each character is mixed in modulo a prime near 2^32
    h = mod(uint64(h)*33+uint64(ch), uint64(4294967291));
end
% Seed from the hash, the draw index and the stage
s = double(mod(double(h)+104729*draw_index+7919*stage, 2^31-1))+1;
end
