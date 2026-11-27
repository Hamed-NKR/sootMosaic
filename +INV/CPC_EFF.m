function [eta, info] = CPC_EFF(dm_m, cfg, draw)
% "CPC_EFF" supplies the counting efficiency of the condensation counter.
% ----------------------------------------------------------------------- %
% Inputs:
%     dm_m: Mobility diameters, any shape (m). An empty array checks the...
%         ...configuration and the draw alone and returns empty diagnostics
%     cfg: Resolved configuration. cpc.efficiency_model selects unity,...
%         ...soot_fit or table. Unity reads cpc.unity_bound_min_diameter_nm,...
%         ...unity_bound_max_deficit (-) and unity_bound_citation (text).
%         ...Soot_fit reads cpc.soot_fit, scan.cpc_detector_mode,...
%         ...scan.aerosol_material_class, cpc.internal_equivalent_length_m,...
%         ...cpc.deficit_profile and the unity bound deficit. Table reads...
%         ...cpc.efficiency_file and its SHA-256 digest
%     draw: Optional scalar kernel draw. Soot_fit reads cpc_diameter_scale_1,...
%         ...the scale of the central diameter scale of the mode, and...
%         ...cpc_scale_1, the global amplitude g within 1 - deficit and one,...
%         ...which it applies at every diameter. Unity and table ignore...
%         ...both, their caller applies cpc_scale_1
% Outputs:
%     eta: Counting efficiency with the shape of dm_m (-)
%     info: Model label, citation, bound or deficit and diagnostics. Soot_fit...
%         ...adds detector_mode, diameter_scale_1, join_m, activation,...
%         ...internal_penetration, deficit_profile, eta_sd (standard...
%         ...deviation of eta over the diameter-scale prior at the drawn g,...
%         ...zero at and above the join), extrapolated, internal_loss_flag,...
%         ...amplitude_1 and provisional_cpc_curve. Soot_fit applies the...
%         ...measured-data checks unless the loader marked a synthetic...
%         ...fixture (cfg.test_fixture)
% ----------------------------------------------------------------------- %
% Method: Johnson et al. (2018, Eq. 8), unity only inside a cited bound.
%     ...Weber et al. (2023, Eq. 1), eta = A - B/(1 + exp((Dp - D1)/D2)),...
%     ...activation of a water counter on flame soot, normalized to a unity...
%     ...plateau and moved to a detector mode by scaling diameters. Internal...
%     ...losses use the tube form of Gormley and Kennedy (1949) through...
%     ...INV.PENETRATION. The curve is for low organic carbon soot from...
%     ...lean flames and not for organic-rich soot (Keller et al. 2013).
% Above the join the activation factor is one. Below it the factor is divided...
%     ...by its value at the join, so the curve is continuous for every draw.

if nargin >= 3 && ~(isstruct(draw) && isscalar(draw))
    fail('InvalidDraw', 'The kernel draw must be a scalar structure.');
end
if nargin < 3, draw = struct(); end
try
    model = cfg.cpc.efficiency_model;
catch
    fail('UncharacterizedEfficiency', ...
        'Unity efficiency requires a sourced bound covering the requested mobility diameters.');
end
if ~ischar(model) || ~isrow(model)
    fail('InvalidModel', 'Unknown counting efficiency model.');
end
switch model
    case 'unity'
        [eta, info] = unity_model(dm_m, cfg);
    case 'soot_fit'
        [eta, info] = soot_fit_model(dm_m, cfg, draw, nargout > 1);
    case 'table'
        [eta, info] = table_model(dm_m, cfg);
    otherwise
        fail('InvalidModel', 'Unknown counting efficiency model.');
end
end

function [eta, info] = unity_model(dm_m, cfg)
% "unity_model" returns one inside a cited bound of mobility diameter.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     dm_m: Mobility diameters, any shape (m)
%     cfg: Resolved configuration with the unity bound keys
% Outputs:
%     eta: Unity with the shape of dm_m (-)
%     info: Deficit bound, citation and lower diameter (m)
% ----------------------------------------------------------------------- %
try
    cpc = cfg.si.cpc;
    start = cpc.unity_bound_min_diameter_nm;
    deficit = cpc.unity_bound_max_deficit;
    citation = cfg.cpc.unity_bound_citation;
catch
    fail('UncharacterizedEfficiency', ...
        'Unity efficiency requires a sourced bound covering the requested mobility diameters.');
end
if ~isempty(cfg.cpc.efficiency_file)
    fail('InvalidModel', 'The unity model takes no efficiency file.');
end
if ~isnumeric(start) || ~isreal(start) || ~isscalar(start) || ...
        ~isfinite(start) || start <= 0 || ...
        ~isnumeric(deficit) || ~isreal(deficit) || ~isscalar(deficit) || ...
        ~isfinite(deficit) || deficit < 0 || deficit > 1 || ...
        ~ischar(citation) || ~isrow(citation) || isempty(strtrim(citation))
    fail('UncharacterizedEfficiency', ...
        'Unity efficiency requires a sourced bound covering the requested mobility diameters.');
end
check_diameters(dm_m);
if any(dm_m(:) < start)
    fail('UncharacterizedEfficiency', ...
        'Unity efficiency requires a sourced bound covering the requested mobility diameters.');
end
eta = ones(size(dm_m));
info = struct('approximation', true, 'margin_quantified', true, ...
    'unity_margin_ratio', deficit, 'start_m', start, 'citation', citation, ...
    'label', 'Unity counting efficiency with a sourced deficit bound');
end

function [eta, info] = table_model(dm_m, cfg)
% "table_model" interpolates a tabulated efficiency linearly in log diameter.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     dm_m: Mobility diameters, any shape (m)
%     cfg: Resolved configuration with the table file and its digest
% Outputs:
%     eta: Tabulated efficiency with the shape of dm_m (-)
%     info: Digest, citation and deficit bound
% ----------------------------------------------------------------------- %
% Reading the table only after the digest matches
check_diameters(dm_m);
file = cfg.cpc.efficiency_file;
if ~ischar(file) || ~isrow(file) || isempty(file) || ~isfile(file)
    fail('InvalidModel', 'The table model requires a readable efficiency file.');
end
digest = cfg.cpc.efficiency_file_sha256;
if ~ischar(digest) || isempty(digest) || ...
        ~strcmpi(UTILS.FILE_SHA256(file), strtrim(digest))
    fail('DigestMismatch', 'The efficiency file does not match its SHA-256 digest.');
end
[d_nm, value] = read_table(file);
% Interpolating linearly in log diameter inside the table range. A diameter...
%     ...within eight units in the last place of an end, the round-off of the...
%     ...nm to m to nm conversion, is taken at that end
dm_nm = dm_m*1e9;
slack = 8*eps([d_nm(1), d_nm(end)]);
if any(dm_nm(:) < d_nm(1)-slack(1) | dm_nm(:) > d_nm(end)+slack(2))
    fail('OutsideRange', 'Requested diameters lie outside the efficiency table.');
end
dm_nm = min(max(dm_nm, d_nm(1)), d_nm(end));
eta = reshape(interp1(log(d_nm), value, log(dm_nm(:)), 'linear'), size(dm_m));
% The deficit bound is optional here and keeps the kernel amplitude check valid
deficit = 0;
try
    if ~isempty(cfg.si.cpc.unity_bound_max_deficit)
        deficit = cfg.si.cpc.unity_bound_max_deficit;
    end
catch
end
info = struct('approximation', false, 'margin_quantified', false, ...
    'unity_margin_ratio', deficit, 'deficit_bound', deficit, ...
    'file_sha256', lower(strtrim(digest)), ...
    'citation', 'Tabulated counting efficiency, linear in log diameter', ...
    'label', 'Tabulated counting efficiency');
end

function [eta, info] = soot_fit_model(dm_m, cfg, draw, want_sd)
% "soot_fit_model" evaluates the soot counting efficiency of one detector mode.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     dm_m: Mobility diameters, any shape (m)
%     cfg: Resolved configuration
%     draw: Scalar kernel draw, cpc_diameter_scale_1 and cpc_scale_1 (-)
%     want_sd: True when the prior standard deviation is needed
% Outputs:
%     eta: Efficiency with the shape of dm_m (-)
%     info: Curve factors, flags and standard deviation
% ----------------------------------------------------------------------- %
% Validating the request and the deficit bound
check_diameters(dm_m);
cpc = cfg.cpc;
if ~isempty(cpc.efficiency_file)
    fail('InvalidModel', 'The soot_fit model takes no efficiency file.');
end
profile = cpc.deficit_profile;
profiles = {'none', 'rising_above_join', 'falling_from_join'};
if ~ischar(profile) || ~isrow(profile) || ~any(strcmp(profile, profiles))
    fail('InvalidModel', 'Unknown deficit profile.');
end
deficit = cpc.unity_bound_max_deficit;
citation = cpc.unity_bound_citation;
valid_deficit = isnumeric(deficit) && isreal(deficit) && isscalar(deficit) && ...
    isfinite(deficit) && deficit >= 0 && deficit <= 1;
if ~strcmp(profile, 'none') && ~valid_deficit
    fail('InvalidModel', 'A deficit profile requires the deficit bound.');
end
if ~valid_deficit || ~ischar(citation) || ~isrow(citation) || ...
        isempty(strtrim(citation))
    fail('UncharacterizedEfficiency', ...
        'The soot_fit model requires a deficit bound with its citation.');
end
% Selecting the entry of the recorded detector mode and checking it
mode = cfg.scan.cpc_detector_mode;
if ~ischar(mode) || isempty(mode)
    fail('UnrecordedDetectorMode', 'The detector mode of the scan is not recorded.');
end
[entry, label] = mode_entry(cfg, mode);
check_entry(entry, cpc.soot_fit.join_tolerance_1);
% The curve holds for one aerosol material only
material = cfg.scan.aerosol_material_class;
if ~ischar(material) || isempty(material) || ...
        ~strcmp(material, cpc.soot_fit.material_condition)
    fail('MaterialOutsideCondition', ...
        'The aerosol material class differs from the condition of the curve.');
end
% Largest lift of the curve below the join, reached at the largest scale (-)
if 1/activation(entry.join_diameter_nm/entry.diameter_scale_max_1, entry) - 1 > ...
        cpc.soot_fit.join_tolerance_1
    fail('JoinStep', 'The renormalization at the join exceeds its tolerance.');
end
% Measured operation is the default. Only a fixture marked by the loader is
% exempt from the internal-loss and operating-range checks
fixture = isfield(cfg, 'test_fixture') && isequal(cfg.test_fixture, true);
length_m = cfg.si.cpc.internal_equivalent_length_m;
if ~fixture
    if isempty(length_m)
        fail('UnrecordedInternalLoss', ...
            'Record the equivalent length of the counter internal losses.');
    end
    check_operating(cfg);
end
% Diameter scale of the draw, relative to the central scale of the mode (-)
rel = 1;
if isfield(draw, 'cpc_diameter_scale_1'), rel = draw.cpc_diameter_scale_1; end
if ~isnumeric(rel) || ~isreal(rel) || ~isscalar(rel) || ~isfinite(rel) || rel <= 0
    fail('EfficiencyDraw', 'The diameter scale draw must be positive and finite.');
end
% Global amplitude of the draw, within one minus the deficit and one (-)
amplitude = 1;
if isfield(draw, 'cpc_scale_1'), amplitude = draw.cpc_scale_1; end
if ~isnumeric(amplitude) || ~isreal(amplitude) || ~isscalar(amplitude) || ...
        ~isfinite(amplitude) || amplitude > 1 || amplitude < 1 - deficit
    fail('EfficiencyDraw', 'The amplitude draw must lie within the deficit bound.');
end
% Drawn scale, kept inside the prior range up to round-off (-)
s = entry.diameter_scale_mode_1*rel;
slack = 1e-12*entry.diameter_scale_max_1;
if s < entry.diameter_scale_min_1 - slack || s > entry.diameter_scale_max_1 + slack
    fail('EfficiencyDraw', 'The diameter scale draw lies outside its prior range.');
end
s = min(max(s, entry.diameter_scale_min_1), entry.diameter_scale_max_1);
% Product of amplitude, deficit profile, internal penetration and activation
join = entry.join_diameter_nm;
act = joined_activation(dm_m, join, s, entry);
[penetration, internal_flag] = internal_penetration(dm_m, cfg, length_m);
h = deficit_factor(dm_m, join, cfg.si.cpc.deficit_ramp_top_nm, profile, deficit);
eta = amplitude*h.*penetration.*act;
% Curve factors and flags for the caller
info = struct('approximation', false, 'margin_quantified', true, ...
    'model', 'soot_fit', 'label', label, ...
    'citation', cpc.soot_fit.citation, 'detector_mode', mode, ...
    'diameter_scale_1', s, 'amplitude_1', amplitude, 'join_m', join, 'activation', act, ...
    'internal_penetration', penetration, 'deficit_profile', profile, ...
    'deficit_bound', deficit, 'unity_margin_ratio', deficit, ...
    'unity_bound_citation', citation, ...
    'extrapolated', dm_m < s*4.25e-9, 'internal_loss_flag', internal_flag, ...
    'provisional_cpc_curve', true);
% Standard deviation over the scale prior, only when requested
info.eta_sd = zeros(size(dm_m));
if want_sd
    info.eta_sd = prior_sd(dm_m, join, entry, amplitude*h.*penetration);
end
end

function [d_nm, value] = read_table(file)
% "read_table" reads and validates a two-column efficiency table.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     file: Path of a text file with the columns diameter_nm and efficiency
% Outputs:
%     d_nm: Increasing positive diameters (nm)
%     value: Efficiencies within zero and one (-)
% ----------------------------------------------------------------------- %
try
    lines = splitlines(strtrim(fileread(file)));
    names = strtrim(strsplit(lines{1}, ','));
    if ~isequal(names, {'diameter_nm', 'efficiency'}), error('header'); end
    rows = cellfun(@(x) str2double(strsplit(x, ',')), lines(2:end), ...
        'UniformOutput', false);
    rows = vertcat(rows{:});
    d_nm = rows(:, 1);
    value = rows(:, 2);
catch
    fail('InvalidModel', 'The efficiency file needs columns diameter_nm and efficiency.');
end
d_nm = d_nm(:);
value = value(:);
if numel(d_nm) < 2 || numel(value) ~= numel(d_nm) || ...
        ~isnumeric(d_nm) || ~isnumeric(value) || ...
        any(~isfinite(d_nm) | d_nm <= 0) || any(~isfinite(value)) || ...
        any(diff(d_nm) <= 0) || any(value < 0 | value > 1)
    fail('InvalidTable', ...
        'The table needs increasing positive diameters and values in [0, 1].');
end
end

function check_diameters(dm_m)
% "check_diameters" stops on diameters that are not positive and finite.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     dm_m: Mobility diameters, possibly empty (m)
% ----------------------------------------------------------------------- %
if ~isnumeric(dm_m) || ~isreal(dm_m) || ...
        any(~isfinite(dm_m(:))) || any(dm_m(:) <= 0)
    fail('OutsideRange', 'Diameters must be positive and finite.');
end
end

function [entry, label] = mode_entry(cfg, mode)
% "mode_entry" selects the entry of the detector mode by its exact text.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     cfg: Resolved configuration with cpc.soot_fit.mode_sets
%     mode: Detector mode text of the scan
% Outputs:
%     entry: Mode entry in SI units
%     label: Text for the efficiency label
% ----------------------------------------------------------------------- %
% Entries are matched on the exact text, with no case folding
sets = cfg.cpc.soot_fit.mode_sets;
si_sets = cfg.si.cpc.soot_fit.mode_sets;
if isstruct(sets), sets = num2cell(sets(:)); end
if isstruct(si_sets), si_sets = num2cell(si_sets(:)); end
hit = 0;
for k = 1:numel(sets)
    if strcmp(sets{k}.detector_mode, mode), hit = k; break; end
end
if hit == 0
    fail('UnknownDetectorMode', ...
        'No soot_fit entry matches the recorded detector mode text.');
end
entry = si_sets{hit};
label = ['Soot counting efficiency, detector mode ' mode];
end

function check_entry(entry, tolerance)
% "check_entry" stops on invalid parameters of a mode entry.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     entry: Mode entry in SI units
%     tolerance: Largest lift below the join (-)
% ----------------------------------------------------------------------- %
names = {'eq1_b_1', 'eq1_d1_nm', 'eq1_d2_nm', 'reference_seed_d50_nm', ...
    'sibling_seed_d50_nm', 'diameter_scale_min_1', 'diameter_scale_mode_1', ...
    'diameter_scale_max_1', 'join_diameter_nm'};
% Every field is a finite real scalar and the ranges are consistent
ok = true;
for k = 1:numel(names)
    if ~isfield(entry, names{k}), ok = false; break; end
    v = entry.(names{k});
    ok = ok && isnumeric(v) && isreal(v) && isscalar(v) && isfinite(v);
end
ok = ok && isnumeric(tolerance) && isscalar(tolerance) && ...
    isfinite(tolerance) && tolerance > 0 && tolerance <= 0.05;
if ok
    ok = entry.eq1_b_1 > 0 && entry.eq1_d2_nm > 0 && ...
        entry.reference_seed_d50_nm > 0 && entry.sibling_seed_d50_nm > 0 && ...
        entry.diameter_scale_min_1 > 0 && ...
        entry.diameter_scale_min_1 <= entry.diameter_scale_mode_1 && ...
        entry.diameter_scale_mode_1 <= entry.diameter_scale_max_1 && ...
        entry.join_diameter_nm > 0;
end
if ~ok
    fail('InvalidParameters', 'The mode entry has invalid parameters.');
end
% The central scale follows the ratio of the two cut points within 1 percent (-)
ratio = entry.reference_seed_d50_nm/entry.sibling_seed_d50_nm;
if abs(entry.diameter_scale_mode_1 - ratio) > 0.01*ratio
    fail('ScaleMismatch', ...
        'The central diameter scale differs from the ratio of the cut points.');
end
end

function check_operating(cfg)
% "check_operating" stops when the gas state leaves the counter operating range.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     cfg: Resolved configuration with the recorded gas state (K, Pa)
% ----------------------------------------------------------------------- %
% Recorded temperature (K) and pressure (Pa) against the cited ranges
t = cfg.si.scan.dma_temperature_deg_c;
p = cfg.si.scan.dma_pressure_kpa;
t_range = cfg.si.cpc.operating_temperature_range_deg_c;
p_range = cfg.si.cpc.operating_pressure_range_kpa;
if isempty(t) || isempty(p) || t < t_range(1) || t > t_range(2) || ...
        p < p_range(1) || p > p_range(2)
    fail('OperatingCondition', ...
        'The recorded gas state lies outside the operating range of the counter.');
end
end

function a = activation(x, entry)
% "activation" evaluates Eq. 1 of Weber et al. (2023) with a unity plateau.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     x: Diameter divided by the diameter scale (m)
%     entry: Mode entry in SI units
% Outputs:
%     a: Activation factor (-)
% ----------------------------------------------------------------------- %
% Eq. 1 with the plateau at one, clipped at zero (-)
a = max(0, 1 - entry.eq1_b_1./(1 + exp((x - entry.eq1_d1_nm)/entry.eq1_d2_nm)));
end

function a = joined_activation(d, join, s, entry)
% "joined_activation" renormalizes the activation to one at the join.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     d: Mobility diameters (m)
%     join: Join diameter (m)
%     s: Diameter scale (-)
%     entry: Mode entry in SI units
% Outputs:
%     a: Activation factor, one at and above the join (-)
% ----------------------------------------------------------------------- %
% Dividing by the value at the join makes the curve continuous for every scale
a = ones(size(d));
below = d < join;
a(below) = activation(d(below)/s, entry)/activation(join/s, entry);
end

function [p, flag] = internal_penetration(dm_m, cfg, length_m)
% "internal_penetration" evaluates the assumed loss inside the counter.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     dm_m: Mobility diameters (m)
%     cfg: Resolved configuration with the gas state and counting flow
%     length_m: Equivalent tube length, empty or zero for no loss (m)
% Outputs:
%     p: Penetration (-)
%     flag: True when no internal loss is applied
% ----------------------------------------------------------------------- %
% No loss is applied for an empty or zero length, and the flag records it
flag = isempty(length_m) || length_m == 0;
if flag
    p = ones(size(dm_m));
    return
end
% The counter is taken at the gas state of the classifier and at the counting flow
sc = cfg.si.scan;
if isempty(sc.dma_temperature_deg_c) || isempty(sc.dma_pressure_kpa) || ...
        isempty(sc.counting_flow_lpm)
    fail('MissingRecordedInput', ...
        'Internal losses need the recorded gas state and counting flow.');
end
% An empty request runs the same penetration checks and returns empty
p = INV.PENETRATION(dm_m, sc.dma_temperature_deg_c, sc.dma_pressure_kpa, ...
    sc.counting_flow_lpm, cfg, 'tube', length_m);
end

function h = deficit_factor(d, join, top, profile, deficit)
% "deficit_factor" evaluates the size-dependent deficit profile.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     d: Mobility diameters (m)
%     join: Join diameter (m)
%     top: Diameter where the ramp ends (m)
%     profile: none, rising_above_join or falling_from_join
%     deficit: Largest deficit (-)
% Outputs:
%     h: Profile factor (-)
% ----------------------------------------------------------------------- %
% The profile ramps with log diameter between the join and the ramp top
h = ones(size(d));
if strcmp(profile, 'none'), return; end
if ~isnumeric(top) || ~isscalar(top) || ~isfinite(top) || top <= join
    fail('InvalidParameters', 'The ramp top must exceed the join diameter.');
end
% Ramp weight, zero at the join and one at the top (-)
w = ones(size(d));
w(d <= join) = 0;
mid = d > join & d < top;
w(mid) = log(d(mid)/join)/log(top/join);
if strcmp(profile, 'rising_above_join')
    h = 1 - deficit*w;
else
    h = 1 - deficit*(1 - w);
end
end

function sd = prior_sd(dm_m, join, entry, fixed)
% "prior_sd" gives the standard deviation of eta over the diameter-scale prior.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     dm_m: Mobility diameters (m)
%     join: Join diameter (m)
%     entry: Mode entry in SI units
%     fixed: Factors held fixed, amplitude, profile and penetration (-)
% Outputs:
%     sd: Standard deviation, zero at and above the join (-)
% ----------------------------------------------------------------------- %
% Quadrature on 2000 quantile nodes of the prior, only below the join
sd = zeros(size(dm_m));
below = find(dm_m < join);
if isempty(below), return; end
n = 2000;
u = ((1:n) - 0.5)/n;
s = triangle_quantile(u, entry.diameter_scale_min_1, ...
    entry.diameter_scale_mode_1, entry.diameter_scale_max_1);
d = dm_m(below);
a = activation(d(:)./s(:).', entry)./activation(join./s(:).', entry);
% Population standard deviation over the nodes (-)
spread = sqrt(max(0, mean(a.^2, 2) - mean(a, 2).^2));
sd(below) = reshape(spread, size(d)).*fixed(below);
end

function s = triangle_quantile(u, lo, mode, hi)
% "triangle_quantile" inverts the triangular distribution of the diameter scale.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     u: Probabilities (-)
%     lo: Lower end (-)
%     mode: Most likely value (-)
%     hi: Upper end (-)
% Outputs:
%     s: Diameter scale at each probability (-)
% ----------------------------------------------------------------------- %
% Inverse of the cumulative triangular distribution, split at the mode
s = lo*ones(size(u));
if hi <= lo, return; end
cut = (mode - lo)/(hi - lo);
left = u < cut;
s(left) = lo + sqrt(u(left)*(hi - lo)*(mode - lo));
s(~left) = hi - sqrt((1 - u(~left))*(hi - lo)*(hi - mode));
end

function fail(reason, message)
error(['sootMosaic:CPC_EFF:' reason], '%s', message);
end
