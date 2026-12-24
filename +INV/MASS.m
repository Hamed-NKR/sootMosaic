function result = MASS(grid, states, relation, cfg, options)
% "MASS" integrates the mass concentration of a number distribution.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     grid: One-dimensional log INV.Grid of mobility diameters for a...
%         ...power law, or of aerodynamic diameters for pairs (nm)
%     states: dN/dlog10(d) at the grid cells, one column (cm^-3)
%     relation: Structure with form power_law or pairs and calibrated_1,...
%         ...true when the densities behind it already carry k(dm)....
%         ...power_law: rho_ref_kg_m3 at dm_ref_nm with the mass-mobility...
%         ...exponent and an optional 2 x 2 covariance of log10 rho_ref and...
%         ...the exponent, real, symmetric and positive semidefinite. A...
%         ...covariance needs covariance_includes_calibration_1, true when...
%         ...it already holds the k(dm) uncertainty, which only a...
%         ...calibrated relation can hold....
%         ...pairs: dm_nm per grid cell with the AAC...
%         ...temperature_k and pressure_pa of the (da, dm) pairs
%     cfg: Resolved +INV configuration
%     options: Optional covariance_cm6 of states (cm^-6), real, symmetric...
%         ...and positive semidefinite, and resolution [AAC, DMA] (-)
%     options.InputForm: dN_dlog10d or bin_number, with the covariance in...
%         ...the same representation as states
%     options.Lognormal: Optional N_cm3, dg_nm and gsd for a Hatch-Choate...
%         ...comparison of a calibrated power law over the whole population
%     relation.form: tandem accepts a resolved scan in grid and empty states...
%         ...and returns its full-curve particle means and tail comparisons....
%         ...median takes a grid and its curve in states and returns the...
%         ...number median alone, in median_dm_nm, without cfg....
%         ...conditional uses a mobility grid, da_nm and the AAC...
%         ...state. particle_mass uses fixed calibrated particle_mass_kg....
%         ...setpoint_mean uses all relation.points as described in...
%         ...docs/inversion.md, with FitCovariance, FormScale, TailScale...
%         ...and PartCorrelation in options. mobility_inverse uses the...
%         ...SI approximation ln(dm/nm) = a + q ln(da/100 nm), with a, q,...
%         ...temperature_k and pressure_pa, on a mobility grid....
%         ...size_power_law uses relation.points with da_nm, dm_nm, gsd_1...
%         ...and sweep, one power law of the mobility diameter in the...
%         ...aerodynamic diameter and one pooled width, on an...
%         ...aerodynamic grid, with the options of setpoint_mean
% ----------------------------------------------------------------------- %
%
% Outputs:
%     result: Mass concentration with its number, relation and calibration...
%         ...uncertainty terms (NaN when none is available), the mass per...
%         ...cell, k(dm) with its range flags, the mass share outside the...
%         ...calibrated range and the k(dm) provenance (ug/m3). The...
%         ...calibration term stays reported but leaves the total when the...
%         ...relation covariance already holds it. The forms tandem,...
%         ...setpoint_mean and size_power_law return the fields named in...
%         ...their own functions below. The last two give the mass share...
%         ...beyond the setpoints and no range flags of k(dm)
% ----------------------------------------------------------------------- %
% Method: log quadrature of (pi/6) rho_eff dm^3 over dN/dlog10 d;...
%     ...Tavakoli and Olfert (2014, Eqs. 3-5 and 7), particle mass from...
%     ...a (da, dm) pair through INV.RHO_EFF; Kiasadegh et al. (2026,...
%     ...Eqs. 33 and 34), k(dm) applied once through INV.CALIB_K.
% The quadrature is the midpoint rule on the grid cells....
%     ...Uncertainty terms are linear propagation of the state covariance...
%     ...through INV.DELTA_PROP, of the power-law covariance and of the...
%     ...relative k(dm) uncertainty, shared by every cell. JCGM 100:2008,...
%     ...section 5, gives the covariance propagation and combination.
%     ...The total combines the terms that are available and counts the...
%     ...shared k(dm) factor once.

if nargin < 5 || isempty(options), options = struct(); end
if isstruct(relation) && isscalar(relation) && ...
        isfield(relation, 'form') && strcmp(relation.form, 'tandem')
    result = tandem_mass(grid, cfg);
    return
end
if isstruct(relation) && isscalar(relation) && ...
        isfield(relation, 'form') && strcmp(relation.form, 'median')
    result = struct('median_dm_nm', curve_median(grid, states));
    return
end
if isstruct(relation) && isscalar(relation) && ...
        isfield(relation, 'form') && strcmp(relation.form, 'setpoint_mean')
    result = setpoint_mass(grid, states, relation, cfg, options);
    return
end
if isstruct(relation) && isscalar(relation) && ...
        isfield(relation, 'form') && strcmp(relation.form, 'size_power_law')
    result = size_mass(grid, states, relation, cfg, options);
    return
end
allowed = {'covariance_cm6', 'resolution', 'InputForm', 'Lognormal'};
if isstruct(relation) && isscalar(relation) && ...
        isfield(relation, 'form') && strcmp(relation.form, 'mobility_inverse')
    allowed = [allowed, { ...
        'FitCovariance', 'FormScale', 'TailScale', 'PartCorrelation', ...
        'FormDistribution', 'TailDistribution', 'CorrelationModel', ...
        'FormShiftUgM3', 'TailShiftUgM3', 'NumberStandardUncertainty'}];
    INV.MASS_UNCERTAINTY([], options);
    INV.MASS_FIT([], [], {}, {}, option(options, 'FitCovariance', ''));
end
if ~isstruct(options) || ~isscalar(options) || ...
        any(~ismember(fieldnames(options), allowed))
    fail('Options', 'Unknown mass option.');
end
if ~isa(grid, 'INV.Grid') || grid.dim ~= 1 || ...
        ~strcmp(grid.discrete, 'log')
    fail('Grid', 'Require a one-dimensional log INV.Grid (nm).');
end
if ~isnumeric(states) || ~isreal(states) || ~iscolumn(states) || ...
        numel(states) ~= grid.Ne || any(~isfinite(states)) || ...
        any(states < 0)
    fail('States', 'Require one nonnegative column per grid cell (cm^-3).');
end
if ~isstruct(relation) || ~isscalar(relation) || ...
        ~isfield(relation, 'form') || ~isfield(relation, 'calibrated_1') || ...
        ~islogical(relation.calibrated_1) || ~isscalar(relation.calibrated_1)
    fail('Relation', 'Require form and a logical calibrated_1.');
end
d_m = grid.elements(:) * 1e-9;
[~, width] = grid.dr();
input_form = option(options, 'InputForm', 'dN_dlog10d');
if ~any(strcmp(input_form, {'dN_dlog10d', 'bin_number'}))
    fail('Options', 'InputForm is dN_dlog10d or bin_number.');
end
if strcmp(input_form, 'bin_number')
    states = states./width;
    if isfield(options, 'covariance_cm6')
        if ~isequal(size(options.covariance_cm6), [grid.Ne grid.Ne])
            fail('Covariance', 'Require one covariance row per bin.');
        end
        options.covariance_cm6 = options.covariance_cm6./(width*width');
    end
end
to_ugm3 = 1e6 * 1e9; % cm^-3 to m^-3 and kg to ug
theta_jacobian = [];
switch relation.form
    case 'mobility_inverse'
        required = {'a', 'q', 'temperature_k', 'pressure_pa'};
        if ~all(isfield(relation, required)) || ...
                ~isnumeric(relation.a) || ~isreal(relation.a) || ...
                ~isscalar(relation.a) || ~isfinite(relation.a) || ...
                ~positive(relation.q)
            fail('Relation', 'The inverse diameter law needs a, q and AAC state.');
        end
        coordinate = 'mobility, inverse diameter approximation';
        dm_m = d_m;
        y = (log(grid.elements(:))-relation.a)/relation.q;
        da_m = 100e-9*exp(y);
        rho = INV.RHO_EFF(da_m, dm_m, relation.temperature_k, ...
            relation.pressure_pa, cfg);
        h = eps^(1/3);
        upper = INV.RHO_EFF(da_m*exp(h), dm_m, relation.temperature_k, ...
            relation.pressure_pa, cfg);
        lower = INV.RHO_EFF(da_m*exp(-h), dm_m, relation.temperature_k, ...
            relation.pressure_pa, cfg);
        slope = (log(upper)-log(lower))/(2*h);
        theta_jacobian = -slope.*[ones(size(y)), y]/relation.q;
    case 'conditional'
        required = {'da_nm', 'temperature_k', 'pressure_pa'};
        if ~all(isfield(relation, required)) || ~positive(relation.da_nm)
            fail('Relation', 'A conditional curve needs da_nm and AAC state.');
        end
        coordinate = 'mobility at fixed aerodynamic diameter';
        dm_m = d_m;
        rho = INV.RHO_EFF(relation.da_nm*1e-9, dm_m, ...
            relation.temperature_k, relation.pressure_pa, cfg);
    case 'particle_mass'
        if ~relation.calibrated_1 || ...
                ~isfield(relation, 'particle_mass_kg') || ...
                numel(relation.particle_mass_kg) ~= grid.Ne || ...
                any(~isfinite(relation.particle_mass_kg(:)) | ...
                relation.particle_mass_kg(:) <= 0)
            fail('Relation', 'Supply calibrated particle_mass_kg per cell.');
        end
        coordinate = 'supplied particle mass';
        dm_m = d_m;
        rho = relation.particle_mass_kg(:)./(pi/6*dm_m.^3);
    case 'power_law'
        required = {'rho_ref_kg_m3', 'dm_ref_nm', 'exponent'};
        if ~all(isfield(relation, required)) || ...
                ~positive(relation.rho_ref_kg_m3) || ...
                ~positive(relation.dm_ref_nm) || ...
                ~isnumeric(relation.exponent) || ...
                ~isscalar(relation.exponent) || ~isfinite(relation.exponent)
            fail('Relation', ...
                'A power law needs rho_ref_kg_m3, dm_ref_nm and exponent.');
        end
        coordinate = 'mobility';
        dm_m = d_m;
        ratio = dm_m / (relation.dm_ref_nm * 1e-9);
        rho = relation.rho_ref_kg_m3 * ratio .^ (relation.exponent - 3);
        % Derivatives of ln(rho) in log10(rho_ref) and in the exponent
        theta_jacobian = [log(10) * ones(size(ratio)), log(ratio)];
    case 'pairs'
        required = {'dm_nm', 'temperature_k', 'pressure_pa'};
        if ~all(isfield(relation, required)) || ...
                ~isnumeric(relation.dm_nm) || ...
                numel(relation.dm_nm) ~= grid.Ne || ...
                any(~isfinite(relation.dm_nm(:))) || ...
                any(relation.dm_nm(:) <= 0)
            fail('Relation', 'Pairs need dm_nm per cell and the AAC state.');
        end
        coordinate = 'aerodynamic';
        dm_m = double(relation.dm_nm(:)) * 1e-9;
        rho = INV.RHO_EFF(d_m, dm_m, relation.temperature_k, ...
            relation.pressure_pa, cfg);
    otherwise
        fail('Relation', 'Unknown particle mass relation.');
end

% Applying k(dm) once, only to densities that do not yet carry it
resolution = [];
if isfield(options, 'resolution'), resolution = options.resolution; end
if strcmp(relation.form, 'particle_mass')
    k = ones(size(dm_m));
    u_k = zeros(size(dm_m));
    k_parts = zeros(numel(dm_m), 5);
    in_range = true(size(dm_m));
    k_provenance = struct('part_variances', [1 1 1/3 1/3 1/3], ...
        'uncertainty_source', 'fixed particle mass');
else
    [k, u_k, in_range, ~, k_provenance, k_parts] = ...
        INV.CALIB_K(dm_m, cfg, resolution);
end
if ~relation.calibrated_1, rho = rho ./ k; end
particle_kg = pi / 6 * rho .* dm_m .^ 3;
cell_ugm3 = states .* particle_kg .* width * to_ugm3;
total = sum(cell_ugm3);

% Propagating each term linearly, k(dm) shared by every cell
u_number = NaN;
if isfield(options, 'covariance_cm6')
    covariance = options.covariance_cm6;
    if ~isnumeric(covariance) || ~isreal(covariance) || ...
            ~isequal(size(covariance), [grid.Ne grid.Ne]) || ...
            any(~isfinite(covariance(:)))
        fail('Covariance', 'Require an Ne x Ne state covariance (cm^-6).');
    end
    g = particle_kg .* width * to_ugm3;
    try
        [~, variance] = INV.DELTA_PROP(states, covariance, ...
            @(x, ~) deal(g.' * x, g.'), true(grid.Ne, 1));
    catch err
        if strcmp(err.identifier, 'sootMosaic:DELTA_PROP:Covariance')
            fail('Covariance', ...
                'The state covariance must be symmetric and nonnegative.');
        end
        rethrow(err);
    end
    u_number = sqrt(max(variance, 0)); % round-off only, after validation
end
u_relation = NaN;
calibration_in_relation = false;
if ~isempty(theta_jacobian) && isfield(relation, 'covariance') && ...
        ~isempty(relation.covariance)
    sigma = relation.covariance;
    if ~isnumeric(sigma) || ~isreal(sigma) || ...
            ~isequal(size(sigma), [2 2]) || any(~isfinite(sigma(:))) || ...
            norm(sigma - sigma.', 'fro') > 1e-10 * norm(sigma, 'fro') || ...
            min(eig((sigma + sigma.') / 2)) < -1e-10 * norm(sigma, 2)
            fail('Relation', ['The relation covariance must be a real ' ...
            'symmetric positive semidefinite 2 x 2 matrix.']);
    end
    % The covariance states whether it already holds the k(dm) uncertainty
    if ~isfield(relation, 'covariance_includes_calibration_1') || ...
            ~islogical(relation.covariance_includes_calibration_1) || ...
            ~isscalar(relation.covariance_includes_calibration_1)
        fail('Relation', ['A relation covariance needs a logical ' ...
            'covariance_includes_calibration_1.']);
    end
    calibration_in_relation = relation.covariance_includes_calibration_1;
    if calibration_in_relation && ~relation.calibrated_1
        fail('Relation', ...
            'Only a calibrated relation can hold the k(dm) uncertainty.');
    end
    jacobian = cell_ugm3.' * theta_jacobian;
    u_relation = sqrt(max(jacobian * sigma * jacobian.', 0)); % round-off
end
calibration_jacobian = -(cell_ugm3.'*k_parts);
if isfield(k_provenance, 'relative_parameter_basis') && ...
        ~isempty(k_provenance.relative_parameter_basis)
    calibration_sd = -cell_ugm3.'*k_provenance.relative_parameter_basis;
    u_calibration = norm(calibration_sd);
elseif all(isfinite(k_parts(:)))
    calibration_sd = calibration_jacobian .* ...
        sqrt(k_provenance.part_variances);
    u_calibration = norm(calibration_sd);
else
    calibration_sd = -sum(cell_ugm3.*u_k);
    u_calibration = abs(calibration_sd);
end
terms = [u_number, u_relation, u_calibration];
supplied = ~isnan(terms);
% A relation covariance that holds k(dm) already carries the calibration term
if calibration_in_relation, supplied(3) = false; end
u_total = NaN;
if any(supplied), u_total = sqrt(sum(terms(supplied) .^ 2)); end
result = struct('mass_ugm3', total, 'coordinate', coordinate, ...
    'u_number_ugm3', u_number, 'u_relation_ugm3', u_relation, ...
    'u_calibration_ugm3', u_calibration, ...
    'calibration_in_relation_1', calibration_in_relation, ...
    'u_total_ugm3', u_total, ...
    'terms_included', {{'number', 'relation', 'calibration'}}, ...
    'cell_mass_ugm3', cell_ugm3, 'particle_mass_kg', particle_kg, ...
    'rho_eff_kg_m3', rho, 'dm_nm', dm_m * 1e9, 'k', k, ...
    'k_u_rel', u_k, 'k_in_range', in_range, ...
    'mass_share_out_of_range', sum(cell_ugm3(~in_range)) / total, ...
    'calibrated_1', relation.calibrated_1, 'k_provenance', k_provenance);
result.terms_included = result.terms_included(supplied);
result.N_cm3_inv = sum(states.*width);
result.mean_particle_mass_kg = total/to_ugm3/result.N_cm3_inv;
result.calibration_sensitivity_ugm3 = calibration_sd;
result.mean_calibration_sensitivity_kg = ...
    calibration_sd/to_ugm3/result.N_cm3_inv;
result.k_parts = k_parts;
result.k_provenance = rmfield(k_provenance, intersect(fieldnames(k_provenance), ...
    {'data_file', 'registry', 'source_id', 'uncertainty_configured'}));
result.n_k_out_of_range = nnz(~in_range);
result.input_form = input_form;
if isfield(options, 'Lognormal')
    ln = options.Lognormal;
    if ~strcmp(relation.form, 'power_law') || ...
            ~(relation.calibrated_1 || ~cfg.calibration.k_dm.enabled) || ...
            ~isstruct(ln) || ~isscalar(ln) || ...
            ~all(isfield(ln, {'N_cm3', 'dg_nm', 'gsd'}))
        fail('Lognormal', 'The closed form needs a calibrated power law and lognormal parameters.');
    end
    validateattributes(ln.N_cm3, {'numeric'}, ...
        {'real', 'scalar', 'finite', 'nonnegative'});
    validateattributes(ln.dg_nm, {'numeric'}, {'scalar'});
    validateattributes(ln.gsd, {'numeric'}, {'scalar'});
    mass_ref = pi/6*relation.rho_ref_kg_m3*(relation.dm_ref_nm*1e-9)^3;
    result.hatch_choate_ugm3 = ln.N_cm3*to_ugm3*INV.HATCH_CHOATE( ...
        ln.dg_nm/relation.dm_ref_nm, ln.gsd, relation.exponent, mass_ref);
    result.quadrature_minus_hc_ugm3 = total-result.hatch_choate_ugm3;
end
result.mean_mass_sd_kg = NaN;
if isfield(options, 'covariance_cm6') && result.N_cm3_inv > 0
    g = width.*(particle_kg-result.mean_particle_mass_kg)/result.N_cm3_inv;
    result.mean_mass_sd_kg = sqrt(max(g.'*options.covariance_cm6*g, 0));
end
if strcmp(relation.form, 'mobility_inverse')
    result.relation_sensitivity_ugm3 = cell_ugm3.'*theta_jacobian;
    result = mobility_uncertainty(result, relation, options);
end
end

function r = setpoint_mass(grid, states, relation, cfg, options)
% "setpoint_mass" fits all setpoint means and integrates their power law.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     relation.points: One row per setpoint, with da_nm, mean_mass_kg,...
%         ...calibration_sensitivity_kg, alternative_mass_kg and sweep
%     options: FitCovariance, independent, sweep, day or a supplied matrix,...
%         ...FormScale, TailScale, NumberStandardUncertainty and...
%         ...PartCorrelation in the order fit, form, calibration, tail
% Outputs:
%     r: Total, separate standard uncertainties, sensitivity cases and...
%         ...their possible combinations (ug/m3)
% ----------------------------------------------------------------------- %
% Method: Equal-weight regression of ln(mean mass) on ln(da/100 nm),...
%     ...with first-order covariance propagation, JCGM 100:2008, section 5.

allowed = {'FitCovariance', 'FormScale', 'TailScale', 'PartCorrelation', ...
    'FormDistribution', 'TailDistribution', 'CorrelationModel', ...
    'NumberStandardUncertainty'};
if ~isstruct(options) || ~isscalar(options) || ...
        any(~ismember(fieldnames(options), allowed))
    fail('Options', 'Unknown setpoint mass option.');
end
choice = option(options, 'FitCovariance', '');
INV.MASS_FIT([], [], {}, {}, choice);
INV.MASS_UNCERTAINTY([], options);
if ~isa(grid, 'INV.Grid') || grid.dim ~= 1 || ...
        ~strcmp(grid.discrete, 'log') || ~isnumeric(states) || ...
        ~isreal(states) || ~iscolumn(states) || numel(states) ~= grid.Ne || ...
        any(~isfinite(states) | states < 0)
    fail('States', 'Require a log grid and one nonnegative state column.');
end
if ~isfield(relation, 'points') || ~isstruct(relation.points) || ...
        ~all(isfield(relation.points, {'da_nm', 'mean_mass_kg', ...
        'calibration_sensitivity_kg', 'alternative_mass_kg', 'sweep'}))
    fail('Relation', 'Supply the setpoint means and their sensitivities.');
end
p = relation.points(:);
d = [p.da_nm]';
m = [p.mean_mass_kg]';
r = struct('mass_ugm3', NaN, 'u_fit_ugm3', NaN, ...
    'u_form_ugm3', NaN, 'u_calibration_ugm3', NaN, 'u_tail_ugm3', NaN, ...
    'u_total_ugm3', NaN, 'n_setpoints', numel(p), ...
    'n_missing_setpoints', nnz(~isfinite(m) | m <= 0), ...
    'points', p, 'complete_1', false, 'uncertainty_complete_1', false, ...
    'flags', {{}});
r.N_cm3_inv = NaN;
if numel(p) < 3 || any(~isfinite(d) | d <= 0) || ...
        r.n_missing_setpoints > 0
    r.flags{end+1} = 'setpoint_mean_unavailable';
    return
end
x = log(d/100);
a = [ones(size(x)), x];
if rank(a) < 2
    r.flags{end+1} = 'setpoint_rank_unresolved';
    return
end
days = {};
if isfield(p, 'day'), days = {p.day}; end
fit = INV.MASS_FIT(x, log(m), {p.sweep}, days, choice);
r.flags = [r.flags, fit.flags];
beta = fit.coefficients;
residual = fit.residual;
cov_independent = fit.independent;
cov_sweep = fit.sweep;
z = log(grid.elements(:)/100);
design = [ones(size(z)), z];
mass = exp(design*beta);
fixed = struct('form', 'particle_mass', 'calibrated_1', true, ...
    'particle_mass_kg', mass);
base = INV.MASS(grid, states, fixed, cfg);
r.mass_ugm3 = base.mass_ugm3;
r.N_cm3_inv = base.N_cm3_inv;
r.cell_mass_ugm3 = base.cell_mass_ugm3;
r.particle_mass_kg = mass;
r.coefficients = beta;
r.covariance_independent = cov_independent;
r.covariance_sweep = cov_sweep;
r.covariance_day = fit.day;
r.covariance_supplied = fit.supplied;
r.residual_ln = residual;
j = base.cell_mass_ugm3'*design;
r.u_fit_independent_ugm3 = sqrt(max(j*cov_independent*j', 0));
r.u_fit_sweep_ugm3 = NaN;
if all(isfinite(cov_sweep(:)))
    r.u_fit_sweep_ugm3 = sqrt(max(j*cov_sweep*j', 0));
end
r.u_fit_day_ugm3 = propagated(j, fit.day);
r.u_fit_supplied_ugm3 = propagated(j, fit.supplied);
r.u_fit_ugm3 = propagated(j, fit.covariance);
sensitivities = vertcat(p.calibration_sensitivity_kg);
if size(sensitivities, 1) ~= numel(m) || isempty(sensitivities) || ...
        ~isnumeric(sensitivities) || ~isreal(sensitivities)
    fail('Relation', 'Require calibration sensitivities for every point.');
end
r.calibration_sensitivity_ugm3 = j*(a\(sensitivities./m));
r.u_calibration_parts_ugm3 = abs(r.calibration_sensitivity_ugm3);
r.u_calibration_ugm3 = norm(r.calibration_sensitivity_ugm3);
% The quadratic uses the same points, with no change of their weights
quadratic = [a, x.^2];
r.quadratic_mass_ugm3 = NaN;
if rank(quadratic) == 3
    fixed.particle_mass_kg = exp([design, z.^2]*(quadratic\log(m)));
    alternative = INV.MASS(grid, states, fixed, cfg);
    r.quadratic_mass_ugm3 = alternative.mass_ugm3;
else
    r.flags{end+1} = 'form_case_unavailable';
end
r.form_shift_ugm3 = r.quadratic_mass_ugm3-r.mass_ugm3;
alternatives = vertcat(p.alternative_mass_kg);
r.tail_case_mass_ugm3 = NaN(1, size(alternatives, 2));
for k = 1:size(alternatives, 2)
    value = alternatives(:, k);
    if any(~isfinite(value) | value <= 0)
        r.flags{end+1} = sprintf('tail_case_%d_unavailable', k);
        continue
    end
    fixed.particle_mass_kg = exp(design*(a\log(value)));
    alternative = INV.MASS(grid, states, fixed, cfg);
    r.tail_case_mass_ugm3(k) = alternative.mass_ugm3;
end
r.tail_shift_ugm3 = r.tail_case_mass_ugm3-r.mass_ugm3;
r.complete_1 = true;
outside = grid.elements(:) < min(d) | grid.elements(:) > max(d);
r.mass_share_beyond_setpoints = sum(r.cell_mass_ugm3(outside))/r.mass_ugm3;
r.n_cells_beyond_setpoints = nnz(outside);
r.fit_degrees_of_freedom = [numel(m)-2, fit.n_sweeps-1];
r.n_fit_clusters = fit.n_sweeps;
r.n_fit_days = fit.n_days;
r.day_degrees_of_freedom = fit.n_days-1;
r.fit_source = {'Seber and Lee 2003, chapter 3', ...
    'Cameron and Miller 2015, section II'};
r = INV.MASS_UNCERTAINTY(r, options);
end

function r = size_mass(grid, states, relation, cfg, options)
% "size_mass" integrates the mass from a power law of size and one width.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     relation: points with da_nm, dm_nm, gsd_1 and sweep, one per...
%         ...setpoint, calibrated_1, true to leave k(dm) out, and the...
%         ...temperature_k and pressure_pa of the classifier
%     options: The options of setpoint_mass
% Outputs:
%     r: Total with the fields of setpoint_mass, the coefficients in...
%         ...ln(dm/nm) and the pooled width. A width that a setpoint lacks...
%         ...leaves the pooling to the others, counted in n_missing_widths....
%         ...The curve comparisons of the tail do not apply to this form...
%         ...and stay NaN, and so does the calibration term without a...
%         ...configured uncertainty of k(dm)
% ----------------------------------------------------------------------- %
% Method: ln(dm) = a + q ln(da/100 nm) by least squares over the setpoints....
%     ...The mass at an aerodynamic diameter is the mean pair mass over a...
%     ...lognormal around that size, Sipkens, Sapkota and Corbin (2026,...
%     ...Eqs. 41-45) with the aerodynamic diameter as the conditioning...
%     ...diameter, pair mass of Tavakoli and Olfert (2014, Eqs. 3-5). The...
%     ...width is the root mean square of ln(gsd). Fit term by first-order...
%     ...propagation, JCGM 100:2008, section 5.

allowed = {'FitCovariance', 'FormScale', 'TailScale', 'PartCorrelation', ...
    'FormDistribution', 'TailDistribution', 'CorrelationModel', ...
    'NumberStandardUncertainty'};
if ~isstruct(options) || ~isscalar(options) || ...
        any(~ismember(fieldnames(options), allowed))
    fail('Options', 'Unknown size relation option.');
end
INV.MASS_UNCERTAINTY([], options);
if ~isa(grid, 'INV.Grid') || grid.dim ~= 1 || ...
        ~strcmp(grid.discrete, 'log') || ~isnumeric(states) || ...
        ~isreal(states) || ~iscolumn(states) || numel(states) ~= grid.Ne || ...
        any(~isfinite(states) | states < 0)
    fail('States', 'Require a log grid and one nonnegative state column.');
end
if ~all(isfield(relation, {'points', 'calibrated_1', 'temperature_k', ...
        'pressure_pa'})) || ~isstruct(relation.points) || ...
        ~all(isfield(relation.points, {'da_nm', 'dm_nm', 'gsd_1', 'sweep'}))
    fail('Relation', 'Supply the sizes and widths of the setpoints.');
end
p = relation.points(:);
d = [p.da_nm]';
dm = [p.dm_nm]';
gsd = [p.gsd_1]';
n_labels = 1;
if isfield(p, 'calibration_sensitivity_kg') && ~isempty(p)
    n_labels = numel(p(1).calibration_sensitivity_kg);
end
r = struct('mass_ugm3', NaN, 'u_fit_ugm3', NaN, 'u_form_ugm3', NaN, ...
    'u_calibration_ugm3', NaN, 'u_tail_ugm3', NaN, 'u_total_ugm3', NaN, ...
    'n_setpoints', numel(p), ...
    'n_missing_setpoints', nnz(~isfinite(dm) | dm <= 0), ...
    'n_missing_widths', nnz(~isfinite(gsd) | gsd < 1), ...
    'points', p, 'complete_1', false, 'uncertainty_complete_1', false, ...
    'flags', {{}}, 'N_cm3_inv', NaN);
if numel(p) < 3 || any(~isfinite(d) | d <= 0) || ...
        r.n_missing_setpoints > 0 || r.n_missing_widths == numel(p)
    r.flags{end+1} = 'setpoint_size_unavailable';
    return
end
if r.n_missing_widths > 0, r.flags{end+1} = 'setpoint_width_missing'; end
x = log(d/100);
a = [ones(size(x)), x];
if rank(a) < 2
    r.flags{end+1} = 'setpoint_rank_unresolved';
    return
end
days = {};
if isfield(p, 'day'), days = {p.day}; end
fit = INV.MASS_FIT(x, log(dm), {p.sweep}, days, ...
    option(options, 'FitCovariance', ''));
r.flags = [r.flags, fit.flags];
held = isfinite(gsd) & gsd >= 1;
width = sqrt(mean(log(gsd(held)).^2));
da = grid.elements(:);
z = log(da/100);
design = [ones(size(z)), z];
cell_mass = @(ln_dm) lognormal_mass(da*1e-9, exp(ln_dm)*1e-9, width, ...
    relation, cfg);
fixed = @(mass) INV.MASS(grid, states, struct('form', 'particle_mass', ...
    'calibrated_1', true, 'particle_mass_kg', mass), cfg);
[mass, u_k] = cell_mass(design*fit.coefficients);
base = fixed(mass);
r.mass_ugm3 = base.mass_ugm3;
r.N_cm3_inv = base.N_cm3_inv;
r.cell_mass_ugm3 = base.cell_mass_ugm3;
r.particle_mass_kg = mass;
r.coefficients = fit.coefficients;
r.pooled_gsd_1 = exp(width);
r.residual_ln = fit.residual;
for name = {'independent', 'sweep', 'day', 'supplied'}
    r.(['covariance_' name{1}]) = fit.(name{1});
end
% Central differences of the total in both coefficients
step = 1e-4;
j = zeros(1, 2);
for k = 1:2
    shift = zeros(2, 1);
    shift(k) = step;
    up = fixed(cell_mass(design*(fit.coefficients+shift)));
    down = fixed(cell_mass(design*(fit.coefficients-shift)));
    j(k) = (up.mass_ugm3-down.mass_ugm3)/(2*step);
end
for name = {'independent', 'sweep', 'day', 'supplied'}
    r.(['u_fit_' name{1} '_ugm3']) = propagated(j, fit.(name{1}));
end
r.u_fit_ugm3 = propagated(j, fit.covariance);
r.calibration_sensitivity_ugm3 = NaN(1, n_labels);
r.u_calibration_parts_ugm3 = NaN(1, n_labels);
if all(isfinite(u_k))
    r.u_calibration_ugm3 = sum(r.cell_mass_ugm3.*u_k);
end
% The curved line in ln(dm) is the comparison of the form
quadratic = [a, x.^2];
r.quadratic_mass_ugm3 = NaN;
if rank(quadratic) == 3
    alternative = fixed(cell_mass([design, z.^2]*(quadratic\log(dm))));
    r.quadratic_mass_ugm3 = alternative.mass_ugm3;
else
    r.flags{end+1} = 'form_case_unavailable';
end
r.form_shift_ugm3 = r.quadratic_mass_ugm3-r.mass_ugm3;
r.tail_case_mass_ugm3 = NaN(1, 4);
r.tail_shift_ugm3 = NaN(1, 4);
r.complete_1 = true;
outside = da < min(d) | da > max(d);
r.mass_share_beyond_setpoints = sum(r.cell_mass_ugm3(outside))/r.mass_ugm3;
r.n_cells_beyond_setpoints = nnz(outside);
r.fit_degrees_of_freedom = [numel(dm)-2, fit.n_sweeps-1];
r.n_fit_clusters = fit.n_sweeps;
r.n_fit_days = fit.n_days;
r.day_degrees_of_freedom = fit.n_days-1;
r.fit_source = {'Seber and Lee 2003, chapter 3', ...
    'Cameron and Miller 2015, section II'};
r = INV.MASS_UNCERTAINTY(r, options);
end

function [mass_kg, u_rel] = lognormal_mass(da_m, dm_m, width, relation, cfg)
% "lognormal_mass" gives the mean pair mass over a lognormal of one width....
%     ...Nodes span six deviations, truncation below 2e-5 to a geometric...
%     ...standard deviation of 2.5 for exponents of the pair mass up to 2....
%     ...u_rel is the mass-weighted relative uncertainty of k(dm).
z = linspace(-6, 6, 241);
weight = exp(-z.^2/2);
weight = weight/sum(weight);
nodes = dm_m.*exp(width*z);
pair = pi/6*INV.RHO_EFF(repmat(da_m, 1, numel(z)), nodes, ...
    relation.temperature_k, relation.pressure_pa, cfg).*nodes.^3;
u = zeros(size(pair));
if ~relation.calibrated_1
    [k, u] = INV.CALIB_K(nodes, cfg);
    pair = pair./k;
end
mass_kg = pair*weight';
u_rel = ((pair.*reshape(u, size(pair)))*weight')./mass_kg;
end

function value = option(s, key, fallback)
% "option" reads a supplied value or its stated absence.
value = fallback;
if isfield(s, key), value = s.(key); end
end

function value = propagated(j, covariance)
% "propagated" retains missing parameter uncertainty.
value = NaN;
if all(isfinite(covariance(:)))
    value = sqrt(max(j*covariance*j', 0));
end
end

function r = mobility_uncertainty(r, relation, options)
% "mobility_uncertainty" propagates the inverse law and supplied comparisons.
fit = INV.MASS_FIT([], [], {}, {}, option(options, 'FitCovariance', ''));
if isfield(relation, 'fit'), fit = relation.fit; end
choice = option(options, 'FitCovariance', '');
if isnumeric(choice) && ~isempty(choice)
    selected = INV.MASS_FIT([], [], {}, {}, choice);
    fit.supplied = selected.supplied;
    choice = 'supplied';
elseif isempty(choice) && isfield(relation, 'covariance') && ...
        ~isempty(relation.covariance)
    fit.supplied = relation.covariance;
    choice = 'supplied';
end
for name = {'independent', 'sweep', 'day', 'supplied'}
    r.(['u_fit_' name{1} '_ugm3']) = ...
        propagated(r.relation_sensitivity_ugm3, fit.(name{1}));
end
r.u_fit_ugm3 = NaN;
if ~isempty(choice), r.u_fit_ugm3 = r.(['u_fit_' choice '_ugm3']); end
r.form_shift_ugm3 = option(options, 'FormShiftUgM3', NaN);
r.tail_shift_ugm3 = option(options, 'TailShiftUgM3', NaN);
if ~isfield(options, 'NumberStandardUncertainty')
    options.NumberStandardUncertainty = r.u_number_ugm3;
end
if r.calibration_in_relation_1, r.u_calibration_ugm3 = 0; end
r = INV.MASS_UNCERTAINTY(r, options);
end

function yes = positive(value)
yes = isnumeric(value) && isscalar(value) && isreal(value) && ...
    isfinite(value) && value > 0;
end

function fail(reason, message)
error(['sootMosaic:MASS:' reason], '%s', message);
end

function row = tandem_mass(scan, cfg)
% "tandem_mass" integrates one full curve and its tail comparisons.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     scan: Resolved tandem scan, including its observation and configuration
%     cfg: Procedure calibration settings shared by all scans
% Outputs:
%     row: Particle means, conditional median, sensitivities and flags. A...
%         ...scan on route B, the fallback of an incomplete record, takes...
%         ...its means from the number distribution of its export with...
%         ...the flag export_route and no tail comparison. curve_dm_nm (nm)...
%         ...and curve_1 (number per ln dm, arbitrary unit) hold the...
%         ...distribution behind the means and peak_dm_nm its highest point
% ----------------------------------------------------------------------- %
row = struct('scan', scan.scan_key, 'da_nm', scan.setpoint_nm, ...
    'recorded_day', '', ...
    'mean_mass_kg', NaN, 'mean_mass_without_k_kg', NaN, 'median_dm_nm', NaN, ...
    'k_sensitivity_kg', NaN(1, 5), ...
    'record_counts', NaN, 'counts', [], 'record_bins', [], 'curve_counts', NaN, ...
    'alternative_mass_kg', NaN(1, 4), 'above_top_number_share', NaN, ...
    'above_top_mass_share', NaN, 'n_cells_above_top', NaN, ...
    'peak_above_top_1', false, 'n_k_out_of_range', NaN, ...
    'omitted_seconds_1', NaN, 'omitted_counts_1', NaN, ...
    'curve_dm_nm', [], 'curve_1', [], 'peak_dm_nm', NaN, ...
    'export_variants', struct([]), 'flags', {{}});
if isfield(scan, 'flags'), row.flags = reshape(cellstr(scan.flags), 1, []); end
if isstruct(scan.observation) && isfield(scan.observation, 'recorded_day')
    row.recorded_day = scan.observation.recorded_day;
end
if isstruct(scan.observation) && isfield(scan.observation, 'values')
    obs = scan.observation;
    row.counts = obs.values(:);
    row.record_bins = (1:numel(row.counts))';
    if isfield(obs, 'mask') && isfield(obs.mask, 'left_out_counts')
        row.counts = NaN(obs.mask.record_bin_count, 1);
        row.counts(obs.record_bins) = obs.values(:);
        omitted = true(size(row.counts));
        omitted(obs.record_bins) = false;
        row.counts(omitted) = obs.mask.left_out_counts(:);
        row.record_bins = (1:numel(row.counts))';
    end
    row.record_counts = sum(row.counts);
end
if isfield(scan, 'exclusion') && ~isempty(scan.exclusion)
    row.flags{end+1} = 'record_flag';
end
if isempty(scan.observation) && ~isempty(scan.config) && ...
        isfield(scan, 'route') && strcmp(scan.route, 'B') && ...
        isfield(scan, 'export') && isstruct(scan.export) && ...
        ~isempty(scan.export)
    row = export_means(row, scan, cfg);
    return
end
if isempty(scan.observation) || isempty(scan.config)
    row.flags{end+1} = 'no_record';
    return
end
c = scan.config;
try
    s = smooth_scan(scan.observation, c);
catch err
    detail = failure_detail(err, 'smooth', scan.scan_key, true);
    row.flags{end+1} = detail.reason;
    return
end
row.omitted_seconds_1 = s.omitted_seconds_1;
row.omitted_counts_1 = s.omitted_counts_1;
row.record_counts = s.record_counts;
row.curve_counts = s.counts;
if ~isempty(s.flag), row.flags{end+1} = s.flag; end
if isempty(s.curve_1)
    row.flags{end+1} = 'mean_unavailable';
    return
end
% The curve and its highest point stay with the row, so another relation...
    % ...of the condition needs no second pass over the counts
row.curve_dm_nm = s.dm_nm(:);
row.curve_1 = s.curve_1(:);
row.peak_dm_nm = s.size_nm;
% A flag leaves every cell in the mean
grid = INV.Grid({s.dm_nm'});
[row, relation, resolution, m] = particle_means(row, grid, s.curve_1, ...
    scan, cfg);
above = s.dm_nm > s.last_channel_nm;
row.n_cells_above_top = nnz(above);
row.above_top_number_share = sum(s.curve_1(above))/sum(s.curve_1);
row.above_top_mass_share = sum(m.cell_mass_ugm3(above))/m.mass_ugm3;
row.peak_above_top_1 = s.size_nm > s.last_channel_nm;
if row.peak_above_top_1, row.flags{end+1} = 'peak_above_top'; end
if row.n_k_out_of_range > 0, row.flags{end+1} = 'k_out_of_range'; end
cases = {struct('StrengthFactor', 10^-0.5), ...
    struct('StrengthFactor', 10^0.5), struct('Ends', 'free')};
for k = 1:numel(cases)
    curve = INV.PEAK_CURVE(s.rows.volume_cm3.*s.rows.response, ...
        s.rows.counts, false, cases{k});
    if isempty(curve)
        row.flags{end+1} = sprintf('tail_case_%d_unavailable', k);
        continue
    end
    value = INV.MASS(grid, curve, relation, c, struct('resolution', resolution));
    row.alternative_mass_kg(k) = value.mean_particle_mass_kg;
end
truncated = s.curve_1.*~above;
if any(truncated)
    value = INV.MASS(grid, truncated, relation, c, struct('resolution', resolution));
    row.alternative_mass_kg(4) = value.mean_particle_mass_kg;
else
    row.flags{end+1} = 'tail_case_4_unavailable';
end
end

function value = curve_median(grid, curve)
% "curve_median" gives the number median diameter of one distribution.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     grid: One-dimensional log INV.Grid of diameters (nm)
%     curve: dN/dlog10(d) at the grid cells, in any unit
% Outputs:
%     value: Diameter that halves the number (nm)
% ----------------------------------------------------------------------- %
% The number is counted at the cell boundaries and spread evenly in ln(d)...
    % ...inside a cell
[~, width] = grid.dr();
cumulative = [0; cumsum(curve(:).*width)];
cumulative = cumulative/cumulative(end);
upper = find(cumulative >= 0.5, 1);
bounds = log(grid.nodes{1}(upper-1:upper));
value = exp(bounds(1)+(0.5-cumulative(upper-1)) / ...
    (cumulative(upper)-cumulative(upper-1))*(bounds(2)-bounds(1)));
end

function [row, relation, resolution, m] = particle_means(row, grid, curve, ...
        scan, cfg)
% "particle_means" gives the mean particle masses, the median and the k(dm)...
%     ...sensitivities of one number distribution at a setpoint.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     row: Mass row of the scan
%     grid: Mobility grid of the distribution (nm)
%     curve: dN/dlog10(dm) at the grid cells (cm^-3)
%     scan: Resolved tandem scan with its configuration
%     cfg: Procedure calibration settings shared by all scans
% Outputs:
%     row: The row with its means, median, sensitivities and the number...
%         ...of cells outside the range of k(dm)
%     relation: Conditional relation of the setpoint
%     resolution: AAC and DMA resolutions (-)
%     m: Result of INV.MASS with k(dm)
% ----------------------------------------------------------------------- %
c = scan.config;
state = c.si.scan;
relation = struct('form', 'conditional', 'calibrated_1', false, ...
    'da_nm', scan.setpoint_nm, 'temperature_k', state.aac_temperature_deg_c, ...
    'pressure_pa', state.aac_pressure_kpa);
% A flow that the scan does not record leaves its resolution unknown
resolution = [flow_ratio(state, 'aac_sheath_flow_lpm', 'aac_sample_flow_lpm'), ...
    flow_ratio(state, 'dma_sheath_flow_lpm', 'dma_aerosol_flow_lpm')];
if ~isequaln(c.calibration.k_dm, cfg.calibration.k_dm)
    error('sootMosaic:main_total_mass:Calibration', ...
        'All scans must use the procedure calibration settings.');
end
m = INV.MASS(grid, curve, relation, c, struct('resolution', resolution));
row.mean_mass_kg = m.mean_particle_mass_kg;
uncorrected = relation;
uncorrected.calibrated_1 = true;
raw_mass = INV.MASS(grid, curve, uncorrected, c, ...
    struct('resolution', resolution));
row.mean_mass_without_k_kg = raw_mass.mean_particle_mass_kg;
row.median_dm_nm = curve_median(grid, curve);
row.k_sensitivity_kg = zeros(1, 5);
row.k_sensitivity_kg(1:numel(m.mean_calibration_sensitivity_kg)) = ...
    m.mean_calibration_sensitivity_kg;
row.n_k_out_of_range = m.n_k_out_of_range;
end

function row = export_means(row, scan, cfg)
% "export_means" takes the particle means of a route B scan from its export.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     row: Mass row of the scan
%     scan: Route B scan with its export observation and configuration
%     cfg: Procedure calibration settings shared by all scans and...
%         ...total_mass.export_efficiency
% Outputs:
%     row: The row with the means of the exported number distribution...
%         ...and the flag export_route. The channels keep the export...
%         ...settings of their charge and loss corrections. The field...
%         ...export_variants holds the means for each counter efficiency...
%         ...the observation has, printed for the channels as exported and...
%         ...replaced for those with the efficiency of CPC_EFF, and...
%         ...EXPORT_EFFICIENCY enters the chosen one. The export reaches...
%         ...the top of the scan, so its top comparison is the nominal...
%         ...mean, and it has no curve for the strength and end...
%         ...comparisons. No record second is left out
% ----------------------------------------------------------------------- %
o = scan.export;
row.flags{end+1} = 'export_route';
if isfield(o, 'recorded_day'), row.recorded_day = o.recorded_day; end
channels = struct('printed', o.values(:));
if isfield(o, 'efficiency_replaced')
    % The counter efficiency of CPC_EFF in place of the software array, once
    if ~isequal(option(o, 'efficiency_replaced_applied', false), true) || ...
            ~isequal(option(o, 'efficiency_replaced_applications', 0), 1)
        fail('ExportEfficiency', ...
            'The efficiency replacement of an export must be applied once.');
    end
    channels.replaced = o.efficiency_replaced(:);
end
soot = isfield(scan.config, 'cpc') && ...
    strcmp(scan.config.cpc.efficiency_model, 'soot_fit');
d = o.diameter_nm(:);
variants = struct();
for name = fieldnames(channels)'
    n = channels.(name{1});
    if numel(d) < 2 || numel(d) ~= numel(n) || ...
            numel(unique(d)) ~= numel(d) || any(~isfinite(d) | d <= 0) || ...
            any(~isfinite(n) | n < 0) || ~any(n > 0)
        row.flags{end+1} = 'mean_unavailable';
        return
    end
    [ordered, order] = sort(d);
    n = n(order);
    one = particle_means(row, INV.Grid({ordered'}), n, scan, cfg);
    one.curve_dm_nm = ordered;
    one.curve_1 = n;
    [~, top] = max(n);
    one.peak_dm_nm = ordered(top);
    one.alternative_mass_kg(4) = one.mean_mass_kg;
    flag = {};
    if strcmp(name{1}, 'replaced')
        flag = {'efficiency_replaced'};
    elseif soot
        flag = {'efficiency_as_exported'};
    end
    variants.(name{1}) = struct('mean_mass_kg', one.mean_mass_kg, ...
        'mean_mass_without_k_kg', one.mean_mass_without_k_kg, ...
        'median_dm_nm', one.median_dm_nm, ...
        'k_sensitivity_kg', one.k_sensitivity_kg, ...
        'alternative_mass_kg', one.alternative_mass_kg, ...
        'n_k_out_of_range', one.n_k_out_of_range, ...
        'curve_dm_nm', one.curve_dm_nm, 'curve_1', one.curve_1, ...
        'peak_dm_nm', one.peak_dm_nm, 'flag', {flag});
end
row.export_variants = variants;
row.omitted_seconds_1 = 0;
row.omitted_counts_1 = 0;
row.n_cells_above_top = 0;
row.above_top_number_share = 0;
row.above_top_mass_share = 0;
for k = 1:3
    row.flags{end+1} = sprintf('tail_case_%d_unavailable', k);
end
row = INV.EXPORT_EFFICIENCY(row, cfg);
if row.n_k_out_of_range > 0, row.flags{end+1} = 'k_out_of_range'; end
end

function value = flow_ratio(state, upper, lower)
% "flow_ratio" gives the ratio of two recorded flows, NaN where one is absent.
value = NaN;
if isfield(state, upper) && isfield(state, lower) && ...
        isscalar(state.(upper)) && isscalar(state.(lower))
    value = state.(upper)/state.(lower);
end
end
