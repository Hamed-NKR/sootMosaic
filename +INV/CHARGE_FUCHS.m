function [f_frac, info] = CHARGE_FUCHS(d_m, n_max, temp_k, pressure_pa, ...
    ions, constants)
% "CHARGE_FUCHS" calculates the steady bipolar charge distribution of...
%     ...conducting spheres with the limiting-sphere model.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     d_m: Positive diameter vector, one output row per diameter (m)
%     n_max: Largest charge number of the balance, or empty for the...
%         ...automatic choice at the largest diameter (e)
%     temp_k: Gas temperature taken for the charger (K)
%     pressure_pa: Gas pressure taken for the charger (Pa)
%     ions: Two rows, positive and negative ion, with the columns...
%         ...electrical mobility (cm^2/(V s)) and ion mass (u). The...
%         ...mobility is read as the one at 298.15 K and 101325 Pa, a...
%         ...project assumption
%     constants: Physical constants of the resolved profile, as in the...
%         ...params output of GAS
% ----------------------------------------------------------------------- %
%
% Outputs:
%     f_frac: Diameter by charge fractions for the states -n_max to...
%         ...n_max, each row with the sum one (-)
%     info: Charge states charge_e and outer_bound_frac, the largest...
%         ...bound over the diameters on the fraction outside n_max
% ----------------------------------------------------------------------- %
% Method: Fuchs (1963), attachment coefficient and limiting sphere, with...
%     ...the collision probability from the smallest impact parameter for...
%     ...both charge signs. Ion transport and attachment in the form of...
%     ...Tigges et al. (2015, J. Aerosol Sci. 88, Eqs. 2, 3, 5 and 7)....
%     ...Assumed are equal concentrations of both ions, a steady state and...
%     ...one charge per attachment.
% Reimplemented from the published equations.
% Ions carry the mean thermal energy 3/2 kT at the limiting sphere. The...
%     ...image potential is that of a conducting sphere. Trapping of ions...
%     ...by a third body (Hoppel and Frick 1986) is not included. Its...
%     ...estimated effect is in config/main_inv/DEFAULTS.md, section 3.
% The ion mobility is scaled with temperature over pressure, for a constant...
%     ...mobility at constant gas density, a project assumption.

if ~isnumeric(d_m) || ~isreal(d_m) || ~isvector(d_m) || ...
        any(~isfinite(d_m(:))) || any(d_m(:) <= 0)
    fail('InvalidDiameter', 'Diameters (m) must be a positive finite vector.');
end
if ~positive_scalar(temp_k) || ~positive_scalar(pressure_pa)
    fail('InvalidState', ...
        'Temperature (K) and pressure (Pa) must be positive finite scalars.');
end
if ~isnumeric(ions) || ~isreal(ions) || ~isequal(size(ions), [2 2]) || ...
        any(~isfinite(ions(:))) || any(ions(:) <= 0)
    fail('InvalidIons', ...
        'Pass mobility and mass of the positive and the negative ion.');
end
if ~isempty(n_max) && (~positive_scalar(n_max) || n_max ~= fix(n_max))
    fail('InvalidCharge', 'The largest charge number must be a positive integer.');
end
d = double(d_m(:));
kt = constants.kb_j_k*double(temp_k);

% Ion transport at the gas state. Mean free path after Reischl et al....
    % ...(1996), as printed by Tigges et al. (2015, J. Aerosol Sci. 88, Eq. 7)
density_ratio = double(temp_k)/298.15*101325/double(pressure_pa);
mobility = ions(:, 1)*1e-4*density_ratio;
mass = ions(:, 2)*1e-3/constants.na_mol_inv;
gas_mass = constants.m_air_kg_mol/constants.na_mol_inv;
ion = struct('diffusion', num2cell(kt*mobility/constants.e_c), ...
    'speed', num2cell(sqrt(8*kt./(pi*mass))), 'path', []);
for j = 1:2
    ion(j).path = 16*sqrt(2)/(3*pi)*ion(j).diffusion/ion(j).speed* ...
        sqrt(gas_mass/(mass(j) + gas_mass));
end

% Distance at which two elementary charges have the energy kT (m)
coulomb_m = constants.e_c^2/(4*pi*constants.eps0_f_m*kt);
if isempty(n_max)
    % Six and a half standard deviations of the large-particle distribution...
        % ...on either side of its mean, plus five states for small particles
    s = max(d)/(2*coulomb_m);
    n_max = ceil(abs(s*log(mobility(1)/mobility(2))) + 6.5*sqrt(s)) + 5;
end
n = -n_max:n_max;
f_frac = zeros(numel(d), numel(n));
bound = zeros(numel(d), 1);

% Detailed balance between neighboring states, from the neutral state...
    % ...outward, in blocks of diameters to limit the memory
block = 256;
for first = 1:block:numel(d)
    rows = first:min(first + block - 1, numel(d));
    radius = d(rows)/2;
    gain = log_attachment(radius, n, coulomb_m, ion(1));
    loss = log_attachment(radius, -n, coulomb_m, ion(2));
    zero = n_max + 1;
    up = gain(:, zero:end-1) - loss(:, zero+1:end);
    down = loss(:, zero:-1:2) - gain(:, zero-1:-1:1);
    level = [fliplr(cumsum(down, 2)), zeros(numel(rows), 1), cumsum(up, 2)];
    f = exp(level - max(level, [], 2));
    f = f./sum(f, 2);
    f_frac(rows, :) = f;
    % The ratios of neighboring fractions fall outward, so a geometric sum...
        % ...bounds the rest. TEST_INV_CHARGE checks the fall
    ratio = exp([down(:, end), up(:, end)]);
    ratio(ratio >= 1) = NaN;
    bound(rows) = sum([f(:, 1), f(:, end)].*ratio./(1 - ratio), 2);
end
if any(~isfinite(f_frac(:))) || any(~isfinite(bound))
    fail('NotConverged', 'The charge number does not reach the falling tails.');
end
info = struct('charge_e', n, 'outer_bound_frac', max([bound; 0]));
end

function value = log_attachment(radius, n, coulomb_m, ion)
% Logarithm of the attachment coefficient (m^3/s), one row per radius. n is...
    % ...the product of the charge numbers of particle and ion, negative...
    % ...for attraction. Lengths below are in units of the particle radius
y = ion.path./radius;
% Limiting sphere of Fuchs (1963), as in Zauner-Wieczorek et al. (2022, Eq. 37)
sphere = ((1 + y).^5/5 - (1 + y.^2).*(1 + y).^3/3 + ...
    2*(1 + y.^2).^2.5/15)./y.^2;
strength = coulomb_m./radius;
start = potential(1./sphere, n, strength);

% Smallest impact parameter. The squared impact parameter that reaches...
    % ...the distance r is r^2 (1 + (start - potential(r))/(3/2)). Its...
    % ...derivative has the sign of slope, which rises from the surface up...
    % ...to the distance outer, so bisection finds the one minimum below it
outer = repmat(sphere, 1, numel(n));
for j = find(n < 0)
    q = (4/abs(n(j)))^(1/3);
    outer(:, j) = min(sphere, (q + sqrt(q^2 + 4))/2);
end
level = 2*(1.5 + start)./strength;
slope = @(w) level - n./(1 + w) - 1./(w.*(2 + w)).^2;
inside = slope(outer - 1) > 0;
low = repmat(log(1e-6), size(outer));
high = log(outer - 1);
for k = 1:45
    middle = (low + high)/2;
    above = slope(exp(middle)) > 0;
    high(above) = middle(above);
    low(~above) = middle(~above);
end
r = 1 + exp(high);
impact = r.^2.*(1 + (start - potential(1./r, n, strength))/1.5);
% Every ion that enters is collected where no minimum lies inside
probability = min(max(impact, 0)./sphere.^2, 1);
probability(~inside) = 1;

% Diffusion outside the limiting sphere, integral of exp(potential) over...
    % ...the inverse distance. Short panels near the sphere follow the...
    % ...image potential, short panels near zero the Coulomb attraction
[t, weight] = gauss_legendre();
edge = [0 .02 .1 .3 .6 .85 1];
resistance = zeros(size(outer));
for p = 1:numel(edge)-1
    width = edge(p + 1) - edge(p);
    for k = 1:numel(t)
        x = (edge(p) + width*(t(k) + 1)/2)./sphere;
        resistance = resistance + width/2*weight(k)* ...
            exp(potential(x, n, strength));
    end
end
resistance = resistance./sphere./(4*pi*ion.diffusion*radius);
kinetic = exp(start)./(pi*ion.speed*probability.*(sphere.*radius).^2);
value = -log(kinetic + resistance);
end

function value = potential(x, n, strength)
% Coulomb and image potential over kT at the inverse distance x from a...
    % ...conducting sphere
value = strength.*(n.*x - x.^4./(2*(1 - x.^2)));
end

function [t, w] = gauss_legendre()
% Nodes and weights of the 16-point Gauss-Legendre rule on [-1, 1]...
    % ...(Golub and Welsch 1969)
k = (1:15)';
[v, e] = eig(diag(k./sqrt(4*k.^2 - 1), 1) + diag(k./sqrt(4*k.^2 - 1), -1));
[t, order] = sort(diag(e));
w = 2*v(1, order)'.^2;
end

function yes = positive_scalar(value)
% Checking a finite positive scalar
yes = isnumeric(value) && isreal(value) && isscalar(value) && ...
    isfinite(value) && value > 0;
end

function fail(reason, message)
% Raising an identified stop of this function
error(['sootMosaic:CHARGE_FUCHS:' reason], '%s', message);
end
