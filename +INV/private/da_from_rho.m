function da_m = da_from_rho(rho_kg_m3, dm_m, temp_k, pressure_pa, cfg)
% "da_from_rho" inverts the effective density relation in da at fixed dm.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     rho_kg_m3: Effective density, positive, scalar or the shape of dm_m...
%         ...(kg/m3)
%     dm_m: Mobility diameters, positive, scalar or the shape of rho (m)
%     temp_k: Recorded AAC temperature, positive scalar (K)
%     pressure_pa: Recorded AAC pressure, positive scalar (Pa)
%     cfg: Resolved inversion configuration
% ----------------------------------------------------------------------- %
%
% Outputs:
%     da_m: Aerodynamic diameter at the AAC state, NaN where the density...
%         ...lies outside the bracket of 1e-3 to 1e3 times the unit-density...
%         ...diameter (m)
% ----------------------------------------------------------------------- %
% Method: Tavakoli and Olfert (2014, Eqs. 3-5 and 7), as in RHO_EFF.
% RHO_EFF is monotone increasing in da at fixed dm, so the root is found by...
%     ...bisection in log diameter.
% Reimplementation from the published equations.

if isempty(rho_kg_m3) || isempty(dm_m) || ...
        ~(isscalar(rho_kg_m3) || isscalar(dm_m) || ...
        isequal(size(rho_kg_m3), size(dm_m)))
    error('sootMosaic:da_from_rho:InvalidInput', ...
        'Density and diameter must be nonempty and scalar or of matching shape.');
end
if ~isnumeric(rho_kg_m3) || ~isreal(rho_kg_m3) || ...
        any(~isfinite(rho_kg_m3(:)) | rho_kg_m3(:) <= 0)
    error('sootMosaic:da_from_rho:InvalidInput', ...
        'Effective densities (kg/m3) must be positive and finite.');
end
shape = size(rho_kg_m3);
if isscalar(rho_kg_m3), shape = size(dm_m); end
rho = double(rho_kg_m3(:)) + zeros(prod(shape), 1);
dm = double(dm_m(:)) + zeros(prod(shape), 1);
[~, ~, ~, params] = INV.GAS(temp_k, pressure_pa, [], cfg);
unit = sqrt(rho/params.constants.rho_aero_ref_kg_m3).*dm;
lo = unit*1e-3;
hi = unit*1e3;
below = INV.RHO_EFF(lo, dm, temp_k, pressure_pa, cfg) > rho;
above = INV.RHO_EFF(hi, dm, temp_k, pressure_pa, cfg) < rho;
for k = 1:100
    mid = sqrt(lo.*hi);
    low_side = INV.RHO_EFF(mid, dm, temp_k, pressure_pa, cfg) < rho;
    lo(low_side) = mid(low_side);
    hi(~low_side) = mid(~low_side);
end
da_m = sqrt(lo.*hi);
da_m(below | above) = NaN;
da_m = reshape(da_m, shape);
end
