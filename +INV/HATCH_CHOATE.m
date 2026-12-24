function value = HATCH_CHOATE(dg, gsd, exponent, factor)
% "HATCH_CHOATE" computes lognormal power moments and weighted diameters.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     dg: Geometric mean diameter in the units used by factor
%     gsd: Geometric standard deviation, at least one
%     exponent: Power of diameter
%     factor: Optional coefficient of the power law
% Outputs:
%     value: Weighted geometric diameter without factor, or mean moment
% ----------------------------------------------------------------------- %
% Adapted from autils hc, GPL-3. See THIRD_PARTY_NOTICES.md.

validateattributes(dg, {'numeric'}, {'real', 'finite', 'positive'});
validateattributes(gsd, {'numeric'}, {'real', 'finite', '>=', 1});
validateattributes(exponent, {'numeric'}, {'real', 'finite'});
if nargin < 4
    value = dg.*exp(exponent.*log(gsd).^2);
else
    validateattributes(factor, {'numeric'}, {'real', 'finite', 'nonnegative'});
    value = factor.*dg.^exponent.*exp(0.5*exponent.^2.*log(gsd).^2);
end
end
