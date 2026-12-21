function [value, sd, h, supported] = ridge_interpolation(dm_nm, log10_rho, ...
        covariance, eligible, comparison, position)
% "ridge_interpolation" interpolates ridge points between eligible columns.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     dm_nm: Mobility diameters of the ridge columns, increasing (nm)
%     log10_rho: Ridge density of every column (log10 kg/m3)
%     covariance: Covariance of log10_rho over the columns (-)
%     eligible: True for the columns inside the edge distance and informed...
%         ...by the counts
%     comparison: Diameters at which the ridge is wanted (nm)
%     position: Optional place of every column on the dm lattice of its...
%         ...grid. Columns are neighbours when their places differ by...
%         ...one. Without it the columns are taken as a complete lattice
% Outputs:
%     value: H log10_rho at the comparison diameters (log10 kg/m3)
%     sd: Square root of the diagonal of H C H' (-)
%     h: Interpolation weights, linear in log dm between neighbouring columns
%     supported: True for the comparison diameters with eligible support....
%         ...When this output is requested an unsupported diameter returns...
%         ...NaN in value and sd, otherwise it stops the call
% ----------------------------------------------------------------------- %
% Linear interpolation in log dm with the covariance H C H' of the...
%     ...interpolated points. A comparison diameter on an ineligible column,...
%     ...or between neighbouring columns of which one is ineligible, or...
%     ...between two columns with a missing column of the lattice between...
%     ...them, or outside the columns, has no support and is never...
%     ...extrapolated....
%     ...Without the fourth output it stops with...
%     ...sootMosaic:main_inv_tandem:GridComparison.

x = log10(dm_nm(:));
u = log10(comparison(:));
eligible = logical(eligible(:));
if nargin < 6 || isempty(position), position = (1:numel(x))'; end
position = position(:);
h = zeros(numel(u), numel(x));
supported = false(numel(u), 1);
for j = 1:numel(u)
    exact = find(abs(x-u(j)) <= 1e-12, 1);
    if ~isempty(exact)
        % A comparison diameter on a column needs that column
        supported(j) = eligible(exact);
        h(j, exact) = double(supported(j));
        continue
    end
    right = find(x > u(j), 1);
    % Both columns must be eligible and neighbours on the lattice, so no...
        % ...gap is bridged, whether the column between is flagged or absent
    if isempty(right) || right == 1 || ~eligible(right-1) || ...
            ~eligible(right) || position(right)-position(right-1) ~= 1
        continue
    end
    supported(j) = true;
    w = (u(j)-x(right-1))/(x(right)-x(right-1));
    h(j, [right-1, right]) = [1-w, w];
end
if nargout < 4 && any(~supported)
    unsupported(comparison(find(~supported, 1)));
end
value = h*log10_rho(:);
c = h*covariance*h';
sd = sqrt(max(diag(c), 0));
value(~supported) = NaN;
sd(~supported) = NaN;
end

function unsupported(diameter)
% Refusal of a comparison diameter without valid support
error('sootMosaic:main_inv_tandem:GridComparison', ...
    'The comparison diameter %.4g nm has no eligible ridge support.', diameter);
end
