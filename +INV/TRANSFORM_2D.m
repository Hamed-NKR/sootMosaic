function [t, info] = TRANSFORM_2D(grid_from, grid_to, map, opts)
% "TRANSFORM_2D" builds the overlap operator between two 2D grids.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     grid_from: Log INV.Grid or INV.PartialGrid of the source solution
%     grid_to: Log INV.Grid or INV.PartialGrid of the target coordinates
%     map: Function [v1, v2] = map(u1, u2) taking source coordinates in...
%         ...the units of grid_from to target coordinates in the units of...
%         ...grid_to, element by element on column vectors
%     opts: Optional structure. subdivisions_count is the number of...
%         ...quadrature points per source cell and axis, default 8
% Outputs:
%     t: Sparse operator, target densities = t * source densities, both...
%         ...per unit log10 area. A covariance C of the source maps to...
%         ...t C t'
%     info: lost_share_1, the share of each source cell whose image lies...
%         ...outside the retained target cells, and the number of...
%         ...quadrature points per cell
% ----------------------------------------------------------------------- %
% Method: Sipkens and Corbin (2025, Eqs. 10 and 16-18), number in a...
%     ...target cell as the overlap of the mapped source cells, with the...
%     ...source density uniform per unit log area inside each cell. The...
%     ...overlap is integrated by midpoint quadrature in log coordinates,...
%     ...so the number of every source cell is conserved exactly when its...
%     ...image lies inside the target cells.
% Reimplementation from the published equations.

if nargin < 4 || isempty(opts), opts = struct(); end
if ~isstruct(opts) || ~isscalar(opts) || ...
        any(~ismember(fieldnames(opts), {'subdivisions_count'}))
    fail('Options', 'Unknown transform option.');
end
s = 8;
if isfield(opts, 'subdivisions_count'), s = opts.subdivisions_count; end
if ~isnumeric(s) || ~isscalar(s) || ~isfinite(s) || s < 1 || s ~= fix(s)
    fail('Options', 'subdivisions_count must be a positive integer.');
end
for g = {grid_from, grid_to}
    if ~isa(g{1}, 'INV.Grid') || g{1}.dim ~= 2 || ~strcmp(g{1}.discrete, 'log')
        fail('Grid', 'Require 2D log grids.');
    end
end
if ~isa(map, 'function_handle')
    fail('Map', 'Require a coordinate map function.');
end
% Midpoint quadrature offsets inside a unit cell
f = ((1:s)-0.5)/s;
[f1, f2] = ndgrid(f, f);
f1 = f1(:)';
f2 = f2(:)';
% Quadrature points of every source cell in log coordinates
b = log10(grid_from.nelements);
u1 = b(:, 1)+(b(:, 2)-b(:, 1)).*f1;
u2 = b(:, 3)+(b(:, 4)-b(:, 3)).*f2;
[v1, v2] = map(10.^u1(:), 10.^u2(:));
if ~isequal(size(v1), [numel(u1), 1]) || ~isequal(size(v2), [numel(u1), 1]) || ...
        any(~isfinite([v1; v2])) || any([v1; v2] <= 0)
    fail('Map', 'The map must return positive finite coordinates per point.');
end
% Target lattice cell of every mapped point, zero outside the lattice
i1 = discretize(log10(v1), log10(grid_to.nodes{1}));
i2 = discretize(log10(v2), log10(grid_to.nodes{2}));
inside = ~isnan(i1) & ~isnan(i2);
full_index = zeros(numel(v1), 1);
full_index(inside) = i1(inside)+(i2(inside)-1)*grid_to.ne(1);
% Position of each lattice cell among the retained target cells
position = (1:grid_to.Ne)';
if isa(grid_to, 'INV.PartialGrid')
    position = zeros(prod(grid_to.ne), 1);
    position(grid_to.retained) = 1:grid_to.Ne;
end
target = zeros(numel(v1), 1);
target(inside) = position(full_index(inside));
source = repmat((1:grid_from.Ne)', s^2, 1);
kept = target > 0;
% Overlap fractions, then the conversion between densities per log area
overlap = sparse(target(kept), source(kept), 1/s^2, grid_to.Ne, grid_from.Ne);
area_from = grid_from.dr();
area_to = grid_to.dr();
t = spdiags(1./area_to, 0, grid_to.Ne, grid_to.Ne)*overlap* ...
    spdiags(area_from, 0, grid_from.Ne, grid_from.Ne);
info = struct('lost_share_1', 1-full(sum(overlap, 1))', ...
    'points_per_cell', s^2);
end

function fail(reason, message)
error(['sootMosaic:TRANSFORM_2D:' reason], '%s', message);
end
