function out = RIDGE_DENSITY(grid, states, covariances, cfg, options)
% "RIDGE_DENSITY" turns 2D solutions into a ridge of effective density.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     grid: Log INV.Grid or INV.PartialGrid in [da dm] (nm) or [rho dm]...
%         ...with rho in kg/m3 and dm in nm, with equal log cells in the...
%         ...first coordinate
%     states: Nonnegative solutions, one column per lambda node (cm^-3)
%     covariances: Conditional covariance of each node, one page per...
%         ...column of states (cm^-6)
%     cfg: Resolved configuration with tandem.ridge.window_decades and...
%         ...tandem.ridge.edge_decades_min, both in decades of the first...
%         ...coordinate. In [da dm] its si.scan AAC temperature and...
%         ...pressure convert da to density
%     options: Optional structure. coordinates is da_dm (default) or...
%         ...rho_dm. weights_1 holds the node probabilities, equal by...
%         ...default. physical_window is a columns-by-2 matrix of...
%         ...log10(rho) bounds per dm column of the grid lattice, which...
%         ...replaces the window about the column maximum (rho_dm only)
% Outputs:
%     out: dm_nm of the columns with a defined ridge in every node and...
%         ...column_index, their place on the dm lattice of the grid,...
%         ...log10_rho and its covariance over those columns after the...
%         ...lambda mixture (log10 kg/m3), the values and covariances per...
%         ...node, edge_flag for centroids nearer a grid or support edge...
%         ...than tandem.ridge.edge_decades_min, invalid_flag for columns...
%         ...whose linearized centroid SD exceeds the half-width of the...
%         ...window in some node, use for defined columns without either...
%         ...flag, centroid_log10 and centroid_sd in the grid coordinate,...
%         ...window_half_width per node, window_mass_ratio (the mass in...
%         ...the window over its SD, per node), the descriptive...
%         ...conditional geometric standard deviation of each column, the...
%         ...dm of undefined columns and the window and edge distance...
%         ...used (decades)
% ----------------------------------------------------------------------- %
% Method: Ridge centroid of log da or log rho per mobility column within a...
%     ...window fixed per lambda node. The window and the edge distance are...
%     ...widths in decades, so they keep their physical size on a refined...
%     ...grid. A centroid lies inside the cells of its window, so its SD...
%     ...cannot exceed half their extent, from the lower boundary of the...
%     ...first cell to the upper boundary of the last. A linearized...
%     ...SD above that bound (a nearly empty window) marks a covariance...
%     ...that is not valid, and the column is flagged, never clamped. The...
%     ...bound is checked per node in the coordinate of the centroid (log...
%     ...da or log rho), before the conversion to density and the...
%     ...mixture. It is a necessary check, a column that passes is not...
%     ...thereby shown to be linear. Sipkens et al. (2020, part II,...
%     ...Eq. 26) for the delta covariance J C J' and the node mixture by...
%     ...the law of total variance (POST_MIX); Tavakoli and Olfert (2014,...
%     ...Eqs. 3-5 and 7) for the density of the centroid; Sipkens and...
%     ...Corbin (2025, Eq. 8, Table 1) for the conditional geometric...
%     ...standard deviation.
% Reimplementation from the published equations.

if nargin < 5 || isempty(options), options = struct(); end
options = read_options(options);
% Checking the grid, the solutions and their covariances
if ~isa(grid, 'INV.Grid') || grid.dim ~= 2 || ~strcmp(grid.discrete, 'log')
    fail('Grid', 'Require a 2D log grid.');
end
% Centroids, spreads and window masses weight the cells equally, which...
    % ...holds only for equal log cells of the first coordinate
widths = diff(log10(grid.nodes{1}(:)));
if any(abs(widths-mean(widths)) > 1e-9*mean(widths))
    fail('UnequalCells', ...
        'Require equal log cells in the first coordinate.');
end
if ~isnumeric(states) || ~isreal(states) || size(states, 1) ~= grid.Ne || ...
        isempty(states) || any(~isfinite(states(:))) || any(states(:) < 0)
    fail('States', 'Require one nonnegative column of grid cells per node.');
end
nodes = size(states, 2);
if ~isnumeric(covariances) || ~isreal(covariances) || ...
        ~isequal(size(covariances, [1, 2, 3]), [grid.Ne, grid.Ne, nodes]) || ...
        any(~isfinite(covariances(:)))
    fail('Covariance', 'Require one covariance page per node.');
end
weights = options.weights_1;
if isempty(weights), weights = ones(1, nodes); end
if numel(weights) ~= nodes
    fail('Options', 'weights_1 needs one probability per node.');
end
half = cfg.tandem.ridge.window_decades;
edge = cfg.tandem.ridge.edge_decades_min;
if ~isnumeric(half) || ~isscalar(half) || ~isfinite(half) || half < 0 || ...
        ~isnumeric(edge) || ~isscalar(edge) || ~isfinite(edge) || edge < 0
    fail('Config', 'Require nonnegative ridge window and edge distance (decades).');
end
% Lattice position of every cell, with the coordinate index first
n1 = grid.ne(1);
full_index = (1:grid.Ne)';
if isa(grid, 'INV.PartialGrid'), full_index = grid.retained(:); end
sub1 = mod(full_index-1, n1)+1;
sub2 = floor((full_index-1)/n1)+1;
u_all = log10(grid.edges{1}(:));
bounds_all = log10(grid.nodes{1}(:));
dm_all = grid.edges{2}(:);
columns = unique(sub2);
direct = strcmp(options.coordinates, 'rho_dm');
window = options.physical_window;
if ~isempty(window)
    if ~direct || ~isnumeric(window) || ~isequal(size(window), [grid.ne(2), 2])
        fail('Options', 'physical_window needs rho_dm and one row per dm column.');
    end
end
nc = numel(columns);
values = NaN(nc, nodes);
jacobians = zeros(nc, grid.Ne, nodes);
centroid = NaN(nc, nodes);
flag = false(nc, 1);
invalid = false(nc, 1);
centroid_sd = NaN(nc, nodes);
half_width = NaN(nc, nodes);
mass_ratio = NaN(nc, nodes);
gsd = NaN(nc, nodes);
for k = 1:nodes
    x = states(:, k);
    for m = 1:nc
        % Retained cells of the column in coordinate order
        cells = find(sub2 == columns(m));
        [~, order] = sort(sub1(cells));
        cells = cells(order);
        u = u_all(sub1(cells));
        w = x(cells);
        if sum(w) <= 0, continue; end
        % Descriptive conditional spread over the whole column
        mean_all = sum(w.*u)/sum(w);
        gsd(m, k) = 10^sqrt(sum(w.*(u-mean_all).^2)/sum(w));
        % Window about the column maximum or the fixed physical window
        if isempty(window) || any(~isfinite(window(columns(m), :)))
            % Cells within the window width of the column maximum, with a...
                % ...margin for rounding of the cell centers
            [~, peak] = max(w);
            inside = abs(u-u(peak)) <= half+1e-9;
        else
            inside = u >= window(columns(m), 1) & u <= window(columns(m), 2);
        end
        total = sum(w(inside));
        if total <= 0, continue; end
        % Centroid of the log coordinate and its gradient in the state
        c = sum(w(inside).*u(inside))/total;
        centroid(m, k) = c;
        gradient = zeros(1, grid.Ne);
        gradient(cells(inside)) = (u(inside)-c)/total;
        % Linearized SD of the centroid against half the extent of the...
            % ...window cells, and the mass in the window over its SD
        in = cells(inside);
        own = covariances(in, in, k);
        centroid_sd(m, k) = sqrt(max(gradient(in)*own*gradient(in)', 0));
        at = sub1(in);
        half_width(m, k) = (bounds_all(max(at)+1)-bounds_all(min(at)))/2;
        if centroid_sd(m, k) > half_width(m, k)*(1+1e-9)+1e-12
            invalid(m) = true;
        end
        mass_ratio(m, k) = total/sqrt(max(sum(own(:)), 0));
        % Flagging a centroid near the first or last retained cell
        if c-u(1) < edge-1e-9 || u(end)-c < edge-1e-9, flag(m) = true; end
        if direct
            values(m, k) = c;
            jacobians(m, :, k) = gradient;
        else
            % Density of the centroid at the AAC state and its local slope
            dm = dm_all(columns(m));
            r = density_log(c+[0, -1e-6, 1e-6], dm, cfg);
            values(m, k) = r(1);
            jacobians(m, :, k) = (r(3)-r(2))/2e-6*gradient;
        end
    end
end
% Columns with a defined ridge in every node enter the mixture
defined = all(isfinite(values), 2);
ids = find(defined);
node_cov = zeros(numel(ids), numel(ids), nodes);
for k = 1:nodes
    j = jacobians(ids, :, k);
    c = j*covariances(:, :, k)*j';
    node_cov(:, :, k) = (c+c')/2;
end
if isempty(ids)
    fail('Empty', 'No column has a defined ridge in every node.');
end
[center, covariance] = INV.POST_MIX(values(ids, :), node_cov, weights);
out = struct('coordinates', options.coordinates, ...
    'dm_nm', dm_all(columns(ids)), 'column_index', columns(ids), ...
    'log10_rho', center, ...
    'covariance', covariance, 'node_values', values(ids, :), ...
    'node_covariances', node_cov, 'weights_1', weights(:)'/sum(weights), ...
    'edge_flag', flag(ids), 'invalid_flag', invalid(ids), ...
    'use', ~flag(ids) & ~invalid(ids), ...
    'centroid_log10', centroid(ids, :)*weights(:)/sum(weights), ...
    'centroid_sd', centroid_sd(ids, :), ...
    'window_half_width', half_width(ids, :), ...
    'window_mass_ratio', mass_ratio(ids, :), ...
    'conditional_gsd_1', gsd(ids, :), ...
    'undefined_dm_nm', dm_all(columns(~defined)), ...
    'window_decades', half, 'edge_decades_min', edge);
end

function r = density_log(u, dm_nm, cfg)
% log10 of the effective density of aerodynamic diameters 10.^u (nm)
s = cfg.si.scan;
r = log10(INV.RHO_EFF(10.^u(:)*1e-9, dm_nm*1e-9, s.aac_temperature_deg_c, ...
    s.aac_pressure_kpa, cfg))';
end

function options = read_options(options)
% Optional settings with their defaults
if ~isstruct(options) || ~isscalar(options)
    fail('Options', 'Use a scalar options structure.');
end
defaults = struct('coordinates', 'da_dm', 'weights_1', [], ...
    'physical_window', []);
names = fieldnames(options);
if any(~ismember(names, fieldnames(defaults)))
    fail('Options', 'Unknown ridge option.');
end
for key = fieldnames(defaults)'
    if ~isfield(options, key{1}), options.(key{1}) = defaults.(key{1}); end
end
if ~any(strcmp(options.coordinates, {'da_dm', 'rho_dm'}))
    fail('Options', 'coordinates must be da_dm or rho_dm.');
end
end

function fail(reason, message)
error(['sootMosaic:RIDGE_DENSITY:' reason], '%s', message);
end
