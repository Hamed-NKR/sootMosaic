function [a, components, kernel] = kernel_product(plan, voltage, volume, ...
        groups, scale, build, post)
% "kernel_product" forms observation rows from history blocks and row groups.
% ----------------------------------------------------------------------- %
% Inputs:
%     plan: Row blocks from kernel_rows, with bins, source cells and operator
%     voltage: Classifier voltage of every source cell (V)
%     volume: Sample volume of every bin (cm3)
%     groups: Cell of index vectors into the bins, or empty for one row per bin
%     scale: Amplitude multiplier of every row (-)
%     build: Function [k, components] = build(v) for the voltages v of one...
%         ...block, with one row per voltage and one column per mobility...
%         ...diameter
%     post: Optional function that maps k to the columns of the grid cells
% Outputs:
%     a: Counts per row, the bin rows weighted by their volume and summed...
%         ...within each group, columns follow the grid cells
%     components: Component diagnostics of the first block
%     kernel: Concentration kernel of all source cells when one block covers...
%         ...them, otherwise empty
% ----------------------------------------------------------------------- %
% Method: Sipkens et al. (2020, part I, Eqs. 23 and 28), counts of a row...
%     ...group are the sum of its bin counts, A_g = sum_i V_i H_i K.
if nargin < 7, post = @(k) k; end
n = numel(volume);
selector = [];
if ~isempty(groups)
    selector = group_matrix(groups, n);
end
kernel = [];
components = [];
for b = 1:numel(plan.blocks)
    block = plan.blocks(b);
    cells = block.columns(1):block.columns(2);
    [k, c] = build(voltage(cells));
    k = post(k);
    if b == 1
        components = c;
        rows = n;
        if ~isempty(selector), rows = size(selector, 1); end
        a = zeros(rows, size(k, 2));
        if isscalar(plan.blocks), kernel = k; end
    end
    part = (block.h*k).*volume(block.rows);
    if isempty(selector)
        a(block.rows, :) = part;
    else
        a = a + selector(:, block.rows)*part;
    end
end
a = a*scale;
end

function g = group_matrix(groups, n)
% Sparse indicator of the row groups over the bins
if ~iscell(groups) || isempty(groups)
    error('sootMosaic:kernel_product:Groups', ...
        'Row groups must be a nonempty cell of index vectors.');
end
rows = cell(numel(groups), 1);
columns = cell(numel(groups), 1);
for j = 1:numel(groups)
    ids = groups{j};
    if ~isnumeric(ids) || ~isreal(ids) || isempty(ids) || ...
            any(~isfinite(ids(:))) || any(ids(:) ~= fix(ids(:))) || ...
            any(ids(:) < 1 | ids(:) > n)
        error('sootMosaic:kernel_product:Groups', ...
            'Each row group must hold bin indices between 1 and %d.', n);
    end
    rows{j} = repmat(j, numel(ids), 1);
    columns{j} = ids(:);
end
columns = vertcat(columns{:});
if numel(unique(columns)) ~= numel(columns)
    error('sootMosaic:kernel_product:Groups', ...
        'A bin may belong to one row group only.');
end
g = sparse(vertcat(rows{:}), columns, 1, numel(groups), n);
end
