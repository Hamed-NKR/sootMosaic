function [x, info] = PEAK_CURVE(a, counts, full_search, options)
% "PEAK_CURVE" recovers a smooth size distribution from the counts of one...
%     ...scan and locates its highest point.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     a: Expected counts of each row per unit of the distribution in each...
%         ...cell, for equal cells in the logarithm of diameter
%     counts: Counts of the rows, a column of nonnegative numbers
%     full_search: True solves every smoothing strength, false (default)...
%         ...leaves out those that cannot be the best
%     options: StrengthFactor relative to the evidence maximum (default...
%         ...one), and Ends, zero (default) or free, for tail comparisons
% Outputs:
%     x: Distribution in the unit of a, one value per cell, without...
%         ...negative values. Empty when a solve fails
%     info: Structure with cell, the index of the highest value, flag,...
%         ...empty or the reason why the highest value is no peak...
%         ...(strength_at_end, highest_at_lower_end, highest_at_upper_end,...
%         ...not_converged), strength, strength_index and strength_count,...
%         ...the selected strength, its place and the length of the list,...
%         ...solve_count, the strengths solved of that list, and...
%         ...optimality_1, the largest violation of the optimality...
%         ...conditions over its limit
% ----------------------------------------------------------------------- %
% Method: Nonnegative second-order regularization (DOI...
%     ...10.1016/j.jaerosci.2020.105565, part II, Eqs. 26 and 38), with the...
%     ...highest point as the size (DOI 10.1016/j.jaerosci.2026.106768,...
%     ...Supplement S3). The penalty draws both ends of the...
%     ...distribution to zero and does not fix them there. The strength has...
%     ...the largest evidence (DOI 10.1016/j.jaerosci.2020.105565, part II,...
%     ...Eqs. 40 and 41 and Appendix C), with the fit term of the nonnegative...
%     ...curve and the determinant term of the unconstrained one. Each end...
%     ...row holds its cell alone. The numerical limits are described in...
%     ...config/main_inv/DEFAULTS.md, section 18.

if nargin < 3, full_search = false; end
if nargin < 4, options = struct(); end
if ~isstruct(options) || ~isscalar(options) || ...
        any(~ismember(fieldnames(options), {'StrengthFactor', 'Ends'}))
    error('sootMosaic:PEAK_CURVE:Options', 'Unknown curve option.');
end
factor = 1;
ends = 'zero';
if isfield(options, 'StrengthFactor'), factor = options.StrengthFactor; end
if isfield(options, 'Ends'), ends = options.Ends; end
if ~isnumeric(factor) || ~isreal(factor) || ~isscalar(factor) || ...
        ~isfinite(factor) || factor <= 0 || ...
        ~any(strcmp(ends, {'zero', 'free'}))
    error('sootMosaic:PEAK_CURVE:Options', 'Invalid strength or ends.');
end
[rows, cells] = size(a);
if ~isa(a, 'double') || ~isreal(a) || any(~isfinite(a(:))) || cells < 5 || ...
        ~isa(counts, 'double') || ~isreal(counts) || ...
        ~isequal(size(counts), [rows, 1]) || any(~(counts >= 0)) || ...
        any(~isfinite(counts)) || ~any(counts) || ~any(a(:))
    error('sootMosaic:PEAK_CURVE:Input', ...
        'Require a finite response, at least five cells and counts.');
end
% Each row weighted by the Poisson deviation of its counts, at least one count
weight = 1./sqrt(max(counts, 1));
a = a.*weight;
b = counts.*weight;
% Entries below the square of the machine epsilon of the largest one change no...
    % ...sum. They are zero, since a solver that scales by powers of two...
    % ...refuses entries that leave the range of the arithmetic
a(abs(a) < eps^2*max(abs(a(:)))) = 0;
l = second_difference(cells);
evidence_data = b;
if strcmp(ends, 'free')
    l = l(2:end-1, :);
    [~, singular, right] = svd(l);
    n = size(l, 1);
    inverse = right(:, 1:n)/singular(:, 1:n);
    null_response = a*right(:, n+1:end);
    [q, rr] = qr(null_response, 0);
    proper = rcond(rr) > eps;
    if ~proper
        error('sootMosaic:PEAK_CURVE:Prior', 'Unresolved free ends.');
    end
    projected = a*inverse;
    projected = projected-q*(q'*projected);
    evidence_data = b-q*(q'*b);
    [u, singular, ~] = svd(projected, 'econ');
    s = diag(singular);
else
    [s, u, proper] = prior_singular_system(a, l);
end
if ~proper, error('sootMosaic:PEAK_CURVE:Prior', 'Singular smoothing operator.'); end
y = u'*evidence_data;
rest = max(0, sum(evidence_data.^2)-sum(y.^2));
% Strengths relative to the largest singular value, four decades and, when...
    % ...the best one lies at an end, once eight decades at the same spacing
for decades = {[-5, -1], [-7, 1]}
    range = decades{1};
    strength = s(1)*logspace(range(1), range(2), 20*diff(range));
    h = 1./(1+(s./strength).^2);
    determinant = sum(log(h), 1)/2;
    % Evidence of the unconstrained curve, never below that of the...
        % ...nonnegative one at the same strength
    bound = determinant-(sum(h.*y.^2, 1)+rest)/2;
    evidence = -Inf(size(strength));
    curves = zeros(cells, numel(strength));
    gap = zeros(size(strength));
    solved = [];
    [~, order] = sort(bound, 'descend');
    for k = order
        if ~full_search && bound(k) < max(evidence)-1e-6, break; end
        start = [];
        if ~isempty(solved)
            [~, near] = min(abs(solved-k));
            start = curves(:, solved(near));
        end
        [curve, gap(k)] = nonnegative(a, b, strength(k)*l, start);
        if isempty(curve), x = []; info = report([], 'not_converged'); return; end
        curves(:, k) = curve;
        solved(end+1) = k; %#ok<AGROW>
        evidence(k) = determinant(k)- ...
            (sum((a*curve-b).^2)+strength(k)^2*sum((l*curve).^2))/2;
    end
    [~, best] = max(evidence);
    at_end = best == 1 || best == numel(strength);
    if ~at_end, break; end
end
x = curves(:, best);
if factor ~= 1
    [x, gap(best)] = nonnegative(a, b, factor*strength(best)*l, x);
    if isempty(x), info = report([], 'not_converged'); return; end
end
[~, cell_index] = max(x);
flag = '';
if at_end
    flag = 'strength_at_end';
elseif cell_index <= 2
    flag = 'highest_at_lower_end';
elseif cell_index >= cells-1
    flag = 'highest_at_upper_end';
end
info = report(cell_index, flag);
info.strength = factor*strength(best);
info.strength_index = best;
info.strength_count = numel(strength);
info.solve_count = numel(solved);
info.optimality_1 = gap(best);
info.ends = ends;
info.strength_factor = factor;
end

function info = report(cell_index, flag)
% Report without the values of a selected strength
info = struct('cell', cell_index, 'flag', flag, 'strength', NaN, ...
    'strength_index', NaN, 'strength_count', NaN, 'solve_count', NaN, ...
    'optimality_1', NaN);
end

function l = second_difference(n)
% Second difference of neighboring cells. The rows of the two end cells hold...
    % ...the cell alone, which draws both ends of the distribution to zero
l = 2*INV.TIKHONOV_LPR(2, n);
l(1, 2) = 0;
l(n, n-1) = 0;
l = full(l);
end

function [x, gap] = nonnegative(a, b, l, start)
% Nonnegative curve of one strength and its optimality over the limit. The...
    % ...curve of the nearest strength starts the solve, and a curve is...
    % ...accepted on its optimality alone, whatever the solver reports. A...
    % ...refused curve is refined once, then INV.LSQ repeats the solve at the...
    % ...wider limit
system = [a; l];
data = [b; zeros(size(l, 1), 1)];
x = lsq_block(system, data, start);
gap = optimality(a, b, l, x, 1e-8);
if gap <= 1, return; end
% One refinement on the positive cells, which removes the rounding of the solve
free = x > 0;
if any(free)
    x(free) = max(0, x(free)+system(:, free)\(data-system*x));
    gap = optimality(a, b, l, x, 1e-8);
    if gap <= 1, return; end
end
try
    x = INV.LSQ(system, data);
catch err
    if ~startsWith(err.identifier, 'sootMosaic:LSQ'), rethrow(err); end
    x = [];
    return
end
gap = optimality(a, b, l, x, 1e-6);
if ~(gap <= 1), x = []; end
end

function gap = optimality(a, b, l, x, share)
% Largest violation of the optimality conditions over its limit, a share of...
    % ...the largest term of the data and what rounding leaves of the...
    % ...smoothing term, four roundings of its largest row sum (16 times the...
    % ...squared strength)
pull = a'*b;
g = l'*(l*x)+a'*(a*x)-pull;
limit = share*max(abs(pull))+4*eps*norm(l, 1)*norm(l, Inf)*max(abs(x));
gap = max([abs(g(x > 0)); -g(x <= 0)])/limit;
end
