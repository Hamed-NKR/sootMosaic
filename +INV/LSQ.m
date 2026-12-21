function [x, d, info] = LSQ(a, b, xi, solver)
% "LSQ" solves a weighted least-squares system with a zero lower bound.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     a, b: Weighted matrix and column data, including any prior rows
%     xi: Optional start in solution units; never a lower bound
%     solver: non-neg (default), interior-point, trust-region-reflective,...
%         ...or algebraic for an unconstrained diagnostic only
% Outputs:
%     x: Solution in the distribution unit
%     d: Unconstrained inverse operator, empty for constrained solves
%     info: Bound share and relative optimality residual (-)
% ----------------------------------------------------------------------- %
% Method: Sipkens et al. (2020, part II, Eq. 38). A constrained solve is...
%     ...admitted by the relative gradient test in the scale-free form of...
%     ...lsq_measure or, where the retry also fails it, by the columnwise...
%     ...KKT test of lsq_kkt (Boyd and Vandenberghe 2004, Sec. 5.5.3;...
%     ...Higham 2002, Lemma 3.1).
% Adopted from +invert/lsq.m.
% Repository: https://github.com/tsipkens/odias
% Commit: 8de95745486b01cf5ede0b186d044656eb3fde33
% License: GNU General Public License, version 3 (GPL-3).
% The source has no copyright or license block; see repository LICENSE.
% Modified 19 Nov 2026: validation, zero bounds, feasible starts, quiet...
%     ...solves, optimality checks and verified nonnegative retry.
% Modified 19 Nov 2026: direct least squares replaces normal inversion.
% Modified 19 Nov 2026: optimality checks every strictly positive coordinate.
% Modified 26 Nov 2026: solve, retry and acceptance run in lsq_admit,...
%     ...with a columnwise KKT test where the relative gradient test refuses.
% Modified 1 Dec 2026: the first non-neg candidate comes from lsq_block. A...
%     ...solve that did not converge gives no candidate. The built-in...
%     ...active-set solver stays the retry of every solver, with the...
%     ...warning sootMosaic:LSQ:Retry where it follows a non-neg solve...
%     ...without an admitted candidate.
% Modified 1 Dec 2026: candidates are admitted on the measure of...
%     ...lsq_measure, which does not depend on the scale of a and b. The...
%     ...reported optimality_1 keeps its form.

if nargin < 3, xi = []; end
if nargin < 4 || isempty(solver), solver = 'non-neg'; end
if ~isnumeric(a) || ~isreal(a) || isempty(a) || ...
        any(~isfinite(a(:))) || ~isnumeric(b) || ~isreal(b) || ...
        size(b, 2) ~= 1 || size(a, 1) ~= numel(b) || ...
        any(~isfinite(b)) || size(a, 1) < size(a, 2)
    error('sootMosaic:LSQ:Input', ...
        'Require a finite tall system.');
end
n = size(a, 2);
if ~isempty(xi) && (~isnumeric(xi) || ~isreal(xi) || ...
        ~isequal(size(xi), [n, 1]) || any(~isfinite(xi)))
    error('sootMosaic:LSQ:Start', ...
        'Require one finite start per column.');
end
if ~any(strcmp(solver, {'non-neg', 'interior-point', ...
        'trust-region-reflective', 'algebraic'}))
    error('sootMosaic:LSQ:Solver', ...
        'Unknown solver.');
end
if rank(full(a)) < n
    error('sootMosaic:LSQ:Rank', ...
        'Require full column rank.');
end
d = [];
if strcmp(solver, 'algebraic')
    x = a\b;
    d = a\eye(size(a, 1));
else
    retry = @() builtin_solve(a, b, strcmp(solver, 'non-neg'));
    if strcmp(solver, 'non-neg')
        first = @() block_solve(a, b);
    else
        if isempty(xi), xi = a\b; end
        xi = max(xi, 0);
        options = optimoptions('lsqlin', 'Algorithm', solver, ...
            'Display', 'off');
        first = @() lsqlin(a, b, [], [], [], [], zeros(n, 1), [], xi, ...
            options);
    end
    x = lsq_admit(a, b, first, retry, ...
        @(candidate) lsq_measure(a, b, candidate));
end
info = struct('active_share_1', mean(x <= 0), ...
    'optimality_1', optimality(a, b, x));
end

function x = block_solve(a, b)
% First non-neg candidate. Any status of lsq_block other than converged...
    % ...(step-limit, stalled, numerical) gives an empty candidate, which...
    % ...the relative gradient test refuses, so the retry follows
[x, state] = lsq_block(a, b);
if ~strcmp(state.status, 'converged'), x = []; end
end

function x = builtin_solve(a, b, notice)
% Built-in active-set solve. Where it follows a non-neg solve without an...
    % ...admitted candidate it raises the warning sootMosaic:LSQ:Retry first
if notice
    warning('sootMosaic:LSQ:Retry', ...
        'First nonnegative solve refused, built-in solver follows.');
end
x = lsqnonneg(full(a), b, optimset('Display', 'off'));
end

function value = optimality(a, b, x)
% Reported relative optimality residual, the ratios of lsq_measure with...
    % ...scales of at least one. The two agree up to rounding where...
    % ...||a'b||_inf is at least one, x has no negative entry, the...
    % ...evaluations are finite and representable and lsq_measure gives no...
    % ...refusal
if isempty(x) || any(~isfinite(x))
    value = Inf;
    return
end
g = a'*(a*x-b);
scale = max(1, norm(a'*b, Inf));
free = x > 0;
r = g;
r(~free) = min(g(~free), 0);
value = max(norm(r, Inf)/scale, ...
    max(0, -min(x))/max(1, norm(x, Inf)));
end
