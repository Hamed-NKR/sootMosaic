function [accepted, detail] = lsq_kkt(a, b, x)
% "lsq_kkt" tests a nonnegative least-squares result for the KKT conditions.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     a, b: Matrix and column data of min ||a x - b|| subject to x >= 0
%     x: Candidate, one entry per column of a
% Outputs:
%     accepted: True when x has no negative entry, every free coordinate...
%         ...(x > 0) has |g| <= T and every coordinate on the bound has...
%         ...g >= -T, with g = a'(a x - b) as computed and T its allowance....
%         ...Rows of a that are entirely zero are left out with their...
%         ...entries of b, and a zero matrix accepts every x without a...
%         ...negative entry, since the objective is then constant
%     detail: Per coordinate the defect, the allowance T, its solve and...
%         ...evaluation terms and their ratio defect/T (-), and the level...
%         ...eta of the policy. Empty when refused before evaluation. The...
%         ...ratio is computed in scaled units, while defect and allowance...
%         ...in the units of the given system can underflow when tiny
% ----------------------------------------------------------------------- %
% Method: KKT conditions of Boyd and Vandenberghe (2004, Sec. 5.5.3).
%     ...Evaluation allowance e_g from the rounding bounds of Higham (2002,...
%     ...Lemma 3.1 and Eqs. 3.5 and 3.11-3.13). Solve allowance in the form...
%     ...of a columnwise backward error eta on the free columns (Higham...
%     ...2002, Thm. 20.3), T_j = eta c_j (R + (1 + eta) D) + e_g,j with...
%     ...c_j = ||a_j||, R = ||r|| + ||e_r||, D = sum over the free set of...
%     ...c_k x_k plus ||b||, eta = gamma_10 and eta = 0 with no free...
%     ...coordinate. A result that passes is an approximate KKT point. It...
%     ...does not certify the accuracy of every coordinate. Rows of a that...
%     ...are entirely zero hold data that no x can reach, so they are left...
%     ...out before any bound is formed and enter neither the residual...
%     ...bound nor the data norm.

% Accuracy policy, eta = gamma_10 on the free columns, not a bound on the...
    % ...backward error a particular solver can leave
POLICY_ROUNDINGS = 10;
% Unit roundoff of binary64
UNIT = eps/2;
% Smallest subnormal, which bounds the error of a product that underflows
TINY = 2^-1074;

accepted = false;
detail = struct('defect', [], 'allowance', [], 'solve_term', [], ...
    'evaluation_term', [], 'ratio', [], 'eta_1', NaN);
if ~isa(a, 'double') || ~isreal(a) || ~ismatrix(a) || isempty(a) || ...
        any(~isfinite(a(:)))
    return
end
[m, n] = size(a);
if ~isa(b, 'double') || ~isreal(b) || ~isequal(size(b), [m, 1]) || ...
        any(~isfinite(b)) || ~isa(x, 'double') || ~isreal(x) || ...
        ~isequal(size(x), [n, 1]) || any(~isfinite(x))
    return
end
a = full(a); b = full(b); x = full(x);
% Exact feasibility, zero is representable and no negative entry is admitted
if any(x < 0), return; end
% Rows of a that are entirely zero are left out with their entries of b...
    % ...before any scaling or bound, since no x reaches them
used = any(a, 2);
if ~any(used)
    % The objective is constant, every finite feasible x minimizes it
    accepted = true;
    zero = zeros(n, 1);
    detail = struct('defect', zero, 'allowance', zero, 'solve_term', zero, ...
        'evaluation_term', zero, 'ratio', zero, 'eta_1', 0);
    return
end
if ~all(used)
    a = a(used, :);
    b = b(used);
    m = nnz(used);
end
% A common power-of-two scale of a and b is exact and leaves x and the...
    % ...conditions unchanged. Small data are raised to keep the gradient...
    % ...clear of underflow
peak = max(abs(a(:)));
scale = 1;
if peak > 0 && peak < 1
    scale = 2^-floor(log2(peak));
    if ~isfinite(scale), return; end
    a = scale*a; b = scale*b;
end
free = x > 0;
p = nnz(free);
r = a*x-b;
g = a'*r;
if any(~isfinite(b)) || any(~isfinite(r)) || any(~isfinite(g)), return; end

% Rounding steps of every bound below, formed from nonnegative terms by two...
    % ...dot products in sequence, column norms and short sums
k_bound = 2*(m+n)+16;
gamma_residual = gamma_of(n+1, UNIT);
gamma_gradient = gamma_of(m, UNIT);
gamma_bound = gamma_of(k_bound, UNIT);
if p == 0
    % No free set, so no least-squares solve to allow for
    eta = 0;
else
    eta = gamma_of(POLICY_ROUNDINGS, UNIT);
end
if any(isnan([gamma_residual, gamma_gradient, gamma_bound, eta])) || ...
        gamma_bound > .5
    return
end
% Bounds are raised by 1 + 4 gamma_bound, which covers their own rounding
inflate = 1+4*gamma_bound;

abs_a = abs(a);
% Error of the computed residual and gradient. The subnormal terms cover...
    % ...products that underflow, none of which is multiplied further
e_r = gamma_residual*(abs_a*abs(x)+abs(b))+(n+1)*TINY;
e_g = inflate*(abs_a'*e_r+gamma_gradient*(abs_a'*abs(r))+2*m*TINY);
c = zeros(n, 1);
for j = 1:n
    c(j) = norm(a(:, j));
end
% Products that are later multiplied by c_j must not underflow, or the...
    % ...lost part could grow. The extension is refused instead
weighted = c(free).*x(free);
if any(weighted < realmin & c(free) > 0)
    return
end
level = inflate*eta*(norm(r)+norm(e_r)+(1+eta)*(sum(weighted)+norm(b)));
if eta > 0 && level < realmin
    return
end
% The last product is not multiplied further, so one subnormal covers it
solve = level*c+TINY*(level > 0 & c > 0);
allowance = solve+e_g;
defect = max(-g, 0);
defect(free) = abs(g(free));
if any(~isfinite(allowance)), return; end
accepted = all(defect <= allowance);
% Reported in the units of the given system, the ratio is scale free
ratio = zeros(n, 1);
ratio(defect > 0) = defect(defect > 0)./allowance(defect > 0);
detail = struct('defect', (defect/scale)/scale, ...
    'allowance', (allowance/scale)/scale, ...
    'solve_term', (solve/scale)/scale, ...
    'evaluation_term', (e_g/scale)/scale, 'ratio', ratio, 'eta_1', eta);
end

function value = gamma_of(k, unit)
% gamma_k = k u/(1 - k u) of Higham (2002, Lemma 3.1), NaN when undefined
if k*unit >= 1
    value = NaN;
else
    value = k*unit/(1-k*unit);
end
end
