function [value, info] = bounded_term(term, u)
% "bounded_term" maps a quantile through a drawn term of finite support.
% ----------------------------------------------------------------------- %
% Inputs:
%     term: Entry of uncertainty.kernel_term_ranges with field,...
%         ...distribution and parameters. uniform takes [lower, upper],...
%         ...truncated_normal [parent_mean, parent_sd, lower, upper] and...
%         ...trapezoid [lower_1, upper_1, lower_2, upper_2], the sum of two...
%         ...independent uniform parts
%     u: Optional quantile in [0, 1], empty for the moments alone
% Outputs:
%     value: Value of the term at u, empty without u
%     info: support (lower and upper end), mean and sd of the term. For a...
%         ...truncated normal they differ from parent_mean and parent_sd
% ----------------------------------------------------------------------- %
% Method: Rectangular distribution when only bounds are known, GUM (JCGM...
%     ...100:2008, 4.3.7) and JCGM 101:2008 (6.4.2). Trapezoid as the sum...
%     ...of two independent rectangular quantities, JCGM 101:2008 (6.4.4)....
%     ...The truncated normal is a project option, a Gaussian parent...
%     ...conditioned on stated limits, the posterior of a uniform prior over...
%     ...the limits and a Gaussian likelihood of known variance (JCGM...
%     ...101:2008, 6.2.2). Its value is X = mu + sigma Phi^-1[Phi(alpha) +...
%     ...u (Phi(beta) - Phi(alpha))] with alpha = (lower - mu)/sigma and...
%     ...beta = (upper - mu)/sigma, so every value lies inside the limits....
%     ...The quantile solves Phi(x) = (1 - u) Phi(alpha) + u Phi(beta),...
%     ...or the same equation in the survival function S = 1 - Phi where...
%     ...Phi(x) exceeds 1/2, so a far upper tail keeps its precision and...
%     ...each u gives the same x as the formula above. Limits on one side...
%     ...of the parent mean scale the interval probability and the moments...
%     ...by exp(alpha^2/2) through erfcx, limits below the mean as the...
%     ...mirror image. These closed forms lose digits to cancellation when...
%     ...the interval is narrow on the scale of the density. An interval...
%     ...with half-width h and centre c (in parent sd) on one side of the...
%     ...mean with h |c| <= 4, or around the mean with h <= 0.1, takes...
%     ...24-point Gauss-Legendre moments of the density exp(-c t - t^2/2)...
%     ...over t in [-h, h], about the centre, and its quantile by Newton...
%     ...steps on the same integral. Outside the narrow-interval branch, a...
%     ...nearest-to-mean endpoint whose tail probability is below realmin...
%     ...is refused.

if nargin < 2, u = []; end
p = double(term.parameters(:)');
value = [];
switch term.distribution
    case 'uniform'
        check(p, 2, term);
        a = min(p); b = max(p);
        info = struct('support', [a, b], 'mean', (a+b)/2, ...
            'sd', (b-a)/sqrt(12));
        if ~isempty(u), value = a+u*(b-a); end
    case 'truncated_normal'
        check(p, 4, term);
        m = p(1); s = p(2); a = p(3); b = p(4);
        if ~(s > 0) || ~(a < b)
            fail(term, 'needs a positive sd and a lower limit below the upper');
        end
        [shift, spread, x] = standard_truncated((a-m)/s, (b-m)/s, u, term);
        if ~(spread > 0) || ~isfinite(spread) || ~isfinite(shift)
            fail(term, 'has no finite moments inside its limits');
        end
        info = struct('support', [a, b], 'mean', m+s*shift, ...
            'sd', s*sqrt(spread));
        % Rounding of the last digit may step outside the limits
        if ~isempty(u), value = min(b, max(a, m+s*x)); end
    case 'trapezoid'
        check(p, 4, term);
        w = sort([abs(p(2)-p(1)), abs(p(4)-p(3))]);
        a = min(p(1:2))+min(p(3:4));
        b = a+w(1)+w(2);
        info = struct('support', [a, b], 'mean', (a+b)/2, ...
            'sd', sqrt((w(1)^2+w(2)^2)/12));
        if ~isempty(u), value = a+trapezoid_quantile(u, w(1), w(2)); end
    otherwise
        fail(term, 'has no finite support');
end
end

function x = trapezoid_quantile(u, small, large)
% Quantile above the lower end of the sum of two uniform parts of widths...
    % ...small and large, a ramp, a flat top and a ramp of the density
if small == 0
    x = u*large;
    return
end
total = small*large;
edge = small/(2*large);
if u <= edge
    x = sqrt(2*u*total);
elseif u <= 1-edge
    x = small/2+u*large;
else
    x = small+large-sqrt(2*(1-u)*total);
end
end

function [shift, spread, x] = standard_truncated(alpha, beta, u, term)
% Mean, variance and quantile u of a standard normal truncated to [alpha,...
    % ...beta]. An interval below zero is the mirror image of one above it
centre = (alpha+beta)/2;
half = (beta-alpha)/2;
% Switch between the closed forms and the quadrature. On one side of the...
    % ...mean the closed-form variance carries an absolute rounding error...
    % ...of about eps alpha^2/(1 - r), r = exp(-2 h |c|) the ratio of the...
    % ...densities at the two ends, against a variance near h^2/3 for a...
    % ...narrow interval and above 0.7/c^2 for h |c| > 4. Past h |c| = 4...
    % ...the sd error is at most about eps c^4/13, under 3.5e-11 of the...
    % ...width at the largest accepted centre at this switch (about...
    % ...37.626), and it grows as (h |c|)^-3 below. With...
    % ...h |c| <= 4 the exponent of the scaled density stays within 6 of...
    % ...zero (h <= |c| on one side), where 24 Gauss-Legendre points...
    % ...integrate it to rounding. After scaling t = h y the derivative...
    % ...remainder bounds the error of each moment integral of...
    % ...y^k exp(-c h y - h^2 y^2/2), k = 0, 1, 2, by 4e-18. Around...
    % ...the mean the closed-form variance error is about eps/h^2 of the...
    % ...variance, so h <= 0.1 keeps the sd within 1e-13 of the width
if alpha >= 0 || beta <= 0
    narrow = half*abs(centre) <= 4;
else
    narrow = half <= 0.1;
end
if narrow
    [t, w] = gauss_legendre();
    t = half*t;
    g = w.*exp(-centre*t-t.^2/2);
    offset = sum(g.*t)/sum(g);
    shift = centre+offset;
    spread = sum(g.*(t-offset).^2)/sum(g);
elseif alpha >= 0
    [shift, spread] = tail_moments(alpha, beta, term);
elseif beta <= 0
    [shift, spread] = tail_moments(-beta, -alpha, term);
    shift = -shift;
else
    % Interval around zero, its probability from erf without cancellation
    z = 0.5*(erf(beta/sqrt(2))-erf(alpha/sqrt(2)));
    shift = (pdf(alpha)-pdf(beta))/z;
    spread = 1+(alpha*pdf(alpha)-beta*pdf(beta))/z-shift^2;
end
x = [];
if isempty(u), return; end
if narrow, x = centre+narrow_quantile(centre, half, u); return; end
% F(x) = u, solved through the smaller tail probability, Phi(x) = (1 -...
    % ...u) Phi(alpha) + u Phi(beta) or S(x) = (1 - u) S(alpha) + u S(beta)
lower = (1-u)*0.5*erfc(-alpha/sqrt(2))+u*0.5*erfc(-beta/sqrt(2));
if lower <= 0.5
    x = -sqrt(2)*erfcinv(2*lower);
else
    x = sqrt(2)*erfcinv((1-u)*erfc(alpha/sqrt(2))+u*erfc(beta/sqrt(2)));
end
end

function [shift, spread] = tail_moments(alpha, beta, term)
% Mean and variance of a standard normal truncated to [alpha, beta] with...
    % ...alpha >= 0. The probability S(alpha) - S(beta) and the density...
    % ...terms are scaled by exp(alpha^2/2), with S(t) = exp(-t^2/2)...
    % ...erfcx(t/sqrt(2))/2. The variance 1 - shift (shift - alpha) - (beta...
    % ...- alpha) phi(beta)/Z avoids the difference of two large terms
if 0.5*erfc(alpha/sqrt(2)) < realmin
    fail(term, 'lies too far in the tail of its parent normal');
end
ratio = exp(-(beta-alpha)*(beta+alpha)/2);
scaled = 0.5*(erfcx(alpha/sqrt(2))-ratio*erfcx(beta/sqrt(2)));
if ~(scaled > 0), fail(term, 'has no probability inside its limits'); end
shift = (1-ratio)/sqrt(2*pi)/scaled;
spread = 1-shift*(shift-alpha)-(beta-alpha)*ratio/sqrt(2*pi)/scaled;
end

function t = narrow_quantile(c, h, u)
% Quantile u of the density exp(-c t - t^2/2) on [-h, h], Newton steps on...
    % ...its integral from -h, which the Gauss-Legendre rule gives to...
    % ...rounding. The start is the quantile of exp(-c t) alone, or the...
    % ...uniform one for h |c| <= 1e-3, and u = 0 and u = 1 return the limits
[r, w] = gauss_legendre();
mass = @(a, b) (b-a)/2*sum(w.*exp(-c*((a+b)/2+(b-a)/2*r)- ...
    ((a+b)/2+(b-a)/2*r).^2/2));
total = mass(-h, h);
t = -h+2*h*u;
if h*abs(c) > 1e-3
    t = min(h, max(-h, -h-log1p(u*expm1(-2*c*h))/c));
end
for k = 1:50
    step = (mass(-h, t)-u*total)/exp(-c*t-t^2/2);
    t = min(h, max(-h, t-step));
    if abs(step) <= 4*eps*h, break; end
end
end

function [t, w] = gauss_legendre()
% Nodes and weights of the 24-point Gauss-Legendre rule on [-1, 1]...
    % ...(Golub and Welsch 1969)
persistent nodes weights
if isempty(nodes)
    k = (1:23)';
    [v, e] = eig(diag(k./sqrt(4*k.^2-1), 1)+diag(k./sqrt(4*k.^2-1), -1));
    [nodes, order] = sort(diag(e));
    weights = 2*v(1, order)'.^2;
end
t = nodes;
w = weights;
end

function check(p, count, term)
if numel(p) ~= count || any(~isfinite(p))
    fail(term, sprintf('needs %d finite parameters', count));
end
end

function y = pdf(z)
y = exp(-z.^2/2)/sqrt(2*pi);
end

function fail(term, message)
error('sootMosaic:bounded_term:Term', 'The term %s %s.', term.field, message);
end
