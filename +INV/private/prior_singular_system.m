function [s, u, proper] = prior_singular_system(a, l)
% "prior_singular_system" gives the singular system of a kernel whitened...
%     ...by its prior.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     a: Kernel whitened using OBS_VARIANCE
%     l: Prior operator of full column rank (-)
% ----------------------------------------------------------------------- %
%
% Outputs:
%     s: Singular values of a/r, with r from the QR factorization of l
%     u: Left singular vectors, one column per singular value
%     proper: False when r is numerically singular, s and u are then empty
% ----------------------------------------------------------------------- %
% Method: Sipkens et al. (2020, part II, Eqs. 30-34). One place holds the...
%     ...decomposition that BAYESF keeps and LAMBDA_XCHECK can reuse.

[~, r] = qr(full(l), 0);
proper = rcond(r) > eps;
s = [];
u = [];
if ~proper, return; end
k = min(size(a));
[u, s, ~] = svd(full(a/r), 'econ');
s = diag(s(1:k, 1:k));
u = u(:, 1:k);
end
