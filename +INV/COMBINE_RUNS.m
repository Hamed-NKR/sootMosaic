function out = COMBINE_RUNS(theta, within, loadings, omega, labels, cfg)
% "COMBINE_RUNS" pools sweep parameters with shared and between-sweep terms.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     theta: Parameter estimates, p x k, one column per sweep (for...
%         ...example log10 rho_ref and Dm)
%     within: Independent within-sweep covariances, p x p x k
%     loadings: Loadings of each sweep on the stacked shared factor...
%         ...vector f of all campaigns, p x q x k, zero on the factors of...
%         ...another campaign. q may be zero
%     omega: Covariance of the shared factors, q x q
%     labels: Structure with run_keys (1 x k text), campaign_ids (1 x k...
%         ...text) and parameter_names (p x 1 text). Other fields are kept
%     cfg: Optional structure. interval_level is the two-sided interval...
%         ...level, default 0.95
% ----------------------------------------------------------------------- %
%
% Outputs:
%     out: Pooled mean mu, its covariance (X' Sigma^-1 X)^-1 with the...
%         ...shared part included, covariance_used after the scale factor,...
%         ...scale_factor_1, q_statistic, dof, t_quantile, interval (p x 2),...
%         ...heterogeneity T and its boundary flag, cov_shared (W B Omega...
%         ...B' W', reported and not added again), weights W, v0,...
%         ...log_likelihood (restricted, without the constant),...
%         ...single_sweep, labels, campaigns and campaign_note
% ----------------------------------------------------------------------- %
% Method: Multivariate random-effects model with known within-study...
%     ...covariance, Jackson, White and Thompson (2010), extending...
%     ...DerSimonian and Laird (1986). Between-sweep covariance T by...
%     ...restricted maximum likelihood with V0 = blockdiag(S_r) + B Omega...
%     ...B' held as known. Refined interval of Jackson and Riley (2014,...
%     ...Section 3, Eqs. 8 and 9), scale factor max(1, Q/(N - p)) and the...
%     ...t quantile on N - p degrees of freedom.
% Reimplementation from the published equations.

if nargin < 6 || isempty(cfg), cfg = struct(); end
% Checking the inputs
[p, k, q] = check_inputs(theta, within, loadings, omega, labels);
level = 0.95; % Project default interval level
if isstruct(cfg) && isfield(cfg, 'interval_level')
    level = cfg.interval_level;
end
if ~isnumeric(level) || ~isscalar(level) || ~isfinite(level) || ...
        level <= 0 || level >= 1
    fail('Shape', 'The interval level must lie between 0 and 1.');
end

% Known covariance of the stacked estimates
y = double(theta(:)); % Stacked estimates, sweep after sweep
x = repmat(eye(p), k, 1); % Design of k identity blocks
s = zeros(p*k);
for r = 1:k
    ids = (r-1)*p+(1:p);
    s(ids, ids) = within(:, :, r);
end
% Stacked loadings, one block of rows per sweep
b = zeros(p*k, q);
for r = 1:k*(q > 0)
    b((r-1)*p+(1:p), :) = loadings(:, :, r);
end
v0 = s + b*omega*b';
v0 = (v0+v0')/2;
[~, flag] = chol(v0);
if flag ~= 0
    fail('Covariance', 'The known covariance of the estimates must be positive definite.');
end
scale = trace(v0)/(p*k); % Typical variance, used to scale the search

% Between-sweep covariance by restricted maximum likelihood
heterogeneity = zeros(p);
if k > 1
    objective = @(u) restricted(y, x, v0, k, from_vector(u, p)*scale);
    % Starting from zero and from a moment estimate of T
    starts = {zeros(p*(p+1)/2, 1), to_vector(moment_start(theta, within, ...
        scale, p), scale)};
    best = objective(zeros(p*(p+1)/2, 1));
    options = optimset('TolX', 1e-8, 'TolFun', 1e-10, ...
        'MaxFunEvals', 20000, 'MaxIter', 20000, 'Display', 'off');
    for j = 1:numel(starts)
        [u, value] = fminsearch(objective, starts{j}, options);
        if value < best
            best = value;
            heterogeneity = from_vector(u, p)*scale;
        end
    end
end
heterogeneity = (heterogeneity+heterogeneity')/2;
% Boundary when T is zero or has a vanishing direction
at_boundary = all(heterogeneity(:) == 0) || ...
    min(eig(heterogeneity)) < 1e-8*scale;

% Pooled mean, covariance and refined interval
[value, mu, covariance, weights, residual] = ...
    restricted(y, x, v0, k, heterogeneity);
sigma = v0 + kron(eye(k), heterogeneity);
cov_shared = weights*(b*omega*b')*weights'; % Shared factors seen by mu
qstat = residual'*(sigma\residual); % Generalized residual statistic Q
n = p*k;
dof = n-p;
if dof > 0
    factor = max(1, qstat/dof); % Scale factor of Jackson and Riley (2014)
    quantile = tinv((1+level)/2, dof);
else
    factor = 1;
    quantile = norminv((1+level)/2);
end
used = factor*covariance;
half = quantile*sqrt(diag(used));
out = struct('mu', mu, 'covariance', covariance, 'covariance_used', used, ...
    'scale_factor_1', factor, 'q_statistic', qstat, 'dof', dof, ...
    't_quantile', quantile, 'interval_level', level, ...
    'interval', [mu-half, mu+half], 'heterogeneity', heterogeneity, ...
    'heterogeneity_at_boundary', at_boundary, 'cov_shared', cov_shared, ...
    'weights', weights, 'v0', v0, 'log_likelihood', -value/2, ...
    'single_sweep', k == 1, 'labels', labels, ...
    'campaigns', {unique(labels.campaign_ids, 'stable')}, ...
    'campaign_note', ['Campaign shifts beyond the shared factors are ' ...
    'part of the between-sweep covariance T.']);
end

function [value, mu, covariance, weights, residual] = restricted(y, x, ...
    v0, k, heterogeneity)
% Minus twice the restricted log-likelihood at T, without the constant
sigma = v0 + kron(eye(k), heterogeneity);
[r, flag] = chol((sigma+sigma')/2);
if flag ~= 0
    value = Inf; mu = []; covariance = []; weights = []; residual = [];
    return
end
% Whitening the design and the estimates with the Cholesky factor
wx = r'\x;
wy = r'\y;
precision = wx'*wx; % X' Sigma^-1 X
covariance = precision\eye(size(x, 2));
covariance = (covariance+covariance')/2;
mu = covariance*(wx'*wy);
residual = y-x*mu;
weights = covariance*(wx'/r'); % W = Cov X' Sigma^-1
wr = r'\residual;
value = 2*sum(log(diag(r))) + log(det(precision)) + wr'*wr;
end

function t = moment_start(theta, within, scale, p)
% Spread of the estimates less the mean within covariance, made PSD
if size(theta, 2) > 1
    t = cov(theta')-mean(within, 3);
else
    t = zeros(p);
end
[v, d] = eig((t+t')/2);
t = v*diag(max(diag(d), 1e-3*scale))*v';
end

function u = to_vector(t, scale)
% Lower Cholesky entries of T/scale as the search vector
l = chol((t+t')/2/scale, 'lower');
u = l(tril(true(size(t))));
end

function t = from_vector(u, p)
% T = L L' from the lower triangular entries, zero reachable
l = zeros(p);
l(tril(true(p))) = u;
t = l*l';
end

function [p, k, q] = check_inputs(theta, within, loadings, omega, labels)
% Shapes, finiteness and symmetric nonnegative covariances
if ~isnumeric(theta) || ~isreal(theta) || ~ismatrix(theta) || ...
        isempty(theta) || any(~isfinite(theta(:)))
    fail('Shape', 'Require finite estimates, one column per sweep.');
end
[p, k] = size(theta);
if ~isnumeric(within) || ~isreal(within) || size(within, 1) ~= p || ...
        size(within, 2) ~= p || size(within, 3) ~= k || ...
        any(~isfinite(within(:)))
    fail('Shape', 'Require one p x p within covariance per sweep.');
end
if ~isnumeric(loadings) || ~isreal(loadings) || size(loadings, 1) ~= p || ...
        any(~isfinite(loadings(:)))
    fail('Shape', 'Require p x q x k loadings.');
end
q = size(loadings, 2);
if q > 0 && size(loadings, 3) ~= k
    fail('Shape', 'Require p x q x k loadings.');
end
if ~isnumeric(omega) || ~isreal(omega) || ~isequal(size(omega), [q, q]) || ...
        any(~isfinite(omega(:)))
    fail('Shape', 'Require a q x q factor covariance.');
end
for r = 1:k
    check_covariance(within(:, :, r));
end
if q > 0, check_covariance(omega); end
% Labels with one key and one campaign per sweep
if ~isstruct(labels) || ~isscalar(labels) || ...
        ~all(isfield(labels, {'run_keys', 'campaign_ids', 'parameter_names'})) || ...
        ~iscellstr(labels.run_keys) || numel(labels.run_keys) ~= k || ...
        ~iscellstr(labels.campaign_ids) || numel(labels.campaign_ids) ~= k || ...
        ~iscellstr(labels.parameter_names) || numel(labels.parameter_names) ~= p
    fail('Labels', 'Require run keys, campaign ids and parameter names.');
end
if numel(unique(labels.run_keys)) ~= k
    fail('Labels', 'Run keys must be distinct.');
end
end

function check_covariance(c)
% Symmetric and nonnegative within a relative tolerance of 1e-10
size_c = max(1, norm(c, 'fro'));
if norm(c-c', 'fro') > 1e-10*size_c || ...
        min(eig((c+c')/2)) < -1e-10*size_c
    fail('Covariance', 'Require symmetric nonnegative covariances.');
end
end

function fail(reason, message)
error(['sootMosaic:COMBINE_RUNS:' reason], '%s', message);
end
