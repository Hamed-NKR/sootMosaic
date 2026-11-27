function fit = POWER_FIT(dm_nm, rho_kg_m3, covariance, cfg)
% "POWER_FIT" fits the mass-mobility power law to correlated densities.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     dm_nm: Mobility diameters of the points, positive vector (nm)
%     rho_kg_m3: Effective densities at dm_nm, positive vector (kg/m3)
%     covariance: Covariance of log10(rho_kg_m3), one row and column per...
%         ...point, symmetric and nonnegative (-)
%     cfg: Resolved configuration with tandem.power_law.reference_dm_nm,...
%         ...or a positive reference diameter (nm)
% Outputs:
%     fit: Structure with theta = [log10 rho_ref; Dm], its covariance,...
%         ...rho_ref_kg_m3 at the reference diameter, rho_100_kg_m3 and...
%         ...log10_rho_100_sd at 100 nm, the residual chi-square, the...
%         ...degrees of freedom, the rank of the covariance used and...
%         ...operator, the 2-by-n matrix that maps log10(rho) to the...
%         ...intercept and slope
% ----------------------------------------------------------------------- %
% Method: Generalized least squares of log10(rho) = a + b log10(dm/dm_ref)...
%     ...with the mass-mobility exponent Dm = b + 3, since the effective...
%     ...density of particles with mass proportional to dm^Dm scales as...
%     ...dm^(Dm - 3), the mass-mobility relation of Olfert and Rogak (2019).
% Reimplementation. The covariance is scaled to the correlation matrix of...
%     ...the points before it is decomposed, so the size of one variance...
%     ...cannot push the directions of the other points below the cut....
%     ...Directions of the correlation matrix with an eigenvalue below 1e-10...
%     ...of the largest are dropped and the retained rank is reported. A...
%     ...point of very large variance still acts on the fit through its...
%     ...correlations with the other points.

% Reading the reference diameter from the configuration or the number
if isnumeric(cfg)
    dm_ref = cfg;
elseif isstruct(cfg) && isfield(cfg, 'tandem') && ...
        isfield(cfg.tandem, 'power_law') && ...
        isfield(cfg.tandem.power_law, 'reference_dm_nm')
    dm_ref = cfg.tandem.power_law.reference_dm_nm;
else
    fail('Config', 'Require tandem.power_law.reference_dm_nm or a diameter.');
end
if ~isnumeric(dm_ref) || ~isreal(dm_ref) || ~isscalar(dm_ref) || ...
        ~isfinite(dm_ref) || dm_ref <= 0
    fail('Config', 'The reference diameter must be positive and finite (nm).');
end
% Checking the points and their covariance
dm_nm = double(dm_nm(:));
rho_kg_m3 = double(rho_kg_m3(:));
n = numel(dm_nm);
if n < 2 || numel(rho_kg_m3) ~= n || any(~isfinite([dm_nm; rho_kg_m3])) || ...
        any(dm_nm <= 0) || any(rho_kg_m3 <= 0) || numel(unique(dm_nm)) < 2
    fail('Points', 'Require at least two distinct positive points.');
end
if ~isnumeric(covariance) || ~isreal(covariance) || ...
        ~isequal(size(covariance), [n, n]) || any(~isfinite(covariance(:)))
    fail('Covariance', 'Require one finite covariance row per point.');
end
scale = max(norm(covariance, 'fro'), realmin);
if norm(covariance-covariance', 'fro') > 1e-10*scale
    fail('Covariance', 'The covariance must be symmetric.');
end
covariance = (covariance+covariance')/2;
% Scaling each point by its standard deviation (a point of zero variance...
    % ...keeps its row of zeros and falls out with its direction)
d = sqrt(max(diag(covariance), 0));
d(d == 0) = 1;
correlation = covariance./(d*d');
[u, s] = eig((correlation+correlation')/2, 'vector');
if min(s) < -1e-10*max(abs(s)) || max(s) <= 0
    fail('Covariance', 'The covariance must be nonnegative and nonzero.');
end
% Whitening with the leading eigen-directions of the correlation matrix
keep = s > 1e-10*max(s);
w = diag(1./sqrt(s(keep)))*u(:, keep)'*diag(1./d);
x = [ones(n, 1), log10(dm_nm/dm_ref)];
y = log10(rho_kg_m3);
xw = w*x;
yw = w*y;
if rank(xw) < 2
    fail('Points', 'The retained directions do not identify the slope.');
end
% Generalized least-squares solution and its covariance
[q, r] = qr(xw, 0);
operator = r\(q'*w);
beta = operator*y;
cov_beta = r\(r'\eye(2));
cov_beta = (cov_beta+cov_beta')/2;
residual = yw-xw*beta;
% Mapping the intercept and slope to log10 rho_ref and Dm
theta = [beta(1); beta(2)+3];
% Density at 100 nm and its standard deviation (log10 units)
g = [1, log10(100/dm_ref)];
log_100 = g*beta;
fit = struct('theta', theta, 'parameter_names', {{'log10_rho_ref'; 'Dm'}}, ...
    'covariance', cov_beta, 'dm_ref_nm', dm_ref, ...
    'rho_ref_kg_m3', 10^beta(1), 'mass_mobility_exponent', theta(2), ...
    'rho_100_kg_m3', 10^log_100, 'log10_rho_100_sd', sqrt(g*cov_beta*g'), ...
    'chi2', residual'*residual, 'dof', sum(keep)-2, ...
    'covariance_rank', sum(keep), 'points_count', n, 'operator', operator);
end

function fail(reason, message)
error(['sootMosaic:POWER_FIT:' reason], '%s', message);
end
