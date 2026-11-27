function [variance, rows] = scan_variance(scans, fitted, model, cfg)
% "scan_variance" gives the count variance of every analysis row of a sweep.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     scans: Structure array, one element per scan, with sample_volume_cm3...
%         ...(cm3) of every acquisition bin and groups, a cell of bin...
%         ...index vectors with one entry per analysis row
%     fitted: Cell with the fitted expected counts of every acquisition bin...
%         ...of each scan, multipliers of the scan included (counts)
%     model: Structure with gamma2_cm6_inv (cm^-6) and tau_within2_ratio2...
%         ...(-), the pooled coefficients or one joint draw of them
%     cfg: Resolved configuration with variance.floor_counts
% Outputs:
%     variance: Variance of the summed counts of every row, scans in order...
%         ...(counts^2)
%     rows: Row count of each scan
% ----------------------------------------------------------------------- %
% Method: Sipkens et al. (2023, Eqs. 5 and 6), per-bin variance...
%     ...max(mu_i, f) + gamma2 V_i^2 + tau_within2 mu_i^2 with the bin terms...
%     ...independent, so the variance of a row is the sum over its bins.
% The between-scan term is a common multiplier of the scan and stays in...
%     ...the amplitude draw, outside the weights.

floor_counts = cfg.variance.floor_counts;
gamma2 = model.gamma2_cm6_inv;
tau2 = model.tau_within2_ratio2;
if ~isscalar(gamma2) || ~isscalar(tau2) || ~isfinite(gamma2) || ...
        ~isfinite(tau2) || gamma2 < 0 || tau2 < 0
    error('sootMosaic:scan_variance:Model', ...
        'Require nonnegative variance coefficients.');
end
parts = cell(numel(scans), 1);
rows = zeros(numel(scans), 1);
for s = 1:numel(scans)
    v = scans(s).sample_volume_cm3(:);
    g = scans(s).groups;
    mu = max(fitted{s}(:), 0);
    if numel(mu) ~= numel(v)
        error('sootMosaic:scan_variance:Rows', ...
            'Require one fitted value per acquisition bin.');
    end
    % Variance of every bin, then the sum over the bins of each row
    bin = max(mu, floor_counts)+gamma2*v.^2+tau2*mu.^2;
    parts{s} = cellfun(@(ids) sum(bin(ids)), g(:));
    rows(s) = numel(g);
end
variance = vertcat(parts{:});
end
