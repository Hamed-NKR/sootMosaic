function [theta, missing] = sensitivity_fit(ridge, summary, cfg)
% "sensitivity_fit" fits a rerun ridge on the used columns of a base result.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     ridge: Ridge of a rerun solution with dm_nm (nm), log10_rho (before...
%         ...k(dm)) and use, true for a column clear of the edge and of the...
%         ...covariance bound
%     summary: Base result with dm_nm (nm), use and total_covariance
%     cfg: Resolved configuration with the k(dm) calibration and...
%         ...tandem.power_law.reference_dm_nm
% Outputs:
%     theta: log10 rho_ref and Dm of the ridge. NaN unless every used column...
%         ...of the base result is present, finite and used in the ridge
%     missing: Mobility diameters of the used base columns that the ridge...
%         ...lacks, leaves undefined or does not use (nm)
% ----------------------------------------------------------------------- %
% Method: Generalized least squares of POWER_FIT on the used columns and...
%     ...with the total covariance of the base result, k(dm) applied once,...
%     ...Kiasadegh et al. (2026, Eqs. 33 and 34). Every rerun is fitted on...
%     ...the same columns with the same covariance, so its difference to the...
%     ...base fit is a change of the ridge alone, and a weighted average of...
%     ...such fits is the fit of the averaged ridge.

use = find(summary.use);
[hit, ids] = ismember(summary.dm_nm(use), ridge.dm_nm);
valid = hit;
valid(hit) = ridge.use(ids(hit)) & isfinite(ridge.log10_rho(ids(hit)));
missing = reshape(summary.dm_nm(use(~valid)), [], 1);
theta = NaN(2, 1);
if ~isempty(missing) || numel(use) < 2, return; end
dm = summary.dm_nm(use);
k = INV.CALIB_K(dm*1e-9, cfg);
log_rho = ridge.log10_rho(ids)-log10(k(:));
fit = INV.POWER_FIT(dm, 10.^log_rho, summary.total_covariance(use, use), cfg);
theta = fit.theta;
end
