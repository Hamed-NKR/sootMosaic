function [c, source] = fit_moments(one, gsd, sd, bootstrap)
% "fit_moments" gives the covariance of the moments of a one-population fit.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     one: One-population fit of PEAK_FIT with information_resolved_1 and...
%         ...covariance, the covariance of its parameters ln number, ln...
%         ...CMD and ln GSD
%     gsd: Fitted geometric standard deviation (-)
%     sd: Standard deviation of log10 CMD that the scan reports (-)
%     bootstrap: Interval bootstrap of PEAK_FIT, or empty when the...
%         ...information matrix gave sd
% Outputs:
%     c: Covariance of log10 CMD, ln number and ln^2 GSD, the three...
%         ...moments the setpoint shift reads. Not a number where it is...
%         ...not known
%     source: Where c comes from
% ----------------------------------------------------------------------- %
% Method: First-order transformation of the parameter covariance,...
%     ...Sipkens et al. (2020, part II, Eq. 26), with the variance of log10...
%     ...CMD set to sd^2. Where the interval bootstrap gave sd, the...
%     ...information matrix did not hold, and the bootstrap returns its...
%     ...limits but not its replicates, so the joint covariance of the...
%     ...three is not known. Marginal spreads are not joined with...
%     ...borrowed or assumed correlations, and nothing is set to zero for...
%     ...want of a value.

c = NaN(3);
source = 'not known';
if ~isempty(bootstrap)
    source = 'not known, the interval bootstrap gives no joint covariance';
    return
end
if ~isfinite(sd) || sd <= 0, return; end
transform = [0, 1/log(10), 0; 1, 0, 0; 0, 0, 2*log(gsd)];
resolved = one.information_resolved_1 && ...
    isequal(size(one.covariance), [3, 3]) && all(isfinite(one.covariance(:)));
if ~resolved, return; end
fisher = transform*one.covariance*transform';
fisher = (fisher+fisher')/2;
if any(diag(fisher) <= 0), return; end
scale = [sd/sqrt(fisher(1, 1)); 1; 1];
c = fisher.*(scale*scale');
source = 'information matrix';
end
