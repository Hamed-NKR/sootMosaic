function res = setpoint_fit(p, cfg, nominal)
% "setpoint_fit" fits the power law to the per-setpoint points of a sweep.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     p: Points of one check, one per setpoint step, with dm_nm (fitted...
%         ...diameter), log10_rho after k(dm), log10_rho_raw, slope and...
%         ...slope_raw (slope of the density of the setpoint in log10 dm...
%         ...after and before k(dm)), var_log10_dm, number_cm3 and...
%         ...var_ln_dm (number and variance of ln dm of the classified...
%         ...peak), band_offset and band_area (AAC band in ln tau),...
%         ...moment_covariance (cell, covariance of log10 dm, ln number...
%         ...and var_ln_dm of each point), time_s, trend_per_s and...
%         ...trend_sd_per_s of the sweep, and use. Optional slope_change,...
%         ...slope_raw_change, band_offset_change and band_area_change,...
%         ...the change of the two slopes, of the band offset and of ln...
%         ...of the band area per unit of log10 dm, zero without them
%     cfg: Resolved configuration with tandem.setpoint_shift_rel_sd,...
%         ...tandem.power_law.reference_dm_nm and the calibration
%     nominal: Optional result of this function for the nominal points....
%         ...p is then fitted with the shift and the covariance of that...
%         ...result, for a sensitivity row on the same points
% Outputs:
%     res: The points with dm_nm, both densities and the k(dm) terms of a...
%         ...used point at its shifted diameter, dm_fitted_nm,...
%         ...shift_log10_dm, shift_sd_log10_dm, size_slope,...
%         ...shift_reasons, sd_log10_rho, moved_covariance (covariance of...
%         ...log10 rho and then log10 dm of the used points, without...
%         ...k(dm)), moved_k_loading (k(dm) loading of the same...
%         ...coordinates, through the shift), total_covariance (the...
%         ...weights of the fit), fit_reason and fit. k_loading of a used...
%         ...point is the density part of moved_k_loading. sd_log10_rho...
%         ...and k_loading of the used points are not a number once the...
%         ...points are moved and the propagation fails. fit is the...
%         ...power-law fit with theta,...
%         ...covariance and its parts within_covariance (counts, repeats...
%         ...and trend), shift_covariance (model term of the shift) and...
%         ...k_loading, and jacobian, the derivatives of theta in the...
%         ...inputs of the points. fit is empty without two used...
%         ...diameters, when the estimate does not settle or when the...
%         ...uncertainty of a used point is not known, and fit_reason...
%         ...says which
% ----------------------------------------------------------------------- %
% Method: The particles of one setpoint spread over the AAC band and over...
%     ...the densities of one diameter, and the slope g of the size...
%     ...distribution in ln dm tilts that spread. To first order the mean...
%     ...of ln dm sits off the setpoint diameter by m/q + g V, the product...
%     ...of two lognormal functions, Stolzenburg and McMurry (2008, Eqs....
%     ...C.5 and C.7, with the sum in the mean of C.7). m is the offset of...
%     ...the band mean in ln tau, q the change of ln tau with ln dm along...
%     ...the density relation (the fitted slope b less the slope of the...
%     ...setpoint) and V the variance of ln dm of the classified peak. g...
%     ...comes from the classified numbers N of the setpoints, the size...
%     ...distribution times the band area over q (Eq. C.10), through a...
%     ...polynomial of at most second order in ln dm, a lognormal size...
%     ...distribution. The numbers are first brought to one time with the...
%     ...source trend of the sweep.
% The shift moves each used point along the density relation of its...
%     ...setpoint, and the power law of Olfert and Rogak (2019) is fitted...
%     ...by POWER_FIT with the effective variance (s - b)^2 var(log10 dm)...
%     ...of each point. Shift and slope are iterated together. The...
%     ...covariance of the parameters and of the moved points is the...
%     ...first-order propagation through that whole estimate, by central...
%     ...differences in the diameters, numbers and peak variances of the...
%     ...points, the trend and k(dm). A diameter carries its slopes, its...
%     ...band and its k(dm) loading with it through their changes in...
%     ...log10 dm. The model term of the shift, a standard deviation of...
%     ...tandem.setpoint_shift_rel_sd times |g V|, is kept apart.
% k(dm) moves the points as well. With unequal loadings it changes the...
%     ...fitted slope, the slope changes the shift and the shift moves both...
%     ...coordinates of every point, so the k(dm) loading of a moved point...
%     ...is propagated through the estimate like that of the parameters....
%     ...The weights of the fit keep the direct loading.
% A shift is not applied without finite numbers, peak variances and...
%     ...bands, with q not positive, or where it exceeds one standard...
%     ...deviation of the classified peak, a provisional guard of the...
%     ...first-order term. The k(dm) factor of a moved point is the ratio...
%     ...of its two moved densities, the factor at the moved diameter to...
%     ...first order in the shift.

if nargin < 3, nominal = []; end
names = {'slope_change', 'slope_raw_change', 'band_offset_change', ...
    'band_area_change'};
m = numel(p.dm_nm);
for k = 1:numel(names)
    if ~isfield(p, names{k}), p.(names{k}) = zeros(m, 1); end
end
res = p;
res.dm_fitted_nm = p.dm_nm;
res.shift_log10_dm = NaN(m, 1);
res.shift_sd_log10_dm = NaN(m, 1);
res.size_slope = NaN(m, 1);
res.shift_reasons = {};
res.k_in_range = false(m, 1);
res.k_flagged_share = NaN;
res.k_dm = 10.^(p.log10_rho_raw-p.log10_rho);
res.k_loading = NaN(m, 1);
res.sd_log10_rho = abs(p.slope).*sqrt(p.var_log10_dm);
res.moved_covariance = [];
res.moved_k_loading = [];
res.total_covariance = NaN(m);
res.fit = [];
res.fit_reason = '';
known = isfinite(p.dm_nm);
if any(known)
    [~, u_rel, res.k_in_range(known), res.k_flagged_share] = ...
        INV.CALIB_K(p.dm_nm(known)*1e-9, cfg);
    res.k_loading(known) = -u_rel/log(10);
end
use = p.use;
n = nnz(use);
if n < 2 || numel(unique(p.dm_nm(use))) < 2
    res.fit_reason = 'fewer than two usable setpoints, no power-law fit';
    return
end
reference = cfg.tandem.power_law.reference_dm_nm;
if ~isempty(nominal)
    % The points of a sensitivity case with the shift and the covariance...
        % ...of the nominal case
    shift = nominal.shift_log10_dm(use);
    shift(~isfinite(shift)) = 0;
    res.fit = INV.POWER_FIT(p.dm_nm(use).*10.^(-shift), ...
        10.^(p.log10_rho(use)-p.slope(use).*shift), ...
        nominal.total_covariance(use, use), reference);
    return
end
zero = struct('dx', zeros(n, 1), 'du', zeros(n, 1), 'dv', zeros(n, 1), ...
    'dd', zeros(n, 1), 'dy', zeros(n, 1));
share = cfg.tandem.setpoint_shift_rel_sd;
% k(dm) of a used point belongs to its shifted diameter. The estimate runs...
    % ...with the loading of the fitted diameters first and again while...
    % ...the loading of the shifted ones differs
k_term = struct('loading', res.k_loading(use), 'change', zeros(n, 1), ...
    'anchor', log10(p.dm_nm(use)));
steady = false;
for pass = 1:5
    state = estimate(p, use, zero, k_term, share, reference);
    if ~state.converged
        res.fit_reason = state.reason;
        return
    end
    [again, change, in_range, at_edge] = loading_at(state.xm, cfg);
    steady = max(abs(again-k_term.loading)) <= ...
        1e-12*max(abs([again; k_term.loading]));
    k_term = struct('loading', again, 'change', change, 'anchor', state.xm);
    if steady, break; end
end
if ~steady
    res.fit_reason = 'the k(dm) loading of the shifted points did not settle';
    return
end
reasons = state.reasons;
if at_edge
    reasons{end+1} = ['k(dm) uncertainty taken as constant at the end of ' ...
        'the calibrated range'];
end
res.dm_nm(use) = 10.^state.xm;
res.log10_rho(use) = state.ym;
res.log10_rho_raw(use) = state.raw;
res.k_dm = 10.^(res.log10_rho_raw-res.log10_rho);
res.k_in_range(use) = in_range;
res.k_flagged_share = mean(~res.k_in_range(isfinite(res.dm_nm)));
% SD and k(dm) loading of the moved points come from the propagation...
    % ...below and stay not a number without it
res.sd_log10_rho(use) = NaN;
res.k_loading(use) = NaN;
res.shift_log10_dm(use) = state.shift;
res.shift_sd_log10_dm(use) = state.sd;
res.size_slope(use) = state.slope;
res.shift_reasons = reasons;
res.total_covariance(use, use) = state.total;
ids = find(use);
if any(cellfun(@(c) any(~isfinite(c(:))), p.moment_covariance(ids)))
    res.fit_reason = ['fit withheld, the joint covariance of diameter, ' ...
        'number and width of a used point is not known'];
    return
end
% Parameters and moved points against each input of the estimate, by...
    % ...central differences. The rows are theta, then log10 rho and log10...
    % ...dm of the moved points
names = fieldnames(zero);
step = [1e-5, 1e-5, 1e-6, 1e-5, 1e-5];
jacobian = struct();
for k = 1:numel(names)
    jacobian.(names{k}) = zeros(2+2*n, n);
    for i = 1:n
        value = zeros(2+2*n, 2);
        for side = 1:2
            z = zero;
            z.(names{k})(i) = (2*side-3)*step(k);
            beside = estimate(p, use, z, k_term, share, reference);
            if ~beside.converged
                res.fit_reason = ['no covariance, ' beside.reason];
                return
            end
            value(:, side) = [beside.fit.theta; beside.ym; beside.xm];
        end
        jacobian.(names{k})(:, i) = diff(value, 1, 2)/(2*step(k));
    end
end
% Counts and repeats of each point, the trend shared by the numbers of...
    % ...the sweep, the model term of the shift and k(dm)
within = zeros(2+2*n);
for i = 1:n
    j = [jacobian.dx(:, i), jacobian.du(:, i), jacobian.dv(:, i)];
    within = within+j*p.moment_covariance{ids(i)}*j';
end
if state.trended && isfinite(p.trend_sd_per_s)
    g = jacobian.du*(state.time-mean(state.time));
    within = within+p.trend_sd_per_s^2*(g*g');
end
sd = state.sd;
sd(~isfinite(sd)) = 0;
model = jacobian.dd*diag(sd.^2)*jacobian.dd';
top = 1:2;
fit = state.fit;
fit.jacobian = structfun(@(j) j(top, :), jacobian, 'UniformOutput', false);
fit.operator = jacobian.dy(top, :);
fit.within_covariance = within(top, top);
fit.shift_covariance = model(top, top);
fit.k_loading = jacobian.dy(top, :)*k_term.loading;
fit.covariance = fit.within_covariance+fit.shift_covariance+ ...
    fit.k_loading*fit.k_loading';
at_100 = [1, log10(100/reference)];
fit.log10_rho_100_sd = sqrt(at_100*fit.covariance*at_100');
fit.effective_slope = state.b;
fit.iterations = state.iterations;
res.moved_covariance = within(3:end, 3:end)+model(3:end, 3:end);
res.sd_log10_rho(use) = sqrt(diag(res.moved_covariance(1:n, 1:n)));
% k(dm) loading of the moved densities and then diameters. The density...
    % ...part is the calibration loading of a point
res.moved_k_loading = jacobian.dy(3:end, :)*k_term.loading;
res.k_loading(use) = res.moved_k_loading(1:n);
res.fit = fit;
end

% ---------------------------------------------------------------------- %
% Estimate

function state = estimate(p, use, z, k_term, share, reference)
% Shift, moved points and fit of the used points, iterated in the slope b...
    % ...of the fit. z holds offsets of the inputs for the propagation:...
    % ...dx of the fitted log10 dm, du of ln number, dv of the peak...
    % ...variance, dd of the shift and dy of log10 rho. A point with...
    % ...another fitted diameter lies elsewhere on the density relation of...
    % ...its setpoint and has other slopes and another band, through...
    % ...their changes in log10 dm. k_term gives the k(dm) loading at the...
    % ...diameters anchor and its change in log10 dm. The estimate is...
    % ...accepted when the slope returned by the fit equals the slope the...
    % ...shift was computed with
dx = z.dx;
s = p.slope(use)+p.slope_change(use).*dx;
s_raw = p.slope_raw(use)+p.slope_raw_change(use).*dx;
offset = p.band_offset(use)+p.band_offset_change(use).*dx;
area = p.band_area(use).*exp(p.band_area_change(use).*dx);
x = log10(p.dm_nm(use))+dx;
y = p.log10_rho(use)+p.slope(use).*dx+p.slope_change(use).*dx.^2/2+z.dy;
raw = p.log10_rho_raw(use)+p.slope_raw(use).*dx+ ...
    p.slope_raw_change(use).*dx.^2/2+z.dy;
% Numbers at the mean time of the used points, with the trend of the sweep
number = log(p.number_cm3(use))+z.du;
time = p.time_s(use);
trended = isfinite(p.trend_per_s) && all(isfinite(time));
if trended, number = number-p.trend_per_s*(time-mean(time)); end
width = p.var_ln_dm(use)+z.dv;
state = struct('converged', false, 'reason', '', 'b', 0, 'iterations', 0, ...
    'trended', trended, 'time', time);
resolved = true;
failure = {};
b = 0;
for iteration = 1:100
    q = b-s;
    [shift, sd, slope, reasons] = setpoint_shift(log(10)*x, number, width, ...
        q, offset, area, resolved, share);
    % A shift that left its range once stays out for the rest of the...
        % ...iteration with its first reason, so the estimate cannot...
        % ...alternate between a shifted and an unshifted fit
    if resolved && any(~isfinite(sd))
        resolved = false;
        failure = reasons;
    elseif ~resolved
        reasons = failure;
    end
    shift = shift+z.dd;
    xm = x-shift;
    ym = y-s.*shift;
    loading = k_term.loading+k_term.change.*(xm-k_term.anchor);
    spread = sd;
    spread(~isfinite(spread)) = 0;
    total = diag((s-b).^2.*(p.var_log10_dm(use)+spread.^2))+loading*loading';
    fit = INV.POWER_FIT(10.^xm, 10.^ym, total, reference);
    if abs(fit.theta(2)-3-b) < 1e-10
        state.converged = true;
        break
    end
    b = fit.theta(2)-3;
end
state.b = b;
state.iterations = iteration;
if ~state.converged
    state.reason = ['the iteration of the setpoint shift with the slope ' ...
        'did not settle'];
    return
end
if ~trended
    reasons{end+1} = 'classified numbers not corrected for a source trend';
end
state.shift = shift;
state.sd = sd;
state.slope = slope;
state.reasons = reasons;
state.xm = xm;
state.ym = ym;
state.raw = raw-s_raw.*shift;
state.total = total;
state.fit = fit;
end

function [loading, change, in_range, at_edge] = loading_at(x, cfg)
% k(dm) loading of points at log10 dm (nm) x, its change per unit of log10...
    % ...dm by a central difference of 0.001 decades, and the range flag....
    % ...A point within that distance of an end of the calibrated range...
    % ...has no local change, and at_edge says that one was found
n = numel(x);
h = 1e-3;
[~, u_rel, inside] = INV.CALIB_K(10.^[x; x+h; x-h]*1e-9, cfg);
loading = reshape(-u_rel(:)/log(10), n, 3);
inside = reshape(inside(:), n, 3);
change = (loading(:, 2)-loading(:, 3))/(2*h);
crossing = any(inside ~= inside(:, 1), 2);
change(crossing) = 0;
at_edge = any(crossing);
in_range = inside(:, 1);
loading = loading(:, 1);
end

function [shift, sd, slope, reasons] = setpoint_shift(x, number, width, q, ...
        offset, area, resolved, share)
% Shift of log10 dm of the points off their setpoints, its standard...
    % ...deviation and the slope of the size distribution at each point,...
    % ...from ln dm, ln number, the peak variance, q and the band. An...
    % ...unresolved shift is zero with a standard deviation that is not a...
    % ...number, and reasons names why
n = numel(x);
shift = zeros(n, 1);
sd = NaN(n, 1);
slope = NaN(n, 1);
reasons = {'the setpoint shift was not resolved'};
if ~resolved || any(q <= 0), return; end
level = number+log(q./area);
if any(~isfinite(level)) || any(~isfinite(width)) || any(width <= 0) || ...
        any(~isfinite(offset))
    return
end
center = mean(x);
distinct = numel(unique(x));
order = min(2, distinct-1);
slope = polyval(polyder(polyfit(x-center, level, order)), x-center);
tilt = slope.*width;
if any(abs(offset./q+tilt) > sqrt(width))
    slope = NaN(n, 1);
    reasons = {['the setpoint shift exceeds the width of the classified ' ...
        'peak and was not resolved']};
    return
end
shift = (offset./q+tilt)/log(10);
sd = share*abs(tilt)/log(10);
reasons = {};
if distinct == 2
    reasons = {['curvature of the size distribution not identified with ' ...
        'two setpoints']};
elseif distinct == 3
    reasons = {['lognormal shape of the size distribution not tested with ' ...
        'three setpoints']};
end
end
