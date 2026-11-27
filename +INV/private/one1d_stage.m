function out = one1d_stage(sweep, relation, checks, cfg, bayes, model)
% "one1d_stage" runs the per-setpoint 1D checks of one tandem sweep.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     sweep: Sweep with key and scans, the route A scans of its analysis...
%         ...set. Each scan holds scan_key, step_key, step_order,...
%         ...setpoint_nm, config (its resolved configuration) and...
%         ...observation (raw counts labeled for a single-scan fit)....
%         ...Optional support_group, one index for scans whose settings...
%         ...agree apart from the AAC setpoint
%     relation: Primary 2D fit of the sweep, with variant, theta =...
%         ...[log10 rho_ref; Dm], covariance, the posterior and...
%         ...outer-draw parts without the k(dm) term, and k_loading, the...
%         ...k(dm) loading of the two parameters. It maps the...
%         ...aerodynamic impactor cut to mobility diameter and is the...
%         ...reference of the agreement check
%     checks: Cell with peak_fit_1d, full_kernel_1d or both
%     cfg: Resolved procedure configuration
%     bayes: BAYESF options of the full-kernel inversion
%     model: Variance coefficients gamma2_cm6_inv and tau_within2_ratio2
% Outputs:
%     out: One field per check. Each holds the points of the sweep, one...
%         ...per setpoint step (dm_nm, log10_rho after k(dm),...
%         ...log10_rho_raw, their variances, the k(dm) loading and use),...
%         ...the power-law fit of the used points with its parts, the...
%         ...agreement with the primary fit, the impactor sensitivity...
%         ...rows, the values of every scan and a status with its reasons....
%         ...dm_nm and both densities of a used point are the values...
%         ...after the setpoint shift, dm_fitted_nm with dm_interval_nm...
%         ...the fitted diameter before it, shift_log10_dm and...
%         ...shift_sd_log10_dm the shift and its standard deviation. The...
%         ...full-kernel check holds family_ranking_resolved, whether the...
%         ...evidence behind its pooled prior family was integrated to its...
%         ...tolerance
% ----------------------------------------------------------------------- %
% Method: Per scan the mobility diameter of the classified particles, the...
%     ...CMD of one latent lognormal population (PEAK_FIT, Kiasadegh et al....
%     ...2026, Sec. 3.3) or the count median of the evidence-selected...
%     ...full-kernel inversion (Sipkens et al. 2020, part I, Eq. 23; part...
%     ...II, Eqs. 26 and 30-34). Density at the AAC setpoint and that...
%     ...diameter, Tavakoli and Olfert (2014, Eqs. 3-5 and 7), k(dm) once,...
%     ...Kiasadegh et al. (2026, Eqs. 33 and 34). The scans of one step...
%     ...are averaged by GROUP_AVG and the power law of Olfert and Rogak...
%     ...(2019) is fitted by POWER_FIT.
% An error of the diameter moves a point along the density relation of...
%     ...its setpoint, of slope s in log10 rho against log10 dm. Its...
%     ...residual about a line of slope b then has the variance (s - b)^2...
%     ...times the variance of log10 dm, the effective variance of the...
%     ...fit, iterated in b. A scan without a resolved interval is named...
%     ...and leaves its step.
% The slope of the size distribution shifts the diameter read at a...
%     ...setpoint. setpoint_fit takes that shift off each point, fits the...
%     ...power law and propagates the uncertainty of the whole estimate,...
%     ...Stolzenburg and McMurry (2008, Eqs. C.5, C.7 and C.10), with the...
%     ...AAC band of TFER_AAC, Johnson et al. (2018, Eqs. 7 and 12-15).
% The intervals hold the fit and repeat terms, the setpoint shift and...
%     ...k(dm). The outer kernel draws of the 2D stage are not repeated,...
%     ...the conditions on one population and on the selected lambda...
%     ...stay, and the status names what the shift could not test. A scan...
%     ...whose joint covariance of diameter, number and width is not known...
%     ...withholds the fit of its check, and the status says so.

names = cellstr(checks);
if isempty(names) || any(~ismember(names, {'peak_fit_1d', 'full_kernel_1d'}))
    fail('Checks', 'The 1D checks are peak_fit_1d and full_kernel_1d.');
end
scans = sweep.scans;
% One AAC setpoint per step, checked before any kernel
for key = unique({scans.step_key})
    setpoint = [scans(strcmp({scans.step_key}, key{1})).setpoint_nm];
    if max(setpoint)-min(setpoint) > 1e-9*max(setpoint)
        fail('Setpoint', ['The scans of step ' key{1} ' of sweep ' sweep.key ...
            ' differ in their AAC setpoint.']);
    end
end
[rho, bounds] = impactor_density(relation, scans, cfg);
[grids, impactors] = scan_grids(scans, rho);
nominal = scan_values(scans, grids, impactors, names, cfg, bayes, model, false);
% Impactor cut mapped with each density bound in place of the relation, on...
    % ...the grids of the nominal case
cases = struct('name', {'impactor_density_lower', 'impactor_density_upper'}, ...
    'values', []);
for c = 1:2
    bounded = impactors;
    for j = 1:numel(bounded), bounded{j}.rho_kg_m3 = bounds(c); end
    cases(c).values = scan_values(scans, grids, bounded, names, cfg, bayes, ...
        model, true);
end
out = struct();
for k = 1:numel(names)
    name = names{k};
    points = step_points(scans, nominal.(name), cfg);
    points.trend_per_s = sweep_value(sweep, 'trend_per_s');
    points.trend_sd_per_s = sweep_value(sweep, 'trend_sd_per_s');
    res = setpoint_fit(points, cfg);
    res.scans = nominal.(name);
    res.agreement = agreement_with(res, relation, cfg);
    res.sensitivity = bound_rows(res, cases, name, scans, cfg);
    res.relation_variant = relation.variant;
    res.impactor_density_bounds_kg_m3 = bounds;
    res.interval_terms = ['fit and repeat terms of the setpoints, the ' ...
        'setpoint shift and k(dm), without the outer kernel draws'];
    if strcmp(name, 'full_kernel_1d')
        res.family_ranking_resolved = nominal.family_ranking_resolved;
    end
    [res.status, res.reasons] = check_status(res, name, cfg);
    out.(name) = res;
end
end

function value = sweep_value(sweep, name)
% Finite scalar field of the sweep, not a number without it
value = NaN;
if isfield(sweep, name) && isscalar(sweep.(name)) && isfinite(sweep.(name))
    value = sweep.(name);
end
end

% ---------------------------------------------------------------------- %
% Scans

function [rho, bounds] = impactor_density(relation, scans, cfg)
% Uncorrected density against mobility diameter (m) from the primary...
    % ...relation, kept inside the density bounds widened by k(dm) as on...
    % ...the 2D grids, and the two bounds as sensitivity cases. Without a...
    % ...finite relation the lower bound stands in, as in the support...
    % ...search of the 2D grids
window = [min(arrayfun(@(x) x.config.si.scan.window_min_nm, scans)), ...
    max(arrayfun(@(x) x.config.si.scan.window_max_nm, scans))];
k_edge = INV.CALIB_K(logspace(log10(window(1)), log10(window(2)), 64), cfg);
bounds = cfg.grid.rho_bounds_kg_m3(:)'.*[min(k_edge), max(k_edge)];
rho = bounds(1);
if all(isfinite(relation.theta))
    ref = cfg.tandem.power_law.reference_dm_nm;
    k_of = @(dm_m) min(max(INV.CALIB_K(dm_m, cfg), min(k_edge)), max(k_edge));
    rho = @(dm_m) min(bounds(2), max(bounds(1), k_of(dm_m).* ...
        10.^(relation.theta(1)+(relation.theta(2)-3)*log10(dm_m*1e9/ref))));
end
end

function [grids, impactors] = scan_grids(scans, rho)
% 1D grid and impactor of every scan from the support of its kernel, with...
    % ...the impactor cut mapped by the density rho. Scans of one...
    % ...support_group have equal settings apart from the AAC setpoint,...
    % ...which the 1D kernel does not read, and share one support search
n = numel(scans);
[~, first, member] = unique(support_group(scans), 'stable');
grids = cell(n, 1);
impactors = cell(n, 1);
for g = 1:numel(first)
    [grid, info] = INV.GRID_RULE(scans(first(g)).observation, ...
        scans(first(g)).config, rho);
    grids(member == g) = {grid};
    impactors(member == g) = {info.impactor};
end
end

function group = support_group(scans)
% Support group of every scan, each scan its own without the field
group = 1:numel(scans);
if isfield(scans, 'support_group'), group = [scans.support_group]; end
end

function values = scan_values(scans, grids, impactors, names, cfg, bayes, ...
        model, brief)
% Mobility diameter of every scan by each check on its grid. brief leaves...
    % ...out the population test, the profile check and the interval...
    % ...bootstrap, for the sensitivity cases. family_ranking_resolved says...
    % ...whether the evidence of every family of every scan behind the...
    % ...pooled family of the full-kernel check was integrated to its...
    % ...tolerance
values = struct('family_ranking_resolved', false);
selected = {};
if any(strcmp(names, 'full_kernel_1d'))
    try
        [values.full_kernel_1d, selected, values.family_ranking_resolved] = ...
            full_kernel(scans, grids, impactors, cfg, bayes, model);
    catch err
        % A nonnegative solve that stops short of its optimality tolerance...
            % ...is reported with its reason, every other error stops the run
        if ~strcmp(err.identifier, 'sootMosaic:LSQ:Optimality'), rethrow(err); end
        values.full_kernel_1d = arrayfun(@(x) scan_value(x.scan_key, NaN, NaN, ...
            ['not evaluated, ' err.identifier]), scans(:));
    end
end
if any(strcmp(names, 'peak_fit_1d'))
    values.peak_fit_1d = peak_fits(scans, grids, impactors, selected, cfg, ...
        brief);
end
end

function [values, selected, ranked] = full_kernel(scans, grids, impactors, ...
        cfg, bayes, model)
% Count median of the full-kernel inversion of every scan. The analysis...
    % ...rows and the two-pass weights are those of the 2D stage, and the...
    % ...prior family is pooled over the scans of the sweep. ranked says...
    % ...whether the evidence of every family at every scan of the second...
    % ...pass, which ranks the families, was integrated to its tolerance
n = numel(scans);
a = cell(n, 1);
b = cell(n, 1);
bins = cell(n, 1);
parts = repmat(struct('sample_volume_cm3', [], 'groups', []), n, 1);
group = support_group(scans);
for j = 1:n
    o = scans(j).observation;
    % Scans of one support group have the same 1D kernel
    same = find(group(1:j-1) == group(j), 1);
    if isempty(same)
        bins{j} = INV.KERNEL_1D(grids{j}, o, scans(j).config, impactors{j});
    else
        bins{j} = bins{same};
    end
    count = numel(o.values);
    starts = 1:cfg.tandem.row_group_bins:count;
    groups = arrayfun(@(s) (s:min(count, s+cfg.tandem.row_group_bins-1))', ...
        starts(:), 'UniformOutput', false);
    rows = repelem((1:numel(groups))', cellfun(@numel, groups));
    selector = sparse(rows, vertcat(groups{:}), 1, numel(groups), count);
    a{j} = full(selector*bins{j});
    b{j} = full(selector*o.values(:));
    parts(j) = struct('sample_volume_cm3', o.sample_volume_cm3(:), ...
        'groups', {groups});
end
% First pass with the counts as variance, floored (counts)
sd = cellfun(@(v) sqrt(max(v, cfg.variance.floor_counts)), b, ...
    'UniformOutput', false);
first = INV.BAYESF(whitened(a, sd), whitened(b, sd), grids, bayes);
% Second pass with the variance of the fitted counts of every bin
fitted = cell(n, 1);
for j = 1:n
    fitted{j} = bins{j}*first.selected_1{j}.map_cm3_inv;
end
[variance, rows] = scan_variance(parts, fitted, model, cfg);
sd = mat2cell(sqrt(variance), rows, 1);
second = INV.BAYESF(whitened(a, sd), whitened(b, sd), grids, bayes);
selected = second.selected_1;
ranked = second.pooled_resolved_1;
values = repmat(scan_value(), n, 1);
for j = 1:n
    one = selected{j};
    edges = log10(grids{j}.nodes{1}(:));
    covariance = (one.covariance_cm6_inv+one.covariance_cm6_inv')/2;
    [center, pushed] = INV.DELTA_PROP(one.map_cm3_inv(:), covariance, ...
        @(x, mask) count_median(x, edges), true(grids{j}.Ne, 1));
    sd = sqrt(max(pushed, 0));
    source = 'delta propagation at the selected lambda';
    % The median lies inside the grid, so its standard deviation cannot...
        % ...exceed half the extent of the grid. A linearized value above...
        % ...that bound, as a nearly empty median cell gives, is not used
    if sd > (edges(end)-edges(1))/2
        sd = NaN;
        source = 'unresolved, linearized interval wider than the grid';
    end
    values(j) = scan_value(scans(j).scan_key, center, sd, source);
    [values(j).number_cm3, values(j).var_ln_dm] = ...
        count_moments(one.map_cm3_inv(:), edges);
    values(j).moment_covariance = inverted_covariance(one.map_cm3_inv(:), ...
        covariance, edges, sd);
    values(j).moment_source = 'posterior covariance at the selected lambda';
    values(j).family = second.selected_family_1;
    values(j).lambda_cm3 = one.lambda_cm3;
    values(j).lambda_resolved = one.resolved_1;
end
end

function w = whitened(values, sd)
% Rows of every scan divided by their standard deviations
w = cellfun(@(v, s) v./s, values, sd, 'UniformOutput', false);
end

function [value, jacobian] = count_median(x, edges)
% log10 of the count median of a cellwise distribution and its derivative...
    % ...in the cell densities, with the density constant in log10(d)...
    % ...within each cell
w = diff(edges);
cumulative = [0; cumsum(x(:).*w)];
half = cumulative(end)/2;
if half <= 0
    fail('EmptyInversion', 'The inverted distribution holds no number.');
end
k = find(cumulative >= half, 1)-1;
value = edges(k)+(half-cumulative(k))/x(k);
jacobian = (0.5*w-w.*((1:numel(w))' < k))'/x(k);
jacobian(k) = 0.5*w(k)/x(k)-(half-cumulative(k))/x(k)^2;
end

function [number, variance] = count_moments(x, edges)
% Number of a cellwise distribution (cm^-3) and a width of ln(d) of its...
    % ...particles, with the density constant in log10(d) within each...
    % ...cell. The width is the square of half the distance between the...
    % ...quantiles that lie one standard deviation either side of the...
    % ...median of a normal distribution, a normal-equivalent variance...
    % ...that the tails of a regularized solution do not reach
cumulative = [0; cumsum(x(:).*diff(edges))];
number = cumulative(end);
level = number*[0.158655253931457; 0.841344746068543];
quantile = zeros(2, 1);
for i = 1:2
    k = find(cumulative >= level(i), 1)-1;
    quantile(i) = edges(k)+(level(i)-cumulative(k))/x(k);
end
variance = (log(10)*diff(quantile)/2)^2;
end

function c = inverted_covariance(x, covariance, edges, sd)
% Covariance of log10 of the count median, ln number and the peak width...
    % ...of an inverted distribution, by central differences in its cells...
    % ...(one-sided at an empty cell), with the variance of the median set...
    % ...to sd^2. An unresolved median has none
c = NaN(3);
if ~isfinite(sd), return; end
n = numel(x);
j = zeros(3, n);
h = 1e-6*max(x);
for i = 1:n
    up = x;
    up(i) = up(i)+h;
    down = x;
    down(i) = max(down(i)-h, 0);
    j(:, i) = (moments(up, edges)-moments(down, edges))/(up(i)-down(i));
end
c = rescaled(j*covariance*j', sd);
end

function v = moments(x, edges)
% log10 of the count median, ln number and peak width of a distribution
[number, width] = count_moments(x, edges);
v = [count_median(x, edges); log(number); width];
end

function c = rescaled(c, sd)
% Symmetric covariance of three moments with the variance of the first...
    % ...set to sd^2 and its covariances scaled with it. A covariance that...
    % ...is not finite or has no positive variance of the first stays not...
    % ...a number
c = (c+c')/2;
if all(isfinite(c(:))) && c(1, 1) > 0 && isfinite(sd)
    scale = [sd/sqrt(c(1, 1)); 1; 1];
    c = c.*(scale*scale');
else
    c = NaN(3);
end
end

function values = peak_fits(scans, grids, impactors, selected, cfg, brief)
% CMD of the one-population fit of every scan with the standard deviation...
    % ...of its logarithm. The Fisher interval stands when the profile...
    % ...check confirms it. Otherwise, the low-count case, the interval...
    % ...bootstrap of PEAK_FIT gives it, or the scan stays unresolved
z = 1.95996398454005;
n = numel(scans);
values = repmat(scan_value(), n, 1);
for j = 1:n
    % Instrument state of the scan, fit settings and seed of the procedure
    c = scans(j).config;
    c.peak_fit = cfg.peak_fit;
    c.rng_seed = cfg.rng_seed;
    c.uncertainty.draws_min = cfg.uncertainty.draws_min;
    c.uncertainty.interval_mc_rel_tol = cfg.uncertainty.interval_mc_rel_tol;
    o = scans(j).observation;
    opt = struct('kernel_draw', struct(), 'bootstrap_max_count', 0);
    if brief
        c.peak_fit.max_populations = 1;
        opt.profile_check_1 = false;
    elseif ~isempty(selected)
        % The inversion of the same counts as the check of the fitted CMD
        opt.evidence_inversion = selected{j};
    end
    try
        fit = INV.PEAK_FIT(o, grids{j}, c, impactors{j}, opt);
    catch err
        % A fit that does not converge is reported and leaves its step
        if ~strcmp(err.identifier, 'sootMosaic:PEAK_FIT:Convergence')
            rethrow(err);
        end
        values(j) = scan_value(scans(j).scan_key, NaN, NaN, 'not converged');
        continue
    end
    one = fit.one_population;
    sd = NaN;
    source = 'unresolved';
    resampled = [];
    if one.information_resolved_1
        sd = sqrt(one.covariance(2, 2));
        source = 'Fisher information';
    end
    confirmed = one.information_resolved_1 && ...
        fit.profile.agreement_checked_1 && ~fit.profile.disagreement_1;
    % A fit at its width guard or at an end of the grid has no interval,...
        % ...and its replicates would stop there as well
    bounded = one.width_bound_1 || one.parameter_edge_1;
    if bounded
        sd = NaN;
        source = 'unresolved, fit at its width guard or at the grid end';
    elseif ~brief && ~confirmed
        sd = NaN;
        source = 'unresolved, the interval bootstrap did not settle';
        c.peak_fit.max_populations = 1;
        again = INV.PEAK_FIT(o, grids{j}, c, impactors{j}, struct( ...
            'kernel_draw', struct(), 'profile_check_1', false));
        if again.bootstrap.resolved_1
            sd = diff(log(again.bootstrap.interval(2, :)))/(2*z);
            source = 'interval bootstrap';
            resampled = again.bootstrap;
        end
    end
    values(j) = scan_value(scans(j).scan_key, log10(fit.CMD_nm), ...
        sd/log(10), source);
    values(j).gsd = fit.GSD_1;
    values(j).number_cm3 = one.N_cm3_inv;
    values(j).var_ln_dm = log(fit.GSD_1)^2;
    [values(j).moment_covariance, values(j).moment_source] = ...
        fit_moments(one, fit.GSD_1, sd/log(10), resampled);
    values(j).second_population = fit.second_population_detected_1;
    values(j).population_test_resolved = fit.population_test.resolved_1;
    values(j).profile_confirmed = confirmed;
    values(j).inversion_check = fit.inversion_check;
end
end

function v = scan_value(key, center, sd, source)
% Value of one scan, log10 of its mobility diameter (nm) with its standard...
    % ...deviation and the source of that deviation, the number (cm^-3)...
    % ...and variance of ln(d) of its classified particles, and the...
    % ...covariance of these three
if nargin < 1
    key = '';
    center = NaN;
    sd = NaN;
    source = '';
end
v = struct('scan_key', key, 'log10_dm', center, 'sd_log10_dm', sd, ...
    'sd_source', source, 'gsd', NaN, 'number_cm3', NaN, ...
    'var_ln_dm', NaN, 'moment_covariance', NaN(3), 'moment_source', '', ...
    'second_population', false, ...
    'population_test_resolved', false, 'profile_confirmed', false, ...
    'inversion_check', [], 'family', '', 'lambda_cm3', NaN, ...
    'lambda_resolved', false);
end

% ---------------------------------------------------------------------- %
% Setpoint steps and the fit

function p = step_points(scans, values, cfg)
% One point per setpoint step from the resolved values of its scans. Two...
    % ...or more scans are averaged by GROUP_AVG, and the variance of...
    % ...log10 dm is the larger of the repeat term and the mean fit...
    % ...variance over the scan count. A step of one scan keeps its fit...
    % ...variance. The classified number is the geometric mean over the...
    % ...scans and the peak variance their mean, and the AAC band of the...
    % ...step is taken at the diameter of the point, with its change and...
    % ...that of the slopes per unit of log10 dm. The covariance of the...
    % ...three moments of a step is that of the mean of its scans taken...
    % ...as independent, with the variance of log10 dm set to the one...
    % ...above. The repeat covariance of all three is not estimated
[~, first] = unique({scans.step_key}, 'stable');
[~, order] = sort([scans(first).step_order]);
steps = {scans(first(order)).step_key};
m = numel(steps);
p = struct('step_key', {steps(:)}, 'step_order', zeros(m, 1), ...
    'setpoint_nm', zeros(m, 1), 'n_scans', zeros(m, 1), ...
    'dm_nm', NaN(m, 1), 'log10_rho', NaN(m, 1), 'log10_rho_raw', NaN(m, 1), ...
    'slope', NaN(m, 1), 'slope_raw', NaN(m, 1), ...
    'slope_change', zeros(m, 1), 'slope_raw_change', zeros(m, 1), ...
    'var_log10_dm', NaN(m, 1), ...
    'sd_repeat_log10_dm', NaN(m, 1), 'sd_fit_log10_dm', NaN(m, 1), ...
    'dm_interval_nm', NaN(m, 2), 'number_cm3', NaN(m, 1), ...
    'var_ln_dm', NaN(m, 1), 'band_offset', NaN(m, 1), ...
    'band_area', NaN(m, 1), 'band_offset_change', zeros(m, 1), ...
    'band_area_change', zeros(m, 1), 'time_s', NaN(m, 1), ...
    'moment_covariance', {repmat({NaN(3)}, m, 1)}, ...
    'second_population', false(m, 1), ...
    'use', false(m, 1), 'reason', {repmat({''}, m, 1)});
for i = 1:m
    ids = find(strcmp({scans.step_key}, steps{i}));
    p.step_order(i) = scans(ids(1)).step_order;
    p.setpoint_nm(i) = scans(ids(1)).setpoint_nm;
    % A scan without a value or without a resolved interval leaves its step
    ids = ids(isfinite([values(ids).log10_dm]) & ...
        isfinite([values(ids).sd_log10_dm]));
    n = numel(ids);
    p.n_scans(i) = n;
    if n == 0
        p.reason{i} = 'no scan with a resolved value';
        continue
    end
    x = [values(ids).log10_dm]';
    sd = [values(ids).sd_log10_dm]';
    y = zeros(n, 1);
    slope = zeros(n, 2);
    raw = zeros(n, 1);
    change = zeros(n, 2);
    for j = 1:n
        [y(j), slope(j, :), raw(j), change(j, :)] = ...
            density_log10(x(j), scans(ids(j)), cfg);
    end
    center = [x, y, raw];
    p.sd_fit_log10_dm(i) = sqrt(mean(sd.^2)/n);
    z = 1.95996398454005;
    interval = x+z*sd*[-1, 1];
    if n >= 2
        group = INV.GROUP_AVG(center, cfg);
        center = group.mean;
        p.sd_repeat_log10_dm(i) = group.independent.u(1);
        % Each side of the interval in log10 dm reaches the larger of the...
            % ...repeat interval and z times the fit SD of the mean, the...
            % ...rule of the variance below, so a repeat that agrees by...
            % ...chance never shrinks it to a point
        fit_half = z*p.sd_fit_log10_dm(i);
        interval = center(1)+[-max(center(1)-group.lower(1), fit_half), ...
            max(group.upper(1)-center(1), fit_half)];
    end
    p.dm_nm(i) = 10^center(1);
    p.log10_rho(i) = center(2);
    p.log10_rho_raw(i) = center(3);
    p.slope(i) = mean(slope(:, 1));
    p.slope_raw(i) = mean(slope(:, 2));
    p.slope_change(i) = mean(change(:, 1));
    p.slope_raw_change(i) = mean(change(:, 2));
    p.var_log10_dm(i) = max([p.sd_repeat_log10_dm(i), p.sd_fit_log10_dm(i)])^2;
    p.dm_interval_nm(i, :) = 10.^interval;
    p.number_cm3(i) = exp(mean(log([values(ids).number_cm3])));
    p.var_ln_dm(i) = mean([values(ids).var_ln_dm]);
    [p.band_offset(i), p.band_area(i)] = aac_band(scans(ids(1)), p.dm_nm(i));
    % Change of the band with the diameter, over 0.01 decades either side
    wide = 1e-2;
    [above, larger] = aac_band(scans(ids(1)), p.dm_nm(i)*10^wide);
    [below, smaller] = aac_band(scans(ids(1)), p.dm_nm(i)*10^-wide);
    p.band_offset_change(i) = (above-below)/(2*wide);
    p.band_area_change(i) = log(larger/smaller)/(2*wide);
    if isfield(scans, 'time_s'), p.time_s(i) = mean([scans(ids).time_s]); end
    shared = zeros(3);
    for j = 1:n
        shared = shared+values(ids(j)).moment_covariance/n^2;
    end
    if p.var_log10_dm(i) > 0
        p.moment_covariance{i} = rescaled(shared, sqrt(p.var_log10_dm(i)));
    end
    p.second_population(i) = any([values(ids).second_population]);
    p.use(i) = isfinite(p.var_log10_dm(i)) && p.var_log10_dm(i) > 0;
    if ~p.use(i), p.reason{i} = 'no positive variance'; end
end
end

function [y, slope, raw, change] = density_log10(log10_dm, scan, cfg)
% log10 of the density of a scan at its AAC setpoint and a mobility...
    % ...diameter after k(dm), its slope in log10 dm by a central...
    % ...difference after and before k(dm), the value before k(dm), and...
    % ...the change of the two slopes per unit of log10 dm by a second...
    % ...difference over 0.01 decades either side
s = scan.config.si.scan;
h = 1e-4;
wide = 1e-2;
dm = 10.^(log10_dm+[-wide, -h, 0, h, wide])*1e-9;
rho = log10(INV.RHO_EFF(scan.setpoint_nm*1e-9, dm, s.aac_temperature_deg_c, ...
    s.aac_pressure_kpa, scan.config));
v = rho-log10(INV.CALIB_K(dm, cfg));
y = v(3);
slope = [v(4)-v(2), rho(4)-rho(2)]/(2*h);
raw = rho(3);
change = [v(5)-2*v(3)+v(1), rho(5)-2*rho(3)+rho(1)]/wide^2;
end

function [offset, area] = aac_band(scan, dm_nm)
% Area of the AAC transfer function of a scan in ln(tau) and the offset of...
    % ...its mean from the setpoint time, by quadrature over a factor of...
    % ...five on either side. A band that reaches an end of that range...
    % ...has no moments
da = scan.setpoint_nm*1e-9;
dm = dm_nm*1e-9;
[~, info] = INV.TFER_AAC(1, da, dm, scan.config, scan.step_key);
x = linspace(-log(5), log(5), 8001)';
omega = INV.TFER_AAC(info.tau_set_s*exp(x), da, dm, scan.config, scan.step_key);
area = trapz(x, omega);
offset = NaN;
if area > 0 && max(omega([1, end])) <= 1e-6*max(omega)
    offset = trapz(x, omega.*x)/area;
else
    area = NaN;
end
end

function a = agreement_with(res, relation, cfg)
% Difference of the used points from the primary relation at their own...
    % ...diameters and of the fitted parameters. The variance of a point...
    % ...difference comes from the covariance of the moved density and...
    % ...diameter of the point, with the uncertainty of its shift in it....
    % ...Of k(dm) the difference of the loading of the check and of the...
    % ...primary fit stays, at a point and for the parameters. At a point...
    % ...the loading of the check moves both coordinates through the...
    % ...shift, its density part less b times its diameter part. The SD adds...
    % ...the variances of the two estimates as if they were independent....
    % ...They share the counts, and their covariance is not estimated
a = struct('flag', false, 'status', 'no fit of the check or the primary variant');
if isempty(res.fit) || any(~isfinite(relation.theta)) || ...
        any(~isfinite(relation.covariance(:)))
    return
end
use = res.use;
x = log10(res.dm_nm(use)/cfg.tandem.power_law.reference_dm_nm);
b = relation.theta(2)-3;
g = [ones(numel(x), 1), x];
difference = res.log10_rho(use)-(relation.theta(1)+b*x);
count = numel(x);
across = [eye(count), -b*eye(count)];
apart = zeros(count, 1);
if isfield(relation, 'k_loading')
    apart = across*res.moved_k_loading-g*relation.k_loading(:);
end
variance = diag(across*res.moved_covariance*across')+ ...
    sum((g*relation.covariance).*g, 2)+apart.^2;
a = INV.DIAGNOSE('variant_agreement', struct('difference', difference, ...
    'sd', sqrt(variance)), cfg);
a.dm_nm = res.dm_nm(use);
a.difference = difference;
a.sd = sqrt(variance);
a.parameter_names = {'log10_rho_ref'; 'Dm'};
a.parameter_difference = res.fit.theta-relation.theta;
loading = res.fit.k_loading;
if isfield(relation, 'k_loading'), loading = loading-relation.k_loading(:); end
a.parameter_difference_sd = sqrt(diag(res.fit.within_covariance+ ...
    res.fit.shift_covariance+relation.covariance+loading*loading'));
a.reference_variant = relation.variant;
a.sd_rule = 'variances added as if independent, covariance not estimated';
end

function rows = bound_rows(res, cases, name, scans, cfg)
% Fit of the used points with the impactor cut mapped by each density...
    % ...bound, against the fit with the primary relation on the same...
    % ...points with the same covariance
rows = struct('name', {}, 'theta', {}, 'delta', {}, 'delta_sd', {}, ...
    'status', {});
for c = 1:numel(cases)
    theta = NaN(2, 1);
    delta = NaN(2, 1);
    ratio = NaN(2, 1);
    status = 'not evaluated, no fit of the check';
    if ~isempty(res.fit)
        % The scans of the nominal case, each with the value of this case
        v = cases(c).values.(name);
        kept = isfinite([res.scans.log10_dm]) & isfinite([res.scans.sd_log10_dm]);
        for j = 1:numel(v)
            v(j).sd_log10_dm = res.scans(j).sd_log10_dm;
        end
        p = step_points(scans, v, cfg);
        p.use = res.use;
        missing = find(kept & ~isfinite([v.log10_dm]), 1);
        if ~isempty(missing)
            % The reason of the first scan without a value in this case
            status = regexprep(v(missing).sd_source, '^(?!not evaluated)', ...
                'not evaluated, ');
        else
            fit = setpoint_fit(p, cfg, res);
            theta = fit.fit.theta;
            delta = theta-res.fit.theta;
            ratio = delta./sqrt(diag(res.fit.covariance));
            status = 'evaluated';
        end
    end
    rows(end+1) = struct('name', cases(c).name, 'theta', theta, ...
        'delta', delta, 'delta_sd', ratio, 'status', status); %#ok<AGROW>
end
end

function [status, reasons] = check_status(res, name, cfg)
% Status of a check with its reasons. The outer kernel draws are never...
    % ...part of a check, so its uncertainty is always named incomplete....
    % ...What the setpoint shift assumed or could not test is named too,...
    % ...and so is a lambda evidence not integrated to its tolerance, at a...
    % ...scan or in the ranking of the families
reasons = {'no outer kernel draws'};
lost = sum(arrayfun(@(v) ~isfinite(v.log10_dm) || ...
    ~isfinite(v.sd_log10_dm), res.scans));
if lost > 0
    reasons{end+1} = sprintf('%d scans without a resolved value', lost);
end
if any(~res.use)
    reasons{end+1} = sprintf('%d setpoint steps without a usable point', ...
        nnz(~res.use));
end
reasons = [reasons, reshape(res.shift_reasons, 1, [])];
valued = arrayfun(@(v) isfinite(v.log10_dm) && isfinite(v.sd_log10_dm), ...
    res.scans);
if any(res.second_population)
    reasons{end+1} = sprintf(['a second population was detected at %d ' ...
        'setpoint steps, the setpoint shift assumes one'], ...
        nnz(res.second_population));
end
unknown = nnz(valued(:) & arrayfun(@(v) any(~isfinite( ...
    v.moment_covariance(:))), res.scans(:)));
if unknown > 0
    reasons{end+1} = sprintf(['the joint covariance of diameter, number ' ...
        'and width is not known at %d scans'], unknown);
end
if strcmp(name, 'peak_fit_1d')
    untested = nnz(valued(:) & ~[res.scans.population_test_resolved]');
    if cfg.peak_fit.max_populations < 2
        reasons{end+1} = 'one population assumed, no population test';
    elseif untested > 0
        reasons{end+1} = sprintf(['the population test was not resolved ' ...
            'at %d scans'], untested);
    end
else
    loose = nnz(valued(:) & ~[res.scans.lambda_resolved]');
    if loose > 0
        reasons{end+1} = sprintf('lambda was not resolved at %d scans', loose);
    end
    if ~res.family_ranking_resolved
        reasons{end+1} = 'the ranking of the prior families was not resolved';
    end
    if loose > 0 || ~res.family_ranking_resolved
        reasons{end+1} = 'the lambda evidence integration is unresolved';
    end
end
if isempty(res.fit), reasons{end+1} = res.fit_reason; end
status = ['incomplete, ' strjoin(reasons, '; ')];
end

function fail(reason, message)
error(['sootMosaic:main_inv_tandem:' reason], '%s', message);
end
