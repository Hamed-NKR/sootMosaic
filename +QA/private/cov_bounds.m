function rows = cov_bounds()
% "cov_bounds" defines the above-window, nuisance and grouped-row check rows.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     rows: Five rows built with cov_lib().row. above_window_bounds scores...
%         ...the one-sided upper bounds of the number and mass fractions...
%         ...above the window top, above_window_parametric the parametric...
%         ...statistics of one population across the top, population_...
%         ...rejection the latent-population test, nuisance_population the...
%         ...bounded small-size population and row_grouping the inversion...
%         ...from grouped acquisition bins
% ----------------------------------------------------------------------- %
% Method: Sipkens et al. (2020, part I, Eqs. 23 and 28; part II, Eqs. 26 and...
%     ...30-34) for the inversion and delta propagation; Kiasadegh et al....
%     ...(2026, Sec. 3.3, Eqs. 25-31) for the latent lognormal population;...
%     ...Wilson (1927) for the coverage counts in the driver; Nelder and...
%     ...Mead (1965) for the nuisance fit, with the covariance of the free...
%     ...parameters from the numerical Hessian of the Poisson deviance....
%     ...Scan windows and flows follow the 3082 manual, Table 2-10.
% Reimplementation from the published methods. Synthetic values only. The...
%     ...nuisance population is fitted here because PEAK_FIT refuses the...
%     ...nuisance options. Its covariance enters through the joint Hessian...
%     ...of all six parameters, and the nuisance parameters at a bound carry...
%     ...the variance of their unconstrained scale only.

lib = cov_lib();
rows = [bounds_row(lib), parametric_row(lib), rejection_row(lib), ...
    nuisance_row(lib), grouping_row(lib)];
end

% ---------------------------------------------------------------------- %
function r = bounds_row(lib)
% Row of the upper bounds above the window top. The function ln is a...
%     ...lognormal dN/dlog10(d) of count n, median cmd and GSD gsd
ln = @(d, n, cmd, gsd) n/(sqrt(2*pi)*log10(gsd))* ...
    exp(-(log10(d)-log10(cmd)).^2/(2*log10(gsd)^2));
% Band-pass shape from two steep edges, used for the flat tail (-)
smooth = @(d, a, b) 1./(1+(a./d).^12)./(1+(d./b).^12);
% Height of a unit lognormal of GSD 1.6 in log10 units (-)
peak = 1/(sqrt(2*pi)*log10(1.6));
% Phantoms as key, name and number distribution over diameter (nm)
phantoms = {
    'broad_single_mode', 'Broad single mode at 250 nm', @(d) ln(d, 1, 250, 2.0)
    'mode_near_top', 'Single mode near the window top', @(d) ln(d, 1, 600, 1.6)
    'soot_plus_large_mode', 'Soot with 3 percent in a large mode', ...
        @(d) ln(d, 0.97, 150, 1.7)+ln(d, 0.03, 1000, 1.5)
    % Phantoms with a cut-off, a flat tail and modes above the top
    'cutoff_above_1000nm', 'Mode cut off sharply above 1000 nm', ...
        @(d) ln(d, 1, 400, 1.8)./(1+(d/1000).^30)
    'flat_tail_to_3um', 'Soot with a flat tail to 3 um', ...
        @(d) ln(d, 1, 150, 1.6)+0.01*peak*smooth(d, 300, 3000)
    'narrow_mode_above_top', 'Narrow mode just above the window top', ...
        @(d) ln(d, 0.95, 180, 1.7)+ln(d, 0.05, 1100, 1.25)
    'two_modes_across_top', 'Two modes, one across the top', ...
        @(d) ln(d, 0.7, 250, 1.5)+ln(d, 0.3, 700, 1.4)};
% Two windows with their sheath flows (L/min) and inversion grids (nm)
windows = struct('key', {'whole_distribution', 'tandem_window'}, ...
    'window_nm', {[17, 800], [90, 600]}, ...
    'sheath_lpm', {2.5, 4.5}, 'grid_nm', {[10, 11000], [60, 7100]});
% Counts of the scenarios (counts)
counts = [1e3, 5e4, 1e6];
cases = struct('key', {}, 'name', {}, 'statistics', {}, 'prepare', {}, ...
    'run', {}, 'withholding', {});
% One case per window, phantom and count
for w = 1:numel(windows)
    for p = 1:size(phantoms, 1)
        for c = 1:numel(counts)
            % Scenario of the case
            spec = struct('window_nm', windows(w).window_nm, ...
                'sheath_lpm', windows(w).sheath_lpm, ...
                'grid_nm', windows(w).grid_nm, 'cells_per_decade', 32, ...
                'count', counts(c), 'shape', phantoms{p, 3});
            % Key and name of the case
            key = sprintf('%s_%s_%g', phantoms{p, 1}, windows(w).key, ...
                counts(c));
            name = sprintf('%s, %s, %g counts', phantoms{p, 2}, ...
                strrep(windows(w).key, '_', ' '), counts(c));
            % Case with the number and mass fractions above the top, FN and FM
            cases(end+1) = lib.case(key, name, {'FN', 'FM'}, ...
                @(lv) bound_state(lib, spec, lv), ...
                @(sc, seed, lv) bound_draw(lib, sc, seed, lv)); %#ok<AGROW>
        end
    end
end
% Row of the one-sided bounds
r = lib.row('above_window_bounds', ...
    'Coverage of the upper bounds above the window top', 'standalone', ...
    'bound');
r.cases = cases;
end

function sc = bound_state(lib, spec, lv)
% Scenario with the cell masses and the true tail fractions
sc = lib.prepare(spec, lv);
sc.mass_kg = cell_mass(sc.grid);
sc.truth_tail = tail_truth(sc, spec.window_nm);
sc = lib.limit(sc, lv);
end

function [h, info] = bound_draw(lib, sc, seed, ~)
% One draw. A hit is an upper bound that covers the true tail fraction
o = lib.draw(sc, seed);
r = lib.invert(sc, o);
% Moments with the mass of each cell, for the mass fraction
m = INV.MOMENTS(sc.grid, r.selected.map_cm3_inv, ...
    r.selected.covariance_cm6_inv, sc.window_nm, sc.cfg, ...
    struct('mass_kg', sc.mass_kg));
% Hits of the number and mass fraction bounds
h = [bound_hit(m.FN, sc.truth_tail(1)), bound_hit(m.FM, sc.truth_tail(2))];
% Draws without a bound are reported in the information
info = struct('no_bound', [strcmp(m.FN.status, 'no bound'), ...
    strcmp(m.FM.status, 'no bound')], 'upper', [m.FN.upper_1, m.FM.upper_1], ...
    'truth', sc.truth_tail);
end

function h = bound_hit(b, truth)
% A missing bound is not a miss, its share is reported in info
if strcmp(b.status, 'no bound')
    h = 1;
elseif isfinite(b.upper_1)
    h = double(b.upper_1 >= truth);
else
    h = NaN;
end
end

function m = cell_mass(g)
% Unit-density sphere mass (kg) at the geometric centre of each cell
m = pi/6*1000*(g.elements(:)*1e-9).^3;
end

function t = tail_truth(sc, window)
% True number and mass fractions between the window top and the report cap...
%     ...against the band from the window start, on the fine grid
% Cell edges (log10 of nm)
edges = log10(sc.fine.nodes{1}(:));
% Report cap on the diameter (nm)
cap = min(sc.cfg.report.d_cap_nm, sc.fine.nodes{1}(end));
% Overlap of each cell with the band from a to b, in log10 units
band = @(a, b) max(0, min(edges(2:end), log10(b))- ...
    max(edges(1:end-1), log10(a)));
% Phantom and the mass of each cell
x = sc.x_fine(:);
mass = cell_mass(sc.fine);
% Fractions above the window top against the band from the window start
upper = band(window(2), cap);
whole = band(window(1), cap);
t = [(upper'*x)/(whole'*x), ((upper.*mass)'*x)/((whole.*mass)'*x)];
end

% ---------------------------------------------------------------------- %
function r = parametric_row(lib)
% Row of the parametric statistics of one population across the window top
cases = struct('key', {}, 'name', {}, 'statistics', {}, 'prepare', {}, ...
    'run', {}, 'withholding', {});
% Three counts of the scenarios (counts)
for count = [1e3, 5e4, 1e6]
    % One lognormal of median 600 nm and GSD 1.6, fitted with one population
    spec = struct('window_nm', [17, 800], 'sheath_lpm', 2.5, ...
        'grid_nm', [10, 11000], 'cells_per_decade', 32, 'count', count, ...
        'shape', [1, 600, 1.6], 'max_populations', 1);
    % One case per count
    cases(end+1) = lib.case(sprintf('one_population_across_top_%g', count), ...
        sprintf('One population across the top, %g counts', count), ...
        {'CMD', 'GSD', 'FN'}, @(lv) bound_state(lib, spec, lv), ...
        @(sc, seed, lv) parametric_draw(lib, sc, seed, lv)); %#ok<AGROW>
end
% Row of the parametric statistics
r = lib.row('above_window_parametric', ...
    'Coverage of the parametric statistics of one population across the top', ...
    'standalone', 'interval');
r.cases = cases;
end

function [h, info] = parametric_draw(lib, sc, seed, ~)
% One draw. The hits cover the median, the GSD and the number fraction above...
%     ...the top
o = lib.draw(sc, seed);
% Peak fit of the drawn counts
pf = fit_peak(lib, sc, o);
% True median and GSD of the phantom
truth = sc.spec.shape;
h = [lib.cover(pf.interval(2, :), truth(2)), ...
    lib.cover(pf.interval(3, :), truth(3)), ...
    lib.cover(pf.FN.interval_1, sc.truth_tail(1))];
% Fitted values reported with the draw
info = struct('CMD_nm', pf.CMD_nm, 'GSD_1', pf.GSD_1, ...
    'FN', pf.FN.value_1);
end

function pf = fit_peak(lib, sc, o)
% Inversion and peak fit of one scan with the kernel draw of the scenario
r = lib.invert(sc, o);
% Peak fit without bootstrap or profile check, using the evidence inversion
opt = struct('kernel_draw', sc.kernel_draw, 'bootstrap_max_count', 0, ...
    'profile_check_1', false, 'evidence_inversion', r.selected);
pf = INV.PEAK_FIT(o, sc.grid, sc.cfg, sc.impactor, opt);
end

% ---------------------------------------------------------------------- %
function r = rejection_row(lib)
% Row of the latent-population test, a rule row
r = lib.row('population_rejection', ...
    'Latent-population test rejects a one-population model of soot with a large mode', ...
    'standalone', 'rule');
r.run = @(lv) rejection_run(lib, lv);
end

function out = rejection_run(lib, lv)
% Rejection rate of the population test for two populations and its false...
%     ...rejection rate for one
release = 200;
% Draws scaled by the level fraction, at least 2, and limited at reduced levels
n = lib.rule_draws(max(2, ceil(release*lv.fraction)), lv);
% Soot with 3 percent in a large mode against one population of soot
base = struct('window_nm', [17, 800], 'sheath_lpm', 2.5, ...
    'grid_nm', [10, 11000], 'cells_per_decade', 32, 'count', 1e6, ...
    'max_populations', 2);
spec_two = base;
spec_two.shape = [0.97, 150, 1.7; 0.03, 1000, 1.5];
spec_one = base;
spec_one.shape = [1, 150, 1.7];
% Counts of resolved rejections and of resolved tests for each specification
rejected = zeros(1, 2);
resolved = zeros(1, 2);
specs = {spec_two, spec_one};
% Each specification is prepared once and drawn repeatedly
for k = 1:2
    sc = lib.prepare(specs{k}, lv);
    for d = 1:n
        % Seed from the specification and the draw number
        o = lib.draw(sc, lib.seed(sprintf('population_rejection_%d', k), d, 1));
        pf = fit_peak(lib, sc, o);
        t = pf.population_test;
        resolved(k) = resolved(k)+double(t.resolved_1);
        rejected(k) = rejected(k)+double(t.resolved_1 && t.rejected_1);
    end
end
% Rates over the draws (-)
rate = rejected/n;
% Summary of the rates and the resolved shares
summary = struct('rejection_rate_two_populations', rate(1), ...
    'false_rejection_rate_one_population', rate(2), ...
    'resolved_two_populations', resolved(1)/n, ...
    'resolved_one_population', resolved(2)/n, 'draws', n);
% Detection of the two populations at least 0.90, judged only when every...
%     ...test resolved. The false rejection of one population is reported
scenes = struct('key', {'two_populations', 'one_population'}, ...
    'kind', {'detect', 'false'}, 'required', {true, false}, ...
    'rejected', num2cell(rejected), 'unresolved', num2cell(n-resolved), ...
    'draws', {n, n});
decision = lib.population_decision(scenes);
out = struct('pass', decision.pass, 'incomplete', decision.incomplete, ...
    'incomplete_reason', decision.incomplete_reason, 'draws', n, ...
    'release_draws', release, 'summary', summary);
end

% ---------------------------------------------------------------------- %
function r = nuisance_row(lib)
% Row of the bounded small-size population with its phantoms
base = struct('window_nm', [14.5, 700], 'sheath_lpm', 2.5, ...
    'grid_nm', [5, 3000], 'cells_per_decade', 32, 'count', 1e5);
% The window starts above the medians of the 10, 12 and 14 nm features,...
%     ...which lie below it, and below the 16 nm feature at the nuisance...
%     ...bound, which lies inside it
start = base.window_nm(1);
if ~(all([10, 12, 14] < start) && start < 16)
    error('sootMosaic:QA:CoverageFixture', ...
        'The nuisance window start breaks the order of the features.');
end
% Cases as key, name, feature (share, median, GSD), burst share and extra...
    % ...soot mode
defs = {
    'no_feature', 'No small-size feature', [], 0, []
    'feature_1_percent_inside_bounds', 'Feature of 1 percent inside the bounds', [0.01, 10, 1.4], 0, []
    'feature_4_percent_inside_bounds', 'Feature of 4 percent inside the bounds', [0.04, 10, 1.4], 0, []
    'feature_at_bounds', 'Feature at the nuisance bounds', [0.02, 16, 1.8], 0, []
    'feature_broader_than_bounds', 'Feature broader than the bounds', [0.02, 14, 2.4], 0, []
    'time_burst', 'Burst in time added after classification', [], 0.03, []
    'genuine_small_soot_mode', 'Genuine small soot mode inside the bounds', [], 0, [0.05, 12, 1.3]};
% Soot of median 150 nm and GSD 1.7 plus the feature of the case
cases = struct('key', {}, 'name', {}, 'statistics', {}, 'prepare', {}, ...
    'run', {}, 'withholding', {});
for k = 1:size(defs, 1)
    spec = base;
    soot = [1, 150, 1.7; defs{k, 5}];
    feature = defs{k, 3};
    spec.shape = [soot; feature];
    spec.soot_rows = size(soot, 1);
    spec.burst_share = defs{k, 4};
    % Case with the statistics CMD, GSD and N
    cases(end+1) = lib.case(defs{k, 1}, defs{k, 2}, {'CMD', 'GSD', 'N'}, ...
        @(lv) nuisance_state(lib, spec, lv), ...
        @(sc, seed, ~) nuisance_draw(lib, sc, seed)); %#ok<AGROW>
end
% Row of the nuisance population
r = lib.row('nuisance_population', ...
    'Soot statistics with the bounded small-size population', ...
    'experimental', 'interval');
r.cases = cases;
end

function sc = nuisance_state(lib, spec, lv)
% Scenario with the kernel on the fine grid, an optional burst and the...
%     ...nuisance bounds
sc = lib.prepare(spec, lv);
sc.a_fine = lib.kernel(sc.fine, sc.obs, sc.cfg, sc.impactor, ...
    sc.kernel_draw);
% Burst of the given share of the counts in the channels below 22 nm (counts)
sc.burst_mu = zeros(size(sc.expected));
if spec.burst_share > 0
    low = sc.obs.diameter_nm < 22;
    sc.burst_mu(low) = spec.burst_share*spec.count/nnz(low);
end
% Bounds of the nuisance median (nm) and GSD (-) from the configuration
sc.bounds = [sc.cfg.nuisance.cmd_bounds_nm(:)', sc.cfg.nuisance.gsd_bounds(:)'];
sc.soot_rows = spec.soot_rows;
sc.main = spec.shape(1, :);
sc = lib.limit(sc, lv);
end

function [h, info] = nuisance_draw(lib, sc, seed)
% One draw with the nuisance fit. The hits cover CMD, GSD and the number of...
%     ...the soot
saved = rng;
restore = onCleanup(@() rng(saved));
rng(seed, 'twister');
% Counts with the optional burst
y = lib.poisson(sc.expected+sc.burst_mu);
% Fit of the soot and the nuisance population
f = nuisance_fit(lib, sc, y);
% True values of the main soot mode
truth = [sc.main(2), sc.main(3), sum(sc.spec.shape(1:sc.soot_rows, 1))];
% Estimates with the 95 percent half widths
est = [f.cmd, f.gsd, f.number];
half = 1.959963984540054*f.sd;
% Coverage of each statistic
h = nan(1, 3);
for k = 1:3
    h(k) = lib.cover(est(k)+half(k)*[-1, 1], truth(k));
end
info = struct('estimate', est, 'truth', truth, 'half_width', half, ...
    'at_bound', f.at_bound, 'converged', f.converged);
end

function f = nuisance_fit(lib, sc, y)
% Soot lognormal plus one bounded nuisance lognormal, Poisson deviance...
%     ...minimized from a plain soot fit
% Fine grid, kernel and nuisance bounds of the scenario
fine = sc.fine;
a = sc.a_fine;
b = sc.bounds;
% Logistic map onto the bounds (-)
sig = @(t) 1./(1+exp(-t));
% Natural parameters, soot number, median and GSD, then nuisance number,...
    % ...median and GSD
natural = @(p) [exp(p(1)), exp(p(2)), 1+exp(p(3)), exp(p(4)), ...
    b(1)+(b(2)-b(1))*sig(p(5)), b(3)+(b(4)-b(3))*sig(p(6))];
% Model counts and their Poisson deviance
model = @(p) a*two_populations(lib, fine, natural(p));
deviance = @(p) poisson_deviance(y, model(p));
% Start values from the counts above 22 nm and a small nuisance
low = sc.obs.diameter_nm < 22;
unit = a*lib.population(fine, 1, 150, 1.7);
guess = [log(sum(y(~low))/sum(unit(~low))), log(150), log(0.7), ...
    log(0.01*sum(y)/sum(unit)), 0, 0];
% Search settings
opts = optimset('MaxFunEvals', 8000, 'MaxIter', 6000, 'TolX', 1e-9, ...
    'TolFun', 1e-9, 'Display', 'off');
% Plain soot fit with a negligible nuisance, the start of the full fit
plain = fminsearch(@(q) deviance([q, guess(4)-12, 0, 0]), guess(1:3), opts);
p = [plain, guess(4:6)];
converged = false;
% Three restarts of the full fit
for k = 1:3
    [p, ~, flag] = fminsearch(deviance, p, opts);
    converged = flag > 0;
end
% Fitted natural parameters
q = natural(p);
% Covariance of the free parameters from the numerical Hessian of the deviance
hess = numeric_hessian(deviance, p)/2;
cov_u = pinv((hess+hess')/2);
% A parameter beyond 3.5 on the logistic scale is at a bound
at_bound = abs(p(5)) > 3.5 || abs(p(6)) > 3.5;
% Number of the soot plus the nuisance number when the nuisance is at a bound
number = @(p) exp(p(1))+at_bound*exp(p(4));
stat = @(p) [exp(p(2)); 1+exp(p(3)); number(p)];
% Delta method with a central difference Jacobian
jac = zeros(3, 6);
for k = 1:6
    step = 1e-5*max(1, abs(p(k)));
    pp = p;
    pm = p;
    pp(k) = pp(k)+step;
    pm(k) = pm(k)-step;
    jac(:, k) = (stat(pp)-stat(pm))/(2*step);
end
% Variance of the three statistics
variance = max(0, diag(jac*cov_u*jac'));
f = struct('cmd', q(2), 'gsd', q(3), 'number', number(p), ...
    'sd', sqrt(variance)', 'at_bound', at_bound, 'converged', converged);
end

function x = two_populations(lib, fine, q)
% Sum of two lognormal populations on the fine grid
x = lib.population(fine, q(1), q(2), q(3))+ ...
    lib.population(fine, q(4), q(5), q(6));
end

function d = poisson_deviance(y, mu)
% Poisson deviance of the counts y for the means mu, with a floor on the means
mu = max(mu, 1e-12);
term = zeros(size(y));
pos = y > 0;
term(pos) = y(pos).*log(y(pos)./mu(pos));
d = 2*sum(mu-y+term);
end

function h = numeric_hessian(fun, p)
% Central difference Hessian with a relative step of 0.001
n = numel(p);
h = zeros(n);
step = 1e-3*max(1, abs(p));
f0 = fun(p);
for i = 1:n
    for j = i:n
        % Steps along parameters i and j
        ei = zeros(1, n);
        ej = zeros(1, n);
        ei(i) = step(i);
        ej(j) = step(j);
        % Diagonal term
        if i == j
            h(i, i) = (fun(p+ei)-2*f0+fun(p-ei))/step(i)^2;
        % Mixed term from four points
        else
            h(i, j) = (fun(p+ei+ej)-fun(p+ei-ej)-fun(p-ei+ej)+ ...
                fun(p-ei-ej))/(4*step(i)*step(j));
            h(j, i) = h(i, j);
        end
    end
end
end

% ---------------------------------------------------------------------- %
function r = grouping_row(lib)
% Row of the grouped acquisition bins
cases = struct('key', {}, 'name', {}, 'statistics', {}, 'prepare', {}, ...
    'run', {}, 'withholding', {});
% Groups of one and of five bins
for size_bins = [1, 5]
    cases(end+1) = lib.case(sprintf('groups_of_%d_bins', size_bins), ...
        sprintf('Groups of %d acquisition bins', size_bins), ...
        {'N', 'GM', 'GSD'}, @(lv) grouped_state(lib, size_bins, lv), ...
        @(sc, seed, lv) grouped_draw(lib, sc, seed, lv)); %#ok<AGROW>
end
% Row of the coverage from grouped bins
r = lib.row('row_grouping', ...
    'Coverage of the inversion from grouped acquisition bins', 'tandem', ...
    'interval');
r.cases = cases;
end

function sc = grouped_state(lib, size_bins, lv)
% A short ramp at 20 ms acquisition bins, rows summed in groups
% Number of acquisition bins
n = 400;
window = [40, 400];
% Configuration and grids of the scenario
c = lib.configuration(2.5, window, lv);
g = lib.grid(20, 800, round(32*log10(800/20)));
fine = lib.grid(20, 800, 4*g.Ne);
% Channel diameters, equally spaced in log10 (nm)
diameter = logspace(log10(window(1)), log10(window(2)), n)';
% Raw scan with the impactor and the charge states
o = lib.raw_scan(c, diameter);
imp = lib.impactor(1384);
draw = struct('charge_e', 1:3, 'diffusing_1', true);
% Phantom and its noise-free counts
x = lib.population(fine, 1, 150, 1.5);
bins = INV.KERNEL_1D(fine, o, c, imp, draw)*x;
% Volume that gives 40000 expected counts in total (cm^3)
o.sample_volume_cm3(:) = 4e4/sum(bins);
% Row groups of consecutive bins
groups = arrayfun(@(s) s:min(n, s+size_bins-1), 1:size_bins:n, ...
    'UniformOutput', false);
opts = struct('row_groups', {groups});
% Scenario with the grouped kernels
sc = struct('cfg', c, 'grid', g, 'fine', fine, 'obs', o, 'impactor', imp, ...
    'kernel_draw', draw, 'window_nm', window, 'groups', {groups});
sc.a = INV.KERNEL_1D(g, o, c, imp, draw, opts);
sc.expected = INV.KERNEL_1D(fine, o, c, imp, draw, opts)*x;
% True statistics of the phantom
truth = INV.MOMENTS(fine, x, [], window, c);
sc.truth = struct('N', truth.N_cm3_inv, 'GM', truth.GM_nm, ...
    'GSD', truth.GSD_1);
% Settings of this case that differ from the supplied procedure, the...
%     ...grouping window among them
sc.overrides = struct('path', {}, 'supplied', {}, 'effective', {}, ...
    'scope', {});
supplied = lib.level_value(lv, 'procedure_cfg', []);
if isstruct(supplied)
    sc.overrides = lib.changes(supplied, c, {'scan.dma_sheath_flow_lpm', ...
        'scan.dma_excess_flow_lpm', 'scan.window_min_nm', ...
        'scan.window_max_nm', 'charging.temperature_deg_c', ...
        'peak_fit.max_populations'}, 'grouped case fits and inversions');
end
end

function [h, info] = grouped_draw(lib, sc, seed, ~)
% One draw of grouped counts. The hits cover N, GM and GSD
saved = rng;
restore = onCleanup(@() rng(saved));
rng(seed, 'twister');
o = sc.obs;
o.values = lib.poisson(sc.expected);
r = lib.invert(sc, o);
% Screen result that withholds nothing
screen = struct('population_test', struct('resolved_1', true, ...
    'rejected_1', false), 'one_population', ...
    struct('above_top_fraction_1', 0));
m = INV.MOMENTS(sc.grid, r.selected.map_cm3_inv, ...
    r.selected.covariance_cm6_inv, sc.window_nm, sc.cfg, ...
    struct('peak_fit', screen));
% Coverage of the three window statistics
h = [lib.cover(m.interval(1, :), sc.truth.N), ...
    lib.cover(m.interval(2, :), sc.truth.GM), ...
    lib.cover(m.interval(3, :), sc.truth.GSD)];
info = struct('rows', numel(sc.groups), 'counts', sum(o.values));
end
