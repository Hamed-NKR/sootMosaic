function report = TEST_INV_SOLVERS()
% "TEST_INV_SOLVERS" checks inversion operators using synthetic inputs.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     report: One name and pass flag per case. Failures raise...
%         ...sootMosaic:QA:InvSolversFailed. Random cases use fixed seeds.
%         ...The private KKT checker and solve sequence of INV.LSQ are...
%         ...tested through copies in a temporary folder, removed afterwards
% ----------------------------------------------------------------------- %
% Method: Sipkens et al. (2020, part II, Eqs. 26, 38, 42-46);
%     ...Huckle and Sedlacek (2012, Eqs. 1-2); Twomey (1975, Eq. 7);
%     ...Markowski (1987, Eq. 7); Bardsley and Fox (2012); Boyd and...
%     ...Vandenberghe (2004, Sec. 5.5.3); Higham (2002, Lemma 3.1).

folder = tempname;
mkdir(folder);
remove_folder = onCleanup(@() remove_copies(folder));
kkt = private_function('lsq_kkt', folder);
admit = private_function('lsq_admit', folder);
tests = {@order_zero, @order_one, @order_two, @active_set, ...
    @trust_bound, @two_stages, @stage_shapes, @posterior, ...
    @exponential, @partial_grid, @mixture, @delta_linear, @delta_gm, ...
    @gibbs_one, @gibbs_two, @gibbs_correlated, @gibbs_tail, ...
    @cross_checks, @smoothing, @zero_rows, @physical_inputs, @refusals, ...
    @mean_square, @twomey_stopping, @twomey_scaling, ...
    @smoothing_limits, @twomark_stopping, @stage_floor, @gibbs_cap, ...
    @small_covariances, @upstream_demo, @() kkt_reference(kkt), ...
    @() kkt_manufactured(kkt), @() kkt_scalings(kkt), ...
    @() kkt_tiny(kkt), @() kkt_degenerate(kkt), @lsq_rank, ...
    @() kkt_near_dependent(kkt), @() kkt_inaccurate(kkt), ...
    @() kkt_arithmetic(kkt), @lsq_compatibility, ...
    @() lsq_sequence(admit, kkt), @() kkt_saved_scale(kkt, admit), ...
    @zero_observations};
names = {'order zero closed form', 'order one closed form', ...
    'order two closed form', 'independent active set', 'trust zero bound', ...
    'explicit equal-order stages', 'unequal stage row counts', ...
    'posterior covariance and Gaussian draws', ...
    'exponential factor and solve', ...
    'partial-grid exterior', 'total variance mixture', ...
    'linear delta and Monte Carlo', 'broad geometric mean delta', ...
    'one-dimensional truncated moments', ...
    'two-dimensional truncated moments', ...
    'correlated orthant moments', 'far-tail truncated draws', ...
    'multiplicative cross-checks', 'smoothing stencil', ...
    'zero response rows', 'existing kernel and variance calls', 'refusals', ...
    'source mean square and empty selection', 'multiplicative stopping', ...
    'row-scaled stopping', 'smoothing stopping and limits', ...
    'outer limit and roughness rollback', 'active stage-two floor', ...
    'sampler extension to unresolved cap', 'small covariance validation', ...
    'pinned upstream demo with deterministic kernel', ...
    'KKT check against strict face enumeration', ...
    'manufactured KKT systems', 'KKT check under equivalent scalings', ...
    'tiny positive coordinates', 'bound coordinates with zero gradient', ...
    'rank refusal of the nonnegative solve', 'nearly dependent columns', ...
    'inaccurate feasible candidates refused', ...
    'non-finite and extreme-range inputs', ...
    'unchanged outputs of admitted solves', ...
    'retry and acceptance sequence', ...
    'multiples of the solution at whitened scales', ...
    'zero observations on responding rows'};
report = repmat(struct('name', '', 'pass', false), numel(tests), 1);
saved = rng;
restore = onCleanup(@() rng(saved));
try
    for k = 1:numel(tests)
        report(k).name = names{k};
        tests{k}();
        report(k).pass = true;
    end
catch err
    error('sootMosaic:QA:InvSolversFailed', ...
        '%s: %s', ...
        err.identifier, err.message);
end
end

function order_zero()
orders(0, eye(3), [1; 2; 1]/2);
end

function order_one()
orders(1, [1 0 0; -1 1 0; 0 -1 1; 0 0 -1], [5; 8; 5]/7);
end

function order_two()
orders(2, [-1 .5 0; .5 -1 .5; 0 .5 -1], [18; 28; 18]/17);
end

function orders(order, expected_l, expected_x)
[x, l, q, info] = INV.TIKHONOV(eye(3), [1; 2; 1], 1, order);
near(full(l), expected_l, 1e-12);
near(x, expected_x, 1e-9);
near(x, (eye(3)+expected_l'*expected_l)\[1; 2; 1], 1e-9);
near(full(q), eye(3)+expected_l'*expected_l, 1e-12);
check(info.stages_count == 1 && ~info.cross_check_1);
end

function active_set()
a = [1 1; 0 1]; b = [0; 1];
aug = [a; eye(2)]; rhs = [b; 0; 0];
x = INV.TIKHONOV(a, b, 1, 0);
near(x, enumerate_faces(aug, rhs), 1e-10);
near(x, [0; 1/3], 1e-10);
near(INV.LSQ(aug, rhs, [], 'algebraic'), [-1; 2]/5, 1e-10);
end

function trust_bound()
a = [1 1; 0 1; 1 0; 0 1]; b = [0; 1; 0; 0];
x = INV.LSQ(a, b, [], 'trust-region-reflective');
near(x, enumerate_faces(a, b), 1e-7);
check(all(x >= 0));
x = INV.LSQ(a, b, [-10; -10], 'interior-point');
near(x, [0; 1/3], 1e-7);
end

function two_stages()
b = [1; 2; 1];
[x, last, q, info] = INV.TIKHONOV(eye(3), b, 1, [2 2], 3, 2, .01);
first = [18; 28; 18]/17;
l = [-1 .5 0; .5 -1 .5; 0 .5 -1]*diag(1./first);
near(info.stage_cm3_inv(:, 1), first, 1e-9);
near(full(last), l, 1e-9);
near(x, enumerate_faces([eye(3); l], [b; zeros(3, 1)]), 1e-9);
near(full(q), eye(3)+l'*l, 1e-9);
[c, returned] = INV.POSTERIOR(eye(3), last);
near(c, (eye(3)+l'*l)\eye(3), 1e-9);
near(returned, q, 1e-12);
check(info.stages_count == 2 && info.cross_check_1);
check(norm(q-(eye(3)+INV.TIKHONOV_LPR(2, 3)'* ...
    INV.TIKHONOV_LPR(2, 3)), 'fro') > .1);
end

function stage_shapes()
[x, l, ~, info] = INV.TIKHONOV(eye(3), [1; 2; 1], ...
    [1 2], [0 1], 3, 2, .1);
check(isequal(size(l), [4, 3]) && info.stages_count == 2);
near(x, enumerate_faces([eye(3); l], [1; 2; 1; zeros(4, 1)]), 1e-9);
end

function posterior()
[c, q] = INV.POSTERIOR(eye(2), diag([1, 2]));
near(c, diag([.5, .2]), 1e-12);
near(q, diag([2, 5]), 1e-12);
rng(27, 'twister');
draws = chol(c, 'lower')*randn(2, 40000);
near(cov(draws', 1), c, .015);
end

function stage_floor()
[x, last, q, info] = INV.TIKHONOV(eye(2), [0; 2], ...
    [1 2], [0 0], 2, 2, .5);
near(info.stage_cm3_inv(:, 1), [0; 1], 1e-12);
near(full(last), diag([4, 2]), 1e-12);
near(full(q), diag([17, 5]), 1e-12);
near(x, [0; 2/5], 1e-12);
check(info.stages_count == 2 && info.cross_check_1);
end

function exponential()
g = INV.Grid({[1, 2]});
[l, d, c] = INV.EXP_DIST_LPR(log10(2)/log(2), g);
near(d, [0 1; 1 0]*log(2), 1e-12);
near(c, [1 .5; .5 1], 1e-12);
near(l'*l, [4 -2; -2 4]/3, 1e-12);
[x, last, q, info] = INV.EXP_DIST(eye(2), [1; 1], ...
    1, log10(2)/log(2), g);
near(x, [.6; .6], 1e-9);
near(q, eye(2)+last'*last, 1e-12);
check(info.stages_count == 1);
end

function partial_grid()
g = INV.Grid({[1 2], [1 2]});
p = INV.PartialGrid(g, [true; false; true; true]);
l = INV.TIKHONOV_LPR(1, p);
near(full(l'*l), [4 -1 0; -1 4 -1; 0 -1 4], 1e-12);
l = INV.TIKHONOV_LPR(2, p);
near(full(l'*l), [2.25 -1 0; -1 2.5 -1; 0 -1 2.25], 1e-12);
end

function mixture()
[m, c] = INV.POST_MIX([1, 3], reshape([2, 4], 1, 1, 2), [.25, .75]);
near(m, 2.5, 1e-12); near(c, 4.25, 1e-12);
[m, c] = INV.POST_MIX([1, 3], reshape([2, 4], 1, 1, 2), [1, 0]);
near(m, 1, 1e-12); near(c, 2, 1e-12);
end

function delta_linear()
x = [10; 20; 10]; c = diag([1, 4, 1]);
[v, s] = INV.DELTA_PROP(x, c, @linear_stat, true(3, 1));
near(v, 60, 1e-12); near(s, 18, 1e-12);
rng(270, 'twister');
draws = x+chol(c, 'lower')*randn(3, 40000);
check(abs(var([1 2 1]*draws, 1)/s-1) < .05);
end

function [v, j] = linear_stat(x, window)
j = [1 2 1].*window'; v = j*x;
end

function delta_gm()
x = [10; 20; 10]; c = diag([1, 4, 1]);
[v, s] = INV.DELTA_PROP(x, c, @gm_stat, true(3, 1));
near(v, 2, 1e-12); near(s, log(2)^2/200, 1e-12);
rng(271, 'twister');
draws = x+chol(c, 'lower')*randn(3, 40000);
gm = exp([0 log(2) log(4)]*draws./sum(draws, 1));
check(abs(var(gm, 1)/s-1) < .1);
end

function [v, j] = gm_stat(x, window)
w = double(window); z = [0; log(2); log(4)];
total = w'*x; center = (w.*z)'*x/total;
v = exp(center); j = (v*w.*(z-center)/total)';
end

function options = sampler_options()
options = struct('burn_count', 500, 'batch_count', 4000, ...
    'max_draws_count', 16000, 'seed_1', 27);
end

function gibbs_one()
[draws, info] = INV.TGIBBS(1, 0, sampler_options());
z = draws(:);
near(mean(z), sqrt(2/pi), .025);
near(var(z, 1), 1-2/pi, .025);
check(all(z >= 0) && all(info.ess_count > 100));
check(info.resolved_1 && info.chains_count == 4);
check(all(info.rhat_1 < 1.01));
check(all(info.endpoint_mcse_share_1(:) < .05));
end

function gibbs_cap()
opts = struct('burn_count', 0, 'batch_count', 32, ...
    'max_draws_count', 64, 'seed_1', 27);
[~, info] = INV.TGIBBS(1, 0, opts, @(x) 1);
check(~info.resolved_1 && info.draws_count == 64);
check(all(isinf(info.rhat_1)));
check(all(isinf(info.endpoint_mcse_share_1(:))));
end

function gibbs_two()
draws = INV.TGIBBS(diag([1, .25]), [0; 0], sampler_options());
z = reshape(draws, 2, []);
near(mean(z, 2), sqrt(2/pi)*[1; 2], .04);
near(cov(z', 1), (1-2/pi)*diag([1, 4]), .06);
end

function gibbs_correlated()
rho = .5; c = [1 rho; rho 1];
draws = INV.TGIBBS(c\eye(2), [0; 0], sampler_options());
z = reshape(draws, 2, []);
probability = 1/4+asin(rho)/(2*pi);
m = (1+rho)/(2*sqrt(2*pi)*probability);
second = 1+rho*sqrt(1-rho^2)/(2*pi*probability);
cross = rho+sqrt(1-rho^2)/(2*pi*probability);
expected = [second cross; cross second]-m^2;
near(mean(z, 2), [m; m], .04);
near(cov(z', 1), expected, .06);
end

function gibbs_tail()
draws = INV.TGIBBS(1, -8, sampler_options());
z = draws(:);
ratio = sqrt(2/pi)/erfcx(8/sqrt(2));
near(mean(z), ratio-8, .01);
near(var(z, 1), 1+8*ratio-ratio^2, .005);
check(all(z >= 0) && all(isfinite(z)));
end

function cross_checks()
phantom = [1; 2; 1]; a = eye(3);
[x, t] = INV.TWOMEY(a, phantom, ones(3, 1));
[y, m] = INV.TWOMARK(a, phantom, ones(3, 1));
reference = INV.TIKHONOV(a, phantom, 1, 2);
near(x, phantom, 1e-12);
near(y, phantom, 1e-12);
check(t.cross_check_1 && m.cross_check_1 && all(isfinite(reference)));
check(t.iterations_count == 1);
% Recording comparisons without an agreement threshold against the solver
fprintf('Cross-check values [penalized multiplicative smoothed]:\n');
fprintf('%.9g %.9g %.9g\n', [reference, x, y]');
end

function smoothing()
[x, g, mse] = INV.MARKOWSKI(eye(3), [0; 4; 0], [0; 4; 0], 10);
near(full(g), [.75 .25 0; .25 .5 .25; 0 .25 .75], 1e-12);
near(x, [1; 2; 1], 1e-12);
near(mse, 4, 1e-12);
end

function zero_rows()
[x, info] = INV.TWOMEY([eye(3); zeros(1, 3)], [1; 2; 1; 0]);
near(x, [1; 2; 1], 1e-12);
check(info.iterations_count == 1);
[x, info] = INV.TWOMEY(zeros(2, 3), zeros(2, 1));
near(x, ones(3, 1), 1e-12);
check(info.iterations_count == 100);
end

function physical_inputs()
file = fullfile(fileparts(fileparts(mfilename('fullpath'))), ...
    'config', 'main_inv', 'main_inv_config.example.json');
data.scan = struct('dma_aerosol_flow_lpm', .3, ...
    'dma_sheath_flow_lpm', 2.5, 'dma_excess_flow_lpm', 2.5, ...
    'dma_temperature_deg_c', 23, 'dma_pressure_kpa', 101.325, ...
    'aac_temperature_deg_c', 23, 'aac_pressure_kpa', 101.325, ...
    'aac_sample_flow_lpm', .3, 'aac_sheath_flow_lpm', 3, ...
    'neutralizer_on', true, 'particle_polarity', 'positive', ...
    'counting_flow_lpm', .3);
data.penetration.tubes = {struct('id', 'synthetic zero external path', ...
    'length_m', 0, 'bore_mm', 4, 'flow_lpm', .3)};
cfg = UTILS.LOAD_MAIN_INV_CONFIG(file, data);
cfg.mode = 'smps_1d'; cfg.smps_1d.route = 'A';
cfg.scan.dilution_factor = 1; cfg.scan_response.enabled = false;
% The scan of three bins is shorter than any column transit, so its bins...
    % ...take the commanded voltage
cfg.dma_scan.model = 'static';
cfg.dma_scan.split_length_cm = [];
cfg.dma_scan.tee_length_cm = [];
cfg.cpc.unity_bound_citation = 'Synthetic bound for QA only';
cfg.cpc.unity_bound_max_deficit = .02;
cfg.si.cpc.unity_bound_max_deficit = .02;
cfg.cpc.unity_bound_min_diameter_nm = 1;
cfg.si.cpc.unity_bound_min_diameter_nm = 1e-9;
scan = struct('source_kind', 'smps_database', 'scan_index', 1, ...
    'flags', {{}}, 'dead_time', zeros(3, 1));
scan.channels = struct('values', [1; 4; 1], 'quantity', 'raw counts', ...
    'time_s', [0; .02; .04]);
% Ramp over the whole count array at one decade of voltage per second
scan.data.scan = struct('bin_time_s', .02, 'delay_s', 0, ...
    'delay_adjustment_s', 0, 'scan_mode', 'wide_range', ...
    'history_source', 'synthetic', 'count_duration_s', .06, ...
    'ramp_start_s', 0, 'ramp_duration_s', .06, 'voltage_low_v', 10, ...
    'voltage_high_v', 10*10^.06, 'low_hold_s', 0, 'high_hold_s', 0);
o = INV.OBSERVATION(scan, cfg);
o.campaign_id = 'synthetic'; o.condition_id = 'synthetic';
o.source_id = 'synthetic';
noise = INV.OBS_VARIANCE({{o}}, cfg);
near(noise.variance_mean_counts2, [1; 4; 1], 1e-12);
grid = INV.Grid({[50, 100, 200]});
dm = grid.elements*1e-9;
[mu, ~, cc, gas] = INV.GAS(296.15, 101325, dm, cfg);
mobility = gas.constants.e_c*cc./(3*pi*mu*dm);
geom = cfg.si.geometry;
% The voltages of the three grid diameters replace the command of the scan
o = rmfield(o, 'history');
o.voltage_v = cfg.si.scan.dma_sheath_flow_lpm* ...
    log(geom.dma_outer_radius_m/geom.dma_inner_radius_m)./ ...
    (2*pi*geom.dma_length_m*mobility);
imp = struct('d50_m', 1384e-9, 'cut_factor_1', 1, ...
    'sharpness_1', 9, 'rho_kg_m3', 1000);
a = INV.KERNEL_1D(grid, o, cfg, imp, ...
    struct('charge_e', 1, 'diffusing_1', false));
check(all(diag(a) > 0));
w = 1./sqrt(noise.variance_mean_counts2);
aw = a.*w; bw = o.values.*w;
[x, l] = INV.TIKHONOV(aw, bw, .01, 0, grid);
near(x, (aw'*aw+l'*l)\(aw'*bw), 1e-8);
noise2 = INV.OBS_VARIANCE({{o}}, cfg, {a*x});
near(noise2.variance_mean_counts2, max(a*x, 1), 1e-9);
end

function refusals()
expect(@() INV.TIKHONOV(eye(2), [0; 1], 1, 0, 2, 1, [], ...
    'algebraic'), 'sootMosaic:TIKHONOV:Solver');
expect(@() INV.EXP_DIST(eye(2), [1; 1], 1, 1, [1 2], ...
    'algebraic'), 'sootMosaic:EXP_DIST:Solver');
expect(@() INV.TIKHONOV(eye(3), ones(3, 1), 1, [2 2]), ...
    'sootMosaic:TIKHONOV:Parameters');
expect(@() INV.TIKHONOV(eye(3), ones(3, 1), 1, 2, 3, 2), ...
    'sootMosaic:TIKHONOV:Floor');
expect(@() INV.TIKHONOV_LPR(3, 3), 'sootMosaic:TIKHONOV_LPR:Order');
expect(@() INV.POSTERIOR(zeros(2), zeros(2)), ...
    'sootMosaic:POSTERIOR:Precision');
expect(@() INV.EXP_DIST_LPR(0, [1 2]), 'sootMosaic:EXP_DIST_LPR:Input');
expect(@() INV.LSQ(eye(2), [1; NaN]), 'sootMosaic:LSQ:Input');
expect(@() INV.POST_MIX(1, 1, -1), 'sootMosaic:POST_MIX:Input');
expect(@() INV.TGIBBS([1 2; 2 1], [0; 0]), 'sootMosaic:TGIBBS:Precision');
expect(@() INV.MEAN_SQ_ERR(eye(2), [1; 1], [1 1]), ...
    'sootMosaic:MEAN_SQ_ERR:Input');
expect(@() INV.MEAN_SQ_ERR(eye(2), 1, [1; 1]), ...
    'sootMosaic:MEAN_SQ_ERR:Input');
expect(@() INV.MEAN_SQ_ERR(1, 1, NaN), 'sootMosaic:MEAN_SQ_ERR:Input');
expect(@() INV.MEAN_SQ_ERR(-1, 1, 1), 'sootMosaic:MEAN_SQ_ERR:Input');
expect(@() INV.MEAN_SQ_ERR([], [], []), 'sootMosaic:MEAN_SQ_ERR:Input');
expect(@() INV.MARKOWSKI(-eye(2), [1; 1], [1; 1]), ...
    'sootMosaic:MEAN_SQ_ERR:Input');
expect(@() INV.TWOMEY(zeros(1, 2), 1), 'sootMosaic:TWOMEY:Support');
end

function small_covariances()
expect(@() INV.POST_MIX(0, -1e-12, 1), ...
    'sootMosaic:POST_MIX:Covariance');
expect(@() INV.DELTA_PROP(0, -1e-12, @identity_stat, true), ...
    'sootMosaic:DELTA_PROP:Covariance');
expect(@() INV.TGIBBS(1e-14*[1 0; 1 1], [0; 0]), ...
    'sootMosaic:TGIBBS:Precision');
[~, c] = INV.POST_MIX(0, 0, 1);
near(c, 0, 0);
[~, c] = INV.DELTA_PROP(0, 0, @identity_stat, true);
near(c, 0, 0);
end

function [v, j] = identity_stat(x, window)
j = double(window)'; v = j*x;
end

function mean_square()
a = eye(3); x = [3; 100; 6]; b = [1; 0; 2];
near(INV.MEAN_SQ_ERR(a, x, b), 10, 1e-12);
near(INV.MEAN_SQ_ERR(2*a, x, 2*b), 40, 1e-12);
near(INV.MEAN_SQ_ERR(a, b, b), 0, 1e-12);
check(isnan(INV.MEAN_SQ_ERR(a, x, zeros(3, 1))));
end

function twomey_stopping()
a = ones(5, 1);
[x, info] = INV.TWOMEY(a, [1; 1; 2; 2; 2], 1, 3);
near(x, 2, 1e-12); check(info.iterations_count == 1);
[x, info] = INV.TWOMEY(a, [1; 1; 1; 2; 2], 1, 3);
near(x, 2, 1e-12); check(info.iterations_count == 3);
[x, info] = INV.TWOMEY(a, [1; 1; 1; 1; 2], 1, 3);
near(x, 2, 1e-12); check(info.iterations_count == 3);
[x, info] = INV.TWOMEY(a, [1; 1; 2; 2; 2], 1, 3, false);
near(x, 2, 1e-12); check(info.iterations_count == 3);
expect(@() INV.TWOMEY(1, 1, 0), 'sootMosaic:TWOMEY:Start');
end

function zero_observations()
% Twomey (1975, Eq. 7) on an empty channel, x <- x (1 + (0/y - 1) a)....
    % ...With A = I, b = [1; 0; 1] and a unit start the middle cell is zero,...
    % ...a total of 2 rather than 3
[x, info] = INV.TWOMEY(eye(3), [1; 0; 1], ones(3, 1));
near(x, [1; 0; 1], 0);
check(info.iterations_count == 1 && sum(x) == 2);
% One pass by hand on overlapping rows. Row 1 gives [0; 0.5], row 2 with...
    % ...y = 0.5 multiplies by 1 + 3 [0.5; 1] and gives [0; 2]
x = INV.TWOMEY([1 0.5; 0.5 1], [0; 2], [1; 1], 1, false);
near(x, [0; 2], 1e-15);
% The smoothed cross-check keeps the empty cell
x = INV.TWOMARK(eye(3), [1; 0; 1]);
near(x, [1; 0; 1], 1e-12);
% A positive observation that the start cannot predict is refused
expect(@() INV.TWOMEY(eye(2), [1; 1], [0; 1]), 'sootMosaic:TWOMEY:Start');
% The check reads the rows before scaling drops the one of 1e-11 response
expect(@() INV.TWOMEY(diag([1, 1e-11]), [1; 1], [1; 0]), ...
    'sootMosaic:TWOMEY:Start');
end

function twomey_scaling()
[x, info] = INV.TWOMEY([10; 100], [10; 200], 1, 3);
near(x, 2, 1e-12); check(info.iterations_count == 1);
[x, info] = INV.TWOMEY([1; 1e-11], [1; 1], 1, 3);
near(x, 1, 1e-12); check(info.iterations_count == 1);
[x, info] = INV.TWOMEY([1; 1e-10], [1; 2e-10], 1, 3);
near(x, 2, 1e-12); check(info.iterations_count == 1);
end

function smoothing_limits()
[x, ~, mse] = INV.MARKOWSKI(eye(3), [1; 2; 1], [1; 2; 1], 2);
near(x, [21; 22; 21]/16, 1e-12); near(mse, 25/128, 1e-12);
[x, ~, mse] = INV.MARKOWSKI(eye(3), [1; 2; 1], [0; 8; 0], 2);
near(x, [2.5; 3; 2.5], 1e-12); near(mse, 11/6, 1e-12);
[x, ~, mse] = INV.MARKOWSKI(eye(3), zeros(3, 1), [0; 4; 0], 2);
near(x, [1.25; 1.5; 1.25], 1e-12); check(isnan(mse));
end

function twomark_stopping()
[x, info] = INV.TWOMARK(eye(3), ones(3, 1));
near(x, ones(3, 1), 1e-12);
check(info.iterations_count == 40 && info.cross_check_1);
[x, info] = INV.TWOMARK(zeros(2, 3), zeros(2, 1));
near(x, ones(3, 1), 1e-12);
check(info.iterations_count == 40 && info.cross_check_1);
a = [1 0 0 0; 0 0 0 1]; start = [4; 8; 12; 16];
[x, info] = INV.TWOMARK(a, [4; 16], start);
near(x, start, 1e-12);
check(info.iterations_count == 1 && info.cross_check_1);
end

function upstream_demo()
% Method: Twomey (1975, Eq. 7); Markowski (1987, Eq. 7).
% Fixture: main_dma.m and +tools/gen_data.m from odias, GPL-3,
%     ...commit 8de95745486b01cf5ede0b186d044656eb3fde33.
% This test uses a synthetic kernel.
[a, b, d_nm, setpoint_nm] = demo_fixture();
xi = demo_initial(a, b, d_nm, setpoint_nm);
[x_two, two] = INV.TWOMEY(a, b, xi, [], true);
[x_twomark, twomark] = INV.TWOMARK(a, b, xi);
indices_count = [1 30 80 140 200 260 300 325 350 400 450 500]';
% Fixed regression outputs of get_init, twomey and twomark on this fixture.
expected_init_samples_cm3_inv = [0; 0; 0.00028096570491423657; ...
    0.063569903132393871; 0.51768099393896871; 0.51775175620656344; ...
    0.87251892310574553; 0.99603885471551856; 0; 0; 0; 0];
expected_init_sum_cm3_inv = 100.20716136202975;
expected_init_norm_cm3_inv = 8.0141310701029642;
expected_two_samples_cm3_inv = [0; 0; 0.00026146444860310718; ...
    0.061163678667723008; 0.51954061796566575; 0.51359026044561773; ...
    0.85379175594712187; 2.5137480271456276; 0; 0; 0; 0];
expected_two_sum_cm3_inv = 103.7917127714328;
expected_two_norm_cm3_inv = 8.9581725779465717;
expected_two_iterations_count = 2;
expected_twomark_samples_cm3_inv = [1.2193261703114769e-06; ...
    2.8396123120244696e-08; 4.1098197358351096e-05; ...
    0.048590372395998768; 0.54843645735063007; 0.4905055203226551; ...
    0.90737364363667017; 1.0041491430525771; 0.82293509352519512; ...
    0.60088654575109701; 0.44780783856959211; 0.39280996774403737];
expected_twomark_sum_cm3_inv = 204.64938706867139;
expected_twomark_norm_cm3_inv = 11.549087284214192;
expected_twomark_iterations_count = 40;
near(xi(indices_count), expected_init_samples_cm3_inv, 1e-10);
near(sum(xi), expected_init_sum_cm3_inv, 1e-10);
near(norm(xi), expected_init_norm_cm3_inv, 1e-10);
near(x_two(indices_count), expected_two_samples_cm3_inv, 1e-10);
near(sum(x_two), expected_two_sum_cm3_inv, 1e-10);
near(norm(x_two), expected_two_norm_cm3_inv, 1e-10);
check(two.iterations_count == expected_two_iterations_count);
near(x_twomark(indices_count), expected_twomark_samples_cm3_inv, 1e-10);
near(sum(x_twomark), expected_twomark_sum_cm3_inv, 1e-10);
near(norm(x_twomark), expected_twomark_norm_cm3_inv, 1e-10);
check(twomark.iterations_count == expected_twomark_iterations_count);
end

function [a, b, d_nm, setpoint_nm] = demo_fixture()
d_nm = logspace(log10(10), log10(1e3), 500)';
setpoint_nm = logspace(log10(13.1), log10(200), 114)';
% Synthetic singly charged continuum mobility ratio Z/Zstar = dstar/d.
% A triangular transfer of half-width .1 is integrated in log10 diameter.
beta_1 = .1;
width_decades = log10(d_nm(2))-log10(d_nm(1));
a = max(0, 1-abs(setpoint_nm./d_nm'-1)/beta_1)*width_decades;
mu_nm = [200, 200/3];
sigma_1 = [1.55, 1.55/1.15];
weight_1 = [1, .5];
x0 = zeros(size(d_nm));
for k = 1:2
    % gen_data's normpdf(log(d),log(mu),log(s))*sqrt(2*pi)*log(s).
    x0 = x0+weight_1(k)*exp(-.5*((log(d_nm)-log(mu_nm(k)))/ ...
        log(sigma_1(k))).^2);
end
% Noiseless commented main_dma case; Lb is identity, so a,b are unchanged.
b = a*x0;
end

function xi = demo_initial(a, b, d_nm, setpoint_nm)
% Method: Twomey (1975, Eq. 7), starting from a response-normalized...
%     ...linear interpolation as in the pinned +invert/get_init.m demo rule.
% get_init is not a package file; this helper is local to the QA case.
response = a*ones(numel(d_nm), 1);
xi = interp1(setpoint_nm, full(b)./response, d_nm);
xi(~isfinite(xi)) = 0;
xi = max(0, xi);
end

function kkt_reference(kkt)
% Strict face enumeration as an independent reference, with its own KKT...
    % ...verification, and two solutions known in closed form
rng(71, 'twister');
for k = 1:30
    a = randn(6+mod(k, 5), 2+mod(k, 4)); b = randn(size(a, 1), 1);
    [reference, objective] = strict_faces(a, b);
    g = a'*(a*reference-b);
    tolerance = 1e-10*norm(a)*(norm(a)*norm(reference)+norm(b));
    check(all(abs(g(reference > 0)) <= tolerance) && ...
        all(g(reference == 0) >= -tolerance));
    x = INV.LSQ(a, b);
    near(x, reference, 1e-9);
    near(norm(a*x-b)^2/2, objective, 1e-12);
    check(kkt(a, b, reference) && kkt(a, b, x));
end
near(strict_faces([1 1; 0 1], [0; 1]), [0; .5], 1e-15);
near(strict_faces(eye(2), [-1; 2]), [0; 2], 1e-15);
check(kkt([1 1; 0 1], [0; 1], [0; .5]) && kkt(eye(2), [-1; 2], [0; 2]));
end

function kkt_manufactured(kkt)
% Systems built from a chosen solution and gradient with x.*g = 0, exact...
    % ...in binary arithmetic on Hadamard columns, then a random one
[a, b, target] = hadamard_system();
[x, d, info] = INV.LSQ(a, b);
near(x, target, 1e-14);
check(isempty(d) && isequal(fieldnames(info), ...
    {'active_share_1'; 'optimality_1'}));
[pass, detail] = kkt(a, b, target);
check(pass && all(detail.defect == 0) && all(detail.allowance > 0));
% A free-coordinate error within the solve term but beyond the rounding...
    % ...of the gradient evaluation passes through the solve term alone
shift = sqrt(detail.evaluation_term(1)*detail.allowance(1))/8;
[pass, detail] = kkt(a, b, target+[shift; 0; 0; 0]);
check(pass && detail.defect(1) > detail.evaluation_term(1));
rng(72, 'twister');
a = randn(9, 5);
[q, r] = qr(a, 0);
null_space = null(a');
target = [1; 0; 2; 0; .5];
b = a*target-q*(r'\[0; 1; 0; 2; 0])-null_space*randn(4, 1);
x = INV.LSQ(a, b);
near(x, target, 1e-12);
check(kkt(a, b, target) && kkt(a, b, x));
end

function kkt_scalings(kkt)
% Equivalent systems keep the verdict of the KKT check, while the relative...
    % ...gradient measure changes its verdict with the scale
% x = 0 is wrong for a = b at every scale
check(relative_gradient(2^-17, 2^-17, 0) <= 1e-8);
check(relative_gradient(1, 1, 0) > 1e-8);
check(~kkt(2^-17, 2^-17, 0) && ~kkt(1, 1, 0));
% One large column hides the defect of another
a = [1 0; 0 1; 0 0]; b = [1; 1; 0]; scale = diag([2^20, 1]);
wrong = [1; 1+1e-7];
check(relative_gradient(a, b, wrong) > 1e-8);
check(relative_gradient(a*scale, b, scale\wrong) <= 1e-8);
[pass, detail] = kkt(a, b, wrong);
[scaled_pass, scaled] = kkt(a*scale, b, scale\wrong);
check(~pass && ~scaled_pass);
near(scaled.ratio, detail.ratio, 1e-12);
check(kkt(a, b, [1; 1]) && kkt(a*scale, b, scale\[1; 1]));
% Common powers of two, positive column scales, row order and row signs
rng(73, 'twister');
a = randn(9, 5); b = randn(9, 1);
x = INV.LSQ(a, b);
wrong = x+1e-6*(x > 0);
[~, base] = kkt(a, b, wrong);
check(kkt(a, b, x) && ~kkt(a, b, wrong));
columns = diag(10.^(3*rand(5, 1)));
order = randperm(9);
signs = sign(randn(9, 1));
variants = {{2^-40*a, 2^-40*b, x, wrong}, {2^40*a, 2^40*b, x, wrong}, ...
    {a*columns, b, columns\x, columns\wrong}, ...
    {signs.*a(order, :), signs.*b(order), x, wrong}};
for k = 1:numel(variants)
    v = variants{k};
    [pass, detail] = kkt(v{1}, v{2}, v{4});
    check(kkt(v{1}, v{2}, v{3}) && ~pass);
    near(detail.ratio, base.ratio, 1e-6);
end
end

function kkt_tiny(kkt)
% A tiny positive coordinate solved accurately passes. A tiny positive...
    % ...coordinate with a large gradient fails free stationarity, though...
    % ...its product with the gradient is tiny
h = hadamard(8);
a = 2^60*h(:, 1:3);
target = [2^-60; 2^-62; 0];
r = h(:, 3)/8+h(:, 4:8)*[1; -1; .5; .5; -.25];
b = a*target-r;
check(isequal(a'*r, [0; 0; 2^60]));
x = INV.LSQ(a, b);
check(all(abs(x(1:2)./target(1:2)-1) < 1e-12) && x(3) == 0);
check(kkt(a, b, target) && kkt(a, b, x));
wrong = [2^-60; 2^-62; 2^-1000];
[pass, detail] = kkt(a, b, wrong);
check(~pass && wrong(3)*detail.defect(3) < 1e-250 && detail.ratio(3) > 1e6);
end

function kkt_degenerate(kkt)
% Coordinates on the bound with zero gradient, and all-zero data, pass...
    % ...without strict complementarity
h = hadamard(8);
a = h(:, 1:3); target = [1; 0; 2];
b = a*target-h(:, 4:8)*[1; 2; -1; .5; .5];
[pass, detail] = kkt(a, b, target);
check(pass && all(detail.defect == 0));
near(INV.LSQ(a, b), target, 1e-14);
a = [1 0; 0 1; 1 1];
[x, ~, info] = INV.LSQ(a, zeros(3, 1));
check(isequal(x, zeros(2, 1)) && info.optimality_1 == 0);
check(kkt(a, zeros(3, 1), zeros(2, 1)));
end

function lsq_rank()
% Duplicate and zero columns keep the rank refusal of every solver
for solver = {'non-neg', 'interior-point', 'algebraic'}
    expect(@() INV.LSQ([1 1; 2 2; 3 3], [1; 2; 3], [], solver{1}), ...
        'sootMosaic:LSQ:Rank');
    expect(@() INV.LSQ([1 0; 2 0; 3 0], [1; 2; 3], [], solver{1}), ...
        'sootMosaic:LSQ:Rank');
end
end

function kkt_near_dependent(kkt)
% Nearly equal columns with an exact solution (condition number about 2e6)
e = 2^-20;
a = [ones(4, 1), ones(4, 1)+e*[1; -1; 1; -1]];
r = [1; 1; -1; -1]/8; target = [3; 5];
b = a*target-r;
check(isequal(a'*r, [0; 0]) && isequal(b+r, a*target));
x = INV.LSQ(a, b);
near(a*x, a*target, 1e-12);
near(norm(a*x-b)^2/2, 1/32, 1e-12);
% The solution error grows with the square of the condition number
near(x, target, 1e-4);
check(kkt(a, b, target) && kkt(a, b, x));
[~, ~, v] = svd(a);
% A small error along the weak direction passes, as an approximate KKT...
    % ...point need not be accurate in every coordinate
check(kkt(a, b, target+1e-3*v(:, 2)));
check(~kkt(a, b, target+4*v(:, 2)) && ~kkt(a, b, target+1e-6*v(:, 1)));
end

function kkt_inaccurate(kkt)
% Feasible candidates with defects well beyond their allowances
[a, b] = hadamard_system();
check(~kkt(a, b, [2+1e-9; 0; 1; 0]));
check(~kkt(a, b, [2; 0; 0; 0]));
check(~kkt(a, b, [2; .5; 1; 0]));
check(~kkt(a, b, [2; 0; 1; -1e-300]));
end

function kkt_arithmetic(kkt)
% Non-finite or misshaped inputs and overflow are refused, tiny data are...
    % ...rescaled before the gradient underflows, wide row scales pass
check(~kkt(eye(2), [1; 1], [NaN; 1]) && ~kkt(eye(2), [1; 1], [Inf; 1]));
check(~kkt(eye(2), [1; 1], [1 1]) && ~kkt([Inf 0; 0 1], [1; 1], [1; 1]));
check(~kkt(eye(2), [NaN; 1], [1; 1]) && ~kkt(single(eye(2)), [1; 1], [1; 1]));
[pass, detail] = kkt(1e300*[1 1; 1 2; 1 3], 1e300*ones(3, 1), [1e10; 1e10]);
check(~pass && isempty(detail.allowance));
a = 2^-600*[1 0; 0 1; 1 1]; b = 2^-600*[1; 2; 0];
check(relative_gradient(a, b, [0; 0]) <= 1e-8);
check(~kkt(a, b, [0; 0]) && kkt(a, b, [0; 1]));
% A small bound product is not lost before it meets a large factor
gamma_10 = 10*eps/2/(1-10*eps/2);
a = diag([1, 2^-1070]);
[pass, detail] = kkt(a, [0; 2^1000], [1; 0]);
check(~pass && detail.solve_term(2) >= gamma_10*2^-69);
check(kkt(a, [1; 0], [1; 0]));
% A product that would underflow before a large factor refuses the check,...
    % ...also where the rest of the bound is large
check(~kkt([1 0; 0 1; 0 0], 2^-1060*[1; 1; 0], 2^-1060*[1; 1]));
check(~kkt([1 0; 0 1; 0 0], [2^-1060; 1; 0], [2^-1060; 1]));
% Diagnostics return to the given units although the squared scale overflows
[pass, detail] = kkt(2^-600, 2^400, 2^1000);
check(pass && detail.allowance > 1e-75 && detail.allowance < 1e-74);
rng(74, 'twister');
a = 2.^(60*rand(12, 1)-30).*rand(12, 5);
[q, r] = qr(a, 0);
target = [1; 0; 2; 0; 3];
b = a*target-q*(r'\[0; 1; 0; 2; 0])-null(a')*randn(7, 1);
x = INV.LSQ(a, b);
check(kkt(a, b, x) && kkt(a, b, target));
near(x, target, 1e-6);
end

function lsq_compatibility()
% Solves that the relative gradient test admits keep their outputs bit for...
    % ...bit, as recorded before the KKT check was added, retries included
a = [1 1; 0 1; 1 0; 0 1]; b = [0; 1; 0; 0];
starts = {[], [], [-10; -10]};
solvers = {'non-neg', 'trust-region-reflective', 'interior-point'};
for k = 1:3
    [x, d, info] = INV.LSQ(a, b, starts{k}, solvers{k});
    check(isequal(x, [0; 0.33333333333333331]));
    admitted(d, info, .5, 1.1102230246251565e-16);
end
[x, d, info] = INV.LSQ(a, b, [], 'algebraic');
check(isequal(x, [-0.19999999999999998; 0.40000000000000002]));
check(isequal(d, [0.40000000000000008 -0.19999999999999998 ...
    0.60000000000000009 -0.20000000000000004; 0.19999999999999998 ...
    0.40000000000000002 -0.20000000000000004 0.40000000000000002]));
check(isequal(fieldnames(info), {'active_share_1'; 'optimality_1'}));
check(info.active_share_1 == .5 && info.optimality_1 == 0.19999999999999998);
expected = {[0; 0.71919889288312788; 0.41055504552202515; 0; ...
    0.20795746046100763; 0.088559731413271087], ...
    [0; 0.091835292259228027; 0; 0; 0; 0], ...
    [0.76311613886304785; 0; 0.11361027513126347; 0; ...
    0.23303368100122984; 0]};
shares = [1/3, 5/6, .5];
values = [3.4880533871514708e-16, 4.8001122130624409e-17, ...
    1.7839408419574485e-16];
solvers = solvers([1 3 2]);
for k = 1:3
    rng(40+k, 'twister');
    [x, d, info] = INV.LSQ(randn(10, 6), randn(10, 1), [], solvers{k});
    check(isequal(x, expected{k}));
    admitted(d, info, shares(k), values(k));
end
x = INV.TIKHONOV(eye(3), [1; 2; 1], 1, [2 2], 3, 2, .01);
check(isequal(x, [0.90806284441799134; 1.9584799942532867; ...
    0.90806284441799145]));
end

function admitted(d, info, share, value)
% Outputs of a constrained solve, with the two-field info of INV.LSQ
check(isempty(d) && isequal(fieldnames(info), ...
    {'active_share_1'; 'optimality_1'}));
check(info.active_share_1 == share && info.optimality_1 == value);
end

function lsq_sequence(admit, kkt)
% The solve sequence of INV.LSQ driven by scripted solver candidates on an...
    % ...exact system with solution 2^-69
a = [2^29; 0]; b = [2^-40; 1];
best = 2^-69; near_best = (1+2^-12)*best;
measure = @(x) relative_gradient(a, b, x);
check(measure(near_best) == 2^-23 && measure(best) == 0);
check(kkt(a, b, near_best) && ~kkt(a, b, 2*best));
% A first candidate that passes is returned without a retry
check(admit(a, b, @() best, @unexpected, measure) == best);
% The retry follows a first refusal and its result is returned, although...
    % ...the first candidate would pass the KKT test
check(admit(a, b, @() near_best, @() best, measure) == best);
% A retry refused by the relative gradient test is admitted by the KKT test
check(admit(a, b, @() 2*best, @() near_best, measure) == near_best);
% A retry refused by both raises the existing identifier
expect(@() admit(a, b, @() near_best, @() 2*best, measure), ...
    'sootMosaic:LSQ:Optimality');
end

function x = unexpected()
% A solver response that must not be requested
x = [];
check(false);
end

function kkt_saved_scale(kkt, admit)
% Column norms and data at the scales of whitened kernels with prior...
    % ...rows, exact solution 2^-69 in every coordinate. Its multiples are...
    % ...refused by the checker and by the solve sequence
a = 2^29*[eye(93); zeros(66, 93)];
b = [2^-40*ones(93, 1); zeros(63, 1); 1; 1; 2];
best = 2^-69*ones(93, 1);
check(kkt(a, b, best));
for factor = [.5, 2, 10]
    check(~kkt(a, b, factor*best));
end
expect(@() admit(a, b, @() 10*best, @() 10*best, ...
    @(x) relative_gradient(a, b, x)), 'sootMosaic:LSQ:Optimality');
x = INV.LSQ(a, b);
check(max(abs(x./best-1)) < 1e-12);
end

function [a, b, target] = hadamard_system()
% Exact KKT system with solution [2; 0; 1; 0] and gradient [0; 3; 0; .5]
h = hadamard(8);
a = h(:, 1:4); target = [2; 0; 1; 0];
r = a*[0; 3; 0; .5]/8+h(:, 5:8)*[1; -2; .5; .25];
b = a*target-r;
check(isequal(a'*r, [0; 3; 0; .5]));
end

function value = relative_gradient(a, b, x)
% Relative gradient measure of INV.LSQ, restated for candidates the solver...
    % ...does not produce and for the scripted solve sequence
g = a'*(a*x-b);
free = x > 0;
g(~free) = min(g(~free), 0);
value = max(norm(g, Inf)/max(1, norm(a'*b, Inf)), ...
    max(0, -min(x))/max(1, norm(x, Inf)));
end

function [best, objective] = strict_faces(a, b)
% Minimum over faces whose least-squares solution is strictly positive on...
    % ...the face, by QR, which holds the nonnegative minimizer
n = size(a, 2); best = zeros(n, 1); objective = norm(b)^2/2;
for code = 1:2^n-1
    free = logical(bitget(code, 1:n));
    [q, r] = qr(a(:, free), 0);
    x = zeros(n, 1);
    x(free) = r\(q'*b);
    if all(x(free) > 0) && norm(a*x-b)^2/2 < objective
        best = x; objective = norm(a*x-b)^2/2;
    end
end
end

function f = private_function(name, folder)
% Handle to a copy of a private +INV helper in the temporary folder, which...
    % ...tests the shipped file outside the package
target = fullfile(folder, 'private_copy');
if ~isfolder(target), mkdir(target); end
copyfile(fullfile(fileparts(fileparts(mfilename('fullpath'))), '+INV', ...
    'private', [name '.m']), target);
addpath(target);
f = str2func(name);
end

function remove_copies(folder)
% Removing the copied helpers from the path, then the temporary folder
copies = fullfile(folder, 'private_copy');
if contains(path, copies), rmpath(copies); end
rmdir(folder, 's');
end

function best = enumerate_faces(a, b)
n = size(a, 2); best = zeros(n, 1); objective = Inf;
for code = 0:2^n-1
    free = logical(bitget(code, 1:n));
    x = zeros(n, 1);
    if any(free), x(free) = a(:, free)\b; end
    if all(x >= -1e-12) && norm(a*x-b)^2 < objective
        best = x; objective = norm(a*x-b)^2;
    end
end
end

function expect(action, identifier)
try
    action();
catch err
    check(strcmp(err.identifier, identifier));
    return
end
check(false);
end

function near(a, b, tolerance)
check(isequal(size(a), size(b)) && all(isfinite(a(:))) && ...
    max(abs(a(:)-b(:))) <= tolerance*max(1, max(abs(b(:)))));
end

function check(pass)
if ~isscalar(pass) || ~pass
    error('sootMosaic:QA:InvSolversFailed', ...
        'Unexpected synthetic result.');
end
end
