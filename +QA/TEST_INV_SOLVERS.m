function report = TEST_INV_SOLVERS()
% "TEST_INV_SOLVERS" checks inversion operators using synthetic inputs.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     report: One name and pass flag per case. Failures raise...
%         ...sootMosaic:QA:InvSolversFailed. Random cases use fixed seeds.
%         ...The private KKT checker, solve sequence, acceptance measure...
%         ...and block-exchange solver of INV.LSQ are tested through...
%         ...copies in a temporary folder, removed afterwards
% ----------------------------------------------------------------------- %
% Method: Sipkens et al. (2020, part II, Eqs. 26, 38, 42-46);
%     ...Huckle and Sedlacek (2012, Eqs. 1-2); Twomey (1975, Eq. 7);
%     ...Markowski (1987, Eq. 7); Bardsley and Fox (2012); Boyd and...
%     ...Vandenberghe (2004, Sec. 5.5.3); Higham (2002, Lemma 3.1);...
%     ...Portugal et al. (1994); Lawson and Hanson (1974, Ch. 23); Kim...
%     ...and Park (2011, Algorithm 1); Bro and de Jong (1997).

folder = tempname;
mkdir(folder);
remove_folder = onCleanup(@() remove_copies(folder));
kkt = private_function('lsq_kkt', folder);
admit = private_function('lsq_admit', folder);
block = private_function('lsq_block', folder);
measure = private_function('lsq_measure', folder);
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
    @zero_observations, @() block_agreement(block), ...
    @() block_degenerate(block, kkt), ...
    @() block_ill_conditioned(block, kkt), ...
    @() block_starts(block), @lsq_retry_notice, ...
    @() block_scales(block), @() block_limit(block), ...
    @() block_rank_deficient(block, kkt), @lsq_starts, ...
    @() block_stalled(block), @() block_inexact(block), ...
    @() block_mixed_sizes(block, kkt), ...
    @() lsq_scale_free(admit, measure, kkt), ...
    @() block_small_compat(block), @() block_reentry(block), ...
    @() block_budget_class(block), @() block_direct_converged(block, kkt)};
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
    'zero observations on responding rows', ...
    'block exchanges against the built-in solver', ...
    'block exchanges on degenerate systems', ...
    'block exchanges on an ill-conditioned system', ...
    'warm and cold starts of the block exchanges', ...
    'notice of a retried nonnegative solve', ...
    'block exchanges at extreme scales', ...
    'step limit of the single steps', ...
    'dependent columns without prior rows', ...
    'start input of the nonnegative entry', ...
    'single steps that stall', ...
    'inputs outside exact scaling', ...
    'small coordinates beside large ones', ...
    'acceptance measure free of scale', ...
    'small coordinates at one single step per column', ...
    'free set that is entered again', ...
    'integer step budget', 'direct solve of converged results'};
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
    % ...exact system with solution (2^-69, 1). The second column fits the...
    % ...second row, whose data count in the KKT allowance as the size of the...
    % ...solution
a = [2^29 0; 0 1]; b = [2^-40; 1];
best = [2^-69; 1]; near_best = [(1+2^-12)*2^-69; 1]; twice = [2^-68; 1];
measure = @(x) relative_gradient(a, b, x);
check(measure(near_best) == 2^-23 && measure(best) == 0);
check(kkt(a, b, near_best) && ~kkt(a, b, twice));
% A first candidate that passes is returned without a retry
check(isequal(admit(a, b, @() best, @unexpected, measure), best));
% The retry follows a first refusal and its result is returned, although...
    % ...the first candidate would pass the KKT test
check(isequal(admit(a, b, @() near_best, @() best, measure), best));
% A retry refused by the relative gradient test is admitted by the KKT test
check(isequal(admit(a, b, @() twice, @() near_best, measure), near_best));
% A retry refused by both raises the existing identifier
expect(@() admit(a, b, @() near_best, @() twice, measure), ...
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

function block_agreement(block)
% Small well-conditioned systems, where the built-in solver gives the same...
    % ...solution and the same free set
rng(75, 'twister');
for k = 1:60
    a = randn(8+mod(k, 30), 2+mod(k, 7)); b = randn(size(a, 1), 1);
    if mod(k, 2) == 0, b = a*abs(randn(size(a, 2), 1))+.1*b; end
    [x, state] = block(a, b);
    reference = lsqnonneg(a, b, optimset('Display', 'off'));
    check(state.converged_1 && all(x >= 0) && isequal(x > 0, reference > 0));
    check(state.direct_1 == any(x > 0));
    near(x, reference, 1e-13);
    near(INV.LSQ(a, b), reference, 1e-13);
end
% Square, wide and single-column systems
near(block(eye(3), [1; -2; 3]), [1; 0; 3], 1e-15);
near(block([2; 1], [1; 3]), 1, 1e-15);
check(block([2; 1], [-1; -3]) == 0);
a = [1 0 1; 0 1 1]; x = block(a, [1; 2]);
check(all(x >= 0));
near(a*x, [1; 2], 1e-14);
end

function block_degenerate(block, kkt)
% An all-zero solution, no coordinate on the bound, a zero column,...
    % ...duplicate columns and a rank-deficient matrix with prior rows
a = [1 0; 0 1; 1 1];
[x, state] = block(a, -[1; 2; 3]);
check(isequal(x, [0; 0]) && state.converged_1 && state.exchange_count == 0);
[x, state] = block(a, zeros(3, 1));
check(isequal(x, [0; 0]) && state.converged_1);
h = hadamard(8);
a = h(:, 1:3)+h(:, [2 3 1])/4; target = [1; 2; 3];
b = a*target+h(:, 5:8)*[1; -1; .5; 2];
[x, state] = block(a, b);
check(state.converged_1 && state.exchange_count == 1 && state.direct_1);
near(x, target, 1e-14);
% A zero column stays on the bound and leaves the other columns as they are
a = [1 0 1; 2 0 0; 3 0 1; 1 0 2]; b = [1; 2; 2; 1];
x = block(a, b);
check(x(2) == 0 && kkt(a, b, x));
near(x([1 3]), lsqnonneg(a(:, [1 3]), b), 1e-14);
% Duplicate columns share one fit, the solution is not unique
a = [1 1 0; 2 2 1; 3 3 1; 1 1 4]; b = [2; 3; 7; 5];
[x, state] = block(a, b);
reference = lsqnonneg(a(:, [1 3]), b);
check(state.converged_1 && ~state.direct_1 && all(x >= 0) && kkt(a, b, x));
near(a*x, a(:, [1 3])*reference, 1e-14);
near([x(1)+x(2); x(3)], reference, 1e-14);
% Rank one with prior rows of full rank
a = [[1 1; 2 2; 3 3]; 1e-3*eye(2)]; b = [1; 2; 3; 0; 0];
x = block(a, b);
near(x, lsqnonneg(a, b), 1e-13);
near(INV.LSQ(a, b), x, 1e-15);
check(kkt(a, b, x) && relative_gradient(a, b, x) <= 1e-8);
a = [[1 -1; 2 -2; 3 -3]; 1e-3*eye(2)];
x = block(a, b);
check(x(1) > 0 && x(2) == 0 && kkt(a, b, x));
end

function block_ill_conditioned(block, kkt)
% A smoothing kernel with weak difference rows (condition number above...
    % ...1e9), judged by the optimality conditions themselves. Both the...
    % ...block exchanges and the single steps take part
[a, b] = kernel_system();
check(cond(a) > 1e9);
[x, state] = block(a, b);
g = a'*(a*x-b);
tolerance = 1e-10*norm(a)*(norm(a)*norm(x)+norm(b));
check(strcmp(state.status, 'converged') && state.converged_1);
check(all(x >= 0) && any(x == 0) && any(x > 0));
check(state.exchange_count > 0 && state.step_count > 0);
check(all(abs(g(x > 0)) <= tolerance) && all(g(x == 0) >= -tolerance));
check(relative_gradient(a, b, x) <= 1e-8 && kkt(a, b, x));
% The objective does not exceed that of the built-in solver beyond rounding
reference = lsqnonneg(a, b, optimset('Display', 'off'));
check(norm(a*x-b)^2 <= norm(a*reference-b)^2*(1+1e-12));
near(INV.LSQ(a, b), x, 1e-15);
end

function block_starts(block)
% Starts on the solution, beside it, on every column, on a random set and...
    % ...below zero give the solution of the empty start
rng(77, 'twister');
for k = 1:20
    a = randn(12+k, 3+mod(k, 6)); b = randn(size(a, 1), 1);
    n = size(a, 2);
    cold = block(a, b);
    starts = {cold, cold+abs(randn(n, 1)), ones(n, 1), rand(n, 1) > .5, ...
        zeros(n, 1), -ones(n, 1), randn(n, 1)};
    for j = 1:numel(starts)
        [x, state] = block(a, b, double(starts{j}));
        check(state.converged_1);
        near(x, cold, 1e-13);
    end
    [~, state] = block(a, b, cold);
    check(state.exchange_count == 0);
    near(INV.LSQ(a, b, starts{2}), cold, 1e-13);
end
% A start on one of two duplicate columns keeps the shared fit
a = [1 1 0; 2 2 1; 3 3 1; 1 1 4]; b = [2; 3; 7; 5];
cold = block(a, b);
[x, state] = block(a, b, [0; 1; 1]);
check(state.converged_1 && x(1) == 0 && x(2) > 0);
near(a*x, a*cold, 1e-14);
end

function lsq_retry_notice()
% An admitted first candidate raises no warning. A solve without a...
    % ...candidate raises sootMosaic:LSQ:Retry before the built-in solver,...
    % ...whose result goes through the relative gradient test and, where...
    % ...that refuses it, the columnwise KKT test
[a, b] = hadamard_system();
lastwarn('');
INV.LSQ(a, b);
[~, identifier] = lastwarn;
check(isempty(identifier));
saved = warning('off', 'sootMosaic:LSQ:Retry');
restore = onCleanup(@() warning(saved));
expect(@() INV.LSQ([2^-600; 0], [2^500; 0]), 'sootMosaic:LSQ:Optimality');
[~, identifier] = lastwarn;
check(strcmp(identifier, 'sootMosaic:LSQ:Retry'));
end

function block_scales(block)
% Systems far below and far above one, large data outside the column...
    % ...space, and scales that the gradient test cannot certify
a = 2^-600*[1; 0];
[x, state] = block(a, a);
check(x == 1 && strcmp(state.status, 'converged') && state.direct_1);
check(INV.LSQ(a, a) == 1);
for scale = [2^-600, 2^600]
    a = scale*[1 0; 0 1; 1 1]; b = scale*[1; 2; 3];
    [x, state] = block(a, b);
    check(strcmp(state.status, 'converged') && state.direct_1);
    near(x, [1; 2], 1e-15);
    near(INV.LSQ(a, b), [1; 2], 1e-15);
end
% Unequal scales of a and b with a representable solution
[x, state] = block(2^450*[1; 1], 2^-450*[1; 1]);
check(abs(x*2^900-1) < 1e-15 && strcmp(state.status, 'converged'));
[x, state] = block(2^-450*[1; 1], 2^450*[1; 1]);
check(abs(x*2^-900-1) < 1e-15 && strcmp(state.status, 'converged'));
% Data outside the column space do not hide a descent gradient
[x, state] = block([2^-30; 0], [1; 2^50]);
check(x == 2^30 && strcmp(state.status, 'converged'));
lastwarn('');
x = INV.LSQ([1; 0], [1; 2^50]);
[~, identifier] = lastwarn;
check(x == 1 && isempty(identifier));
% A solution beyond the range of the given units ends without...
    % ...convergence, from either start
starts = {[], 1};
for k = 1:2
    [x, state] = block([2^-600; 0], [2^500; 0], starts{k});
    check(x == 0 && strcmp(state.status, 'numerical') && ...
        ~state.converged_1 && ~state.direct_1);
end
end

function block_limit(block)
% The step limit, reached with no single step allowed. The last feasible...
    % ...iterate comes back without convergence
[a, b] = kernel_system();
[x, state] = block(a, b, [], 0);
check(strcmp(state.status, 'step-limit') && ~state.converged_1);
check(~state.direct_1 && all(isfinite(x)) && all(x >= 0));
best = block(a, b);
check(norm(a*x-b) > norm(a*best-b));
% The budget is a finite nonnegative real scalar. A fraction is not...
    % ...rounded, a twentieth of a step per column lets two coordinates...
    % ...enter here
[~, state] = block(a, b, [], .05);
check(strcmp(state.status, 'step-limit') && state.step_count >= 2);
% A budget whose total limit is not finite or leaves no room below 2^53...
    % ...for the count is refused as well, a large one that fits is not
refused = {NaN, Inf, -1, [1 2], 'a', 1i, true, realmax, flintmax, ...
    flintmax/size(a, 2)};
expect(@() block(1, 1, [], flintmax), 'sootMosaic:LSQ:Steps');
for k = 1:numel(refused)
    expect(@() block(a, b, [], refused{k}), 'sootMosaic:LSQ:Steps');
end
[~, state] = block(a, b, [], 1e6);
check(strcmp(state.status, 'converged'));
end

function block_stalled(block)
% A column that repeats its neighbour up to 2^-51 keeps a descent gradient...
    % ...on the bound, while its solve returns it at zero. The single...
    % ...steps of the kernel system end, and the status tells
[a, b] = kernel_system();
a = blkdiag(a, [1 1; 0 2^-51]);
b = [b; 1; 2^10];
[x, state] = block(a, b);
check(strcmp(state.status, 'stalled') && ~state.converged_1);
check(~state.direct_1 && state.step_count > 0);
check(all(isfinite(x)) && all(x >= 0));
% The twins share the fit of their row. Which of them is at zero rests...
    % ...with the pivoting of the solve
check(abs(x(41)+x(42)-1) < 1e-12 && (x(41) == 0 || x(42) == 0));
g = a'*(a*x-b);
check(any(x == 0 & g < 0));
end

function block_inexact(block)
% Inputs whose scaling by powers of two would lose entries, or that are...
    % ...not finite, end as numerical. Rows without response do not count
a = [2^-600; 0];
cases = {[2^-600; 2^600], [2^-600; 1]};
for k = 1:2
    [x, state] = block(a, cases{k});
    check(x == 1 && strcmp(state.status, 'converged') && state.direct_1);
    lastwarn('');
    x = INV.LSQ(a, cases{k});
    [~, identifier] = lastwarn;
    check(x == 1 && isempty(identifier));
end
[x, state] = block([1; 0], [1; 2^500]);
check(x == 1 && strcmp(state.status, 'converged'));
[x, state] = block([1; 2^-600], [1; 2^500]);
check(abs(x-1) < 1e-15 && strcmp(state.status, 'converged'));
a = 2^-1060*[3; 5];
[x, state] = block(a, a);
check(abs(x-1) < 1e-15 && strcmp(state.status, 'converged'));
% Data and matrix entries too far apart for one power of two
refused = {[1; 1], [2^-600; 2^600]; ...
    [2^600 0; 0 2^-600; 0 0], [2^600; 2^-600; 1]; ...
    [1; 2^-1020], [2^-1000; 1]; ...
    Inf, 0; 0, NaN; [1 NaN; 0 1], [1; 1]};
for k = 1:size(refused, 1)
    [x, state] = block(refused{k, 1}, refused{k, 2});
    check(strcmp(state.status, 'numerical') && ~state.converged_1);
    check(~any(x) && ~state.direct_1);
end
% The entry warns and returns what the built-in solver gives
a = [1; 1]; b = [2^-600; 2^600];
saved = warning('off', 'sootMosaic:LSQ:Retry');
restore = onCleanup(@() warning(saved));
lastwarn('');
x = INV.LSQ(a, b);
[~, identifier] = lastwarn;
check(strcmp(identifier, 'sootMosaic:LSQ:Retry'));
check(isequal(x, lsqnonneg(a, b, optimset('Display', 'off'))));
% Arithmetic and rounding bound are those of binary64. Another class...
    % ...ends as numerical, a sparse double array is solved, and the...
    % ...entry keeps the refusal of the built-in solver for single input
other = {single([2; 1]), single([1; 3]); int32([2; 1]), [1; 3]; ...
    [2; 1], single([1; 3]); [2; 1], [1; 3] > 0};
for k = 1:size(other, 1)
    [x, state] = block(other{k, 1}, other{k, 2});
    check(isa(x, 'double') && isequal(x, 0));
    check(strcmp(state.status, 'numerical') && ~state.direct_1);
end
check(isequal(block(sparse([2; 1]), sparse([1; 3])), block([2; 1], [1; 3])));
raised = false;
try
    INV.LSQ(single([1 0; 0 1; 1 1]), single([1; 2; 3]));
catch
    raised = true;
end
check(raised);
end

function block_rank_deficient(block, kkt)
% Dependent columns without prior rows. The fit is unique, the solution...
    % ...is not, and the public entry keeps its rank refusal
quiet = optimset('Display', 'off');
systems = {[1 2 3; 2 4 6; 1 1 1; 0 1 2; 1 0 -1], [1; 3; 2; 1; 0]; ...
    ones(4, 3), [1; 2; 3; 4]; ...
    [1 2 0 1; 0 1 1 1], [1; 1]; ...
    [1 -1 2; 2 -2 4; 3 -3 6; 1 -1 2], [1; 2; 3; 2]};
for k = 1:size(systems, 1)
    a = systems{k, 1}; b = systems{k, 2};
    [x, state] = block(a, b);
    check(strcmp(state.status, 'converged') && all(x >= 0) && kkt(a, b, x));
    near(a*x, a*lsqnonneg(a, b, quiet), 1e-13);
    if size(a, 1) >= size(a, 2)
        expect(@() INV.LSQ(a, b), 'sootMosaic:LSQ:Rank');
    end
end
% Large data on rows without response do not hide the shared gradient
[x, state] = block([1 1; 0 0; 0 0], [1; 2^50; 0]);
check(strcmp(state.status, 'converged') && all(x >= 0));
check(abs(x(1)+x(2)-1) < 1e-15);
% Nor do large data outside the column space on rows with response. The...
    % ...shared fit is one part in 2^50 of the data, which leaves it a...
    % ...few bits, enough to round to its exact value of one. The error...
    % ...of the solve is then a gradient far beyond an allowance that...
    % ...follows the reachable data, so a twin at zero ends as stalled
[x, state] = block([1 1; 1 1], [2^50+1; 1-2^50]);
check(any(strcmp(state.status, {'converged', 'stalled'})) && all(x >= 0));
check(abs(x(1)+x(2)-1) < .5);
end

function block_mixed_sizes(block, kkt)
% A coordinate far smaller than its neighbour. With one coordinate per row...
    % ...the solve is exact, and the small coordinate comes back exactly at...
    % ...the ratios 2^20 to 2^1000, as from the built-in solver. Up to 2^49...
    % ...an exchange frees it, beyond that a single step on its rounding bound
quiet = optimset('Display', 'off');
u = eps/2; eta = 10*u/(1-10*u);
for power = [20 40 49 50 60 1000]
    for small = 1:2
        b = [2^power; 2^power];
        b(small) = 1;
        [x, state] = block(eye(2), b);
        check(isequal(x, b) && strcmp(state.status, 'converged'));
        check(state.direct_1 && state.exchange_count == 1 && ...
            state.step_count == (power >= 50));
        check(isequal(lsqnonneg(eye(2), b, quiet), b));
        check(isequal(INV.LSQ(eye(2), b), b));
    end
end
b = [1; 2; 2^50; 3; 2^-3];
[x, state] = block(eye(5), b);
check(isequal(x, b) && strcmp(state.status, 'converged'));
check(state.exchange_count == 1 && state.step_count == 2);
% Columns that share no row, solved by a factorization that mixes the...
    % ...rows. The columns are orthogonal and the data consistent, so the...
    % ...error of the small coordinate is its gradient over its squared...
    % ...column norm. At every ratio the result has to pass the...
    % ...columnwise KKT test, and that error has to stay inside the...
    % ...allowance of the test, also where the allowance exceeds the value
a = [3 0; 4 0; 0 5; 0 12];
for power = [20 40 50 60]
    for small = 1:2
        target = [2^power; 2^power];
        target(small) = 1;
        columns = a(:, [small, 3-small]);
        b = columns*target;
        [x, state] = block(columns, b);
        check(strcmp(state.status, 'converged') && all(x >= 0));
        check(abs(x(3-small)/2^power-1) < 1e-15);
        check(isequal(INV.LSQ(columns, b), x));
        [accepted, detail] = kkt(columns, b, x);
        check(accepted && abs(x(small)-1) <= ...
            detail.allowance(small)/norm(columns(:, small))^2);
    end
end
% Columns that share every row. An exchange frees the small coordinate...
    % ...while its gradient exceeds the allowance. From 2^50 the gradient...
    % ...is inside the allowance and inside its rounding bound, so the...
    % ...coordinate stays on the bound. The stored data keep half of it at...
    % ...2^53, where one of 2^53 + 1 and 1 - 2^53 is rounded, and nothing...
    % ...of it from 2^54
columns = hadamard(8);
columns = columns(:, 1:2);
k = 2*(8+2+2);
for power = [20 40 50 53 54 60]
    for small = 1:2
        target = [2^power; 2^power];
        target(small) = 1;
        b = columns*target;
        [x, state] = block(columns, b);
        check(strcmp(state.status, 'converged') && all(x >= 0));
        check(state.exchange_count == 1 && state.step_count == 0);
        check(abs(x(3-small)/2^power-1) < 1e-15);
        [accepted, detail] = kkt(columns, b, x);
        check(accepted);
        g = columns'*(columns*x-b);
        if power < 50
            check(abs(x(small)-1) <= detail.allowance(small)/8);
        elseif power < 54
            descent = 8-4*(power == 53);
            bound = k*u/(1-k*u)*(abs(columns(:, small))'* ...
                (abs(b)+abs(columns)*x));
            check(x(small) == 0 && g(small) == -descent && descent < bound);
            check(descent < eta*norm(columns(:, small))*norm(b));
        else
            check(isequal(b, columns(:, 3-small)*2^power));
            check(x(small) == 0 && g(small) == 0);
        end
    end
end
% Twin columns that the solve cannot tell apart. The second asks on its...
    % ...rounding bound alone, inside the allowance, and the result is...
    % ...converged whichever twin carries the fit. From the empty start the...
    % ...twins share the fit and the objective is that of the built-in solver
a = [1 1 0; 0 2^-60 0; 0 0 1]; b = [1; 2^20; 2^70];
[x, state] = block(a, b, [1; 0; 1]);
check(strcmp(state.status, 'converged') && all(x >= 0));
check(state.step_count > 0 && abs(x(1)+x(2)-1) <= 2^-39);
check(abs(x(3)/2^70-1) < 1e-15);
[x, state] = block(a, b);
check(strcmp(state.status, 'converged') && all(x >= 0));
check(abs(x(1)+x(2)-1) <= 2^-39 && abs(x(3)/2^70-1) < 1e-15);
best = lsqnonneg(a, b, quiet);
check(norm(a*x-b) <= norm(a*best-b)*(1+1e-15));
% With small data on the third row the same gradient is beyond the...
    % ...allowance. A twin that its solve returns at exactly zero is tested...
    % ...like a bound coordinate, also while it is still marked free, so...
    % ...the result is stalled, or converged with the fit on the second twin
b = [1; 2^20; 1];
starts = {ones(3, 1), [1; 0; 1], []};
for k = 1:numel(starts)
    [x, state] = block(a, b, starts{k});
    g = a'*(a*x-b);
    refused = strcmp(state.status, 'stalled') && x(2) == 0 && g(2) < 0;
    resolved = strcmp(state.status, 'converged') && x(1) == 0 && ...
        abs(x(2)-1) <= 2^-39;
    check(all(x >= 0) && (refused || resolved));
end
end

function lsq_scale_free(admit, measure, kkt)
% The measure of the acceptance test keeps its value under powers of two...
    % ...of a and b. A wrong point is refused at every scale, and the solve...
    % ...sequence cannot admit one because the system is small
quiet = optimset('Display', 'off');
[a, b, target] = hadamard_system();
wrong = target+[2^-20; 0; 0; 0];
value = measure(a, b, wrong);
check(value > 1e-8 && value == relative_gradient(a, b, wrong));
check(measure(a, b, target) == 0);
[x, ~, info] = INV.LSQ(a, b);
check(info.optimality_1 == measure(a, b, x));
powers = [-600 -17 0 17 600];
reported = [true true false false true];
for k = 1:5
    p = powers(k);
    for q = p+[-300 0 300]
        check(measure(pow2(a, p), pow2(b, q), pow2(wrong, q-p)) == value);
        check(measure(pow2(a, p), pow2(b, q), pow2(target, q-p)) == 0);
    end
    % x = 0 is wrong for a = b at every scale. The reported form accepts...
        % ...it where the gradient underflows or is small, and at 2^600,...
        % ...where a'b overflows
    check(measure(2^p, 2^p, 0) == 1 && measure(2^p, 2^p, 1) == 0);
    check((relative_gradient(2^p, 2^p, 0) <= 1e-8) == reported(k));
end
% A negative entry counts against the size of x, also in a small system
check(measure(eye(2), [2; 0], [2; -2^-10]) == 2^-11);
check(measure(eye(2), 2^-600*[2; 0], 2^-600*[2; -2^-10]) == 2^-11);
% With a'b zero the minimizer is zero and nothing else passes
a = [1 0; 0 1; 1 1];
check(measure(a, zeros(3, 1), [0; 0]) == 0);
check(isinf(measure(a, zeros(3, 1), [2^-1000; 0])));
% A sum that is only computed as zero is not taken for an exact zero, by...
    % ...cancellation or by underflow of the last product
check(isinf(measure([1; 1], [1; -1], 0)) && isinf(measure([1; 1], [1; -1], 1)));
check(isinf(measure([2^-400; 2^-400; 2^-950], [2^400; -2^400; 2^-150], 0)));
% No candidate, a candidate that is not finite and entries too far apart...
    % ...for one power of two get no verdict from this test
check(isinf(measure(a, [1; 2; 3], [])) && isinf(measure(a, [1; 2; 3], ...
    [NaN; 1])));
check(isinf(measure([1; 1], [2^-600; 2^600], 2^599)));
% Data on a row without response enter neither the measure nor the KKT...
    % ...test. The point 0.5 is not a minimizer for a = (1, 0), b = (1, 2^60),...
    % ...at any power of two, and the sequence refuses it
for p = [-600 0 600]
    for q = p+[-300 0 300]
        ap = pow2([1; 0], p); bp = pow2([1; 2^60], q); xp = pow2(.5, q-p);
        check(~kkt(ap, bp, xp));
        expect(@() admit(ap, bp, @() xp, @() xp, @(x) measure(ap, bp, x)), ...
            'sootMosaic:LSQ:Optimality');
    end
end
check(kkt([1; 0], [1; 2^60], 1) && ~kkt([1; 0], [1; 2^60], 0));
% A zero matrix has a constant objective
check(kkt(zeros(2, 2), [1; 2], [1; 0]) && ~kkt(zeros(2, 2), [1; 2], [-1; 0]));
% At extreme exponent range the sequence can refuse a correct point. Zero...
    % ...is the exact minimizer for a = 2^-600 (1, 1, 1), b = (2^500, -2^500,...
    % ...-2^-600). The measure cannot scale b exactly and the KKT test...
    % ...overflows, so the refusal is conservative
a = 2^-600*ones(3, 1); b = [2^500; -2^500; -2^-600];
check(isinf(measure(a, b, 0)) && ~kkt(a, b, 0));
expect(@() admit(a, b, @() 0, @() 0, @(x) measure(a, b, x)), ...
    'sootMosaic:LSQ:Optimality');
% The solve sequence with a first solve that gives no candidate. A retry...
    % ...that returns zero is refused at the small scale as at scale one,...
    % ...where the reported form accepts it at the small scale
scales = [2^-600, 1];
for k = 1:2
    a = scales(k)*[1; 0]; b = [scales(k); 1];
    judge = @(x) measure(a, b, x);
    expect(@() admit(a, b, @() [], @() 0, judge), ...
        'sootMosaic:LSQ:Optimality');
    check(admit(a, b, @() [], @() 1, judge) == 1);
    check((relative_gradient(a, b, 0) <= 1e-8) == (k == 1));
end
% Through the entry. Small data on a row with response beside large data...
    % ...on a row with almost none. Where the solvers reach no admitted...
    % ...point the entry raises its error, and it never returns zero
saved = warning('off', 'sootMosaic:LSQ:Retry');
restore = onCleanup(@() warning(saved));
for power = [20 1020]
    a = [1; 2^-power]; b = [2^(20-power); 1];
    best = (b(1)+2^-power)/(1+2^(-2*power));
    try
        x = INV.LSQ(a, b);
        check(abs(x/best-1) < 1e-15);
        check(power == 20 || lsqnonneg(a, b, quiet) > 0);
    catch err
        check(power == 1020 && ...
            strcmp(err.identifier, 'sootMosaic:LSQ:Optimality'));
    end
end
for scale = [2^-600, 1, 2^600]
    a = scale*[1 0; 0 1; 1 1]; b = scale*[1; 2; 3];
    near(INV.LSQ(a, b), [1; 2], 1e-15);
end
end

function block_small_compat(block)
% Systems with a coordinate far below its neighbour converge at one single...
    % ...step per column, whatever the start, with no more single steps than...
    % ...columns. This checks the compatibility of the entering rule with...
    % ...them, it does not pin the rule
a = [1 1 0; 0 2^-60 0; 0 0 1]; b = [1; 2^20; 2^70];
starts = {[], [1; 0; 1], ones(3, 1)};
for k = 1:numel(starts)
    [x, state] = block(a, b, starts{k}, 1);
    check(strcmp(state.status, 'converged') && all(x >= 0));
    check(state.step_count <= 3);
    check(abs(x(1)+x(2)-1) <= 2^-39 && abs(x(3)/2^70-1) < 1e-15);
end
for power = [20 50 60]
    b = [2^power; 1; 2^power; 2^-3];
    [x, state] = block(eye(4), b, [], 1);
    check(isequal(x, b) && strcmp(state.status, 'converged'));
    check(state.step_count <= 4);
end
end

function block_reentry(block)
% A coordinate inside its allowance leaves its free set and must be able to...
    % ...enter again onto another one. Here coordinate 1 asks with a gradient...
    % ...far above its rounding bound and inside its allowance after the...
    % ...first pass, and the exact answer needs it. The condition number of...
    % ...the matrix is below 50
a = [2 1 0 0; 1 0 -1/8 0; 0 0 1/8 0; 0 0 0 1/16];
b = [3; -2; 3; 2^60];
target = [1; 1; 24; 2^64];
[x, state] = block(a, b);
check(strcmp(state.status, 'converged') && all(x >= 0));
check(all(abs(x./target-1) < 1e-12));
end

function block_budget_class(block)
% An integer budget gives the result of the same double budget. Its product...
    % ...with the number of columns is formed in double, where an integer...
    % ...product could saturate (255 for uint8)
a = eye(300); b = [ones(299, 1); 2^60];
[x, state] = block(a, b, [], 1);
[xi, statei] = block(a, b, [], uint8(1));
check(strcmp(state.status, 'converged') && isequal(x, xi) && ...
    isequal(state, statei));
end

function block_direct_converged(block, kkt)
% These four systems return converged, nonnegative results accepted by the...
    % ...columnwise KKT test
[ak, bk] = kernel_system();
systems = {ak, bk; [2 1 0 0; 1 0 -1/8 0; 0 0 1/8 0; 0 0 0 1/16], ...
    [3; -2; 3; 2^60]; [1 1 0; 0 2^-60 0; 0 0 1], [1; 2^20; 2^70]; ...
    eye(5), [1; 2; 2^50; 3; 2^-3]};
for k = 1:size(systems, 1)
    [x, state] = block(systems{k, 1}, systems{k, 2});
    check(strcmp(state.status, 'converged') && all(x >= 0));
    check(kkt(systems{k, 1}, systems{k, 2}, x));
end
end

function lsq_starts()
% The non-neg solve of the public entry checks its start and does not use it
rng(78, 'twister');
a = randn(9, 4); b = randn(9, 1);
x = INV.LSQ(a, b);
check(isequal(INV.LSQ(a, b, -ones(4, 1)), x));
check(isequal(INV.LSQ(a, b, [1; -2; 0; 3]), x) && isequal(INV.LSQ(a, b, x), x));
expect(@() INV.LSQ(a, b, ones(3, 1)), 'sootMosaic:LSQ:Start');
expect(@() INV.LSQ(a, b, ones(1, 4)), 'sootMosaic:LSQ:Start');
expect(@() INV.LSQ(a, b, [1; NaN; 1; 1]), 'sootMosaic:LSQ:Start');
end

function [a, b] = kernel_system()
% Smoothing kernel with weak difference rows and two noisy peaks
n = 40;
grid_1 = (1:n)';
kernel = exp(-.5*((grid_1-grid_1')/4).^2);
a = [kernel; 1e-9*full(INV.TIKHONOV_LPR(1, n))];
truth = max(0, 1-abs(grid_1-12)/5)+2*max(0, 1-abs(grid_1-28)/3);
rng(76, 'twister');
b = [kernel*truth+1e-3*randn(n, 1); zeros(size(a, 1)-n, 1)];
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
% Relative gradient value with scales of at least one, as INV.LSQ reports...
    % ...it, restated for candidates the solver does not produce and for...
    % ...the scripted solve sequence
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
