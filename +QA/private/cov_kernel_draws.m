function rows = cov_kernel_draws()
% "cov_kernel_draws" defines coverage under kernel uncertainty.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     rows: Row of interval cases. Counts are simulated with a kernel drawn...
%         ...from synthetic term ranges and inverted with the Latin...
%         ...hypercube kernel Monte Carlo, the intervals mixing the draws by...
%         ...the law of total variance. The 2D density relation case waits...
%         ...for the ridge density code
% ----------------------------------------------------------------------- %
% Method: McKay et al. (1979) Latin hypercube design; Sipkens et al. (2020,...
%     ...part II, Eq. 26) for the conditional covariance; law of total...
%     ...variance over kernel draws; Wilson (1927) for the coverage counts.
% Reimplementation from the published methods. Synthetic values only.

lib = cov_lib();
% Lognormal dN/dlog10(d) of count n, median cmd and GSD gsd
ln = @(d, n, cmd, gsd) n/(sqrt(2*pi)*log10(gsd))* ...
    exp(-(log10(d)-log10(cmd)).^2/(2*log10(gsd)^2));
% Scenario with one lognormal phantom
spec = struct('window_nm', [15, 700], 'sheath_lpm', 2.5, ...
    'cells_per_decade', 32, 'grid_nm', [5, 3000], 'count', 1e5, ...
    'shape', @(d) ln(d, 1, 120, 1.7));
% Scenario with two modes and a skewed shape
spec2 = spec;
spec2.shape = @(d) ln(d, 0.67, 90, 1.55)+ln(d, 0.33, 220, 1.8);
% Cases of both scenarios, sharing one draw function
cases = lib.case('unimodal_kernel_error', ...
    'Unimodal phantom, kernel error in the data', {'N', 'GM', 'GSD'}, ...
    @(lv) prepare(spec, lv), @one_draw);
cases(2) = lib.case('skewed_soot_kernel_error', ...
    'Broad skewed soot, kernel error in the data', {'N', 'GM', 'GSD'}, ...
    @(lv) prepare(spec2, lv), @one_draw);
% Row of the kernel Monte Carlo
r = lib.row('kernel_monte_carlo', ...
    'Coverage with kernel error and the kernel Monte Carlo', 'both', ...
    'interval');
r.cases = cases;
rows = r;

    function sc = prepare(sp, lv)
        % Scenario and a pool of kernels, with the pool size from the level
        sc = lib.prepare(sp, lv);
        count = lib.level_value(lv, 'pool', 20);
        sc = lib.add_pool(sc, count, 4217, lib.level_value(lv, 'fine_pool', false));
    end

    function [h, info] = one_draw(sc, seed, ~)
        % Counts simulated with a kernel error and inverted with the pool
        o = lib.draw_kernel_error(sc, seed);
        out = lib.mc_statistics(sc, o, lib.screen(false, 0));
        truth = sc.truth;
        % Coverage of the three window statistics
        h = [lib.cover(out.interval(1, :), truth.N), ...
            lib.cover(out.interval(2, :), truth.GM), ...
            lib.cover(out.interval(3, :), truth.GSD)];
        info = struct('interval', out.interval);
    end
end
