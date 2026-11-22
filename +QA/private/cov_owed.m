function rows = cov_owed()
% "cov_owed" defines the campaign, population, charge and scan-response rows.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     rows: Rows of the validation catalog. Pooled family selection on a...
%         ...simulated campaign, shared calibration error through the group...
%         ...average, tandem scans with charge-state peaks and a...
%         ...misspecified peak fit (coverage of the whole-population GM and...
%         ...GSD, or withholding by the screen, with the CMD bias reported...
%         ...apart from the decision), the bootstrap population test, the...
%         ...charge-model sensitivity, mode, skewness, kurtosis and mass...
%         ...intervals and scan smearing
% ----------------------------------------------------------------------- %
% Method: Sipkens et al. (2020, part II, Eqs. 30-34) for the evidence of a...
%     ...prior family pooled over scans; DerSimonian and Laird (1986, Eqs....
%     ...2-4) and JCGM 100:2008 (Eq. G.2b) for the group average with a...
%     ...shared term; Sipkens et al. (2020, part I, Eq. 23) for central...
%     ...moments; Wiedensohler et al. (2012, Table A7) and the 3082 manual...
%     ...(Table B-3) for the charge models; Chen et al. (2024, Eqs. 22-26)...
%     ...for scan smearing; McKay et al. (1979) for the kernel draws;...
%     ...Wilson (1927) for coverage counts.
% Reimplementation from the published methods. Synthetic values only....
%     ...Rule rows without a published threshold use the coverage rule...
%     ...of config/main_inv/DEFAULTS.md, section 17, or report only.

lib = cov_lib();
% Lognormal dN/dlog10(d) of count n, median cmd and GSD gsd
ln = @(d, n, cmd, gsd) n/(sqrt(2*pi)*log10(gsd))* ...
    exp(-(log10(d)-log10(cmd)).^2/(2*log10(gsd)^2));
% Broad unimodal phantom of median 120 nm and GSD 1.7
broad = @(d) ln(d, 1, 120, 1.7);
% Shared scenario settings
base = struct('window_nm', [15, 700], 'sheath_lpm', 2.5, ...
    'cells_per_decade', 32, 'grid_nm', [5, 3000], 'shape', broad, ...
    'count', 1e5);
% Whole-distribution window (nm) with its grid
whole = struct('window_nm', [17, 800], 'sheath_lpm', 2.5, ...
    'cells_per_decade', 32, 'grid_nm', [10, 11000]);
% Tandem window (nm) and sheath flow (L/min), with 5e4 counts
tandem = struct('window_nm', [85, 580], 'sheath_lpm', 4.5, ...
    'cells_per_decade', 32, 'grid_nm', [5, 3000], 'count', 5e4);
% A scan whose population test and tail are taken as known, so that only...
%     ...the intervals of the statistics under test are scored
bypass = struct('population_test', struct('resolved_1', true, ...
    'rejected_1', false), 'one_population', ...
    struct('above_top_fraction_1', 0));
% Power-law density relation of 1000 kg/m^3 at 100 nm with an exponent of 3
relation = struct('form', 'power_law', 'calibrated_1', true, ...
    'rho_ref_kg_m3', 1000, 'dm_ref_nm', 100, 'exponent', 3);
z95 = 1.959963984540054; % z of the 95 percent interval (-)

% Rows are added one by one
rows = [];

% 1. Pooled family selection
def_ = lib.row('pooled_family_selection', ...
    'Pooled prior family selection on a simulated campaign', 'both', 'rule');
def_.run = @family_run;
rows = [rows, def_];

% 2. Shared calibration error through the group average
def_ = lib.row('shared_calibration_campaign', ...
    'Group average of a campaign with a shared kernel error', 'both', ...
    'interval');
def_.cases = lib.case('broad_unimodal_campaign', ...
    'Three scans sharing one drawn kernel error', {'N', 'GM'}, ...
    @(lv) shared_prepare(lv), @shared_draw);
rows = [rows, def_];

% 3. Tandem peaks with charge-state copies
def_ = lib.row('tandem_aac_charge_peaks', ...
    'Latent-population fit of tandem scans with charge-state peaks', ...
    'tandem', 'interval');
% Charge-state copies as key, name and population rows
specs = {'one_copy', 'One doubly charged copy at 15 percent', ...
    [1, 250, 1.12; 0.15, 380, 1.12]
    'two_copies', 'Two charge-state copies at 15 and 5 percent', ...
    [1, 250, 1.12; 0.15, 380, 1.12; 0.05, 480, 1.12]};
% One case per specification
for def_k = 1:size(specs, 1)
    def_spec = tandem;
    def_spec.shape = specs{def_k, 3};
    % Case with the statistics CMD and GSD and a limited draw count
    def_cases = lib.case(specs{def_k, 1}, specs{def_k, 2}, {'CMD', 'GSD'}, ...
        @(lv) lib.limit(lib.prepare(peak_spec(def_spec, lv), lv), lv), ...
        @peak_draw);
    if def_k == 1, def_.cases = def_cases; else, def_.cases(end+1) = def_cases; end
end
rows = [rows, def_];

% Interval row of the misspecified peak fit. The fitted CMD and GSD are...
%     ...scored against the GM and GSD of the whole population, and the...
%     ...screen is expected to withhold them when it detects the second...
%     ...population
def_ = lib.row('tandem_peak_misspecified', ...
    'One-lognormal peak fit of two close and of a skewed population', ...
    'tandem', 'interval');
held = struct('statistics', {{'CMD', 'GSD'}}, ...
    'reasons', {{'second population'}});
% Two close populations and a skewed one as key, name and population rows
specs = {'two_close', 'Two close populations at 230 and 270 nm', ...
    [0.5, 230, 1.12; 0.5, 270, 1.12]
    'skewed', 'Skewed population of 200 and 300 nm', ...
    [0.8, 200, 1.15; 0.2, 300, 1.3]};
for def_k = 1:size(specs, 1)
    def_spec = tandem;
    def_spec.shape = specs{def_k, 3};
    % Case with the statistics CMD and GSD, the screen and a draw limit
    def_cases = lib.case(specs{def_k, 1}, specs{def_k, 2}, {'CMD', 'GSD'}, ...
        @(lv) lib.limit(lib.with_screen(lib.prepare(def_spec, lv), lv), ...
        lv), @misspecified_draw, held);
    if def_k == 1, def_.cases = def_cases; else, def_.cases(end+1) = def_cases; end
end
rows = [rows, def_];

% 4. Population test
def_ = lib.row('second_population_test', ...
    'Detection and false rejection of the bootstrap population test', ...
    'both', 'rule');
def_.run = @population_run;
rows = [rows, def_];

% 5. Charge-model sensitivity
def_ = lib.row('charge_model_sensitivity', ...
    'Shift of statistics between the soft x-ray and the Kr-85 charge sets', ...
    'both', 'rule');
def_.run = @charge_run;
% The finite-shift check does not depend on the draw count
def_.evidence = 'deterministic';
rows = [rows, def_];

% 6. Mode, skewness, kurtosis and mass
def_ = lib.row('mode_skewness_kurtosis_mass', ...
    'Intervals of mode, skewness, kurtosis and mass on broad phantoms', ...
    'standalone', 'interval');
% Phantom of two modes
two = @(d) ln(d, 0.67, 90, 1.55)+ln(d, 0.33, 220, 1.8);
% Phantoms as key, name and number distribution over diameter (nm)
defs = {'unimodal', 'Unimodal, 120 nm', broad
    'skewed_soot', 'Broad skewed soot', two};
for def_k = 1:size(defs, 1)
    def_spec = base;
    def_spec.shape = defs{def_k, 3};
    % Case with the statistics mode, skewness, kurtosis and mass
    def_cases = lib.case(defs{def_k, 1}, defs{def_k, 2}, ...
        {'mode', 'skewness', 'kurtosis', 'mass'}, ...
        @(lv) lib.prepare(def_spec, lv), @shape_draw);
    if def_k == 1, def_.cases = def_cases; else, def_.cases(end+1) = def_cases; end
end
rows = [rows, def_];

% 7. Scan smearing
def_ = lib.row('smearing', ...
    'Inversion with and without the scan response operator', 'both', 'rule');
def_.run = @smear_run;
rows = [rows, def_];

% ====================================================================== %
    function spec = peak_spec(spec, lv)
        % Reduced levels fit the latent-population bootstrap of the peak...
        %     ...fit with fewer replicates, its intervals do not depend on it
        r = lib.level_value(lv, 'peak_replicates', []);
        if ~isempty(r), spec.replicates = r; end
    end

    function n = draws_of(level, release)
        % Draws of the level from the release draws and the level fraction
        n = max(2, ceil(release*level.fraction));
    end

    function [sel, sd] = solve(sc, a, o, families)
        % Two-pass Poisson variance, evidence-selected nonnegative mode
        sd = sqrt(max(o.values(:), 1));
        b = INV.BAYESF(a./sd, o.values(:)./sd, sc.grid, ...
            struct('families_1', {families}));
        sd = sqrt(max(a*b.selected_1{1}.map_cm3_inv, 1));
        b = INV.BAYESF(a./sd, o.values(:)./sd, sc.grid, ...
            struct('families_1', {families}));
        sel = b.selected_1{1};
    end

    function m = window_moments(sc, sel, cfg, mass)
        % Moments in the window with a screen result that rejects nothing
        opt = struct('peak_fit', bypass);
        % The cell mass (kg) adds the mass fraction
        if nargin > 3, opt.mass_kg = mass; end
        m = INV.MOMENTS(sc.grid, sel.map_cm3_inv, sel.covariance_cm6_inv, ...
            sc.window_nm, cfg, opt);
    end

% ---- 1. pooled family selection ---------------------------------------
    function out = family_run(level)
        % Rule. In at least 0.90 of the simulated campaigns the family...
            % ...chosen by the pooled evidence has a window error within 10...
            % ...percent of the best family. The smooth phantoms have no...
            % ...true family, so the best family sets the standard of...
            % ...comparison
        n = draws_of(level, 200);
        % Candidate families and exponential lengths (decades)
        families = {'tk0', 'tk1', 'tk2', 'exp'};
        lengths = [0.1, 0.2, 0.4];
        % Scenario and the true distribution on the inversion grid
        sc = lib.prepare(base, level);
        xt = lib.shape(sc.grid, broad);
        % Cells inside the window
        inside = sc.grid.elements(:) >= sc.window_nm(1) & ...
            sc.grid.elements(:) <= sc.window_nm(2);
        % Flags of the chosen family being within 10 percent and being the best
        ok = zeros(n, 1);
        best = zeros(n, 1);
        % Each campaign has three scans, weighted by the variance of their...
            % ...counts
        for k = 1:n
            scans = 3;
            a = cell(scans, 1);
            b = cell(scans, 1);
            % Counts of each scan and their variance weights
            for s = 1:scans
                o = lib.draw(sc, lib.seed('pooled_family', 10*k+s, 1));
                sd = sqrt(max(o.values(:), 1));
                a{s} = sc.a./sd;
                b{s} = o.values(:)./sd;
            end
            % Pooled evidence over the three scans selects one family
            pooled = INV.BAYESF(a, b, sc.grid, struct( ...
                'families_1', {families}, 'length_grid_decades', lengths));
            % Window error of each family alone, averaged over the scans
            err = zeros(1, numel(families));
            % Each family alone
            for f = 1:numel(families)
                one = INV.BAYESF(a, b, sc.grid, struct( ...
                    'families_1', {families(f)}, ...
                    'length_grid_decades', lengths));
                % Mean relative window error over the scans
                e = 0;
                for s = 1:scans
                    x = one.selected_1{s}.map_cm3_inv;
                    e = e+norm(x(inside)-xt(inside))/norm(xt(inside));
                end
                err(f) = e/scans;
            end
            % Error of the chosen family against the best family
            chosen = find(strcmp(families, pooled.selected_family_1));
            ok(k) = err(chosen) <= 1.10*min(err);
            best(k) = err(chosen) == min(err);
        end
        % Passes when at least 0.90 of the campaigns are within 10 percent...
            % ...of the best
        out = struct('pass', mean(ok) >= 0.90, 'draws', n, ...
            'release_draws', 200, 'summary', struct( ...
            'within_ten_percent', mean(ok), 'best_chosen', mean(best)));
    end

% ---- 2. shared calibration campaign -----------------------------------
    function state = shared_prepare(level)
        % Scenario, four analysis kernel draws and their kernels. The...
            % ...settings the scenario replaced are recorded with the case
        sc = lib.prepare(base, level);
        analysis = lib.kernel_draws(4, 4711, sc.kernel_draw);
        state = struct('sc', sc, 'analysis', {analysis}, 'a', {cell(4, 1)}, ...
            'draw_limit', lib.level_value(level, 'heavy_draws', Inf), ...
            'overrides', sc.overrides);
        % Kernel of each analysis draw on the inversion grid
        for k = 1:4
            state.a{k} = lib.kernel(sc.grid, sc.obs, sc.cfg, ...
                sc.impactor, analysis(k));
        end
    end

    function [h, info] = shared_draw(state, seed, ~)
        % Counts follow one drawn kernel error and are inverted with the...
            % ...analysis kernels
        sc = state.sc;
        % Generating kernel and its expected counts
        generating = lib.kernel_draws(1, seed, sc.kernel_draw);
        expected = INV.KERNEL_1D(sc.fine, sc.obs, sc.cfg, sc.impactor, ...
            generating)*sc.x_fine;
        % Three scans of the campaign
        scans = 3;
        nk = numel(state.a);
        % Statistics N and GM per scan for the nominal kernel and each...
            % ...analysis kernel
        values = zeros(scans, 2, nk+1);
        % Seeding and restoring the generator afterwards
        saved = rng;
        restore = onCleanup(@() rng(saved));
        rng(seed, 'twister');
        % Scans inverted with the nominal kernel and with each analysis kernel
        for s = 1:scans
            o = sc.obs;
            % Poisson counts of one scan from the generating kernel
            o.values = lib.poisson(expected);
            % Index 0 is the nominal kernel
            for k = 0:nk
                if k == 0, a = sc.a; else, a = state.a{k}; end
                [sel, ~] = solve(sc, a, o, {'tk2'});
                m = window_moments(sc, sel, sc.cfg);
                values(s, :, k+1) = [m.N_cm3_inv, m.GM_nm];
            end
        end
        % Covariance of the scan means between kernels is the shared term
        means = squeeze(mean(values(:, :, 2:end), 1));
        shared = cov(means');
        % Group average with the shared term
        result = INV.GROUP_AVG(values(:, :, 1), sc.cfg, ...
            struct('shared_covariance', shared));
        % Coverage of the group average of N and GM
        h = [lib.cover([result.lower(1), result.upper(1)], sc.truth.N), ...
            lib.cover([result.lower(2), result.upper(2)], sc.truth.GM)];
        info = struct('mean', result.mean, 'shared_sd', sqrt(diag(shared))');
    end

% ---- 3. tandem charge peaks -------------------------------------------
    function [h, info] = peak_draw(sc, seed, ~)
        % Counts, inversion and peak fit of up to two populations
        o = lib.draw(sc, seed);
        c = sc.cfg;
        c.peak_fit.max_populations = 2;
        sel = lib.invert(sc, o);
        % Peak fit without bootstrap or profile check, using the evidence...
            % ...inversion
        opt = struct('kernel_draw', sc.kernel_draw, ...
            'bootstrap_max_count', 0, 'profile_check_1', false, ...
            'evidence_inversion', sel.selected);
        pf = INV.PEAK_FIT(o, sc.grid, c, sc.impactor, opt);
        % True median and GSD of the main population
        truth = sc.spec.shape(1, 2:3);
        % Coverage of the fitted CMD and GSD
        h = [lib.cover(pf.interval(2, :), truth(1)), ...
            lib.cover(pf.interval(3, :), truth(2))];
        info = struct('CMD_nm', pf.CMD_nm, 'GSD_1', pf.GSD_1, ...
            'second_detected', pf.second_population_detected_1, ...
            'withheld_reason', 'interval not resolved');
    end

    function [h, info] = misspecified_draw(sc, seed, ~)
        % One draw. The screen decides whether one lognormal is reported,...
        %     ...the fitted CMD and GSD are scored against the GM and GSD of...
        %     ...the whole population and the CMD bias is reported only
        o = lib.draw(sc, seed);
        a = lib.analyze(sc, o, [], 2);
        % Screen of the draw, or the one shared by the draws at reduced levels
        reason = '';
        test = a.peak_fit.population_test;
        if ~test.resolved_1
            reason = 'screen unresolved';
        elseif test.rejected_1
            reason = 'second population';
        end
        % One-lognormal fit of the drawn counts for the intervals
        opt = struct('kernel_draw', sc.kernel_draw, ...
            'bootstrap_max_count', 0, 'profile_check_1', false, ...
            'evidence_inversion', a.inversion.selected);
        pf = INV.PEAK_FIT(o, sc.grid, sc.cfg, sc.impactor, opt);
        % Coverage of the whole-population GM and GSD, none when withheld
        h = [lib.cover(pf.interval(2, :), sc.truth.GM), ...
            lib.cover(pf.interval(3, :), sc.truth.GSD)];
        if ~isempty(reason), h(:) = NaN; end
        if isempty(reason) && any(isnan(h)), reason = 'interval not resolved'; end
        % Relative bias of the fitted CMD (-), descriptive and not part of...
            % ...the decision
        info = struct('withheld_reason', reason, ...
            'bias_CMD', pf.CMD_nm/sc.truth.GM-1, 'CMD_nm', pf.CMD_nm, ...
            'GSD_1', pf.GSD_1, 'screen_replicates', test.replicates_count);
    end

% ---- 4. population test -----------------------------------------------
    function out = population_run(level)
        % Rule. False rejection of one population at most 0.02 at every...
        %     ...count level. Detection at least 0.90 at 1e6 counts for a...
        %     ...second population of 30 percent inside the window. Other...
        %     ...scenarios are reported and use a quarter of the draws
        n = lib.rule_draws(draws_of(level, 200), level);
        % One population, a pair with a second population of 30 percent and...
            % ...a mode above the top
        one = [1, 150, 1.7];
        pair = [0.7, 150, 1.7; 0.3, 500, 1.3];
        above = [0.95, 180, 1.7; 0.05, 1100, 1.25];
        % Scenes as key, phantom, count, kind and whether the rule applies
        scenes = {
            'false_1e3', one, 1e3, 'false', true
            'false_5e4', one, 5e4, 'false', true
            'false_1e6', one, 1e6, 'false', true
            'detect_1e6', pair, 1e6, 'detect', true
            'detect_5e4', pair, 5e4, 'detect', false
            'detect_1e3', pair, 1e3, 'detect', false
            'above_top_1e6', above, 1e6, 'detect', false};
        % The single draw level runs the first scene only
        if level.single, scenes = scenes(1, :); n = 2; end
        summary = struct();
        tally = struct('key', {}, 'kind', {}, 'required', {}, ...
            'rejected', {}, 'unresolved', {}, 'draws', {});
        % Each scene is prepared and drawn repeatedly
        for q = 1:size(scenes, 1)
            spec = whole;
            spec.shape = scenes{q, 2};
            spec.count = scenes{q, 3};
            required = scenes{q, 5};
            % Scenes outside the rule use a quarter of the draws
            m = n;
            if ~required, m = max(2, ceil(n/4)); end
            sc = lib.prepare(spec, level);
            rejected = zeros(m, 1);
            unresolved = 0;
            for k = 1:m
                % Rejection of the population test for each draw, counted...
                    % ...only when the test resolved
                o = lib.draw(sc, lib.seed(scenes{q, 1}, k, 1));
                a = lib.analyze(sc, o, [], 2);
                t = a.peak_fit.population_test;
                rejected(k) = t.resolved_1 && t.rejected_1;
                unresolved = unresolved+~t.resolved_1;
            end
            % Rejection rate and unresolved tests
            rate = mean(rejected);
            summary.(scenes{q, 1}) = struct('rate', rate, 'draws', m, ...
                'unresolved', unresolved);
            tally(end+1) = struct('key', scenes{q, 1}, 'kind', ...
                scenes{q, 4}, 'required', required, 'rejected', ...
                sum(rejected), 'unresolved', unresolved, 'draws', m); %#ok<AGROW>
        end
        % False rejection at most 0.02 and detection at least 0.90, judged...
            % ...only when every required test resolved
        decision = lib.population_decision(tally);
        out = struct('pass', decision.pass, 'incomplete', ...
            decision.incomplete, 'incomplete_reason', ...
            decision.incomplete_reason, 'draws', n, 'release_draws', 200, ...
            'summary', summary);
    end

% ---- 5. charge-model sensitivity --------------------------------------
    function out = charge_run(level)
        % Rule, reported. The data carry the default charge set, the...
        %     ...inversion is repeated with the Kr-85 set and the shift of...
        %     ...each statistic is given in posterior standard deviations....
        %     ...No threshold exists, the row passes when every in-window...
        %     ...shift is finite
        % Draws of the level
        n = draws_of(level, 20);
        % One population and a population with a tail above the top
        scenes = {'unimodal', [1, 150, 1.7]
            'tail_above_top', [0.97, 150, 1.7; 0.03, 1000, 1.5]};
        summary = struct();
        finite = true;
        for q = 1:size(scenes, 1)
            spec = whole;
            spec.shape = scenes{q, 2};
            spec.count = 1e5;
            sc = lib.prepare(spec, level);
            % Kernel with the Kr-85 charge set
            alt = sc.kernel_draw;
            alt.charge_model = 'kr85_wiedensohler';
            a2 = lib.kernel(sc.grid, sc.obs, sc.cfg, sc.impactor, alt);
            % Shift of N, GM, GSD and the transmission factor in SD units
            shift = nan(n, 4);
            for k = 1:n
                o = lib.draw(sc, lib.seed(scenes{q, 1}, k, 1));
                [s1, ~] = solve(sc, sc.a, o, {'tk2'});
                [s2, ~] = solve(sc, a2, o, {'tk2'});
                m1 = window_moments(sc, s1, sc.cfg);
                m2 = window_moments(sc, s2, sc.cfg);
                % SD from the half width of the 95 percent interval
                sd = (m1.interval(1:3, 2)-m1.interval(1:3, 1))/(2*z95);
                v1 = [m1.N_cm3_inv; m1.GM_nm; m1.GSD_1];
                v2 = [m2.N_cm3_inv; m2.GM_nm; m2.GSD_1];
                shift(k, 1:3) = ((v2-v1)./sd)';
                shift(k, 4) = (m2.TF_1-m1.TF_1)/m1.TF_sd_1;
            end
            % Passes when the in-window shifts are finite
            finite = finite && all(isfinite(shift(:, 1:3)), 'all');
            summary.(scenes{q, 1}) = struct('median_sd_N_GM_GSD_TF', ...
                median(shift, 1, 'omitnan'), 'draws', n);
        end
        out = struct('pass', finite, 'draws', n, 'release_draws', 20, ...
            'summary', summary);
    end

% ---- 6. mode, skewness, kurtosis, mass --------------------------------
    function [h, info] = shape_draw(sc, seed, ~)
        % Counts and inversion of one draw
        o = lib.draw(sc, seed);
        r = lib.invert(sc, o);
        sel = r.selected;
        % Window moments and the moments of the fine grid
        m = window_moments(sc, sel, sc.cfg);
        t = INV.MOMENTS(sc.fine, sc.x_fine, [], sc.window_nm, sc.cfg);
        % Mass of the inversion with its covariance and the true mass (ug/m^3)
        mass = INV.MASS(sc.grid, sel.map_cm3_inv, relation, sc.cfg, ...
            struct('covariance_cm6', sel.covariance_cm6_inv));
        truth_mass = INV.MASS(sc.fine, sc.x_fine, relation, sc.cfg);
        % Intervals by name
        names = m.interval_names;
        pick = @(name) m.interval(strcmp(names, name), :);
        % Coverage of mode, skewness, kurtosis and mass
        h = [lib.cover(pick('mode_nm'), t.mode_nm), ...
            lib.cover(pick('skewness_1'), t.skewness_1), ...
            lib.cover(pick('kurtosis_1'), t.kurtosis_1), ...
            lib.cover(mass.mass_ugm3+z95*mass.u_number_ugm3*[-1, 1], ...
            truth_mass.mass_ugm3)];
        info = struct('mode_nm', m.mode_nm, 'mass_ugm3', mass.mass_ugm3, ...
            'withheld_reason', 'mode not refined');
    end

% ---- 7. smearing ------------------------------------------------------
    function out = smear_run(level)
        % Rule. Counts carry the scan response. With the response operator...
        %     ...in the kernel, the median relative bias of N and GM stays...
        %     ...below a quarter of the median interval half width. The...
        %     ...bias of the inversion that ignores the response is reported
        % Draws of the level and the scenario
        n = draws_of(level, 200);
        sc = lib.prepare(base, level);
        % Channel k is one averaging interval of the log voltage ramp. The...
        %     ...response operator of the counter mixing maps the source...
        %     ...cells (one per channel) to the counts of the channels
        % Channel times on the log voltage ramp (s)
        scan = sc.cfg.si.scan;
        v = sc.obs.voltage_v(:);
        t = scan.low_hold_s+scan.up_time_s* ...
            log(v/scan.voltage_low_v)/log(scan.voltage_high_v/scan.voltage_low_v);
        % Averaging interval edges at the midpoints between channels (s)
        edges = [t(1)-(t(2)-t(1))/2; (t(1:end-1)+t(2:end))/2; ...
            t(end)+(t(end)-t(end-1))/2];
        % Response operator of the counter mixing
        response = full(INV.SCAN_RESPONSE('operator', struct( ...
            'bin_start_s', edges(1:end-1), 'bin_end_s', edges(2:end), ...
            'source_edges_s', edges, 'tp_s', scan.delay_s, ...
            'tau_s_s', sc.cfg.scan_response.tau_s_s, ...
            'initial_steady_1', true)));
        % Expected counts and kernel with the response
        expected = response*sc.expected;
        a_on = response*sc.a;
        % Relative bias with the response included and ignored, and the...
            % ...interval half widths
        bias = nan(n, 2, 2);
        half = nan(n, 2);
        % Counts drawn from the smeared expectation with a seed of the row
        for k = 1:n
            saved = rng;
            rng(lib.seed('smearing', k, 1), 'twister');
            o = sc.obs;
            o.values = lib.poisson(expected);
            rng(saved);
            % Inversion with and without the response operator
            [s_on, ~] = solve(sc, a_on, o, {'tk2'});
            [s_off, ~] = solve(sc, sc.a, o, {'tk2'});
            m_on = window_moments(sc, s_on, sc.cfg);
            m_off = window_moments(sc, s_off, sc.cfg);
            % Relative bias of N and GM against the truth (-)
            truth = [sc.truth.N, sc.truth.GM];
            bias(k, :, 1) = [m_on.N_cm3_inv, m_on.GM_nm]./truth-1;
            bias(k, :, 2) = [m_off.N_cm3_inv, m_off.GM_nm]./truth-1;
            % Half width of the interval relative to the truth (-)
            w = m_on.interval(1:2, 2)-m_on.interval(1:2, 1);
            half(k, :) = (w/2)'./truth;
        end
        % Median bias with the response against a quarter of the median half...
            % ...width
        included = abs(median(bias(:, :, 1), 1, 'omitnan'));
        limit = 0.25*median(half, 1, 'omitnan');
        out = struct('pass', all(included <= limit), 'draws', n, ...
            'release_draws', 200, 'summary', struct( ...
            'median_bias_included', median(bias(:, :, 1), 1, 'omitnan'), ...
            'median_bias_ignored', median(bias(:, :, 2), 1, 'omitnan'), ...
            'quarter_half_width', limit));
    end
end
