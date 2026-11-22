function rows = cov_smooth()
% "cov_smooth" defines the in-window statistics row on smooth phantoms.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     rows: Row of interval cases. Each case inverts Poisson counts of a...
%         ...phantom through the evidence-selected procedure and scores the...
%         ...95 percent delta intervals of N, GM and GSD inside the window...
%         ...against the truth of the fine grid. A narrow tandem peak is...
%         ...scored through the latent-population fit
% ----------------------------------------------------------------------- %
% Method: Sipkens et al. (2020, part I, Eq. 23; part II, Eqs. 26 and 30-34);...
%     ...Wilson (1927) for the coverage counts. Phantoms follow...
%     ...Sipkens et al. (2020, part I, p. 8): fine generating grid, coarse...
%     ...inversion grid. The lognormal parameters are synthetic.
% Reimplementation from the published methods.

lib = cov_lib();
% Lognormal dN/dlog10(d) of count n, median cmd and GSD gsd
ln = @(d, n, cmd, gsd) n/(sqrt(2*pi)*log10(gsd))* ...
    exp(-(log10(d)-log10(cmd)).^2/(2*log10(gsd)^2));
% Shared scenario settings with the window (nm), sheath flow (L/min) and...
    % ...grids (nm)
base = struct('window_nm', [15, 700], 'sheath_lpm', 2.5, ...
    'cells_per_decade', 32, 'grid_nm', [5, 3000]);
% Phantoms as key, name, count and number distribution over diameter (nm)
defs = {
    'unimodal_high', 'Unimodal, high counts', 1e5, @(d) ln(d, 1, 120, 1.7)
    'unimodal_low', 'Unimodal, about 800 counts', 800, @(d) ln(d, 1, 120, 1.7)
    'bimodal', 'Bimodal, 60 and 300 nm', 1e5, ...
        @(d) ln(d, 0.6, 60, 1.5)+ln(d, 0.4, 300, 1.6)
    'skewed_soot', 'Broad skewed soot', 1e5, ...
        @(d) ln(d, 0.67, 90, 1.55)+ln(d, 0.33, 220, 1.8)};
% Cases of the row
cases = struct('key', {}, 'name', {}, 'statistics', {}, ...
    'prepare', {}, 'run', {}, 'withholding', {});
% GM and GSD of a phantom that is not one lognormal are expected to be...
%     ...withheld by the latent-population screen
expected = struct('statistics', {{'GM', 'GSD'}}, ...
    'reasons', {{'second population', 'tail above top'}});
% One case per phantom, with the screen computed once at reduced levels
for k = 1:size(defs, 1)
    spec = base;
    spec.count = defs{k, 3};
    spec.shape = defs{k, 4};
    % Only the bimodal and the skewed phantom expect withholding
    held = [];
    if any(strcmp(defs{k, 1}, {'bimodal', 'skewed_soot'})), held = expected; end
    cases(end+1) = lib.case(defs{k, 1}, defs{k, 2}, {'N', 'GM', 'GSD'}, ...
        @(lv) lib.with_screen(lib.prepare(spec, lv), lv), ...
        @window_draw, held); %#ok<AGROW>
end
% Narrow peak on the tandem window, scored through the latent-population fit
spec = base;
spec.count = 1e5;
spec.window_nm = [85, 580];
spec.sheath_lpm = 4.5;
spec.shape = [1, 250, 1.12];
% Case with the statistics CMD and GSD only
cases(end+1) = lib.case('narrow_tandem_peak', ...
    'Narrow tandem peak, latent-population fit', {'CMD', 'GSD'}, ...
    @(lv) lib.prepare(spec, lv), @peak_draw);
% Row of the in-window statistics
r = lib.row('in_window_statistics', ...
    'Coverage of in-window statistics on smooth phantoms', 'both', 'interval');
r.cases = cases;
rows = r;

    function [h, info] = window_draw(sc, seed, ~)
        % Counts, inversion, screen and window moments of one draw
        o = lib.draw(sc, seed);
        a = lib.analyze(sc, o);
        m = a.moments;
        % Coverage of N, GM and GSD of the window
        h = [lib.cover(m.interval(1, :), sc.truth.N), ...
            lib.cover(m.interval(2, :), sc.truth.GM), ...
            lib.cover(m.interval(3, :), sc.truth.GSD)];
        % Withholding reason and structure flags of the draw
        info = struct('withheld', m.interval_withheld_1, ...
            'structure', m.structure_flag_1, 'edge', m.edge_flag_1, ...
            'withheld_reason', lib.screen_reason(a.peak_fit, sc.cfg));
    end

    function [h, info] = peak_draw(sc, seed, ~)
        % Counts and inversion of one draw
        o = lib.draw(sc, seed);
        r = lib.invert(sc, o);
        % Peak fit without bootstrap or profile check, using the evidence...
            % ...inversion
        opt = struct('kernel_draw', sc.kernel_draw, ...
            'bootstrap_max_count', 0, 'profile_check_1', false, ...
            'evidence_inversion', r.selected);
        pf = INV.PEAK_FIT(o, sc.grid, sc.cfg, sc.impactor, opt);
        % True median and GSD of the phantom
        truth = sc.spec.shape;
        % Coverage of the fitted CMD and GSD
        h = [lib.cover(pf.interval(2, :), truth(2)), ...
            lib.cover(pf.interval(3, :), truth(3))];
        info = struct('CMD_nm', pf.CMD_nm, 'GSD_1', pf.GSD_1, ...
            'withheld_reason', 'interval not resolved');
    end
end
