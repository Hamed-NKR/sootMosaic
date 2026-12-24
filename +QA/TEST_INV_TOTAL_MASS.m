function report = TEST_INV_TOTAL_MASS()
% "TEST_INV_TOTAL_MASS" checks mass integrals and shared uncertainties.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     report: Case names and pass flags, with an error on any failure
% ----------------------------------------------------------------------- %
% Method: Lognormal moment N m(dg) exp(q^2 ln(GSD)^2/2) and exact sums...
%     ...of constant cell masses. Every input is synthetic.

cfg = UTILS.LOAD_MAIN_INV_CONFIG('config/main_inv/main_inv_config.example.json');
cfg.calibration.k_dm.enabled = false;
cfg.si.calibration.k_dm.enabled = false;
tests = {@lognormal_integrals, @zero_parts, @shared_parts, ...
    @nonzero_parts, @missing_values, @conditional_mean, @whole_moments, ...
    @inverse_diameter, @closed_form_and_bins, @probability_cases, ...
    @correlated_fit, @arithmetic_checks, @day_and_supplied, @mobility_budget};
names = {'lognormal integrals', 'zero uncertainty parts', ...
    'shared calibration parts', 'nonzero fit form and tail', 'missing values retained', ...
    'whole conditional curve', 'whole mass moments', 'inverse diameter law', ...
    'closed form and bin input', 'probability and correlation cases', ...
    'full regression covariance', 'independent arithmetic', ...
    'day and supplied covariance', 'complete mobility budget'};
report = struct('name', names, 'pass', num2cell(false(size(names))));
for case_index = 1:numel(tests)
    tests{case_index}();
    report(case_index).pass = true;
end
check(all([report.pass]), 'Every completed case must be marked as passed.');

    function lognormal_integrals()
        grid = INV.Grid([5 8000], 600);
        relation = struct('form', 'power_law', 'rho_ref_kg_m3', 500, ...
            'dm_ref_nm', 100, 'exponent', 2.4, 'calibrated_1', true);
        expected = [13.088400941140659, 6.9584363713298822];
        widths = [1.6, 1.04];
        for j = 1:2
            s = log10(widths(j));
            n = 1e4/(sqrt(2*pi)*s)*exp(-0.5* ...
                (log10(grid.elements(:)/150)/s).^2);
            r = INV.MASS(grid, n, relation, cfg);
            near(r.mass_ugm3, expected(j), 2e-10);
        end
    end

    function zero_parts()
        [grid, states, relation, options] = constant_case();
        r = INV.MASS(grid, states, relation, cfg, options);
        % Three cells of width one decade, masses one kg, numbers 1, 2, 3
        near(r.mass_ugm3, 6e15, 1e-14);
        check(all([r.u_fit_ugm3, r.u_form_ugm3, r.u_calibration_ugm3, ...
            r.u_tail_ugm3, r.u_total_ugm3] == 0), 'All parts are zero.');
        check(r.uncertainty_complete_1 && r.n_setpoints == 4, ...
            'Every setpoint enters.');
    end

    function shared_parts()
        [grid, states, relation, options] = constant_case();
        % Two shared relative sensitivities, 0.03 and 0.04, give 0.05 M
        for j = 1:numel(relation.points)
            relation.points(j).calibration_sensitivity_kg = [-0.03 -0.04];
        end
        r = INV.MASS(grid, states, relation, cfg, options);
        near(r.u_calibration_ugm3, 3e14, 2e-14);
        near(r.u_total_ugm3, 3e14, 2e-14);
        near(r.u_calibration_parts_ugm3, [1.8e14 2.4e14], 2e-14);
    end

    function missing_values()
        [grid, states, relation, options] = constant_case();
        r = INV.MASS(grid, states, relation, cfg);
        check(isnan(r.u_total_ugm3) && ~r.uncertainty_complete_1, ...
            'Missing assumptions have no combined uncertainty.');
        relation.points(2).mean_mass_kg = NaN;
        r = INV.MASS(grid, states, relation, cfg, options);
        check(isnan(r.mass_ugm3) && r.n_missing_setpoints == 1 && ...
            numel(r.points) == 4, 'Missing means retain their setpoints.');
        relation.points(2).mean_mass_kg = 1;
        relation.points(2).alternative_mass_kg(3) = NaN;
        r = INV.MASS(grid, states, relation, cfg, options);
        check(isfinite(r.mass_ugm3) && ~r.uncertainty_complete_1 && ...
            any(strcmp(r.flags, 'tail_case_3_unavailable')), ...
            'An unavailable tail case is flagged and leaves the budget incomplete.');
    end

    function nonzero_parts()
        [~, ~, relation, options] = constant_case();
        x = [-1; 0; 1];
        grid = INV.Grid({(100*exp(x))'});
        relation.points = relation.points(1:3);
        for j = 1:3
            relation.points(j).da_nm = 100*exp(x(j));
            relation.points(j).mean_mass_kg = exp(x(j)^2);
            relation.points(j).alternative_mass_kg = ...
                2*exp(x(j)^2)*ones(1, 4);
        end
        r = INV.MASS(grid, 1e-15*ones(3, 1), relation, cfg, options);
        % ln m = x^2 gives intercept 2/3, slope zero and residual variance 2/3
        near(r.mass_ugm3, 2.537670438735502, 1e-13);
        near(r.quadratic_mass_ugm3, 2.7953640786185416, 1e-13);
        near(r.u_fit_ugm3, 1.1962693170976766, 1e-13);
        near(r.u_form_ugm3, 0.14877949235492741, 1e-12);
        near(r.u_tail_ugm3, 1.4651247109184979, 1e-13);
        near(r.u_total_ugm3, 1.8973102105134898, 1e-13);
        options = rmfield(options, {'FormScale', 'TailScale', 'PartCorrelation'});
        options.FormDistribution = 'rectangular';
        options.TailDistribution = 'two_point';
        options.CorrelationModel = 'independent';
        independent = INV.MASS(grid, 1e-15*ones(3, 1), relation, cfg, options);
        check(independent.u_form_ugm3 > 0 && independent.u_tail_ugm3 > 0, ...
            'Both cross-term factors are nonzero.');
        for sign = [-1 1]
            if sign == 1, options.CorrelationModel = 'form_tail_shared';
            else, options.CorrelationModel = 'form_tail_opposed'; end
            joined = INV.MASS(grid, 1e-15*ones(3, 1), relation, cfg, options);
            cross = sign*sqrt(3)*independent.u_form_ugm3*independent.u_tail_ugm3;
            near(joined.u_total_ugm3^2, independent.u_total_ugm3^2+cross, 1e-12);
            near(joined.mass_ugm3, independent.mass_ugm3, 1e-14);
        end
    end

    function conditional_mean()
        grid = INV.Grid({[50 100 200]});
        n = [1; 2; 4];
        relation = struct('form', 'conditional', 'da_nm', 100, ...
            'temperature_k', 296.15, 'pressure_pa', 101325, ...
            'calibrated_1', false);
        r = INV.MASS(grid, n, relation, cfg);
        % At 296.15 K and 101325 Pa, lambda is 67.3 nm
        cc = @(d) 1+2*67.3./d.*(1.165+0.483*exp(-0.997*d/(2*67.3)));
        particle = pi/6*1000*(100e-9)^2*(grid.elements(:)*1e-9).* ...
            cc(100)./cc(grid.elements(:));
        near(r.mean_particle_mass_kg, sum(n.*particle)/7, 1e-12);
        oil = cfg;
        oil.calibration.k_dm.enabled = true;
        oil.si.calibration.k_dm.enabled = true;
        oil.calibration.k_dm.curve = 'santovac_dos';
        oil.si.calibration.k_dm.curve = 'santovac_dos';
        corrected = INV.MASS(grid, n, relation, oil, ...
            struct('resolution', [18 18]));
        factor = 0.97713+0.04548*log(grid.elements(:)/100);
        near(corrected.mean_particle_mass_kg, sum(n.*particle./factor)/7, 1e-12);
        check(numel(corrected.mean_calibration_sensitivity_kg) == 5, ...
            'Five calibration components enter the whole mean.');
    end

    function whole_moments()
        grid = INV.Grid({[10 100 1000]});
        n = [1; 2; 3];
        c = cfg;
        c.report.above_window = false;
        r = INV.MOMENTS(grid, n, zeros(3), [10 1000], c, ...
            struct('mass_kg', [1; 1; 1]));
        near(r.whole_mass.mass_ugm3, 6e15, 1e-14);
        near(r.whole_mass.mean_particle_mass_kg, 1, 1e-14);
        check(r.whole_mass.u_number_ugm3 == 0 && ...
            r.whole_mass.mean_mass_sd_kg == 0, 'Zero conditional covariance.');
    end

    function inverse_diameter()
        grid = INV.Grid({[50 100 200]});
        relation = struct('form', 'mobility_inverse', 'a', log(100), ...
            'q', 1, 'temperature_k', 296.15, 'pressure_pa', 101325, ...
            'calibrated_1', false);
        r = INV.MASS(grid, ones(3, 1), relation, cfg);
        % da = dm gives rho = 1000 kg/m3 at every size
        near(r.rho_eff_kg_m3, [1000; 1000; 1000], 1e-13);
        expected = pi/6*1000*sum(([50 100 200]*1e-9).^3)*log10(2)*1e15;
        near(r.mass_ugm3, expected, 1e-13);
    end

    function closed_form_and_bins()
        relation = struct('form', 'power_law', 'rho_ref_kg_m3', 500, ...
            'dm_ref_nm', 100, 'exponent', 2.4, 'calibrated_1', true);
        grid = INV.Grid([5 8000], 600);
        s = log10(1.6);
        states = 1e4/(sqrt(2*pi)*s)*exp(-0.5* ...
            (log10(grid.elements(:)/150)/s).^2);
        o = struct('Lognormal', struct('N_cm3', 1e4, 'dg_nm', 150, 'gsd', 1.6));
        r = INV.MASS(grid, states, relation, cfg, o);
        near(r.hatch_choate_ugm3, 13.088400941140659, 1e-13);
        near(r.mass_ugm3, r.hatch_choate_ugm3, 2e-10);
        near(INV.HATCH_CHOATE(150, 1, 2.4), 150, 1e-14);
        near(INV.HATCH_CHOATE([100 150], 1, 0, 2), [2 2], 1e-14);
        % Nonuniform bins retain their own widths and their covariance
        grid = INV.Grid({[10 30 200 800]});
        [~, w] = grid.dr();
        ni = [1; 3; 2; 8]; cov = diag(ni)+ni*ni'*0.01;
        a = INV.MASS(grid, ni, relation, cfg, ...
            struct('InputForm', 'bin_number', 'covariance_cm6', cov));
        b = INV.MASS(grid, ni./w, relation, cfg, ...
            struct('covariance_cm6', cov./(w*w')));
        near(a.mass_ugm3, b.mass_ugm3, 1e-14);
        near(a.u_number_ugm3, b.u_number_ugm3, 1e-14);
        direct = pi/6*500*(100e-9)^3*sum(ni.* ...
            (grid.elements(:)/100).^2.4)*1e15;
        near(a.mass_ugm3, direct, 1e-14);
        ni(2) = NaN;
        rejected = false;
        try
            INV.MASS(grid, ni, relation, cfg, struct('InputForm', 'bin_number'));
        catch err
            rejected = strcmp(err.identifier, 'sootMosaic:MASS:States');
        end
        check(rejected, 'A missing bin cannot enter a finite total.');
        relation.calibrated_1 = false;
        oil = cfg;
        oil.calibration.k_dm.enabled = true;
        oil.si.calibration.k_dm.enabled = true;
        rejected = false;
        try
            INV.MASS(grid, ones(4, 1), relation, oil, o);
        catch err
            rejected = strcmp(err.identifier, 'sootMosaic:MASS:Lognormal');
        end
        check(rejected, 'A varying calibration cannot use the closed form.');
    end

    function probability_cases()
        [grid, states, relation, ~] = constant_case();
        for j = 1:4, relation.points(j).alternative_mass_kg = 2*ones(1, 4); end
        o = struct('FitCovariance', 'independent', ...
            'NumberStandardUncertainty', 0, ...
            'FormDistribution', 'rectangular', ...
            'TailDistribution', 'interval_uniform', ...
            'CorrelationModel', 'independent');
        r = INV.MASS(grid, states, relation, cfg, o);
        near(r.reported_mass_ugm3, 1.5*r.mass_ugm3, 2e-14);
        near(r.u_tail_ugm3, r.mass_ugm3/sqrt(12), 2e-14);
        check(numel(r.combination_options) == 108, 'Every named case is reported.');
        cases = r.combination_options;
        for j = 1:numel(cases)
            c = cases(j).part_correlation;
            check(min(eig(c)) >= -1e-12, 'Every joint case has valid covariance.');
            if strcmp(cases(j).form_law, 'rectangular') && ...
                    strcmp(cases(j).tail_law, 'two_point') && ...
                    strcmp(cases(j).correlation_model, 'form_tail_shared')
                near(c(2, 4), sqrt(3)/2, 1e-14);
            end
        end
        r = INV.MASS(grid, states, relation, cfg);
        check(isnan(r.u_total_ugm3), 'No probability law is selected by default.');
    end

    function correlated_fit()
        [grid, states, relation, options] = constant_case();
        x = [0; 1; 2; 3]; y = [0; 1; 1; 3];
        for j = 1:4
            relation.points(j).da_nm = 100*exp(x(j));
            relation.points(j).mean_mass_kg = exp(y(j));
        end
        r = INV.MASS(grid, states, relation, cfg, options);
        near(r.covariance_independent, [0.245 -0.105; -0.105 0.07], 2e-13);
        near(r.covariance_sweep, [0.135 -0.045; -0.045 0.015], 2e-12);
        check(r.n_fit_clusters == 2 && all(r.fit_degrees_of_freedom == [2 1]), ...
            'Cluster and residual degrees of freedom are separate.');
    end

    function day_and_supplied()
        x = [0; 1; 2; 3]; y = [0; 1; 1; 3];
        labels = {'a', 'a', 'b', 'b'};
        days = {'day1', 'day2', 'day1', 'day2'};
        f = INV.MASS_FIT(x, y, labels, days, 'day');
        % Residuals [0.1 0.2 -0.7 0.4] give day scores +/-[0.6 1.4]'.
        % The inverse normal matrix gives transformed scores +/-[0 0.1]'.
        % The factor (2/1)(3/2) gives day covariance diag([0 0.06]).
        check(norm(f.day-[0 0; 0 0.06], 'fro') < 1e-12 && ...
            f.n_days == 2, 'Day scores combine different sweeps.');
        one = INV.MASS_FIT(x, y, labels, repmat({'day1'}, 1, 4), 'day');
        check(all(isnan(one.covariance(:))), 'One day has no cluster estimate.');
        for blank = {'', ' ', string(missing)}
            unresolved = string(days);
            unresolved(2) = blank{1};
            partial = INV.MASS_FIT(x, y, labels, unresolved, 'day');
            check(~partial.day_resolved_1 && ~partial.complete_1 && ...
                all(isnan(partial.day(:))) && partial.n_days == 0 && ...
                any(strcmp(partial.flags, 'record_day_unresolved')), ...
                'An unresolved label cannot become a day cluster.');
            near(partial.coefficients, f.coefficients, 0);
            near(partial.independent, f.independent, 0);
            near(partial.sweep, f.sweep, 0);
        end
        supplied = [0.04 -0.01; -0.01 0.09];
        f = INV.MASS_FIT(x, y, labels, days, supplied);
        near(f.covariance, supplied, 1e-14);
        [grid, state, relation, options] = constant_case();
        for k = 1:4, relation.points(k).day = days{k}; end
        options.FitCovariance = 'day';
        clustered = INV.MASS(grid, state, relation, cfg, options);
        check(clustered.n_fit_days == 2 && clustered.uncertainty_complete_1, ...
            'The mass integral accepts day covariance.');
        partial = relation;
        partial.points(2).day = '';
        unresolved = INV.MASS(grid, state, partial, cfg, options);
        near(unresolved.mass_ugm3, clustered.mass_ugm3, 0);
        check(~unresolved.uncertainty_complete_1 && ...
            isnan(unresolved.u_fit_ugm3) && isnan(unresolved.u_total_ugm3), ...
            'An empty day leaves the nominal mass and an incomplete budget.');
        options.FitCovariance = supplied;
        baseline = INV.MASS(grid, state, relation, cfg, options);
        options.NumberStandardUncertainty = 2e14;
        result = INV.MASS(grid, state, relation, cfg, options);
        near(result.u_total_ugm3^2, baseline.u_total_ugm3^2+4e28, 1e-13);
        options = rmfield(options, 'NumberStandardUncertainty');
        result = INV.MASS(grid, state, relation, cfg, options);
        check(~result.uncertainty_complete_1 && isnan(result.u_total_ugm3), ...
            'An absent number part leaves the budget incomplete.');
    end

    function mobility_budget()
        grid = INV.Grid({[50 100 200]});
        law = struct('form', 'mobility_inverse', 'a', log(100), 'q', 1, ...
            'temperature_k', 296.15, 'pressure_pa', 101325, 'calibrated_1', false);
        o = struct('FitCovariance', [0.01 0; 0 0.02], ...
            'FormShiftUgM3', 0.3, 'TailShiftUgM3', [-0.2 0.4], ...
            'FormDistribution', 'rectangular', 'TailDistribution', 'two_point', ...
            'CorrelationModel', 'form_tail_shared', 'covariance_cm6', eye(3));
        r = INV.MASS(grid, ones(3, 1), law, cfg, o);
        check(r.uncertainty_complete_1 && r.u_number_ugm3 > 0 && ...
            r.u_fit_ugm3 > 0, 'All mobility parts have computational inputs.');
        parts = [r.u_fit_ugm3 r.u_form_ugm3 r.u_calibration_ugm3 r.u_tail_ugm3];
        near(r.u_total_ugm3^2, parts*r.part_correlation*parts'+r.u_number_ugm3^2, 1e-13);
        nominal = INV.MASS(grid, ones(3, 1), law, cfg);
        near(r.mass_ugm3, nominal.mass_ugm3, 1e-14);
        check(~nominal.uncertainty_complete_1, 'No mobility choices are implicit.');
    end
end

function arithmetic_checks()
% "arithmetic_checks" checks quadrature and probability moments directly.
mass_ref = pi/6*500*(100e-9)^3;
for gsd = [1.6, 1.04]
    exact = 1e19*mass_ref*1.5^2.4*exp(0.5*2.4*2.4*log(gsd)^2);
    integral = 0;
    step = (log(8000)-log(5))/10000;
    for index = 0:9999
        x = log(5)+(index+0.5)*step;
        z = (x-log(150))/log(gsd);
        density = 1e4/sqrt(2*pi)/log(gsd)*exp(-0.5*z*z);
        integral = integral+density*mass_ref*exp(2.4*(x-log(100)))*step*1e15;
    end
    arithmetic_near(integral, exact, 2e-10);
end
x = [0, 1, 2, 3]; y = [0, 1, 1, 3];
residuals = y+0.1-0.9*x;
variance = 0;
for residual = residuals
    variance = variance+residual*residual/2;
end
arithmetic_near(variance*0.7, 0.245, 1e-14);
arithmetic_near(variance*(-0.3), -0.105, 1e-14);
arithmetic_near(variance*0.2, 0.07, 1e-14);
score0 = residuals(1)+residuals(2);
score1 = residuals(2);
influence0 = 0.7*score0-0.3*score1;
influence1 = -0.3*score0+0.2*score1;
arithmetic_near(6*influence0*influence0, 0.135, 1e-14);
arithmetic_near(6*influence0*influence1, -0.045, 1e-14);
arithmetic_near(6*influence1*influence1, 0.015, 1e-14);
cross = 0; uniform_variance = 0;
for index = 0:9999
    u = 2*(index+0.5)/10000-1;
    cross = cross+u*sign(u)/10000;
    uniform_variance = uniform_variance+u*u/10000;
end
arithmetic_near(cross/sqrt(uniform_variance), sqrt(3)/2, 1e-8);
arithmetic_near(sqrt(uniform_variance), 1/sqrt(3), 1e-8);
arithmetic_near(2/sqrt(12), 1/sqrt(3), 1e-14);
end

function arithmetic_near(actual, expected, tolerance)
% "arithmetic_near" checks the scaled absolute arithmetic tolerance.
check(isfinite(actual) && ...
    abs(actual-expected) <= tolerance*max(1, abs(expected)), ...
    'Arithmetic comparison failed.');
end

function [grid, states, relation, options] = constant_case()
% "constant_case" supplies constant masses with exactly zero log residuals.
grid = INV.Grid({[10 100 1000]});
states = [1; 2; 3];
p = struct('da_nm', 10, 'mean_mass_kg', 1, ...
    'calibration_sensitivity_kg', zeros(1, 5), ...
    'alternative_mass_kg', ones(1, 4), 'sweep', 'a');
p = repmat(p, 4, 1);
sizes = [10 30 100 1000];
for k = 1:4
    p(k).da_nm = sizes(k);
    if k > 2, p(k).sweep = 'b'; end
end
relation = struct('form', 'setpoint_mean', 'points', p);
options = struct('FitCovariance', 'independent', 'FormScale', 1/sqrt(3), ...
    'TailScale', 1/sqrt(3), 'PartCorrelation', eye(4), ...
    'NumberStandardUncertainty', 0);
end

function near(actual, expected, tolerance)
% "near" checks a relative numerical error.
check(isequal(size(actual), size(expected)) && all(isfinite(actual(:))) && ...
    all(abs(actual(:)-expected(:)) <= tolerance*abs(expected(:))), ...
    'Mass differs from its known value.');
end

function check(value, message)
% "check" reports a failed mass relation.
if ~isscalar(value) || ~value
    error('sootMosaic:QA:InvTotalMassFailed', '%s', message);
end
end
