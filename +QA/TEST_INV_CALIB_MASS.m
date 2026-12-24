function report = TEST_INV_CALIB_MASS()
% "TEST_INV_CALIB_MASS" checks k(dm) and mass integrals on synthetic data.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     report: Case names and pass flags. Any failure raises...
%         ...sootMosaic:QA:InvCalibMassFailed
% ----------------------------------------------------------------------- %
% Method: Sapkota et al. (2025, SI Sec. S3, Fig. S3), published factor...
%     ...values of the PEG-200 curve; the lines of four studies of Santovac...
%     ...and DOS (config/main_inv/DEFAULTS.md, section 6) for the curve of...
%     ...the shipped example; Perraud, Smith and Olfert (2023); Kiasadegh et al....
%     ...(2026, Eqs. 33 and 34); Tavakoli and Olfert (2014, Eqs. 3-5...
%     ...and 7); Kim et al. (2005, Eqs. 9, 11 and 34) for the independent...
%     ...slip evaluation. Every input is synthetic.

current = 'setup';
try
    root = fileparts(fileparts(mfilename('fullpath')));
    config_file = fullfile(root, 'config', 'main_inv', ...
        'main_inv_config.example.json');
    oil = UTILS.LOAD_MAIN_INV_CONFIG(config_file);
    % The cases below use the PEG-200 curve, the oil cases the shipped one
    base = set_k(oil, 'curve', 'peg_200');
    folder = tempname;
    [ok, message] = mkdir(folder);
    check(ok, message);
    cleanup = onCleanup(@() rmdir(folder, 's'));
    tests = {@published_values, @range_flags, @configured_uncertainty, ...
        @point_file, @covariance_file, @disabled_and_refusals, ...
        @oil_curve, @oil_uncertainty, ...
        @power_law_mass, @factor_once, @pairs_against_power_law, ...
        @mass_refusals, @uncertainty_terms, @calibration_counted_once};
    names = {'published factor values', ...
        'calibrated range flags, share and provenance', ...
        'configured uncertainty doubled outside the range', ...
        'uncertainty from a point file', ...
        'uncertainty from a covariance file', ...
        'disabled factor and refused inputs', ...
        'Santovac and DOS curve from the lines of four studies', ...
        'uncertainty of Santovac and DOS in five shared parts', ...
        'power-law mass against the analytic integral', ...
        'factor applied once', ...
        'AAC pairs and SMPS mass of one relation', ...
        'mass input refusals', ...
        'unavailable and invalid mass uncertainty inputs', ...
        'shared k(dm) uncertainty counted once'};
    pass = false(size(tests));
    for case_index = 1:numel(tests)
        current = names{case_index};
        tests{case_index}();
        pass(case_index) = true;
    end
    report = struct('name', names(:), 'pass', num2cell(pass(:)));
catch err
    error('sootMosaic:QA:InvCalibMassFailed', '%s: %s (%s)', ...
        current, err.message, err.identifier);
end

    function published_values()
        d_nm = [22 50 100 300 800];
        k = INV.CALIB_K(d_nm * 1e-9, base);
        check(isequal(round(k * 1000), [1000 1134 1194 1240 1257]), ...
            'Published factor values to three decimals.');
        near(k, hand_k(d_nm), 1e-14);
        column = INV.CALIB_K([22; 50] * 1e-9, base);
        check(isequal(size(column), [2 1]), 'Shape of the factor.');
    end

    function range_flags()
        d_nm = [20 21.8 100 596 600 800];
        [k, u, in_range, share, provenance] = INV.CALIB_K(d_nm * 1e-9, base);
        check(isequal(in_range, logical([0 1 1 1 0 0])), 'Range flags.');
        check(share == 0.5, 'Flagged share.');
        check(all(isnan(u)), 'No uncertainty is configured by default.');
        near(k, hand_k(d_nm), 1e-14);
        check(strcmp(provenance.source_id, 'aac_k_calibration') && ...
            strcmp(provenance.registry.doi, ...
            '10.1080/02786826.2025.2519093') && ...
            strcmp(provenance.registry.kind, 'processed_measurement'), ...
            'Registry entry of the factor.');
        near(provenance.range_nm, [21.8 596], 1e-12);
        check(provenance.offset == 1.27 && ...
            provenance.coefficient == -3.598 && ...
            provenance.exponent == -0.8376, 'Published coefficients.');
        check(strcmp(provenance.reference_material, 'PEG') && ...
            provenance.reference_density_kg_m3 == 1127, ...
            'Reference material and density.');
        check(contains(provenance.operating_condition, 'PEG') && ...
            contains(provenance.operating_condition, '3789'), ...
            'Operating condition text.');
        check(strcmp(provenance.uncertainty_source, 'none'), ...
            'Uncertainty source without a value.');
    end

    function configured_uncertainty()
        cfg = set_k(base, 'uncertainty', 0.02);
        d_nm = [20 21.8 100 596 600 800];
        [~, u, ~, ~, provenance] = INV.CALIB_K(d_nm * 1e-9, cfg);
        check(isequal(u, [0.04 0.02 0.02 0.02 0.04 0.04]), ...
            'Configured uncertainty and its doubling outside the range.');
        check(strcmp(provenance.uncertainty_source, 'config'), ...
            'Configured uncertainty source.');
        bad = set_k(base, 'uncertainty', 1.5);
        expect(@() INV.CALIB_K(1e-7, bad), 'CALIB_K:InvalidUncertainty');
    end

    function point_file()
        % Three diameters twice with residuals +e and -e give s^2 = 2 e^2...
            % ...and J'J = 2 J3'J3, so the curve error is e at each diameter
        e = 0.012;
        d3 = [30 100 400];
        d = [d3; d3];
        d = d(:);
        signs = repmat([1; -1], 3, 1);
        y = hand_k(d) + signs * e;
        file = fullfile(folder, 'points.csv');
        fid = fopen(file, 'w');
        check(fid >= 0, 'Cannot open the point file.');
        close_file = onCleanup(@() fclose(fid));
        fprintf(fid, 'dm_nm,k\n');
        fprintf(fid, '%.17g,%.17g\n', [d.'; y.']);
        clear close_file
        cfg = set_k(set_k(base, 'data_file', file), 'uncertainty', 0.02);
        query = [d3 800];
        [k, u, in_range, ~, provenance] = INV.CALIB_K(query * 1e-9, cfg);
        near(k, hand_k(query), 1e-14);
        check(isequal(in_range, logical([1 1 1 0])), 'Point file flags.');
        j3 = jacobian_rows(d3);
        se800 = e * norm(jacobian_rows(800) / j3);
        expected = [e ./ hand_k(d3), 2 * se800 / hand_k(800)];
        near(u, expected, 1e-9);
        near(u(2), 0.012 / 1.19399, 1e-5);
        check(strcmp(provenance.uncertainty_source, 'data_file_points') && ...
            provenance.n_points == 6, 'Point file provenance.');
        near(provenance.residual_sd, sqrt(2) * e, 1e-9);
        points = struct('dm_nm', d, 'k', y);
        mat_file = fullfile(folder, 'points.mat');
        save(mat_file, '-struct', 'points');
        [~, u_mat] = INV.CALIB_K(query * 1e-9, ...
            set_k(base, 'data_file', mat_file));
        near(u_mat, expected, 1e-9);
        points = struct('dm_nm', d3(:), 'k', hand_k(d3(:)) + 0.01);
        few = fullfile(folder, 'few.mat');
        save(few, '-struct', 'points');
        expect(@() INV.CALIB_K(1e-7, set_k(base, 'data_file', few)), ...
            'CALIB_K:InvalidDataFile');
        expect(@() INV.CALIB_K(1e-7, set_k(base, 'data_file', ...
            fullfile(folder, 'absent.mat'))), 'CALIB_K:MissingDataFile');
    end

    function covariance_file()
        % Shared coordinates preserve covariance across the whole integral
        root = [0.02 0 0; -0.3 0.2 0; 0.01 -0.02 0.005];
        stored = struct('covariance', root*root');
        file = fullfile(folder, 'correlated_covariance.mat');
        save(file, '-struct', 'stored');
        c = set_k(base, 'data_file', file);
        grid = INV.Grid({[30 100 300 800]});
        d = grid.elements(:);
        [factor, ~, inside, ~, provenance] = INV.CALIB_K(d*1e-9, c);
        j = jacobian_rows(d)./factor;
        j(~inside, :) = 2*j(~inside, :);
        basis = provenance.relative_parameter_basis;
        near(basis*basis', j*stored.covariance*j', 1e-10);
        relation = struct('form', 'conditional', 'da_nm', 100, ...
            'temperature_k', 296.15, 'pressure_pa', 101325, ...
            'calibrated_1', false);
        result = INV.MASS(grid, [1; 2; 3; 4], relation, c);
        gradient = -result.cell_mass_ugm3'*j;
        near(result.u_calibration_ugm3^2, ...
            gradient*stored.covariance*gradient', 1e-10);
        check(numel(result.calibration_sensitivity_ugm3) == 3, ...
            'Three shared parameter coordinates enter the integral.');
        nominal = INV.MASS(grid, [1; 2; 3; 4], relation, base);
        near(result.mass_ugm3, nominal.mass_ugm3, 1e-14);
        check(abs(result.u_calibration_ugm3 - ...
            sum(result.cell_mass_ugm3.*result.k_u_rel)) > ...
            1e-6*result.u_calibration_ugm3, ...
            'Integrated covariance differs from summed marginal uncertainties.');
        sizes = [80; 160; 320];
        points = struct([]);
        gradients = zeros(3);
        for index = 1:3
            relation.da_nm = sizes(index);
            one = INV.MASS(grid, [1; 2; 3; 4], relation, c);
            points(index).da_nm = sizes(index);
            points(index).mean_mass_kg = one.mean_particle_mass_kg;
            points(index).calibration_sensitivity_kg = ...
                one.mean_calibration_sensitivity_kg;
            points(index).alternative_mass_kg = one.mean_particle_mass_kg;
            points(index).sweep = 'synthetic';
            gradients(index, :) = -one.cell_mass_ugm3'*j/1e15/one.N_cm3_inv;
        end
        fitted = INV.MASS(grid, [1; 2; 3; 4], ...
            struct('form', 'setpoint_mean', 'points', points), c);
        design = [ones(3, 1), log(sizes/100)];
        output_design = [ones(4, 1), log(d/100)];
        gradient = fitted.cell_mass_ugm3'*output_design * ...
            (design\(gradients./[points.mean_mass_kg]'));
        near(fitted.u_calibration_ugm3^2, ...
            gradient*stored.covariance*gradient', 1e-10);
        stored = struct('covariance', diag([1e-4 0 0]));
        file = fullfile(folder, 'covariance.mat');
        save(file, '-struct', 'stored');
        query = [100 300 800];
        [~, u, ~, ~, provenance] = INV.CALIB_K(query * 1e-9, ...
            set_k(base, 'data_file', file));
        near(u, [0.01 0.01 0.02] ./ hand_k(query), 1e-12);
        near(u(1), 0.0083753, 1e-4);
        check(strcmp(provenance.uncertainty_source, ...
            'data_file_covariance'), 'Covariance file provenance.');
    end

    function disabled_and_refusals()
        [k, u, in_range, share] = INV.CALIB_K([10 800] * 1e-9, ...
            set_k(base, 'enabled', false));
        check(isequal(k, [1 1]) && isequal(u, [0 0]) && ...
            all(in_range) && share == 0, 'Disabled factor.');
        expect(@() INV.CALIB_K(0, base), 'CALIB_K:InvalidDiameters');
        expect(@() INV.CALIB_K(2e-9, base), 'CALIB_K:FactorRange');
        expect(@() INV.CALIB_K(1e-7, set_k(base, 'out_of_range', 'hold')), ...
            'CALIB_K:OutOfRangePolicy');
        expect(@() INV.CALIB_K(1e-7, set_k(base, 'source_id', 'absent')), ...
            'CALIB_K:UnknownSource');
        expect(@() INV.CALIB_K(1e-7, set_k(base, 'curve', 'absent')), ...
            'CALIB_K:UnknownCurve');
    end

    function oil_curve()
        check(strcmp(oil.calibration.k_dm.curve, 'santovac_dos'), ...
            'Curve of the shipped example.');
        % Without a name the factor stops and lists the curves, unless it is...
            % ...switched off
        unnamed = set_k(oil, 'curve', '');
        expect(@() INV.CALIB_K(1e-7, unnamed), 'CALIB_K:CurveNotNamed');
        try
            INV.CALIB_K(1e-7, unnamed);
        catch refusal
            check(contains(refusal.message, 'santovac_dos') && ...
                contains(refusal.message, 'peg_200'), 'Both names are listed.');
        end
        [k, ~, ~, ~, provenance] = INV.CALIB_K(1e-7, ...
            set_k(unnamed, 'enabled', false));
        check(k == 1 && strcmp(provenance.curve, 'none'), ...
            'A factor that is switched off needs no curve.');
        % Hand values, 0.97713 + 0.04548 ln(dm / 100 nm) held to 45 and 600
        d_nm = [10 45 100 300 600 2000];
        [k, u, in_range, share, provenance] = INV.CALIB_K(d_nm * 1e-9, oil);
        near(k, [0.940814 0.940814 0.97713 1.027095 1.058619 1.058619], 1e-6);
        check(isequal(in_range, logical([0 1 1 1 1 0])) && share == 2 / 6 && ...
            all(isnan(u)), 'A diameter outside the range keeps its value.');
        check(k(1) == k(2) && k(5) == k(6), 'The factor is constant outside.');
        check(isequal(size(INV.CALIB_K([50; 500] * 1e-9, oil)), [2 1]), ...
            'Shape of the factor.');
        % Mean of the levels at 100 nm and of the slopes of the four studies
        lines = [0.99539 0.06779; 0.91723 0.05444; 0.99973 0.06337; ...
            0.99618 -0.00369];
        check(all(abs(mean(lines) - [provenance.offset, ...
            provenance.coefficient]) < 1e-5), 'Mean of the four lines.');
        check(strcmp(provenance.curve, 'santovac_dos') && ...
            numel(provenance.citations) == 4, 'Source of the curve.');
        near(provenance.range_nm, [45 600], 1e-12);
        % A configured uncertainty is doubled outside the range
        [~, u] = INV.CALIB_K(d_nm * 1e-9, set_k(oil, 'uncertainty', 0.02));
        check(isequal(u, [0.04 0.02 0.02 0.02 0.02 0.04]), ...
            'Configured uncertainty of the Santovac and DOS curve.');
        % The PEG-200 keys leave this curve unchanged, its file is refused
        moved = set_k(set_k(oil, 'offset', 2), 'range_nm', [1 2]);
        check(isequal(INV.CALIB_K(d_nm * 1e-9, moved), k), ...
            'Santovac and DOS read no key of the PEG-200 curve.');
        expect(@() INV.CALIB_K(1e-7, set_k(oil, 'data_file', 'a.csv')), ...
            'CALIB_K:InvalidDataFile');
        % The choice of the curve changes the factor once
        peg = INV.CALIB_K(d_nm(3:4) * 1e-9, base);
        near(peg ./ k(3:4), hand_k(d_nm(3:4)) ./ [0.97713 1.027095], 1e-6);
    end

    function oil_uncertainty()
        % Separate evaluation of the coefficients to six decimals at 30, 60,...
            % ...300 and 1600 nm, resolutions of the AAC and the DMA beside
        d_m = [30; 60; 300; 1600] * 1e-9;
        resolution = [5 10; 12 50; 26 15; 50 8];
        [k, u, in_range, ~, provenance, parts] = ...
            INV.CALIB_K(d_m, oil, resolution);
        expected = [0.052749 -0.031106 -0.003334 0.007523 -0.019601; ...
            0.050164 -0.019627 -0.000250 -0.053676 0; ...
            0.036921 0.039202 -0.034329 0.001790 0; ...
            0.031782 0.062032 -0.089064 0.027167 0.042138];
        check(all(abs(parts(:) - expected(:)) < 1e-6), 'Five coefficients.');
        check(all(abs(u - [0.062455; 0.062145; 0.057392; 0.091324]) < 1e-6), ...
            'Relative SD from the variances 1, 1, 1/3, 1/3 and 1/3.');
        check(isequal(in_range, logical([0; 1; 1; 0])) && ...
            strcmp(provenance.uncertainty_source, 'curve_parts') && ...
            numel(provenance.part_names) == 5 && ...
            provenance.out_of_range_uncertainty_factor == 1, ...
            'Source of the uncertainty, with nothing doubled outside.');
        check(isequal(k, INV.CALIB_K(d_m, oil)), ...
            'The resolutions leave the factor unchanged.');
        % The spread of the four lines times 1 + 1/4 gives the first two parts
        lines = [0.99539 0.06779; 0.91723 0.05444; 0.99973 0.06337; ...
            0.99618 -0.00369];
        spread = (1 + 1 / 4) * cov(lines);
        x = log([60; 300] / 100);
        g = [ones(2, 1), x];
        expected = g * spread * g.' ./ (k(2:3) * k(2:3).');
        found = parts(2:3, 1:2) * parts(2:3, 1:2).';
        check(all(abs(found(:) - expected(:)) < 2e-6), ...
            'Variance and covariance of the studies at two diameters.');
        % One row of resolutions holds for every diameter, resolutions are...
            % ...held to 7 and 45, and an unknown one leaves its part unknown
        [~, u_row] = INV.CALIB_K(d_m.', oil, [10 10]);
        check(isequal(size(u_row), [1 4]), 'Shape of the uncertainty.');
        [~, ~, ~, ~, ~, a] = INV.CALIB_K(1e-7, oil, [7 45]);
        [~, ~, ~, ~, ~, b] = INV.CALIB_K(1e-7, oil, [2 90]);
        check(isequal(a, b), 'Resolutions are held to the tests.');
        [~, u_part, ~, ~, ~, a] = INV.CALIB_K(1e-7, oil, [NaN 10]);
        check(isnan(a(3)) && all(isfinite(a([1 2 4 5]))) && isnan(u_part), ...
            'An unknown resolution is reported.');
        % A configured value replaces the parts, as does the PEG-200 curve
        [~, u_set, ~, ~, ~, a] = INV.CALIB_K(d_m, ...
            set_k(oil, 'uncertainty', 0.02), resolution);
        check(isequal(u_set, [0.04; 0.02; 0.02; 0.04]) && all(isnan(a(:))), ...
            'A configured uncertainty is one shared variable.');
        [~, u_peg, ~, ~, ~, a] = INV.CALIB_K(d_m, base, resolution);
        check(all(isnan(u_peg)) && all(isnan(a(:))), ...
            'The PEG-200 curve has no parts.');
        [~, u_off, ~, ~, ~, a] = INV.CALIB_K(d_m, ...
            set_k(oil, 'enabled', false), resolution);
        check(~any(u_off) && ~any(a(:)), 'No factor has no uncertainty.');
        expect(@() INV.CALIB_K(d_m, oil, [10 10 10]), ...
            'CALIB_K:InvalidResolution');
        expect(@() INV.CALIB_K(d_m, oil, [0 10]), ...
            'CALIB_K:InvalidResolution');
    end

    function power_law_mass()
        [grid, states, relation, analytic] = lognormal_case();
        cfg = set_k(set_k(base, 'uncertainty', 0.02), 'range_nm', [1 1e5]);
        relation.covariance = diag([0.05 0.03] .^ 2);
        relation.covariance_includes_calibration_1 = false;
        covariance = diag((0.05 * states) .^ 2);
        result = INV.MASS(grid, states, relation, cfg, ...
            struct('covariance_cm6', covariance));
        near(result.mass_ugm3, analytic.mass_ugm3, 1e-9);
        near(result.mass_ugm3, 13.0884, 1e-5);
        derivative = analytic.mass_ugm3 * [log(10), analytic.exponent_slope];
        near(result.u_relation_ugm3, ...
            sqrt(derivative * relation.covariance * derivative.'), 1e-8);
        near(result.u_calibration_ugm3, 0.02 * result.mass_ugm3, 1e-12);
        g = analytic.particle_kg .* analytic.width * 1e15;
        near(result.u_number_ugm3, ...
            sqrt(sum((g * 0.05 .* states) .^ 2)), 1e-12);
        near(result.u_total_ugm3, sqrt(result.u_number_ugm3^2 + ...
            result.u_relation_ugm3^2 + result.u_calibration_ugm3^2), 1e-14);
        check(numel(result.terms_included) == 3 && ...
            strcmp(result.coordinate, 'mobility'), 'Mass terms.');
    end

    function factor_once()
        [grid, states, relation, analytic] = lognormal_case();
        cfg = set_k(base, 'uncertainty', 0.02);
        once = INV.MASS(grid, states, relation, cfg);
        near(once.mass_ugm3, analytic.mass_ugm3, 1e-9);
        relation.calibrated_1 = false;
        raw = INV.MASS(grid, states, relation, cfg);
        d_nm = grid.elements(:);
        cells = states .* analytic.particle_kg ./ hand_k(d_nm) .* ...
            analytic.width * 1e15;
        near(raw.mass_ugm3, sum(cells), 1e-12);
        outside = d_nm < 21.8 | d_nm > 596;
        near(raw.mass_share_out_of_range, ...
            sum(cells(outside)) / sum(cells), 1e-12);
        u = 0.02 * ones(size(d_nm));
        u(outside) = 0.04;
        near(raw.u_calibration_ugm3, sum(cells .* u), 1e-12);
        check(once.u_calibration_ugm3 > 0 && isnan(once.u_relation_ugm3) && ...
            isnan(once.u_number_ugm3), ...
            'The factor uncertainty enters once for calibrated densities.');
    end

    function pairs_against_power_law()
        cfg = set_k(base, 'uncertainty', 0.02);
        temp = 296.15;
        pressure = 101325;
        lambda = 67.30e-9;
        exponent = 2.4;
        grid_dm = INV.Grid([20 3000], 500);
        dm_nm = grid_dm.elements(:);
        states_dm = lognormal(dm_nm, 1e4, 150, 1.6);
        relation = struct('form', 'power_law', 'rho_ref_kg_m3', 500, ...
            'dm_ref_nm', 100, 'exponent', exponent, 'calibrated_1', false);
        smps = INV.MASS(grid_dm, states_dm, relation, cfg);
        rho = 500 * (dm_nm / 100) .^ (exponent - 3);
        dm = dm_nm * 1e-9;
        target = rho / 1000 .* dm .^ 2 .* reference_cc(dm, lambda);
        lo = dm / 100;
        hi = dm * 100;
        for iteration = 1:200
            mid = sqrt(lo .* hi);
            less = mid .^ 2 .* reference_cc(mid, lambda) < target;
            lo(less) = mid(less);
            hi(~less) = mid(~less);
        end
        da = sqrt(lo .* hi);
        slope = (exponent - 1 + log_slope(dm, lambda)) ./ ...
            (2 + log_slope(da, lambda));
        grid_da = INV.Grid({da.' * 1e9});
        pairs = struct('form', 'pairs', 'dm_nm', dm_nm, ...
            'temperature_k', temp, 'pressure_pa', pressure, ...
            'calibrated_1', false);
        aac = INV.MASS(grid_da, states_dm ./ slope, pairs, cfg);
        near(aac.rho_eff_kg_m3, smps.rho_eff_kg_m3, 1e-9);
        near(aac.mass_ugm3, smps.mass_ugm3, 1e-4);
        near(aac.u_calibration_ugm3, smps.u_calibration_ugm3, 1e-4);
        check(strcmp(aac.coordinate, 'aerodynamic') && ...
            isnan(aac.u_relation_ugm3), 'Pair mass terms.');
    end

    function mass_refusals()
        [grid, states, relation] = lognormal_case();
        missing = rmfield(relation, 'calibrated_1');
        expect(@() INV.MASS(grid, states, missing, base), 'MASS:Relation');
        expect(@() INV.MASS(1, states, relation, base), 'MASS:Grid');
        bad = states;
        bad(3) = -1;
        expect(@() INV.MASS(grid, bad, relation, base), 'MASS:States');
        pairs = struct('form', 'pairs', 'dm_nm', [1 2], ...
            'temperature_k', 296.15, 'pressure_pa', 101325, ...
            'calibrated_1', false);
        expect(@() INV.MASS(grid, states, pairs, base), 'MASS:Relation');
        expect(@() INV.MASS(grid, states, relation, base, ...
            struct('window', 1)), 'MASS:Options');
        expect(@() INV.MASS(grid, states, relation, base, ...
            struct('covariance_cm6', 1)), 'MASS:Covariance');
    end

    function uncertainty_terms()
        [grid, states, relation] = lognormal_case();
        % No configured uncertainty and no covariance: no total is reported
        none = INV.MASS(grid, states, relation, base);
        check(isnan(none.u_total_ugm3) && isnan(none.u_number_ugm3) && ...
            isnan(none.u_relation_ugm3) && isnan(none.u_calibration_ugm3) ...
            && isempty(none.terms_included), 'Unavailable total.');
        % Only the available terms enter the total
        cfg = set_k(base, 'uncertainty', 0.02);
        calibration = INV.MASS(grid, states, relation, cfg);
        near(calibration.u_total_ugm3, calibration.u_calibration_ugm3, 1e-14);
        check(isequal(calibration.terms_included, {'calibration'}), ...
            'Available terms.');
        % The number term is the delta propagation of the statistic
        covariance = diag((0.05 * states) .^ 2);
        covariance(1, 2) = 0.3 * sqrt(covariance(1, 1) * covariance(2, 2));
        covariance(2, 1) = covariance(1, 2);
        mass = INV.MASS(grid, states, relation, base, ...
            struct('covariance_cm6', covariance));
        [~, width] = grid.dr();
        g = analytic_weights(grid, relation, width);
        [~, variance] = INV.DELTA_PROP(states, covariance, ...
            @(x, ~) deal(g.' * x, g.'), true(grid.Ne, 1));
        near(mass.u_number_ugm3, sqrt(variance), 1e-12);
        check(isequal(mass.terms_included, {'number'}) && ...
            mass.u_total_ugm3 == mass.u_number_ugm3, 'Number term only.');
        % Semidefinite singular covariances are valid, indefinite ones not
        zero = INV.MASS(grid, states, relation, base, ...
            struct('covariance_cm6', zeros(grid.Ne)));
        check(zero.u_number_ugm3 == 0, 'Zero covariance.');
        expect(@() INV.MASS(grid, states, relation, base, struct( ...
            'covariance_cm6', -eye(grid.Ne))), 'MASS:Covariance');
        skew = eye(grid.Ne);
        skew(1, 2) = 0.5;
        expect(@() INV.MASS(grid, states, relation, base, ...
            struct('covariance_cm6', skew)), 'MASS:Covariance');
        % Two neighbouring cells at the peak correlated beyond unity
        j = round(grid.Ne / 2) + (0:1);
        indefinite = diag((0.05 * states) .^ 2);
        indefinite(j(1), j(2)) = 2 * sqrt(indefinite(j(1), j(1)) * ...
            indefinite(j(2), j(2)));
        indefinite(j(2), j(1)) = indefinite(j(1), j(2));
        expect(@() INV.MASS(grid, states, relation, base, struct( ...
            'covariance_cm6', indefinite)), 'MASS:Covariance');
        % The power-law covariance obeys the same rules
        relation.covariance = zeros(2);
        expect(@() INV.MASS(grid, states, relation, base), 'MASS:Relation');
        relation.covariance_includes_calibration_1 = false;
        zero = INV.MASS(grid, states, relation, base);
        check(zero.u_relation_ugm3 == 0, 'Zero relation covariance.');
        relation.covariance = -eye(2);
        expect(@() INV.MASS(grid, states, relation, base), 'MASS:Relation');
        relation.covariance = [1 0.5; 0 1];
        expect(@() INV.MASS(grid, states, relation, base), 'MASS:Relation');
        relation.covariance = [1 2; 2 1];
        expect(@() INV.MASS(grid, states, relation, base), 'MASS:Relation');
        relation.covariance = [1 0; 0 1i];
        expect(@() INV.MASS(grid, states, relation, base), 'MASS:Relation');
        relation.covariance = [1 0; 0 NaN];
        expect(@() INV.MASS(grid, states, relation, base), 'MASS:Relation');
    end

    function calibration_counted_once()
        % M = 100 ug/m3 with a 10 percent k(dm) uncertainty, already held by...
            % ...the relation as Var(log10 rho_ref) = (0.1/ln 10)^2 and...
            % ...Var(Dm) = 0. The relation term is 100 ln10 (0.1/ln10) = 10...
            % ...and the total stays 10, not sqrt(10^2 + 10^2) = 14.142
        [grid, states, relation, analytic] = lognormal_case();
        states = states * 100 / analytic.mass_ugm3;
        cfg = set_k(set_k(base, 'uncertainty', 0.1), 'range_nm', [1 1e5]);
        relation.covariance = diag([(0.1 / log(10))^2, 0]);
        relation.covariance_includes_calibration_1 = true;
        held = INV.MASS(grid, states, relation, cfg);
        near(held.mass_ugm3, 100, 1e-9);
        near(held.u_relation_ugm3, 10, 1e-9);
        near(held.u_calibration_ugm3, 10, 1e-9);
        near(held.u_total_ugm3, 10, 1e-9);
        check(held.calibration_in_relation_1 && ...
            isequal(held.terms_included, {'relation'}), ...
            'The calibration term leaves the total.');
        % A covariance conditional on the calibration adds the term once
        relation.covariance_includes_calibration_1 = false;
        conditional = INV.MASS(grid, states, relation, cfg);
        near(conditional.u_total_ugm3, sqrt(200), 1e-9);
        near(conditional.u_total_ugm3 / held.u_total_ugm3, 1.41421, 1e-5);
        check(~conditional.calibration_in_relation_1 && ...
            isequal(conditional.terms_included, ...
            {'relation', 'calibration'}), 'Both terms enter the total.');
        % Only a calibrated relation can hold the factor
        relation.covariance_includes_calibration_1 = true;
        relation.calibrated_1 = false;
        expect(@() INV.MASS(grid, states, relation, cfg), 'MASS:Relation');
        relation.calibrated_1 = true;
        relation.covariance_includes_calibration_1 = 1;
        expect(@() INV.MASS(grid, states, relation, cfg), 'MASS:Relation');
    end

    function [grid, states, relation, analytic] = lognormal_case()
        % N 1e4 cm^-3, CMD 150 nm, GSD 1.6, rho 500 kg/m3 at 100 nm, Dm 2.4
        grid = INV.Grid([5 8000], 600);
        d_nm = grid.elements(:);
        states = lognormal(d_nm, 1e4, 150, 1.6);
        relation = struct('form', 'power_law', 'rho_ref_kg_m3', 500, ...
            'dm_ref_nm', 100, 'exponent', 2.4, 'calibrated_1', true);
        s2 = log(1.6)^2;
        analytic.mass_ugm3 = 1e4 * 1e6 * pi / 6 * 500 * ...
            (100e-9)^(3 - 2.4) * ...
            (150e-9)^2.4 * exp(2.4^2 * s2 / 2) * 1e9;
        analytic.exponent_slope = log(150 / 100) + 2.4 * s2;
        analytic.particle_kg = pi / 6 * 500 * (d_nm / 100) .^ (2.4 - 3) .* ...
            (d_nm * 1e-9) .^ 3;
        [~, analytic.width] = grid.dr();
    end

    function cfg = set_k(cfg, field, value)
        cfg.calibration.k_dm.(field) = value;
        if strcmp(field, 'range_nm'), value = value * 1e-9; end
        cfg.si.calibration.k_dm.(field) = value;
    end
end

function g = analytic_weights(grid, relation, width)
% "analytic_weights" gives the mass per unit dN/dlog10(d) of each cell (ug/m3).
d = grid.elements(:) * 1e-9;
rho = relation.rho_ref_kg_m3 * ...
    (d / (relation.dm_ref_nm * 1e-9)) .^ (relation.exponent - 3);
g = pi / 6 * rho .* d .^ 3 .* width * 1e15;
end

function k = hand_k(d_nm)
% "hand_k" evaluates the published factor with dm in nm.
k = 1.27 - 3.598 * d_nm .^ -0.8376;
end

function j = jacobian_rows(d_nm)
% "jacobian_rows" gives the derivatives of k in offset, coefficient, exponent.
d_nm = d_nm(:);
j = [ones(size(d_nm)), d_nm .^ -0.8376, -3.598 * d_nm .^ -0.8376 .* log(d_nm)];
end

function n = lognormal(d_nm, total, cmd, gsd)
% "lognormal" gives dN/dlog10(d) of a lognormal number distribution.
s = log10(gsd);
n = total / (sqrt(2 * pi) * s) * exp(-(log10(d_nm / cmd)) .^ 2 / (2 * s^2));
end

function cc = reference_cc(d, lambda)
% "reference_cc" evaluates Kim et al. (2005, Eq. 34) independently.
kn = 2 * lambda ./ d;
cc = 1 + kn .* (1.165 + 0.483 * exp(-0.997 ./ kn));
end

function g = log_slope(d, lambda)
% "log_slope" gives d ln(Cc)/d ln(d) of the same slip correction.
kn = 2 * lambda ./ d;
e = 0.483 * exp(-0.997 ./ kn);
g = -kn .* (1.165 + e .* (1 + 0.997 ./ kn)) ./ reference_cc(d, lambda);
end

function near(actual, expected, tolerance)
% "near" checks a relative error without a unit-dependent absolute floor.
check(isequal(size(actual), size(expected)) && ...
    all(isfinite(actual(:))) && ...
    all(abs(actual(:) - expected(:)) <= tolerance * abs(expected(:))), ...
    'Numerical relation exceeds its tolerance.');
end

function check(value, message)
% "check" reports a failed relation.
if ~isscalar(value) || ~value
    error('sootMosaic:QA:InvCalibMassFailed', '%s', message);
end
end

function expect(action, suffix)
% "expect" checks the identifier of a refused input.
identifier = '';
try
    action();
catch err
    identifier = err.identifier;
end
check(endsWith(identifier, suffix), ['Expected refusal ' suffix]);
end
