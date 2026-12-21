function report = TEST_INV_FACTORIZATION()
% "TEST_INV_FACTORIZATION" checks the reusable factorization of BAYESF.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     report: Named cases and pass flags. Any failure raises...
%         ...sootMosaic:QA:InvFactorizationFailed. Fixtures are synthetic
% ----------------------------------------------------------------------- %
% Method: Sipkens et al. (2020, part II, Eqs. 30-34). The factorization...
%     ...holds the singular system of the prior-whitened kernel, which does...
%     ...not depend on the column observation.

try
    tests = {@reuse_equals_fresh, @new_observation, @mismatch_refusals, ...
        @several_scans, @large_kernel_swap, @no_extra_decomposition, @counted_decompositions};
    names = {'Reused factorization gives the fresh result', ...
        'Several observations share one factorization', ...
        'Kernel, family and length mismatches are refused', ...
        'Factorization of several scans', ...
        'Swapped entries of a large kernel are refused', ...
        'Reuse performs no decomposition of the kernel', ...
        'Counted QR and SVD calls of fresh and reused solves'};
    pass = false(size(tests));
    for k = 1:numel(tests)
        tests{k}();
        pass(k) = true;
    end
    report = struct('name', names(:), 'pass', num2cell(pass(:)));
catch err
    error('sootMosaic:QA:InvFactorizationFailed', '%s (%s)', err.message, err.identifier);
end

    function [a, b, grid] = problem(seed, rows)
        stream = RandStream('twister', 'Seed', seed);
        n = 14;
        grid = logspace(1.5, 2.7, n);
        centers = linspace(-1, 1, rows)';
        a = zeros(rows, n);
        for j = 1:n
            a(:, j) = exp(-(centers-(-1+2*(j-1)/(n-1))).^2/0.18);
        end
        truth = exp(-((1:n)'-7).^2/12);
        b = a*truth + 0.01*randn(stream, rows, 1);
    end

    function reuse_equals_fresh()
        [a, b, grid] = problem(3, 24);
        opts = struct('families_1', {{'tk1', 'tk2', 'exp'}}, ...
            'length_grid_decades', [0.1, 0.4, 0.8]);
        first = INV.BAYESF(a, b, grid, opts);
        check(isfield(first, 'factorization_1') && ...
            isequal(size(first.factorization_1.entries), [1, 3]), ...
            'The result carries its factorization.');
        check(isempty(first.options_1.factorization_1), ...
            'The options do not repeat the factorization.');
        again = opts;
        again.factorization_1 = first.factorization_1;
        second = INV.BAYESF(a, b, grid, again);
        near(second.pooled_log_evidence_1, first.pooled_log_evidence_1, 0);
        near(second.family_probability_1, first.family_probability_1, 0);
        near(second.selected_1{1}.map_cm3_inv, first.selected_1{1}.map_cm3_inv, 0);
        near(second.selected_1{1}.lambda_cm3, first.selected_1{1}.lambda_cm3, 0);
        check(isequaln(second.factorization_1, first.factorization_1), ...
            'The returned factorization is the one passed in.');
    end

    function new_observation()
        [a, b, grid] = problem(3, 24);
        [~, b2] = problem(11, 24);
        opts = struct('families_1', {{'tk1', 'tk2'}});
        first = INV.BAYESF(a, b, grid, opts);
        again = opts;
        again.factorization_1 = first.factorization_1;
        reused = INV.BAYESF(a, b2, grid, again);
        fresh = INV.BAYESF(a, b2, grid, opts);
        near(reused.pooled_log_evidence_1, fresh.pooled_log_evidence_1, 0);
        near(reused.selected_1{1}.map_cm3_inv, fresh.selected_1{1}.map_cm3_inv, 0);
        check(max(abs(reused.pooled_log_evidence_1 - ...
            first.pooled_log_evidence_1)) > 1e-3, ...
            'The new observation changes the evidence.');
    end

    function mismatch_refusals()
        [a, b, grid] = problem(3, 24);
        opts = struct('families_1', {{'tk1', 'tk2'}});
        first = INV.BAYESF(a, b, grid, opts);
        again = opts;
        again.factorization_1 = first.factorization_1;
        expect(@() INV.BAYESF(a*(1+1e-6), b, grid, again), ...
            'sootMosaic:BAYESF:Factorization');
        flipped = a(end:-1:1, :);
        expect(@() INV.BAYESF(flipped, b, grid, again), ...
            'sootMosaic:BAYESF:Factorization');
        other = again;
        other.families_1 = {'tk1'};
        expect(@() INV.BAYESF(a, b, grid, other), ...
            'sootMosaic:BAYESF:Factorization');
        other = again;
        other.length_grid_decades = [0.1, 0.5];
        expect(@() INV.BAYESF(a, b, grid, other), ...
            'sootMosaic:BAYESF:Factorization');
        broken = again;
        broken.factorization_1 = struct('entries', 1);
        expect(@() INV.BAYESF(a, b, grid, broken), ...
            'sootMosaic:BAYESF:Factorization');
        wide = problem(3, 26);
        expect(@() INV.BAYESF(wide, b, grid, again), ...
            'sootMosaic:BAYESF:Input');
        % The factorization of other scans does not fit one more scan
        expect(@() INV.BAYESF({a, a}, {b, b}, grid, again), ...
            'sootMosaic:BAYESF:Factorization');
    end

    function large_kernel_swap()
        % Entries that a strided sample misses, swapped with the norm kept
        a = ones(2500, 2);
        a(4, 1) = 2;
        a(9, 1) = 3;
        b = zeros(2500, 1);
        b(4) = 1;
        opts = struct('families_1', {{'tk0', 'tk1'}});
        first = INV.BAYESF(a, b, 2, opts);
        again = opts;
        again.factorization_1 = first.factorization_1;
        near(INV.BAYESF(a, b, 2, again).pooled_log_evidence_1, ...
            first.pooled_log_evidence_1, 0);
        swapped = a;
        swapped(4, 1) = 3;
        swapped(9, 1) = 2;
        check(norm(swapped, 'fro') == norm(a, 'fro'), 'Same norm.');
        expect(@() INV.BAYESF(swapped, b, 2, again), ...
            'sootMosaic:BAYESF:Factorization');
        sparse_kernel = sparse(a);
        expect(@() INV.BAYESF(sparse_kernel, b, 2, again), ...
            'sootMosaic:BAYESF:Factorization');
        % Same sparse pattern, two stored values swapped with the norm kept
        sparse_first = INV.BAYESF(sparse_kernel, b, 2, opts);
        sparse_again = opts;
        sparse_again.factorization_1 = sparse_first.factorization_1;
        near(INV.BAYESF(sparse_kernel, b, 2, sparse_again).pooled_log_evidence_1, ...
            sparse_first.pooled_log_evidence_1, 0);
        expect(@() INV.BAYESF(sparse(swapped), b, 2, sparse_again), ...
            'sootMosaic:BAYESF:Factorization');
    end

    function no_extra_decomposition()
        % A cached singular system that is changed on purpose must show in the
        % cross-check of the reuse path, which proves that no new decomposition
        % of the kernel and prior takes place
        [a, b, grid] = problem(3, 24);
        [~, b2] = problem(11, 24);
        opts = struct('families_1', {{'tk1'}});
        first = INV.BAYESF(a, b, grid, opts);
        l = INV.TIKHONOV_LPR(1, 14);
        factor = first.factorization_1.entries{1, 1}{1};
        lambda = first.curves_1{1, 1}(1).lambda_cm3;
        plain = INV.LAMBDA_XCHECK(a, b, l, lambda);
        cached = INV.LAMBDA_XCHECK(a, b, l, lambda, factor);
        near(cached.gcv_1, plain.gcv_1, 1e-9*max(abs(plain.gcv_1)));
        near(cached.residual2_1, plain.residual2_1, ...
            1e-9*max(abs(plain.residual2_1)));
        tampered = first.factorization_1;
        tampered.entries{1, 1}{1}.s = 2*factor.s;
        again = opts;
        again.factorization_1 = tampered;
        reused = INV.BAYESF(a, b2, grid, again);
        lambda2 = reused.curves_1{1, 1}(1).lambda_cm3;
        changed = factor;
        changed.s = 2*factor.s;
        expected = INV.LAMBDA_XCHECK(a, b2, l, lambda2, changed);
        honest = INV.LAMBDA_XCHECK(a, b2, l, lambda2);
        near(reused.selected_1{1}.xcheck_1.gcv_1, expected.gcv_1, ...
            1e-12*max(abs(expected.gcv_1)));
        check(max(abs(expected.gcv_1-honest.gcv_1)) > 1e-6*max(abs(honest.gcv_1)), ...
            'The changed system differs from the true one.');
        % The standalone call keeps refusing a system of the wrong shape
        bad = factor;
        bad.s = bad.s(1:end-1);
        expect(@() INV.LAMBDA_XCHECK(a, b, l, lambda, bad), ...
            'sootMosaic:LAMBDA_XCHECK:Input');
    end

    function counted_decompositions()
        % Calls of the one private routine that holds the QR and SVD of the
        % prior-whitened kernel, counted with the profiler
        [a, b, grid] = problem(3, 24);
        [~, b2] = problem(11, 24);
        opts = struct('families_1', {{'tk1', 'tk2'}});
        first = decompositions(@() INV.BAYESF(a, b, grid, opts));
        check(first.n == 2, 'A fresh solve decomposes once per family.');
        again = opts;
        again.factorization_1 = first.result.factorization_1;
        same = decompositions(@() INV.BAYESF(a, b, grid, again));
        check(same.n == 0, 'Reuse with the same observation decomposes nothing.');
        other = decompositions(@() INV.BAYESF(a, b2, grid, again));
        check(other.n == 0, 'Reuse with a new observation decomposes nothing.');
        l = INV.TIKHONOV_LPR(1, 14);
        factor = first.result.factorization_1.entries{1, 1}{1};
        lambda = first.result.curves_1{1, 1}(1).lambda_cm3;
        plain = decompositions(@() INV.LAMBDA_XCHECK(a, b, l, lambda));
        check(plain.n == 1, 'The standalone cross-check decomposes once.');
        cached = decompositions(@() INV.LAMBDA_XCHECK(a, b, l, lambda, factor));
        check(cached.n == 0, 'The cross-check with a cached system decomposes nothing.');
    end

    function out = decompositions(run)
        profile off;
        profile clear;
        profile on;
        stop = onCleanup(@() profile('off'));
        out.result = run();
        profile off;
        info = profile('info');
        files = {info.FunctionTable.FileName};
        hit = endsWith(files, 'prior_singular_system.m');
        out.n = sum([info.FunctionTable(hit).NumCalls]);
        profile clear;
    end

    function several_scans()
        [a1, b1, grid] = problem(3, 24);
        [a2, b2] = problem(5, 20);
        opts = struct('families_1', {{'tk1', 'tk2'}});
        first = INV.BAYESF({a1, a2}, {b1, b2}, grid, opts);
        check(isequal(size(first.factorization_1.entries), [2, 2]), ...
            'One entry per scan and family.');
        [~, c1] = problem(8, 24);
        [~, c2] = problem(9, 20);
        again = opts;
        again.factorization_1 = first.factorization_1;
        reused = INV.BAYESF({a1, a2}, {c1, c2}, grid, again);
        fresh = INV.BAYESF({a1, a2}, {c1, c2}, grid, opts);
        near(reused.pooled_log_evidence_1, fresh.pooled_log_evidence_1, 0);
        near(reused.selected_1{2}.map_cm3_inv, fresh.selected_1{2}.map_cm3_inv, 0);
    end
end

function near(actual, expected, tolerance)
check(isequal(size(actual), size(expected)) && ...
    all(isfinite(actual(:))) && ...
    all(abs(actual(:)-expected(:)) <= tolerance), 'Numerical comparison.');
end

function expect(fun, identifier)
caught = false;
try
    fun();
catch err
    caught = strcmp(err.identifier, identifier);
end
check(caught, 'Expected refusal.');
end

function check(condition, message)
if ~isscalar(condition) || ~condition
    error('sootMosaic:QA:InvFactorizationFailed', '%s', message);
end
end
