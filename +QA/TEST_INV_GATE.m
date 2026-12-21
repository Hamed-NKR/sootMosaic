function report = TEST_INV_GATE()
% "TEST_INV_GATE" checks the arithmetic and the predicate of the release gate.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     report: Struct array with name, pass and detail. Any failure raises...
%         ...sootMosaic:QA:InvGateFailed. The tables are constructed, no...
%         ...validation draw is run
% ----------------------------------------------------------------------- %
% Method: Wilson (1927) score interval; exact binomial sums for the...
%     ...two-stage rule, X ~ Bin(200, p) and Y ~ Bin(400, p), pass when X...
%     ...>= 180 or X + Y >= 552; SHA-256 over newline-normalized files.
% Reimplementation from the published methods. Synthetic values only.

% Running the checks in turn and reporting each as one entry
try
    tests = {@pass_probability, @count_rule, @wilson_limits, @pooled_rules, ...
        @characteristics, @predicate_pass_fail, @predicate_scope, ...
        @predicate_records, @predicate_stored_flags, @catalog_authority, ...
        @unresolved_predictive, ...
        @manifest_refusals, ...
        @withholding_evidence, @digest_rules, @driver_stages, ...
        @population_rule, @kernel_cache, @procedure_configuration, ...
        @certificate_configuration};
    % Entry names in the order of the checks
    names = {'Exact pass probability of the two-stage rule', ...
        'Count rule and its refusals', 'Wilson limits of the first stage', ...
        'Pooled rules use first-stage draws only', ...
        'Operating characteristics per product and row', ...
        'Predicate on constructed result tables', ...
        'Product scope, experimental, withheld and incomplete rows', ...
        'Record mode, digests and draw counts', ...
        'Predicate recomputes from counts', ...
        'Kind, product and release draws from the manifest', ...
        'Unresolved predictive checks leave their row incomplete', ...
        'Incomplete records against the manifest', ...
        'Withholding declarations, draw budget and confirmation evidence', ...
        'Dependency digest follows the mandatory and the listed files', ...
        'Driver stages and statuses on a constructed catalog', ...
        'Unresolved population tests leave the rule incomplete', ...
        'Kernel cache against direct kernels', ...
        'Procedure configuration reaches the cases and the digest', ...
        'Certificate of the supplied configuration and recorded overrides'};
    % Report entries that become passed as each check completes
    report = repmat(struct('name', '', 'pass', false, 'detail', []), ...
        numel(tests), 1);
    for case_index = 1:numel(tests)
        tests{case_index}();
        report(case_index) = struct('name', names{case_index}, ...
            'pass', true, 'detail', []);
    end
% A failure becomes the suite error with the original message and identifier
catch err
    error('sootMosaic:QA:InvGateFailed', '%s (%s)', err.message, err.identifier);
end

    function pass_probability()
        % Failure at 95 percent coverage against an independent sum and a...
            % ...fixed value (-)
        near(failure_by_sum(0.95), 7.96e-5, 0.005e-5);
        near(INV.RELEASE_GATE('pass_probability', 0.95).failure, ...
            failure_by_sum(0.95), 1e-12);
        % Pass probability at 90 and 85 percent coverage against fixed...
            % ...values (-)
        near(INV.RELEASE_GATE('pass_probability', 0.90).pass, 0.562, 5e-4);
        near(INV.RELEASE_GATE('pass_probability', 0.85).pass, 0.0255, 5e-5);
        near(INV.RELEASE_GATE('pass_probability', 0.90).pass, ...
            1-failure_by_sum(0.90), 1e-12);
        % Coverage of 1 always passes and coverage of 0 never passes
        near(INV.RELEASE_GATE('pass_probability', 1).pass, 1, 0);
        near(INV.RELEASE_GATE('pass_probability', 0).pass, 0, 0);
        % A coverage above 1 is refused
        expect(@() INV.RELEASE_GATE('pass_probability', 1.2), ...
            'sootMosaic:RELEASE_GATE:Probability');
    end

    function count_rule()
        % Count rule with 180 of 200 at the first stage and 552 of 600 combined
        g = @(varargin) INV.RELEASE_GATE('case', varargin{:});
        % A first-stage pass needs no confirmation
        check(g(180, 200, [], []).pass && ~g(180, 200, [], []).needs_confirmation, ...
            'Pass at 180 of 200.');
        % Combined counts on both sides of 552 of 600
        r = g(179, 200, 373, 400);
        check(r.pass && strcmp(r.stage, 'confirmed'), ...
            'Confirmed at 552 of 600.');
        check(~g(179, 200, 372, 400).pass, 'Fail at 551 of 600.');
        % Fewest first-stage successes that confirmation can still rescue
        check(g(152, 200, 400, 400).pass && ~g(151, 200, 400, 400).pass, ...
            'Limit of the confirmation stage.');
        % A failed first stage without confirmation counts is not passed
        r = g(179, 200, [], []);
        check(~r.pass && r.needs_confirmation && ...
            strcmp(r.status, 'confirmation missing'), ...
            'A failed first stage needs its confirmation.');
        % Counts that break the rule are refused
        expect(@() g(190, 200, 300, 400), 'sootMosaic:RELEASE_GATE:Counts');
        expect(@() g(150, 100, [], []), 'sootMosaic:RELEASE_GATE:Counts');
        expect(@() g(201, 200, [], []), 'sootMosaic:RELEASE_GATE:Counts');
        expect(@() g(100, 200, 300, 399), 'sootMosaic:RELEASE_GATE:Counts');
    end

    function wilson_limits()
        % Wilson limits at the first-stage pass counts and at fixed values (-)
        w = INV.RELEASE_GATE('wilson', 180, 200);
        check(w.lower >= 0.85 && w.lower < 0.851, 'Lower limit of 180 of 200.');
        w = INV.RELEASE_GATE('wilson', 179, 200);
        check(w.lower < 0.85, 'Lower limit of 179 of 200.');
        % Interior and upper limits at 190 and 200 of 200 (-)
        w = INV.RELEASE_GATE('wilson', 190, 200);
        near([w.lower, w.upper], [0.911, 0.973], 6e-4);
        w = INV.RELEASE_GATE('wilson', 200, 200);
        near([w.lower, w.upper], [0.981, 1], 6e-4);
    end

    function pooled_rules()
        % Pooled proportion limits of 0.90 and 0.99 on 1800 draws
        p = @(x, n) INV.RELEASE_GATE('pooled', x, n);
        check(p(1620, 1800).pass && p(1782, 1800).pass, ...
            'Both limits of the pooled proportion are inside.');
        check(~p(1619, 1800).pass && ~p(1783, 1800).pass, ...
            'Just outside both limits.');
        check(p(180, 200).pass && ~p(200, 200).pass, ...
            'No interval enters the pooled rule.');
        % One-sided pooled rule on the Wilson upper limit at 0.95
        o = INV.RELEASE_GATE('pooled_one_sided', 1710, 1800);
        check(o.pass, 'Wilson upper limit at 0.95 passes.');
        o = INV.RELEASE_GATE('pooled_one_sided', 1600, 1800);
        check(~o.pass, 'A bound well below 0.95 fails.');
        % Confirmation draws stay out of the pooled counts
        t = constructed(false);
        t.cases(1).x1 = 179;
        t.cases(1).x2 = 400;
        t.cases(1).n2 = 400;
        % Pooled draws against the sum of the first-stage draws of the row
        d = INV.RELEASE_GATE('evaluate', t, []);
        k = strcmp({d.rows.row}, 'row_a');
        check(d.rows(k).n == sum([t.cases(strcmp({t.cases.row}, 'row_a')).n1]), ...
            'Pooled draws are first-stage draws only.');
    end

    function characteristics()
        % Count rule over 60 independent cases at 95 percent coverage...
            % ...against fixed values (-)
        c = INV.RELEASE_GATE('characteristics', 60, 0.95, 1800);
        near(c.per_case_failure, 7.96e-5, 0.005e-5);
        near(c.independent_failure, 0.00477, 5e-6);
        near(c.union_bound, 0.00478, 5e-6);
        check(c.pooled_failure < 1e-12, 'Pooled failure below 1e-12.');
        % Per product and row from the eligible cases and their draws
        t = constructed(false);
        k = find(strcmp({t.cases.row}, 'row_a'), 1);
        t.cases(k).n1 = 150;
        t.cases(k).x1 = 140;
        rc = INV.RELEASE_GATE('row_characteristics', t, 0.95, []);
        tandem = rc.products(strcmp({rc.products.product}, 'tandem'));
        row = tandem.rows(strcmp({tandem.rows.row}, 'row_a'));
        check(isscalar(row) && row.eligible_cases == 5 && ...
            row.pooled_draws == 1000 && row.not_scored == 1, ...
            'Eligible cases and actual draws of the row.');
        % Components of the five cases and the pooled rule of 1000 draws,...
            % ...the joint failure at most their sum
        f = INV.RELEASE_GATE('pass_probability', 0.95).failure;
        near(row.case_failure, 1-(1-f)^5, 1e-15);
        check(row.row_failure <= row.row_failure_bound+1e-15 && ...
            row.row_failure >= max(row.case_failure, row.pooled_failure) ...
            -1e-15, 'Joint row failure between its components and their sum.');
        % One statistic of 200 draws. The pooled range 180 to 198 of 200...
            % ...already implies the first-stage pass, so the row fails...
            % ...exactly when X < 180 or X > 198, X ~ Bin(200, 0.95)
        one = constructed(false);
        one.cases = one.cases(1);
        rc = INV.RELEASE_GATE('row_characteristics', one, 0.95, []);
        row = rc.products(1).rows(1);
        x = (0:200)';
        mass = exp(lchoose(200, x)+x*log(0.95)+(200-x)*log(0.05));
        independent = sum(mass(x < 180 | x > 198));
        near(independent, 0.00156393635, 5e-12);
        near(row.row_failure, independent, 1e-13);
        % The standalone bound row enters the standalone product only
        check(~any(strcmp({tandem.rows.row}, 'row_standalone')) && ...
            contains(rc.assumption, 'independent'), ...
            'Product scope and the stated assumption.');
    end

    function predicate_pass_fail()
        % Record of a passing constructed table and its release decision
        root = package_root();
        cfg = base_config();
        t = constructed(false);
        rec = INV.RELEASE_GATE('record', t, cfg, root, 'full');
        r = INV.RELEASE_GATE('predicate', rec, [], root, cfg, 'tandem', ...
            manifest_for(t));
        check(r.releasable && strcmp(r.message, 'releasable'), ...
            'Constructed passing table is releasable.');
        % Without a manifest nothing is releasable
        r = INV.RELEASE_GATE('predicate', rec, [], root, cfg, 'tandem');
        check(~r.releasable && any(contains(r.reasons, 'no manifest')), ...
            'No manifest, no release.');
        % One case failed in the first stage, confirmed and not confirmed
        t2 = constructed(false);
        t2.cases(2).x1 = 179;
        r = predicate(t2, cfg, root, 'tandem');
        check(~r.releasable && any(contains(r.reasons, 'case incomplete')), ...
            'Missing confirmation blocks release.');
        % Confirmation at 373 of 400 gives 552 of 600
        t2.cases(2).x2 = 373;
        t2.cases(2).n2 = 400;
        check(predicate(t2, cfg, root, 'tandem').releasable, ...
            'Confirmation at 552 of 600 releases.');
        % One success fewer gives 551 of 600
        t2.cases(2).x2 = 372;
        check(~predicate(t2, cfg, root, 'tandem').releasable, ...
            'Confirmation at 551 of 600 does not.');
        % Pooled rule alone
        t3 = constructed(false);
        for k = find(strcmp({t3.cases.row}, 'row_a'))
            t3.cases(k).x1 = 200;
        end
        r = predicate(t3, cfg, root, 'tandem');
        check(~r.releasable && any(contains(r.reasons, 'pooled rule')), ...
            'Pooled proportion above 0.99 blocks release.');
        % Pending row
        t4 = constructed(true);
        r = predicate(t4, cfg, root, 'tandem');
        check(~r.releasable && strcmp(r.message, 'not releasable, pending') ...
            && ~isempty(r.pending), 'A pending row blocks release.');
        % A failing rule row and a rule row run at fewer draws
        t5 = constructed(false);
        t5.rules(1).pass = false;
        check(~predicate(t5, cfg, root, 'tandem').releasable, ...
            'A failing rule row blocks release.');
        % A rule row run at only 20 draws
        t5.rules(1).pass = true;
        t5.rules(1).draws = 20;
        check(~predicate(t5, cfg, root, 'tandem').releasable, ...
            'A rule row below its release draws blocks release.');
    end

    function predicate_scope()
        % Tables with one failing row of each kind
        root = package_root();
        cfg = base_config();
        t = constructed(false);
        % A failing standalone row blocks only the standalone product
        k = find(strcmp({t.cases.row}, 'row_standalone'), 1);
        t.cases(k).x1 = 100;
        check(predicate(t, cfg, root, 'tandem').releasable, ...
            'A failing standalone row does not block the tandem product.');
        check(~predicate(t, cfg, root, 'standalone').releasable, ...
            'It blocks the standalone product.');
        t = constructed(false);
        % An experimental row blocks no product
        k = find(strcmp({t.cases.row}, 'row_experimental'), 1);
        t.cases(k).x1 = 100;
        check(predicate(t, cfg, root, 'tandem').releasable && ...
            predicate(t, cfg, root, 'standalone').releasable, ...
            'An experimental row blocks neither product.');
        t = constructed(false);
        % A case withheld for an expected reason is not scored and does not...
            % ...block
        k = find(strcmp({t.cases.row}, 'row_a'), 1);
        t.cases(k).status = 'withheld';
        t.cases(k).x1 = 0;
        t.cases(k).n1 = 12;
        t.cases(k).withheld_reason = {'second population'};
        t.cases(k).expected_withholding = {'second population', ...
            'tail above top'};
        t.cases(k).draws_used = 800;
        d = INV.RELEASE_GATE('evaluate', t, [], manifest_for(t));
        check(predicate(t, cfg, root, 'tandem').releasable && ...
            strcmp(d.cases(k).validation, 'withheld') && ...
            ~d.cases(k).coverage, ...
            'A case withheld for an expected reason is not scored.');
        % The pooled rule of the row counts only the scored cases
        row = d.rows(strcmp({d.rows.row}, 'row_a'));
        check(row.n == 5*200 && row.evaluated_cases == 5, ...
            'A withheld case stays out of the pooled rule.');
        % Withholding for another reason, or without an expected reason,...
            % ...leaves the case incomplete and blocks
        t.cases(k).withheld_reason = {'screen unresolved'};
        r = predicate(t, cfg, root, 'tandem');
        check(~r.releasable && any(contains(r.reasons, 'case incomplete')), ...
            'An unexpected withholding reason blocks release.');
        t.cases(k).withheld_reason = {'second population'};
        t.cases(k).expected_withholding = {};
        check(~predicate(t, cfg, root, 'tandem').releasable, ...
            'Withholding that no case expects blocks release.');
        % A row whose every case is withheld as expected is withheld, not...
            % ...passed as coverage
        t = constructed(false);
        for k = find(strcmp({t.cases.row}, 'row_a'))
            t.cases(k).n1 = 3;
            t.cases(k).x1 = 3;
            t.cases(k).withheld_reason = {'second population'};
            t.cases(k).expected_withholding = {'second population'};
            t.cases(k).draws_used = 800;
        end
        d = INV.RELEASE_GATE('evaluate', t, [], manifest_for(t));
        row = d.rows(strcmp({d.rows.row}, 'row_a'));
        check(strcmp(row.validation, 'withheld') && row.evaluated_cases == 0 ...
            && isnan(row.pooled.p_hat), 'A wholly withheld row is withheld.');
    end

    function predicate_records()
        % Records of other modes, digests and draw counts
        root = package_root();
        cfg = base_config();
        t = constructed(false);
        % A short record is not a full run
        rec = INV.RELEASE_GATE('record', t, cfg, root, 'short');
        r = INV.RELEASE_GATE('predicate', rec, [], root, cfg, 'tandem', ...
            manifest_for(t));
        check(~r.releasable && any(contains(r.reasons, 'not a full run')), ...
            'A short record is not releasable.');
        % A missing record cannot release
        r = INV.RELEASE_GATE('predicate', [], [], root, cfg, 'tandem', ...
            manifest_for(t));
        check(~r.releasable && any(contains(r.reasons, 'no gate record')), ...
            'No record, no release.');
        % One character of each digest is changed in turn
        rec = INV.RELEASE_GATE('record', t, cfg, root, 'full');
        bad = rec;
        bad.dependency_digest(1) = flip(bad.dependency_digest(1));
        r = INV.RELEASE_GATE('predicate', bad, [], root, cfg, 'tandem', ...
            manifest_for(t));
        check(~r.releasable && any(contains(r.reasons, 'dependency digest')), ...
            'Another dependency digest.');
        % Same change in the configuration digest
        bad = rec;
        bad.configuration_digest(1) = flip(bad.configuration_digest(1));
        r = INV.RELEASE_GATE('predicate', bad, [], root, cfg, 'tandem', ...
            manifest_for(t));
        check(~r.releasable && any(contains(r.reasons, 'configuration digest')), ...
            'Another configuration digest.');
        % A changed hashed section and a changed section that is not hashed
        cfg2 = cfg;
        cfg2.grid.n_per_decade_test = 1;
        r = INV.RELEASE_GATE('predicate', rec, [], root, cfg2, 'tandem', ...
            manifest_for(t));
        check(~r.releasable && any(contains(r.reasons, 'configuration digest')), ...
            'A changed hashed section changes the configuration digest.');
        cfg3 = cfg;
        cfg3.scan = struct('changed', 1);
        r = INV.RELEASE_GATE('predicate', rec, [], root, cfg3, 'tandem', ...
            manifest_for(t));
        check(r.releasable, 'A section that is not hashed does not.');
        % The counter, scan-response and penetration settings are hashed,...
            % ...the sample tubes of a data set are not
        cfg4 = cfg;
        cfg4.cpc = struct('unity_bound_max_deficit', 0.02);
        d0 = INV.RELEASE_GATE('digest', root, cfg, []);
        d4 = INV.RELEASE_GATE('digest', root, cfg4, []);
        cfg5 = cfg;
        cfg5.scan_response = struct('enabled', false);
        d5 = INV.RELEASE_GATE('digest', root, cfg5, []);
        cfg6 = cfg;
        cfg6.penetration = struct('model', 'one');
        cfg7 = cfg6;
        cfg7.penetration.tubes = {struct('length_m', 1)};
        d6 = INV.RELEASE_GATE('digest', root, cfg6, []);
        d7 = INV.RELEASE_GATE('digest', root, cfg7, []);
        cfg7.penetration.tubes = {struct('length_m', 1, 'scan_kind', 'sweep', ...
            'description', 'synthetic plumbing')};
        d7_kind = INV.RELEASE_GATE('digest', root, cfg7, []);
        % The charging temperature follows the scan and is not hashed, a...
            % ...procedure charging setting is
        cfg8 = cfg;
        cfg8.charging = struct('model', 'soft_xray', 'temperature_deg_c', 23);
        cfg9 = cfg8;
        cfg9.charging.temperature_deg_c = 40;
        cfg10 = cfg8;
        cfg10.charging.model = 'kr85_wiedensohler';
        d8 = INV.RELEASE_GATE('digest', root, cfg8, []);
        d9 = INV.RELEASE_GATE('digest', root, cfg9, []);
        d10 = INV.RELEASE_GATE('digest', root, cfg10, []);
        check(strcmp(d8.configuration_digest, d9.configuration_digest) && ...
            ~strcmp(d8.configuration_digest, d10.configuration_digest), ...
            'Charging temperature not hashed, charging model hashed.');
        % The classifier-scan settings are hashed under the default sections...
            % ...and under a configured list that leaves them out. A change...
            % ...of the transit treatment, of the prehistory policy or of...
            % ...its bound moves the digest in both cases
        for listed = [false, true]
            scan_ref = cfg;
            if listed
                scan_ref.gate.configuration_sections = {'grid', 'scan_response'};
            end
            scan_ref.dma_scan = struct('model', 'plug_transit_average', ...
                'prehistory', 'mask', 'uncovered_response_max_1', 1e-8);
            scan_now = {scan_ref, scan_ref, scan_ref};
            scan_now{1}.dma_scan.model = 'static';
            scan_now{2}.dma_scan.prehistory = 'steady';
            scan_now{3}.dma_scan.uncovered_response_max_1 = 1e-3;
            d_ref = INV.RELEASE_GATE('digest', root, scan_ref, []);
            check(any(strcmp(d_ref.sections, 'dma_scan')), ...
                'The full digest always holds the classifier-scan settings.');
            for scan_case = 1:3
                d_now = INV.RELEASE_GATE('digest', root, scan_now{scan_case}, []);
                check(~strcmp(d_ref.configuration_digest, ...
                    d_now.configuration_digest), ...
                    'A classifier-scan setting changes the digest.');
            end
        end
        % The digest of one named section stays that section alone
        one_section = INV.RELEASE_GATE('configuration', struct('grid', ...
            struct('points', 1), 'gate', struct('configuration_sections', ...
            {{'grid'}})));
        check(isequal(cellstr(one_section.sections), {'grid'}), ...
            'A single-section digest adds nothing.');
        % Gate settings stored in the record are not used by the predicate
        t3 = constructed(false);
        t3.cases(1).x1 = 150;
        rec3 = INV.RELEASE_GATE('record', t3, cfg, root, 'full');
        rec3.settings.first_stage_pass_count = 100;
        rec3.settings.withholding_draw_factor = 0;
        r = INV.RELEASE_GATE('predicate', rec3, [], root, cfg, 'tandem', ...
            manifest_for(t3));
        check(~r.releasable && any(contains(r.reasons, 'case incomplete')), ...
            'Tampered record settings are not used.');
        check(~strcmp(d0.configuration_digest, d4.configuration_digest) && ...
            ~strcmp(d0.configuration_digest, d5.configuration_digest) && ...
            ~strcmp(d0.configuration_digest, d6.configuration_digest) && ...
            strcmp(d6.configuration_digest, d7.configuration_digest), ...
            'Counter, response and penetration settings enter the digest.');
        check(strcmp(d7.configuration_digest, d7_kind.configuration_digest), ...
            'The kind and description of a sample tube stay outside the digest.');
        % A run record must carry the digests of the gate record
        run_record = struct('dependency_digest', rec.dependency_digest, ...
            'configuration_digest', rec.configuration_digest);
        check(INV.RELEASE_GATE('predicate', rec, run_record, root, cfg, ...
            'tandem', manifest_for(t)).releasable, 'Matching run record.');
        run_record.dependency_digest(1) = flip(run_record.dependency_digest(1));
        r = INV.RELEASE_GATE('predicate', rec, run_record, root, cfg, 'tandem', ...
            manifest_for(t));
        check(~r.releasable && any(contains(r.reasons, 'run record')), ...
            'A run record with another digest.');
        % A case run at 199 draws blocks the release
        t2 = constructed(false);
        t2.cases(1).n1 = 199;
        t2.cases(1).x1 = 190;
        rec2 = INV.RELEASE_GATE('record', t2, cfg, root, 'full');
        r = INV.RELEASE_GATE('predicate', rec2, [], root, cfg, 'tandem', ...
            manifest_for(t2));
        check(~r.releasable && any(contains(r.reasons, 'draws')), ...
            'A case run at 199 draws blocks release.');
    end

    function predicate_stored_flags()
        % The decisions are recomputed from the counts, not read from the...
            % ...record
        root = package_root();
        cfg = base_config();
        t = constructed(false);
        k = find(strcmp({t.cases.row}, 'row_a'), 1);
        t.cases(k).x1 = 150;
        rec = INV.RELEASE_GATE('record', t, cfg, root, 'full');
        rec.decisions = INV.RELEASE_GATE('evaluate', constructed(false), []);
        r = INV.RELEASE_GATE('predicate', rec, [], root, cfg, 'tandem', ...
            manifest_for(t));
        check(~r.releasable, 'Stored decisions are not trusted.');
        % Stored pass flags are set to true and must be ignored
        for j = 1:numel(rec.results.cases)
            rec.results.cases(j).pass = true;
        end
        r = INV.RELEASE_GATE('predicate', rec, [], root, cfg, 'tandem', ...
            manifest_for(t));
        check(~r.releasable, 'A stored pass flag is ignored.');
    end

    function catalog_authority()
        % The manifest sets the kind and product of every statistic and the...
            % ...release draws of every rule row
        root = package_root();
        cfg = base_config();
        % Every statistic of row_a covers 200 of 200. The pooled proportion...
            % ...1 is above 0.99, while the Wilson upper limit of a bound row,...
            % ...(p + z^2/2n + z^2/2n)/(1 + z^2/n) = 1 at p = 1, passes 0.95
        t = constructed(false);
        in_a = find(strcmp({t.cases.row}, 'row_a'));
        for k = in_a, t.cases(k).x1 = 200; end
        n = 200*numel(in_a);
        hits = n;
        z = 1.959963984540054;
        upper = (1+z^2/(2*n)+z*sqrt(z^2/(4*n^2)))/(1+z^2/n);
        near(upper, 1, 1e-15);
        check(hits/n > 0.99 && upper >= 0.95, 'Interval fails and bound passes.');
        m = manifest_for(t);
        % Relabelling the stored statistics as bound leaves the interval rule
        relabelled = t;
        for k = in_a, relabelled.cases(k).kind = 'bound'; end
        rec = INV.RELEASE_GATE('record', relabelled, cfg, root, 'full');
        r = INV.RELEASE_GATE('predicate', rec, [], root, cfg, 'tandem', m);
        check(~r.releasable && any(contains(r.reasons, ...
            'pooled rule failed: row_a')) && any(contains(r.reasons, ...
            'case kind differs from the catalog: row_a/case_1/N')), ...
            'A relabelled kind keeps the rule of the catalog.');
        d = INV.RELEASE_GATE('evaluate', relabelled, [], m);
        row = d.rows(strcmp({d.rows.row}, 'row_a'));
        check(strcmp(row.kind, 'interval') && ~row.pooled.pass, ...
            'Evaluation takes the kind of the manifest.');
        % Under a manifest of bound rows the one-sided rule passes
        r = INV.RELEASE_GATE('predicate', rec, [], root, cfg, 'tandem', ...
            manifest_for(relabelled));
        check(~any(contains(r.reasons, 'pooled rule failed: row_a')), ...
            'The one-sided rule passes 200 of 200.');
        % A stored product that differs from the manifest blocks the release
        moved = constructed(false);
        moved.cases(1).product = 'standalone';
        rec = INV.RELEASE_GATE('record', moved, cfg, root, 'full');
        r = INV.RELEASE_GATE('predicate', rec, [], root, cfg, 'tandem', ...
            manifest_for(constructed(false)));
        check(~r.releasable && any(contains(r.reasons, ...
            'case product differs from the catalog')), 'A moved product.');
        % A rule row at 20 of its own 20 release draws against the 200 of...
            % ...the manifest is incomplete
        m = manifest_for(constructed(false));
        short = constructed(false);
        short.rules(1).draws = 20;
        short.rules(1).release_draws = 20;
        rec = INV.RELEASE_GATE('record', short, cfg, root, 'full');
        r = INV.RELEASE_GATE('predicate', rec, [], root, cfg, 'tandem', m);
        check(~r.releasable && any(contains(r.reasons, ...
            'rule incomplete at 20 draws: rule_a')), ...
            'Release draws come from the manifest.');
        % Draw counts that are empty, undefined, fractional or negative are...
            % ...incomplete
        for bad = {[], NaN, 199.5, -1}
            short.rules(1).draws = bad{1};
            d = INV.RELEASE_GATE('evaluate', short, [], m);
            check(strcmp(d.rules(1).validation, 'incomplete'), ...
                'A draw count must be a whole number.');
        end
        % A manifest without the release draws of a rule row blocks the release
        plain = m;
        plain.rules = rmfield(plain.rules, 'release_draws');
        rec = INV.RELEASE_GATE('record', constructed(false), cfg, root, 'full');
        r = INV.RELEASE_GATE('predicate', rec, [], root, cfg, 'tandem', plain);
        check(~r.releasable && any(contains(r.reasons, ...
            'release draws not declared by the catalog: rule_a')), ...
            'Undeclared release draws block the release.');
        % Case counts that are not whole numbers within their draws fail
        t = constructed(false);
        for bad = {190.5, NaN, 201}
            t.cases(1).x1 = bad{1};
            d = INV.RELEASE_GATE('evaluate', t, [], manifest_for(t));
            check(strcmp(d.cases(1).validation, 'failed') && ...
                contains(d.cases(1).decision, 'whole numbers'), ...
                'Case counts must be whole numbers within their draws.');
        end
    end

    function driver_stages()
        % Full level on cheap rows, the exact draw counts and stage logic
        rows = [make_row('sure_pass', 'both', 'interval', 0.96), ...
            make_row('coin_fail', 'both', 'interval', 0.5), ...
            make_row('mostly_withheld', 'both', 'interval', 0.1), ...
            make_row('expected_withheld', 'both', 'interval', 0.1), ...
            make_row('upper_bound', 'standalone', 'bound', 0.97), ...
            make_row('rule_row', 'both', 'rule', 1), ...
            make_row('exact_fail', 'both', 'rule', 0), ...
            make_row('waiting_row', 'tandem', 'pending', 1)];
        suite = QA.TEST_INV_COVERAGE('full', 'Catalog', @() rows, ...
            'Quiet', true);
        % Reading the report entries by row key
        keys = {suite.name};
        by = @(key) suite(strcmp(keys, key));
        % A covered row stops at the first stage of 200 draws
        sure = by('sure_pass').detail;
        check(numel(sure) == 2 && all([sure.n1] == 200) && ...
            all(arrayfun(@(c) isempty(c.x2), sure)) && all([sure.x1] >= 180), ...
            'First stage of 200 draws without confirmation.');
        check(by('sure_pass').pass && strcmp(by('sure_pass').status, ...
            'passed'), 'A covered row passes.');
        % A failed first stage runs 400 fresh draws
        coin = by('coin_fail').detail;
        check(all([coin.n1] == 200) && all([coin.n2] == 400) && ...
            all([coin.x1] < 180) && ~by('coin_fail').pass, ...
            'A failed first stage runs 400 fresh draws and fails.');
        % A case withheld in most draws without an expected reason is...
            % ...incomplete, with an expected reason it is withheld
        held = by('mostly_withheld');
        check(all(strcmp({held.detail.status}, 'withheld')) && ~held.pass ...
            && strcmp(held.status, 'incomplete'), ...
            'Unexpected withholding leaves the row incomplete.');
        held = by('expected_withheld');
        check(held.pass && strcmp(held.status, 'withheld') && ...
            all(strcmp([held.detail.withheld_reason], 'second population')), ...
            'Expected withholding is withheld, not passed.');
        % Bound rows pass, a deterministic failure and a pending row block
        check(by('upper_bound').pass && by('rule_row').pass, ...
            'Bound and rule rows.');
        check(~by('exact_fail').pass && ~by('waiting_row').pass, ...
            'A failing rule and a pending row never pass at the full level.');
        % The smoke level runs 3 draws. Statistical checks have...
            % ...insufficient evidence, the deterministic failure still fails
        light = QA.TEST_INV_COVERAGE('smoke', 'Catalog', @() rows, ...
            'Quiet', true);
        sure = by_name(light, 'sure_pass');
        check(isscalar(sure) && sure.detail(1).n1 == 3 && sure.pass && ...
            strcmp(sure.status, 'insufficient evidence'), ...
            'Smoke level runs 3 draws without judging coverage.');
        check(strcmp(by_name(light, 'coin_fail').status, ...
            'insufficient evidence') && strcmp(by_name(light, ...
            'rule_row').status, 'insufficient evidence'), ...
            'Statistical checks are not passed at the smoke level.');
        check(~by_name(light, 'exact_fail').pass && strcmp(by_name(light, ...
            'exact_fail').status, 'failed'), ...
            'A deterministic failure counts at the smoke level.');
        check(by_name(light, 'waiting_row').pass && strcmp(by_name(light, ...
            'waiting_row').status, 'pending'), ...
            'A pending row is reported as pending at the smoke level.');
        % The manifest lists every statistic, rule and pending row
        m = QA.TEST_INV_COVERAGE('manifest', 'Catalog', @() rows);
        check(numel(m.cases) == 10 && numel(m.rules) == 2 && ...
            isscalar(m.pending), 'Manifest of the constructed catalog.');
        % A run limited to some rows is partial and never releases
        file = [tempname '.mat'];
        cleanup = onCleanup(@() delete(file));
        QA.TEST_INV_COVERAGE('full', 'Catalog', @() rows(1), 'Quiet', true, ...
            'Rows', {'sure_pass'}, 'Output', file);
        saved = load(file);
        cfg = base_config();
        r = INV.RELEASE_GATE('predicate', saved.record, [], package_root(), ...
            cfg, 'tandem', manifest_for(saved.results));
        check(saved.results.partial && ~r.releasable && ...
            any(contains(r.reasons, 'partial run')), ...
            'A partial run is not releasable.');
    end

    function unresolved_predictive()
        % Sixty data sets at the nominal rate 0.01, 57 checked without a flag...
            % ...and 3 whose posterior draws are not resolved. The central 99...
            % ...percent limits of Bin(60, 0.01) end at 3, P(X >= 3) = 0.0224...
            % ...and P(X >= 4) = 0.0031, so counting the 3 as flagged trials...
            % ...would pass the row
        k = (0:60)';
        pmf = exp(gammaln(61)-gammaln(k+1)-gammaln(61-k)+k*log(0.01)+ ...
            (60-k)*log(0.99));
        near(1-sum(pmf(1:3)), 0.0224, 5e-4);
        near(1-sum(pmf(1:4)), 0.0031, 5e-4);
        dcfg = UTILS.LOAD_MAIN_INV_CONFIG(fullfile(package_root(), ...
            'config', 'main_inv', 'main_inv_config.example.json'));
        given = struct('a', 1, 'counts', 0, 'variance_counts2', 1, ...
            'draws_cm3_inv', [0.5 1 2], 'posterior_scope', 'constructed draws');
        unsure = INV.DIAGNOSE('draw_predictive', given, dcfg, ...
            struct('replicates', 3, 'seed', 1));
        check(strcmp(unsure.status, 'unresolved') && unsure.flag, ...
            'Draws not marked resolved are unresolved.');
        done = struct('flag', false, 'status', 'checked', 'p_value', 0.5, ...
            'posterior_source', 'selected precision', 'conditioning', ...
            'selected lambda and prior family');
        results = [repmat({done}, 57, 1); repmat({unsure}, 3, 1)];
        [~, outcome] = cov_predictive();
        out = outcome(results, 0.01, 60, 2000);
        check(~out.pass && out.incomplete && out.draws == 57 && ...
            out.summary.unresolved == 3 && out.summary.flags == 0 && ...
            contains(out.incomplete_reason, '3 of 60'), ...
            'Unresolved checks leave the row incomplete, not counted.');
        check(contains(out.summary.posterior_source, 'selected precision') && ...
            contains(out.summary.posterior_source, 'supplied draws') && ...
            contains(out.summary.conditioning, 'constructed draws'), ...
            'The summary keeps the posterior source and conditioning.');
        % The outcome as a rule row of a full run is incomplete and blocks...
            % ...the release
        row = make_row('predictive_unresolved', 'both', 'rule', 1);
        row.run = @(lv) out;
        file = [tempname '.mat'];
        cleanup = onCleanup(@() delete(file));
        suite = QA.TEST_INV_COVERAGE('full', 'Catalog', @() row, ...
            'Quiet', true, 'Output', file);
        check(~suite.pass && strcmp(suite.status, 'incomplete'), ...
            'The suite row is incomplete.');
        saved = load(file);
        % The saved results and gate record keep the source and conditioning
        for kept = [saved.results.rules(1), saved.record.results.rules(1)]
            check(contains(kept.summary.posterior_source, ...
                'selected precision') && contains( ...
                kept.summary.posterior_source, 'supplied draws') && ...
                contains(kept.summary.conditioning, 'constructed draws') && ...
                contains(kept.summary.conditioning, 'selected lambda'), ...
                'The saved summary keeps the posterior scope.');
        end
        r = INV.RELEASE_GATE('predicate', saved.record, [], package_root(), ...
            base_config(), 'tandem', manifest_for(saved.results));
        check(~r.releasable && any(contains(r.reasons, ...
            'rule incomplete')), 'An incomplete rule blocks the release.');
    end

    function manifest_refusals()
        % Records that lack required results against the manifest of the...
            % ...complete constructed table with a pending row
        root = package_root();
        cfg = base_config();
        whole = constructed(true);
        m = manifest_for(whole);
        refuse = @(table, text) assert_refused(table, m, cfg, root, text);
        % A record of a single passing rule row
        single = whole;
        single.cases = single.cases([]);
        single.pending = single.pending([]);
        refuse(single, 'missing result');
        % A record with one case less
        missing = whole;
        drop = strcmp({missing.cases.row}, 'row_a') & ...
            strcmp({missing.cases.case_key}, 'case_2');
        missing.cases = missing.cases(~drop);
        refuse(missing, 'missing result: row_a/case_2/N');
        % An empty record
        empty = whole;
        empty.cases = empty.cases([]);
        empty.rules = empty.rules([]);
        empty.pending = empty.pending([]);
        refuse(empty, 'missing rule row');
        % A record that omits the pending row
        omitted = whole;
        omitted.pending = omitted.pending([]);
        refuse(omitted, 'missing pending row: pending_a');
        % A repeated result and one the manifest does not hold
        twice = constructed(false);
        twice.cases(end+1) = twice.cases(1);
        refuse(twice, 'duplicate result');
        extra = constructed(false);
        extra.cases(end+1) = extra.cases(1);
        extra.cases(end).case_key = 'case_9';
        refuse(extra, 'result outside the manifest');
        % A catalog group that cannot be built stops the catalog
        expect(@() cov_catalog({'cov_rules', 'cov_group_not_built'}), ...
            'sootMosaic:QA:CoverageCatalog');
        % A run filtered by case key is partial and never releases
        rows = make_row('sure_pass', 'both', 'interval', 0.96);
        file = [tempname '.mat'];
        cleanup = onCleanup(@() delete(file));
        QA.TEST_INV_COVERAGE('full', 'Catalog', @() rows, 'Quiet', true, ...
            'Cases', 'one', 'Output', file);
        saved = load(file);
        r = INV.RELEASE_GATE('predicate', saved.record, [], root, cfg, ...
            'tandem', manifest_for(saved.results));
        check(saved.results.partial && ~r.releasable && ...
            any(contains(r.reasons, 'partial run')), ...
            'A run filtered by case is not releasable.');
    end

    function withholding_evidence()
        % Withholding is judged against the declarations of the manifest,...
            % ...after the full draw budget, and confirmation shortfalls are...
            % ...incomplete
        root = package_root();
        cfg = base_config();
        t = constructed(false);
        k = find(strcmp({t.cases.row}, 'row_a'), 1);
        t.cases(k).status = 'withheld';
        t.cases(k).x1 = 0;
        t.cases(k).n1 = 0;
        t.cases(k).draws_used = 800;
        t.cases(k).withheld_reason = {'tail above top'};
        t.cases(k).expected_withholding = {'second population'};
        m = manifest_for(t);
        % The record extends its declaration beyond that of the manifest
        t.cases(k).expected_withholding = {'second population', ...
            'tail above top'};
        rec = INV.RELEASE_GATE('record', t, cfg, root, 'full');
        r = INV.RELEASE_GATE('predicate', rec, [], root, cfg, 'tandem', m);
        check(~r.releasable && any(contains(r.reasons, ...
            'withholding declaration differs')) && any(contains(r.reasons, ...
            'case incomplete')), 'An altered declaration is refused.');
        % A withholding campaign stopped after one draw is incomplete
        t.cases(k).expected_withholding = {'second population'};
        t.cases(k).withheld_reason = {'second population'};
        t.cases(k).draws_used = 1;
        d = INV.RELEASE_GATE('evaluate', t, [], m);
        check(strcmp(d.cases(k).validation, 'incomplete') && ...
            contains(d.cases(k).decision, 'of 800 draws'), ...
            'Withholding before the draw budget is incomplete.');
        t.cases(k).draws_used = 800;
        d = INV.RELEASE_GATE('evaluate', t, [], m);
        check(strcmp(d.cases(k).validation, 'withheld'), ...
            'Withholding after the draw budget is accepted.');
        % Without the manifest no withholding is expected
        d = INV.RELEASE_GATE('evaluate', t, []);
        check(strcmp(d.cases(k).validation, 'incomplete'), ...
            'Withholding needs a declaration of the manifest.');
        % A failed first stage whose confirmation stage was withheld in part...
            % ...or not run is incomplete, not an error
        t = constructed(false);
        t.cases(1).x1 = 150;
        t.cases(1).x2 = 240;
        t.cases(1).n2 = 250;
        d = INV.RELEASE_GATE('evaluate', t, []);
        check(strcmp(d.cases(1).validation, 'incomplete') && ...
            contains(d.cases(1).decision, '250 of 400'), ...
            'A short confirmation stage is incomplete.');
        t.cases(1).x2 = [];
        t.cases(1).n2 = [];
        r = predicate(t, cfg, root, 'tandem');
        check(~r.releasable && any(contains(r.reasons, 'case incomplete')), ...
            'A missing confirmation stage blocks release as incomplete.');
    end

    function population_rule()
        % Decision of the population rule from constructed scene counts
        lib = cov_lib();
        scene = @(key, kind, required, rejected, unresolved) struct('key', ...
            key, 'kind', kind, 'required', required, 'rejected', rejected, ...
            'unresolved', unresolved, 'draws', 200);
        % Every null test unresolved, no rejection recorded
        d = lib.population_decision([scene('false_1e3', 'false', true, 0, ...
            200), scene('detect_1e6', 'detect', true, 190, 0)]);
        check(~d.pass && d.incomplete && contains(d.incomplete_reason, ...
            'false_1e3'), 'Unresolved null tests leave the rule incomplete.');
        % One unresolved required detection test is enough
        d = lib.population_decision([scene('false_1e3', 'false', true, 2, ...
            0), scene('detect_1e6', 'detect', true, 189, 1)]);
        check(~d.pass && d.incomplete, 'One unresolved test is incomplete.');
        % Resolved tests are judged, a scene outside the rule is not
        d = lib.population_decision([scene('false_1e3', 'false', true, 4, ...
            0), scene('detect_1e6', 'detect', true, 180, 0), ...
            scene('detect_1e3', 'detect', false, 0, 200)]);
        check(d.pass && ~d.incomplete, 'Resolved tests at their limits pass.');
        d = lib.population_decision(scene('false_1e3', 'false', true, 5, 0));
        check(~d.pass && ~d.incomplete, 'Five false rejections of 200 fail.');
        % A gate rule row reported incomplete blocks release
        root = package_root();
        cfg = base_config();
        t = constructed(false);
        t.rules(1).incomplete = true;
        r = predicate(t, cfg, root, 'tandem');
        check(~r.releasable && any(contains(r.reasons, 'rule incomplete')), ...
            'An incomplete rule row blocks release.');
    end

    function kernel_cache()
        % Cached kernels against direct KERNEL_1D calls, each input changed...
            % ...on its own after the reference kernel is cached
        lib = cov_lib();
        % Small diameters lie outside the charge regression, as in the suite
        old = warning('off', 'sootMosaic:CHARGE_FRAC:OutsideRange');
        restore = onCleanup(@() warning(old));
        c = lib.configuration(2.5, [20, 600]);
        g = INV.Grid({10.^linspace(log10(12), log10(900), 24)});
        o = lib.raw_scan(c, 10.^linspace(log10(20), log10(600), 12)');
        o.sample_volume_cm3(:) = 0.37;
        imp = lib.impactor(1384);
        draw = struct('charge_e', 1:3, 'diffusing_1', true);
        reference = lib.kernel(g, o, c, imp, draw);
        near(reference, INV.KERNEL_1D(g, o, c, imp, draw), ...
            1e-12*max(abs(reference(:))));
        % Invalid counts and volumes with a warm cache give what KERNEL_1D...
            % ...gives, its refusal or its kernel, never the cached kernel
        bad = {@(v) setfield(v, 'values', [v.values(1:end-1); Inf]), ...
            @(v) setfield(v, 'values', v.values(1:end-1)), ...
            @(v) setfield(v, 'sample_volume_cm3', v.sample_volume_cm3(1:end-1)), ...
            @(v) setfield(v, 'values', v.values+0.5)};
        for k = 1:numel(bad)
            v = bad{k}(o);
            identifier = '';
            try
                direct = INV.KERNEL_1D(g, v, c, imp, draw);
            catch err
                identifier = err.identifier;
            end
            if isempty(identifier)
                cached = lib.kernel(g, v, c, imp, draw);
                check(isequal(size(cached), size(direct)) && ...
                    all(cached(:) == direct(:) | ...
                    (isnan(cached(:)) & isnan(direct(:)))), ...
                    'An unsupported input is computed directly.');
            else
                expect(@() lib.kernel(g, v, c, imp, draw), identifier);
            end
        end
        % Keys of one-ULP, class and sparse-index changes
        h = @(value) INV.RELEASE_GATE('hash', value);
        check(strcmp(h(c), h(c)) && ~strcmp(h(1), h(1+eps)) && ...
            ~strcmp(h(1), h(single(1))) && ~strcmp(h(1), h(int32(1))) && ...
            ~strcmp(h(sparse([1, 2], 1, [3, 4], 3, 1)), ...
            h(sparse([1, 3], 1, [3, 4], 3, 1))) && ...
            ~strcmp(h({1, 2}), h({[1, 2]})) && ~strcmp(h('ab'), h({'a', 'b'})) ...
            && ~strcmp(h([1, 2]), h([1; 2])), ...
            'Hash keys separate values, classes, shapes, indices and boundaries.');
        expect(@() h(containers.Map()), 'sootMosaic:RELEASE_GATE:Hash');
        % Function handles have no encoding, since two closures of the same...
            % ...text can capture other values. Two impactor densities of...
            % ...the same text go through the cache wrapper to the direct kernel
        make = @(rho) @(d) rho+zeros(size(d));
        light = make(1000);
        heavy = make(2500);
        expect(@() h(light), 'sootMosaic:RELEASE_GATE:Hash');
        check(strcmp(func2str(light), func2str(heavy)), 'Same closure text.');
        imp_light = lib.impactor(300);
        imp_light.rho_kg_m3 = light;
        imp_heavy = imp_light;
        imp_heavy.rho_kg_m3 = heavy;
        a_light = INV.KERNEL_1D(g, o, c, imp_light, draw);
        a_heavy = INV.KERNEL_1D(g, o, c, imp_heavy, draw);
        check(max(abs(a_light(:)-a_heavy(:))) > 1e-9*max(abs(a_light(:))), ...
            'The captured density changes the kernel.');
        near(lib.kernel(g, o, c, imp_light, draw), a_light, ...
            1e-12*max(abs(a_light(:))));
        near(lib.kernel(g, o, c, imp_heavy, draw), a_heavy, ...
            1e-12*max(abs(a_heavy(:))));
        % One change per input that the kernel reads
        nodes = g.nodes{1};
        nodes(12) = nodes(12)*1.01;
        changes = {
            'interior grid node', @(v) setfield(v, 'g', INV.Grid({nodes}))
            'interior channel', @(v) set_obs(v, 'diameter_nm', 6, 1.01)
            'channel voltage', @(v) set_obs(v, 'voltage_v', 6, 1.01)
            'charge model', @(v) set_cfg(v, {'charging', 'model'}, ...
                'kr85_wiedensohler')
            'gas temperature', @(v) scale_field(v, {'scan'}, ...
                'dma_temperature', 1.02)
            'sheath flow', @(v) set_cfg(v, {'si', 'scan', ...
                'dma_sheath_flow_lpm'}, 2.6)
            'penetration tube', @(v) set_cfg(v, {'si', 'penetration', ...
                'tubes'}, {struct('id', 'synthetic path', 'length_m', 0.5, ...
                'bore_mm', 4, 'flow_lpm', 0.3)})
            'transfer setting', @(v) scale_field(v, {'transfer', 'dma'}, ...
                '', 1.05)
            'counter bound', @(v) set_cfg(v, {'si', 'cpc', ...
                'unity_bound_max_deficit'}, 0.03)
            'impactor sharpness', @(v) setfield(v, 'imp', setfield(v.imp, ...
                'sharpness_1', 4))
            'draw', @(v) setfield(v, 'draw', setfield(v.draw, ...
                'dma_sizing_scale_1', 1.02))
            'unequal volumes', @(v) set_obs(v, 'sample_volume_cm3', 3, 2)
            'one ULP of a node', @(v) setfield(v, 'g', INV.Grid({[nodes(1:3), ...
                nodes(4)+eps(nodes(4)), nodes(5:end)]}))};
        base = struct('g', g, 'o', o, 'c', c, 'imp', imp, 'draw', draw);
        differs = 0;
        for k = 1:size(changes, 1)
            v = changes{k, 2}(base);
            % Kernel through the cache and directly from KERNEL_1D
            try
                direct = INV.KERNEL_1D(v.g, v.o, v.c, v.imp, v.draw);
            catch err
                % An input that KERNEL_1D refuses must be refused by the...
                    % ...cache as well
                expect(@() lib.kernel(v.g, v.o, v.c, v.imp, v.draw), ...
                    err.identifier);
                continue;
            end
            cached = lib.kernel(v.g, v.o, v.c, v.imp, v.draw);
            check(isequal(size(cached), size(direct)) && ...
                max(abs(cached(:)-direct(:))) <= ...
                1e-12*max(abs(direct(:))), ...
                ['Cached kernel differs after a change of the ' ...
                changes{k, 1} '.']);
            differs = differs+(~isequal(size(direct), size(reference)) || ...
                any(abs(direct(:)-reference(:)) > ...
                1e-12*max(abs(reference(:)))));
        end
        % Most changes alter the kernel, so the comparison is not vacuous
        check(differs >= 8, sprintf(['%d of %d changed inputs alter the ' ...
            'kernel.'], differs, size(changes, 1)));
    end

    function certificate_configuration()
        % The driver certifies the supplied configuration, not its execution...
            % ...copy, and records each override with both values
        folder = tempname;
        mkdir(folder);
        cleaner = onCleanup(@() rmdir(folder, 's'));
        root = package_root();
        source = fileread(fullfile(root, 'config', 'main_inv', ...
            'main_inv_config.example.json'));
        % Variants of the example as name and changed text
        variants = {
            'base', source
            'response_off', regexprep(source, ...
                '("scan_response":\s*\{\s*"enabled":\s*)true', '$1false', 'once')
            'cited_bound', regexprep(regexprep(regexprep(source, ...
                '"unity_bound_min_diameter_nm":\s*null', ...
                '"unity_bound_min_diameter_nm": 1', 'once'), ...
                '"unity_bound_max_deficit":\s*null', ...
                '"unity_bound_max_deficit": 0.02', 'once'), ...
                '"unity_bound_citation":\s*null', ...
                '"unity_bound_citation": "Synthetic efficiency bound"', 'once')
            'one_population', regexprep(source, ...
                '"max_populations":\s*2', '"max_populations": 1', 'once')};
        rows = make_row('rule_row', 'both', 'rule', 1);
        digest = cell(size(variants, 1), 1);
        for k = 1:size(variants, 1)
            check(k == 1 || ~strcmp(variants{k, 2}, source), ...
                ['The example holds the setting of ' variants{k, 1} '.']);
            file = fullfile(folder, [variants{k, 1} '.json']);
            write(file, variants{k, 2});
            out = fullfile(folder, [variants{k, 1} '.mat']);
            % Record of the driver with this configuration
            QA.TEST_INV_COVERAGE('smoke', 'Catalog', @() rows, 'Quiet', ...
                true, 'Config', file, 'Output', out);
            saved = load(out);
            digest{k} = saved.record.configuration_digest;
            % The certificate is the digest of the configuration as supplied
            supplied = INV.RELEASE_GATE('digest', root, ...
                UTILS.LOAD_MAIN_INV_CONFIG(file));
            check(strcmp(digest{k}, supplied.configuration_digest), ...
                ['The record certifies the supplied ' variants{k, 1} '.']);
            % The scan-response override is recorded with both values
            o = saved.results.synthetic_overrides;
            e = o(strcmp({o.path}, 'scan_response.enabled'));
            check(isscalar(e) && isequal(e.effective, false) && ...
                isequal(e.supplied, ~strcmp(variants{k, 1}, ...
                'response_off')), 'Recorded scan-response override.');
        end
        % Every variant gives another certificate than the example
        check(numel(unique(digest)) == numel(digest), ...
            'Response, counter bound and population settings change it.');
        % Acquisition entries carry the values of the synthetic scan
        at = @(path) o(strcmp({o.path}, path));
        e = at('scan.dma_sheath_flow_lpm');
        check(isscalar(e) && e.effective == 2.5 && contains(e.scope, ...
            'per case'), 'Recorded sheath flow.');
        e = at('charging.temperature_deg_c');
        check(isscalar(e) && isempty(e.supplied) && e.effective == 23, ...
            'Recorded charging temperature.');
        e = at('penetration.tubes');
        check(isscalar(e) && isempty(e.supplied) && ~isempty(e.effective), ...
            'Recorded sample tube.');
        e = o(strcmp({o.path}, 'peak_fit.population_test.replicates'));
        check(numel(e) >= 2 && any([e.effective] == 3) && ...
            any([e.effective] == 2), 'Recorded smoke replicates.');
        % The first nonnegative solve is admitted in these rows, so the retry...
            % ...warning of the entry is an error here
        retry_state = warning('error', 'sootMosaic:LSQ:Retry');
        retry_restore = onCleanup(@() warning(retry_state));
        % A real case that screens two populations records the stage values...
            % ...and runs the screen with them
        out = fullfile(folder, 'two_populations.mat');
        QA.TEST_INV_COVERAGE('smoke', 'Rows', {'tandem_peak_misspecified', ...
            'shared_calibration_campaign', 'row_grouping'}, ...
            'Quiet', true, 'Output', out);
        saved = load(out);
        c = saved.results.case_overrides;
        % The shared campaign and the grouped case record their windows (nm)
        window = @(row, path) c(strcmp({c.row}, row) & strcmp({c.path}, path));
        lo = window('shared_calibration_campaign', 'scan.window_min_nm');
        hi = window('shared_calibration_campaign', 'scan.window_max_nm');
        check(isscalar(lo) && lo.effective == 15 && isscalar(hi) && ...
            hi.effective == 700, 'Recorded window of the shared campaign.');
        lo = window('row_grouping', 'scan.window_min_nm');
        hi = window('row_grouping', 'scan.window_max_nm');
        check(isscalar(lo) && lo.effective == 40 && isscalar(hi) && ...
            hi.effective == 400 && isequal(lo.supplied, ...
            saved.results.synthetic_overrides(strcmp({saved.results ...
            .synthetic_overrides.path}, 'scan.window_min_nm')).supplied), ...
            'Recorded grouping window with its supplied value.');
        c = c(strcmp({c.row}, 'tandem_peak_misspecified'));
        screen = c(strcmp({c.path}, 'peak_fit.max_populations') & ...
            contains({c.scope}, 'shared screen'));
        fits = c(strcmp({c.path}, 'peak_fit.max_populations') & ...
            contains({c.scope}, 'case fits'));
        reps = c(strcmp({c.path}, 'peak_fit.population_test.replicates') & ...
            contains({c.scope}, 'shared screen'));
        check(isscalar(screen) && screen.effective == 2 && ...
            isscalar(fits) && fits.effective == 1 && isscalar(reps) && ...
            reps.effective == 2, 'Recorded stage values of the case.');
        mine = saved.results.cases(strcmp({saved.results.cases.row}, ...
            'tandem_peak_misspecified'));
        info = mine(1).info;
        check(info.screen_replicates == 2, ...
            'The two-population screen ran with the recorded replicates.');
    end

    function procedure_configuration()
        % A procedure setting of the Config file changes the execution of a...
            % ...row and the configuration digest of its record
        folder = tempname;
        mkdir(folder);
        cleaner = onCleanup(@() rmdir(folder, 's'));
        source = fileread(fullfile(package_root(), 'config', 'main_inv', ...
            'main_inv_config.example.json'));
        changed = strrep(source, ...
            '"predictive_reference": "fixed_weight_reselect"', ...
            '"predictive_reference": "full"');
        check(~strcmp(source, changed), 'The example names the reference.');
        write(fullfile(folder, 'changed.json'), changed);
        % The first nonnegative solve is admitted in this row, so the retry...
            % ...warning of the entry is an error here
        retry_state = warning('error', 'sootMosaic:LSQ:Retry');
        retry_restore = onCleanup(@() warning(retry_state));
        % One smoke run of the predictive row with each configuration
        run = @(extra) QA.TEST_INV_COVERAGE('smoke', 'Rows', ...
            {'global_predictive_false_flag'}, 'Quiet', true, extra{:});
        out_a = fullfile(folder, 'a.mat');
        out_b = fullfile(folder, 'b.mat');
        run({'Output', out_a});
        run({'Output', out_b, 'Config', fullfile(folder, 'changed.json')});
        a = load(out_a);
        b = load(out_b);
        check(strcmp(a.results.rules(1).summary.reference, ...
            'fixed_weight_reselect') && strcmp(b.results.rules(1) ...
            .summary.reference, 'full'), ...
            'The row ran with the reference of its configuration.');
        check(~strcmp(a.record.configuration_digest, ...
            b.record.configuration_digest), ...
            'The record digest follows the configuration.');
    end

    function digest_rules()
        % Temporary package folder with a listed folder and a documentation...
            % ...folder
        folder = tempname;
        mkdir(fullfile(folder, '+INV'));
        mkdir(fullfile(folder, 'docs'));
        cleaner = onCleanup(@() rmdir(folder, 's'));
        % A listed file with Windows line endings
        write(fullfile(folder, '+INV', 'A.m'), sprintf('x = 1;\r\ny = 2;\r\n'));
        write(fullfile(folder, 'docs', 'note.md'), 'one');
        s = struct('dependency_files', {{'+INV/*.m'}});
        cfg = struct('grid', struct('a', 1), 'scan', struct('b', 2));
        % Digests of the listed files before and after each change
        d1 = INV.RELEASE_GATE('digest', folder, cfg, s);
        % Changing the documentation only
        write(fullfile(folder, 'docs', 'note.md'), 'two');
        d2 = INV.RELEASE_GATE('digest', folder, cfg, s);
        check(strcmp(d1.dependency_digest, d2.dependency_digest), ...
            'Documentation does not change the digest.');
        % Changing the line endings only
        write(fullfile(folder, '+INV', 'A.m'), sprintf('x = 1;\ny = 2;\n'));
        d3 = INV.RELEASE_GATE('digest', folder, cfg, s);
        check(strcmp(d1.dependency_digest, d3.dependency_digest), ...
            'Line endings do not change the digest.');
        % Changing the content of a listed file
        write(fullfile(folder, '+INV', 'A.m'), sprintf('x = 1;\ny = 3;\n'));
        d4 = INV.RELEASE_GATE('digest', folder, cfg, s);
        check(~strcmp(d1.dependency_digest, d4.dependency_digest), ...
            'A listed file changes the digest.');
        % Adding a listed file
        write(fullfile(folder, '+INV', 'B.m'), 'z = 1;');
        d5 = INV.RELEASE_GATE('digest', folder, cfg, s);
        check(~strcmp(d4.dependency_digest, d5.dependency_digest) && ...
            numel(d5.files) == 2, 'A new listed file changes the digest.');
        % Slip correction outside the package is hashed although neither...
            % ...list names it, and a configured list adds files only
        mkdir(fullfile(folder, '+TRANSP'));
        write(fullfile(folder, '+TRANSP', 'CUNNINGHAM.m'), 'c = 1;');
        narrow = cfg;
        narrow.gate = struct('dependency_files', {{'+INV/A.m'}});
        d7 = INV.RELEASE_GATE('digest', folder, narrow, []);
        write(fullfile(folder, '+TRANSP', 'CUNNINGHAM.m'), 'c = 2;');
        d8 = INV.RELEASE_GATE('digest', folder, narrow, []);
        check(any(strcmp({d7.files.path}, '+TRANSP/CUNNINGHAM.m')) && ...
            numel(d7.files) == 3 && ...
            ~strcmp(d7.dependency_digest, d8.dependency_digest), ...
            'A configured list never narrows the mandatory files.');
        delete(fullfile(folder, '+TRANSP', 'CUNNINGHAM.m'));
        % A scenario file of the validation suite moves the validation...
            % ...digest and leaves the dependency digest of the checkpoints
        mkdir(fullfile(folder, '+QA', 'private'));
        write(fullfile(folder, '+QA', 'private', 'cov_one.m'), 'n = 800;');
        v1 = INV.RELEASE_GATE('digest', folder, cfg, s);
        write(fullfile(folder, '+QA', 'private', 'cov_one.m'), 'n = 801;');
        v2 = INV.RELEASE_GATE('digest', folder, cfg, s);
        check(~strcmp(v1.validation_digest, v2.validation_digest) && ...
            strcmp(v1.dependency_digest, v2.dependency_digest) && ...
            isequal({v2.validation_files.path}, {'+QA/private/cov_one.m'}), ...
            'The validation suite has its own digest.');
        rmdir(fullfile(folder, '+QA'), 's');
        check(numel(d1.dependency_digest) == 64, 'SHA-256 hex length.');
        % The digest of the text 'abc' is the FIPS 180-4 example value
        % SHA-256 of the text abc against the published example value
        write(fullfile(folder, '+INV', 'A.m'), 'abc');
        delete(fullfile(folder, '+INV', 'B.m'));
        s.dependency_files = {'+INV/*.m'};
        d6 = INV.RELEASE_GATE('digest', folder, cfg, s);
        % Expected listing line with the known hash
        known = sprintf('+INV/A.m\t%s\n', ...
            'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad');
        % Comparing the hash of the file with the published value
        check(strcmp(d6.files(1).sha256, ...
            'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad') ...
            && ~isempty(known), 'SHA-256 of a known text.');
    end
end

function r = make_row(key, product, kind, p)
% Row of a constructed catalog. Draw outcomes are a hash of the seed, so a...
%     ...case with p near 0.96 covers in about 96 of 100 draws
r = struct('key', key, 'name', key, 'product', product, 'kind', kind, ...
    'cases', struct('key', {}, 'name', {}, 'statistics', {}, ...
    'prepare', {}, 'run', {}, 'withholding', {}), 'run', [], 'needs', '', ...
    'inputs', '', 'acceptance', '', 'evidence', 'statistical');
% Interval and bound rows get one case with two statistics. The row...
%     ...expected_withheld expects the reason that its draws give
if any(strcmp(kind, {'interval', 'bound'}))
    info = struct('withheld_reason', 'second population');
    held = struct('statistics', {{}}, 'reasons', {{}});
    if strcmp(key, 'expected_withheld')
        held = struct('statistics', {{'a', 'b'}}, ...
            'reasons', {{'second population'}});
    end
    r.cases = struct('key', {'one'}, 'name', {'constructed'}, ...
        'statistics', {{'a', 'b'}}, 'prepare', @(lv) struct(), ...
        'run', @(state, seed, lv) deal(outcome(seed, p, key), info), ...
        'withholding', held);
% Rule rows pass when p is positive, exact_fail is deterministic
elseif strcmp(kind, 'rule')
    r.run = @(lv) struct('pass', p > 0, 'draws', 200, ...
        'release_draws', 200, 'summary', struct());
    if strcmp(key, 'exact_fail'), r.evidence = 'deterministic'; end
% Pending rows carry the three fields that describe the missing part
else
    r.needs = 'code';
    r.inputs = 'none';
    r.acceptance = 'none';
end
end

function h = outcome(seed, p, key)
% Pseudo-random value in [0, 1) from the seed (-)
u = mod(seed*7919, 1000)/1000;
% The withheld row reports in about 10 percent of the draws and leaves the...
    % ...others undefined
if any(strcmp(key, {'mostly_withheld', 'expected_withheld'}))
    h = [u < 0.1, u < 0.1];
    % Reported draws are hits and the others become undefined
    h = double(h);
    h(h == 0) = NaN;
    h = [1, 1].*h;
else
    h = double([u < p, u < p]);
end
end

function assert_refused(table, manifest, cfg, root, text)
% Fails unless the record of the table is refused with a reason holding text
rec = INV.RELEASE_GATE('record', table, cfg, root, 'full');
r = INV.RELEASE_GATE('predicate', rec, [], root, cfg, 'tandem', manifest);
check(~r.releasable && any(contains(r.reasons, text)), ...
    ['Expected refusal with ' text '.']);
end

function v = set_obs(v, field, index, factor)
% Observation field scaled at one index
v.o.(field)(index) = v.o.(field)(index)*factor;
end

function v = set_cfg(v, path, value)
% Configuration value at a field path
v.c = setfield(v.c, path{:}, value);
end

function v = scale_field(v, path, prefix, factor)
% First numeric scalar field whose name starts with prefix, scaled in the...
%     ...configuration and in its SI copy
for copy = {{}, {'si'}}
    where = [copy{1}, path];
    s = getfield(v.c, where{:});
    names = fieldnames(s);
    % First matching numeric scalar field of the section
    for k = 1:numel(names)
        x = s.(names{k});
        if startsWith(names{k}, prefix) && isnumeric(x) && isscalar(x)
            v.c = setfield(v.c, where{:}, names{k}, x*factor);
            break;
        end
    end
end
end

function r = by_name(report, key)
% Entries of the report that carry the key as their name
r = report(strcmp({report.name}, key));
end

function write(file, text)
% Writes the text to a file
fid = fopen(file, 'w');
fwrite(fid, text, 'char');
fclose(fid);
end

function root = package_root()
% Package root, the folder that holds the +INV folder
root = fileparts(fileparts(which('INV.RELEASE_GATE')));
end

function cfg = base_config()
% Configuration with the gate settings and two hashed dependency files
cfg = struct('grid', struct('n_per_decade_test', 0), ...
    'gate', struct('first_stage_draws', 200, 'confirmation_draws', 400, ...
    'first_stage_pass_count', 180, 'combined_pass_count', 552, ...
    'pooled_min', 0.9, 'pooled_max', 0.99, 'wilson_upper_min', 0.95, ...
    'dependency_files', {{'+INV/RELEASE_GATE.m', '+INV/GAS.m'}}));
end

function r = predicate(table, cfg, root, product)
% Gate predicate of a constructed table for one product, with the manifest...
%     ...of the same table
rec = INV.RELEASE_GATE('record', table, cfg, root, 'full');
r = INV.RELEASE_GATE('predicate', rec, [], root, cfg, product, ...
    manifest_for(table));
end

function m = manifest_for(table)
% Manifest that requires exactly the cases, rules and pending rows of a...
%     ...table, each rule row with the 200 release draws of the constructed...
%     ...catalog
m = struct('level', 'full', 'cases', struct('row', {}, 'product', {}, ...
    'kind', {}, 'case_key', {}, 'statistic', {}, ...
    'expected_withholding', {}), ...
    'rules', struct('row', {}, 'product', {}, 'release_draws', {}), ...
    'pending', struct('row', {}, 'product', {}));
for k = 1:numel(table.cases)
    c = table.cases(k);
    % Declared withholding of the table, none when it gives none
    held = {};
    if isfield(c, 'expected_withholding'), held = c.expected_withholding; end
    m.cases(end+1) = struct('row', c.row, 'product', c.product, ...
        'kind', c.kind, 'case_key', c.case_key, 'statistic', c.statistic, ...
        'expected_withholding', {held});
end
for k = 1:numel(table.rules)
    m.rules(end+1) = struct('row', table.rules(k).row, ...
        'product', table.rules(k).product, 'release_draws', 200);
end
for k = 1:numel(table.pending)
    m.pending(end+1) = struct('row', table.pending(k).row, ...
        'product', table.pending(k).product);
end
end

function t = constructed(with_pending)
% A passing table, three coverage rows, one rule row, optional pending row
% Empty structure array of case results
cases = struct('row', {}, 'case_key', {}, 'name', {}, 'statistic', {}, ...
    'product', {}, 'kind', {}, 'x1', {}, 'n1', {}, 'x2', {}, 'n2', {}, ...
    'withheld_share', {}, 'draws_used', {}, 'status', {}, 'seconds', {}, ...
    'info', {});
% Rows of the table as key, product and kind
spec = {'row_a', 'both', 'interval'; 'row_standalone', 'standalone', ...
    'bound'; 'row_experimental', 'experimental', 'interval'};
% Three cases of two statistics per row, passing at 190 of 200 draws (195...
    % ...for the bound row)
for r = 1:size(spec, 1)
    for c = 1:3
        for s = {'N', 'GM'}
            % Hits of the first stage (draws)
            x1 = 190;
            if strcmp(spec{r, 3}, 'bound'), x1 = 195; end
            % One entry per row, case and statistic
            cases(end+1) = struct('row', spec{r, 1}, ...
                'case_key', sprintf('case_%d', c), 'name', 'constructed', ...
                'statistic', s{1}, 'product', spec{r, 2}, ...
                'kind', spec{r, 3}, 'x1', x1, 'n1', 200, 'x2', [], ...
                'n2', [], 'withheld_share', 0, 'draws_used', 200, ...
                'status', 'executed', 'seconds', 1, 'info', []); %#ok<AGROW>
        end
    end
end
% One passing rule row
rules = struct('row', 'rule_a', 'name', 'constructed rule', ...
    'product', 'both', 'executed', true, 'pass', true, 'draws', 200, ...
    'release_draws', 200, 'summary', struct(), 'seconds', 1);
% Pending rows exist only when requested
pending = struct('row', {}, 'name', {}, 'product', {}, 'needs', {}, ...
    'inputs', {}, 'acceptance', {});
if with_pending
    pending(1) = struct('row', 'pending_a', 'name', 'constructed', ...
        'product', 'tandem', 'needs', 'code', 'inputs', 'none', ...
        'acceptance', 'none');
end
% Assembling the constructed table
t = struct('level', 'full', 'cases', cases, 'rules', rules, ...
    'pending', pending);
end

function f = failure_by_sum(p)
% Independent evaluation of the failure probability with log-space terms
f = 0;
% Summing the first-stage counts below 180
for x = 0:179
    % Log of the first-stage mass at count x
    lx = lchoose(200, x)+x*log(p)+(200-x)*log(1-p);
    % Confirmation counts below the need, summed in log space for stability
    need = 552-x;
    if need <= 400
        terms = (0:need-1)';
        ly_terms = lchoose(400, terms)+terms*log(p)+(400-terms)*log(1-p);
        m = max(ly_terms);
        ly = m+log(sum(exp(ly_terms-m)));
    else
        % Fewer draws than the need, so the case always fails
        ly = 0;
    end
    f = f+exp(lx+ly);
end
end

function v = lchoose(n, k)
% Log of the binomial coefficient
v = gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1);
end

function c = flip(c)
% Swaps the character between a and b
if c == 'a', c = 'b'; else, c = 'a'; end
end

function near(actual, expected, tolerance)
% Fails when a value differs from the expected value by more than the tolerance
if ~all(abs(actual(:)-expected(:)) <= tolerance)
    error('sootMosaic:QA:InvGateFailed', ...
        'Numerical comparison failed, %g against %g.', actual(1), expected(1));
end
end

function expect(fun, identifier)
% Passes when the function raises the given identifier
caught = false;
try
    fun();
catch err
    caught = strcmp(err.identifier, identifier);
end
check(caught, 'Expected refusal.');
end

function check(condition, message)
% Fails with the message when the condition is not true
if ~isscalar(condition) || ~condition
    error('sootMosaic:QA:InvGateFailed', '%s', message);
end
end
