function out = condition_combination(entries, blocks, label, cfg)
% "condition_combination" pools the sweeps of one condition and checks it.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     entries: Structure array, one element per sweep of the condition,...
%         ...with key, campaign_id, theta (log10 rho_ref and Dm), within...
%         ...(their posterior covariance) and half, a structure with theta...
%         ...and within from the first half of the outer draws, empty...
%         ...without one. Optional status (convergence status of the...
%         ...sweep) and grid (status of its grid check)
%     blocks: Covariance blocks of the campaigns of these sweeps for one...
%         ...variant (see campaign_covariance), with campaign_id,...
%         ...sweep_keys, names, theta_loadings, half and parameter_reasons
%     label: Structure with condition_id
%     cfg: Resolved configuration with uncertainty.kernel_draws.sd_rel_tol
% Outputs:
%     out: result, the run combination of all draws (COMBINE_RUNS), and...
%         ...half_result, the one of the first half of the draws, empty...
%         ...without a half sample. sd holds the SDs of the pooled mean...
%         ...followed by the interval half-widths, half_sd the same from...
%         ...the half sample, and change their largest relative difference...
%         ...(Inf without a half sample). status is converged or incomplete...
%         ...with reasons, the list of everything that keeps the...
%         ...combination from being stable
% ----------------------------------------------------------------------- %
% Method: The weights, the between-sweep covariance and the interval scale...
%     ...of the run combination depend on the covariance and on the...
%     ...estimates, so its precision is checked on the combination itself....
%     ...It is computed twice, from all outer draws and from their first...
%     ...half, each with its own estimates, posterior parts and shared...
%     ...factors, Jackson and Riley (2014) through COMBINE_RUNS...
%     ...(config/main_inv/DEFAULTS.md, section 18).

tol = cfg.uncertainty.kernel_draws.sd_rel_tol;
k = numel(entries);
[theta, within, loadings, names] = stacked(entries, blocks, false);
labels = struct('run_keys', {{entries.key}}, ...
    'campaign_ids', {{entries.campaign_id}}, ...
    'parameter_names', {{'log10_rho_ref'; 'Dm'}}, ...
    'condition_id', label.condition_id, 'factor_names', {names});
result = INV.COMBINE_RUNS(theta, within, loadings, eye(numel(names)), ...
    labels, struct());
sd = [sqrt(diag(result.covariance)); diff(result.interval, 1, 2)/2];
% The same combination from the first half of the outer draws
half_result = [];
half_sd = NaN(size(sd));
change = Inf;
campaigns = unique({entries.campaign_id}, 'stable');
used = blocks(ismember({blocks.campaign_id}, campaigns));
if all(arrayfun(@(e) ~isempty(e.half), entries)) && ...
        all(arrayfun(@(b) ~isempty(b.half), used))
    [theta, within, loadings, names] = stacked(entries, blocks, true);
    labels.factor_names = names;
    half_result = INV.COMBINE_RUNS(theta, within, loadings, ...
        eye(numel(names)), labels, struct());
    half_sd = [sqrt(diag(half_result.covariance)); ...
        diff(half_result.interval, 1, 2)/2];
    change = max(abs(half_sd-sd)./sd);
end
% Everything that keeps the combination from being stable
reasons = {};
for j = 1:k
    if isfield(entries, 'status') && ~isempty(entries(j).status) && ...
            ~strcmp(entries(j).status, 'converged')
        reasons{end+1} = ['sweep ' entries(j).key ', ' entries(j).status]; %#ok<AGROW>
    end
end
for b = 1:numel(used)
    reasons = [reasons, used(b).parameter_reasons]; %#ok<AGROW>
end
for j = 1:k
    if isfield(entries, 'grid') && ~isempty(entries(j).grid) && ...
            ~strcmp(entries(j).grid, 'passed')
        reasons{end+1} = ['sweep ' entries(j).key ', grid check ' ...
            entries(j).grid]; %#ok<AGROW>
    end
end
if isempty(half_result)
    reasons{end+1} = sprintf(['the run combination of condition %s has no ' ...
        'half sample of the outer draws to compare with'], label.condition_id);
elseif ~(change < tol)
    reasons{end+1} = sprintf(['the run combination of condition %s changes ' ...
        'by %.3g between half and all outer draws'], label.condition_id, change);
end
status = 'converged';
if ~isempty(reasons), status = ['incomplete, ' strjoin(reasons, '; ')]; end
out = struct('condition_id', label.condition_id, 'result', result, ...
    'half_result', half_result, 'sd', sd, 'half_sd', half_sd, ...
    'change', change, 'sd_rel_tol', tol, 'status', status, ...
    'reasons', {reasons});
end

function [theta, within, loadings, names] = stacked(entries, blocks, half)
% Estimates, posterior covariances and loadings of every sweep on the...
    % ...stacked shared factors of its campaigns, from all draws or from...
    % ...their first half
k = numel(entries);
theta = zeros(2, k);
within = zeros(2, 2, k);
for j = 1:k
    if half
        theta(:, j) = entries(j).half.theta;
        within(:, :, j) = entries(j).half.within;
    else
        theta(:, j) = entries(j).theta;
        within(:, :, j) = entries(j).within;
    end
end
names = {};
pieces = {};
for name = unique({entries.campaign_id}, 'stable')
    hit = strcmp({blocks.campaign_id}, name{1});
    if nnz(hit) ~= 1
        error('sootMosaic:main_inv_tandem:SharedCovariance', ...
            'No single factor block for campaign %s.', name{1});
    end
    f = blocks(hit);
    keys = f.sweep_keys;
    if half, f = f.half; end
    piece = zeros(2, numel(f.names), k);
    for j = find(strcmp({entries.campaign_id}, name{1}))
        at = find(strcmp(keys, entries(j).key));
        if ~isscalar(at)
            error('sootMosaic:main_inv_tandem:SharedCovariance', ...
                'Sweep %s has no covariance block of its campaign.', ...
                entries(j).key);
        end
        piece(:, :, j) = f.theta_loadings{at};
    end
    names = [names, f.names]; %#ok<AGROW>
    pieces{end+1} = piece; %#ok<AGROW>
end
loadings = cat(2, pieces{:});
end
