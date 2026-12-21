function [draws, info] = draw_tree(cfg, structure, seed)
% "draw_tree" composes campaign, sweep, step and scan draws per observation.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     cfg: Resolved configuration with uncertainty.kernel_term_ranges, the...
%         ...counting efficiency settings and cpc.soot_fit.mode_sets
%     structure: Scalar structure. obs is a structure array with one...
%         ...element per observation and the fields campaign_id,...
%         ...sweep_key, step_key, detector_mode, time_s (scan start, s)...
%         ...and exposure_cm3 (cm3). sweeps is a structure array with key,...
%         ...campaign_id, trend_per_s and trend_sd_per_s, the drift of log...
%         ...concentration from the bracketing scans (1/s, NaN without a...
%         ...bracket) and optionally trend_brackets, a scalar structure...
%         ...with keys, loading (1/s) and variance of the log totals of the...
%         ...bracket scans that give the trend, empty without a trend....
%         ...Optional donors, a structure array with key,...
%         ...campaign_id, trend_per_s and trend_sd_per_s, is the pool of...
%         ...the empirical prior of a sweep without a trend, sweeps by...
%         ...default. tau_between2_ratio2 is the variance of the scan...
%         ...multiplier (-). nominal true returns the nominal kernel with...
%         ...unit amplitudes and no drawn term. block = [position, size,...
%         ...seed] stratifies the quantiles of this draw over a Latin...
%         ...hypercube block of that size
%     seed: Nonnegative integer seed of this outer draw
% Outputs:
%     draws: Structure array of kernel draws, one element per observation
%     info: factors, the standardized physical campaign-level values with...
%         ...their names and campaigns, the amplitude parts of every observation...
%         ...and the trend used per sweep with its source, measured (its own...
%         ...trend, zero included), campaign (the donors of its campaign) or...
%         ...none (no finite trend among them, the drift factors stay at one)
% ----------------------------------------------------------------------- %
% Method: Term levels and ranges of config/main_inv/DEFAULTS.md, section...
%     ...18. Terms of finite support (uniform, truncated_normal and...
%     ...trapezoid) map their quantile through bounded_term, JCGM...
%     ...101:2008 (6.4.2, 6.4.4, 6.3.1 and 6.2.2)....
%     ...Scale fields multiply and offset fields add across levels....
%     ...The scan multiplier is mean-one lognormal, log c ~...
%     ...N(-0.5 log(1+t), log(1+t)) with t the fractional variance, so...
%     ...E[c] = 1 and Var(c) = t. The drift factor exp(b (t_j - t_bar))...
%     ...uses the exposure-weighted mean scan time t_bar of the sweep,...
%     ...which keeps the sweep amplitude in the solution. Sweeps of one...
%     ...campaign that share a bracket scan draw each bracket log total once,...
%     ...so their trends have the covariance H Sigma H' of the bracket...
%     ...loadings H and variances Sigma. Every other sweep draws b + sd z. The counter mode transfer maps one campaign quantile per...
%     ...scan through the triangle of the scan's detector mode, divided by...
%     ...the mode's central value (Weber et al. 2023).

obs = structure.obs;
n = numel(obs);
nominal = isfield(structure, 'nominal') && structure.nominal;
stream = RandStream('mt19937ar', 'Seed', seed);
terms = cfg.uncertainty.kernel_term_ranges;
if iscell(terms), terms = [terms{:}]; end
% The nominal kernel takes no drawn term
if isempty(terms) || nominal, terms = struct('field', {}, 'level', {}, ...
        'distribution', {}, 'parameters', {}); end
draws = repmat(struct(), n, 1);
names = {};
values = [];
holders = {};
for k = 1:numel(terms)
    term = terms(k);
    % Grouping the observations that share one value of this term
    switch term.level
        case 'campaign', keys = {obs.campaign_id};
        case 'sweep', keys = {obs.sweep_key};
        case 'step', keys = strcat({obs.sweep_key}, '|', {obs.step_key});
        case 'scan', keys = arrayfun(@(j) sprintf('%d', j), 1:n, ...
                'UniformOutput', false);
        otherwise
            error('sootMosaic:draw_tree:Level', 'Unknown level %s.', term.level);
    end
    [groups, ~, member] = unique(keys, 'stable');
    for g = 1:numel(groups)
        % One uniform quantile per group, mapped by the distribution and...
            % ...stratified over the Latin hypercube block of this draw
        u = rand(stream);
        if isfield(structure, 'block') && ~isempty(structure.block)
            b = structure.block;
            order = randperm(RandStream('mt19937ar', 'Seed', ...
                mod(b(3)+7919*k+104729*g, 2^30)), b(2));
            u = (order(b(1))-1+u)/b(2);
        end
        ids = find(member == g);
        for j = ids(:)'
            value = term_value(term, u, obs(j), cfg);
            if isfield(draws, term.field) && ~isempty(draws(j).(term.field))
                value = combine(term.field, draws(j).(term.field), value);
            end
            draws(j).(term.field) = value;
        end
        if strcmp(term.level, 'campaign')
            % Standardized physical value of a campaign-level term
            names{end+1} = term.field; %#ok<AGROW>
            values(end+1) = standardized(term, u, obs(ids(1)), cfg); %#ok<AGROW>
            holders{end+1} = groups{g}; %#ok<AGROW>
        end
    end
end
% Scan multipliers and the drift of each sweep
t = structure.tau_between2_ratio2;
[c, drift, trend, source] = amplitudes(structure, stream, t, nominal);
for j = 1:n
    scale = c(j)*drift(j);
    if isfield(draws, 'amplitude_scale_1') && ~isempty(draws(j).amplitude_scale_1)
        scale = scale*draws(j).amplitude_scale_1;
    end
    draws(j).amplitude_scale_1 = scale;
end
draws = fill_missing(draws);
info = struct('factors', struct('names', {names}, 'values', values, ...
    'campaigns', {holders}), 'scan_multiplier_1', c, ...
    'drift_factor_1', drift, 'trend_per_s', trend, 'trend_source', {source});
end

function value = term_value(term, u, one, cfg)
% Value of one term at the quantile u
p = term.parameters(:)';
switch term.distribution
    case 'uniform'
        value = p(1)+u*(p(2)-p(1));
    case 'normal'
        value = p(1)+p(2)*sqrt(2)*erfinv(2*u-1);
    case {'truncated_normal', 'trapezoid'}
        value = bounded_term(term, u);
    case 'cpc_deficit'
        % Global counter amplitude, uniform within one minus the bound and one
        delta = cfg.si.cpc.unity_bound_max_deficit;
        value = 1-delta*u;
    case 'mode_triangle'
        % Campaign quantile through the triangle of the detector mode
        sets = cfg.cpc.soot_fit.mode_sets;
        if iscell(sets), sets = [sets{:}]; end
        hit = arrayfun(@(e) strcmp(e.detector_mode, one.detector_mode), sets);
        if ~any(hit)
            error('sootMosaic:draw_tree:DetectorMode', ...
                'The detector mode %s has no entry.', one.detector_mode);
        end
        e = sets(find(hit, 1));
        a = e.diameter_scale_min_1; c = e.diameter_scale_mode_1;
        b = e.diameter_scale_max_1;
        if u < (c-a)/(b-a)
            s = a+sqrt(u*(b-a)*(c-a));
        else
            s = b-sqrt((1-u)*(b-a)*(b-c));
        end
        value = s/c;
    otherwise
        error('sootMosaic:draw_tree:Distribution', ...
            'Unknown distribution %s.', term.distribution);
end
end

function z = standardized(term, u, one, cfg)
% Drawn value of a term less its mean, over its standard deviation
switch term.distribution
    case 'uniform'
        z = (u-0.5)*sqrt(12);
    case 'normal'
        z = sqrt(2)*erfinv(2*u-1);
    case {'truncated_normal', 'trapezoid'}
        [value, info] = bounded_term(term, u);
        z = (value-info.mean)/info.sd;
    case 'cpc_deficit'
        z = (0.5-u)*sqrt(12);
    case 'mode_triangle'
        % Triangle of the scan's detector mode on the scale of its central...
            % ...value, mean (a+b+c)/3 and variance (a2+b2+c2-ab-ac-bc)/18
        value = term_value(term, u, one, cfg);
        sets = cfg.cpc.soot_fit.mode_sets;
        if iscell(sets), sets = [sets{:}]; end
        e = sets(find(arrayfun(@(x) strcmp(x.detector_mode, ...
            one.detector_mode), sets), 1));
        a = e.diameter_scale_min_1; c = e.diameter_scale_mode_1;
        b = e.diameter_scale_max_1;
        m = (a+b+c)/3;
        v = (a^2+b^2+c^2-a*b-a*c-b*c)/18;
        z = (value*c-m)/sqrt(v);
    otherwise
        z = NaN;
end
end

function value = combine(field, old, new)
% Offsets add, scales and the mixing time multiply across levels
if endsWith(field, '_offset_k')
    value = old+new;
elseif endsWith(field, '_scale_1')
    value = old*new;
else
    error('sootMosaic:draw_tree:Level', ...
        'The field %s may be drawn at one level only.', field);
end
end

function [c, drift, trend, source] = amplitudes(structure, stream, t, nominal)
% Mean-one lognormal scan multipliers and normalized drift factors, with...
    % ...the source of the trend of every sweep
obs = structure.obs;
n = numel(obs);
c = ones(n, 1);
if ~nominal && t > 0
    z = randn(stream, n, 1);
    c = exp(-0.5*log(1+t)+sqrt(log(1+t))*z);
end
drift = ones(n, 1);
sweeps = structure.sweeps;
trend = zeros(numel(sweeps), 1);
source = repmat({'measured'}, numel(sweeps), 1);
% Donors of the empirical prior, the sweeps of the structure unless it...
    % ...holds a pool of its own
pool = sweeps;
if isfield(structure, 'donors'), pool = structure.donors; end
[shared, brackets] = shared_brackets(sweeps);
deviation = containers.Map('KeyType', 'char', 'ValueType', 'double');
% Empirical prior of the trend from the bracketed sweeps of each campaign
for s = 1:numel(sweeps)
    b = sweeps(s).trend_per_s;
    sd = sweeps(s).trend_sd_per_s;
    if ~isfinite(b)
        peers = pool(strcmp({pool.campaign_id}, sweeps(s).campaign_id) & ...
            isfinite([pool.trend_per_s]));
        if isempty(peers)
            % No finite trend in the campaign. The drift factors stay at...
                % ...one without a drawn trend, and the sweep is named so...
                % ...that its uncertainty is reported incomplete
            b = 0; sd = 0;
            source{s} = 'none';
        else
            b = mean([peers.trend_per_s]);
            sd = sqrt(var([peers.trend_per_s], 1)+mean([peers.trend_sd_per_s].^2));
            source{s} = 'campaign';
        end
    end
    if ~nominal && shared(s)
        % A sweep that shares a bracket scan with another sweep of its...
            % ...campaign takes its deviation from the log totals of its...
            % ...brackets, each drawn once per campaign draw at the first...
            % ...sweep that needs it, so the trends hold H Sigma H'
        one = brackets(s);
        if ~isKey(deviation, [sweeps(s).campaign_id '|' one.keys{1}])
            [keys, sd_bracket] = campaign_brackets(sweeps, shared, brackets, ...
                sweeps(s).campaign_id);
            values = sd_bracket.*randn(stream, numel(keys), 1);
            for k = 1:numel(keys)
                deviation([sweeps(s).campaign_id '|' keys{k}]) = values(k);
            end
        end
        e = cellfun(@(key) deviation([sweeps(s).campaign_id '|' key]), one.keys);
        b = b+one.loading(:)'*e(:);
    elseif ~nominal
        b = b+sd*randn(stream);
    end
    trend(s) = b;
    ids = find(strcmp({obs.sweep_key}, sweeps(s).key));
    if isempty(ids), continue; end
    % Exposure-weighted mean scan time of the sweep (s)
    w = [obs(ids).exposure_cm3];
    tj = [obs(ids).time_s];
    t_bar = sum(w.*tj)/sum(w);
    drift(ids) = exp(b*(tj-t_bar));
end
end

function [shared, brackets] = shared_brackets(sweeps)
% Bracket loadings of every sweep, checked against its trend and SD, and...
    % ...true for a sweep that shares a bracket scan with another sweep of...
    % ...its campaign. A sweep without trend_brackets or with empty ones...
    % ...shares nothing
n = numel(sweeps);
shared = false(n, 1);
brackets = repmat(struct('keys', {{}}, 'loading', [], 'variance', []), n, 1);
if ~isfield(sweeps, 'trend_brackets'), return; end
for s = 1:n
    one = sweeps(s).trend_brackets;
    if isempty(one) || isempty(one.keys), continue; end
    keys = cellstr(one.keys);
    loading = one.loading(:)';
    variance = one.variance(:)';
    sd2 = sum(loading.^2.*variance);
    % The loadings must give the trend SD of the sweep within rounding
    if numel(loading) ~= numel(keys) || numel(variance) ~= numel(keys) || ...
            any(~isfinite([loading, variance])) || any(variance < 0) || ...
            ~isfinite(sweeps(s).trend_per_s) || ...
            abs(sweeps(s).trend_sd_per_s^2-sd2) > 1e-9*max(sd2, realmin)
        error('sootMosaic:draw_tree:TrendBrackets', ['The bracket ' ...
            'loadings of sweep %s do not give its trend SD.'], sweeps(s).key);
    end
    brackets(s) = struct('keys', {keys}, 'loading', loading, ...
        'variance', variance);
end
% A bracket key of two sweeps of one campaign, with one variance
for s = 1:n
    for j = [1:s-1, s+1:n]
        if ~strcmp(sweeps(s).campaign_id, sweeps(j).campaign_id), continue; end
        [common, a, c] = intersect(brackets(s).keys, brackets(j).keys);
        if isempty(common), continue; end
        if any(brackets(s).variance(a) ~= brackets(j).variance(c))
            error('sootMosaic:draw_tree:TrendBrackets', ['Sweeps %s and %s ' ...
                'give one bracket scan two variances.'], sweeps(s).key, ...
                sweeps(j).key);
        end
        shared(s) = true;
    end
end
end

function [keys, sd] = campaign_brackets(sweeps, shared, brackets, campaign_id)
% Unique bracket keys of the sharing sweeps of one campaign with the SD of...
    % ...their log totals, in the order the sweeps first name them
ids = find(shared & strcmp({sweeps.campaign_id}, campaign_id)');
keys = {};
sd = zeros(0, 1);
for s = ids'
    for k = 1:numel(brackets(s).keys)
        if any(strcmp(keys, brackets(s).keys{k})), continue; end
        keys{end+1} = brackets(s).keys{k}; %#ok<AGROW>
        sd(end+1, 1) = sqrt(brackets(s).variance(k)); %#ok<AGROW>
    end
end
end

function draws = fill_missing(draws)
% Checking that every drawn field has a value for every observation
names = fieldnames(draws);
for k = 1:numel(names)
    for j = 1:numel(draws)
        if isempty(draws(j).(names{k}))
            error('sootMosaic:draw_tree:Level', ...
                'The field %s has no value for every observation.', names{k});
        end
    end
end
end
