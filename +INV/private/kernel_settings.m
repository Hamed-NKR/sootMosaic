function [c, d] = kernel_settings(cfg, draw, caller)
% "kernel_settings" applies one declared physical draw to resolved settings.
% ----------------------------------------------------------------------- %
% Method: Sipkens et al. (2020, part I, Eqs. 23 and 28).
% Inputs are resolved settings and dimensionless draw multipliers; tau is (s)
% and the AAC temperature offset is (K). The delay offset (s) takes the...
%     ...mean of its term in uncertainty.kernel_term_ranges, the best...
%     ...estimate of a bounded quantity (GUM, JCGM 100:2008, 4.3.7 and...
%     ...4.3.8), and is zero without a term.
c = cfg;
d = struct('dma_aerosol_scale_1', 1, 'dma_sheath_scale_1', 1, ...
    'dma_excess_scale_1', 1, 'aac_sample_scale_1', 1, ...
    'aac_sheath_scale_1', 1, 'aac_sizing_scale_1', 1, ...
    'aac_width_scale_1', 1, 'penetration_length_scale_1', 1, ...
    'cpc_scale_1', 1, 'tau_s_s', cfg.scan_response.tau_s_s, ...
    'charge_model', cfg.charging.model, 'charge_e', [], ...
    'diffusing_1', true, 'aac_temperature_offset_k', 0, ...
    'aac_pressure_scale_1', 1, 'aac_transmission_scale_1', 1, ...
    'dma_sizing_scale_1', 1, 'amplitude_scale_1', 1, ...
    'cpc_diameter_scale_1', 1, 'delay_offset_s', 0);
% Mean of a declared delay offset term
terms = {};
if isfield(cfg, 'uncertainty') && isfield(cfg.uncertainty, 'kernel_term_ranges')
    terms = cfg.uncertainty.kernel_term_ranges;
end
if isstruct(terms), terms = num2cell(terms); end
for k = 1:numel(terms)
    if strcmp(terms{k}.field, 'delay_offset_s')
        [~, info] = bounded_term(terms{k});
        d.(terms{k}.field) = info.mean;
    end
end
if ~isstruct(draw) || ~isscalar(draw)
    error(['sootMosaic:' caller ':Draw'], 'Require a scalar kernel draw.');
end
names = fieldnames(draw);
for k = 1:numel(names)
    key = names{k};
    if ~isfield(d, key)
        error(['sootMosaic:' caller ':Draw'], 'Unknown kernel draw field %s.', key);
    end
    d.(key) = draw.(key);
end
names = fieldnames(d);
for k = 1:numel(names)
    key = names{k};
    if endsWith(key, '_scale_1')
        v = d.(key);
        if ~isnumeric(v) || ~isreal(v) || ~isscalar(v) || ~isfinite(v) || v <= 0
            error(['sootMosaic:' caller ':Draw'], 'Require positive draw multipliers.');
        end
    end
end
if ~isnumeric(d.aac_temperature_offset_k) || ~isreal(d.aac_temperature_offset_k) || ...
        ~isscalar(d.aac_temperature_offset_k) || ~isfinite(d.aac_temperature_offset_k)
    error(['sootMosaic:' caller ':Draw'], 'Require a finite temperature offset (K).');
end
if d.cpc_scale_1 > 1 || ~islogical(d.diffusing_1) || ~isscalar(d.diffusing_1) || ...
        ~isnumeric(d.tau_s_s) || ~isreal(d.tau_s_s) || ...
        ~isscalar(d.tau_s_s) || ~isfinite(d.tau_s_s) || d.tau_s_s < 0
    error(['sootMosaic:' caller ':Draw'], 'Invalid efficiency, diffusion or mixing draw.');
end
if ~isnumeric(d.delay_offset_s) || ~isscalar(d.delay_offset_s) || ...
        ~isfinite(d.delay_offset_s)
    error(['sootMosaic:' caller ':Draw'], 'Invalid delay offset draw.');
end
% An excess flow that stands in for the sheath flow of a closed sheath...
    % ...loop (cfg.stand_ins) follows each drawn sheath flow, so the sample...
    % ...flow stays the aerosol flow. A recorded excess flow keeps its own scale
if isfield(cfg, 'stand_ins') && isstruct(cfg.stand_ins) && ...
        isfield(cfg.stand_ins, 'dma_excess_flow_lpm') && ...
        strcmp(cfg.stand_ins.dma_excess_flow_lpm, 'dma_sheath_flow_lpm')
    if d.dma_excess_scale_1 ~= 1
        error(['sootMosaic:' caller ':Draw'], ['The excess flow stands in ' ...
            'for the sheath flow of a closed loop and takes no draw of its own.']);
    end
    d.dma_excess_scale_1 = d.dma_sheath_scale_1;
end
flows = {'dma_aerosol', 'dma_sheath', 'dma_excess', 'aac_sample', 'aac_sheath'};
for k = 1:numel(flows)
    field = [flows{k} '_flow_lpm'];
    c.si.scan.(field) = c.si.scan.(field)*d.([flows{k} '_scale_1']);
end
lengths = {'dma_length_m', 'dma_equivalent_length_m', ...
    'platform_neutralizer_length_m', 'inlet_hose_length_m', ...
    'outlet_hose_length_m', 'impactor_length_m'};
for k = 1:numel(lengths)
    c.si.penetration.(lengths{k}) = ...
        c.si.penetration.(lengths{k})*d.penetration_length_scale_1;
end
c.si.transfer.aac.effective_length_m = ...
    c.si.transfer.aac.effective_length_m*d.penetration_length_scale_1;
% AAC-side state proxy, temperature offset (K) and pressure scale (-)
if d.aac_temperature_offset_k ~= 0 || d.aac_pressure_scale_1 ~= 1
    s = c.si.scan;
    if isempty(s.aac_temperature_deg_c) || isempty(s.aac_pressure_kpa) || ...
            ~isscalar(s.aac_temperature_deg_c) || ~isscalar(s.aac_pressure_kpa)
        error(['sootMosaic:' caller ':Draw'], ...
            'An AAC state draw requires a recorded AAC temperature and pressure.');
    end
    c.si.scan.aac_temperature_deg_c = s.aac_temperature_deg_c + ...
        d.aac_temperature_offset_k;
    c.si.scan.aac_pressure_kpa = s.aac_pressure_kpa*d.aac_pressure_scale_1;
    if c.si.scan.aac_temperature_deg_c <= 0
        error(['sootMosaic:' caller ':Draw'], ...
            'The drawn AAC temperature must stay positive.');
    end
end
end
