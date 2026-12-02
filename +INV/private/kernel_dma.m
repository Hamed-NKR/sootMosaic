function [k, info] = kernel_dma(dm, voltage, cfg, draw, caller)
% "kernel_dma" combines existing charge, DMA, loss and counting functions.
% ----------------------------------------------------------------------- %
% Method: Sipkens et al. (2020, part I, Eqs. 23 and 28).
% Diameters are (m), voltage is (V), response is dimensionless.
% Adopted charge accumulation from +kernel/gen_smps.m.
% Repository: https://github.com/tsipkens/odias
% Commit: 8de95745486b01cf5ede0b186d044656eb3fde33
% License: GNU General Public License, version 3 (GPL-3).
% Method citation: Sipkens et al. (2020, part I), Journal of Aerosol Science
%     140, 105484, doi:10.1016/j.jaerosci.2019.105484.
% Modified 18 Nov 2026: shared accumulation with existing physical calls,...
%     ...recorded polarity, charge tails, external paths and loss diagnostics.
% Modified 21 Nov 2026: DMA sizing scale and the draw passed to CPC_EFF.
% Modified 26 Nov 2026: counting efficiency read only where the classifier...
%     ...passes particles, an empty request for a block without response.
% Modified 30 Nov 2026: one transfer call per charge state for all voltages.
% The complete GPL-3 text is supplied in the repository LICENSE file.
require_recorded(cfg, {'scan.neutralizer_on', 'scan.particle_polarity'}, caller);
if ~isequal(cfg.scan.neutralizer_on, true) || ...
        ~any(strcmp(cfg.scan.particle_polarity, {'positive', 'negative'}))
    error(['sootMosaic:' caller ':ChargingState'], ...
        'Require a recorded active neutralizer and particle polarity.');
end
s = cfg.si.scan;
t = s.dma_temperature_deg_c;
p = s.dma_pressure_kpa;
[mu, ~, cc, params] = INV.GAS(t, p, dm, cfg);
opts = struct('Model', draw.charge_model, ...
    'RangePolicy', cfg.charging.range_policy, ...
    'TailPolarity', cfg.scan.particle_polarity, ...
    'TailTolerance_frac', cfg.charging.tail_tol, 'Config', cfg);
charges = draw.charge_e;
if isempty(charges) && ~isempty(cfg.charging.max_charge)
    q = cfg.charging.max_charge;
    if ~isscalar(q) || ~isfinite(q) || q < 2 || q ~= fix(q)
        error(['sootMosaic:' caller ':Charge'], 'Adaptive charge cap must be an integer of at least two.');
    end
    opts.MaxCharge_e = q;
end
[f, charge_info] = INV.CHARGE_FRAC(dm, charges, t, p, opts);
charges = charge_info.charge_e;
sign_value = 1;
if strcmp(cfg.scan.particle_polarity, 'negative'), sign_value = -1; end
if any(sign(charges) ~= sign_value) || any(~isfinite(f(:)))
    error(['sootMosaic:' caller ':Charge'], 'Charge states must match the recorded polarity.');
end
% The DMA classifies dm_c = dm/dma_sizing_scale_1 at the voltage of dm
dm_c = dm/draw.dma_sizing_scale_1;
cc_c = cc;
if draw.dma_sizing_scale_1 ~= 1, [~, ~, cc_c] = INV.GAS(t, p, dm_c, cfg); end
z1 = params.constants.e_c*cc_c./(3*pi*mu*dm_c);
k = zeros(numel(voltage), numel(dm));
if ~isempty(voltage)
    for j = 1:numel(charges)
        omega = INV.TFER_DMA(abs(charges(j))*z1, voltage(:), ...
            charges(j), cfg, draw.diffusing_1);
        k(:, :) = k + f(:, j).'.*reshape(omega, numel(voltage), numel(dm));
    end
end
[internal, internal_info] = INV.PENETRATION(dm, t, p, ...
    s.dma_aerosol_flow_lpm, cfg, 'internal');
[dma, dma_info] = INV.PENETRATION(dm, t, p, ...
    s.dma_aerosol_flow_lpm, cfg, 'dma_proxy');
sample_flow = s.dma_aerosol_flow_lpm + s.dma_sheath_flow_lpm - ...
    s.dma_excess_flow_lpm;
if sample_flow ~= s.dma_aerosol_flow_lpm
    [outlet, outlet_info] = INV.PENETRATION(dm, t, p, sample_flow, cfg, 'tube', ...
        cfg.si.penetration.outlet_hose_length_m);
    internal = reshape(prod(internal_info.components(:, 1:3), 2), ...
        size(dm)).*outlet;
    internal_info.components(:, 4) = outlet(:);
    internal_info.delta_dep(:, 4) = outlet_info.delta_dep;
    internal_info.lower_branch(:, 4) = outlet_info.lower_branch;
    internal_info.upper_branch(:, 4) = outlet_info.upper_branch;
    internal_info.diffusional = internal;
end
internal_info.path_flow_m3_s = [repmat(s.dma_aerosol_flow_lpm, 1, 3), sample_flow];
flow_ratio = s.dma_aerosol_flow_lpm/sample_flow;
loss = internal.*dma;
tubes = cfg.si.penetration.tubes;
if isempty(tubes)
    error(['sootMosaic:' caller ':ExternalPath'], ...
        'Record external tubes, including an explicit zero length when absent.');
end
require_recorded(cfg, {'penetration.tubes'}, caller);
for j = 1:numel(tubes)
    if iscell(tubes), tube = tubes{j}; else, tube = tubes(j); end
    loss = loss.*INV.PENETRATION(dm, t, p, tube.flow_lpm, cfg, ...
        'tube', tube.length_m*draw.penetration_length_scale_1);
end
% Reading the efficiency only where the classifier passes particles. The...
%     ...other columns stay zero for any efficiency within zero and one, so...
%     ...an efficiency table needs to cover the classifier response only. A...
%     ...block without response still checks the configuration and the...
%     ...draw, with an empty request and empty diagnostics
reach = any(k > 0, 1);
eta = zeros(size(dm));
[eta(reach), cpc_info] = INV.CPC_EFF(dm(reach), cfg, draw);
if draw.cpc_scale_1 < 1-cpc_info.unity_margin_ratio
    error(['sootMosaic:' caller ':EfficiencyDraw'], 'Efficiency draw exceeds the sourced deficit.');
end
% The soot_fit model applies the amplitude draw itself, other models do not
amplitude = draw.cpc_scale_1;
if isfield(cpc_info, 'model') && strcmp(cpc_info.model, 'soot_fit'), amplitude = 1; end
loss = loss.*eta*amplitude;
k = flow_ratio*k.*loss(:).';
info = struct('charge', charge_info, 'loss_1', loss, ...
    'internal', internal_info, 'dma', dma_info, 'cpc', cpc_info, ...
    'cpc_reach_1', reach, 'aerosol_over_sample_flow_1', flow_ratio);
end
