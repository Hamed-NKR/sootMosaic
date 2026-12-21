function [a, v, f] = smooth_response(o, c, bin_time, time, dm_nm)
% "smooth_response" gives the share of the particles of a size that each...
%     ...second of a scan counts.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     o: Route A observation with voltage_v, the voltage of each bin
%     c: Resolved configuration of the scan
%     bin_time: Time of each bin of o after the start of the ramp (s)
%     time: Center of each second on the same time (s)
%     dm_nm: Mobility diameters (nm)
% ----------------------------------------------------------------------- %
%
% Outputs:
%     a: Share counted per particle, one row per second and one column per...
%         ...diameter, the mean over the voltages of the second, summed...
%         ...over the charges (-)
%     v: Voltages of the equal parts of each second (V)
%     f: Charge fractions, one column per charge (-)
% ----------------------------------------------------------------------- %
% Method: Sipkens et al. (2020, part I, Eqs. 23 and 28), with the transfer...
%     ...function of TFER_DMA and the charge fractions of CHARGE_FRAC, without...
%     ...losses and counting efficiency. Constants are described in...
%     ...config/main_inv/DEFAULTS.md, section 18.

CHARGES = 10;       % largest charge of the response
PARTS = 5;          % voltages per second

% Voltage of each part, interpolated from the voltage that classifies each...
    % ...bin, whose logarithm is close to linear in time
times = time(:)+((1:PARTS)-(PARTS+1)/2)/PARTS;
v = reshape(exp(interp1(bin_time, log(o.voltage_v(:)), times(:), 'linear', ...
    'extrap')), size(times));
s = c.si.scan;
dm = 1e-9*dm_nm(:);
charges = 1:CHARGES;
if strcmp(c.scan.particle_polarity, 'negative'), charges = -charges; end
f = INV.CHARGE_FRAC(dm, charges, s.dma_temperature_deg_c, s.dma_pressure_kpa, ...
    struct('Model', c.charging.model, 'RangePolicy', c.charging.range_policy, ...
    'Config', c));
if any(~isfinite(f(:)))
    error('sootMosaic:main_peak_tandem:Charges', ['The charge model ' ...
        'has no fractions at the smallest cells of the smooth curve.']);
end
[mu, ~, cc, gas] = INV.GAS(s.dma_temperature_deg_c, s.dma_pressure_kpa, dm, c);
z = gas.constants.e_c*cc./(3*pi*mu*dm);
a = zeros(numel(time), numel(dm));
for q = 1:CHARGES
    omega = INV.TFER_DMA(q*z, v(:), charges(q), c);
    omega = mean(reshape(omega, numel(time), PARTS, numel(dm)), 2);
    a = a+reshape(omega, numel(time), numel(dm)).*f(:, q)';
end
end
