function [a, info] = KERNEL_2D(grid, observations, configs, impactors, draw, opts)
% "KERNEL_2D" maps a joint aerodynamic-mobility distribution to tandem data.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     grid: Log INV.Grid or INV.PartialGrid, coordinates [da dm] (nm), or...
%         ...[rho dm] with rho in kg/m3 and dm in nm when opts.coordinates...
%         ...is rho_dm
%     observations: Cell of route A SMPS observations, one per AAC step
%     configs: Cell of resolved per-step configurations
%     impactors: Cell of GRID_RULE impactor structures, one per step
%     draw: Optional physical draw, a scalar common to all steps or a...
%         ...structure array with one element per observation. Each element...
%         ...goes through the draw rules of KERNEL_1D for its own...
%         ...configuration. Flow multipliers, AAC sizing, width,...
%         ...transmission and state terms, penetration multiplier, counting...
%         ...efficiency, charge model and mixing time are supported....
%         ...charge_model, charge_e and diffusing_1 must be equal in all...
%         ...elements
%     opts: Optional structure. coordinates is da_dm (default) or rho_dm,...
%         ...in which each cell is integrated in dlog10(rho) dlog10(dm) at...
%         ...the aerodynamic diameter given by its density. row_groups is...
%         ...a cell with one entry per observation, each a cell of bin index...
%         ...vectors, and row_block_bins streams the rows of each step in...
%         ...blocks of that many bins
% Outputs:
%     a: Rows in step order then SMPS-bin order or row-group order; columns...
%         ...follow grid.elements. The AAC setpoint is compared with the...
%         ...recorded speed only where a speed is recorded
%     info: Step row bounds, component diagnostics and draw
% ----------------------------------------------------------------------- %
% Method: Sipkens et al. (2020, part I, Eqs. 23 and 28);
%     ...Rawat et al. (2016); Buckley et al. (2017);
%     ...Johnson et al. (2018, Eqs. 1, 7 and 12-15).
% Repository: https://github.com/tsipkens/bidias
% Commit: fa318b8c6b48b1b4f28bacb7713aba15ba43d52d
% License: MIT License.
% Code citation: Sipkens et al. (2020), doi:10.17632/sg2zj5yrvr.3.
% Adopted structure from +kernel/gen_pma_dma_grid.m.
% The rho_dm coordinates integrate the kernel over cells in the effective...
%     ...density and mobility diameter, Sipkens and Corbin (2025, Eqs. 10, 27...
%     ...and 28), with no Jacobian in the kernel.
% Modified 18 Nov 2026: AAC replaces the mass classifier, recorded flows,...
%     ...mobility diffusion, charge tails, whole-cell masks and time bins....
%     ...Block factors use the common mobility response once per step;...
%     ...AAC transmission retains its mobility dependence.
% Modified 21 Nov 2026: effective density coordinates, per-observation draws,...
%     ...row groups, streamed row blocks and the AAC state and amplitude draws.
% MIT License
%
% Copyright (c) 2019 Timothy A. Sipkens
%
% Permission is hereby granted, free of charge, to any person obtaining a copy
% of this software and associated documentation files (the "Software"), to deal
% in the Software without restriction, including without limitation the rights
% to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
% copies of the Software, and to permit persons to whom the Software is
% furnished to do so, subject to the following conditions:
%
% The above copyright notice and this permission notice shall be included in all
% copies or substantial portions of the Software.
%
% THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
% IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
% FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
% AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
% LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
% OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
% SOFTWARE.

if nargin < 5, draw = struct(); end
if nargin < 6, opts = struct(); end
opts = kernel_options(opts, {'coordinates', 'row_groups', 'row_block_bins'}, ...
    'KERNEL_2D');
if ~isa(grid, 'INV.Grid') || grid.dim ~= 2 || ~strcmp(grid.discrete, 'log')
    error('sootMosaic:KERNEL_2D:Grid', 'Require a log grid with [da dm] or [rho dm].');
end
if ~iscell(observations) || isempty(observations) || ~iscell(configs) || ...
        ~iscell(impactors) || numel(configs) ~= numel(observations) || ...
        numel(impactors) ~= numel(observations)
    error('sootMosaic:KERNEL_2D:Steps', 'Require matching observation, configuration and impactor cells.');
end
n = numel(observations);
if ~isstruct(draw) || ~(isscalar(draw) || numel(draw) == n)
    error('sootMosaic:KERNEL_2D:Draw', ...
        'Require one kernel draw or one draw for each observation.');
end
groups = opts.row_groups;
if isempty(groups), groups = cell(n, 1); end
if ~iscell(groups) || numel(groups) ~= n
    error('sootMosaic:KERNEL_2D:Options', ...
        'row_groups needs one entry for each observation.');
end
% Resolving every draw first, since some fields must be common
settings = cell(n, 2);
for j = 1:n
    one = draw(1);
    if ~isscalar(draw), one = draw(j); end
    [settings{j, 1}, settings{j, 2}] = kernel_settings(configs{j}, one, 'KERNEL_2D');
end
for field = {'charge_model', 'charge_e', 'diffusing_1'}
    for j = 2:n
        if ~isequal(settings{j, 2}.(field{1}), settings{1, 2}.(field{1}))
            error('sootMosaic:KERNEL_2D:Draw', ...
                'The draw field %s must be common to all observations.', field{1});
        end
    end
end
blocks = cell(n, 1);
details = cell(n, 1);
rows = zeros(n, 2);
direct = strcmp(opts.coordinates, 'rho_dm');
[dm, ~, map] = unique(grid.elements(:, 2)*1e-9);
width = grid.dr();
last = 0;
for j = 1:n
    c = settings{j, 1};
    d = settings{j, 2};
    [voltage, h, volume, timing, plan] = kernel_rows(observations{j}, c, d, ...
        'KERNEL_2D', opts.row_block_bins);
    require_recorded(c, {'scan.aac_setpoint_nm', 'scan.aac_temperature_deg_c', ...
        'scan.aac_pressure_kpa'}, 'KERNEL_2D');
    setpoint = c.si.scan.aac_setpoint_nm;
    if ~isscalar(setpoint) || ~isfinite(setpoint) || setpoint <= 0
        error('sootMosaic:KERNEL_2D:Setpoint', 'Require a recorded AAC diameter setpoint.');
    end
    % Comparing the recorded setpoint with the speed when a speed is recorded
    if ~isempty(configs{j}.si.scan.aac_speed_rad_s)
        INV.AAC_SETPOINT(configs{j}, sprintf('step %d', j));
    end
    s = c.si.scan;
    if direct
        rho = grid.elements(:, 1);
        da = da_from_rho(rho, dm(map), s.aac_temperature_deg_c, ...
            s.aac_pressure_kpa, c);
        if any(~isfinite(da))
            error('sootMosaic:KERNEL_2D:DensityRange', ...
                'A grid cell has no aerodynamic diameter at its density.');
        end
    else
        da = grid.elements(:, 1)*1e-9;
        rho = INV.RHO_EFF(da, dm(map), s.aac_temperature_deg_c, ...
            s.aac_pressure_kpa, c);
    end
    [mu, ~, cc, params] = INV.GAS(s.aac_temperature_deg_c, ...
        s.aac_pressure_kpa, da, c);
    tau = params.constants.rho_aero_ref_kg_m3*da.^2.*cc/(18*mu);
    [aac, aac_info] = INV.TFER_AAC(tau, setpoint, dm(map), c, ...
        sprintf('step %d', j), d.aac_sizing_scale_1, d.aac_width_scale_1, ...
        d.aac_sheath_scale_1, d.aac_transmission_scale_1);
    % Mapping the aerodynamic coordinate to the impactor gas state
    da_impactor = aerodynamic_diameter(dm(map), rho, ...
        s.dma_temperature_deg_c, s.dma_pressure_kpa, c);
    imp = kernel_impactor(dm(map), da_impactor, c, impactors{j}, 'KERNEL_2D');
    weights = (aac.*imp.*width).';
    [blocks{j}, component] = kernel_product(plan, voltage, volume, groups{j}, ...
        d.amplitude_scale_1, @(v) kernel_dma(dm, v, c, d, 'KERNEL_2D'), ...
        @(k) k(:, map).*weights);
    rows(j, :) = [last+1, last+size(blocks{j}, 1)];
    last = rows(j, 2);
    details{j} = struct('dma', component, 'aac', aac_info, 'timing', timing, ...
        'operator_1', h, 'sample_volume_cm3', volume, 'impactor_1', imp, ...
        'draw', d);
end
a = vertcat(blocks{:});
unit = 'cm^-3 per log10(da) per log10(dm)';
if direct, unit = 'cm^-3 per log10(rho) per log10(dm)'; end
info = struct('row_bounds', rows, 'steps', {details}, 'draw', draw, ...
    'coordinates', opts.coordinates, 'distribution_unit', unit);
end
