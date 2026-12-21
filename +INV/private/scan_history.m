function [out, share] = scan_history(action, varargin)
% "scan_history" holds the voltage command of one scan and its column transit.
% ----------------------------------------------------------------------- %
% Inputs:
%     action: build, transit, window, voltage, average, cells, uncovered,...
%         ...tube_delay, area or area_profile
%     build: reader fields of one scan, the number of counting bins, the...
%         ...bin time (s) and the caller name. The fields are scan_mode,...
%         ...history_source, count_duration_s, ramp_start_s,...
%         ...ramp_duration_s, low_hold_s, high_hold_s (s), voltage_low_v...
%         ...and voltage_high_v (V)
%     transit: geometry with dma_inner_radius_m, dma_outer_radius_m and...
%         ...dma_length_m (m), sheath flow and aerosol flow (m3/s) and the...
%         ...caller name
%     window: classifier model (laminar_lag_average, plug_transit_average...
%         ...or static), geometry, sheath, aerosol and excess flow (m3/s)...
%         ...and the caller name. An empty excess flow is a closed sheath...
%         ...loop, excess equal to sheath, so the sample flow equals the...
%         ...aerosol flow
%     voltage: history and times on the clock of the count array (s)
%     average: history, classifier exit times (s) and averaging window (s)
%     cells: history, first covered exit time (s), cell width (s) and...
%         ...optionally the averaging window (s), the first covered exit...
%         ...time when left out
%     uncovered: bin starts and bin ends (s), first covered exit time (s),...
%         ...plug delay (s) and mixing time (s)
%     tube_delay: structure with classifier_tee_m, the tube from the...
%         ...classifier outlet to the tee where the make-up flow joins, at...
%         ...the classifier aerosol flow, tee_counter_m, the tube from the...
%         ...tee to the counter at the counter inlet flow, bore_m, the bore...
%         ...of both, aerosol_m3_s and counter_m3_s, and the caller name
%     area: classifier model, geometry, sheath, aerosol and excess flow...
%         ...(m3/s) as for window, the ramp time constant (s) and the caller...
%         ...name
%     area_profile: classifier model, geometry, sheath, aerosol and...
%         ...excess flow (m3/s), history, exit times of the source cells (s),...
%         ...their averaged voltages (V) and the caller name
% Outputs:
%     out: build returns the checked history. transit returns...
%         ...column_transit_s, column_volume_m3 and flow_m3_s. window...
%         ...returns column_transit_s, the covered history in the column,...
%         ...window_s, the averaging window, and lag_factor_1, the...
%         ...path-average approximation to the slow-ramp centroid-lag...
%         ...coefficient. voltage returns the commanded...
%         ...voltage (V), NaN outside the count array. average returns the...
%         ...voltage averaged over the window that ends at each exit time...
%         ...(V), NaN where the window starts before the count array or ends...
%         ...after it. cells returns edges_s and voltage_v, exit-time cells...
%         ...from the first covered exit time to the end of the array with...
%         ...the averaged voltage at each cell center. uncovered returns the...
%         ...share of the response of each bin that left the classifier...
%         ...before the first covered exit time. tube_delay returns...
%         ...tube_transit_s, the plug transit of both tube parts at their...
%         ...flows, counter_transit_s, that of the whole tube at the counter...
%         ...inlet flow, which the recorded delay holds, and extra_s, the...
%         ...delay that the recorded delay leaves out (s). area returns...
%         ...area_factor_1, the time area of the up-scan transfer function...
%         ...in the ramp interior over that of the fixed-voltage one, one...
%         ...under plug_transit_average and static, NaN for a ramp too fast...
%         ...for the wall path to reach the outlet. area_profile returns...
%         ...factor_1, the area factor of each source cell over the...
%         ...recorded command by the mobility it classifies, and gap_1,...
%         ...the absolute difference between the outlet-averaged edge-path...
%         ...area ratio at the end of the first transition window and the...
%         ...interior factor, or zero when that comparison is skipped
%     share: average only, the share of each window that lies before the...
%         ...count array, where no voltage is recorded
% ----------------------------------------------------------------------- %
% Method: The classified mobility follows the field averaged over the...
%     ...preceding transit, Wang and Flagan (1990, Eqs. 19-20, p. 233)....
%     ...Their trajectory result holds for any time-varying field (Eqs....
%     ...9-11), so the hold/ramp/hold integral here is Eq. 20 evaluated...
%     ...for the recorded command. Eqs. 19-20 assume plug flow, a particle...
%     ...residence time equal to the mean fluid residence time and only the...
%     ...particles entering at one time reaching the slot at the exit time...
%     ...(p. 234). Under plug flow the window is the column transit. Under...
%     ...the annular Poiseuille profile (Mamakos et al. 2008, Eqs. 10a,...
%     ...11a-11b) the lag is approximated by a share c of the transit, the...
%     ...mean over the transmitted paths of the time-weighted axial velocity...
%     ...along each path, and a plug average over the window 2 c t_f gives...
%     ...that lag to first order in t_f over the ramp time constant. It agrees with the constant term of the scanning offset...
%     ...of Collins et al. (2004, Eq. 7, Table 3) and with the up-scan...
%     ...median of Mamakos et al. (2008, Fig. 5). Clock of the count...
%     ...array, a low-voltage hold from time zero, an exponential ramp and...
%     ...a high-voltage hold to the end of the array, with the scan...
%     ...parameters of the 3082 manual (2016, Appendix C, Table C-2, and...
%     ...Eqs. B-8 and B-9). The transit time is the annulus volume over the...
%     ...sheath plus aerosol flow, SMPS software manual (2019, version 11,...
%     ...p. 4-8). Limits are described in config/main_inv/DEFAULTS.md,...
%     ...section 5.
% Area: Under the laminar profile the up scan also changes the time area...
%     ...of the transfer function, the concentration effect of Collins et...
%     ...al. (2004, Eq. 9, Table 3). The factor follows from the two paths...
%     ...that start at the edges of the aerosol inlet, in the ramp interior...
%     ...and, at the ends of the ramp, over the recorded command,...
%     ...DEFAULTS.md section 5. Plug flow leaves the area unchanged (Wang...
%     ...and Flagan 1990, Eq. 24, p. 234).

share = [];
switch action
    case 'build'
        out = build(varargin{:});
    case 'transit'
        out = transit(varargin{:});
    case 'window'
        out = window(varargin{:});
    case 'voltage'
        out = commanded(varargin{:});
    case 'average'
        [out, share] = average(varargin{:});
    case 'cells'
        out = cells(varargin{:});
    case 'uncovered'
        out = uncovered(varargin{:});
    case 'tube_delay'
        out = tube_delay(varargin{:});
    case 'area'
        out = area_factor(varargin{:});
    case 'area_profile'
        out = area_profile(varargin{:});
    otherwise
        error('sootMosaic:scan_history:Action', 'Unknown history action.');
end
end

function h = build(scan, bins, bin_time_s, caller)
% Checked voltage command of one scan from the fields of its record
if ~isfield(scan, 'scan_mode') || ~ischar(scan.scan_mode) || ...
        ~strcmp(scan.scan_mode, 'wide_range')
    error(['sootMosaic:' caller ':ScanMode'], ...
        'Require a record of the wide-range scan mode.');
end
names = {'count_duration_s', 'ramp_start_s', 'ramp_duration_s', ...
    'low_hold_s', 'high_hold_s', 'voltage_low_v', 'voltage_high_v'};
h = struct('scan_mode', scan.scan_mode, 'history_source', '');
if isfield(scan, 'history_source'), h.history_source = scan.history_source; end
for k = 1:numel(names)
    if ~isfield(scan, names{k}) || ~isnumeric(scan.(names{k})) || ...
            ~isscalar(scan.(names{k})) || ~isfinite(scan.(names{k}))
        error(['sootMosaic:' caller ':History'], ...
            'Require the recorded %s of the scan.', names{k});
    end
    h.(names{k}) = double(scan.(names{k}));
end
if h.voltage_low_v <= 0 || h.voltage_high_v <= h.voltage_low_v
    error(['sootMosaic:' caller ':VoltageRange'], ...
        'High voltage must exceed a positive low voltage.');
end
% Time comparisons at the precision of the recorded times (s)
tol = 1e-9*max(1, h.count_duration_s);
if h.low_hold_s < 0 || h.high_hold_s < 0 || h.ramp_duration_s <= 0 || ...
        abs(h.ramp_start_s-h.low_hold_s) > tol || ...
        abs(h.low_hold_s+h.ramp_duration_s+h.high_hold_s- ...
        h.count_duration_s) > tol
    error(['sootMosaic:' caller ':History'], ...
        'The holds and the ramp must fill the count array.');
end
if abs(bins*bin_time_s-h.count_duration_s) > tol
    error(['sootMosaic:' caller ':History'], ...
        'The counting bins must span the recorded count duration.');
end
end

function out = transit(geometry, sheath_m3_s, aerosol_m3_s, caller)
% Mean residence time of the gas in the classifying column (s)
values = [geometry.dma_inner_radius_m, geometry.dma_outer_radius_m, ...
    geometry.dma_length_m, sheath_m3_s, aerosol_m3_s];
if numel(values) ~= 5 || any(~isfinite(values) | values <= 0) || ...
        values(2) <= values(1)
    error(['sootMosaic:' caller ':Transit'], ...
        'The column transit needs the DMA geometry and both flows.');
end
volume = pi*(values(2)^2-values(1)^2)*values(3);
flow = sheath_m3_s+aerosol_m3_s;
out = struct('column_transit_s', volume/flow, 'column_volume_m3', volume, ...
    'flow_m3_s', flow);
end

function out = window(model, geometry, sheath_m3_s, aerosol_m3_s, ...
        excess_m3_s, caller)
% Column transit and the window of the transit average under one...
    % ...classifier model (s). The covered history stays the column transit,...
    % ...a margin of (1 - 2c) t_f beyond the laminar window, DEFAULTS.md...
    % ...section 5
out = struct('column_transit_s', 0, 'window_s', 0, 'lag_factor_1', 0);
switch model
    case 'static'
        return
    case 'plug_transit_average'
        c = 1/2;
    case 'laminar_lag_average'
        % Sample flow leaving the column, sheath plus aerosol less excess
        sample_m3_s = aerosol_m3_s;
        if ~isempty(excess_m3_s)
            sample_m3_s = sheath_m3_s+aerosol_m3_s-excess_m3_s;
        end
        c = laminar_factor(geometry, sheath_m3_s, aerosol_m3_s, ...
            sample_m3_s, caller);
    otherwise
        error(['sootMosaic:' caller ':TransitModel'], ...
            'Unknown classifier model.');
end
made = transit(geometry, sheath_m3_s, aerosol_m3_s, caller);
out = struct('column_transit_s', made.column_transit_s, ...
    'window_s', 2*c*made.column_transit_s, 'lag_factor_1', c);
end

function c = laminar_factor(geometry, sheath_m3_s, aerosol_m3_s, ...
        sample_m3_s, caller)
% Path-average approximation to the slow-ramp centroid-lag coefficient...
    % ...of the classified particles, a share of the transit time (-)....
    % ...omega = (r/r2)^2 and F is the flow fraction counted from the outer...
    % ...wall. At a fixed voltage omega falls linearly in time, so a path...
    % ...from F_i to F_o takes t_f (omega_i - omega_o)/((1 - g)(F_o - F_i))...
    % ...with g = (r1/r2)^2. Its lag weights each time x along the path by...
    % ...the axial velocity, integral of u (1 - x) over integral of u. c is...
    % ...the mean over F_i uniform in the aerosol band and F_o uniform in...
    % ...the sample band, by Gauss-Legendre rules of 16 and 24 points....
    % ...Plug flow gives one half
flows = [sheath_m3_s, aerosol_m3_s, sample_m3_s];
if any(~isfinite(flows) | flows <= 0) || sample_m3_s >= sheath_m3_s+aerosol_m3_s
    error(['sootMosaic:' caller ':Transit'], ['The laminar lag needs ' ...
        'positive flows and a sample flow below the column flow.']);
end
g = (geometry.dma_inner_radius_m/geometry.dma_outer_radius_m)^2;
lg = log(g);
% Axial velocity in omega up to a constant and its integral
speed = @(w) 1-w-(1-g)*log(w)/lg;
part = @(w) w-w.^2/2-(1-g)/lg*(w.*log(w)-w);
total = part(1)-part(g);
fraction = @(w) (part(1)-part(w))/total;
total_flow = sheath_m3_s+aerosol_m3_s;
[x, wx] = gauss_rule(16);
[t, wt] = gauss_rule(24);
[f_in, f_out] = ndgrid(x*aerosol_m3_s/total_flow, ...
    1-sample_m3_s/total_flow+x*sample_m3_s/total_flow);
weights = wx*wx';
% Radial positions of the flow fractions, F falls monotonically in omega
w_in = position(f_in(:));
w_out = position(f_out(:));
u = speed(w_in+(w_out-w_in).*t(:)');
lag = (u*(wt.*(1-t)))./(u*wt);
duration = (w_in-w_out)./((1-g)*(f_out(:)-f_in(:)));
c = sum(weights(:).*lag.*duration);

    function w = position(f)
        % Bisection of omega in [g, 1] for each flow fraction
        low = g*ones(size(f));
        high = ones(size(f));
        for step = 1:60
            mid = (low+high)/2;
            inner = fraction(mid) > f;
            low(inner) = mid(inner);
            high(~inner) = mid(~inner);
        end
        w = (low+high)/2;
    end
end

function [x, w] = gauss_rule(n)
% Gauss-Legendre nodes and weights on [0, 1] (Golub and Welsch 1969)
k = 1:n-1;
b = k./sqrt(4*k.^2-1);
[v, d] = eig(diag(b, 1)+diag(b, -1));
[x, order] = sort(diag(d));
w = v(1, order)'.^2;
x = (x+1)/2;
end

function v = commanded(h, t)
% Commanded voltage at times on the clock of the count array (V)
tau = h.ramp_duration_s/log(h.voltage_high_v/h.voltage_low_v);
v = h.voltage_low_v*exp(min(h.ramp_duration_s, ...
    max(0, t-h.ramp_start_s))/tau);
tol = 1e-9*max(1, h.count_duration_s);
v(t < -tol | t > h.count_duration_s+tol) = NaN;
end

function [v, share] = average(h, exit_s, window_s)
% Voltage averaged over the window that ends at each exit time (V). A...
    % ...window that starts before the count array has no recorded voltage...
    % ...for that part, so its average is not formed
tol = 1e-9*max(1, h.count_duration_s);
if window_s <= 0
    v = commanded(h, exit_s);
    share = double(exit_s < -tol);
    return
end
low = h.voltage_low_v;
high = h.voltage_high_v;
ramp_end = h.ramp_start_s+h.ramp_duration_s;
tau = h.ramp_duration_s/log(high/low);
first = exit_s-window_s;
share = min(1, max(0, -first)/window_s);
share(first >= -tol) = 0;
a = max(first, 0);
b = max(exit_s, a);
% Low hold, ramp and high hold parts of the window from a to b
part_low = max(0, min(b, h.ramp_start_s)-min(a, h.ramp_start_s));
ra = min(max(a, h.ramp_start_s), ramp_end);
rb = min(max(b, h.ramp_start_s), ramp_end);
part_ramp = low*tau*exp((ra-h.ramp_start_s)/tau).*expm1((rb-ra)/tau);
part_high = max(0, max(b, ramp_end)-max(a, ramp_end));
v = (low*part_low+part_ramp+high*part_high)/window_s;
v(share > 0 | exit_s > h.count_duration_s+tol) = NaN;
end

function out = cells(h, first_s, width_s, window_s)
% Exit-time cells from the first covered exit time to the end of the array
if nargin < 4, window_s = first_s; end
last = h.count_duration_s;
first = max(0, first_s);
if first >= last
    error('sootMosaic:scan_history:Transit', ...
        'The transit time exceeds the count duration.');
end
if window_s > first+1e-9*max(1, last)
    error('sootMosaic:scan_history:Transit', ...
        'The averaging window exceeds the covered history.');
end
ramp_end = h.ramp_start_s+h.ramp_duration_s;
% Cell edges on the bin clock, with one edge at every boundary between...
    % ...the integration branches of the averaged voltage
count = ceil(last/width_s);
edges = [(0:count)*last/count, h.ramp_start_s, ramp_end, ...
    h.ramp_start_s+window_s, ramp_end+window_s, first];
tol = 1e-9*max(1, last);
edges = sort(edges(edges >= first-tol & edges <= last+tol));
edges = edges([true, diff(edges) > tol]);
edges(1) = first;
edges(end) = last;
edges = edges(:);
centers = (edges(1:end-1)+edges(2:end))/2;
out = struct('edges_s', edges, 'voltage_v', average(h, centers, window_s));
end

function u = uncovered(start_s, end_s, first_exit_s, plug_s, mixing_s)
% Share of the response of each bin that left the classifier before the...
    % ...first covered exit time. The response is a plug delay followed by...
    % ...first-order mixing, Chen et al. (2024, Eq. 2)
xa = start_s-plug_s-first_exit_s;
xb = end_s-plug_s-first_exit_s;
before = max(0, min(xb, 0)-xa);
after = zeros(size(xa));
if mixing_s > 0
    from = max(xa, 0);
    to = max(xb, 0);
    after = mixing_s*(exp(-from/mixing_s)-exp(-to/mixing_s));
end
u = (before+after)./(end_s-start_s);
end

function out = tube_delay(t, caller)
% Plug transit of the tube from the classifier to the counter, split at...
    % ...the tee where the make-up flow joins, against its transit at the...
    % ...counter flow alone, which the recorded delay holds (s). The mean...
    % ...residence time of a tube part is its volume over its flow for any...
    % ...steady velocity profile
parts = {t.classifier_tee_m, t.tee_counter_m, t.bore_m, t.aerosol_m3_s, ...
    t.counter_m3_s};
real_scalar = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
valid = all(cellfun(real_scalar, parts));
% Each scalar is converted alone, so that an integer class does not turn...
%     ...the others into integers when they are joined
if valid, parts = cellfun(@double, parts, 'UniformOutput', false); end
if valid, values = [parts{:}]; end
if ~valid || any(values(1:2) < 0) || any(values(3:5) <= 0)
    error(['sootMosaic:' caller ':SplitDelay'], ['The split-flow delay ' ...
        'needs nonnegative tube lengths, a positive bore and both flows.']);
end
[tee_m, counter_m, bore_m, aerosol, counter] = deal(parts{:});
area = pi*bore_m^2/4;
out = struct('tube_transit_s', area*(tee_m/aerosol+counter_m/counter), ...
    'counter_transit_s', area*(tee_m+counter_m)/counter, ...
    'extra_s', area*tee_m*(1/aerosol-1/counter));
end

function out = area_factor(model, geometry, sheath_m3_s, aerosol_m3_s, ...
        excess_m3_s, tau_s, caller)
% Time area of the up-scan transfer function in the interior of an...
    % ...exponential ramp over that of the fixed-voltage one (-)....
    % ...Nondiffusing particles in the annular Poiseuille profile (Mamakos...
    % ...et al. 2008, Eqs. 4a-4b, 10a, 11a-11b). With s = (t_e - t)/tau a...
    % ...path from omega_i at the inlet to omega_o at the outlet follows...
    % ...omega = omega_o + P (1 - exp(-s)), P proportional to the exit...
    % ...voltage, and the axial equation gives t_f/tau = integral of u...
    % ...over s from 0 to -ln(1 - (omega_i - omega_o)/P), u the axial...
    % ...velocity over its mean. P is found by bisection for the two paths...
    % ...that start at the outer wall and at the inner edge of the aerosol...
    % ...inlet. Flux is conserved from inlet to outlet, so at outlet flow...
    % ...fraction F_o the time area is tau ln(P_wall/P_edge), against tau...
    % ...ln(F_o/(F_o - F_a)) at fixed voltage, both averaged over the sample...
    % ...band by a Gauss-Legendre rule of 24 points. The unchanged area...
    % ...in the calculations of Dubey and Dhaniyala (2011, Fig. 4b) is...
    % ...an applicability assumption for the diffusing kernel
out = struct('area_factor_1', 1);
if ~any(strcmp(model, {'laminar_lag_average', 'plug_transit_average', ...
        'static'}))
    error(['sootMosaic:' caller ':TransitModel'], 'Unknown classifier model.');
end
if ~isnumeric(tau_s) || ~isscalar(tau_s) || ~isfinite(tau_s) || tau_s <= 0
    error(['sootMosaic:' caller ':ScanArea'], ...
        'The area factor needs a positive ramp time constant.');
end
if ~strcmp(model, 'laminar_lag_average'), return; end
sample_m3_s = aerosol_m3_s;
if ~isempty(excess_m3_s), sample_m3_s = sheath_m3_s+aerosol_m3_s-excess_m3_s; end
flows = [sheath_m3_s, aerosol_m3_s, sample_m3_s];
if any(~isfinite(flows) | flows <= 0) || sample_m3_s >= sheath_m3_s+aerosol_m3_s
    error(['sootMosaic:' caller ':Transit'], ['The laminar area needs ' ...
        'positive flows and a sample flow below the column flow.']);
end
made = transit(geometry, sheath_m3_s, aerosol_m3_s, caller);
a = made.column_transit_s/tau_s;
g = (geometry.dma_inner_radius_m/geometry.dma_outer_radius_m)^2;
lg = log(g);
% Axial velocity over its mean and the flow fraction from the outer wall
part = @(w) w-w.^2/2-(1-g)/lg*(w.*log(w)-w);
total = part(1)-part(g);
speed = @(w) (1-w-(1-g)*log(min(1, max(g, w)))/lg)*(1-g)/total;
fraction = @(w) (part(1)-part(w))/total;
column = sheath_m3_s+aerosol_m3_s;
inlet = aerosol_m3_s/column;
[x, wx] = gauss_rule(24);
f_out = 1-sample_m3_s/column+x*sample_m3_s/column;
w_out = flow_position([f_out; inlet], fraction, g);
edge = w_out(end);
w_out = w_out(1:end-1);
% Rows are the wall path and the inner-edge path, columns the outlet nodes
w_in = [ones(1, numel(x)); edge*ones(1, numel(x))];
w_o = [w_out'; w_out'];
span = w_in-w_o;
[s, ws] = gauss_rule(48);
low = span*(1+1e-9);
% Beyond about t_f/tau = 2.5 a particle from the outer wall cannot reach...
    % ...the outlet and the interior area is not defined by these paths
if any(axial(low) <= a, 'all')
    out.area_factor_1 = NaN;
    return
end
% Twice the slow-ramp value (1 - g)(F_o - F_i)/a as the first upper bracket
high = 2*max(span, (1-g)*([f_out'; f_out']-[0; inlet])/a);
for step = 1:60
    short = axial(high) > a;
    if ~any(short, 'all'), break; end
    high(short) = 2*high(short);
end
for step = 1:80
    mid = sqrt(low.*high);
    far = axial(mid) > a;
    low(far) = mid(far);
    high(~far) = mid(~far);
end
p = sqrt(low.*high);
out.area_factor_1 = (wx'*log(p(1, :)./p(2, :))')/ ...
    (wx'*log(f_out./(f_out-inlet)));

    function d = axial(p)
        % Axial travel over the mean velocity times tau, per path, with the...
            % ...axial profile of Mamakos et al. (2008, Eqs. 10a, 11a-11b)
        e = -log(1-span./p);
        d = zeros(size(p));
        for k = 1:numel(s)
            d = d+ws(k)*speed(w_o+p.*(1-exp(-e*s(k))));
        end
        d = d.*e;
    end
end

function w = flow_position(f, fraction, g)
% Bisection of omega in [g, 1] for each flow fraction, F falls with...
    % ...omega, flow fraction of the annular Poiseuille profile (Mamakos et...
    % ...al. 2008, Eqs. 10a, 11a-11b)
low = g*ones(size(f));
high = ones(size(f));
for step = 1:60
    mid = (low+high)/2;
    inner = fraction(mid) > f;
    low(inner) = mid(inner);
    high(~inner) = mid(~inner);
end
w = (low+high)/2;
w(f <= 0) = 1;
end

function out = area_profile(model, geometry, sheath_m3_s, aerosol_m3_s, ...
        excess_m3_s, h, exit_s, voltage_v, caller)
% Area factor of each source cell over the recorded command (-), by the...
    % ...mobility the cell classifies. A path from omega_i at the inlet to...
    % ...omega_o at the outlet that leaves at t_e follows omega(t) =...
    % ...omega_o + A (Y(t_e) - Y(t)), Y the time integral of the command and...
    % ...A = k Z, and the time integral of u from its entry to t_e equals...
    % ...t_f, u the axial velocity over its mean (Wang and Flagan 1990,...
    % ...Eqs. 9-11 and Mamakos et al. 2008, Eqs. 10a, 11a-11b). A is found by...
    % ...bisection for the path from the outer wall and the path from the...
    % ...inner edge of the aerosol inlet at 41 exit times over two transits...
    % ...after each end of the ramp. Before the ramp and in the high hold...
    % ...the static values hold, between the windows the paths scale with...
    % ...the ramp. Flux is conserved from inlet to outlet, so at outlet...
    % ...fraction F_o a mobility A leaves between the exit times where the...
    % ...edge path and the wall path need A. The kernel cell at the averaged...
    % ...voltage V transmits the box (1 - g)(F_o - F_i)/(V t_f). The factor...
    % ...of a mobility is the ratio of the two transmission times summed...
    % ...over the sample band, both over the exit times the cells cover, and...
    % ...each cell takes the factor of the mobility at the middle of its...
    % ...box. Inside the ramp it is the interior factor of area_factor and...
    % ...in a hold past its transient one. gap_1 is the absolute...
    % ...difference between the outlet-averaged edge-path area ratio at the...
    % ...end of the first transition window and the interior factor, or zero...
    % ...when that comparison is skipped
exit_s = exit_s(:);
voltage_v = voltage_v(:);
out = struct('factor_1', ones(size(exit_s)), 'gap_1', 0);
if ~strcmp(model, 'laminar_lag_average'), return; end
low_v = h.voltage_low_v;
high_v = h.voltage_high_v;
start = h.ramp_start_s;
finish = start+h.ramp_duration_s;
tau = h.ramp_duration_s/log(high_v/low_v);
interior = area_factor(model, geometry, sheath_m3_s, aerosol_m3_s, ...
    excess_m3_s, tau, caller);
interior = interior.area_factor_1;
if ~isfinite(interior)
    out.factor_1(:) = NaN;
    return
end
sample_m3_s = aerosol_m3_s;
if ~isempty(excess_m3_s), sample_m3_s = sheath_m3_s+aerosol_m3_s-excess_m3_s; end
made = transit(geometry, sheath_m3_s, aerosol_m3_s, caller);
tf = made.column_transit_s;
span = 2*tf;
g = (geometry.dma_inner_radius_m/geometry.dma_outer_radius_m)^2;
lg = log(g);
part = @(w) w-w.^2/2-(1-g)/lg*(w.*log(w)-w);
total = part(1)-part(g);
speed = @(w) (1-w-(1-g)*log(min(1, max(g, w)))/lg)*(1-g)/total;
fraction = @(w) (part(1)-part(w))/total;
column = sheath_m3_s+aerosol_m3_s;
inlet = aerosol_m3_s/column;
[x, wx] = gauss_rule(24);
f_out = 1-sample_m3_s/column+x*sample_m3_s/column;
w_out = flow_position([f_out; inlet], fraction, g);
edge = w_out(end);
w_out = w_out(1:end-1);
% Box of the static transfer function in A for each outlet node and edge
reach = (1-g)*[f_out(:)'; f_out(:)'-inlet]/tf;
y_start = low_v*start;
y_finish = y_start+low_v*tau*expm1(h.ramp_duration_s/tau);
field = @(t) low_v*min(t, start)+low_v*tau*expm1((min(max(t, start), ...
    finish)-start)/tau)+high_v*max(0, t-finish);
% Edge paths at 41 exit times over two transits after each end of the ramp
first = linspace(start, min(start+span, finish), 41);
second = linspace(finish, finish+span, 41);
nodes = unique([first, second]);
paths = edge_paths(nodes);
% log A of the wall (1) and edge (2) paths at exit times t, by outlet...
    % ...node. The trajectory equations follow Wang and Flagan (1990, Eqs....
    % ...9-11), with the axial profile of Mamakos et al. (2008, Eqs. 10a,...
    % ...11a-11b)
    function v = log_paths(t)
        t = t(:);
        v = zeros(numel(t), numel(x), 2);
        for e = 1:2
            low_hold = log(reach(e, :)/low_v);
            high_hold = log(reach(e, :)/high_v);
            p = log(squeeze(paths(:, :, e)));
            v(:, :, e) = interp1(nodes, p, min(max(t, start), ...
                finish+span), 'linear');
            % Between the windows the paths follow the ramp
            mid = t > first(end) & t < finish;
            if any(mid)
                at = find(nodes == first(end), 1);
                v(mid, :, e) = p(at, :)-(t(mid)-first(end))/tau;
            end
            v(t < start, :, e) = repmat(low_hold, nnz(t < start), 1);
            v(t > finish+span, :, e) = repmat(high_hold, nnz(t > finish+span), 1);
        end
    end
% Interior check, the computed paths at the end of the first window...
    % ...against the interior factor
out.gap_1 = 0;
if first(end) < finish
    at = find(nodes == first(end), 1);
    local = sum(log(paths(at, :, 1)./paths(at, :, 2)).*wx')/ ...
        (wx'*log(f_out./(f_out-inlet)));
    out.gap_1 = abs(local-interior);
end
% Transmission times of each mobility on a dense exit-time grid over the...
    % ...cells, exact and in the kernel cells
lo = min(exit_s);
hi = max(exit_s);
dense = linspace(lo, hi, max(2, ceil((hi-lo)/0.02)+1))';
exact = log_paths(dense);
averaged = interp1(exit_s, voltage_v, dense, 'linear', 'extrap');
kernel = log(reshape(reach', 1, numel(x), 2)./averaged);
% Mobility of each cell at the middle of its box, and a grid over them
middle = (1-g)*(1-sample_m3_s/(2*column)-inlet/2)/tf;
cell_a = log(middle./voltage_v);
grid_a = linspace(min(cell_a)-0.5, max(cell_a)+0.5, 1201)';
true_time = transmission(exact, grid_a);
kernel_time = transmission(kernel, grid_a);
ratio = true_time./max(kernel_time, realmin);
ratio(kernel_time <= 0) = 1;
out.factor_1 = interp1(grid_a, ratio, cell_a, 'linear');

    function time = transmission(v, a)
        % Exit time over which each log mobility a lies between the edge...
            % ...path (2) and the wall path (1), summed over the sample band....
            % ...The trajectory equations follow Wang and Flagan (1990, Eqs....
            % ...9-11), with the axial profile of Mamakos et al. (2008, Eqs....
            % ...10a, 11a-11b)
        time = zeros(size(a));
        for node = 1:numel(x)
            wall = v(:, node, 1);
            inner = v(:, node, 2);
            % Both fall with exit time on the up scan, kept monotone
            [wall_u, iw] = unique(wall, 'stable');
            [inner_u, ii] = unique(inner, 'stable');
            leave = interp1(wall_u, dense(iw), a, 'linear', NaN);
            enter = interp1(inner_u, dense(ii), a, 'linear', NaN);
            leave(a > max(wall)) = dense(1);
            leave(a < min(wall)) = dense(end);
            enter(a > max(inner)) = dense(1);
            enter(a < min(inner)) = dense(end);
            time = time+wx(node)*max(0, leave-enter);
        end
    end

    function a = edge_paths(times)
        % A of the wall path and the edge path at each exit time and...
            % ...outlet node. The trajectory equations follow Wang and Flagan...
            % ...(1990, Eqs. 9-11), with the axial profile of Mamakos et al....
            % ...(2008, Eqs. 10a, 11a-11b)
        [s, ws] = gauss_rule(32);
        nt = numel(times);
        te = repmat(times(:), 1, numel(x), 2);
        wo = repmat(w_out(:)', nt, 1, 2);
        wi = cat(3, ones(nt, numel(x)), edge*ones(nt, numel(x)));
        dw = wi-wo;
        box = cat(3, repmat(reach(1, :), nt, 1), repmat(reach(2, :), nt, 1));
        lo_a = log(box/high_v);
        hi_a = log(box/low_v);
        ye = field(te);
        for step = 1:60
            mid = (lo_a+hi_a)/2;
            % A path of too small a mobility needs more than the column
            long = axial(exp(mid)) > tf;
            lo_a(long) = mid(long);
            hi_a(~long) = mid(~long);
        end
        a = exp((lo_a+hi_a)/2);

        function d = axial(kz)
            % Time integral of the axial velocity over its mean from entry...
                % ...to exit, split at the ends of the ramp, with the axial...
                % ...profile of Mamakos et al. (2008, Eqs. 10a, 11a-11b)
            entry = field_time(ye-dw./kz);
            d = zeros(size(kz));
            cuts = [-inf, start; start, finish; finish, inf];
            for c = 1:3
                from = max(entry, cuts(c, 1));
                width = max(0, min(te, cuts(c, 2))-from);
                for node = 1:numel(s)
                    d = d+ws(node)*width.*speed(wo+kz.*(ye- ...
                        field(from+width*s(node))));
                end
            end
        end
    end

    function t = field_time(y)
        % Time at which the field integral reaches y (s), inverse of the...
            % ...time integral of the command (Wang and Flagan 1990, Eqs....
            % ...9-11)
        t = y/low_v;
        on = y > y_start & y <= y_finish;
        t(on) = start+tau*log1p((y(on)-y_start)/(low_v*tau));
        above = y > y_finish;
        t(above) = finish+(y(above)-y_finish)/high_v;
    end
end
