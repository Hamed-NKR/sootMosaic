function r = MASS_UNCERTAINTY(r, options)
% "MASS_UNCERTAINTY" reports conditional laws without selecting a result.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     r: Mass, sensitivities and regression covariance results, or empty...
%         ...to validate the options
%     options: Optional named probability laws and correlation model
% Outputs:
%     r: Every conditional total, its mean shift and its uncertainty
% ----------------------------------------------------------------------- %
% JCGM 100 (2008), 4.3.7 and 5.2, gives rectangular variance and covariance.
% JCGM 101 (2008), sections 6 and 7, requires an assigned joint input law.

allowed = {'FitCovariance', 'FormScale', 'TailScale', 'PartCorrelation', ...
    'FormDistribution', 'TailDistribution', 'CorrelationModel', ...
    'NumberStandardUncertainty', 'FormShiftUgM3', 'TailShiftUgM3', ...
    'resolution', 'covariance_cm6', 'InputForm', 'Lognormal'};
if ~isstruct(options) || ~isscalar(options) || ...
        any(~ismember(fieldnames(options), allowed))
    error('sootMosaic:MASS:Options', 'Unknown mass uncertainty option.');
end
if isfield(options, 'FitCovariance')
    INV.MASS_FIT([], [], {}, {}, options.FitCovariance);
end
for name = {'FormShiftUgM3', 'TailShiftUgM3'}
    if ~isfield(options, name{1}), continue; end
    value = options.(name{1});
    if ~isnumeric(value) || ~isreal(value) || ~isvector(value) || ...
            any(isinf(value)) || (strcmp(name{1}, 'FormShiftUgM3') && ~isscalar(value))
        error('sootMosaic:MASS:Options', ...
            'Supply signed finite mass comparisons or NaN.');
    end
end
laws = {'rectangular', 'two_point', 'interval_uniform'};
models = {'independent', 'form_tail_shared', 'form_tail_opposed'};
scales = [NaN NaN];
index = 0;
for term = {'Form', 'Tail'}
    index = index+1;
    name = term{1};
    if isfield(options, [name 'Scale'])
        scale = options.([name 'Scale']);
        if ~isnumeric(scale) || ~isreal(scale) || ~isscalar(scale) || ...
                (~isnan(scale) && (~isfinite(scale) || scale < 0))
            error('sootMosaic:MASS:Options', 'Invalid uncertainty scale.');
        end
        scales(index) = scale;
    end
    if isfield(options, [name 'Distribution'])
        distribution(0, options.([name 'Distribution']));
        if isfield(options, [name 'Scale'])
            error('sootMosaic:MASS:Options', 'Supply a law or a scale for each term.');
        end
    end
end
correlation = NaN(4);
if isfield(options, 'PartCorrelation')
    correlation = options.PartCorrelation;
    if ~isnumeric(correlation) || ~isreal(correlation) || ...
            ~isequal(size(correlation), [4 4]) || ...
            any(~isfinite(correlation(:))) || ...
            any(abs(diag(correlation)-1) > 1e-12) || ...
            norm(correlation-correlation', 'fro') > 1e-12 || ...
            min(eig((correlation+correlation')/2)) < -1e-12
        error('sootMosaic:MASS:Options', 'PartCorrelation must be a correlation matrix.');
    end
end
if isfield(options, 'CorrelationModel')
    if isfield(options, 'PartCorrelation')
        error('sootMosaic:MASS:Options', 'Supply a correlation model or matrix.');
    end
    form = ''; tail = '';
    if isfield(options, 'FormDistribution'), form = options.FormDistribution; end
    if isfield(options, 'TailDistribution'), tail = options.TailDistribution; end
    correlation_matrix(options.CorrelationModel, form, tail);
end
un = NaN;
if isfield(options, 'NumberStandardUncertainty')
    un = options.NumberStandardUncertainty;
end
if ~isnumeric(un) || ~isreal(un) || ~isscalar(un) || ...
        (~isnan(un) && (~isfinite(un) || un < 0))
    error('sootMosaic:MASS:Options', ...
        'NumberStandardUncertainty must be nonnegative or NaN.');
end
if isempty(r), return; end
r.part_correlation = correlation;
r.u_form_ugm3 = abs(r.form_shift_ugm3)*scales(1);
r.u_tail_ugm3 = NaN;
if ~isempty(r.tail_shift_ugm3) && all(isfinite(r.tail_shift_ugm3))
    r.u_tail_ugm3 = max(abs(r.tail_shift_ugm3))*scales(2);
end
fits = [r.u_fit_independent_ugm3, r.u_fit_sweep_ugm3, ...
    r.u_fit_day_ugm3, r.u_fit_supplied_ugm3];
fit_names = {'independent', 'sweep', 'day', 'supplied'};
r.u_number_ugm3 = un;
r.number_assumption = 'Number and relation uncertainty are independent';
cases = struct([]);
for f = 1:numel(fits)
    for a = 1:numel(laws)
        [sf, uf] = distribution(r.form_shift_ugm3, laws{a});
        for b = 1:numel(laws)
            [st, ut] = distribution(r.tail_shift_ugm3, laws{b});
            parts = [fits(f), uf, r.u_calibration_ugm3, ut];
            for c = 1:numel(models)
                correlation = correlation_matrix(models{c}, laws{a}, laws{b});
                one = struct('fit', fit_names{f}, 'form_law', laws{a}, ...
                    'tail_law', laws{b}, 'correlation_model', models{c}, ...
                    'part_correlation', correlation, ...
                    'mean_shift_ugm3', sf+st, ...
                    'mass_ugm3', r.mass_ugm3+sf+st, ...
                    'parts_ugm3', parts, 'u_number_ugm3', un, ...
                    'u_total_ugm3', NaN, ...
                    'u_possible_range_ugm3', [NaN NaN], ...
                    'conditional_1', true);
                if all(isfinite([parts, un]))
                    one.u_total_ugm3 = sqrt(max(parts*correlation*parts', 0)+un^2);
                    one.u_possible_range_ugm3 = ...
                        hypot([max(0, 2*max(parts)-sum(parts)), sum(parts)], un);
                end
                cases = [cases; one]; %#ok<AGROW>
            end
        end
    end
end
r.combination_options = cases;
r.reported_mass_ugm3 = r.mass_ugm3;
r.mean_shift_ugm3 = 0;
r.distribution_source = 'JCGM 100 4.3.7, JCGM 101 sections 6 and 7';
r.correlation_source = 'JCGM 100 5.2.2, equation 13';
for term = {'Form', 'Tail'}
    name = term{1};
    key = [name 'Distribution'];
    if ~isfield(options, key), continue; end
    if isfield(options, [name 'Scale'])
        error('sootMosaic:MASS:Options', 'Supply a law or a scale for each term.');
    end
    [shift, sd] = distribution(r.([lower(name) '_shift_ugm3']), options.(key));
    r.(['u_' lower(name) '_ugm3']) = sd;
    r.mean_shift_ugm3 = r.mean_shift_ugm3+shift;
end
r.reported_mass_ugm3 = r.mass_ugm3+r.mean_shift_ugm3;
if isfield(options, 'CorrelationModel')
    if isfield(options, 'PartCorrelation')
        error('sootMosaic:MASS:Options', 'Supply a correlation model or matrix.');
    end
    form = ''; tail = '';
    if isfield(options, 'FormDistribution'), form = options.FormDistribution; end
    if isfield(options, 'TailDistribution'), tail = options.TailDistribution; end
    r.part_correlation = correlation_matrix(options.CorrelationModel, form, tail);
end
parts = [r.u_fit_ugm3, r.u_form_ugm3, r.u_calibration_ugm3, r.u_tail_ugm3];
r.terms_included = {'fit', 'form', 'calibration', 'tail', 'number'};
r.terms_included = r.terms_included(isfinite([parts, un]));
r.uncertainty_complete_1 = all(isfinite([parts, un])) && ...
    all(isfinite(r.part_correlation(:)));
r.u_total_ugm3 = NaN;
if r.uncertainty_complete_1
    r.u_total_ugm3 = sqrt(max(parts*r.part_correlation*parts', 0)+un^2);
end
end

function [shift, sd] = distribution(changes, law)
% "distribution" computes moments of explicitly assumed discrepancy laws.
if ~any(strcmp(law, {'rectangular', 'two_point', 'interval_uniform'}))
    error('sootMosaic:MASS:Options', 'Unknown discrepancy probability law.');
end
shift = NaN; sd = NaN;
if isempty(changes) || any(~isfinite(changes)), return; end
d = max(abs(changes));
switch law
    case 'rectangular'
        shift = 0; sd = d/sqrt(3);
    case 'two_point'
        shift = 0; sd = d;
    case 'interval_uniform'
        lo = min([0, changes(:)']); hi = max([0, changes(:)']);
        shift = (hi+lo)/2; sd = (hi-lo)/sqrt(12);
end
end

function c = correlation_matrix(name, form, tail)
% "correlation_matrix" supplies named positive semidefinite joint cases.
switch name
    case 'independent'
        c = eye(4);
    case {'form_tail_shared', 'form_tail_opposed'}
        if isempty(form) || isempty(tail)
            error('sootMosaic:MASS:Options', 'Shared cases need both named laws.');
        end
        rho = 1;
        if xor(strcmp(form, 'two_point'), strcmp(tail, 'two_point'))
            rho = sqrt(3)/2;
        end
        if strcmp(name, 'form_tail_opposed'), rho = -rho; end
        c = eye(4); c(2, 4) = rho; c(4, 2) = rho;
    otherwise
        error('sootMosaic:MASS:Options', 'Unknown correlation model.');
end
end
