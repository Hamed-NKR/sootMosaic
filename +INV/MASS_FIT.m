function fit = MASS_FIT(x, y, sweep, day, choice)
% "MASS_FIT" fits a line with independent, sweep or day covariance.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     x: Logarithmic size coordinate
%     y: Logarithmic response
%     sweep: Sweep label per point
%     day: Day label per point, or empty
%     choice: Empty, independent, sweep, day or a supplied 2 by 2 covariance
% Outputs:
%     fit: Coefficients, residuals and parameter covariance alternatives
% ----------------------------------------------------------------------- %
% Method: OLS and cluster score covariance with finite sample scaling,...
%     ...Cameron and Miller (2015), section II.
if nargin < 5, choice = ''; end
if isempty(choice), choice = ''; end
if ~isnumeric(x) || ~isreal(x) || ~isnumeric(y) || ~isreal(y)
    error('sootMosaic:MASS:Relation', 'Fit coordinates must be real numeric values.');
end
supplied = NaN(2);
if isnumeric(choice) && ~isempty(choice)
    supplied = choice;
    if ~isreal(supplied) || ~isequal(size(supplied), [2 2]) || ...
            any(~isfinite(supplied(:))) || ...
            norm(supplied-supplied', 'fro') > 1e-12*max(norm(supplied), realmin) || ...
            min(eig((supplied+supplied')/2)) < -1e-12*max(norm(supplied), realmin)
        error('sootMosaic:MASS:Options', 'Invalid supplied fit covariance.');
    end
    choice = 'supplied';
elseif ~any(strcmp(choice, {'', 'independent', 'sweep', 'day'}))
    error('sootMosaic:MASS:Options', 'Unknown fit covariance choice.');
end
x = x(:); y = y(:);
fit = struct('coefficients', NaN(2, 1), 'residual', NaN(size(y)), ...
    'independent', NaN(2), 'sweep', NaN(2), 'day', NaN(2), ...
    'supplied', supplied, 'covariance', NaN(2), ...
    'n_sweeps', 0, 'n_days', 0, 'complete_1', false, ...
    'day_resolved_1', false, 'flags', {{}});
if numel(x) ~= numel(y) || numel(sweep) ~= numel(x) || ...
        (~isempty(day) && numel(day) ~= numel(x))
    error('sootMosaic:MASS:Relation', 'Fit labels must match the points.');
end
if strcmp(choice, 'day') && isempty(day) && ~isempty(x)
    error('sootMosaic:MASS:Relation', 'Day covariance needs a day per point.');
end
if ~isempty(day)
    labels = string(day);
    fit.day_resolved_1 = ~any(ismissing(labels(:)) | ...
        strlength(strtrim(labels(:))) == 0);
    if ~fit.day_resolved_1
        fit.flags = {'record_day_unresolved'};
    end
end
a = [ones(size(x)), x];
if numel(x) < 3 || any(~isfinite(x+y)) || rank(a) < 2, return; end
fit.coefficients = a\y;
fit.residual = y-a*fit.coefficients;
bread = (a'*a)\eye(2);
fit.independent = bread*(fit.residual'*fit.residual/(numel(y)-2));
for name = {'sweep', 'day'}
    if strcmp(name{1}, 'sweep'), labels = sweep; else, labels = day; end
    if isempty(labels), continue; end
    if strcmp(name{1}, 'day') && ~fit.day_resolved_1, continue; end
    labels = cellstr(string(labels));
    groups = unique(labels, 'stable');
    g = numel(groups);
    fit.(['n_' name{1} 's']) = g;
    if g < 2, continue; end
    scores = zeros(2, g);
    for k = 1:g
        held = strcmp(labels, groups{k});
        scores(:, k) = a(held, :)'*fit.residual(held);
    end
    fit.(name{1}) = bread*(scores*scores')*bread* ...
        g/(g-1)*(numel(y)-1)/(numel(y)-2);
end
if ~isempty(choice), fit.covariance = fit.(choice); end
fit.complete_1 = ~strcmp(choice, 'day') || fit.day_resolved_1;
end
