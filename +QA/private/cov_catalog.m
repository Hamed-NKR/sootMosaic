function rows = cov_catalog(groups)
% "cov_catalog" lists every row of the validation suite.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     groups: Optional cell vector of group function names, all groups of...
%         ...the suite by default
% Outputs:
%     rows: Struct array of rows built by cov_lib().row. Interval and...
%         ...bound rows hold scenarios with a draw count rule, rule rows...
%         ...compute their own pass flag, pending rows state the inputs...
%         ...and the acceptance rule of a check whose code is not yet built
% ----------------------------------------------------------------------- %
% Method: Row definitions follow config/main_inv/DEFAULTS.md, section 17.
% Reimplementation. Synthetic values only.

% Row groups in the order of the catalog
if nargin < 1
    groups = {'cov_smooth', 'cov_structured', 'cov_kernel_draws', ...
        'cov_predictive', 'cov_rules', 'cov_bounds', 'cov_owed', 'cov_pending'};
end
% Adding the rows of each group. Every group is required, a missing or...
%     ...failing group is an error
rows = [];
for k = 1:numel(groups)
    try
        part = feval(groups{k});
    catch err
        error('sootMosaic:QA:CoverageCatalog', ...
            'Catalog group %s cannot be built (%s).', groups{k}, err.message);
    end
    % Rows of the group as a row vector
    part = part(:)';
    if isempty(rows), rows = part; else, rows = [rows, part]; end %#ok<AGROW>
end
% Every row key must be unique
keys = {rows.key};
if numel(unique(keys)) ~= numel(keys)
    error('sootMosaic:QA:CoverageCatalog', 'Row keys must be unique.');
end
end
