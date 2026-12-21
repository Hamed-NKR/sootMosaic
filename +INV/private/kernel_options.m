function opts = kernel_options(opts, allowed, caller)
% "kernel_options" checks the optional row, block and coordinate settings.
% ----------------------------------------------------------------------- %
% Inputs:
%     opts: Scalar structure with any of row_groups, row_block_bins and...
%         ...coordinates, or empty
%     allowed: Names the calling kernel accepts
%     caller: Kernel name for error identifiers
% Outputs:
%     opts: Structure holding every allowed name, empty where unset
% ----------------------------------------------------------------------- %
% Row groups are index sets of bins, row_block_bins is a positive integer...
%     ...count of bins per streamed block, coordinates is da_dm or rho_dm.
if isempty(opts), opts = struct(); end
if ~isstruct(opts) || ~isscalar(opts) || ...
        any(~ismember(fieldnames(opts), allowed))
    error(['sootMosaic:' caller ':Options'], ...
        'Unknown kernel option. Allowed names are %s.', strjoin(allowed, ', '));
end
defaults = struct('row_groups', [], 'row_block_bins', [], ...
    'coordinates', 'da_dm');
names = fieldnames(defaults);
for k = 1:numel(names)
    if ismember(names{k}, allowed) && ~isfield(opts, names{k})
        opts.(names{k}) = defaults.(names{k});
    end
end
if isfield(opts, 'row_block_bins') && ~isempty(opts.row_block_bins)
    value = opts.row_block_bins;
    if ~isnumeric(value) || ~isreal(value) || ~isscalar(value) || ...
            ~isfinite(value) || value < 1 || value ~= fix(value)
        error(['sootMosaic:' caller ':Options'], ...
            'row_block_bins must be a positive integer.');
    end
end
if isfield(opts, 'coordinates') && ...
        ~any(strcmp(opts.coordinates, {'da_dm', 'rho_dm'}))
    error(['sootMosaic:' caller ':Options'], ...
        'coordinates must be da_dm or rho_dm.');
end
end
