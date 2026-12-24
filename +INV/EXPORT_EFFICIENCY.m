function row = EXPORT_EFFICIENCY(row, cfg)
% "EXPORT_EFFICIENCY" enters the chosen counter efficiency of an export mass.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     row: Tandem mass row of MASS. export_variants holds the means of an...
%         ...exported scan per counter efficiency, empty for other scans
%     cfg: Configuration with total_mass.export_efficiency, replaced for...
%         ...the efficiency of CPC_EFF or printed for the channels as...
%         ...exported
% Outputs:
%     row: The row with the means, curve and flag of the choice. A row...
%         ...without the replaced channels keeps the exported ones with the...
%         ...flag efficiency_as_exported. Other rows are returned unchanged
% ----------------------------------------------------------------------- %
% Method: The choice is described in config/main_inv/DEFAULTS.md, section...
%     ...19. It is made on saved rows, so it needs no pass over the counts.

if ~isfield(row, 'export_variants') || isempty(row.export_variants), return; end
choice = 'replaced';
if isfield(cfg, 'total_mass') && isfield(cfg.total_mass, 'export_efficiency')
    choice = char(cfg.total_mass.export_efficiency);
end
if ~any(strcmp(choice, {'replaced', 'printed'}))
    error('sootMosaic:MASS:ExportEfficiency', ...
        'total_mass.export_efficiency must be replaced or printed.');
end
if ~isfield(row.export_variants, choice), choice = 'printed'; end
one = row.export_variants.(choice);
for name = reshape(setdiff(fieldnames(one), {'flag'}), 1, [])
    row.(name{1}) = one.(name{1});
end
row.flags = row.flags(~ismember(row.flags, ...
    {'efficiency_replaced', 'efficiency_as_exported'}));
row.flags = [row.flags, one.flag];
end
