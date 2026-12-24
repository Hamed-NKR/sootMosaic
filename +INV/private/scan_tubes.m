function list = scan_tubes(entries, kind, caller)
% "scan_tubes" gives the sample tubes that apply to one kind of scan.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     entries: penetration.tubes of a resolved configuration, a cell or...
%         ...structure array of tubes with id and an optional scan_kind
%     kind: sweep for a scan of a tandem sweep, bracket for a scan with...
%         ...the mobility classifier alone, as the bracket scans before...
%         ...and after a sweep
%     caller: Function name used in the error identifiers
% Outputs:
%     list: Cell array of the tubes without scan_kind or with scan_kind...
%         ...equal to kind, in their order. A list without such a tube and...
%         ...two tubes with one id stop the reading
% ----------------------------------------------------------------------- %
% Method: Sample lines of the campaign, DEFAULTS.md sections 4 and 18. A...
%     ...scan without the aerodynamic classifier does not pass the lines to...
%     ...and from it.

if isstruct(entries), entries = num2cell(entries); end
keep = true(size(entries));
for k = 1:numel(entries)
    tube = entries{k};
    keep(k) = ~isfield(tube, 'scan_kind') || isempty(tube.scan_kind) || ...
        strcmp(tube.scan_kind, kind);
end
list = entries(keep);
if isempty(list)
    error(['sootMosaic:' caller ':Tubes'], ['No sample tube of ' ...
        'penetration.tubes applies to a %s scan.'], kind);
end
ids = tube_ids(list);
[~, first] = unique(ids, 'stable');
if numel(first) < numel(ids)
    repeated = ids(setdiff(1:numel(ids), first));
    error(['sootMosaic:' caller ':Tubes'], ['Two sample tubes of a %s ' ...
        'scan share the id %s.'], kind, repeated{1});
end
end
