function key = efficiency_draw_key(draw)
% "efficiency_draw_key" reduces a kernel draw to the fields that set the
% counter efficiency, with omitted fields at their nominal value of one.
% ----------------------------------------------------------------------- %
% Inputs:
%     draw: Scalar kernel draw structure, possibly empty of fields
% Outputs:
%     key: Structure with cpc_diameter_scale_1 and cpc_scale_1 (-)
% Two draws give the same counter efficiency when their keys are equal.

if ~isstruct(draw) || ~isscalar(draw)
    error('sootMosaic:efficiency_draw_key:InvalidDraw', ...
        'The kernel draw must be a scalar structure.');
end
key = struct('cpc_diameter_scale_1', 1, 'cpc_scale_1', 1);
names = fieldnames(key);
for k = 1:numel(names)
    if isfield(draw, names{k}), key.(names{k}) = draw.(names{k}); end
end
end
