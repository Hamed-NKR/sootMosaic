function labels = calibration_labels(cfg, caller, file, resolution)
% "calibration_labels" names the calibration factor of a run for its products.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     cfg: Resolved +INV configuration
%     caller: Driver name for error identifiers
%     file: Optional procedure file of the run. With the factor switched on...
%         ...the file itself must name its curve, a curve inherited through...
%         ...extends does not count, and a single uncertainty in place of...
%         ...the five parts of santovac_dos gives a warning
%     resolution: Optional pair [AAC, DMA] of a driver that writes the five...
%         ...parts, any positive values
% ----------------------------------------------------------------------- %
%
% Outputs:
%     labels: Structure with curve (none when the factor is switched off),...
%         ...enabled and uncertainty_mode, which is five_parts for the...
%         ...parts of santovac_dos, single_value for the one number of...
%         ...calibration.k_dm.uncertainty, data_file for a calibration data...
%         ...file and none without an uncertainty
% ----------------------------------------------------------------------- %

if nargin < 3, file = ''; end
if nargin < 4, resolution = []; end
if ~isempty(file) && cfg.calibration.k_dm.enabled && ~names_curve(file)
    [~, name, ext] = fileparts(file);
    error(['sootMosaic:' caller ':CalibrationCurve'], ['The calibration ' ...
        'factor is switched on and %s names no curve. Set ' ...
        'calibration.k_dm.curve in this file to santovac_dos or peg_200, ' ...
        'or calibration.k_dm.enabled to false. A curve inherited through ' ...
        'extends does not count.'], [name ext]);
end
% A data file is named and not read here. Otherwise one diameter gives the...
    % ...description of the factor
k = cfg.calibration.k_dm;
if k.enabled && ~isempty(k.data_file)
    factor = struct('curve', k.curve, 'enabled', true, ...
        'uncertainty_source', 'data_file');
else
    [~, ~, ~, ~, factor] = INV.CALIB_K(100e-9, cfg, resolution);
end
switch factor.uncertainty_source
    case 'curve_parts'
        mode = 'five_parts';
    case {'none', 'disabled'}
        mode = 'none';
    case 'config'
        mode = 'single_value';
    otherwise
        mode = 'data_file';
end
labels = struct('curve', factor.curve, 'enabled', factor.enabled, ...
    'uncertainty_mode', mode);
if ~isempty(file) && strcmp(labels.curve, 'santovac_dos') && ...
        strcmp(mode, 'single_value')
    warning(['sootMosaic:' caller ':SingleCalibrationUncertainty'], ...
        ['calibration.k_dm.uncertainty is %g. This one number, shared by ' ...
        'every density, takes the place of the five parts of the ' ...
        'uncertainty of santovac_dos, and every product says single_value.'], ...
        cfg.calibration.k_dm.uncertainty);
end
end

function yes = names_curve(file)
% "names_curve" looks for calibration.k_dm.curve in one file, unresolved.
text = fileread(file);
if ~isempty(text) && text(1) == char(65279), text(1) = []; end % Byte order mark
value = jsondecode(text);
for name = {'calibration', 'k_dm', 'curve'}
    yes = isstruct(value) && isscalar(value) && isfield(value, name{1});
    if ~yes, return; end
    value = value.(name{1});
end
yes = ~isempty(value);
end
