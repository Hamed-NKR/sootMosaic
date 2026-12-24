function [lines, separator] = aac_export_text(file)
% "aac_export_text" decodes export bytes and identifies field boundaries.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     file: Aerodynamic export
% Outputs:
%     lines: Text rows split at CRLF, LF or CR
%     separator: Tab or comma from the SCAN marker
% ----------------------------------------------------------------------- %

fid = fopen(file, 'rb');
if fid < 0
    error('sootMosaic:READ_AAC:ReadFile', 'Aerodynamic export unavailable.');
end
closer = onCleanup(@() fclose(fid));
bytes = fread(fid, Inf, '*uint8')';
encoding = 'UTF-8';
if numel(bytes) >= 3 && isequal(bytes(1:3), uint8([239 187 191]))
    bytes = bytes(4:end);
elseif numel(bytes) >= 2 && isequal(bytes(1:2), uint8([255 254]))
    bytes = bytes(3:end);
    encoding = 'UTF-16LE';
elseif numel(bytes) >= 2 && isequal(bytes(1:2), uint8([254 255]))
    bytes = bytes(3:end);
    encoding = 'UTF-16BE';
end
text = native2unicode(bytes, encoding);
lines = regexp(text, '\r\n|\n|\r', 'split');
separator = char(9);
for k = 1:numel(lines)
    token = regexp(lines{k}, '^\s*SCAN([\t,])', 'tokens', 'once');
    if ~isempty(token)
        separator = token{1};
        return
    end
end
end
