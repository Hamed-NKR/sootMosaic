function ids = tube_ids(list)
% "tube_ids" gives the ids of a list of sample tubes as a row of text.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     list: Cell or structure array of sample tubes with id
% Outputs:
%     ids: 1-by-n cell array of the ids, in the order of the list
% ----------------------------------------------------------------------- %

if isstruct(list), list = num2cell(list); end
ids = cellfun(@(tube) char(tube.id), list, 'UniformOutput', false);
ids = reshape(ids, 1, []);
end
