function [alike, nblk, why] = dmgj_same_tail(file_a, file_b, first_a, first_b)
%DMGJ_SAME_TAIL  Do two prescriptions hold the same elements from a given one to their ends?
%   [ALIKE, NBLK, WHY] = DMGJ_SAME_TAIL(FILE_A, FILE_B, FIRST_A, FIRST_B) compares the element
%   blocks of two .in files from element FIRST_A of one and FIRST_B of the other to the last,
%   character for character (an element's own number aside).  Two beams that share optics
%   after a combiner are two prescriptions; this is the check that they share ONE set.
%   NBLK is the number of blocks compared; WHY says where they differ.
a = blocks_(file_a);  b = blocks_(file_b);
a = a(first_a:end);   b = b(first_b:end);
nblk = numel(b);  why = '';
if numel(a) ~= numel(b)
    why = sprintf('%d elements in one file, %d in the other', numel(a), numel(b));
elseif isempty(b)
    why = 'no shared element';
else
    for k = 1:numel(a)
        if ~isequal(a{k}, b{k})
            j = find(~strcmp(a{k}(1:min(end, numel(b{k}))), b{k}(1:min(end, numel(a{k})))), 1);
            if isempty(j), why = sprintf('element %d: a line more in one', k);
            else, why = sprintf('element %d: %s  |  %s', k, strtrim(a{k}{j}), strtrim(b{k}{j})); end
            break
        end
    end
end
alike = isempty(why);
end

function out = blocks_(file)
% a prescription's element blocks, each without its own number's line
rows = regexp(fileread(file), '\r?\n', 'split');
out = {};  cur = [];
for k = 1:numel(rows)
    r = rows{k};
    if ~isempty(regexp(r, '^\s*iElt=\s*\d+\s*$', 'once'))
        if iscell(cur), out{end + 1} = cur; end %#ok<AGROW>
        cur = {};
    elseif ~isempty(regexp(r, '^\s*nOutCord=', 'once'))
        if iscell(cur), out{end + 1} = cur; end %#ok<AGROW>
        cur = [];
    elseif iscell(cur) && ~isempty(strtrim(r))
        cur{end + 1} = r; %#ok<AGROW>
    end
end
if iscell(cur), out{end + 1} = cur; end
end
