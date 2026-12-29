function n = strip_paths_in_mat(file, root)
%STRIP_PATHS_IN_MAT  In a .mat file a template saved, reduce every text that starts with ROOT to its file name.
%
%   n = strip_paths_in_mat(FILE, ROOT)
%
%   A template that saves its outputs stores the full path of the decks it wrote (a spec's rx_path, an output
%   struct's rx_* fields).  Recorded in a scratch folder, those paths name that folder.  This rewrites FILE
%   (format v7) with each such text reduced to the file's name and extension, changes nothing else, prints
%   each change, and returns how many it made.  It stops with an error if any text that holds ROOT is left.
    S = load(file);
    [S2, n] = walk_(S, root, 0, 'file');
    save(file, '-struct', 'S2', '-v7');
    C = load(file);
    assert(isequaln(C, S2), 'strip_paths_in_mat: the file read back differs from what was written');
    left = count_(C, root);
    assert(left == 0, 'strip_paths_in_mat: %d texts still hold the root', left);
    fprintf('strip_paths_in_mat: %s, %d texts reduced\n', file, n);
end

function [v, n] = walk_(v, root, n, where)
    if ischar(v)
        if size(v, 1) <= 1 && startsWith(v, root)
            [~, nm, ex] = fileparts(v);
            fprintf('  %s: -> %s%s\n', where, nm, ex);
            v = [nm ex];  n = n + 1;
        end
    elseif isstring(v)
        for k = 1:numel(v)
            if startsWith(v(k), root)
                [~, nm, ex] = fileparts(char(v(k)));
                fprintf('  %s: -> %s%s\n', where, nm, ex);
                v(k) = string([nm ex]);  n = n + 1;
            end
        end
    elseif isstruct(v)
        f = fieldnames(v);
        for k = 1:numel(v)
            for j = 1:numel(f)
                [v(k).(f{j}), n] = walk_(v(k).(f{j}), root, n, [where '.' f{j}]);
            end
        end
    elseif iscell(v)
        for k = 1:numel(v)
            [v{k}, n] = walk_(v{k}, root, n, sprintf('%s{%d}', where, k));
        end
    end
end

function c = count_(v, root)
    c = 0;
    if ischar(v)
        c = double(contains(reshape(v.', 1, []), root));
    elseif isstring(v)
        c = nnz(contains(v, root));
    elseif isstruct(v)
        f = fieldnames(v);
        for k = 1:numel(v), for j = 1:numel(f), c = c + count_(v(k).(f{j}), root); end, end
    elseif iscell(v)
        for k = 1:numel(v), c = c + count_(v{k}, root); end
    end
end
