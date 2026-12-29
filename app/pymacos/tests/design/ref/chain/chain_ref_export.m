function chain_ref_export(work, out)
%CHAIN_REF_EXPORT  Re-save the -v7.3 stage products of WORK as plain -v7 files in OUT for the Python tests (no h5py).
%   Run after stages 4 to 7 have ended (make_chain_ref.sh does).  One file per stage: s3_ref.mat (only if s3's .mat is HDF5),
%   s4_ref.mat, s5_ref.mat, s6_ref.mat, s7_ref.mat, plus ref/CONTENTS.txt (every variable: size, class, source).
%   Only numeric, logical, char, cellstr and flattened scalar structs are written: a nested struct S.a.b becomes
%   S_a_b; a numeric cell C{k} becomes C_k; a struct array element k becomes name_k; tables, objects, function
%   handles and other cells are skipped and listed as SKIPPED.  A variable over 1.9 GB is split in column pieces
%   name_p1, name_p2, ... (listed).  Names are made valid and cut to 63 characters.
%   In every text and cell of texts the folder WORK is written as <HERE>, so that the record holds no machine path.
    if ~isfolder(out), mkdir(out); end
    global CHAIN_REF_WORK;  CHAIN_REF_WORK = char(work);   % every text has this folder written as <HERE>
    M = {};                                           % manifest rows {file, var, size, class, source}
    % sources are the scripts' / runners' save lines:
    %   s3_segmentation.m:85            save(..., 'P','S','parent')
    %   s4_jacobians.m:50               save(..., 'ox','oz','og','P','-v7.3')
    %   run_sensitivities.m:669         s4_sens.mat: ox,oz,og,os,cfg  (a duplicate of the above plus os, cfg)
    %   run_met.m:603                   save(art.mat,'-struct','art','-v7.3')  -> e2e_<v>_met.mat
    %   run_compare.m:518               s6_compare.mat, -struct art -v7.3
    %   run_simulator.m:779             s7A_sim.mat / s7B_sim.mat, -struct art -v7.3
    M = export_(M, out, 's3_ref.mat', {fullfile(work, 's3_segmentation.mat')}, {''}, true);
    M = export_(M, out, 's4_ref.mat', {fullfile(work, 's4_jacobians.mat'), fullfile(work, 's4_sens.mat')}, ...
                {'', 'sens_'}, false);
    met = dir(fullfile(work, 'e2e_*_met.mat'));
    M = export_(M, out, 's5_ref.mat', fullfile({met.folder}, {met.name}), repmat({''}, 1, numel(met)), false);
    M = export_(M, out, 's6_ref.mat', {fullfile(work, 's6_compare.mat')}, {''}, false);
    M = export_(M, out, 's7_ref.mat', {fullfile(work, 's7A_sim.mat'), fullfile(work, 's7B_sim.mat'), ...
                fullfile(work, 's7B0_sim.mat')}, {'A_', 'B_', 'B0_'}, false);
    % s7_inputs.mat: written plain -v7 by work/s7_simulate_ref.m (save lines there); copied through, flattened
    M = export_(M, out, 's7_inputs_ref.mat', {fullfile(work, 's7_inputs.mat')}, {''}, false);
    fid = fopen(fullfile(out, 'CONTENTS.txt'), 'w');
    fprintf(fid, '%-12s %-48s %-18s %-10s %s\n', 'file', 'variable', 'size', 'class', 'source (file :: field path)');
    for k = 1:size(M, 1), fprintf(fid, '%-12s %-48s %-18s %-10s %s\n', M{k, :}); end
    fclose(fid);
    fprintf('chain_ref_export: %d rows -> %s\n', size(M, 1), fullfile(out, 'CONTENTS.txt'));
end

function M = export_(M, out, fname, srcs, prefixes, hdf5_only)
    V = struct();  rows = {};
    for i = 1:numel(srcs)
        f = srcs{i};
        if ~isfile(f), fprintf('chain_ref_export: %s absent, skipped\n', f); continue; end
        if hdf5_only
            fh = fopen(f, 'r');  h = fread(fh, 8, 'uint8')';  fclose(fh);
            if ~isequal(h, [137 72 68 70 13 10 26 10])
                fprintf('chain_ref_export: %s is not -v7.3, no s3_ref needed\n', f); return
            end
        end
        L = load(f);  [~, bn, ex] = fileparts(f);  src = [bn ex];
        fn = fieldnames(L);
        for k = 1:numel(fn)
            [V, rows] = flat_(V, rows, [prefixes{i} fn{k}], L.(fn{k}), [src ' :: ' fn{k}]);
        end
        clear L
    end
    if isempty(fieldnames(V)), return; end
    save(fullfile(out, fname), '-struct', 'V', '-v7');
    for k = 1:size(rows, 1), M(end+1, :) = [{fname}, rows(k, :)]; end %#ok<AGROW>
end

function [V, rows] = flat_(V, rows, name, x, src)
    if isstruct(x)
        if isscalar(x)
            fn = fieldnames(x);
            for k = 1:numel(fn), [V, rows] = flat_(V, rows, [name '_' fn{k}], x.(fn{k}), [src '.' fn{k}]); end
        else
            for e = 1:numel(x), [V, rows] = flat_(V, rows, sprintf('%s_%d', name, e), x(e), sprintf('%s(%d)', src, e)); end
        end
    elseif iscell(x)
        if iscellstr(x) %#ok<ISCLSTR>
            [V, rows] = put_(V, rows, name, x, src);
        elseif all(cellfun(@(c) isnumeric(c) || islogical(c) || ischar(c), x(:)))
            for e = 1:numel(x), [V, rows] = put_(V, rows, sprintf('%s_%d', name, e), x{e}, sprintf('%s{%d}', src, e)); end
        else
            rows(end+1, :) = {name, mat2str(size(x)), 'cell', ['SKIPPED (mixed cell) ' src]}; %#ok<AGROW>
        end
    elseif isstring(x)
        if isscalar(x), x = char(x); else, x = cellstr(x); end
        [V, rows] = put_(V, rows, name, x, src);
    elseif isnumeric(x) || islogical(x) || ischar(x)
        [V, rows] = put_(V, rows, name, x, src);
    else
        rows(end+1, :) = {name, mat2str(size(x)), class(x), ['SKIPPED ' src]}; %#ok<AGROW>
    end
end

function [V, rows] = put_(V, rows, name, x, src)
    name = matlab.lang.makeValidName(name);
    if numel(name) > 63, name = [name(1:56) '_' sprintf('%05d', mod(sum(double(name)), 99999))]; end
    w = whos('x');
    if w.bytes > 1.9e9 && ismatrix(x) && size(x, 2) > 1
        np = ceil(w.bytes / 1.9e9);  ed = round(linspace(0, size(x, 2), np + 1));
        for p = 1:np
            [V, rows] = put1_(V, rows, sprintf('%s_p%d', name, p), x(:, ed(p)+1:ed(p+1)), ...
                              sprintf('%s [columns %d:%d]', src, ed(p)+1, ed(p+1)));
        end
    else
        [V, rows] = put1_(V, rows, name, x, src);
    end
end

function [V, rows] = put1_(V, rows, name, x, src)
    global CHAIN_REF_WORK
    if ischar(x) || iscellstr(x), x = strrep(x, CHAIN_REF_WORK, '<HERE>'); end   % no machine path in the record
    V.(name) = x;
    rows(end+1, :) = {name, mat2str(size(x)), class(x), src}; %#ok<AGROW>
end
