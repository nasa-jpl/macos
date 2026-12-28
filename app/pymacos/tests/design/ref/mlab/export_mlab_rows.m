function export_mlab_rows(outdir)
%EXPORT_MLAB_ROWS  Known answers for pymacos/design/mlab.py's msum_dim(A, 2): how does MATLAB add along the ROWS of a
%   wide matrix (sum(A, 2), mean(A, 2))?
%
%   export_mlab_rows(OUTDIR) writes OUTDIR/mlab_rows.mat (v7): M, a cell of structs, one a matrix of m rows and n
%   columns (m = 3, 7; n = 100, 1023, 1024, 1025, 1500, 2047, 2048, 2049, 2500, 4097):
%   .A, .sum2 = sum(A, 2), .mean2 = mean(A, 2), .sum1 = sum(A, 1), and for the first row r = A(1,:):
%   .row_sum = sum(r) (a row VECTOR).  rng(1357).  No engine.
    rng(1357);
    ms = [3 7];
    ns = [100 1023 1024 1025 1500 2047 2048 2049 2500 4097];
    M = {};
    for m = ms
        for n = ns
            A = (rand(m, n) - 0.4) .* 10.^(randi([-3 3], m, n));
            r = A(1, :);
            M{end+1} = struct('A', A, 'sum2', sum(A, 2), 'mean2', mean(A, 2), 'sum1', sum(A, 1), 'row_sum', sum(r)); %#ok<AGROW>
        end
    end
    info = struct('version', version); %#ok<NASGU>
    save(fullfile(outdir, 'mlab_rows.mat'), 'M', 'info', '-v7');
    fprintf('export_mlab_rows: %d matrices\n', numel(M));
end
