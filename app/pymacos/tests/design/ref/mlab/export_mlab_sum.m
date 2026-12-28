function export_mlab_sum(outdir)
%EXPORT_MLAB_SUM  Known answers for pymacos/design/mlab.py's msum, mmean, msum_dim: in what order does MATLAB's sum add?
%
%   export_mlab_sum(OUTDIR) writes OUTDIR/mlab_sum.mat (format v7): 
%     C      a cell, one struct a vector length n (1 to 140, then to 20,000): .n, .x (n x 1, numbers spread over
%            six decades and both signs), .sum_col = sum(x), .sum_row = sum(x.'), .mean_col = mean(x),
%            .sumsq = sum(x.^2), .rms = sqrt(mean(x.^2)), .var1 = var(x, 1), .cumsum_end (the last of cumsum(x))
%     M      a cell of matrices (100 x 7, 7 x 100, 60 x 60, 37 x 53): .A, .sum1 = sum(A, 1), .sum2 = sum(A, 2),
%            .mean1, .mean2, .sumall = sum(A(:)), .sumall2 = sum(A, 'all'), .meanall = mean(A(:)),
%            .mask = A > 0, .sum_mask = sum(A(mask)), .mean_mask = mean(A(mask))
%     info   .version, .threads (maxNumCompThreads), .blas
%   No engine.  The numbers come from rng(12345), so a second run gives the same file.
    rng(12345);
    ns = [1:140, 150:10:400, 511 512 513 1000 1001 1023 1024 1025 1321 2047 2048 2049 4096 5000 8192 10000 20000];
    C = cell(1, numel(ns));
    for i = 1:numel(ns)
        n = ns(i);
        x = (rand(n,1) - 0.3) .* 10.^(randi([-3 3], n, 1));
        S = struct();
        S.n = n;  S.x = x;
        S.sum_col = sum(x);
        S.sum_row = sum(x.');
        S.mean_col = mean(x);
        S.sumsq = sum(x.^2);
        S.rms = sqrt(mean(x.^2));
        S.var1 = var(x, 1);
        c = cumsum(x);  S.cumsum_end = c(end);
        C{i} = S;
    end
    sz = [100 7; 7 100; 60 60; 37 53];
    M = cell(1, size(sz, 1));
    for i = 1:size(sz, 1)
        A = (rand(sz(i,1), sz(i,2)) - 0.4) .* 10.^(randi([-2 2], sz(i,1), sz(i,2)));
        m = A > 0;
        M{i} = struct('A', A, 'sum1', sum(A, 1), 'sum2', sum(A, 2), 'mean1', mean(A, 1), 'mean2', mean(A, 2), ...
                      'sumall', sum(A(:)), 'sumall2', sum(A, 'all'), 'meanall', mean(A(:)), ...
                      'mask', m, 'sum_mask', sum(A(m)), 'mean_mask', mean(A(m)));
    end
    info = struct('version', version, 'threads', maxNumCompThreads, 'blas', version('-blas'));
    save(fullfile(outdir, 'mlab_sum.mat'), 'C', 'M', 'info', '-v7');
    fprintf('export_mlab_sum: %d vectors, %d matrices\n', numel(C), numel(M));
end
