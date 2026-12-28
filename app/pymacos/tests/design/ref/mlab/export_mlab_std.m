function export_mlab_std(outdir)
%EXPORT_MLAB_STD  Known answers for pymacos/design/mlab.py's mstd: in what order do MATLAB's std, var and rms add?
%
%   export_mlab_std(OUTDIR) writes OUTDIR/mlab_std.mat (format v7):
%     C      a cell, one struct a vector length n (2 to 140, then to 20,000): .n, .x (n x 1, numbers spread over
%            six decades and both signs), .std_col = std(x), .std_row = std(x.'), .var_col = var(x),
%            .std1_col = std(x, 1), .rms_col = rms(x), .formula = sqrt(sum(abs(x - mean(x)).^2)/(n - 1)) as MATLAB
%            evaluates it, .formula_var (the same without the root)
%     M      a cell of matrices (276 x 7, 1184 x 5, 7 x 100, 60 x 60, 3 x 2500): .A, .std1 = std(A, 0, 1),
%            .std2 = std(A, 0, 2), .var1 = var(A, 0, 1), .var2 = var(A, 0, 2)
%     info   .version, .threads (maxNumCompThreads), .blas
%   No engine.  The numbers come from rng(2468), so a second run gives the same file.
    rng(2468);
    ns = [2:140, 150:10:400, 276 277 280 287 288 289 511 512 513 560 561 1000 1001 1023 1024 1025 1184 1185 ...
          1321 2047 2048 2049 4096 5000 8192 10000 20000];
    C = cell(1, numel(ns));
    nf = 0;  nv = 0;
    for i = 1:numel(ns)
        n = ns(i);
        x = (rand(n,1) - 0.3) .* 10.^(randi([-3 3], n, 1));
        S = struct();
        S.n = n;  S.x = x;
        S.std_col = std(x);
        S.std_row = std(x.');
        S.var_col = var(x);
        S.std1_col = std(x, 1);
        S.rms_col = rms(x);
        S.formula_var = sum(abs(x - mean(x)).^2) / (n - 1);
        S.formula = sqrt(S.formula_var);
        nf = nf + isequal(S.formula, S.std_col);
        nv = nv + isequal(S.formula_var, S.var_col);
        C{i} = S;
    end
    sz = [276 7; 1184 5; 7 100; 60 60; 3 2500];
    M = cell(1, size(sz, 1));
    for i = 1:size(sz, 1)
        A = (rand(sz(i,1), sz(i,2)) - 0.4) .* 10.^(randi([-2 2], sz(i,1), sz(i,2)));
        M{i} = struct('A', A, 'std1', std(A, 0, 1), 'std2', std(A, 0, 2), 'var1', var(A, 0, 1), 'var2', var(A, 0, 2));
    end
    info = struct('version', version, 'threads', maxNumCompThreads, 'blas', version('-blas'));
    save(fullfile(outdir, 'mlab_std.mat'), 'C', 'M', 'info', '-v7');
    fprintf('export_mlab_std: %d vectors, %d matrices\n', numel(C), numel(M));
    fprintf('std(x) equals MATLAB''s own sqrt(sum(abs(x-mean(x)).^2)/(n-1)): %d of %d\n', nf, numel(C));
    fprintf('var(x) equals the same without the root: %d of %d\n', nv, numel(C));
end
