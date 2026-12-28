function export_mlab_prodt(outdir)
%EXPORT_MLAB_PRODT  Does a transpose written in a product change the order in which MATLAB adds?
%
%   export_mlab_prodt(OUTDIR) writes OUTDIR/mlab_prodt.mat (v7), rng(24680).  T is a cell of structs, one a width k
%   of a 3 x k matrix D, with K cases:  .k .K .D (3 x k x K) .r (1 x k x K, a row) .P (3 x k x K) and
%     .a_inl  (3 x K)      D*r.'                  the transpose written in the product
%     .a_col  (3 x K)      c = r.';  D*c          the same numbers stored as a column first
%     .a_sum  (3 x K)      D*sum(D.*P,1).'        the line of Telescope.align_focal_plane
%     .a_sumc (3 x K)      s = sum(D.*P,1).';  D*s
%     .B_inl  (3 x 3 x K)  D*D.'                  the other line of align_focal_plane
%     .B_st   (3 x 3 x K)  Dt = D.';  D*Dt
%   The widths added later hold .D .B_inl .B_st only.
%   Q is a cell of probes, one a width: .k .r12 .r13 (1 x k): with D all ones but D(1,j) = 2^53, the elements (1,2)
%   and (1,3) of D*D.' less 2^53, for j = 1 ... k.
%   info   .version .threads .blas
%   No engine.
    rng(24680);
    T = {};
    for k = [2:20, 24, 32, 33, 40, 49, 50, 51, 64, 100, 200, 256, 257, 300, 512, 600, 1023, 1024, 1100, 1184]
        K = 10;  if k > 100, K = 3; end
        D = randn(3, k, K) .* 10.^randi([-2 2], 3, k, K);
        r = randn(1, k, K) .* 10.^randi([-2 2], 1, k, K);
        P = randn(3, k, K) .* 10.^randi([-2 2], 3, k, K);
        a_inl = zeros(3, K);  a_col = a_inl;  a_sum = a_inl;  a_sumc = a_inl;
        B_inl = zeros(3, 3, K);  B_st = B_inl;
        for i = 1:K
            Di = D(:, :, i);  ri = r(:, :, i);  Pi = P(:, :, i);
            ci = ri.';
            a_inl(:, i) = Di*ri.';
            a_col(:, i) = Di*ci;
            a_sum(:, i) = Di*sum(Di.*Pi, 1).';
            s = sum(Di.*Pi, 1).';
            a_sumc(:, i) = Di*s;
            Dt = Di.';
            B_inl(:, :, i) = Di*Di.';
            B_st(:, :, i) = Di*Dt;
        end
        T{end+1} = struct('k', k, 'K', K, 'D', D, 'r', r, 'P', P, 'a_inl', a_inl, 'a_col', a_col, ...
                          'a_sum', a_sum, 'a_sumc', a_sumc, 'B_inl', B_inl, 'B_st', B_st); %#ok<AGROW>
    end
    % added after the first rules were found (kept last, so that the numbers above do not change): more widths
    for k = [34:39, 41:48, 129, 255, 258:264, 270, 280, 290, 310, 320, 350, 383, 384, 385, 400, 448:450, 480, ...
             500, 510, 511, 513, 575:577, 767:769, 960, 1000, 1185, 1500, 2000, 2368, 3000, 5000]
        K = 3;
        D = randn(3, k, K) .* 10.^randi([-2 2], 3, k, K);
        B_inl = zeros(3, 3, K);  B_st = B_inl;
        for i = 1:K
            Di = D(:, :, i);  Dt = Di.';
            B_inl(:, :, i) = Di*Di.';
            B_st(:, :, i) = Di*Dt;
        end
        T{end+1} = struct('k', k, 'K', K, 'D', D, 'r', [], 'P', [], 'a_inl', [], 'a_col', [], ...
                          'a_sum', [], 'a_sumc', [], 'B_inl', B_inl, 'B_st', B_st); %#ok<AGROW>
    end
    % probes: D all ones but D(1,j) = 2^53; D*D.' element (1,2) and (1,3) less 2^53 count the ones that were
    % added to the large term before a rounding lost them, so they show where MATLAB cuts the sum
    Q = {};
    for k = [40 100 256 257 258 260 280 300 320 383 384 385 400 450 500 511 512 513 600 768 1000 1184 2000 5000]
        r12 = zeros(1, k);  r13 = r12;
        for j = 1:k
            D = ones(3, k);  D(1, j) = 2^53;
            B = D*D.';
            r12(j) = B(1, 2) - 2^53;  r13(j) = B(1, 3) - 2^53;
        end
        Q{end+1} = struct('k', k, 'r12', r12, 'r13', r13); %#ok<AGROW>
    end
    info = struct('version', version, 'threads', maxNumCompThreads, 'blas', version('-blas'));
    save(fullfile(outdir, 'mlab_prodt.mat'), 'T', 'Q', 'info', '-v7');
    n1 = 0;  n2 = 0;  n3 = 0;
    for j = 1:numel(T)
        if isempty(T{j}.r), n3 = n3 + isequal(T{j}.B_inl, T{j}.B_st);  continue;  end
        n1 = n1 + isequal(T{j}.a_inl, T{j}.a_col);  n2 = n2 + isequal(T{j}.a_sum, T{j}.a_sumc);
        n3 = n3 + isequal(T{j}.B_inl, T{j}.B_st);
    end
    fprintf('export_mlab_prodt: %d widths; D*r.'' equals D*c in %d; D*sum().'' equals D*s in %d; D*D.'' equals D*Dt in %d\n', ...
            numel(T), n1, n2, n3);
end
