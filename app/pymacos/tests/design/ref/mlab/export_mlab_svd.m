function export_mlab_svd(outdir)
%EXPORT_MLAB_SVD  MATLAB's svd and pinv, to compare with LAPACK called from Python.
%
%   export_mlab_svd(OUTDIR) writes OUTDIR/mlab_svd.mat (v7), rng(24680).  V is a cell of structs, one a shape
%   (m x n), K cases each:  .m .n .K .A (m x n x K) .s (min(m,n) x K, s = svd(A)) .Ue .Se .Ve ([U,S,V] =
%   svd(A, 'econ'), S stored as its diagonal) .P (n x m x K, pinv(A)).  The shapes are the library's: 3 x N (the
%   foci of align_focal_plane less their mean, N = 3 ... 25), tall N x 3 and N x 4, a few squares and wide ones.
%   Of the K cases the last quarter have a nearly dependent last column, and for 3 x N every case is centered
%   (each row's mean removed) and the last quarter nearly planar.
%   info   .version .threads .blas .lapack
%   No engine.
    rng(24680);
    sh = [3 3; 3 4; 3 5; 3 9; 3 13; 3 15; 3 25; 4 3; 6 3; 9 3; 12 3; 27 3; 60 3; 276 3; 1184 3; ...
          6 4; 20 4; 276 4; 1184 4; 4 4; 5 5; 6 6; 9 9; 4 6; 5 8; 12 6; 30 5];
    K = 16;
    V = cell(1, size(sh, 1));
    for i = 1:size(sh, 1)
        m = sh(i, 1);  n = sh(i, 2);  r = min(m, n);
        A = zeros(m, n, K);  s = zeros(r, K);  Ue = zeros(m, r, K);  Se = zeros(r, K);  Ve = zeros(n, r, K);
        P = zeros(n, m, K);
        for k = 1:K
            a = randn(m, n) .* 10.^(randi([-3 3], 1, n));
            if m == 3 && n >= 3
                if k > 3*K/4,  a(3, :) = 1e-7 * a(3, :) + 0.3 * a(1, :);  end
                a = a - mean(a, 2);
            elseif k > 3*K/4
                a(:, end) = a(:, 1) + 1e-9 * randn(m, 1);
            end
            A(:, :, k) = a;
            s(:, k) = svd(a);
            [u, S, v] = svd(a, 'econ');
            Ue(:, :, k) = u;  Se(:, k) = diag(S);  Ve(:, :, k) = v;
            P(:, :, k) = pinv(a);
        end
        V{i} = struct('m', m, 'n', n, 'K', K, 'A', A, 's', s, 'Ue', Ue, 'Se', Se, 'Ve', Ve, 'P', P);
    end
    info = struct('version', version, 'threads', maxNumCompThreads, 'blas', version('-blas'), ...
                  'lapack', version('-lapack'));
    save(fullfile(outdir, 'mlab_svd.mat'), 'V', 'info', '-v7');
    fprintf('export_mlab_svd: %d shapes, %d cases each; %s; %s; %d threads\n', numel(V), K, info.blas, ...
            info.lapack, info.threads);
end
