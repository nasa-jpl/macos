function export_mlab_prod(outdir)
%EXPORT_MLAB_PROD  In what order does MATLAB's matrix product add, shape by shape?
%
%   export_mlab_prod(OUTDIR) writes OUTDIR/mlab_prod.mat (v7), rng(13579).  P is a cell of structs, one a shape
%   (m x k) * (k x n):  .m .k .n .K (the number of cases) .A (m x k x K) .B (k x n x K) .C (m x n x K), with
%   C(:,:,i) = A(:,:,i) * B(:,:,i).  The shapes: a row of 3 (2, 4) times k x n (n = 1 ... 5,000); m x k times a
%   column (k = 2, 3, 4, 9; m = 2 ... 20,000); 3 x k times a column (k to 1,184) and times k x 3 (k to 276); 3 x 3
%   times 3 x n; small squares; m x m times a column (m = 10 ... 50); a row of k times a column of k (k to 276);
%   3 x k times k x 3 to k = 1,184.
%   Nrm is a cell: .k .X (k x K) .norm (1 x K, norm of each column) .vecnorm = vecnorm(X) .dot = dot(X, Y) with .Y
%   info   .version .threads .blas
%   No engine.
    rng(13579);
    P = {};
    % a row of 3 (and of 2, 4) times k x n
    for n = [1:20, 50, 300],  P{end+1} = mk_(1, 3, n, 20);  end %#ok<*AGROW>
    for n = [500 1184 5000],  P{end+1} = mk_(1, 3, n, 2);  end
    for n = [2 3 8 13 14 15 16 17 50],  P{end+1} = mk_(1, 2, n, 20);  P{end+1} = mk_(1, 4, n, 20);  end
    % m x k times a column
    for k = [2 3 4 9]
        for m = [2:20, 32, 50],  P{end+1} = mk_(m, k, 1, 10);  end
        P{end+1} = mk_(300, k, 1, 3);  P{end+1} = mk_(1184, k, 1, 2);
    end
    P{end+1} = mk_(5000, 3, 1, 1);  P{end+1} = mk_(5000, 4, 1, 1);  P{end+1} = mk_(5000, 9, 1, 1);
    % 3 x k times a column and times k x 3 (the sums over rays of a plane fit)
    for k = [5:20, 32, 50],  P{end+1} = mk_(3, k, 1, 10);  end
    for k = [100, 200, 300, 500, 1000, 1100, 1184],  P{end+1} = mk_(3, k, 1, 3);  end
    for k = [2:20, 32, 50],  P{end+1} = mk_(3, k, 3, 10);  end
    for k = [100, 150, 200, 250, 256, 257, 260, 276],  P{end+1} = mk_(3, k, 3, 3);  end
    % small squares and their neighbours
    for n = [1:10, 16, 50],  P{end+1} = mk_(3, 3, n, 20);  end
    P{end+1} = mk_(2, 2, 2, 100);  P{end+1} = mk_(2, 2, 1, 100);  P{end+1} = mk_(2, 3, 3, 50);  P{end+1} = mk_(3, 2, 2, 50);
    P{end+1} = mk_(4, 4, 4, 50);  P{end+1} = mk_(4, 4, 1, 50);  P{end+1} = mk_(2, 3, 1, 100);
    for m = [10 12 13 14 15 16 17 20 50],  P{end+1} = mk_(m, m, 1, 10);  end
    % a row times a column
    for k = 1:8,  P{end+1} = mk_(1, k, 1, 60);  end
    for k = [9:20, 32, 64, 100, 276],  P{end+1} = mk_(1, k, 1, 12);  end
    Nrm = {};
    for k = [2:12, 16, 32, 64, 100, 276]
        K = 12;
        X = randn(k, K) .* 10.^randi([-2 2], k, K);  Y = randn(k, K) .* 10.^randi([-2 2], k, K);
        nn = zeros(1, K);
        for i = 1:K, nn(i) = norm(X(:, i)); end
        Nrm{end+1} = struct('k', k, 'X', X, 'Y', Y, 'norm', nn, 'vecnorm', vecnorm(X), 'dot', dot(X, Y), ...
                            'rss', sqrt(sum(X.^2, 1)));
    end
    % added after the first rules were found (kept last, so that the numbers above do not change):
    % a row times a column of 21 to 60 terms, and 3 x k times k x 3 above one block of 256
    for k = [21:52, 55, 60],  P{end+1} = mk_(1, k, 1, 12);  end
    for k = [300, 513, 600, 1184],  P{end+1} = mk_(3, k, 3, 2);  end
    % the columns from which a matrix times a column is split among the threads (1,024 on 16 threads)
    P{end+1} = mk_(3, 1023, 1, 2);  P{end+1} = mk_(3, 1024, 1, 2);  P{end+1} = mk_(2, 1024, 1, 2);
    info = struct('version', version, 'threads', maxNumCompThreads, 'blas', version('-blas'));
    save(fullfile(outdir, 'mlab_prod.mat'), 'P', 'Nrm', 'info', '-v7');
    fprintf('export_mlab_prod: %d shapes, %d norm sets\n', numel(P), numel(Nrm));
end

function s = mk_(m, k, n, K)
    A = randn(m, k, K) .* 10.^randi([-2 2], m, k, K);
    B = randn(k, n, K) .* 10.^randi([-2 2], k, n, K);
    C = zeros(m, n, K);
    for i = 1:K
        C(:, :, i) = A(:, :, i) * B(:, :, i);
    end
    s = struct('m', m, 'k', k, 'n', n, 'K', K, 'A', A, 'B', B, 'C', C);
end
