function export_mlab_powarr(outdir)
%EXPORT_MLAB_POWARR  Whole powers of an ARRAY base (asked for by the review of the power sweep, 2026-12-27).
%   The record behind pydesign's power (mlab_edge.mat) took x(i).^y(i) one element at a time, with whole exponents
%   -6 ... 6 and 10.  The library also writes rho.^4, rho.^6, rho.^8 on whole arrays.  This record asks two things:
%   is the array form the same number as the one-element form, and what are the whole exponents 7, 8, 9, 11, 12, 16.
%
%   export_mlab_powarr(OUTDIR) writes OUTDIR/mlab_powarr.mat (v7), rng(86420):
%     x  (N x 1)  bases: 4000 positive over six decades, 2000 in [0, 2], 1000 negative, and 0, -0, 1, 2, 0.5
%     n  (1 x K)  whole exponents -8 ... -1, 1 ... 12, 16
%     A  (N x K)  x.^n(k), the whole array at once (array base, scalar exponent)
%     S  (N x K)  x(i).^n(k), one element at a time
%     Y  (N x K)  x.^(n(k)*ones(N,1)) (array base, array exponent)
%     P  (N x K)  x(i)^n(k), the matrix power of a scalar
%     X2 (40 x 50), A2 (40 x 50 x K) = X2.^n(k): a matrix base
%     sm a cell, lengths 1 ... 17: .x, .p3 = x.^3, .p4 = x.^4, .p6 = x.^6, .p8 = x.^8 (short arrays)
%   and prints how many elements of A, Y, P differ from S.
    rng(86420);
    x = [10.^(6*rand(4000,1) - 3); 2*rand(2000,1); -10.^(4*rand(1000,1) - 2); 0; -0; 1; 2; 0.5];
    n = [-8:-1, 1:12, 16];
    N = numel(x);  K = numel(n);
    A = zeros(N, K);  S = A;  Y = A;  P = A;
    for k = 1:K
        A(:,k) = x.^n(k);
        Y(:,k) = x.^(n(k)*ones(N,1));
        for i = 1:N
            S(i,k) = x(i).^n(k);
            P(i,k) = x(i)^n(k);
        end
    end
    X2 = 10.^(4*rand(40,50) - 2);
    A2 = zeros(40, 50, K);
    for k = 1:K
        A2(:,:,k) = X2.^n(k);
    end
    sm = cell(1, 17);
    for L = 1:17
        c.x = 2*rand(L,1);  c.p3 = c.x.^3;  c.p4 = c.x.^4;  c.p6 = c.x.^6;  c.p8 = c.x.^8;
        sm{L} = c;
    end
    d = @(U, V) sum(~((U(:) == V(:)) | (isnan(U(:)) & isnan(V(:)))));
    fprintf('export_mlab_powarr: N %d, K %d; A~=S %d, Y~=S %d, P~=S %d\n', N, K, d(A, S), d(Y, S), d(P, S));
    for k = 1:K
        fprintf('  n %3d: A~=S %d, Y~=S %d, P~=S %d\n', n(k), d(A(:,k), S(:,k)), d(Y(:,k), S(:,k)), d(P(:,k), S(:,k)));
    end
    save(fullfile(outdir, 'mlab_powarr.mat'), 'x', 'n', 'A', 'S', 'Y', 'P', 'X2', 'A2', 'sm', '-v7');
    fprintf('export_mlab_powarr: wrote %s\n', fullfile(outdir, 'mlab_powarr.mat'));
end
