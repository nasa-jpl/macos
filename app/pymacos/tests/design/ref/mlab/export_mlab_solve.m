function export_mlab_solve(outdir)
%EXPORT_MLAB_SOLVE  Known answers for pymacos/design/mlab.py's small linear solves: what does MATLAB's backslash give for
%   a 2 x 2 and a 3 x 3 system, to the last bit?
%
%   export_mlab_solve(OUTDIR) writes OUTDIR/mlab_solve.mat (v7), rng(97531), N = 3000 systems of each kind:
%     A3 (3 x 3 x N), b3 (3 x N), x3 (3 x N) with x3(:,k) = A3(:,:,k) \ b3(:,k): general matrices, entries of both
%         signs over three decades
%     A2, b2, x2: the same for 2 x 2
%     G3, c3, y3: 3 x 3 systems shaped like the Seidel seed's (rows scaled very differently: 1, 1e-2, 1e-4)
%     xr3 = (b3(:,k).' / A3(:,:,k)).'     (a right division, row vector)
%     d3 = det(A3(:,:,k)), i3 = inv(A3(:,:,k)) (3 x 3 x N)
%   No engine.
    rng(97531);
    N = 3000;
    S = struct();
    S.A3 = (rand(3,3,N) - 0.5) .* 10.^(randi([-1 1], 3, 3, N));
    S.b3 = (rand(3,N) - 0.5) .* 10.^(randi([-1 1], 3, N));
    S.A2 = (rand(2,2,N) - 0.5) .* 10.^(randi([-1 1], 2, 2, N));
    S.b2 = (rand(2,N) - 0.5) .* 10.^(randi([-1 1], 2, N));
    S.G3 = (rand(3,3,N) - 0.5) .* repmat([1; 1e-2; 1e-4], 1, 3, N);
    S.c3 = (rand(3,N) - 0.5) .* repmat([1; 1e-2; 1e-4], 1, N);
    S.x3 = zeros(3,N);  S.x2 = zeros(2,N);  S.y3 = zeros(3,N);  S.xr3 = zeros(3,N);
    S.d3 = zeros(1,N);  S.i3 = zeros(3,3,N);
    for k = 1:N
        S.x3(:,k)  = S.A3(:,:,k) \ S.b3(:,k);
        S.x2(:,k)  = S.A2(:,:,k) \ S.b2(:,k);
        S.y3(:,k)  = S.G3(:,:,k) \ S.c3(:,k);
        S.xr3(:,k) = (S.b3(:,k).' / S.A3(:,:,k)).';
        S.d3(k)    = det(S.A3(:,:,k));
        S.i3(:,:,k) = inv(S.A3(:,:,k));
    end
    info = struct('version', version, 'lapack', version('-lapack')); %#ok<NASGU>
    save(fullfile(outdir, 'mlab_solve.mat'), 'S', 'info', '-v7');
    fprintf('export_mlab_solve: %d systems of each kind\n', N);
end
