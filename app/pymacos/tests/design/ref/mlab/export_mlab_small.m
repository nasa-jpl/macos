function export_mlab_small(outdir)
%EXPORT_MLAB_SMALL  Known answers for the small-vector arithmetic of pydesign (mlinalg, mlab): in what order does
%   MATLAB form a 3-term product, a norm, a hypot, and what do its degree functions give?
%
%   export_mlab_small(OUTDIR) writes OUTDIR/mlab_small.mat (v7).  N = 3000 random cases, rng(2468):
%     A, B        3 x N, numbers of both signs over four decades
%     dot_tr      A(:,k).'*B(:,k)            (a row times a column)
%     dot_fn      dot(A(:,k), B(:,k))
%     dot_sum     sum(A(:,k).*B(:,k))
%     row_mat     A(:,k).' * B               the first N3 = 300 columns of B only, for k = 1..20: 20 x 300
%     mat_vec     M{k} * B(:,k), M{k} = reshape(A(:, k:k+2), 3, 3), k = 1..N-2: 3 x (N-2)
%     mat_mat     M{k} * M{k+1}, k = 1..200: 3 x 3 x 200
%     nrm         norm(A(:,k))
%     vecn        vecnorm(A)                 (1 x N)
%     vecn2       vecnorm(A, 2, 2)           (3 x 1: across the rows, N terms each)
%     rss         sqrt(sum(A(:,k).^2))
%     hyp         hypot(A(1,:), A(2,:))
%     cross_      cross(A(:,k), B(:,k)): 3 x N
%     c           N numbers in [-1, 1] (some at and near the ends); acosd_c, acos_deg = acos(c)*180/pi,
%                 rad2deg_acos = rad2deg(acos(c)), asind_c
%     ang         N angles in degrees; sind_a, cosd_a, tand_a; x = tan-like numbers: atand_x, atan2d_yx (with y)
%     info        .version .blas
    rng(2468);
    N = 3000;
    A = (rand(3, N) - 0.5) .* 10.^(randi([-2 2], 3, N));
    B = (rand(3, N) - 0.5) .* 10.^(randi([-2 2], 3, N));
    S = struct();
    S.A = A;  S.B = B;
    S.dot_tr = zeros(1, N);  S.dot_fn = zeros(1, N);  S.dot_sum = zeros(1, N);
    S.nrm = zeros(1, N);  S.rss = zeros(1, N);  S.cross_ = zeros(3, N);
    for k = 1:N
        a = A(:,k);  b = B(:,k);
        S.dot_tr(k)  = a.' * b;
        S.dot_fn(k)  = dot(a, b);
        S.dot_sum(k) = sum(a .* b);
        S.nrm(k)     = norm(a);
        S.rss(k)     = sqrt(sum(a.^2));
        S.cross_(:,k) = cross(a, b);
    end
    S.row_mat = zeros(20, 300);
    for k = 1:20
        S.row_mat(k, :) = A(:,k).' * B(:, 1:300);
    end
    S.mat_vec = zeros(3, N-2);
    for k = 1:N-2
        M = reshape(A(:, k:k+2), 3, 3);
        S.mat_vec(:, k) = M * B(:, k);
    end
    S.mat_mat = zeros(3, 3, 200);
    for k = 1:200
        M1 = reshape(A(:, k:k+2), 3, 3);  M2 = reshape(A(:, k+1:k+3), 3, 3);
        S.mat_mat(:, :, k) = M1 * M2;
    end
    S.vecn  = vecnorm(A);
    S.vecn2 = vecnorm(A, 2, 2);
    S.hyp   = hypot(A(1,:), A(2,:));
    c = 2*rand(1, N) - 1;
    c(1:8) = [1, -1, 0, 1-eps, -1+eps, 1-1e-9, 0.5, -0.5];
    c(9:1500) = 1 - 10.^(-16*rand(1, 1492));           % near +1, where a design's angles are
    S.c = c;
    S.acosd_c = acosd(c);  S.acos_deg = acos(c)*180/pi;  S.rad2deg_acos = rad2deg(acos(c));  S.asind_c = asind(c);
    S.acos_c = acos(c);
    ang = 360*rand(1, N) - 180;  ang(1:6) = [0 30 45 60 90 180];
    S.ang = ang;  S.sind_a = sind(ang);  S.cosd_a = cosd(ang);  S.tand_a = tand(ang);
    S.deg2rad_a = deg2rad(ang);  S.sin_a = sin(deg2rad(ang));  S.tan_a = tan(deg2rad(ang));
    x = tan(deg2rad(180*rand(1, N) - 90));  y = (rand(1, N) - 0.5) * 3;
    S.x = x;  S.y = y;  S.atand_x = atand(x);  S.atan_x = atan(x);  S.atan2d_yx = atan2d(y, x);  S.atan2_yx = atan2(y, x);
    info = struct('version', version, 'blas', version('-blas'));
    save(fullfile(outdir, 'mlab_small.mat'), 'S', 'info', '-v7');
    fprintf('export_mlab_small: %d cases\n', N);
end
