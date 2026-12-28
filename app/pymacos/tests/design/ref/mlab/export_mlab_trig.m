function export_mlab_trig(outdir)
%EXPORT_MLAB_TRIG  Known answers for pydesign's ports of MATLAB's elementary functions (to the last bit).
%
%   export_mlab_trig(OUTDIR) writes OUTDIR/mlab_trig.mat (v7), one struct S, rng(1123), N = 4000 arguments each:
%     x      angles in radians: half over [-pi, pi], a quarter over [-100, 100], the rest tiny (down to 1e-300),
%            large (up to 1e22) and near multiples of pi/4
%            -> sin_x, cos_x, tan_x
%     c      numbers in [-1, 1], half of them within 1e-1 .. 1e-16 of +1 or -1, with -1, 0, 1 themselves
%            -> asin_c, acos_c;  asind_c, acosd_c
%     u      numbers of any size and sign (1e-20 to 1e20) -> atan_u, atand_u
%     y, v   pairs for atan2 (all quadrants, zeros, equal magnitudes) -> atan2_yv, atan2d_yv, hypot_yv
%     a      angles in degrees: random in [-720, 720], every multiple of 15 from -720 to 720, and numbers within
%            1e-13 of those -> sind_a, cosd_a, tand_a, deg2rad_a
%     r      radians -> rad2deg_r
%     p      positive numbers 1e-300 .. 1e300 -> sqrt_p, log_p, log10_p, log2_p, p^2 (pow2_p = p.^2),
%            p.^0.5 (powh_p), p.^1.5 (pow15_p), p.^(1/3) (pow13_p), nthroot(p,3) (cbrt_p)
%     e      numbers in [-700, 700] -> exp_e, expm1_e;  q = numbers near 0 -> log1p_q
%     info   .version
    rng(1123);
    N = 4000;
    S = struct();
    x = [(rand(1, N/2) - 0.5) * 2*pi, (rand(1, N/4) - 0.5) * 200, 10.^(-300*rand(1, N/16)), 10.^(22*rand(1, N/16)), ...
         (randi([-40 40], 1, N/8) * pi/4) + (rand(1, N/8) - 0.5) * 1e-9];
    x(1:4) = [0 -0 pi/2 pi];
    S.x = x;  S.sin_x = sin(x);  S.cos_x = cos(x);  S.tan_x = tan(x);
    c = [2*rand(1, N/2) - 1, 1 - 10.^(-1 - 15*rand(1, N/4)), -1 + 10.^(-1 - 15*rand(1, N/4))];
    c(1:7) = [-1 0 1 0.5 -0.5 sqrt(2)/2 sqrt(3)/2];
    S.c = c;  S.asin_c = asin(c);  S.acos_c = acos(c);  S.asind_c = asind(c);  S.acosd_c = acosd(c);
    u = (rand(1, N) - 0.5) .* 10.^(randi([-20 20], 1, N));  u(1:5) = [0 1 -1 Inf -Inf];
    S.u = u;  S.atan_u = atan(u);  S.atand_u = atand(u);
    y = (rand(1, N) - 0.5) .* 10.^(randi([-3 3], 1, N));  v = (rand(1, N) - 0.5) .* 10.^(randi([-3 3], 1, N));
    y(1:8) = [0 0 1 -1 1 -1 0 -0];  v(1:8) = [1 -1 0 0 1 -1 0 -1];
    y(9:400) = v(9:400) .* sign(rand(1, 392) - 0.5);
    S.y = y;  S.v = v;  S.atan2_yv = atan2(y, v);  S.atan2d_yv = atan2d(y, v);  S.hypot_yv = hypot(y, v);
    m15 = -720:15:720;
    a = [(rand(1, N/2) - 0.5) * 1440, m15, m15 + (rand(1, numel(m15)) - 0.5) * 2e-13, (rand(1, N/2 - 2*numel(m15)) - 0.5) * 360];
    S.a = a;  S.sind_a = sind(a);  S.cosd_a = cosd(a);  S.tand_a = tand(a);  S.deg2rad_a = deg2rad(a);
    r = (rand(1, N) - 0.5) * 20;  S.r = r;  S.rad2deg_r = rad2deg(r);
    p = 10.^(600*rand(1, N) - 300);  p(1:6) = [1 2 4 0.25 9 1e-320];
    S.p = p;  S.sqrt_p = sqrt(p);  S.log_p = log(p);  S.log10_p = log10(p);  S.log2_p = log2(p);
    S.pow2_p = p.^2;  S.powh_p = p.^0.5;  S.pow15_p = p.^1.5;  S.pow13_p = p.^(1/3);  S.cbrt_p = nthroot(p, 3);
    e = (rand(1, N) - 0.5) * 1400;  S.e = e;  S.exp_e = exp(e);  S.expm1_e = expm1(e);
    q = (rand(1, N) - 0.5) .* 10.^(randi([-18 0], 1, N));  S.q = q;  S.log1p_q = log1p(q);
    info = struct('version', version); %#ok<NASGU>
    save(fullfile(outdir, 'mlab_trig.mat'), 'S', 'info', '-v7');
    fprintf('export_mlab_trig: %d arguments each\n', N);
end
