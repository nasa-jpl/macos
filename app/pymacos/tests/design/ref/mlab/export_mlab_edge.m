function export_mlab_edge(outdir)
%EXPORT_MLAB_EDGE  Known answers at the edges the first records did not reach (asked for by the review of
%   pydesign's mlmath, mltext, mlab, mlsolve, 2026-12-26).
%
%   export_mlab_edge(OUTDIR) writes OUTDIR/mlab_edge.mat (v7), rng(97531):
%     pw      .x .y .re .im .isreal : x.^y, element by element (y near 2 and near 0.5, y = +-1, +-2, 0, 3, random y;
%             x = 0, -0, subnormal, Inf, NaN, negative with whole and with fractional y)
%     ex      .x .exp .expm1 .log .log1p .log2 .log10 .sqrt : arguments of every size, the branch points of exp and
%             expm1, overflow and underflow
%     hy      .x .y .h = hypot(x, y) : exponents far apart, both huge, both tiny, subnormal, zeros, Inf, NaN
%     a2      .y .x .a = atan2(y, x), .ad = atan2d(y, x) : extreme ratios, zeros of both signs, Inf
%     tr      .x .sin .cos .tan .atan .sind .cosd .tand .atand : |x| from 1e-320 to 1e300, multiples of 90 exact
%     inv1    .x, asin and acos outside [-1, 1] : .asin_re .asin_im .acos_re .acos_im, and asind, acosd the same
%     vec     a cell: .n .sum .mean .sum_row .std of x = gen_(n, n) (n = 20,001 ... 100,000: is the four-sum rule
%             good to 88,999?); the numbers are made by the exact rule of gen_ below, so they are not stored
%     row     a cell: .sz .seed .sum2 .mean2 .sum1 .sumdef .std2 of A = reshape(gen_(rows*cols, seed), rows, cols)
%             (2, 4, 5, 16, 100 rows by 2,040 ... 5,000 columns; 1 row: MATLAB's sum(A, 2) of a ROW)
%     lin     a cell: .a .b .n .v = linspace(a, b, n), .sz = size(v)
%     pr      .a (3 x K) .D (cell of 3 x N, N = 1..5) .aD (cell: a(:,k).'*D) ; .u2 .v2 .uv2 (2-vectors, u.'*v);
%             .u4 .v4 .uv4 (4-vectors)
%     sp      a cell: .fmt .args .codes = double(sprintf(fmt, args{:})) .sz = size(out)
%     col     a cell: .a .d .b .v .sz .err (the error identifier, '' if none)
%     mm      a cell: .x .max .imax .min .imin (each stored with its size: .szmax ...)
%     sv      a cell: .kind .A .b .x = A\b .warn (identifier of the warning, '' if none); kinds: upper, lower,
%             spd, symindef, diag, permuted-triangular, singular, nearly singular; 2 x 2 and 3 x 3
%     iv      a cell: .A .inv = inv(A) .det = det(A), 2 x 2 and 3 x 3
%     lsq     a cell: .xq .yq .ncol (B = [1, xq, yq] or [1, xq, yq, 2*(xq.^2 + yq.^2) - 1]) .w .c = B\w .Bc = B*c
%             .r = w - B*c .std = std(r) : the wavefront fit's basis, 6 to 5,000 rows
%     info    .version, .threads, .blas
%   No engine.
    rng(97531);
    ws = warning('off', 'all');  cu = onCleanup(@() warning(ws));

    % ---- powers
    x = [];  y = [];
    xs = [10, 9, 2, 0.3, 1.7, 123.456, 1e-5, 1e5, 0.999999, 1.000001, 4, 0.25, 7, pi, exp(1), 1e-300, 1e300, 5e-324, 1e-320];
    ys = [2, 2 + eps(2), 2 + 2*eps(2), 2 - eps(2)/2, 2.000001, 1.999999, 2.5, 0.5, 0.5 + eps(0.5), 0.5 - eps(0.5)/2, ...
          0.5000001, 0.4999999, 1, -1, -2, -0.5, 0, 3, -3, 1.5, 1/3, 4, 0.1, 10, 1 + eps, 1 - eps/2];
    [X, Y] = ndgrid(xs, ys);  x = [x; X(:)];  y = [y; Y(:)];
    xs = [0, -0, Inf, -Inf, NaN, 1, -1, -2, -0.5, -8];
    ys = [2, 0.5, 1, -1, -2, 3, -3, 0, 1/3, 0.5000001, -0.5, Inf, -Inf, NaN, 4, 5, -4, -5, 2.5];
    [X, Y] = ndgrid(xs, ys);  x = [x; X(:)];  y = [y; Y(:)];
    n = 3000;  x = [x; 10.^(6*rand(n,1) - 3)];  y = [y; 10*rand(n,1) - 5];
    n = 1000;  x = [x; 10.^(6*rand(n,1) - 3)];  y = [y; randi([-6 6], n, 1)];
    n = 500;   x = [x; 10.^(6*rand(n,1) - 3)];  y = [y; 2 + (rand(n,1) - 0.5)*1e-6];
    n = 500;   x = [x; 10.^(6*rand(n,1) - 3)];  y = [y; 0.5 + (rand(n,1) - 0.5)*1e-6];
    n = 500;   x = [x; 10.^(6*rand(n,1) - 3)];  y = [y; 1 + (rand(n,1) - 0.5)*1e-6];
    n = 300;   x = [x; 10.^(600*rand(n,1) - 300)];  y = [y; 4*rand(n,1) - 2];
    p = zeros(size(x));  q = zeros(size(x));  r = false(size(x));
    for i = 1:numel(x)
        v = x(i).^y(i);  p(i) = real(v);  q(i) = imag(v);  r(i) = isreal(v);
    end
    pw = struct('x', x, 'y', y, 're', p, 'im', q, 'isreal', r);

    % ---- exp and its relatives
    l2 = log(2);
    x = [0; -0; l2/2; 3*l2/2; -l2/2; -3*l2/2; 56*l2; -56*l2; 709.782712893384; 709.7827128933841; 710; -745.1332191019411; ...
         -745.1332191019412; -746; 1e-10; -1e-10; 1e-20; 1e-300; 5e-324; Inf; -Inf; NaN; 1; -1; 40*l2; 2^-28; 2^-54; -2^-54];
    x = [x; l2/2*(1 + (rand(200,1) - 0.5)*1e-10); 3*l2/2*(1 + (rand(200,1) - 0.5)*1e-10); -l2/2*(1 + (rand(200,1) - 0.5)*1e-10)];
    x = [x; (rand(3000,1) - 0.5)*4; sign(rand(3000,1) - 0.5).*10.^(-18*rand(3000,1)); (rand(2000,1) - 0.5)*100];
    px = abs(x);
    ex = struct('x', x, 'exp', exp(x), 'expm1', expm1(x), 'log', log(px), 'log1p', log1p(max(x, -0.999)), ...
                'log2', log2(px), 'log10', log10(px), 'sqrt', sqrt(px));

    % ---- hypot
    n = 4000;
    e1 = randi([-1070 1020], n, 1);  e2 = e1 + randi([-80 80], n, 1);  e2 = max(min(e2, 1023), -1074);
    x = (1 + rand(n,1)) .* 2.^e1 .* sign(rand(n,1) - 0.5);
    y = (1 + rand(n,1)) .* 2.^e2 .* sign(rand(n,1) - 0.5);
    sx = [0 0 -0 Inf Inf NaN NaN 1 5e-324 5e-324 1e-310 1e308 1.7e308 3 1 2^600 2^-600 2^500 2^-500].';
    sy = [0 -0 0 1 NaN 1 Inf 0 5e-324 0 1e-310 1e308 1.7e308 4 1 2^600 2^-600 2^501 2^-501].';
    x = [x; sx];  y = [y; sy];
    hy = struct('x', x, 'y', y, 'h', hypot(x, y));

    % ---- atan2
    n = 4000;
    e1 = randi([-300 300], n, 1);  e2 = e1 + randi([-90 90], n, 1);
    y = (1 + rand(n,1)) .* 2.^e1 .* sign(rand(n,1) - 0.5);
    x = (1 + rand(n,1)) .* 2.^e2 .* sign(rand(n,1) - 0.5);
    sy = [0 0 -0 -0 1 -1 1 -1 Inf Inf -Inf -Inf Inf 1 -1 NaN 1 0 0 5e-324 1].';
    sx = [0 -0 0 -0 0 0 -0 -0 Inf -Inf Inf -Inf 1 Inf -Inf 1 NaN 1 -1 1 5e-324].';
    y = [y; sy];  x = [x; sx];
    a2 = struct('y', y, 'x', x, 'a', atan2(y, x), 'ad', atan2d(y, x));

    % ---- trigonometry: every size of argument
    n = 6000;
    x = sign(rand(n,1) - 0.5) .* (1 + rand(n,1)) .* 2.^randi([-1060 1000], n, 1);
    x = [x; (-720:15:720).'; 90*(1 + 2*(0:40)).'*1e3; 0; -0; 5e-324; 1e-320; Inf; -Inf; NaN; 2^53; 2^53 + 2; 1e22; 1e23; 360e10 + 30];
    tr = struct('x', x, 'sin', sin(x), 'cos', cos(x), 'tan', tan(x), 'atan', atan(x), ...
                'sind', sind(x), 'cosd', cosd(x), 'tand', tand(x), 'atand', atand(x));

    % ---- asin, acos outside [-1, 1]
    x = [1; -1; 1 + eps; -1 - eps; 1.5; -1.5; 2; 10; -10; 1e10; Inf; -Inf; NaN; 1 - eps/2; 0; -0];
    v1 = asin(x);  v2 = acos(x);  v3 = asind(x);  v4 = acosd(x);
    inv1 = struct('x', x, 'asin_re', real(v1), 'asin_im', imag(v1), 'acos_re', real(v2), 'acos_im', imag(v2), ...
                  'asind_re', real(v3), 'asind_im', imag(v3), 'acosd_re', real(v4), 'acosd_im', imag(v4));

    % ---- long vectors
    ns = [20001 30000 50000 65536 80000 88996 88997 88998 88999 89000 89001 89004 100000];
    vec = cell(1, numel(ns));
    for i = 1:numel(ns)
        xx = gen_(ns(i), ns(i));
        vec{i} = struct('n', ns(i), 'sum', sum(xx), 'mean', mean(xx), 'sum_row', sum(xx.'), 'std', std(xx), ...
                        'x1', xx(1), 'xend', xx(end));
    end

    % ---- rows
    sz = [2 2040; 2 2047; 2 2048; 2 2049; 2 3071; 2 3072; 2 3073; 2 4096; 2 5000; 4 2048; 4 3000; 5 2048; 5 4097; ...
          16 2048; 16 3000; 100 2048; 100 2500; 1 30; 1 100; 1 2048; 1 5000; 2 30; 2 100];
    row = cell(1, size(sz, 1));
    for i = 1:size(sz, 1)
        A = reshape(gen_(sz(i,1)*sz(i,2), i), sz(i,1), sz(i,2));
        row{i} = struct('sz', sz(i,:), 'seed', i, 'sum2', sum(A, 2), 'mean2', mean(A, 2), 'sum1', sum(A, 1), ...
                        'sumdef', sum(A), 'std2', std(A, 0, 2), 'a11', A(1,1), 'aend', A(end,end));
    end

    % ---- linspace
    L = [0 1 0; 0 1 1; 0 1 2; 0 1 3; 0 1 5; 0 1 10; 0 1 11; -1 1 5; -1 1 6; -1 1 64; -1 1 65; -1 1 128; -1 1 255; ...
         -1 1 256; 1 -1 9; 0.1 0.7 7; -0.35 0.35 13; 1.2 3.2 11; 0 0 4; 3 3 1; -5 7 100; 1e-3 1e3 17; -pi pi 33; 0 0.4 14; ...
         -0.25 0.75 21; 2 2 0; 0 1 1000; -1 1 1001; 0.05 0.75 8; 1e10 1e10 + 1 5];
    lin = cell(1, size(L, 1));
    for i = 1:size(L, 1)
        v = linspace(L(i,1), L(i,2), L(i,3));
        lin{i} = struct('a', L(i,1), 'b', L(i,2), 'n', L(i,3), 'v', v, 'sz', size(v));
    end
    for i = 1:60
        a = (rand - 0.5)*10;  b = a + (rand - 0.3)*10;  nn = randi([2 300]);
        v = linspace(a, b, nn);
        lin{end+1} = struct('a', a, 'b', b, 'n', nn, 'v', v, 'sz', size(v)); %#ok<AGROW>
    end

    % ---- small products
    K = 400;
    a = randn(3, K);
    D = cell(1, 5);  aD = cell(1, 5);
    for N = 1:5
        D{N} = randn(3, N, K);  aD{N} = zeros(N, K);
        for k = 1:K
            aD{N}(:, k) = (a(:, k).' * D{N}(:, :, k)).';
        end
    end
    u2 = randn(2, K);  v2 = randn(2, K);  uv2 = zeros(1, K);
    u4 = randn(4, K);  v4 = randn(4, K);  uv4 = zeros(1, K);
    for k = 1:K
        uv2(k) = u2(:, k).' * v2(:, k);
        uv4(k) = u4(:, k).' * v4(:, k);
    end
    pr = struct('a', a, 'D', {D}, 'aD', {aD}, 'u2', u2, 'v2', v2, 'uv2', uv2, 'u4', u4, 'v4', v4, 'uv4', uv4);

    % ---- sprintf: the output as character codes
    cases = { ...
        {'%c', 0}, {'a%cb', 0}, {'%c', 65}, {'%c', 256}, {'%c', 955}, {'%c', 65.5}, {'%c', -1}, {'%c%c%c', 72, 105, 33}, ...
        {'%s', 65}, {'%s', 3.5}, {'%s', 0}, {'%s', [72 105]}, {'%5s|', 'ab'}, {'%-5s|', 'ab'}, {'%.2s|', 'abcdef'}, ...
        {'%+u', 5}, {'% u', 5}, {'% x', 255}, {'%+x', 255}, {'%#o', 8}, {'%#x', 255}, {'%#X', 255}, {'%o', 8}, {'%X', 255}, ...
        {'%+d', 5}, {'% d', 5}, {'% d', -5}, {'%05d', -42}, {'%-8d|', 42}, {'%+05d', 42}, {'%5.3d', 7}, {'%.0d', 0}, ...
        {'%d', 3.5}, {'%i', 3.5}, {'%u', 3.5}, {'%x', 3.5}, {'%o', 3.5}, {'%c', 3.5}, {'%5d', 3.5}, {'%-12d|', 3.5}, {'%+d', 3.5}, ...
        {'%d', -3}, {'%u', -3}, {'%x', -3}, {'%d', 2^53}, {'%d', 2^63}, {'%d', 2^64}, {'%d', 1e20}, {'%u', 1e20}, {'%x', 2^40}, ...
        {'%d', NaN}, {'%d', Inf}, {'%d', -Inf}, {'%x', NaN}, {'%u', Inf}, {'%5d|', NaN}, {'%-6d|', Inf}, {'%05d', NaN}, {'%+d', Inf}, ...
        {'%f', NaN}, {'%8.3f|', NaN}, {'%-8.3f|', Inf}, {'%08.3f', -Inf}, {'%+f', Inf}, {'%+f', NaN}, {'% f', NaN}, {'%e', NaN}, {'%g', -Inf}, ...
        {'%#g', 1}, {'%#g', 1.5}, {'%#.3g', 100}, {'%#f', 1}, {'%#.0f', 1}, {'%#e', 1}, {'%+g', 0}, {'%+g', -0}, {'%g', -0}, {'%f', -0}, ...
        {'%g', 1e5}, {'%g', 1e-5}, {'%g', 123456}, {'%g', 1234567}, {'%g', 0.0001}, {'%g', 0.00001}, {'%.0g', 2.5}, {'%.0e', 2.5}, ...
        {'%.20g', 0.1}, {'%.17g', 1/3}, {'%.15g', 2/3}, {'%25.20f', pi}, {'%.30f', 0.1}, {'%.0f', 0.5}, {'%.0f', 1.5}, {'%.0f', 2.5}, ...
        {'%.1f', 0.25}, {'%.1f', 0.35}, {'%.2f', 1.005}, {'%.3e', 1e-320}, {'%g', 5e-324}, {'%e', 1.7976931348623157e308}, ...
        {'%%'}, {'100%%'}, {'%d%%', 5}, {'a\nb'}, {'a\tb'}, {'a\\b'}, {'a''b'}, {'\x41'}, {'\101'}, {'a\rb'}, {'%d\n', [1 2 3]}, ...
        {'%*d', 5, 42}, {'%-*d|', 5, 42}, {'%.*f', 2, pi}, {'%*.*f', 8, 3, pi}, {'%*d', -5, 42}, ...
        {'%d %s', 1, 'ab', 2, 'cd'}, {'%d,', []}, {'%d,%d;', 1, 2, 3}, {'[%s]', ''}, {'%d', true}, {'%f', true}, {'%s', true}, ...
        {'%d', int8(5)}, {'%f', int8(5)}, {'%d', uint8(200)}, {'%g', single(0.1)}, {'%.10g', single(0.1)}, {'%d', int32(-7)}, ...
        {'%5.1f|%-7.2e|%+d', 3.14159, 0.000123, 7}, {'%s=%g', 'x', 0.5}, {'%s', 'a', 'b'}, {'%c%c', 'ab', 'cd'}, {'%d', 'a'}, ...
        {'%5.2s|', 65}, {'%ld', 5}, {'%lu', 5}, {'%hd', 5}, {'%bx', 1}, {'%tx', 1}, {'%lf', 1.5}, {'no format', 1}, {'', 1}, {'%d'}, {'%s'}, {'%g %g', 1}};
    sp = cell(1, numel(cases));
    for i = 1:numel(cases)
        c = cases{i};  e = '';  out = '';
        try
            out = sprintf(c{1}, c{2:end});
        catch ME
            e = ME.identifier;
        end
        sp{i} = struct('fmt', c{1}, 'args', {c(2:end)}, 'codes', double(out), 'sz', size(out), 'err', e);
    end

    % ---- colon at its edges
    R = {NaN 1 3; 1 1 NaN; 1 NaN 3; 1 1 Inf; -Inf 1 0; 1 -1 -Inf; 1 0 5; 5 1 1; 1 -1 5; 3 1 3; 3 -1 3; 0 0.1 0.3; 10 -2.5 0; ...
         1e-200 1e-201 2e-200; -1e-200 1e-201 1e-200; 1e-300 1e-300 5e-300; 0 5e-324 5e-323; 1 eps 1 + 5*eps; 1e15 0.1 1e15 + 1; ...
         -3 1 3; -3 0.5 3; 3 -0.5 -3; -1 0.1 1; -0.5 0.1 0.5; 0 0.1 2; 2 -0.1 0; 1 1/3 3; 0 1e-3 0.01; -2 0.4 2; 0.1 0.2 1.1; ...
         1 1 0; 0 -1 1; 2^53 1 2^53 + 4; -0 1 2; 0 1 -0; 1.5 1 4.4; 1.5 1 4.5; 0 0.7 2.1 + 1e-15; 0 0.7 2.1 - 1e-15; 0 0.1 0.30000000000000004};
    col = cell(1, size(R, 1));
    for i = 1:size(R, 1)
        e = '';  v = [];
        try
            v = R{i,1}:R{i,2}:R{i,3};
        catch ME
            e = ME.identifier;
        end
        col{i} = struct('a', R{i,1}, 'd', R{i,2}, 'b', R{i,3}, 'v', v, 'sz', size(v), 'err', e);
    end

    % ---- max and min at their edges
    X = {[NaN NaN], NaN, [], zeros(1,0), zeros(0,1), [NaN 1 NaN], [1 NaN 1], [-0 0], [0 -0], [Inf NaN -Inf], [2 2 2], ...
         [NaN; NaN], [3; NaN; 3; 1; 1], -Inf, [NaN -Inf], [1 2; 3 4], [NaN 2; 3 NaN], 5};
    mm = cell(1, numel(X));
    for i = 1:numel(X)
        [m1, i1] = max(X{i});  [m2, i2] = min(X{i});  mc = max([0, X{i}(:).']);
        mm{i} = struct('x', X{i}, 'szx', size(X{i}), 'max', m1, 'imax', i1, 'szmax', size(m1), 'min', m2, 'imin', i2, ...
                       'szmin', size(m2), 'maxc', mc);
    end

    % ---- small solves by kind
    sv = {};
    kinds = {'upper', 'lower', 'spd', 'symindef', 'diag', 'permtri', 'sympos_diag_not_pd', 'general'};
    for n = [2 3]
        for ki = 1:numel(kinds)
            for t = 1:250
                G = randn(n) .* 10.^randi([-2 2], n);
                switch kinds{ki}
                    case 'upper',    A = triu(G);
                    case 'lower',    A = tril(G);
                    case 'spd',      A = G*G.' + 1e-3*eye(n);  A = (A + A.')/2;
                    case 'symindef', A = (G + G.')/2;  A(1,1) = -abs(A(1,1)) - 0.1;
                    case 'diag',     A = diag(diag(G));
                    case 'permtri',  A = triu(G);  A = A(randperm(n), :);
                    case 'sympos_diag_not_pd', A = (G + G.')/2;  A(1:n+1:end) = abs(diag(A)) + 1e-3;
                    otherwise,       A = G;
                end
                b = randn(n, 1) .* 10.^randi([-2 2], n, 1);
                lastwarn('', '');  xsol = A \ b;  [~, wid] = lastwarn;
                sv{end+1} = struct('kind', kinds{ki}, 'A', A, 'b', b, 'x', xsol, 'warn', wid); %#ok<AGROW>
            end
        end
    end
    S = {[1 2; 2 4], [1 2 3; 4 5 6; 7 8 9], zeros(2), zeros(3), [1 0; 0 0], [1 1; 1 1 + eps], [1e-200 0; 0 1], ...
         [1 2 3; 2 4 6; 1 1 1], [0 1; 1 0], [0 0 1; 0 1 0; 1 0 0], eye(3), [2 0 0; 0 0 0; 0 0 3]};
    for i = 1:numel(S)
        A = S{i};  b = (1:size(A,1)).';
        lastwarn('', '');  xsol = A \ b;  [~, wid] = lastwarn;
        sv{end+1} = struct('kind', 'singular', 'A', A, 'b', b, 'x', xsol, 'warn', wid); %#ok<AGROW>
    end

    % ---- inverse and determinant
    iv = cell(1, 600);
    for i = 1:600
        n = 2 + (i > 300);
        A = randn(n) .* 10.^randi([-2 2], n);
        iv{i} = struct('A', A, 'inv', inv(A), 'det', det(A));
    end

    % ---- the wavefront fit
    Ns = [6 20 60 276 276 500 1184 1184 1184 2000 5000];
    lsq = cell(1, numel(Ns));
    for i = 1:numel(Ns)
        N = Ns(i);
        th = 2*pi*rand(N, 1);  rr = sqrt(rand(N, 1));
        xq = rr.*cos(th);  yq = rr.*sin(th);
        xq = xq - mean(xq);  yq = yq - mean(yq);  s = max(hypot(xq, yq));  xq = xq/s;  yq = yq/s;
        if mod(i, 3) == 0
            B = [ones(N,1), xq, yq];
        else
            B = [ones(N,1), xq, yq, 2*(xq.^2 + yq.^2) - 1];
        end
        w = 1e-6*(0.3*xq + 0.1*yq + 0.5*(xq.^2 + yq.^2) + 0.05*randn(N, 1)) * 10^randi([-2 3]);
        c = B \ w;  r = w - B*c;
        lsq{i} = struct('xq', xq, 'yq', yq, 'ncol', size(B, 2), 'w', w, 'c', c, 'Bc', B*c, 'r', r, 'std', std(r));
    end

    info = struct('version', version, 'threads', maxNumCompThreads, 'blas', version('-blas'), 'lapack', version('-lapack'));
    save(fullfile(outdir, 'mlab_edge.mat'), 'pw', 'ex', 'hy', 'a2', 'tr', 'inv1', 'vec', 'row', 'lin', 'pr', 'sp', 'col', ...
         'mm', 'sv', 'iv', 'lsq', 'info', '-v7');
    fprintf('export_mlab_edge: %d powers, %d exp, %d hypot, %d atan2, %d trig, %d vectors, %d row matrices, %d linspace,\n', ...
            numel(pw.x), numel(ex.x), numel(hy.x), numel(a2.x), numel(tr.x), numel(vec), numel(row), numel(lin));
    fprintf('  %d sprintf (%d errors), %d colon (%d errors), %d max/min, %d solves, %d inverses, %d fits\n', ...
            numel(sp), nnz(cellfun(@(s) ~isempty(s.err), sp)), numel(col), nnz(cellfun(@(s) ~isempty(s.err), col)), ...
            numel(mm), numel(sv), numel(iv), numel(lsq));
end

function x = gen_(n, seed)
%GEN_  n numbers (a column) made exactly, so that Python makes the same bits: for k = 1..n,
%   (mod(7919*k + seed, 10007) - 3000.5) * 2^(mod(31*k, 61) - 30).
    k = (1:n).';
    x = (mod(7919*k + seed, 10007) - 3000.5) .* 2.^(mod(31*k, 61) - 30);
end
