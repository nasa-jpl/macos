function export_mlab_complex(outdir)
%EXPORT_MLAB_COMPLEX  A record of MATLAB's complex arithmetic, for functions that are to give its last bit.
%
%   export_mlab_complex(OUTDIR) writes OUTDIR/mlab_complex.mat (v7), one struct S, rng(2251), N = 6000 pairs:
%     a, b     complex numbers.  The first 4000: both parts random in sign, sizes 1e-3 to 1e3, a quarter of them
%              with |real| and |imag| far apart (up to 1e12), a quarter with b nearly real or nearly imaginary.
%              Then 1500 of any size (1e-150 to 1e150), and 500 special ones: zeros and signed zeros in either
%              part, pure real, pure imaginary, equal parts, Inf and NaN parts, 1e300 and 1e-300.
%     x        real numbers of the same sizes as real(b)
%     As ARRAYS (the element-wise operators on whole vectors):
%       mul = a.*b    div = a./b    rdiv = x./b    divr = a./x    mulr = a.*x
%       abs_a = abs(a)   angle_a = angle(a)   sqrt_a = sqrt(a)   conj_mul = conj(a).*b
%       exp_e = exp(e), cos_e = cos(e), sin_e = sin(e) for e = a with both parts scaled into [-20, 20]
%     As SCALARS (the same operators on one pair at a time, the first 1500 pairs and the 500 special ones):
%       mul_s, div_s, rdiv_s, divr_s, abs_s, sqrt_s
%     sum_a    sum(a(1:k)) for k = 1, 2, 3, 7, 44, 45, 100, 4000 (the order of a complex sum), with ks
%     mean_a   mean(a(1:k)) for the same k
%     info     .version
    rng(2251);
    N1 = 4000;  N2 = 1500;
    sz = @(n, lo, hi) (2*(rand(1, n) > 0.5) - 1) .* 10.^(lo + (hi - lo)*rand(1, n));
    ar = sz(N1, -3, 3);  ai = sz(N1, -3, 3);  br = sz(N1, -3, 3);  bi = sz(N1, -3, 3);
    q = N1/4;
    ai(1:q) = ai(1:q) .* 10.^(-12*rand(1, q));          % parts far apart
    bi(q+1:2*q) = bi(q+1:2*q) .* 10.^(-16*rand(1, q));  % b nearly real
    br(2*q+1:3*q) = br(2*q+1:3*q) .* 10.^(-16*rand(1, q));   % b nearly imaginary
    a = complex(ar, ai);  b = complex(br, bi);
    a = [a, complex(sz(N2, -150, 150), sz(N2, -150, 150))];
    b = [b, complex(sz(N2, -150, 150), sz(N2, -150, 150))];
    v = [0, -0, 1, -1, 2, 0.5, 3, 1e300, 1e-300, Inf, -Inf, NaN];
    [P, Q] = ndgrid(v, v);
    sp = complex(P(:).', Q(:).');                        % 144 special values
    ia = randi(numel(sp), 1, 500);  ib = randi(numel(sp), 1, 500);
    a = [a, sp(ia)];  b = [b, sp(ib)];
    b(end-99:end) = complex(sz(100, -3, 3), sz(100, -3, 3));     % special a over ordinary b
    a(end-199:end-100) = complex(sz(100, -3, 3), sz(100, -3, 3));   % ordinary a over special b
    x = real(b);  x(1:10) = [0 -0 1 -1 2 Inf -Inf NaN 1e300 1e-300];
    S = struct('a', a, 'b', b, 'x', x);
    S.mul = a .* b;  S.div = a ./ b;  S.rdiv = x ./ b;  S.divr = a ./ x;  S.mulr = a .* x;
    S.abs_a = abs(a);  S.angle_a = angle(a);  S.sqrt_a = sqrt(a);  S.conj_mul = conj(a) .* b;
    e = complex(20 * real(a(1:N1)) ./ max(abs(real(a(1:N1)))), 20 * imag(a(1:N1)) ./ max(abs(imag(a(1:N1)))));
    S.e = e;  S.exp_e = exp(e);  S.cos_e = cos(e);  S.sin_e = sin(e);
    is = [1:1500, numel(a)-499:numel(a)];
    S.is = is;
    S.mul_s = complex(zeros(1, numel(is)));  S.div_s = S.mul_s;  S.rdiv_s = S.mul_s;  S.divr_s = S.mul_s;
    S.sqrt_s = S.mul_s;  S.abs_s = zeros(1, numel(is));
    for k = 1:numel(is)
        p = a(is(k));  r = b(is(k));  t = x(is(k));
        S.mul_s(k) = complex(p * r);  S.div_s(k) = complex(p / r);
        S.rdiv_s(k) = complex(t / r);  S.divr_s(k) = complex(p / t);
        S.sqrt_s(k) = complex(sqrt(p));  S.abs_s(k) = abs(p);
    end
    S.ks = [1 2 3 7 44 45 100 4000];
    S.sum_a = complex(zeros(1, numel(S.ks)));  S.mean_a = S.sum_a;
    for k = 1:numel(S.ks)
        S.sum_a(k) = complex(sum(a(1:S.ks(k))));  S.mean_a(k) = complex(mean(a(1:S.ks(k))));
    end
    S.info = struct('version', version);
    save(fullfile(outdir, 'mlab_complex.mat'), 'S', '-v7');
    same = @(u, w) nnz(~((real(u) == real(w) | (isnan(real(u)) & isnan(real(w)))) & (imag(u) == imag(w) | (isnan(imag(u)) & isnan(imag(w))))));
    fprintf('export_mlab_complex: %d pairs; scalar against array results that differ: mul %d, div %d, rdiv %d, divr %d, sqrt %d\n', ...
            numel(a), same(S.mul_s, S.mul(is)), same(S.div_s, S.div(is)), same(S.rdiv_s, S.rdiv(is)), same(S.divr_s, S.divr(is)), same(S.sqrt_s, S.sqrt_a(is)));
end
