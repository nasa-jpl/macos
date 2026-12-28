"""The five arithmetic modules (mlab, mlsolve, mltext, mlmath, telescope/mlinalg) against the edge record of MATLAB R2026a
(ref/mlab/mlab_edge.mat, made by ref/mlab/export_mlab_edge.m): the inputs the first records did not reach.  Every
comparison is of BITS (`same_bits`: shape, NaN meeting NaN, -0 told from +0), never a tolerance.

A function is MATLAB's here only if one rule gives every recorded case of it.  Where none was found the count of the
cases that differ is PINNED below (`exp(1)`, the sums from 89,000 numbers, the least-squares coefficients), so that
a change in either direction is noticed.  Each fix has a test that fails without it: the old code's failures are
named in the docstrings."""
import math
import os
import platform
import sys
import warnings

import numpy as np
import pytest
import scipy.io as sio

from pymacos.design import mlab, mlmath, mlsolve, mltext
from pymacos.design.errors import DesignWarning
from pymacos.design.telescope import mlinalg

_REF = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref", "mlab")
E = sio.loadmat(os.path.join(_REF, "mlab_edge.mat"), squeeze_me=True, struct_as_record=False, mat_dtype=True)
RAW = sio.loadmat(os.path.join(_REF, "mlab_edge.mat"), squeeze_me=False, struct_as_record=False, mat_dtype=True)
TRIG = sio.loadmat(os.path.join(_REF, "mlab_trig.mat"), squeeze_me=True, struct_as_record=False)["S"]


# What the PLATFORM's C library gives is a fact about one library: counts of its differences from MATLAB's are asserted
# only where they were measured (Linux x86-64, glibc); the module's own results are asserted on every machine.
_LINUX_X86_64 = sys.platform == "linux" and platform.machine() == "x86_64"


def same_bits(a, b):
    """Equal to the last bit and in shape: a NaN meets a NaN (any payload), -0 is not +0."""
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    if a.shape != b.shape:
        return False
    a = np.ascontiguousarray(a).reshape(-1)
    b = np.ascontiguousarray(b).reshape(-1)
    na, nb = np.isnan(a), np.isnan(b)
    return bool(np.all(na == nb) and np.all(a.view(np.uint64)[~na] == b.view(np.uint64)[~nb]))


def _f(x):
    return np.atleast_1d(np.asarray(x, dtype=float))


def _wrong(f, args, ref):
    """The indices at which f(*args) is not `ref`, to the bit."""
    return [i for i in range(len(ref)) if not same_bits(f(*[float(a[i]) for a in args]), ref[i])]


def test_same_bits_tells_zeros_nans_and_shapes():
    assert same_bits(np.nan, -np.nan) and not same_bits(0.0, -0.0) and not same_bits(1.0, np.nextafter(1.0, 2.0))
    assert not same_bits([1.0], 1.0) and not same_bits([1.0, 2.0], [1.0, 2.5]) and not same_bits(np.nan, 0.0)


# ------------------------------------------------------------------ mlmath: power
PW = E["pw"]
_PX, _PY, _PRE = _f(PW.x), _f(PW.y), _f(PW.re)
_PREAL = np.asarray(PW.isreal).astype(bool).reshape(-1)


def test_power_equals_matlabs_in_every_real_case_and_raises_where_matlab_is_complex():
    """6,460 real cases and 24 complex (a negative base, -Inf included, with a fractional exponent).  Before: 680 real
    cases wrong (y near 2 and near 0.5 taken for 2 and 0.5, x = +-0 with y < 0 NaN, a whole y by fdlibm's rounding)."""
    assert _PX.size == 6484 and int(_PREAL.sum()) == 6460
    real = np.nonzero(_PREAL)[0]
    bad = _wrong(mlmath.power, (_PX[real], _PY[real]), _PRE[real])
    assert bad == []
    for i in np.nonzero(~_PREAL)[0]:
        with pytest.raises(ValueError):
            mlmath.power(float(_PX[i]), float(_PY[i]))


def test_power_named_cases_of_the_review():
    ulp2, ulph = math.ulp(2.0), math.ulp(0.5)
    assert same_bits(mlmath.power(10.0, 2.0 + ulp2), 100.0000000000001)          # was 100 (the shortcut for y = 2)
    assert same_bits(mlmath.power(10.0, 0.5 + ulph), 3.16227766016838)           # was 3.1622776601683795 (sqrt)
    assert same_bits(mlmath.power(10.0, 2.000001), mlmath.power(10.0, 2.000001))
    assert mlmath.power(10.0, 2.000001) != 100.0
    assert mlmath.power(0.0, -1.0) == math.inf and mlmath.power(-0.0, -1.0) == -math.inf        # was NaN
    assert mlmath.power(-0.0, -2.0) == math.inf and mlmath.power(0.0, -3.0) == math.inf
    assert same_bits(mlmath.power(1e-5, -1.0), 99999.99999999999)
    assert same_bits(mlmath.power(7.0, -2.0), 0.02040816326530612)
    assert same_bits(mlmath.power(9.0, -3.0), 0.0013717421124828531)
    assert math.isnan(mlmath.power(float("nan"), 0.0)) and math.isnan(mlmath.power(1.0, float("nan")))
    assert same_bits(mlmath.power(-math.inf, -0.5), 0.0)                      # real in MATLAB, unlike (-Inf).^0.5
    with pytest.raises(ValueError):
        mlmath.power(-math.inf, 0.5)


def test_power_whole_exponents_are_the_correctly_rounded_power_not_fdlibms():
    """fdlibm's pow (the main path of e_pow.c, y = +-1 and 2 included) gives the other last bit in 76 of the finite
    positive whole-exponent cases of |y| from 1 to 10 (the old `power` 86 of 1,226 with the shortcuts); the exact rounded
    power gives all of them (test above)."""
    idx = [i for i in np.nonzero(_PREAL)[0]
           if np.isfinite(_PX[i]) and _PX[i] > 0 and np.isfinite(_PY[i]) and _PY[i] == round(_PY[i])]
    assert len(idx) >= 1100
    fd = sum(not same_bits(mlmath._pow_fdlibm(float(_PX[i]), float(_PY[i])), _PRE[i]) for i in idx
             if _PY[i] != 0 and abs(_PY[i]) <= mlmath.POW_WHOLE_MAX)
    assert fd == 76


# ------------------------------------------------------------------ mlmath: exp and the rest of EX
EX = E["ex"]
_EX = _f(EX.x)
_PX_ABS = np.abs(_EX)


def test_exp_equals_matlabs_but_for_exp_of_1():
    """8,628 arguments.  Before: 22 wrong; MATLAB reduces from the high word 0x3fd62e42 on (fdlibm: above it): that mends
    the 21 arguments within 1e-10 of +-log(2)/2.  exp(1) (MATLAB 2.718281828459045, fdlibm 2.7182818284590455)
    is NOT mended: no rule was found (x = -1, and every argument from 0.35 to 1.04 in the record, agree), so the
    count is pinned: ONE case."""
    bad = _wrong(mlmath.exp, (_EX,), EX.exp)
    assert [float(_EX[i]) for i in bad] == [1.0]
    assert same_bits(float(np.asarray(EX.exp)[bad[0]]), 2.718281828459045)
    assert mlmath.exp(1.0) == 2.7182818284590455 != 2.718281828459045
    near = [i for i in range(_EX.size) if 0.3465735 < abs(_EX[i]) < 0.34657360]
    assert len(near) >= 400 and not set(near) & set(bad)


def test_expm1_equals_matlabs_in_all_8628_cases():
    assert _EX.size == 8628 and _wrong(mlmath.expm1, (_EX,), EX.expm1) == []


def test_log2_equals_matlabs_in_all_8628_cases_including_1_to_1_5():
    """Before: 764 wrong, all with x from 1 to 1.5 (the frexp form).  MATLAB's log2 of 0.5 <= x < 1.5 is log(x)/log(2)."""
    assert _wrong(mlmath.log2, (_PX_ABS,), EX.log2) == []
    s = np.asarray(TRIG.p, dtype=float)
    assert _wrong(mlmath.log2, (s,), TRIG.log2_p) == []
    inside = [i for i in range(_PX_ABS.size) if 1.0 <= _PX_ABS[i] < 1.5]
    assert len(inside) >= 700
    assert sum(not same_bits(math.log2(_PX_ABS[i]), np.asarray(EX.log2)[i]) for i in inside) >= 200     # Python's too


def _log1p_arg():
    return np.where(np.isnan(_EX), -0.999, np.maximum(_EX, -0.999))        # MATLAB's max skips the NaN


def test_log1p_is_fdlibms_and_equals_matlabs_where_pythons_does_not():
    """8,628 arguments of the edge record and 4,000 of the trig record.  Python's math.log1p differs from MATLAB's in 3 of
    the 8,628 (x from 1.5 to 1.75)."""
    x = _log1p_arg()
    assert _wrong(mlmath.log1p, (x,), EX.log1p) == []
    q = np.asarray(TRIG.q, dtype=float)
    assert _wrong(mlmath.log1p, (q,), TRIG.log1p_q) == []
    if _LINUX_X86_64:                                  # a count of the platform's own log1p (the Mac: 287)
        assert len(_wrong(math.log1p, (x,), EX.log1p)) == 3
    with pytest.raises(ValueError):
        mlmath.log1p(-1.5)
    assert mlmath.log1p(-1.0) == -math.inf and math.isnan(mlmath.log1p(float("nan")))


def _math_log(f):
    def g(v):
        if v == 0.0:
            return -math.inf
        return f(v)
    return g


def test_the_math_functions_the_module_relies_on_equal_matlabs_in_both_records():
    """The module's own `log` equals MATLAB's in every case of both records, on every machine (x >= 0, 0 and Inf and NaN
    included; 0 of 8,628 and 0 of 4,000 differ), and `log10` is not provided.  The functions it still takes from
    Python's `math` are exact by the IEEE standard (sqrt, floor, ldexp, frexp, copysign, fmod; fma where present)
    or are checked here against the record: sqrt, rad2deg and deg2rad (one product).  The platform's own `math.log`
    and `math.log10` are compared with MATLAB's only on Linux x86-64, where they agree in every case."""
    assert _wrong(mlmath.log, (_PX_ABS,), EX.log) == []
    assert _wrong(math.sqrt, (_PX_ABS,), EX.sqrt) == []
    p = np.asarray(TRIG.p, dtype=float)
    assert _wrong(mlmath.log, (p,), TRIG.log_p) == []
    assert _wrong(math.sqrt, (p,), TRIG.sqrt_p) == []
    if _LINUX_X86_64:
        assert _wrong(_math_log(math.log), (_PX_ABS,), EX.log) == []
        assert _wrong(_math_log(math.log10), (_PX_ABS,), EX.log10) == []
        assert _wrong(math.log, (p,), TRIG.log_p) == []
        assert _wrong(math.log10, (p,), TRIG.log10_p) == []
    assert _wrong(lambda r: r * (180.0 / math.pi), (_f(TRIG.r),), TRIG.rad2deg_r) == []
    assert _wrong(lambda a: a * (math.pi / 180.0), (_f(TRIG.a),), TRIG.deg2rad_a) == []
    assert _wrong(lambda r: r * 180.0 / math.pi, (_f(TRIG.r),), TRIG.rad2deg_r) != []    # the other order is wrong


# ------------------------------------------------------------------ hypot, atan2, trigonometry
def test_hypot_and_atan2_equal_matlabs_including_infinity_nan_and_zero_cases():
    """4,019 hypot and 4,021 atan2, atan2d.  Before: hypot(Inf, NaN) Inf, atan2(+-0, +-0) pi, -0, -pi."""
    hy = E["hy"]
    assert _f(hy.x).size == 4019
    assert _wrong(mlmath.hypot, (_f(hy.x), _f(hy.y)), hy.h) == []
    a2 = E["a2"]
    assert _f(a2.y).size == 4021
    assert _wrong(mlmath.atan2, (_f(a2.y), _f(a2.x)), a2.a) == []
    assert _wrong(mlmath.atan2d, (_f(a2.y), _f(a2.x)), a2.ad) == []
    for y in (0.0, -0.0):
        for x in (0.0, -0.0):
            assert same_bits(mlmath.atan2(y, x), 0.0) and same_bits(mlmath.atan2d(y, x), 0.0)
    assert math.isnan(mlmath.hypot(math.inf, math.nan)) and math.isnan(mlmath.hypot(math.nan, -math.inf))


def test_trigonometry_from_1e_320_to_1e300_equals_matlabs():
    tr = E["tr"]
    x = _f(tr.x)
    fin = x[np.isfinite(x) & (x != 0.0)]
    assert x.size == 6150 and np.min(np.abs(fin)) < 1e-300 and np.max(np.abs(fin)) > 1e299
    for name in ("sin", "cos", "tan", "atan", "sind", "cosd", "tand", "atand"):
        assert _wrong(getattr(mlmath, name), (x,), getattr(tr, name)) == [], name


def test_asin_acos_outside_the_unit_interval_raise_because_matlab_is_complex():
    iv = E["inv1"]
    x = _f(iv.x)
    for name, re_ in (("asin", iv.asin_re), ("acos", iv.acos_re), ("asind", None), ("acosd", None)):
        f = getattr(mlmath, name)
        im = _f(getattr(iv, name + "_im"))
        for i in range(x.size):
            if im[i] != 0.0:                          # MATLAB's result is complex: 10 of 16
                with pytest.raises(ValueError):
                    f(float(x[i]))
            elif np.isnan(x[i]):
                assert math.isnan(f(float(x[i])))
            elif re_ is not None:
                assert same_bits(f(float(x[i])), _f(re_)[i]), (name, x[i])
    assert int(np.sum(_f(iv.asin_im) != 0.0)) == 10 and x.size == 16


# ------------------------------------------------------------------ mlab: sums
def _gen(n, seed):
    """The numbers of export_mlab_edge.m's `gen_`, to the bit."""
    k = np.arange(1, n + 1, dtype=float)
    return (np.mod(7919 * k + seed, 10007) - 3000.5) * 2.0 ** (np.mod(31 * k, 61) - 30)


def test_the_four_sum_rule_holds_to_88999_numbers_and_not_from_89000():
    """No error is raised from 89,000 on (a large pupil must still work); the result is a good sum, not MATLAB's last bit
    (4 of the 4 recorded lengths from 89,000 differ)."""
    good = bad = 0
    for v in E["vec"]:
        n = int(v.n)
        x = _gen(n, n)
        assert x[0] == v.x1 and x[-1] == v.xend
        s, m, sd = mlab.msum(x), mlab.mmean(x), mlab.mstd(x)
        if n < mlab.MSUM_THREADS_FROM:
            good += 1
            assert same_bits(s, v.sum) and same_bits(s, v.sum_row) and same_bits(m, v.mean) and same_bits(sd, v.std), n
        else:
            bad += 1
            assert not same_bits(s, v.sum), n
            assert abs(s - float(v.sum)) <= 1e-9 * np.sum(np.abs(x))
    assert (good, bad) == (9, 4) and mlab.MSUM_THREADS_FROM == 89000


ROWS = list(E["row"])


def test_sums_of_rows_by_the_number_of_rows_and_one_row_is_a_vector():
    """`sum(A, 2)` of 2, 4, 5, 16, 100 rows is rowsum; of ONE row it is the vector rule (before: rowsum, wrong for
    1 x 100, 1 x 2048, 1 x 5000).  `std(A, 0, 2)` of one row is mstd (before: rowstd, wrong for 1 x 2048, 1 x 5000)."""
    assert len(ROWS) == 23
    one = rowsum_wrong = vec_wrong = rowstd_wrong = 0
    for w in ROWS:
        nr, nc = (int(t) for t in w.sz)
        A = _gen(nr * nc, int(w.seed)).reshape((nr, nc), order="F")
        assert A[0, 0] == w.a11 and A[-1, -1] == w.aend
        assert same_bits(mlab.msum_dim(A, 2), _f(w.sum2)), A.shape
        assert same_bits(mlab.msum_dim(A, 2) / nc, _f(w.mean2)), A.shape
        assert same_bits(mlab.msum_dim(A, 1), _f(w.sum1)), A.shape
        assert same_bits(mlab.mstd_dim(A, 2), _f(w.std2)), A.shape
        assert same_bits(mlab.msum_dim(A, 1 if nr > 1 else 2), _f(w.sumdef)), A.shape      # sum(A): first non-singleton
        if nr == 1:
            one += 1
            rowsum_wrong += not same_bits([mlab.rowsum(A[0])], _f(w.sum2))
            rowstd_wrong += not same_bits([mlab.rowstd(A[0])], _f(w.std2))
        else:
            vec_wrong += not same_bits([mlab.msum(A[i]) for i in range(nr)], _f(w.sum2))
    assert one == 4 and rowsum_wrong == 3 and rowstd_wrong == 2           # the old dispatch, on the 1-row cases
    assert vec_wrong >= 10                                                # and the vector rule on the others


def test_linspace_with_zero_points_is_empty():
    """Before: one number for n = 0 (2 of 90 cases wrong)."""
    lin = E["lin"]
    assert len(lin) == 90
    for L in lin:
        want = _f(L.v).reshape(-1) if np.size(L.v) else np.zeros(0)
        got = mlab.linspace(float(L.a), float(L.b), int(L.n))
        assert same_bits(got, want) and got.size == int(np.prod(np.asarray(L.sz, dtype=int))), (L.a, L.b, L.n)
    assert mlab.linspace(0.0, 1.0, 0).shape == (0,) and mlab.linspace(2.0, 2.0, -3).size == 0


# ------------------------------------------------------------------ mlab: least squares and products
LSQ = list(E["lsq"])


def _basis(c):
    xq, yq = _f(c.xq), _f(c.yq)
    cols = [np.ones_like(xq), xq, yq] + ([2.0 * (xq ** 2 + yq ** 2) - 1.0] if int(c.ncol) == 4 else [])
    return np.column_stack(cols), _f(c.w)


def test_lsq_is_close_to_matlabs_backslash_but_not_to_the_bit():
    """11 wavefront fits of 6 to 5,000 rows: every coefficient within 5e-15 relative of MATLAB's (the largest measured
    8.2e-16); NONE equal to the bit (pinned: 0 of 11, a change in either direction is noticed)."""
    worst, equal = 0.0, 0
    for c in LSQ:
        B, w = _basis(c)
        got = mlab.lsq(B, w)
        want = _f(c.c)
        worst = max(worst, float(np.max(np.abs(got - want) / np.abs(want))))
        equal += same_bits(got, want)
    assert len(LSQ) == 11 and worst <= 5e-15 and worst > 1e-16 and equal == 0, (worst, equal)


def test_lsq_of_a_square_matrix_is_refused():
    with pytest.raises(ValueError):
        mlab.lsq(np.array([[2.0, 1.0], [1.0, 3.0]]), np.array([1.0, 2.0]))
    with pytest.raises(ValueError):
        mlab.lsq(np.eye(3), np.ones(3))


def test_the_fit_times_matlabs_own_coefficients_is_matlabs_b_times_c_and_the_std_of_its_residual():
    for c in LSQ:
        B, w = _basis(c)
        cm = _f(c.c)
        Bc = mlab.mtimes(B, cm)
        assert same_bits(Bc, _f(c.Bc)), B.shape
        assert same_bits(w - Bc, _f(c.r))
        assert same_bits(mlab.mstd(_f(c.r)), c.std)


def test_small_row_products_of_the_edge_record_equal_matlabs():
    """a.'*D for D of 3 x N, N = 1 ... 5 (400 cases each), 2-vectors (p1 + p2) and 4-vectors ((p1 + p2) + (p3 + p4))."""
    pr = E["pr"]
    a = np.asarray(pr.a, dtype=float)
    K = a.shape[1]
    assert K == 400
    for N in range(1, 6):
        D = np.asarray(pr.D[N - 1], dtype=float).reshape(3, N, K)
        ref = np.asarray(pr.aD[N - 1], dtype=float).reshape(N, K)
        for k in range(K):
            assert same_bits(mlinalg.rowtimes3(a[:, k], D[:, :, k]), ref[:, k]), (N, k)
            assert same_bits(mlab.mtimes(a[:, k], D[:, :, k]), ref[:, k]), (N, k)
    u2, v2, r2 = (np.asarray(t, dtype=float) for t in (pr.u2, pr.v2, pr.uv2))
    u4, v4, r4 = (np.asarray(t, dtype=float) for t in (pr.u4, pr.v4, pr.uv4))
    assert all(same_bits(mlab.mtimes(u2[:, k], v2[:, k]), r2[k]) for k in range(K))
    assert all(same_bits(mlab.mtimes(u4[:, k], v4[:, k]), r4[k]) for k in range(K))
    left_to_right = sum(not same_bits(((u4[0, k] * v4[0, k] + u4[1, k] * v4[1, k]) + u4[2, k] * v4[2, k])
                                      + u4[3, k] * v4[3, k], r4[k]) for k in range(K))
    assert left_to_right >= 100                                    # the plain sum of 4 is wrong: why the pairs


# ------------------------------------------------------------------ mlsolve
def test_solve_equals_matlabs_values_and_warnings_in_4012_cases_by_kind():
    """Before: 100 of 250 lower 2 x 2 and 183 of 250 lower 3 x 3 wrong; the singular ones raised ZeroDivisionError."""
    kinds = {}
    for c in E["sv"]:
        A = np.asarray(c.A, dtype=float)
        b = np.atleast_1d(np.asarray(c.b, dtype=float))
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            x = mlsolve.solve(A, b)
        ids = [t.message.identifier for t in w if issubclass(t.category, DesignWarning)]
        want = str(c.warn) if np.size(c.warn) else ""
        assert same_bits(x, np.atleast_1d(c.x)), (c.kind, A.tolist())
        assert ids == ([want] if want else []), (c.kind, A.tolist(), ids, want)
        kinds[(c.kind, A.shape[0])] = kinds.get((c.kind, A.shape[0]), 0) + 1
    assert sum(kinds.values()) == 4012 and kinds[("lower", 2)] == 250 and kinds[("lower", 3)] == 250
    assert kinds[("singular", 2)] == 6 and kinds[("singular", 3)] == 6


def test_solve_warns_with_matlabs_identifiers_and_does_not_raise_on_a_zero_pivot():
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        x = mlsolve.solve([[1.0, 2.0], [2.0, 4.0]], [1.0, 2.0])
        y = mlsolve.solve([[1.0, 1.0], [1.0, 1.0 + 2.0 ** -52]], [1.0, 2.0])
    assert np.all(np.isnan(x)) and abs(y[0]) > 1e15
    assert [t.message.identifier for t in w] == ["MATLAB:singularMatrix", "MATLAB:nearlySingularMatrix"]


def test_solve_takes_no_matrix_above_3_x_3_and_inv_is_not_offered():
    with pytest.raises(ValueError):
        mlsolve.solve(np.eye(4), np.ones(4))
    assert not hasattr(mlsolve, "inv")
    bad = 0
    for c in E["iv"]:
        A = np.asarray(c.A, dtype=float)
        n = A.shape[0]
        got = np.column_stack([mlsolve.solve(A, np.eye(n)[:, j]) for j in range(n)])
        bad += not same_bits(got, c.inv)
    assert bad == 523 and len(E["iv"]) == 600            # n solves of the identity are not MATLAB's inv: 523 of 600


# ------------------------------------------------------------------ mltext
def _arg(x):
    if x.dtype.kind == "U":
        return "".join(x.ravel().tolist())
    return x


def _text(x):
    a = np.asarray(x)
    return "".join(a.ravel().tolist()) if a.dtype.kind == "U" else ""


def test_sprintf_equals_matlabs_character_codes_in_all_146_cases():
    """Compared by CODE (a NUL is a character), with MATLAB's size.  Before: 14 wrong (char(0) dropped, + and space on
    %u %x %o, %#o, %.0d, \\xHH and \\NNN, %*d with a negative width, %bx, %tx, %lf)."""
    cases = RAW["sp"].ravel()
    assert len(cases) == 146
    for cc in cases:
        c = cc[0, 0]
        fmt = _text(c.fmt)
        args = [_arg(x) for x in c.args.ravel()]
        want = [int(t) for t in np.asarray(c.codes, dtype=float).ravel()]
        sz = np.asarray(c.sz, dtype=float).ravel()
        assert _text(c.err) == ""
        got = mltext.sprintf(fmt, *args)
        assert [ord(ch) for ch in got] == want and len(want) == int(sz[1]), (fmt, args, got)


def test_sprintf_named_cases_of_the_review():
    assert mltext.sprintf("%c", 0) == "\x00" and mltext.sprintf("a%cb", 0) == "a\x00b" and mltext.sprintf("%s", 0) == "\x00"
    assert mltext.sprintf("%+u", 5.0) == "5" and mltext.sprintf("% x", 255.0) == "ff" and mltext.sprintf("%+d", 5.0) == "+5"
    assert mltext.sprintf("%#o", 8.0) == "010" and mltext.sprintf("%.0d", 0.0) == "" and mltext.sprintf("%.0d", 1.0) == "1"
    assert mltext.sprintf("\\x41\\101") == "AA"
    assert mltext.sprintf("%*d", -5.0, 42.0) == "   42"
    assert mltext.sprintf("%bx", 1.0) == "3ff0000000000000" and mltext.sprintf("%tx", 1.0) == "3f800000"
    assert mltext.sprintf("%lf", 1.5) == "" and mltext.sprintf("%ld", 5.0) == "5"
    with pytest.raises(ValueError):
        mltext.sprintf("%bd", 1.0)


def test_colon_equals_matlab_in_the_40_edge_cases_and_raises_where_matlab_does():
    """NaN gives one NaN; an infinite end raises MATLAB:pmaxsize; -0:1:2 starts with -0; tiny ends decided by sign."""
    cases = RAW["col"].ravel()
    assert len(cases) == 40
    raised = 0
    for cc in cases:
        c = cc[0, 0]
        a, d, b = (float(np.asarray(getattr(c, k)).ravel()[0]) for k in "adb")
        err = _text(c.err)
        if err:
            with pytest.raises(ValueError, match=err):
                mltext.colon(a, d, b)
            raised += 1
            continue
        got = mltext.colon(a, d, b)
        want = np.asarray(c.v, dtype=float).reshape(-1)
        assert same_bits(got, want) and got.size == int(np.asarray(c.sz, dtype=float).ravel()[1]), (a, d, b)
    assert raised == 3


def test_maxmin_equal_matlabs_in_the_edge_cases_and_a_matrix_raises():
    cases = RAW["mm"].ravel()
    assert len(cases) == 18
    matrices = 0
    for cc in cases:
        c = cc[0, 0]
        x = np.asarray(c.x, dtype=float)
        if sum(1 for t in x.shape if t > 1) > 1:
            matrices += 1
            with pytest.raises(ValueError):
                mltext.mmax(x)
            with pytest.raises(ValueError):
                mltext.mmin(x)
            continue
        for f, v, i in ((mltext.mmax, c.max, c.imax), (mltext.mmin, c.min, c.imin)):
            gv, gi = f(x)
            wv, wi = np.asarray(v, dtype=float).ravel(), np.asarray(i, dtype=float).ravel()
            if wv.size == 0:
                assert gv is None and gi is None
            else:
                assert same_bits(gv, wv[0]) and gi == int(wi[0]), x.ravel()
        assert same_bits(mltext.mmax0(x), np.asarray(c.maxc, dtype=float).ravel()[0])
    assert matrices == 2
    assert mltext.mmax([math.nan, -math.inf]) == (-math.inf, 2)        # was (nan, 1)


# ------------------------------------------------------------------ complex input is refused in all five modules
def test_complex_input_raises_type_error_in_every_module():
    z = np.array([1.0 + 2.0j, 3.0])
    for f in (mlab.msum, mlab.mmean, mlab.mstd, mlab.rowstd, mlab.rowsum, mlab.seqsum):
        with pytest.raises(TypeError):
            f(z)
    with pytest.raises(TypeError):
        mlab.msum_dim(np.array([[1.0 + 1.0j, 2.0], [3.0, 4.0]]), 1)
    with pytest.raises(TypeError):
        mlab.mtimes(z, np.ones(2))
    with pytest.raises(TypeError):
        mlab.lsq(np.ones((3, 2)) * (1 + 1j), np.ones(3))
    with pytest.raises(TypeError):
        mlab.linspace(0.0, 1.0j, 5)
    with pytest.raises(TypeError):
        mlsolve.solve(np.array([[1.0 + 1j, 0.0], [0.0, 1.0]]), [1.0, 1.0])
    for f, args in ((mltext.sprintf, ("%g", 1.0 + 1.0j)), (mltext.colon, (0.0, 1.0j, 3.0)),
                    (mltext.mmax, (z,)), (mltext.mmin, (z,)), (mltext.mmax0, (z,)), (mltext.mat2str, (z,))):
        with pytest.raises(TypeError):
            f(*args)
    for f in (mlinalg.norm3, mlinalg.dot3, mlinalg.sumprod3, mlinalg.cross3, mlinalg.mtimes3, mlinalg.rowtimes3):
        z3 = np.array([1.0, 2.0j, 3.0])
        with pytest.raises(TypeError):
            if f is mlinalg.norm3:
                f(z3)
            elif f is mlinalg.mtimes3:
                f(np.eye(3) * (1 + 1j), np.ones(3))
            elif f is mlinalg.rowtimes3:
                f(np.ones(3), np.eye(3) * (1 + 1j))
            else:
                f(z3, np.ones(3))
    with pytest.raises(TypeError):
        mlmath.sin(np.array([1.0 + 1.0j]))
