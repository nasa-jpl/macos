"""`pymacos.design.mlmath` against MATLAB's own numbers (ref/mlab/mlab_trig.mat and ref/mlab/mlab_small.mat, made by
ref/mlab/export_mlab_trig.m and export_mlab_small.m).  Every comparison is exact (`==`, NaN meeting NaN, the sign of
a zero checked).  Each function is also run through Python's `math` (or the obvious composition) to show that the
record can tell the two apart: the library's last bit is wrong in a share of the cases, so a test that passed with
`math` would prove nothing."""
import math
import os
import platform
import random
import struct
import sys
from fractions import Fraction

import numpy as np
import pytest
import scipy.io as sio

from pymacos.design import mlmath

_REF = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref", "mlab")
TR = sio.loadmat(os.path.join(_REF, "mlab_trig.mat"), squeeze_me=True, struct_as_record=False)["S"]
SM = sio.loadmat(os.path.join(_REF, "mlab_small.mat"), squeeze_me=True, struct_as_record=False)["S"]

PI = math.pi


def _cat(*a):
    return np.concatenate([np.atleast_1d(np.asarray(v, dtype=float)) for v in a])


def _same(a, b):
    """Equal to the last bit: == with NaN meeting NaN, and zeros of the same sign."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    eq = (a == b) & (np.signbit(a) == np.signbit(b))
    return eq | (np.isnan(a) & np.isnan(b))


def _apply(f, *args):
    return np.array([f(*[float(v) for v in t]) for t in zip(*args)], dtype=float)


def _full(n, v):
    return np.full(n, v, dtype=float)


_p = np.asarray(TR.p, dtype=float)
_ang = _cat(TR.a, SM.ang)
_c = _cat(TR.c, SM.c)
_u = _cat(TR.u, SM.x)
_yy = _cat(TR.y, SM.y)
_xx = _cat(TR.v, SM.x)

# name: (mlmath function, argument arrays, MATLAB's results, Python's math or the obvious composition, minimum
#        number of cases in which Python's version must differ from MATLAB's)
CASES = {
    "hypot": (mlmath.hypot, (_cat(TR.y, SM.A[0]), _cat(TR.v, SM.A[1])), _cat(TR.hypot_yv, SM.hyp),
              math.hypot, 100),
    "sin": (mlmath.sin, (TR.x,), TR.sin_x, math.sin, 50),
    "cos": (mlmath.cos, (TR.x,), TR.cos_x, math.cos, 50),
    "tan": (mlmath.tan, (TR.x,), TR.tan_x, math.tan, 50),
    "sin_deg2rad": (mlmath.sin, (SM.ang * (PI / 180),), SM.sin_a, math.sin, 10),
    "tan_deg2rad": (mlmath.tan, (SM.ang * (PI / 180),), SM.tan_a, math.tan, 10),
    "asin": (mlmath.asin, (TR.c,), TR.asin_c, math.asin, 50),
    "acos": (mlmath.acos, (_cat(TR.c, SM.c),), _cat(TR.acos_c, SM.acos_c), math.acos, 100),
    "atan": (mlmath.atan, (_cat(TR.u, SM.x),), _cat(TR.atan_u, SM.atan_x), math.atan, 10),
    "atan2": (mlmath.atan2, (_cat(TR.y, SM.y), _cat(TR.v, SM.x)), _cat(TR.atan2_yv, SM.atan2_yx),
              math.atan2, 300),
    "exp": (mlmath.exp, (TR.e,), TR.exp_e, math.exp, 100),
    "expm1": (mlmath.expm1, (TR.e,), TR.expm1_e, math.expm1, 1),
    # log: the platform's math.log is not told apart here (it equals MATLAB's on Linux x86-64 and not on every machine)
    "log": (mlmath.log, (_p,), TR.log_p, None, None),
    "log2": (mlmath.log2, (_p,), TR.log2_p, math.log2, 3),
    "power_1.5": (mlmath.power, (_p, _full(_p.size, 1.5)), TR.pow15_p, math.pow, 300),
    "power_1/3": (mlmath.power, (_p, _full(_p.size, 1.0 / 3.0)), TR.pow13_p, math.pow, 100),
    # x.^2 and x.^0.5 already equal x*x and sqrt(x) (math.pow raises on the overflow): no need of the module there,
    # the cases only check that power keeps them
    "power_2": (mlmath.power, (_p, _full(_p.size, 2.0)), TR.pow2_p, None, None),
    "power_0.5": (mlmath.power, (_p, _full(_p.size, 0.5)), TR.powh_p, None, None),
    "sind": (mlmath.sind, (_ang,), _cat(TR.sind_a, SM.sind_a), lambda a: math.sin(a * (PI / 180)), 500),
    "cosd": (mlmath.cosd, (_ang,), _cat(TR.cosd_a, SM.cosd_a), lambda a: math.cos(a * (PI / 180)), 500),
    "tand": (mlmath.tand, (_ang,), _cat(TR.tand_a, SM.tand_a),
             lambda a: math.tan(a * (PI / 180)) if a % 180 != 90 else math.inf, 500),
    "asind": (mlmath.asind, (_c,), _cat(TR.asind_c, SM.asind_c), lambda c: math.asin(c) * (180 / PI), 500),
    "acosd": (mlmath.acosd, (_c,), _cat(TR.acosd_c, SM.acosd_c), lambda c: math.acos(c) * (180 / PI), 500),
    "atand": (mlmath.atand, (_u,), _cat(TR.atand_u, SM.atand_x), lambda u: math.atan(u) * (180 / PI), 500),
    "atan2d": (mlmath.atan2d, (_yy, _xx), _cat(TR.atan2d_yv, SM.atan2d_yx),
               lambda y, x: math.atan2(y, x) * (180 / PI), 500),
}


def _python_values(ref, args):
    out = []
    for t in zip(*args):
        try:
            out.append(ref(*[float(v) for v in t]))
        except (ValueError, OverflowError, ZeroDivisionError):
            out.append(math.nan)
    return np.array(out, dtype=float)


@pytest.mark.parametrize("name", sorted(CASES))
def test_every_recorded_case_equals_matlabs(name):
    f, args, want, _ref, _n = CASES[name]
    want = np.asarray(want, dtype=float)
    got = _apply(f, *args)
    assert got.shape == want.shape and want.size >= 3000
    bad = np.nonzero(~_same(got, want))[0]
    assert bad.size == 0, "%s: %d of %d differ from MATLAB's, the first at argument %r (%r against %r)" % (
        name, bad.size, want.size, [float(a[bad[0]]) for a in args], got[bad[0]], want[bad[0]])


@pytest.mark.parametrize("name", sorted(CASES))
def test_pythons_math_is_not_matlabs(name):
    """Why the module exists: Python's own function gives another last bit in a share of the cases."""
    f, args, want, ref, nmin = CASES[name]
    if ref is None:
        pytest.skip("no count of Python's own function is held for this one (see the comment in CASES)")
    want = np.asarray(want, dtype=float)
    differ = int((~_same(_python_values(ref, args), want)).sum())
    assert differ >= nmin, "%s: Python's version differs in only %d cases" % (name, differ)


def test_exact_angles_of_the_degree_forms():
    """MATLAB's exact values at multiples of 30 and 90 degrees (in every turn), with MATLAB's signed zeros."""
    s = mlmath.sind
    c = mlmath.cosd
    t = mlmath.tand
    assert s(30.0) == 0.5 and s(150.0) == 0.5 and s(-210.0) == 0.5 and s(-30.0) == -0.5
    assert c(60.0) == 0.5 and c(300.0) == 0.5 and c(120.0) == -0.5
    assert s(90.0) == 1.0 and s(450.0) == 1.0 and s(270.0) == -1.0
    assert c(90.0) == 0.0 and math.copysign(1.0, c(90.0)) == 1.0 and c(180.0) == -1.0 and c(360.0) == 1.0
    assert math.copysign(1.0, s(180.0)) == 1.0 and math.copysign(1.0, s(-180.0)) == -1.0
    assert t(45.0) == 1.0 and t(135.0) == -1.0 and t(90.0) == math.inf and t(-90.0) == -math.inf
    assert math.copysign(1.0, t(180.0)) == -1.0 and math.copysign(1.0, t(-540.0)) == 1.0
    assert mlmath.acosd(1.0) == 0.0 and mlmath.acosd(-1.0) == 180.0 and mlmath.acosd(0.0) == 90.0
    assert mlmath.asind(1.0) == 90.0 and mlmath.asind(-1.0) == -90.0 and mlmath.atand(math.inf) == 90.0
    assert mlmath.atan2d(1.0, 1.0) == 45.0 and mlmath.atan2d(-1.0, -1.0) == -135.0


def test_arrays_come_back_as_arrays_of_the_same_shape_element_by_element():
    x = np.array([[0.1, 0.5, 100.0], [1e10, -3.0, 0.0]])
    for name in ("sin", "cos", "tan", "exp", "atan", "sind", "cosd", "atand", "expm1"):
        f = getattr(mlmath, name)
        y = f(x)
        assert isinstance(y, np.ndarray) and y.shape == x.shape and y.dtype == float
        for i in range(2):
            for j in range(3):
                assert _same(y[i, j], f(float(x[i, j])))
    h = mlmath.hypot(x, 2.0)
    assert h.shape == x.shape and _same(h[0, 1], mlmath.hypot(0.5, 2.0))
    a = mlmath.atan2(x, -x + 1.0)
    assert a.shape == x.shape and _same(a[1, 1], mlmath.atan2(-3.0, 4.0))
    assert type(mlmath.sin(0.5)) is float


def test_large_arguments_use_the_multiword_reduction():
    """The record goes to 1e22 (the edge record to 1e300: test_mlab_edge.py); the same routine agrees with Python's
    to within ONE ulp at these arguments (measured: the largest difference is exactly one ulp, `tan(1e22)` and
    `cos(-7.5e50)`)."""
    far = 0
    for x in (1e22, 1e30, 1e100, 1e300, 2.0 ** 1000, -7.5e50):
        for f, g in ((mlmath.sin, math.sin), (mlmath.cos, math.cos), (mlmath.tan, math.tan)):
            d = abs(f(x) - g(x))
            assert d <= math.ulp(g(x)), (f.__name__, x)
            far += d > 0
    if sys.platform == "linux" and platform.machine() == "x86_64":     # a count of the platform's own library (the Mac: 4)
        assert far == 2


def test_log_special_values_and_the_pieces_of_arms_routine():
    """1 -> +0, 0 and -0 -> -Inf, Inf -> Inf, a NaN of either sign -> NaN, a negative real raises (MATLAB's is
    complex), the smallest subnormal; log(2) is the double 0x1.62e42fefa39efp-1.  Hand values, not from a MATLAB
    record (the record test below holds the routine's two branches)."""
    inf = math.inf
    assert mlmath.log(1.0) == 0.0 and math.copysign(1.0, mlmath.log(1.0)) == 1.0
    assert mlmath.log(0.0) == -inf and mlmath.log(-0.0) == -inf and mlmath.log(inf) == inf
    assert math.isnan(mlmath.log(math.nan))
    negnan = struct.unpack('<d', struct.pack('<Q', 0xfff8000000000000))[0]       # what inf - inf gives on x86
    assert math.isnan(mlmath.log(negnan)) and math.isnan(mlmath.log(-math.nan))
    for bad in (-1.0, -inf, -5e-324):
        with pytest.raises(ValueError):
            mlmath.log(bad)
    assert mlmath.log(5e-324) == -744.4400719213812               # the smallest subnormal (scaled by 2**52 inside)
    assert mlmath.log(2.0).hex() == "0x1.62e42fefa39efp-1" and mlmath._LN2 == mlmath.log(2.0)
    assert mlmath.log(math.e) == 1.0 and mlmath.log(0.5) == -mlmath.log(2.0)
    assert len(mlmath._LOG_TAB) == 128 and len(mlmath._LOG_B) == 11 and len(mlmath._LOG_A) == 5


def test_log_fma_without_math_fma_is_the_same_double():
    """The fused r = fma(z, invc, -1) is math.fma where Python has it and an exact Fraction sum otherwise: the same
    double, also where the plain product-then-sum is not.  Needs math.fma to compare with (Python 3.13)."""
    if not hasattr(math, "fma"):
        pytest.skip("this Python has no math.fma to compare the exact fallback with")
    rnd = random.Random(7)
    differ = 0
    for _ in range(3000):
        z = rnd.uniform(0.7, 1.4)
        invc = mlmath._LOG_TAB[rnd.randrange(128)][0]
        want = math.fma(z, invc, -1.0)
        assert mlmath._fma_exact(z, invc, -1.0) == want and mlmath._fma is math.fma
        differ += want != z * invc - 1.0
    assert differ > 100            # the fusing matters: the unfused value differs in a share of the cases


def test_special_values():
    nan, inf = math.nan, math.inf
    assert math.isnan(mlmath.sin(inf)) and math.isnan(mlmath.cos(nan))
    with pytest.raises(ValueError):                 # MATLAB's asin(1.5) is complex: no silent NaN
        mlmath.asin(1.5)
    assert mlmath.exp(inf) == inf and mlmath.exp(-inf) == 0.0 and mlmath.exp(710.0) == inf
    assert mlmath.expm1(-inf) == -1.0 and mlmath.log2(0.0) == -inf and mlmath.log2(8.0) == 3.0
    assert mlmath.atan2(inf, inf) == 0.7853981633974483      # pi/4, the double nearest it (MATLAB's atan2(Inf, Inf))
    assert math.isnan(mlmath.hypot(inf, nan)) and math.isnan(mlmath.hypot(nan, inf))      # fdlibm and C99: Inf
    assert math.isnan(mlmath.sind(inf))
    with pytest.raises(ValueError):                 # MATLAB: complex
        mlmath.power(-8.0, 1.0 / 3.0)


def test_a_list_is_taken_and_a_complex_number_is_refused():
    got = mlmath.sin([0.5, 1.0, 2.0])
    assert isinstance(got, np.ndarray) and got.shape == (3,)
    assert all(_same(got[i], mlmath.sin(v)) for i, v in enumerate((0.5, 1.0, 2.0)))
    assert mlmath.hypot([3.0, 5.0], 4.0).tolist() == [5.0, mlmath.hypot(5.0, 4.0)]
    for f, args in ((mlmath.sin, (1.0 + 1.0j,)), (mlmath.exp, (np.array([1.0, 2.0 + 1.0j]),)),
                    (mlmath.hypot, (3.0, np.complex128(4.0))), (mlmath.power, ([1.0 + 0.0j], 2.0)),
                    (mlmath.atan2d, (1.0j, 1.0))):
        with pytest.raises(TypeError):
            f(*args)


def test_log_and_log2_equal_matlabs_in_the_142309_arguments_of_the_log_record():
    """ref/mlab/mlab_log.mat: the record made to decide what the two earlier ones could not (which products of the
    routine are fused, and its polynomial near 1).  Every 5th argument through the exact fallback of the fused
    operation too."""
    import os
    import scipy.io
    here = os.path.dirname(os.path.abspath(__file__))
    S = scipy.io.loadmat(os.path.join(here, "ref", "mlab", "mlab_log.mat"), squeeze_me=True,
                         struct_as_record=False)["S"]
    x = np.asarray(S.x, dtype=float)
    assert x.size == 142309
    got = np.array([mlmath._log(float(v)) for v in x])
    ref = np.asarray(S.log, dtype=float)
    assert np.array_equal(got, ref) and np.array_equal(np.signbit(got), np.signbit(ref))
    got2 = np.array([mlmath._log2(float(v)) for v in x])
    assert np.array_equal(got2, np.asarray(S.log2, dtype=float))
    near = (x > 1 - 2.0 ** -4) & (x < 1 + 2.0 ** -4)
    assert int(np.count_nonzero(near)) > 40000               # the branch near 1 is really reached
    keep = mlmath._fma
    mlmath._fma = mlmath._fma_exact
    try:
        got3 = np.array([mlmath._log(float(v)) for v in x[::5]])
    finally:
        mlmath._fma = keep
    assert np.array_equal(got3, ref[::5])


def test_log_equals_the_c_library_it_was_read_from_on_linux_x86_64():
    """`_log` was written from the machine code of glibc's log on Linux x86-64 (the routine MATLAB's log equals).
    There, and only there, Python's math.log IS that routine: 200,000 random arguments, 80,000 of them within 1/16
    of 1.  A fact about one C library, so not asserted elsewhere (the record test above holds on every machine)."""
    if not (sys.platform == "linux" and platform.machine() == "x86_64"):
        pytest.skip("math.log is the routine `_log` was read from only on Linux x86-64")
    rnd = random.Random(20261227)
    X = ([rnd.uniform(1 - 2.0 ** -4, 1 + 2.0 ** -4) for _ in range(80000)] + [rnd.uniform(0.5, 2.0) for _ in range(60000)]
         + [10.0 ** rnd.uniform(-300, 300) for _ in range(60000)])
    wrong = [v for v in X if mlmath._log(v) != math.log(v)]
    assert wrong == []
