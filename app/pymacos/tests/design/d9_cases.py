"""Step D9b: the record of the small design functions (ref/d9/d9b_ref.mat, made by ref/d9/export_d9b.m) as the tests
read it, and the helpers they share.

scipy reads MATLAB's whole numbers as small integer types and a one-element cell as its content; the helpers undo
that.  Real numbers and text are compared with == (`exact`).  Complex numbers are compared with `near_complex` (a
bound documented there) and every complex or complex-derived value is also COUNTED (`tally`): how many are equal
to MATLAB's to the last bit, and the largest relative difference.  The count is printed at the end of a module
(run pytest with -s)."""
import math
import os
import sys

import numpy as np
import pytest
import scipy.io

HERE = os.path.dirname(os.path.abspath(__file__))
from where import REF, SRC, TEMPLATES  # noqa: E402
PYDIR = SRC
for _p in (PYDIR, HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

REFDIR = os.path.join(REF, "d9")
EPS = 2.220446049250313e-16
TINY = float(np.finfo(float).tiny)


def load_ref():
    return scipy.io.loadmat(os.path.join(REFDIR, "d9b_ref.mat"), squeeze_me=True, struct_as_record=False)["REF"]


def L(x):
    """A MATLAB cell as a list."""
    if isinstance(x, np.ndarray):
        return list(x.reshape(-1)) if x.size else []
    return [x]


def txt(x):
    if isinstance(x, np.ndarray):
        return "" if x.size == 0 else str(x.reshape(-1)[0])
    return str(x)


def vec(x):
    return np.atleast_1d(np.asarray(x)).reshape(-1)


def is_empty(x):
    return isinstance(x, np.ndarray) and x.size == 0


def refused(c):
    """True when the record's case holds an error (its `err` is a struct, not []))."""
    return not is_empty(c.err)


def exact(a, b, what=""):
    """Real numbers equal with == (a NaN meets a NaN); shapes equal."""
    a = np.atleast_1d(np.asarray(a, dtype=float))
    b = np.atleast_1d(np.asarray(b, dtype=float))
    assert a.shape == b.shape, "%s: shape %s vs %s" % (what, a.shape, b.shape)
    assert np.array_equal(a, b, equal_nan=True), "%s: %r vs MATLAB %r" % (what, a, b)


ATOL_COMPLEX = 4e-15


def _part_ok(x, y):
    """One real part of a pair: a NaN meets only a NaN, an infinity only the same infinity, a finite number is
    compared by ATOL_COMPLEX."""
    if x != x or y != y:
        return x != x and y != y
    if math.isinf(x) or math.isinf(y):
        return x == y
    return abs(x - y) <= ATOL_COMPLEX


def near_complex(a, b, what=""):
    """A result of thinfilm_rt's COMPLEX arithmetic (one of rs, ts, rp, tp, Rs, Ts, Rp, Tp) against MATLAB's:
    the real parts and the imaginary parts are compared separately, each by `_part_ok` (a NaN meets only a NaN, an
    infinity only the same infinity, a finite part must agree within ATOL_COMPLEX = 4e-15, absolute); the kind must
    agree: a value MATLAB stores complex (non-zero imaginary part) must not be real in Python, and a value MATLAB
    stores real must have an imaginary part of exactly zero in Python.

    The bound is the lead's ruling, 2026-12-27, measured again the same day over the 46 accepted cases of the record:
    the largest absolute difference is 1.2e-15 (`tp` of a lossy quarter-wave stack at 45 degrees, where |tp| is
    0.99); by field `tp` 1.2e-15, `Rp` 4.4e-16, `Ts` 3.3e-16, `Tp` 3.3e-16, `rs` 2.5e-16, `rp` 2.2e-16, `Rs`
    2.2e-16, `ts` 3.1e-17.  The bound is about three times the largest.  Measured on the Linux machine only.
    Python's complex product, quotient, square root, sine and cosine are not MATLAB's to the last bit and the
    package has no record of MATLAB's.  What the bound does NOT do: where MATLAB's value is itself rounding residue
    (the p reflectance at the lossless design point, about 1e-17) it compares no digits, only that Python's is as
    small.  These are analysis numbers: no prescription text depends on them (a stack's indices and thicknesses
    come from real arithmetic and are exact).  Fix list B48."""
    b_cx = bool(np.iscomplexobj(b)) and complex(b).imag != 0
    a_c, b_c = complex(a), complex(b)
    if b_cx and not isinstance(a, complex):
        raise AssertionError("%s: MATLAB complex %r, Python real %r" % (what, b_c, a))
    if not b_cx and a_c.imag != 0:
        raise AssertionError("%s: MATLAB real %r, Python imaginary part %r" % (what, b_c.real, a_c.imag))
    if not (_part_ok(a_c.real, b_c.real) and _part_ok(a_c.imag, b_c.imag)):
        raise AssertionError("%s: %r vs MATLAB %r (|diff| %.3g)" % (what, a_c, b_c, abs(a_c - b_c)))


def check_err(exc, rec):
    """A DesignError against a stored {id, msg}: identifier and message equal."""
    assert exc.identifier == txt(rec.id), (exc.identifier, txt(rec.id))
    assert str(exc) == txt(rec.msg), (str(exc), txt(rec.msg))


# ---- the count of complex values equal to MATLAB's ------------------------------------------------------------------
TALLY = {}


def _same(x, y):
    return x == y or (x != x and y != y)


def tally(group, field, case, a, b, py_complex):
    """Count one value: `a` Python's, `b` MATLAB's (real or complex), `py_complex` whether Python's arithmetic for it
    was complex (a Python complex object)."""
    a, b = complex(a), complex(b)
    eq = _same(a.real, b.real) and _same(a.imag, b.imag)
    rel = 0.0
    if not eq:
        d = abs(a - b)
        rel = d / abs(b) if abs(b) > 0 else math.inf
        if d != d:
            rel = math.inf
    T = TALLY.setdefault(group, {}).setdefault(field, {"n": 0, "eq": 0, "cx": 0, "cx_eq": 0, "rel": 0.0, "worst": None})
    T["n"] += 1
    T["eq"] += int(eq)
    if py_complex:
        T["cx"] += 1
        T["cx_eq"] += int(eq)
    if rel > T["rel"]:
        T["rel"] = rel
        T["worst"] = case


@pytest.fixture(scope="module", autouse=True)
def d9_tally_report(request):
    yield
    group = request.module.__name__
    T = TALLY.get(group, {})
    if not T:
        return
    print("\nMEASUREMENT (%s): field, values, exactly equal, of them complex-arithmetic (equal), largest rel diff "
          "(case)" % group)
    for f, t in T.items():
        print("  %-8s %3d %3d   %3d (%3d)   %.3e (%s)" % (f, t["n"], t["eq"], t["cx"], t["cx_eq"], t["rel"], t["worst"]))


RT_FIELDS = ["rs", "ts", "Rs", "Ts", "eta0s", "etasubs", "rp", "tp", "Rp", "Tp", "eta0p", "etasubp"]
_AMPL = ["rs", "ts", "eta0s", "etasubs", "rp", "tp", "eta0p", "etasubp"]


_ADMIT = ["eta0s", "etasubs", "eta0p", "etasubp"]
_NEAR = ["rs", "ts", "rp", "tp", "Rs", "Ts", "Rp", "Tp"]


def same_kind_exact(a, b, what):
    """An admittance: real against real, complex against complex, real and imaginary parts compared with ==
    (a NaN meets a NaN)."""
    assert isinstance(a, complex) == bool(np.iscomplexobj(b)), \
        "%s: Python %r vs MATLAB %r (not the same kind)" % (what, a, b)
    a, b = complex(a), complex(b)
    assert _same(a.real, b.real) and _same(a.imag, b.imag), "%s: %r vs MATLAB %r" % (what, a, b)


def compare_rt(group, label, out, R):
    """The dict of `thinfilm_rt` against a stored output struct.  Fields in MATLAB's order.  The four admittances
    are compared with == (same kind) in every case.  When Python's arithmetic of the case was entirely real (no
    Python complex among the amplitudes and admittances, so R and T come from real numbers too) the other eight are
    compared with == and MATLAB's must be real.  Otherwise those eight (rs, ts, rp, tp, Rs, Ts, Rp, Tp, the fields of
    the complex matrix product) go through `near_complex` and the count."""
    assert list(out.keys()) == RT_FIELDS == list(R._fieldnames)
    real_case = all(not isinstance(out[f], complex) for f in _AMPL)
    for f in RT_FIELDS:                                   # count first, so that a failure does not hide the rest
        tally(group, f, label, out[f], getattr(R, f), not real_case)
    for f in RT_FIELDS:
        a, b = out[f], getattr(R, f)
        what = "%s %s" % (label, f)
        if f in _ADMIT:
            same_kind_exact(a, b, what)
        elif real_case:
            assert np.isrealobj(b), what + ": MATLAB complex, Python real arithmetic"
            assert not isinstance(a, complex), what
            exact(a, b, what)
        else:
            near_complex(a, b, what)


def getattr_lambda(c):
    """The stored wavelength of a thinfilm case (the field is called `lambda`)."""
    return getattr(c, "lambda")
