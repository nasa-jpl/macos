"""`pymacos.design.mlfzero.fzero` against MATLAB's own `fzero` (ref/mlab/mlab_fzero.mat, REF, made by
ref/mlab/export_mlab_fzero.m): 115 runs on 16 functions, with every point each run evaluated, in order, and what
it returned.  Every comparison is exact: the whole sequence of points and values with `==` (NaN meeting NaN), the
returned x and fval, the exit flag, the three counts, the algorithm, the message, the names of the output's fields;
or, for a refusal, the identifier and the text.  No engine, no MATLAB.

The 16 functions are written by hand as the export writes them (the same products in the same order); `cos` and
`exp` are the MATLAB-exact ones of pymacos.design.mlmath, with ONE stand-in: MATLAB's exp(1) is 2.718281828459045 and
`mlmath.exp(1.0)` is 2.7182818284590455, the one argument of 8,628 recorded for which no rule was found
(tests/test_mlab_edge.py, `test_exp_equals_matlabs_but_for_exp_of_1`).  Four runs of exp(x) - 3x evaluate x = 1, so
the test's function returns MATLAB's value there (the lead's ruling, 2026-12-27; of the 100 distinct arguments the
record holds for that function, x = 1 is the only one where `mlmath` differs).  A division by zero gives Inf as
MATLAB's does."""
import cmath
import math
import os

import pytest
import scipy.io as sio

from pymacos.design.errors import DesignError
from pymacos.design.mlfzero import fzero
from pymacos.design.mlmath import _cos, _exp

_REF = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref", "mlab", "mlab_fzero.mat")
REF = sio.loadmat(_REF, squeeze_me=True, struct_as_record=False)["REF"]
RUNS = list(REF.runs)

FUN_TEXT = ["@(x)x*x*x-2*x-5", "@(x)(x-1)*(x+2)*(x-0.3)", "@(x)1/x-3", "@(x)x*x-2", "@(x)sqrt(x)-1.3",
            "@(x)x*x*x*x-10*x+1", "@(x)x/(1+x*x)-0.25", "@(x)(x-2)*(x-2)*(x-2)", "@(x)1e6*(x-0.123456789)",
            "@(x)1e-9*(x*x-3)", "@(x)cos(x)-x", "@(x)exp(x)-3*x", "@(x)x*x+1", "@(x)1/(x-1)", "@(x)x",
            "@(x)(x-1e-3)*(x-1e-3)*(x-1e-3)+1e-12"]


def _div(a, b):
    """a/b as MATLAB divides: a zero divisor gives +-Inf (NaN for 0/0)."""
    if b == 0:
        if a == 0 or a != a:
            return float("nan")
        return math.copysign(math.inf, a) * math.copysign(1.0, b)
    return a / b


def _sqrt_m1p3(x):
    return cmath.sqrt(x) - 1.3 if x < 0 else math.sqrt(x) - 1.3        # a complex value for negative x


def _exp_ml(x):
    return 2.718281828459045 if x == 1.0 else _exp(x)                   # MATLAB's exp(1): see the module docstring


FUN = [lambda x: x * x * x - 2 * x - 5,
       lambda x: (x - 1) * (x + 2) * (x - 0.3),
       lambda x: _div(1, x) - 3,
       lambda x: x * x - 2,
       _sqrt_m1p3,
       lambda x: x * x * x * x - 10 * x + 1,
       lambda x: x / (1 + x * x) - 0.25,
       lambda x: (x - 2) * (x - 2) * (x - 2),
       lambda x: 1e6 * (x - 0.123456789),
       lambda x: 1e-9 * (x * x - 3),
       lambda x: _cos(x) - x,
       lambda x: _exp_ml(x) - 3 * x,
       lambda x: x * x + 1,
       lambda x: _div(1, x - 1),
       lambda x: x,
       lambda x: (x - 1e-3) * (x - 1e-3) * (x - 1e-3) + 1e-12]


def _same(a, b):
    """== with NaN meeting NaN (a complex number compares by both parts)."""
    a, b = complex(a), complex(b)
    for p, q in ((a.real, b.real), (a.imag, b.imag)):
        if not (p == q or (p != p and q != q)):
            return False
    return True


def _empty(v):
    import numpy as np
    return isinstance(v, np.ndarray) and v.size == 0


def _x0(r):
    import numpy as np
    x0 = np.asarray(r.x0)
    return [float(v) for v in x0] if x0.ndim else float(x0)


def _call(k):
    r = RUNS[k]
    rec = []
    try:
        res = fzero(FUN[int(r.fun) - 1], _x0(r), record=rec)
    except DesignError as e:
        res = e
    return res, rec


_CACHE = {}


def call(k):
    if k not in _CACHE:
        _CACHE[k] = _call(k)
    return _CACHE[k]


def test_the_sixteen_functions_are_these():
    assert list(REF.fun) == FUN_TEXT and len(FUN) == 16
    assert len(RUNS) == 115


def test_the_record_holds_every_kind_of_exit():
    kinds = {}
    for r in RUNS:
        key = "refused" if not _empty(r.err) else int(r.exitflag)
        kinds[key] = kinds.get(key, 0) + 1
    assert kinds == {1: 92, -5: 6, -3: 3, -4: 1, -6: 2, "refused": 11}


@pytest.mark.parametrize("k", range(115))
def test_the_whole_path_and_the_result_equal_matlabs(k):
    r = RUNS[k]
    res, rec = call(k)
    import numpy as np
    xs = np.atleast_1d(r.xs)
    fs = np.atleast_1d(r.fs)
    assert len(rec) == len(xs), "%d points, MATLAB evaluated %d" % (len(rec), len(xs))
    for i, ((x, f), xe, fe) in enumerate(zip(rec, xs, fs)):
        assert _same(x, xe), (k, i, "x", x, xe)
        assert _same(f, fe), (k, i, "f", f, fe)
    if not _empty(r.err):
        assert isinstance(res, DesignError), "MATLAB refused with %s" % r.err.id
        assert res.identifier == str(r.err.id)
        assert str(res) == str(r.err.msg)
        return
    assert not isinstance(res, DesignError), "refused: %s" % res
    x, fval, flag, out = res
    assert _same(x, float("nan") if _empty(r.x) else r.x) and _same(fval, float("nan") if _empty(r.fval) else r.fval)
    assert flag == int(r.exitflag)
    assert list(out) == [str(n) for n in np.atleast_1d(r.outfields)]
    assert out["iterations"] == int(r.iterations)
    assert out["funcCount"] == int(r.funcCount)
    if "intervaliterations" in out:
        assert out["intervaliterations"] == int(r.intervaliterations)
    assert out["algorithm"] == str(r.algorithm)
    assert out["message"] == str(r.message)


# ---- a hand test (not compared with MATLAB) ---------------------------------------------------------------------
def test_a_known_zero_from_a_scalar_start_and_from_an_interval():
    # not compared with MATLAB: x^2 - 4 has its zero at 2 exactly
    g = lambda x: x * x - 4.0
    for x0 in (3.0, -5.0, 0.0, 2.5):
        x, fval, flag, out = fzero(g, x0)
        assert flag == 1 and abs(abs(x) - 2.0) < 4 * 2.2e-16 * 2 and abs(fval) < 1e-14
    x, fval, flag, out = fzero(g, [0.0, 5.0])
    assert flag == 1 and abs(x - 2.0) < 4 * 2.2e-16 * 2 and out["intervaliterations"] == 0
    x, fval, flag, out = fzero(g, [5.0, 0.0])                    # an unsorted pair is as good
    assert flag == 1 and abs(x - 2.0) < 4 * 2.2e-16 * 2


def test_a_zero_at_the_start_costs_one_evaluation():
    # not compared with MATLAB beyond the stored runs 94 to 100: the shape of the exit
    rec = []
    x, fval, flag, out = fzero(lambda x: x - 3.0, 3.0, record=rec)
    assert (x, fval, flag, out["funcCount"], out["iterations"]) == (3.0, 0.0, 1, 1, 0) and len(rec) == 1
