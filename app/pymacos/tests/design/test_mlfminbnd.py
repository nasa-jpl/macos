"""`pymacos.design.mlfminbnd.fminbnd` against MATLAB's own `fminbnd` (ref/mlab/mlab_fminbnd.mat, REF, made by
ref/mlab/export_mlab_fminbnd.m): 79 runs on 15 functions, with every point each run evaluated, in order, and what
it returned.  Every comparison is exact: the whole sequence of points and values with `==` (a complex value by both
parts), the returned x and fval, the exit flag, the counts, the algorithm and the message; or, for a refusal, the
identifier.  No engine, no MATLAB.

The 15 functions are written by hand as the export writes them (the same products in the same order); `cos` and
`exp` are the MATLAB-exact ones of pymacos.design.mlmath.  A division by zero gives Inf as MATLAB's does."""
import cmath
import math
import os

import numpy as np
import pytest
import scipy.io as sio

from pymacos.design.errors import DesignError
from pymacos.design.mlfminbnd import fminbnd
from pymacos.design.mlmath import _cos, _exp

_REF = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref", "mlab", "mlab_fminbnd.mat")
REF = sio.loadmat(_REF, squeeze_me=True, struct_as_record=False)["REF"]
RUNS = list(REF.runs)

FUN_TEXT = ["@(x)(x-2)*(x-2)+1", "@(x)x*x*x-2*x-5", "@(x)x*x*x*x-10*x+1", "@(x)1/x+x", "@(x)sqrt(x)-0.4*x",
            "@(x)x/(1+x*x)", "@(x)cos(x)+0.1*x", "@(x)exp(x)-3*x", "@(x)abs(x-0.3)", "@(x)x", "@(x)-x",
            "@(x)1e6*(x-0.123456789)*(x-0.123456789)", "@(x)1e-9*(x*x-3*x)", "@(x)(x-1)*(x-1)*(x-1)*(x-1)",
            "@(x)0*x+2"]


def _div(a, b):
    """a/b as MATLAB divides: a zero divisor gives +-Inf (NaN for 0/0)."""
    if b == 0:
        if a == 0 or a != a:
            return float("nan")
        return math.copysign(math.inf, a) * math.copysign(1.0, b)
    return a / b


def _sqrt_m(x):
    if isinstance(x, complex) or x < 0:                                      # complex for a negative x, and from
        return cmath.sqrt(x) - 0.4 * x                                       # then on for the complex points
    return math.sqrt(x) - 0.4 * x


FUN = [lambda x: (x - 2) * (x - 2) + 1,
       lambda x: x * x * x - 2 * x - 5,
       lambda x: x * x * x * x - 10 * x + 1,
       lambda x: _div(1, x) + x,
       _sqrt_m,
       lambda x: x / (1 + x * x),
       lambda x: _cos(x) + 0.1 * x,
       lambda x: _exp(x) - 3 * x,
       lambda x: abs(x - 0.3),
       lambda x: x,
       lambda x: -x,
       lambda x: 1e6 * (x - 0.123456789) * (x - 0.123456789),
       lambda x: 1e-9 * (x * x - 3 * x),
       lambda x: (x - 1) * (x - 1) * (x - 1) * (x - 1),
       lambda x: 0 * x + 2]


def _same(a, b):
    """== with NaN meeting NaN (a complex number compares by both parts)."""
    a, b = complex(a), complex(b)
    for p, q in ((a.real, b.real), (a.imag, b.imag)):
        if not (p == q or (p != p and q != q)):
            return False
    return True


def _empty(v):
    return isinstance(v, np.ndarray) and v.size == 0


def _opt(v):
    return None if np.isnan(v) else v


def _call(k):
    r = RUNS[k]
    kw = {}
    if _opt(r.tolx) is not None:
        kw["tolx"] = float(r.tolx)
    if _opt(r.maxfun) is not None:
        kw["max_fun_evals"] = int(r.maxfun)
    if _opt(r.maxiter) is not None:
        kw["max_iter"] = int(r.maxiter)
    rec = []
    try:
        res = fminbnd(FUN[int(r.fun) - 1], float(r.a), float(r.b), record=rec, **kw)
    except DesignError as e:
        res = e
    return res, rec


def test_the_fifteen_functions_are_these():
    assert list(REF.fun) == FUN_TEXT and len(FUN) == 15
    assert len(RUNS) == 79


def test_the_record_holds_every_kind_of_exit():
    kinds = {}
    for r in RUNS:
        key = "refused" if not _empty(r.err) else int(r.exitflag)
        kinds[key] = kinds.get(key, 0) + 1
    assert kinds == {1: 73, 0: 3, -2: 1, "refused": 2}


@pytest.mark.parametrize("k", range(79))
def test_the_whole_path_and_the_result_equal_matlabs(k):
    r = RUNS[k]
    res, rec = _call(k)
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
    if _empty(r.x):
        assert x is None and fval is None and _empty(r.fval)
    else:
        assert _same(x, r.x) and _same(fval, r.fval)
    assert flag == int(r.exitflag)
    assert list(out) == ["iterations", "funcCount", "algorithm", "message"]
    assert out["iterations"] == int(r.iterations)
    assert out["funcCount"] == int(r.funcCount)
    assert out["algorithm"] == str(r.algorithm)
    assert out["message"] == str(r.message)


# ---- hand tests (not compared with MATLAB) -----------------------------------------------------------------------
def test_a_parabola_is_found_and_the_round_trip_is_short():
    x, fval, flag, out = fminbnd(lambda t: (t - 0.7) * (t - 0.7) + 3.0, -2.0, 5.0, tolx=1e-8)
    assert flag == 1 and abs(x - 0.7) < 1e-7 and abs(fval - 3.0) < 1e-12
    assert out["funcCount"] == out["iterations"] + 1


def test_a_limit_on_evaluations_stops_the_run_with_exit_zero():
    x, fval, flag, out = fminbnd(lambda t: math.cos(t) + 0.1 * t, 0.0, 6.0, tolx=1e-10, max_fun_evals=3)
    assert flag == 0 and out["funcCount"] == 3 and "MaxFunEvals" in out["message"]
