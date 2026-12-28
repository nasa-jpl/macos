"""`pymacos.design.neldermead.fminsearch` against MATLAB's own `fminsearch` (ref/d5/d5_freeform.mat, REF.nm): fourteen
searches on five closed-form functions, with every step the output function recorded (the iteration, the count of
evaluations, the best value, the kind of step and the best point) and what fminsearch returned.  Every number EQUAL
to MATLAB's, at tolerance 0.  No engine is started.

The five functions are written as the export writes them (ref/d5/export_d5_freeform.m, `fun_`), with the same
products in the same order (`x*x`, not `x**2`; `floor` is `math.floor`)."""
import math

import numpy as np
import pytest

from d5_cases import load_ref_freeform
from pymacos.design.neldermead import fminsearch

REF = load_ref_freeform()
NM = list(REF.nm)


def quad(x):
    """quad_: sum over i of i*(x_i - 0.1 i)^2, the products as MATLAB writes them."""
    v = 0.0
    for i in range(len(x)):
        v = v + (i + 1) * (x[i] - 0.1 * (i + 1)) * (x[i] - 0.1 * (i + 1))
    return v


FUN = {
    "rosen": lambda x: 100 * (x[1] - x[0] * x[0]) * (x[1] - x[0] * x[0]) + (1 - x[0]) * (1 - x[0]),
    "quad6": quad,
    "bound3": lambda x: 1e3 if bool(np.any(np.abs(x) > 0.25)) else quad(x),
    "step2": lambda x: (math.floor(10 * x[0]) * math.floor(10 * x[0]) + math.floor(10 * x[1]) * math.floor(10 * x[1])
                        + 0.01 * ((x[0] - 0.3) * (x[0] - 0.3) + (x[1] + 0.2) * (x[1] + 0.2))),
    "mck": lambda x: (6 * 60 * x[0] * x[0] + x[1] + x[1] * x[1]) if x[0] <= 0 else (6 * x[0] * x[0] + x[1] + x[1] * x[1]),
}


def _search(N):
    rows = []
    o = N.opt
    x, f, flag, out = fminsearch(FUN[str(N.fun)], np.atleast_1d(N.x0).astype(float), max_fun_evals=int(o.MaxFunEvals),
                                 max_iter=int(o.MaxIter), tol_fun=float(o.TolFun), tol_x=float(o.TolX),
                                 record=lambda it, fc, fv, pr, xx: rows.append((it, fc, fv, pr, xx)))
    return x, f, flag, out, rows


_CACHE = {}


def search(k):
    if k not in _CACHE:
        _CACHE[k] = _search(NM[k])
    return _CACHE[k]


def test_the_fourteen_searches_are_these():
    assert len(NM) == 14
    assert sorted(set(str(N.fun) for N in NM)) == ["bound3", "mck", "quad6", "rosen", "step2"]
    assert all(len(np.atleast_1d(N.hist)) >= 2 for N in NM)          # each records the start and the start simplex


@pytest.mark.parametrize("k", range(14))
def test_every_recorded_step_equals_matlabs(k):
    N = NM[k]
    _x, _f, _flag, _out, rows = search(k)
    hist = np.atleast_1d(N.hist)
    assert len(rows) == len(hist), "%s: %d steps, MATLAB recorded %d" % (N.fun, len(rows), len(hist))
    for i, (row, h) in enumerate(zip(rows, hist)):
        proc = h.procedure if isinstance(h.procedure, str) else ""
        assert row[0] == int(h.iteration), (N.fun, i, "iteration", row[0], h.iteration)
        assert row[1] == int(h.funccount), (N.fun, i, "funccount", row[1], h.funccount)
        assert row[2] == float(h.fval), (N.fun, i, "fval", row[2], float(h.fval))
        assert row[3] == proc, (N.fun, i, "procedure", row[3], proc)
        assert np.array_equal(row[4], np.atleast_1d(h.x).astype(float)), (N.fun, i, "x", row[4], h.x)


@pytest.mark.parametrize("k", range(14))
def test_the_end_result_equals_matlabs(k):
    N = NM[k]
    x, f, flag, out, _rows = search(k)
    assert np.array_equal(x, np.atleast_1d(N.x).astype(float))
    assert f == float(N.fval)
    assert flag == int(N.exitflag)
    assert out["iterations"] == int(N.iterations)
    assert out["funcCount"] == int(N.funcCount)


def test_the_searches_use_every_kind_of_step():
    """The comparison reaches every branch of the method that a stored search reaches."""
    kinds = set()
    for k in range(14):
        kinds |= set(r[3] for r in search(k)[4])
    assert {"initial simplex", "expand", "reflect", "contract outside", "contract inside", "shrink"} <= kinds


def test_the_stored_searches_end_by_each_rule():
    flags = sorted(set(int(N.exitflag) for N in NM))
    assert flags == [0, 1]                                              # a tolerance met, and a limit reached


# ---- the arguments (not compared with MATLAB: the stored searches give every option) -----------------------------------------
def _descent(x):
    return -float(np.sum(x))                  # never converges: every iteration expands


def test_max_fun_evals_and_max_iter_default_to_200_n():
    # not yet compared with MATLAB: only the defaults' size (MATLAB's 200*numberOfVariables)
    x, f, flag, out = fminsearch(_descent, np.zeros(2), max_iter=10 ** 6, tol_fun=1e-4, tol_x=1e-4)
    assert flag == 0 and out["funcCount"] == 401                         # 3 + 2 per expansion: first count >= 400
    x, f, flag, out = fminsearch(_descent, np.zeros(2), max_fun_evals=10 ** 6, tol_fun=1e-4, tol_x=1e-4)
    assert flag == 0 and out["iterations"] == 400                         # 200 n iterations
    x, f, flag, out = fminsearch(_descent, np.zeros(3), max_iter=10 ** 6)
    assert out["funcCount"] >= 600 and out["funcCount"] <= 602            # n = 3: 200 n = 600


def test_a_start_of_one_variable():
    # not yet compared with MATLAB: n = 1 is in no stored search
    x, f, flag, out = fminsearch(lambda x: (x[0] - 0.3) * (x[0] - 0.3), np.array([0.0]), tol_fun=1e-14, tol_x=1e-7)
    assert x.shape == (1,) and flag == 1
    assert abs(x[0] - 0.3) < 1e-6 and f < 1e-12
    x, f, flag, out = fminsearch(lambda x: (x[0] + 2.0) ** 2, np.array([1.0]), tol_fun=1e-14, tol_x=1e-7)
    assert abs(x[0] + 2.0) < 1e-6 and flag == 1


def test_a_function_that_is_the_same_everywhere_stops_at_once():
    # not yet compared with MATLAB: the tolerances are met by the start simplex.  From a zero start its points are
    # 0.00025 away, so TolX 1e-3 (optimize_aspheres') is met; with MATLAB's default TolX 1e-4 it is not, and the
    # search shrinks until it is (the last assertions)
    for n in (1, 2, 4):
        x, f, flag, out = fminsearch(lambda x: 7.0, np.zeros(n), tol_fun=1e-4, tol_x=1e-3)
        assert flag == 1 and f == 7.0
        assert out["iterations"] == 1 and out["funcCount"] == n + 1       # the start simplex, nothing more
        assert np.array_equal(x, np.zeros(n))                             # a stable sort keeps the start first
    x, f, flag, out = fminsearch(lambda x: 7.0, np.zeros(2), tol_fun=1e-4, tol_x=1e-4)
    assert flag == 1 and out["iterations"] > 1


def test_the_record_hook_sees_the_start_the_simplex_and_each_iteration():
    # not yet compared with MATLAB: the stored steps start with these two rows (test_every_recorded_step_equals_matlabs)
    rows = []
    fminsearch(lambda x: 7.0, np.zeros(2), tol_x=1e-3, record=lambda *a: rows.append(a))
    assert [r[3] for r in rows] == ["", "initial simplex"] and [r[0] for r in rows] == [0, 1]
