"""A Nelder-Mead simplex search that follows the path of MATLAB's `fminsearch`.

Written from the published method (J. C. Lagarias, J. A. Reeds, M. H. Wright, P. E. Wright, "Convergence
properties of the Nelder-Mead simplex method in low dimensions", SIAM J. Optim. 9 (1998) 112-147), which is the one
MATLAB's documentation of `fminsearch` describes; MathWorks' file is not copied.  It is tested against the steps
MATLAB's `fminsearch` itself took on closed-form functions (`ref/d5/d5_freeform.mat`, `REF.nm`: the best point,
its value, the count of evaluations and the kind of step after every iteration).  scipy's Nelder-Mead starts from
another simplex and stops by another rule, so its path differs; that is why this module exists.

The method, for n variables:

- The start simplex is x0 and, for each variable in turn, x0 with that variable 5 % larger, or 0.00025 where it
  is 0.  The n + 1 points are kept sorted by their value, best first (a stable sort: of two equal values the one
  that was earlier in the list stays first).
- One iteration: xbar is the mean of the best n points.  The worst point xw is reflected through it,
  xr = 2 xbar - xw.  If xr is better than the best, the expansion xe = 3 xbar - 2 xw is tried and the better of
  xe, xr replaces the worst ("expand", "reflect").  If xr is better than the second worst it replaces the worst
  ("reflect").  Otherwise a contraction: outside, xc = 1.5 xbar - 0.5 xw, when xr is better than the worst
  (accepted if not worse than xr); inside, xcc = 0.5 xbar + 0.5 xw, when it is not (accepted if better than the
  worst).  A refused contraction shrinks every point halfway to the best ("shrink").
- It stops when the values of the simplex differ from the best by no more than tol_fun AND its points differ from
  the best by no more than tol_x in every variable (each tolerance not below ten spacings of floating-point
  numbers at the best value / the best point's largest coordinate), or when the count of evaluations or of
  iterations reaches its limit.  The limits are tested before each iteration, so a step in progress is finished.

What the comparison with MATLAB shows and does not (2026-12-26, 14 searches, 2,833 recorded steps, every best
point and value equal to MATLAB's to the last bit): the forms of the reflected, expanded and inside-contracted
points below are MATLAB's (an algebraically equal form of any of the three leaves the path within a few
iterations), and so are the start simplex, the strict and non-strict comparisons but one, and the counts.  Not
shown, because no stored search reaches them: the two ten-spacings floors of the stopping test, a tie between the
expanded and the reflected value, and the rounding of the shrink step against another form of it.
"""
import math

import numpy as np


def _eps(x):
    """MATLAB's eps(x): the spacing of floating-point numbers at |x|."""
    x = abs(float(x))
    if not math.isfinite(x):
        return float("nan")
    return float(np.spacing(x))


def fminsearch(fun, x0, *, max_fun_evals=None, max_iter=None, tol_fun=1e-4, tol_x=1e-4, record=None):
    """Minimize `fun(x)` (x a float array of n numbers, the value a float) from `x0`.

    max_fun_evals, max_iter : limits (default 200 n each, as MATLAB's).
    tol_fun, tol_x          : the stopping tolerances on the values and on the points (MATLAB's TolFun, TolX).
    record                  : optional function called after the start point, after the start simplex and after
                              every iteration as record(iteration, funccount, fval, procedure, x) with the best
                              point so far (what MATLAB's output function receives in its 'iter' state).

    Returns (x, fval, exitflag, output): the best point (n,), its value, 1 when the tolerances were met and 0
    when a limit stopped the search, and a dict with `iterations` and `funcCount`."""
    x0 = np.asarray(x0, dtype=float).reshape(-1)
    n = x0.size
    if max_fun_evals is None:
        max_fun_evals = 200 * n
    if max_iter is None:
        max_iter = 200 * n
    rho, chi, psi, sigma = 1.0, 2.0, 0.5, 0.5

    v = np.zeros((n, n + 1))
    fv = np.zeros(n + 1)
    v[:, 0] = x0
    fv[0] = float(fun(x0.copy()))
    func_evals = 1
    itercount = 0
    if record is not None:
        record(itercount, func_evals, fv[0], "", v[:, 0].copy())

    for j in range(n):                                            # the start simplex
        y = x0.copy()
        if y[j] != 0:
            y[j] = (1 + 0.05) * y[j]
        else:
            y[j] = 0.00025
        v[:, j + 1] = y
        fv[j + 1] = float(fun(y.copy()))
    order = np.argsort(fv, kind="stable")
    fv = fv[order]
    v = v[:, order]
    itercount = 1
    func_evals = n + 1
    if record is not None:
        record(itercount, func_evals, fv[0], "initial simplex", v[:, 0].copy())

    while func_evals < max_fun_evals and itercount < max_iter:
        if (np.max(np.abs(fv[0] - fv[1:])) <= max(tol_fun, 10 * _eps(fv[0]))
                and np.max(np.abs(v[:, 1:] - v[:, [0]])) <= max(tol_x, 10 * _eps(np.max(v[:, 0])))):
            break
        xbar = _rowsum(v[:, :n]) / n
        xr = (1 + rho) * xbar - rho * v[:, n]
        fxr = float(fun(xr.copy()))
        func_evals += 1
        how = None
        if fxr < fv[0]:
            xe = (1 + rho * chi) * xbar - rho * chi * v[:, n]
            fxe = float(fun(xe.copy()))
            func_evals += 1
            if fxe < fxr:
                v[:, n], fv[n], how = xe, fxe, "expand"
            else:
                v[:, n], fv[n], how = xr, fxr, "reflect"
        elif fxr < fv[n - 1]:
            v[:, n], fv[n], how = xr, fxr, "reflect"
        else:
            if fxr < fv[n]:
                xc = (1 + psi * rho) * xbar - psi * rho * v[:, n]
                fxc = float(fun(xc.copy()))
                func_evals += 1
                if fxc <= fxr:
                    v[:, n], fv[n], how = xc, fxc, "contract outside"
                else:
                    how = "shrink"
            else:
                xcc = (1 - psi) * xbar + psi * v[:, n]
                fxcc = float(fun(xcc.copy()))
                func_evals += 1
                if fxcc < fv[n]:
                    v[:, n], fv[n], how = xcc, fxcc, "contract inside"
                else:
                    how = "shrink"
            if how == "shrink":
                for j in range(1, n + 1):
                    v[:, j] = v[:, 0] + sigma * (v[:, j] - v[:, 0])
                    fv[j] = float(fun(v[:, j].copy()))
                func_evals += n
        order = np.argsort(fv, kind="stable")
        fv = fv[order]
        v = v[:, order]
        itercount += 1
        if record is not None:
            record(itercount, func_evals, fv[0], how, v[:, 0].copy())
    exitflag = 1 if (func_evals < max_fun_evals and itercount < max_iter) else 0   # a limit ended the search
    return v[:, 0].copy(), float(fv[0]), exitflag, {"iterations": itercount, "funcCount": func_evals}


def _rowsum(a):
    """The sum of each row, its columns added in order from the left (as MATLAB's `sum(a, 2)` of a few columns)."""
    s = np.zeros(a.shape[0])
    for j in range(a.shape[1]):
        s = s + a[:, j]
    return s
