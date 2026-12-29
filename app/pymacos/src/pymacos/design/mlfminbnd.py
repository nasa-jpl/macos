"""A bounded one-variable minimizer that follows the path of MATLAB's `fminbnd(fun, a, b, optimset('TolX', ...))`.

Written from the published method, not from MathWorks' file: R. P. Brent's `localmin` ("Algorithms for Minimization
Without Derivatives", Prentice-Hall 1973) as given by G. E. Forsythe, M. A. Malcolm and C. B. Moler ("Computer
Methods for Mathematical Computations", 1977, the routine `fmin`): golden-section search with parabolic
interpolation through the three best points x, w, v.  Every detail the published method leaves open was read off a
record of MATLAB R2026a itself (`ref/mlab/mlab_fminbnd.mat`, `REF`: 79 runs on 15 functions, every point each run
evaluated, in order, and what it returned); this module evaluates the same points.

What the method is, as far as the record shows it:

- Checks.  A scalar Inf or NaN bound is refused ('MATLAB:fminbnd:InvalidBoundInput'; the two refusals of the
  record).  A lower bound
  above the upper one is not an error: nothing is evaluated and the exit is -2, x and fval empty (None here), with
  'Exiting due to infeasibility: the lower bound exceeds the upper bound.'.  Equal bounds are allowed: one
  evaluation, exit 1.
- Start.  x = w = v = a + c (b - a), c = (3 - sqrt 5)/2, evaluated first; e = d = 0.
- Round.  xm = (a + b)/2, tol1 = sqrt(eps) |x| + TolX/3, tol2 = 2 tol1.  The run ends (exit 1) when
  |x - xm| <= tol2 - (b - a)/2.  Otherwise, when |e| > tol1 the parabola through (x, w, v) is tried:
  r = (x - w)(fx - fv), q = (x - v)(fx - fw), p = (x - v) q - (x - w) r, q = 2 (q - r), p and q signed so that
  q >= 0; it is accepted when |p| < |q e_old|/2 and q (a - x) < p < q (b - x), with d = p/q; a trial point u = x + d
  closer than tol2 to a bound is moved to x +- tol1 toward xm.  Otherwise a golden step: e = a - x if x >= xm
  else b - x, d = c e.  The point evaluated is u = x + d, or x +- tol1 when |d| < tol1 (the sign of d, plus for 0).
  e_old is the step before the last one (e is replaced by d when the parabola is tried).
- Update, with the best point x: when f(u) <= f(x) the bracket keeps the side of x that u is not on, v, w, x shift
  down and u becomes x; otherwise u becomes the new bound on its side and replaces w (when f(u) <= f(w) or w = x)
  or v (when f(u) <= f(v) or v = x or v = w).
- Counts.  `iterations` is the number of rounds that evaluated a point; `funcCount` all evaluations (the start
  included), so funcCount = iterations + 1.  After each evaluation of a round the limits are looked at: funcCount
  >= MaxFunEvals ends the run with exit 0 and 'Exiting: Maximum number of function evaluations has been exceeded'
  (run with MaxFunEvals 1 evaluates two points: the start and one round's), else iterations >= MaxIter does the same
  with 'Maximum number of iterations'.  Both messages end with 'Current function value: %f ' (the value of the best
  point) and a newline.  The convergence message prints TolX with %e.
- A complex function value (the record has one run, sqrt of a negative number) makes the whole arithmetic complex
  from then on: the parabola, the bracket ends and the trial points are complex, and a relational operator compares
  real parts only, as MATLAB's do (abs is the modulus).  x and fval are returned as they stand.

What the comparison shows and does not: the test (tests/test_mlfminbnd.py) compares every run of the record: the whole
sequence of points and values with `==`, and everything returned.  Not shown, because no stored run reaches them:
- a bound that is complex, logical or not a scalar (refused here with the same identifier, a guess);
- the order of the two limit tests when both are met in one round (funcCount is looked at first here), and a limit
  met in the same round as convergence (convergence is looked at first, at the top of the next round, so the limit
  wins here);
- a NaN or Inf function value;
- the sign of a COMPLEX step in the minimal-step rule (taken from its real part; no recorded run takes a minimal
  step with a complex d), the near-bound rule when xm equals x or when xm - x is complex (the sign is taken from
  the real part of xm - x, plus for 0; every recorded run reaches it with a real nonzero xm - x), and a complex best
  value in a limit message (its real part is printed; the three limit runs have real values);
- after a complex value `fun` is called with complex points, as MATLAB does in run 78 of the record (the record
  shows it); a function that cannot take one fails there.
Reached and told apart (deliberate breaks of a scratch copy, 2026-12-28, each judged on the path of all 79 runs):
the minimal step of a zero d is plus tol1 (5 runs; minus, or no step, breaks all five); `f(u) <= f(x)` against `<`
(8 runs).  Reached by no run, so the record cannot tell the two forms apart: `|d| >= tol1` against `>`, `f(u) <= f(w)`
and `f(u) <= f(v)` against `<`, the stop `|x - xm| <= ...` against `<`, `|e| > tol1` against `>=`, `|p| < |q e|/2` against
`<=`, `(u - a) < tol2` and `(b - u) < tol2` against `<=`, `x >= xm` against `>`, `u >= x` against `>`.
"""
import math

from .errors import DesignError

_EPS = 2.220446049250313e-16                     # MATLAB's eps = 2^-52
_SEPS = math.sqrt(_EPS)
_C = 0.5 * (3.0 - math.sqrt(5.0))                # the golden-section fraction


def _re(f):
    return f.real if isinstance(f, complex) else f


def _sign_step(tol1, d):
    """tol1 with the sign of d (plus for 0)."""
    return tol1 if d >= 0 else -tol1


def _scalar(v):
    try:
        if isinstance(v, bool) or isinstance(v, complex):
            return None
        v = float(v)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def fminbnd(fun, a, b, *, tolx=1e-4, max_fun_evals=500, max_iter=500, record=None):
    """A minimum of `fun` (a real function of a real variable) on [a, b], as MATLAB's fminbnd finds it.

    fun    : called with a Python float (a Python complex once a complex value has been met); a complex value is
             returned as a Python complex (its real part is compared).
    tolx, max_fun_evals, max_iter : MATLAB's TolX, MaxFunEvals, MaxIter (defaults 1e-4, 500, 500).
    record : if a list, each evaluation is appended to it as (x, f), in order.

    Returns (x, fval, exitflag, output).  exitflag 1: converged; 0: a limit was reached; -2: a > b (x and fval are
    None, nothing evaluated).  output: a dict with `iterations`, `funcCount`, `algorithm`, `message`.
    Bounds that are not finite real scalars raise DesignError('MATLAB:fminbnd:InvalidBoundInput')."""
    lo, hi = _scalar(a), _scalar(b)
    if lo is None or hi is None:
        raise DesignError("MATLAB:fminbnd:InvalidBoundInput", "Bounds must be finite scalars of data type double.")
    algorithm = "golden section search, parabolic interpolation"
    if lo > hi:
        return None, None, -2, {"iterations": 0, "funcCount": 0, "algorithm": algorithm,
                                "message": "Exiting due to infeasibility: the lower bound exceeds the upper bound."}
    count = [0]

    def f(x):
        v = fun(x)
        count[0] += 1
        if record is not None:
            record.append((x, v))
        return v

    a, b = lo, hi
    v = a + _C * (b - a)
    w = x = v
    d = 0.0
    e = 0.0
    fx = f(x)
    fv = fw = fx
    iterations = 0
    exitflag = 1
    while True:
        xm = 0.5 * (a + b)
        tol1 = _SEPS * abs(x) + tolx / 3.0
        tol2 = 2.0 * tol1
        if abs(x - xm) <= _re(tol2 - 0.5 * (b - a)):
            break
        golden = True
        if abs(e) > tol1:
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = (x - v) * q - (x - w) * r
            q = 2.0 * (q - r)
            if _re(q) > 0:
                p = -p
            q = abs(q)
            r = e
            e = d
            if abs(p) < abs(0.5 * q * r) and _re(p) > _re(q * (a - x)) and _re(p) < _re(q * (b - x)):
                d = p / q
                u = x + d
                if _re(u - a) < tol2 or _re(b - u) < tol2:
                    d = _sign_step(tol1, _re(xm - x))
                golden = False
        if golden:
            e = (a - x) if _re(x) >= _re(xm) else (b - x)
            d = _C * e
        u = x + d if abs(d) >= tol1 else x + _sign_step(tol1, _re(d))
        fu = f(u)
        iterations += 1
        if _re(fu) <= _re(fx):
            if _re(u) >= _re(x):
                a = x
            else:
                b = x
            v, fv = w, fw
            w, fw = x, fx
            x, fx = u, fu
        else:
            if _re(u) < _re(x):
                a = u
            else:
                b = u
            if _re(fu) <= _re(fw) or w == x:
                v, fv = w, fw
                w, fw = u, fu
            elif _re(fu) <= _re(fv) or v == x or v == w:
                v, fv = u, fu
        if count[0] >= max_fun_evals or iterations >= max_iter:
            exitflag = 0
            what = ("function evaluations has been exceeded\n         - increase MaxFunEvals option."
                    if count[0] >= max_fun_evals else
                    "iterations has been exceeded\n         - increase MaxIter option.")
            message = ("Exiting: Maximum number of %s\n         Current function value: %f \n"
                       % (what, _re(fx)))
            break
    if exitflag == 1:
        message = ("Optimization terminated:\n the current x satisfies the termination criteria using "
                   "OPTIONS.TolX of %e \n" % tolx)
    return x, fx, exitflag, {"iterations": iterations, "funcCount": count[0], "algorithm": algorithm,
                             "message": message}
