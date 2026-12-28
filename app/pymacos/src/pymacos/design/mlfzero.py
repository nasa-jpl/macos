"""A root finder that follows the path of MATLAB's `fzero(fun, x0)` (default options).

Written from the published method, not from MathWorks' file: T. J. Dekker's zero finder as given by R. P. Brent
("Algorithms for Minimization Without Derivatives", Prentice-Hall 1973, the procedure `zero`) and by G. E. Forsythe,
M. A. Malcolm and C. B. Moler ("Computer Methods for Mathematical Computations", 1977, the routine `zeroin`):
bisection, the secant step and inverse quadratic interpolation on a bracket, with `c` the end of the bracket
opposite to the best point `b`.  Every detail the published method leaves open was read off a record of MATLAB R2026a
itself (`ref/mlab/mlab_fzero.mat`, `REF`: 115 runs on 16 functions, every point each run evaluated, in order, and
what it returned); where scipy's `brentq` takes another path and needs an interval, this module evaluates the same
points.

What the method is, as far as the record shows it:

- Checks.  A start that is not finite is refused ('MATLAB:fzero:Arg2NotFinite'); one that is neither a number nor
  a pair is refused ('MATLAB:fzero:LengthArg2').  With a pair [a, b] both ends are evaluated, a first; a value that
  is complex or not finite is refused ('MATLAB:fzero:ValuesAtEndPtsComplexOrNotFinite'); a zero at either end ends
  the run at once ('Zero find terminated.', funcCount 2, the zero end returned); otherwise two values of one sign
  are refused ('MATLAB:fzero:ValuesAtEndPtsSameSign').  The pair need not be sorted ([3, 2] is kept as it is).
- Search from a scalar x.  f(x) is evaluated (a complex or non-finite value is refused,
  'MATLAB:fzero:ValueAtInitGuessComplexOrNotFinite'; a zero ends the run at once, funcCount 1).  Then dx = x/50
  (1/50 where x is 0), and a = b = x.  Each round multiplies dx by sqrt(2) (a running product, not 2^(k/2)),
  evaluates a = x - dx, stops when its sign differs from that of f(b) (a sign is "value > 0"), otherwise evaluates
  b = x + dx and stops when its sign differs from that of f(a).  The bracket is then [a, b] in that order, which
  for a negative x is not sorted.  A value that is complex (exit -4) or not finite (-3) ends the search at once;
  the message names the point and the value.  When a is not finite (dx has overflowed) the search ends with -6
  ('no sign change').  The failed exits return x = fval = NaN, iterations 0, and the output field `intervaliter`
  where a normal exit returns `intervaliterations`.
- Brent's loop, tolerance toler = 2 eps max(|b|, 1) (eps = 2^-52, the default TolX).  Per round: if f(b) and f(c)
  have one sign, c = a (d = e = b - a); if |f(c)| < |f(b)| the roles of b and c swap; then m = (c - b)/2 and the
  loop ends if |m| <= toler or f(b) = 0.  Bisection (d = e = m) when |e| < toler or |f(a)| <= |f(b)|; else the
  secant step (a = c) or the inverse quadratic step, accepted when 2p < 3 m q - |toler q| and p < |e q|/2,
  otherwise bisection.  The next point is b + d, or b -/+ toler when |d| <= toler (minus when b > c).  The point
  returned is b, the best one; `iterations` counts the evaluations of this loop, `funcCount` all evaluations.
- A last test: if |f(b)| exceeds both |f| at the ends of the bracket the exit is -5 ('near a singular point'), the
  point and value still returned.  Message 'Zero found in the interval [a, b]' prints the bracket the loop
  started from with %g.

What the comparison shows and does not: the test (tests/test_mlfzero.py) compares every run of the record, the
whole sequence of points and values with `==`.  Not shown, because no stored run reaches them: the value of the field
`intervaliter` (the record lists its name only), a NaN or -Inf value in the search message (only Inf and a complex
value occur), a zero meeting the sign test inside the search (the strict `> 0` form is kept), the exit when a
non-finite value or an overflow arises inside Brent's loop, and any option other than the defaults.  Two equalities
of the loop are the published method's and are not told apart by the record (the lead's breaks, 2026-12-27: all
115 runs still agree with either form): `|f(a)| <= |f(b)|` against `<` in the choice of bisection, and `|d| > toler`
against `>=` in the choice of the minimal step.
"""
import math

from .errors import DesignError

_EPS = 2.220446049250313e-16                     # MATLAB's eps = 2^-52, the default TolX
_SQRT2 = math.sqrt(2.0)


def _is_complex(f):
    return isinstance(f, complex) and f.imag != 0


def _bad(f):
    """True where the value is complex or not finite."""
    if isinstance(f, complex):
        if f.imag != 0:
            return True
        f = f.real
    return not math.isfinite(f)


def _real(f):
    return f.real if isinstance(f, complex) else f


def _g(v):
    return "%g" % v


def _gnum(v, fmt="%.5g"):
    """The value as num2str writes it (five significant digits), with MATLAB's names of the non-finite values."""
    if math.isnan(v):
        return "NaN"
    if math.isinf(v):
        return "Inf" if v > 0 else "-Inf"
    return fmt % v


def _gval(f):
    if isinstance(f, complex) and f.imag != 0:
        return "%s%si" % (_gnum(f.real), _gnum(f.imag, "%+.5g"))
    return _gnum(_real(f))


def _failed(code, msg, funccount, interval_iter):
    nan = float("nan")
    out = {"intervaliter": interval_iter, "iterations": 0, "funcCount": funccount,
           "algorithm": "bisection, interpolation", "message": msg}
    return nan, nan, code, out


def fzero(fun, x0, record=None):
    """A zero of `fun` (a real function of a real variable) near `x0`, as MATLAB's fzero(fun, x0) finds it.

    x0     : a number (a bracket is searched outward from it) or a pair [a, b] (a bracket as given).
    fun    : called with a Python float; a complex value is returned as a Python complex.
    record : if a list, each evaluation is appended to it as (x, f), in order.

    Returns (x, fval, exitflag, output).  exitflag 1: found; -3: NaN or Inf met in the search; -4: complex value met
    in the search; -5: the interval reduced to the tolerance but |f| grew (a pole); -6: no sign change in the search.
    output: a dict with `intervaliterations` (`intervaliter` for a failed search), `iterations`, `funcCount`,
    `algorithm`, `message`.  Refusals raise DesignError(identifier, message)."""
    try:
        xs = [float(v) for v in x0]
    except TypeError:
        xs = [float(x0)]
    if any(not math.isfinite(v) for v in xs):
        raise DesignError("MATLAB:fzero:Arg2NotFinite", "Second argument must be finite.")
    if len(xs) not in (1, 2):
        raise DesignError("MATLAB:fzero:LengthArg2", "Second argument must be a scalar or vector of length 2.")

    count = [0]

    def f(x):
        v = fun(x)
        count[0] += 1
        if record is not None:
            record.append((x, v))
        return v

    interval_iter = 0
    if len(xs) == 2:
        a, b = xs
        fa = f(a)
        fb = f(b)
        if _bad(fa) or _bad(fb):
            raise DesignError("MATLAB:fzero:ValuesAtEndPtsComplexOrNotFinite",
                              "Function values at interval endpoints must be finite and real.")
        fa, fb = _real(fa), _real(fb)
        if fa == 0:
            b, fb = a, fa
        elif fb != 0 and (fa > 0) == (fb > 0):
            raise DesignError("MATLAB:fzero:ValuesAtEndPtsSameSign",
                              "Function values at the interval endpoints must differ in sign.")
    else:
        x = xs[0]
        fx = f(x)
        if _bad(fx):
            raise DesignError("MATLAB:fzero:ValueAtInitGuessComplexOrNotFinite",
                              "Initial function value must be finite and real.")
        fx = _real(fx)
        a = b = x
        fa = fb = fx
        dx = x / 50 if x != 0 else 1.0 / 50
        while fx != 0 and (fa > 0) == (fb > 0):
            interval_iter += 1
            dx = _SQRT2 * dx
            a = x - dx
            fa = f(a)
            code = _search_exit(a, fa)
            if code is not None:
                return _failed(code[0], code[1], count[0], interval_iter)
            fa = _real(fa)
            if (fa > 0) != (fb > 0):
                break
            if not math.isfinite(a):
                return _failed(-6, "Exiting fzero: aborting search for an interval containing a sign change\n"
                                   "    because no sign change is detected during search.\n"
                                   "Function may not have a root.", count[0], interval_iter)
            b = x + dx
            fb = f(b)
            code = _search_exit(b, fb)
            if code is not None:
                return _failed(code[0], code[1], count[0], interval_iter)
            fb = _real(fb)

    savea, saveb, savefa, savefb = a, b, fa, fb
    iterations = 0
    if fb == 0 or a == b:
        message = "Zero find terminated."
    else:
        message = "Zero found in the interval [%s, %s]" % (_g(savea), _g(saveb))
        c, fc = a, fa
        d = b - a
        e = d
        tol = _EPS
        while fb != 0 and a != b:
            if (fb > 0) == (fc > 0):
                c, fc = a, fa
                d = b - a
                e = d
            if abs(fc) < abs(fb):
                a, b, c = b, c, b
                fa, fb, fc = fb, fc, fb
            m = 0.5 * (c - b)
            toler = 2.0 * tol * max(abs(b), 1.0)
            if abs(m) <= toler or fb == 0:
                break
            if abs(e) < toler or abs(fa) <= abs(fb):
                d = m
                e = m
            else:
                s = fb / fa
                if a == c:
                    p = 2.0 * m * s
                    q = 1.0 - s
                else:
                    q = fa / fc
                    r = fb / fc
                    p = s * (2.0 * m * q * (q - r) - (b - a) * (r - 1.0))
                    q = (q - 1.0) * (r - 1.0) * (s - 1.0)
                if p > 0:
                    q = -q
                else:
                    p = -p
                if 2.0 * p < 3.0 * m * q - abs(toler * q) and p < abs(0.5 * e * q):
                    e = d
                    d = p / q
                else:
                    d = m
                    e = m
            a, fa = b, fb
            if abs(d) > toler:
                b = b + d
            elif b > c:
                b = b - toler
            else:
                b = b + toler
            fb = _real(f(b))
            iterations += 1

    exitflag = 1
    if abs(fb) > max(abs(savefa), abs(savefb)):
        exitflag = -5
        message = ("Current point x may be near a singular point. The interval [%s, %s] \n"
                   "reduced to the requested tolerance and the function changes sign in the interval,\n"
                   "but f(x) increased in magnitude as the interval reduced." % (_g(savea), _g(saveb)))
    out = {"intervaliterations": interval_iter, "iterations": iterations, "funcCount": count[0],
           "algorithm": "bisection, interpolation", "message": message}
    return b, fb, exitflag, out


def _search_exit(x, fx):
    """(exitflag, message) when the search must stop on the value fx at x, else None."""
    if _is_complex(fx):
        return (-4, "Exiting fzero: aborting search for an interval containing a sign change\n"
                    "    because complex function value encountered during search.\n"
                    "(Function value at %s is %s.)\n"
                    "Check function or try again with a different starting value." % (_g(x), _gval(fx)))
    if _bad(fx):
        return (-3, "Exiting fzero: aborting search for an interval containing a sign change\n"
                    "    because NaN or Inf function value encountered during search.\n"
                    "(Function value at %s is %s.)\n"
                    "Check function or try again with a different starting value." % (_g(x), _gval(fx)))
    return None
