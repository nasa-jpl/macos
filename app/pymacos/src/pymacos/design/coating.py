"""Step D9b: MATLAB's `macos.design.thinfilm_rt` and `macos.design.pbs_macneille`
(app/mmacos/src/+macos/+design/thinfilm_rt.m, pbs_macneille.m): the characteristic-matrix solution of a layer stack and
the quarter-wave stack of a MacNeille polarizing cube.

Units: lengths (thicknesses, wavelength) in one unit, the prescription's (mm in the record); angles in degrees.
Sign convention of a complex index: N = n - 1j*k with k >= 0 the loss (the engine's own).  Polarization: 's' is the
field perpendicular to the plane of incidence, 'p' the field in it (Macleod's fixed transverse p-hat).  Layers are
listed OUTERMOST FIRST (the layer the light meets first).

Real arithmetic is MATLAB's, in MATLAB's order, with `mlmath`'s degree functions, `x^2` as `x*x` and `sum` as
`mlab.msum`.  The complex arithmetic is plain Python `complex` and `cmath` in MATLAB's order, one Python operation
for each MATLAB operation: the package has no MATLAB-exact complex functions yet (the slice's measurement table is
the evidence of how close this comes).  Two MATLAB type rules are reproduced: a complex value whose imaginary part is
exactly zero is stored real (`_n`), and `sqrt` of a negative real number is a complex number.
"""
import cmath
import math

import numpy as np

from . import mlmath
from .errors import DesignError
from .mlab import msum
from .mltext import sprintf

_NAN = math.nan


def _n(z):
    """MATLAB stores a complex number with a zero imaginary part as a real number."""
    if isinstance(z, complex) and z.imag == 0:
        return z.real
    return z


def _div(a, b):
    """MATLAB's `a / b` of numbers (real or complex): IEEE results (Inf, NaN) for a zero divisor, no exception."""
    try:
        return a / b
    except ZeroDivisionError:
        if isinstance(b, complex) and b.imag != 0:
            raise
        bb = b.real if isinstance(b, complex) else b
        s = math.copysign(1.0, bb)

        def one(x):
            if x != x or x == 0:
                return _NAN
            return math.copysign(math.inf, x) * s
        if isinstance(a, complex):
            return complex(one(a.real), one(a.imag))
        return one(a)


def _sqrt(z):
    """MATLAB `sqrt`: real for a real argument >= 0, complex for a negative real argument or a complex one."""
    if isinstance(z, complex):
        return _n(cmath.sqrt(z))
    if z != z:
        return _NAN
    if z >= 0:
        return math.sqrt(z)
    return complex(0.0, math.sqrt(-z))


def _cosh_sinh_inf(y):
    """cosh y and sinh y for a |y| so large that `cmath` overflows: IEEE infinities."""
    return math.inf, math.copysign(math.inf, y)


def _ccos(z):
    """MATLAB `cos` of a complex number where `cmath.cos` raises OverflowError (|imag| beyond about 710):
    cos(x + iy) = cos x cosh y - i sin x sinh y with the hyperbolic functions infinite and 0 * Inf = NaN (MATLAB's
    result, an Inf or NaN, no error).  NOT PINNED: the record has no such case."""
    try:
        return cmath.cos(z)
    except OverflowError:
        ch, sh = _cosh_sinh_inf(z.imag)
        x = z.real
        return complex(mlmath._cos(x) * ch, -(mlmath._sin(x) * sh))


def _csin(z):
    """MATLAB `sin` of a complex number where `cmath.sin` raises OverflowError: sin(x + iy) = sin x cosh y +
    i cos x sinh y, with the hyperbolic functions infinite and 0 * Inf = NaN.  NOT PINNED: the record has no such
    case."""
    try:
        return cmath.sin(z)
    except OverflowError:
        ch, sh = _cosh_sinh_inf(z.imag)
        x = z.real
        return complex(mlmath._sin(x) * ch, mlmath._cos(x) * sh)


def _cos(z):
    if isinstance(z, complex):
        return _n(_ccos(z))
    return mlmath._cos(z)


def _sin(z):
    if isinstance(z, complex):
        return _n(_csin(z))
    return mlmath._sin(z)


def _scalar_in(x):
    """A number as MATLAB holds it: a real stays real, a complex with zero imaginary part is real (indexing or
    construction narrows it)."""
    x = x.item() if isinstance(x, np.generic) else x
    if isinstance(x, complex):
        return _n(complex(x))
    return float(x)


def admit(N, cth, pol):
    """MATLAB `admit`: Macleod's tilted optical admittance in free-space units: N*cth for s, N/cth for p."""
    if pol == "s":
        return _n(N * cth)
    return _n(_div(N, cth))


def thinfilm_rt(layers, n_inc, n_sub, aoi_deg, lambda_):
    """MATLAB `macos.design.thinfilm_rt(layers, n_inc, n_sub, aoi_deg, lambda)`: amplitude and power reflection and
    transmission of a layer stack (Macleod's characteristic matrix).  The Python parameter is `lambda_` (`lambda` is
    a reserved word).

    `layers`: L x 2 array `[N, thickness]`, OUTERMOST layer first, `N = n - 1j*k` (k >= 0 loss), thickness in the
    unit of `lambda_`; may be 0 x 2 (a bare interface).  `n_inc`, `n_sub`: index of the incident medium and of the
    semi-infinite substrate.  `aoi_deg`: angle of incidence in the incident medium, degrees.  Returns a dict with
    MATLAB's twelve fields in MATLAB's order, s then p: `r*` `t*` amplitude (t is Macleod's tangential amplitude),
    `R*` `T*` power, `eta0*` `etasub*` the tilted admittances.  Refusals (identifier ''): LAYERS not L x 2; LAMBDA
    not positive."""
    layers = np.asarray(layers)
    if layers.size == 0:
        layers = np.zeros((0, 2))
    elif layers.ndim == 1 and layers.shape[0] == 2:      # MATLAB's 1-by-2 array: one layer
        layers = layers.reshape(1, 2)
    if not (layers.ndim == 2 and layers.shape[1] == 2):
        raise DesignError("", "thinfilm_rt: LAYERS must be L-by-2 [N, thickness].")
    if not lambda_ > 0:
        raise DesignError("", "thinfilm_rt: LAMBDA must be positive.")
    n_inc = _scalar_in(n_inc)
    n_sub = _scalar_in(n_sub)
    lambda_ = float(lambda_)

    sin_i = mlmath._sind(float(aoi_deg))
    ninc_s = _n(n_inc * sin_i)

    out = {}
    for p in ("s", "p"):
        q = _n(_div(ninc_s, n_inc))
        cth_i = _sqrt(1 - _n(q * q))
        q = _n(_div(ninc_s, n_sub))
        cth_sub = _sqrt(1 - _n(q * q))
        eta0 = admit(n_inc, cth_i, p)
        etasub = admit(n_sub, cth_sub, p)

        B = 1.0
        C = etasub
        for j in range(layers.shape[0] - 1, -1, -1):
            N = _scalar_in(layers[j, 0])
            d = _scalar_in(layers[j, 1])
            q = _n(_div(ninc_s, N))
            cth = _sqrt(1 - _n(q * q))
            eta = admit(N, cth, p)
            dl = _n(_div(_n(_n(_n(_n(2 * math.pi * N) * d) * cth)), lambda_))
            Bn = _n(_n(_cos(dl) * B) + _n(_n(_div(_n(1j * _sin(dl)), eta)) * C))
            Cn = _n(_n(_n(_n(1j * eta) * _sin(dl)) * B) + _n(_cos(dl) * C))
            B = Bn
            C = Cn

        Y = _n(_div(C, B))
        r = _n(_div(_n(eta0 - Y), _n(eta0 + Y)))
        t = _n(_div(2 * eta0, _n(_n(eta0 * B) + C)))
        a = abs(r)
        R = a * a
        a = abs(_n(_n(eta0 * B) + C))
        T = _n(_div(_n(_n(4 * eta0) * etasub.real), a * a))

        out["r" + p] = r
        out["t" + p] = t
        out["R" + p] = R
        out["T" + p] = T
        out["eta0" + p] = eta0
        out["etasub" + p] = etasub
    return out


# ---- argument checks of an `arguments` block (name-value options): MATLAB's texts ---------------------------------
def _opt_bad(ident, name, what):
    raise DesignError("MATLAB:validators:" + ident, "Invalid value for '%s' argument. Value must be %s." % (name, what))


def _acosd(c):
    """MATLAB `acosd` of the cosine of an internal angle: the real function for a real argument, the complex arccosine
    in degrees for a complex one (NOT PINNED)."""
    if isinstance(c, complex):
        return _n(cmath.acos(c) * (180.0 / math.pi))
    return mlmath._acosd(c)


def opt_positive(x, name):
    if not x > 0:
        _opt_bad("mustBePositive", name, "positive")


def opt_nonnegative(x, name):
    if not x >= 0:
        _opt_bad("mustBeNonnegative", name, "nonnegative")


def opt_integer(x, name):
    if not (math.isfinite(x) and x == math.floor(x)):
        _opt_bad("mustBeInteger", name, "integer")


def opt_member(x, name, members):
    if not isinstance(x, str) or x not in members:
        raise DesignError("MATLAB:validators:mustBeMember",
                          "Invalid value for '%s' argument. Value must be a member of this set:\n%s\n"
                          % (name, "\n".join("    '%s'" % m for m in members)))


def pbs_macneille(nH=2.35, nL=1.35, kH=0, kL=0, nperiod=4, design="symmetric", lambda_=6.328e-4, aoi=45,
                  n_glass=_NAN):
    """MATLAB `macos.design.pbs_macneille(...)` (options 'nH','nL','kH','kL','nperiod','design','lambda','aoi',
    'n_glass'; the Python parameter for 'lambda' is `lambda_`): the layer stack of a MacNeille polarizing cube and
    its prism glass.  Lengths in the unit of `lambda_` (mm), angles in degrees; `aoi` is the angle in the prism
    glass.  `design` is 'symmetric' (outer H layers half a quarter wave) or 'qw'.  Returns a dict with MATLAB's
    fields in MATLAB's order: `n_glass`, `n_glass_mn`, `layers` (n x 3 `[n k thk_waves]`, OUTERMOST FIRST,
    thk_waves the optical thickness n*d/lambda), `thk` (n x 1 physical thickness), `theta` (n x 1 internal angle,
    deg), `theta_H`, `theta_L`, `brewster_resid`, `design`, `nperiod`, `qw_total`, `lambda`, `aoi`, `rt`
    (`thinfilm_rt` at the design point).  Refusals: the argument checks (`MATLAB:validators:*`), and bare asserts
    (identifier '') for nH <= nL, more than 10 layers, a ray beyond the critical angle in the stack."""
    nH, nL, kH, kL = float(nH), float(nL), float(kH), float(kL)
    nperiod = float(nperiod)
    lambda_ = float(lambda_)
    aoi = float(aoi)
    n_glass = float(n_glass)
    opt_positive(nH, "nH")
    opt_positive(nL, "nL")
    opt_nonnegative(kH, "kH")
    opt_nonnegative(kL, "kL")
    opt_integer(nperiod, "nperiod")
    opt_positive(nperiod, "nperiod")
    opt_member(design, "design", ("symmetric", "qw"))
    opt_positive(lambda_, "lambda")
    opt_positive(aoi, "aoi")
    if not nH > nL:
        raise DesignError("", "pbs_macneille: nH must exceed nL.")
    nperiod_i = int(nperiod)
    nlayer = 2 * nperiod_i + 1
    if not nlayer <= 10:
        raise DesignError("", sprintf("pbs_macneille: %d layers exceeds the engine ceiling mCoat = 10 (elt_mod.F).  "
                                      "The Rx parser does not check this -- it would load silently and corrupt "
                                      "memory.  Use nperiod <= 4.", nlayer))

    n_mn = _div(nH * nL, mlmath._sind(aoi) * mlmath._hypot(nH, nL))
    n_g = n_glass
    if n_g != n_g:
        n_g = n_mn

    inv_s = n_g * mlmath._sind(aoi)
    nseq = [nH if i % 2 == 0 else nL for i in range(nlayer)]
    kseq = [kH if i % 2 == 0 else kL for i in range(nlayer)]
    if not all(inv_s < x for x in nseq):
        raise DesignError("", sprintf("pbs_macneille: the Snell invariant %.4f exceeds a layer index -- the ray is "
                                      "beyond the critical angle inside the stack.", inv_s))
    qw = [1.0] * nlayer
    if design == "symmetric":
        qw[0] = 0.5
        qw[-1] = 0.5
    # The guard above does not bound a NEGATIVE inv_s (n_glass < 0, or aoi in the third or fourth quadrant), so
    # 1 - (inv_s/n)^2 can be negative: MATLAB's sqrt is then complex and so are thk_w, thk and theta (NOT PINNED).
    cth = []
    for x in nseq:
        q = inv_s / x
        cth.append(_sqrt(1 - q * q))
    thk_w = [_n(_div(qw[i], _n(4 * cth[i]))) for i in range(nlayer)]
    thk = [_n(_div(_n(lambda_ * thk_w[i]), nseq[i])) for i in range(nlayer)]
    cplx = any(isinstance(c, complex) for c in cth)
    vt = complex if cplx else float

    th_H = mlmath._asind(inv_s / nH)
    th_L = mlmath._asind(inv_s / nL)

    S = {}
    S["n_glass"] = n_g
    S["n_glass_mn"] = n_mn
    S["layers"] = np.array([nseq, kseq, thk_w], dtype=vt).T
    S["thk"] = np.array(thk, dtype=vt).reshape(-1, 1)
    S["theta"] = np.array([_acosd(c) for c in cth], dtype=vt).reshape(-1, 1)
    S["theta_H"] = th_H
    S["theta_L"] = th_L
    S["brewster_resid"] = th_H + th_L - 90
    S["design"] = design
    S["nperiod"] = nperiod
    S["qw_total"] = msum(np.array(qw))
    S["lambda"] = lambda_
    S["aoi"] = aoi
    stack = np.array([[complex(nseq[i], 0) - 1j * kseq[i], thk[i]] for i in range(nlayer)])
    S["rt"] = thinfilm_rt(stack, n_g, n_g, aoi, lambda_)
    return S
