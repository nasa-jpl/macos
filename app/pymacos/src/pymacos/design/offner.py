"""Port of +macos/+design offner_layout.m: the chief-path chain parameters of a concentric Offner relay.

Closed-form geometry (units: meters for lengths, degrees for the returned tilts).  The chief launch angle is found
by the bisection written in the MATLAB file (80 passes of a bracket on [-0.2, 0.2]); it is ported as written, not
replaced by a library root finder.  Arithmetic follows MATLAB's order: `mlmath` for sin, cos and atan2, `mlinalg`
for the norm of a 2-vector, products written out."""
import math

import numpy as np

from . import mlmath
from .errors import DesignError
from .mltext import sprintf
from .telescope.mlinalg import normv


def _positive_scalar(x, name):
    """`(1,1) double {mustBePositive}`."""
    a = np.asarray(x)
    if a.size != 1 or a.dtype.kind not in "biuf":
        raise DesignError("MATLAB:validation:IncompatibleSize", "%s must be a scalar double (1x1)." % name)
    v = float(a.reshape(-1)[0])
    if not (v > 0):                                    # NaN is not positive
        raise DesignError("MATLAB:validators:mustBePositive", "%s must be positive." % name)
    return v


def _fail(msg):
    """A bare MATLAB `assert(cond, msg)`: empty identifier."""
    raise DesignError("", msg)


def _dot2(a, b):
    """MATLAB `a.'*b` of two 2-vectors: two products added (the order of two terms does not matter)."""
    return a[0] * b[0] + a[1] * b[1]


def _sign(x):
    return float(np.sign(x))


def _bounce(p, d, r, which):
    """MATLAB bounce_: intersect p + s*d with the circle |x| = r about the origin and reflect.  'far' takes the
    larger s, 'near' the smaller positive one."""
    b = _dot2(p, d)
    c = _dot2(p, p) - r * r
    disc = b * b - c
    if not (disc > 0):
        _fail(sprintf('offner_layout: chief misses the r=%.3g sphere', r))
    sq = math.sqrt(disc)
    s1 = -b - sq
    s2 = -b + sq
    if which == 'far':
        s = s2
    else:
        # s = min(s1(s1>1e-12), s2): an empty s1(...) makes the result empty
        s = min(s1, s2) if s1 > 1e-12 else None
    if s is None or not (s > 0):
        _fail('offner_layout: no forward intersection')
    P = p + s * d
    n = P / normv(P)                                   # radial (sign-invariant)
    dout = d - (2 * _dot2(d, n)) * n
    return P, dout


def _miss(O, a, R, Q):
    """MATLAB miss_: signed lateral miss of the once-reflected chief from the point Q."""
    d0 = np.array([mlmath.sin(a), -mlmath.cos(a)])
    P1, d1 = _bounce(O, d0, R, 'far')
    v = Q - P1
    return d1[0] * v[1] - d1[1] * v[0]


def _wrap(x):
    """MATLAB wrap_: mod(x + pi, 2*pi) - pi (Python's float remainder is the exact fmod with the sign of the
    divisor, as MATLAB's mod)."""
    return ((x + math.pi) % (2 * math.pi)) - math.pi


def _tilt(din, dout):
    """MATLAB tilt_: signed mirror tilt (rad) from normal incidence that folds din into dout."""
    dev = float(mlmath.atan2(din[0] * dout[1] - din[1] * dout[0], _dot2(din, dout)))
    return _wrap(dev - math.pi) / 2


def offner_layout(R, h, *, fno=18):
    """Port of offner_layout.m.  R: radius of the concave sphere (m, > 0); h: ring radius of the object (m, > 0,
    below R/2); fno: beam f/number for the clearance number (> 0, default 18).
    Returns (legs, tilts, geom): legs = [|O->P1| |P1->P2| |P2->P3| |P3->I|] (m, along the chief), tilts = the signed
    tilts of the three mirror normals (degrees), geom a dict with MATLAB's fields O, P1, P2, P3, I (1-D arrays of
    (y, z), m), R, h, inc_deg (incidence angles, as MATLAB computes them: the tilts in RADIANS, absolute values)
    and conv_clear_m.
    Raises DesignError: `MATLAB:validators:mustBePositive` / `MATLAB:validation:IncompatibleSize` (arguments),
    `offner_layout:ring`, `offner_layout:bracket`, and '' for the asserts (misses, closure invariants)."""
    R = _positive_scalar(R, "R")
    h = _positive_scalar(h, "h")
    fno = _positive_scalar(fno, "fno")
    with np.errstate(all='ignore'):
        if h >= R / 2:
            raise DesignError('offner_layout:ring',
                              sprintf('ring radius h=%.3g must be well inside R/2=%.3g.', h, R / 2))
        O = np.array([h, 0.0])
        V2 = np.array([0.0, -R / 2])

        # -- chief launch angle: once-reflected ray passes through V2
        alo = -0.2
        ahi = 0.2
        flo = _miss(O, alo, R, V2)
        fhi = _miss(O, ahi, R, V2)
        if _sign(flo) == _sign(fhi):
            raise DesignError('offner_layout:bracket',
                              sprintf('chief bracket failed (h/R = %.3g too large?)', h / R))
        for _ in range(80):
            am = 0.5 * (alo + ahi)
            fm = _miss(O, am, R, V2)
            if _sign(fm) == _sign(flo):
                alo = am
                flo = fm
            else:
                ahi = am
        a0 = 0.5 * (alo + ahi)

        # -- trace the chief through the three reflections
        d0 = np.array([mlmath.sin(a0), -mlmath.cos(a0)])
        P1, d1 = _bounce(O, d0, R, 'far')
        P2, d2 = _bounce(P1, d1, R / 2, 'near')
        P3, d3 = _bounce(P2, d2, R, 'far')
        sI = -P3[1] / d3[1]
        I = P3 + sI * d3

        legs = np.array([normv(P1 - O), normv(P2 - P1), normv(P3 - P2), sI])
        tilts = np.array([_tilt(d0, d1), _tilt(d1, d2), _tilt(d2, d3)])

        # -- closure invariants
        if not (abs(I[0] + h) < 1e-9 * max(1.0, R)):
            _fail(sprintf('offner_layout: image at y=%.3e, expected %.3e (1:1 inversion)', I[0], -h))
        if not (abs(legs[0] - legs[3]) < 1e-9 * max(1.0, R)):
            _fail(sprintf('offner_layout: path asymmetry |O-P1|=%.6f vs |P3-I|=%.6f', legs[0], legs[3]))
        if not (abs(tilts[0] - tilts[2]) < 1e-9):
            _fail(sprintf('offner_layout: tilt asymmetry a1=%.6f vs a3=%.6f', tilts[0], tilts[2]))

        # -- convex-vignetting clearance at the z = -R/2 plane
        sV = (-R / 2 - O[1]) / d0[1]
        yV = O[0] + sV * d0[0]
        beam_r = legs[0] / (2 * fno)
        geom = dict(O=O, P1=P1, P2=P2, P3=P3, I=I, R=R, h=h, inc_deg=np.abs(tilts),
                    conv_clear_m=abs(yV) - beam_r)
        tilts = tilts * 180 / math.pi
    return legs, tilts, geom
