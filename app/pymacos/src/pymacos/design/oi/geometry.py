"""Ports of oi_fieldset.m, oi_apply_fpa.m (template folder offset_imager/) and oi_standoff.m (design/src), plus the
degree trigonometry MATLAB has built in (sind, cosd, tand, atan2d) and `mround`.

Frames: one global frame, metres, the beam enters +z.  Vectors are numpy 1-D arrays of length 3 (the MATLAB's 3x1
columns).  Angles in degrees where a name says `_deg`."""
import math

import numpy as np

from ..errors import DesignError
from .. import mlmath as _mm
from ..mlab import linspace
from ..telescope.mlinalg import mtimes3, norm3


def sind(x):
    """MATLAB sind: sine of an angle in degrees (x in deg), exact at multiples of 180 and at 90 and 270."""
    r = x % 360.0
    if r % 180.0 == 0.0:
        return 0.0
    if r == 90.0:
        return 1.0
    if r == 270.0:
        return -1.0
    return _mm.sind(x)


def cosd(x):
    """MATLAB cosd: cosine of an angle in degrees (x in deg), exact at multiples of 90."""
    r = x % 360.0
    if r % 180.0 == 90.0:
        return 0.0
    if r == 0.0:
        return 1.0
    if r == 180.0:
        return -1.0
    return _mm.cosd(x)


def tand(x):
    """MATLAB tand: tangent of an angle in degrees (x in deg).  Exact 0 at multiples of 180; +-Inf at odd multiples
    of 90 (the sign of sind)."""
    if x % 180.0 == 0.0:
        return 0.0
    if x % 180.0 == 90.0:
        return math.copysign(math.inf, sind(x))
    return _mm.tand(x)


def atan2d(y, x):
    """MATLAB atan2d: four-quadrant arc tangent in degrees (result in deg, -180 to 180)."""
    return _mm.atan2d(y, x)


def nonempty(v):
    """MATLAB ~isempty(v) for a value that may be absent (None), [] (None or an empty array) or a value: the one
    emptiness test of this package."""
    return v is not None and np.size(v) > 0


def mround(x):
    """MATLAB round: to the nearest integer, halves AWAY from zero.  x has no unit; returns an int, or NaN for a
    NaN (as MATLAB's round(NaN)), and +-Inf for +-Inf."""
    if x != x or math.isinf(x):
        return x
    return int(math.copysign(math.floor(abs(x) + 0.5), x))


def oi_fieldset(P, offset_deg, n):
    """oi_fieldset.m (lines 1 to 25): the n x n field grid over the box as an (n*n, 2) array of [XAN YAN] (deg),
    in MATLAB's column-major order of meshgrid(xg, yg) followed by (:) (x slowest, y fastest).  n = 1 gives
    [[0, offset_deg]].  n may be (nx, ny): nx across XAN, ny across YAN.  P['box_deg'] = FULL widths, deg; the grid
    is centred at YAN = offset_deg (deg).  Uses MATLAB's linspace."""
    if np.isscalar(n) and n == 1:
        return np.array([[0.0, offset_deg]])
    if np.isscalar(n):
        n = (n, n)
    xg = linspace(-P["box_deg"][0] / 2, P["box_deg"][0] / 2, n[0])
    yg = offset_deg + linspace(-P["box_deg"][1] / 2, P["box_deg"][1] / 2, n[1])
    if n[0] == 1:
        xg = np.array([0.0])
    if n[1] == 1:
        yg = np.array([float(offset_deg)])
    XG, YG = np.meshgrid(xg, yg)
    return np.column_stack([XG.flatten(order="F"), YG.flatten(order="F")])


def oi_apply_fpa(X):
    """oi_apply_fpa.m (lines 1 to 19): X['fpa'] (dict Vpt (3,), psi (3,), m and unit vector) with the refit deltas
    X['fpa_refit'] = [dz_m, tilt_deg] applied: dz (m) slides the plane along its own normal, tilt (deg) rotates the
    normal about global x through the vertex.  An absent or all-zero refit returns the base pose unchanged (the same
    dict).  Otherwise a new dict: the argument is not changed."""
    fpa = X["fpa"]
    if X.get("fpa_refit") is None or np.all(np.asarray(X["fpa_refit"]) == 0):
        return fpa
    dz = float(X["fpa_refit"][0])
    th = float(X["fpa_refit"][1])
    psi = np.asarray(fpa["psi"], float).ravel()
    n = psi / norm3(psi)
    out = dict(fpa)
    out["Vpt"] = np.asarray(fpa["Vpt"], float).ravel() + dz * n
    Rx = np.array([[1.0, 0.0, 0.0], [0.0, cosd(th), -sind(th)], [0.0, sind(th), cosd(th)]])
    out["psi"] = mtimes3(Rx, n)
    return out


def oi_standoff(EPD_m):
    """oi_standoff.m (lines 1 to 26): source-plane standoff ahead of the entrance-pupil point, m:
    max(0.75, 1.5*EPD_m).  EPD_m (m) must be a positive scalar (the MATLAB's mustBePositive)."""
    if not EPD_m > 0:
        raise DesignError("MATLAB:validators:mustBePositive", "oi_standoff: EPD_m must be positive")
    return max(0.75, 1.5 * EPD_m)


def sin2_(d1, d2):
    """sin2_ (the local function of that name at the end of oi_score.m, oi_close.m, strict_wfe_deck.m,
    strict_ladder_deck.m and ctb_stop_image.m): sin^2 of the angle between two unit vectors (3,), as |d1 x d2|^2, the
    three products and the sum in MATLAB's order.  Not 1 - dot(d1, d2)^2: for two chief rays 1e-5 rad apart that
    difference keeps five of sixteen digits (see the MATLAB comment)."""
    cx = d1[1] * d2[2] - d1[2] * d2[1]
    cy = d1[2] * d2[0] - d1[0] * d2[2]
    cz = d1[0] * d2[1] - d1[1] * d2[0]
    return cx * cx + cy * cy + cz * cz
