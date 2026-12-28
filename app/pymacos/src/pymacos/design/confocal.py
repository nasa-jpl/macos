"""Confocal fold search of a chain of tilted mirrors.  Ports of `design/src/linear_astig_fold.m`,
`confocal_start.m` and `confocal_fold.m` of the MATLAB library.  Lengths in metres, tilts in degrees."""
import math
import warnings

import numpy as np

from . import mlmath
from .errors import DesignError, DesignWarning
from .fieldzone import field_zone_lmon
from .mlab import mmean
from .mltext import sprintf
from .reports import _check_logical, _check_scalar, wfe_field_diag
from .telescope import Telescope

_MODES = (3, 4, 5, 9, 10, 11, 12, 13, 19, 20, 21, 22, 23, 24, 25)


def _field_(lay, name):
    """MATLAB `lay.(name)` of a struct: a dict's key."""
    return lay[name]


def _k_arg(k):
    """`k (1,1) double {mustBeInteger, mustBePositive}`."""
    a = np.asarray(k, dtype=float)
    if a.size != 1:
        raise DesignError("MATLAB:validation:IncompatibleSize", "k must be a scalar (1x1).")
    v = float(a.reshape(-1)[0])
    if not (math.isfinite(v) and v == math.floor(v)):
        raise DesignError("MATLAB:validators:mustBeInteger", "k must be integer-valued.")
    if not (v > 0):
        raise DesignError("MATLAB:validators:mustBePositive", "k must be positive.")
    return int(v)


def linear_astig_fold(lay, k):
    """First-order fold tilt of mirror K for which a chain of tilted mirrors has no astigmatism linear in field
    (MATLAB `linear_astig_fold`, linear_astig_fold.m).

    `tilt, info = linear_astig_fold(lay, k)` returns `lay['tilt_deg'][k-1]` (deg; `k` is MATLAB's 1-based mirror
    number) solved from the confocal condition, the other folds as given:

        sum over mirrors k of  (1 + m_k) tan(t_k) prod_{j>k} m_j  =  0

    m_k = s'_k / s_k is mirror k's paraxial magnification (object at infinity: m_1 = 0), from the base radii and
    spacings alone, a virtual object counted negative.  No trace: it costs nothing, so a layout search can tie
    one fold for every candidate.  CONFOCAL_FOLD finds the same fold from the engine (each mirror figured alone,
    the astigmatism read off the field); this is its start.

    `lay` (dict): `R` (|radii|, m), `spacing` (m, one fewer than the mirrors), `tilt_deg`, `convex` (logical,
    optional).  `info` (dict): `m` (magnifications), `efl_m` (the first-order focal length), `image_m` (image
    distance after each mirror, m), `weights` (the coefficient of each tan(t)).  A mirror with no lever on the
    linear astigmatism (|weight| < 1e-12) raises DesignError `linear_astig_fold:noLever`; a `k` beyond the
    mirrors, `linear_astig_fold:mirror`.  Units are as the layout's: lengths m, tilts deg, `tilt` deg."""
    if not isinstance(lay, dict):
        raise DesignError("MATLAB:validation:UnableToConvert", "lay must be a struct.")
    k = _k_arg(k)
    R = np.asarray(lay["R"], dtype=float).reshape(-1)
    n = R.size
    if k > n:
        raise DesignError("linear_astig_fold:mirror", "mirror %d of %d." % (k, n))
    sp = np.asarray(lay["spacing"], dtype=float).reshape(-1)
    cvx = np.zeros(n, dtype=bool)
    if "convex" in lay and np.size(lay["convex"]) > 0:
        cvx = np.asarray(lay["convex"]).astype(bool).reshape(-1).copy()
    f = R / 2
    f[cvx] = -f[cvx]
    m = np.zeros(n)
    si = np.zeros(n)
    si[0] = f[0]                                   # object at infinity
    with np.errstate(all="ignore"):                # MATLAB divides by zero to Inf and NaN
        for j in range(1, n):
            s = sp[j - 1] - si[j - 1]              # > 0: a real object
            si[j] = 1 / (1 / f[j] - 1 / s)
            m[j] = si[j] / s
        w = np.zeros(n)
        for j in range(n):
            w[j] = (1 + m[j]) * _prod_(m[j + 1:n])
    if abs(w[k - 1]) < 1e-12:
        raise DesignError("linear_astig_fold:noLever",
                          sprintf("mirror %d has no lever on the linear astigmatism (weight %.2g).", k, w[k - 1]))
    tt = mlmath.tand(np.asarray(lay["tilt_deg"], dtype=float).reshape(-1))
    o = [i for i in range(n) if i != k - 1]        # setdiff(1:n, k)
    with np.errstate(all="ignore"):
        tot = w[o[0]] * tt[o[0]] if o else 0.0     # sum([]) is 0
        for i in o[1:]:                            # MATLAB's sum of a few products, left to right
            tot = tot + w[i] * tt[i]
        tilt = mlmath.atand(-tot / w[k - 1])
        info = {"m": m, "efl_m": abs(f[0] * _prod_(m[1:n])), "image_m": si, "weights": w}
    return float(tilt), info


def _prod_(x):
    """MATLAB `prod(x)` of a short vector (the empty product is 1): the elements multiplied left to right."""
    p = 1.0
    for v in x:
        p = p * v
    return p


# ------------------------------------------------------------------------------------------------------------
def _modes_arg(modes):
    """`modes (1,:) double {mustBeInteger, mustBePositive}`: a row of whole numbers above 0.  MATLAB's `arguments`
    block takes a column vector for a `(1,:)` argument and makes it a row (as `reports._row_double` does); a matrix of
    two rows and two columns or more is refused."""
    a = np.asarray(modes)
    if a.dtype.kind not in "biuf" or a.ndim > 2 or (a.ndim == 2 and min(a.shape) != 1 and a.size > 0):
        raise DesignError("MATLAB:validation:IncompatibleSize", "modes must be 1 x n.")
    a = a.astype(float).reshape(-1)
    if not bool(np.all(np.isfinite(a) & (a == np.floor(a)))):
        raise DesignError("MATLAB:validators:mustBeInteger", "modes must be integer-valued.")
    if not bool(np.all(a > 0)):
        raise DesignError("MATLAB:validators:mustBePositive", "modes must be positive.")
    return a


def _text_arg(v, name):
    """`(1,:) char`."""
    if not isinstance(v, str):
        raise DesignError("MATLAB:validation:UnableToConvert", "%s must be text." % name)
    return v


def _positive_scalar(v, name):
    """`(1,1) double {mustBePositive}`."""
    x = _check_scalar(v, name)
    if not (x > 0):
        raise DesignError("MATLAB:validators:mustBePositive", "%s must be positive." % name)
    return x


def _lay_arg(lay):
    """`lay (1,1) struct`: a dict."""
    if not isinstance(lay, dict):
        raise DesignError("MATLAB:validation:UnableToConvert", "lay must be a struct.")


def confocal_start(lay, *, modes=_MODES, type="BornWolf", field_arcmin=1.0, zone_margin=1.05, model_size=256,
                   grid_npts=41, max_iters=200, quiet=False):
    """CONFOCAL_START (confocal_start.m): a tilted-sphere N-mirror layout with each mirror figured ALONE to make
    its own image of the axial point sharp: the start a sphere + Zernike (freeform) design is polished from.

    `t, info = confocal_start(lay)` builds the all-sphere tilted-fold layout `lay` and figures its mirrors one at
    a time, in the light's order: M1 for its own focus, M2 (with M1 figured) for the image it forms, and so on to
    the last mirror and the focal plane.  Each solve is ONE mirror at ONE field (`Telescope.optimize_freeform`,
    the mirror's Zernike departure), so it is well posed and takes seconds; the chain of sharp intermediate
    images it leaves is the confocal chain of off-axis conics, written as sphere + Zernike.  `t` is the N-mirror
    Telescope, built, with the departures set.

    `lay` (dict): `D` aperture diameter (m), `wavelength` (m), `R` |radius| of each mirror (m), N >= 3, `spacing`
    mirror k -> k+1 along the folded chief ray (m), N-1 numbers, `tilt_deg` fold tilt of each mirror about x
    (deg), N numbers, `convex` N logicals (default all concave).

    Keyword-only: `modes` Zernike modes of every departure (default the plane-symmetric BornWolf set through
    radial order 6), `type` ('BornWolf'), `field_arcmin` the half-field the surfaces' zones are sized for (1),
    `zone_margin` normalization radius / measured zone (1.05, at least 1), `model_size` (256), `grid_npts` (41),
    `max_iters` (200), `quiet` (False).

    `info` (dict): `before`, `after` rms wavefront error of each single-mirror solve (m, tilt removed), `zone`
    (N x 2: the beam's radius at the axial field and the radius of the zone the fields use, m), `lmon` the
    normalization radius given each mirror (m), `n_iter`, `stop` (list of text) per solve, `linear_astig_m`
    ([x-field, y-field] astigmatism LINEAR in field at `field_arcmin`, m, Zernike coefficient).

    NORMALIZATION RADIUS.  Each mirror's Zernike radius is the zone its beams use over the field
    (`field_zone_lmon`, by rays, on the stage where the mirrors before it are already figured: an unfigured
    mirror upstream spreads the rays over ten times the true beam), times `zone_margin`.

    THE STAND-IN FLATS.  The builder lays out three or more mirrors.  While mirror k is figured, the mirrors after
    it are FLAT folds set inside the converging beam, so the focal plane sits at mirror k's own image.  A mirror's
    frame depends only on what is before it, so its departure goes over to the full layout unchanged.  Every
    mirror must leave a REAL image (a converging beam); a layout with a diverging or collimated leg is refused
    (`macos:design:confocal_start:noRealImage`); a layout of the wrong size, `macos:design:confocal_start:layout`.
    The solves' `focalRatioMoved` warning is silenced for them."""
    _lay_arg(lay)
    modes = _modes_arg(modes)
    type = _text_arg(type, "type")
    field_arcmin = _positive_scalar(field_arcmin, "field_arcmin")
    zone_margin = _check_scalar(zone_margin, "zone_margin")
    if not (zone_margin >= 1):
        raise DesignError("MATLAB:validators:mustBeGreaterThanOrEqual", "zone_margin must be at least 1.")
    model_size = _check_scalar(model_size, "model_size")
    grid_npts = _check_scalar(grid_npts, "grid_npts")
    max_iters = _check_scalar(max_iters, "max_iters")
    quiet = _check_logical(quiet, "quiet")

    lay = dict(lay)
    R = np.asarray(lay["R"], dtype=float).reshape(-1)
    N = R.size
    if N < 3 or np.size(lay["spacing"]) != N - 1 or np.size(lay["tilt_deg"]) != N:
        raise DesignError("macos:design:confocal_start:layout",
                          "layout: R and tilt_deg for N >= 3 mirrors and N-1 spacings (got %d, %d, %d)." % (
                              N, np.size(lay["tilt_deg"]), np.size(lay["spacing"])))
    if "convex" not in lay or np.size(lay["convex"]) == 0:
        lay["convex"] = np.zeros(N, dtype=bool)
    lay["convex"] = np.asarray(lay["convex"]).astype(bool).reshape(-1)
    sImg = image_distances_(lay)                                 # each mirror's image, m after it
    bad = None
    for i in range(N):
        if not (sImg[i] > 0):
            bad = i
            break
    if bad is not None:
        raise DesignError("macos:design:confocal_start:noRealImage",
                          sprintf("mirror %d leaves no real image (paraxial image %.4g m after it): it cannot be "
                                  "figured alone for a sharp image.", bad + 1, sImg[bad]))
    h = (math.pi / 180) * (field_arcmin / 60)                    # deg2rad
    edge = h * np.array([[1, 0], [-1, 0], [0, 1], [0, -1], [1, 1], [1, -1], [-1, 1], [-1, -1]], dtype=float)
    lam = float(lay["wavelength"])
    FF = [None] * N
    info = {"before": np.zeros(N), "after": np.zeros(N), "zone": np.zeros((N, 2)), "lmon": np.zeros(N),
            "n_iter": np.zeros(N), "stop": [None] * N, "linear_astig_m": np.array([math.nan, math.nan])}
    opts = {"modes": modes, "type": type, "model_size": model_size, "grid_npts": grid_npts}
    # A single-mirror solve from a sphere starts with a beam hundreds of waves out: the cone its rays make is not
    # a focal ratio, and the solve's report that the focal ratio "moved" compares that with the true one.
    # Silenced for these solves only (MATLAB's warning('off', id) with an onCleanup).
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=r".*moved the focal ratio at the detector", category=DesignWarning)
        for k in range(1, N + 1):
            t = build_(lay, k, FF, sImg, opts)
            info["zone"][k - 1, :] = [field_zone_lmon(t, [k], np.zeros((0, 2)), margin=1)[0],
                                      field_zone_lmon(t, [k], edge, margin=1)[0]]
            info["lmon"][k - 1] = zone_margin * info["zone"][k - 1, 1]
            r = t.optimize_freeform([k], modes=modes, type=type, fields_arcmin=np.zeros(0), max_iters=max_iters,
                                    lmon=float(info["lmon"][k - 1]))
            FF[k - 1] = t.spec["elt"][k - 1]["freeform"]
            info["before"][k - 1] = float(np.asarray(r["wfe_before"], dtype=float).reshape(-1)[0])
            info["after"][k - 1] = float(np.asarray(r["wfe_after"], dtype=float).reshape(-1)[0])
            info["n_iter"][k - 1] = float(r["n_iter"])
            info["stop"][k - 1] = r["stop"]
            if not quiet:
                print(sprintf("    M%d alone: %9.1f -> %.5f waves (%s, %d iterations); beam radius %.4f m, zone "
                              "%.4f m, largest coefficient %.3g mm",
                              k, info["before"][k - 1] / lam, info["after"][k - 1] / lam,
                              r["stop"], int(r["n_iter"]), info["zone"][k - 1, 0], info["zone"][k - 1, 1],
                              1e3 * float(np.max(np.abs(FF[k - 1]["coef"])))))
    # astigmatism LINEAR in field: the part of the astigmatism coefficient that is odd in the field.  A field
    # along x shows it in the 45-degree term, a field along y in the 0-degree term (the two agree for a
    # plane-symmetric layout); the EVEN part (quadratic astigmatism, field curvature) is not it.
    d = wfe_field_diag(t, h * np.array([[1, 0], [-1, 0], [0, 1], [0, -1]], dtype=float), quiet=True)
    z56 = d["z56"]
    info["linear_astig_m"] = np.array([(z56[0, 1] - z56[1, 1]) / 2, (z56[2, 0] - z56[3, 0]) / 2])
    if not quiet:
        print(sprintf("    astigmatism linear in field at %g arcmin: %+.3f waves (x field), %+.3f waves (y field)",
                      field_arcmin, info["linear_astig_m"][0] / lam, info["linear_astig_m"][1] / lam))
    return t, info


def image_distances_(lay):
    """confocal_start.m's local `image_distances_`: the paraxial image distance after each mirror (m; > 0 a real
    image ahead of the light), the object at infinity, the chain unfolded.  `lay` as `confocal_start`'s.  A zero
    divisor gives Inf or NaN as MATLAB's does."""
    R = np.asarray(lay["R"], dtype=float).reshape(-1)
    sp = np.asarray(lay["spacing"], dtype=float).reshape(-1)
    cvx = np.asarray(lay["convex"]).astype(bool).reshape(-1)
    N = R.size
    s = np.zeros(N)
    obj = np.float64(math.inf)                                   # object distance before mirror k
    with np.errstate(all="ignore"):
        for k in range(N):
            f = np.float64(R[k]) / 2
            if cvx[k]:
                f = -f
            s[k] = np.float64(1) / (np.float64(1) / f - np.float64(1) / obj)
            if k < N - 1:
                obj = np.float64(sp[k]) - s[k]
    return s


def build_(lay, k, FF, sImg, opts):
    """confocal_start.m's local `build_`: the layout with mirrors 1..k as given (their departures `FF` set) and
    the mirrors after k replaced by flat folds inside mirror k's converging beam, so that the derived focal plane
    is mirror k's own image.  `k` is MATLAB's (1-based) mirror number; `FF` a list of N freeform dicts or None;
    `opts` a dict with `modes`, `type`, `model_size`, `grid_npts`.  Returns the built Telescope."""
    R = np.asarray(lay["R"], dtype=float).reshape(-1).copy()
    N = R.size
    sp = np.asarray(lay["spacing"], dtype=float).reshape(-1).copy()
    cvx = np.asarray(lay["convex"]).astype(bool).reshape(-1).copy()
    tilt = np.asarray(lay["tilt_deg"], dtype=float).reshape(-1)
    if k < N:
        R[k:N] = 1e9
        cvx[k:N] = False
        sp[k - 1:N - 1] = sImg[k - 1] / (N - k + 1)              # equal steps toward the image
    t = Telescope(family="TMA", aperture_diameter_m=float(lay["D"]), model_size=opts["model_size"],
                  wavelength_m=float(lay["wavelength"]), grid_npts=opts["grid_npts"])
    t.set_base_sphere(True)
    for j in range(N):
        if j < N - 1:
            t.add_mirror("M%d" % (j + 1), radius_m=R[j], tilt_deg=tilt[j], convex=bool(cvx[j]),
                         spacing_after_m=sp[j])
        else:
            t.add_mirror("M%d" % (j + 1), radius_m=R[j], tilt_deg=tilt[j], convex=bool(cvx[j]),
                         spacing_after="derive")
    t.add_focal_plane("FP")
    with warnings.catch_warnings():
        if k < N:
            # the builder's conic seed inverts a matrix that a flat (R = 1e9 m) makes near-singular; the seed is not
            # used (base spheres), so MATLAB turns that warning off here and only here (confocal_start.m, the
            # `warning('off', 'MATLAB:nearlySingularMatrix')` with an onCleanup in `build_`)
            warnings.filterwarnings("ignore", message=r"Matrix is close to singular or badly scaled",
                                    category=DesignWarning)
        t.build()
        did = False
        for j in range(1, min(k, len(FF)) + 1):
            if FF[j - 1] is not None:
                f = FF[j - 1]
                t.set_freeform(j, f["modes"], f["coef"], type=f["type"], lmon=f["lmon"])
                did = True
        if did:
            t.build()
    return t


def confocal_fold(lay, k, *, step_deg=0.5, tol_waves=0.01, max_steps=8, modes=_MODES, type="BornWolf",
                  field_arcmin=1.0, model_size=256, grid_npts=41, quiet=False):
    """CONFOCAL_FOLD (confocal_fold.m): the fold tilt of mirror K for which a tilted-mirror layout has NO
    astigmatism linear in field.

    `tilt, info = confocal_fold(lay, k)` varies `lay['tilt_deg'][k-1]` (deg; `k` is MATLAB's 1-based mirror
    number) until the confocal start of the layout (`confocal_start`: each mirror figured alone for a sharp axial
    image) shows no field-linear astigmatism, and returns that tilt (deg).  A secant search from the layout's
    own tilt: the astigmatism is close to linear in a fold's tangent, so three or four confocal starts settle it.

    Keyword-only: `step_deg` first secant step, deg (0.5), `tol_waves` (0.01, waves at `field_arcmin`),
    `max_steps` (8), and `confocal_start`'s `modes`, `type`, `field_arcmin`, `model_size`, `grid_npts`, `quiet`.

    `info` (dict): `tilts` every trial (deg), `linear_astig_m` the reading at each (m, the mean of the x-field
    and y-field readings), `converged` (bool).  When the search does not converge a `DesignWarning`
    `macos:design:confocal_fold:notConverged` is raised and the best trial is returned.  The move of a fold moves
    every mirror after it: read the packaging (`design_report`, `check_clipping`) of the layout this returns."""
    _lay_arg(lay)
    k = _k_arg(k)
    step_deg = _check_scalar(step_deg, "step_deg")
    tol_waves = _positive_scalar(tol_waves, "tol_waves")
    max_steps = _check_scalar(max_steps, "max_steps")
    modes = _modes_arg(modes)
    type = _text_arg(type, "type")
    field_arcmin = _positive_scalar(field_arcmin, "field_arcmin")
    model_size = _check_scalar(model_size, "model_size")
    grid_npts = _check_scalar(grid_npts, "grid_npts")
    quiet = _check_logical(quiet, "quiet")
    lam = float(lay["wavelength"])
    tilts0 = np.asarray(lay["tilt_deg"], dtype=float).reshape(-1)
    if k > tilts0.size:
        raise DesignError("MATLAB:badsubscript", "Index exceeds the number of array elements (%d)." % tilts0.size)

    def read_(x):
        L = dict(lay)
        tl = tilts0.copy()
        tl[k - 1] = x
        L["tilt_deg"] = tl
        _t, ci = confocal_start(L, modes=modes, type=type, field_arcmin=field_arcmin, model_size=model_size,
                                grid_npts=grid_npts, quiet=True)
        la = mmean(ci["linear_astig_m"])
        if not quiet:
            print(sprintf("    M%d fold %9.4f deg: astigmatism linear in field %+9.4f waves at %g arcmin",
                          k, x, la / lam, field_arcmin))
        return la

    x = float(tilts0[k - 1])
    y = read_(x)
    tilts = [x]
    astig = [y]
    converged = abs(y) <= tol_waves * lam
    xn = x + step_deg
    while not converged and len(tilts) < max_steps:
        yn = read_(xn)
        tilts.append(xn)
        astig.append(yn)
        if abs(yn) <= tol_waves * lam:
            converged = True
            break
        x0 = tilts[-2]
        y0 = astig[-2]
        if yn == y0:
            break
        xn = xn - yn * (xn - x0) / (yn - y0)
    best = 0                                                     # [~, best] = min(abs(...)): NaNs skipped
    bv = math.nan
    for i, v in enumerate(astig):
        a = abs(v)
        if not math.isnan(a) and (math.isnan(bv) or a < bv):
            bv = a
            best = i
    tilt = tilts[best]
    if not converged:
        warnings.warn(DesignWarning(
            "macos:design:confocal_fold:notConverged",
            sprintf("M%d fold: %.3g waves of linear astigmatism left at %.4f deg after %d trials.",
                    k, abs(astig[best]) / lam, tilt, len(tilts))), stacklevel=2)
    info = {"tilts": np.array(tilts), "linear_astig_m": np.array(astig), "converged": bool(converged)}
    return float(tilt), info
