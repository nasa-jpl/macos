"""Exit-pupil SURFACE quality of the loaded system.  Port of `+macos/pupil_quality.m` of the MATLAB library
(`macos.pupil_quality`); in Python it is `pymacos.design.pupilq.pupil_quality`, and it acts on the system loaded in the
engine of `pymacos.design.session`.

The engine wrappers the MATLAB calls (`get_src_fov`, `trace`, `fex`, `get_ray_info`, `xps`, `num_elt`) are the
functions of the binding `pymacos.macos`: `src_fov`, `trace_rays`, `fex` followed by `xp` (MATLAB's `fex` returns
the pupil's `vpt` and `psi` read back with `xp_get`), `getRayInfo`, `xps`, `num_elt`.  Engine element numbers are
MATLAB's (1-based)."""
import math

import numpy as np

from . import mlmath, session
from .mlab import lsq, mmean, mtimes
from .mltext import sprintf
from .errors import DesignError
from .telescope.mlinalg import cross3, dot3, norm3, rowtimes3

_NAMES = ["piston", "tilt_x", "tilt_y", "defocus", "astig0", "astig45", "coma_x", "coma_y", "spherical"]


def _ep_elt_arg(x):
    """`ep_elt (1,1) double {mustBeInteger, mustBePositive}`."""
    a = np.asarray(x, dtype=float)
    if a.size != 1:
        raise DesignError("MATLAB:validation:IncompatibleSize", "ep_elt must be a scalar (1x1).")
    v = float(a.reshape(-1)[0])
    if not (math.isfinite(v) and v == math.floor(v)):
        raise DesignError("MATLAB:validators:mustBeInteger", "ep_elt must be integer-valued.")
    if not (v > 0):
        raise DesignError("MATLAB:validators:mustBePositive", "ep_elt must be positive.")
    return int(v)


def _quiet_arg(x):
    """`quiet (1,1) logical`."""
    a = np.asarray(x)
    if a.size != 1:
        raise DesignError("MATLAB:validation:IncompatibleSize", "quiet must be a scalar (1x1).")
    return bool(a.reshape(-1)[0])


def pupil_quality(ep_elt=None, *, quiet=False):
    """Exit-pupil SURFACE quality of the loaded system (MATLAB `macos.pupil_quality`, pupil_quality.m).

    Runs the engine XPS command (the field-differential exit-pupil finder, FEX generalized to the whole ray
    grid), reads the per-ray crossing cloud, and fits a low-order Zernike model of the pupil SURFACE in the FLAT
    entrance-pupil coordinate.  Pure geometry, no OPD.

    For an unobscured or folded system the pupil is generally NOT flat: a non-zero DEFOCUS is pupil curvature,
    ASTIG the pupil astigmatism that a coronagraph's flat Lyot or DM conjugate must be corrected for.  TILT and
    PISTON are reference-frame terms (the FEX chief-ray normal against the surface's mean plane) and removable.

    `ep_elt` is the exit-pupil return surface (a Return or Reference element, MATLAB's 1-based number; default
    the number of elements minus 1).  A stop must be set.  The nominal trace is restored before returning.
    `quiet` False prints the summary (lengths in mm).

    Returns a dict (lengths in metres): `vertex` (3,), `normal` (3,) (pupil vertex = FEX, and surface normal),
    `chief_vs_fex`, `radius`, `diameter`, `defocus` (Zernike Z4), `astig` [astig0 astig45], `coma` [x y],
    `spherical`, `tilt` [x y] (reference-frame, removable), `sag_rms`, `sag_pv`, `fit_resid`, `zern` (the nine
    coefficients), `names` (list of str), `uv` (N, 2) (flat entrance coordinates), `sag` (N,) (per-ray sag),
    `npass`, `ep_elt`."""
    m = session.engine()
    if ep_elt is None:
        ep_elt = int(m.num_elt()) - 1                   # the arguments block's default: macos.num_elt()-1
    ep_elt = _ep_elt_arg(ep_elt)
    quiet = _quiet_arg(quiet)
    nE = int(m.num_elt())
    with session.quiet():
        _zsrc, _pos, src_dir, _finite = m.src_fov()
    src_dir = np.array(src_dir, dtype=float).reshape(-1)
    cd0 = src_dir / norm3(src_dir)

    # reference vertex + normal (FEX chief ray) -- also the chief cross-check
    _trace_(nE)
    vpt, psi, _rad = fex(1)
    V0 = np.array(vpt, dtype=float).reshape(-1)
    psi = np.array(psi, dtype=float).reshape(-1)
    psi0 = psi / norm3(psi)

    # FLAT entrance coords (u,v): transverse part of the M1 hit (sag dropped)
    a1, a2 = perpbasis_(cd0)
    nRay = _trace_(1)
    pos1 = _ray_pos_(nRay)[0]
    d1 = pos1 - pos1[:, 0:1]
    U = rowtimes3(a1, d1)
    V = rowtimes3(a2, d1)
    rho = mlmath.hypot(U, V)

    # engine XPS -> per-ray exit-pupil crossing cloud in the ray buffer
    with session.quiet():
        m.xps(ep_elt)
    P, good = _ray_pos_(nRay)

    # decompose sag(u,v) against (V0,psi0); fit low-order Zernikes
    D = P - V0.reshape(3, 1)
    sag = D[0] * psi0[0] + D[1] * psi0[1] + D[2] * psi0[2]
    ii = good & np.isfinite(sag)
    Rm = np.max(rho[ii])
    u = U[ii] / Rm
    v = V[ii] / Rm
    sg = sag[ii]
    c, names = zfit_(u, v, sg)
    resid = sg - mtimes(zbasis_(u, v), c)

    _trace_(nE)                 # restore nominal grid (xps left the diff field)

    def gi(nm):
        return float(c[names.index(nm)])

    Pi = P[:, ii]
    T = (Pi - V0.reshape(3, 1)) - psi0.reshape(3, 1) * sag[ii].reshape(1, -1)
    lat = np.array([norm3(T[:, j]) for j in range(T.shape[1])])   # vecnorm: the transverse extent (pupil plane)
    P1 = P[:, 0]
    pq = {"vertex": V0, "normal": psi0, "chief_vs_fex": norm3(P1 - V0),
          "radius": float(np.max(lat)), "diameter": 2 * float(np.max(lat)),
          "defocus": gi("defocus"), "astig": np.array([gi("astig0"), gi("astig45")]),
          "coma": np.array([gi("coma_x"), gi("coma_y")]), "spherical": gi("spherical"),
          "tilt": np.array([gi("tilt_x"), gi("tilt_y")]),
          "sag_rms": _rms_(sg), "sag_pv": float(np.max(sg) - np.min(sg)), "fit_resid": _rms_(resid),
          "zern": c.reshape(-1).copy(), "names": list(names),
          "uv": np.column_stack([U[ii], V[ii]]),
          "sag": sag[ii].copy(), "npass": int(np.count_nonzero(ii)), "ep_elt": ep_elt}

    if not quiet:
        print(sprintf("exit-pupil surface @ elt %d  vertex [%.3f %.3f %.3f] m"
                      "  diam %.1f mm\n"
                      "  defocus %+.3f  astig [%+.3f %+.3f]  coma [%+.3f %+.3f]"
                      "  sph %+.3f  (mm)\n"
                      "  sag %.3f mm RMS (%.3f P-V)  fit resid %.3f mm"
                      "  chief-vs-FEX %.1e m\n",
                      ep_elt, V0[0], V0[1], V0[2], pq["diameter"] * 1e3,
                      pq["defocus"] * 1e3, pq["astig"][0] * 1e3, pq["astig"][1] * 1e3,
                      pq["coma"][0] * 1e3, pq["coma"][1] * 1e3, pq["spherical"] * 1e3,
                      pq["sag_rms"] * 1e3, pq["sag_pv"] * 1e3, pq["fit_resid"] * 1e3, pq["chief_vs_fex"]),
              end="")
    return pq


# ---- engine wrappers (MATLAB's macos.trace and macos.get_ray_info) -----------------------------------------------
def _trace_(k):
    """MATLAB `s = macos.trace(k)`: the number of rays of the trace to element `k`."""
    m = session.engine()
    with session.quiet():
        _rms, n_rays, _n_pts = m.trace_rays(int(k))
    return int(n_rays)


def _ray_pos_(n):
    """MATLAB `r = macos.get_ray_info(n)`: `(r.pos (3, n), r.ok_trace (n,) bool)`."""
    m = session.engine()
    with session.quiet():
        pos, _dr, _opl, ok_trace, _ok_pass = m.getRayInfo(int(n))
    return np.asarray(pos, dtype=float), np.asarray(ok_trace, dtype=bool).reshape(-1)


def fex(mode=1):
    """MATLAB `macos.fex(mode)` (fex.m) as `pupil_quality` calls it: find the exit pupil, centred on the chief ray
    (`mode` 1) or the centroid (0), and return `(vpt, psi, rad)` as the engine holds them.  The binding's own `fex`
    raises a plain exception; MATLAB's raises `DesignError` with an identifier that says which: `macos:fex:tooFewElts`
    (3 elements or fewer), `macos:fex:noPupilElt` (element nElt-1 is not a Return or Reference surface: the message
    names the element and its type), `macos:fex:noStop` (no aperture stop is set)."""
    m = session.engine()
    n = int(m.num_elt())
    if n <= 3:
        raise DesignError("macos:fex:tooFewElts", "fex: needs more than 3 elements (have %d)." % n)
    try:
        with session.quiet():
            m.fex(mode)
    except Exception:
        ep = -1
        ep_type = ""
        try:
            ep = n - 1
            info = m.elt_info(ep)
            if info["elt_id"] in (3, 8):
                ep = -1
            else:
                ep_type = info["type"]
        except Exception:
            pass
        if ep > 0:
            raise DesignError(
                "macos:fex:noPupilElt",
                "fex could not find the exit pupil: element %d (nElt-1) is a %s, not a Return/Reference surface, "
                "so this Rx has no exit-pupil element to place.  Add one -- macos.design.Telescope.add_pupil, or "
                "the FP-Return-before-ExitPupil 2-pass recipe." % (ep, ep_type))
        raise DesignError(
            "macos:fex:noStop",
            'fex could not find the exit pupil: no aperture stop is set, so the chief ray (and hence the pupil) is '
            'undefined.  Add "ApStop= 0 0 0" to the Rx header (stop at the primary), or call macos.stop(iElt) '
            'before macos.fex.')
    with session.quiet():
        vpt, psi, rad = m.xp()
    return vpt, psi, rad


def _rms_(x):
    """MATLAB `rms(x)` of a vector: `sqrt(mean(x.^2))`."""
    x = np.asarray(x, dtype=float).reshape(-1)
    return float(np.sqrt(mmean(x * x)))


# ---- helpers of the MATLAB file ------------------------------------------------------------------------------------
def perpbasis_(n):
    """Two unit vectors perpendicular to `n` and to each other: `a1` the part of x (or y, where `n` is near x)
    perpendicular to `n`, `a2 = n x a1`."""
    n = n / norm3(n)
    t = np.array([1.0, 0.0, 0.0])
    if abs(dot3(n, t)) > 0.9:
        t = np.array([0.0, 1.0, 0.0])
    a1 = t - dot3(n, t) * n
    a1 = a1 / norm3(a1)
    a2 = cross3(n, a1)
    return a1, a2


def zbasis_(u, v):
    """The low-order Zernike basis on the unit disk: piston, tilt x, tilt y, defocus, astig 0, astig 45, coma x,
    coma y, spherical, as an (N, 9) matrix."""
    r2 = u * u + v * v
    return np.column_stack([np.ones(u.shape), u, v, 2 * r2 - 1, u * u - v * v, 2 * u * v,
                            (3 * r2 - 2) * u, (3 * r2 - 2) * v, 6 * (r2 * r2) - 6 * r2 + 1])


def zfit_(u, v, s):
    """`(c, names)`: the nine coefficients of `zbasis_(u, v) \\ s` (least squares) and their names."""
    return lsq(zbasis_(u, v), s), list(_NAMES)
