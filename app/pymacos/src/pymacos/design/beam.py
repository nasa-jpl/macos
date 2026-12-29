"""The focus of the beam that leaves an element, read from the engine's rays.  Port of `+macos/beam_focus.m` of the
MATLAB library (`macos.beam_focus`); in Python it is `pymacos.design.beam.beam_focus`, and it acts on the system
loaded in the engine of `pymacos.design.session`.

The engine calls the MATLAB makes (`macos.modify`, `macos.trace`, `macos.get_ray_info`, `macos.num_elt`,
`macos.get_elt_info(k).type`) are the functions of the binding `pymacos.macos`: `modify`, `trace_rays`,
`getRayInfo`, `num_elt`, `elt_info`.  Element numbers are MATLAB's (1-based).

The arithmetic after the trace is `beam_from_rays`, which takes the rays of one trace (position, direction and
optical path of every ray, and the two ok flags), so that the branches the engine does not reach with a real
deck can be driven with made-up rays.

Arithmetic, in MATLAB's order: the products of 3-vectors (`c_dir.' * d`, `e1.' * met`) by `mlinalg.rowtimes3`, norms
by `math.hypot`, means and sums by `mlab.mmean` / `mlab.msum`, the tall backslash by `mlab.lsq` (not MATLAB's last
bit: see the note in that function) and the products with its answer by `mlab.mtimes`; MATLAB's `max` and `min` skip a NaN (`mltext.mmax`,
`mmin`); `std(x, 1)` is `sqrt(msum(|x - mean(x)|.^2) / n)`."""
import math

import numpy as np

from . import session
from .errors import DesignError
from .mlab import lsq, mmean, msum, mtimes
from .mltext import mmax, mmin, sprintf
from .telescope.mlinalg import cross3, norm3, rowtimes3

_SKIP = ("Segment", "NSRefractor", "NSReflector")      # the engine does not evaluate at these; they are passed over


# ---- argument checks (the arguments block of the MATLAB file) -----------------------------------------------------
def _scalar_arg(x, name):
    a = np.asarray(x, dtype=float)
    if a.size != 1:
        raise DesignError("MATLAB:validation:IncompatibleSize", "%s must be a scalar (1x1)." % name)
    return float(a.reshape(-1)[0])


def _positive(v, name):
    if not (v > 0):                                    # NaN is not positive
        raise DesignError("MATLAB:validators:mustBePositive", "%s must be positive." % name)
    return v


def _elt_arg(x):
    v = _scalar_arg(x, "elt")
    if not (math.isfinite(v) and v == math.floor(v)):
        raise DesignError("MATLAB:validators:mustBeInteger", "elt must be integer-valued.")
    _positive(v, "elt")
    return int(v)


# ---- engine wrappers (MATLAB's macos.trace and macos.get_ray_info) -----------------------------------------------
def _trace_(k):
    """MATLAB `t = macos.trace(k)`: the number of rays of the trace to element `k`."""
    m = session.engine()
    with session.quiet():
        _rms, n_rays, _n_pts = m.trace_rays(int(k))
    return int(n_rays)


def _ray_info_(n):
    """MATLAB `r = macos.get_ray_info(n)` as a dict: `pos`, `dir` (3, n), `opl` (n,), `ok_trace`, `ok_pass` (n,) bool."""
    m = session.engine()
    with session.quiet():
        pos, dr, opl, ok_trace, ok_pass = m.getRayInfo(int(n))
    return {"pos": np.asarray(pos, dtype=float).reshape(3, -1), "dir": np.asarray(dr, dtype=float).reshape(3, -1),
            "opl": np.asarray(opl, dtype=float).reshape(-1), "ok_trace": np.asarray(ok_trace, dtype=bool).reshape(-1),
            "ok_pass": np.asarray(ok_pass, dtype=bool).reshape(-1)}


def _std1(x):
    """MATLAB `std(x, 1)` of a vector."""
    x = np.asarray(x, dtype=float).reshape(-1)
    n = x.size
    d = x - msum(x) / n
    return math.sqrt(msum(d * d) / n)                # |d|.^2 of a real d, without a power operator


def beam_focus(elt, lam, *, allowed=0.25, index=float("nan"), min_radius=float("nan"), within=float("inf")):
    """The focus of the beam that leaves element `elt` (MATLAB `macos.beam_focus`, beam_focus.m): traces the loaded
    prescription to `elt` and reads the wave that leaves it against a PLANE wave along the chief ray.  `lam` is
    the wavelength in the prescription's base units.  Options `allowed` (waves, default 0.25), `index` (the medium
    behind `elt`; default: found from the trace), `min_radius` (default 1000 wavelengths) and `within` (read only
    the rays inside this radius of the chief ray): see the MATLAB file's header.

    Returns a dict with MATLAB's fields: `rms`, `pv`, `defocus`, `rms_focus_out`, `pv_focus_out`, `radius`,
    `curvature`, `index`, `to_focus`, `allowed`, `collimated` (bool), `rays` (int), `elt` (int), `lam`, `chief_pos`,
    `chief_dir` (1-D arrays of 3).  Errors (DesignError): the argument checks, and `macos:beam_focus:noChief`,
    `:tooFew`, `:spot`, `:tooWide`."""
    elt = _elt_arg(elt)
    lam = _positive(_scalar_arg(lam, "lam"), "lam")
    allowed = _positive(_scalar_arg(allowed, "allowed"), "allowed")
    index = _scalar_arg(index, "index")
    min_radius = _scalar_arg(min_radius, "min_radius")
    within = _positive(_scalar_arg(within, "within"), "within")
    m = session.engine()
    with session.quiet():
        m.modify()
    n_rays = _trace_(elt)
    r = _ray_info_(n_rays)
    if math.isnan(index):
        # the chief ray's optical path to the next element that stands off from ELT, over the length between them
        index = 1.0
        if r["ok_trace"][0]:
            for k in range(elt + 1, int(m.num_elt()) + 1):
                if m.elt_info(k)["type"] in _SKIP:
                    continue
                nxt = _ray_info_(_trace_(k))
                if not nxt["ok_trace"][0]:
                    break
                leg = norm3(nxt["pos"][:, 0] - r["pos"][:, 0])
                if leg > 1e-9 * max(1.0, norm3(r["pos"][:, 0])):
                    index = abs(nxt["opl"][0] - r["opl"][0]) / leg
                    break
            r = _ray_info_(_trace_(elt))               # the session's last trace is left at ELT
    return beam_from_rays(elt, lam, r, index, allowed=allowed, min_radius=min_radius, within=within)


def beam_from_rays(elt, lam, r, index, *, allowed=0.25, min_radius=float("nan"), within=float("inf")):
    """The part of `beam_focus` after the trace: `r` is the dict of `_ray_info_` (`pos`, `dir` (3, n), `opl`,
    `ok_trace`, `ok_pass`) of the trace to `elt`, `index` the medium's index (already found or given)."""
    ok_trace = np.asarray(r["ok_trace"], dtype=bool).reshape(-1)
    if not ok_trace[0]:
        raise DesignError("macos:beam_focus:noChief", "beam_focus: the chief ray does not reach element %d." % elt)
    pos = np.asarray(r["pos"], dtype=float).reshape(3, -1)
    dirs = np.asarray(r["dir"], dtype=float).reshape(3, -1)
    opl_all = np.asarray(r["opl"], dtype=float).reshape(-1)
    ok = ok_trace & np.asarray(r["ok_pass"], dtype=bool).reshape(-1)
    ok[0] = False                                      # ray 1 is the chief ray
    if np.count_nonzero(ok) < 6:
        raise DesignError("macos:beam_focus:tooFew", sprintf(
            "beam_focus: %d rays reach element %d: too few to read a wave from.", int(np.count_nonzero(ok)), elt))
    c_pos = pos[:, 0].copy()
    c_dir = dirs[:, 0] / norm3(dirs[:, 0])
    d = dirs[:, ok]
    d = d / np.array([norm3(d[:, j]) for j in range(d.shape[1])]).reshape(1, -1)
    rel = pos[:, ok] - c_pos.reshape(3, 1)
    along = rowtimes3(c_dir, d)                        # each ray's direction cosine to the chief ray
    if not (mmin(along)[0] > 0.2):
        raise DesignError("macos:beam_focus:tooWide", sprintf(
            "beam_focus: at element %d a ray runs more than 78 degrees from the chief ray.", elt))
    carry = -rowtimes3(c_dir, rel) / along             # how far each ray goes on, along itself, to the plane
    met = rel + carry.reshape(1, -1) * d
    e1 = cross3(c_dir, np.array([0.0, 0.0, 1.0]))
    if norm3(e1) < 1e-9:
        e1 = np.array([1.0, 0.0, 0.0])
    e1 = e1 / norm3(e1)
    e2 = cross3(c_dir, e1)
    x = rowtimes3(e1, met)
    y = rowtimes3(e2, met)
    r2 = x * x + y * y
    radius = math.sqrt(float(mmax(r2)[0]))
    if within < radius:                                # a part of the beam only: the rays inside that radius
        w = within * (1 + 1e-9)
        inside = r2 <= w * w
        if np.count_nonzero(inside) < 6:
            raise DesignError("macos:beam_focus:tooFew", sprintf(
                "beam_focus: %d rays of element %d lie within %.4g of the chief ray: too few to read a wave from.",
                int(np.count_nonzero(inside)), elt, within))
        x, y, r2, carry = x[inside], y[inside], r2[inside], carry[inside]
        keep = np.flatnonzero(ok)
        ok[keep[~inside]] = False
        radius = within
    least = min_radius
    if math.isnan(least):
        least = 1e3 * lam
    if not (radius > least):
        raise DesignError("macos:beam_focus:spot", sprintf(
            "beam_focus: the rays are a spot on element %d (%.3g across, %.3g wavelengths): there is no wave to read "
            "on a plane.", elt, 2 * radius, 2 * radius / lam))
    opl = opl_all[ok]
    path = ((opl - mmean(opl)) + index * carry) / lam  # waves, against a plane wave along the chief ray
    path = path - mmean(path)
    one = np.ones(x.size)

    g3 = np.column_stack([one, x, y])
    left = path - mtimes(g3, lsq(g3, path))
    m = {"rms": _std1(left), "pv": float(mmax(left)[0] - mmin(left)[0])}

    g4 = np.column_stack([g3, r2])
    c4 = lsq(g4, path)
    m["defocus"] = float(-c4[3] * (radius * radius))

    # the best-fitting sphere, exactly: a wave that closes on a point L ahead has the path -(sqrt(L^2 + r^2) - L) on
    # the plane.  Its r^2 term is fitted, the exact sphere of that curvature taken out, and the fit made again.
    kappa = 0.0                                        # one over the distance to the sphere's center, in the medium
    found = False
    rest = path
    c = None
    for _pass in range(40):
        rest = path + index * kappa * r2 / (np.sqrt(1 + (kappa * kappa) * r2) + 1) / lam
        c = lsq(g4, rest)
        kappa = kappa - 2 * lam * float(c[3]) / index
        if abs(float(c[3])) * float(mmax(r2)[0]) < 1e-10:
            found = True
            break
    if found:
        rest = rest - mtimes(g4, c)
        m["rms_focus_out"] = _std1(rest)
        m["pv_focus_out"] = float(mmax(rest)[0] - mmin(rest)[0])
    else:                                              # no sphere was settled on: say so, and do not give a figure
        m["rms_focus_out"] = math.nan
        m["pv_focus_out"] = math.nan
        kappa = math.nan

    m["radius"] = float(radius)
    m["curvature"] = kappa * index                     # as in air: n over the distance in the medium
    m["index"] = float(index)
    if abs(m["defocus"]) > 1e-6:
        m["to_focus"] = (radius * radius) / (2 * lam * m["defocus"])
    else:
        m["to_focus"] = math.inf
    m["allowed"] = float(allowed)
    m["collimated"] = bool(abs(m["defocus"]) <= allowed)
    m["rays"] = int(np.count_nonzero(ok))
    m["elt"] = int(elt)
    m["lam"] = float(lam)
    m["chief_pos"] = c_pos
    m["chief_dir"] = c_dir
    return m
