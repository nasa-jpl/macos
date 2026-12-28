"""The strict wavefront kernel: ports of the library's strict_sphere_opl.m, strict_refs.m and strict_rungs.m
(app/mmacos/design/src/ of the macos repository).

One field's rays at the last surface, against a reference sphere anchored at the exit pupil, piston-only removal.
Units: metres (BaseUnits of the decks; positions, optical path length, wavefront), directions are unit vectors in the
global frame.  Array shapes follow the MATLAB: ray positions P and directions D are (3, N), the cumulative optical
path L is (N,), the chief ray p1, d1, the detector plane's point Vd and normal Nd, and the exit pupil X are (3,).
MATLAB's `std` is the sample standard deviation (divisor N-1): `numpy.std(ddof=1)` here."""
import numpy as np
from scipy.optimize import minimize_scalar

from .mlab import lsq, msum_dim, mstd, mtimes
from .telescope.mlinalg import cross3, dot3, norm3, rowtimes3


def _std(w):
    """MATLAB std of a vector (divisor N-1); real, also for a complex wavefront (|w - mean|)."""
    if np.iscomplexobj(w):                  # MATLAB std of a complex vector: no reproducing function in the package
        return float(np.std(w, ddof=1))
    return mstd(w)


def _backslash(A, b):
    """MATLAB `A\\b` of a tall real `A`: `mlab.lsq`.  A complex `b` (a ray that missed the sphere) or a matrix that is not
    tall has no reproducing function in the package: numpy's least squares is kept for those."""
    if np.iscomplexobj(b) or A.shape[0] <= A.shape[1]:
        return np.linalg.lstsq(A, b, rcond=None)[0]
    return lsq(A, b)


def _times(A, x):
    """MATLAB `A*x` of a real matrix and a vector: `mlab.mtimes`; a complex `x` keeps numpy's product."""
    if np.iscomplexobj(x):
        return A @ x
    return mtimes(A, x)


def strict_sphere_opl(P, D, L, c, R):
    """strict_sphere_opl.m.  Exact optical path (m) from the source to the sphere of radius R (m) centred at c (3,),
    crossing each ray upstream of its terminal point P (3, N) with direction D (3, N) and cumulative path L (N,).
    s = -a - sqrt(R^2 + a^2 - e), a = v.d, e = |v|^2, v = P - c; W = L + s, returned as (N,).  A ray that misses the
    sphere makes the root imaginary: the result is then COMPLEX (as MATLAB's), and callers test for it."""
    v = P - np.asarray(c, float).reshape(3, 1)
    a = msum_dim(v * D, 1)
    e = msum_dim(v * v, 1)
    disc = (R * R) + (a * a) - e
    if np.any(disc < 0):
        root = np.sqrt(disc.astype(complex))
    else:
        root = np.sqrt(disc)
    return np.asarray(L, float).ravel() - a - root


def _pupil_frame(d1, normalize):
    """The frame transverse to the chief direction d1 used by the kernel: e3 = d1, e1 = global x made orthogonal to
    e3 (global y when that is degenerate), e2 = e3 x e1.  Returns e1, e2, e3 (each (3,)).  `normalize` follows the MATLAB line: strict_refs.m:87 `e3 = d1;` (d1 was
    normalized above it: False), strict_rungs.m:59 `e3 = d1(:)/norm(d1(:))` (True)."""
    e3 = np.asarray(d1, float).ravel()
    if normalize:
        e3 = e3 / norm3(e3)
    e1 = np.array([1.0, 0.0, 0.0]) - e3 * dot3([1.0, 0.0, 0.0], e3)
    if norm3(e1) < 1e-8:
        e1 = np.array([0.0, 1.0, 0.0]) - e3 * dot3([0.0, 1.0, 0.0], e3)
    e1 = e1 / norm3(e1)
    e2 = cross3(e3, e1)
    return e1, e2, e3


def strict_refs(P, D, L, p1, d1, Vd, Nd, X):
    """strict_refs.m.  Both reference-sphere centres of the strict metric (chief-ray intercept and spot centroid on
    the frozen detector plane (Vd, Nd)), anchored at the exit pupil X, piston-only removal.  Inputs as in the module
    docstring.  Returns a dict with c_chief, c_centroid (3,), wfe_chief, wfe_centroid (std of W, m), R_chief,
    R_centroid (m), dcen (3,), dcen_m, dcen_implied, dcen_perp_m, dcen_long_m, dcen_err_m, tilt_resid, defoc_resid,
    diff_rms (m), centroid_2d (2,), e1, e2 (the detector frame)."""
    Nd = np.asarray(Nd, float).ravel()
    Nd = Nd / norm3(Nd)
    d1 = np.asarray(d1, float).ravel()
    d1 = d1 / norm3(d1)
    X = np.asarray(X, float).ravel()
    p1 = np.asarray(p1, float).ravel()
    Vd = np.asarray(Vd, float).ravel()
    den = dot3(Nd, d1)

    c_ch = p1 + d1 * (dot3(Nd, Vd - p1) / den)

    tt = rowtimes3(Nd, Vd.reshape(3, 1) - P) / rowtimes3(Nd, D)
    Q = P + D * tt
    c_cn = msum_dim(Q, 2) / Q.shape[1]

    r = {}
    r["c_chief"], r["c_centroid"] = c_ch, c_cn
    r["dcen"] = c_cn - c_ch
    r["dcen_m"] = norm3(r["dcen"])

    R_ch = norm3(X - c_ch)
    R_cn = norm3(X - c_cn)
    W_ch = strict_sphere_opl(P, D, L, c_ch, R_ch)
    W_cn = strict_sphere_opl(P, D, L, c_cn, R_cn)
    r["R_chief"], r["R_centroid"] = R_ch, R_cn
    r["wfe_chief"], r["wfe_centroid"] = _std(W_ch), _std(W_cn)

    e1, e2, e3 = _pupil_frame(d1, False)
    tp = rowtimes3(e3, X.reshape(3, 1) - P) / rowtimes3(e3, D)
    Qp = P + D * tp
    px = rowtimes3(e1, Qp - X.reshape(3, 1))
    py = rowtimes3(e2, Qp - X.reshape(3, 1))

    Diff = W_ch - W_cn
    A = np.column_stack([np.ones(len(px)), px, py])
    coef = _backslash(A, Diff)
    sD = _std(Diff)
    r["diff_rms"] = sD
    realmin = np.finfo(float).tiny
    r["tilt_resid"] = _std(Diff - _times(A, coef)) / max(sD, realmin)
    A2 = np.column_stack([A, (px * px) + (py * py)])
    r["defoc_resid"] = _std(Diff - _times(A2, _backslash(A2, Diff))) / max(sD, realmin)
    r["dcen_implied"] = R_ch * (coef[1] * e1 + coef[2] * e2)
    dperp = r["dcen"] - e3 * dot3(e3, r["dcen"])
    dd = r["dcen_implied"] - dperp
    r["dcen_err_m"] = float(np.linalg.norm(dd)) if np.iscomplexobj(dd) else norm3(dd)   # complex: no reproducing function
    r["dcen_perp_m"] = norm3(dperp)
    r["dcen_long_m"] = dot3(e3, r["dcen"])

    f1 = np.array([1.0, 0.0, 0.0]) - Nd * dot3([1.0, 0.0, 0.0], Nd)
    if norm3(f1) < 1e-8:
        f1 = np.array([0.0, 1.0, 0.0]) - Nd * dot3([0.0, 1.0, 0.0], Nd)
    f1 = f1 / norm3(f1)
    f2 = cross3(Nd, f1)
    r["e1"], r["e2"] = f1, f2
    r["centroid_2d"] = np.array([dot3(f1, r["dcen"]), dot3(f2, r["dcen"])])
    return r


def strict_rungs(P, D, L, p1, d1, Vd, Nd, X):
    """strict_rungs.m.  The four reference-freedom rungs of the strict metric for ONE field: 1 chief, 2 centroid
    (the primary), 3 centroid plus best focus (sphere centre slid along the chief, bounded +-0.05 m, search
    tolerance 1e-12 x R, the rung-2 value wins ties), 4 rung 3 plus least-squares tip/tilt over the exit-pupil plane.
    Inputs as in the module docstring.  Returns (v, W): v (4,) rms wavefronts in m, W (N, 4) the per-ray residual
    wavefronts in m (piston left in; every statistic is a std).  MATLAB fminbnd -> scipy minimize_scalar(bounded)
    (the same Brent algorithm and the same step rule)."""
    f = strict_refs(P, D, L, p1, d1, Vd, Nd, X)
    v = np.full(4, np.nan)
    v[0] = f["wfe_chief"]
    v[1] = f["wfe_centroid"]

    X = np.asarray(X, float).ravel()
    e1, e2, e3 = _pupil_frame(d1, True)
    tp = rowtimes3(e3, X.reshape(3, 1) - P) / rowtimes3(e3, D)
    Q = P + D * tp
    px = rowtimes3(e1, Q - X.reshape(3, 1))
    py = rowtimes3(e2, Q - X.reshape(3, 1))

    c0 = f["c_centroid"]
    R0 = f["R_centroid"]
    ff = lambda u: _std(strict_sphere_opl(P, D, L, c0 + e3 * u, R0 + u))
    w0 = ff(0.0)
    res = minimize_scalar(ff, bounds=(-0.05, 0.05), method="bounded",
                          options={"xatol": max(np.finfo(float).tiny, 1e-12 * abs(R0))})
    u, wu = float(res.x), float(res.fun)
    if not (wu < w0):
        u, wu = 0.0, w0
    v[2] = wu

    Wb = strict_sphere_opl(P, D, L, c0 + e3 * u, R0 + u)
    Am = np.column_stack([np.ones(len(px)), px, py])
    W4 = Wb - _times(Am, _backslash(Am, Wb))
    v[3] = _std(W4)

    W = np.column_stack([strict_sphere_opl(P, D, L, f["c_chief"], f["R_chief"]),
                         strict_sphere_opl(P, D, L, f["c_centroid"], f["R_centroid"]), Wb, W4])
    return v, W
