"""Port of the library's `design/src/oi_clear.m` (270 lines): beam-leg against element clearances of the box-centre
field and the two YAN extremes (the solve-side model behind the stage 4 and 5 clearance hinge rows, and the report
gates of oi_gates).

Three field bundles (box centre and the two YAN extremes, `offset + [0, -by, +by]` deg) are traced through every
element with the engine's ray-position history.  Nine ordered leg/obstacle pairs, legs in->M1, M1->M2, M2->M3,
M3->FP with obstacles {M2, M3, FP}, {M3, FP}, {M1, FP}, {M1, M2} in that order.  The element map is the library's:
M1 = 1, Stop = 2 (a Reference aperture, not an obstacle), M2 = 3, M3 = 4, FP = 5.  Each obstacle's glass is one
patch per field: a disk (footprint centre + 1.15 x the footprint's largest radius, the model of record) or, with
P['clear_footprint'] == 'hull', the 1.15-scaled convex hull of the footprint.

Units: metres; global frame; positions (3, N) arrays; element numbers the engine's (1-based) where they meet the
engine, 0-based in Python lists.

Convex hull: MATLAB `convhull(x, y)` is `scipy.spatial.ConvexHull(points).vertices` here (counter-clockwise, no
repeated first point; MATLAB's list closes the loop, `kk(1:end-1)` drops the repeat) PLUS the points that lie on a
hull edge, which MATLAB's default keeps and scipy drops: `convhull_` below, measured in its docstring.  A degenerate
footprint (MATLAB: convhull errors, here scipy's QhullError only) falls back to the disk.

Engine calls, MATLAB to pymacos (new in D2b):
  macos.ray_hist('on'|'off')  -> macos.ray_hist('on'|'off')   (both mark the trace modified)
  h = macos.ray_hist(nRays)   -> macos.ray_pos_hist(nRays)    dict P (3, nRays, nElt+1) m, global; slot 0 = the
                                 source plane, slot k = element k; ok (nRays, nElt+1) bool, True where the ray
                                 reached that element.  MATLAB's slot of element k is k + 1 (1-based); Python's is k.
  macos.trace(k)              -> macos.trace_rays(k)           returns (rms, nRays, nPts)

Local functions: seed_pos_, standoff_, emit_src_, tancomp_ are the same text as oi_score.m's (imported from
`score.py` / `firstorder.py`); seg_patch_min_ and poly_bdist_ are written here (the same names as the MATLAB)."""
import os
import tempfile

import numpy as np
from scipy.spatial import ConvexHull
try:
    from scipy.spatial import QhullError
except ImportError:                                 # older scipy
    from scipy.spatial.qhull import QhullError

from .. import session
from ..mlab import linspace, msum, msum_dim
from ..telescope.mlinalg import cross3, dot3, norm3, rowtimes3
from .deck import deck_text
from .deck import fill as fill_
from .geometry import nonempty
from .firstorder import emit_src_, standoff_, tancomp_      # noqa: F401  (same text as oi_clear.m's local ones)
from .score import seed_pos_


def mmin(a):
    """MATLAB's min of an array: NaN elements are ignored; an all-NaN input gives NaN.  Not a MATLAB function (a
    helper for the numpy/MATLAB difference).  Raises ValueError for an empty input."""
    return float(np.fmin.reduce(np.ravel(a)))


def mmax(a):
    """MATLAB's max of an array: NaN elements are ignored; an all-NaN input gives NaN.  Not a MATLAB function (a
    helper for the numpy/MATLAB difference).  Raises ValueError for an empty input."""
    return float(np.fmax.reduce(np.ravel(a)))


def oi_clear(X, G, P, offset_deg):
    """oi_clear.m lines 1 to 155.  Returns (dmin, d): d (9,) the clearance of each leg/obstacle pair in m (SIGNED: a
    leg that pierces an obstacle's patch gives MINUS the deepest penetration; positive = true clearance), dmin =
    min(d).  A candidate that cannot trace gives dmin = 0 and d = zeros.  X: design dict (spacings (3,) m used for
    the in->M1 span); G: stopC, z_m1, fpa {psi}, EPD_m; P: EPD_m, lambda_m, sampling, name, box_deg, clear_m (m),
    optional solve_sampling, clear_footprint ('disk' or 'hull').  offset_deg: box-centre YAN (deg).  The engine must
    be started."""
    m = session.engine()
    d = np.zeros(9)
    dmin = 0.0
    with tempfile.TemporaryDirectory() as td:
        tmp = os.path.join(td, "clear.in")
        D = fill_(X, P)
        if nonempty(P.get("solve_sampling")):
            D["sampling"] = P["solve_sampling"]
        txt = deck_text(D)
        by = P["box_deg"][1] / 2
        yans = offset_deg + np.array([0.0, -by, +by])

        ie = [1, 3, 4, 5]                      # M1 M2 M3 FP element ids (the engine's, 1-based)
        # Full-grid positions + per-element ok MASKS (ray identity kept): a leg pairs the SAME ray's crossings at
        # its two ends, so its mask is the AND of both elements'.
        SF = [[None] * 4 for _ in range(3)]
        OKm = [[None] * 4 for _ in range(3)]
        S = [[None] * 4 for _ in range(3)]
        cds = [None] * 3
        for q in range(3):
            cdir = tancomp_(0, yans[q])
            cds[q] = cdir
            emit_src_(txt, tmp, seed_pos_(G, cdir), cdir)
            with session.quiet():
                m.load(tmp)
            if not m.has_rx():
                return dmin, d
            with session.quiet():
                m.stop(2, np.array([0.0, 0.0]))
                # one traced pass records every station (engine RayPosHist)
                m.ray_hist("on")
                _rms, nrays, _npts = m.trace_rays(int(m.num_elt()))
                h = m.ray_pos_hist(int(nrays))
                m.ray_hist("off")
            for k in range(4):
                ok = h["ok"][:, ie[k]].copy()
                ok[0] = False
                if np.count_nonzero(ok) < 5:
                    return dmin, d
                SF[q][k] = h["P"][:, :, ie[k]]
                OKm[q][k] = ok
                S[q][k] = SF[q][k][:, ok]       # per-element footprint (patches)

        # glass per element: one patch PER FIELD.  Model per P.clear_footprint: 'disk' (record) or 'hull'.
        mdl = "disk"
        if nonempty(P.get("clear_footprint")):
            mdl = P["clear_footprint"]
        psi = np.asarray(G["fpa"]["psi"], float).ravel()
        nrm = [np.array([0.0, 0.0, 1.0]), np.array([0.0, 0.0, 1.0]), np.array([0.0, 0.0, 1.0]),
               psi / norm3(psi)]
        pat = [None] * 4
        for k in range(4):
            pk = []
            for q in range(3):
                C = msum_dim(S[q][k], 2) / S[q][k].shape[1]
                r = 1.15 * mmax([norm3(c) for c in (S[q][k] - C.reshape(3, 1)).T])
                n = nrm[k]
                i0 = int(np.argmin(np.abs(n)))
                xa = np.zeros(3)
                xa[i0] = 1.0
                xa = xa - dot3(n, xa) * n
                xa = xa / norm3(xa)
                ya = cross3(n, xa)
                V2 = None
                if mdl == "hull":
                    U2 = np.vstack([xa, ya]) @ (S[q][k] - C.reshape(3, 1))
                    try:
                        kk = convhull_(U2[0, :], U2[1, :])
                        H2 = U2[:, kk]
                        c2 = (msum_dim(H2, 2) / H2.shape[1]).reshape(-1, 1)
                        V2 = 1.15 * (H2 - c2) + c2          # same margin as the disk
                    except QhullError:                      # degenerate footprint (MATLAB: convhull errors) -> disk
                        V2 = None
                pk.append(dict(C=C, n=n, r=r, xa=xa, ya=ya, V2=V2))
            pat[k] = pk

        # nine pairs; each = min over (leg field) x (obstacle field patches).  Proximity sampling resolution: a
        # quarter of the tightest clearance requirement.
        # MATLAB min([P.clear_m(:); 0.020]): an absent or empty clear_m gives 0.020; min ignores NaN
        cm = P.get("clear_m")
        cm = [] if not nonempty(cm) else list(np.atleast_1d(np.asarray(cm, float)).ravel())
        ds = 0.25 * mmin(cm + [0.020])
        span = 1.2 * float(np.fmax(1e-3, abs(X["spacings"][0]) + abs(X["spacings"][2])))
        obst = [[1, 2, 3], [2, 3], [0, 3], [0, 1]]
        j = 0
        for L in range(4):
            for o in obst[L]:
                dm = np.inf
                for q in range(3):
                    if L == 0:
                        mk = OKm[q][0]
                        B = SF[q][0][:, mk]
                        A = B - span * cds[q].reshape(3, 1)
                    else:
                        mk = OKm[q][L - 1] & OKm[q][L]            # same ray at BOTH ends
                        if np.count_nonzero(mk) == 0:
                            continue
                        A = SF[q][L - 1][:, mk]
                        B = SF[q][L][:, mk]
                    for pq in range(3):
                        dm = float(np.fmin(dm, seg_patch_min_(A, B, pat[o][pq], ds)))
                d[j] = dm
                j += 1
        dmin = mmin(d)
    return dmin, d


def convhull_(x, y):
    """MATLAB convhull(x, y) (no oi_clear.m line: a MATLAB built-in) for points x, y (N,): the indices of the hull's
    boundary points, counter-clockwise, WITHOUT the closing repeat (MATLAB's list repeats the first index and the
    oi_clear.m takes `kk(1:end-1)`).  MATLAB's default 'Simplify' is false: points that lie ON a hull edge are kept
    in the list, where scipy's `ConvexHull.vertices` drops them.  So: the vertices of scipy's hull, plus every point
    whose distance to a hull edge line is at most 1e-9 of the point set's largest extent, in angular order about
    the hull's vertex mean.  (Measured: on the stored clearances the plain scipy vertices differ from MATLAB's
    'hull' clearances by 1.4e-3 m in pair 8; with the boundary points kept, by 6e-17 m.)  Raises scipy's QhullError
    for a degenerate set, as MATLAB's convhull errors.

    The 1e-9 (of the largest extent) is THIS PORT'S choice, not a number of MATLAB's: any value from 1e-9 to 1e-6
    selects the same points in the stored cases.  A point strictly INSIDE the hull but that close to an edge is taken
    too.  Duplicate points are not checked against MATLAB's convhull (not run)."""
    U = np.column_stack([np.asarray(x, float).ravel(), np.asarray(y, float).ravel()])
    h = ConvexHull(U)
    eq = h.equations                                   # outward normal (2) and offset: inside is n.u + off <= 0
    ext = max(np.max(U[:, 0]) - np.min(U[:, 0]), np.max(U[:, 1]) - np.min(U[:, 1]))
    dist = -(U @ eq[:, 0:2].T + eq[:, 2])              # distance inside each edge line, >= 0 inside
    near = np.nonzero(np.min(dist, axis=1) <= 1e-9 * ext)[0]
    c = np.mean(U[h.vertices, :], axis=0)
    ang = np.arctan2(U[near, 1] - c[1], U[near, 0] - c[0])
    return near[np.argsort(ang, kind="stable")]


def seg_patch_min_(A, B, dk, ds):
    """seg_patch_min_ (oi_clear.m lines 157 to 216): minimum distance (m, signed) of the leg segments A->B (3, N, m)
    to one field patch dk (dict C (3,), n (3,), r, xa, ya, V2 (2, M) or None: the convex-hull polygon when V2 has
    3 or more vertices, else the disk of record).  Two parts: (1) EXACT piercing, every segment that crosses the
    patch plane is tested at its crossing (a crossing inside the patch gives MINUS the depth to the patch boundary,
    so a hinge keeps a gradient while blocked); (2) proximity sampled at spacing <= ds between the plane crossings
    (the samples are evaluated in blocks of 128: a minimum does not depend on the order)."""
    use_hull = dk["V2"] is not None and dk["V2"].shape[1] >= 3
    C = dk["C"].reshape(3, 1)
    n = dk["n"]

    # ---- (1) exact piercing test at the plane crossings
    hA = rowtimes3(n, A - C)
    hB = rowtimes3(n, B - C)
    cx = np.nonzero(hA * hB < 0)[0]
    if cx.size:
        sstar = hA[cx] / (hA[cx] - hB[cx])
        Q = A[:, cx] + (B[:, cx] - A[:, cx]) * sstar
        v = Q - C
        if use_hull:
            db, ins = poly_bdist_(np.vstack([dk["xa"], dk["ya"]]) @ v, dk["V2"])
            sd = db.copy()
            sd[ins] = -db[ins]
        else:
            sd = np.array([norm3(c) for c in (v - n.reshape(3, 1) * rowtimes3(n, v)).T]) - dk["r"]
        dm = mmin(sd)
        if dm < 0:
            return dm                                      # pierced: deepest penetration, signed
    else:
        dm = np.inf

    # ---- (2) length-scaled proximity sampling
    ns = int(np.fmin(4001, np.fmax(51, np.ceil(mmax([norm3(c) for c in (B - A).T]) / ds))))   # NaN-ignoring
    ss = linspace(0.0, 1.0, ns)
    step = 128
    for i0 in range(0, ns, step):
        s = ss[i0:i0 + step].reshape(-1, 1, 1)
        Q = A[None] + s * (B - A)[None]                     # (ns_c, 3, N)
        v = Q - C[None]
        h = np.einsum("i,sin->sn", n, v)
        if use_hull:
            U2 = np.einsum("ji,sin->jsn", np.vstack([dk["xa"], dk["ya"]]), v).reshape(2, -1)
            db, ins = poly_bdist_(U2, dk["V2"])
            ro = db.copy()
            ro[ins] = 0
            ro = ro.reshape(h.shape)
        else:
            Pp = v - n.reshape(1, 3, 1) * h[:, None, :]
            rr = np.linalg.norm(Pp, axis=1)
            ro = np.fmax(rr - dk["r"], 0)
        dm = float(np.fmin(dm, mmin(np.hypot(ro, np.abs(h)))))
    return dm


def poly_bdist_(U2, V2):
    """poly_bdist_ (oi_clear.m lines 218 to 239): distance (m) of the points U2 (2, N) to the BOUNDARY of the convex
    polygon V2 (2, M; either winding), and flags of the points inside it.  Outside it is the clearance, inside the
    penetration depth."""
    N = U2.shape[1]
    M = V2.shape[1]
    db = np.full(N, np.inf)
    inside = np.ones(N, bool)
    Vn = V2[:, list(range(1, M)) + [0]]
    sgn = np.sign(msum(V2[0, :] * Vn[1, :] - Vn[0, :] * V2[1, :]))     # winding
    if sgn == 0:
        sgn = 1.0
    eps = np.finfo(float).eps
    for e in range(M):
        a = V2[:, e].reshape(2, 1)
        b = V2[:, (e + 1) % M].reshape(2, 1)
        ab = b - a
        ap = U2 - a
        cr = ab[0, 0] * ap[1, :] - ab[1, 0] * ap[0, :]
        inside = inside & (sgn * cr >= -eps)
        t = np.fmax(0, np.fmin(1, (ab[:, 0] @ ap) / float(np.fmax(float(ab[:, 0] @ ab[:, 0]), eps))))   # MATLAB max/min
        E = a + ab * t
        db = np.fmin(db, np.linalg.norm(U2 - E, axis=0))
    return db, inside
