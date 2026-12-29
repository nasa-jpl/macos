"""Port of the library's `design/src/oi_score.m` (283 lines): the strict rms wavefront error of an offset-imager deck
over a set of fields.

Per field the chief is aimed through the stop centre, the bundle is traced to the last element, and the strict
wavefront kernel (`pymacos.design.strict`) evaluates a reference sphere centred on the SPOT CENTROID on the frozen focal
plane, anchored at the exit pupil (the crossing of two aimed chiefs), piston-only removal.

Units and frames (as the MATLAB comments state them): one global frame, metres; fields are [XAN YAN] in degrees
(CODE V tangent-composed); wavefront numbers returned in nm; `aim_miss` in m; `resid` in nm (piston removed per
field).  Element numbers given to the engine are the engine's (1-based, train M1 = 1, Stop = 2, M2 = 3, M3 = 4,
FP = 5); arrays are numpy, 0-based.

Local functions of the MATLAB file, with where they come from:
  tancomp_, emit_src_, standoff_  imported from `firstorder.py` (D2a: the same text as `oi_close.m`'s)
  seed_pos_, fex_cross_           written here (the text differs from `oi_close.m`'s: G, not X; the parallel branch)
  aimed_trace_, per_elt_states_, aim_newton_, stop_miss_, delete_if_, warn_complex_   written here.

Engine calls, MATLAB to pymacos (the direction of a ray read from the engine is the direction LEAVING the element):
  macos.load_rx(path)       -> macos.load(path)               (D2a paired)
  macos.has_rx()            -> macos.has_rx()                 True after a successful load
  macos.stop(2, [0 0])      -> macos.stop(2, np.array([0., 0.]))   (D2a paired)
  macos.num_elt()           -> macos.num_elt()
  macos.trace(k)            -> macos.trace_rays(k)  returns (rms, nRays, nPts); MATLAB's tr.nRays = nRays
  macos.get_ray_info(n)     -> macos.getRayInfo(n)  returns (pos 3xN m, dir 3xN, opl [1xN] m cumulative,
                               ok_trace, ok_pass); MATLAB's opl is N x 1, here raveled to (N,).  Paired here (D2a
                               read pos and dir only): the MATLAB's `r.opl = opl(:)`, ok_trace and ok_pass as logical."""
import math
import os
import tempfile

import numpy as np

from .. import session
from .. import mlmath as _mm
from ..mlab import mmean
from ..mlsolve import solve as _mlsolve
from ..strict import strict_refs, strict_rungs
from ..telescope.mlinalg import dot3, norm3, normv
from .firstorder import emit_src_, sin2_, standoff_, tancomp_


def oi_score(txt0, G, fields_deg, aiming="native", anchor="perfield", rays=False, resid=False):
    """oi_score.m lines 1 to 140.  Strict rms wavefront of the deck text txt0 at the K x 2 fields_deg ([XAN YAN],
    deg).  G (dict): stopC (3,) stop centre (m), z_m1 (m), fpa {Vpt (3,) m, psi (3,)} the frozen reference plane,
    EPD_m (m, optional).  aiming 'native' (macos.stop at the Stop element) or 'newton' (hand aiming); anchor
    'perfield' (every reported number) or 'center' (one exit-pupil anchor from the box-centre field, solve loop);
    rays: also the per-element ray states; resid: also the stacked per-ray centroid-rung residual wavefronts (nm).
    Returns a dict: wfe_cen_nm, wfe_chf_nm (K,) nm, nrays (K,), aim_miss (K,) m (measured only with the per-field
    anchor and 'native'; 0.. from 'newton'), cFP (3, K) m, fields_deg (K, 2), resid (None or array), chief_dir (3, K),
    rays (list of K: None, or per-element dicts pos, dir, ok).  A lost field keeps NaN (nrays 0).  The engine must
    be started (session.macos(size)).

    An EMPTY fields_deg (no stored answer): MATLAB carries an empty value on; here numpy raises ValueError (the
    centre anchor takes the min of an empty array) and it is left so."""
    if aiming not in ("native", "newton"):
        raise ValueError("oi_score: aiming must be native or newton (got %s)" % aiming)
    if anchor not in ("perfield", "center"):
        raise ValueError("oi_score: anchor must be perfield or center (got %s)" % anchor)
    fields_deg = np.atleast_2d(np.asarray(fields_deg, float))
    with tempfile.TemporaryDirectory() as td:
        tmp = os.path.join(td, "score.in")
        return _oi_score_body(txt0, tmp, G, fields_deg, aiming, anchor, bool(rays), bool(resid))


def _oi_score_body(txt0, tmp, G, fields_deg, aiming, anchor, rays, resid):
    """The body of oi_score.m after the temporary file is named (lines 59 to 140); tmp is a path in a folder that
    the caller removes (MATLAB's onCleanup(delete_if_))."""
    Nd = np.asarray(G["fpa"]["psi"], float).ravel() / norm3(np.asarray(G["fpa"]["psi"], float).ravel())
    Vd = np.asarray(G["fpa"]["Vpt"], float).ravel()
    K = fields_deg.shape[0]
    out = dict(wfe_cen_nm=np.full(K, np.nan), wfe_chf_nm=np.full(K, np.nan), nrays=np.zeros(K),
               aim_miss=np.full(K, np.nan), cFP=np.full((3, K), np.nan), rays=[None] * K, fields_deg=fields_deg,
               resid=None, chief_dir=np.full((3, K), np.nan))
    rcell = [None] * K

    # shared exit-pupil anchor (solve-loop fast path)
    Xshared = None
    if anchor == "center":
        fc = np.mean(np.array([np.min(fields_deg, axis=0), np.max(fields_deg, axis=0)]), axis=0)
        dc = tancomp_(fc[0], fc[1])
        sc, _ = aimed_trace_(txt0, tmp, G, dc, aiming)
        bx = _mm.asin(dc[0])
        by = _mm.asin(dc[1])
        dp = np.array([_mm.sin(bx + 1e-5), _mm.sin(by), np.sqrt(1 - (_mm.sin(bx + 1e-5) * _mm.sin(bx + 1e-5)) - (_mm.sin(by) * _mm.sin(by)))])
        sp, _ = aimed_trace_(txt0, tmp, G, dp, aiming)
        if sc is not None and sp is not None:
            Xshared = fex_cross_(sc["pos"][:, 0], sc["dir"][:, 0], sp["pos"][:, 0], sp["dir"][:, 0])

    for q in range(K):
        dq = tancomp_(fields_deg[q, 0], fields_deg[q, 1])
        sq, missq = aimed_trace_(txt0, tmp, G, dq, aiming, anchor == "perfield")
        if sq is None:
            continue
        ok = sq["ok"].copy()
        ok[0] = False
        if np.count_nonzero(ok) < 10:
            continue

        if Xshared is None:
            # probe chief (x-angle offset) for the exit-pupil anchor
            bx = _mm.asin(dq[0])
            by = _mm.asin(dq[1])
            dp = np.array([_mm.sin(bx + 1e-5), _mm.sin(by), np.sqrt(1 - (_mm.sin(bx + 1e-5) * _mm.sin(bx + 1e-5)) - (_mm.sin(by) * _mm.sin(by)))])
            sp, _ = aimed_trace_(txt0, tmp, G, dp, aiming)
            if sp is None:
                continue
            X = fex_cross_(sq["pos"][:, 0], sq["dir"][:, 0], sp["pos"][:, 0], sp["dir"][:, 0])
        else:
            X = Xshared

        if resid:
            vr, W = strict_rungs(sq["pos"][:, ok], sq["dir"][:, ok], sq["opl"][ok], sq["pos"][:, 0],
                                 sq["dir"][:, 0], Vd, Nd, X)
            rf = dict(wfe_centroid=vr[1], wfe_chief=vr[0])
            # MATLAB isreal(W) is true when no imaginary part is STORED; MATLAB drops an all-zero imaginary part
            # from a computed result, so "complex" means a stored, nonzero imaginary part somewhere.  numpy keeps
            # the complex dtype, so the test is the dtype AND a nonzero imaginary part.
            if np.iscomplexobj(W) and np.any(np.imag(W) != 0):   # rays missed the reference sphere: a WALL
                warn_complex_(q + 1)
                continue
            W = np.real(W)
            w2 = W[:, 1] - mmean(W[:, 1])                       # piston out, metres
            rfull = np.zeros(len(ok) - 1)
            rfull[ok[1:]] = w2 * 1e9                              # nm, by ray id
            rcell[q] = rfull
        else:
            rf = strict_refs(sq["pos"][:, ok], sq["dir"][:, ok], sq["opl"][ok], sq["pos"][:, 0],
                             sq["dir"][:, 0], Vd, Nd, X)
        out["wfe_cen_nm"][q] = rf["wfe_centroid"] * 1e9
        out["wfe_chf_nm"][q] = rf["wfe_chief"] * 1e9
        out["nrays"][q] = np.count_nonzero(ok)
        out["aim_miss"][q] = missq
        p1 = sq["pos"][:, 0]
        d1 = sq["dir"][:, 0]
        out["cFP"][:, q] = p1 + d1 * (dot3(Nd, Vd - p1) / dot3(Nd, d1))
        out["chief_dir"][:, q] = d1                               # post-M3 chief (exit) direction

        if rays:
            out["rays"][q] = per_elt_states_(txt0, tmp, G, dq, aiming)

    if resid:
        nper = [0 if r is None else len(r) for r in rcell]
        len_ = max(nper + [0])
        for q in range(K):                                        # a lost FIELD becomes a wall row
            if rcell[q] is None:
                rcell[q] = 1e9 * np.ones(max(len_, 1))
        out["resid"] = np.concatenate(rcell)
    return out


# =========================================================================
def aimed_trace_(txt0, tmp, G, cdir, aiming, want_miss=False):
    """aimed_trace_ (oi_score.m lines 142 to 174): trace the chief direction cdir (unit) to the last element.
    Returns (st, miss): st = None (MATLAB []) when no prescription loads, else a dict pos (3, N, m), dir (3, N,
    leaving the element), opl (N, m, cumulative), ok (N, trace ok AND pass); miss (m) = distance of the traced chief's
    crossing of element 2 from G['stopC'] (x, y) ('native' with want_miss), or the Newton loop's last miss
    ('newton'); NaN otherwise."""
    m = session.engine()
    st = None
    miss = np.nan
    seed = seed_pos_(G, cdir)
    if aiming == "native":
        emit_src_(txt0, tmp, seed, cdir)
        with session.quiet():
            m.load(tmp)
        if not m.has_rx():
            return st, miss
        with session.quiet():
            m.stop(2, np.array([0.0, 0.0]))
            nE = m.num_elt()
            _rms, nrays, _npts = m.trace_rays(nE)
            pos, d, opl, okt, okp = m.getRayInfo(int(nrays))
        st = dict(pos=np.array(pos, float), dir=np.array(d, float), opl=np.array(opl, float).ravel(),
                  ok=np.array(okt, bool).ravel() & np.array(okp, bool).ravel())
        if want_miss:
            with session.quiet():
                _rms, nrays2, _npts = m.trace_rays(2)
                pos2, _d2, _o2, _k2, _p2 = m.getRayInfo(int(nrays2))
            pos2 = np.array(pos2, float)
            miss = normv(pos2[0:2, 0] - np.asarray(G["stopC"], float).ravel()[0:2])
    elif aiming == "newton":
        p0, aim = aim_newton_(txt0, tmp, G, cdir, seed)
        emit_src_(txt0, tmp, p0, cdir)
        with session.quiet():
            m.load(tmp)
        if not m.has_rx():
            return st, miss
        with session.quiet():
            nE = m.num_elt()
            _rms, nrays, _npts = m.trace_rays(nE)
            pos, d, opl, okt, okp = m.getRayInfo(int(nrays))
        st = dict(pos=np.array(pos, float), dir=np.array(d, float), opl=np.array(opl, float).ravel(),
                  ok=np.array(okt, bool).ravel() & np.array(okp, bool).ravel())
        miss = aim["miss"]
    return st, miss


def per_elt_states_(txt0, tmp, G, cdir, aiming):
    """per_elt_states_ (oi_score.m lines 176 to 190): ray states at each element (layout and clearance gates): a
    list over the elements (element k at index k - 1) of dicts pos (3, N, m), dir (3, N, leaving the element), ok
    (N)."""
    m = session.engine()
    seed = seed_pos_(G, cdir)
    emit_src_(txt0, tmp, seed, cdir)
    with session.quiet():
        m.load(tmp)
    if aiming == "native":
        with session.quiet():
            m.stop(2, np.array([0.0, 0.0]))
    nE = m.num_elt()
    E = [None] * nE
    for ie in range(1, nE + 1):
        with session.quiet():
            _rms, nrays, _npts = m.trace_rays(ie)
            pos, d, _opl, okt, okp = m.getRayInfo(int(nrays))
        E[ie - 1] = dict(pos=np.array(pos, float), dir=np.array(d, float),
                         ok=np.array(okt, bool).ravel() & np.array(okp, bool).ravel())
    return E


def seed_pos_(G, cdir):
    """seed_pos_ (oi_score.m lines 192 to 199): crude geometric chief seed (the Stage-0 constructor): launch point
    (3, m, global) of the chief of direction cdir (unit): the stop centre G['stopC'] imaged back through a flat-M1
    approximation (mirrored in z, at G['z_m1']), then a stand-off back along cdir.  Not oi_close's seed_pos_
    (that takes X with stopC possibly empty)."""
    stopC = np.asarray(G["stopC"], float).ravel()
    cdR = np.array([cdir[0], cdir[1], -cdir[2]])
    tq = (G["z_m1"] - stopC[2]) / cdir[2]
    q = stopC - tq * cdR
    p = q - (standoff_(G) / cdir[2]) * cdir
    return p


def aim_newton_(txt0, tmp, G, cdir, seed):
    """aim_newton_ (oi_score.m lines 211 to 228): two-variable Newton aiming of the launch point (x, y; m) so that
    the chief crosses the stop plane at the stop centre: finite-difference Jacobian (h = 1e-4 m), tolerance 1e-9 m,
    at most 8 steps.  Returns (p0 (3, m), aim dict with niter and miss (m)).  A singular J: MATLAB's backslash
    warns and goes on with Inf or NaN; here the step is Inf/NaN too (mlsolve; as D2a's newton_), no error (no stored answer)."""
    p0 = np.array(seed, float)
    h = 1e-4
    tol = 1e-9
    aim = dict(niter=0, miss=np.inf)
    r0 = stop_miss_(txt0, tmp, G, p0, cdir)
    if normv(r0) >= tol:
        rx = stop_miss_(txt0, tmp, G, p0 + np.array([h, 0.0, 0.0]), cdir)
        ry = stop_miss_(txt0, tmp, G, p0 + np.array([0.0, h, 0.0]), cdir)
        J = np.column_stack([(rx - r0) / h, (ry - r0) / h])
        for it in range(1, 9):
            dp = _mlsolve(-J, r0)                             # MATLAB: -J\r0 is (-J)\r0 (square: LU); a singular J warns and gives Inf/NaN as MATLAB (no LinAlgError can come)
            p0 = p0 + np.array([dp[0], dp[1], 0.0])
            r0 = stop_miss_(txt0, tmp, G, p0, cdir)
            aim["niter"] = it
            if normv(r0) < tol:
                break
    aim["miss"] = normv(r0)
    return p0, aim


def stop_miss_(txt0, tmp, G, p0, cdir):
    """stop_miss_ (oi_score.m lines 230 to 241): the chief's crossing of the stop plane z = G['stopC'][2] minus the
    stop centre, (x, y) in m (2,), from the post-M1 state (trace to element 1)."""
    m = session.engine()
    emit_src_(txt0, tmp, p0, cdir)
    with session.quiet():
        m.load(tmp)
        _rms, nrays, _npts = m.trace_rays(1)
        pos, d, _opl, _okt, _okp = m.getRayInfo(int(nrays))
    pos = np.array(pos, float)
    d = np.array(d, float)
    p = pos[:, 0]
    dd = d[:, 0]
    stopC = np.asarray(G["stopC"], float).ravel()
    t = (stopC[2] - p[2]) / dd[2]
    q = p + dd * t
    return q[0:2] - stopC[0:2]


def fex_cross_(p1, d1, p2, d2):
    """fex_cross_ (oi_score.m lines 255 to 271): the exit-pupil anchor (3, m): the midpoint of the closest points of
    the two chief lines (position p, direction d).  PARALLEL chiefs (a telecentric exit beam, exit pupil at
    infinity): the anchor goes 1e3 m up the chief (NOT oi_close's: that returns p1)."""
    d1 = d1 / norm3(d1)
    d2 = d2 / norm3(d2)
    w0 = p1 - p2
    b = dot3(d1, d2)
    den = sin2_(d1, d2)
    if abs(den) < 1e-14:
        return p1 - 1e3 * d1
    s1 = (b * dot3(d2, w0) - dot3(d1, w0)) / den
    s2 = (dot3(d2, w0) - b * dot3(d1, w0)) / den
    return 0.5 * ((p1 + d1 * s1) + (p2 + d2 * s2))


def delete_if_(p):
    """delete_if_ (oi_score.m line 273): delete the file p if it exists.  oi_score removes its scratch folder on
    leaving the `with` block (MATLAB's onCleanup), so nothing calls this."""
    if os.path.exists(p):
        os.remove(p)


_SAID = {"said": False}


def warn_complex_(q):
    """warn_complex_ (oi_score.m lines 275 to 283): one line per process (MATLAB: per session) when field number q
    (1-based) has rays that miss the reference sphere."""
    if not _SAID["said"]:
        print("  oi_score: field %d's rays miss the reference sphere (complex path) -- scored as a wall; "
              "further such fields are not announced" % q)
        _SAID["said"] = True
