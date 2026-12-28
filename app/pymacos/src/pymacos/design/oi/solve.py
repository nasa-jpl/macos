"""Port of the template's `oi_solve.m` (371 lines): the damped Gauss-Newton stage solve of the offset imager's ladder.

The residual vector is the STACKED PER-RAY centroid-rung residual wavefronts (nm; strict_rungs column 2, piston out
per field) over the solve set (an nsolve x nsolve grid across the field box); when P['exit_dir'] is set, the
exit-chief direction error rides as one weighted row (P['exit_wt'] nm per degree; offset stages only); in S4 and S5
nine clearance hinge rows come before it (2e5 nm per metre of deficit).  Every iterate passes through the first-order
closure (`oi_close`).  Walls are 1e9 rows of the base length.

Stage names are MATLAB's: 'S1', 'fpa' (stage 2), 'S3', 'S4', 'S5'.  Variables are scaled: the solver works on u
(dimensionless, deltas about the incoming design); the physical value is get(X) + u*scale (scales: lengths in m,
angles in deg, asphere and conic and Zernike scales are 0.2 waves of sag at the mirror's footprint edge; see
`varspec_`).  Residuals and merits are in nm of wavefront.

The loop (oi_solve.m lines 77 to 147) is `pymacos.design.lm.lm_solve` with its default `LMOptions`, which are this file's
constants (see `LM_OPTIONS`); `gn_loop` is the loop on a residual function of any kind (tested without the engine).

The local functions of the MATLAB file are here with their names: residual_, apply_, varspec_, footprints_, setfield_,
setstopy_, setasph_, setzern_, fpa_get_, fpa_set_, fill_ (is `deck.fill`, imported), qmean_, tern_, delete_if_ (a
scratch folder is removed on leaving its `with` block instead).

Two differences of `lm.py` from MATLAB, which this solver inherits and which change nothing in these runs: the normal
equations are solved by LU (`numpy.linalg.solve`, as the spec asked) where MATLAB's backslash uses Cholesky on this
symmetric positive-definite matrix; and a step from a singular matrix is not evaluated by `lm.py` (a rejected try),
where MATLAB evaluates the NaN step and rejects it."""
import copy
import math
import os
import tempfile

import numpy as np

from .. import session
from ..lm import Ev, LMOptions, lm_solve, qmean
from .. import mlmath as _mm
from ..mlab import mmean
from ..telescope.mlinalg import dot3, norm3, normv
from ..mlmath import power as _pw   # MATLAB's x^n: the correctly rounded whole power
from .clear import oi_clear
from .deck import deck_text
from .deck import fill as fill_
from .firstorder import emit_src_, oi_close
from .geometry import oi_apply_fpa, oi_fieldset, oi_standoff, tand
from .score import oi_score

WALL = 1e9          # a wall row (oi_solve.m lines 170, 177, 195: 1e9*ones)

# The constants of oi_solve.m, each with its line; they are the defaults of `LMOptions` (checked by a test).
LM_OPTIONS = LMOptions()
#   lam0 = 1e-3 and du_fd = 1e-2          line 83   (lamLM = 1e-3;  du_fd = 1e-2)
#   ntry = 8                              line 111  (for k = 1:8)
#   dJ floor 1e-6*max(dJ) + 1e-12         line 109
#   radius = 30 (trust, by clipping)      line 116  (if nd > 30, du = du*(30/nd))
#   lam_down = 3, lam_min = 1e-7          line 125  (lamLM = max(lamLM/3, 1e-7))
#   reuse = 3 accepted steps a Jacobian   line 127  (if nacc >= 3, break)
#   lam_up = 8                            line 129  (lamLM = lamLM*8)
#   stall rule (it > 2, 1e-3)             line 146
#   clearance rows: weight 2e5 nm/m, nine rows   lines 191, 207
#   Jacobian columns: the base length is len0 (line 81)


def stage_name(stage):
    """'S1', 'fpa', 'S3', 'S4' or 'S5' from one of those, a lower-case form, or the integers 1 to 5 (2 is 'fpa')."""
    if isinstance(stage, (int, np.integer)):
        return {1: "S1", 2: "fpa", 3: "S3", 4: "S4", 5: "S5"}[int(stage)]
    s = str(stage)
    if s.lower() == "fpa":
        return "fpa"
    if s.upper() in ("S1", "S3", "S4", "S5"):
        return s.upper()
    raise ValueError("oi_solve: unknown stage %r" % (stage,))


# ---------------------------------------------------------------------------------------------------------------
class Var:
    """One solve variable: name, scale (physical units per unit of u), get(X) -> value, set(X, value) (changes X in
    place; apply_ works on a copy)."""

    def __init__(self, name, scale, get, set_):
        self.name, self.scale, self.get, self.set = name, scale, get, set_

    def __repr__(self):
        return "Var(%s, %.4g)" % (self.name, self.scale)


def setfield_(X, f, m, v):
    """setfield_ (oi_solve.m line 308): X[f][m] = v (m 0-based)."""
    X[f][m] = v
    return X


def setstopy_(X, v):
    """setstopy_ (line 309): X['stopC'][1] = v (the stop decenter in y, m)."""
    X["stopC"][1] = v
    return X


def setasph_(X, m, i, v):
    """setasph_ (line 310): X['asph'][m, i] = v (m, i 0-based)."""
    X["asph"][m, i] = v
    return X


def setzern_(X, m, q, v):
    """setzern_ (line 311): X['zern'][m]['coef'][q] = v (m, q 0-based)."""
    X["zern"][m]["coef"][q] = v
    return X


def fpa_get_(X, i):
    """fpa_get_ (lines 316 to 318): the FPA refit delta i (0: dz in m, 1: tilt in deg); 0 when X has none."""
    if X.get("fpa_refit") is None:
        return 0.0
    return float(X["fpa_refit"][i])


def fpa_set_(X, i, v):
    """fpa_set_ (lines 319 to 322): set the FPA refit delta i; X['fpa_refit'] = [0 0] first when X has none."""
    if X.get("fpa_refit") is None:
        X["fpa_refit"] = np.zeros(2)
    X["fpa_refit"][i] = v
    return X


def _arr(f, m):
    return (lambda X: float(X[f][m])), (lambda X, v: setfield_(X, f, m, v))


def varspec_(stage, X, P, h, lam):
    """varspec_ (oi_solve.m lines 235 to 306): the stage's variable list with natural scales, a list of `Var`.
    h = traced footprint radius at the three mirrors (m, shape (3,), `footprints_`; None gives NaN scales, for the
    names alone), lam = wavelength (m).  Scales: conic min(50, 0.2*lam*8*|R|^3/h^4) (K, no unit); asphere term i
    0.2*lam/h^(2i+2); Zernike coefficient 0.2*lam (m); R1 5e-2 m (S1, S3), R1 and R2 1e-2 m (S4, S5); yde 1e-3 m; ade
    5e-2 deg; stop_y 5e-3 m (when X['stop_fixed']); fpa_dz 1e-3 m; fpa_tilt 1e-1 deg."""
    stage = stage_name(stage)
    hh = np.full(3, np.nan) if h is None else np.asarray(h, float).ravel()
    V = []
    geom = stage != "fpa"
    symm = stage in ("S1", "S3")
    if geom:
        for m in range(3):
            # MATLAB min ignores a NaN: fmin
            sK = float(np.fmin(50.0, 0.2 * lam * 8 * _pw(abs(X["R"][m]), 3) / np.float64(_pw(hh[m], 4))))
            g, s = _arr("K", m)
            V.append(Var("K%d" % (m + 1), sK, g, s))
        if symm:
            if not P.get("hold_R1"):
                g, s = _arr("R", 0)
                V.append(Var("R1", 5e-2, g, s))
        else:
            for m in range(2):                                   # R3 is the EFL eliminator
                g, s = _arr("R", m)
                V.append(Var("R%d" % (m + 1), 1e-2, g, s))
        if stage == "S5":
            modes = np.atleast_1d(np.asarray(P["zern_modes"], float))
            for m in range(3):
                for q in range(len(modes)):
                    V.append(Var("Z%d_%d" % (m + 1, int(modes[q])), 0.2 * lam,
                                 (lambda X, m=m, q=q: float(X["zern"][m]["coef"][q])),
                                 (lambda X, v, m=m, q=q: setzern_(X, m, q, v))))
        else:
            for m in range(3):
                for i in range(1, 4):
                    V.append(Var("A%d_%d" % (m + 1, i), 0.2 * lam / np.float64(_pw(hh[m], 2 * i + 2)),
                                 (lambda X, m=m, i=i: float(X["asph"][m, i - 1])),
                                 (lambda X, v, m=m, i=i: setasph_(X, m, i - 1, v))))
        if stage in ("S4", "S5"):
            for m in range(3):
                g, s = _arr("yde", m)
                V.append(Var("yde%d" % (m + 1), 1e-3, g, s))
                g, s = _arr("ade", m)
                V.append(Var("ade%d" % (m + 1), 5e-2, g, s))
        # offset geometry stages with a pinned exit: the stop decenter is an explicit variable; the incoming X must
        # carry stop_fixed = true with a constructed X['stopC']
        if X.get("stop_fixed"):
            V.append(Var("stop_y", 5e-3, (lambda X: float(X["stopC"][1])), setstopy_))
    # the FPA refit rides every stage (dz along the chief normal, tilt about x)
    V.append(Var("fpa_dz", 1e-3, (lambda X: fpa_get_(X, 0)), (lambda X, v: fpa_set_(X, 0, v))))
    V.append(Var("fpa_tilt", 1e-1, (lambda X: fpa_get_(X, 1)), (lambda X, v: fpa_set_(X, 1, v))))
    return V


def apply_(u, V, X):
    """apply_ (lines 227 to 233): a copy of X with every variable at get(X) + u[j]*scale, variable by variable (each
    get on the design already changed by the earlier ones)."""
    X = copy.deepcopy(X)
    for j, v in enumerate(V):
        val = v.get(X) + u[j] * v.scale
        v.set(X, val)
    return X


# ---------------------------------------------------------------------------------------------------------------
def footprints_(X, P, offset):
    """footprints_ (oi_solve.m lines 324 to 361): the traced beam footprint radius at each mirror, m, shape (3,): the
    box-centre field (YAN = offset, deg) of the closed design X, the largest radius about the VERTEX AXIS (x, y -
    yde), the chief ray left out.  NaN for a mirror that no ray reaches.  Needs the started engine."""
    Xc, _, _ = oi_close(X, P, offset_deg=offset)
    txt = deck_text(fill_(Xc, P))
    cdir = np.array([tand(0), tand(offset), 1.0])
    cdir = cdir / norm3(cdir)
    z_stop = Xc["z_m1"] + Xc["spacings"][0]
    cdR = np.array([cdir[0], cdir[1], -cdir[2]])
    tq = (Xc["z_m1"] - z_stop) / cdir[2]
    q = np.asarray(Xc["stopC"], float).ravel() - tq * cdR
    p0 = q - (oi_standoff(P["EPD_m"]) / cdir[2]) * cdir
    m = session.engine()
    h = np.full(3, np.nan)
    ie = [1, 3, 4]                                  # M1, M2, M3 in the 5-elt train
    with tempfile.TemporaryDirectory() as td:
        tmp = os.path.join(td, "footprints.in")
        emit_src_(txt, tmp, p0, cdir)
        with session.quiet():
            m.load(tmp)
            m.stop(2, np.array([0.0, 0.0]))
        yde = np.asarray(Xc["yde"], float).ravel()
        for k in range(3):
            with session.quiet():
                _rms, nrays, _npts = m.trace_rays(ie[k])
                pos, _d, _opl, okt, okp = m.getRayInfo(int(nrays))
            ok = np.asarray(okt, bool).ravel() & np.asarray(okp, bool).ravel()
            ok[0] = False
            Q = np.asarray(pos, float)[:, ok]
            # radial extent about the VERTEX AXIS, not the footprint centre (oi_solve.m lines 349 to 354)
            if Q.shape[1] > 0:
                h[k] = float(np.max(_mm.hypot(Q[0, :] - 0, Q[1, :] - yde[k])))
    return h


def _qmean_finite(w):
    """sqrt(mean(w(isfinite(w)).^2)); NaN when nothing is finite (MATLAB's mean of an empty vector)."""
    w = np.asarray(w, float).ravel()
    w = w[np.isfinite(w)]
    return math.sqrt(mmean(w * w)) if w.size else float("nan")


def residual_(u, V, X, P, offset, F, walls, len0, useclear=False):
    """residual_ (oi_solve.m lines 155 to 225).  Returns (r, Xc, rq): r the stacked residual rows (nm; a wall is
    1e9 of the base length len0; len0 = 0 means the number of fields), Xc the closed candidate, rq the quadratic mean
    of the per-field strict rms over the solve set (nm; 1e9 for a wall).  Rows, in order: per-ray wavefront, nine
    clearance hinge rows (useclear and P['clear_m']), one exit-direction row (P['exit_dir'] and |offset| > 1e-12).
    A candidate that the closure cannot close, or that a wall rejects, is a wall (any Exception from oi_close:
    MATLAB's try/catch)."""
    if len0 == 0:
        len0 = F.shape[0]
    rq = WALL
    Xc = apply_(u, V, X)
    try:
        Xc, G, _fo = oi_close(Xc, P, offset_deg=offset)
    except Exception:                       # a candidate the closure cannot even close is a wall, not an error
        return WALL * np.ones(len0), Xc, rq
    Xc["fpa"] = oi_apply_fpa(Xc)             # FPA refit deltas ride the base pose
    G["fpa"] = Xc["fpa"]
    if walls is not None and walls(Xc, G):
        return WALL * np.ones(len0), Xc, rq  # wall: reject the step
    D = fill_(Xc, P)
    if P.get("solve_sampling") is not None:
        D["sampling"] = P["solve_sampling"]  # coarse grid in the loop only
    txt = deck_text(D)
    sc = oi_score(txt, G, F, anchor="center", resid=True)
    r = sc["resid"]
    # the exit-direction + clearance rows are part of the base length -- tracked SEPARATELY (line 186)
    has_exit = P.get("exit_dir") is not None and np.size(P["exit_dir"]) > 0
    nexit = int(bool(has_exit and abs(offset) > 1e-12))
    has_clear = P.get("clear_m") is not None and np.size(P["clear_m"]) > 0
    nclear = 9 if (useclear and has_clear) else 0
    nx = nexit + nclear
    if r is None or np.size(r) == 0 or (len0 > F.shape[0] and np.size(r) != len0 - nx):
        return WALL * np.ones(len0), Xc, rq
    r = np.array(r, float).ravel()
    r[~np.isfinite(r)] = WALL
    # clearance hinge rows (S4/S5): nine fixed leg/obstacle pairs, zero when compliant, w*(deficit) otherwise
    # (w = 2e5 nm/m = 200 nm per mm of deficit)
    if useclear and has_clear:
        _, dc = oi_clear(Xc, G, P, offset)
        dreq = float(np.nanmin(np.atleast_1d(np.asarray(P["clear_m"], float))))
        r = np.concatenate([r, 2e5 * np.fmax(0.0, dreq - np.asarray(dc, float))])   # MATLAB max(0, NaN) = 0
    # exit-direction EQUALITY constraint as a weighted residual row (offset stages only)
    if nexit > 0:
        ic = int(np.argmin([normv(row) for row in (F - np.array([0.0, offset]))]))
        ed = np.asarray(P["exit_dir"], float).ravel()
        ed = ed / norm3(ed)
        dcv = np.asarray(sc["chief_dir"], float)[:, ic]
        if np.any(~np.isfinite(dcv)):
            err_deg = 1e3
        else:
            err_deg = _mm.acosd(max(-1.0, min(1.0, dot3(ed, dcv))))
        r = np.concatenate([r, [P["exit_wt"] * err_deg]])
    rq = _qmean_finite(sc["wfe_cen_nm"])
    if not np.isfinite(rq):
        rq = WALL
    return r, Xc, rq


def qmean_(r):
    """qmean_ (line 369): sqrt(mean(r.^2))."""
    return qmean(r)


def tern_(c, a, b):
    """tern_ (line 370)."""
    return a if c else b


# ---------------------------------------------------------------------------------------------------------------
def gn_loop(rfun, nvar, iters, target=None, start=None, on_iter=None):
    """The loop of oi_solve.m (lines 77 to 147) on any residual function: rfun(u) -> `Ev` (r, rq, aux), u a length-nvar
    array of scaled deltas.  Forward-difference Jacobian in scaled variables (step 1e-2), damping from 1e-3, up to 8
    tries an iteration, the same Jacobian for up to 3 accepted steps, damping/3 (floor 1e-7) after an accepted step
    and *8 after a rejected one, trust radius 30 by clipping, acceptance on the quadratic mean of the whole residual
    vector, stopping when no step was accepted, when rq <= target, or (from the third iteration) when rq fell by less
    than 1e-3 of itself.  Returns (u, best, hist) as `lm_solve` does (u the accepted point, best the Ev there)."""
    return lm_solve(rfun, int(nvar), int(iters), LM_OPTIONS, trust="clip", target=target, start=start,
                    on_iter=on_iter)


def oi_solve(X, P, stage, iters=None, target=None, offset=None, walls=None, quiet=False, debug=False, clear=False,
             log=None):
    """oi_solve.m (lines 1 to 152).  Optimize the design X (dict) for one stage ('S1', 'fpa', 'S3', 'S4', 'S5') with
    the parameters P.  iters: the cap (default P['gn_iters']); target (nm): stop once the solve-set quadratic mean
    reaches it (None = off); offset (deg): box-centre YAN (default 0 for S1, else P['offset_deg']); walls: function
    (X, G) -> True if X violates a wall; quiet: print nothing; debug: also print one line a Jacobian column and one a
    step try (after the solve, not during it; no damping or step length in the lines); clear: the clearance rows
    (S4, S5); log: a function that takes one line of text (default print; MATLAB's fprintf).
    Returns (X, hist): X the best design found (closed, FPA refit applied); hist: rms0 (nm, the quadratic mean of
    the per-field strict rms over the solve set at the start), iters (the iterations done), accepted (the
    iterations in which a step was accepted), vars (names), rms_path (nm: rms0, then the best after each iteration),
    rms (nm, the best at the end), lam (the damping at exit, diagnostic), stop ('cap', 'target', 'stall' or
    'no_step'; no MATLAB counterpart), tries (no MATLAB counterpart: one dict a try, in order: it and k (the
    iteration and the try within it), lam (the damping the step used), step (its length in scaled units, after the
    trust clip), clipped (True if the clip at 30 acted), qmean (the quadratic mean of the whole residual vector,
    nm), rq (the wavefront quadratic mean, nm), accepted)."""
    stage = stage_name(stage)
    say = (lambda s: None) if quiet else (log if log is not None else print)
    if iters is None:
        iters = P["gn_iters"]
    if offset is None:
        offset = 0.0 if stage == "S1" else P["offset_deg"]

    # ---- solve set: nsolve x nsolve over the box
    F = oi_fieldset(P, offset, P["nsolve"])
    # ---- footprints for the natural scales (frozen at stage start)
    h = footprints_(X, P, offset)
    lam = P["lambda_m"]
    # ---- variable spec
    V = varspec_(stage, X, P, h, lam)

    # ---- Levenberg-damped GN
    u0 = np.zeros(len(V))                          # scaled deltas about the incoming X
    r0, Xbest, rq = residual_(u0, V, X, P, offset, F, walls, 0, clear)
    len0 = np.size(r0)

    dbg = []                                       # debug: (kind, ...) one entry a residual call
    state = dict(c=0, bq=qmean_(r0), br=np.asarray(r0, float))
    seen = []                                      # (qmean of the residual, rq) of every call of rfun, in order

    def rfun(u):
        r_, X_, rq_ = residual_(u, V, X, P, offset, F, walls, len0, clear)
        seen.append((qmean_(r_), rq_))
        if debug:
            c = state["c"]
            if c < len(V):
                rj = np.asarray(r_, float)
                col = (rj - state["br"]) / LM_OPTIONS.du_fd
                dbg.append("    dbg J col %-8s: max|rj| %.3e  qmean(rj) %.3e  colnorm %.3e%s" % (
                    V[c].name, float(np.max(np.abs(rj))), qmean_(rj), float(np.linalg.norm(col)),
                    tern_(float(np.max(np.abs(rj))) > 1e8, "  << WALL", "")))
            else:
                acc = qmean_(r_) < state["bq"]
                dbg.append("    dbg step try %d: qmean %.6e vs %.6e (%s)" % (
                    c - len(V) + 1, qmean_(r_), state["bq"], tern_(acc, "ACCEPT", "reject")))
                if acc:
                    state["bq"], state["br"] = qmean_(r_), np.asarray(r_, float)
            state["c"] = c + 1
        return Ev(r_, rq_, X_)

    say("  oi_solve %-4s: %2d vars, %d fields, start %10.3f nm" % (stage, len(V), F.shape[0], rq))

    def on_iter(rec):
        say("    it %2d: %10.3f nm   (lam %.1e%s)" % (rec["it"], rec["rms"], rec["lam"],
                                                      tern_(rec["ok"], "", " -- step rejected")))
        if debug:
            state["c"] = 0
        if target is not None and rec["ok"] and rec["rms"] <= target:
            say("    target %.1f nm reached -- stopping" % target)

    start = Ev(np.asarray(r0, float), rq, Xbest)
    _, best, h_ = gn_loop(rfun, len(V), iters, target=target, start=start, on_iter=on_iter)
    for line in dbg:
        say(line)
    tries, pos, it_now = [], 0, 0
    for t in h_["tries"]:                          # each iteration: len(V) Jacobian calls, then its tries' calls
        if t["it"] != it_now:
            it_now = t["it"]
            pos += len(V)
        if t["step"] == t["step"]:
            qm, rqm = seen[pos]
            pos += 1
        else:
            qm = rqm = float("nan")                # a singular step: not evaluated
        tries.append(dict(it=t["it"], k=t["k"], lam=t["lam_used"], step=t["step"],
                          clipped=bool(t["step"] == t["step"] and abs(t["step"] - 30.0) <= 1e-9 * 30.0),
                          qmean=qm, rq=rqm, accepted=t["accepted"]))
    hist = dict(rms0=h_["rms0"], iters=h_["iters"], accepted=h_["accepted"], vars=[v.name for v in V],
                rms_path=np.array(h_["rms_path"], float), rms=h_["rms"], lam=h_["lam"], stop=h_["stop"],
                tries=tries)
    return best.aux, hist
