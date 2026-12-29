"""The laser-truss layout search of the metrology stage: a port of
app/mmacos/src/+macos/+design/met_layout_opt.m (723 lines).  numpy only: the engine-side inputs (the bodies' frames, the Gram) come from the caller
(`met.run_met`, or MATLAB's record in the tests).

One launcher PATTERN per segment SHAPE CLASS (classes found by boundary congruence in the pattern frame), 3 mirror pairs
about each member's own symmetry axis, replicated to every same-shape member; the patterns, the fiducial assignment map,
the fiducial ring (radius, clocking) and the aft ring's clocking and map are searched by an aft block, coordinate sweeps
over the class patterns, an aft revisit, a refinement (top-N variations + a joint top-K cross) and the benchmark layouts
(corner pairs).  The merit is the post-control wavefront residual
    rms = sqrt(trace(P G) / nw),  P = X - X H'(H X H' + R)^-1 H X,  H = [E; dldx_analytic]
on the Gram G of the caller (run_met passes the NON-TILT Gram, MET only).  No random numbers: the search is deterministic.

The port is line for line in the order of the candidates and in every comparison (`<` against `<=`, the stable sorts, the
gates).  Each function names the MATLAB lines it ports (app/mmacos/src/+macos/+design/met_layout_opt.m).  Where Python differs, by design:
  * speed only, same arithmetic: `polar_r` is vectorized over the edges; `dldx_fast` is `met_layout.dldx_analytic`
    written over all beams at once (tests/design/test_runners_met_layout_opt.py: equal to 1e-14); the launcher placement of a layout is
    cached for the last angles asked (it does not depend on the fiducial clocking, which the loops vary fastest); the
    worst-mode eigenvalue (`worst`) is computed only when a candidate is accepted or reported, not for every evaluation.
    None of this changes which candidate wins, nor the evaluation counter.
  * structs are dicts; MATLAB's value semantics of `lay = best` are `copy_lay`.
  * MATLAB's `sqrt` of a negative trace (round-off) would be complex; here it is clamped at 0 (never occurs at the sizes
    of the e2e deck: the merit is 2e-11 against a prior of 2e-10).
  * the boundary polygons come from `met_layout.seg_boundary`, whose polygon offset is NOT polybuffer (round joins by
    numpy): the search uses 0.5-degree arcs (ARC_STEP_DEG).  Measured on the end-to-end example's full-size deck, with the arc step varied and
    no search: the baseline's launcher points differ from MATLAB's by 7.0e-7 m at 2 degrees, 4.03e-8 m at 0.5 and
    3.86e-8 m at 0.05, where the chord sagitta is 5e-10 m: the arc step explains the part above 4e-8, and the remaining
    ~4e-8 m (0.8e-5 of edge_off) is MATLAB's polybuffer, not ours and not reducible by a finer arc; a candidate pair separated by less than that could flip.
  * the engine query of `unit_to_m` and the bodies (`macos.design.met_bodies`) are arguments here.
Not ported: `extra_layouts` beyond the argument that is accepted and evaluated like MATLAB's; figures; `say` prints go to
`say=` (a callable) when given."""
import itertools
import math

import numpy as np

from . import met_layout as ml


ARC_STEP_DEG = 0.5      # round-join discretisation of the offset boundary (see the module docstring)


# ====================================================================================================== small helpers
def deg2rad(x):
    """MATLAB deg2rad: (pi/180)*x."""
    return (math.pi / 180.0) * np.asarray(x, float)


def angdiff(a, b):
    """app/mmacos/src/+macos/+design/met_layout_opt.m:610-612 angdiff_."""
    return np.mod(np.asarray(a, float) - np.asarray(b, float) + math.pi, 2 * math.pi) - math.pi


def _round(x):
    """MATLAB round: half away from zero."""
    return int(math.copysign(math.floor(abs(x) + 0.5), x))


def _matlab_max(a):
    """MATLAB max(a): NaN elements are skipped; all NaN (or empty) gives NaN, so a comparison against it is false.
    (A miss of polar_r is inf, and inf - inf is NaN: np.max would pass that NaN through and fail the class test.)"""
    a = np.asarray(a, float)
    ok = ~np.isnan(a)
    return float(a[ok].max()) if ok.any() else math.nan


def copy_lay(lay):
    """MATLAB value semantics of `lay = best` (the lists are copied, the arrays are only ever replaced)."""
    out = dict(lay)
    out["angs"] = list(lay["angs"])
    out["family"] = list(lay["family"])
    return out


def elt_geom(in_path, k):
    """app/mmacos/src/+macos/+design/met_layout_opt.m:700-723 elt_geom_: VptElt, unit psiElt and the radius (ApVec, else lMon, else NaN) of element K
    (1-based) from the Rx text.  Returns (pv, ps, r_ap)."""
    with open(in_path) as fh:
        lines = fh.read().split("\n")
    if lines and lines[-1] == "":
        lines = lines[:-1]
    tl = [x.strip() for x in lines]
    starts = ml._block_starts(tl)
    pv = ml._vec3(lines, tl, starts, k, "VptElt")
    ps = ml._vec3(lines, tl, starts, k, "psiElt")
    ps = ps / np.linalg.norm(ps)
    return pv, ps, ml._eltrad(lines, tl, starts, k)


def _frame(ps):
    """app/mmacos/src/+macos/+design/met_layout_opt.m:163-164 / 190-191: the in-plane triad of a fiducial / ring plane with normal ps."""
    e0 = np.zeros(3)
    e0[int(np.argmin(np.abs(ps)))] = 1.0
    xh = np.cross(ps, e0)
    xh = xh / np.linalg.norm(xh)
    return xh, np.cross(ps, xh)


# ===================================================================================== polygons, classes, placement
def polar_r(V, phi):
    """app/mmacos/src/+macos/+design/met_layout_opt.m:614-629 polar_r_: distance to the convex polygon V (2 x M, open, centered) along the angles
    PHI (origin inside).  The MATLAB loop over the edges, vectorized over them (the same tests: |den| > 1e-14, t > 0,
    -1e-9 <= s <= 1 + 1e-9; the smallest t over the hit edges)."""
    V = np.asarray(V, float)
    phi = np.atleast_1d(np.asarray(phi, float))
    M = V.shape[1]
    d = np.vstack([np.cos(phi), np.sin(phi)])                  # 2 x K
    a = V                                                     # 2 x M
    ab = np.roll(V, -1, axis=1) - V                           # edge e: V(e+1) - V(e), the last wraps to the first
    den = ab[0][:, None] * d[1][None, :] - ab[1][:, None] * d[0][None, :]          # M x K
    ok = np.abs(den) > 1e-14
    with np.errstate(divide="ignore", invalid="ignore"):
        t = (ab[0] * a[1] - ab[1] * a[0])[:, None] / den
        s = (d[0][None, :] * a[1][:, None] - d[1][None, :] * a[0][:, None]) / den
    hit = ok & (t > 0) & (s >= -1e-9) & (s <= 1 + 1e-9)
    return np.where(hit, t, np.inf).min(axis=0)


def classify(P2, ref_ang):
    """app/mmacos/src/+macos/+design/met_layout_opt.m:525-553 classify_: segments are one class when the polar profile r(ref_ang + phi), phi = 0:5:355
    deg, agrees within 1e-3 of the class's median radius.  Returns (classes (lists of 0-based members), class_of 0-based
    class index per segment)."""
    n = len(P2)
    phi = deg2rad(np.arange(0, 360, 5))
    class_of = np.zeros(n, int)
    classes, sigs = [], []
    for s in range(n):
        r = polar_r(P2[s], ref_ang[s] + phi)
        hit = -1
        for c in range(len(sigs)):
            if sigs[c].size == r.size and _matlab_max(np.abs(r - sigs[c])) < 1e-3 * np.median(sigs[c]):
                hit = c
                break
        if hit < 0:
            classes.append([s])
            sigs.append(r)
            hit = len(classes) - 1
        else:
            classes[hit].append(s)
        class_of[s] = hit
    return classes, class_of


def minsep(src):
    """app/mmacos/src/+macos/+design/met_layout_opt.m:647-652 minsep_: smallest distance between two different points (3 x n)."""
    src = np.asarray(src, float)
    n = src.shape[1]
    d = np.linalg.norm(src[:, :, None] - src[:, None, :], axis=0)
    d[np.arange(n), np.arange(n)] = np.inf
    return float(d.min())


def place(lay, c):
    """app/mmacos/src/+macos/+design/met_layout_opt.m:631-645 place_: launcher positions, the class pattern about each member's symmetry axis ON its
    true offset boundary.  Returns (ok, LP (list of 3x6), src (3 x 6 nseg)); `ok` is the min_sep gate."""
    key = tuple(a.tobytes() for a in lay["angs"])
    ch = c["_pcache"]
    if ch is not None and ch[0] == key:
        return ch[1]
    nseg = c["nseg"]
    src = np.zeros((3, 6 * nseg))
    LP = []
    for s in range(nseg):
        phi = c["ref_ang"][s] + lay["angs"][c["class_of"][s]]
        r = polar_r(c["P2"][s], phi)
        p2 = c["c2"][:, s][:, None] + r * np.vstack([np.cos(phi), np.sin(phi)])
        P6 = c["c0"][:, None] + np.outer(c["u"], p2[0]) + np.outer(c["v"], p2[1])
        LP.append(P6)
        src[:, s * 6:s * 6 + 6] = P6
    out = (minsep(src) >= c["min_sep"], LP, src)
    c["_pcache"] = (key, out)
    return out


def seg_pmap(lay, c, s):
    """app/mmacos/src/+macos/+design/met_layout_opt.m:654-661 seg_pmap_: segment s's fiducial indices (1-based): the base pmap shifted by the member's
    clocking within its class (rotational assignment)."""
    fs = 0
    if c["sym"]:
        fs = _round(c["dang"][s] * lay["nf"] / (2 * math.pi))
    return np.mod(np.asarray(lay["pmap"]) - 1 + fs, lay["nf"]) + 1


def place_aft(lay, c):
    """app/mmacos/src/+macos/+design/met_layout_opt.m:663-670 place_aft_: the aft launcher ring at the layout's clocking (3 x 6; 3 x 0 without)."""
    if not c["has_aft"]:
        return np.zeros((3, 0))
    a = c["aftf"]
    tl6 = lay["aft_clock"] + 2 * math.pi * np.arange(6) / 6
    return a["pv"][:, None] + a["r"] * (np.outer(a["xa"], np.cos(tl6)) + np.outer(a["ya"], np.sin(tl6)))


def dldx_fast(bodies, src, tgt, sb, tb, unit_to_m):
    """met_layout.dldx_analytic (= app/mmacos/src/+macos/+design/dldx_analytic.m:40-60) over all beams at once.  Same formulas:
    rows 'sgn * u . (T(:,d) x arm)' = sgn * T(:,d) . (arm x u),  trans 'sgn * u' T'."""
    nbm = src.shape[1]
    out = np.zeros((nbm, 6 * len(bodies)))
    d = src - tgt
    u = (d / np.linalg.norm(d, axis=0)).T                      # nbm x 3
    for pts, bidx, sgn in ((src, sb, +1.0), (tgt, tb, -1.0)):
        bidx = np.asarray(bidx, int)
        for b in np.unique(bidx):
            if b == 0:
                continue
            sel = np.nonzero(bidx == b)[0]
            T = np.asarray(bodies[b - 1]["T"], float)
            arm = (pts[:, sel].T - np.asarray(bodies[b - 1]["rpt"], float)) * unit_to_m
            cr = np.cross(arm, u[sel])
            cb = (b - 1) * 6
            out[sel, cb:cb + 3] += sgn * (cr @ T)
            out[sel, cb + 3:cb + 6] += sgn * (u[sel] @ T)
    return out


def _tgt(lay, c, fid):
    nseg = c["nseg"]
    tgt = np.zeros((3, 6 * nseg))
    for s2 in range(nseg):
        tgt[:, s2 * 6:s2 * 6 + 6] = fid[:, seg_pmap(lay, c, s2) - 1]
    return tgt


def layout_dldx(lay, LP, c, aft_src):
    """app/mmacos/design/runners/run_met.m:659-684 dldx_layout_ (the benchmark rows of the comparison table): the analytic gauge Jacobian of a
    layout whose launcher points LP are given."""
    nseg = c["nseg"]
    thf = lay["fclock"] + 2 * math.pi * np.arange(lay["nf"]) / lay["nf"]
    fid = c["pv"][:, None] + lay["rfid"] * (np.outer(c["xh"], np.cos(thf)) + np.outer(c["yh"], np.sin(thf)))
    src = np.hstack(LP)
    sb = np.repeat(np.arange(1, nseg + 1), 6)
    tgt = _tgt(lay, c, fid)
    if c["has_aft"]:
        src = np.hstack([src, aft_src])
        sb = np.r_[sb, np.full(6, len(c["bodies"]))]
        apm = np.mod(np.asarray(lay["aft_pmap"]) - 1, lay["nf"]) + 1
        tgt = np.hstack([tgt, fid[:, apm - 1]])
    return dldx_fast(c["bodies"], src, tgt, sb, np.full(src.shape[1], nseg + 1), c["u2m"])


def metric(lay, c, nogate=False):
    """app/mmacos/src/+macos/+design/met_layout_opt.m:672-698 metric_: the post-control wavefront residual (inf when the min_sep gate fails, unless
    NOGATE).  Returns (rms, P); P is the posterior covariance (None when infeasible) for `worst_mode`."""
    ok, _, src = place(lay, c)
    if (not ok) and (not nogate):
        return math.inf, None
    nf = lay["nf"]
    thf = lay["fclock"] + 2 * math.pi * np.arange(nf) / nf
    fid = c["pv"][:, None] + lay["rfid"] * (np.outer(c["xh"], np.cos(thf)) + np.outer(c["yh"], np.sin(thf)))
    src = np.hstack([src, place_aft(lay, c)])
    tgt = _tgt(lay, c, fid)
    nseg = c["nseg"]
    sb = np.repeat(np.arange(1, nseg + 1), 6)
    if c["has_aft"]:
        apm = np.mod(np.asarray(lay["aft_pmap"]) - 1, nf) + 1
        tgt = np.hstack([tgt, fid[:, apm - 1]])
        sb = np.r_[sb, np.full(6, c["nb"])]
    Hl = dldx_fast(c["bodies"], src, tgt, sb, np.full(src.shape[1], nseg + 1), c["u2m"])
    E = c["E"]
    H = np.vstack([E, Hl])
    ne, nl = E.shape[0], Hl.shape[0]
    sige2 = c["sige"] * c["sige"]
    sigl2 = c["sigl"] * c["sigl"]
    Rd = np.r_[np.full(ne, sige2), np.full(nl, sigl2)]
    X = c["X"]
    XHt = X @ H.T
    S = H @ XHt
    S[np.diag_indices_from(S)] += Rd
    P = X - XHt @ np.linalg.solve(S, XHt.T)                   # X H' (S \ (H X)),  X symmetric
    tr = float(np.sum(P * c["G"].T))                          # trace(P G)
    return math.sqrt(max(tr, 0.0) / c["nw"]), P


def worst_mode(P, c):
    """app/mmacos/src/+macos/+design/met_layout_opt.m:697: sqrt(max(real(eig(P G))))."""
    ev = np.linalg.eigvals(P @ c["G"])
    return math.sqrt(max(float(np.max(ev.real)), 0.0))


# ===================================================================================================== enumeration
def enumerate_cands(families=("spread", "cluster"), phi_grid=None, psi_grid=None, c0_grid=(0.0, math.pi),
                    delta_grid=None, nf_grid=(3, 6)):
    """app/mmacos/src/+macos/+design/met_layout_opt.m:478-523 enumerate_: the candidate patterns (angs, pmap, nf) in MATLAB's order.  Each is a dict
    family, angs (1 x 6), pmap (1 x 6, 1-based), nf."""
    phi_grid = deg2rad(np.arange(10, 171, 10)) if phi_grid is None else np.asarray(phi_grid, float)
    psi_grid = deg2rad(np.arange(20, 161, 20)) if psi_grid is None else np.asarray(psi_grid, float)
    delta_grid = deg2rad([4, 10, 20]) if delta_grid is None else np.asarray(delta_grid, float)
    nf_grid = list(nf_grid)
    cands = []
    spread_pmaps = [(3, [[1, 2, 2, 3, 3, 1], [1, 1, 2, 2, 3, 3], [1, 2, 3, 1, 2, 3]]),
                    (6, [[1, 2, 3, 4, 5, 6], [1, 4, 2, 5, 3, 6], [2, 1, 4, 3, 6, 5]])]
    if "spread" in families:
        for combo in itertools.combinations(range(len(phi_grid)), 3):      # nchoosek(1:n, 3): lexicographic
            phis = phi_grid[list(combo)]
            for nf, pm in spread_pmaps:
                if nf not in nf_grid:
                    continue
                for row in pm:
                    cands.append(dict(family="spread", angs=np.r_[phis, -phis], pmap=np.array(row), nf=nf))
    if "cluster" in families:
        for c0v in c0_grid:
            for psi in psi_grid:
                for dl in delta_grid:
                    h = dl / 2
                    angs = np.array([c0v - h, c0v + h, psi - h, psi + h, -psi - h, -psi + h])
                    for nf in nf_grid:
                        for d in range(1, nf // 2 + 1):
                            for o1 in range(nf):
                                for o2 in range(nf):
                                    for o3 in range(nf):
                                        pa = np.array([1 + o1, 1 + (o1 + d) % nf, 1 + o2, 1 + (o2 + d) % nf,
                                                       1 + o3, 1 + (o3 + d) % nf])
                                        for ordr in (0, 1):
                                            pm = pa[[1, 0, 3, 2, 5, 4]] if ordr else pa
                                            cands.append(dict(family="cluster", angs=angs, pmap=pm, nf=nf))
    return cands


def corner_layout(P2, ref_ang, classes, min_sep):
    """app/mmacos/src/+macos/+design/met_layout_opt.m:569-608 corner_layout_: launcher PAIRS at each class's two outermost boundary corners + a third pair
    on the inside edge (regular class: alternate corners).  Returns dict name, angs (list per class)."""
    phi = deg2rad(np.arange(-180, 180, 1))
    angs = []
    for cl in classes:
        s = cl[0]
        r = polar_r(P2[s], ref_ang[s] + phi)
        is_max = (r > np.roll(r, 1)) & (r >= np.roll(r, -1))
        pk = np.nonzero(is_max)[0]
        order = np.argsort(-r[pk], kind="stable")                  # sort(..., 'descend'), stable
        sel = []
        for k in pk[order]:
            if (not sel) or np.all(np.abs(angdiff(phi[k], phi[sel])) > math.radians(15)):
                sel.append(int(k))
            if len(sel) >= 6:
                break
        if len(sel) >= 3 and (np.max(r[sel]) - np.min(r[sel[:min(6, len(sel))]])) < 1e-2 * np.max(r):
            pp = np.sort(phi[sel])
            ctr = pp[0::2][:3]
        else:
            ctr = np.array([phi[sel[0]], phi[sel[1]], math.pi])
        a = np.zeros(6)
        for k in range(3):
            rc = polar_r(P2[s], ref_ang[s] + ctr[k])[0]
            h = min(0.5, 0.55 * min_sep / max(rc, np.finfo(float).eps))
            a[k * 2:k * 2 + 2] = [ctr[k] - h, ctr[k] + h]
        angs.append(a)
    return dict(name="corner_pairs", angs=angs)


# ===================================================================================================== the preset
def preset_of(lay, classes, r_ap, seg, pattern_frame):
    """app/mmacos/src/+macos/+design/met_layout_opt.m:555-567 preset_of_: scale-free export of a layout (class pattern angles in the pattern frame, the
    fiducial rim INSET, the aft block) for the apply mode."""
    ri = (r_ap - lay["rfid"]) if math.isfinite(r_ap) else float("nan")
    return dict(grid=str(seg.get("grid", "")), pattern_frame=str(pattern_frame),
                class_nmember=np.array([len(c) for c in classes]), angs=[np.asarray(a) for a in lay["angs"]],
                family=list(lay["family"]), pmap=np.asarray(lay["pmap"]), nf=int(lay["nf"]), fclock=float(lay["fclock"]),
                rfid_inset=ri, aft_clock=float(lay["aft_clock"]), aft_pmap=np.asarray(lay["aft_pmap"]))


def load_preset(path):
    """A MATLAB `<name>_met_preset.mat` (variable `preset`, written by app/mmacos/design/runners/run_met.m:629-635) as the dict of `preset_of`."""
    import scipy.io
    M = scipy.io.loadmat(str(path), squeeze_me=True, struct_as_record=False)
    p = M["preset"]
    ncl = int(np.size(p.class_nmember))
    angs = p.angs
    if ncl == 1 or (isinstance(angs, np.ndarray) and angs.dtype != object):
        angs = [np.asarray(angs, float).ravel()]
    else:
        angs = [np.asarray(a, float).ravel() for a in angs]
    # MATLAB writes `family` as a string array (an opaque MCOS object in a v5/v7 file that scipy cannot decode): the apply
    # mode never uses it (app/mmacos/src/+macos/+design/met_layout_opt.m:245-247 sets 'preset'), so an unreadable one becomes 'preset' per class
    fam = [x if isinstance(x, str) else "preset" for x in np.atleast_1d(p.family).tolist()]
    if len(fam) != ncl:
        fam = ["preset"] * ncl
    out = dict(grid=str(p.grid), pattern_frame=str(p.pattern_frame),
               class_nmember=np.atleast_1d(np.asarray(p.class_nmember, int)), angs=angs, family=fam,
               pmap=np.asarray(p.pmap, int).ravel(), nf=int(p.nf), fclock=float(p.fclock),
               rfid_inset=float(p.rfid_inset))
    if hasattr(p, "aft_clock"):
        out["aft_clock"] = float(p.aft_clock)
    if hasattr(p, "aft_pmap"):
        out["aft_pmap"] = np.asarray(p.aft_pmap, int).ravel()
    return out


def save_preset(preset, path):
    """Write `preset` as <name>_met_preset.mat (variable `preset`), the file app/mmacos/design/runners/run_met.m:629-635 saves."""
    import scipy.io
    s = {}
    for k, v in preset.items():
        if k == "angs":
            a = np.empty((1, len(v)), dtype=object)
            for i, x in enumerate(v):
                a[0, i] = np.asarray(x, float).reshape(1, -1)
            s[k] = a
        elif k == "family":
            a = np.empty((1, len(v)), dtype=object)
            for i, x in enumerate(v):
                a[0, i] = str(x)
            s[k] = a
        elif isinstance(v, np.ndarray):
            s[k] = v.reshape(1, -1)
        else:
            s[k] = v
    scipy.io.savemat(str(path), {"preset": s}, format="5")


# ===================================================================================================== the search
def _prepare(seg, hub, aft, E, X, G, nw, bodies, sig_edge, sig_met, edge_off, min_sep, fid_inset, rfid_grid,
             pattern_frame, unit_to_m, sym_assign, r_extra, say):
    """app/mmacos/src/+macos/+design/met_layout_opt.m:131-239: hub fiducial plane + rim zone, the aft ring frame, the offset boundaries in the tiling
    plane, the pattern angles, the classes and the context of every later call."""
    nseg = seg["nseg"]
    has_aft = aft is not None
    nb = nseg + 1 + (1 if has_aft else 0)
    u2m = 1.0 if unit_to_m is None else float(unit_to_m)
    pv, ps, r_ap = elt_geom(seg["in"], hub)
    if not (math.isfinite(r_ap) or (rfid_grid is not None and len(rfid_grid))):
        raise ValueError(f"met_layout_opt: hub element {hub} has no ApVec/lMon -- pass rfid_grid")
    xh, yh = _frame(ps)
    if rfid_grid is None or not len(rfid_grid):
        inset = fid_inset if fid_inset is not None else 25e-3 / u2m
        rfid_grid = np.array([r_ap - inset, r_ap - inset / 2, r_ap])
    rfid_grid = np.asarray(rfid_grid, float)
    say("hub elt %d: aperture radius %.4g -> fiducial radii [%s]\n" % (hub, r_ap, " ".join("%g" % x for x in rfid_grid)))
    aftf = None
    if has_aft:
        pva, psa, ra = elt_geom(seg["in"], aft)
        r_a = r_extra
        if r_a is None or np.size(r_a) == 0:
            r_a = ra + edge_off
            if not math.isfinite(r_a):
                raise ValueError(f"met_layout_opt: aft element {aft} needs r_extra")
        xa, ya = _frame(psa)
        aftf = dict(pv=pva, xa=xa, ya=ya, r=float(r_a))
    B = ml.seg_boundary(seg, edge_off, arc_step_deg=ARC_STEP_DEG)
    uv = np.vstack([B["u"], B["v"]])
    c2 = uv @ (np.array([f["rpt"] for f in seg["frames"]]).T - B["c0"][:, None])
    P2 = []
    for s in range(nseg):
        V = B["poly"][s][:, :-1]                                  # drop the closure
        P2.append(uv @ (V - B["c0"][:, None]) - c2[:, s][:, None])
    ref_ang = np.zeros(nseg)
    for s in range(nseg):
        if pattern_frame == "segment":
            xs = np.asarray(seg["frames"][s]["xhat"], float)
            ref_ang[s] = math.atan2(float(xs @ B["v"]), float(xs @ B["u"]))
        else:
            ref_ang[s] = math.atan2(c2[1, s], c2[0, s])
            if np.linalg.norm(c2[:, s]) < 1e-9 * max(1.0, r_ap):
                ref_ang[s] = 0.0
    classes, class_of = classify(P2, ref_ang)
    nc = len(classes)
    say("%d shape class(es): %s\n" % (nc, " ".join("[%s]" % " ".join(str(i + 1) for i in m) for m in classes)))
    dang = np.zeros(nseg)
    for s in range(nseg):
        m1 = classes[class_of[s]][0]
        dang[s] = float(angdiff(ref_ang[s], ref_ang[m1]))
    c = dict(nseg=nseg, nb=nb, has_aft=has_aft, pv=pv, xh=xh, yh=yh, E=E, X=X, G=G, nw=nw, sige=sig_edge, sigl=sig_met,
             bodies=bodies, ref_ang=ref_ang, class_of=class_of, min_sep=min_sep, aftf=aftf, u2m=u2m, u=B["u"], v=B["v"],
             c0=B["c0"], c2=c2, sym=sym_assign, dang=dang, P2=P2, _pcache=None)
    return c, classes, class_of, dang, rfid_grid, r_ap


def apply_preset(seg, preset, hub, aft=None, r_extra=None, edge_off=0.0, min_sep=0.0, pattern_frame="segment",
                 sym_assign=True, say=None):
    """app/mmacos/src/+macos/+design/met_layout_opt.m:241-275 (the apply mode): realize a saved preset on THIS build's boundaries, no search, no merit.
    Classes are matched by member count.  Returns a dict like the search's: best, launch_pts, classes, pmap_per_seg,
    class_of, src_aft, minsep, feasible, rfid_grid, hub_frame, preset, dang."""
    say = say or (lambda s: None)
    c, classes, class_of, dang, _rg, r_ap = _prepare(seg, hub, aft, None, None, None, None, None, 1e-9, 1e-9, edge_off,
                                                     min_sep, None, None, pattern_frame, None, sym_assign, r_extra, say)
    nc = len(classes)
    cur_nm = [len(m) for m in classes]
    pre_n = list(np.atleast_1d(preset["class_nmember"]))
    pm = np.asarray(preset["pmap"], int)
    lay = dict(angs=[None] * nc, family=["preset"] * nc, pmap=pm, nf=int(preset["nf"]), fclock=float(preset["fclock"]),
               rfid=float("nan"), aft_clock=math.pi / 6, aft_pmap=pm)
    if "aft_clock" in preset:
        lay["aft_clock"] = float(preset["aft_clock"])
    if "aft_pmap" in preset:
        lay["aft_pmap"] = np.asarray(preset["aft_pmap"], int)
    used = [False] * len(pre_n)
    for ci in range(nc):
        m = next((k for k in range(len(pre_n)) if (not used[k]) and pre_n[k] == cur_nm[ci]), None)
        if m is None:
            raise ValueError(f"met_layout_opt: preset has no class with {cur_nm[ci]} members to match this build's "
                             f"class {ci + 1}")
        used[m] = True
        lay["angs"][ci] = np.asarray(preset["angs"][m], float)
    if not math.isfinite(r_ap):
        raise ValueError(f"met_layout_opt: hub element {hub} needs ApVec/lMon for rfid_inset")
    lay["rfid"] = r_ap - float(preset["rfid_inset"])
    okp, LPp, srcp = place(lay, c)
    msp = minsep(srcp)
    say("preset applied: %d classes matched, rfid %.4g, min-sep %.4g (gate %g, %s)\n" % (nc, lay["rfid"], msp, min_sep,
                                                                                         "true" if okp else "false"))
    pmm = np.array([seg_pmap(lay, c, s) for s in range(c["nseg"])])
    return dict(best=lay, launch_pts=LPp, classes=classes, pmap_per_seg=pmm, sym_assign=sym_assign, dang=dang,
                class_of=class_of, src_aft=place_aft(lay, c), minsep=msp, feasible=okp, rfid_grid=lay["rfid"],
                hub_frame=dict(pv=c["pv"], xh=c["xh"], yh=c["yh"]),
                preset=preset_of(lay, classes, r_ap, seg, pattern_frame))


def met_layout_opt(seg, E, X, G, nw, bodies, hub, aft=None, r_extra=None, sig_edge=1e-9, sig_met=1e-9, edge_off=0.0,
                   min_sep=0.0, fid_inset=None, rfid_grid=None, nf_grid=(3, 6), families=("spread", "cluster"),
                   phi_grid=None, psi_grid=None, c0_grid=(0.0, math.pi), delta_grid=None, fclk_coarse=None,
                   fclk_fine=None, nrefine=12, topk=6, pattern_frame="segment", unit_to_m=None, extra_layouts=(),
                   corner_pairs=True, sym_assign=True, say=None):
    """app/mmacos/src/+macos/+design/met_layout_opt.m:62-475 (the search).  Arguments as MATLAB's options (geometry in the deck's BaseUnits, noise in
    SI metres).  seg: seg_from_rx dict (frames, seg_elts, in, grid); E: edge Jacobian rows to include (0 x 6 nb for the
    MET-only layout merit); X: prior (6 nb x 6 nb); G, nw: the Gram of the wavefront merit and its row count (MATLAB's
    'gram', 'nw' options; the plain `D'*D` of the finite rows is `G = Dk.T @ Dk`); bodies: met_bodies of
    [segments, hub(, aft)] (rpt, T).  Returns the dict of MATLAB's `out` (best, launch_pts, classes, class_of,
    pmap_per_seg, dang, src_aft, r0, w0m, rb, wb, n_layouts, n_eval, feasible_frac, rfid_grid, base, base_launch_pts,
    extras, hub_frame, preset, rank, bodies, unit_to_m).
    r_extra: the aft ring's radius; sig_edge, sig_met: the sensor noises (SI); edge_off: launcher clearance off the segment
    edge; min_sep: the launcher separation gate; fid_inset: the fiducial ring's inset from the hub rim; nf_grid: the
    fiducial counts tried; families, phi_grid, psi_grid, c0_grid, delta_grid: the pattern grids (MATLAB's defaults when
    None); fclk_coarse, fclk_fine: the fiducial clockings of the sweep and of the refinement (rad); nrefine, topk: the
    refinement's variations and the joint cross's width; pattern_frame: 'segment'; extra_layouts: benchmark layouts to
    score; corner_pairs: add the corner-pairs benchmark; sym_assign: assign fiducials with the member's clocking; say: a callable that receives the progress text."""
    say = say or (lambda s: None)
    fclk_coarse = deg2rad(np.arange(0, 91, 30)) if fclk_coarse is None else np.asarray(fclk_coarse, float)
    fclk_fine = deg2rad(np.arange(0, 106, 15)) if fclk_fine is None else np.asarray(fclk_fine, float)
    nb_expect = seg["nseg"] + 1 + (1 if aft is not None else 0)
    X = np.asarray(X, float)
    E = np.zeros((0, 6 * nb_expect)) if E is None else np.asarray(E, float)
    if X.shape != (6 * nb_expect, 6 * nb_expect) or E.shape[1] != 6 * nb_expect or G.shape != X.shape:
        raise ValueError("met_layout_opt: E, X, G must have %d columns (bodies = [segments, hub%s])"
                         % (6 * nb_expect, ", aft" if aft is not None else ""))
    c, classes, class_of, dang, rfid_grid, r_ap = _prepare(
        seg, hub, aft, E, X, np.asarray(G, float), float(nw), bodies, sig_edge, sig_met, edge_off, min_sep, fid_inset,
        rfid_grid, pattern_frame, unit_to_m, sym_assign, r_extra, say)
    nc = len(classes)
    has_aft = aft is not None
    nf_grid = list(nf_grid)

    # ---- baseline (app/mmacos/src/+macos/+design/met_layout_opt.m:277-289)
    nf0 = 3
    if 3 not in nf_grid:
        nf0 = nf_grid[0]
    pm0 = np.mod(np.arange(6), nf0) + 1
    if nf0 == 3:
        pm0 = np.array([1, 2, 2, 3, 3, 1])
    base = dict(angs=[deg2rad([30, 90, 150, -30, -90, -150]) for _ in range(nc)], family=["spread"] * nc, pmap=pm0,
                nf=nf0, rfid=float(rfid_grid[0]), fclock=0.0, aft_clock=math.pi / 6, aft_pmap=pm0)
    okb, _, srcb = place(base, c)
    say("baseline launcher min separation %.4g (gate %.4g, %s)\n" % (minsep(srcb), min_sep, "true" if okb else "false"))
    r0, P0 = metric(base, c)
    w0m = worst_mode(P0, c) if P0 is not None else math.inf
    say("baseline: rms %.3f nm, worst-mode %.3f nm\n" % (r0 * 1e9, w0m * 1e9))

    # ---- candidates (:291-293)
    cands = enumerate_cands(families, phi_grid, psi_grid, c0_grid, delta_grid, nf_grid)
    say("%d candidate patterns per class (%d classes)\n" % (len(cands), nc))

    # ---- coordinate descent (:295-355)
    corder = [int(i) for i in np.argsort([-len(m) for m in classes], kind="stable")]      # sort(numel, 'descend')
    st = dict(best=base, rb=r0, wb=w0m, n_eval=0, n_feas=0)
    rank_r = [None] * nc
    pm6 = np.array([[1, 2, 3, 4, 5, 6], [1, 4, 2, 5, 3, 6], [2, 1, 4, 3, 6, 5]])

    def accept(lay, r1, P1):
        st["best"], st["rb"] = lay, r1
        st["wb"] = worst_mode(P1, c)

    def aft_block(label):
        """:300-327"""
        if not has_aft:
            return
        bra = math.inf
        best = copy_lay(st["best"])                              # `best.x = ...` below must not touch `base`
        acb, apb = best["aft_clock"], best["aft_pmap"]
        for ac in deg2rad(np.arange(0, 56, 5)):                  # 6-fold ring symmetry
            for ap in range(pm6.shape[0]):
                lay = copy_lay(best)
                lay["aft_clock"] = float(ac)
                lay["aft_pmap"] = pm6[ap]
                for fc in fclk_coarse:
                    lay["fclock"] = float(fc)
                    r1, _ = metric(lay, c, True)
                    st["n_eval"] += 1
                    if r1 < bra:
                        bra, acb, apb = r1, float(ac), pm6[ap]
        best["aft_clock"], best["aft_pmap"] = acb, apb
        st["best"] = best
        r, P = metric(best, c)
        st["rb"] = r
        st["wb"] = worst_mode(P, c) if P is not None else math.inf
        say("aft block (%s): clock %.0f deg, pmap [%s] (rms %.3f nm nogate)\n"
            % (label, math.degrees(acb), " ".join(str(x) for x in apb), bra * 1e9))

    aft_block("pre")
    nsweep = 1 + (1 if nc > 1 else 0)
    for sweep in range(1, nsweep + 1):
        for cc in corder:
            rc = np.full(len(cands), math.inf)
            for q, cd in enumerate(cands):
                lay = copy_lay(st["best"])
                lay["angs"][cc] = cd["angs"]
                lay["family"][cc] = cd["family"]
                lay["pmap"] = cd["pmap"]
                lay["nf"] = cd["nf"]
                lay["rfid"] = float(rfid_grid[0])
                bf = math.inf
                for fc in fclk_coarse:
                    lay["fclock"] = float(fc)
                    r1, P1 = metric(lay, c)
                    st["n_eval"] += 1
                    if math.isfinite(r1):
                        st["n_feas"] += 1
                    if r1 < bf:
                        bf = r1
                    if r1 < st["rb"]:
                        accept(copy_lay(lay), r1, P1)
                rc[q] = bf
            rank_r[cc] = rc
            say("sweep %d class %d: best rms %.3f nm (%d/%d feasible)\n"
                % (sweep, cc + 1, st["rb"] * 1e9, int(np.isfinite(rc).sum()), len(cands)))
    aft_block("revisit")

    # ---- refinement (:357-400)
    def consider(lay):
        lay = copy_lay(lay)
        for rf in rfid_grid:
            for fc in fclk_fine:
                lay["rfid"], lay["fclock"] = float(rf), float(fc)
                r1, P1 = metric(lay, c)
                st["n_eval"] += 1
                if r1 < st["rb"]:
                    accept(copy_lay(lay), r1, P1)

    for cc in corder:
        order = np.argsort(rank_r[cc], kind="stable")
        for q in order[:min(nrefine, len(order))]:
            lay = copy_lay(st["best"])
            cd = cands[int(q)]
            lay["angs"][cc] = cd["angs"]
            lay["family"][cc] = cd["family"]
            lay["pmap"] = cd["pmap"]
            lay["nf"] = cd["nf"]
            consider(lay)
    if nc > 1:
        c1, c2_ = corder[0], corder[1]
        o1 = np.argsort(rank_r[c1], kind="stable")
        o2 = np.argsort(rank_r[c2_], kind="stable")
        for q1 in o1[:min(topk, len(o1))]:
            for q2 in o2[:min(topk, len(o2))]:
                a1, a2 = cands[int(q1)], cands[int(q2)]
                if a1["nf"] != a2["nf"]:
                    continue
                lay = copy_lay(st["best"])
                lay["angs"][c1], lay["family"][c1] = a1["angs"], a1["family"]
                lay["angs"][c2_], lay["family"][c2_] = a2["angs"], a2["family"]
                lay["pmap"], lay["nf"] = a1["pmap"], a1["nf"]
                consider(lay)
    say("refinement done; best rms %.3f nm, worst-mode %.3f nm\n" % (st["rb"] * 1e9, st["wb"] * 1e9))
    if not math.isfinite(st["rb"]):
        import warnings
        warnings.warn(f"macos:design:met_layout_opt:infeasible no candidate layout satisfies min_sep={min_sep:g} -- the "
                      f"returned 'best' is the (infeasible) baseline; widen the pattern grids or relax min_sep")

    # ---- benchmark layouts (:402-444)
    exlist = list(extra_layouts)
    if corner_pairs:
        exlist.append(corner_layout(c["P2"], c["ref_ang"], classes, min_sep))
    xres = []
    for eq in exlist:
        lay = copy_lay(st["best"])                              # inherit the solved aft block etc.
        lay["angs"] = [np.asarray(a, float) for a in eq["angs"]]
        lay["family"] = ["manual"] * nc
        lay["nf"] = max(nf_grid)
        if eq.get("nf"):
            lay["nf"] = eq["nf"]
        pms = pm6
        if lay["nf"] != 6:
            pms = np.mod(pm6 - 1, lay["nf"]) + 1
        if eq.get("pmap") is not None and np.size(eq["pmap"]):
            pms = np.atleast_2d(eq["pmap"])
        _, _, srcq = place(lay, c)
        msq = minsep(srcq)
        bq, wq, layq, Pq = math.inf, math.inf, lay, None
        for pmq in pms:
            lay = copy_lay(lay)
            lay["pmap"] = np.asarray(pmq)
            for rf in rfid_grid:
                for fc in fclk_fine:
                    lay["rfid"], lay["fclock"] = float(rf), float(fc)
                    r1, P1 = metric(lay, c, True)               # gate bypassed
                    if r1 < bq:
                        bq, Pq, layq = r1, P1, copy_lay(lay)
        wq = worst_mode(Pq, c) if Pq is not None else math.inf
        feas = bool(msq >= min_sep)
        xres.append(dict(name=str(eq["name"]), rms=bq, worst=wq, minsep=msq, feasible=feas, lay=layq))
        say('extra "%s": rms %.3f nm, worst %.3f nm, min-sep %.4g (%s vs gate %g)\n'
            % (eq["name"], bq * 1e9, wq * 1e9, msq, "feasible" if feas else "INFEASIBLE", min_sep))
        if feas and bq < st["rb"]:
            st["best"], st["rb"], st["wb"] = layq, bq, wq
    best = st["best"]
    for cc in range(nc):
        say("  class %d (%s, %d members): angs [%s] deg\n" % (cc + 1, best["family"][cc], len(classes[cc]),
                                                              " ".join("%d" % _round(math.degrees(a)) for a in best["angs"][cc])))
    say("  pmap [%s], nf=%d, rfid=%.4g, fclock=%.0f deg\n" % (" ".join(str(x) for x in best["pmap"]), best["nf"],
                                                             best["rfid"], math.degrees(best["fclock"])))
    if has_aft:
        say("  aft ring: clock %.0f deg, pmap [%s]\n" % (math.degrees(best["aft_clock"]),
                                                        " ".join(str(x) for x in best["aft_pmap"])))
    _, LP, _ = place(best, c)
    _, LPb, _ = place(base, c)
    pmm = np.array([seg_pmap(best, c, s) for s in range(c["nseg"])])
    out = dict(best=best, launch_pts=LP, classes=classes, pmap_per_seg=pmm, sym_assign=sym_assign, dang=dang,
               class_of=class_of, src_aft=place_aft(best, c), r0=r0, w0m=w0m, rb=st["rb"], wb=st["wb"], bodies=bodies,
               unit_to_m=c["u2m"], n_layouts=len(cands), n_eval=st["n_eval"],
               feasible_frac=st["n_feas"] / max(1, st["n_eval"]), rfid_grid=rfid_grid, base=base, base_launch_pts=LPb,
               extras=xres, hub_frame=dict(pv=c["pv"], xh=c["xh"], yh=c["yh"]), rank=rank_r,
               preset=preset_of(best, classes, r_ap, seg, pattern_frame), ctx=c)
    for x in xres:
        _, x["launch_pts"], _ = place(x["lay"], c)
    return out
