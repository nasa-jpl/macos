"""Stage "compare": the Python counterpart of `app/mmacos/design/runners/run_compare.m`.

Every degree of freedom of the linear model is poked in the engine, one at a time, and the engine's response is
compared with the linear model's, for the wavefront w, the laser lengths l and the edge readings e.  Linear model
(run_compare.m:23-27):  w = dwdx x + dwdz z + dwdu u + w0,  m = [l; e] = dmdx x + dmdz z + m0.

The engine is put at exactly `model_size` through `engine_at` of `sensitivities.py` (the helper the other runners use),
as MATLAB's `macos.Session(model_size)` always initializes it; a run at another size restarts the session and the
caller's deck is gone.

Ported (names as MATLAB's; the line numbers are those of app/mmacos/design/runners/run_compare.m unless a file is named):
  * the x pokes (rigid body of the sensed bodies, 100 nrad / 100 nm, :329-353) and the z pokes (segment-local
    MonZernike figure modes, 100 nm, :355-396), the engine truth for w, l, e (:558-571), the `rel` measure and the null
    floor (:578-589), the per-channel summary (:480-503), the exports dwdu / u_bodies / u_cols (:523-537) and
    dmdz / dldz / dedz (:546-548), the report lines (:157-299, :480-530), and `dmet_dfig`
    (app/mmacos/src/+macos/+design/dmet_dfig.m) with `zern_seg_eval` (app/mmacos/src/+macos/+design/zern_seg_eval.m).
  * the grid-influence pokes (channel "grid", :398-474: per-segment influence maps added to the grid of the harvest's
    grid-augmented deck, the engine's response against the linear one), `dmet_dfig`'s grid branch (dmet_dfig.m:163-197
    `grid_eval_`: the maps sampled at the mount points, bilinear inside the basis mask, nearest in-mask pixel outside) and the
    exports dldg / dedg / dmdgrid (:549-551).  The library lists an open engine question for this channel (:509-522, the
    engine's grid response is not proportional at sub-micron amplitudes): the report carries the same NOTE.  The influence
    basis is the harvest's own (`sgb`, stored with the Python harvest, `og_sgb_*` in the MATLAB record); a rebuild (the
    MATLAB fallback :413-422 with a warning) is not ported: a jac without `sgb` raises.
NOT ported:
  * the movie, the frames and the graphics (:601-633, draw_side_ :695-717 and bar_lim_ :690-693), the `visible`, `dwell`
    and `gif` options; the stamp checks of `reset_xp` (:195-215).  (`piston` is ported; `pm_ref_elt` is not, `ngridpts` is.)
The exit-pupil step (`exit_pupil.py`, MATLAB's `harvest_exit_pupil.m`) is taken after the load of the poked deck (:259) and of
the grid deck (:435), with the report's "exit pupil" lines (:310-313, :454-457) and the result fields `exit_pupil`,
`baseline_vs_harvest_nm`, `exit_pupil_grid`, `baseline_vs_harvest_grid_nm` (:540-543).
Added to MATLAB's: the option `z_pokes` (a list of figure-channel names to poke, for tests; the exports dmdz, dldz, dedz
are always made for every figure channel of the jac), and the input forms of jac and met (see `load_jac_compare`,
`load_met_compare`): the Python sensitivity file / the MATLAB record for jac, the Python `<name>_met.npz`, the dict that
`run_met` returns, or the MATLAB record for met.

Units: the exports are SI metres of OPD per (rad | metre) for dwdu (run_compare.m:526-528), SI metres per BaseUnit of
coefficient for dldz/dedz/dmdz (dmet_dfig 'unit_to_m' = cbm).  u_cols is 1-BASED, as MATLAB's.
Differences from MATLAB to know: the segment struct is rebuilt from the segmented deck (seg_from_rx), the MATLAB met .mat
carries it; the engine truth is read with the binding's `opd`, `opd_mask`, `met`."""
import os

import numpy as np

from ..mlmath import power as _pw          # MATLAB's `x.^n`: the exactly rounded whole power
from . import met as pmet
from . import met_layout as ml
from .. import session
from .exit_pupil import harvest_exit_pupil, xp_text
from .sensitivities import engine_at

DOFN = ("Rx", "Ry", "Rz", "Tx", "Ty", "Tz")
EPS = float(np.finfo(float).eps)


# ============================================================================================ small helpers
def rms_(x):
    """run_compare.m:658-660 rms_: sqrt(mean(x(:).^2))."""
    x = np.asarray(x, float).ravel()
    xx = x * x
    return float(np.sqrt(np.mean(xx)))


def rel_txt_(v):
    """run_compare.m:680-682 rel_txt_: 'null' for NaN, else '%.2e'."""
    return "null" if np.isnan(v) else "%.2e" % v


def _nanmax(vals):
    """MATLAB max([..]) of a vector: NaN ignored; NaN when empty or all NaN."""
    a = np.asarray(list(vals), float)
    a = a[~np.isnan(a)]
    return float(a.max()) if a.size else float("nan")


def rodrigues(w):
    """run_compare.m:757-763 rodrigues_: R = I + sin(t) K + (1 - cos(t)) K^2, t = |w|, K = skew(w / t); I for t < 1e-300."""
    w = np.asarray(w, float).reshape(3)
    t = float(np.linalg.norm(w))
    if t < 1e-300:
        return np.eye(3)
    k = w / t
    K = np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]])
    return np.eye(3) + np.sin(t) * K + (1.0 - np.cos(t)) * (K @ K)


def e_truth(es, seg, cbm, s, th, dl):
    """run_compare.m:736-755 e_truth_ (all of it).  Finite-rotation edge-sensor readings for a poke of segment `s`
    (1-based).  The sensor axis (recovered from the row's translation block, the measurement model itself) and the arm
    from the segment reference point to the Hx SensorPos are exact; the rotation uses the full Rodrigues matrix, so
    truth-vs-dedx differences are the genuine linearization error.  th, dl: rotation (rad) and translation (SI m) in the
    segment triad; de in SI.

        de(q) = (a' * ((R - I) * rho + dlw)) * cbm,   a = Ts * (signed axis block of row q),
        rho = sensor_pos(:, q) - rpt,  R = rodrigues(Ts * th),  dlw = Ts * dl / cbm."""
    de = np.zeros(es["nmeas"])
    f = seg["frames"][s - 1]
    Ts = np.column_stack([f["xhat"], f["yhat"], f["zhat"]])
    thw = Ts @ np.asarray(th, float).reshape(3)
    R = rodrigues(thw)
    dlw = Ts @ np.asarray(dl, float).reshape(3) / cbm
    for q in np.nonzero(np.any(np.asarray(es["meas_to_seg"]) == s, axis=0))[0]:
        blk = es["dedx"][q, (s - 1) * 6 + 3:(s - 1) * 6 + 6]
        a = Ts @ blk
        rho = np.asarray(es["sensor_pos"])[:, q] - np.asarray(f["rpt"], float)
        de[q] = (a @ ((R - np.eye(3)) @ rho + dlw)) * cbm
    return de


def poke_metrics(dW_t, dW_l, dl_t, dl_l, de_t, de_l, w_floor, rm_piston):
    """run_compare.m:569-589 (the body of do_poke_ that makes the numbers; the graphics are not ported).
    dW_t, dW_l: engine and linear wavefront change on one canvas (NaN where undefined); dl_*, de_*: vectors.
    Common pixels cm = isfinite(both); with `rm_piston` the mean over cm is removed from both (:573-576).
        w_rms_t = rms(wt),            w_rel = rms(wt - wl) / max(rms(wt), eps)
        l_max_t = max|dl_t|,          l_rel = max|dl_t - dl_l| / max(max|dl_t|, eps)
        e_max_t = max|de_t|,          e_rel = max|de_t - de_l| / max(max|de_t|, eps)
    null floor (:587-589): w_rel = NaN if w_rms_t < w_floor; l_rel = NaN if l_max_t < w_floor; e_rel = NaN if e_max_t == 0.
    Returns a dict (keys w_rms_t w_rel l_max_t l_rel e_max_t e_rel l_max_m e_max_m)."""
    dW_t = np.array(dW_t, float, copy=True)
    dW_l = np.array(dW_l, float, copy=True)
    cm = np.isfinite(dW_t) & np.isfinite(dW_l)
    if rm_piston and cm.any():
        dW_t[cm] = dW_t[cm] - dW_t[cm].mean()
        dW_l[cm] = dW_l[cm] - dW_l[cm].mean()
    wt, wl = dW_t[cm], dW_l[cm]
    dl_t, dl_l = np.asarray(dl_t, float), np.asarray(dl_l, float)
    de_t, de_l = np.asarray(de_t, float), np.asarray(de_l, float)

    def amax(v):
        return float(np.max(np.abs(v))) if v.size else 0.0

    r = dict(w_rms_t=rms_(wt) if wt.size else float("nan"),
             w_rel=rms_(wt - wl) / max(rms_(wt), EPS) if wt.size else float("nan"),
             l_max_t=amax(dl_t), l_rel=amax(dl_t - dl_l) / max(amax(dl_t), EPS),
             e_max_t=amax(de_t), e_rel=amax(de_t - de_l) / max(amax(de_t), EPS),
             l_max_m=amax(dl_l), e_max_m=amax(de_l))
    if r["w_rms_t"] < w_floor:
        r["w_rel"] = float("nan")
    if r["l_max_t"] < w_floor:
        r["l_rel"] = float("nan")
    if r["e_max_t"] == 0:
        r["e_rel"] = float("nan")
    return r


def col2map(col, ii, jj, shape):
    """run_compare.m:684-688 col2map_: scatter an m2v-ordered column onto its 2-D canvas (NaN elsewhere); ii, jj 1-based."""
    M = np.full(shape, np.nan)
    M[np.asarray(ii, int) - 1, np.asarray(jj, int) - 1] = col
    return M


def body_name(k, nseg, bodies):
    """run_compare.m:719-727 body_name_ (k 1-based)."""
    if k <= nseg:
        return "Seg %d" % k
    if k == nseg + 1:
        return "hub e%d" % bodies[k - 1]
    return "aft e%d" % bodies[k - 1]


def seg_name(elt, seg):
    """run_compare.m:729-734 seg_name_."""
    if elt in seg["seg_elts"]:
        return "Seg %d" % (list(seg["seg_elts"]).index(elt) + 1)
    return "elt %d" % elt


# ============================================================================================ dmet_dfig (figure sensing)
def zern_seg_eval(frame, mode, P):
    """app/mmacos/src/+macos/+design/zern_seg_eval.m:29-47 (all of it).  Engine-exact segment MonZernike mode value at the 3 x n world
    points P on the segment whose face frame is `frame` (rpt, xhat, yhat, lmon): local x = xhat.(p - rpt)/lMon,
    y = yhat.(p - rpt)/lMon, then the UN-normalized ANSI Zernike (NORM_RMS applies only to the Norm* types):

        jj = mode - 1;  n = ceil((-3 + sqrt(9 + 8 jj)) / 2);  m = 2 jj - n (n + 2);
        R = sum_{s=0}^{(n-|m|)/2} (-1)^s (n-s)! / (s! ((n+|m|)/2 - s)! ((n-|m|)/2 - s)!) rho^(n-2s)
        z = R cos(m th) for m >= 0, R sin(|m| th) for m < 0.

    Returns the mode value at each of the n points, shape (n,)."""
    from math import factorial
    P = np.asarray(P, float).reshape(3, -1)
    d = P - np.asarray(frame["rpt"], float).reshape(3, 1)
    u = (np.asarray(frame["xhat"], float) @ d) / frame["lmon"]
    v = (np.asarray(frame["yhat"], float) @ d) / frame["lmon"]
    rho = np.hypot(u, v)
    th = np.arctan2(v, u)
    jj = int(mode) - 1
    n = int(np.ceil((-3 + np.sqrt(9 + 8 * jj)) / 2))
    m = 2 * jj - n * (n + 2)
    am = abs(m)
    R = np.zeros_like(rho)
    for s in range((n - am) // 2 + 1):
        c = (-1) ** s * factorial(n - s) / (factorial(s) * factorial((n + am) // 2 - s) * factorial((n - am) // 2 - s))
        R = R + c * _pw(rho, n - 2 * s)
    ang = np.cos(m * th) if m >= 0 else np.sin(am * th)
    return R * ang


def grid_eval(sgb):
    """app/mmacos/src/+macos/+design/dmet_dfig.m:163-197 grid_eval_: G(elt, k, P) samples influence map k (1-based) of segment element elt
    at the 3 x n world points P: with i = (xData . (P - pMon)) / gdx + (N+1)/2 and j likewise with yData, BILINEAR when the
    2 x 2 pixel neighbourhood (floor(i), floor(j)) is inside the basis mask, else the value of the NEAREST in-mask pixel
    (first in column-major order on a tie, as MATLAB's min over find(mask))."""
    N, gdx = int(sgb["N"]), float(sgb["gdx"])
    c0 = (N + 1) / 2
    segs = {int(sg["iElt"]): sg for sg in sgb["seg"]}

    def sample(elt, k, P):
        if int(elt) not in segs:
            raise ValueError("dmet_dfig: no grid basis for elt %d" % elt)
        sg = segs[int(elt)]
        B = np.asarray(sg["B"], float)[:, :, int(k) - 1]
        msk = np.asarray(sg["mask"], bool)
        P = np.asarray(P, float).reshape(3, -1)
        d = P - np.asarray(sg["pMon"], float).reshape(3, 1)
        u = np.asarray(sg["xData"], float) @ d
        v = np.asarray(sg["yData"], float) @ d
        i = u / gdx + c0
        j = v / gdx + c0
        mj, mi = np.nonzero(msk.T)                          # find(msk), column-major order
        mi, mj = mi + 1, mj + 1
        z = np.zeros(P.shape[1])
        for q in range(z.size):
            i0, j0 = int(np.floor(i[q])), int(np.floor(j[q]))
            if i0 >= 1 and j0 >= 1 and i0 < N and j0 < N and msk[i0 - 1:i0 + 1, j0 - 1:j0 + 1].all():
                fi, fj = i[q] - i0, j[q] - j0
                z[q] = (B[i0 - 1, j0 - 1] * (1 - fi) * (1 - fj) + B[i0, j0 - 1] * fi * (1 - fj)
                        + B[i0 - 1, j0] * (1 - fi) * fj + B[i0, j0] * fi * fj)
            else:
                di, dj = mi - i[q], mj - j[q]
                q0 = int(np.argmin(di * di + dj * dj))
                z[q] = B[mi[q0] - 1, mj[q0] - 1]
        return z
    return sample


def dmet_dfig(seg, es, gm, z_names=(), unit_to_m=1.0, g_names=(), sgb=None):
    """app/mmacos/src/+macos/+design/dmet_dfig.m:78-136 and :138-159 (the z branch) with `grid_eval` (the grid branch: g_names 'Elt <e> Grid<k>'
    and the influence basis sgb give dldg, dedg, dmdgrid).  Figure-state measurement
    Jacobians of the laser gauges l and the edge sensors e to the segment MonZernike modes.
    A figure DOF moves a point MOUNTED on the surface at world position p by n_hat f(p) (mode shape along the face normal):
      * an edge-sensor row reads (a . n_hat) f(p_q) at its Hx SensorPos (the piston axis in full; gap / shear vanish);
      * a gauge beam whose launcher rides segment s reads -u_hat . n_hat f(p_src) (u_hat = beam direction).
    seg: seg_from_rx dict (frames, seg_elts, nseg); es: edge_sensors dict (UNSCALED dedx, 6-dof); gm: met_geom dict
    (src_pts, tgt_pts, src_elt, n; None or n == 0 skips the l rows); z_names 'Elt <e> MonZern<j>' (column order).
    unit_to_m = cbm.  Returns dict dldz (nl x nz), dedz (ne x nz), dmdz = [dldz; dedz], dldg, dedg, dmdgrid (the same for
    the grid columns, zero columns when g_names is empty), z_names, g_names, src_seg (nl,) 1-based
    segment of each launcher, 0 = not on a segment.  Columns of non-segment elements are zero."""
    import re
    nseg = seg["nseg"]
    cbm = float(unit_to_m)
    if gm is None or gm.get("n", 0) == 0:
        nl = 0
        src_seg = np.zeros(0, int)
    else:
        nl = int(gm["n"])
        src_seg = np.zeros(nl, int)
        for b in range(nl):                                   # dmet_dfig.m:87-91
            if int(gm["src_elt"][b]) in list(seg["seg_elts"]):
                src_seg[b] = list(seg["seg_elts"]).index(int(gm["src_elt"][b])) + 1
    if not np.any(np.asarray(es["axis"]) > 0):
        raise ValueError("dmet_dfig: legacy Hx (no MeasAxis/SensorPos) -- regenerate")
    if es["dof"] != 6:
        raise ValueError("dmet_dfig: 6-DOF Hx required (got %d)" % es["dof"])
    pre = []
    for s in range(1, nseg + 1):                              # dmet_dfig.m:103-121
        f = seg["frames"][s - 1]
        Ts = np.column_stack([f["xhat"], f["yhat"], f["zhat"]])
        rows = np.nonzero(np.any(np.asarray(es["meas_to_seg"]) == s, axis=0))[0]
        an = np.zeros(rows.size)
        for k, r in enumerate(rows):
            blk = es["dedx"][r, (s - 1) * 6 + 3:(s - 1) * 6 + 6]
            an[k] = (Ts @ blk) @ f["zhat"]                    # a . n_hat
        beams = np.nonzero(src_seg == s)[0]
        un = np.zeros(beams.size)
        for k, b in enumerate(beams):
            d = np.asarray(gm["tgt_pts"])[:, b] - np.asarray(gm["src_pts"])[:, b]
            un[k] = -(d / np.linalg.norm(d)) @ f["zhat"]      # -u_hat . n_hat
        pre.append(dict(rows=rows, an=an, spos=np.asarray(es["sensor_pos"])[:, rows], beams=beams, un=un,
                        bpos=np.asarray(gm["src_pts"])[:, beams] if nl else np.zeros((3, 0))))
    nz = len(z_names)
    dl = np.zeros((nl, nz))
    de = np.zeros((es["nmeas"], nz))
    for c, nm in enumerate(z_names):                          # cols_ dmet_dfig.m:138-159
        tok = re.match(r"^Elt (\d+) MonZern(\d+)$", str(nm))
        if not tok:
            raise ValueError("dmet_dfig: unexpected MonZern channel name '%s'" % nm)
        elt, j = int(tok.group(1)), int(tok.group(2))
        if elt not in list(seg["seg_elts"]):
            continue                                          # non-segment optic: zero
        s = list(seg["seg_elts"]).index(elt) + 1
        p = pre[s - 1]
        fr = seg["frames"][s - 1]
        if p["rows"].size:
            de[p["rows"], c] = p["an"] * zern_seg_eval(fr, j, p["spos"]) * cbm
        if p["beams"].size:
            dl[p["beams"], c] = p["un"] * zern_seg_eval(fr, j, p["bpos"]) * cbm
    dlg = np.zeros((nl, len(g_names)))
    deg = np.zeros((es["nmeas"], len(g_names)))
    if len(g_names):
        if sgb is None:
            raise ValueError("dmet_dfig: g_names needs the influence basis sgb")
        G = grid_eval(sgb)
        for c, nm in enumerate(g_names):
            tok = re.match(r"^Elt (\d+) Grid(\d+)$", str(nm))
            if not tok:
                raise ValueError("dmet_dfig: unexpected Grid channel name '%s'" % nm)
            elt, k = int(tok.group(1)), int(tok.group(2))
            if elt not in list(seg["seg_elts"]):
                continue
            p = pre[list(seg["seg_elts"]).index(elt)]
            if p["rows"].size:
                deg[p["rows"], c] = p["an"] * G(elt, k, p["spos"]) * cbm
            if p["beams"].size:
                dlg[p["beams"], c] = p["un"] * G(elt, k, p["bpos"]) * cbm
    return dict(dldz=dl, dedz=de, dmdz=np.vstack([dl, de]), dldg=dlg, dedg=deg, dmdgrid=np.vstack([dlg, deg]),
                z_names=list(z_names), g_names=list(g_names), src_seg=src_seg)


# ============================================================================================ inputs
def _names(x):
    return [str(v) for v in np.atleast_1d(x).ravel()]


def _stamp(v, kind):
    """A harvest stamp as a Python value, by what the stamp IS (a MATLAB file stores a logical as a number and every number
    as a double array; a Python harvest file stores JSON): None when missing or empty.
      kind "flag"  (`reset_xp`)              True | False, or the string 'no-effect' (or any string stamp);
      kind "text"  (`reset_xp_method`, `fex_axis`)  a string;
      kind "elt"   (`stop_elt`)              an element number, an int;
      kind "pos"   (`stop_obj_pos`)          a list of floats."""
    if v is None:
        return None
    a = np.asarray(v)
    if a.size == 0:
        return None
    if a.dtype.kind in "US" or isinstance(v, str):
        return (str(a.ravel()[0]) if a.ndim else str(v)) or None
    if kind == "flag":
        return bool(a.ravel()[0])
    if kind == "elt":
        return int(a.ravel()[0])
    if kind == "pos":
        return [float(x) for x in a.ravel()]
    raise ValueError("stamp %r of kind %r is not a string" % (v, kind))


def _chan_sens(J, names, i, j, rf, ft, fnames, trans_output, piston, opd_ref, cn_extra=None, **stamps):
    """A channel dictionary.  `stamps`: reset_xp, reset_xp_method, fex_axis, stop_elt, stop_obj_pos (the harvest's, read by
    `harvest_exit_pupil`), w0 (the stacked nominal wavefront, BaseUnits) and w_nom, mask (the center field's nominal map and
    pupil mask on its canvas, when the record holds them)."""
    return dict(J=np.asarray(J, float), names=list(names), i=np.asarray(i).astype(np.int64).ravel(),
                j=np.asarray(j).astype(np.int64).ravel(), row_field=np.asarray(rf).astype(np.int64).ravel(),
                field_table=np.atleast_2d(np.asarray(ft, float)), field_names=list(fnames),
                trans_output=trans_output, piston=piston, opd_ref=opd_ref, **stamps)


def load_jac_compare(jac):
    """jac -> {'x': channel dict, 'z': channel dict or None, 'grid': channel dict or None}.  The grid dict also holds sgb (the
    harvest's influence basis), grid_rx (the grid-augmented deck) and delta.  A channel dict: J (stacked rows x columns), names, i, j (1-based
    canvas indices of each stacked row), row_field (0-based field of each row), field_table [dx dy tile_row tile_col],
    field_names, trans_output ('base' = translation columns per BaseUnit, 'si' per metre), piston ('kept' | 'removed'),
    opd_ref.  Accepts: a path to <name>_sens.npz of `run_sensitivities` (or its loaded dict), or a path to the MATLAB
    record tests/design/ref/chain/s4_ref.mat (flattened ox_*, oz_*, og_* variables, chain_ref_export.m), or a dict
    {'x': ..., 'z': ...} already in the channel form."""
    if isinstance(jac, dict) and "x" in jac:
        return jac
    if isinstance(jac, (str, os.PathLike)):
        p = str(jac)
        if not p.endswith(".npz"):
            return _load_ref_jac(p)
        from .sensitivities import load_npz
        jac = load_npz(p)
    if "dwdx_J" not in jac:
        raise ValueError("jac holds no dwdx_J (run_sensitivities with channels including 'dwdx')")
    meta = jac.get("meta", {})
    out = {}
    for tag, c in (("x", "dwdx"), ("z", "dwdz"), ("grid", "dwdgrid")):
        if c + "_J" not in jac:
            out[tag] = None
            continue
        out[tag] = _chan_sens(jac[c + "_J"], _names(jac[c + "_names"]), jac[c + "_i"], jac[c + "_j"],
                              jac[c + "_row_field"], jac[c + "_field_table"], _names(jac[c + "_field_names"]),
                              "base", str(meta.get("piston", "keep")).replace("keep", "kept"),
                              str(meta.get("opd_ref", "chief")), w0=jac.get(c + "_w0"),
                              reset_xp=_stamp(meta.get("reset_xp"), "flag"), reset_xp_method=_stamp(meta.get("reset_xp_method"), "text"),
                              fex_axis=_stamp(meta.get("fex_axis"), "text"), stop_elt=_stamp(meta.get("stop_elt"), "elt"),
                              stop_obj_pos=_stamp(meta.get("stop_obj_pos"), "pos"))
    if out["grid"] is not None:
        from . import grid as _grid
        out["grid"].update(sgb=_grid.sgb_from_arrays(jac), grid_rx=str(meta.get("grid_deck", "") or ""),
                           delta=float(meta.get("delta_g", float("nan"))))
    return out


def _load_ref_jac(path):
    """The MATLAB record of the harvest, tests/design/ref/chain/s4_ref.mat, flattened by chain_ref_export.m: per channel prefix
    ox (rigid), oz (MonZern) the variables <p>_dwdxall / <p>_dwdzall, <p>_channel_names, <p>_indxall_i / _j,
    <p>_field_table, <p>_field_names, <p>_trans_output, <p>_opd_piston, <p>_opd_ref.  The row field is the tile of (i, j)
    on the canvas (app/mmacos/src/+macos/piston.m:93-109), N = rows of <p>_per_field_w_nom_2d_1."""
    import scipy.io
    M = scipy.io.loadmat(path, squeeze_me=True)
    out = {}
    for tag, p, jn in (("x", "ox", "dwdxall"), ("z", "oz", "dwdzall"), ("grid", "og", "dwdgall")):
        if f"{p}_{jn}" not in M:
            out[tag] = None
            continue
        ft = np.atleast_2d(np.asarray(M[f"{p}_field_table"], float))
        i = np.asarray(M[f"{p}_indxall_i"], float).ravel()
        j = np.asarray(M[f"{p}_indxall_j"], float).ravel()
        N = np.asarray(M[f"{p}_per_field_w_nom_2d_1"]).shape[0]
        tr, tc = np.floor((i - 1) / N), np.floor((j - 1) / N)
        rf = np.full(i.size, -1)
        for f in range(ft.shape[0]):
            rf[(tr == ft[f, 2]) & (tc == ft[f, 3])] = f
        if np.any(rf < 0):
            raise ValueError("the rows of %s_%s cannot be assigned to their fields" % (p, jn))
        out[tag] = _chan_sens(M[f"{p}_{jn}"], _names(M[f"{p}_channel_names"]), i, j, rf, ft,
                              _names(M[f"{p}_field_names"]),
                              str(M[f"{p}_trans_output"]) if f"{p}_trans_output" in M else "si",
                              str(M[f"{p}_opd_piston"]) if f"{p}_opd_piston" in M else "kept",
                              str(M[f"{p}_opd_ref"]) if f"{p}_opd_ref" in M else "",
                              reset_xp=_stamp(M.get(f"{p}_reset_xp"), "flag"), reset_xp_method=_stamp(M.get(f"{p}_reset_xp_method"), "text"),
                              fex_axis=_stamp(M.get(f"{p}_fex_axis"), "text"), stop_elt=_stamp(M.get(f"{p}_stop_elt"), "elt"),
                              stop_obj_pos=_stamp(M.get(f"{p}_stop_obj_pos"), "pos"),
                              w_nom=_center_map(M, p, _names(M[f"{p}_field_names"]), "w_nom_2d"),
                              mask=_center_map(M, p, _names(M[f"{p}_field_names"]), "mask_2d"))
        if tag == "grid":
            from . import grid as _grid
            out[tag].update(sgb=_grid.sgb_from_ref(path), grid_rx=str(M.get("og_rx_path", "")),
                            delta=float(M.get("og_delta", float("nan"))))
    if out["x"] is None:
        raise ValueError("no dw_dx_multi rigid-body output in %s" % path)
    return out


def _center_map(M, p, fnames, what):
    """The center field's `per_field_<what>` of the record (the cell of the field named `C`), or None."""
    if "C" not in fnames:
        return None
    k = f"{p}_per_field_{what}_{list(fnames).index('C') + 1}"
    return np.asarray(M[k]) if k in M else None


def load_met_compare(met, metopt_in=None):
    """met -> dict dedx, dldx, dldx_opt, bodies (list of element numbers), met_in, metopt_in (str or '').
    Accepts the dict `run_met` returns, a path to its `<name>_met.npz` (the as-built truss deck is
    `<name>_met.in` beside it; the optimized one is NOT recorded in the file: pass `metopt_in`), or the MATLAB reference
    the MATLAB record s5_ref.mat (met_in / metopt_in are the paths MATLAB wrote there; run_compare.m:790-800 reads its fields)."""
    if isinstance(met, (str, os.PathLike)):
        p = str(met)
        if p.endswith(".npz"):
            z = np.load(p, allow_pickle=True)
            M = {k: z[k] for k in z.files}
            stem = os.path.basename(p)[:-4]
            M["met_in"] = os.path.join(os.path.dirname(os.path.abspath(p)), stem + ".in")
            M["metopt_in"] = ""
        else:
            import scipy.io
            M = scipy.io.loadmat(p, squeeze_me=True)
            M = {k: v for k, v in M.items() if not k.startswith("__")}
    else:
        M = dict(met)
    for f in ("dedx", "dldx", "bodies", "met_in"):
        if f not in M:
            raise ValueError("run_compare: met struct lacks %s" % f)
    mo = metopt_in if metopt_in else str(M.get("metopt_in", "") or "")
    dopt = M.get("dldx_opt")
    return dict(dedx=np.asarray(M["dedx"], float), dldx=np.asarray(M["dldx"], float),
                dldx_opt=None if dopt is None else np.asarray(dopt, float),
                bodies=[int(b) for b in np.atleast_1d(M["bodies"])], met_in=str(M["met_in"]), metopt_in=str(mo))


def center_block(ch, N, piston_remove):
    """The center field's rows of a stacked Jacobian: (B, ii, jj), ii/jj the 1-BASED indices on one field's N x N canvas
    (the tile offset removed), B (rows x cols) with the piston removed when asked and not already removed
    (macos.piston, app/mmacos/src/+macos/piston.m:76-85 remove_rows_: each column loses its mean over the finite rows).  Counterpart of
    run_compare.m:216-221 (icf, per_field_dwdx{icf}, m2v(W0j))."""
    if "C" not in ch["field_names"]:
        raise ValueError("run_compare: jac has no center field 'C'")
    icf = ch["field_names"].index("C")
    tr, tc = int(ch["field_table"][icf, 2]), int(ch["field_table"][icf, 3])
    sel = ch["row_field"] == icf
    ii = ch["i"][sel] - tr * N
    jj = ch["j"][sel] - tc * N
    if ii.min() < 1 or ii.max() > N or jj.min() < 1 or jj.max() > N:
        raise ValueError("run_compare: the center field's rows fall outside a %d x %d canvas" % (N, N))
    B = ch["J"][sel]
    if piston_remove and ch["piston"] != "removed":
        B = pmet.ml.piston_removed(B, np.ones(B.shape[0], int))
    return B, ii, jj


def _center_map_of(ch, ii, jj, shape):
    """The center field's nominal map on its canvas (run_compare.m:221 `W0j`): the record's `per_field_w_nom_2d` of the field
    `C`, or, for a Python harvest, the stacked nominal wavefront `w0` of the center field's rows scattered onto the canvas
    (zero where no ray).  BaseUnits."""
    if ch.get("w_nom") is not None:
        return np.asarray(ch["w_nom"], float)
    w0 = ch.get("w0")
    if w0 is None:
        return np.zeros(shape)
    sel = ch["row_field"] == ch["field_names"].index("C")
    M = np.zeros(shape)
    M[ii - 1, jj - 1] = np.asarray(w0, float).ravel()[sel]
    return M


def _center_mask(ch, Bfull, ii, jj, shape):
    """The harvest's pupil mask of the center field (run_compare.m:304-307): the record's `per_field_mask_2d`, else the
    pixels where the nominal map is not zero."""
    if ch.get("mask") is not None:
        return np.asarray(ch["mask"], bool)
    return _center_map_of(ch, ii, jj, shape) != 0


def base_diff(Wb, W0, mk, cbm):
    """run_compare.m:662-669 base_diff_: [rms, PV] in nm of the engine's baseline map less the harvest's nominal map over the
    rays both hold (`mk`), mean removed; NaN where they share none."""
    if not mk.any():
        return np.array([np.nan, np.nan])
    d = (Wb[mk] - W0[mk]) * cbm
    d = d - d.mean()
    return np.array([np.sqrt(np.mean(d * d)), d.max() - d.min()]) * 1e9


def dwdx_cols(ch, bodies, cbm):
    """run_compare.m:765-788 dwdx_cols_ with the per-metre convention of macos.dwdx_trans_per_metre: the sensed bodies' 6
    columns in [rot|trans] order from the stacked harvest (translation columns divided by cbm when per BaseUnit).
    A body with no channels gets ZERO columns and is listed in `nochan`.  Returns (index into the harvest, -1 = none; per
    body 6, flat), nochan."""
    cn = ch["names"]
    colmap = -np.ones(6 * len(bodies), int)
    nochan = []
    for b, e in enumerate(bodies):
        for d in range(6):
            lab = "Elt %d %s" % (e, DOFN[d])
            if lab not in cn:
                nochan.append(int(e))
                break
            colmap[b * 6 + d] = cn.index(lab)
    return colmap, sorted(set(nochan))


def check_control(bodies, control, nochan):
    """run_compare.m:523-524: `assert(~any(ismember(bodies(control), nochan)))`: the control bodies (1-based indices into
    `bodies`) are looked up in `bodies` first, and it is the ELEMENT numbers that are held against `nochan`, the elements
    without dwdx channels."""
    if any(bodies[c - 1] in nochan for c in control):
        raise ValueError("run_compare: a control body has no dwdx channels -- not actuatable")


def _cols(Jm, colmap, ch, cbm):
    """Columns of a (rows x harvest columns) matrix for `colmap` (-1 -> zero column), translation columns per metre."""
    out = np.zeros((Jm.shape[0], colmap.size))
    for q, c in enumerate(colmap):
        if c < 0:
            continue
        col = Jm[:, c]
        if q % 6 >= 3 and ch["trans_output"] == "base":
            col = col / cbm
        out[:, q] = col
    return out


# ============================================================================================ the runner
def run_compare(seg_in, hx, jac, met, out_dir, name, channels="auto", met_rx=None, metopt_in=None, poke_rot=1e-7,
                poke_trans=1e-7, poke_fig=1e-7, dofs=(1, 2, 3, 4, 5, 6), bodies=None, control=None, w_floor=1e-12,
                model_size=512, ngridpts=None, piston="remove", z_pokes=None, verbose=True, grid_rx=None):
    """Port of run_compare.m (see the module docstring for what is and is not ported).

    seg_in     the segmented deck (every segment block), hx its SegMirMaker Hx.m sidecar;
    jac        the Python sensitivity file (<name>_sens.npz), or the MATLAB record s4_ref.mat (`load_jac_compare`);
    met        the Python `<name>_met.npz`, the dict run_met returned, or the MATLAB record s5_ref.mat
               (`load_met_compare`); `metopt_in` names the optimized-truss deck when `met` is an npz;
    channels   "auto" (x, then z when the jac has dwdz, then grid when it has dwdgrid; run_compare.m:187-192), or a list
               from ["x", "z", "grid"];
    met_rx     the deck to poke for x / z (default: metopt_in when it exists, with dldx_opt, else met_in; :164-176);
    poke_rot / poke_trans / poke_fig  rad / m / BaseUnit of coefficient (:77-80, defaults 1e-7 = 100 nrad / 100 nm);
    dofs       x DOFs 1..6 = Rx Ry Rz Tx Ty Tz; bodies  1-based indices into the met bodies (default all); control  the
               control bodies of dwdu (default segments + hub, :249-250); w_floor  the null floor, m (:91-93, default 1e-12);
    piston     'remove' (default) | 'keep': both sides of every poke (:136-142, :181-184); z_pokes  names of the figure channels to
               poke (None = all; the exports are made for all of them).
    model_size the engine is put at exactly this size by `engine_at` (`sensitivities.py`: started at it, or restarted at it
               when the session runs at another size, the caller's deck then gone); MATLAB's default is 512.
               The grid pokes load the harvest's grid deck, which needs a model at least as large as that deck's grids;
    Writes <out_dir>/<name>_compare.npz, <name>_compare.mat (MATLAB v5, compressed = v7) and <name>_compare_report.txt.
    Returns a dict: table (list of per-poke dicts), worst, dwdu, u_bodies, u_cols (1-based), dldz, dedz, dmdz, report, ..."""
    ch_in = ["auto"] if (isinstance(channels, str) and channels == "auto") else list(channels)
    if isinstance(channels, str) and channels != "auto":
        ch_in = [channels]
    bad = [c for c in ch_in if c not in ("auto", "x", "z", "grid")]
    if bad:
        raise ValueError("run_compare: unknown channel(s) %s (x, z, grid)" % bad)
    if piston not in ("remove", "keep"):
        raise ValueError("piston must be 'remove' or 'keep'")
    for p, w in ((seg_in, "seg_in"), (hx, "hx")):
        if not os.path.isfile(p):
            raise FileNotFoundError("run_compare: %s %s not found" % (w, p))
    seg_in, hx = os.path.abspath(seg_in), os.path.abspath(hx)
    out_dir = os.path.abspath(out_dir)
    os.makedirs(out_dir, exist_ok=True)
    pth = lambda suf: os.path.join(out_dir, name + suf)                         # noqa: E731
    log = open(pth("_compare_report.txt"), "w")
    say = pmet._fmt_say(log, verbose)
    try:
        return _run(say, seg_in, hx, jac, met, out_dir, name, pth, ch_in, met_rx, metopt_in, poke_rot, poke_trans,
                    poke_fig, dofs, bodies, control, w_floor, model_size, ngridpts, piston, z_pokes, grid_rx)
    finally:
        log.close()


def _run(say, seg_in, hx, jac, met, out_dir, name, pth, ch_in, met_rx, metopt_in, poke_rot, poke_trans, poke_fig, dofs,
         bodies_sel, control, w_floor, model_size, ngridpts, piston, z_pokes, grid_rx=None):
    from .drivers import channels as chn
    rm_piston = piston == "remove"
    say("==== run_compare: %s ====\n" % seg_in)

    # ---------------------------------------------------------------- [0] ingest (:159-251)
    m = engine_at(model_size)
    M = load_met_compare(met, metopt_in)
    with pmet._in_dir(os.path.dirname(seg_in)):
        seg = pmet.seg_from_rx(m, seg_in, hx=hx)
    nseg = seg["nseg"]
    bodies = M["bodies"]
    nb = len(bodies)
    if bodies[:nseg] != list(seg["seg_elts"]):
        raise ValueError("run_compare: met bodies do not lead with the segment elements")
    dldx = M["dldx"]
    if met_rx:
        met_rx = str(met_rx)
    elif M["metopt_in"] and os.path.isfile(M["metopt_in"]):
        met_rx = M["metopt_in"]
        if M["dldx_opt"] is not None and M["dldx_opt"].size:
            dldx = M["dldx_opt"]
    else:
        met_rx = M["met_in"]
    if not os.path.isfile(met_rx):
        raise FileNotFoundError("run_compare: met Rx %s not found" % met_rx)
    nl = dldx.shape[0]
    J = load_jac_compare(jac)
    jx, jz, jg = J["x"], J["z"], J.get("grid")
    opd_ref = jx.get("opd_ref") or ""
    if not opd_ref:
        import warnings
        warnings.warn("run_compare: the jac records no OPD reference -- reading the engine at its default, 'chief'")
        opd_ref = "chief"
    for ch_ in (jz, jg):
        if ch_ is not None and ch_.get("opd_ref") and ch_["opd_ref"] != opd_ref:
            import warnings
            warnings.warn("run_compare: dwdx harvested at '%s' but dwdz at '%s' -- reading the engine at '%s'"
                          % (opd_ref, ch_["opd_ref"], opd_ref))
    if ch_in == ["auto"]:
        chansel = ["x"] + (["z"] if jz is not None else []) + (["grid"] if jg is not None else [])
    else:
        chansel = list(ch_in)
    if "z" in chansel and jz is None:
        raise ValueError("run_compare: jac has no dwdz output")
    if "grid" in chansel and jg is None:
        raise ValueError("run_compare: jac has no dwdgrid output")
    es = ml.edge_sensors(hx)
    if not np.any(es["axis"] > 0):
        raise ValueError("run_compare: legacy Hx (no MeasAxis/SensorPos) -- regenerate with the 2026-07-19 SegMirMaker")

    # ---------------------------------------------------------------- [1] engine baseline (:253-299)
    with pmet._in_dir(os.path.dirname(os.path.abspath(met_rx))):
        pmet._load(m, met_rx)
    with session.quiet():
        if m.opd_ref() != opd_ref:
            m.opd_ref(opd_ref)
        if ngridpts:
            m.src_sampling(int(ngridpts))
    xp_how = harvest_exit_pupil(m, jx, "run_compare", met_rx)       # and its sphere (run_compare.m:259)
    cbm = pmet.base_unit_to_metres(m)
    dedx = np.zeros((es["nmeas"], 6 * nb))
    dedx[:, :6 * nseg] = es["dedx"]
    for s in range(nseg):                                                       # :261-263
        dedx[:, s * 6:s * 6 + 3] *= cbm
    if M["dedx"].shape == dedx.shape and np.abs(dedx - M["dedx"]).max() > 1e-9 * np.abs(dedx).max():
        import warnings
        warnings.warn("run_compare:stale_dedx the met file's dedx does not match the Hx sidecar -- using the Hx")
        say("    WARNING: met .mat dedx is STALE vs the Hx sidecar (using the Hx)\n")
    wf_elt = int(m.num_elt()) - 1
    with session.quiet():
        m.trace_rays(wf_elt)
        Wb = np.array(m.opd(), float, copy=True)
        maskb = np.array(m.opd_mask(), bool, copy=True)
    N = Wb.shape[0]
    Bfull, ii, jj = center_block(jx, N, rm_piston)
    colmap, nochan = dwdx_cols(jx, bodies, cbm)
    # center-field dwdx block for the sensed bodies, [rot|trans] columns, per metre, then x cbm (:219-221, :272)
    Bc = _cols(Bfull, colmap, jx, cbm) * cbm
    nochan_all = nochan
    jmask = np.zeros(Wb.shape, bool)
    jmask[ii - 1, jj - 1] = True
    nover = int(np.count_nonzero(maskb & ~jmask) + np.count_nonzero(~maskb & jmask))
    l0b = pmet.met_l(m)
    if l0b.size != nl:
        raise ValueError("run_compare: engine declares %d met beams, dldx has %d rows" % (l0b.size, nl))
    say("[0] %d bodies (%d segments), channels [%s]; met Rx %s\n    jac: center field %d x %d x-cols; dedx %dx%d; "
        "dldx %dx%d\n" % (nb, nseg, " ".join(chansel), met_rx, Bc.shape[0], Bc.shape[1], dedx.shape[0], dedx.shape[1],
                          dldx.shape[0], dldx.shape[1]))
    if nochan:
        say("    NOTE: no dwdx channels for element(s) %s (Reference/FocalPlane-class body):\n    linear w = 0 for "
            "their pokes (engine response is null there too -- l/e still compared)\n" % " ".join(str(e) for e in nochan))
    say("    baseline: %d OPD pixels (jac mask mismatch %d px), %d met beams, %d edge rows\n"
        % (int(maskb.sum()), nover, l0b.size, es["nmeas"]))
    say("    OPD reference: %s (the harvest's), piston %s on both sides\n"
        % (opd_ref, "removed" if rm_piston else "kept"))
    bcm = maskb & _center_mask(jx, Bfull, ii, jj, Wb.shape)
    base_vs_harvest = base_diff(Wb, _center_map_of(jx, ii, jj, Wb.shape), bcm, cbm)          # nm (run_compare.m:309)
    xp_how_g, base_vs_harvest_g = "", np.array([np.nan, np.nan])      # the grid Rx, if poked (:310)
    say("    exit pupil: %s; engine baseline less the harvest's nominal map:\n    %.3g nm rms, %.3g nm PV (mean removed, %d rays)\n"
        % (xp_text(xp_how), base_vs_harvest[0], base_vs_harvest[1], int(bcm.sum())))
    if nover:
        say("    (the jac's pupil and the engine's differ at %d pixels)\n" % nover)

    bsel = list(range(1, nb + 1)) if bodies_sel is None else [int(b) for b in bodies_sel]
    control = list(range(1, min(nseg + 1, nb) + 1)) if control is None else [int(c) for c in control]
    T = []

    def do_poke(chan, lbl, body, dof, ch, poke, dW_l, dl_l, de_l, de_t):
        """run_compare.m:558-599 do_poke_ without the graphics: apply, trace, read, restore, metrics."""
        with session.quiet():
            ch.apply(poke)
            m.trace_rays(wf_elt)
            Wp = np.array(m.opd(), float, copy=True)
            maskp = np.array(m.opd_mask(), bool, copy=True)
            dl_t = (pmet.met_l(m) - l0b) if l0b.size else np.zeros_like(dl_l)
            ch.restore()
        dW_t = np.full(Wb.shape, np.nan)
        mk = maskb & maskp
        dW_t[mk] = (Wp[mk] - Wb[mk]) * cbm
        r = poke_metrics(dW_t, dW_l, dl_t, dl_l, de_t, de_l, w_floor, rm_piston)
        r.update(chan=chan, label=lbl, body=int(body), dof=int(dof), poke=float(poke))
        T.append(r)
        if chan == "x":
            say("    %-22s w %8.3g nm rms (rel %8s) | l %8.3g nm (rel %8s) | e %8.3g nm (rel %8s)\n"
                % (lbl, r["w_rms_t"] * 1e9, rel_txt_(r["w_rel"]), r["l_max_t"] * 1e9, rel_txt_(r["l_rel"]),
                   r["e_max_t"] * 1e9, rel_txt_(r["e_rel"])))
        else:
            say("    %-22s w %8.3g nm rms (rel %8s) | l mdl %8.3g nm | e_pist mdl %8.3g nm\n"
                % (lbl, r["w_rms_t"] * 1e9, rel_txt_(r["w_rel"]), r["l_max_m"] * 1e9, r["e_max_m"] * 1e9))

    # ---------------------------------------------------------------- [2] x pokes (:329-353)
    if "x" in chansel:
        say("\n[2] x: rigid-body pokes (%g nrad rot / %g nm trans), %d bodies x %d DOFs:\n"
            % (poke_rot * 1e9, poke_trans * 1e9, len(bsel), len(dofs)))
        for kb in bsel:
            for d in dofs:
                col = (kb - 1) * 6 + (d - 1)
                if d <= 3:
                    poke, utxt = poke_rot, "nrad"
                else:
                    poke, utxt = poke_trans, "nm"
                lbl = "%s %s %+g %s" % (body_name(kb, nseg, bodies), DOFN[d - 1], poke * 1e9, utxt)
                ch = chn.RigidBodyChannel(m, int(bodies[kb - 1]), d - 1)
                th, dl = np.zeros(3), np.zeros(3)
                if d <= 3:
                    th[d - 1] = poke
                else:
                    dl[d - 4] = poke
                de_t = e_truth(es, seg, cbm, kb, th, dl) if kb <= nseg else np.zeros(es["nmeas"])
                do_poke("x", lbl, bodies[kb - 1], d, ch, poke, col2map(Bc[:, col] * poke, ii, jj, Wb.shape),
                        dldx[:, col] * poke, dedx[:, col] * poke, de_t)

    # ---------------------------------------------------------------- z pokes (:355-396)
    with session.quiet():
        gmet = m.met_geom()
    dmz = None
    if "z" in chansel:
        Bz, iz, jz_ = center_block(jz, N, rm_piston)
        dmz = dmet_dfig(seg, es, gmet, z_names=jz["names"], unit_to_m=cbm)
        say("\n[2z] z: segment MonZernike pokes (%g nm figure), %d modes;\n     linear l/e = dmdz (dmet_dfig at the mount "
            "points) -- the\n     engine METcalc/Hx are RIGID, their bars read zero\n"
            % (poke_fig * 1e9, len(jz["names"])))
        import re
        for k, cname in enumerate(jz["names"]):
            tok = re.match(r"^Elt (\d+) MonZern(\d+)$", cname)
            if not tok:
                raise ValueError("run_compare: unexpected dwdz channel '%s' (monzern expected)" % cname)
            if z_pokes is not None and cname not in z_pokes:
                continue
            elt, mode = int(tok.group(1)), int(tok.group(2))
            lbl = "%s Z%d %+g nm" % (seg_name(elt, seg), mode, poke_fig * 1e9)   # run_compare.m:385-386 prints poke_fig*1e9, whatever the deck unit
            with session.quiet():
                ch = chn.MonZernChannel(m, elt, mode)
            # dwdz columns are OPD-BaseUnits per coef-BaseUnits (no cbm scale in the harvest): x cbm -> SI (:388-390)
            do_poke("z", lbl, elt, mode, ch, poke_fig, col2map(Bz[:, k] * poke_fig * cbm, iz, jz_, Wb.shape),
                    dmz["dldz"][:, k] * poke_fig, dmz["dedz"][:, k] * poke_fig, np.zeros(es["nmeas"]))

    # ---------------------------------------------------------------- grid pokes (:398-474)
    dmg = None
    if "grid" in chansel:
        from . import grid as pgrid
        grx = str(grid_rx) if grid_rx else jg["grid_rx"]
        if not grx or not os.path.isfile(grx):
            raise FileNotFoundError("run_compare: grid-augmented Rx '%s' not found (the jac's record; pass grid_rx)" % grx)
        grx = os.path.abspath(grx)
        sgb = jg.get("sgb")
        if not sgb or not sgb.get("seg"):
            raise ValueError("run_compare: the jac carries no influence basis sgb (a rebuild, run_compare.m:413-422, is not "
                             "ported): re-harvest with this package's run_sensitivities")
        say("\n[2g] grid: influence pokes (%g nm) on %s (harvest basis og.sgb):\n" % (poke_fig * 1e9, grx))
        dmg = dmet_dfig(seg, es, gmet, g_names=jg["names"], sgb=sgb, unit_to_m=cbm)
        say("     linear l/e = dmdgrid (dmet_dfig at the mount points; engine bars rigid-zero)\n")
        # reload before the baseline, as the dw_dgrid_multi harvest does (:428-432): the pokes of the previous sections
        # and any leftover state bias every grid FD
        m.messages(True)
        with pmet._in_dir(os.path.dirname(grx)):
            pmet._load(m, grx)
        if any("grid NOT loaded" in t for t in m.messages(True)):
            raise ValueError("run_compare: the grid of %s was NOT loaded: the engine model (%d) is too small for its grid "
                             "(needs mGridMat >= the deck's nGridMat; use model_size=512 as the harvest)" % (grx, model_size))
        with session.quiet():
            if m.opd_ref() != opd_ref:
                m.opd_ref(opd_ref)
            if ngridpts:
                m.src_sampling(int(ngridpts))
        xp_how_g = harvest_exit_pupil(m, jg, "run_compare", grx)      # the sphere again: a new load (run_compare.m:435)
        gch = pgrid.grid_channels(m, sgb)
        names_g = [c.name for c in gch]
        wf_elt = int(m.num_elt()) - 1
        with session.quiet():
            m.trace_rays(wf_elt)
            Wb = np.array(m.opd(), float, copy=True)
            maskb = np.array(m.opd_mask(), bool, copy=True)
        l0b = np.zeros(0)                                   # no met blocks on the grid Rx
        Bg, ig, jg_ = center_block(jg, Wb.shape[0], rm_piston)
        gcm = maskb & _center_mask(jg, Bg, ig, jg_, Wb.shape)
        base_vs_harvest_g = base_diff(Wb, _center_map_of(jg, ig, jg_, Wb.shape), gcm, cbm)
        say("     exit pupil: %s; engine baseline less the grid harvest's nominal map:\n     %.3g nm rms, %.3g nm PV (mean "
            "removed, %d rays)\n" % (xp_text(xp_how_g), base_vs_harvest_g[0], base_vs_harvest_g[1], int(gcm.sum())))
        for k, cname in enumerate(jg["names"]):
            if cname not in names_g:
                raise ValueError("run_compare: rebuilt grid basis lacks channel %s" % cname)
            gi = names_g.index(cname)
            import re
            tok = re.match(r"^Elt (\d+) Grid(\d+)$", cname)
            elt, gk = int(tok.group(1)), int(tok.group(2))
            lbl = "%s G%d %+g nm" % (seg_name(elt, seg), gk, poke_fig * 1e9)   # run_compare.m:467-468
            do_poke("grid", lbl, elt, gk, gch[gi], poke_fig, col2map(Bg[:, k] * poke_fig * cbm, ig, jg_, Wb.shape),
                    dmg["dldg"][:, k] * poke_fig, dmg["dedg"][:, k] * poke_fig, np.zeros(es["nmeas"]))

    # ---------------------------------------------------------------- [3] summary + dwdu (:479-530)
    say("\n[3] worst engine-vs-linear agreement per channel:\n")
    worst = {}
    for c in ("x", "z", "grid"):
        tc = [t for t in T if t["chan"] == c]
        if not tc:
            continue
        wv = _nanmax(t["w_rel"] for t in tc)
        iw = 0
        if not np.isnan(wv):
            iw = int(np.nanargmax([t["w_rel"] for t in tc]))
        lv, ev = _nanmax(t["l_rel"] for t in tc), _nanmax(t["e_rel"] for t in tc)
        say("    %-5s (%3d pokes): w %8s (%s), l %8s, e %8s\n"
            % (c, len(tc), rel_txt_(wv), tc[iw]["label"], rel_txt_(lv), rel_txt_(ev)))
        worst[c] = dict(w=wv, l=lv, e=ev)
    worst["w"] = _nanmax(t["w_rel"] for t in T)
    worst["l"] = _nanmax(t["l_rel"] for t in T)
    worst["e"] = _nanmax(t["e_rel"] for t in T)
    nnull = int(sum(np.isnan(t["w_rel"]) for t in T))
    if nnull > 0:
        say("    (%d poke(s) below the %g nm response floor -- no physical\n" % (nnull, w_floor * 1e9))
        say("     response, engine delta is FD noise; rel = null)\n")
    say("    (rel = engine-vs-linear residual over the engine response;\n"
        "     at these poke sizes this measures the linearization error.\n"
        "     z/grid l/e: the LINEAR side shows the dmdz/dmdgrid figure-\n"
        "     sensing model (mode shape at each mount point); the ENGINE\n"
        "     METcalc/Hx hold met and sensor points RIGID, so its bars\n"
        "     read zero -- a known engine-model gap, not a failure.)\n")
    if dmz is not None:
        say("    dmdz: |l| model up to %.4g nm, |e_piston| up to %.4g nm per %g nm figure\n"
            % (np.abs(dmz["dldz"]).max() * poke_fig * 1e9 if dmz["dldz"].size else 0.0,
               np.abs(dmz["dedz"]).max() * poke_fig * 1e9 if dmz["dedz"].size else 0.0, poke_fig * 1e9))
    if dmg is not None:
        say("    dmdgrid: |l| model up to %.4g nm, |e_piston| up to %.4g nm per %g nm figure\n"
            % (np.abs(dmg["dldg"]).max() * poke_fig * 1e9 if dmg["dldg"].size else 0.0,
               np.abs(dmg["dedg"]).max() * poke_fig * 1e9 if dmg["dedg"].size else 0.0, poke_fig * 1e9))
        say("    NOTE (grid w rel): the truth is a plain forward poke at %g nm;\n"
            "    the harvest Jacobian is central-FD at %g (BaseUnits).  The\n"
            "    engine's grid-surface response is NOT proportional across\n"
            "    sub-um amplitudes on metre-based prescriptions (central FD at\n"
            "    the harvest delta reproduces the Jacobian to ~2e-5; forward\n"
            "    100 nm deviates ~15-25%% on e2e, <5%% on the mm fixture) --\n"
            "    flagged for engine review (FreeForm grid intersection path,\n"
            "    2026-07-19).  x and z channels do not show this.\n" % (poke_fig * 1e9, jg["delta"]))
    check_control(bodies, control, nochan_all)
    ucols = np.sort(np.array([(c - 1) * 6 + d for c in control for d in range(1, 7)]))      # 1-based, :525
    Jx = jx["J"]
    if rm_piston and jx["piston"] != "removed":
        Jx = ml.piston_removed(Jx, jx["row_field"])
    dwdu = _cols(Jx, colmap[ucols - 1], jx, cbm) * cbm         # :528 (SI metres OPD per rad | metre)
    ubod = [bodies[c - 1] for c in control]
    say("    control u = bodies [%s] -> dwdu %d x %d (multi-field stack) for the simulator\n"
        % (" ".join(str(b) for b in ubod), dwdu.shape[0], dwdu.shape[1]))

    art = dict(table=T, report=pth("_compare_report.txt"), mat=pth("_compare.mat"), npz=pth("_compare.npz"),
               met_rx=met_rx, bodies=np.array(bodies), dofs=np.array(list(dofs)), channels=chansel,
               poke_rot=poke_rot, poke_trans=poke_trans, poke_fig=poke_fig, u_bodies=np.array(ubod), u_cols=ucols,
               worst=worst, dwdu=dwdu, cbm=cbm, nover=nover, exit_pupil=xp_how,
               baseline_vs_harvest_nm=base_vs_harvest, exit_pupil_grid=xp_how_g,
               baseline_vs_harvest_grid_nm=base_vs_harvest_g)
    if dmz is not None:
        art.update(dldz=dmz["dldz"], dedz=dmz["dedz"], dmdz=dmz["dmdz"])
    if dmg is not None:
        art.update(dldg=dmg["dldg"], dedg=dmg["dedg"], dmdgrid=dmg["dmdgrid"])
    _save(art, pth)
    say("\nartifacts: %s_compare.mat, %s_compare.npz, this report\n" % (name, name))
    say("next stage: run_simulator (single-step static estimator + controller over a time history).\n")
    return art


_TABLE = ("chan", "label", "body", "dof", "poke", "w_rms_t", "w_rel", "l_max_t", "l_rel", "e_max_t", "e_rel", "l_max_m",
          "e_max_m")


def _flat(art):
    """The arrays of the result as flat keys: the per-poke table as table_<field> (one entry per poke, MATLAB's `table`
    struct array fields), worst as worst_w / worst_x_w ..., the exports under MATLAB's names."""
    out = {}
    for k in ("dwdu", "u_bodies", "u_cols", "dldz", "dedz", "dmdz", "dldg", "dedg", "dmdgrid", "bodies", "dofs", "poke_rot", "poke_trans",
              "poke_fig", "cbm", "exit_pupil", "baseline_vs_harvest_nm", "exit_pupil_grid", "baseline_vs_harvest_grid_nm"):
        if k in art:
            out[k] = np.asarray(art[k])
    for f in _TABLE:
        vals = [t[f] for t in art["table"]]
        out["table_" + f] = np.array(vals if f in ("chan", "label") else np.asarray(vals, float))
    for k, v in art["worst"].items():
        if isinstance(v, dict):
            for kk, vv in v.items():
                out["worst_%s_%s" % (k, kk)] = np.array(vv)
        else:
            out["worst_" + k] = np.array(v)
    out["met_rx"] = np.array(art["met_rx"])
    out["channels"] = np.array(art["channels"])
    return out


def _save(art, pth):
    import scipy.io
    flat = _flat(art)
    np.savez(pth("_compare.npz"), **flat)
    scipy.io.savemat(pth("_compare.mat"), {k: v for k, v in flat.items()}, format="5", do_compression=True,
                     oned_as="column")


def load_compare_npz(path):
    """The arrays of `<name>_compare.npz` as a dict (table_* keys as saved)."""
    z = np.load(path, allow_pickle=False)
    return {k: z[k] for k in z.files}
