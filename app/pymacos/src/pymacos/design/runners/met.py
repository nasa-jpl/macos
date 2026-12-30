"""Metrology stage: the counterpart of app/mmacos/design/runners/run_met.m.

What is ported (the physics and the numbers; names as MATLAB's):
  edge_sensors, add_met, dldx_analytic, seg_boundary (rxpoly source)   met_layout.py
  seg_from_rx, met_bodies, dmet_dx   here (they call the engine: elt_csys, elt_rpt, perturb, met)
  the estimator products and merits of run_met.m [2]-[5] (sections of app/mmacos/design/runners/run_met.m), the report, and the artefacts (.in, .npz, .mat v5/v7).
  Forward model on one state vector x (bodies = [segments, hub(, aft)], per body [rot_xyz | trans_xyz] in its LOCAL
  triad, SI):  w = dwdx x + w0,  e = dedx x + e0,  l = dldx x + l0   (app/mmacos/design/runners/run_met.m:32-35).
  Configuration merit = post-control wavefront residual trace(dwdx P_dx dwdx'), P_dx = X - X H'(H X H' + R)^-1 H X,
  H = [dedx; dldx] (app/mmacos/design/runners/run_met.m:36-38).  Gain K = X H'(H X H' + R)^-1 split as dxde = K(:, edge rows), dxdl =
  K(:, gauge rows), dwde = dwdx dxde, dwdl = dwdx dxdl (app/mmacos/design/runners/run_met.m:40-42).  The wavefront side is ALWAYS the Gram
  G = D'D (54 x 54): trace(P G); a rays-by-rays matrix is never formed (app/mmacos/design/runners/run_met.m:307-309).

Ported since: the layout SEARCH (app/mmacos/src/+macos/+design/met_layout_opt.m) in met_layout_opt.py: `optimize=True` runs it (MET-only,
  non-tilt merit, as app/mmacos/design/runners/run_met.m:400-419), writes <name>_metopt.in and <name>_met_preset.mat, and adds the benchmark rows
  (corner pairs) to the comparison table; `layout="preset", preset=<MATLAB preset .mat | dict>` realizes a saved preset as
  the as-built truss (met_layout_opt('apply')); `opt_preset=` holds a saved layout as the optimizer winner (no search).
  `optimize` defaults to False here (MATLAB: true when a Jacobian is given), so the earlier checks run as before.
  An already optimized layout can still be taken from a deck: `opt_in=` (the <name>_metopt.in MATLAB wrote) is evaluated
  as the 'optimized' layout, `layout="preset"` with a .in takes a deck as the as-built truss.

NOT ported (said in the README of this folder too):
  * seg_boundary from a hex / pie TILING and PolyObsVec subtraction (the decks of the example declare PolyApVec for
    every segment, the route this port takes);
  * the figures, the trace-parity lines of [0] and [1] (the truss Jacobians are geometric), `hole` beyond the
    crossing radii, the 'visible'/'verbose' options.
  * the Monte-Carlo draws: MATLAB's rng(1)/randn stream is not numpy's, so the MC number agrees with the analytic one
    to its sampling noise, not with MATLAB's MC to digits.

Units (app/mmacos/design/runners/run_met.m:258-265): dedx readings in BaseUnits -> SI: rotation columns x cbm (metres per BaseUnit),
translation columns unchanged (BaseUnits per BaseUnit); dldx in SI metres per rad / per metre."""
import contextlib
import math
import os

import numpy as np

from . import met_layout as ml
from .. import session
from .sensitivities import engine_at
from .met_layout import (add_met, dldx_analytic, edge_sensors, post, gain, prior_cov, seg_boundary,  # noqa: F401
                         wem_pair, detilt_gram, piston_removed)

DOFS = ("Rx", "Ry", "Rz", "Tx", "Ty", "Tz")


# ============================================================================================== engine helpers
@contextlib.contextmanager
def _in_dir(d):
    old = os.getcwd()
    os.chdir(d)
    try:
        yield
    finally:
        os.chdir(old)


def _load(m, path):
    """macos.load_rx: the binding's load (the engine's console output silenced).  The binding mangles a file name with
    a dot in its stem (a limit of the binding), so refuse one."""
    stem = os.path.splitext(os.path.basename(path))[0]
    if "." in stem:
        raise ValueError(f"{path}: the binding's load mangles a dot in the file stem; rename it")
    with session.quiet():
        return m.load(os.path.abspath(path))


def met_bodies(m, elts):
    """app/mmacos/src/+macos/+design/met_bodies.m (all of it): per element the perturbation pivot RptElt (BaseUnits) and the local
    triad T = TElt(1:3,1:3) (columns = the element's local x, y, z axes in the global frame) from the ENGINE state.
    Requires TElt = blkdiag(R, R) (the local DOFs must not mix rotation and translation).
    m: the engine binding with the deck loaded; elts: element numbers (1-based).  Returns a list of dict(rpt, T), one
    per element."""
    out = []
    for k in elts:
        csys = np.asarray(m.elt_csys(int(k))[0])
        M = csys[:, :, 0]
        R = M[:3, :3]
        offblk = max(np.abs(M[:3, 3:]).max(), np.abs(M[3:, :3]).max())
        if offblk > 1e-9 or np.abs(M[3:, 3:] - R).max() > 1e-9:
            raise ValueError(f"element {k} TElt is not blkdiag(R,R) -- its local DOFs mix rotation and translation")
        out.append(dict(rpt=np.asarray(m.elt_rpt(int(k)), float).reshape(3), T=R.copy()))
    return out


def seg_from_rx(m, in_path, hx="", load=True):
    """app/mmacos/src/+macos/+design/seg_from_rx.m (lines 38-91): rebuild the segment_rx struct from a segmented .in alone.
    in_path: the segmented prescription; load: load it into the engine first (False: it is loaded already).
    Segment elements: engine type scan ('Segment'); frames: met_bodies (pivot + triad) + lMon; names from the EltName=
    lines; tiling from the source header (src_seg: grid_type 3 Hex, 4 Pie).  Returns dict in, nseg, seg_elts (1-based),
    n_elt, frames (name, rpt, xhat, yhat, zhat, lmon), hx, width, gap, grid."""
    if not os.path.isfile(in_path):
        raise FileNotFoundError(in_path)
    if load:
        _load(m, in_path)
    n_elt = int(m.num_elt())
    with open(in_path) as fh:
        tl = [x.strip() for x in fh.read().split("\n")]
    inames = [i for i, t in enumerate(tl) if t.startswith("EltName=")]
    se, names = [], []
    for k in range(1, n_elt + 1):
        if m.elt_info(k)["type"] == "Segment":
            se.append(k)
            nm = "Seg%d" % len(se)
            if k <= len(inames):
                parts = tl[inames[k - 1]].split("=", 1)[1].split()
                if parts:
                    nm = parts[0]
            names.append(nm)
    if not se:
        raise ValueError(f"{in_path} declares no Element= Segment blocks")
    bodies = met_bodies(m, se)
    frames = []
    for s, k in enumerate(se):
        T = bodies[s]["T"]
        frames.append(dict(name=names[s], rpt=bodies[s]["rpt"], xhat=T[:, 0].copy(), yhat=T[:, 1].copy(),
                           zhat=T[:, 2].copy(), lmon=float(m.elt_info(k)["lmon"])))
    sg = m.src_seg()
    grid = {3: "Hex", 4: "Pie"}.get(sg["grid_type"], "")
    return dict(**{"in": str(in_path)}, nseg=len(se), seg_elts=se, n_elt=n_elt, frames=frames, hx=str(hx),
                width=sg["width"], gap=sg["gap"], grid=grid)


def met_l(m):
    """macos.met(): beam lengths in SI metres."""
    with session.quiet():
        return np.asarray(m.met()["l"], float).ravel()


def base_unit_to_metres(m):
    """metres per BaseUnit of the loaded deck (mmacos('base_unit_to_metres')): from the ratio of the engine's own
    met() in metres and in native units."""
    with session.quiet():
        a = m.met("m")["l"]
        b = m.met("native")["l"]
    return float(a[0] / b[0])


def dmet_dx(m, elts, dstep_rot=1e-6, dstep_trans=1e-6):
    """app/mmacos/src/+macos/+design/dmet_dx.m (lines 32-60): engine finite-difference gauge Jacobian over per-element rigid DOFs.
    Forward difference off the unperturbed baseline: poke +h, read met, poke -h (restore).  Column order per element
    [rot_x rot_y rot_z trans_x trans_y trans_z] in the element's LOCAL (TElt) frame; x in rad / SI metres; l in SI
    metres.  Needs a loaded deck with met blocks.  Returns dict dldx, l0, nmeas, elts.
    dstep_rot (rad), dstep_trans (metres): the poke sizes."""
    l0 = met_l(m)
    if l0.size == 0:
        raise ValueError("loaded Rx declares no metrology (run add_met first)")
    nE = len(elts)
    dldx = np.zeros((l0.size, 6 * nE))
    with session.quiet():
        for k in range(nE):
            for d in range(6):
                th = np.zeros(3)
                dl = np.zeros(3)
                if d < 3:
                    th[d] = dstep_rot
                    h = dstep_rot
                else:
                    dl[d - 3] = dstep_trans
                    h = dstep_trans
                m.perturb(int(elts[k]), tuple(th), tuple(dl), True)
                lp = np.asarray(m.met()["l"], float).ravel()
                m.perturb(int(elts[k]), tuple(-th), tuple(-dl), True)
                dldx[:, k * 6 + d] = (lp - l0) / h
    return dict(dldx=dldx, l0=l0, nmeas=l0.size, elts=list(elts))


def hole_margins(m, seg, am, aft, hole_r):
    """app/mmacos/design/runners/run_met.m:840-865 (hole_margins_): aft-beam crossing radii at the primary plane vs the central hole (declared
    center-segment Circle obscuration, or the hole_r override).  None when there is no aft ring."""
    if not aft:
        return None
    if hole_r is not None:
        r_hole, src = float(hole_r), " (design override)"
    else:
        obs = m.elt_obs(seg["seg_elts"][0])
        ic = [i for i, t in enumerate(obs["type"]) if int(t) == 1]
        if not ic:
            return None
        r_hole, src = float(obs["vec"][0, ic[0]]), " (declared obscuration)"
    p0 = seg["frames"][0]["rpt"]
    nrm = seg["frames"][0]["zhat"]
    q = slice(am["n_beams"] - 6, am["n_beams"])               # aft beams are appended last
    s = am["src_pts"][:, q]
    t = am["tgt_pts"][:, q]
    tt = (nrm @ (p0[:, None] - s)) / (nrm @ (t - s))
    xp = s + (t - s) * tt
    d = xp - p0[:, None]
    rc = np.linalg.norm(d - np.outer(nrm, nrm @ d), axis=0)
    return dict(r_hole=r_hole, r_cross=rc, margin=r_hole - rc.max(), src=src)


# ============================================================================================== the Jacobian input
def load_jac(jac):
    """Normalise the sensitivity input.  `jac` may be
      * a path to <name>_sens.npz from `pymacos.design.runners.run_sensitivities`, or its loaded dict (keys dwdx_J, ...);
      * a path to MATLAB's record app/pymacos/tests/design/ref/chain/s4_ref.mat (the harvest's flattened variables ox_dwdxall, ox_channel_names,
        ox_indxall_i, ox_indxall_j, ox_field_table, ox_per_field_w_nom_2d_<f>).  Held by `test_runners_met.py`.
    Returns dict J (rows x cols, as harvested), names (list of 'Elt N Rx'), row_field (0-based field of each row),
    ri, ci (pupil grid indices of each row), trans_output ('base': translation columns per BaseUnit, the harvest's
    default; 'si': already per metre), piston ('kept'|'removed')."""
    if isinstance(jac, (str, os.PathLike)):
        p = str(jac)
        if p.endswith(".npz"):
            from .sensitivities import load_npz
            jac = load_npz(p)
        else:
            return _load_ref_s4(p)
    if "dwdx_J" not in jac:
        raise ValueError("jac holds no dwdx_J: run_sensitivities(..., channels=('dwdx',...)) first")
    return dict(J=np.asarray(jac["dwdx_J"], float), names=[str(x) for x in jac["dwdx_names"]],
                row_field=np.asarray(jac["dwdx_row_field"], int), ri=np.asarray(jac["dwdx_i"], float),
                ci=np.asarray(jac["dwdx_j"], float), trans_output="base",
                piston=str(jac.get("meta", {}).get("piston", "keep")).replace("keep", "kept"))


def _load_ref_s4(path):
    """MATLAB's record of the harvest (app/pymacos/tests/design/ref/chain/s4_ref.mat), flattened.  Row field = the tile of (i, j) on the
    canvas (macos.piston stacked_groups_, app/mmacos/src/+macos/piston.m:93-109): tile = floor((i-1)/N), N = rows of one field's 2-D
    nominal wavefront (ox_per_field_w_nom_2d_1)."""
    import scipy.io
    M = scipy.io.loadmat(path, squeeze_me=True)
    ft = np.atleast_2d(np.asarray(M["ox_field_table"], float))
    i = np.asarray(M["ox_indxall_i"], float).ravel()
    j = np.asarray(M["ox_indxall_j"], float).ravel()
    N = np.asarray(M["ox_per_field_w_nom_2d_1"]).shape[0]
    tr, tc = np.floor((i - 1) / N), np.floor((j - 1) / N)
    rf = np.full(i.size, -1)
    for f in range(ft.shape[0]):
        rf[(tr == ft[f, 2]) & (tc == ft[f, 3])] = f
    if np.any(rf < 0):
        raise ValueError("the rows of ox_dwdxall cannot be assigned to their fields")
    tout = str(M["ox_trans_output"]) if "ox_trans_output" in M else "si"
    pist = str(M["ox_opd_piston"]) if "ox_opd_piston" in M else "kept"
    w2c = []
    f = 1
    while f"ox_per_field_w_nom_2d_{f}" in M:
        # MATLAB's count of pupil coordinates (per_field_indx.m): the valid-ray mask of the field when the harvest has
        # one, else the nonzero pixels of its nominal map
        mk = f"ox_per_field_mask_2d_{f}"
        w2c.append(int(np.count_nonzero(np.asarray(M[mk]))) if mk in M else
                   int(np.count_nonzero(np.asarray(M[f"ox_per_field_w_nom_2d_{f}"], float))))
        f += 1
    return dict(w2_count=w2c or None, J=np.asarray(M["ox_dwdxall"], float), names=[str(x) for x in np.atleast_1d(M["ox_channel_names"])],
                row_field=rf, ri=i, ci=j, trans_output=tout, piston=pist)


def dwdx_cols(jc, belts, cbm):
    """app/mmacos/design/runners/run_met.m:720-739 (dwdx_cols_), :808-838 (opd_to_metres_) + macos.dwdx_trans_per_metre (translation columns / cbm when the harvest is per
    BaseUnit) + macos.piston(.., 'remove') (per field, each column minus its mean over the finite rows).
    Returns D (rows x 6*numel(belts)), idx (column index in the harvest), missing."""
    cn = jc["names"]
    D = np.zeros((jc["J"].shape[0], 6 * len(belts)))
    idx = np.zeros(6 * len(belts), int)
    missing = []
    for b, e in enumerate(belts):
        for d, nm in enumerate(DOFS):
            lab = f"Elt {e} {nm}"
            if lab not in cn:
                missing.append(e)
                break
            i = cn.index(lab)
            col = jc["J"][:, i]
            if d >= 3 and jc["trans_output"] == "base":
                col = col / cbm
            D[:, b * 6 + d] = col
            idx[b * 6 + d] = i
    return D, idx, sorted(set(missing))


# ============================================================================================== the runner
def _fmt_say(fh, verbose):
    def say(s):
        fh.write(s)
        if verbose:
            print(s, end="")
    return say


def run_met(seg_in, hx, jac, out_dir, name, hub, aft=None, r_extra=None, r_fid=None, fid_inset=None, nf=6,
            edge_off=None, min_sep=None, hole_r=None, sig_rot=1e-6, sig_trans=1e-6, sig_edge=1e-9, sig_met=1e-9,
            layout="asbuilt", preset=None, opt_in=None, ngridpts=None, model_size=128, mc=200, piston="remove",
            seed=1, verbose=True, tilt_split=None, optimize=False, opt=None, opt_preset=None, optimize_with_edge=False):
    """Port of app/mmacos/design/runners/run_met.m (see the module docstring for what is and is not ported).
    The engine is put at EXACTLY `model_size` (started at it, or restarted at it when the session runs at another, the
    caller's deck then gone), as `run_sensitivities` does and MATLAB's `macos.Session(model_size)`; it stays there.

    seg_in   the segmentation stage's .in (every segment block carries PolyApVec); hx its SegMirMaker Hx.m sidecar;
    jac      `<name>_sens.npz` (`run_sensitivities`) or MATLAB's record `ref/chain/s4_ref.mat`, or the loaded dict;
    hub      fiducial-carrier element (M2), aft the aft launcher-ring element (None = no aft leg), 1-based;
    r_extra, hole_r, fid_inset, edge_off, min_sep, r_fid, nf: as run_met's options, in the deck's BaseUnits (defaults
             5 mm / 50 mm / 25 mm in BaseUnits via cbm, nf 6);
    sig_rot, sig_trans, sig_edge, sig_met: SI (rad and metres, whatever the deck's BaseUnits), MATLAB's defaults;
    layout   "asbuilt": the truss add_met writes on each segment's true boundary;
             "preset": `preset` is a .in that already holds the truss to evaluate AS the as-built, or a saved preset (a
             MATLAB `<name>_met_preset.mat` path, or the dict `met_layout_opt.preset_of` returns), realized on this
             build's boundaries by met_layout_opt.apply_preset (app/mmacos/design/runners/run_met.m:209-231);
    opt_in   a deck with an optimized truss (<name>_metopt.in of MATLAB): evaluated as the 'optimized' layout (its
             dldx is `dldx_opt`; the estimator products come from it, as app/mmacos/design/runners/run_met.m:441-455 does for a winner);
    optimize  run the layout search (met_layout_opt.py; needs `jac`).  DEFAULT False HERE; in MATLAB's run_met it is true
             whenever a Jacobian is given (so a port of a MATLAB call must pass optimize=True).  Writes <name>_metopt.in (its winner becomes `opt_in`)
             and <name>_met_preset.mat; opt: dict of search overrides (nf_grid, families, grids ...); optimize_with_edge: the
             edge rows join the layout merit (app/mmacos/design/runners/run_met.m:100-104); opt_preset: a saved preset (path or dict) held AS the winner,
             no search (mutually exclusive with optimize).
    tilt_split  None (automatic) | "projection" | "matlab_fallback": see detilt_gram.  Automatic = projection for a Python
             harvest; for MATLAB's record, MATLAB's own condition: piston-only removal for a field whose pupil-coordinate count
             (valid-ray mask) differs from its Jacobian rows, as run_met.m:787-792.  The report and art["merits"]["tilt_split"] say which ran and why.
    piston   'remove' (default) | 'keep': app/mmacos/design/runners/run_met.m:141-150.  mc: Monte-Carlo draws (0 = none), numpy stream seeded `seed`.
    Writes <out_dir>/<name>_met.in (as-built), <name>_met.npz, <name>_met.mat (scipy v5, readable by MATLAB's load),
    <name>_met_report.txt; returns the dict of products (the keys of the MATLAB `art` struct that apply)."""
    if layout not in ("asbuilt", "preset"):
        raise ValueError("layout must be 'asbuilt' or 'preset'")
    if layout == "preset" and (preset is None):
        raise ValueError("layout='preset' needs preset=<a .in that already holds the truss>")
    if optimize and opt_preset is not None:
        raise ValueError("opt_preset (hold a saved layout) and optimize (search for a new one) are mutually exclusive "
                         "-- set optimize=False to hold the preset layout.")
    if optimize and opt_in:
        raise ValueError("optimize and opt_in both name the optimized layout: give one")
    if piston not in ("remove", "keep"):
        raise ValueError("piston must be 'remove' or 'keep'")
    for p, w in ((seg_in, "seg_in"), (hx, "hx")):
        if not os.path.isfile(p):
            raise FileNotFoundError(f"run_met: {w} {p} not found")
    seg_in, hx = os.path.abspath(seg_in), os.path.abspath(hx)
    out_dir = os.path.abspath(out_dir)
    os.makedirs(out_dir, exist_ok=True)
    pth = lambda suf: os.path.join(out_dir, name + suf)                            # noqa: E731
    log = open(pth("_met_report.txt"), "w")
    say = _fmt_say(log, verbose)
    try:
        return _run(say, seg_in, hx, jac, out_dir, name, pth, hub, aft, r_extra, r_fid, fid_inset, nf, edge_off,
                    min_sep, hole_r, sig_rot, sig_trans, sig_edge, sig_met, layout, preset, opt_in, ngridpts,
                    model_size, mc, piston, seed, tilt_split, optimize, opt or {}, opt_preset, optimize_with_edge)
    finally:
        log.close()


def _run(say, seg_in, hx, jac, out_dir, name, pth, hub, aft, r_extra, r_fid, fid_inset, nf, edge_off, min_sep,
         hole_r, sig_rot, sig_trans, sig_edge, sig_met, layout, preset, opt_in, ngridpts, model_size, mc, piston, seed,
         tilt_split=None, optimize=False, opt=None, opt_preset=None, optimize_with_edge=False):
    from . import met_layout_opt as mo
    aft_l = [] if aft is None else [int(aft)]
    say("==== run_met: %s ====\n" % seg_in)
    m = engine_at(model_size)
    with _in_dir(out_dir):
        seg = seg_from_rx(m, seg_in, hx=hx)
        if ngridpts:
            m.src_sampling(int(ngridpts))
        nseg = seg["nseg"]
        # one millimetre in BaseUnits: cbm from the loaded bare deck has no met beams, so ask the deck text
        cbm = _cbm_from_deck(seg_in)
        mm = 1e-3 / cbm
        edge_off = 5 * mm if edge_off is None else edge_off
        min_sep = 50 * mm if min_sep is None else min_sep                       # noqa: F841  (search only)
        fid_inset = 25 * mm if fid_inset is None else fid_inset
        if r_fid is None:
            hi = m.elt_info(hub)
            r_ap = hi["lmon"]
            if hi["ap_type"] == 1 and hi["ap_vec"][0] > 0:
                r_ap = hi["ap_vec"][0]
            r_fid = r_ap - fid_inset
        say("[0] %s: %d segments (%s tiling), %d elements\n" % (name, nseg, seg["grid"], seg["n_elt"]))

        # ------------------------------------------------------------------ [1] as-built truss
        belts = list(seg["seg_elts"]) + [int(hub)] + aft_l
        nb = len(belts)
        if layout == "preset" and isinstance(preset, (str, os.PathLike)) and str(preset).endswith(".in"):
            am = _am_from_deck(m, preset, seg, belts, hub, aft_l, pth("_met.in"))
            say("    (as-built taken from the deck %s)\n" % os.path.basename(preset))
            nf = _nf_of_deck(preset, hub)
        elif layout == "preset":
            # app/mmacos/design/runners/run_met.m:209-231: a saved preset realized on this build's boundaries (the apply mode), then add_met
            pre = mo.load_preset(preset) if isinstance(preset, (str, os.PathLike)) else preset
            ap = mo.apply_preset(seg, pre, hub, aft if aft_l else None, r_extra, edge_off, min_sep, say=say)
            am = _add_met_of(ap, seg_in, seg, hub, aft_l, r_extra, edge_off, pth("_met.in"))
            r_fid, nf = ap["best"]["rfid"], ap["best"]["nf"]
            say("    (as-built realized from a saved %s-tiling preset)\n" % pre["grid"])
        else:
            am = add_met(seg_in, seg, hub=hub, r_fid=r_fid, nf=nf, extra_sources=aft_l,
                         r_extra=r_extra, edge_off=edge_off, out_in=pth("_met.in"))
        afttxt = (" + aft ring on elt %d" % aft) if aft_l else ""
        say("\n[1] as-built truss: %d beams (6 launchers/segment%s), %d fiducials at r=%.4g on elt %d\n"
            % (am["n_beams"], afttxt, nf, r_fid, hub))
        _load(m, am["in"])
        if ngridpts:
            m.src_sampling(int(ngridpts))
        hole = hole_margins(m, seg, am, aft_l, hole_r)
        if hole is not None:
            say("    aft-beam hole clearance (effective hole r=%.4g%s):\n" % (hole["r_hole"], hole["src"]))
            say("      crossing radii [%s] -> min margin %.4g (%s)\n"
                % (" ".join("%g" % round(x, 4) for x in hole["r_cross"]), hole["margin"],
                   "CLEAR" if hole["margin"] > 0 else "BLOCKED"))

        # ------------------------------------------------------------------ [2] sensing Jacobians
        cbm = base_unit_to_metres(m)
        es = edge_sensors(hx)
        dedx = np.zeros((es["nmeas"], 6 * nb))
        dedx[:, :6 * nseg] = es["dedx"]
        for s in range(nseg):
            dedx[:, s * 6:s * 6 + 3] *= cbm
        dm = dmet_dx(m, belts)
        dldx = dm["dldx"]
        bodies = met_bodies(m, belts)
        sb = np.repeat(np.arange(1, nseg + 1), 6)
        if aft_l:
            sb = np.r_[sb, np.full(6, nb)]
        dla = dldx_analytic(bodies, am["src_pts"], am["tgt_pts"], sb, np.full(am["n_beams"], nseg + 1), cbm)
        scale = np.abs(dldx).max()
        gate = np.abs(dldx - dla).max() / scale
        say("\n[2] dedx %dx%d (SI);  dldx %dx%d engine-FD vs analytic: %.2e max rel  %s\n"
            % (es["nmeas"], 6 * nb, dm["nmeas"], 6 * nb, gate, "PASS" if gate < 5e-3 else "FAIL"))
        if gate >= 5e-3:
            import warnings
            warnings.warn(f"run_met:gate dldx FD/analytic disagree ({gate:.2e}) -- frames or units are off")

        # ------------------------------------------------------------------ [3] merit + estimator products
        X = prior_cov(nb, sig_rot, sig_trans)
        sig_edge2 = sig_edge * sig_edge
        sig_met2 = sig_met * sig_met
        Re = sig_edge2 * np.eye(es["nmeas"])
        Rl = sig_met2 * np.eye(dm["nmeas"])
        res = dict(met_in=am["in"], metopt_in="", mat=pth("_met.mat"), report=pth("_met_report.txt"))
        jc = load_jac(jac) if jac is not None and not (isinstance(jac, str) and jac == "") else None
        D = keep = None
        optout = None
        merits, mcres, rfd = {}, float("nan"), float("nan")
        K = dxde = dxdl = dwde = dwdl = None
        dldx_opt = dldx
        dm2 = None
        if jc is not None:
            D, idx, missing = dwdx_cols(jc, belts, cbm)
            if missing:
                raise ValueError(f"run_met:jac missing dwdx channels for elements: {missing}")
            # Units: the columns are OPD in the deck's BaseUnits per rad | per metre, while x, the sigmas and the
            # merits are SI (on a deck in meters the factor is 1 and the step cannot be seen).  MATLAB
            # (app/mmacos/design/runners/run_met.m:808-838, opd_to_metres_) multiplies by the harvest's OWN unit
            # factor `ox.cbm` when the harvest records one (a warning if it differs from the deck's) and by the
            # deck's otherwise, and does nothing for a harvest already stamped `opd_units = 'si'`; this port
            # multiplies by the deck's factor (from BaseUnits=) always, and its harvest files record none.
            # x cbm puts the whole block in metres of OPD per SI unit.
            D = D * cbm
            if piston == "remove" and jc["piston"] != "removed":
                D = piston_removed(D, jc["row_field"])
            say("\n[3] dwdx: %d columns for bodies [%s] from the sensitivities file\n"
                % (D.shape[1], " ".join(str(b) for b in belts)))
            say("    OPD reference chief (the harvest's), piston %s\n" % ("removed" if piston == "remove" else "kept"))
            keep = np.all(np.isfinite(D), axis=1)
            Dk = D[keep]
            nw = int(keep.sum())
            G = Dk.T @ Dk
            rmsw = lambda P: math.sqrt(np.trace(P @ G) / nw)                  # noqa: E731
            H = np.vstack([dedx, dldx])
            R = _blkdiag(Re, Rl)
            merits["prior"] = rmsw(X)
            merits["edge"] = rmsw(post(X, dedx, Re))
            merits["met"] = rmsw(post(X, dldx, Rl))
            merits["edge_met"] = rmsw(post(X, H, R))
            tinfo = {}
            Gdt, Gt, nwdt = detilt_gram(D, jc["row_field"], jc["ri"], jc["ci"], jc.get("w2_count"), tilt_split, tinfo)
            say("    tilt split: %s (%s)\n" % (tinfo["tilt_split_ran"], tinfo["why"]))
            if tinfo["tilt_split_ran"] != "projection":
                say("    NOTE: piston-only removal (app/mmacos/design/runners/run_met.m:787-792 fallback): the 'non-tilt' merits, floor and rfd below are "
                    "full-wavefront numbers\n")
            merits["tilt_split"] = tinfo["tilt_split_ran"]
            prior_dt = math.sqrt(np.trace(X @ Gdt) / nwdt)
            prior_t = math.sqrt(np.trace(X @ Gt) / nwdt)

            def wemrow(Hx, Rx):
                return [wem_pair(X, Hx, Rx, G, nw, sig_met)[0], wem_pair(X, Hx, Rx, Gt, nwdt, sig_met)[0],
                        wem_pair(X, Hx, Rx, Gdt, nwdt, sig_met)[0]]

            def flr(Hx, Rx):
                return wem_pair(X, Hx, Rx, Gdt, nwdt, sig_met)[1] / prior_dt

            say("    post-control wavefront residual (fraction of prior; nm at the\n")
            say("    configured scenario: prior %.2g rad / %.2g m, noise %.2g / %.2g m):\n"
                % (sig_rot, sig_trans, sig_edge, sig_met))
            say("      %-20s %10.4f   (%.4g nm)\n" % ("prior (no sensing)", 1.0, merits["prior"] * 1e9))
            say("      %-20s %10.4f   (%.4g nm)\n" % ("edge sensors only", merits["edge"] / merits["prior"],
                                                      merits["edge"] * 1e9))
            say("      %-20s %10.4f   (%.4g nm)\n" % ("MET only", merits["met"] / merits["prior"], merits["met"] * 1e9))
            say("      %-20s %10.4f   (%.4g nm)\n" % ("edge + MET", merits["edge_met"] / merits["prior"],
                                                      merits["edge_met"] * 1e9))
            say("    as-built WEM (per unit gauge noise, suite ratios held;\n")
            say("    prior split: %.4g nm tilt / %.4g nm non-tilt):\n" % (prior_t * 1e9, prior_dt * 1e9))
            say("      %-12s %9s %9s %9s %12s\n" % ("config", "WEM_full", "WEM_tilt", "WEM_ntilt", "floor_ntilt"))
            wm = wemrow(dldx, Rl)
            say("      %-12s %9.3f %9.3f %9.3f %12.4f\n" % ("MET only", wm[0], wm[1], wm[2], flr(dldx, Rl)))
            wa = wemrow(H, R)
            say("      %-12s %9.3f %9.3f %9.3f %12.4f\n" % ("edge+MET", wa[0], wa[1], wa[2], flr(H, R)))
            merits.update(wem=wa[0], wem_tilt=wa[1], wem_dt=wa[2], wem_met=np.array(wm),
                          floor_frac_dt=flr(H, R), prior_tilt=prior_t, prior_dt=prior_dt)
            sv = np.linalg.svd(H @ np.sqrt(X), compute_uv=False)
            say("    observability: H %dx%d, sv(H*sqrt(X)) %.3e .. %.3e (cond %.2e)\n"
                % (H.shape[0], H.shape[1], sv[0], sv[-1], sv[0] / max(sv[-1], np.finfo(float).eps)))
            merits["sv_max"], merits["sv_min"] = float(sv[0]), float(sv[-1])
            K = gain(X, H, R)
            n_e = dedx.shape[0]
            dxde, dxdl = K[:, :n_e], K[:, n_e:]
            dwde, dwdl = Dk @ dxde, Dk @ dxdl
            say("    products: dxde %dx%d, dxdl %dx%d, dwde %dx%d, dwdl %dx%d\n"
                % (dxde.shape + dxdl.shape + dwde.shape + dwdl.shape))

            # -------------------------------------------------------------- [4] layout optimization (app/mmacos/design/runners/run_met.m:400-440)
            E_opt = dedx if optimize_with_edge else np.zeros((0, dedx.shape[1]))
            if optimize or opt_preset is not None:
                etxt = "edge+MET" if optimize_with_edge else "MET-only"
                if optimize:
                    say("\n[4] met_layout_opt (one pattern per shape class; %s, NON-TILT merit):\n" % etxt)
                    optout = mo.met_layout_opt(seg, E_opt, X, Gdt, nwdt, bodies, hub, aft if aft_l else None,
                                               r_extra=r_extra, sig_edge=sig_edge, sig_met=sig_met, edge_off=edge_off,
                                               min_sep=min_sep, fid_inset=fid_inset, unit_to_m=cbm, say=lambda t: None,
                                               **opt)
                    if not math.isfinite(optout["rb"]):
                        say("    NO feasible layout under min_sep=%g -- keeping the as-built truss (widen grids or "
                            "relax min_sep)\n" % min_sep)
                else:
                    say("\n[4] layout held from preset (no search; %s merit for the report):\n" % etxt)
                    pre = mo.load_preset(opt_preset) if isinstance(opt_preset, (str, os.PathLike)) else opt_preset
                    optout = mo.apply_preset(seg, pre, hub, aft if aft_l else None, r_extra, edge_off, min_sep,
                                             say=lambda t: None)
                    optout["rb"] = 0.0                          # placeholder, as app/mmacos/design/runners/run_met.m:437-439; rfd is the merit
                if math.isfinite(optout["rb"]):
                    for ci, mem in enumerate(optout["classes"]):
                        say("    class %d (%d members, %s): angs [%s] deg\n"
                            % (ci + 1, len(mem), optout["best"]["family"][ci],
                               " ".join("%d" % mo._round(math.degrees(a)) for a in optout["best"]["angs"][ci])))
                    am2 = _add_met_of(optout, seg_in, seg, hub, aft_l, r_extra, edge_off, pth("_metopt.in"))
                    opt_in = am2["in"]
            rows = [("as-built", dldx, float("nan"))]
            if opt_in:
                if not optimize and opt_preset is None:          # a search or a held preset printed its own [4] header
                    say("\n[4] layout held from %s (no search; MET-only merit for the report):\n" % os.path.basename(opt_in))
                _load(m, opt_in)
                if ngridpts:
                    m.src_sampling(int(ngridpts))
                dm2 = dmet_dx(m, belts)
                dldx_opt = dm2["dldx"]
                Hv = np.vstack([E_opt, dldx_opt])
                Rv = _blkdiag(sig_edge2 * np.eye(E_opt.shape[0]), sig_met2 * np.eye(dldx_opt.shape[0]))
                rfd = math.sqrt(np.trace(post(X, Hv, Rv) @ Gdt) / nwdt)
                if optimize:
                    say("    engine-FD validation (non-tilt merit): %.4g nm (analytic %.4g, %.2f%% off)\n"
                        % (rfd * 1e9, optout["rb"] * 1e9, 100 * abs(rfd - optout["rb"]) / max(optout["rb"], np.finfo(float).eps)))
                    optout["rfd"] = rfd
                elif opt_preset is not None:
                    optout["rb"] = rfd
                    say("    engine-FD merit (non-tilt, layout held from preset): %.4g nm\n" % (rfd * 1e9))
                else:
                    say("    engine-FD merit (non-tilt, layout held): %.4g nm\n" % (rfd * 1e9))
                H2 = np.vstack([dedx, dldx_opt])
                R2 = _blkdiag(Re, sig_met2 * np.eye(dldx_opt.shape[0]))
                K = gain(X, H2, R2)
                dxde, dxdl = K[:, :n_e], K[:, n_e:]
                dwde, dwdl = Dk @ dxde, Dk @ dxdl
                res["metopt_in"] = opt_in
                rows.append(("optimized", dldx_opt, float("nan")))
            if optout is not None and optout.get("extras"):
                # app/mmacos/design/runners/run_met.m:494-512: the benchmark layouts exist whenever a search ran (feasible winner or not), scored by
                # the analytic Jacobian (no deck)
                for xq in optout["extras"]:
                    rows.append((xq["name"], mo.layout_dldx(xq["lay"], xq["launch_pts"], optout["ctx"],
                                                            optout["src_aft"]), xq["minsep"]))

            # -------------------------------------------------------------- [4b] comparison table
            say("\n[4b] configuration comparison (WEM per unit gauge noise):\n")
            say("      %-14s | %8s %8s %8s | %8s %8s %8s | %9s %8s\n"
                % ("config", "MET_full", "MET_tilt", "MET_nt", "e+M_full", "e+M_tilt", "e+M_nt", "flr_nt", "min_sep"))
            cmp = []
            for nm_, dl, ms in rows:
                Rm = sig_met2 * np.eye(dl.shape[0])
                wm_ = wemrow(dl, Rm)
                Hq, Rq = np.vstack([dedx, dl]), _blkdiag(Re, Rm)
                wa_ = wemrow(Hq, Rq)
                ff = flr(Hq, Rq)
                say("      %-14s | %8.3f %8.3f %8.3f | %8.3f %8.3f %8.3f | %9.4f %s\n"
                    % (nm_, wm_[0], wm_[1], wm_[2], wa_[0], wa_[1], wa_[2], ff, ("%8.4g" % ms) if math.isfinite(ms) else ""))
                cmp.append(dict(name=nm_, wem_met=wm_, wem_all=wa_, floor_frac_nt=ff, minsep=ms))
            merits["cmp"] = cmp

            # -------------------------------------------------------------- [5] Monte-Carlo acceptance
            if mc > 0:
                Huse = np.vstack([dedx, dldx_opt])
                Ruse = _blkdiag(Re, sig_met2 * np.eye(dldx_opt.shape[0]))
                Kuse = gain(X, Huse, Ruse)
                ana = math.sqrt(np.trace((X - Kuse @ Huse @ X) @ G) / nw)
                rng = np.random.default_rng(seed)
                sx, sr = np.sqrt(np.diag(X)), np.sqrt(np.diag(Ruse))
                acc = 0.0
                for _ in range(mc):
                    x = sx * rng.standard_normal(6 * nb)
                    y = Huse @ x + sr * rng.standard_normal(Huse.shape[0])
                    wpost = Dk @ (x - Kuse @ y)
                    acc += np.mean(wpost * wpost)
                mcres = math.sqrt(acc / mc)
                say("\n[5] Monte-Carlo (%d draws): %.3f nm rms  (analytic %.3f) [%.1f%%]\n"
                    % (mc, mcres * 1e9, ana * 1e9, 100 * abs(mcres - ana) / ana))
                merits["mc_analytic"] = ana

            # -------------------------------------------------------------- metric chart (the numbers, not the figure)
            vals = [1.0, merits["edge"] / merits["prior"], merits["met"] / merits["prior"],
                    merits["edge_met"] / merits["prior"]]
            labs = ["prior", "edge only", "MET only", "edge+MET"]
            if opt_in:
                vals.append(math.sqrt(np.trace(post(X, np.vstack([dedx, dldx_opt]),
                                                    _blkdiag(Re, sig_met2 * np.eye(dldx_opt.shape[0]))) @ G) / nw)
                            / merits["prior"])
                labs.append("edge+MET opt")
            say("metric chart (w_post / w_prior):\n")
            for l_, v_ in zip(labs, vals):
                say("    %-13s %.4g\n" % (l_, v_))
        else:
            say("\n[3] no sensitivities file given: merit, products and Monte-Carlo SKIPPED\n")
            if optimize:
                say("\n[4] optimization SKIPPED (no sensitivities file given)\n")

    # ---------------------------------------------------------------------- [7] save
    res.update(dedx=dedx, dldx=dldx, dldx_opt=dldx_opt, dwdx=D, keep=keep, X=X, Re=Re, Rl=Rl, K=K, dxde=dxde,
               dxdl=dxdl, dwde=dwde, dwdl=dwdl, merits=merits, mc=mcres, rfd=rfd, bodies=np.array(belts), gate=gate,
               hole=hole, seg=seg, am=am)
    res["opt"] = optout
    if optout is not None and math.isfinite(optout["rb"]):                  # app/mmacos/design/runners/run_met.m:629-636
        res["preset"] = optout["preset"]
        res["preset_file"] = pth("_met_preset.mat")
        mo.save_preset(optout["preset"], res["preset_file"])
        say("preset saved: %s (reusable as-built for future %s builds)\n" % (res["preset_file"], optout["preset"]["grid"]))
    _save(res, pth)
    say("\nartifacts: %s_met.in, %s_met.mat, %s_met.npz, this report\n" % (name, name, name))
    return res


def _add_met_of(o, seg_in, seg, hub, aft_l, r_extra, edge_off, out_in):
    """app/mmacos/design/runners/run_met.m:209-231 and :441-455: add_met with a layout of met_layout_opt (a search winner or an applied preset)."""
    b = o["best"]
    return add_met(seg_in, seg, hub=hub, r_fid=b["rfid"], nf=b["nf"], fid_clock=b["fclock"], launch_pts=o["launch_pts"],
                   pair_map=o["pmap_per_seg"], extra_sources=aft_l, r_extra=r_extra, edge_off=edge_off,
                   extra_clock=b["aft_clock"], extra_pair_map=np.mod(np.asarray(b["aft_pmap"]) - 1, b["nf"]) + 1,
                   out_in=out_in)


def _blkdiag(A, B):
    out = np.zeros((A.shape[0] + B.shape[0], A.shape[1] + B.shape[1]))
    out[:A.shape[0], :A.shape[1]] = A
    out[A.shape[0]:, A.shape[1]:] = B
    return out


def _cbm_from_deck(path):
    """Metres per BaseUnit from the deck's BaseUnits= line (m, mm, cm, in, ft ...): the units the engine knows."""
    import re
    with open(path) as fh:
        txt = fh.read()
    t = re.search(r"(?m)^\s*BaseUnits=\s*(\S+)", txt)
    u = (t.group(1) if t else "m").lower()
    table = {"m": 1.0, "mm": 1e-3, "cm": 1e-2, "um": 1e-6, "in": 0.0254, "inch": 0.0254, "ft": 0.3048}
    if u not in table:
        raise ValueError(f"BaseUnits={u} unknown to run_met's unit lookup")
    return table[u]


def _nf_of_deck(path, hub):
    """nMetPos of the hub block of a deck (the number of fiducials)."""
    with open(path) as fh:
        tl = [x.strip() for x in fh.read().split("\n")]
    starts = [i for i, t in enumerate(tl) if t.startswith("iElt=")]
    b1 = starts[hub] if hub < len(starts) else len(tl)
    for i in range(starts[hub - 1], b1):
        if tl[i].startswith("nMetPos="):
            return int(tl[i].split("=")[1].split()[0])
    raise ValueError(f"{path}: hub element {hub} carries no nMetPos")


def _am_from_deck(m, path, seg, belts, hub, aft_l, out_in):
    """The `am` struct for a deck that already holds the truss: copy it to out_in, load it, and read the beams from the
    engine (met_geom).  Body indices follow `belts`."""
    import shutil
    shutil.copyfile(path, out_in)
    _load(m, out_in)
    with session.quiet():
        g = m.met_geom()
    return dict(**{"in": out_in}, n_beams=int(g["n"]), src_pts=np.asarray(g["src_pts"], float),
                tgt_pts=np.asarray(g["tgt_pts"], float), src_elt=np.asarray(g["src_elt"], int),
                tgt_elt=np.asarray(g["tgt_elt"], int))


def _flat(res):
    """The arrays of the product dict as flat npz keys (merits_*, hole_*, seg_*, am_* flattened as MATLAB's record does)."""
    out = {}
    for k in ("met_in", "metopt_in"):               # a later stage finds the decks by these two names
        out[k] = np.array(str(res.get(k) or ""))
    for k in ("dedx", "dldx", "dldx_opt", "dwdx", "keep", "X", "Re", "Rl", "K", "dxde", "dxdl", "dwde", "dwdl",
              "bodies"):
        if res.get(k) is not None:
            out[k] = np.asarray(res[k])
    out["mc"] = np.array(res["mc"])
    out["rfd"] = np.array(res["rfd"])
    out["gate"] = np.array(res["gate"])
    for k, v in res["merits"].items():
        if k == "cmp":
            for q, c in enumerate(v, 1):
                out[f"merits_cmp_{q}_wem_met"] = np.array(c["wem_met"])
                out[f"merits_cmp_{q}_wem_all"] = np.array(c["wem_all"])
                out[f"merits_cmp_{q}_floor_frac_nt"] = np.array(c["floor_frac_nt"])
                out[f"merits_cmp_{q}_name"] = np.array(c["name"])
                out[f"merits_cmp_{q}_minsep"] = np.array(c.get("minsep", float("nan")))
        else:
            out["merits_" + k] = np.asarray(v)
    if res.get("hole") is not None:
        for k in ("r_hole", "r_cross", "margin"):
            out["hole_" + k] = np.asarray(res["hole"][k])
    out["seg_nseg"] = np.array(res["seg"]["nseg"])
    out["seg_seg_elts"] = np.array(res["seg"]["seg_elts"])
    for k in ("src_pts", "tgt_pts"):
        out["am_" + k] = np.asarray(res["am"][k])
    return out


def _save(res, pth):
    import scipy.io
    flat = _flat(res)
    np.savez(pth("_met.npz"), **flat)
    scipy.io.savemat(pth("_met.mat"), {k: (v if v.dtype.kind != "U" else str(v)) for k, v in flat.items()},
                     format="5", oned_as="column")
