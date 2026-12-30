"""Stage "simulate": the Python counterpart of `app/mmacos/design/runners/run_simulator.m`, less the movie.

The engine is put at exactly `model_size` through `engine_at` of `sensitivities.py` (the helper the other runners use), as MATLAB's
`macos.Session(model_size)` always initializes it: started at that size, or restarted at it when the session runs at another
(the caller's deck is then gone).

What is ported (line numbers are those of app/mmacos/design/runners/run_simulator.m; they are quoted again at each formula):
  the two-pass engine schedule (header 35-46, code 489-565, 680-798), the first wavefront correction with its Tikhonov
  ridge and its Gauss-Newton refinements (517-562), the metrology loop (567-653: estimator R_meas, controller, reset
  times with their own ridge), the exact Strehl (945-956), the per-frame linear prediction and the engine-vs-linear
  increment w_rel (655-670, 717-734), the engine beam-length cross-check l_rel (711-712), the summary and the outputs
  t, rms_wfe_unc, rms_wfe_corr, pv_wfe_unc, pv_wfe_corr, strehl_unc, strehl_corr, strehl_bb, u, u_full, u_hist, m_hist,
  table (814-829); the peak to valley beside each rms of a map (pv_, 940-943), the report's UNITS block
  (`runner_units.m`, called at 405-409) and the exit-pupil step (`harvest_exit_pupil.m`, taken after each load of the
  simulation deck, 839) with the report's "exit pupil" lines (483-485) and the fields `exit_pupil` and
  `baseline_vs_harvest_nm` (826-827).
NOT ported:
  * the movie: frames, GIF, draw_frame_ (687-689, 771-797, 999-1104), the PIX point-spread crop and display limits.
Ported with the grid channel (grid.py; run_simulator.m:364-374, 410-425, 578, 663-664, 860-869, 896, 915-916):
  * the grid-influence states g (`ts["g"]`, ng x T, og.channel_names order): the history is simulated on the grid-augmented
    deck (`grid_rx`, default the jac's record: og.rx_path), the only deck whose grid channels match the harvest's basis
    (engine l is then not available, as MATLAB's: "grid Rx: no metrology"); the figure-sensing block dmdgrid = [dldg; dedg]
    is made here by `compare.dmet_dfig` from the harvest's own influence basis `sgb` (410-425), or given as `dmdgrid=`.
    A jac with g states but no `sgb` raises (415-419).
  * the metrology response to the figure, dmdz = [dldz; dedz] (macos.design.dmet_dfig, 423-424): it is an INPUT here
    (`dmdz=`, from the compare stage); it is needed only when the history has figure states z AND (the loop senses the
    figure, or m_hist is wanted with its figure term).  Scenario A (rigid drift + metrology bias, z = 0) does not need
    it; scenario B (figure drift) with loop_senses_figure=False needs it only for the `m_hist` output: without it
    m_hist lacks the figure term and the report says so.
  * the point-spread functions: the PIX intensity panel (453-460, 714) is display only and is dropped.  The broadband
    Strehl `strehl_bb` (st_bb, 755: peak of the COMPOSE image over the nominal peak) IS ported: the binding's
    `compose(srf, wavelengths, npix, dx, dx_unit)` and `intensity(srf)` take the same inputs as the MATLAB calls
    (`pymacos.macos.compose`, `pymacos.macos.intensity`).  It costs three propagations per frame, so it is OFF by default
    (`broadband=False`: strehl_bb is NaN); `broadband=True` computes it as MATLAB does.

Differences to know:
  * MATLAB reads the Jacobians as cells per field (J.ox.per_field_dwdx{icf}) and the pixel map jnx from the nonzeros of
    the nominal wavefront w_nom_2d (318-319).  The Python harvest stores stacked rows with their (i, j) on the tiled
    canvas; the centre field's rows are taken, their tile offset removed, and the same (i, j) are the pixel map.  The
    Python harvest's rows are the engine's valid-ray mask.  The MATLAB record (`s4_ref.mat`) is read through its per-field
    cells and w_nom_2d.
  * macos.piston(J, 'remove') (311): per-field column mean over the finite rows, applied here when the harvest says
    'kept' (the Python harvest always keeps piston; the MATLAB one records ox_opd_piston).
  * the working directory of the load: MATLAB cd's to out_dir (387); here the Rx is loaded from its own folder (the
    deck's relative file names resolve there).
  * random numbers: `make_history` uses numpy's generator; MATLAB's rng(7) stream cannot be reproduced.
"""
import math
import os
import re
import time
import warnings

import numpy as np

from .. import session
from ..errors import DesignWarning
from .compare import _center_map_of, _center_mask, base_diff, load_jac_compare
from .compare import center_block as _compare_center_block
from .exit_pupil import harvest_exit_pupil, xp_text
from .sensitivities import engine_at

DOFN = ("Rx", "Ry", "Rz", "Tx", "Ty", "Tz")


# ====================================================================================== pure algebra (no engine)
def rms_(x):
    """app/mmacos/design/runners/run_simulator.m:927-929: sqrt(mean(x.^2)); 0 for an empty input."""
    x = np.asarray(x, float).ravel()
    return 0.0 if x.size == 0 else float(np.sqrt(np.mean(x * x)))


def pv_(x):
    """app/mmacos/design/runners/run_simulator.m:940-943: peak to valley of the same values an `rms_` is taken over; 0 for an empty
    input."""
    x = np.asarray(x, float).ravel()
    return 0.0 if x.size == 0 else float(np.max(x) - np.min(x))


_WAVE_M = {"none": 1.0, "m": 1.0, "cm": 1e-2, "mm": 1e-3, "um": 1e-6, "nm": 1e-9, "A": 1e-10, "in": 0.0254}


def wave_unit_to_metres(m):
    """Metres per WaveUnit of the loaded deck (the engine's CWM, `src/msmacosio.inc:601-627`; MATLAB's `wave_unit_to_m_`,
    app/mmacos/design/runners/run_simulator.m:958-970), from `sys_units()`."""
    return _WAVE_M[m.sys_units()[1]]


def strehl_opd(dW, cwm, wvl0):
    """strehl_opd_ (945-956): exact aperture Strehl from the OPD deviation, S = |<exp(i 2 pi W / lambda)>|^2 over the
    finite pixels.  dW is in SI metres (opd * cbm); lambda (wvl0) is in WaveUnits, `cwm` metres per WaveUnit, so
    W/lambda = dW / (cwm * wvl0).  As MATLAB's (954), the wavelength is taken in metres
    (`wvl0_m = wvl0 * wave_unit_to_m_()`, run_simulator.m:450), so
    the exponent is right whatever the deck's BaseUnits and WaveUnits are.  Empty input gives 1 (955)."""
    dW = np.asarray(dW, float)
    w = dW[np.isfinite(dW)] / (cwm * wvl0)
    if w.size == 0:
        return 1.0
    a = np.abs(np.mean(np.exp(1j * 2 * np.pi * w)))
    return float(a * a)


def ridge_factory(Bu, tol):
    """Tikhonov-ridge inverse of the control columns (524-531):
         [Us, S, Vs] = svd(Bu, 'econ');  sv = diag(S);  lam = tol * max(sv);
         ridge_ = @(w) -Vs * ((sv ./ (sv.^2 + lam^2)) .* (Us' * w))
    Returns (ridge, sv, lam); ridge(w) = u with u = -V diag(sv/(sv^2+lam^2)) U' w."""
    Us, sv, Vt = np.linalg.svd(np.asarray(Bu, float), full_matrices=False)
    lam = float(tol) * float(sv.max())
    f = sv / (sv * sv + lam * lam)

    def ridge(w):
        return -(Vt.T @ (f * (Us.T @ np.asarray(w, float))))
    return ridge, sv, lam


def auto_state_prior(X):
    """state_prior 'auto' (595-602): sig_x = std(X - X(:,1), 0, 2) (N-1 normalisation); fl = max(sig_x)*1e-3 + 1e-15;
    sig_x = max(sig_x, fl)."""
    X = np.asarray(X, float)
    sig_x = np.std(X - X[:, :1], axis=1, ddof=1) if X.shape[1] > 1 else np.zeros(X.shape[0])
    fl = sig_x.max() * 1e-3 + 1e-15
    return np.maximum(sig_x, fl)


def estimator_gain(dmdx, sig_m, sig_x):
    """BLUE gain (the weighted least-squares estimator, equation 11 of the RBCS algorithms note; run_simulator.m:594-609):
         Ni = 1 ./ sig_m.^2;  Rxi = 1 ./ sig_x.^2;  HtNi = dmdx' .* Ni.';
         Rmeas = (HtNi * dmdx + diag(Rxi)) \\ HtNi
    i.e. R_meas = (H' N^-1 H + Rx^-1)^-1 H' N^-1, shape (ndof, nmet)."""
    H = np.asarray(dmdx, float)
    sm = np.asarray(sig_m, float)
    sx = np.asarray(sig_x, float)
    Ni = 1.0 / (sm * sm)
    Rxi = 1.0 / (sx * sx)
    HtNi = H.T * Ni[None, :]
    return np.linalg.solve(HtNi @ H + np.diag(Rxi), HtNi)


def sigma_m_from(meas_noise, nmet, nl):
    """meas_noise (587-593): scalar -> all rows; [sigma_l sigma_e] -> nl rows then nmet-nl rows."""
    mn = np.atleast_1d(np.asarray(meas_noise, float))
    if mn.size == 1:
        return mn[0] * np.ones(nmet)
    if mn.size != 2:
        raise ValueError("run_simulator: meas_noise is scalar or [sigma_l sigma_e]")
    return np.r_[mn[0] * np.ones(nl), mn[1] * np.ones(nmet - nl)]


def control_step(Uprev, dx_est, ucols, kp, rho):
    """Controller (622-624): Uh(:,t) = Uh(:,t-1); Uh(ucols,t) = Uh(ucols,t-1) - (kp/(1+rho)) * dx_est(ucols)."""
    U = np.array(Uprev, float, copy=True)
    U[ucols] = U[ucols] - (kp / (1.0 + rho)) * np.asarray(dx_est, float)[ucols]
    return U


def reset_frames(reset_times, dt, wof, T):
    """615-616: reset_fr = unique(round(times/dt)); keep wof < fr <= T (MATLAB round: half away from zero)."""
    r = np.floor(np.asarray(reset_times, float) / dt + 0.5).astype(int)
    r = np.unique(r)
    return r[(r > wof) & (r <= T)]


def metrology_loop(X, U, Uh, wof, ucols, Rmeas, msense, wlin, ridge_reset, kp, rho, reset_fr):
    """The metrology loop of [3b] (617-635), frames 1-based as MATLAB (column t-1 of the arrays):
         Uh(:, 1:wof-1) = 0;  m_ref = msense_(wof, U);
         for t = wof+1:T
             Ms(:,t) = msense_(t, Uh(:,t-1)) - m_ref;  dx_est = Rmeas*Ms(:,t);
             Uh(:,t) = Uh(:,t-1);  Uh(ucols,t) = Uh(ucols,t-1) - (kp/(1+rho))*dx_est(ucols);
             if any(t == reset_fr)
                 Uh(ucols,t) = Uh(ucols,t) + ridge_reset_(wlin_(t));  m_ref = msense_(t, Uh(:,t));
    msense(t, Ucol) -> sensed measurement; wlin(t, Uh) -> the linear wavefront vector (911-919, which reads the
    CURRENT Uh); ridge_reset(w) -> command update.  Uh is changed in place; returns (Uh, Ms)."""
    T = Uh.shape[1]
    Ms = np.zeros((Rmeas.shape[1], T))
    Uh[:, :wof - 1] = 0.0
    m_ref = msense(wof, U)
    for t in range(wof + 1, T + 1):
        Ms[:, t - 1] = msense(t, Uh[:, t - 2]) - m_ref
        dx_est = Rmeas @ Ms[:, t - 1]
        Uh[:, t - 1] = control_step(Uh[:, t - 2], dx_est, ucols, kp, rho)
        if t in set(int(f) for f in reset_fr):
            Uh[ucols, t - 1] = Uh[ucols, t - 1] + ridge_reset(wlin(t, Uh))
            m_ref = msense(t, Uh[:, t - 1])
    return Uh, Ms


# ====================================================================================== Jacobian input
def _names(a):
    return [str(x) for x in np.atleast_1d(a).ravel()]


_REF_LEG = {"dwdx": ("ox", "per_field_dwdx"), "dwdz": ("oz", "per_field_dwdz"), "dwdgrid": ("og", "per_field_dwdg")}


def center_block(jac, leg="dwdx", piston="remove", cbm=1.0):
    """The centre field's block of a harvest, as run_simulator reads J.ox.per_field_dwdx{icf} / J.oz.per_field_dwdz{icf}
    (316-319, 664).  `jac` is
      * a `run_sensitivities` result (dict, keys dwdx_J ...) or the path of its `<name>_sens.npz`;
      * MATLAB's record `tests/design/ref/chain/s4_ref.mat` (flattened by `chain_ref_export.m`: ox_per_field_dwdx_<k>,
        ox_per_field_w_nom_2d_<k>, ox_field_names, ox_channel_names, ox_trans_output, ox_opd_piston; oz_ likewise).
    Returns dict B (rows x cols, translation columns per SI metre when leg == 'dwdx': macos.dwdx_trans_per_metre,
    piston removed per `piston`), names, ri, ci (0-based pixel indices) and `tile` (row, col offsets in tiles; None for
    the reference file, whose cells are per-field canvases), size (canvas size or None)."""
    if piston not in ("remove", "keep"):
        raise ValueError("piston must be 'remove' or 'keep'")
    if isinstance(jac, (str, os.PathLike)):
        p = str(jac)
        if p.endswith(".npz"):
            from .sensitivities import load_npz
            jac = load_npz(p)
        else:
            return _center_ref(p, leg, piston, cbm)
    key = leg
    if key + "_J" not in jac:
        raise ValueError(f"jac holds no {key}_J")
    fn = _names(jac[key + "_field_names"])
    if "C" not in fn:
        raise ValueError("run_simulator: jac has no center field 'C'")
    icf = fn.index("C")
    rf = np.asarray(jac[key + "_row_field"], int)
    sel = rf == icf
    B = np.asarray(jac[key + "_J"], float)[sel]
    names = _names(jac[key + "_names"])
    if leg == "dwdx" and str(jac.get("meta", {}).get("trans_output", "base")) == "base":
        for k, nm in enumerate(names):
            if nm.endswith((" Tx", " Ty", " Tz")):
                B[:, k] = B[:, k] / cbm                      # macos.dwdx_trans_per_metre (default 'base' harvest)
    already = str(jac.get("meta", {}).get("piston", "keep")) in ("remove", "removed")
    if piston == "remove" and not already:
        B = B - B.mean(axis=0, keepdims=True)                # macos.piston, remove_rows_: minus the column mean
    ft = np.atleast_2d(np.asarray(jac[key + "_field_table"], float))
    tile = (int(ft[icf, 2]), int(ft[icf, 3]))
    return dict(B=B, names=names, ri=np.asarray(jac[key + "_i"], np.int64)[sel] - 1,
                ci=np.asarray(jac[key + "_j"], np.int64)[sel] - 1, tile=tile, size=None,
                w0=np.asarray(jac[key + "_w0"], float)[sel])


def _center_ref(path, leg, piston, cbm):
    import scipy.io
    var, pn = _REF_LEG[leg]
    head = scipy.io.loadmat(path, squeeze_me=True, variable_names=[f"{var}_field_names", f"{var}_channel_names",
                                                                   f"{var}_trans_output", f"{var}_opd_piston"])
    fn = _names(head[f"{var}_field_names"])
    if "C" not in fn:
        raise ValueError("run_simulator: jac has no center field 'C'")
    k = fn.index("C") + 1
    M = scipy.io.loadmat(path, squeeze_me=True, variable_names=[f"{var}_{pn}_{k}", f"{var}_per_field_w_nom_2d_{k}"])
    B = np.asarray(M[f"{var}_{pn}_{k}"], float)
    w = np.asarray(M[f"{var}_per_field_w_nom_2d_{k}"], float)
    idx = np.flatnonzero(w.ravel(order="F"))                  # find(): column-major (app/mmacos/src/+macos/m2v.m:19)
    ri, ci = idx % w.shape[0], idx // w.shape[0]
    names = _names(head[f"{var}_channel_names"])
    if B.shape[0] != idx.size:
        raise ValueError(f"reference block has {B.shape[0]} rows, w_nom has {idx.size} nonzeros")
    if leg == "dwdx" and str(head.get(f"{var}_trans_output", "si")) == "base":
        for q, nm in enumerate(names):
            if nm.endswith((" Tx", " Ty", " Tz")):
                B[:, q] = B[:, q] / cbm
    already = str(head.get(f"{var}_opd_piston", "kept")) == "removed"
    if piston == "remove" and not already:
        B = B - B.mean(axis=0, keepdims=True)
    return dict(B=B, names=names, ri=ri.astype(np.int64), ci=ci.astype(np.int64), tile=None, size=w.shape, w0=None)


def grid_info(jac):
    """(sgb, grid deck) recorded with a harvest: the sensitivity file / dict of `run_sensitivities` (dwdgrid_sgb_*, meta
    grid_deck) or MATLAB's record s4_ref.mat (og_sgb_*, og_rx_path); (None, "") when it records none."""
    from . import grid as _grid
    if isinstance(jac, (str, os.PathLike)) and not str(jac).endswith(".npz"):
        import scipy.io
        M = scipy.io.loadmat(str(jac), squeeze_me=True, variable_names=["og_rx_path"])
        return _grid.sgb_from_ref(str(jac)), str(M.get("og_rx_path", ""))
    if isinstance(jac, (str, os.PathLike)):
        from .sensitivities import load_npz
        jac = load_npz(str(jac))
    return _grid.sgb_from_arrays(jac), str(jac.get("meta", {}).get("grid_deck", "") or "")


def dwdx_cols(B, names, bodies):
    """dwdx_cols_ (1106-1126): the bodies' 6 DOF columns in [Rx Ry Rz Tx Ty Tz] order; a body with a missing channel
    leaves its remaining columns zero and is returned in `nochan`."""
    nb = len(bodies)
    out = np.zeros((B.shape[0], 6 * nb))
    nochan = []
    for b, e in enumerate(bodies):
        for d, dn in enumerate(DOFN):
            lab = f"Elt {int(e)} {dn}"
            if lab not in names:
                nochan.append(int(e))
                break
            out[:, b * 6 + d] = B[:, names.index(lab)]
    return out, sorted(set(nochan))


def _local_pixels(blk, N):
    """Pixel indices (0-based) in the engine's N x N canvas: remove the tile offset of the stacked harvest."""
    if blk["tile"] is None:
        if blk["size"] != (N, N):
            raise ValueError(f"run_simulator: jac canvas {blk['size']} vs engine {(N, N)} -- ngridpts must match")
        return blk["ri"], blk["ci"]
    tr, tc = blk["tile"]
    ri, ci = blk["ri"] - tr * N, blk["ci"] - tc * N
    if ri.min() < 0 or ci.min() < 0 or ri.max() >= N or ci.max() >= N:
        raise ValueError(f"run_simulator: jac rows lie outside one {N} x {N} tile -- ngridpts must match the harvest")
    return ri, ci


def zmap(col, ri, ci, N):
    """zmap_ (980-987): scatter a column onto a zeros canvas."""
    D = np.zeros((N, N))
    D[ri, ci] = col
    return D


# ====================================================================================== the engine side
def _opd_state(m, wf_elt):
    """m.trace(wf_elt); W = m.opd(); mask = m.opd_mask()  (441-442)."""
    with session.quiet():
        m.trace_rays(int(wf_elt))
        W = np.array(m.opd(), float, copy=True)
        mk = np.array(m.opd_mask(), bool, copy=True)
    return W, mk


def harvest_opd_ref(J_all, who="run_simulator"):
    """harvest_opd_ref_ (run_simulator.m:1153-1176): the OPD reference the Jacobian was harvested at (`load_jac_compare`'s channel
    dictionaries, the rigid-body leg first).  MATLAB: a harvest that records none (`isfield(J.ox, 'opd_ref')` false or the text
    empty) warns `<who>:opd_ref_unrecorded` and is read at the engine's default 'chief'; a dwdz or dwdgrid leg at another
    reference than the rigid-body leg warns `<who>:opd_ref_mismatch`, and the rigid-body leg's reference is used."""
    ref = J_all["x"].get("opd_ref") or ""
    if not ref:
        warnings.warn(DesignWarning(who + ":opd_ref_unrecorded", "%s: the jac records no OPD reference (harvested before "
                                    "2026-10-26) -- reading the engine at its default, 'chief'; re-harvest if it ran at "
                                    "'mean'" % who))
        ref = "chief"
    for leg_ in (J_all.get("z"), J_all.get("grid")):
        if leg_ is not None and leg_.get("opd_ref") and leg_["opd_ref"] != ref:
            warnings.warn(DesignWarning(who + ":opd_ref_mismatch", "%s: dwdx harvested at '%s' but a dwdz/dwdgrid leg at "
                                        "'%s' -- reading the engine at '%s'; regenerate the Jacobian with one reference"
                                        % (who, ref, leg_["opd_ref"], ref)))
    return ref


def _load_rx(m, path, opd_ref, ngridpts):
    """load_sim_rx_ (835-838, without the exit-pupil step: `_load_sim_rx`): load, put the deck on the harvest's OPD reference, the
    ray-grid override."""
    from . import met
    with met._in_dir(os.path.dirname(os.path.abspath(path))):
        met._load(m, path)
    if opd_ref and m.opd_ref() != opd_ref:                    # set_opd_ref_ (1178-1182)
        m.opd_ref(opd_ref)
    if ngridpts:
        with session.quiet():
            m.src_sampling(int(ngridpts))


def _load_sim_rx(m, path, opd_ref, ngridpts, ox):
    """load_sim_rx_ (835-839): `_load_rx`, then the exit-pupil step (`harvest_exit_pupil`, `exit_pupil.py`) with the harvest's
    stamps `ox`, so that the engine reads the wavefront on the sphere the harvest read it on.  Returns the step's verdict:
    'finder' | 'file' | 'file (...)'."""
    _load_rx(m, path, opd_ref, ngridpts)
    return harvest_exit_pupil(m, ox, "run_simulator", path)


def _channels(m, X, Z, bodies, ucols, wfc, zdef_names):
    """The state channels of load_sim_rx_ (840-859): one RigidBodyChannel per row of X that ever moves (plus the control
    columns when wfc), one MonZernChannel per row of Z that ever moves.  Returns (chx, chz) lists of (row, channel)."""
    from .drivers import channels as ch
    xrows = sorted(set(np.flatnonzero(np.any(X != 0, axis=1)).tolist()))
    if wfc:
        xrows = sorted(set(xrows) | set(int(u) for u in ucols))
    chx = []
    for r in xrows:
        kb, d = r // 6, r % 6
        chx.append((r, ch.RigidBodyChannel(m, int(bodies[kb]), d)))
    chz = []
    if Z is not None:
        for r in np.flatnonzero(np.any(Z != 0, axis=1)).tolist():
            tok = re.match(r"^Elt (\d+) MonZern(\d+)$", zdef_names[r])
            if not tok:
                raise ValueError(f"run_simulator: unexpected z channel {zdef_names[r]}")
            chz.append((r, ch.MonZernChannel(m, int(tok.group(1)), int(tok.group(2)))))
    return chx, chz


def _grid_state_channels(m, G, gnames, sgb):
    """load_sim_rx_ (860-869): one GridChannel per row of G that ever moves, matched BY NAME in the basis' channel list
    (grid_channels(m, sgb)).  Returns a list of (row, channel)."""
    from . import grid as _grid
    gch = _grid.grid_channels(m, sgb)
    names_g = [c.name for c in gch]
    out = []
    for r in np.flatnonzero(np.any(G != 0, axis=1)).tolist():
        if gnames[r] not in names_g:
            raise ValueError(f"run_simulator: sgb lacks channel {gnames[r]}")
        out.append((r, gch[names_g.index(gnames[r])]))
    return out


def _restore(chs):
    for _, c in chs:
        c.restore()


# ====================================================================================== the runner
def run_simulator(seg_in, hx, jac, met, ts, out_dir, name, *, wfc=True, wfc_on_frame=1, met_loop=True,
                  loop_senses_figure=True, meas_bias=None, meas_noise=(1e-12, 1e-9), state_prior="auto",
                  ctrl_gain=0.5, ctrl_reg=0.0, wfc_reset_times=(), wfc_reset_tol=None, wfc_iters=3, control=None,
                  wfc_tol=1e-3, met_rx=None, ngridpts=None, model_size=512, piston="remove", broadband=False,
                  wavelengths=None, npix=128, pix_dx=0.0, psf_elt=-1, dmdz=None, use_opt=None, verbose=True,
                  grid_rx=None, dmdgrid=None):
    """Port of app/mmacos/design/runners/run_simulator.m (see the module docstring).  Option names and defaults as MATLAB's
    (header 70-217).  The engine is put at exactly `model_size` through `engine_at`, as MATLAB's `macos.Session`.

    seg_in   the deck of the segmentation stage (its existence is checked, as 277-278, and it is loaded to rebuild the segment frames when `dmdgrid` is made);
    hx       its SegMirMaker Hx.m sidecar (edge sensors, 320-328);
    jac      a `run_sensitivities` harvest (dict or <name>_sens.npz; needs dwdx, and dwdz when ts has z) or MATLAB's record
             s4_ref.mat (see center_block);
    met      a `run_met` `<name>_met.npz` (or its dict) or MATLAB's record s5_ref.mat: needs bodies, dldx, the
             segment count (seg_nseg), and optionally dldx_opt / metopt_in;
    ts       dict(dt=, x= (6*nb x T), z= (nz x T, jac oz row order), g= absent or zero): the history of the header (56-68);
    met_rx   the deck the engine runs (MATLAB: M.metopt_in if that file exists, else M.met_in, 295-308).  A Python met
             npz records neither: pass it, or it defaults to the .in beside the npz with the same stem;
    use_opt  take dldx_opt (the optimized truss, 301-303) instead of dldx; default: only when the met record names a
             metopt_in that exists (the MATLAB rule);
    grid_rx  the grid-augmented deck of a history with grid states (default: the jac's record, og.rx_path; :364-374);
    dmdgrid  (nmet x ng) metrology response to the grid states (default: made here by dmet_dfig from the jac's sgb)
    dmdz     (nmet x nz) metrology response to the figure modes (= [dldz; dedz] of the compare stage, 423-424);
             see the module docstring for when it is needed;
    broadband  compute strehl_bb with compose (off by default: three propagations per frame).
    Each rms is that of ONE map, the wavefront's change from the baseline at the centre field over the rays both traces pass
    (nm; the mean removed under piston='remove'), and has its peak to valley beside it, over the same rays (pv_wfe_unc,
    pv_wfe_corr, the table's pv_unc_nm and pv_corr_nm).
    Writes <out_dir>/<name>_sim_report.txt, <name>_sim.npz and <name>_sim.mat (scipy, MATLAB v5/v7 level); returns the
    dict of artefacts (the keys of `art`, 814-829, with `units`, `exit_pupil` and `baseline_vs_harvest_nm`)."""
    t_start = time.time()
    for p, w in ((seg_in, "seg_in"), (hx, "hx")):
        if not os.path.isfile(p):
            raise FileNotFoundError(f"run_simulator: {w} {p} not found")                # 277-278
    if piston not in ("remove", "keep"):
        raise ValueError("piston must be 'remove' or 'keep'")
    out_dir = os.path.abspath(out_dir)
    os.makedirs(out_dir, exist_ok=True)
    pth = lambda suf: os.path.join(out_dir, name + suf)                                 # noqa: E731
    log = open(pth("_sim_report.txt"), "w")

    def say(s):
        log.write(s)
        if verbose:
            print(s, end="", flush=True)
    try:
        return _run(say, seg_in, hx, jac, met, ts, out_dir, name, pth, wfc, wfc_on_frame, met_loop,
                    loop_senses_figure, meas_bias, meas_noise, state_prior, ctrl_gain, ctrl_reg, wfc_reset_times,
                    wfc_reset_tol, wfc_iters, control, wfc_tol, met_rx, ngridpts, model_size, piston, broadband,
                    wavelengths, npix, pix_dx, psf_elt, dmdz, use_opt, t_start, grid_rx, dmdgrid)
    finally:
        log.close()


def _load_met(met):
    """met_struct_ (1128-1138) for a `run_met` npz / dict or the record s5_ref.mat; returns a dict with bodies, dldx,
    dldx_opt (or None), nseg, met_in, metopt_in (strings or '')."""
    base = None
    if isinstance(met, (str, os.PathLike)):
        p = str(met)
        base = os.path.splitext(p)[0]
        if p.endswith(".npz"):
            z = np.load(p, allow_pickle=True)
            M = {k: z[k] for k in z.files}
        else:
            import scipy.io
            M = scipy.io.loadmat(p, squeeze_me=True)
    else:
        M = dict(met)
    for f in ("dldx", "bodies"):
        if f not in M:
            raise ValueError(f"run_simulator: met struct lacks {f}")                    # 1136
    nseg = M.get("seg_nseg", M.get("nseg"))
    if nseg is None and isinstance(M.get("seg"), dict):                  # the dict `run_met` returns keeps it nested
        nseg = M["seg"].get("nseg")
    if nseg is None:
        raise ValueError("run_simulator: met struct lacks seg_nseg")
    dldx_opt = M.get("dldx_opt")
    return dict(bodies=np.atleast_1d(M["bodies"]).astype(int), dldx=np.asarray(M["dldx"], float),
                dldx_opt=None if dldx_opt is None or np.size(dldx_opt) == 0 else np.asarray(dldx_opt, float),
                nseg=int(np.asarray(nseg).ravel()[0]), met_in=str(M.get("met_in", "") or ""),
                metopt_in=str(M.get("metopt_in", "") or ""), base=base)


def _run(say, seg_in, hx, jac, met, ts, out_dir, name, pth, wfc, wof_opt, met_loop, loop_senses_figure, meas_bias,
         meas_noise, state_prior, kp, rho, reset_times, reset_tol, wfc_iters, control, wfc_tol, met_rx, ngridpts,
         model_size, piston, broadband, wavelengths, npix, pix_dx, psf_elt, dmdz, use_opt, t_start, grid_rx=None, dmdgrid=None):
    from . import met as metmod
    from .met_layout import edge_sensors
    say(f"==== run_simulator: {seg_in} ====\n")
    # ---- [0] ingest (292-384)
    M = _load_met(met)
    nseg, bodies = M["nseg"], M["bodies"]
    nb = len(bodies)
    dldx = M["dldx"]
    rx_met = met_rx
    if rx_met is None:
        if M["metopt_in"] and os.path.isfile(M["metopt_in"]):
            rx_met = M["metopt_in"]
            if (use_opt is None or use_opt) and M["dldx_opt"] is not None:
                dldx = M["dldx_opt"]
        elif M["met_in"] and os.path.isfile(M["met_in"]):
            rx_met = M["met_in"]
        elif M["base"] and os.path.isfile(M["base"] + ".in"):
            rx_met = M["base"] + ".in"
        else:
            raise ValueError("run_simulator: no met Rx: pass met_rx=")
    if use_opt and M["dldx_opt"] is not None:
        dldx = M["dldx_opt"]
    if not os.path.isfile(rx_met):
        raise FileNotFoundError(f"run_simulator: met Rx {rx_met} not found")              # 308
    rx_met = os.path.abspath(rx_met)
    nl = dldx.shape[0]
    es = edge_sensors(hx)
    if not np.any(es["axis"] > 0):
        raise ValueError("run_simulator: legacy Hx (no MeasAxis/SensorPos)")               # 321-322
    # the time series (335-362)
    dt = float(ts.get("dt", 1.0))
    X = ts.get("x")
    Z = ts.get("z")
    G = ts.get("g")
    G = None if G is None or np.size(G) == 0 else np.asarray(G, float)
    X = None if X is None or np.size(X) == 0 else np.asarray(X, float)
    Z = None if Z is None or np.size(Z) == 0 else np.asarray(Z, float)
    T = max(0 if X is None else X.shape[1], 0 if Z is None else Z.shape[1], 0 if G is None else G.shape[1])
    if T <= 0:
        raise ValueError("run_simulator: ts has no frames (provide ts.x / ts.z)")          # 343
    if X is None:
        X = np.zeros((6 * nb, T))
    if X.shape != (6 * nb, T):
        raise ValueError(f"run_simulator: ts.x must be {6 * nb} x {T} (6*nb x T, met-body order)")
    use_z = Z is not None and bool(np.any(Z != 0))
    if use_z and Z.shape[1] != T:
        raise ValueError("run_simulator: ts.z has a different number of frames than ts.x")
    use_g = G is not None and bool(np.any(G != 0))                                        # 350
    if use_g and G.shape[1] != T:
        raise ValueError("run_simulator: ts.g has a different number of frames than ts.x")
    # the Jacobians (310-319)
    cbm_deck = metmod._cbm_from_deck(rx_met)
    Jx = center_block(jac, "dwdx", piston, cbm_deck)
    Jz = center_block(jac, "dwdz", piston, cbm_deck) if use_z else None
    Jg = sgb = None
    sim_rx = rx_met
    if use_g:                                                                             # 350, 364-374
        try:
            Jg = center_block(jac, "dwdgrid", piston, cbm_deck)
        except (ValueError, KeyError):
            raise ValueError("run_simulator: ts.g given but jac has no og (dwdgrid)") from None
        sgb, jrx = grid_info(jac)
        if not sgb or not sgb.get("seg"):
            raise ValueError("run_simulator: og carries no sgb influence basis -- re-harvest with this package's "
                             "run_sensitivities (the basis is part of the Jacobian)")      # 415-419
        sim_rx = str(grid_rx) if grid_rx else jrx
        if not sim_rx or not os.path.isfile(sim_rx):
            raise FileNotFoundError(f"run_simulator: grid-augmented Rx '{sim_rx}' not found")
        sim_rx = os.path.abspath(sim_rx)
    J_all = load_jac_compare(jac)                                           # the harvest's stamps, as run_compare reads them
    ox = J_all["x"]
    opd_ref = harvest_opd_ref(J_all)                                         # 312
    Bc, nochan = dwdx_cols(Jx["B"], Jx["names"], bodies)
    control = np.arange(min(nseg + 1, nb)) if control is None else np.asarray(control, int) - 1   # 330; 1-based in
    if wfc and any(int(bodies[c]) in nochan for c in control):
        raise ValueError("run_simulator: a control body has no dwdx channels -- not actuatable")  # 331-332
    ucols = np.array([c * 6 + d for c in control for d in range(6)], int)               # 333
    if use_z:
        if Z.shape[0] != len(Jz["names"]):
            raise ValueError(f"run_simulator: ts.z must be {len(Jz['names'])} x {T} (oz.channel_names order)")
    if use_g:
        if G.shape[0] != len(Jg["names"]):
            raise ValueError(f"run_simulator: ts.g must be {len(Jg['names'])} x {T} (og.channel_names order)")
    say(f"[0] {nb} bodies ({nseg} segments), T = {T} frames, dt = {dt:g} s\n"
        f"    states: x {X.shape[0]}x{X.shape[1]}{', z %dx%d' % Z.shape if use_z else ''}"
        f"{', g %dx%d' % G.shape if use_g else ''};  sim Rx {sim_rx}\n")
    say(f"    OPD reference {opd_ref} (the harvest's), piston {'removed' if piston == 'remove' else 'kept'} on both sides\n")
    if nochan:
        say(f"    NOTE: no dwdx channels for element(s) {nochan} -- zero linear w columns\n")

    # ---- [1] met-Rx ingest (386-431)
    m = engine_at(model_size)
    _load_rx(m, rx_met, opd_ref, ngridpts)
    with session.quiet():
        ok, cbm = m.lib.api.base_unit_to_metres()
    cbm = float(cbm) if ok else cbm_deck
    dedx = np.zeros((es["nmeas"], 6 * nb))
    dedx[:, :6 * nseg] = es["dedx"]                                                       # 327-328
    for s in range(nseg):
        dedx[:, s * 6:s * 6 + 3] = dedx[:, s * 6:s * 6 + 3] * cbm                         # 393-395
    Bc = Bc * cbm                                                                         # 402
    # the report states the units its numbers are in (runner_units, 404-409)
    units, ulines = runner_units(m, cbm, [("inputs", "ts.x rad and m; ts.z, ts.g BaseUnits of the surface; meas_noise, "
                                                     "state_prior SI; wavelengths in WaveUnits")], rx_met)
    for ln in ulines:
        say(ln + "\n")
    dmdx = np.vstack([dldx, dedx])                                                        # 426
    nmet = dmdx.shape[0]
    if meas_bias is not None:
        meas_bias = np.asarray(meas_bias, float)
        if meas_bias.shape != (nmet, T):
            raise ValueError(f"run_simulator: meas_bias must be {nmet} x {T} (nmet x T)")  # 427-431
    dmz = None
    if use_z and dmdz is not None:
        dmz = np.asarray(dmdz, float)
        if dmz.shape != (nmet, Z.shape[0]):
            raise ValueError(f"run_simulator: dmdz must be {nmet} x {Z.shape[0]}")
    dmg = None
    if use_g:                                                                             # 410-425
        if dmdgrid is not None:
            dmg = np.asarray(dmdgrid, float)
            if dmg.shape != (nmet, G.shape[0]):
                raise ValueError(f"run_simulator: dmdgrid must be {nmet} x {G.shape[0]}")
        else:
            from . import compare as _cmp
            with metmod._in_dir(os.path.dirname(os.path.abspath(seg_in))):
                seg = metmod.seg_from_rx(m, seg_in, hx=hx)
            _load_rx(m, rx_met, opd_ref, ngridpts)
            with session.quiet():
                gmet = m.met_geom()
            df = _cmp.dmet_dfig(seg, es, gmet, g_names=Jg["names"], sgb=sgb, unit_to_m=cbm)
            dmg = np.vstack([df["dldg"], df["dedg"]])
    fig_in_loop = use_z and dmz is None
    if fig_in_loop and wfc and met_loop and loop_senses_figure:
        raise ValueError("run_simulator: the history has figure states z and the loop senses the figure: dmdz "
                         "(compare stage) is needed (module docstring)")

    # ---- [2] baseline (433-487)
    zn = Jz["names"] if use_z else None
    xp_how = _load_sim_rx(m, sim_rx, opd_ref, ngridpts, ox)                               # 437: load_sim_rx_
    chx, chz = _channels(m, X, Z if use_z else None, bodies, ucols, wfc, zn)
    chg = _grid_state_channels(m, G, Jg["names"], sgb) if use_g else []
    n_elt = int(m.num_elt())
    wf_elt = n_elt - 1                                                                    # 439
    psf = n_elt if psf_elt < 1 else int(psf_elt)
    Wb, maskb = _opd_state(m, wf_elt)                                                     # 441-442
    N = Wb.shape[0]
    _, ii_h, jj_h = _compare_center_block(ox, N, False)             # the centre field's pixels on the engine canvas
    pix_x = _local_pixels(Jx, N)
    pix_z = _local_pixels(Jz, N) if use_z else None
    Bz = Jz["B"] if use_z else None
    pix_g = _local_pixels(Jg, N) if use_g else None
    Bg = Jg["B"] if use_g else None
    engine_l, l0b = False, None
    try:
        if not use_g:                                                                     # 445: no met blocks on the grid Rx
            l0 = metmod.met_l(m)
            if l0.size == nl:
                engine_l, l0b = True, l0                                                  # 445-447
    except Exception:                                                                     # noqa: BLE001
        engine_l = False
    with session.quiet():
        wvl0 = float(m.src_wvl())                                                         # 449
        cwm = wave_unit_to_metres(m)
    wband = np.asarray(wavelengths, float) if wavelengths is not None and np.size(wavelengths) else wvl0 * np.array(
        [0.97, 1.0, 1.03])                                                                # 451-452
    c0max = None
    with session.quiet():
        P0 = m.intensity(psf)                        # 453: also populates dxElt, which dx_at reads
        p0max = float(np.max(P0))
        if not p0max > 0:
            raise ValueError(f"run_simulator: nominal psf is empty at elt {psf}")         # 459-460
        if pix_dx <= 0:
            pix_dx = float(m.dx_at(psf, "m"))                                             # 454-455
        if broadband:
            C0 = m.compose(psf, list(wband), int(npix), float(pix_dx))                    # 456
            m.src_wvl(wvl0)                                                               # 457
    if broadband:
        c0max = float(np.max(C0))
        if not c0max > 0:
            raise ValueError(f"run_simulator: nominal psf is empty at elt {psf}")         # 459-460
    say("[1] baseline on %s: %d rays in pupil; psf @ elt %d, peak %.3g;\n    COMPOSE band [%s] WaveUnits, %d px @ %.3g um;%s "
        "engine l %s\n" % (sim_rx, int(maskb.sum()), psf, p0max, " ".join("%g" % v for v in wband), int(npix), pix_dx * 1e6,
                           "" if engine_l else " (grid Rx: no metrology)",
                           "cross-checked (corrected leg)" if engine_l else "model-only"))      # 464-469
    W0j = _center_map_of(ox, ii_h, jj_h, Wb.shape)                                        # 470
    base_vs_harvest = np.array([np.nan, np.nan])
    if W0j.shape == Wb.shape:                                                             # 472-482
        # the engine's baseline against the map the harvest recorded for the centre field: the two agree when both are
        # read on the same sphere
        bcm = maskb & _center_mask(ox, None, ii_h, jj_h, Wb.shape)
        base_vs_harvest = base_diff(Wb, W0j, bcm, cbm)                                    # nm, [rms, PV]
    say("    exit pupil: %s; engine baseline less the harvest's nominal map:\n    %.3g nm rms, %.3g nm PV (mean removed)\n"
        % (xp_text(xp_how), base_vs_harvest[0], base_vs_harvest[1]))                      # 483-485
    say(f"[2] channels in motion: {len(chx)} rigid, {len(chz)} zernike, {len(chg)} grid\n")

    def engine_delta(t_, Uadd):
        """engine_delta_ (873-883): apply the state of frame t_ (1-based) + control, trace, the deviation in SI metres."""
        for r, c in chx:
            c.apply(float(X[r, t_ - 1] + Uadd[r]))
        for r, c in chz:
            c.apply(float(Z[r, t_ - 1]))
        for r, c in chg:
            c.apply(float(G[r, t_ - 1]))
        W_, mk_ = _opd_state(m, wf_elt)
        dW = np.full(Wb.shape, np.nan)
        mk = maskb & mk_
        dW[mk] = (W_[mk] - Wb[mk]) * cbm                                                  # 881
        if piston == "remove":
            dW[mk] = dW[mk] - dW[mk].mean()                                               # 882
        return dW

    def wvec(dW):
        """wvec_ (886-890): a dW map as a vector on the jac pixels (non-finite -> 0)."""
        v = dW[pix_x]
        return np.where(np.isfinite(v), v, 0.0)

    # ---- [3] pass 1 uncorrected + first correction (489-565)
    tv = np.arange(T + 1) * dt
    rms_unc = np.zeros(T + 1)
    pv_unc = np.zeros(T + 1)
    st_unc = np.ones(T + 1)
    st_bb = np.full(T + 1, np.nan)
    dWu_hist = [None] * T
    U = np.zeros(6 * nb)
    wof = int(min(max(wof_opt, 1), T))                                                    # 500
    sv = lam = None
    ridge = ridge_reset = None
    rtol = wfc_tol if reset_tol is None else reset_tol                                    # 529
    Cdep = None
    t_pass1 = 0.0
    if wfc:
        say("[3] pass 1 (uncorrected):")
        t0 = time.time()
        for t in range(1, T + 1):
            dWu_hist[t - 1] = engine_delta(t, np.zeros(6 * nb))
            rms_unc[t] = rms_(dWu_hist[t - 1][np.isfinite(dWu_hist[t - 1])]) * 1e9        # 506
            pv_unc[t] = pv_(dWu_hist[t - 1][np.isfinite(dWu_hist[t - 1])]) * 1e9          # 507
            st_unc[t] = strehl_opd(dWu_hist[t - 1], cwm, wvl0)                            # 508
            if t == 1 and broadband:
                with session.quiet():
                    Cdep = m.compose(psf, list(wband), int(npix), float(pix_dx))          # 511
                    m.src_wvl(wvl0)
            if t % 10 == 0:
                say(f" {t}")
        t_pass1 = time.time() - t0
        say(" done\n")
        Bu = Bc[:, ucols]                                                                 # 524
        ridge, sv, lam = ridge_factory(Bu, wfc_tol)                                       # 525-528
        ridge_reset, _, lamr = ridge_factory(Bu, rtol)                                    # 529-531
        w1 = wvec(dWu_hist[wof - 1])                                                      # 532
        u = ridge(w1)                                                                     # 533
        U[ucols] = u                                                                      # 534
        say(f"    initial wavefront control @ frame {wof} (t={wof * dt:g} s): uncorrected w rms {rms_(w1) * 1e6:.4g} um "
            f"(PV {pv_(w1) * 1e6:.4g}) -> predicted residual {rms_(w1 + Bu @ u) * 1e9:.4g} nm "
            f"(PV {pv_(w1 + Bu @ u) * 1e9:.4g})\n    (u on {len(control)} bodies, ridge {wfc_tol:.1g}, "
            f"{int(np.sum(sv > lam))}/{sv.size} directions with sv > lam, |u| max {np.max(np.abs(u)):.4g})\n")
        # clean engine state for pass 2 (542-549)
        _restore(chx)
        _restore(chz)
        _restore(chg)
        xp_how = _load_sim_rx(m, sim_rx, opd_ref, ngridpts, ox)                           # 545
        chx, chz = _channels(m, X, Z if use_z else None, bodies, ucols, wfc, zn)
        chg = _grid_state_channels(m, G, Jg["names"], sgb) if use_g else []
        Wb2, mk2 = _opd_state(m, wf_elt)
        if not np.array_equal(mk2, maskb):
            raise RuntimeError("run_simulator: baseline mask changed across the pass-2 reload")   # 548
        Wb = Wb2                                                                          # 550
        for it in range(2, wfc_iters + 1):                                                # 555-562
            wk = wvec(engine_delta(wof, U))
            du = ridge(wk)
            U[ucols] = U[ucols] + du
            say(f"    wfc iteration {it}: engine residual {rms_(wk) * 1e9:.4g} nm rms (PV {pv_(wk) * 1e9:.4g}) "
                f"-> update |du| max {np.max(np.abs(du)):.4g}\n")
    else:
        say("[3] wfc off: open-loop only (single pass, legs identical)\n")

    # ---- [3b] the metrology loop (567-653)
    Uh = np.tile(U[:, None], (1, T))                                                      # 574
    Ms = np.zeros((nmet, T))

    def mfig(t_):
        """mfig_ (893-897): figure contribution to the measurement."""
        mf = np.zeros(nmet)
        if use_z and dmz is not None:
            mf = mf + dmz @ Z[:, t_ - 1]
        if use_g:
            mf = mf + dmg @ G[:, t_ - 1]                                                  # 896
        return mf

    def msense(t_, Ucol):
        """msense_ (904-908): dmdx*(X+U) [+ figure if the loop senses it] [+ bias]."""
        ms = dmdx @ (X[:, t_ - 1] + Ucol)
        if loop_senses_figure:
            ms = ms + mfig(t_)
        if meas_bias is not None:
            ms = ms + meas_bias[:, t_ - 1]
        return ms

    def wlin(t_, Uh_):
        """wlin_ (911-919): the linear wavefront (rigid + figure) at the jac pixels, reading the CURRENT Uh."""
        W = zmap(Bc @ (X[:, t_ - 1] + Uh_[:, t_ - 1]), *pix_x, N)
        if use_z:
            W = W + zmap(Bz @ Z[:, t_ - 1] * cbm, *pix_z, N)
        if use_g:
            W = W + zmap(Bg @ G[:, t_ - 1] * cbm, *pix_g, N)                              # 915-916
        return W[pix_x]

    reset_fr = np.array([], int)
    sig_m = sig_x = None
    auto = isinstance(state_prior, str) and state_prior.lower() == "auto"
    if wfc and met_loop:
        sig_m = sigma_m_from(meas_noise, nmet, nl)                                        # 587-593
        if auto:
            sig_x = auto_state_prior(X)                                                   # 595-602
        else:
            sig_x = np.asarray(state_prior, float).ravel()
            if sig_x.size != 6 * nb:
                raise ValueError(f"run_simulator: state_prior must be 'auto' or a {6 * nb}-vector")   # 604-605
        Rmeas = estimator_gain(dmdx, sig_m, sig_x)                                        # 607-609
        reset_fr = reset_frames(reset_times, dt, wof, T)                                  # 615-616
        Uh, Ms = metrology_loop(X, U, Uh, wof, ucols, Rmeas, msense, wlin, ridge_reset, kp, rho, reset_fr)
        say("[3b] metrology loop ON (RBCS weighted-LS estimator + pose-error controller):\n"
            f"     R_meas = (H'N^-1 H + Rx^-1)^-1 H'N^-1, kp {kp:.2g}, rho {rho:.2g}; sensor sigma "
            f"[{sig_m[0]:.2g} {sig_m[-1]:.2g}] m;\n     state prior sigma {sig_x.min():.2g}..{sig_x.max():.2g} m "
            f"({'auto from drift stats' if auto else 'user'}); loop senses figure: {int(loop_senses_figure)}; "
            f"meas bias: {int(meas_bias is not None)}\n")
        if reset_fr.size:
            say("     WF-maintenance recontrol at t = " + " ".join(f"{v:g}" for v in reset_fr * dt)
                + f" s (reset ridge {rtol:.1g})\n")
    elif wfc:
        Uh[:, :wof - 1] = 0.0                                                             # 651
        say(f"[3b] metrology loop OFF: initial u HELD from frame {wof} for the rest\n")

    # ---- per-frame linear predictions (655-678)
    dWl_cor = [None] * T
    for t in range(1, T + 1):
        D = zmap(Bc @ X[:, t - 1], *pix_x, N)
        if use_z:
            D = D + zmap(Bz @ Z[:, t - 1] * cbm, *pix_z, N)
        if use_g:
            D = D + zmap(Bg @ G[:, t - 1] * cbm, *pix_g, N)                               # 663-664
        dWl_cor[t - 1] = D + zmap(Bc @ Uh[:, t - 1], *pix_x, N)
    Mh = dmdx @ (X + Uh)                                                                  # 669
    for t in range(1, T + 1):
        Mh[:, t - 1] = Mh[:, t - 1] + mfig(t)                                             # 670
    Mbar = Ms if (wfc and met_loop) else Mh                                               # 671-677

    # ---- [4] pass 2, corrected (680-798)
    rms_cor = np.zeros(T + 1)
    pv_cor = np.zeros(T + 1)
    st_cor = np.ones(T + 1)
    if wfc:
        rms_unc[0] = rms_unc[1]
        pv_unc[0] = pv_unc[1]
        st_unc[0] = st_unc[1]                                                             # 700-702
    rows = []
    dWc1 = None
    say("\n[4]   t(s)  rms_unc(nm)  pv_unc(nm) rms_corr(nm) pv_corr(nm)   w_rel   S_unc  S_corr  S_bb   |l|max(nm) "
        "|e|max(nm)  l_rel\n")                                                            # 703-704
    t_pass2 = 0.0
    t0 = time.time()
    for t in range(0, T + 1):
        l_rel = w_rel = np.nan
        if t > 0:
            dWc = engine_delta(t, Uh[:, t - 1])                                           # 707
            mkc = np.isfinite(dWc)
            if engine_l:
                dl_t = metmod.met_l(m) - l0b                                              # 711
                l_rel = float(np.max(np.abs(dl_t - Mh[:nl, t - 1])) / max(np.max(np.abs(dl_t)), 1e-12))
            Cc = None
            if broadband:
                with session.quiet():
                    Cc = m.compose(psf, list(wband), int(npix), float(pix_dx))            # 715
                    m.src_wvl(wvl0)                                                       # 716
            if t == 1:
                dWc1 = dWc
            else:                                                                         # 717-734
                dI = dWc - dWc1
                DLi = dWl_cor[t - 1] - dWl_cor[0]
                mki = mkc & np.isfinite(dWc1)
                if piston == "remove":
                    dI[mki] = dI[mki] - dI[mki].mean()
                    DLi[mki] = DLi[mki] - DLi[mki].mean()
                w_rel = rms_(dI[mki] - DLi[mki]) / max(rms_(dI[mki]), np.finfo(float).eps)
            lm, em = Mbar[:nl, t - 1], Mbar[nl:, t - 1]
        else:
            if wfc:                                                                       # 742-743: as deployed
                dWc = dWu_hist[0]
                Cc = Cdep
            else:
                dWc = np.zeros(Wb.shape)
                dWc[~maskb] = np.nan                                                      # 745
                Cc = C0 if broadband else None
            lm, em = np.zeros(nl), np.zeros(es["nmeas"])                                  # 749
        k = t
        rms_cor[k] = rms_(dWc[np.isfinite(dWc)]) * 1e9                                    # 752
        pv_cor[k] = pv_(dWc[np.isfinite(dWc)]) * 1e9                                      # 753
        st_cor[k] = strehl_opd(dWc, cwm, wvl0)                                            # 754
        if broadband and Cc is not None:
            st_bb[k] = float(np.max(Cc) / c0max)                                          # 755
        if not wfc:
            rms_unc[k] = rms_cor[k]
            pv_unc[k] = pv_cor[k]
            st_unc[k] = st_cor[k]                                                         # 756-758
        rows.append(dict(t=tv[k], rms_unc_nm=rms_unc[k], pv_unc_nm=pv_unc[k], rms_corr_nm=rms_cor[k],
                         pv_corr_nm=pv_cor[k], w_rel=w_rel,
                         strehl_unc=st_unc[k], strehl_corr=st_cor[k], strehl_bb=st_bb[k],
                         l_max_nm=float(np.max(np.r_[np.abs(lm), 0.0]) * 1e9),
                         e_max_nm=float(np.max(np.r_[np.abs(em), 0.0]) * 1e9), l_rel=l_rel))
        r = rows[-1]
        say("    %6.0f  %11.4g %11.4g  %11.4g %11.4g  %7s  %6.3f  %6.3f  %6.3f  %10.3g %10.3g  %s\n"
            % (tv[k], rms_unc[k], pv_unc[k], rms_cor[k], pv_cor[k], _rel_txt(w_rel), st_unc[k], st_cor[k],
               st_bb[k] if np.isfinite(st_bb[k]) else float("nan"), r["l_max_nm"], r["e_max_nm"], _rel_txt(l_rel)))   # 765-769
    t_pass2 = time.time() - t0
    _restore(chx)
    _restore(chz)
    _restore(chg)

    # ---- [5] summary + artefacts (801-832)
    wrel_all = np.array([r["w_rel"] for r in rows], float)
    lrel_all = np.array([r["l_rel"] for r in rows], float)
    say(f"\n[5] final: rms WFE {rms_unc[-1]:.4g} nm (PV {pv_unc[-1]:.4g}) uncorrected vs {rms_cor[-1]:.4g} nm "
        f"(PV {pv_cor[-1]:.4g}) corrected;\n")                                              # 802-804
    say(f"    Strehl {st_unc[-1]:.4f} uncorrected vs {st_cor[-1]:.4f} corrected "
        f"({st_bb[-1]:.4f} broadband); worst w_rel {_rel_txt(np.nanmax(wrel_all) if np.any(np.isfinite(wrel_all)) else np.nan)}\n")
    if engine_l:
        say(f"    engine-l cross-check (corrected leg): worst l_rel "
            f"{_rel_txt(np.nanmax(lrel_all) if np.any(np.isfinite(lrel_all)) else np.nan)}\n")
    else:
        say("    m bars are the LINEAR measurement model (grid Rx declares no metrology;\n")
        say("    the engine METcalc/Hx hold met/sensor points rigid for figure states)\n")      # 811-812
    if use_z and dmz is None:
        say("    NOTE: m_hist lacks the figure term (no dmdz given)\n")
    say(f"\ntimes: pass 1 {t_pass1:.1f} s, pass 2 {t_pass2:.1f} s, total {time.time() - t_start:.1f} s for {T} frames\n")
    art = dict(t=tv, rms_wfe_unc=rms_unc, rms_wfe_corr=rms_cor, pv_wfe_unc=pv_unc, pv_wfe_corr=pv_cor,
               strehl_unc=st_unc, strehl_corr=st_cor,
               strehl_bb=st_bb, u=U[ucols], u_bodies=bodies[control], u_full=U, u_hist=Uh[ucols, :], u_hist_full=Uh,
               met_loop=bool(wfc and met_loop), m_hist=Mh, m_sensed=Ms, dt=dt, bodies=bodies, met_rx=rx_met,
               psf_elt=psf, engine_l=engine_l, wfc_on_frame=wof, reset_frames=reset_fr,
               report=pth("_sim_report.txt"), table=rows, seconds_pass1=t_pass1, seconds_pass2=t_pass2,
               ts=dict(dt=dt, x=X, z=Z if Z is not None else np.zeros((0, T)), g=G if G is not None else np.zeros((0, T))),
               sim_rx=sim_rx, wavelengths=wband, npix=int(npix), pix_dx=pix_dx,
               units=units, exit_pupil=xp_how, baseline_vs_harvest_nm=base_vs_harvest)           # 824-827
    if use_z and dmz is not None:
        art["dmdz"] = dmz                                                                 # 828
    if use_g:
        art["dmdgrid"] = dmg                                                              # 829
    _save(art, pth)
    art["npz"], art["mat"] = pth("_sim.npz"), pth("_sim.mat")
    say(f"\nartifacts: {name}_sim.npz, {name}_sim.mat, {name}_sim_report.txt\n")
    return art


_UNITS_BASE = (("m", 1.0), ("cm", 1e-2), ("mm", 1e-3), ("in", 2.54e-2))
_UNITS_WAVE = (("m", 1.0), ("cm", 1e-2), ("mm", 1e-3), ("um", 1e-6), ("nm", 1e-9), ("A", 1e-10), ("in", 2.54e-2))


def runner_units(m, cbm, extra, rx_path):
    """The UNITS block of the report and the record `units`: app/mmacos/design/runners/runner_units.m for the convention 'si'
    (all of the function that run_simulator uses, lines 49-112 and 131-145; run_simulator calls it at 405-409).  `m` is the engine binding
    with the deck loaded, `cbm` the metres per BaseUnit of that deck, `extra` a list of (label, text) rows the runner adds after
    the translations row, `rx_path` the deck the unit names are read from.  The block never names a unit it cannot stand
    behind: a BaseUnits name whose factor is not `cbm` to 1e-9 relative is 'unknown', and WaveUnits is named from the text of
    the deck (its last `WaveUnits=` line, in any letter case), else from the engine, and the block says so.
    Returns (u, lines): u the dictionary of the record (convention, base_unit, base_unit_m, wave_unit, wave_unit_m, opd,
    rotation, translation, printed_wavefront, note), lines the block, one string per row, no newline."""
    try:
        with session.quiet():
            bname_e, wname_e = m.sys_units()
    except Exception:                                                                    # noqa: BLE001
        bname_e = wname_e = None                                       # it could not be asked (no deck, no engine)
    bname = "unknown"
    cands = dict(_UNITS_BASE)
    if bname_e in cands and abs(cands[bname_e] - cbm) <= 1e-9 * abs(cbm):
        bname = bname_e
    elif bname_e == "none" and abs(cbm - 1) <= 1e-9:
        bname = "none"                                                 # the deck says none: factor 1
    wname, wm, wtxt = "unknown", float("nan"), "unknown"
    spelled = None                                                     # the value of the deck's LAST WaveUnits= line
    try:
        with open(str(rx_path)) as fh:
            tok = re.findall(r"(?im)^[ \t]*WaveUnits[ \t]*=[ \t]*(\S*)", fh.read())
        spelled = tok[-1] if tok else None
    except OSError:
        spelled = None
    if spelled is not None:
        names = [w for w, _ in _UNITS_WAVE] + ["none"]
        k = [n.lower() for n in names].index(spelled.lower()) if spelled.lower() in [n.lower() for n in names] else None
        if k is None:
            wtxt = "unknown (the deck spells it '%s')" % spelled
        elif k >= len(_UNITS_WAVE):
            wname, wm, wtxt = "none", 1.0, "none (1 m)"                # the deck says none: factor 1
        else:
            wname, wm = _UNITS_WAVE[k]
            wtxt = "%s (%g m)" % (wname, wm)
    else:
        wcands = dict(_UNITS_WAVE)
        if wname_e in wcands and wname_e != "m":
            wname, wm = wname_e, wcands[wname_e]
            wtxt = "%s (%g m) (from the engine; the deck was not read)" % (wname, wm)
        elif wname_e == "m":
            wtxt = "unknown (the engine reports m; the deck was not read)"
        elif wname_e == "none":
            wname, wm = "none", 1.0
            wtxt = "none (1 m) (from the engine; the deck was not read)"
    note = "The sensitivities file holds the OPD in the deck's BaseUnits; it is converted on load."
    u = dict(convention="si", base_unit=bname, base_unit_m=float(cbm), wave_unit=wname, wave_unit_m=wm, opd="m",
             rotation="rad", translation="m", printed_wavefront="nm", note=note)

    def row(lab, txt):
        return "    %-21s%s" % (lab, txt)
    L = ["  UNITS " + "-" * 63,
         row("deck", "BaseUnits = %s (%g m), WaveUnits = %s" % (bname, cbm, wtxt)),
         row("wavefront (OPD)", "m, printed as nm (SI on any deck)"),
         row("rotations", "rad"),
         row("translations", "m")]
    for lab, txt in extra:
        L.append(row(lab, str(txt).replace("<BaseUnits>", bname)))
    L.append("    " + note)
    L.append("  " + "-" * 69)
    return u, L


def _rel_txt(v):
    """rel_txt_ (972-974)."""
    return "null" if (v is None or (isinstance(v, float) and math.isnan(v))) else "%.2e" % v


def _save(art, pth):
    import scipy.io
    flat = {}
    for k, v in art.items():
        if k == "table":
            for f in v[0]:
                flat["table_" + f] = np.array([r[f] for r in v], float)
        elif isinstance(v, dict):
            for f, w in v.items():
                flat["%s_%s" % (k, f)] = np.array(w)
        elif isinstance(v, (str, bool, int, float)):
            flat[k] = np.array(v)
        else:
            flat[k] = np.asarray(v)
    np.savez(pth("_sim.npz"), **flat)
    mat = {k: (str(v) if v.dtype.kind in "US" else v) for k, v in flat.items()}
    scipy.io.savemat(pth("_sim.mat"), mat, format="5", oned_as="column", do_compression=True)


# ====================================================================================== the histories of s7_simulate.m
def scenario_options(scenario):
    """The run_simulator options that `app/mmacos/templates/80_end_to_end/e2e/s7_simulate.m` passes (the others are defaults):
    A s7:95-101 (wfc_on_frame WOF = 2,
    s7:50; wfc_tol 3e-4; reset at RESET_T = 400 s with ridge 3e-4; the history's meas_bias is passed separately);
    B s7:124-130 (wfc_tol 3e-4; loop_senses_figure false; reset ridge 1e-5)."""
    if scenario == "A":
        return dict(wfc_on_frame=2, wfc_tol=3e-4, wfc_reset_times=[400.0], wfc_reset_tol=3e-4)
    if scenario == "B":
        return dict(wfc_on_frame=2, wfc_tol=3e-4, loop_senses_figure=False, wfc_reset_times=[400.0],
                    wfc_reset_tol=1e-5)
    raise ValueError("scenario must be 'A' or 'B'")


def make_history(scenario, Bc, dmdx, nb, nseg, nz=0, z_names=None, Bz=None, T=50, dt=10.0, wfe_init=100e-6,
                 piston="remove", seed=7, Bg=None):
    """The two scenarios of app/mmacos/templates/80_end_to_end/e2e/s7_simulate.m, same parameters (`s7:N` is line N of that
    file).

    Bc     centre-field OPD per rigid DOF, (rows x 6*nb) as in s7:65 (OPD in metres per rad / per metre, i.e. a deck in
           metres: the e2e example); Bz the same per MonZern coefficient;
    dmdx   [dldx; dedx] (scenario A's bias, s7:82); T = 50 steps, dt = 10 s, wfe_init = 100 um (s7:49-51).
    RANDOM parts (numpy's generator seeded `seed`, NOT MATLAB's rng(7) stream): the initial pose x0 (s7:70-71), the
    random-walk steps of Xrig (s7:76), the bias direction pdir (A, s7:90), the figure directions zdir, zdir2 (B,
    s7:115, 117).  DETERMINISTIC given those: the scales (s7:75, 91, 115, 117), the ramps (s7:92, 118), the step sizes qx
    (s7:72-73), the bias biasA = -dmdx * pdrift (s7:93).
    scenario 'A': metrology-bias drift, returns ts = dict(dt, x), plus `meas_bias` (nmet x T) to pass to run_simulator.
    scenario 'B': focus/astig figure drift, ts = dict(dt, x, z) (needs Bz and z_names); with Bg (the centre dwdgrid block)
                  it is MATLAB's scenario B: the static grid-figure floor g0 = gdir * 20 nm, gdir scaled to unit rms of
                  Bg gdir, repeated over T (s7:119-123) is ts["g"].  Without Bg g is OMITTED (that is scenario B0's
                  figure part only).  The stored reference inputs (s7_inputs_ref.mat: gdir, Bg, g0) hold B's: the
                  scaling is checked against them in tests/design/test_runners_simulate.py.
    Returns dict(ts=..., meas_bias=... or None, run_kw=dict of the run_simulator options s7 passes for the scenario)."""
    rng = np.random.default_rng(seed)
    if piston == "remove":
        def rmsx(v):
            v = np.asarray(v, float).ravel()
            d = v - v.mean()
            return float(np.sqrt(np.mean(d * d)))
    else:
        def rmsx(v):
            return rms_(v)
    x0 = np.zeros(6 * nb)
    qx = np.zeros(6 * nb)
    for b in range(nseg + 1):                                                             # s7:68-74
        r = b * 6
        x0[r:r + 2] = 1.0 * rng.standard_normal(2)
        x0[r + 2] = 0.1 * rng.standard_normal()
        x0[r + 3:r + 5] = 0.1 * rng.standard_normal(2)
        x0[r + 5] = 1.0 * rng.standard_normal()
        qx[r:r + 2] = 4e-9
        qx[r + 2] = 0.4e-9
        qx[r + 3:r + 5] = 0.4e-9
        qx[r + 5] = 4e-9
    x0 = x0 * (wfe_init / rmsx(Bc @ x0))                                                  # s7:75
    Xrig = x0[:, None] + np.cumsum(qx[:, None] * rng.standard_normal((6 * nb, T)), axis=1)   # s7:76
    if scenario == "A":
        pdir = np.zeros(6 * nb)
        for b in range(nseg + 1):
            r = b * 6
            pdir[r:r + 2] = rng.standard_normal(2)
            pdir[r + 5] = rng.standard_normal()
        pdir = pdir * (60e-9 / rmsx(Bc @ pdir))                                           # s7:91
        pdrift = pdir[:, None] * (np.arange(1, T + 1) / T)[None, :]                       # s7:92
        biasA = -np.asarray(dmdx, float) @ pdrift                                         # s7:93
        kw = scenario_options('A')
        return dict(ts=dict(dt=dt, x=Xrig), meas_bias=biasA, run_kw=kw)
    if scenario == "B":
        if Bz is None or z_names is None:
            raise ValueError("scenario B needs Bz (centre dwdz block) and z_names")
        nz = len(z_names)
        foc = np.zeros(nz, bool)
        for k, nm in enumerate(z_names):
            tk = re.search(r"MonZern(\d+)$", nm)
            if tk and int(tk.group(1)) in (4, 5, 6):
                foc[k] = True                                                             # s7:109-113
        if not foc.any():
            raise ValueError("s7: no focus/astig MonZern modes in the harvest")
        zdir = rng.standard_normal(nz) * foc
        zdir = zdir / rmsx(Bz @ zdir)
        z0 = zdir * 10e-9                                                                 # s7:116
        zdir2 = rng.standard_normal(nz) * foc
        zdir2 = zdir2 / rmsx(Bz @ zdir2)
        Zfig = z0[:, None] + zdir2[:, None] * (60e-9 * np.arange(1, T + 1) / T)[None, :]  # s7:118
        kw = scenario_options('B')
        ts = dict(dt=dt, x=Xrig, z=Zfig)
        if Bg is not None:
            gdir = rng.standard_normal(np.asarray(Bg).shape[1])                            # s7:121
            gdir = gdir / rmsx(np.asarray(Bg, float) @ gdir)
            ts["g"] = np.tile((gdir * 20e-9)[:, None], (1, T))                             # s7:122-123
        return dict(ts=ts, meas_bias=None, run_kw=kw)
    raise ValueError("scenario must be 'A' or 'B'")
