"""Stage "sensitivities": the Python counterpart of `app/mmacos/design/runners/run_sensitivities.m` for the rigid-body
(dwdx), figure-mode (dwdz) and grid-influence (dwdgrid) channels.

It does NOT rewrite the drivers: it calls the package's own `main(argv)` of
  drivers/dw_dx_multi.py         (rigid body)
  drivers/dw_dz_zernike_multi.py (segment-local MonZernike figure modes; also the grid channels, `grid.py`)
(neither has an importable function that runs the whole harvest; both have only `main(argv)`), with the MATLAB
runner's defaults, and adds around them what the MATLAB supervisor (`app/mmacos/src/+macos/private/dw_multi_core.m`)
does and the drivers do not (the three hooks below).

Defaults passed explicitly (the driver's own default differs or does not exist), with the MATLAB source:
  fields        centre + 4 corners (C, UL, UR, LL, LR) at +-fov_rad on both axes
                  app/mmacos/src/+macos/private/dw_multi_core.m:645-653 (make_5field_set); runner passes field_x_rad = field_y_rad = fov_rad,
                  app/mmacos/design/runners/run_sensitivities.m:369
  fp_mode       'track'           app/mmacos/src/+macos/dw_dx_multi.m:210-211 opts.fp_mode default 'track'; the runner's comment
                                  app/mmacos/design/runners/run_sensitivities.m:15 ("fp_mode='track'")
  delta (x)     1e-8              app/mmacos/src/+macos/dw_dx_multi.m:239 opts.delta default 1e-8 (runner passes none unless delta_x:
                                  app/mmacos/design/runners/run_sensitivities.m:421)
  delta (z)     1e-6              app/mmacos/src/+macos/dw_dz_zernike_multi.m:91 opts.delta default 1e-6 (runner: app/mmacos/design/runners/run_sensitivities.m:449)
  method        'central'         app/mmacos/src/+macos/dw_dx_multi.m:242 opts.method default; app/mmacos/src/+macos/dw_dz_zernike_multi.m:92 likewise
  dofs          Rx Ry Rz Tx Ty Tz app/mmacos/design/runners/run_sensitivities.m:187 opts.dofs = (0:5)'
  zmodes        4..11             app/mmacos/design/runners/run_sensitivities.m:448-453 (zmode_start = zmodes_fig(1), n_zcoef = zmodes_fig(end))
                                  with opts.zmodes_fig = 4:11 (app/mmacos/design/runners/run_sensitivities.m:204)
  kinds         monzern           app/mmacos/design/runners/run_sensitivities.m:450-451 / :206 (opts.zkinds default {'monzern'})
  rot_output    base-per-rad      the driver's 'natural' multiplies rotation columns by CBM; the MATLAB supervisor's
                                  numerator is the deck's BaseUnits for BOTH rotations and translations
                                  (app/mmacos/src/+macos/dw_dx.m:30-39, :269-277; the translation denominator trans_output='base' = x CBM,
                                  which is what the driver's cbm scaling of translation columns gives).
                                  'base-per-rad' = MATLAB's.  (Identical to 'natural' on a BaseUnits=m deck such as
                                  the e2e decks.)
  update_ep     none              the driver's --update-ep fex re-finds the pupil at EVERY OPD read, including each
                                  poke (drivers/dw_dx_multi.py:300-306: wf_func calls m.fex() on every read), the
                                  MATLAB reset is ONCE per field and the poke's own tilt stays
                                  (app/mmacos/src/+macos/private/dw_multi_core.m:303-315).  So the reset is done by the hook, not the flag.
  opd_ref       'chief'           app/mmacos/design/runners/run_sensitivities.m:219 (opts.opd_ref default 'chief', passed in sup :370)
  orient/sign/piston  raw / opl / keep   app/mmacos/design/runners/run_sensitivities.m:213, :217 (orient/sign defaults), :245 (emit_piston
                                  'keep'), passed in sup :370-371; the driver's OPD is the binding's opd() default
                                  ('raw','opl') and never removes piston.

Hooks (applied around the driver's per-field Jacobian call, `dwdx_for_current_source` / `dwdz_for_current_source`,
which the driver imports when `main` runs; they are replaced for the duration of the call only):
  1. stop re-aim per field: the stop of the deck's ApStop= is re-issued after the field's source change
     (app/mmacos/src/+macos/private/dw_multi_core.m:91-94, app/mmacos/src/+macos/private/field_stop_reaim.m).  The drivers do this only when given --stop-elt / --stop-obj-pos
     (drivers/dw_dx_multi.py:352-355) and the dwdz driver never.
  2. per-field exit-pupil reset by FEX on the chief axis (app/mmacos/src/+macos/private/dw_multi_core.m:303-315, app/mmacos/src/+macos/private/reset_xp_guard.m 'fex': mode 1)
     BEFORE the field's nominal and pokes; restored to the deck's pupil after the harvest (app/mmacos/src/+macos/private/dw_multi_core.m:419-421).
  3. OPD reference 'chief' set after the load (app/mmacos/src/+macos/private/dw_multi_core.m:71, :737-745).
One more: init is guarded (the drivers call init(model_size) themselves; the engine is already at that size, and the
guard keeps its loaded state and work arrays from being reset a second time).

The engine session is the package's (`pymacos.design.session`): `run_sensitivities` puts the engine at EXACTLY
`model_size` (started at that size, or restarted at it when it is at another), as MATLAB's `macos.Session(model_size)`
(app/mmacos/src/+macos/Session.m) always initializes the engine at the size it is given.  The reason is that a model size
fixes what the engine does with a deck (the largest ray grid it accepts, the number of rays in a drawn fan), so a result
is the one MATLAB's runner makes only at the size asked.  The restart leaves the engine at `model_size` and the caller's
deck gone."""
import contextlib
import json
import os
import re
import time
import warnings

import numpy as np

from . import grid as _grid
from .. import session
from ..errors import DesignError, DesignWarning

DOFS = ("Rx", "Ry", "Rz", "Tx", "Ty", "Tz")
FIELD_NAMES = ("C", "UL", "UR", "LL", "LR")


def _deck_stop(txt):
    """('obj', (x,y,z)) | ('elt', n) | None from the deck's ApStop= line (app/mmacos/src/+macos/private/field_stop_reaim.m:32-50)."""
    t = re.search(r"(?m)^\s*ApStop=\s*([^\n%]*)", txt)
    if not t:
        return None
    vals = [float(v.replace("D", "E")) for v in t.group(1).split()]
    if len(vals) >= 3:
        return ("obj", tuple(vals[:3]))
    if len(vals) == 1 and vals[0] == round(vals[0]) and vals[0] >= 1:
        return ("elt", int(vals[0]))
    return None


def _fex_failure(m):
    """Which of MATLAB's two failures of `fex` this is (app/mmacos/src/+macos/fex.m:33-67): 'noPupilElt' when element nElt-1 is
    not a Reference or Return surface, else 'noStop'; None when the failure is neither (fewer than four elements)."""
    n = int(m.num_elt())
    if n <= 3:
        return None
    try:
        typ = m.elt_info(n - 1)["type"]
    except Exception:                     # MATLAB's try block: the type stays empty and ep > 0 stands
        return "noPupilElt"
    return "noStop" if typ in ("Reference", "Return") else "noPupilElt"


def _ep_powered(m):
    """app/mmacos/src/+macos/private/reset_xp_guard.m:'is_powered' (:84-91): element nElt-1 is a powered optic (not a Reference
    or Return surface, and curved)."""
    ep = int(m.num_elt()) - 1
    if m.elt_info(ep)["type"] in ("Reference", "Return"):
        return False
    return bool(abs(float(np.asarray(m.elt_kr(ep)).ravel()[0])) < 1e22)


def _ep_equal(a, b):
    """reset_xp_guard.m:213-215 ep_states_equal_: the exit-pupil element states equal to round-off (vpt, psi, rad)."""
    va, vb = np.asarray(a[0], float).ravel(), np.asarray(b[0], float).ravel()
    pa, pb = np.asarray(a[1], float).ravel(), np.asarray(b[1], float).ravel()
    ra, rb = float(np.asarray(a[2]).ravel()[0]), float(np.asarray(b[2]).ravel()[0])
    return bool(np.linalg.norm(va - vb) <= 1e-9 * max(1.0, np.linalg.norm(vb))
                and np.linalg.norm(pa - pb) <= 1e-12 and abs(ra - rb) <= 1e-9 * max(1.0, abs(rb)))


class _Hooks:
    """State of the per-field hooks for one driver call."""

    def __init__(self, m, stop, reset, axis, opd_ref):
        self.m, self.stop, self.reset, self.axis, self.opd_ref = m, stop, reset, axis, opd_ref
        self.xp0 = None
        self.moved = False             # the finder moved the exit pupil of some field, over every harvest of the call of `run_sensitivities`
        self.leg_moved = False         # ... in the harvest being made (one channel: MATLAB's reset_xp_guard keeps one per supervisor)
        self.powered = False
        self.no_effect = False         # a channel's harvest ended with `leg_moved` False (MATLAB's stamp 'no-effect')
        self.n_fields = 0

    def wrap(self, orig):
        def per_field(channels, wf_func, delta, *a, **k):
            m = self.m
            if self.xp0 is None:                       # first field: after the driver's load
                self.xp0 = tuple(np.array(v, float, copy=True) for v in m.xp())
                self.leg_moved = False
                self.powered = _ep_powered(m) if self.reset == "fex" else False
                if self.opd_ref and m.opd_ref() != self.opd_ref:
                    m.opd_ref(self.opd_ref)
            if self.stop is not None:                  # hook 1
                if self.stop[0] == "obj":
                    m.stop_obj(*self.stop[1])
                else:
                    m.stop(int(self.stop[1]))
            m.modify()
            if self.reset == "fex":                    # hook 2: reset_xp_guard 'fex' and 'check' (reset_xp_guard.m:98-114, :124-145)
                try:
                    m.fex(1 if self.axis == "chief" else 0)
                except Exception as e:
                    kind = _fex_failure(m)
                    if kind == "noStop":
                        raise DesignError("macos:dw_dx_multi:noStop", "reset_xp=true re-references the exit pupil per field "
                                          "via FEX, which needs an aperture stop, but none is set.  Add \"ApStop= 0 0 1\" to the "
                                          "Rx header (or 0 0 0 for a stop at the primary), pass a stop, or set reset_xp='none' "
                                          "to keep the prescription's frozen EP.") from e
                    if kind != "noPupilElt":      # the no-pupil-element failure is ABSORBED: `finalize` reports it once
                        raise
                if not _ep_equal(m.xp(), self.xp0):
                    self.moved = self.leg_moved = True
                    if self.powered:
                        m.xp(*[np.array(v, float, copy=True) for v in self.xp0])      # undo before abort
                        m.modify()
                        raise DesignError("macos:dw_dx_multi:resetClobbersOptic", "reset_xp wrote a pupil reference onto elt %d, "
                                          "a POWERED optic -- this replaces a real mirror with a reference sphere.  Put a "
                                          "dedicated Reference/Return surface at nElt-1, or use reset_xp='none'."
                                          % (int(m.num_elt()) - 1))
            self.n_fields += 1
            return orig(channels, wf_func, delta, *a, **k)
        return per_field

    def restore(self, report=True):
        if self.xp0 is not None and self.reset == "fex":
            self.m.xp(*[np.array(v, float, copy=True) for v in self.xp0])
            self.m.modify()
            if report and not self.leg_moved:        # reset_xp_guard 'finalize' (:116-127): the finder wrote nothing in this harvest
                self.no_effect = True
                warnings.warn(DesignWarning("macos:dw_dx_multi:noPupil", "reset_xp=true but this Rx carries no exit-pupil "
                              "element at nElt-1 (elt %d is not a Return/Reference surface), so FEX wrote nothing and reset_xp "
                              "behaved as FROZEN.  Add a pupil or set reset_xp='none'." % (int(self.m.num_elt()) - 1)))
        self.xp0 = None          # the next driver call loads its own deck: its pupil is saved and the OPD reference re-applied
                                 # on its first field (MATLAB re-applies it after every load, app/mmacos/src/+macos/dw_dgrid.m:79-83)


@contextlib.contextmanager
def _patched(hooks, elts, model_size):
    """Replace, for one `main` call: the per-field Jacobian function (hooks), the channel builders (element subset),
    and init (guard)."""
    from .drivers import channels as ch, dw_dx as dx, dw_dz_zernike as dz
    m = hooks.m
    saved = dict(dx_f=dx.dwdx_for_current_source, dz_f=dz.dwdz_for_current_source, init=m.init,
                 rb=ch.rigid_body_channels, ff=ch.freeform_monzern_channels)
    dx.dwdx_for_current_source = hooks.wrap(saved["dx_f"])
    dz.dwdz_for_current_source = hooks.wrap(saved["dz_f"])

    def init_guard(n):
        if int(n) != int(model_size):
            raise RuntimeError(f"the driver asks init({n}); the session runs at {model_size}")
    m.init = init_guard
    if elts is not None:
        keep = set(int(e) for e in elts)
        ch.rigid_body_channels = lambda mm, rx, **kw: saved["rb"](mm, rx, elts=sorted(keep), **kw)
        ch.freeform_monzern_channels = lambda mm, rx, modes_per_elt=None, **kw: saved["ff"](
            mm, rx, modes_per_elt={e: v for e, v in modes_per_elt.items() if e in keep}, **kw)
    try:
        yield
    finally:
        dx.dwdx_for_current_source = saved["dx_f"]
        dz.dwdz_for_current_source = saved["dz_f"]
        m.init = saved["init"]
        ch.rigid_body_channels = saved["rb"]
        ch.freeform_monzern_channels = saved["ff"]


@contextlib.contextmanager
def _grid_channels_in_dwdz_driver(channels_fn):
    """For one `dw_dz_zernike_multi.main` call: the MonZernike channel builder is replaced by `channels_fn(m)` (the grid
    harvest runs the dwdz driver with grid channels, grid.py).  Used INSIDE `_patched` (whose hooks stay in force)."""
    from .drivers import channels as ch
    saved = ch.freeform_monzern_channels
    ch.freeform_monzern_channels = lambda mm, rx, modes_per_elt=None, **kw: channels_fn(mm)
    try:
        yield
    finally:
        ch.freeform_monzern_channels = saved


def _names(a):
    return [str(x) for x in np.atleast_1d(a).ravel()]


def _read_driver_mat(path, jac_key):
    import scipy.io
    M = scipy.io.loadmat(str(path), squeeze_me=True)
    ft = np.atleast_2d(np.asarray(M["field_table"], float))
    ii = np.asarray(M["indxall"]["i"].item(), float).ravel()
    jj = np.asarray(M["indxall"]["j"].item(), float).ravel()
    sz = np.asarray(M["indxall"]["size"].item(), float).ravel()
    return dict(J=np.asarray(M[jac_key], float), w0=np.asarray(M["w0_stacked"], float).ravel(),
                names=_names(M["channel_names"]), field_names=_names(M["field_names"]), field_table=ft,
                i=ii.astype(np.int64), j=jj.astype(np.int64), size=sz.astype(np.int64),
                opdall_shape=np.asarray(M["opdall_shape"], float).ravel().astype(np.int64))


def _row_field(d):
    """Field index (0-based, in field_table order) of each stacked row, from the tile of its (i, j)."""
    ft = d["field_table"]
    n_tr = int(ft[:, 2].max()) + 1
    N = int(d["opdall_shape"][0]) // n_tr
    tr = (d["i"] - 1) // N
    tc = (d["j"] - 1) // N
    key = {(int(r), int(c)): k for k, (r, c) in enumerate(ft[:, 2:4])}
    return np.array([key[(int(a), int(b))] for a, b in zip(tr, tc)], dtype=np.int64)


def engine_at(model_size):
    """The binding with the engine at EXACTLY `model_size`, as MATLAB's `macos.Session(model_size)` always initializes
    it: started at that size, or restarted at it when the session runs at another (the caller's deck is then gone).
    Used by `run_sensitivities` and `run_met`."""
    m = session.macos(model_size)
    if session.size() != int(model_size):
        session.restart(model_size)
    return m


def run_sensitivities(rx, fov_rad, out_dir, name, channels=("dwdx", "dwdz"), model_size=512,
                      delta_x=1e-8, delta_z=1e-6, method="central", fp_mode="track", reset_xp="fex",
                      fex_axis="chief", opd_ref="chief", dofs=DOFS, zmodes=(4, 11), elts=None, fields=None,
                      stop=None, verbose=True, grid_deck=None, grid_basis=None, delta_g=1e-6, grid_orient="matlab",
                      ng=256, span_frac=1.0, pm_ref_elt=1, zmodes_grid=(4, 9), grid_basis_kind="multi"):
    """Harvest the Jacobians of the deck `rx` and write <out_dir>/<name>_sens.npz and <name>_sens.mat.

    channels  subset of ("dwdx", "dwdz", "dwdgrid").  "dwdsurf" is NOT ported: ValueError.
              "dwdgrid" (grid.py; app/mmacos/design/runners/run_sensitivities.m:470-514): grid_deck = the grid-augmented prescription (default: made
              from `rx` into <out_dir>/<name>_grid.in by grid.augment_rx, ng / span_frac as the runner's 'ng' / 'span_frac');
              grid_basis = the influence basis (default: grid.segment_grid_basis on that deck with pm_ref_elt and the modes
              zmodes_grid = (first, last), orthogonalized; or grid.sgb_from_ref); delta_g = the step in BaseUnits
              (app/mmacos/src/+macos/dw_dgrid_multi.m:119: 1e-6); grid_orient = 'matlab' (the tests' deliberate break uses 'binding').  The basis is
              stored in the output (dwdgrid_sgb_*), as MATLAB persists og.sgb (:505-510).  As MATLAB (:473-476), a given grid_basis
              with no grid_deck harvests on the input deck `rx` itself (which must then carry the grids).
              NOT ported: grid_basis_kind='single' (gs_zernike_segment_basis, :251-257, :494-497): NotImplementedError.
    fov_rad   field half-width, both axes (the MATLAB runner's 'fov_rad'); fields = C, UL, UR, LL, LR.
    model_size  the engine model (512 as the MATLAB example).  The engine is left at this size: if the session runs at another
              size it is RESTARTED at `model_size` (as MATLAB's Session initializes), and the deck the caller had loaded is gone.
    dofs      subset of Rx Ry Rz Tx Ty Tz.  zmodes (first, last) figure mode.  elts: element subset (None = all).
    fields    None = the 5-field set, or a list of (name, dx_rad, dy_rad, tile_row, tile_col) (a test / reduced set).
    stop      None = the deck's own ApStop= (required), or ('obj', (x, y, z)) / ('elt', n) when the deck has none.
    reset_xp  'fex' (the MATLAB default) | 'none' (frozen pupil).  The result's `meta` carries MATLAB's stamps of the harvest
              (`reset_xp` True | False | 'no-effect', `reset_xp_method`, `fex_axis`, `stop_elt`, `stop_obj_pos`: both stops
              empty when the deck's own ApStop= was used), which `run_compare` reads.
    Returns a dict: per channel c: c+'_J', c+'_w0', c+'_names', c+'_field_table', c+'_field_names', c+'_i', c+'_j',
    c+'_row_field'; plus 'meta'.  Columns: translations per OPD-BaseUnit, rotations per rad, OPD in BaseUnits,
    piston kept (see the module docstring)."""
    if grid_basis_kind != "multi":
        raise NotImplementedError("grid_basis_kind='single' (macos.gs_zernike_segment_basis, one reference-segment basis for "
                                  "all segments; app/mmacos/design/runners/run_sensitivities.m:251-257, 494-497) is not ported: only 'multi' "
                                  "(segment_grid_basis, :490-492)")
    bad = [c for c in channels if c not in ("dwdx", "dwdz", "dwdgrid")]
    if bad:
        raise ValueError(f"channel(s) {bad} are NOT ported to Python: only 'dwdx', 'dwdz' and 'dwdgrid' are "
                         f"(dwdsurf is left to MATLAB)")
    if reset_xp not in ("fex", "none"):
        raise ValueError("reset_xp must be 'fex' or 'none'")
    rx = os.path.abspath(str(rx))
    with open(rx) as f:
        txt = f.read()
    stop_use = _deck_stop(txt) if stop is None else stop
    if stop_use is None:
        raise ValueError(f"{rx} declares no ApStop= and no `stop` was given: the exit-pupil reset needs a stop "
                         f"(app/mmacos/design/runners/run_sensitivities.m:331-339)")
    out_dir = os.path.abspath(str(out_dir))
    drv_dir = os.path.join(out_dir, f"_{name}_drivers")
    os.makedirs(drv_dir, exist_ok=True)
    m = engine_at(model_size)
    from .drivers import dw_dx_multi as mx, dw_dz_zernike_multi as mz
    argv_common = ["--rx", rx, "--field-x-rad", repr(float(fov_rad)), "--field-y-rad", repr(float(fov_rad)),
                   "--model-size", str(int(model_size)), "--method", method, "--tag", name, "--out-dir", drv_dir,
                   "--no-plot"]
    if fields is not None:
        ff = os.path.join(drv_dir, "fields.txt")
        with open(ff, "w") as f:
            for (n, dx_, dy_, tr, tc) in fields:
                f.write(f"{n} {dx_!r} {dy_!r} {int(tr)} {int(tc)}\n")
        argv_common += ["--fields", ff]
    hooks = _Hooks(m, stop_use, reset_xp, fex_axis, opd_ref)
    res = {}
    t0 = time.time()
    qctx = (lambda: contextlib.nullcontext()) if verbose else session.quiet
    with _patched(hooks, elts, model_size):
        try:
            if "dwdx" in channels:
                argv = argv_common + ["--delta", repr(float(delta_x)), "--fp-mode", fp_mode, "--ep-elt", "-1",
                                      "--update-ep", "none", "--rot-output", "base-per-rad",
                                      "--dofs", ",".join(dofs)]
                with qctx():
                    rc = mx.main(argv)
                if rc != 0:
                    raise RuntimeError(f"dw_dx_multi.main returned {rc}")
                res["dwdx"] = _read_driver_mat(os.path.join(drv_dir, f"dwdxall_{name}.mat"), "dwdxall")
                hooks.restore()
            if "dwdz" in channels:
                argv = argv_common + ["--delta", repr(float(delta_z)), "--zmode-start", str(int(zmodes[0])),
                                      "--n-zcoef", str(int(zmodes[1])), "--kinds", "monzern"]
                with qctx():
                    rc = mz.main(argv)
                if rc != 0:
                    raise RuntimeError(f"dw_dz_zernike_multi.main returned {rc}")
                res["dwdz"] = _read_driver_mat(os.path.join(drv_dir, f"dwdzall_{name}.mat"), "dwdzall")
                hooks.restore()
            if "dwdgrid" in channels:
                if grid_deck is None and grid_basis is not None:       # :473-476: a given basis harvests on the INPUT deck
                    grid_deck = rx
                elif grid_deck is None:                                # :477-481
                    grid_deck = os.path.join(out_dir, f"{name}_grid.in")
                    _grid.augment_rx(rx, grid_deck, ng=ng, span_frac=span_frac)
                if grid_basis is None:                                 # :490-492
                    with qctx():
                        grid_basis = _grid.segment_grid_basis(m, grid_deck, pm_ref_elt=pm_ref_elt,
                                                              modes=tuple(range(int(zmodes_grid[0]), int(zmodes_grid[1]) + 1)))
                gdeck = os.path.abspath(str(grid_deck))
                argv = list(argv_common)
                argv[argv.index("--rx") + 1] = gdeck
                argv[argv.index("--tag") + 1] = name + "_grid"
                argv += ["--delta", repr(float(delta_g)), "--zmode-start", "4", "--n-zcoef", "4", "--kinds", "monzern"]
                keep = None if elts is None else sorted(int(e) for e in elts)
                with _grid_channels_in_dwdz_driver(lambda mm: _grid.grid_channels(mm, grid_basis, keep, grid_orient)):
                    with qctx():
                        rc = mz.main(argv)
                if rc != 0:
                    raise RuntimeError(f"dw_dz_zernike_multi.main (grid channels) returned {rc}")
                res["dwdgrid"] = _read_driver_mat(os.path.join(drv_dir, f"dwdzall_{name}_grid.mat"), "dwdzall")
                hooks.restore()
        except SystemExit as e:                        # the drivers refuse with SystemExit("** message")
            hooks.restore(report=False)
            raise RuntimeError(f"a sensitivity driver refused: {e}") from None
    meta = dict(deck=rx, model_size=int(model_size), delta_x=float(delta_x), delta_z=float(delta_z),
                delta_g=float(delta_g), grid_deck=("" if grid_deck is None else os.path.abspath(str(grid_deck))),
                method=method,
                fp_mode=fp_mode, reset_mode=reset_xp,
                reset_moved_pupil=bool(hooks.moved), fex_axis=fex_axis, opd_ref=opd_ref, dofs=",".join(dofs),
                zmodes=f"{zmodes[0]}:{zmodes[1]}", fov_rad=float(fov_rad), stop=json.dumps(stop_use),
                piston="keep", rot_output="base-per-rad", channels=",".join(channels),
                time=time.strftime("%Y-%m-%d %H:%M:%S"), seconds=round(time.time() - t0, 1),
                binding=os.path.abspath(m.__file__),
                drivers_dir=drv_dir)
    # The stamps MATLAB's supervisor writes into its harvest (app/mmacos/src/+macos/private/dw_multi_core.m:577-581), which
    # `run_compare` reads (`exit_pupil.py`): what the function above already did, recorded.  reset_xp: True when the finder
    # moved the exit pupil of some field, 'no-effect' when it moved none (reset_xp_guard 'finalize'), False for 'none';
    # stop_elt / stop_obj_pos: the explicit stop the caller gave (`stop=`), both empty when the deck's own ApStop= was used.
    meta.update(reset_xp=(("no-effect" if hooks.no_effect else True) if reset_xp == "fex" else False),
                reset_xp_method="fex", fex_axis=fex_axis,
                stop_elt=(int(stop[1]) if stop is not None and stop[0] == "elt" else []),
                stop_obj_pos=([float(v) for v in stop[1]] if stop is not None and stop[0] == "obj" else []))
    out = {"meta": meta}
    for c, d in res.items():
        out[c + "_J"] = d["J"]
        out[c + "_w0"] = d["w0"]
        out[c + "_names"] = np.array(d["names"], dtype=object)
        out[c + "_field_table"] = d["field_table"]
        out[c + "_field_names"] = np.array(d["field_names"], dtype=object)
        out[c + "_i"] = d["i"]
        out[c + "_j"] = d["j"]
        out[c + "_row_field"] = _row_field(d)
    if "dwdgrid" in res:                           # the basis is part of the Jacobian's definition (app/mmacos/design/runners/run_sensitivities.m:505-510)
        out.update(_grid.sgb_to_arrays(grid_basis))
    base = os.path.join(out_dir, f"{name}_sens")
    save_npz(base + ".npz", out)
    save_mat(base + ".mat", out)
    return out


def save_npz(path, out):
    d = {k: v for k, v in out.items() if k != "meta"}
    d["meta_json"] = np.array(json.dumps(out["meta"]))
    np.savez(path, **d)


def save_mat(path, out):
    import scipy.io
    d = {k: v for k, v in out.items() if k != "meta"}
    d["meta"] = {k: (v if not isinstance(v, bool) else float(v)) for k, v in out["meta"].items()}
    for k, v in list(d.items()):
        if isinstance(v, np.ndarray) and v.dtype == object:
            d[k] = v.reshape(-1, 1)
    scipy.io.savemat(path, d, format="5", oned_as="column")


def load_npz(path):
    z = np.load(path, allow_pickle=True)
    out = {k: z[k] for k in z.files if k != "meta_json"}
    out["meta"] = json.loads(str(z["meta_json"]))
    return out
