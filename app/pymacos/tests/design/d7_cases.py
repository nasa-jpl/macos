"""Step D7a: the record of `macos.design.System` (ref/d7/d7_ref.mat, made by ref/d7/export_d7.m) as the tests read it,
and the calls the tests share.

scipy reads MATLAB's numbers that are whole as small integer types (uint8, int16) and its struct arrays as object
arrays, a one-element struct array as a single struct and an empty one as an empty array: `L` (list), `f64`, `txt`
and `ints` below undo that.  The engine's part of a comparison follows d5_cases.strict(): on a machine whose engine
is MATLAB's bit for bit every number the engine made is compared with ==, on another within `TOL` (relative).
"""
import math
import os
import sys

import numpy as np
import scipy.io

HERE = os.path.dirname(os.path.abspath(__file__))
from where import REF, SRC, TEMPLATES  # noqa: E402
PYDIR = SRC
for _p in (PYDIR, HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from d5_cases import Tol, strict  # noqa: E402

REFDIR = os.path.join(REF, "d7")
DECKS = os.path.join(REFDIR, "decks")
CASS = os.path.join(DECKS, "Rx_Cass_FarField.in")
E5 = os.path.join(DECKS, "e5hex1.in")
TEL = os.path.join(DECKS, "tel_cass.in")

# The placeholder of the specification (the lead measures it on a Mac): relative, and 0 where strict().
# The other machine's values are the lead's rulings of 2026-12-27 from one Apple-silicon Mac (rays within 2.3e-13 m of
# MATLAB's): a merit (the engine's rms wavefront error) differed by 4.9e-9 relative, and a merit at the trace floor
# (1.9e-15) by 8.6e-17 absolute; the nominal wavefront by 1.0e-10 in the deck's units (millimetres).
TOL = Tol(1e-7, strict=0.0)             # relative, a number the engine made
ATOL_ENGINE = 1e-13                     # absolute floor with it on the other machine (a merit at the trace floor)
ATOL_WAVEFRONT = 1e-9                   # the nominal wavefront map, in the deck's units, on the other machine


def load_ref():
    """REF of ref/d7/d7_ref.mat."""
    return scipy.io.loadmat(os.path.join(REFDIR, "d7_ref.mat"), squeeze_me=True, struct_as_record=False)["REF"]


def L(x):
    """A MATLAB struct array / cell array as a list: an empty array is [], a single struct is [struct]."""
    if isinstance(x, np.ndarray):
        return list(x.reshape(-1)) if x.size else []
    return [x]


def f64(x):
    return np.asarray(x, dtype=float)


def txt(x):
    """A MATLAB char row as str ('' for the empty array scipy gives for a 1-by-0 or 0-by-0 text)."""
    if isinstance(x, np.ndarray):
        return "" if x.size == 0 else str(x.reshape(-1)[0])
    return str(x)


def ints(x):
    return int(f64(x))


def same(a, b, what="", atol=None):
    """Numbers the ENGINE made: == where the machine is MATLAB's, else within TOL (relative, with the same absolute
    floor), as arrays or scalars.  NaN equals NaN."""
    a, b = f64(a), f64(b)
    assert a.shape == b.shape, "%s: shape %s vs %s" % (what, a.shape, b.shape)
    if strict():
        assert np.array_equal(a, b, equal_nan=True), "%s: %r vs MATLAB %r" % (what, a, b)
    else:
        assert np.allclose(a, b, rtol=float(TOL), atol=ATOL_ENGINE if atol is None else atol, equal_nan=True), \
            "%s: %r vs MATLAB %r" % (what, a, b)


def exact(a, b, what=""):
    """Numbers the engine did NOT make (bookkeeping): always =="""
    a, b = f64(a), f64(b)
    assert a.shape == b.shape, "%s: shape %s vs %s" % (what, a.shape, b.shape)
    assert np.array_equal(a, b, equal_nan=True), "%s: %r vs MATLAB %r" % (what, a, b)


def spec_equal(sp, R, base_name=None):
    """sp (a System.spec dict) against R (a record spec): every field of MATLAB's spec, and nothing else but `vars`.
    rx_path is compared by base name (the record stores it so)."""
    assert [k for k in sp if k != "vars"] == ["source", "rx_path", "model_size", "units", "src", "n_elt", "elt"]
    assert sp["source"] == txt(R.source)
    assert os.path.basename(sp["rx_path"]) == txt(R.rx_path)
    assert sp["model_size"] == ints(R.model_size)
    assert list(sp["units"]) == ["base_unit_id", "wave_unit_id", "cbm"]
    assert sp["units"]["base_unit_id"] == ints(R.units.base_unit_id)
    assert sp["units"]["wave_unit_id"] == ints(R.units.wave_unit_id)
    same(sp["units"]["cbm"], R.units.cbm, "cbm")
    assert list(sp["src"]) == ["zSrc", "src_pos", "src_dir", "src_finite", "wvl", "sampling"]
    same(sp["src"]["zSrc"], R.src.zSrc, "zSrc")
    for k in ("src_pos", "src_dir"):
        assert sp["src"][k].shape == (3,)
        same(sp["src"][k], R.src.__dict__[k], k)
    assert sp["src"]["src_finite"] == bool(R.src.src_finite)
    same(sp["src"]["wvl"], R.src.wvl, "wvl")
    assert sp["src"]["sampling"] == ints(R.src.sampling)
    assert sp["n_elt"] == ints(R.n_elt)
    el = L(R.elt)
    assert len(sp["elt"]) == len(el) == sp["n_elt"]
    for k, (a, b) in enumerate(zip(sp["elt"], el), 1):
        assert list(a) == ["vpt", "rpt", "psi", "provenance"]
        for q in ("vpt", "rpt", "psi"):
            assert a[q].shape == (3,)
            same(a[q], b.__dict__[q], "elt %d %s" % (k, q))
        assert a["provenance"] == txt(b.provenance)


def var_equal(v, r, what=""):
    """A design-variable dict against a record struct (fields in MATLAB's order, value by value)."""
    assert list(v) == ["elt", "param", "family", "dof_name", "mode", "bounds", "unit", "role"], what
    assert v["elt"] == ints(r.elt), what
    assert v["param"] == txt(r.param), what
    assert v["family"] == txt(r.family), what
    assert v["dof_name"] == txt(r.dof_name), what
    exact(v["mode"], r.mode, what + " mode")
    exact(v["bounds"], r.bounds, what + " bounds")
    assert v["unit"] == txt(r.unit), what
    assert v["role"] == txt(r.role), what


def vary_call(s, args):
    """The record's `args` (a cell: elt, param, then name/value pairs) as a call of s.vary."""
    a = list(args)
    kw = {}
    for i in range(2, len(a), 2):
        key = txt(a[i])
        val = a[i + 1]
        kw[key] = txt(val) if key in ("unit", "role") else f64(val)
    return s.vary(ints(a[0]), txt(a[1]), **kw)


def e5_vars7(s):
    """export_d7.m: the seven variables of REF.e5.ev2."""
    s.clear_vars()
    s.vary(2, "tilt", bounds=[-50, 50], unit="urad")
    s.vary(2, "decenter", bounds=[-0.1, 0.1], unit="mm")
    s.vary(3, "Rz", bounds=[-10, 10], unit="arcsec")
    s.vary(3, "Tz", bounds=[-5, 5], unit="um")
    s.vary(2, "Tz", bounds=[-500, 500], unit="nm")


# ---- step D7b: the sensitivity Jacobians ------------------------------------------------------------------------------
# On the strict machine a Jacobian equals MATLAB's (==); on another it is compared per column, relative to the
# column's largest magnitude (a placeholder the lead will measure).
# A finite-difference Jacobian on the other machine (fix list A54): an element is (w_plus - w_minus) / (2 * step), and
# the two wavefronts each differ from MATLAB's by about what the nominal one does, so the element differs by about that
# over twice the step, the step counted in the unit of the column (radians; the deck's length unit for a translation
# column, which dw_dx scales by the unit factor; the coefficient's unit for a Zernike column).  Measured on one
# Apple-silicon Mac, 2026-12-27, deck e5hex1 (millimetres): rotation columns up to 7.3e-3 at step 1e-8 (1.5e-10 over
# 2e-8); translation columns 6.5e-6 at 1e-8 m and 2.5e-6 at 2e-8 m (1.3e-10 and 1.0e-10 over twice 1e-5 and 2e-5 mm);
# Zernike columns 6.5e-5 at 1e-6 and 3.3e-5 at 2e-6 (1.3e-10 over 2e-6 and 4e-6).  Held: ATOL_WAVEFRONT over twice
# the step (seven times the measured 1.5e-10).


def jac_bound(out, jac):
    """The absolute bound of each column of a driver's Jacobian on the other machine: ATOL_WAVEFRONT / (2 * step in
    the column's unit).  `out` is the driver's result dict."""
    d = np.abs(f64(out["delta"])).reshape(-1)
    n = len(out["iElt"]) if hasattr(out["iElt"], "__len__") else 1
    if jac == "dwdz":
        return np.full(n, ATOL_WAVEFRONT / (2 * float(d.min())))
    dof = np.atleast_1d(f64(out["dof_idx"])).astype(int).reshape(-1)
    step = np.array([float(d[k] if d.size == 6 else d[0]) for k in dof])
    if out["trans_output"] == "base":
        step = np.where(dof >= 3, step / float(out["cbm"]), step)       # metres -> the deck's unit
    return ATOL_WAVEFRONT / (2 * step)


def same_jac(a, b, what="", bound=None):
    a, b = f64(a), f64(b)
    assert a.shape == b.shape, "%s: shape %s vs %s" % (what, a.shape, b.shape)
    if strict():
        assert np.array_equal(a, b, equal_nan=True), "%s: %d of %d elements differ" % (what, int(np.sum(
            ~((a == b) | (np.isnan(a) & np.isnan(b))))), a.size)
        return
    assert np.array_equal(np.isnan(a), np.isnan(b)), what
    assert bound is not None and len(bound) == a.shape[1], what
    d = np.nan_to_num(np.abs(a - b), nan=0.0)
    worst = d.max(axis=0) if a.shape[0] else np.zeros(a.shape[1])
    bad = np.flatnonzero(worst > bound)
    assert bad.size == 0, "%s: column %d differs by %g, over %g (the wavefront's bound over twice the step)" % (
        what, int(bad[0]), float(worst[bad[0]]), float(bound[bad[0]]))


def strs(x):
    """A MATLAB cellstr / string array as a list of str."""
    return [str(q) for q in np.atleast_1d(x).reshape(-1)]


def vec(x):
    return np.atleast_1d(f64(x)).reshape(-1)


def driver_equal(out, R, jac, what):
    """A driver's result dict (`rigid` or `zern`) against the record struct R: every field MATLAB's struct has, in
    its order, numbers as the engine made them (`same`, `same_jac`) or as bookkeeping (`exact`), texts equal."""
    assert list(out) == list(R._fieldnames), what
    same_jac(out[jac], getattr(R, jac), what + " " + jac, bound=jac_bound(out, jac))
    same(out["w_nom_vec"], vec(R.w_nom_vec), what + " w_nom_vec", atol=ATOL_WAVEFRONT)
    same(out["w_nom_2d"], R.w_nom_2d, what + " w_nom_2d", atol=ATOL_WAVEFRONT)
    assert list(out["indx"]) == list(R.indx._fieldnames) == ["i", "j", "size"]
    for k in ("i", "j", "size"):
        exact(out["indx"][k], vec(getattr(R.indx, k)), what + " indx." + k)
    assert out["mask_2d"].dtype == bool
    exact(out["mask_2d"], R.mask_2d, what + " mask_2d")
    assert out["channel_names"] == strs(R.channel_names)
    assert out["kind"] == strs(R.kind)
    exact(out["iElt"], vec(R.iElt), what + " iElt")
    for k in ("dof_idx", "mode"):
        if k in out:
            exact(out[k], vec(getattr(R, k)), what + " " + k)
    for k in ("delta", "wf_elt", "cbm"):
        if k in out:
            exact(out[k], f64(getattr(R, k)), what + " " + k)
    for k in ("rx_path", "delta_units", "method", "rot_output", "trans_output", "opd_orient", "opd_sign",
              "opd_piston"):
        if k in out:
            assert (os.path.basename(out[k]) if k == "rx_path" else out[k]) == txt(getattr(R, k)), (what, k)
    if "base_units" in out:
        assert list(out["base_units"]) == list(R.base_units._fieldnames)
        for k in out["base_units"]:
            assert out["base_units"][k] == ints(getattr(R.base_units, k))
