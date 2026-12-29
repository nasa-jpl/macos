"""`pymacos.design.runners.run_sensitivities` against MATLAB's small record of the end-to-end example's stage 4
(`ref/chain/s4_ref.mat`, made by `ref/chain/make_chain_ref.sh`: model size 128, a 32-point ray grid, the seven-segment
deck `ref/chain/e2e_pie.in`, half-field 2 arcmin).  `ref/chain/CONTENTS.txt` lists every variable.

What is compared.  The record holds MATLAB's Jacobians `ox_dwdxall` (rigid body, 90 columns), `oz_dwdzall` (segment-local
figure modes, 56) and `og_dwdgall` (grid influence, 42), each with its stacked nominal wavefront `*_w0_stacked`, the pixel
index of every row (`*_indxall_i`, `*_indxall_j`), the channel names and the field table.  Every shape below is read
FROM the record.  A number goes through `d5_cases.measure` and is held to `tol(0.0, B)`: on the machine that made the
record (`d5_cases.strict()` true) it must be EQUAL or within the bound measured there; on another machine the bounds are
those measured on one Apple-silicon Mac on 2026-12-29 (ten times its worst difference, rounded up, relative to the
array's largest element; the table is under REL_OTHER below and in `README.md` of this folder).

Measured on the Linux machine of the record (strict), the whole run on `e2e_pie.in` at model size 128, 5 fields:
  dwdx  (3326 x 90)  EQUAL to the record: J, w0, row index, names, field table
  dwdz  (3326 x 56)  EQUAL
  dwdgrid (3326 x 42) within 1.15e-9 of the largest element, with the grid and its influence basis built here: see
  GRID_REL and `test_central_dwdgrid_whole_is_held_to_the_record`.
The same grid harvest with the record's OWN basis (`og_sgb_*`) is EQUAL (`test_grid_harvest_with_the_records_basis`):
the difference comes from the basis, which `grid.segment_grid_basis` builds to 4.4e-15 of MATLAB's (the masks are equal
pixel for pixel; `test_runners_grid.py` holds that), and the finite difference divides that by the 1e-6 step.

Hand tests (marked "not compared with MATLAB"): the refusals and how `run_sensitivities` uses the engine session."""
import os
import shutil

import numpy as np
import pytest
import scipy.io

from d5_cases import measure
from test_d2a_common import passes, tol
from where import REF
from pymacos.design import session
from pymacos.design.runners import grid as G
from pymacos.design.runners import run_sensitivities
from pymacos.design.runners.sensitivities import load_npz

CHAIN = os.path.join(REF, "chain")
DECK = os.path.join(CHAIN, "e2e_pie.in")
RECORD = os.path.join(CHAIN, "s4_ref.mat")
BASIS_ABS = 5e-14       # the influence basis (unit RMS) vs the record's: measured 4.4e-15, ten times, one digit up
# The bounds off a strict machine, relative to the record array's largest element, each ten times the worst difference
# measured on one Apple-silicon Mac, 2026-12-29 (the engine's rays differ from MATLAB's in the last bits there; a finite
# difference with a step of 1e-8 or 1e-6 divides that rounding by the step), rounded up to one digit:
#   quantity   Mac's worst   bound
#   dwdx.J     2.31e-6       3e-5
#   dwdz.J     5.03e-9       6e-8
#   dwdgrid.J  6.63e-9       7e-8     (also with the record's own basis)
#   *.w0       6.46e-7       7e-6     (6.0e-14 m absolute on 9.4e-8 m: the nominal wavefront's own rounding)
REL_OTHER = {"dwdx": 3e-5, "dwdz": 6e-8, "dwdgrid": 7e-8}
W0_OTHER = 7e-6

_REC = {}


def record():
    """The record, loaded once (squeeze_me)."""
    if "M" not in _REC:
        _REC["M"] = scipy.io.loadmat(RECORD, squeeze_me=True)
    return _REC["M"]


def fov_rad():
    return float(record()["sens_cfg_fov_rad"])


def rec_names(key):
    return [str(x) for x in np.atleast_1d(record()[key]).ravel()]


def compare(label, py, ml, rel):
    """Within `rel` = (strict, other) of the record's largest element (strict 0.0: EQUAL).  The comparison goes through `measure`, and in the measuring mode a number does not fail
    for its size (`passes`).  Returns the largest absolute difference."""
    py, ml = np.asarray(py, float), np.asarray(ml, float)
    assert py.shape == ml.shape, (label, py.shape, ml.shape)
    measure(label, py, ml)
    d = float(np.max(np.abs(py - ml))) if ml.size else 0.0
    mx = float(np.max(np.abs(ml))) if ml.size else 0.0
    bound = tol(rel[0] * mx, rel[1] * mx)
    assert passes(d, bound), (label, d, bound)
    return d


def compare_index(out, ch, key, all_columns=True):
    """The structure of one channel of a run against the record's `key_` variables (`key` ox / oz / og): the row index
    (pixel i, j of every row), the field table and names, and the channel names (all of the record's when
    `all_columns`, else every name must be one of them) are exact."""
    M = record()
    names = [str(x) for x in out[ch + "_names"]]
    if all_columns:
        assert names == rec_names(f"{key}_channel_names")
    else:
        assert set(names) <= set(rec_names(f"{key}_channel_names"))
    assert np.array_equal(out[ch + "_i"], M[f"{key}_indxall_i"]), "row index i"
    assert np.array_equal(out[ch + "_j"], M[f"{key}_indxall_j"]), "row index j"
    assert np.array_equal(out[ch + "_field_table"], M[f"{key}_field_table"])
    assert [str(x) for x in out[ch + "_field_names"]] == rec_names(f"{key}_field_names")


def compare_values(out, ch, key, jname, rel=None):
    """The Jacobian and the stacked nominal wavefront of the channel's columns against the record's (the columns
    matched by name); returns the largest absolute difference of the Jacobian."""
    M = record()
    names = rec_names(f"{key}_channel_names")
    sel = [names.index(c) for c in [str(x) for x in out[ch + "_names"]]]
    rel = (0.0, REL_OTHER[ch]) if rel is None else rel
    d = compare(f"{ch}.J", out[ch + "_J"], np.asarray(M[f"{key}_{jname}"], float)[:, sel], rel)
    compare(f"{ch}.w0", out[ch + "_w0"], np.asarray(M[f"{key}_w0_stacked"], float).ravel(), (0.0, W0_OTHER))
    return d


def compare_channel(out, ch, key, jname, all_columns=True):
    compare_index(out, ch, key, all_columns)
    return compare_values(out, ch, key, jname)


# A run on a SUBSET of the channels pokes fewer than MATLAB's whole run, so the rounding the engine keeps in its state
# from the earlier pokes differs after the first columns of the first field (which start from a fresh load and follow the
# same channels: EQUAL).  The finite difference divides that rounding by the step 1e-8.  Measured 2026-12-29 on the
# machine of the record, elements 1 and 2 with Rx Ry Tx Ty: every difference outside the first two columns of the centre
# field is at most 2.3e-06, of the largest element 1.69 (1.4e-06 relative).  The bound is ten times that, one digit up:
# 2e-05 relative.  Off a strict machine: one Apple-silicon Mac, 2026-12-29, worst 2.15e-6 (the first columns of the centre
# field), 2.52e-6 (the rest) relative: ten times, rounded up, 3e-5.
SUBSET_REL = 2e-5
SUBSET_OTHER = 3e-5


def compare_subset(out, ch, key, jname, n_equal=2):
    """A subset run against the record: the first `n_equal` columns of the centre field (row_field 0), which follow the
    same channels as the record's run, as `compare`; everything else within SUBSET_REL of the record's largest element
    in the compared columns."""
    M = record()
    names = rec_names(f"{key}_channel_names")
    sel = [names.index(c) for c in [str(x) for x in out[ch + "_names"]]]
    R = np.asarray(M[f"{key}_{jname}"], float)[:, sel]
    J, rf = out[ch + "_J"], out[ch + "_row_field"]
    assert J.shape == R.shape
    c = rf == 0
    compare(f"{ch}.J.centre_first_columns", J[c][:, :n_equal], R[c][:, :n_equal], (0.0, SUBSET_OTHER))
    rest = np.ones(J.shape, bool)
    rest[np.ix_(c, np.arange(n_equal))] = False
    mx = float(np.abs(R).max())
    measure(f"{ch}.J.rest", J[rest], R[rest])
    d = float(np.abs(J[rest] - R[rest]).max())
    bound = tol(SUBSET_REL * mx, SUBSET_OTHER * mx)
    assert passes(d, bound), (d, bound)
    return d


def _run(tmp_path, name, **kw):
    session.macos(128)
    args = dict(channels=("dwdx",), model_size=128, elts=[1, 2], dofs=("Rx", "Ry", "Tx", "Ty"), verbose=False)
    args.update(kw)
    return run_sensitivities(DECK, fov_rad(), str(tmp_path), name, **args)


@pytest.fixture(scope="module")
def harvest(tmp_path_factory):
    d = tmp_path_factory.mktemp("sens")
    return d, _run(d, "t5")


pytestmark = pytest.mark.needs_macos


# ------------------------------------------------------------------------------------------------ the record
def test_shapes_and_names(harvest):
    d, o = harvest
    J = o["dwdx_J"]
    n = J.shape[0]
    assert n == np.asarray(record()["ox_dwdxall"]).shape[0]              # the record's rows
    assert J.shape[1] == 8                                               # 2 elements x 4 DOFs
    assert list(o["dwdx_names"]) == [f"Elt {e} {x}" for e in (1, 2) for x in ("Rx", "Ry", "Tx", "Ty")]
    assert list(o["dwdx_field_names"]) == rec_names("ox_field_names")
    for k in ("w0", "i", "j", "row_field"):
        assert len(o[f"dwdx_{k}"]) == n
    assert set(np.unique(o["dwdx_row_field"])) == set(range(len(rec_names("ox_field_names"))))
    assert np.all(np.isfinite(J)) and np.abs(J).max() > 0


def test_files_hold_the_same_arrays_and_meta(harvest):
    d, o = harvest
    z = load_npz(os.path.join(d, "t5_sens.npz"))
    M = scipy.io.loadmat(os.path.join(d, "t5_sens.mat"), squeeze_me=True)
    np.testing.assert_array_equal(z["dwdx_J"], o["dwdx_J"])
    np.testing.assert_array_equal(M["dwdx_J"], o["dwdx_J"])
    np.testing.assert_array_equal(M["dwdx_i"], o["dwdx_i"])
    assert [str(x) for x in np.atleast_1d(M["dwdx_names"])] == list(o["dwdx_names"])
    meta = z["meta"]
    for k in ("deck", "model_size", "method", "fp_mode", "reset_mode", "time", "binding"):
        assert k in meta, k
    assert meta["deck"] == DECK and meta["model_size"] == 128
    assert meta["delta_x"] == 1e-8 and meta["method"] == "central" and meta["fp_mode"] == "track"
    assert meta["reset_mode"] == "fex" and meta["reset_moved_pupil"] is True
    assert meta["binding"].endswith(os.path.join("pymacos", "macos.py"))
    assert M["meta"]["deck"] == DECK


def test_two_elements_four_dofs_equal_the_records_columns(harvest):
    """The same eight columns of MATLAB's 90, every field, row for row: this holds the field set, the stop re-aim, the
    per-field exit-pupil reset, the step and the rigid-body units all at once.  Index and names exact; the first two
    columns of the centre field EQUAL, everything else within SUBSET_REL (see there)."""
    d, o = harvest
    compare_index(o, "dwdx", "ox", all_columns=False)
    compare_subset(o, "dwdx", "ox", "dwdxall")


def test_units_rotation_per_rad_translation_per_base_unit(harvest):
    """The rms of a column over the centre field, from the record's own column: a rotation of a segment is base units of
    path per rad (a tilt moves the reflected path by about twice the lever arm: order 1e-1 to 1e1, not 1e-3 or 1e3), a
    lateral shift Tx is a dimensionless sensitivity.  The rows of the centre field are those the field table names."""
    d, o = harvest
    J, rf = o["dwdx_J"], o["dwdx_row_field"]
    c = rf == 0
    assert np.array_equal(o["dwdx_field_table"][0, :2], [0.0, 0.0])
    rms = np.sqrt(np.mean(np.ascontiguousarray(J[c]) ** 2, axis=0))
    R = np.asarray(record()["ox_dwdxall"], float)
    names = rec_names("ox_channel_names")
    sel = [names.index(x) for x in o["dwdx_names"]]
    ref = np.sqrt(np.mean(np.ascontiguousarray(R[c][:, sel]) ** 2, axis=0))     # summed in the same order as `rms`
    assert 0.05 < rms[0] < 10.0, rms[0]                                  # Elt 1 Rx
    assert 1e-4 < rms[2] < 4.0, rms[2]                                   # Elt 1 Tx
    compare("rms.Elt1Rx", [rms[0]], [ref[0]], rel=(0.0, 8e-7))             # EQUAL on a strict machine (the first column)
    # Mac, one Apple-silicon Mac 2026-12-29: worst 7.3e-8 (Rx) and 1.59e-6 (Tx), relative: ten times, rounded up
    # strict: measured 1.5e-7 relative on the machine of the record (a column that follows other pokes: see SUBSET_REL),
    # ten times, one digit up: 2e-6
    compare("rms.Elt1Tx", [rms[2]], [ref[2]], rel=(2e-6, 2e-5))


def test_reset_hook_changes_the_corner_fields(harvest, tmp_path):
    """reset_xp='fex' re-finds the pupil per field; frozen ('none') differs at the corners and not at the centre."""
    d, o = harvest
    f = _run(tmp_path, "frozen", reset_xp="none")
    J1, J0, rf = o["dwdx_J"], f["dwdx_J"], o["dwdx_row_field"]
    assert J1.shape == J0.shape
    cen = np.linalg.norm(J1[rf == 0] - J0[rf == 0]) / np.linalg.norm(J1[rf == 0])
    cor = np.linalg.norm(J1[rf == 1] - J0[rf == 1]) / np.linalg.norm(J1[rf == 1])
    assert cor > 1e-4, cor
    assert cor > 3 * cen, (cor, cen)
    assert f["meta"]["reset_moved_pupil"] is False and f["meta"]["reset_mode"] == "none"


# ------------------------------------------------------------------------------------------------ the whole run
@pytest.fixture(scope="module")
def whole(tmp_path_factory):
    """All three channels on the whole deck at model size 128 (the record's own run: 'ng' 64, zmodes_grid 4:9, the
    grid deck and the influence basis built here).  About a minute."""
    d = tmp_path_factory.mktemp("whole")
    session.macos(128)
    return d, run_sensitivities(DECK, fov_rad(), str(d), "s4", channels=("dwdx", "dwdz", "dwdgrid"), model_size=128,
                                ng=int(record()["sens_cfg_ng"]), verbose=False)


@pytest.mark.slow
def test_central_rigid_body_and_figure_modes_equal_the_record(whole):
    """The central test of the stage, dwdx and dwdz: the record's `ox_dwdxall` and `oz_dwdzall`, with the row index and
    the names."""
    d, o = whole
    M = record()
    assert o["dwdx_J"].shape == M["ox_dwdxall"].shape and o["dwdz_J"].shape == M["oz_dwdzall"].shape
    compare_channel(o, "dwdx", "ox", "dwdxall")
    compare_channel(o, "dwdz", "oz", "dwdzall")
    for c in ("dwdx", "dwdz"):
        assert o[c + "_J"].shape[0] == int(np.prod(np.asarray(M["ox_indxall_i"]).shape))


# The grid Jacobian built whole (deck and influence basis made here) against the record's `og_dwdgall`.  Measured
# 2026-12-29 on the machine of the record: largest difference 7.1e-09, which is 1.15e-09 of the largest element (6.16), in
# field LL, channel "Elt 7 Grid1"; the cause is the basis, which is MATLAB's to 4.4e-15 (masks equal) and which the finite
# difference divides by the 1e-6 step.  The bound on a strict machine is ten times that, one digit up: 2e-08 relative.  Off
# a strict machine: one Apple-silicon Mac, 2026-12-29, 6.63e-9 relative, ten times, rounded up: 7e-8.
# This is looser than the whole-channel check the code came from, which held 1e-9: that check ran at the big record's
# size, and 1.15e-9 was measured here at the record's size.
GRID_REL = (2e-8, 7e-8)


@pytest.mark.slow
def test_central_dwdgrid_whole_has_the_records_rows_and_names(whole):
    """The grid channel with everything built here (the deck by `grid.augment_rx`, the influence basis by
    `grid.segment_grid_basis`): the shape, the row index, the field table and the channel names are the record's."""
    d, o = whole
    assert o["dwdgrid_J"].shape == record()["og_dwdgall"].shape
    compare_index(o, "dwdgrid", "og")


@pytest.mark.slow
def test_central_dwdgrid_whole_is_held_to_the_record(whole):
    """The values of the grid channel with everything built here, against `og_dwdgall` and its nominal wavefront, within
    GRID_REL of the largest element (not equal: see GRID_REL).  The same harvest with the record's own basis is exact:
    `test_grid_harvest_with_the_records_basis`."""
    d, o = whole
    compare_values(o, "dwdgrid", "og", "dwdgall", rel=GRID_REL)


@pytest.mark.slow
def test_whole_run_stores_the_basis_with_the_jacobian(whole):
    """The influence basis is part of the Jacobian's definition (it is stored beside it): its masks equal the record's
    pixel for pixel, its maps within BASIS_ABS, and it reads back from the npz."""
    d, o = whole
    z = load_npz(os.path.join(d, "s4_sens.npz"))
    mine = G.sgb_from_arrays(z)
    ref = G.sgb_from_ref(RECORD)
    assert [s["iElt"] for s in mine["seg"]] == [s["iElt"] for s in ref["seg"]]
    assert mine["N"] == ref["N"] == float(record()["og_sgb_N"])
    for a, b in zip(mine["seg"], ref["seg"]):
        assert np.array_equal(a["mask"], b["mask"])
        assert a["B"].shape == b["B"].shape
        measure(f"sgb.seg{a['iElt']}.B", a["B"], b["B"])
        assert passes(float(np.abs(a["B"] - b["B"]).max()), tol(BASIS_ABS, BASIS_ABS)), a["iElt"]


# ------------------------------------------------------------------------------------------------ the grid channel alone
def test_grid_harvest_with_the_records_basis(tmp_path):
    """The grid channel alone: the record's own grid deck and influence basis (given, as MATLAB's 'influence' option),
    two elements, every field: the columns of `og_dwdgall` of those elements, EQUAL on a strict machine."""
    d = tmp_path
    shutil.copy(os.path.join(CHAIN, "s4_grid.in"), d / "s4_grid.in")
    ng = int(record()["sens_cfg_ng"])
    G.write_grid_file(str(d / f"flat{ng}.txt"), np.zeros((ng, ng)))
    sgb = G.sgb_from_ref(RECORD)
    session.macos(128)
    o = run_sensitivities(DECK, fov_rad(), str(d / "out"), "g", channels=("dwdgrid",), model_size=128,
                          grid_deck=str(d / "s4_grid.in"), grid_basis=sgb, elts=[1, 2], verbose=False)
    assert [str(x) for x in o["dwdgrid_names"]] == [f"Elt {e} Grid{k}" for e in (1, 2) for k in range(1, 7)]
    compare_channel(o, "dwdgrid", "og", "dwdgall", all_columns=False)


# ------------------------------------------------------------------------------------------------ refusals (hand)
def test_dwdsurf_is_refused(tmp_path):
    """Not compared with MATLAB."""
    with pytest.raises(ValueError, match="NOT ported"):
        run_sensitivities(DECK, fov_rad(), str(tmp_path), "x", channels=("dwdsurf",))


def test_the_single_basis_option_is_refused_by_name(tmp_path):
    """Not compared with MATLAB."""
    with pytest.raises(NotImplementedError, match="gs_zernike_segment_basis"):
        run_sensitivities(DECK, fov_rad(), str(tmp_path), "x", channels=("dwdgrid",), grid_basis_kind="single")


def test_a_deck_without_a_stop_is_refused_before_the_engine(tmp_path):
    """Not compared with MATLAB: the exit-pupil reset needs a stop (run_sensitivities.m:331-339)."""
    txt = open(DECK).read()
    nostop = "\n".join(ln for ln in txt.split("\n") if "ApStop=" not in ln)
    assert nostop != txt
    p = tmp_path / "nostop.in"
    p.write_text(nostop)
    with pytest.raises(ValueError, match="ApStop"):
        run_sensitivities(str(p), fov_rad(), str(tmp_path), "x", model_size=128, verbose=False)


FIGURELESS = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "Rx", "Rx_Roll180Frame.in")


def test_dwdz_without_figure_modes_refuses_with_a_message(tmp_path):
    """Not compared with MATLAB: a deck with a stop and no segment-local figure modes (no FreeForm element)."""
    session.macos(128)
    m = session.engine()
    init0 = m.init
    with pytest.raises(RuntimeError, match="no channels found"):
        run_sensitivities(FIGURELESS, fov_rad(), str(tmp_path), "z", channels=("dwdz",), model_size=128, verbose=False)
    assert m.init is init0                       # the driver's init guard is put back after a refusal


# ------------------------------------------------------------------------------------------------ the engine session
def test_the_engine_is_put_at_exactly_the_asked_model_size(tmp_path):
    """Not compared with MATLAB.  MATLAB's `macos.Session(model_size)` always initializes the engine at the size it is
    given, so a session that is at another (here larger) size is restarted at the asked one and stays there; a result
    at 128 must not come out of an engine at 256."""
    session.macos(256)
    assert session.size() == 256
    o = run_sensitivities(DECK, fov_rad(), str(tmp_path), "s", channels=("dwdx",), model_size=128, elts=[1],
                          dofs=("Rx", "Ry"), fields=[("C", 0.0, 0.0, 1, 1)], verbose=False)
    assert session.size() == 128
    assert o["dwdx_J"].shape == (np.asarray(record()["ox_per_field_dwdx_1"]).shape[0], 2)    # one field's rows


def test_a_larger_model_size_restarts_the_engine(tmp_path):
    """Not compared with MATLAB.  The package's session restarts at the larger size (the earlier refusal "start a new
    process" is gone): a run at 256 follows a session at 128, leaves the engine at 256, and has the same rows as at 128
    (the deck's ray grid fixes them)."""
    session.macos(128)
    session.restart(128)
    try:
        o = run_sensitivities(DECK, fov_rad(), str(tmp_path), "s", channels=("dwdx",), model_size=256, elts=[1],
                              dofs=("Rx", "Ry"), fields=[("C", 0.0, 0.0, 1, 1)], verbose=False)
        assert session.size() == 256
        assert o["dwdx_J"].shape == (np.asarray(record()["ox_per_field_dwdx_1"]).shape[0], 2)
        assert np.all(np.isfinite(o["dwdx_J"]))
        assert o["meta"]["model_size"] == 256
    finally:
        session.restart(128)
    assert session.size() == 128


def test_the_session_is_at_the_asked_size_after_a_run(tmp_path):
    """Not compared with MATLAB: after `run_sensitivities(model_size=128)` the session's size is 128, whether it started
    at 128 or not."""
    session.macos(128)
    _run(tmp_path, "g", elts=[1], dofs=("Rx", "Ry"), fields=[("C", 0.0, 0.0, 1, 1)])
    assert session.size() == 128


def test_the_drivers_init_is_a_guard_during_the_run_and_the_engines_own_after(tmp_path):
    """Not compared with MATLAB: the driver calls `init(model_size)` itself; during the run that is swallowed (the engine
    is already at that size and keeps its state), afterwards `m.init` is the binding's again."""
    session.macos(128)
    m = session.engine()
    init0 = m.init
    _run(tmp_path, "g", elts=[1], dofs=("Rx", "Ry"), fields=[("C", 0.0, 0.0, 1, 1)])
    assert m.init is init0


def test_the_pupil_of_the_deck_is_restored_after_the_run(tmp_path, monkeypatch):
    """Not compared with MATLAB (dw_multi_core.m:419-421): the per-field resets move the exit pupil; after the harvest
    the engine's pupil is the one the deck had (to 1e-14: the engine re-normalizes the direction by one ulp).  With the
    restore made a no-op the pupil stays where the last reset put it, far from that."""
    from pymacos.design.runners import sensitivities as S
    session.macos(128)
    m = session.engine()

    def moved(restore):
        with session.quiet():
            m.load(DECK)
        xp0 = [np.array(v, float, copy=True) for v in m.xp()]
        if restore is not None:
            monkeypatch.setattr(S._Hooks, "restore", restore)
        o = _run(tmp_path, "x", elts=[1], dofs=("Rx", "Ry"))
        assert o["meta"]["reset_moved_pupil"] is True                 # the resets did move it
        xp1 = [np.array(v, float, copy=True) for v in m.xp()]         # read with no load in between
        return max(float(np.abs(a - b).max()) for a, b in zip(xp0, xp1))

    assert moved(None) < 1e-14
    assert moved(lambda self: None) > 1e-8


# ------------------------------------------------------------------------------------------------ the old module names
DRIVERS = ("channels", "jacobian", "dw_dx", "dw_dz_zernike", "dw_dx_multi", "dw_dz_zernike_multi")
TESTS_DIR = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))


@pytest.fixture
def old_names(monkeypatch):
    """`app/pymacos/tests` on sys.path for the test, and every `sensitivities.*` module forgotten before and after."""
    import sys
    drop = lambda: [sys.modules.pop(k) for k in list(sys.modules) if k == "sensitivities" or k.startswith("sensitivities.")]  # noqa: E731
    drop()
    monkeypatch.syspath_prepend(TESTS_DIR)
    yield
    drop()


@pytest.mark.parametrize("name", DRIVERS)
def test_the_old_module_name_is_the_packages_module(name, old_names, monkeypatch):
    """Not compared with MATLAB, no engine.  `import sensitivities.NAME` (with `app/pymacos/tests` on the path) is the
    SAME object as `pymacos.design.runners.drivers.NAME`, so a name patched through the old module is seen through the
    new one (and by the driver's own code, which looks it up there)."""
    import importlib
    old = importlib.import_module(f"sensitivities.{name}")
    new = importlib.import_module(f"pymacos.design.runners.drivers.{name}")
    assert old is new
    from sensitivities import channels as via_from                      # the other spelling
    assert via_from is importlib.import_module("pymacos.design.runners.drivers.channels")
    attr = {"channels": "freeform_monzern_channels", "jacobian": "sensitivity_jacobian",
            "dw_dx": "dwdx_for_current_source", "dw_dz_zernike": "dwdz_for_current_source",
            "dw_dx_multi": "main", "dw_dz_zernike_multi": "main"}[name]
    sentinel = object()
    monkeypatch.setattr(old, attr, sentinel)
    assert getattr(new, attr) is sentinel


def test_a_driver_command_line_runs_through_the_thin_file():
    """Not compared with MATLAB: `python -m sensitivities.dw_dx --help` (argparse answers before any engine start) and the
    file run as a script both exit with code 0 and print the driver's usage."""
    import subprocess
    import sys
    env = dict(os.environ, PYTHONPATH=TESTS_DIR)
    env.pop("PYMACOS_SRC", None)
    for cmd in ([sys.executable, "-B", "-m", "sensitivities.dw_dx", "--help"],
                [sys.executable, "-B", os.path.join(TESTS_DIR, "sensitivities", "dw_dz_zernike_multi.py"), "--help"]):
        r = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=120)
        assert r.returncode == 0, (cmd, r.stderr[-800:])
        assert "usage:" in r.stdout and "--model-size" in r.stdout


# ------------------------------------------------------------------------------------------------ the fingerprint
FP = os.path.join(CHAIN, "s4_jacobians.fp.json")
# The record's fingerprint (per array: its size, its Frobenius norm, the 2-norm of up to 64 columns with their indices)
# against the whole run.  The norms are sums in another order than MATLAB's, so they are not equal to the last bit even
# where J is.  Measured 2026-12-29 on the machine of the record, relative to the array's Frobenius norm / the largest
# column norm: dwdx 1.7e-16 / 2.3e-15, dwdz 7.2e-16 / 5.5e-15, dwdgrid 2.4e-13 / 2.9e-12 (the grid Jacobian is MATLAB's to
# 1.15e-9 only: see GRID_REL).  Bounds: ten times, one digit up.  Off a strict machine the bound of the Jacobian itself
# (REL_OTHER, measured on one Apple-silicon Mac) is not smaller than the norm's difference, so it serves there.
FP_BOUNDS = {"dwdx": (2e-15, 3e-14), "dwdz": (6e-15, 6e-14), "dwdgrid": (3e-12, 3e-11)}


@pytest.mark.slow
@pytest.mark.parametrize("key,ch", (("dwdxall", "dwdx"), ("dwdzall", "dwdz"), ("dwdgall", "dwdgrid")))
def test_the_whole_run_matches_the_records_fingerprint(whole, key, ch):
    import json
    d, o = whole
    fp = json.load(open(FP))
    e = next(x for x in fp["fields"] if x["name"] == key)
    J = o[ch + "_J"]
    assert list(J.shape) == list(e["size"]) and J.shape[1] == e["ncol"]
    ci = np.atleast_1d(e["col_idx"]).astype(int) - 1
    want = np.atleast_1d(e["col_nrm"]).astype(float)
    got = np.linalg.norm(J[:, ci], axis=0)
    fro = np.linalg.norm(J)
    measure(f"fp.{ch}.fro", [fro], [e["fro"]])
    measure(f"fp.{ch}.col", got, want)
    b_fro = tol(FP_BOUNDS[ch][0], REL_OTHER[ch]) * e["fro"]
    b_col = tol(FP_BOUNDS[ch][1], REL_OTHER[ch]) * float(want.max())
    assert passes(abs(fro - e["fro"]), b_fro), (abs(fro - e["fro"]), b_fro)
    assert passes(float(np.abs(got - want).max()), b_col), (float(np.abs(got - want).max()), b_col)
