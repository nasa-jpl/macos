"""Step D7b: `System.sensitivities` (and so `pymacos.design.sens.dw_dx`, `dw_dz_zernike`) against the six recorded calls of
MATLAB's record, REF.e5 (ref/d7/d7_ref.mat, made by ref/d7/export_d7.m), run in the record's order on one System and
one engine at model size 128, then `evaluate` once more (`ev_after_sens`).

Every numeric field of `rigid` and `zern` is compared: where d5_cases.strict() the Jacobians, the nominal map and
vector, the index, the mask, the element and DOF numbers are EQUAL to MATLAB's (`==`, NaN places equal); elsewhere the
Jacobians within d7_cases.jac_bound (the wavefront's bound over twice the step) and the rest within TOL, and the index and the
mask still equal.  Texts are equal (`rx_path` by base name).  The record's cell of six is run once, in a module
fixture, and every test reads it."""
import os

import numpy as np
import pytest

from d7_cases import E5, L, driver_equal, exact, ints, load_ref, same, txt, f64
from pymacos.design.errors import DesignError
from pymacos.design.system import System

pytestmark = pytest.mark.needs_macos
REF = load_ref()
Q = REF.e5

CALLS = {   # name -> the keyword arguments of export_d7.m's call
    "sens": dict(dofs=["Rx", "Tz"], zmode_start=4, n_zcoef=5),
    "sens_rigid": dict(families=["rigid"]),
    "sens_none": dict(families=["rigid"], dofs=["Tx"], fp_mode="none"),
    "sens_srs": dict(families=["rigid"], dofs=["Tx"], fp_mode="srs"),
    "sens_zern": dict(families=["zern"], zmode_start=4, n_zcoef=6, delta_zern=2e-6),
    "sens_grid": dict(families=["rigid"], dofs=["Tz"], ngridpts=31, delta_rigid=2e-8),
}


@pytest.fixture(scope="module")
def runs():
    s = System.from_rx(E5, model_size=128)
    s.clear_vars()
    out = {}
    for name, kw in CALLS.items():                       # the record's order
        out[name] = s.sensitivities(**kw)
    s.clear_vars()
    s.vary(2, "despace", bounds=[-1, 1], unit="mm")
    out["ev_after_sens"] = s.evaluate(0.10)
    s.clear_vars()
    return out


@pytest.mark.parametrize("name", list(CALLS))
def test_call_against_the_record(runs, name):
    o, R = runs[name], getattr(Q, name)
    assert list(o) == list(R._fieldnames) == ["rigid", "zern", "families", "rx_path", "model_size"]
    assert o["families"] == [str(q) for q in np.atleast_1d(R.families)]
    assert os.path.basename(o["rx_path"]) == txt(R.rx_path)
    assert o["model_size"] == ints(R.model_size)
    for fam, jac in (("rigid", "dwdx"), ("zern", "dwdz")):
        rec = getattr(R, fam)
        if hasattr(rec, "_fieldnames"):
            driver_equal(o[fam], rec, jac, "%s.%s" % (name, fam))
        else:
            assert o[fam] is None and np.asarray(rec).size == 0, (name, fam)       # MATLAB: []


def test_shapes_of_the_six_calls(runs):
    # the columns: rigid = 11 optics x the DOFs asked for; zern = (MonZern elts + Zern elts) x modes
    want = {"sens": (22, 18), "sens_rigid": (66, None), "sens_none": (11, None), "sens_srs": (11, None),
            "sens_zern": (None, 27), "sens_grid": (11, None)}
    for name, (nr, nz) in want.items():
        r, z = runs[name]["rigid"], runs[name]["zern"]
        assert (r is None) == (nr is None) and (z is None) == (nz is None), name
        if r is not None:
            assert r["dwdx"].shape[1] == nr
        if z is not None:
            assert z["dwdz"].shape[1] == nz
    assert runs["sens_grid"]["rigid"]["dwdx"].shape[0] == 552 and runs["sens"]["rigid"]["dwdx"].shape[0] == 10245


def test_detector_columns(runs):
    # the detector is the last element (13): in 'track' all six of its columns are there and move the wavefront
    # (the record's largest magnitudes are 1e-4 to 5e-1); a lateral shift of it changes nothing at the exit pupil
    # (element 12), under 'none' as under 'srs' (the record: both zero)
    r = runs["sens_rigid"]["rigid"]
    assert r["channel_names"][-6:] == ["Elt 13 %s" % d for d in ("Rx", "Ry", "Rz", "Tx", "Ty", "Tz")]
    assert np.all(np.max(np.abs(r["dwdx"][:, -6:]), axis=0) > 1e-5)
    for name in ("sens_none", "sens_srs"):
        o = runs[name]["rigid"]
        assert o["channel_names"][-1] == "Elt 13 Tx" and np.all(o["dwdx"][:, -1] == 0.0)
        assert np.all(o["dof_idx"] == 3.0)


def test_engine_usable_after_the_six_calls(runs):
    r = runs["ev_after_sens"]
    o = Q.ev_after_sens
    same(r["merit"], o.merit, "merit after the sensitivities")
    assert r["nRays"] == ints(o.nRays)
    exact(r["x"], np.atleast_1d(f64(o.x)), "x echo")


def test_unknown_dof_name_is_the_stored_error():
    s = System.from_rx(E5, model_size=128)
    stored = [e for e in L(REF.cass.errors) if txt(e.call).startswith("sensitivities")]
    assert len(stored) == 1
    with pytest.raises(DesignError) as ei:
        s.sensitivities(families=["rigid"], dofs=["Rq"])
    assert ei.value.identifier == txt(stored[0].id) == "macos:design:System:dofName"
    assert str(ei.value) == txt(stored[0].msg)


@pytest.mark.parametrize("opt,val", [("elts", [2]), ("include_source", True), ("include_non_optics", True),
                                    ("stop_elt", 3), ("stop_obj_pos", [0, 0, 1]), ("groups", {"a": 1}),
                                    ("groups_auto", True), ("compute_los", True), ("src_samp", 33),
                                    ("orient", "xy"), ("sign", "wavefront"), ("opd_ref", "mean"),
                                    ("piston", "remove"), ("src_stop_mode", "elt"), ("group_smart_stop", False)])
def test_dw_dx_refuses_every_not_ported_option(opt, val):
    from pymacos.design import sens
    with pytest.raises(DesignError) as ei:
        sens.dw_dx(E5, **{opt: val})
    assert ei.value.identifier == "pydesign:sens:notPorted" and ("'%s'" % opt) in str(ei.value)


@pytest.mark.parametrize("opt,val", [("elts", [2]), ("compute_los", True), ("src_samp", 33), ("orient", "xy"),
                                    ("sign", "wavefront"), ("opd_ref", "chief"), ("spot_elt", 4)])
def test_dw_dz_zernike_refuses_every_not_ported_option(opt, val):
    from pymacos.design import sens
    with pytest.raises(DesignError) as ei:
        sens.dw_dz_zernike(E5, **{opt: val})
    assert ei.value.identifier == "pydesign:sens:notPorted" and ("'%s'" % opt) in str(ei.value)


def test_ngridpts_256_is_clamped_by_the_engine_and_changes_nothing():
    # the deck's own grid is 256 and the load already gives 128, so the override of 256 changes nothing: the
    # engine clamps it, MATLAB's warning is raised, and the Jacobian is the record's
    import warnings
    s = System.from_rx(E5, model_size=128)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        o = s.sensitivities(families=["rigid"], dofs=["Rx", "Tz"], ngridpts=256)
    ids = [x.message.identifier for x in w if hasattr(x.message, "identifier")]
    assert ids == ["macos:dw_dx:ngridpts"], ids
    msg = [str(x.message) for x in w if hasattr(x.message, "identifier")][0]
    assert msg == "ngridpts=256 clamped to 128 by the engine (3..model-size limit)", msg
    from d7_cases import jac_bound, same_jac
    same_jac(o["rigid"]["dwdx"], Q.sens.rigid.dwdx, "ngridpts 256", bound=jac_bound(o["rigid"], "dwdx"))


def test_ngridpts_2_warns_and_runs():
    # not compared with MATLAB (no record exists): the engine's clamp of 2 is whatever it is; the call goes on
    import warnings
    from pymacos.design import session
    s = System.from_rx(E5, model_size=128)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        o = s.sensitivities(families=["rigid"], dofs=["Tz"], ngridpts=2)
    ids = [x.message.identifier for x in w if hasattr(x.message, "identifier")]
    assert ids == ["macos:dw_dx:ngridpts"], ids
    kept = int(session.engine().src_sampling())
    print("ngridpts=2: engine kept", kept, "shape", o["rigid"]["dwdx"].shape)
    assert kept != 2 and o["rigid"]["dwdx"].shape[1] == 11
