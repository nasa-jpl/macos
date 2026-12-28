"""Step D7b: hand tests of `pymacos.design.sens` (made-up numbers, a stand-in engine that records its calls, no stored MATLAB
result).  Each test carries `# not compared with MATLAB`.  No engine is started."""
import math
import warnings

import numpy as np
import pytest

from pymacos.design import sens
from pymacos.design.errors import DesignError, DesignWarning
from pymacos.design.sens import (FocalPlaneChannel, RigidBodyChannel, ZernikeCoefChannel, apply_ngridpts,
                           apply_opd_convention, build_zernike_channels, dw_dx, dwdx_for_current_source, m2v,
                           output_scale_fn, parse_rx_modes_, rigid_body_channels, wf_elt_auto)


class Fake:
    """A stand-in for MATLAB's Session: records every call in `log`, holds the poses it is given."""

    def __init__(self, n_elt=4, cbm=0.5, elt_id=8, kr=0.0, ff=(), ze=()):
        self.log = []
        self.n, self._cbm, self.elt_id, self.kr, self.ff, self.ze = n_elt, cbm, elt_id, kr, list(ff), list(ze)
        self.trans = np.zeros((n_elt + 2, 3))
        self.rot = np.zeros((n_elt + 2, 3))
        self.vpt = {}
        self.psi = {}
        self.rpt = {}
        self.csys = np.eye(6)
        self.coef = {}
        self.sampling = 7

    def load_rx(self, p):
        self.log.append(("load_rx",))

    def num_elt(self):
        self.log.append(("num_elt",))
        return self.n

    def cbm(self):
        self.log.append(("cbm",))
        return self._cbm

    def get_elt_info(self, k):
        self.log.append(("get_elt_info", k))
        return {"elt_id": self.elt_id, "type": "Return" if self.elt_id == 8 else "FocalPlane"}

    def get_elt_kr(self, k):
        self.log.append(("get_elt_kr", k))
        return self.kr

    def perturb(self, srf, rotation, translation):
        self.log.append(("perturb", srf, tuple(rotation), tuple(translation)))
        self.rot[srf] += rotation
        self.trans[srf] += translation

    def modify(self):
        self.log.append(("modify",))

    def trace(self, srf):
        self.log.append(("trace", srf))

    def sxp(self):
        self.log.append(("sxp",))

    def srs(self, a, b):
        self.log.append(("srs", a, b))

    def get_elt_vpt(self, e):
        self.log.append(("get_vpt", e))
        return self.vpt[e].copy()

    def set_elt_vpt(self, e, v):
        self.log.append(("set_vpt", e))
        self.vpt[e] = np.array(v, dtype=float)

    def get_elt_psi(self, e):
        self.log.append(("get_psi", e))
        return self.psi[e].copy()

    def set_elt_psi(self, e, v):
        self.log.append(("set_psi", e))
        self.psi[e] = np.array(v, dtype=float)

    def get_elt_rpt(self, e):
        self.log.append(("get_rpt", e))
        return self.rpt[e].copy()

    def set_elt_rpt(self, e, v):
        self.log.append(("set_rpt", e))
        self.rpt[e] = np.array(v, dtype=float)

    def get_elt_csys(self, e):
        self.log.append(("csys", e))
        return {"csys": self.csys}

    def find_freeform_elts(self):
        return np.array(self.ff, dtype=float)

    def find_zern_elts(self, rx_path=None):
        return np.array(self.ze, dtype=float)

    def get_elt_zrn_coef(self, kind, e, m):
        self.log.append(("get_coef", kind, e, m))
        return np.array([self.coef.get((kind, e, m), 0.5)])

    def set_elt_zrn_coef(self, kind, e, m, val):
        self.log.append(("set_coef", kind, e, m, val))
        self.coef[(kind, e, m)] = val

    def get_src_sampling(self):
        return self.sampling

    def set_src_sampling(self, n):
        self.log.append(("set_sampling", n))
        self.sampling = min(int(n), 20)

    def calls(self, name):
        return [c for c in self.log if c[0] == name]


def kinds_of(log):
    return [c[0] for c in log]


RX = """\
iElt= 3
Element= FocalPlane
iElt= 1
Element= Reflector
Surface= Zernike
nZernCoef= 4
ZernModes= 4 5
7 9
iElt= 2
Element= Reference
iElt= 5
Element= Refractor Foo
Surface= Conic
iElt= 4
Element= Return
"""


@pytest.fixture
def rx(tmp_path):
    p = tmp_path / "made_up.in"
    p.write_text(RX)
    return str(p)


# ---- the rigid channel: increments ------------------------------------------------------------------------------
def test_rigid_channel_apply_plus_minus_restore_are_increments():
    # not compared with MATLAB.  +d, -d, restore -> three perturbations of +d, -2d, +d on the same axis
    f = Fake()
    ch = RigidBodyChannel(f, 2, 3)                     # Tx
    d = 3e-8
    ch.apply(+d)
    ch.apply(-d)
    ch.restore()
    p = f.calls("perturb")
    assert [c[1] for c in p] == [2, 2, 2]
    assert [c[3] for c in p] == [(d, 0.0, 0.0), (-2 * d, 0.0, 0.0), (d, 0.0, 0.0)]
    assert all(c[2] == (0.0, 0.0, 0.0) for c in p)
    assert kinds_of(f.log) == ["perturb", "modify"] * 3          # MODIFY after each, or the trace is stale
    assert f.trans[2, 0] == 0.0                                  # back at the start


def test_rigid_channel_zero_increment_is_skipped_and_rotation_axis():
    # not compared with MATLAB
    f = Fake()
    ch = RigidBodyChannel(f, 1, 1)                     # Ry: a rotation, the second axis
    ch.restore()
    ch.apply(0)
    assert f.log == []
    ch.apply(2e-6)
    ch.apply(2e-6)                                     # same value again: no increment
    assert [(c[2], c[3]) for c in f.calls("perturb")] == [((0.0, 2e-6, 0.0), (0.0, 0.0, 0.0))]
    assert ch.name() == "Elt 1 Ry" and ch.kind() == "RigidBody"
    assert RigidBodyChannel(f, 4, 5).name() == "Elt 4 Tz"


def test_rigid_channel_refuses_bad_dof_and_element():
    # not compared with MATLAB
    f = Fake()
    for args in ((1, 6), (1, -1), (1, 2.5), (0, 1), (1.5, 1)):
        with pytest.raises(DesignError):
            RigidBodyChannel(f, *args)


# ---- the detector channel: the four fp_modes ----------------------------------------------------------------------
def test_focal_plane_channel_each_mode_makes_its_own_calls():
    # not compared with MATLAB.  Detector 4, exit pupil 3 (nElt - 1)
    seq = {}
    for mode in ("none", "sxp", "srs"):
        f = Fake(n_elt=4)
        FocalPlaneChannel(f, 4, 3, mode=mode).apply(1e-6)
        seq[mode] = f.log
    assert seq["none"] == [("perturb", 4, (0.0, 0.0, 0.0), (1e-6, 0.0, 0.0)), ("modify",)]
    assert seq["sxp"] == seq["none"] + [("trace", 4), ("sxp",)]
    assert seq["srs"] == [("perturb", 4, (0.0, 0.0, 0.0), (1e-6, 0.0, 0.0)), ("modify",), ("num_elt",), ("trace", 4),
                          ("srs", 3, 4)]


def _tracked(dof, inc, ep_elt=-1, csys=None):
    f = Fake(n_elt=4)
    for e in (3, 4):
        f.vpt[e] = np.array([1.0, 2.0, 3.0]) if e == 3 else np.zeros(3)
        f.psi[e] = np.array([0.0, 0.0, 1.0])
        f.rpt[e] = np.array([0.0, 0.0, 10.0]) if e == 4 else np.array([1.0, 2.0, 3.0])
    if csys is not None:
        f.csys = csys
    FocalPlaneChannel(f, 4, dof, mode="track", ep_elt=ep_elt).apply(inc)
    return f


def test_focal_plane_track_lateral_translation_drags_the_pupil():
    # not compared with MATLAB.  Tx: the pupil gets the same vector; then modify, save, trace, sxp, restore, modify
    f = _tracked(3, 2e-6)
    assert f.calls("perturb") == [("perturb", 4, (0.0, 0.0, 0.0), (2e-6, 0.0, 0.0)),
                                  ("perturb", 3, (0.0, 0.0, 0.0), (2e-6, 0.0, 0.0))]
    names = kinds_of(f.log)
    assert names[names.index("modify"):] == ["modify", "num_elt", "get_vpt", "get_psi", "get_rpt", "trace", "sxp",
                                             "set_vpt", "set_psi", "set_rpt", "modify"]
    assert f.calls("trace") == [("trace", 4)]
    assert list(f.vpt[3]) == [1.0, 2.0, 3.0] and list(f.psi[3]) == [0.0, 0.0, 1.0]       # restored after SXP


def test_focal_plane_track_axial_translation_leaves_the_pupil():
    # not compared with MATLAB
    f = _tracked(5, 2e-6)
    assert [c[1] for c in f.calls("perturb")] == [4]


def test_focal_plane_track_rotation_uses_the_local_to_global_matrix():
    # not compared with MATLAB.  Rx of 1e-3 about a detector whose frame is turned 90 degrees about z:
    # theta_global = R * [1e-3 0 0] = [0 1e-3 0]; v + theta x (v - rpt) with v = [1 2 3], rpt = [0 0 10]:
    # theta x [1 2 -7] = [-7e-3 0 -1e-3]; psi [0 0 1] + theta x psi = [1e-3 0 1] / sqrt(1 + 1e-6)
    R = np.eye(6)
    R[:3, :3] = [[0, -1, 0], [1, 0, 0], [0, 0, 1]]
    f = _tracked(0, 1e-3, csys=R)
    assert [c[1] for c in f.calls("perturb")] == [4]                 # only the detector is perturbed
    # the pupil's pose was set to the rotated one, then SXP, then set back to the saved: look at the first set
    sets = [c for c in f.log if c[0].startswith("set_")]
    assert [c[0] for c in sets] == ["set_vpt", "set_psi", "set_rpt"] * 2
    # reproduce the first three writes from a second run that stops before the restore
    g = Fake(n_elt=4)
    g.vpt[3], g.psi[3], g.rpt[3] = np.array([1.0, 2.0, 3.0]), np.array([0.0, 0.0, 1.0]), np.array([1.0, 2.0, 3.0])
    g.rpt[4] = np.array([0.0, 0.0, 10.0])
    g.csys = R
    ch = FocalPlaneChannel(g, 4, 0, mode="track")
    ch.rotate_ep_about_fp_rpt(3, 1e-3)
    assert np.allclose(g.vpt[3], [1.0 - 7e-3, 2.0, 3.0 - 1e-3], rtol=1e-14, atol=0)
    assert np.allclose(g.psi[3], np.array([1e-3, 0.0, 1.0]) / math.sqrt(1.0 + 1e-6), rtol=1e-14, atol=0)
    assert np.allclose(g.rpt[3], [1.0 - 7e-3, 2.0, 3.0 - 1e-3], rtol=1e-14, atol=0)      # the pupil's rpt = its vpt here


def test_focal_plane_ep_elt_and_modes_checked():
    # not compared with MATLAB
    f = Fake(n_elt=9)
    assert FocalPlaneChannel(f, 9, 2, mode="sxp", ep_elt=6).resolve_ep() == 6
    assert FocalPlaneChannel(f, 9, 2).resolve_ep() == 8
    with pytest.raises(DesignError):
        FocalPlaneChannel(f, 9, 2, mode="srx")


# ---- the Zernike channel: absolute values from a snapshot -------------------------------------------------------
def test_zernike_channel_snapshot_once_then_absolute_values():
    # not compared with MATLAB.  The coefficient read is 0.5 the first time; later reads would say something else
    f = Fake()
    ch = ZernikeCoefChannel(f, 3, 7, "MonZern")
    ch.restore()                                         # before the first apply: nothing
    assert f.log == []
    ch.apply(+1e-6)
    f.coef[("MonZern", 3, 7)] = 99.0                     # the engine's value moved; the snapshot must not be re-read
    ch.apply(-1e-6)
    ch.restore()
    assert f.calls("get_coef") == [("get_coef", "MonZern", 3, 7)]
    assert [c[4] for c in f.calls("set_coef")] == [0.5 + 1e-6, 0.5 - 1e-6, 0.5]
    assert kinds_of(f.log) == ["get_coef", "set_coef", "modify", "set_coef", "modify", "set_coef", "modify"]
    assert ch.name() == "Elt 3 MonZern7" and ch.kind() == "MonZern"


def test_zernike_channel_kinds_and_refusals():
    # not compared with MATLAB
    f = Fake()
    assert [sens.FFZernChannel(f, 2, 4).kind(), sens.ZernChannel(f, 2, 4).kind(),
            sens.MonZernChannel(f, 2, 4).kind()] == ["FFZern", "Zern", "MonZern"]
    for args in ((0, 4, "Zern"), (1, 0, "Zern"), (1, 4, "Wavy"), (1, 4.5, "Zern")):
        with pytest.raises(DesignError):
            ZernikeCoefChannel(f, *args)


# ---- channel lists and their order ---------------------------------------------------------------------------------
def test_rigid_body_channels_elements_by_number_dofs_as_given(rx):
    # not compared with MATLAB.  The file lists 3, 1, 2, 5, 4; Reference (2) and Return (4) are left out
    f = Fake()
    ch = rigid_body_channels(f, rx, dofs=[5, 0])
    assert [c.name() for c in ch] == ["Elt 1 Tz", "Elt 1 Rx", "Elt 3 Tz", "Elt 3 Rx", "Elt 5 Tz", "Elt 5 Rx"]
    assert [type(c).__name__ for c in ch] == ["RigidBodyChannel", "RigidBodyChannel", "FocalPlaneChannel",
                                              "FocalPlaneChannel", "RigidBodyChannel", "RigidBodyChannel"]
    assert [c.mode for c in ch if isinstance(c, FocalPlaneChannel)] == ["track", "track"]
    allc = rigid_body_channels(f, rx, dofs=[3], include_non_optics=True)
    assert [c.iElt for c in allc] == [1.0, 2.0, 3.0, 4.0, 5.0]
    # a requested element that is not eligible is named, with the reason
    with pytest.raises(DesignError) as ei:
        rigid_body_channels(f, rx, dofs=[3], elts=[1, 2])
    assert ei.value.identifier == "macos:channels:eltNotEligible" and "elt 2: " in str(ei.value)


def test_zernike_blocks_fixed_order_whatever_the_kinds_order(rx):
    # not compared with MATLAB.  Freeform 2 and 4, Zernike 1 and 6; modes 4..5.  The blocks: monzern, ffzern, zern
    f = Fake(ff=[2, 4], ze=[1, 6])
    modes = np.array([4.0, 5.0])
    for kinds in (["zern", "ffzern", "monzern"], ["monzern", "ffzern", "zern"], ["ZERN", "MonZern", "FFZern"]):
        ch = build_zernike_channels(f, rx, kinds, modes, [2, 4], [1, 6])
        assert [c.name() for c in ch] == (
            ["Elt %d MonZern%d" % (e, m) for e in (2, 4) for m in (4, 5)]
            + ["Elt %d FFZern%d" % (e, m) for e in (2, 4) for m in (4, 5)]
            + ["Elt %d Zern%d" % (e, m) for e in (1, 6) for m in (4, 5)])
    ch = build_zernike_channels(f, rx, ["zern", "wobble"], modes, [2, 4], [1, 6])
    assert [c.kind() for c in ch] == ["Zern"] * 4                  # an unknown kind is ignored, as MATLAB's


def test_rx_scans_of_the_builders(rx):
    # not compared with MATLAB
    assert list(sens.find_zern_elts(rx)) == [1.0]
    assert sens.parse_rx_actual_optic_elts_(rx) == {1: "Reflector", 3: "FocalPlane", 5: "Refractor"}
    m = parse_rx_modes_(rx, "nZernCoef", "ZernModes")
    assert list(m) == [1] and list(m[1]) == [4.0, 5.0, 7.0, 9.0]          # the list continues on the next line


def test_parse_rx_modes_default_and_truncation(tmp_path):
    # not compared with MATLAB
    p = tmp_path / "m.in"
    p.write_text("iElt= 2\nnMonZernCoef= 3\niElt= 7\nnMonZernCoef= 2\nMonZernModes= 6, 8, 10\niElt= 9\n")
    m = parse_rx_modes_(str(p), "nMonZernCoef", "MonZernModes")
    assert list(m[2]) == [1.0, 2.0, 3.0] and list(m[7]) == [6.0, 8.0] and 9 not in m


# ---- m2v, the pupil index, the finite difference ---------------------------------------------------------------------
def test_m2v_is_column_major_and_one_based():
    # not compared with MATLAB
    a = np.array([[0.0, 5.0, 0.0], [7.0, 0.0, 9.0]])
    v, ix = m2v(a)
    assert list(v) == [7.0, 5.0, 9.0]                                  # down the first column, then the second...
    assert list(ix["i"]) == [2.0, 1.0, 2.0] and list(ix["j"]) == [1.0, 2.0, 3.0] and list(ix["size"]) == [2.0, 3.0]
    assert list(m2v(a * 2, ix)) == [14.0, 10.0, 18.0]


class Chan:
    """A channel whose perturbation shifts a made-up map by `coef * state`."""

    def __init__(self, coef, dof_idx=None):
        self.coef, self.state = np.asarray(coef, dtype=float), 0.0
        if dof_idx is not None:
            self.dof_idx = dof_idx

    def apply(self, v):
        self.state = v

    def restore(self):
        self.state = 0.0

    def name(self):
        return "chan"


def _sweep(chans, base, mask, **kw):
    def wf():
        return base + sum(c.coef * c.state for c in chans)
    return dwdx_for_current_source(chans, wf, kw.pop("delta", 1e-8), mask_func=lambda: mask, **kw)


def test_pupil_is_the_engine_mask_not_the_nonzero_pixels():
    # not compared with MATLAB.  A valid ray whose OPD is exactly 0 stays in; a pixel outside the mask that is
    # nonzero stays out
    base = np.array([[0.0, 2.0], [3.0, 4.0]])
    mask = np.array([[True, True], [False, True]])
    c = Chan(np.ones((2, 2)), 0)
    dwdx, w2, wv, ix, names = _sweep([c], base, mask)
    assert wv.shape == (3,) and list(wv) == [0.0, 2.0, 4.0] and dwdx.shape == (3, 1)
    assert list(ix["i"]) == [1.0, 1.0, 2.0] and list(ix["j"]) == [1.0, 2.0, 2.0]
    assert names == ["chan"]


def test_central_difference_forms_two_delta_first():
    # not compared with MATLAB.  (w+ - w-) / (2 * delta): three pairs whose quotient differs in the last bit
    # from the multiplication by the reciprocal of 2 * delta
    wp = np.array([0.019582, 0.006673, -0.012333])
    wm = np.array([0.019581900973, 0.006672973235, -0.012333042768000001])
    d = 1e-8
    base = np.zeros((1, 3))

    class Two:
        dof_idx = 3

        def __init__(self):
            self.s = 0.0

        def apply(self, v):
            self.s = v

        def restore(self):
            self.s = 0.0

        def name(self):
            return "two"
    ch = Two()

    def wf():
        return (wp if ch.s > 0 else wm if ch.s < 0 else base[0]).reshape(1, 3)
    out = dwdx_for_current_source([ch], wf, d, mask_func=lambda: np.ones((1, 3), dtype=bool))[0][:, 0]
    assert list(out) == list((wp - wm) / (2 * d))
    assert list(out) != list((wp - wm) * (1 / (2 * d)))


def test_forward_difference_and_output_scale_after_the_division():
    # not compared with MATLAB.  Forward: (w+ - w_nom) / delta; then the separate multiply by the scale
    base = np.array([[1.0, 2.0, 0.0, 4.0]])
    mask = np.array([[True, True, False, True]])
    c = Chan(np.array([[0.3, 0.7, 5.0, 1.1]]), 3)
    d = 2e-8
    dwdx, _w2, wv, _ix, _n = _sweep([c], base, mask, delta=d, method="forward", output_scale_fn=lambda ch: 0.3048)
    w_plus = np.array([1.0 + 0.3 * d, 2.0 + 0.7 * d, 4.0 + 1.1 * d])
    assert list(dwdx[:, 0]) == list(((w_plus - wv) / d) * 0.3048)


def test_per_dof_delta_from_six_numbers():
    # not compared with MATLAB.  A (1,6) delta: the channel's DOF index picks its step, rotations first.  Each channel
    # records the values apply() receives, and the map is quadratic so a wrong step changes the quotient too
    seen = {}

    class Rec(Chan):
        def apply(self, v):
            seen.setdefault(self.dof_idx, []).append(v)
            super().apply(v)

    base = np.zeros((1, 2))
    mask = np.ones((1, 2), dtype=bool)
    rot, trn = Rec(np.array([[1.0, 2.0]]), 1), Rec(np.array([[1.0, 2.0]]), 4)
    dl = np.array([1e-9, 2e-9, 3e-9, 4e-9, 5e-9, 6e-9])
    _sweep([rot, trn], base, mask, delta=dl)
    assert seen == {1: [2e-9, -2e-9], 4: [5e-9, -5e-9]}
    with pytest.raises(DesignError) as ei:
        _sweep([rot], base, mask, delta=np.zeros(5))
    assert ei.value.identifier == "macos:dwdx_for_current_source:deltaSize"


def test_dw_dz_zernike_has_only_matlabs_options(rx):
    # not compared with MATLAB.  dw_dx's source and group options are not dw_dz_zernike's
    for name in ("src_stop_mode", "group_smart_stop", "include_source", "fp_mode"):
        with pytest.raises(TypeError):
            sens.dw_dz_zernike(rx, session=Fake(), **{name: 1})


def test_engine_session_checks_the_model_size_first():
    # not compared with MATLAB
    with pytest.raises(DesignError) as ei:
        sens.EngineSession(100)
    assert ei.value.identifier == "macos:init:badModelSize" and "got 100." in str(ei.value)


def test_sensitivities_refuses_a_bare_string_for_a_list():
    # not compared with MATLAB.  A Python-only guard: a string would be taken one character at a time
    from pymacos.design.system import System
    s = System()
    s._spec = {"source": "import", "rx_path": "x.in", "model_size": 128, "n_elt": 3}
    for kw in ({"families": "rigid"}, {"dofs": "Rx"}, {"zern_kinds": "zern"}):
        with pytest.raises(DesignError) as ei:
            s.sensitivities(**kw)
        assert ei.value.identifier == "pydesign:System:cellstr" and list(kw)[0] in str(ei.value)


def test_output_scale_translations_by_cbm_rotations_by_one():
    # not compared with MATLAB
    fn = output_scale_fn(0.3048)
    assert [fn(Chan([0], k)) for k in range(6)] == [1, 1, 1, 0.3048, 0.3048, 0.3048]
    assert fn(Chan([0])) == 1                                         # a channel with no dof_idx
    assert output_scale_fn(1)(Chan([0], 4)) == 1


# ---- the helpers ---------------------------------------------------------------------------------------------------
def test_wf_elt_auto_pupil_check_and_flat_warning():
    # not compared with MATLAB
    assert wf_elt_auto(Fake(), 7) == 7
    f = Fake(n_elt=6, elt_id=2)
    with pytest.raises(DesignError) as ei:
        wf_elt_auto(f, -1)
    assert ei.value.identifier == "macos:dw_dx:noPupil" and str(ei.value).startswith("nElt-1 (elt 5) is a FocalPlane,")
    f = Fake(n_elt=6, elt_id=3, kr=1e22)
    with pytest.warns(DesignWarning) as w:
        assert wf_elt_auto(f, -1) == 5
    assert w[0].message.identifier == "macos:dw_dx:flatPupil"
    f = Fake(n_elt=6, elt_id=8, kr=-50.0)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert wf_elt_auto(f, -1) == 5


def test_apply_ngridpts(capsys):
    # not compared with MATLAB
    f = Fake()
    apply_ngridpts(f, None, "dw_dx")
    assert f.log == [] and capsys.readouterr().out == ""
    apply_ngridpts(f, 15.0, "dw_dx")
    assert f.calls("set_sampling") == [("set_sampling", 15.0)]
    assert capsys.readouterr().out == "[setup] ray-grid sampling override: nGridPts = 15\n"
    with pytest.warns(DesignWarning) as w:
        apply_ngridpts(f, 31.0, "dw_dz_zernike")
    assert w[0].message.identifier == "macos:dw_dz_zernike:ngridpts"
    assert str(w[0].message) == "ngridpts=31 clamped to 20 by the engine (3..model-size limit)"


def test_apply_opd_convention():
    # not compared with MATLAB
    o = {"dwdx": np.array([[1.0, -2.0]]), "w_nom_2d": np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]),
         "w_nom_vec": np.array([1.0, 4.0]),
         "indx": {"i": np.array([1.0, 2.0]), "j": np.array([1.0, 1.0]), "size": np.array([2.0, 3.0])}}
    r = apply_opd_convention({k: (v.copy() if hasattr(v, "copy") else v) for k, v in o.items()}, "xy", "wavefront")
    assert r["w_nom_2d"].shape == (3, 2) and list(r["indx"]["size"]) == [3.0, 2.0]
    assert list(r["indx"]["i"]) == [1.0, 1.0] and list(r["indx"]["j"]) == [1.0, 2.0]
    assert r["dwdx"][0, 1] == 2.0 and r["w_nom_2d"][0, 1] == -4.0 and list(r["w_nom_vec"]) == [-1.0, -4.0]
    assert (r["opd_orient"], r["opd_sign"]) == ("xy", "wavefront")
    k = apply_opd_convention(dict(o), "raw", "opl")
    assert k["dwdx"][0, 1] == -2.0 and k["opd_sign"] == "opl"
    assert sens.piston({}, "keep") == {"opd_piston": "kept"}


# ---- the driver on the stand-in engine: the order of the engine calls -------------------------------------------------
def test_dw_dx_order_of_engine_calls_and_scale(rx):
    # not compared with MATLAB.  Elements 1, 3 (detector) and 5 get Tx, in that order; the stand-in's map moves with
    # the element's Tx by a made-up weight, so the column is that weight times CBM (per BaseUnit), a rotation's
    # would not be scaled
    class Eng(Fake):
        W1 = np.array([[1.0, 2.0], [3.0, 4.0]])

        def trace(self, srf):
            super().trace(srf)

        def opd(self):
            self.log.append(("opd",))
            return 1.0 + self.W1 * self.trans[1, 0] + 0.5 * self.W1 * self.trans[5, 0] + self.rot[1, 1] * self.W1

        def opd_mask(self):
            self.log.append(("opd_mask",))
            return np.array([[True, True], [True, False]])

        def sys_units(self):
            return {"base_unit_id": 3, "wave_unit_id": 3}
    f = Eng(n_elt=6, cbm=0.25, elt_id=8)
    out = dw_dx(rx, session=f, dofs=[3, 1], fp_mode="none")
    names = kinds_of(f.log)
    assert names[:5] == ["load_rx", "num_elt", "get_elt_info", "get_elt_kr", "cbm"]
    assert names[5:9] == ["trace", "opd", "opd_mask", "perturb"]            # nominal map, then its mask, then the sweep
    assert f.calls("trace")[0] == ("trace", 5) and out["wf_elt"] == 5
    assert out["channel_names"] == ["Elt 1 Tx", "Elt 1 Ry", "Elt 3 Tx", "Elt 3 Ry", "Elt 5 Tx", "Elt 5 Ry"]
    assert list(out["dof_idx"]) == [3.0, 1.0, 3.0, 1.0, 3.0, 1.0] and list(out["iElt"]) == [1, 1, 3, 3, 5, 5]
    w = np.array([1.0, 3.0, 2.0])                                           # column-major, the masked-out pixel gone
    assert out["dwdx"].shape == (3, 6) and out["mask_2d"].tolist() == [[True, True], [True, False]]
    assert np.allclose(out["dwdx"][:, 0], w * 0.25, rtol=1e-6)               # Tx of element 1: per BaseUnit
    assert np.allclose(out["dwdx"][:, 1], w, rtol=1e-6)                      # Ry of element 1: per rad, unscaled
    assert np.all(out["dwdx"][:, 2:4] == 0.0)                                # the detector under 'none'
    assert np.allclose(out["dwdx"][:, 4], 0.5 * w * 0.25, rtol=1e-6)
    assert out["cbm"] == 0.25 and out["base_units"] == {"base_unit_id": 3, "wave_unit_id": 3}
    assert (out["opd_orient"], out["opd_sign"], out["opd_piston"]) == ("raw", "opl", "kept")
    assert out["delta"] == 1e-8 and out["trans_output"] == "base" and out["rot_output"] == "natural"
    si = dw_dx(rx, session=Eng(n_elt=6, cbm=0.25), dofs=[3], fp_mode="none", trans_output="si")
    assert np.allclose(si["dwdx"][:, 0], w, rtol=1e-6)


def test_dw_dz_zernike_order_of_engine_calls(rx):
    # not compared with MATLAB.  Modes 6..4 are empty: refused; no eligible element: refused
    f = Fake(n_elt=6, elt_id=8)
    with pytest.raises(DesignError) as ei:
        sens.dw_dz_zernike(rx, session=f, zmode_start=6, n_zcoef=4)
    assert ei.value.identifier == "macos:dw_dz_zernike:modes"
    assert str(ei.value) == "zmode_start (6) must be <= n_zcoef (4)"
    assert kinds_of(f.log)[:4] == ["load_rx", "num_elt", "get_elt_info", "get_elt_kr"]
    with pytest.raises(DesignError) as ei:
        sens.dw_dz_zernike(rx, session=Fake(n_elt=6, elt_id=8), kinds=["ffzern"])
    assert ei.value.identifier == "macos:dw_dz_zernike:nochan"


def test_dw_dx_refuses_bad_delta_and_empty_channels(tmp_path):
    # not compared with MATLAB
    p = tmp_path / "e.in"
    p.write_text("iElt= 1\nElement= Return\n")
    with pytest.raises(DesignError) as ei:
        dw_dx(str(p), session=Fake(n_elt=3), delta=np.zeros(3))
    assert ei.value.identifier == "macos:dw_dx:deltaSize"
    with pytest.raises(DesignError) as ei:
        dw_dx(str(p), session=Fake(n_elt=3))
    assert ei.value.identifier == "macos:dw_dx:nochan"
