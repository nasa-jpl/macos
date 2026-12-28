"""Step D5, slice 8: by hand (`# not yet compared with MATLAB`) and MATLAB's own tests of the class, ported
(tests/tDesignTelescope.m lines 597, 625, 1251 and 1335; tests/tCheckClippingSource.m, both).  These run in the
suite's process.  Their telescopes have model size 128 (`tma_()` and `_layout()` set it; the engine fixture `m`
starts at 256 and `build` puts the engine at the telescope's own size), so the drawn fans hold 65 rays, as
MATLAB's."""
import math
import warnings

import numpy as np
import pytest

from d5_cases import ALL_CASES, make2_, resolve, tma_
from pymacos.design import session
from pymacos.design.drawframe import assert_draw_frame_global
from pymacos.design.errors import DesignError, DesignWarning
from pymacos.design.telescope import Telescope

pytestmark = pytest.mark.needs_macos

PFX = "macos:design:Telescope:"


@pytest.fixture(scope="module")
def m():
    return session.macos(256)


def _err(f, *a, **k):
    try:
        f(*a, **k)
    except DesignError as e:
        return e.identifier
    return ""


# ---- clear_targets_ ----------------------------------------------------------------------------------------------
def test_clear_targets_forms():                                # not yet compared with MATLAB
    t = resolve(ALL_CASES["tma_fp"]())
    assert t.clear_targets_("M2") == ["M2"]
    assert t.clear_targets_("FP") == ["FP"]
    assert t.clear_targets_(["M3", "M1"]) == ["M3", "M1"]
    assert t.clear_targets_("all") == ["M1", "M2", "M3"]       # the mirrors only: not the FocalPlane
    assert t.clear_targets_("ALL") == ["M1", "M2", "M3"]
    assert t.clear_targets_("All") == ["M1", "M2", "M3"]
    t2 = resolve(ALL_CASES["tma_fold"]())
    assert t2.clear_targets_("all") == ["M1", "M2", "FM", "M3"]   # a fold is a Reflector: it counts


# ---- probe_clearance_ ----------------------------------------------------------------------------------------------
def _fake_rep(rows):
    return [{"name": n, "kind": "Reflector", "ap_r": 1.0, "foot_r": 0.5, "margin": 0.5, "obstructs": ob,
             "clearance": c, "ok": ob == 0} for n, c, ob in rows]


def _patched(monkeypatch, rows):
    t = resolve(ALL_CASES["tma_fp"]())
    monkeypatch.setattr(t, "build", lambda *a, **k: "")
    monkeypatch.setattr(t, "check_clipping", lambda **k: _fake_rep(rows))
    return t


def test_probe_clearance_all_infinitely_clear(monkeypatch):    # not yet compared with MATLAB
    t = _patched(monkeypatch, [("M1", math.inf, 0), ("M2", math.inf, 0), ("M3", math.inf, 0)])
    assert t.probe_clearance_(0.2, "all") == 1e9
    assert t._spec["aperture_decenter"] == 0.2                 # the probe leaves its decenter (clearance_solve_
    # restores it)


def test_probe_clearance_worst_and_pierced(monkeypatch):       # not yet compared with MATLAB
    rows = [("M1", 0.9, 0), ("M2", 0.31, 0), ("M3", 0.12, 3)]
    t = _patched(monkeypatch, rows)
    assert t.probe_clearance_(0.1, "M2") == 0.31
    assert t.probe_clearance_(0.1, ["M1", "M2"]) == 0.31       # the least of the targets
    assert t.probe_clearance_(0.1, "M3") == -0.12              # pierced: the clearance's magnitude, negative
    assert t.probe_clearance_(0.1, "all") == -0.12
    rows = [("M1", math.inf, 0), ("M2", -0.4, 2), ("M3", math.inf, 0)]
    t = _patched(monkeypatch, rows)
    assert t.probe_clearance_(0.1, "all") == -0.4              # an infinitely clear one does not count
    assert t.probe_clearance_(0.1, "M1") == 1e9
    assert t.probe_clearance_(0.1, "FP") == 1e9                # a name that is not in the report: no target


# ---- clearance_solve_: the decenter is put back ----------------------------------------------------------------------
def test_clearance_solve_restores_when_probe_raises(monkeypatch):   # not yet compared with MATLAB
    t = resolve(ALL_CASES["tma_fp"]())
    t.set_aperture_decenter(0.03)

    def boom(d, target):
        t._spec["aperture_decenter"] = 0.77
        raise RuntimeError("probe failed")
    monkeypatch.setattr(t, "probe_clearance_", boom)
    with pytest.raises(RuntimeError):
        t.clearance_solve_("M2", 0.05, 1.5)
    assert t.spec["aperture_decenter"] == 0.03


def test_clearance_solve_restores_and_returns(monkeypatch):    # not yet compared with MATLAB
    t = resolve(ALL_CASES["tma_fp"]())
    t.set_aperture_decenter(0.03)
    seen = []

    def probe(d, target):
        seen.append(d)
        t._spec["aperture_decenter"] = d
        return d - 0.5                                         # clearance = d - 0.5: a margin of 0.1 at d = 0.6
    monkeypatch.setattr(t, "probe_clearance_", probe)
    d = t.clearance_solve_("M2", 0.1, 1.5)
    assert 0.6 <= d <= 0.6 + 1e-4 * 1.0                        # the cleared side, within 1e-4 max(1, D)
    assert t.spec["aperture_decenter"] == 0.03                 # restored
    assert seen[0] == 0 and seen[1] == 1.5 and len(seen) < 40
    seen.clear()
    assert t.clearance_solve_("M2", -0.6, 1.5) == 0 and seen == [0]       # clear at 0: no search
    assert t.spec["aperture_decenter"] == 0.03
    # MATLAB raises an error here instead of the warning (fix list A): not compared
    with pytest.warns(DesignWarning) as w:
        assert t.clearance_solve_(["M2", "M3"], 5.0, 1.5) == 1.5          # never clears: the max, with a warning
    assert w[0].message.identifier == PFX + "offaxis:noclear"
    assert "M2, M3" in str(w[0].message) and "1.5" in str(w[0].message)
    assert t.spec["aperture_decenter"] == 0.03


def test_set_offaxis_none_and_dist_by_hand(m):                  # not yet compared with MATLAB
    t = ALL_CASES["tma_fp"]()
    t.build()
    assert t.set_offaxis("NONE") == 0.0                         # 'none' in any case; keeps the decenter
    assert t.spec["offaxis_section"] is True
    with pytest.raises(TypeError):
        t.set_offaxis()                                         # `clear` is required


# ---- assert_draw_frame_global --------------------------------------------------------------------------------------
def test_draw_frame_passes_on_a_deck_of_this_class(m):         # not yet compared with MATLAB
    t = ALL_CASES["tma_fp"]()
    t.build()
    t._trace_(len(t.spec["elt"]))                                # a trace makes zGrid populated
    for plane in ("XY", "XZ", "YZ", "xy"):
        assert_draw_frame_global(plane, "test")


def test_draw_frame_refuses_a_turned_source_frame(m, monkeypatch):    # not yet compared with MATLAB
    t = ALL_CASES["tma_fp"]()
    t.build()
    z = np.array([[0.0], [0.0], [1.0]])
    monkeypatch.setattr(session.engine(), "src_csys",
                        lambda: (np.array([[0.0], [1.0], [0.0]]), np.array([[-1.0], [0.0], [0.0]]), z))
    with pytest.raises(DesignError) as ei:
        assert_draw_frame_global("XY", "my_caller")
    assert ei.value.identifier == "macos:design:drawFrame:notGlobal"
    msg = str(ei.value)
    assert msg.startswith("my_caller reads macos.draw_rays' U axis as global X") and "90.00 deg off" in msg
    assert "xGrid=[+0 +1 +0]" in msg
    with pytest.raises(DesignError) as ei:                       # YZ: U along zGrid is fine, V along yGrid is not
        assert_draw_frame_global("YZ", "c")
    assert ei.value.identifier == "macos:design:drawFrame:notGlobal" and "V axis as global Y" in str(ei.value)
    # a source frame that is all zero (nothing traced yet) is skipped, as MATLAB does
    zero = np.zeros((3, 1))
    monkeypatch.setattr(session.engine(), "src_csys", lambda: (zero, zero, zero))
    assert_draw_frame_global("XY", "c")
    # a small tilt (a field point) passes: 0.5 degree
    a = math.radians(0.5)
    monkeypatch.setattr(session.engine(), "src_csys", lambda: (
        np.array([[1.0], [0.0], [0.0]]), np.array([[0.0], [math.cos(a)], [-math.sin(a)]]),
        np.array([[0.0], [math.sin(a)], [math.cos(a)]])))
    assert_draw_frame_global("XY", "c")


def test_draw_frame_wrong_plane(m):                              # not yet compared with MATLAB
    t = ALL_CASES["tma_fp"]()
    t.build()
    assert _err(assert_draw_frame_global, "AB", "c") == "macos:design:drawFrame:plane"


# ---- MATLAB's own tests ----------------------------------------------------------------------------------------------
def test_check_clipping_flags_coaxial_tma(m):
    """tDesignTelescope.m line 597, all of it."""
    t = tma_()
    t.build()
    rep = t.check_clipping(quiet=True)
    assert len(rep) == 4, "report should cover all 4 elements"
    assert not all(r["ok"] for r in rep), "coaxial TMA must register a body-in-beam conflict"
    assert rep[0]["obstructs"] > 0, "M1 body not detected in the converging M2->M3 beam"
    assert rep[0]["clearance"] < 0, "M1 clearance should be negative (beam cuts the body)"
    assert all(math.isfinite(r["foot_r"]) and r["foot_r"] >= 0 for r in rep)


def test_check_clipping_cassegrain_central_obs(m):
    """tDesignTelescope.m line 625, all of it."""
    t = make2_("Cassegrain", 1.0, 8.0, 4.0, 0.125)
    t.build()
    rep = t.check_clipping(quiet=True)
    assert len(rep) == 3, "M1 + secondary + FP"
    assert rep[1]["obstructs"] > 0, "secondary central obscuration not detected"
    assert all(math.isfinite(r["margin"]) for r in rep), "margins must be finite"


def test_align_focal_plane_grid(m):
    """tDesignTelescope.m line 1251, all of it."""
    t = tma_()
    t.add_focal_plane("FP")
    t.build()
    r0 = t.align_focal_plane(grid=2, span_arcmin=0.5)
    assert r0["foci"].shape == (3, 5)                            # centre anchor + 2 x 2
    assert r0["sag_m"].size == 5
    assert r0["map"]["sag_m"].shape == (2, 2), "grid mode must return the ready-to-plot sag map"
    assert r0["tilt_deg"] < 0.1, "unbiased coaxial TMA must fit an axis-normal FP"
    t2 = tma_()
    t2.add_focal_plane("FP")
    t2.set_field_bias(10)
    t2.build()
    t2.center_focal_plane()
    rb = t2.align_focal_plane(grid=2, span_arcmin=0.5)
    assert rb["tilt_deg"] > 1e-3, "biased field must tilt the fitted focal plane"
    assert rb["tilt_deg"] < 45
    assert abs(float(np.linalg.norm(t2.spec["elt"][-1]["psi"])) - 1) <= 1e-12
    n, _ = t2._trace_(len(t2.spec["elt"]))
    assert n > 10, "aligned (tilted-FP) design no longer traces"


def test_align_focal_plane_before_pupil(m):
    """tDesignTelescope.m line 1335, all of it."""
    t = tma_()
    t.add_focal_plane("FP")
    t.build()
    t.add_pupil()
    assert _err(t.align_focal_plane) == PFX + "align_fp:afterPupil"


# tCheckClippingSource.m: the tma_offaxis (j18mono) seed layout
_D = 6.605
_R = [15.879722, 1.778913, 3.016227]
_TBET = [7.169041556, 7.965313479]
_DEC = 4.36


def _layout():
    t = Telescope(family="TMA", aperture_diameter_m=_D, model_size=128, wavelength_m=2.3e-6, grid_npts=41)
    t.add_mirror("M1", radius_m=_R[0], spacing_after_m=_TBET[0])
    t.add_mirror("M2", radius_m=_R[1], spacing_after_m=_TBET[1], convex=True)
    t.add_mirror("M3", radius_m=_R[2], spacing_after="derive")
    t.add_focal_plane("FP")
    t.build()
    return t


@pytest.mark.slow
def test_m2_clearance_is_against_the_real_incoming_beam(m):
    """tCheckClippingSource.m, the first test, all of it (AbsTol 2e-3)."""
    t = _layout()
    t.set_offaxis("none", dist=_DEC)
    t.build("", init=False)
    rep = t.check_clipping(noload=True, quiet=True)
    k = [r["name"] for r in rep].index("M2")
    nE = len(t.spec["elt"])
    with session.quiet():
        b = session.engine().draw_rays("YZ", 0, nE)             # y-fan: V = y, U = z
    ok = np.asarray(b["nper"]).reshape(-1) >= 1
    y_edge = float(np.min(b["V"][0, ok]))                        # the lowest incoming ray
    m2 = np.asarray(b["elt"]) == k + 1
    Vm = np.asarray(b["V"]).T[m2.T]
    cy = float(sum(Vm) / Vm.size)                                # M2's footprint centre (y)
    p = np.asarray(t.spec["elt"][k]["psi"], dtype=float).reshape(-1)
    p = p / np.linalg.norm(p)
    dy = y_edge - cy
    expect = dy * math.sqrt(1 + (p[1] / p[2]) ** 2) - rep[k]["foot_r"]
    assert y_edge > cy, "the incoming beam must pass M2 on the +y side"
    assert abs(rep[k]["clearance"] - expect) <= 2e-3, "M2 clearance %.4f m, geometry says %.4f m" % (
        rep[k]["clearance"], expect)


@pytest.mark.slow
def test_set_offaxis_lands_at_the_geometric_clearance(m):
    """tCheckClippingSource.m, the second test, all of it."""
    t = _layout()
    d = t.set_offaxis("all")
    margin = 0.05 * _D
    t.build("", init=False)
    rep = t.check_clipping(noload=True, quiet=True)
    c = [r for r in rep if r["name"] == "M2"][0]["clearance"]
    assert c >= margin - 1e-6                                    # the bisection returns the cleared side
    assert c < margin + 2e-3, "M2 clears by %.4f m at %.3f m: the solve overshot the %.4f m margin" % (c, d, margin)
    assert d < 5.0, "decenter %.3f m: the phantom incoming segment is back (it gave 6.40 m)" % d


# ---- the warning of build -----------------------------------------------------------------------------------------
def test_build_check_clear_telescope_does_not_warn(m):          # not yet compared with MATLAB (REF.clip.*.check_warn is)
    t = ALL_CASES["sz_tma"]()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        t.build("", check=True)
    assert [x for x in w if isinstance(x.message, DesignWarning)] == []


# ---- align_focal_plane: the validators --------------------------------------------------------------------------------
def test_align_focal_plane_grid_must_be_a_finite_integer():          # not yet compared with MATLAB
    t = resolve(ALL_CASES["tma_fp"]())
    for g in (math.nan, math.inf, -math.inf, 1.5):
        assert _err(t.align_focal_plane, grid=g) == "MATLAB:validators:mustBeInteger", g
    assert _err(t.align_focal_plane, grid=-1) == "MATLAB:validators:mustBeNonnegative"


# ---- check_clipping and align_focal_plane when no deck is loaded yet -----------------------------------------------------
def _spy_build(t, monkeypatch):
    calls = []
    orig = t.build

    def build(*a, **k):
        calls.append((a, k))
        return orig(*a, **k)
    monkeypatch.setattr(t, "build", build)
    return calls


def _no_deck_once(t, monkeypatch):
    """`has_rx_` says False at its first call (the caller's question), and tells the truth after that (the build's own
    check that the deck loaded)."""
    first = []
    orig = t.has_rx_

    def has_rx():
        if not first:
            first.append(1)
            return False
        return orig()
    monkeypatch.setattr(t, "has_rx_", has_rx)


def test_check_clipping_builds_when_no_deck_is_loaded(m, monkeypatch):    # not yet compared with MATLAB
    t = ALL_CASES["tma_fp"]()
    calls = _spy_build(t, monkeypatch)
    _no_deck_once(t, monkeypatch)
    rep = t.check_clipping(quiet=True)
    assert calls == [((), {})]                                   # a plain build: the engine is initialized
    assert [r["name"] for r in rep] == [e["name"] for e in t.spec["elt"]]
    calls.clear()
    monkeypatch.setattr(t, "has_rx_", lambda: True)
    t.check_clipping(quiet=True)
    assert calls == [(("",), {"init": False})]                   # a deck is loaded: reload it, no init
    calls.clear()
    t.check_clipping(quiet=True, noload=True)
    assert calls == []


def test_align_focal_plane_builds_when_no_deck_is_loaded(m, monkeypatch):    # not yet compared with MATLAB
    t = ALL_CASES["tma_fp"]()
    calls = _spy_build(t, monkeypatch)
    _no_deck_once(t, monkeypatch)
    r = t.align_focal_plane()
    assert calls[0] == ((), {})                                  # ensure_loaded_ builds, and initializes the engine
    assert calls[1] == (("",), {"init": False})                  # then the call's own check finds the deck loaded
    assert r["foci"].shape == (3, 5) and math.isfinite(r["fit_rms_m"])


def test_align_focal_plane_too_few_rays(m, monkeypatch):               # not yet compared with MATLAB
    t = ALL_CASES["tma_fp"]()
    t.build()

    def few(n):
        ok = np.zeros(n, dtype=bool)
        ok[:9] = True                                            # 9 rays reach the detector: one short
        z = np.zeros((3, n))
        return z, z, np.zeros(n), ok, ok
    monkeypatch.setattr(t, "_ray_info_", few)
    with pytest.raises(DesignError) as ei:
        t.align_focal_plane()
    assert ei.value.identifier == PFX + "align_fp:rays"
    assert "only 9 rays reach the FP" in str(ei.value) and str(ei.value).startswith("field [0 0]")
    assert "trace_field" not in t.spec                           # the nominal field is put back
