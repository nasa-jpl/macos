"""Step D5, slice 6: the methods of `optimize` on made-up numbers, with the engine's part patched out.  The
expected numbers are derived BY HAND from the formulas in the help text and the code of TEL 1941 to 1959 and 3235 to
3415; there is no stored MATLAB result for them (the stored runs of test_d5s6_optimize.py reach the same branches
only partly).  Every test carries `# not yet compared with MATLAB`.  No engine is started."""
import math
import warnings

import numpy as np
import pytest

from d5_cases import ALL_CASES, resolve
from pymacos.design import mlmath
from pymacos.design.errors import DesignError, DesignWarning


def tel():
    return resolve(ALL_CASES["tma_fp"]())


def caught(f):
    """`(result, [DesignWarning, ...])` of calling f()."""
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        r = f()
    return r, [x.message for x in w if isinstance(x.message, DesignWarning)]


def pts(*cols):
    return np.array(cols, dtype=float).T                  # 3 x n


F2 = np.array([[0.0, 0.0], [0.0, 7e-4]])


# ---- hold_image_: the weight rule -----------------------------------------------------------------------------------
def test_hold_weight_from_the_largest_image_distance():
    # not yet compared with MATLAB.  wt = (lambda / (0.001 h))^2, h = the largest distance of a field's image point
    # from the nominal one; here 0.02 m beats the image of one arc minute (8 * 1 * tan(1') = 2.3e-3 m)
    t = tel()
    P = pts([0, 0, 0], [0, 0.012, 0], [0, 0.02, 0.0], [0.01, 0.0, 0])
    t.image_points = lambda F: P
    t.chief_at_detector_ = lambda rebuild: {"pos": None, "dir": None, "psi": None, "fnum": 8.0}
    T, held, wt, made = t.hold_image_(None, None, np.array([[0, 0.0]] * 4), False, float("nan"), False)
    h = 0.02
    assert held is True and made is True and T is P
    q = 633e-9 / (1e-3 * h)
    assert wt == q * q                                    # the library's own form (q*q), no library power
    assert wt == pytest.approx(1.0010e-3, rel=1e-3)


def test_hold_weight_floor_is_the_image_of_one_arc_minute():
    # not yet compared with MATLAB.  h from the points is 1e-4 m, smaller than fnum * D * tan(1 arcmin) = 8 * 1 * 2.909e-4
    t = tel()
    P = pts([0, 0, 0], [0, 1e-4, 0])
    t.image_points = lambda F: P
    t.chief_at_detector_ = lambda rebuild: {"pos": None, "dir": None, "psi": None, "fnum": 8.0}
    T, held, wt, made = t.hold_image_(None, None, F2, False, float("nan"), False)
    h = 8.0 * 1.0 * mlmath.tan(math.pi / 180 / 60)       # the library's tan (MATLAB's), not the platform's
    assert h > 1e-4
    q = 633e-9 / (1e-3 * h)
    assert wt == q * q                                    # the library's own form (q*q), no library power
    assert wt == pytest.approx(633e-9 ** 2 / (1e-3 * 2.3271e-3) ** 2, rel=1e-3)


def test_hold_weight_axial_field_only_uses_the_arc_minute_and_without_fnum_is_1e_minus_4():
    # not yet compared with MATLAB.  One column: h = 0; with a focal ratio h is the arc-minute image; with none, 1e-4
    t = tel()
    P = pts([0, 0, 0])
    t.image_points = lambda F: P
    t.chief_at_detector_ = lambda rebuild: {"pos": None, "dir": None, "psi": None, "fnum": 5.0}
    _, _, wt, _ = t.hold_image_(None, None, np.zeros((1, 2)), False, float("nan"), False)
    q = 633e-9 / (1e-3 * (5.0 * 1.0 * mlmath.tan(math.pi / 180 / 60)))
    assert wt == q * q
    for c in (None, {"pos": None, "dir": None, "psi": None, "fnum": float("nan")}):
        t.chief_at_detector_ = lambda rebuild, c=c: c
        _, _, wt, _ = t.hold_image_(None, None, np.zeros((1, 2)), False, float("nan"), False)
        assert wt == 1e-4


def test_hold_weight_said_by_the_caller_is_his():
    # not yet compared with MATLAB
    t = tel()
    t.image_points = lambda F: pts([0, 0, 0], [0, 0.02, 0])
    t.chief_at_detector_ = lambda rebuild: {"pos": None, "dir": None, "psi": None, "fnum": 8.0}
    _, held, wt, made = t.hold_image_(None, None, F2, False, 37.0, False)
    assert wt == 37.0 and held is True and made is True


# ---- hold_image_: when it holds, and when it declines or refuses ------------------------------------------------------
def test_hold_declines_without_asking_where_it_cannot_apply():
    # not yet compared with MATLAB.  Not said: the caller's own targets, a detector solved for, no FocalPlane at the end
    t = tel()
    t.image_points = lambda F: (_ for _ in ()).throw(AssertionError("the image must not be traced"))
    own = pts([0, 0, 0], [0, 0.01, 0])
    T, held, wt, made = t.hold_image_(None, own, F2, False, float("nan"), False)
    assert T is own and held is True and made is False and wt == 1.0          # his rows: weight 1
    T, held, wt, made = t.hold_image_(None, None, F2, True, float("nan"), False)
    assert T is None and held is False and made is False and math.isnan(wt)    # detector solved for
    t.image_points = lambda F: pts([0, 0, 0], [0, 0.01, 0])                  # beam_dir rows do not stop the hold:
    t.chief_at_detector_ = lambda rebuild: None                                # they only make its weight 1
    T, held, wt, made = t.hold_image_(None, None, F2, False, float("nan"), True)
    assert held is True and made is True and wt == 1.0
    t.image_points = lambda F: (_ for _ in ()).throw(AssertionError("the image must not be traced"))
    t._spec["elt"] = t._spec["elt"][:-1]                                       # ends on a mirror
    T, held, wt, made = t.hold_image_(None, None, F2, False, float("nan"), False)
    assert T is None and held is False and made is False
    T, held, wt, made = t.hold_image_(False, None, F2, False, float("nan"), False)
    assert held is False and made is False                                     # said false


def test_hold_declines_an_afocal_design():
    # not yet compared with MATLAB
    t = tel()
    t._spec["afocal"] = {"name": "x"}
    t.image_points = lambda F: (_ for _ in ()).throw(AssertionError("the image must not be traced"))
    T, held, wt, made = t.hold_image_(None, None, F2, False, float("nan"), False)
    assert T is None and held is False
    with pytest.raises(DesignError) as ei:
        t.hold_image_(True, None, F2, False, float("nan"), False)
    assert ei.value.identifier == "macos:design:Telescope:holdImage"


def test_hold_a_lost_chief_ray_warns_unless_asked_and_then_refuses():
    # not yet compared with MATLAB
    t = tel()
    t.image_points = lambda F: pts([0, 0, 0], [float("nan")] * 3)
    (T, held, wt, made), w = caught(lambda: t.hold_image_(None, None, F2, False, float("nan"), False))
    assert T is None and held is False and made is False
    assert [x.identifier for x in w] == ["macos:design:Telescope:imageNotHeld"]
    assert str(w[0]) == ("a field's chief ray does not reach the detector in the design as it stands: the image is "
                         "NOT held in this solve.")
    with pytest.raises(DesignError) as ei:
        t.hold_image_(True, None, F2, False, float("nan"), False)
    assert ei.value.identifier == "macos:design:Telescope:holdImage"


def test_hold_with_targets_given_refuses():
    # not yet compared with MATLAB
    t = tel()
    with pytest.raises(DesignError) as ei:
        t.hold_image_(True, pts([0, 0, 0], [0, 1, 0]), F2, False, float("nan"), False)
    assert ei.value.identifier == "macos:design:Telescope:holdImage"


# ---- image_moved_: the three warnings ----------------------------------------------------------------------------------
def unit(a):
    a = np.array(a, dtype=float)
    return a / np.linalg.norm(a)


def chief(pos, d, psi, fnum):
    return {"pos": np.array(pos, dtype=float), "dir": unit(d), "psi": unit(psi), "fnum": fnum}


def res0():
    return {"converged": True}


def test_image_moved_warns_when_the_chief_ray_turned_more_than_5_degrees():
    # not yet compared with MATLAB
    t = tel()
    c0 = chief([0, 0, 0], [0, 0, 1], [0, 0, 1], 8.0)
    a = math.radians(10.0)
    c1 = chief([0.003, 0, 0.004], [0, math.sin(a), math.cos(a)], [0, 0, 1], 8.0)
    t.chief_at_detector_ = lambda rebuild: c1
    r, w = caught(lambda: t.image_moved_(res0(), c0, "optimize", None, F2, False))
    assert [x.identifier for x in w] == ["macos:design:Telescope:imageMoved"]
    assert r["chief_shift_m"] == pytest.approx(0.005, rel=1e-12)
    assert r["chief_turn_deg"] == pytest.approx(10.0, rel=1e-12)
    assert r["chief_off_normal_deg"] == pytest.approx(10.0, rel=1e-12)
    assert str(w[0]) == ("optimize turned the chief ray 10.0 deg at the detector (the image moved 0.005 m; the chief "
                         "ray is now 10.0 deg off the detector's normal).  The wavefront merit does not hold the "
                         "image in place; 'hold_image' (on unless set false) does.")
    assert r["fnum_before"] == 8.0 and r["fnum_after"] == 8.0 and math.isnan(r["plate_scale_change"])
    assert list(r) == ["converged", "chief_shift_m", "chief_turn_deg", "chief_off_normal_deg", "fnum_before",
                       "fnum_after", "plate_scale_change"]
    # 4 degrees: no warning
    a = math.radians(4.0)
    c1 = chief([0, 0, 0], [0, math.sin(a), math.cos(a)], [0, 0, 1], 8.0)
    t.chief_at_detector_ = lambda rebuild: c1
    r, w = caught(lambda: t.image_moved_(res0(), c0, "optimize", None, F2, False))
    assert w == [] and r["chief_turn_deg"] == pytest.approx(4.0, rel=1e-12)


def test_image_moved_warns_when_the_focal_ratio_moved_more_than_5_percent_and_no_scale_is_held():
    # not yet compared with MATLAB
    t = tel()
    c0 = chief([0, 0, 0], [0, 0, 1], [0, 0, 1], 8.0)
    c1 = chief([0, 0, 0], [0, 0, 1], [0, 0, 1], 9.2)
    t.chief_at_detector_ = lambda rebuild: c1
    r, w = caught(lambda: t.image_moved_(res0(), c0, "optimize", None, F2, False))
    assert [x.identifier for x in w] == ["macos:design:Telescope:focalRatioMoved"]
    assert str(w[0]) == ("optimize moved the focal ratio at the detector from f/8.00 to f/9.20 (+15 %).  The "
                         "wavefront merit does not hold the plate scale; 'hold_image' (on unless set false) does, "
                         "given an off-axis field.")
    c1 = chief([0, 0, 0], [0, 0, 1], [0, 0, 1], 8.2)                           # 2.5 %: below the line
    t.chief_at_detector_ = lambda rebuild: c1
    assert caught(lambda: t.image_moved_(res0(), c0, "optimize", None, F2, False))[1] == []
    c1 = chief([0, 0, 0], [0, 0, 1], [0, 0, 1], float("nan"))                  # a focal ratio that is NaN: none
    t.chief_at_detector_ = lambda rebuild: c1
    assert caught(lambda: t.image_moved_(res0(), c0, "optimize", None, F2, False))[1] == []


def test_image_moved_warns_when_the_held_plate_scale_moved_more_than_half_a_percent():
    # not yet compared with MATLAB.  Targets T: image 0.010 m from the nominal; P: 0.0101 m (+1 %); made = True
    t = tel()
    T = pts([0, 0, 0], [0, 0.010, 0])
    t.image_points = lambda F: pts([0, 0, 0], [0, 0.0101, 0])
    c0 = chief([0, 0, 0], [0, 0, 1], [0, 0, 1], 8.0)
    c1 = chief([0, 0, 0], [0, 0, 1], [0, 0, 1], 9.2)                           # the focal ratio moved too: no second warning
    t.chief_at_detector_ = lambda rebuild: c1
    r, w = caught(lambda: t.image_moved_(res0(), c0, "optimize", T, F2, True))
    assert [x.identifier for x in w] == ["macos:design:Telescope:plateScaleMoved"]
    assert r["plate_scale_change"] == pytest.approx(0.01, rel=1e-9)
    assert str(w[0]) == ("optimize: the held image points moved apart or together by 1.00 % (the plate scale).  "
                         "Give 'beam_wt' a larger weight to hold them harder.")
    # the caller's own targets (made False): the plate scale is reported, no plateScaleMoved; the focal ratio warns
    r, w = caught(lambda: t.image_moved_(res0(), c0, "optimize", T, F2, False))
    assert [x.identifier for x in w] == ["macos:design:Telescope:focalRatioMoved"]
    assert r["plate_scale_change"] == pytest.approx(0.01, rel=1e-9)
    # a 0.3 % change of a held scale: no warning
    t.image_points = lambda F: pts([0, 0, 0], [0, 0.01003, 0])
    t.chief_at_detector_ = lambda rebuild: c0
    r, w = caught(lambda: t.image_moved_(res0(), c0, "optimize", T, F2, True))
    assert w == [] and r["plate_scale_change"] == pytest.approx(0.003, rel=1e-6)


def test_image_moved_with_no_chief_ray_leaves_nan():
    # not yet compared with MATLAB
    t = tel()
    c0 = chief([0, 0, 0], [0, 0, 1], [0, 0, 1], 8.0)
    t.chief_at_detector_ = lambda rebuild: None
    r, w = caught(lambda: t.image_moved_(res0(), c0, "optimize", None, F2, False))
    assert w == []
    for k in ("chief_shift_m", "chief_turn_deg", "chief_off_normal_deg", "fnum_before", "fnum_after"):
        assert math.isnan(r[k])
    t.chief_at_detector_ = lambda rebuild: c0
    r, w = caught(lambda: t.image_moved_(res0(), None, "optimize", None, F2, False))
    assert math.isnan(r["chief_shift_m"])


# ---- chief_at_detector_ ----------------------------------------------------------------------------------------------
def test_chief_at_detector_swallows_every_error_and_returns_none():
    # not yet compared with MATLAB.  MATLAB's try ... catch: the trace raises, or the rebuild raises: []
    t = tel()

    def boom(*a, **k):
        raise RuntimeError("no engine")
    t._trace_ = boom
    assert t.chief_at_detector_(False) is None
    t.build = boom
    assert t.chief_at_detector_(True) is None


def test_chief_at_detector_reads_the_cone_of_made_up_rays():
    # not yet compared with MATLAB.  Rays at 0 and at +-th about the chief: fnum = 1 / (2 tan(th)); a lost chief ray: None
    t = tel()
    th = 0.05
    d = np.array([[0, 0, 1.0], [math.sin(th), 0, math.cos(th)], [0, -math.sin(th), math.cos(th)]]).T * 2.0
    pos = np.array([[1.0, 2, 3], [4, 5, 6], [7, 8, 9]]).T
    ok = np.array([True, True, True])
    t._trace_ = lambda k: (3, 0.0)
    t._ray_info_ = lambda n: (pos, d, np.zeros(3), ok.copy(), ok.copy())
    c = t.chief_at_detector_(False)
    assert np.allclose(c["pos"], pos[:, 0]) and np.allclose(c["dir"], [0, 0, 1])
    assert c["fnum"] == pytest.approx(1 / (2 * math.tan(th)), rel=1e-12)
    assert np.allclose(c["psi"], np.asarray(t._spec["elt"][-1]["psi"], float) / np.linalg.norm(t._spec["elt"][-1]["psi"]))
    lost = ok.copy()
    lost[0] = False
    t._ray_info_ = lambda n: (pos, d, np.zeros(3), lost, ok.copy())
    assert t.chief_at_detector_(False) is None
    one = np.array([True, False, False])
    t._ray_info_ = lambda n: (pos, d, np.zeros(3), one, one.copy())              # only the chief: no cone
    assert math.isnan(t.chief_at_detector_(False)["fnum"])


# ---- optimize: the arguments block ------------------------------------------------------------------------------------
@pytest.mark.parametrize("kw,ident", [
    ({"max_iters": 2.5}, "MATLAB:validators:mustBeInteger"),
    ({"max_iters": 0}, "MATLAB:validators:mustBePositive"),
    ({"max_iters": [1, 2]}, "MATLAB:validation:IncompatibleSize"),
    ({"tol": -1e-9}, "MATLAB:validators:mustBePositive"),
    ({"hold_image": [True, False]}, "MATLAB:validators:mustBeScalarOrEmpty"),
    ({"fields": [1.0, 2.0, 3.0]}, "MATLAB:validation:IncompatibleSize"),
    ({"dofs": [1.0] * 7}, "MATLAB:validation:IncompatibleSize"),
    ({"beam_dir": [1.0, 0.0]}, "MATLAB:validation:IncompatibleSize"),
    ({"beam_pos_fov": np.zeros((2, 3))}, "MATLAB:validation:IncompatibleSize"),
    ({"dofs": [0, 0, 0, 0, 0, 0, 0, 2]}, "macos:design:Telescope:optimize:dofs"),
    ({"engine": "fmincon"}, "macos:design:Telescope:optimize:engine"),
])
def test_arguments_are_refused_before_anything_is_done(kw, ident):
    t = tel()
    with pytest.raises(DesignError) as ei:
        t.optimize(**kw)
    assert ei.value.identifier == ident
    assert "opt" not in t.spec and len(t.spec["elt"]) == 4 and "pupil" not in t.spec     # nothing was added or built
