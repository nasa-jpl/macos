"""Step D5, slice 9: the apertures, by hand and against the frame MATLAB stored (ref/d5/d5_apertures.mat, `frames`).

The aperture frame needs no engine.  The tests marked `# not yet compared with MATLAB` are by hand: the answer is
worked out here from the formula of the MATLAB source (line numbers of TEL = Telescope.m of the library)."""
import copy
import math

import numpy as np
import pytest

from d5_cases import _tma_fp, load_ref_apertures, resolve
from pymacos.design import session
from pymacos.design.errors import DesignError
from pymacos.design.telescope import Telescope
from pymacos.design.telescope import apertures as apmod

REF = load_ref_apertures()
FRAMES = list(np.atleast_1d(REF.frames))


def _bits(a):
    return np.asarray(a, dtype=float).reshape(-1).view(np.int64)


# ---- the aperture frame ----------------------------------------------------------------------------------------
@pytest.mark.parametrize("i", range(len(FRAMES)))
def test_frame_equals_matlab_to_the_last_bit(i):
    """obs_frame_(psi) gives MATLAB's xo and yo bit for bit (sign of a zero included) and zo = psi/|psi|."""
    F = FRAMES[i]
    psi = np.asarray(F.psi, dtype=float).reshape(-1)
    t = Telescope(family="TMA", aperture_diameter_m=1.0)
    xo, yo, zo = t.obs_frame_(psi)
    assert xo.shape == yo.shape == zo.shape == (3,)
    assert np.array_equal(_bits(xo), _bits(F.xo)), (xo, F.xo)
    assert np.array_equal(_bits(yo), _bits(F.yo)), (yo, F.yo)
    n = math.hypot(*[float(v) for v in psi])
    assert np.array_equal(zo, psi / n)
    assert abs(math.hypot(*zo) - 1.0) < 1e-15


def test_the_stored_frames_reach_the_fallback_only_for_the_diagonals():
    """The default seed (zo_z, zo_x, zo_y) is parallel to psi only for psi along (1,1,1) and (-1,-1,-1): those two
    of the fourteen stored frames take the fallback (1,0,0) (|zo_x| = 0.577 < 0.9), and MATLAB's file has them.  The
    other fallback, (0,1,0), is not reached by the file: it is tested by hand below."""
    fell_back = []
    for i, F in enumerate(FRAMES):
        psi = np.asarray(F.psi, dtype=float)
        zo = psi / math.hypot(*psi)
        seed = np.array([zo[2], zo[0], zo[1]])
        if math.hypot(*np.cross(zo, seed)) < 1e-12:
            fell_back.append(i)
    assert [list(np.asarray(FRAMES[i].psi)) for i in fell_back] == [[1, 1, 1], [-1, -1, -1]]


@pytest.mark.parametrize("psi", [(0.3, -0.2, 0.9), (0.0, 0.6, -0.8), (-1.0, 2.0, 0.5)])
def test_frame_with_a_seed_is_right_handed_and_orthonormal(psi):
    # not yet compared with MATLAB
    t = Telescope(family="TMA", aperture_diameter_m=1.0)
    seed = np.array([0.4, -0.7, 0.2])
    xo, yo, zo = t.obs_frame_(np.array(psi), seed)
    zref = np.array(psi) / np.linalg.norm(psi)
    assert np.allclose(zo, zref, rtol=0, atol=1e-15)
    for a in (xo, yo, zo):
        assert abs(np.linalg.norm(a) - 1) < 1e-15
    assert abs(xo @ yo) < 1e-15 and abs(yo @ zo) < 1e-15 and abs(xo @ zo) < 1e-15
    assert np.allclose(np.cross(xo, yo), zo, rtol=0, atol=1e-15)
    # yo is the unit of zo x seed, by hand
    y = np.cross(zref, seed)
    assert np.allclose(yo, y / np.linalg.norm(y), rtol=0, atol=1e-15)
    # the empty seed is the ChkDf2 default (zo_z, zo_x, zo_y)
    d = t.obs_frame_(np.array(psi), [])
    e = t.obs_frame_(np.array(psi), np.array([zo[2], zo[0], zo[1]]))
    for a, b in zip(d, e):
        assert np.array_equal(a, b)


def test_a_seed_parallel_to_psi_falls_back_as_matlab_says():
    """TEL 3182 to 3186: seed parallel to psi: (1,0,0), or (0,1,0) where |zo_x| > 0.9."""
    # not yet compared with MATLAB
    t = Telescope(family="TMA", aperture_diameter_m=1.0)
    xo, yo, zo = t.obs_frame_(np.array([0.0, 0.0, 1.0]), np.array([0.0, 0.0, 2.0]))
    assert np.array_equal(yo, [0.0, 1.0, 0.0]) and np.array_equal(xo, [1.0, 0.0, 0.0])      # seed (1,0,0)
    xo, yo, zo = t.obs_frame_(np.array([2.0, 0.0, 0.0]), np.array([-3.0, 0.0, 0.0]))
    assert np.array_equal(zo, [1.0, 0.0, 0.0])
    assert np.array_equal(yo, [0.0, 0.0, 1.0]) and np.array_equal(xo, [0.0, 1.0, 0.0])      # seed (0,1,0)
    # a seed that is not parallel is used as given: x seed (1,0,0) with psi along z would be the first case; here
    # (0,1,0) is used as it is, so yo = z x y / 1 = (-1,0,0)
    xo, yo, zo = t.obs_frame_(np.array([0.0, 0.0, 1.0]), np.array([0.0, 1.0, 0.0]))
    assert np.array_equal(yo, [-1.0, 0.0, 0.0])
    # a seed 1e-13 off parallel is still parallel (< 1e-12)
    xo, yo, zo = t.obs_frame_(np.array([0.0, 0.0, 1.0]), np.array([1e-13, 0.0, 1.0]))
    assert np.array_equal(yo, [0.0, 1.0, 0.0])


# ---- aperture_center ---------------------------------------------------------------------------------------------
def _resolved():
    t = resolve(_tma_fp())
    return t


def test_aperture_center_rectangle_and_none():
    """TEL 2513 to 2516 of the source (the rectangle) and the empty answer: by hand."""
    # not yet compared with MATLAB
    t = _resolved()
    e = t._spec["elt"]
    for x in e:
        assert x["ap"] is None and x["ap_rect"] is None
    assert t.aperture_center(1) == (None, None, None, None)
    e[3]["ap_rect"] = np.array([-0.002, 0.006, -0.001, 0.003])
    c, hw, xo, yo = t.aperture_center(4)
    assert hw == 0.5 * max(0.006 + 0.002, 0.003 + 0.001) == 0.004
    o = (0.5 * (-0.002 + 0.006), 0.5 * (-0.001 + 0.003))
    xe, ye, _ = t.obs_frame_(e[3]["psi"])
    assert np.array_equal(xo, xe) and np.array_equal(yo, ye)
    assert np.allclose(c, np.asarray(e[3]["Vpt"]) + o[0] * xe + o[1] * ye, rtol=0, atol=1e-15)
    assert c.shape == (3,) and isinstance(hw, float)
    # a circle (radius, xc, yc) on an element: hw is the radius, the offset the pair
    e[1]["ap"] = np.array([0.2, 0.01, -0.02])
    c, hw, xo, yo = t.aperture_center(2)
    xe, ye, _ = t.obs_frame_(e[1]["psi"])
    assert hw == 0.2
    assert np.allclose(c, np.asarray(e[1]["Vpt"]) + 0.01 * xe - 0.02 * ye, rtol=0, atol=1e-15)
    # the circle wins where both are given (the first branch of the source)
    e[1]["ap_rect"] = np.array([0.0, 9.0, 0.0, 9.0])
    assert t.aperture_center(2)[1] == 0.2
    # the center is NOT the global (xc, yc): M2 sits off the axis, so xo, yo are not (1,0,0), (0,1,0) in general
    assert not np.array_equal(np.asarray(c), np.asarray(e[1]["Vpt"]) + np.array([0.01, -0.02, 0.0]))


def test_aperture_center_arguments():
    # not yet compared with MATLAB
    t = _resolved()
    ids = []
    for k in (0, -1, 1.5, 99):
        try:
            t.aperture_center(k)
        except DesignError as e:
            ids.append(e.identifier)
    assert ids == ["MATLAB:validators:mustBePositive", "MATLAB:validators:mustBePositive",
                   "MATLAB:validators:mustBeInteger", "MATLAB:badsubscript"]


def test_the_number_format_of_fprintf():
    """MATLAB prints NaN and Inf as words, C's width kept; `%g` is C's."""
    # not yet compared with MATLAB
    assert apmod._fmt("%12.5g", float("nan")) == "         NaN"
    assert apmod._fmt("%.4f", float("nan")) == "NaN"
    assert apmod._fmt("%10.4g", float("-inf")) == "      -Inf"
    assert apmod._fmt("%g", 1e-05) == "1e-05" and apmod._fmt("%12.5g", 0.51398) == "     0.51398"


def test_realize_apertures_metric_is_checked_first():
    # not yet compared with MATLAB
    t = _resolved()
    with pytest.raises(DesignError) as ei:
        t.realize_apertures(metric="strict")
    assert ei.value.identifier == "MATLAB:validators:mustBeMember"


# ---- by hand, with the engine -------------------------------------------------------------------------------------
@pytest.mark.needs_macos
def test_apply_only_and_skip_naming_the_same_element_skips_it():
    # not yet compared with MATLAB
    session.macos(128)
    t = _tma_fp()
    t.build()
    rep = t.apply_full_field_apertures(quiet=True, only=["M1", "M2"], skip=["M2"])
    names = [r["name"] for r in rep]
    assert names == ["M1", "M2", "M3", "FP"]
    e = t.spec["elt"]
    assert e[0]["ap"] is not None and e[0]["ap"].shape == (3,) and e[0]["ap_rect"] is None
    assert e[1]["ap"] is None                                   # named by only AND skip
    assert e[2]["ap"] is None and e[3]["ap"] is None            # not in only
    r1 = rep[0]
    assert np.array_equal(e[0]["ap"], [r1["radius"], r1["center"][0], r1["center"][1]])
    t.build("", init=False)                                     # the rebuilt deck loads and the apertures show
    assert "ApVec" in open(t.spec["rx_path"]).read()
    # and `skip` alone leaves only the skipped one, `only` alone gives only those
    t2 = _tma_fp()
    t2.build()
    t2.apply_full_field_apertures(quiet=True, skip=["FP", "M3"])
    assert [x["ap"] is not None for x in t2.spec["elt"]] == [True, True, False, False]


@pytest.mark.needs_macos
def test_realize_apertures_restores_the_traced_field_that_was_set_before():
    # not yet compared with MATLAB
    session.macos(128)
    t = _tma_fp()
    t.set_field_points([[0, 0], [3e-4, 0], [0, -3e-4]])
    t.build()
    t._spec["trace_field"] = np.array([1.5e-4, -2.5e-4])
    saved = copy.deepcopy(t._spec["trace_field"])
    n0 = len(t.spec["elt"])
    sc = t.realize_apertures(quiet=True)
    assert np.array_equal(t.spec["trace_field"], saved)
    assert len(t.spec["elt"]) == n0 and "pupil" not in t.spec
    assert len(sc["aperture"]) == 4
    # no field set before: none after
    t2 = _tma_fp()
    t2.build()
    t2.realize_apertures(quiet=True)
    assert "trace_field" not in t2.spec


@pytest.mark.needs_macos
def test_realize_apertures_restores_the_field_when_the_scan_raises(monkeypatch):
    # not yet compared with MATLAB
    session.macos(128)
    t = _tma_fp()
    t.build()
    t._spec["trace_field"] = np.array([1.5e-4, -2.5e-4])
    saved = copy.deepcopy(t._spec["trace_field"])
    path0 = t.spec["rx_path"]

    def boom(self):
        raise RuntimeError("boom")
    monkeypatch.setattr(Telescope, "pupil_opd_", boom)
    with pytest.raises(RuntimeError, match="boom"):
        t.realize_apertures(quiet=True)
    assert np.array_equal(t.spec["trace_field"], saved)         # restored ...
    assert t.spec["rx_path"] != path0                           # ... and the design rebuilt (a new deck file)
    t2 = _tma_fp()
    t2.build()
    with pytest.raises(RuntimeError, match="boom"):
        t2.realize_apertures(quiet=True)
    assert "trace_field" not in t2.spec                         # none before: none after


@pytest.mark.needs_macos
def test_realize_apertures_prints_and_quiet_does_not(capsys):
    # not yet compared with MATLAB
    session.macos(128)
    t = _tma_fp()
    t.build()
    t.realize_apertures(quiet=True)
    assert capsys.readouterr().out == ""
    t.realize_apertures()
    out = capsys.readouterr().out
    assert out.startswith("realize_apertures  (1 fields, +y 0..0 arcmin, family=tma, metric=global)\n")
    assert out.count("\n") == 3 + 4 and "  field WFE (waves): " in out


def test_an_element_with_no_beam_gets_no_aperture(monkeypatch):   # not yet compared with MATLAB
    """TEL 2675 (the lead's, after a deliberate break survived: every element of the stored runs has a beam): an
    element whose measured radius is 0, or whose centre is not finite, is left without an aperture."""
    session.macos(256)
    t = resolve(_tma_fp())
    t.build()
    real = t.aperture_full_field

    def measured(**kw):
        rep = real(**kw)
        rep[1]["radius"] = 0.0
        rep[2]["center"] = np.array([np.nan, 0.0])
        return rep
    monkeypatch.setattr(t, "aperture_full_field", measured)
    t.apply_full_field_apertures(quiet=True)
    e = t.spec["elt"]
    assert e[0]["ap"] is not None and e[1]["ap"] is None and e[2]["ap"] is None
