"""Step D5, slice 5: tests that are not in the export of d5_pupil.mat (each marked as MATLAB-compared or not): the
fit, the errors by identifier, the failed read, the design handed back, the printed text.

The fit tests need no engine; the rest start it as every engine test of this package does."""
import copy
import math

import numpy as np
import pytest

from d5_cases import ALL_CASES, PUPIL_CASES, Diff, load_ref_pupil, near, resolve
from pymacos.design import session
from pymacos.design.errors import DesignError
from pymacos.design.mlab import linspace
from pymacos.design.telescope import Telescope, specio
from pymacos.design.telescope.pupil import TelescopePupil

engine = pytest.mark.needs_macos


def _grid(n=21):
    X, Y = np.meshgrid(linspace(-1.0, 1.0, n), linspace(-1.0, 1.0, n))
    return X, Y


def _mask(n=21):
    """A mask that is NOT symmetric in x, y or the transpose: a disc off the centre with two notches."""
    X, Y = _grid(n)
    m = ((X - 0.15) ** 2 + (Y + 0.1) ** 2) < 0.8 ** 2
    m[3, 11] = False
    m[12, 4] = False
    m[:, 0] = False
    return m


def _t():
    return ALL_CASES["cass"]()


def test_class_is_first_base():
    assert TelescopePupil in Telescope.__mro__


# ---- the fit (rule 5): test 4 ------------------------------------------------------------------------------------
def test_wavefront_rms_removes_the_right_terms():
    # not yet compared with MATLAB (the stored maps are compared in test_d5s5_pupil.py)
    X, Y = _grid()
    m = _mask()
    t = _t()
    scale = 3e-8
    tilt = scale * (0.7 * X - 0.4 * Y + 0.2)
    focus = scale * 0.9 * (X ** 2 + Y ** 2)
    base = np.where(m, scale * 0.31 * (X * Y - 0.1 * X ** 3), 0.0)     # something no term removes
    W0 = np.where(m, base, 0.0)
    r_base_tilt = t.wavefront_rms(W0, m, "tilt")
    W1 = W0 + np.where(m, tilt, 0.0)                                   # + piston and tilt
    W2 = W1 + np.where(m, focus, 0.0)                                  # + focus
    # tilt removes the first; focus removes both
    assert abs(t.wavefront_rms(W1, m, "tilt") - r_base_tilt) <= 1e-12 * scale
    assert abs(t.wavefront_rms(W2, m, "focus") - t.wavefront_rms(W0, m, "focus")) <= 1e-12 * scale
    # and the term that is not removed shows: focus left in W2 under 'tilt', tilt left in W1 under 'piston'
    assert t.wavefront_rms(W2, m, "tilt") > 2 * r_base_tilt
    assert t.wavefront_rms(W1, m, "piston") > 2 * t.wavefront_rms(W0, m, "piston")
    # a pure piston + tilt + focus map has nothing left under 'focus'
    P = np.where(m, tilt + focus, 0.0)
    assert t.wavefront_rms(P, m, "focus") <= 1e-12 * scale
    # the rms left by 'tilt' on tilt + focus is the std of the focus residual, by an independent least squares
    A = np.column_stack([np.ones(int(m.sum())), X[m], Y[m]])
    f = (focus[m])
    res = f - A @ np.linalg.lstsq(A, f, rcond=None)[0]
    assert abs(t.wavefront_rms(P, m, "tilt") - float(np.std(res, ddof=1))) <= 1e-12 * scale


def test_fit_uses_the_same_order_for_the_coordinates_and_the_map():
    # not yet compared with MATLAB.  An asymmetric mask and a map that depends on x and y differently: if the
    # samples of W were taken in another order than those of X, Y, this rms would not be ~0.
    X, Y = _grid()
    m = _mask()
    t = _t()
    W = np.where(m, 1e-8 * (2.0 + 0.5 * X + 3.0 * Y + 0.8 * (X ** 2 + Y ** 2)), 0.0)
    assert t.wavefront_rms(W, m, "focus") <= 1e-12 * 1e-8
    assert t.wavefront_rms(W, m, "tilt") > 1e-3 * 1e-8


def test_fewer_than_six_valid_rays_is_nan():
    # not yet compared with MATLAB
    t = _t()
    X, Y = _grid()
    for n in (0, 5):
        m = np.zeros((21, 21), dtype=bool)
        m.flat[:n] = True
        assert math.isnan(t.wavefront_rms(X * 1e-8, m, "tilt"))
        assert math.isnan(t.refsphere_rms_(X * 1e-8, m))
    m = np.zeros((21, 21), dtype=bool)
    m[2, :6] = True
    W = 1e-8 * (X ** 2 + 0.3 * Y ** 3)
    assert not math.isnan(t.wavefront_rms(W, m, "piston"))          # six is enough
    # an unlit sentinel and a NaN count as invalid even where the mask says valid
    W2 = W.copy()
    W2[2, 0] = 2e30
    W2[2, 1] = np.nan
    assert math.isnan(t.wavefront_rms(W2, m, "piston"))


def test_refsphere_rms_equals_focus_fit_with_a_mask():
    # by hand (the engine's refsphere path is slice S10's); TEL 3507 to 3533 against 3485 to 3505
    X, Y = _grid()
    m = _mask()
    t = _t()
    W = np.where(m, 1e-8 * (X ** 3 - 0.4 * X * Y ** 2 + 0.3 * X + 0.5 * (X ** 2 + Y ** 2)), 0.0)
    a = t.refsphere_rms_(W, m)
    b = t.wavefront_rms(W, m, "focus")
    assert a == b and a > 0
    # no mask: W != 0 is the mask (the legacy form); the zeros outside the disc are the unlit samples
    assert t.refsphere_rms_(W) == t.refsphere_rms_(W, W != 0) == t.refsphere_rms_(W, np.zeros(0))
    assert t.refsphere_rms_(W) != t.wavefront_rms(W, np.ones_like(m), "focus")


def test_wavefront_rms_on_the_stored_maps_by_hand():
    # compared with MATLAB: the stored rms of three kinds for the first map of every focal case
    R = load_ref_pupil()
    t = _t()
    for name in R._fieldnames:
        c = getattr(R, name)
        if int(c.afocal):
            continue
        W, M = np.asarray(c.w0.W, dtype=float), np.asarray(c.w0.M).astype(bool)
        for k, what in (("rms_piston", "piston"), ("rms_tilt", "tilt"), ("rms_focus", "focus")):
            near(t.wavefront_rms(W, M, what), float(getattr(c.w0, k)), name + ".hand." + k)
        assert t.refsphere_rms_(W, M) == t.wavefront_rms(W, M, "focus")


def test_wavefront_rms_validators():
    t = _t()
    W, m = np.zeros((21, 21)), np.ones((21, 21), dtype=bool)
    with pytest.raises(DesignError) as e:
        t.wavefront_rms(W, m, "defocus")
    assert e.value.identifier == "MATLAB:validators:mustBeMember"        # from MATLAB's documentation, not a run


# ---- errors by identifier: test 5 ---------------------------------------------------------------------------------
def test_wavefront_field_must_have_two_numbers():
    # not yet compared with MATLAB
    t = _t()
    for f in ([1, 2, 3], [1.0], np.zeros((2, 2))):
        with pytest.raises(DesignError) as e:
            t.wavefront(field=f)
        assert e.value.identifier == "macos:design:Telescope:wavefront:field"
    assert "trace_field" not in t._spec and "pupil" not in t._spec       # nothing was touched


def test_wavefront_remove_validator():
    t = _t()
    with pytest.raises(DesignError) as e:
        t.wavefront(remove="astig")
    assert e.value.identifier == "MATLAB:validators:mustBeMember"        # from MATLAB's documentation, not a run


def test_add_pupil_validators_before_any_engine_call():
    """The identifiers of validateattributes' `integer`, `positive`, `<=`: `MATLAB:add_pupil:expectedInteger`,
    `expectedPositive` (it was stored in d5_pupil.mat as err_unresolved for the N-mirror cases until the library
    resolved the layout first, 2026-12-27; that field is '' now), `notLessEqual`.  The
    other two are from MATLAB's documentation of validateattributes, not from a run.  The arguments block's
    identifiers (mustBeInteger, mustBePositive, mustBeMember, mustBeScalarOrEmpty) likewise."""
    t = _t()
    n0 = len(t._spec["elt"])
    for kw, ident in (({"ielt": 1.5}, "MATLAB:add_pupil:expectedInteger"),
                      ({"ielt": 0}, "MATLAB:add_pupil:expectedPositive"),
                      ({"ielt": n0 + 1}, "MATLAB:add_pupil:notLessEqual"),
                      ({"stop_elt": 1.5}, "MATLAB:validators:mustBeInteger"),
                      ({"stop_elt": 0}, "MATLAB:validators:mustBePositive"),
                      ({"field_rad": -1e-4}, "MATLAB:validators:mustBePositive"),
                      ({"mode": 2}, "MATLAB:validators:mustBeMember"),
                      ({"mode": [0, 1]}, "MATLAB:validators:mustBeScalarOrEmpty")):
        before = copy.deepcopy(t._spec)
        with pytest.raises(DesignError) as e:
            t.add_pupil(**kw)
        assert e.value.identifier == ident, kw
        assert Diff(t._spec, before, tol=0).out == []


@engine
def test_add_pupil_on_a_new_nmirror_object_resolves_the_layout_first():
    # compared with MATLAB: err_unresolved of the N-mirror cases (d5_pupil.mat) is '' now, err_second is the
    # refusal.  (Before the fix: add_pupil on an unresolved layout failed with MATLAB:add_pupil:expectedPositive,
    # n0 = 0.  That fault is gone: the test asserted it, and now asserts the fixed behaviour.)
    session.macos(256)
    R = load_ref_pupil()
    t = ALL_CASES["tma_fp"]()
    assert len(t._spec["elt"]) == 0                                      # fixture: not resolved yet
    t.add_pupil()
    assert np.size(R.tma_fp.err_unresolved) == 0                         # the stored identifier is empty
    n1 = len(t._spec["elt"])
    assert n1 == len(resolve(ALL_CASES["tma_fp"]())._spec["elt"]) + 2      # the pair is in
    assert "pupil" in t._spec
    before = t.spec
    with pytest.raises(DesignError) as e:
        t.add_pupil()
    assert e.value.identifier == "macos:design:Telescope:add_pupil:exists" == str(R.tma_fp.err_second)
    assert Diff(t.spec, before, tol=0).out == []                         # the refused call leaves the design alone


def test_add_pupil_on_a_non_focal_plane_and_on_the_first_element():
    t = _t()
    with pytest.raises(DesignError) as e:
        t.add_pupil(1)
    assert e.value.identifier == "macos:design:Telescope:add_pupil:notFP"
    t._spec["elt"][0]["kind"] = "FocalPlane"                              # element 1 a focal plane: no optic before
    with pytest.raises(DesignError) as e:
        t.add_pupil(1)
    assert e.value.identifier == "macos:design:Telescope:add_pupil:noOptic"      # not yet compared with MATLAB


def test_no_pupil_when_the_last_element_is_not_a_focal_plane():
    # not yet compared with MATLAB: a design made by changing `kind` in `_spec`
    t = _t()
    t._spec["elt"][-1]["kind"] = "Reflector"
    for f in (lambda: t.wavefront(), lambda: t.wavefront_open()):
        with pytest.raises(DesignError) as e:
            f()
        assert e.value.identifier == "macos:design:Telescope:noPupil"
        assert "last element: Reflector" in str(e.value)
    assert "pupil" not in t._spec


def test_pupil_opd_without_the_pair_and_with_ep_elt_misplaced():
    # not yet compared with MATLAB
    t = _t()
    with pytest.raises(DesignError) as e:
        t.pupil_opd_()
    assert e.value.identifier == "macos:design:Telescope:noPupil"
    nE = len(t._spec["elt"])
    t._spec["pupil"] = {"img_elt": 1.0, "ep_elt": float(nE - 2), "fp_elt": float(nE), "ep_vpt": np.zeros(3),
                        "ep_radius": 1.0}
    with pytest.raises(DesignError) as e:
        t.pupil_opd_()
    assert e.value.identifier == "macos:design:Telescope:epNotPenultimate"
    assert "at %d of %d" % (nE - 2, nE) in str(e.value)
    t._spec["pupil"] = None                                              # an empty pupil is none
    with pytest.raises(DesignError) as e:
        t.pupil_opd_()
    assert e.value.identifier == "macos:design:Telescope:noPupil"


def test_afocal_methods_refuse_a_focal_design():
    t = _t()
    for f, ident in ((lambda: t.align_exit_reference(), "macos:design:Telescope:align_exit_reference:notAfocal"),
                     (lambda: t.exit_pupil(), "macos:design:Telescope:exit_pupil:notAfocal")):
        with pytest.raises(DesignError) as e:
            f()
        assert e.value.identifier == ident                               # compared with MATLAB: stored `err`


def test_exit_pupil_argument_validators():
    t = ALL_CASES["mersenne"]()
    for kw, ident in (({"field_rad": 0.0}, "MATLAB:validators:mustBePositive"),
                      ({"place": [True, False]}, "MATLAB:validation:IncompatibleSize")):
        with pytest.raises(DesignError) as e:
            t.exit_pupil(**kw)
        assert e.value.identifier == ident


def test_afocal_pupil_survives_the_json_form():
    """The stored spec after exit_pupil holds afocal.pupil with its nine fields: spec -> JSON -> spec."""
    R = load_ref_pupil()
    sp = specio.spec_from_matlab(R.mersenne.xp.spec)
    assert sorted(sp["afocal"]["pupil"]) == sorted(["vpt", "miss_m", "mag", "offset_m", "chief_dir", "dist_m",
                                                   "iface_vpt", "iface_psi", "placed"])
    back = specio.spec_from_json_text(specio.spec_to_json_text(sp))
    assert Diff(back, sp, tol=0).out == []
    assert sp["afocal"]["aligned"] is True and sp["elt"][-1]["provenance"] == "derived(afocal,chief-aligned)"
    sp2 = specio.spec_from_matlab(R.mersenne.xp_place.spec)
    assert sp2["elt"][-1]["provenance"] == "derived(afocal,at exit pupil)"


# ---- engine: the design handed back (test 3) and the failed read (test 6) ------------------------------------------
def _no_path(sp):
    sp = dict(sp)
    sp.pop("rx_path", None)
    return sp


@engine
@pytest.mark.parametrize("name", ["cass", "tma_fp"])
def test_wavefront_hands_the_design_back(name):
    # not yet compared with MATLAB as a property; the stored states (w0 etc.) compare the spec with MATLAB's
    session.macos(256)
    t0 = resolve(PUPIL_CASES[name]())
    want = _no_path(t0.spec)
    t = PUPIL_CASES[name]()
    t.wavefront()
    assert Diff(_no_path(t.spec), want, tol=0).out == []
    assert "pupil" not in t._spec
    t.wavefront(field=[2e-4, -3e-4], remove="focus")
    assert Diff(_no_path(t.spec), want, tol=0).out == []
    assert "trace_field" not in t._spec


@engine
def test_wavefront_hands_back_a_design_that_has_a_field_set():
    session.macos(256)
    t = PUPIL_CASES["cass_bias"]()
    t.build()
    t._spec["trace_field"] = np.array([1e-5, 2e-5])
    want = _no_path(t.spec)
    t.wavefront(field=[2e-4, -3e-4])
    assert Diff(_no_path(t.spec), want, tol=0).out == []                 # the saved field is back, not removed


@engine
@pytest.mark.parametrize("given", [False, True])
@pytest.mark.parametrize("had_field", [False, True])
def test_failed_read_hands_the_design_back_and_raises_again(given, had_field):
    # not yet compared with MATLAB: MATLAB's catch at TEL 2146 to 2161, by hand
    session.macos(256)
    t = PUPIL_CASES["cass"]()
    t.build()
    if had_field:
        t._spec["trace_field"] = np.array([1e-5, 2e-5])
    want = _no_path(t.spec)
    boom = RuntimeError("the read failed")

    def fail():
        raise boom

    t.pupil_opd_ = fail
    with pytest.raises(RuntimeError) as e:
        t.wavefront(field=[2e-4, -3e-4]) if given else t.wavefront()
    assert e.value is boom                                               # the exception raised, unchanged
    assert Diff(_no_path(t.spec), want, tol=0).out == []                 # the transient pair and field are gone
    assert "pupil" not in t._spec
    assert ("trace_field" in t._spec) == had_field


@engine
def test_failed_read_of_a_design_that_has_its_own_pair_keeps_it():
    session.macos(256)
    t = PUPIL_CASES["cass"]()
    t.add_pupil()
    want = _no_path(t.spec)
    boom = ValueError("x")

    def fail():
        raise boom

    t.pupil_opd_ = fail
    with pytest.raises(ValueError) as e:
        t.wavefront(field=[1e-4, 0.0])
    assert e.value is boom
    assert Diff(_no_path(t.spec), want, tol=0).out == []
    assert t._spec["pupil"] is not None


@engine
def test_engine_failure_is_let_through():
    """S4's rule 7: the binding's own exception is not turned into another (here: the stop cannot be set on an
    element that the engine refuses)."""
    session.macos(256)
    t = PUPIL_CASES["cass"]()
    with pytest.raises(Exception) as e:
        t.add_pupil(stop_elt=99)
    assert not isinstance(e.value, DesignError)


# ---- printed text (rule 6) ---------------------------------------------------------------------------------------
@engine
def test_printed_text(capsys):
    # not yet compared with MATLAB: the format strings of TEL 929 and 1009 by hand
    session.macos(256)
    t = PUPIL_CASES["mersenne"]()
    t.align_exit_reference()
    assert capsys.readouterr().out == ""                                 # quiet by default
    r = t.align_exit_reference(quiet=False)
    d = r["chief_dir"]
    want = "align_exit_reference: chief [% .6f % .6f % .6f], plane moved %.4g m\n" % (d[0], d[1], d[2], r["moved_m"])
    assert capsys.readouterr().out == want and want.startswith("align_exit_reference: chief [ 0.000000 ")
    x = t.exit_pupil(quiet=False)
    out = capsys.readouterr().out
    want = ("exit_pupil: M = %.6f traced, pupil %.6g m past the last mirror (%+.4g m from the interface plane), "
            "chief-line miss %.3g m\n" % (x["mag"], x["dist_m"], x["offset_m"], x["miss_m"]))
    assert out == want and out.startswith("exit_pupil: M = 5.000000 traced")
    t.exit_pupil()
    assert capsys.readouterr().out == ""


@engine
def test_exit_pupil_stores_what_it_returns_and_a_copy():
    session.macos(256)
    t = PUPIL_CASES["mersenne"]()
    r = t.exit_pupil()
    s = t._spec["afocal"]["pupil"]
    assert sorted(s) == sorted(r)
    for k in r:
        assert np.array_equal(np.asarray(s[k]), np.asarray(r[k]))
    r["vpt"][0] += 1.0
    assert t._spec["afocal"]["pupil"]["vpt"][0] != r["vpt"][0]           # not the same array
    assert t._spec["afocal"]["aligned"] is True


@engine
def test_refsphere_rms_on_a_live_map_equals_the_focus_fit():
    """The refsphere path (slice S10's) on the engine's own map: refsphere_rms_(W, M) == wavefront(remove='focus')."""
    session.macos(256)
    t = PUPIL_CASES["tma_fp"]()
    W, M, rms = t.wavefront(remove="focus")
    assert t.refsphere_rms_(W, M) == rms and rms > 0


# ---- the lead's, after a deliberate break survived (the stored `miss_m` values are rounding, about 1e-13 m, so a
# ---- factor of two in the formula passed the comparison with MATLAB)
def test_exit_pupil_crossing_of_two_skew_lines(monkeypatch):  # not yet compared with MATLAB
    """TEL 973 to 987 on two chief lines whose closest approach is known: line 1 through (0, 0, 0) along z, line 2
    through (0, 1, 0) along x.  The point nearest both is (0, 0.5, 0); each line passes it at 0.5, so
    `miss_m` = 0.5 * (0.5 + 0.5); the lines are at a right angle, so `mag` = (pi/2) / (2 field_rad)."""
    session.macos(256)
    t = PUPIL_CASES["mersenne"]()
    t.align_exit_reference()
    fr = 1e-3
    lines = {(0.0, 0.0): (np.array([0.0, 0.0, 5.0]), np.array([0.0, 0.0, 1.0])),
             (0.0, fr): (np.array([0.0, 0.0, 0.0]), np.array([0.0, 0.0, 1.0])),
             (0.0, -fr): (np.array([0.0, 1.0, 0.0]), np.array([1.0, 0.0, 0.0]))}
    monkeypatch.setattr(t, "exit_chief_", lambda ielt, fxy: lines[(float(fxy[0]), float(fxy[1]))])
    monkeypatch.setattr(t, "align_exit_reference", lambda **k: None)
    monkeypatch.setattr(t, "trace_at_field", lambda *a: None)
    res = t.exit_pupil(field_rad=fr)
    assert np.allclose(res["vpt"], [0.0, 0.5, 0.0], rtol=0, atol=1e-15)
    assert res["miss_m"] == pytest.approx(0.5, rel=1e-14, abs=0)
    assert res["mag"] == pytest.approx((math.pi / 2) / (2 * fr), rel=1e-14, abs=0)
    V = np.asarray(t.spec["elt"][-1]["Vpt"], dtype=float)
    assert res["offset_m"] == pytest.approx(float(np.dot(np.array([0.0, 0.5, 0.0]) - V, [0.0, 0.0, 1.0])), rel=1e-13, abs=1e-15)


# ---- the lead's, after two more deliberate breaks survived ------------------------------------------------------
def test_the_detectors_distance_comes_back_after_a_read():   # not yet compared with MATLAB
    """TEL 3449 to 3451: the transient pupil sets the detector's `zElt` to 1e20; `pupil_off_` puts back what it
    was.  Every stored case has 1e20 there to begin with, so the detector is given another value here."""
    session.macos(256)
    t = PUPIL_CASES["tma_fp"]()
    t.build()
    t._spec["elt"][-1]["zElt"] = 7.5
    t.wavefront()
    assert t.spec["elt"][-1]["zElt"] == 7.5 and len(t.spec["elt"]) == 4
    tok = t.wavefront_open()
    assert tok["zElt"] == 7.5 and t.spec["elt"][-1]["zElt"] == 1.0e20
    t.wavefront_close(tok)
    assert t.spec["elt"][-1]["zElt"] == 7.5


def test_a_read_sets_the_stop_itself():                       # not yet compared with MATLAB
    """TEL 3472: `pupil_opd_` sets the stop at the deck's own stop point before it finds the pupil.  A stop left
    elsewhere by the caller (here on the secondary, off its vertex) must not change the map."""
    m = session.macos(256)
    t = PUPIL_CASES["tma_bias_decenter"]()
    tok = t.wavefront_open()
    W0, M0 = t.wavefront_loaded()
    with session.quiet():
        m.stop(2, [0.02, 0.01])
    W1, M1 = t.wavefront_loaded()
    t.wavefront_close(tok)
    assert np.array_equal(M0, M1)
    assert np.allclose(W1, W0, rtol=0, atol=1e-13), float(np.max(np.abs(W1 - W0)))


def test_add_pupil_gives_its_mode_to_the_finder(monkeypatch):  # not yet compared with MATLAB
    """TEL 866: `macos.fex(opts.mode)`.  On the stored cases the chief ray and the centroid agree, so the mode is
    looked at where it is handed over."""
    m = session.macos(256)
    seen = []
    real = m.fex
    monkeypatch.setattr(m, "fex", lambda mode=None: (seen.append(mode), real(mode))[1])
    t = PUPIL_CASES["tma_fp"]()
    t.build()
    t.add_pupil(-1, mode=0)
    assert seen == [0]
    t2 = PUPIL_CASES["tma_fp"]()
    t2.build()
    t2.add_pupil()
    assert seen == [0, None]


def test_the_mask_leaves_out_what_is_not_a_number(monkeypatch):  # not yet compared with MATLAB
    """TEL 3482: M = the engine's mask AND finite AND below 1e30.  No stored map has such a value on a valid ray."""
    m = session.macos(256)
    t = PUPIL_CASES["tma_fp"]()
    tok = t.wavefront_open()
    W0, M0 = t.wavefront_loaded()
    ij = np.argwhere(M0)
    a, b, c = (tuple(ij[0]), tuple(ij[1]), tuple(ij[2]))
    real = m.opd

    def spoiled(*args, **kw):
        W = np.array(real(*args, **kw), dtype=float)
        W[a], W[b], W[c] = np.nan, np.inf, 9.9999e36
        return W
    monkeypatch.setattr(m, "opd", spoiled)
    W1, M1 = t.wavefront_loaded()
    monkeypatch.undo()
    t.wavefront_close(tok)
    assert not M1[a] and not M1[b] and not M1[c]
    assert int(M1.sum()) == int(M0.sum()) - 3
