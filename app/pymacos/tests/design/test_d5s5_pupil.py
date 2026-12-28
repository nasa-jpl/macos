"""Step D5, slice 5: the exit pupil and the wavefront of Telescope against MATLAB's stored answers
(ref/d5/d5_pupil.mat).

Each case is run ONCE in the order of ref/d5/export_d5_pupil.m (the calls on one object; then a second and a third
object), because the engine's state carries from one call to the next; every state of the export (spec, deck text,
engine source) is compared after its call with ONE helper (d5_cases.state_equal: equal except the keys and lines the
engine found, which go through `near`).  Tolerances: ATOL_PUPIL and ATOL_XP of d5_cases."""
import numpy as np
import pytest

from d5_cases import PUPIL_CASES, ATOL_PUPIL, ATOL_XP, Near, load_ref_pupil, near, snap, state_equal, strict
from pymacos.design import session
from pymacos.design.errors import DesignError

pytestmark = pytest.mark.needs_macos

REF = load_ref_pupil()
NAMES = list(REF._fieldnames)
FOCAL = [n for n in NAMES if not int(getattr(REF, n).afocal)]
AFOCAL = [n for n in NAMES if int(getattr(REF, n).afocal)]
_RUNS = {}


def _id(f):
    """The identifier of the error F raises ('' where it raises none): MATLAB's `id_`."""
    try:
        f()
    except DesignError as e:
        return e.identifier
    return ""


def _wf(t, W, M, rms):
    s = snap(t)
    s.update(W=W, M=M, rms=rms)
    return s


def _run_focal(name):
    session.macos(256)
    R = getattr(REF, name)
    fxy = np.asarray(R.fxy, dtype=float)
    o = {}
    t = PUPIL_CASES[name]()
    W, M, rms = t.wavefront()
    o["w0"] = _wf(t, W, M, rms)
    o["w0"].update(rms_piston=t.wavefront_rms(W, M, "piston"), rms_tilt=t.wavefront_rms(W, M, "tilt"),
                   rms_focus=t.wavefront_rms(W, M, "focus"))
    W, M, rms = t.wavefront(remove="piston")
    o["w1"] = _wf(t, W, M, rms)
    W, M, rms = t.wavefront(field=fxy, remove="focus")
    o["w2"] = _wf(t, W, M, rms)

    tok = t.wavefront_open()
    o["open"] = snap(t)
    o["open"]["tok"] = tok
    o["open"]["W"], o["open"]["M"] = t.wavefront_loaded()
    t.wavefront_close(tok)
    o["close"] = snap(t)

    t.add_pupil()
    o["pupil"] = snap(t)
    W, M, rms = t.wavefront()
    o["w3"] = _wf(t, W, M, rms)
    W, M, rms = t.wavefront(field=fxy)
    o["w4"] = _wf(t, W, M, rms)
    tok = t.wavefront_open()
    t.wavefront_close(tok)
    o["open2"] = snap(t)
    o["open2"]["tok"] = tok

    t = PUPIL_CASES[name]()
    o["err_unresolved"] = _id(lambda: t.add_pupil())
    o["pupil_unresolved"] = snap(t)
    o["err_second"] = _id(lambda: t.add_pupil())
    t = PUPIL_CASES[name]()                                    # a new object: the options case starts without a pair
    t.build()
    t.add_pupil(-1, stop_elt=2, field_rad=1e-3, mode=0)
    o["pupil_opts"] = snap(t)
    W, M, rms = t.wavefront()
    o["w5"] = _wf(t, W, M, rms)

    t = PUPIL_CASES[name]()
    t.build()
    o["err"] = [_id(lambda: t.add_pupil(1)), _id(lambda: t.align_exit_reference()), _id(lambda: t.exit_pupil())]
    return o


def _run_afocal(name):
    session.macos(256)
    R = getattr(REF, name)
    fxy = np.asarray(R.fxy, dtype=float)
    o = {}
    t = PUPIL_CASES[name]()
    W, M, rms = t.wavefront()
    o["w0"] = _wf(t, W, M, rms)
    W, M, rms = t.wavefront(field=fxy, remove="focus")
    o["w2"] = _wf(t, W, M, rms)
    res = t.align_exit_reference()
    o["align"] = snap(t)
    o["align"]["res"] = res
    res = t.exit_pupil()
    o["xp"] = snap(t)
    o["xp"]["res"] = res
    W, M, rms = t.wavefront()
    o["w3"] = _wf(t, W, M, rms)
    res = t.exit_pupil(place=True, field_rad=5e-4)
    o["xp_place"] = snap(t)
    o["xp_place"]["res"] = res
    W, M, rms = t.wavefront()
    o["w4"] = _wf(t, W, M, rms)
    o["err"] = [_id(lambda: t.add_pupil())]
    return o


def run(name):
    if name not in _RUNS:
        _RUNS[name] = (_run_afocal if name in AFOCAL else _run_focal)(name)
    return _RUNS[name]


def _ref_err(x):
    return "" if np.size(x) == 0 else str(x)


def _cmp_wf(o, S, label):
    """A state with a map: the state, W (near), M (equal), rms (near)."""
    state_equal(o, S, label)
    W = np.asarray(S.W, dtype=float)
    assert o["W"].shape == W.shape and o["W"].dtype == float
    near(o["W"], W, label + ".W", ATOL_PUPIL)
    assert o["M"].dtype == bool and np.array_equal(o["M"], np.asarray(S.M).astype(bool)), label + ".M"
    assert isinstance(o["rms"], float)
    near(o["rms"], float(S.rms), label + ".rms", ATOL_PUPIL)
    if strict():
        # where the engine is MATLAB's bit for bit the maps are equal, and the rms must agree to the accuracy of
        # the least-squares fit, RELATIVE to its own size (some stored rms values are below 1e-12 m, where the
        # absolute tolerance above would pass an rms of 0); measured: 3.6e-9 at worst, on an rms of 5e-13 m
        assert abs(o["rms"] - float(S.rms)) <= 1e-6 * abs(float(S.rms)), "%s.rms: %r vs %r" % (label, o["rms"], float(S.rms))


FOCAL_WF = ("w0", "w1", "w2", "w3", "w4", "w5")


@pytest.mark.parametrize("name", FOCAL)
@pytest.mark.parametrize("step", FOCAL_WF)
def test_focal_wavefront_states(name, step):
    o, R = run(name), getattr(REF, name)
    _cmp_wf(o[step], getattr(R, step), "%s.%s" % (name, step))


@pytest.mark.parametrize("name", FOCAL)
def test_focal_rms_by_hand(name):
    """wavefront_rms of the three kinds on the first map (step 2 of the export)."""
    o, R = run(name), getattr(REF, name)
    for k in ("rms_piston", "rms_tilt", "rms_focus"):
        assert isinstance(o["w0"][k], float)
        near(o["w0"][k], float(getattr(R.w0, k)), "%s.%s" % (name, k), ATOL_PUPIL)


@pytest.mark.parametrize("name", FOCAL)
def test_focal_session_forms(name):
    """wavefront_open / wavefront_loaded / wavefront_close, then add_pupil, then open and close of a design that has
    its own pair (the token says nothing was added)."""
    o, R = run(name), getattr(REF, name)
    state_equal(o["open"], R.open, name + ".open")
    for key in ("open", "open2"):
        tok, S = o[key]["tok"], getattr(R, key).tok
        assert set(tok) == {"added", "at", "zElt"}
        assert tok["added"] is bool(S.added)
        if bool(S.added):
            assert isinstance(tok["at"], int) and tok["at"] == int(S.at)
            assert isinstance(tok["zElt"], float) and tok["zElt"] == float(S.zElt)
        else:
            assert np.size(S.at) == 0 and np.size(S.zElt) == 0
            assert tok["at"] is None and tok["zElt"] is None
    near(o["open"]["W"], np.asarray(R.open.W, dtype=float), name + ".open.W", ATOL_PUPIL)
    assert np.array_equal(o["open"]["M"], np.asarray(R.open.M).astype(bool))
    state_equal(o["close"], R.close, name + ".close")
    state_equal(o["pupil"], R.pupil, name + ".pupil")
    state_equal(o["open2"], R.open2, name + ".open2")
    assert o["open"]["tok"]["added"] is True and o["open2"]["tok"]["added"] is False


@pytest.mark.parametrize("name", FOCAL)
def test_focal_second_and_third_object(name):
    o, R = run(name), getattr(REF, name)
    assert o["err_unresolved"] == _ref_err(R.err_unresolved) == ""
    state_equal(o["pupil_unresolved"], R.pupil_unresolved, name + ".pupil_unresolved")
    assert o["err_second"] == _ref_err(R.err_second) == "macos:design:Telescope:add_pupil:exists"
    state_equal(o["pupil_opts"], R.pupil_opts, name + ".pupil_opts")
    assert o["err"] == [str(x) for x in np.atleast_1d(R.err)]
    n_elt = len(o["pupil_opts"]["spec"]["elt"])
    assert n_elt == np.size(R.pupil_opts.spec.elt)


def test_add_pupil_on_a_new_object_resolves_and_refuses_a_second_pair():
    """(fixed behaviour; before the fix the two-mirror cases took a SECOND pair, 7 elements, and the N-mirror
    cases refused the first call with MATLAB:add_pupil:expectedPositive.)  The first add_pupil() of a new object
    succeeds in every case (an N-mirror layout is resolved first); a second is refused by name; the options case
    starts from a new object and so has one pair: the elements of the design after build() plus two."""
    for n in FOCAL:
        o = run(n)
        assert o["err_unresolved"] == ""
        assert o["err_second"] == "macos:design:Telescope:add_pupil:exists"
        assert len(o["pupil_unresolved"]["spec"]["elt"]) == len(o["pupil_opts"]["spec"]["elt"]) == \
            len(o["pupil"]["spec"]["elt"])
        assert len(o["pupil_unresolved"]["spec"]["elt"]) == len(o["close"]["spec"]["elt"]) + 2


def test_cass_hole_has_252_valid_rays():
    assert int(np.count_nonzero(run("cass_hole")["w0"]["M"])) == 252
    assert int(np.count_nonzero(run("cass")["w0"]["M"])) == 276


# ---- afocal ----------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", AFOCAL)
@pytest.mark.parametrize("step", ("w0", "w2", "w3", "w4"))
def test_afocal_wavefront_states(name, step):
    o, R = run(name), getattr(REF, name)
    _cmp_wf(o[step], getattr(R, step), "%s.%s" % (name, step))


@pytest.mark.parametrize("name", AFOCAL)
def test_afocal_align_and_exit_pupil(name):
    o, R = run(name), getattr(REF, name)
    state_equal(o["align"], R.align, name + ".align")
    state_equal(o["xp"], R.xp, name + ".xp")
    state_equal(o["xp_place"], R.xp_place, name + ".xp_place")
    a, S = o["align"]["res"], R.align.res
    assert list(a) == ["vpt", "psi", "chief_dir", "dist_m", "moved_m"] == list(S._fieldnames)
    for k in a:
        near(a[k], np.asarray(getattr(S, k), dtype=float), "%s.align.%s" % (name, k), ATOL_XP)
    for key in ("xp", "xp_place"):
        r, S = o[key]["res"], getattr(R, key).res
        assert list(r) == list(S._fieldnames)
        for k in r:
            if k == "placed":
                assert r[k] is bool(S.placed)
            else:
                assert isinstance(r[k], (float, np.ndarray))
                near(r[k], np.asarray(getattr(S, k), dtype=float), "%s.%s.%s" % (name, key, k), ATOL_XP)
    assert o["xp"]["res"]["placed"] is False and o["xp_place"]["res"]["placed"] is True
    assert o["err"] == [str(x) for x in np.atleast_1d(R.err)] == ["macos:design:Telescope:add_pupil:notFP"]


def test_mersenne_pair_finds_the_stored_pupil_not_the_ideal():
    """The exact Mersenne pair: pupil at z = -1.919999946 and a traced magnification 5.000000000000027 in MATLAB's
    file (the ideal is -1.92 and 5): the two chief lines are nearly parallel.  The Python number is MATLAB's, to
    the tolerance, not the ideal."""
    r = run("mersenne")["xp"]["res"]
    S = REF.mersenne.xp.res
    assert abs(float(S.vpt[2]) - (-1.919999946)) < 1e-9
    assert abs(float(S.mag) - 5.0) < 1e-12 and float(S.mag) != 5.0
    near(r["vpt"], np.asarray(S.vpt, dtype=float), "mersenne.xp.vpt", ATOL_XP)
    near(r["mag"], float(S.mag), "mersenne.xp.mag", ATOL_XP)
    assert abs(r["vpt"][2] - (-1.92)) > 1e-8                 # not the ideal


# ---- the largest differences seen (print with -s) --------------------------------------------------------------
def test_zz_table_of_differences():
    by = {}
    for label, (a, r) in near.seen.items():
        q = label.split(".", 1)[1] if "." in label else label
        x = by.get(q, (0.0, 0.0))
        by[q] = (max(x[0], a), max(x[1], r))
    for q in sorted(by):
        print("DIFF %-34s abs %.3g  rel %.3g" % (q, by[q][0], by[q][1]))
    assert ATOL_PUPIL == 1e-9 and ATOL_XP == 1e-8      # the lead's, from the Mac's run (d5_cases.py)
    assert ATOL_PUPIL.strict == 0.0 and ATOL_XP.strict == 0.0     # equal where the engine is MATLAB's (floors: d5_cases)
    from d5_cases import STRICT_FLOORS
    assert all(f >= 10 * m and f <= 1e-9 for _r, f, m, _c in STRICT_FLOORS)       # a margin of ten; none above today's
    if not near.seen:
        pytest.skip("nothing was recorded: the tests that compare did not run in this process")
