"""Step D5, slice 9: the apertures of Telescope against MATLAB's stored answers (ref/d5/d5_apertures.mat).

The DRAW fans that `realize_apertures` reads have as many rays as the engine's model size allows (65 at size 128,
101 at 256), so a run's numbers depend on the size the engine is at.  `build` puts the engine at the telescope's
own `model_size`, as MATLAB's does, and every run starts with a `build`.

Each of the ten runs is made ONCE, the ten steps of ref/d5/export_d5_apertures.m on ONE object in that order (the
engine's state carries from call to call); every stored field of every step is compared: the `rep` lists, the
`scan` dicts, `center`, the printed texts (equal), the states (spec and deck: equal but for the numbers the engine
made, `d5_cases.ap_state_equal`) and the wavefronts.  Tolerances: ATOL_AP of d5_cases (1e-11, S4's) for the
aperture numbers and ATOL_PUPIL (S5's: 1e-9 m, and 1e-11 m where the engine is MATLAB's bit for bit) for the
wavefronts; a WFE in waves is compared as metres (times the wavelength); the field lists, which no ray makes, at
tolerance 0."""
import contextlib
import io

import numpy as np
import pytest

from d5_cases import (APERTURE_RUNS, ATOL_AP, ATOL_PUPIL, PUPIL_CASES, ap_snap, ap_state_equal, load_ref_apertures,
                      near, text_equal_near)
from pymacos.design import session
from pymacos.design.errors import DesignError

pytestmark = [pytest.mark.needs_macos]

REF = load_ref_apertures()
NAMES = [n for n in REF._fieldnames if n != "frames"]
_RUNS = {}


def _printed(f):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        r = f()
    return buf.getvalue(), r


def _wf(t):
    W, M, rms = t.wavefront()
    return {"W": W, "M": M, "rms": rms}


def _centers(t, nE):
    return [t.aperture_center(k) for k in range(1, nE + 1)]


def _run(name):
    case, prep, F = APERTURE_RUNS[name]
    o = {"err": "", "err_step": 0}
    t = PUPIL_CASES[case]()
    session.macos(t.spec["model_size"])                        # the telescope's own size, as MATLAB's build does
    if prep in ("fp3", "fp3_pupil"):
        t.set_field_points([[0, 0], [3e-4, 0], [0, -3e-4]])
    step = 1
    try:
        t.build()
        if prep == "fp3_pupil":
            t.add_pupil()
        by = t.spec.get("field_bias", 0.0)
        F_abs = None if F is None else np.column_stack([np.array(F)[:, 0], by + np.array(F)[:, 1]])
        o["fields_abs"] = F_abs
        nE = len(t.spec["elt"])

        step = 2
        o["aff"] = {"rep": t.aperture_full_field(quiet=True)}
        o["aff"]["printed"], _ = _printed(lambda: t.aperture_full_field())
        if F is not None:
            o["aff"]["rep_fields"] = t.aperture_full_field(fields=F_abs, margin=0.1, quiet=True)
        o["aff"]["state"] = ap_snap(t)

        step = 3
        o["apply"] = {"rep": t.apply_full_field_apertures(quiet=True)}
        o["apply"]["state"] = ap_snap(t)
        o["apply"]["center"] = _centers(t, nE)
        o["apply"]["w"] = _wf(t)

        step = 4
        o["apply2"] = {"rep": t.apply_full_field_apertures(quiet=True, skip=["M2"], only=["M1", "M2", "M3"],
                                                           margin=0.2)}
        o["apply2"]["state"] = ap_snap(t)

        step = 5
        t.clear_realized_apertures()
        o["cleared"] = {"state": ap_snap(t)}

        step = 6
        o["real"] = {"scan": t.realize_apertures(quiet=True)}
        o["real"]["state"] = ap_snap(t)
        o["real"]["center"] = _centers(t, nE)
        o["real"]["w"] = _wf(t)

        step = 7
        o["real2"] = {}
        o["real2"]["printed"], o["real2"]["scan"] = _printed(lambda: t.realize_apertures())
        o["real2"]["state"] = ap_snap(t)

        step = 8
        o["real3"] = {"scan": t.realize_apertures(quiet=True, metric="refsphere", fields_arcmin=[0, 1, 2],
                                                  margin=0.1)}
        o["real3"]["state"] = ap_snap(t)

        step = 9
        if F is not None:
            o["real4"] = {"scan": t.realize_apertures(quiet=True, fields=F_abs)}
            o["real4"]["state"] = ap_snap(t)

        step = 10
        t.clear_realized_apertures()
        o["cleared2"] = {"state": ap_snap(t), "w": _wf(t)}
    except DesignError as e:
        o["err"], o["err_step"] = e.identifier, step
    return o


def run(name):
    """The ten steps of one run, made once."""
    if name not in _RUNS:
        _RUNS[name] = _run(name)
    return _RUNS[name]


# ---- comparison helpers --------------------------------------------------------------------------------------
def _structs(x):
    """A MATLAB struct array as scipy gives it (a lone struct where it holds one element): a list."""
    return list(np.atleast_1d(x))


def _cmp_rep(rep, S, label):
    S = _structs(S)
    assert len(rep) == len(S), label
    for i, (r, s) in enumerate(zip(rep, S)):
        assert list(r) == ["name", "center", "radius", "nfield"]
        assert r["name"] == str(s.name) and isinstance(r["name"], str)
        assert isinstance(r["center"], np.ndarray) and r["center"].shape == (2,)
        assert isinstance(r["radius"], float) and isinstance(r["nfield"], int)
        near(r["center"], np.asarray(s.center, dtype=float), label + ".center", ATOL_AP)
        near(r["radius"], float(s.radius), label + ".radius", ATOL_AP)
        assert r["nfield"] == int(s.nfield), label


def _cmp_centers(C, S, label):
    S = _structs(S)
    assert len(C) == len(S)
    for k, (c, s) in enumerate(zip(C, S)):
        here = "%s[%d]" % (label, k + 1)
        assert len(c) == 4
        if np.size(s.c) == 0:
            assert np.size(s.hw) == 0 and np.size(s.xo) == 0 and np.size(s.yo) == 0, here
            assert c == (None, None, None, None), here
        else:
            assert isinstance(c[0], np.ndarray) and c[0].shape == (3,) and isinstance(c[1], float)
            assert c[2].shape == (3,) and c[3].shape == (3,)
            near(c[0], np.asarray(s.c, dtype=float).reshape(-1), label + ".c", ATOL_AP)
            near(c[1], float(s.hw), label + ".hw", ATOL_AP)
            near(c[2], np.asarray(s.xo, dtype=float).reshape(-1), label + ".xo", ATOL_AP)
            near(c[3], np.asarray(s.yo, dtype=float).reshape(-1), label + ".yo", ATOL_AP)


def _cmp_scan(scan, S, label):
    assert list(scan) == ["fields", "wfe", "lambda", "metric", "aperture"] == list(S._fieldnames)
    lam = float(getattr(S, "lambda"))
    assert scan["lambda"] == lam and isinstance(scan["lambda"], float)
    assert scan["metric"] == str(S.metric) and isinstance(scan["metric"], str)
    f = np.atleast_2d(np.asarray(S.fields, dtype=float))
    assert scan["fields"].shape == f.shape
    near(scan["fields"], f, label + ".fields", 0.0)
    w = np.atleast_1d(np.asarray(S.wfe, dtype=float))
    assert scan["wfe"].shape == w.shape
    near(scan["wfe"] * lam, w * lam, label + ".wfe_m", ATOL_PUPIL)
    ap = _structs(S.aperture) if np.size(S.aperture) else []
    assert len(scan["aperture"]) == len(ap), label
    for a, s in zip(scan["aperture"], ap):
        assert list(a) == ["name", "shape", "radius", "center", "rect"] == list(s._fieldnames)
        assert a["name"] == str(s.name) and a["shape"] == str(s.shape)
        assert isinstance(a["radius"], float) and a["center"].shape == (2,)
        near(a["radius"], float(s.radius), label + ".ap.radius", ATOL_AP)
        near(a["center"], np.asarray(s.center, dtype=float), label + ".ap.center", ATOL_AP)
        if a["shape"] == "rect":
            assert a["rect"].shape == (4,)
            near(a["rect"], np.asarray(s.rect, dtype=float), label + ".ap.rect", ATOL_AP)
        else:
            assert np.size(s.rect) == 0 and a["rect"] is None


def _cmp_w(w, S, label):
    W = np.asarray(S.W, dtype=float)
    assert w["W"].shape == W.shape
    near(w["W"], W, label + ".W", ATOL_PUPIL)
    assert w["M"].dtype == bool and np.array_equal(w["M"], np.asarray(S.M).astype(bool)), label + ".M"
    assert isinstance(w["rms"], float)
    near(w["rms"], float(S.rms), label + ".rms", ATOL_PUPIL)


# ---- the ten runs ----------------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", NAMES)
def test_run_ends_where_matlab_did(name):
    R = getattr(REF, name)
    o = run(name)
    assert o["err"] == ("" if np.size(R.err) == 0 else str(R.err)) and o["err_step"] == int(R.err_step) == 0
    ref = np.asarray(R.fields_abs, dtype=float)
    if o["fields_abs"] is None:
        assert ref.size == 0
    else:
        near(o["fields_abs"], ref, name + ".fields_abs", 0.0)


@pytest.mark.parametrize("name", NAMES)
def test_aperture_full_field(name):
    R, o = getattr(REF, name), run(name)
    _cmp_rep(o["aff"]["rep"], R.aff.rep, name + ".aff.rep")
    text_equal_near(o["aff"]["printed"], str(R.aff.printed), name + " aff printed")
    assert ("rep_fields" in o["aff"]) == hasattr(R.aff, "rep_fields")
    if "rep_fields" in o["aff"]:
        _cmp_rep(o["aff"]["rep_fields"], R.aff.rep_fields, name + ".aff.rep_fields")
    ap_state_equal(o["aff"]["state"], R.aff.state, name + ".aff.state")


@pytest.mark.parametrize("name", NAMES)
def test_apply_full_field_apertures(name):
    R, o = getattr(REF, name), run(name)
    _cmp_rep(o["apply"]["rep"], R.apply.rep, name + ".apply.rep")
    ap_state_equal(o["apply"]["state"], R.apply.state, name + ".apply.state")
    _cmp_centers(o["apply"]["center"], R.apply.center, name + ".apply.center")
    _cmp_w(o["apply"]["w"], R.apply.w, name + ".apply.w")
    _cmp_rep(o["apply2"]["rep"], R.apply2.rep, name + ".apply2.rep")
    ap_state_equal(o["apply2"]["state"], R.apply2.state, name + ".apply2.state")


@pytest.mark.parametrize("name", NAMES)
def test_clear_realized_apertures(name):
    R, o = getattr(REF, name), run(name)
    ap_state_equal(o["cleared"]["state"], R.cleared.state, name + ".cleared.state")
    ap_state_equal(o["cleared2"]["state"], R.cleared2.state, name + ".cleared2.state")
    _cmp_w(o["cleared2"]["w"], R.cleared2.w, name + ".cleared2.w")
    for e in o["cleared"]["state"]["spec"]["elt"]:
        assert e["ap"] is None and e["ap_rect"] is None


@pytest.mark.parametrize("name", NAMES)
def test_realize_apertures(name):
    R, o = getattr(REF, name), run(name)
    _cmp_scan(o["real"]["scan"], R.real.scan, name + ".real.scan")
    ap_state_equal(o["real"]["state"], R.real.state, name + ".real.state")
    _cmp_centers(o["real"]["center"], R.real.center, name + ".real.center")
    _cmp_w(o["real"]["w"], R.real.w, name + ".real.w")


@pytest.mark.parametrize("name", NAMES)
def test_realize_apertures_printed_second_call(name):
    R, o = getattr(REF, name), run(name)
    text_equal_near(o["real2"]["printed"], str(R.real2.printed), name + " real2 printed")
    _cmp_scan(o["real2"]["scan"], R.real2.scan, name + ".real2.scan")
    ap_state_equal(o["real2"]["state"], R.real2.state, name + ".real2.state")


@pytest.mark.parametrize("name", NAMES)
def test_realize_apertures_idempotent(name):
    """A second realize_apertures gives the first one's numbers (MATLAB's own: real2 beside real)."""
    R, o = getattr(REF, name), run(name)
    a, b = o["real"]["scan"], o["real2"]["scan"]
    near(np.asarray(a["wfe"]) * a["lambda"], np.asarray(b["wfe"]) * b["lambda"], name + ".idem.wfe_m",
         ATOL_PUPIL)
    assert [x["name"] for x in a["aperture"]] == [x["name"] for x in b["aperture"]]
    for x, y in zip(a["aperture"], b["aperture"]):
        near(x["radius"], y["radius"], name + ".idem.radius", ATOL_AP)
        near(x["center"], y["center"], name + ".idem.center", ATOL_AP)
    # and MATLAB's two agree the same way (the stored files)
    for x, y in zip(_structs(R.real.scan.aperture) if np.size(R.real.scan.aperture) else [],
                    _structs(R.real2.scan.aperture) if np.size(R.real2.scan.aperture) else []):
        assert abs(float(x.radius) - float(y.radius)) <= ATOL_AP


@pytest.mark.parametrize("name", NAMES)
def test_realize_apertures_refsphere_and_fields(name):
    R, o = getattr(REF, name), run(name)
    _cmp_scan(o["real3"]["scan"], R.real3.scan, name + ".real3.scan")
    ap_state_equal(o["real3"]["state"], R.real3.state, name + ".real3.state")
    assert o["real3"]["scan"]["metric"] == "refsphere"
    assert ("real4" in o) == hasattr(R, "real4")
    if "real4" in o:
        _cmp_scan(o["real4"]["scan"], R.real4.scan, name + ".real4.scan")
        ap_state_equal(o["real4"]["state"], R.real4.state, name + ".real4.state")


def test_known_features_of_the_file():
    """What the lead read from the file: the folded telescope loses rays to its realized apertures, the afocal
    one has two circles and no rectangle, the pupil's Returns get no aperture, a one-field detector square is
    almost a point (half-width 4e-7 m, 4e-15 m with the hole; the wavefront is still read)."""
    M = run("p04_fold")["real"]["w"]["M"]
    assert int(np.count_nonzero(M)) == 255
    ap = run("p08_afocal")["real"]["scan"]["aperture"]
    assert [a["shape"] for a in ap] == ["circ", "circ"]
    assert [a["name"] for a in run("p09_pupil")["real"]["scan"]["aperture"]] == ["M1", "M2", "M3", "FP"]
    a = run("p01_tma")["real"]["scan"]["aperture"][-1]
    assert a["shape"] == "rect" and 0.0 < a["radius"] < 1e-6     # a spot of 0.4 micron, not exactly 0
    assert abs(a["radius"] - float(REF.p01_tma.real.scan.aperture[-1].radius)) <= ATOL_AP
    assert run("p07_hole")["real"]["scan"]["aperture"][-1]["radius"] < 1e-12
    assert int(np.count_nonzero(run("p01_tma")["real"]["w"]["M"])) == 276
    assert int(np.count_nonzero(run("p07_hole")["real"]["w"]["M"])) == 252
    assert all(c == (None, None, None, None) for c in run("p09_pupil")["real"]["center"][3:5])


def test_zz_table_of_differences():
    by = {}
    for label, (a, r) in near.seen.items():
        q = label.split(".", 1)[1] if "." in label else label
        x = by.get(q, (0.0, 0.0))
        by[q] = (max(x[0], a), max(x[1], r))
    for q in sorted(by):
        if q.startswith(("aff", "apply", "real", "cleared", "idem")) or "ap" in q or "deck" in q:
            print("DIFF %-34s abs %.3g  rel %.3g" % (q, by[q][0], by[q][1]))
    assert ATOL_AP == 1e-11 and ATOL_PUPIL == 1e-9      # the lead's rulings (d5_cases.py)
    assert ATOL_AP.strict == 0.0 and ATOL_PUPIL.strict == 0.0
    if not near.seen:
        pytest.skip("nothing was recorded: the tests that compare did not run in this process")


def test_the_run_table_is_the_exports():
    """`d5_cases.APERTURE_RUNS` was copied by hand from the export: each run's telescope, preparation and field
    list equal what MATLAB stored."""
    for name in NAMES:
        base, prep, F = APERTURE_RUNS[name]
        R = getattr(REF, name)
        assert str(R.base) == base, name
        assert (str(R.prep) if np.size(R.prep) else "") == prep, name
        stored = np.asarray(R.fields, dtype=float)
        if F is None:
            assert stored.size == 0, name
        else:
            assert np.array_equal(stored, np.asarray(F, dtype=float)), name
