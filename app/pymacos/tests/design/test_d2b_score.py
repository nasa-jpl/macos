"""D2b tests 1 to 4, 9, 10 and the deliberate break of test 1: oi_score against the numbers MATLAB stored
(ref/d2/d2_parts.mat and the stored runs).  They use the engine at model size 256."""
import numpy as np
import pytest

from d5_cases import strict
from pymacos.design import session
from pymacos.design.oi.deck import deck_text, fill
from pymacos.design.oi import score as score_mod
from pymacos.design.oi.score import oi_score
from test_d2b_common import (PERFIELD_TOL, RUNS, STAGES, abs_diff, cases, deck_txt, map_call, offset_of, parts,
                             bad_entries, passes, perfield_tol, rel_diff, stored, tol)

pytestmark = pytest.mark.needs_macos


@pytest.fixture(scope="module", autouse=True)
def engine():
    return session.macos(256)


def center_call(run, stage, **kw):
    S = stored(run, stage)
    Q = parts(run, stage)
    return oi_score(deck_txt(run, stage), S.G, Q["solve_fields"], anchor="center", resid=True, **kw), Q["sc_center"]


def center_diffs(o, r, record=True):
    """Largest differences of a 'center' call against MATLAB's, with the spec's tolerances.  `record` False for the
    deliberate break (a wrong anchor), which is not a comparison with MATLAB's number."""
    sx = np.max(np.abs(r["resid"]))
    L = (lambda n: "center." + n) if record else (lambda n: None)
    # Another machine (cause: ray noise in a wavefront and in the residual of a design the solver is about to move; the
    # Apple-silicon Mac of 2026-12-28 measured wfe 3.7e-8 and resid 1.2e-7, 10 times that, rounded up to one digit):
    # wfe_cen_nm and wfe_chf_nm 4e-7 relative, resid 2e-6 of its largest element.
    bw, br = tol(1e-8, 4e-7), tol(1e-8, 2e-6)
    return {
        "wfe_cen_nm": (rel_diff(o["wfe_cen_nm"], r["wfe_cen_nm"], L("wfe_cen_nm"), "other", bw), bw),
        "wfe_chf_nm": (rel_diff(o["wfe_chf_nm"], r["wfe_chf_nm"], L("wfe_chf_nm"), "other", bw), bw),
        "nrays": (abs_diff(o["nrays"], r["nrays"]), 0.0),                 # a count: exactly, on every machine
        "cFP": (abs_diff(o["cFP"], r["cFP"], L("cFP_m"), "m", tol(1e-9)), tol(1e-9)),
        "chief_dir": (abs_diff(o["chief_dir"], r["chief_dir"], L("chief_dir"), "other", tol(1e-9)), tol(1e-9)),
        "resid": (abs_diff(o["resid"], r["resid"], L("resid"), "other", br * sx) / sx, br),
        "aim_miss": (abs_diff(o["aim_miss"], r["aim_miss"]), 0.0),     # both NaN: MATLAB measures it per-field only
    }


def bad(d):
    return {k: v for k, v in d.items() if not (v[0] <= v[1])}


@pytest.mark.parametrize("run,stage", cases("t1"))
def test_score_solver_call(run, stage):
    """Test 1: the solver's call (shared anchor, residuals) against REF.sc_center."""
    o, r = center_call(run, stage)
    assert o["resid"] is not None and len(o["resid"]) == len(r["resid"])
    d = center_diffs(o, r)
    assert not bad_entries(d), d
    assert np.all(np.isnan(o["aim_miss"])) and np.all(np.isnan(r["aim_miss"]))


@pytest.mark.parametrize("run,stage", [("d2a", "s2"), ("d2c", "s4")])
def test_score_test1_catches_the_per_field_anchor(run, stage):
    """Test 11: the per-field anchor where 'center' is asked makes test 1 fail, by the machine's own bounds.  MATLAB's own
    two anchors differ by about 2e-6 in the chief-ray wavefront figure and less in the centroid one.  On a machine whose
    rays are MATLAB's (bound 1e-8) wfe_cen_nm is among the failing quantities, more than 1e-7 relative off.  On another
    machine (bound 4e-7) test 1 tells the two anchors apart by whichever wavefront quantity exceeds it: at least one of
    wfe_cen_nm and wfe_chf_nm fails."""
    S = stored(run, stage)
    Q = parts(run, stage)
    o = oi_score(deck_txt(run, stage), S.G, Q["solve_fields"], anchor="perfield", resid=True)
    f = bad(center_diffs(o, Q["sc_center"], record=False))
    if strict():
        assert "wfe_cen_nm" in f, f
        assert f["wfe_cen_nm"][0] > 1e-7, f["wfe_cen_nm"]
    else:
        assert "wfe_cen_nm" in f or "wfe_chf_nm" in f, f


@pytest.mark.parametrize("run,stage", cases("t25"))
def test_score_reported_call(run, stage):
    """Test 2: the default (per-field) call over the stored map's fields against OUT.map.wfe_cen_nm.  Read from the
    same oi_map call as test 5 (computed once); one assertion shows that oi_map's fields are MATLAB's map.fields.
    Tolerance perfield_tol() (see test_d2b_common): 4e-10 relative on a machine whose rays are MATLAB's (measured
    largest difference 3.9e-11), 2e-7 on another.  Until 2026-12-28 the anchor's `1 - b^2` kept five of sixteen digits and
    the strict bound was 2e-7 (observed differences up to 6.1e-8)."""
    S = stored(run, stage)
    mp = map_call(run, stage)
    assert abs_diff(mp["fields"], S.map["fields"], "map.fields", "other", 0.0) == 0      # the field angles: no ray in them
    assert len(mp["wfe_cen_nm"]) == (25 if run == "d2a" else 9)
    d = rel_diff(mp["wfe_cen_nm"], S.map["wfe_cen_nm"], "reported.wfe_cen_nm", "other", perfield_tol())
    assert passes(d, perfield_tol()), d


def test_score_reported_call_from_the_stored_deck_text():
    """Test 2 as the spec words it (the STORED deck text, not D2a's writer's), at d2c s5 (9 fields)."""
    S = stored("d2c", "s5")
    o = oi_score(deck_txt("d2c", "s5"), S.G, S.map["fields"])
    assert passes(rel_diff(o["wfe_cen_nm"], S.map["wfe_cen_nm"], "reported_deck.wfe_cen_nm", "other", perfield_tol()),
                  perfield_tol())
    assert np.all(np.isfinite(o["aim_miss"]))      # the per-field anchor measures the aim miss (m)


@pytest.mark.parametrize("run", RUNS)
@pytest.mark.slow
def test_score_newton(run):
    """Test 3: Newton aiming at stage 3 against REF.s3.sc_newton (1e-7); the loop's own end miss below 1e-9 m."""
    S = stored(run, "s3")
    Q = parts(run, "s3")
    r = Q["sc_newton"]
    o = oi_score(deck_txt(run, "s3"), S.G, Q["solve_fields"], aiming="newton")
    dc = rel_diff(o["wfe_cen_nm"], r["wfe_cen_nm"], "newton.wfe_cen_nm", "other", tol(1e-7))
    assert passes(dc, tol(1e-7))
    assert passes(rel_diff(o["wfe_chf_nm"], r["wfe_chf_nm"], "newton.wfe_chf_nm", "other", tol(1e-7)), tol(1e-7))
    assert abs_diff(o["nrays"], r["nrays"]) == 0
    assert np.all(o["aim_miss"] < 1e-9), o["aim_miss"]            # the loop's own end miss: not a comparison with MATLAB
    print("newton %s: largest aim_miss %.3e m (MATLAB %.3e m); wfe_cen rel %.3e" % (
        run, np.max(o["aim_miss"]), np.max(r["aim_miss"]), dc))


@pytest.mark.parametrize("run,stage", cases("t4"))
def test_score_ray_states(run, stage):
    """Test 4: rays[0] of the box-centre field against REF.sc_rays: pos and dir 1e-9, ok equal."""
    S = stored(run, stage)
    off = offset_of(run, stage)
    o = oi_score(deck_txt(run, stage), S.G, [[0.0, off]], rays=True)
    E = o["rays"][0]
    R = parts(run, stage)["sc_rays"]
    assert len(E) == len(R) == 5
    for k in range(5):
        dp = abs_diff(E[k]["pos"], R[k]["pos"], "rays[%d].pos_m" % k, "m", tol(1e-9))
        dd = abs_diff(E[k]["dir"], R[k]["dir"], "rays[%d].dir" % k, "other", tol(1e-9))
        assert passes(dp, tol(1e-9)), (k, dp)
        assert passes(dd, tol(1e-9)), (k, dd)
        assert np.array_equal(E[k]["ok"], np.asarray(R[k]["ok"]) != 0), k


@pytest.mark.parametrize("run", RUNS)
def test_score_of_the_written_deck_equals_the_stored_deck(run):
    """Test 9: the score of deck_text(fill(X, P)) (D2a's writer, from the stored X) at the solve fields equals the
    score of the stored deck text, relative 1e-9 (stage 3)."""
    S = stored(run, "s3")
    F = parts(run, "s3")["solve_fields"]
    a = oi_score(deck_text(fill(S.X, S.P)), S.G, F, anchor="center")
    b = oi_score(deck_txt(run, "s3"), S.G, F, anchor="center")
    d = rel_diff(a["wfe_cen_nm"], b["wfe_cen_nm"])
    assert d <= 1e-9, d


@pytest.mark.parametrize("run", RUNS)
def test_score_lost_field(run, monkeypatch):
    """Test 10: a lost field.  The spec's example, YAN = offset + 60 deg, is NOT lost (the engine traces it: 252 rays,
    a wavefront of 7.8e7 nm).  Two fields are, by DIFFERENT branches, told apart by counting the calls of
    warn_complex_: YAN = 89.99 deg takes oi_score.m line 90 (fewer than 10 good rays: counter stays 0);
    (XAN, YAN) = (85, 85) deg takes lines 107 to 110 (the rays miss the reference sphere, the complex path: counter 1).
    Since the exit-pupil crossing was fixed (2026-12-28) the field (89, 89) deg no longer misses the sphere on d2a's stage 3
    (it has 105 good rays); (85, 85) deg misses it on both runs (found by trying a list of fields on both stored stage-3
    designs; (89, 89) was the choice before).
    MATLAB (lines 100 to 104 and `out`): the field keeps NaN for the wavefront numbers, aim_miss, cFP and chief_dir,
    nrays 0, no ray states; with resid its rows are the wall 1e9 (the length of the other fields' rows, or 1 if there
    is none).  No stored answer: checked against the MATLAB text."""
    calls = []
    monkeypatch.setattr(score_mod, "warn_complex_", lambda q: calls.append(q))
    S = stored(run, "s3")
    off = offset_of(run, "s3")
    txt = deck_txt(run, "s3")
    for fld, want in (([0.0, 89.99], []), ([85.0, 85.0], [1])):
        del calls[:]
        o = oi_score(txt, S.G, [fld], resid=True)
        assert calls == want, (fld, calls)
        assert np.isnan(o["wfe_cen_nm"][0]) and np.isnan(o["wfe_chf_nm"][0]) and np.isnan(o["aim_miss"][0])
        assert o["nrays"][0] == 0 and o["rays"] == [None]
        assert np.all(np.isnan(o["cFP"])) and np.all(np.isnan(o["chief_dir"]))
        assert np.array_equal(o["resid"], np.array([1e9]))
    # a good field and a lost one (the complex branch): the lost one's rows are as long as the good one's
    del calls[:]
    o2 = oi_score(txt, S.G, [[0.0, off], [85.0, 85.0]], resid=True, rays=True)
    n = len(o2["resid"]) // 2
    assert calls == [2]
    assert len(o2["resid"]) == 2 * n and n > 1
    assert np.all(o2["resid"][n:] == 1e9) and np.any(o2["resid"][:n] != 1e9)
    assert o2["rays"][0] is not None and o2["rays"][1] is None
    assert np.isfinite(o2["wfe_cen_nm"][0]) and np.isnan(o2["wfe_cen_nm"][1])


def test_score_per_elt_states_under_newton_makes_no_stop_call(monkeypatch):
    """oi_score.m line 181: per_elt_states_ calls macos.stop only for native aiming.  Counted on the binding: with
    'newton' (the whole call, the aimed traces too) no stop call; with 'native' there are some (so the counter works).
    The states of the box centre under Newton are those of the UN-aimed seed launch (the MATLAB does not aim there),
    so they need not equal the native ones: the largest difference is printed."""
    run = "d2c"
    S = stored(run, "s5")
    off = offset_of(run, "s5")
    m = session.engine()
    n = []
    real = m.stop
    monkeypatch.setattr(m, "stop", lambda *a, **k: (n.append(1), real(*a, **k))[1])
    on = oi_score(deck_txt(run, "s5"), S.G, [[0.0, off]], aiming="newton", rays=True)
    assert len(n) == 0
    ov = oi_score(deck_txt(run, "s5"), S.G, [[0.0, off]], aiming="native", rays=True)
    assert len(n) > 0
    dif = max(abs_diff(a["pos"], b["pos"]) for a, b in zip(on["rays"][0], ov["rays"][0]))
    print("newton vs native per-element states, largest position difference %.3e m" % dif)
    assert len(on["rays"][0]) == 5
