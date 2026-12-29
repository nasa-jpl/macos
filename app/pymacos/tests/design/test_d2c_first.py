"""D2c tests 2, 3 and 4: the first residual of every stage, the entry states, and the two start candidates of stage 3.
Engine at model size 256; one residual evaluation each (a score of nine fields, in S4 and S5 also the clearances)."""
import copy

import numpy as np
import pytest

from pymacos.design import session
from pymacos.design.oi.run import start_qmean_
from pymacos.design.oi.firstorder import oi_seed
from d5_cases import measure
from test_d2c_common import (Anchors, replay, RUNS, SOLVER_STAGE, STAGES, P_of, all_bad_diffs, bad_diffs, below,
                             design_diffs, entry_state, first_residual, has_one, maxrel, offset_of, one, ref, rel, stored,
                             tol)

pytestmark = pytest.mark.needs_macos


@pytest.fixture(scope="module", autouse=True)
def engine():
    return session.macos(256)


def expected_length(run, stage):
    """The length of MATLAB's residual vector at this stage's start: MATLAB's own stored per-ray residual of the
    stage (REF.(run).(stage).sc_center.resid: the solve set's fields times (rays - 1), the chief left out, rays being
    the same at every stage: one sampling) plus the exit row where P.exit_dir is set and the offset is not zero (one
    row, S2 to S5 of d2c) plus nine clearance rows in S4 and S5."""
    P = P_of(run)
    n = np.size(ref()[run][stage]["sc_center"]["resid"])
    if P["exit_dir"] is not None and abs(offset_of(stage, P)) > 1e-12:
        n += 1
    if stage in ("s4", "s5") and P["clear_m"] is not None:
        n += 9
    return n


CASES = [(r, s) for r in RUNS for s in STAGES if has_one(r, s)]
ID = lambda c: "%s-%s" % (c[1], c[0])


@pytest.mark.parametrize("case", CASES, ids=ID)
def test_first_residual_equals_matlabs(case):
    """Test 2: residual_ at u = 0 from one.Xe: rq equals one.hist.rms0 to relative 1e-6, the vector has MATLAB's
    length.  Free-running (Python computes its own exit-pupil anchor), the agreement on a machine whose rays are
    MATLAB's is exact in all seven cases (measured 0 on 2026-12-28), so the bound there is 1e-13; on another machine it
    stays 1e-6 (not measured after the fix).  Until 2026-12-28 the anchor's denominator was `1 - b^2`, which keeps five
    of sixteen digits: one unit in the last place of b moved rq by 1.28e-7 in d2a and 1.3e-8 in d2c, and the bound was
    1e-6.  With MATLAB's own anchor logged and given to the score the next test holds 1e-11."""
    run, stage = case
    o = one(run, stage)
    r, rq, V, F = first_residual(run, stage, o["Xe"])
    assert below(rel(rq, o["hist"]["rms0"], "first_residual.rq", tol(1e-13, 1e-6)), tol(1e-13, 1e-6)), (
        rq, o["hist"]["rms0"])
    assert len(r) == expected_length(run, stage)
    assert len(V) == len(o["hist"]["vars"])


@pytest.mark.parametrize("case", CASES, ids=ID)
def test_first_residual_with_matlabs_first_anchor(case):
    """Test 2 with MATLAB's FIRST logged anchor of the case (d2_replay.mat) given to the score in place of
    fex_cross_'s result: rq equals one.hist.rms0 to relative 1e-11.  Since 2026-12-28 the free-running anchor is MATLAB's
    to rounding too (the test before), so this one shows that the logged anchors are the ones the score uses; until then
    the anchor was the one quantity the free-running score could not reproduce, and this test was the proof that
    everything else (closure, deck, rays, strict kernel) agrees."""
    run, stage = case
    o = one(run, stage)
    with Anchors(replay(run, stage)["anchors"], first_only=True) as A:
        r, rq, V, F = first_residual(run, stage, o["Xe"])
    assert A.n >= 1
    # another machine: ray noise in the merit (Apple-silicon Mac, 2026-12-28: 3.8e-11; 10 times that, rounded up: 4e-10)
    assert below(rel(rq, o["hist"]["rms0"], "first_residual_anchor.rq", tol(1e-11, 4e-10)), tol(1e-11, 4e-10)), (
        rq, o["hist"]["rms0"])


@pytest.mark.parametrize("run", RUNS)
@pytest.mark.parametrize("stage", ("s1", "s3", "s4"))
def test_footprints_equal_those_of_matlabs_stored_rays(run, stage):
    """footprints_ (the radii that set every variable scale) against h computed from MATLAB's stored ray states of
    the box centre at every element (REF.(run).(stage).sc_rays of d2_parts.mat, from the stage's stored deck and G):
    elements 1, 3, 4, the chief ray left out, hypot(x, y - yde(m)); relative 1e-12.  The launch is the same: MATLAB's
    per_elt_states_ (oi_score.m) seeds with seed_pos_(G, cdir) (stop centre imaged back through a flat M1, stand-off
    oi_standoff(EPD)) as footprints_ does with the closed design's stop; both aim by stop(2, [0 0])."""
    from pymacos.design.oi.solve import footprints_
    S = stored(run, stage)
    P = P_of(run)
    off = offset_of(stage, P)
    E = ref()[run][stage]["sc_rays"]
    yde = np.asarray(S.X["yde"], float).ravel()
    h = np.full(3, np.nan)
    for m, ie in enumerate((1, 3, 4)):
        e = E[ie - 1]
        ok = np.asarray(e["ok"], bool).ravel().copy()
        ok[0] = False
        Q = np.asarray(e["pos"], float)[0:2, ok]
        h[m] = np.max(np.hypot(Q[0, :], Q[1, :] - yde[m]))
    got = footprints_(S.X, P, off)
    assert below(maxrel("footprints.h_m", got, h, "m", tol(1e-12)), tol(1e-12)), (got, h)
    assert np.all(h > 0.01)


@pytest.mark.parametrize("case", [c for c in CASES], ids=ID)
def test_entry_state_is_the_drivers(case):
    """Test 3: the entry state built from the STORED end state of the stage before equals one.Xe: every numeric
    field to relative 1e-9 of the largest stored element, stopC and the focal plane's vertex to 1e-9 m."""
    run, stage = case
    X = entry_state(run, stage)
    Xe = one(run, stage)["Xe"]
    d = design_diffs(X, Xe, tol(1e-9), tol(1e-9), label="entry_state.")
    assert not bad_diffs(d), bad_diffs(d)


@pytest.mark.parametrize("case", [(r, s) for r in RUNS for s in STAGES if not has_one(r, s)], ids=ID)
def test_first_residual_of_a_built_entry_state(case):
    """Test 3, the stages without a stored iteration (d2a s1, s4, s5): rq at u = 0 from the built entry state equals
    the stored run's hist.rms0: 2e-13 relative on a machine whose rays are MATLAB's (ten times the largest measured on
    2026-12-28, 1.4e-14, rounded up to one digit), 1e-6 on another (the bound from before the anchor's denominator was
    fixed; not measured there since: see test 2)."""
    run, stage = case
    X = entry_state(run, stage)
    r, rq, V, F = first_residual(run, stage, X)
    assert below(rel(rq, stored(run, stage).hist["rms0"], "built_entry.rq", tol(2e-13, 1e-6)), tol(2e-13, 1e-6)), (
        rq, stored(run, stage).hist["rms0"])
    assert len(V) == len(stored(run, stage).hist["vars"])


def test_entry_test_can_fail():
    """The comparison is not vacuous: a stop pose off by 1e-6 m, or a radius off by 1e-6 relative, is reported."""
    Xe = one("d2c", "s3")["Xe"]
    X = copy.deepcopy(Xe)
    X["stopC"] = np.array(X["stopC"], float)
    X["stopC"][1] += 1e-6
    assert "stopC" in all_bad_diffs(design_diffs(X, Xe, 1e-9, 1e-9))
    X = copy.deepcopy(Xe)
    X["R"] = np.array(X["R"], float) * (1 + 1e-6)
    assert "R" in all_bad_diffs(design_diffs(X, Xe, 1e-9, 1e-9))


@pytest.mark.parametrize("run", RUNS)
def test_start_candidates_of_stage_3(run):
    """Test 4: start_qmean_ of the carried and of the fresh candidate, built as offset_imager.m lines 111 to 117
    build them from OUT.s2.X, against REF.(run).s3_start: 1e-13 relative on a machine whose rays are MATLAB's (measured 0 on 2026-12-28), 1e-6 on
    another (the bound from before the anchor's denominator was fixed: see test 2); the driver's choice (fresh only if its q
    is smaller) is the carried one in both runs."""
    P = P_of(run)
    Xc = copy.deepcopy(stored(run, "s2").X)
    Xc["fpa_refit"] = np.zeros(2)
    Xc["eliminate"] = "R2R3"
    Xf = copy.deepcopy(Xc)
    Xs = oi_seed(P)
    Xf["K"], Xf["asph"], Xf["R"] = Xs["K"], Xs["asph"], Xs["R"]
    qc, qf = start_qmean_(Xc, P), start_qmean_(Xf, P)
    R = ref()[run]["s3_start"]
    assert below(rel(qc, R["q_carry"], "start.q_carry", tol(1e-13, 1e-6)), tol(1e-13, 1e-6)), (qc, R["q_carry"])
    assert below(rel(qf, R["q_fresh"], "start.q_fresh", tol(1e-13, 1e-6)), tol(1e-13, 1e-6)), (qf, R["q_fresh"])
    assert not (qf < qc)                              # the carry wins
    assert qc != qf and min(qc, qf) < 1e9


def test_start_qmean_of_an_untraceable_candidate_is_the_sentinel():
    """MATLAB's try/catch: a candidate that cannot be closed (a radius of zero) scores 1e9, not an error."""
    P = P_of("d2c")
    X = copy.deepcopy(stored("d2c", "s2").X)
    X["R"] = np.zeros(3)
    assert start_qmean_(X, P) == 1e9


@pytest.mark.parametrize("stage", ("s4", "s5"))
def test_clearance_and_exit_rows_have_the_documented_values(stage):
    """The rows after the wavefront (oi_solve.m lines 204 to 221): nine clearance hinge rows 2e5 nm/m x max(0, min(
    P.clear_m) - d) (d from oi_clear), then one exit row P.exit_wt x the exit-direction error in degrees (the error
    oi_gates reports for the same closed design).  Independent of the stored MATLAB numbers: it is the weights and the
    order that this checks (the first residual's length and rq cannot see them)."""
    from pymacos.design.oi.clear import oi_clear
    from pymacos.design.oi.firstorder import oi_close
    from pymacos.design.oi.gates import oi_gates
    from pymacos.design.oi.geometry import oi_apply_fpa
    P = P_of("d2c")
    X = one("d2c", stage)["Xe"]
    r, rq, V, F = first_residual("d2c", stage, X)
    off = P["offset_deg"]
    Xc, G, _ = oi_close(X, P, offset_deg=off)
    Xc["fpa"] = oi_apply_fpa(Xc)
    G["fpa"] = Xc["fpa"]
    _, dc = oi_clear(Xc, G, P, off)
    want = 2e5 * np.maximum(0.0, min(P["clear_m"]) - dc)
    assert np.max(want) > 1e3                                  # the hinge is active in these blocked designs
    assert np.allclose(r[-10:-1], want, rtol=1e-12, atol=0)
    gt = oi_gates(Xc, G, P, off)
    assert r[-1] == pytest.approx(P["exit_wt"] * gt["exit_err_deg"], rel=1e-9)
