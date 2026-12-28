"""D2a tests 6 (closure of each stored stage), 7 (the stop's pose built at the offset), 8 (engine round trip) and
the deliberate breaks of test 9 for the closure.  They use the engine at model size 256."""
import copy
import math
import os
import tempfile

import numpy as np
import pytest

from pymacos.design import session
from pymacos.design.oi.deck import deck_text, fill
from pymacos.design.oi.firstorder import emit_src_, oi_close, seed_pos_, tancomp_
from test_d2a_common import RUNS, STAGES, below, closure_diffs, deck_in, driver_state, failures, maxabs, passes, stored, tol, within

pytestmark = pytest.mark.needs_macos


@pytest.fixture(scope="module", autouse=True)
def engine():
    return session.macos(256)


@pytest.mark.parametrize("run", RUNS)
@pytest.mark.parametrize("stage", STAGES)
def test_closure_returns_stored_state(run, stage):
    """oi_close on the stored X in the state the driver gave it (its `eliminate`; `stop_fixed` as stored, true from
    s2 on so the stop is kept; offset 0 for s1, P.offset_deg after), eliminated radii moved by 1e-3 relative."""
    S = stored(run, stage)
    X, off = driver_state(S, stage)
    d = closure_diffs(S, X, off)
    assert within(d), failures(d)


@pytest.mark.parametrize("run", RUNS)
@pytest.mark.parametrize("stage", ("s1", "s4"))
def test_closure_test_catches_a_changed_spacing(run, stage):
    S = stored(run, stage)
    X, off = driver_state(S, stage)
    X["spacings"] = np.array(X["spacings"], float)
    X["spacings"][2] += 1e-6
    f = failures(closure_diffs(S, X, off, record=False))
    assert f, "a spacing changed by 1e-6 m was not reported"


@pytest.mark.parametrize("run", RUNS)
@pytest.mark.parametrize("stage", ("s2", "s4"))
def test_closure_test_catches_a_reversed_offset(run, stage):
    S = stored(run, stage)
    X, off = driver_state(S, stage)
    f = failures(closure_diffs(S, X, -off, record=False))
    assert f and "X.fpa.Vpt" in f, f


# ---- test 7 -------------------------------------------------------------------------------------------------------
def pose_at_offset(run):
    """The core of pose_stop_once_ (offset_imager.m): the stored s1 X with fpa_refit = [0 0] and stop_fixed false,
    closed at P.offset_deg."""
    S1 = stored(run, "s1")
    X = copy.deepcopy(S1.X)
    X["fpa_refit"] = np.zeros(2)
    X["stop_fixed"] = False
    return oi_close(X, S1.P, offset_deg=S1.P["offset_deg"]), S1


@pytest.mark.parametrize("run", RUNS)
def test_stop_pose_at_the_offset_equals_stage2(run):
    (Xc, G, fo), S1 = pose_at_offset(run)
    st = stored(run, "s2").X["stopC"]
    assert passes(maxabs("stop_pose.stopC_m", Xc["stopC"], st, bound=tol(1e-9)), tol(1e-9)), (Xc["stopC"], st)
    assert "EP" in fo
    z = S1.X["z_m1"] + S1.X["spacings"][0]
    assert below(maxabs("stop_pose.stopC_z_m", Xc["stopC"][2], z, bound=tol(1e-15)), tol(1e-15))


def exit_chief_angle_deg(Xc, P, offset):
    """Y-Z angle (atan2 of the y and z components, deg) of the exit chief of the box centre after M3 (element 4),
    traced here with the engine directly (not through the closure's secant)."""
    m = session.engine()
    cdir = tancomp_(0, offset)
    txt = deck_text(fill(Xc, P))
    with tempfile.TemporaryDirectory() as td:
        path = os.path.join(td, "t.in")
        emit_src_(txt, path, seed_pos_(Xc, cdir), cdir)
        with session.quiet():
            m.load(path)
            m.stop(2, np.array([0.0, 0.0]))
            _, nr, _ = m.trace_rays(4)
            _pos, d, _, ok, ps = m.getRayInfo(int(nr))
    assert bool(ok[0]) and bool(ps[0])
    return math.degrees(math.atan2(d[1, 0], d[2, 0]))


def test_pinned_exit_direction_is_met_at_the_returned_pose():
    """d2c: P.exit_dir = [0 0 -1], so the pin's Y-Z angle is 180 deg.  The MATLAB secant stops at 1e-5 deg; the
    check is 2e-5 deg.  The function took its secant branch, not the non-fatal seed branch: the returned stop y
    differs from the EP-construction seed (the same closure with the pin removed)."""
    (Xc, G, fo), S1 = pose_at_offset("d2c")
    P = S1.P
    ed = np.asarray(P["exit_dir"], float)
    tgt = math.degrees(math.atan2(ed[1], ed[2]))
    a = exit_chief_angle_deg(Xc, P, P["offset_deg"])
    err = a - 360 * round((a - tgt) / 360)
    assert abs(err - tgt) <= 2e-5, (a, tgt)
    P0 = dict(P, exit_dir=None)
    X = copy.deepcopy(S1.X)
    X["fpa_refit"] = np.zeros(2)
    X["stop_fixed"] = False
    Xs, _, _ = oi_close(X, P0, offset_deg=P["offset_deg"])
    assert abs(Xc["stopC"][1] - Xs["stopC"][1]) > 1e-3, "the function returned the seed"
    a0 = exit_chief_angle_deg(Xs, P0, P["offset_deg"])
    e0 = a0 - 360 * round((a0 - tgt) / 360)         # into the pin's branch, as above
    assert abs(e0 - tgt) > 1.0                      # the seed alone is far from the pin


def test_stop_pose_test_sees_a_changed_probe_geometry():
    """Not vacuous: with the pin removed d2c's stop is the EP-construction one and is not stage 2's."""
    S1 = stored("d2c", "s1")
    X = copy.deepcopy(S1.X)
    X["fpa_refit"] = np.zeros(2)
    X["stop_fixed"] = False
    Xs, _, _ = oi_close(X, dict(S1.P, exit_dir=None), offset_deg=S1.P["offset_deg"])
    assert np.max(np.abs(Xs["stopC"] - stored("d2c", "s2").X["stopC"])) > 1e-3


# ---- test 8 -------------------------------------------------------------------------------------------------------
# Tolerance: the stored focal-plane vertex was posed (oi_close) on the engine's own chief ray of this deck (the FP
# plays no part in the aiming), at |BFD| along it and then slid along it by the refit dz, so the landing agrees to
# double-precision round-off of positions of order 1 m (about 1e-16 m); 1e-9 m leaves seven orders for the engine's
# aiming iteration and is far below any optical effect.
LAND_TOL_M = 1e-9


@pytest.mark.parametrize("run", RUNS)
@pytest.mark.parametrize("stage", STAGES)
def test_python_deck_loads_and_chief_lands_on_stored_fpa(run, stage):
    S = stored(run, stage)
    m = session.engine()
    offset = 0.0 if stage == "s1" else S.P["offset_deg"]
    cdir = tancomp_(0, offset)
    txt = deck_text(fill(S.X, S.P))
    with tempfile.TemporaryDirectory() as td:
        path = os.path.join(td, "t.in")
        emit_src_(txt, path, seed_pos_(S.X, cdir), cdir)
        with session.quiet():
            n = m.load(path)
            m.stop(2, np.array([0.0, 0.0]))
            _, nr, _ = m.trace_rays(5)
            pos, _d, _, ok, ps = m.getRayInfo(int(nr))
    assert int(n) == 5
    assert bool(ok[0]) and bool(ps[0])
    miss = float(np.linalg.norm(pos[:, 0] - S.X["fpa"]["Vpt"]))
    maxabs("landing.fpa_Vpt_m", pos[:, 0], S.X["fpa"]["Vpt"], bound=tol(LAND_TOL_M))
    assert below(miss, tol(LAND_TOL_M)), miss


def test_landing_test_sees_a_moved_focal_plane():
    """Not vacuous: the focal plane moved 1 mm along the chief does not land within the tolerance of the stored one."""
    S = stored("d2a", "s2")
    X = copy.deepcopy(S.X)
    n = np.asarray(X["fpa"]["psi"], float)
    X["fpa"] = dict(Vpt=np.asarray(X["fpa"]["Vpt"], float) + 1e-3 * n, psi=n)
    m = session.engine()
    cdir = tancomp_(0, S.P["offset_deg"])
    txt = deck_text(fill(X, S.P))
    with tempfile.TemporaryDirectory() as td:
        path = os.path.join(td, "t.in")
        emit_src_(txt, path, seed_pos_(X, cdir), cdir)
        with session.quiet():
            m.load(path)
            m.stop(2, np.array([0.0, 0.0]))
            _, nr, _ = m.trace_rays(5)
            pos, _, _, _, _ = m.getRayInfo(int(nr))
    assert np.linalg.norm(pos[:, 0] - S.X["fpa"]["Vpt"]) > 10 * LAND_TOL_M
