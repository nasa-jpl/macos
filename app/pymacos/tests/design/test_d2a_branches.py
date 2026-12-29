"""D2a: branches the stored runs do not reach (review fixes).  Where no MATLAB answer is stored the docstring says so;
the expected values come from the MATLAB text."""
import copy

import numpy as np
import pytest

from pymacos.design import session
from pymacos.design.errors import DesignError
from pymacos.design.oi import firstorder as fo_mod
from pymacos.design.oi.firstorder import (efl_err_, fex_cross_, oi_close, oi_paraxial, secant_, seed_pos_, standoff_,
                                    stop_for_exit_, stop_semi_, tancomp_)
from pymacos.design.oi.geometry import mround, oi_fieldset, oi_standoff
from test_d2a_common import RUNS, below, close_rel, driver_state, maxabs, passes, stored, tol


# ---- oi_fieldset --------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("run", RUNS)
@pytest.mark.parametrize("stage", ("s1", "s3"))
def test_fieldset_equals_stored_map_fields(run, stage):
    S = stored(run, stage)
    off = 0.0 if stage == "s1" else S.P["offset_deg"]
    F = oi_fieldset(S.P, off, int(S.P["map_n"]))
    assert F.shape == S.map["fields"].shape
    assert passes(maxabs("fieldset.fields", F, S.map["fields"], bound=1e-12), 1e-12)


def test_fieldset_n1_and_strip():
    P = stored("d2a", "s1").P                                    # box [10 10], offset 12
    assert np.array_equal(oi_fieldset(P, 12.0, 1), [[0.0, 12.0]])
    F = oi_fieldset(P, 12.0, (3, 1))                             # nx = 3 across XAN, ny = 1: yg = offset
    assert np.array_equal(F, [[-5.0, 12.0], [0.0, 12.0], [5.0, 12.0]])


# ---- small helpers ------------------------------------------------------------------------------------------------
def test_standoff_values():
    assert oi_standoff(1.0) == 1.5 and oi_standoff(0.2) == 0.75
    with pytest.raises(DesignError):
        oi_standoff(0.0)
    assert standoff_({"z_m1": 1.0}) == 0.75 and standoff_({"EPD_m": 2.0}) == 3.0


def test_mround_halves_away_and_nan():
    assert mround(2.5) == 3 and mround(-2.5) == -3 and mround(0.4) == 0
    assert np.isnan(mround(float("nan")))


def test_seed_pos_with_empty_stopC():
    """MATLAB seed_pos_: an empty stopC is [0 0 z_stop]; z_stop = 1 - 0.1 = 0.9, cdir = +z: q = [0 0 1],
    p = q - 0.75 cdir (EPD_m 0.2 gives the legacy 0.75 m)."""
    X = {"z_m1": 1.0, "spacings": np.array([-0.1, 0.0, 1.1]), "stopC": None, "EPD_m": 0.2}
    p = seed_pos_(X, np.array([0.0, 0.0, 1.0]))
    assert np.allclose(p, [0.0, 0.0, 0.25], atol=1e-15)


def test_fex_cross_parallel_and_crossing():
    """oi_close.m lines 305 to 312: parallel lines (sin^2 of the angle below 1e-14; until 2026-12-28 the test was 1 - b^2 < 1e-14) return p1; two crossing lines return the
    crossing."""
    p1 = np.array([0.0, 0.0, 0.0])
    d = np.array([0.0, 0.0, 2.0])
    assert np.array_equal(fex_cross_(p1, d, np.array([1.0, 0.0, 0.0]), d), p1)
    x = fex_cross_(np.array([0.0, 0.0, 0.0]), np.array([0.0, 0.0, 1.0]),
                   np.array([1.0, 0.0, 0.0]), np.array([-1.0, 0.0, 1.0]))
    assert np.allclose(x, [0.0, 0.0, 1.0], atol=1e-15)


def test_paraxial_with_requested_bfd():
    """oi_paraxial.m lines 40 to 45 (the three-unknown seed solve).  NO MATLAB ANSWER is stored for this branch:
    the check is that the returned radii give the requested EFL and BFD (1e-9 m) and Petzval 0 when fed back."""
    S = stored("d2a", "s1")
    sp = S.X["spacings"]
    t = [sp[0] + sp[1], sp[2]]
    req = {"EFL_m": 0.5, "BFD_m": S.fo["BFD_m"]}
    o = oi_paraxial(15.0, t, req)
    back = oi_paraxial(o["R"], t)
    assert abs(back["EFL_m"] - 0.5) < 1e-9
    assert below(maxabs("paraxial_bfd.BFD_m", back["BFD_m"], S.fo["BFD_m"], bound=1e-9), 1e-9)
    assert abs(back["petzval"]) < 1e-9


def test_newton_singular_matrix_goes_on_with_nan():
    """A singular Jacobian (the residual's slope is 0, and it is non-finite once x is): MATLAB's backslash warns and gives Inf or
    NaN, and so does `mlsolve.solve` (a DesignWarning, no exception); the loop goes on and returns non-finite x without an error
    (the norm of a vector holding a NaN is NaN, and NaN > 1e-9 is false)."""
    x = fo_mod.newton_(lambda c: np.array([1.0, 1.0]) + 0.0 * c[0], np.array([1.0, 1.0]))
    assert not np.all(np.isfinite(x))


def test_efl_error_identifier():
    with pytest.raises(DesignError) as e:
        secant_(lambda c: 1.0, 2.0)
    assert e.value.identifier == "oi_close:efl"
    S = stored("d2a", "s4")
    X, off = driver_state(S, "s4")
    mp = pytest.MonkeyPatch()
    try:
        mp.setattr(fo_mod, "efl_err_", lambda *a: 1.0)
        with pytest.raises(DesignError) as e:
            oi_close(X, S.P, offset_deg=off)
    finally:
        mp.undo()
    assert e.value.identifier == "oi_close:efl"


# ---- stop_semi_ with no ray but the chief; stop_for_exit_ with a NaN error ---------------------------------------
class _NoRayEngine:
    """Stand-in engine: loads 5 elements, traces 3 rays, none of which passes."""
    def load(self, path):
        return 5

    def num_elt(self):
        return 5

    def stop(self, k, off):
        pass

    def trace_rays(self, k):
        return 0.0, 3, 1

    def getRayInfo(self, n):
        return (np.zeros((3, n)), np.zeros((3, n)), np.zeros(n), np.ones(n, bool), np.zeros(n, bool))


def test_stop_semi_with_no_ray_left_returns_none(monkeypatch):
    S = stored("d2a", "s1")
    monkeypatch.setattr(session, "engine", lambda: _NoRayEngine())
    assert stop_semi_(S.X, S.P) is None


def test_stop_for_exit_with_nan_error_returns_the_seed(monkeypatch):
    """MATLAB (oi_close.m lines 205 to 221) with f = NaN: no `abs(f1) < 1e-5` return, no `abs(f1-f0) < eps` break,
    y2 = y1 - NaN... = NaN each pass for the 12 passes; the final test is `~(abs(f1) <= 1e-2)` (library of
    2026-12-27), true for NaN, so the seed IS returned.  (Before the fix the test was `abs(f1) > 1e-2`, false for NaN,
    and the last y, NaN, came back: this test held that fault and now holds the fix.)"""
    S = stored("d2c", "s2")
    monkeypatch.setattr(fo_mod, "exit_ang_", lambda *a: float("nan"))
    y = stop_for_exit_(S.X, S.P, tancomp_(0, 12.0), S.fo, 0.9)
    assert not np.isnan(y)
    assert y == S.X["stopC"][1]


# ---- oi_close options (engine) ------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def engine():
    return session.macos(256)


@pytest.mark.needs_macos
def test_no_eliminate_is_R3(engine):
    S = stored("d2a", "s4")
    X, off = driver_state(S, "s4")
    X2 = copy.deepcopy(X)
    del X2["eliminate"]
    a, Ga, fa = oi_close(X, S.P, offset_deg=off)
    b, Gb, fb = oi_close(X2, S.P, offset_deg=off)
    assert np.array_equal(a["R"], b["R"]) and np.array_equal(a["fpa"]["Vpt"], b["fpa"]["Vpt"])
    assert close_rel("no_eliminate.R3", a["R"][2], S.X["R"][2], tol(1e-9))


@pytest.mark.needs_macos
def test_repose_options_keep_the_given_stop_and_fpa(engine):
    """s1 of d2a (on-axis design: stopC axial, FP posed for offset 0) closed at the offset 12: by default the stop
    and the FP move; with repose_stop=False the stop is kept, with repose_fpa=False the FP is kept."""
    S = stored("d2a", "s1")
    X, _ = driver_state(S, "s1")
    off = S.P["offset_deg"]
    d, _, _ = oi_close(X, S.P, offset_deg=off)
    assert np.max(np.abs(d["stopC"] - X["stopC"])) > 1e-6
    assert np.max(np.abs(d["fpa"]["Vpt"] - X["fpa"]["Vpt"])) > 1e-3
    k, _, _ = oi_close(X, S.P, offset_deg=off, repose_stop=False)
    assert np.array_equal(k["stopC"], X["stopC"])
    f, _, _ = oi_close(X, S.P, offset_deg=off, repose_fpa=False)
    assert np.array_equal(f["fpa"]["Vpt"], X["fpa"]["Vpt"]) and np.array_equal(f["fpa"]["psi"], X["fpa"]["psi"])
