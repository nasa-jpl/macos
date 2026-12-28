"""Step D5, slice 6: the engine calls `optimize` makes, in order (the lead's, after deliberate breaks survived).

Six breaks of `optimize.py` changed no stored result: the stop not set before the solve (the deck's own stop is
already in force), the single position target taken from another field (the table of per-field targets covers every
field), the beam rows left on after the solve (the next solve sets its own), the enclosing circle sized over fields
in x (the same radius by symmetry) and explicit fields without the bias (no stored run has both).  What the engine
is asked, and when, is looked at here where it is asked.  Not compared with MATLAB: read from TEL 1337 to 1392."""
import math

import numpy as np
import pytest

from d5_cases import ALL_CASES
from pymacos.design import session
from pymacos.design.telescope import freeform as ffmod
from pymacos.design.telescope import optimize as optmod

pytestmark = pytest.mark.needs_macos


def _record(monkeypatch, t, m):
    log = []
    real_build, real_stop, real_calib = t.build, t.stop_at_apstop_, m.calib
    real_beam, real_wt, real_table = m.calib_set_beam, m.calib_set_beam_wt, optmod._set_beam_pos_fov
    monkeypatch.setattr(t, "build", lambda *a, **k: (log.append(("build",)), real_build(*a, **k))[1])
    monkeypatch.setattr(t, "stop_at_apstop_", lambda: (log.append(("stop",)), real_stop())[1])
    monkeypatch.setattr(m, "calib", lambda: (log.append(("calib",)), real_calib())[1])

    def beam(kind, srf, target=None, on=True):
        log.append(("beam", kind, int(srf), None if target is None else np.array(target, dtype=float).reshape(-1), on))
        return real_beam(kind, srf, target, on)

    def table(mm, P):
        log.append(("table", None if P is None else np.array(P, dtype=float)))
        return real_table(mm, P)
    monkeypatch.setattr(m, "calib_set_beam", beam)
    monkeypatch.setattr(m, "calib_set_beam_wt", lambda wt, *a: (log.append(("wt", float(wt))), real_wt(wt, *a))[1])
    monkeypatch.setattr(optmod, "_set_beam_pos_fov", table)
    monkeypatch.setattr(ffmod, "_set_beam_pos_fov", table)     # freeform.py imports the helper by name
    return log


def test_calls_of_a_held_solve_in_order(monkeypatch):
    m = session.macos(256)
    t = ALL_CASES["tma_fp"]()
    t.build()
    f = np.array([[0.0, (math.pi / 180) * (2.4 / 60)]])
    T = t.image_points(np.vstack([[0.0, 0.0], f]))
    assert abs(T[1, 1] - T[1, 0]) > 1e-3                      # the two targets are apart: the test is not vacuous
    log = _record(monkeypatch, t, m)
    res = t.optimize(fields=f, dofs=[0, 0, 0, 0, 0, 0, 1, 1], elts=[2, 3], max_iters=3, beam_pos_fov=T, beam_wt=100)
    kinds = [x[0] for x in log]
    ic = kinds.index("calib")
    assert kinds.count("calib") == 1
    # before the solve: the build that writes the optimizer's block, the stop, the position row with FIELD ONE's
    # target at the detector (element 6 of the six, the pair being in), the table of both, the weight
    assert kinds[ic - 5:ic] == ["build", "stop", "beam", "table", "wt"]
    _, kind, srf, target, on = log[ic - 3]
    assert (kind, srf, on) == ("pos", 6, True) and np.array_equal(target, T[:, 0])
    assert np.array_equal(log[ic - 2][1], T) and log[ic - 1][1] == 100.0
    # after it: the row switched off, the table cleared, then the last build
    assert kinds[ic + 1:ic + 3] == ["beam", "table"]
    assert log[ic + 1][1:3] == ("pos", 6) and log[ic + 1][4] is False and log[ic + 2][1] is None
    assert kinds[-1] in ("build", "stop") and "build" in kinds[ic + 3:]
    assert res["image_held"] is True and res["beam_wt"] == 100.0


def test_calls_of_a_direction_solve_in_order(monkeypatch):
    m = session.macos(256)
    t = ALL_CASES["tma_fp"]()
    t.build()
    log = _record(monkeypatch, t, m)
    v = np.array([0.0, 3.0, -4.0])
    t.optimize(fields_arcmin=[1], elts=[3], dofs=[1, 1, 0, 0, 0, 0, 0, 0], max_iters=2, beam_dir=v, hold_image=False)
    kinds = [x[0] for x in log]
    ic = kinds.index("calib")
    assert kinds[ic - 4:ic] == ["build", "stop", "beam", "wt"]
    _, kind, srf, target, on = log[ic - 2]
    assert (kind, srf, on) == ("dir", 6, True) and np.allclose(target, v / 5.0, rtol=0, atol=1e-16)
    assert log[ic - 1][1] == 1.0                              # the weight when none is said and nothing is held
    assert log[ic + 1][:3] == ("beam", "dir", 6) and log[ic + 1][4] is False
    assert not any(k == "table" for k in kinds)


def test_enclosing_circle_is_sized_over_the_solves_fields(monkeypatch):
    session.macos(256)
    t = ALL_CASES["tma_fp"]()
    t.build()
    seen = []
    real = t.enclosing_radius_
    monkeypatch.setattr(t, "enclosing_radius_", lambda k, F=None: (seen.append((k, np.array(F, dtype=float))), real(k, F))[1])
    t.optimize(fields_arcmin=[3, 6], asph_elts=[1], asph_terms=[1, 2], max_iters=2)
    assert len(seen) == 1 and seen[0][0] == 1
    want = np.array([[0.0, 0.0], [0.0, (math.pi / 180) * (3 / 60)], [0.0, (math.pi / 180) * (6 / 60)]])
    assert np.array_equal(seen[0][1], want)                   # +y half-angles, the nominal field first
    assert t.spec["elt"][0]["ap"] is None                     # the circle was for the solve only


def test_explicit_fields_are_offsets_about_the_bias(monkeypatch):
    """TEL 1319 to 1326: `ay = by + F(:,2)`: the direction lines of the solve's deck hold sin(bias + offset)."""
    session.macos(256)
    t = ALL_CASES["tma_bias_only"]()
    t.build()
    by = t.spec["field_bias"]
    assert by != 0
    t.optimize(fields=[[2e-4, 3e-4]], max_iters=2, hold_image=False)
    lines = [x for x in open(t._last_opt_rx).read().split("\n") if "OptChfRayDir=" in x]
    assert len(lines) == 1
    got = [float(v) for v in lines[0].split("=")[1].split()]
    sx, sy = math.sin(2e-4), math.sin(by + 3e-4)
    assert got == [float("%.16E" % sx), float("%.16E" % sy), float("%.16E" % math.sqrt(max(0.0, 1 - sx * sx - sy * sy)))]


def test_calls_of_a_freeform_solve_in_order(monkeypatch):
    """Slice S7's `optimize_freeform` (TEL 1672 to 1708): the same order as `optimize`'s; the stop is set after the
    build that writes the optimizer's block and before the solve."""
    m = session.macos(256)
    t = ALL_CASES["tma_fp"]()
    t.build()
    f = np.array([[0.0, (math.pi / 180) * (2.4 / 60)]])
    T = t.image_points(np.vstack([[0.0, 0.0], f]))
    log = _record(monkeypatch, t, m)
    t.optimize_freeform([3], modes=[5, 6], fields=f, max_iters=2, beam_pos_fov=T, beam_wt=10)
    kinds = [x[0] for x in log]
    ic = kinds.index("calib")
    assert kinds.count("calib") == 1
    assert kinds[ic - 5:ic] == ["build", "stop", "beam", "table", "wt"]
    assert np.array_equal(log[ic - 3][3], T[:, 0]) and log[ic - 3][1:3] == ("pos", 6) and log[ic - 1][1] == 10.0
    assert kinds[ic + 1:ic + 3] == ["beam", "table"] and log[ic + 1][4] is False and log[ic + 2][1] is None
    assert "build" in kinds[ic + 3:]
