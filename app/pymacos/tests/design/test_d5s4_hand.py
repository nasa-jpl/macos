"""Step D5, slice 4: MATLAB's own tests of the class (tests/tDesignTelescope.m, ported), the refusals, and the
engine's state.  Tests marked `# not yet compared with MATLAB` are by hand: MATLAB has no stored answer for them."""
import math
import os
import subprocess
import sys

import numpy as np
import pytest

from d5_cases import ALL_CASES, tma_
from pymacos.design import session
from pymacos.design.errors import DesignError, DesignWarning
from pymacos.design.telescope import Telescope

pytestmark = pytest.mark.needs_macos

HERE = os.path.dirname(os.path.abspath(__file__))
from where import SRC  # noqa: E402
PYDIR = SRC
PFX = "macos:design:Telescope:"


def deg2rad(x):
    return (math.pi / 180) * np.asarray(x, dtype=float)


@pytest.fixture(scope="module")
def m():
    return session.macos(256)


def _std(W):
    v = W[np.isfinite(W) & (W != 0)]
    return float(np.std(v, ddof=1))               # MATLAB's std divides by n - 1


# ---- MATLAB's own tests ------------------------------------------------------------------------------------------
def test_trace_at_field_moves_field(m):
    """tDesignTelescope.m line 972, all of it."""
    t = tma_()
    t.build()
    nE = len(t.spec["elt"])
    t._trace_(nE)
    s0 = _std(m.opd())
    t.trace_at_field(deg2rad([0, 4.0 / 60]))                  # 4' off-axis
    s1 = _std(m.opd())
    assert s1 > 2 * s0, "off-axis field did not move (WFE unchanged)"
    t.trace_at_field([])                                      # restore nominal
    s2 = _std(m.opd())
    assert s2 == pytest.approx(s0, rel=1e-9, abs=0), "restore did not reproduce the nominal field"


def test_center_focal_plane_follows_bias(m):
    """tDesignTelescope.m line 1168, all of it."""
    t = tma_()
    t.add_focal_plane("FP")
    t.set_field_bias(10)
    t.build()
    d = t.center_focal_plane()
    yfp = float(t.spec["elt"][-1]["Vpt"][1])
    expect = 8.0 * math.sin(deg2rad(10 / 60))
    assert abs(yfp) == pytest.approx(expect, rel=0.1), "FP body not centered on the biased image"
    assert d == pytest.approx(abs(yfp), rel=1e-3)


def test_ray_bundle_smoke(m):
    """tDesignTelescope.m line 1208, all of it."""
    t = tma_()
    t.add_focal_plane("FP")
    t.build()
    B = t.ray_bundle()
    assert B["nelt"] == 4
    assert B["pos"][0].shape == (3, B["nray"], 4)
    assert B["ok"][0].shape == (B["nray"], 4)
    assert B["pup"].shape[0] == 2
    ok1 = B["ok"][0][:, 0]
    r = np.hypot(B["pup"][0, ok1], B["pup"][1, ok1])
    assert abs(r.max() - 1.0) <= 1e-9, "pupil coords must normalize to the entrance footprint"
    okm = ok1
    xs = B["pup"][0, :]
    xu = np.unique(np.round(xs[okm], 9))
    pitch = float(np.median(np.diff(xu)))
    assert pitch > 0, "pupil columns are degenerate"
    cnt = np.array([np.count_nonzero((np.abs(xs - v) < 0.25 * pitch) & okm) for v in xu])
    cols = xu[cnt >= 0.5 * cnt.max()]
    ic = int(np.argmin(np.abs(cols)))
    ysl = (np.abs(xs - cols[ic]) < 0.5 * pitch) & okm
    assert np.count_nonzero(ysl) > 3, "Y-slice mask is empty"
    fpz = B["pos"][0][:, ysl, -1]
    spread = fpz.max(axis=1) - fpz.min(axis=1)
    assert spread.max() < 1e-2, "y-slice does not converge at the focal plane"


# ---- by hand (7) -----------------------------------------------------------------------------------------------
def test_trace_at_field_wrong_size():                         # not yet compared with MATLAB
    t = ALL_CASES["tma_fp"]()
    with pytest.raises(DesignError) as ei:
        t.trace_at_field([1, 2, 3])
    assert ei.value.identifier == PFX + "trace_at_field:fxy"
    assert "trace_field" not in t.spec


def test_field_arguments_wrong_size():                        # not yet compared with MATLAB
    t = ALL_CASES["tma_fp"]()
    for bad in ([[1, 2, 3]], [1, 2, 3], np.zeros((2, 3))):
        with pytest.raises(DesignError) as ei:
            t.ray_bundle(fields=bad)
        assert ei.value.identifier == "MATLAB:validation:IncompatibleSize"
        with pytest.raises(DesignError) as ei:
            t.image_points(bad)
        assert ei.value.identifier == "MATLAB:validation:IncompatibleSize"


def test_trace_at_field_none_and_empty_are_the_same(m):       # not yet compared with MATLAB
    t = ALL_CASES["tma_fp"]()
    t.build()
    fxy = [2e-4, -3e-4]
    t.trace_at_field(fxy)
    assert np.array_equal(t.spec["trace_field"], np.array([2e-4, -3e-4]))
    t.trace_at_field(None)
    assert "trace_field" not in t.spec
    n0, _ = t._trace_(4)
    pos0 = t._ray_info_(n0)[0]
    t.trace_at_field(fxy)
    t.trace_at_field([])
    assert "trace_field" not in t.spec
    n1, _ = t._trace_(4)
    assert np.array_equal(t._ray_info_(n1)[0], pos0)


def test_exit_chief_is_ray_one_at_the_element(m):             # not yet compared with MATLAB
    t = ALL_CASES["tma_fp"]()
    t.build()
    fxy = [2e-4, -3e-4]
    p, d = t.exit_chief_(4, fxy)
    t.trace_at_field(fxy)
    n, _ = t._trace_(4)
    pos, dr, _o, _a, _b = t._ray_info_(n)
    assert np.array_equal(p, pos[:, 0])
    assert p.shape == (3,) and d.shape == (3,)
    u = dr[:, 0] / np.linalg.norm(dr[:, 0])
    assert np.allclose(d, u, rtol=0, atol=1e-15)
    assert abs(float(np.sum(d * d)) - 1.0) < 1e-15
    p0, d0 = t.exit_chief_(4, [0, 0])                         # the nominal field
    t.trace_at_field([0, 0])
    n, _ = t._trace_(4)
    pos0, dr0, _o, _a, _b = t._ray_info_(n)
    assert np.array_equal(p0, pos0[:, 0]) and not np.array_equal(p0, p)
    assert np.allclose(d0, dr0[:, 0] / np.linalg.norm(dr0[:, 0]), rtol=0, atol=1e-15)
    p2, d2 = t.exit_chief_(2, fxy)                            # another element: another point
    n, _ = t._trace_(2)
    assert np.array_equal(p2, t._ray_info_(n)[0][:, 0])
    assert abs(p2[2] - p[2]) > 1.0


def test_build_check_true_loads_then_warns(m):                # not yet compared with MATLAB (S8 compares it)
    """Since slice S8 `check=True` runs check_clipping after the load and warns for a body in a beam; the deck is
    loaded and `rx_path` is set (MATLAB sets it after the check)."""
    a = ALL_CASES["cass"]()
    a.build()
    n_before = m.num_elt()
    t = ALL_CASES["tma_fold"]()                               # a deck with another number of elements
    with pytest.warns(DesignWarning) as w:
        path = t.build(check=True)
    ids = [x.message.identifier for x in w if isinstance(x.message, DesignWarning)]
    assert ids == [PFX + "clipping"]
    assert "M2" in str(w[-1].message) or "M1" in str(w[-1].message)
    assert m.num_elt() == len(t.spec["elt"]) != n_before      # the load happened before the check
    assert t.spec["rx_path"] == path


def test_build_refused_deck_raises_the_bindings_error(m):     # not yet compared with MATLAB
    t = ALL_CASES["tma_fp"]()
    t.resolve_nmirror_()
    t._spec["elt"][0]["kind"] = "Bogus"
    with pytest.raises(Exception) as ei:                      # the binding's own refusal, as MATLAB's load_rx
        t.build()
    assert not isinstance(ei.value, DesignError)
    assert "unable to load" in str(ei.value)
    assert "rx_path" not in t.spec
    ok = ALL_CASES["tma_fp"]()
    ok.build("", init=False)                                  # the engine takes the next deck
    assert m.num_elt() == 4


def test_unwritable_path_is_refused_before_the_engine():     # not yet compared with MATLAB
    t = ALL_CASES["tma_fp"]()
    with pytest.raises(DesignError) as ei:
        t.build(os.path.join(HERE, "no_such_folder", "x.in"))
    assert ei.value.identifier == PFX + "write"


def test_build_puts_the_engine_at_the_telescopes_size(m):     # the sizes' effect measured by the lead, 2026-12-26
    """MATLAB's build calls macos.init(model_size).  The drawn fans say which size the engine is at: 65 rays at
    128, 101 at 256.  A build without `init` leaves the size alone."""
    t = ALL_CASES["tma_fp"]()
    assert t.spec["model_size"] == 128
    t.build()
    assert session.size() == 128 and m.model_size() == 128 and m.num_elt() == 4
    with session.quiet():
        assert m.draw_rays("YZ", 0, 4)["nray"] == 65
    big = ALL_CASES["mersenne"]()
    assert big.spec["model_size"] == 256
    big.build()
    assert session.size() == 256 and m.model_size() == 256
    with session.quiet():
        assert m.draw_rays("YZ", 0, 3)["nray"] == 101
    t.build("", init=False)                                   # no init: the size stays
    assert session.size() == 256 and m.num_elt() == 4
    with session.quiet():
        assert m.draw_rays("YZ", 0, 4)["nray"] == 101
    assert session.macos(128) is m and session.size() == 256  # a smaller size asked: the engine as it is


def test_has_rx_(m):
    t = ALL_CASES["tma_fp"]()
    t.build()
    assert t.has_rx_() is True


def _child(code):
    r = subprocess.run([sys.executable, "-I", "-B", "-c", code, PYDIR, HERE], capture_output=True, text=True,
                       timeout=60)
    return r


def test_no_engine_in_a_new_process():                        # not yet compared with MATLAB
    """`session.restart()` and `build(init=False)` before the engine was ever started raise RuntimeError; the
    suite's own process has it started already, so a child process shows it."""
    code = (
        "import sys\n"
        "sys.path[:0] = [sys.argv[1], sys.argv[2]]\n"
        "from pymacos.design import session\n"
        "from d5_cases import ALL_CASES\n"
        "assert session.size() is None\n"
        "try:\n"
        "    session.restart()\n"
        "except RuntimeError:\n"
        "    print('restart:RuntimeError')\n"
        "t = ALL_CASES['tma_fp']()\n"
        "print('has_rx_:', t.has_rx_())\n"
        "try:\n"
        "    t.build('', init=False)\n"
        "except RuntimeError:\n"
        "    print('build:RuntimeError')\n"
        "print('size:', session.size())\n")
    r = _child(code)
    assert r.returncode == 0, r.stderr
    out = r.stdout.split("\n")
    assert "restart:RuntimeError" in out and "build:RuntimeError" in out
    assert "has_rx_: False" in out and "size: None" in out


# ---- the engine's state (8) ------------------------------------------------------------------------------------
@pytest.mark.parametrize("init", [True, False])
def test_a_load_replaces_the_stop(m, init):                   # not yet compared with MATLAB
    """A stop set before `build` is gone after it, with `init` true or false: the new deck's own object-space stop
    replaces it, and `stop()` then raises.  No difference between the two was found: the binding's `init` at the
    session's own size leaves the loaded deck, the stop and the modes as they were (see the report)."""
    t = ALL_CASES["tma_fp"]()
    t.build()
    with session.quiet():
        m.stop(2, [0.0, 0.0])
    srf, off = m.stop()
    assert srf == 2                                           # the stop was set (the test is not vacuous)
    t.build("", init=init)
    with pytest.raises(Exception):
        m.stop()


def test_restart_keeps_or_sets_the_session_size(m):
    session.macos(256)
    session.restart()
    assert session.size() == 256 and m.model_size() == 256 and m is session.engine()
    session.restart(128)
    assert session.size() == 128 and m.model_size() == 128
    assert session.macos(256) is m and session.size() == 256   # a larger size asked: re-initialized at it
    t = ALL_CASES["tma_fp"]()
    t.build()                                                 # a load and a trace after it
    n, _ = t._trace_(4)
    assert n > 0


# ---- the number of loads (the lead's, after the review: a dropped load changes no ray, so nothing else sees it)
def _count_builds(t, call):
    n = {"k": 0}
    real = t.build

    def counted(*a, **k):
        n["k"] += 1
        return real(*a, **k)
    t.build = counted
    try:
        call()
    finally:
        del t.build
    return n["k"]


@pytest.mark.needs_macos
def test_number_of_builds_is_matlabs(m):                      # counted by reading TEL; not compared with MATLAB
    """center_focal_plane and ray_bundle load once (ensure_loaded_; the second load of the library before the fix of
    2026-12-27 is gone, and so are the two former counts of 2); trace_at_field builds once; image_points once a field and once to restore; ray_bundle once more for each field that is not
    the nominal one, and once to restore after it."""
    t = ALL_CASES["tma_fp"]()
    t.build()
    assert _count_builds(t, lambda: t.ray_bundle()) == 1
    assert _count_builds(t, lambda: t.ray_bundle(fields=[[0, 0], [2e-4, 0]])) == 3
    assert _count_builds(t, lambda: t.center_focal_plane()) == 1
    assert _count_builds(t, lambda: t.trace_at_field([1e-4, 0])) == 1
    assert _count_builds(t, lambda: t.trace_at_field(None)) == 1
    assert _count_builds(t, lambda: t.image_points([[0, 0], [1e-4, 0]])) == 3


@pytest.mark.needs_macos
@pytest.mark.parametrize("name", ["tma_fp", "cass_bias"])
def test_image_points_puts_a_set_field_back(m, name):
    """The lead's, after a deliberate break survived (a saved `trace_field` not put back, TEL 3215 to 3217).
    The telescope is first left at a field by `trace_at_field(fxy)`; `image_points(F)` must return MATLAB's
    stored points and hand the design back AT THAT FIELD: the same `trace_field`, and a trace of the loaded deck
    gives the rays MATLAB stored after its own `trace_at_field(fxy)`.  The stored numbers are MATLAB's; MATLAB
    was not run in this order of calls."""
    from d5_cases import load_ref_trace, near
    R = getattr(load_ref_trace(), name)
    fxy = np.asarray(R.fxy, dtype=float)
    t = ALL_CASES[name]()
    t.build()
    t.trace_at_field(fxy)
    held = np.array(t.spec["trace_field"], dtype=float)
    T = t.image_points(np.asarray(R.F, dtype=float))
    near(T, np.asarray(R.ip.T, dtype=float), name + ".ip.T(from a set field)")
    assert np.array_equal(t.spec["trace_field"], held)
    assert np.array_equal(held, np.asarray(R.taf.spec.trace_field, dtype=float))
    n, _ = t._trace_(len(t.spec["elt"]))
    pos, dr, opl, _a, _b = t._ray_info_(n)
    near(pos, np.asarray(R.taf.ray.pos, dtype=float), name + ".taf.ray.pos(after image_points)")
    near(dr, np.asarray(R.taf.ray.dir, dtype=float), name + ".taf.ray.dir(after image_points)")
    t.trace_at_field(None)
    assert "trace_field" not in t.spec


# ---- the lead's, after two more deliberate breaks survived ------------------------------------------------------
@pytest.mark.needs_macos
def test_trace_at_field_refuses_one_number_and_four(m):       # not yet compared with MATLAB
    t = ALL_CASES["tma_fp"]()
    t.build()
    for bad in ([1e-4], [1e-4, 0, 0, 0], [[1e-4, 0], [0, 1e-4]]):
        with pytest.raises(DesignError) as ei:
            t.trace_at_field(bad)
        assert ei.value.identifier == PFX + "trace_at_field:fxy"
        assert "trace_field" not in t.spec


@pytest.mark.needs_macos
def test_ray_bundle_pupil_centre_is_of_the_valid_rays(m):     # not yet compared with MATLAB
    """TEL 2003 to 2006: the pupil coordinates are centred on the mean of the rays that are valid at element 1
    and normalized by THEIR largest radius.  No stored case loses rays unevenly at element 1, so the engine's
    answer is changed here on its way to the method: the rays with x > 0.2 m are marked blocked."""
    t = ALL_CASES["tma_fp"]()
    t.build()
    real = t._ray_info_

    def blocked(n):
        pos, dr, opl, okt, okp = real(n)
        return pos, dr, opl, okt, okp & (pos[0] <= 0.2)
    t._ray_info_ = blocked
    try:
        B = t.ray_bundle()
    finally:
        del t._ray_info_
    pos = B["pos"][0][:, :, 0]
    ok = B["ok"][0][:, 0]
    assert 0 < ok.sum() < ok.size
    c = np.array([pos[0, ok].sum() / ok.sum(), pos[1, ok].sum() / ok.sum()])
    q = pos[0:2, :] - c[:, None]
    want = q / np.max(np.hypot(q[0, ok], q[1, ok]))
    assert c[0] < -0.01                                       # the centre moved: the test is not vacuous
    assert np.allclose(B["pup"], want, rtol=0, atol=1e-14)
