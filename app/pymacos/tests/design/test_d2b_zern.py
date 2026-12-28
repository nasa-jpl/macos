"""D2b test 8 (the Zernike seed of stage 5 from the stored stage 4) and its deliberate break.  Engine at model
size 256."""
import numpy as np
import pytest

from pymacos.design import session
from pymacos.design.oi.zern import oi_zern_seed
from d5_cases import measure
from test_d2b_common import RUNS, passes, ref, stored, tol

pytestmark = pytest.mark.needs_macos


@pytest.fixture(scope="module", autouse=True)
def engine():
    return session.macos(256)


def zern_diffs(X, R, record=True):
    """Per mirror: modes equal (as a flag), lMon relative, coef relative to the largest stored coefficient of that
    mirror; asph all zero.  Returns a list of (mirror, what, difference, tolerance).  `record` False for the deliberate
    break."""
    out = []
    for m in range(3):
        z, r = X["zern"][m], R["zern"][m]
        out.append((m, "modes", 0.0 if np.array_equal(z["modes"], np.asarray(r["modes"], float)) else np.inf, 0.0))
        if record:
            measure("zern_seed.mirror%d.lMon" % m, z["lMon"], r["lMon"], "other", tol(1e-9))
        out.append((m, "lMon", abs(z["lMon"] - r["lMon"]) / abs(r["lMon"]), tol(1e-9)))
        c = np.asarray(r["coef"], float)
        if record:
            measure("zern_seed.mirror%d.coef" % m, z["coef"], c, "other", tol(1e-9))
        dc = float("inf") if np.shape(z["coef"]) != np.shape(c) else float(np.max(np.abs(z["coef"] - c))) / float(np.max(np.abs(c)))
        out.append((m, "coef", dc, tol(1e-9)))
    out.append((-1, "asph", float(np.max(np.abs(X["asph"]))), 0.0))
    return out


@pytest.mark.parametrize("run", RUNS)
def test_zern_seed_default_modes(run):
    S = stored(run, "s4")
    X = oi_zern_seed(S.X, S.P)
    bad = [d for d in zern_diffs(X, ref()[run]["zseed"]) if not passes(d[2], d[3])]
    assert not bad, bad
    assert np.any(np.asarray(ref()[run]["zseed"]["zern"][0]["coef"]) != 0)     # the seed has something to fit


@pytest.mark.parametrize("run", RUNS)
def test_zern_seed_given_modes(run):
    S = stored(run, "s4")
    X = oi_zern_seed(S.X, S.P, modes=[4, 13, 25])
    bad = [d for d in zern_diffs(X, ref()[run]["zseed_modes"]) if not passes(d[2], d[3])]
    assert not bad, bad
    assert not np.array_equal(X["zern"][0]["modes"], np.asarray(S.P["zern_modes"], float))


@pytest.mark.parametrize("run", RUNS)
def test_zern_seed_input_is_not_changed(run):
    S = stored(run, "s4")
    before = np.array(S.X["asph"], float).copy()
    oi_zern_seed(S.X, S.P)
    assert np.array_equal(np.array(S.X["asph"], float), before)


@pytest.mark.parametrize("run", RUNS)
def test_zern_test_catches_a_lost_sign_change(run):
    """Test 11: the seed without MATLAB's `-c(2+i)` (the sign of the coefficients of modes 13, 25, 41 kept) fails."""
    S = stored(run, "s4")
    from pymacos.design.oi import zern as mod
    src = open(mod.__file__).read()
    old = "coef[modes == ksym[i]] = -c[2 + i]"
    assert src.count(old) == 1
    ns = {"__name__": "pymacos.design.oi._scratch_zern", "__package__": "pymacos.design.oi", "__file__": mod.__file__}
    exec(compile(src.replace(old, "coef[modes == ksym[i]] = c[2 + i]"), "scratch_zern.py", "exec"), ns)
    X = ns["oi_zern_seed"](S.X, S.P)
    bad = [d for d in zern_diffs(X, ref()[run]["zseed"], record=False) if not d[2] <= d[3]]
    assert any(d[1] == "coef" for d in bad), bad


def test_zern_seed_of_a_design_without_aspheres():
    """oi_zern_seed.m line 40, false branch: no asphere gives all-zero coefficients (the sphere-plus-Zernike start);
    lMon is still frozen from the footprint (as with aspheres: the footprint does not depend on them... checked by
    the same X with its aspheres zeroed, which closes to the same design only up to the surface, so only the
    structure is asserted), the modes are P.zern_modes and asph is zero.  Engine, d2c s4."""
    S = stored("d2c", "s4")
    X0 = dict(S.X)
    X0["asph"] = np.zeros((3, 3))
    X = oi_zern_seed(X0, S.P)
    for m in range(3):
        z = X["zern"][m]
        assert np.array_equal(z["modes"], np.asarray(S.P["zern_modes"], float))
        assert np.all(z["coef"] == 0) and z["coef"].shape == z["modes"].shape
        assert z["lMon"] > 0
    assert np.all(X["asph"] == 0)
