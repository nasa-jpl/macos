"""D2c test 1: the variable list of every stage of both stored runs (varspec_ from the stage's entry state gives the
names MATLAB stored in OUT.sK.hist.vars, in order).  Engine only for the entry states that need a trace (s2, s3 pose,
the Zernike seed)."""
import numpy as np
import pytest

from pymacos.design import session
from pymacos.design.oi.solve import varspec_
from test_d2c_common import RUNS, SOLVER_STAGE, STAGES, P_of, entry_state, has_one, one, stored

pytestmark = pytest.mark.needs_macos

COUNTS = {"s1": 15, "s2": 2, "s3": 16, "s4": 23, "s5": 83}


@pytest.fixture(scope="module", autouse=True)
def engine():
    return session.macos(256)


def entry_for_names(run, stage):
    """The entry state: one.Xe where it is stored, else built as the driver builds it."""
    if has_one(run, stage):
        return one(run, stage)["Xe"]
    return entry_state(run, stage)


@pytest.mark.parametrize("run", RUNS)
@pytest.mark.parametrize("stage", STAGES)
def test_variable_names_of_every_stage(run, stage):
    X = entry_for_names(run, stage)
    P = P_of(run)
    V = varspec_(SOLVER_STAGE[stage], X, P, None, P["lambda_m"])
    names = [v.name for v in V]
    stored_names = [str(n) for n in np.atleast_1d(stored(run, stage).hist["vars"])]
    assert names == stored_names
    assert len(names) == COUNTS[stage]


def test_variable_scales_follow_the_footprint():
    """The scales: asphere term i is 0.2*lam/h^(2i+2), the conic min(50, 0.2*lam*8*|R|^3/h^4), Zernike 0.2*lam."""
    X = one("d2c", "s4")["Xe"]
    P = P_of("d2c")
    h = np.array([0.11, 0.07, 0.05])
    V = {v.name: v for v in varspec_("S4", X, P, h, P["lambda_m"])}
    lam = P["lambda_m"]
    assert V["A2_3"].scale == pytest.approx(0.2 * lam / 0.07 ** 8, rel=1e-14)
    assert V["A1_1"].scale == pytest.approx(0.2 * lam / 0.11 ** 4, rel=1e-14)
    assert V["K3"].scale == pytest.approx(min(50.0, 0.2 * lam * 8 * abs(X["R"][2]) ** 3 / 0.05 ** 4), rel=1e-14)
    assert V["R1"].scale == 1e-2 and V["yde2"].scale == 1e-3 and V["ade3"].scale == 5e-2 and V["stop_y"].scale == 5e-3
    assert V["fpa_dz"].scale == 1e-3 and V["fpa_tilt"].scale == 1e-1
    X5 = one("d2c", "s5")["Xe"]
    V5 = {v.name: v for v in varspec_("S5", X5, P, h, lam)}
    assert V5["Z2_13"].scale == pytest.approx(0.2 * lam, rel=1e-15) and "A1_1" not in V5
    assert V5["Z1_1"].get(X5) == X5["zern"][0]["coef"][0]


def test_getters_and_setters_move_the_right_field():
    X = one("d2c", "s4")["Xe"]
    P = P_of("d2c")
    V = {v.name: v for v in varspec_("S4", X, P, np.array([0.1, 0.1, 0.1]), P["lambda_m"])}
    import copy
    Y = copy.deepcopy(X)
    V["A2_3"].set(Y, 7.5)
    V["stop_y"].set(Y, 0.123)
    V["fpa_tilt"].set(Y, 0.25)
    V["R2"].set(Y, 3.5)
    V["ade1"].set(Y, 0.5)
    assert Y["asph"][1, 2] == 7.5 and Y["stopC"][1] == 0.123 and Y["fpa_refit"][1] == 0.25 and Y["R"][1] == 3.5
    assert Y["ade"][0] == 0.5
    assert V["A2_3"].get(Y) == 7.5 and V["stop_y"].get(Y) == 0.123 and V["fpa_tilt"].get(Y) == 0.25
    assert np.array_equal(np.delete(Y["asph"].ravel(), 5), np.delete(X["asph"].ravel(), 5))
