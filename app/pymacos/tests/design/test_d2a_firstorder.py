"""D2a tests 4 (oi_paraxial against the stored first order) and 5 (oi_seed, and the MATLAB test tOiSeedBranch
ported whole).  The third test of tOiSeedBranch calls oi_close at offset 0 and so uses the engine."""
import numpy as np
import pytest

from pymacos.design import session
from pymacos.design.oi.firstorder import oi_close, oi_paraxial, oi_seed
from pymacos.design.oi.params import params
from test_d2a_common import OVER, RUNS, STAGES, stored


@pytest.mark.parametrize("run", RUNS)
@pytest.mark.parametrize("stage", STAGES)
def test_paraxial_equals_stored_fo(run, stage):
    """At the stored X.R and spacings.  Relative 1e-12 for every value; where the stored value is exactly 0 (the
    Petzval sum of a Petzval-flat stage), absolute 1e-12 per metre."""
    S = stored(run, stage)
    sp = S.X["spacings"]
    o = oi_paraxial(S.X["R"], [sp[0] + sp[1], sp[2]])
    for k in ("EFL_m", "BFD_m"):
        assert abs(o[k] - S.fo[k]) <= 1e-12 * abs(S.fo[k]), (k, o[k], S.fo[k])
    assert np.all(np.abs(o["R"] - S.fo["R"]) <= 1e-12 * np.abs(S.fo["R"]))
    pz = S.fo["petzval"]
    assert abs(o["petzval"] - pz) <= (1e-12 * abs(pz) if pz != 0 else 1e-12)


def test_paraxial_is_not_vacuous():
    """A changed radius changes the first-order values beyond the tolerance."""
    S = stored("d2a", "s1")
    sp = S.X["spacings"]
    R = S.X["R"].copy()
    R[0] *= 1 + 1e-6
    o = oi_paraxial(R, [sp[0] + sp[1], sp[2]])
    assert abs(o["EFL_m"] - S.fo["EFL_m"]) > 1e-12 * abs(S.fo["EFL_m"])


@pytest.mark.parametrize("run", RUNS)
def test_seed_meets_efl_and_petzval(run):
    P = params(OVER[run])
    X = oi_seed(P)
    sp = P["spacings_m"]
    o = oi_paraxial(X["R"], [sp[0] + sp[1], sp[2]])
    assert abs(o["EFL_m"] - P["EFL_m"]) < 1e-9
    assert abs(o["petzval"]) < 1e-9
    assert X["R"][0] == P["seed_R1_m"] and np.all(X["K"] == 0) and np.all(X["asph"] == 0)
    assert X["stopC"][2] == P["z_m1_m"] + sp[0] and X["name"] == P["name"]


# ---- tOiSeedBranch.m ported whole (fixture lines 38 to 40; tests lines 45 to 79) -----------------------------------
# the dyson5 screened row: f 126 mm, D 70 mm, t1 140, y2 0.3 (telescope_seed: R [400 63.65 75.69] mm, t2 37.93 mm)
SB_OVER = dict(EPD_m=0.070, Fno=1.8, box_deg=[24.56, 0.3], offset_deg=0, z_m1_m=0.2,
               spacings_m=[-0.140, 0, 0.0379331], seed_R1_m=-0.400, model=256, sampling=21)
SB_R = [-0.400, -0.0636535, -0.0756905]


def test_seedbranch_record_path_lands_on_the_concave_root():
    P = params(SB_OVER)                               # seed_R_m empty: the record path
    X = oi_seed(P)
    assert X["R"][1] > 0, "record path seeded R2 = %.4f m (convex): the defect this test documents is gone" % X["R"][1]


def test_seedbranch_seed_R_m_seeds_the_convex_branch():
    o = dict(SB_OVER, seed_R_m=SB_R)
    P = params(o)
    X = oi_seed(P)
    assert X["R"][1] < 0, "seed_R_m did not seed a convex M2"
    assert np.all(np.abs(X["R"] - np.array(SB_R)) <= 2e-4), "seeded radii left the screened design"
    fo = oi_paraxial(X["R"], [P["spacings_m"][0], P["spacings_m"][2]])
    assert abs(fo["EFL_m"] - 0.126) <= 1e-9
    assert abs(fo["petzval"] - 0) <= 1e-9


@pytest.mark.needs_macos
def test_seedbranch_branch_held_through_resolves():
    session.macos(256)
    Pf = params(dict(SB_OVER, seed_R_m=SB_R))         # the fix
    Pr = params(SB_OVER)                              # the record path
    X0 = oi_seed(Pf)
    X0["eliminate"] = "R2R3"
    nconcave_rec = 0
    for s in (0.90, 0.95, 1.00, 1.05, 1.10):
        X = dict(X0)
        X["R"] = X0["R"].copy()
        X["R"][0] = s * X0["R"][0]                    # an iterate moves R1
        Xf, _, _ = oi_close(X, Pf, offset_deg=0)
        assert Xf["R"][1] < 0, "fix: R1 x %.2f re-solved to a concave M2 (%.4f m)" % (s, Xf["R"][1])
        Xr, _, _ = oi_close(X, Pr, offset_deg=0)
        nconcave_rec += int(Xr["R"][1] > 0)
    # must-fail leg: the record path's re-solve does NOT hold it
    assert nconcave_rec > 0, "record path held the convex branch at every R1 -- the leg has no teeth"
