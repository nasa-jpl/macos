"""D2a tests 1 (the reader), 2 (parameters against the stored P) and 10 (an unknown override).  No engine."""
import numpy as np
import pytest

from pymacos.design.errors import DesignError
from pymacos.design.oi.params import params
from test_d2a_common import OVER, RUNS, STAGES, close_rel, stored

X_FIELDS = {"R", "K", "asph", "zern", "yde", "ade", "z_m1", "spacings", "stopC", "fpa", "fpa_refit", "EPD_m", "WL_m",
            "sampling", "name", "eliminate"}
FO_FIELDS = {"EFL_m", "BFD_m", "petzval", "R", "stop_semi_m", "plate_um_per_amin"}


@pytest.mark.parametrize("run", RUNS)
@pytest.mark.parametrize("stage", STAGES)
def test_reader_fields_shapes_and_zern(run, stage):
    S = stored(run, stage)
    for part in (S.P, S.X, S.G, S.fo, S.map, S.gates, S.hist):
        assert isinstance(part, dict)
    want = X_FIELDS | ({"stop_fixed"} if stage != "s1" else set())
    assert set(S.X) == want, set(S.X) ^ want
    assert S.X.get("stop_fixed", 1.0) == 1.0
    assert set(S.fo) == FO_FIELDS and "EP" not in S.fo
    assert set(S.G) == {"stopC", "z_m1", "fpa", "EPD_m"}
    for k in ("stopC",):
        assert S.X[k].shape == (3,) and S.G[k].shape == (3,)
    assert S.X["fpa"]["Vpt"].shape == (3,) and S.X["fpa"]["psi"].shape == (3,)
    assert S.X["R"].shape == (3,) and S.X["asph"].shape == (3, 3) and S.fo["R"].shape == (3,)
    assert S.X["fpa_refit"].shape == (2,)
    assert isinstance(S.X["zern"], list) and len(S.X["zern"]) == 3
    if stage == "s5":                  # a 1x3 cell of structs {modes, coef, lMon}
        for z in S.X["zern"]:
            assert set(z) == {"modes", "coef", "lMon"} and z["modes"].shape == z["coef"].shape == (23,)
            assert np.all(S.X["asph"] == 0)
    else:                              # a 1x3 cell of []
        assert S.X["zern"] == [None, None, None]


@pytest.mark.parametrize("run", RUNS)
def test_params_equal_stored_P(run):
    """Every field but outdir (a scratch folder, reduced to its file name in the stored P).  An empty MATLAB value
    is None in both (the reader returns None for an empty array; params uses None for [])."""
    Pst = stored(run, "s1").P
    P = params(OVER[run])
    assert set(P) == set(Pst), set(P) ^ set(Pst)
    for k in Pst:
        if k == "outdir":
            continue
        a, b = P[k], Pst[k]
        if b is None:
            assert a is None, (k, a)
        elif isinstance(b, str):
            assert a == b, k
        else:
            a = np.asarray(a, float)
            b = np.asarray(b, float)
            assert a.shape == b.shape, (k, a.shape, b.shape)
            assert close_rel("params." + k, a, b, 1e-12), (k, a, b)


def test_derived_efl_is_product_after_overrides():
    P = params({"EPD_m": 0.3, "Fno": 2.0})
    assert P["EFL_m"] == 0.3 * 2.0 and params()["EFL_m"] == 0.075 * 4.0


def test_unknown_override_raises():
    with pytest.raises(DesignError) as e:
        params({"EPD_m": 0.1, "no_such_field": 3})
    assert e.value.identifier == "offset_imager_params:unknown"
    assert "no_such_field" in str(e.value)
    # a field of another imager is not a field of this template
    with pytest.raises(DesignError):
        params({"efl_sign": -1})


def test_package_does_not_import_the_study_package():
    """The package oi stands alone: no import of a study's package (`rear`) in any of its files."""
    import glob
    import os
    import re
    from where import SRC
    folder = os.path.join(SRC, "pymacos", "design", "oi")
    files = glob.glob(os.path.join(folder, "*.py"))
    assert len(files) >= 6
    for f in files:
        txt = open(f).read()
        assert not re.search(r"(?m)^\s*(from|import)\s+.*\brear\b", txt), f
