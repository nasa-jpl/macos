"""D2b tests 5 (the map numbers), 6 (clearances, disk and hull), 7 (gates) and the deliberate break of test 6:
oi_map, oi_clear and oi_gates against the numbers MATLAB stored.  They use the engine at model size 256."""
import copy
import os

import numpy as np
import pytest

from pymacos.design import session
from pymacos.design.oi import clear as clear_mod
from pymacos.design.oi.clear import oi_clear
from pymacos.design.oi.gates import oi_gates
from test_d2b_common import PERFIELD_TOL, RUNS, STAGES, abs_diff, cases, map_call, offset_of, parts, rel_diff, stored

pytestmark = pytest.mark.needs_macos


@pytest.fixture(scope="module", autouse=True)
def engine():
    return session.macos(256)


@pytest.mark.parametrize("run,stage", cases("t25"))
def test_map_numbers(run, stage):
    """Test 5: oi_map from the stored X and G against OUT.sK.map (the call is shared with test 2).  W and the four
    statistics are per-field-anchor numbers: tolerance PERFIELD_TOL = 2e-7 relative (see test_d2b_common: MATLAB's own
    per-field number moves by 1.0e-8 and 1.7e-8 at d2c s1 and s2 for ONE unit in the last place of the anchor's dot
    product; observed 3.1e-8 and 6.1e-8)."""
    S = stored(run, stage)
    mp = map_call(run, stage)
    st = S.map
    for k in ("W", "XG", "YG"):
        assert mp[k].shape == np.asarray(st[k]).shape, k
    assert rel_diff(mp["W"], st["W"]) <= PERFIELD_TOL, rel_diff(mp["W"], st["W"])
    assert abs_diff(mp["XG"], st["XG"]) <= 1e-12 * np.max(np.abs(st["XG"]))
    assert abs_diff(mp["YG"], st["YG"]) <= 1e-12 * np.max(np.abs(st["YG"]))
    for k in ("max_nm", "avg_nm", "std_nm", "min_nm"):
        assert rel_diff(mp[k], st[k]) <= PERFIELD_TOL, (k, mp[k], st[k])
    assert np.array_equal(mp["max_at"], np.asarray(st["max_at"], float))
    assert mp["n_fields"] == st["n_fields"] and mp["n_failed"] == st["n_failed"]
    assert bool(mp["valid"]) == bool(st["valid"])


def clear_table_m(S):
    return np.array([t["min_m"] for t in S.gates["clear_table"]], float)


@pytest.mark.parametrize("run,stage", cases("t6"))
def test_clearances_disk(run, stage):
    """Test 6: the disk footprint (the model of record) against OUT.gates.clear_table and clear_min_m, 1e-7 m."""
    S = stored(run, stage)
    dmin, d = oi_clear(S.X, S.G, S.P, offset_of(run, stage))
    assert len(d) == 9
    assert abs_diff(d, clear_table_m(S)) <= 1e-7, (d, clear_table_m(S))
    assert abs(dmin - S.gates["clear_min_m"]) <= 1e-7


@pytest.mark.parametrize("run,stage", cases("t6"))
def test_clearances_hull(run, stage, monkeypatch):
    """Test 6: the convex-hull footprint against REF.clear_hull, 1e-7 m.  Also: the polygon (not the disk) was built
    for every obstacle patch that was measured (V2 with 3 or more vertices), and the largest |hull - disk| of the nine
    stored values is printed (where the hull test can tell the two apart)."""
    S = stored(run, stage)
    P = dict(S.P)
    P["clear_footprint"] = "hull"
    seen = []
    real = clear_mod.seg_patch_min_
    monkeypatch.setattr(clear_mod, "seg_patch_min_",
                        lambda A, B, dk, ds: (seen.append(None if dk["V2"] is None else dk["V2"].shape[1]),
                                              real(A, B, dk, ds))[1])
    dmin, d = oi_clear(S.X, S.G, P, offset_of(run, stage))
    r = parts(run, stage)["clear_hull"]
    dd = np.abs(d - np.asarray(r["d"], float))
    assert np.max(dd) <= 1e-7, (np.argmax(dd), d[np.argmax(dd)], r["d"][np.argmax(dd)])
    assert abs(dmin - r["dmin"]) <= 1e-7
    assert len(seen) > 0 and all(v is not None and v >= 3 for v in seen), seen
    print("hull vs disk %s %s: largest |hull - disk| of the nine stored values %.3e m" % (
        run, stage, np.max(np.abs(np.asarray(r["d"], float) - clear_table_m(S)))))


@pytest.mark.parametrize("run", ("d2c",))
def test_clearance_empty_clear_m_is_the_default_ds(run):
    """oi_clear.m line 129: min([P.clear_m(:); 0.020]); an absent or empty clear_m is MATLAB's 0.020, the same as
    clear_m = 0.020.  (The line is inside oi_clear after the traces, so it cannot be reached without the engine.)"""
    S = stored(run, "s5")
    off = offset_of(run, "s5")
    P1 = dict(S.P)
    P1["clear_m"] = None
    P2 = dict(S.P)
    P2["clear_m"] = [0.020]
    d1 = oi_clear(S.X, S.G, P1, off)[1]
    d2 = oi_clear(S.X, S.G, P2, off)[1]
    assert np.array_equal(d1, d2)


def clear_with_patch_scale(S, offset, scale):
    """oi_clear from a scratch copy of clear.py whose patch scale 1.15 is `scale` (a deliberate break)."""
    from pymacos.design.oi import clear as mod
    src = open(mod.__file__).read()
    assert src.count("1.15 * mmax") == 1 and src.count("1.15 * (H2 - c2)") == 1
    src = src.replace("1.15 * mmax", "%r * mmax" % scale).replace("1.15 * (H2 - c2)", "%r * (H2 - c2)" % scale)
    ns = {"__name__": "pymacos.design.oi._scratch_clear", "__package__": "pymacos.design.oi", "__file__": mod.__file__}
    exec(compile(src, "scratch_clear.py", "exec"), ns)
    return ns["oi_clear"](S.X, S.G, S.P, offset)


@pytest.mark.parametrize("run", RUNS)
def test_clearance_test_catches_the_patch_scale(run):
    """Test 11: a patch scaled by 1.0 in place of 1.15 makes the clearance comparison fail."""
    S = stored(run, "s4")
    dmin, d = clear_with_patch_scale(S, offset_of(run, "s4"), 1.0)
    assert abs_diff(d, clear_table_m(S)) > 1e-7, "the patch scale was not detected"


@pytest.mark.parametrize("run,stage", cases("t7"))
def test_gates(run, stage):
    """Test 7: oi_gates from the stored X and G against OUT.sK.gates."""
    S = stored(run, stage)
    g = oi_gates(S.X, S.G, S.P, offset_of(run, stage))
    st = S.gates
    assert abs_diff(g["exit_dir"], st["exit_dir"]) <= 1e-9
    assert abs_diff([g["exit_ang_deg"]], [st["exit_ang_deg"]]) <= 1e-7
    assert abs_diff([g["exit_err_deg"]], [st["exit_err_deg"]]) <= 1e-7      # NaN where MATLAB stored NaN (d2a)
    if run == "d2a":
        assert np.isnan(g["exit_err_deg"])
    assert bool(g["exit_pass"]) == bool(st["exit_pass"])
    assert bool(g["clear_pass"]) == bool(st["clear_pass"])
    assert bool(g["clear_warn"]) == bool(st["clear_warn"])
    assert [t["leg"] for t in g["clear_table"]] == [t["leg"] for t in st["clear_table"]]
    assert abs_diff([t["min_m"] for t in g["clear_table"]], clear_table_m(S)) <= 1e-7
    assert abs(g["clear_min_m"] - st["clear_min_m"]) <= 1e-7
