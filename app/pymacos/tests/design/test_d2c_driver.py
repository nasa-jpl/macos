"""D2c: the LOGIC of the driver `offset_imager` (pymacos/design/oi/run.py, port of offset_imager.m lines 78 to 173), with no
engine and no solve: the functions it calls (oi_solve, oi_close, oi_apply_fpa, oi_map, oi_gates, oi_zern_seed,
start_qmean_, pose_stop_once_, the engine start) are replaced by stand-ins that record their arguments.  The stand-in
solver returns its input design changed (K + 0.5, asph + 1e-3, R * 1.01 after 'S1'), so that a carried design and a
fresh seed differ."""
import copy

import numpy as np
import pytest

from pymacos.design.errors import DesignError
from pymacos.design.oi import run
from pymacos.design.oi.firstorder import oi_seed
from pymacos.design.oi.params import params
from test_d2a_common import OVER

OFF = 12.0
MAP_MAX = {0.0: 100.0, OFF: 250.0}               # the stand-in map's maximum by the offset it is asked at


def over(**kw):
    o = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in OVER["d2c"].items()}
    o.update(tag="drv", s1_target_nm=123.0, nsolve_s5=5)
    o.update(kw)
    return o


def drive(monkeypatch, tmp_path, stages=(1, 2, 3, 4, 5), q=(10.0, 5.0), **kw):
    """Run offset_imager with the stand-ins; returns (OUT, ev): ev = the events in call order."""
    ev = []

    def solve(X, P, stage, **k):
        k = {a: b for a, b in k.items() if a != "log"}
        ev.append(dict(kind="solve", stage=stage, kw=k, X=copy.deepcopy(X), nsolve=P["nsolve"]))
        Y = copy.deepcopy(X)
        if stage == "S1":
            Y["K"] = np.asarray(Y["K"], float) + 0.5
            Y["asph"] = np.asarray(Y["asph"], float) + 1e-3
            Y["R"] = np.asarray(Y["R"], float) * 1.01
        return Y, dict(rms0=10.0, rms=5.0, iters=2, accepted=2, vars=["a"], rms_path=np.array([10.0, 7.0, 5.0]),
                       lam=1e-3)

    def close(X, P, offset_deg=None, **k):
        ev.append(dict(kind="close", offset=offset_deg, eliminate=X.get("eliminate")))
        return copy.deepcopy(X), dict(stopC=np.zeros(3)), dict(EFL_m=0.5, BFD_m=-1.0, petzval=0.0,
                                                               plate_um_per_amin=145.0, stop_semi_m=0.1)

    def mapf(X, G, P, offset):
        ev.append(dict(kind="map", offset=offset))
        m = MAP_MAX[float(offset)]
        return dict(max_nm=m, avg_nm=m / 2, std_nm=1.0, min_nm=1.0, max_at=np.zeros(2), valid=True)

    def gates(X, G, P, offset):
        ev.append(dict(kind="gates", offset=offset))
        return dict(exit_ang_deg=180.0, exit_err_deg=0.0, exit_pass=True, clear_min_m=0.1, clear_pass=True,
                    clear_warn=False)

    def zseed(X, P):
        ev.append(dict(kind="zseed", nsolve=P["nsolve"]))
        Y = copy.deepcopy(X)
        Y["zseed_marker"] = 1
        return Y

    qs = list(q)

    def qmean(X, P):
        ev.append(dict(kind="start", R=np.array(X["R"], float)))
        return qs.pop(0)

    def pose(X, P, say=print):
        ev.append(dict(kind="pose", fpa_refit=np.array(X["fpa_refit"], float), K=np.array(X["K"], float)))
        Y = copy.deepcopy(X)
        Y["stop_fixed"] = True
        return Y

    monkeypatch.setattr(run, "oi_solve", solve)
    monkeypatch.setattr(run, "oi_close", close)
    monkeypatch.setattr(run, "oi_apply_fpa", lambda X: X["fpa"])
    monkeypatch.setattr(run, "oi_map", mapf)
    monkeypatch.setattr(run, "oi_gates", gates)
    monkeypatch.setattr(run, "oi_zern_seed", zseed)
    monkeypatch.setattr(run, "start_qmean_", qmean)
    monkeypatch.setattr(run, "pose_stop_once_", pose)
    monkeypatch.setattr(run.session, "macos", lambda size=128: None)
    o = over(stages=list(stages), outdir=str(tmp_path / "out"), **kw)
    OUT = run.offset_imager(o, echo=False)
    return OUT, ev


def of(ev, kind):
    return [e for e in ev if e["kind"] == kind]


def test_offsets_of_closure_map_and_gates(monkeypatch, tmp_path):
    """offset_imager.m lines 84, 95, 141, 155, 169 (close_refit_) and stage_out_ lines 264, 271 (map, gates): stage 1 at
    offset 0, stages 2 to 5 at P.offset_deg."""
    OUT, ev = drive(monkeypatch, tmp_path)
    want = [0.0] + [OFF] * 4
    assert [e["offset"] for e in of(ev, "close")] == want
    assert [e["offset"] for e in of(ev, "map")] == want
    assert [e["offset"] for e in of(ev, "gates")] == want


def test_solver_calls(monkeypatch, tmp_path):
    """Lines 83, 94, 140, 154, 168: oi_solve at 'S1' with offset 0 and target P.s1_target_nm, at 'fpa', 'S3', 'S4' and
    'S5' (walls and clear = True); the design's `eliminate` at the call: R2R3 in S1 (line 82) and S3 (line 118), R3 in
    S4 (line 152) and S5."""
    OUT, ev = drive(monkeypatch, tmp_path)
    S = of(ev, "solve")
    assert [e["stage"] for e in S] == ["S1", "fpa", "S3", "S4", "S5"]
    assert S[0]["kw"] == dict(offset=0, target=123.0)
    assert S[1]["kw"] == {} and S[2]["kw"] == {}
    for e in S[3:]:
        assert e["kw"]["clear"] is True and callable(e["kw"]["walls"]) and e["kw"]["walls"](None, None) is False
    assert [e["X"]["eliminate"] for e in S] == ["R2R3", "R2R3", "R2R3", "R3", "R3"]
    assert OUT["s3"]["X"]["eliminate"] == "R2R3"            # S4 sets its own copy (MATLAB's value semantics)


def test_stage_3_starts_from_the_better_candidate(monkeypatch, tmp_path):
    """Lines 118 to 138: the fresh seed (R, K, asph of oi_seed) when its score is lower, else the carried design."""
    seed = oi_seed(params(over()))
    S = of(drive(monkeypatch, tmp_path / "a", q=(10.0, 5.0))[1], "solve")[2]["X"]
    assert np.array_equal(S["R"], seed["R"]) and np.array_equal(S["K"], seed["K"])
    assert np.array_equal(S["asph"], seed["asph"])
    S = of(drive(monkeypatch, tmp_path / "b", q=(5.0, 10.0))[1], "solve")[2]["X"]
    assert np.allclose(S["K"], 0.5) and np.allclose(S["asph"], 1e-3) and not np.array_equal(S["R"], seed["R"])
    assert np.allclose(S["R"], np.asarray(seed["R"]) * 1.01)
    # a tie keeps the carry (line 138: qf < qc)
    S = of(drive(monkeypatch, tmp_path / "c", q=(5.0, 5.0))[1], "solve")[2]["X"]
    assert np.allclose(S["K"], 0.5)


def test_stage_3_untraceable(monkeypatch, tmp_path):
    """Lines 126 to 137: both candidates at the 1e9 sentinel is the error offset_imager:S3untraceable."""
    with pytest.raises(DesignError) as e:
        drive(monkeypatch, tmp_path, stages=(1, 2, 3), q=(1e9, 1e9))
    assert e.value.identifier == "offset_imager:S3untraceable"


def test_stage_5_uses_nsolve_s5_and_the_seed(monkeypatch, tmp_path):
    """Lines 164 to 168: P5.nsolve = P.nsolve_s5 when given, for the seed and the solve; the solver gets the seed's
    result."""
    OUT, ev = drive(monkeypatch, tmp_path)
    assert of(ev, "zseed")[0]["nsolve"] == 5
    S = of(ev, "solve")
    assert S[4]["nsolve"] == 5 and [e["nsolve"] for e in S[:4]] == [3, 3, 3, 3]
    assert S[4]["X"]["zseed_marker"] == 1 and "zseed_marker" not in S[3]["X"]
    OUT2, ev2 = drive(monkeypatch, tmp_path / "n", nsolve_s5=None)
    assert [e["nsolve"] for e in of(ev2, "solve")] == [3] * 5 and of(ev2, "zseed")[0]["nsolve"] == 3


def test_pose_at_the_entry_of_stages_2_and_3_only(monkeypatch, tmp_path):
    """Lines 93 and 139: pose_stop_once_ once at the entry of stage 2 and once at that of stage 3, with fpa_refit
    [0 0] (lines 92 and 118), never in 1, 4 or 5."""
    OUT, ev = drive(monkeypatch, tmp_path)
    order = [(e["kind"], e.get("stage")) for e in ev if e["kind"] in ("pose", "solve")]
    assert order == [("solve", "S1"), ("pose", None), ("solve", "fpa"), ("pose", None), ("solve", "S3"),
                     ("solve", "S4"), ("solve", "S5")]
    for e in of(ev, "pose"):
        assert np.array_equal(e["fpa_refit"], np.zeros(2))


def test_stages_1_and_2_only(monkeypatch, tmp_path):
    """Lines 98 to 104 and 176 to 186: s1 and s2 stored, no s3, a ladder of two rows, cost_of_offset the ratio of the two
    map maxima (line 100: 250 / 100)."""
    OUT, ev = drive(monkeypatch, tmp_path, stages=(1, 2))
    assert [k for k in ("s1", "s2", "s3", "s4", "s5") if k in OUT] == ["s1", "s2"]
    assert [e["stage"] for e in OUT["ladder"]] == ["s1", "s2"]
    assert OUT["s2"]["cost_of_offset"] == pytest.approx(2.5, rel=1e-14)
    txt = open(str(tmp_path / "out" / "drv_REPORT.md"), encoding="utf-8").read()
    assert "map max grows 2x" in txt or "map max grows 3x" in txt
    assert "| s2 | 250.0 |" in txt
