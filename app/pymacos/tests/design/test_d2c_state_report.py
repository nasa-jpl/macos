"""D2c tests 7 and 8, with no engine: the state round trip, and the report text built from a stored OUT."""
import os
import re

import numpy as np
import pytest
import scipy.io as sio

from pymacos.design.oi import run as R
from pymacos.design.oi.state import _conv, check_free, load_saved, save_out
from test_d2a_common import REFDIR, RUNS, STAGES, run_mat, stored


def stored_out(run):
    """The whole stored OUT as the dict a Python run would hold: P, when, s1..s5 (as `load_out` gives each stage), ladder
    (a list of dicts)."""
    O = sio.loadmat(run_mat(run), squeeze_me=True, struct_as_record=False)["OUT"]
    out = {"P": stored(run, "s1").P, "when": stored(run, "s1").when}
    for s in STAGES:
        out[s] = stored(run, s).raw
    out["ladder"] = _conv(O.ladder)
    return out


def same(a, b, path="OUT"):
    """Exact equality of two states: dicts by key, lists by element, arrays by dtype kind, shape and value (NaN equal to
    NaN), floats and strings by value.  Returns a list of the places that differ."""
    bad = []
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b):
            return [path + ": keys %s vs %s" % (sorted(set(a) ^ set(b)), "")]
        for k in a:
            bad += same(a[k], b[k], path + "/" + k)
    elif isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        if len(a) != len(b):
            return [path + ": length"]
        for i, (x, y) in enumerate(zip(a, b)):
            bad += same(x, y, path + "[%d]" % i)
    elif isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        if not (isinstance(a, np.ndarray) and isinstance(b, np.ndarray)) or a.shape != b.shape or a.dtype != b.dtype:
            return [path + ": array shape or dtype"]
        if a.dtype.kind == "f":
            if not np.array_equal(a, b, equal_nan=True):
                bad.append(path + ": array values")
        elif not np.array_equal(a, b):
            bad.append(path + ": array values")
    elif isinstance(a, float) and isinstance(b, float):
        if not (a == b or (a != a and b != b)):
            bad.append(path + ": %r vs %r" % (a, b))
    else:
        if type(a) is not type(b) or a != b:
            bad.append(path + ": %r vs %r" % (a, b))
    return bad


def test_state_round_trip_of_the_stored_d2c_run(tmp_path):
    out = stored_out("d2c")
    pj, pz = save_out(str(tmp_path / "d2c"), out)
    assert pj.endswith("d2c_run.json") and pz.endswith("d2c_run.npz")
    back = load_saved(str(tmp_path / "d2c"))
    assert same(out, back) == []
    # via either file name
    assert same(out, load_saved(pj)) == [] and same(out, load_saved(pz)) == []
    # a number really was compared: the map, the Zernike coefficients and the strings are there
    assert back["s5"]["X"]["zern"][0]["coef"].size == 23 and back["s4"]["hist"]["vars"][0] == "K1"
    assert back["s1"]["deck"] == "d2c_s1.in" and len(back["ladder"]) == 5


def test_state_round_trip_keeps_nan_inf_and_types(tmp_path):
    out = {"a": float("nan"), "b": -np.inf, "c": np.array([1.0, np.nan, np.inf]), "d": [1, "x", None, True],
           "e": 3, "f": np.float64(0.1) + 0.2, "g": np.array(["K1", "R2"]), "h": {"n": np.zeros((2, 3), dtype=bool)}}
    save_out(str(tmp_path / "x"), out)
    back = load_saved(str(tmp_path / "x"))
    assert np.isnan(back["a"]) and back["b"] == -np.inf and back["e"] == 3 and isinstance(back["e"], int)
    assert np.array_equal(back["c"], out["c"], equal_nan=True) and back["f"] == 0.1 + 0.2
    assert back["d"] == [1, "x", None, True] and back["g"].tolist() == ["K1", "R2"] and back["h"]["n"].dtype == bool


def test_state_holds_no_machine_path(tmp_path):
    out = {"P": {"outdir": "/some/where/else/outC", "tag": "t"}}
    pj, _ = save_out(str(tmp_path / "t"), out)
    txt = open(pj, encoding="utf-8").read()
    assert "/some/where" not in txt and load_saved(str(tmp_path / "t"))["P"]["outdir"] == "outC"


def test_check_free_refuses_a_result(tmp_path):
    check_free(str(tmp_path / "does_not_exist"))
    check_free(str(tmp_path))
    for name in ("a_run.mat", "a_run.npz", "a_REPORT.md"):
        d = tmp_path / name.replace(".", "_")
        d.mkdir()
        (d / name).write_text("x")
        with pytest.raises(FileExistsError):
            check_free(str(d))


def test_round_trip_test_can_fail(tmp_path):
    out = stored_out("d2c")
    save_out(str(tmp_path / "d2c"), out)
    back = load_saved(str(tmp_path / "d2c"))
    back["s3"]["X"]["K"] = back["s3"]["X"]["K"] + np.array([0.0, 0.0, 5e-16])
    assert same(out, back)


# ---- test 8: the report ------------------------------------------------------------------------------------------------
DATE = re.compile(r"^\d{4}-\d\d-\d\d \d\d:\d\d:\d\d\.", re.M)


def sections(txt):
    """The report cut at its `## ` headings (the first piece is the header)."""
    return re.split(r"(?m)^(?=## )", txt)


def numbers(s):
    return re.findall(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?", s)


@pytest.mark.parametrize("run", RUNS)
def test_report_from_stored_out_equals_the_stored_report(run):
    """The text built from the stored OUT equals the stored NAME_REPORT.md section by section: every number the same
    printed figures (and in fact every character).  The line with the date is excepted by its content (the date and
    time it begins with), not by its line number."""
    out = stored_out(run)
    mine = R.report_from_state(out)
    with open(os.path.join(REFDIR, run, run + "_REPORT.md"), encoding="utf-8") as fh:
        theirs = fh.read()
    a = sections(DATE.sub("<date>.", mine))
    b = sections(DATE.sub("<date>.", theirs))
    assert len(a) == len(b) == 7                      # header, five stages, the ladder
    for i, (x, y) in enumerate(zip(a, b)):
        assert numbers(x) == numbers(y), (i, numbers(x), numbers(y))
        assert x == y, "section %d differs" % i
    # the date line was found in both and holds the run's own date
    assert DATE.search(mine) and DATE.search(theirs)
    assert DATE.search(mine).group(0) == out["when"] + "."
    assert DATE.search(theirs).group(0)[:10] == out["when"][:10]      # the stored report's own date: the same day


def test_report_test_can_fail():
    """The date line masked as the main test masks it, the text built from the stored OUT equals the stored report;
    with one map maximum changed by 0.1 nm it does not (and the one section that holds it differs)."""
    import copy
    out = stored_out("d2c")
    with open(os.path.join(REFDIR, "d2c", "d2c_REPORT.md"), encoding="utf-8") as fh:
        theirs = DATE.sub("<date>.", fh.read())
    assert DATE.sub("<date>.", R.report_from_state(out)) == theirs
    o2 = copy.deepcopy(out)
    o2["s4"]["map"]["max_nm"] = o2["s4"]["map"]["max_nm"] + 0.1
    mine = DATE.sub("<date>.", R.report_from_state(o2))
    assert mine != theirs
    diff = [i for i, (x, y) in enumerate(zip(sections(mine), sections(theirs))) if x != y]
    assert diff == [4, 6] or diff == [4]          # S4's section (and the ladder, which prints the same maximum)


def test_degree_sign_is_utf8_in_the_stored_reports():
    for run in RUNS:
        raw = open(os.path.join(REFDIR, run, run + "_REPORT.md"), "rb").read()
        assert b"\xc2\xb0" in raw and b"\xb0" not in raw.replace(b"\xc2\xb0", b"")
        assert R.DEG == "\u00b0" and R.DEG.encode("utf-8") == b"\xc2\xb0"


def test_text_helpers():
    assert R.pf_(True) == "PASS" and R.pf_(0.0) == "FAIL" and R.pf_(None) == "FAIL"
    assert R.base_("a/b/c.png") == "c.png" and R.tern_(True, 1, 2) == 1
    assert R.ladder_text([dict(stage="s1", map_max_nm=1.25, map_avg_nm=2.0, map_std_nm=float("nan"))]).endswith(
        "| s1 | 1.2 | 2.0 | NaN |\n")
