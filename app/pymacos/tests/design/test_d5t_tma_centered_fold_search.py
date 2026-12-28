"""Step D5, closing check: the template `tma_centered_fold_search` run whole in Python beside what MATLAB made of
it (`ref/d5/templates/tma_centered_fold_search/`, SPEC_D5_T).  Comparisons are exact where `d5_cases.strict()` is
True.  The search writes the geometry another script reads (`chosen`): MATLAB a `.mat`, Python a `.json`."""
import os
import subprocess
import sys

import numpy as np
import pytest

import d5_cases
import d5t_common as C
from pymacos.design.telescope import Telescope

SCRIPT = "tma_centered_fold_search"
NAME = "tma_centered"
PATH = os.path.join(C.TEMPLATES, NAME, SCRIPT + ".py")
GEOM = "tma_centered_fold_geometry"
# what MATLAB's workspace holds that cannot be compared: the run's own folder and the file in it (`.mat` in MATLAB,
# `.json` in Python), and `Kcache`, a MATLAB containers.Map (recorded as the text '<containers.Map>'; Python's is a
# dict, which is in ws; what it holds, K and zM3 of each pushback, is compared through `K`, `zM3`, `c3`)
SKIP = ("exdir", "gfile", "Kcache")
# the solves made the Kr / Kc of the mirrors (used only where the engine is not MATLAB's bit for bit)
SOLVE_PATHS = [("elt", i, k) for i in range(3) for k in ("Kr", "Kc")]
# nothing is held to rounding (T8 of FIXES_D5_T_round2): the template makes no `ws` name of the kinds that may be
# (no wavefront fit, no arccosine: the clearance numbers, conics and radii are geometry and the optimizer's own result)
ROUNDING = ()

pytestmark = pytest.mark.template


@pytest.fixture(scope="module")
def out1(tmp_path_factory):
    return str(tmp_path_factory.mktemp("run1") / "out")


@pytest.fixture(scope="module")
def run1(out1):
    text, ws, sec, warns = C.run_template(PATH, out1, False)
    print("\n%s: %.1f s in Python (MATLAB: %.1f s); strict machine: %s"
          % (SCRIPT, sec, C.ref_seconds(SCRIPT), d5_cases.strict()))
    return text, ws, sec, warns


def test_printed_text_equals_matlabs(run1, out1):
    py = C.norm_text(run1[0], out1)
    ref = C.norm_text(C.ref_text(SCRIPT), "")
    # a line that points to another script names the Python file (rule R11)
    ref = [x.replace("tma_centered_foldfp.m", "tma_centered_foldfp.py") for x in ref]
    assert len(ref) > 25 and not any("Warning" in x for x in ref)
    C.text_same(py, ref, SCRIPT + " text")


def test_warnings_equal_matlabs(run1):
    C.warnings_same(run1[3], C.ref_text(SCRIPT), SCRIPT + " warnings")


def test_every_variable_equals_matlabs(run1):
    ws = run1[1]
    ref = C.load_ws(SCRIPT)
    assert len(ref._fieldnames) > 40 and "chosen" in ref._fieldnames and "tf" in ref._fieldnames
    C.ws_same(ws, ref, SCRIPT + " ws", skip=SKIP, solve_paths=SOLVE_PATHS, rounding=ROUNDING)
    seen = C.round_seen(SCRIPT)
    print("\n%s: numbers held to rounding that differ from MATLAB's: %d, the largest %.3g"
          % (SCRIPT, len(seen), max(seen.values()) if seen else 0.0))


def test_ladders_are_float_arrays_as_matlabs_doubles(run1):
    # BIAS_STEPS and DM3_STEPS are in the test of every variable (the record is read with MATLAB's classes now)
    import numpy as np
    for name in ("BIAS_STEPS", "DM3_STEPS"):
        assert run1[1][name].dtype == np.float64, name


def test_chosen_equals_the_geometry_mat_of_matlab(run1):
    # Python's `chosen` equals the .mat MATLAB saved (REF.ws is compared in the test of every variable); the two
    # records of MATLAB hold the same fields
    ws = run1[1]
    ref_mat = C.geometry_mat_as_ws(SCRIPT, GEOM + ".mat")
    C.ws_same({"chosen": ws["chosen"]}, ref_mat, SCRIPT + " chosen vs the .mat", rounding=ROUNDING)
    assert ref_mat.chosen._fieldnames == C.load_ws(SCRIPT).chosen._fieldnames


def test_geometry_json_equals_chosen(run1, out1):
    # what the search wrote for the script that reads it is what it returned
    path = os.path.join(out1, GEOM + ".json")
    assert os.path.getsize(path) > 100
    C.geometry_file_equals(path, run1[1]["chosen"])
    # the check can fail: a changed number is found
    ch = dict(run1[1]["chosen"])
    ch["zfold"] = ch["zfold"] * (1 + 1e-12)
    with pytest.raises(AssertionError):
        C.geometry_file_equals(path, ch)


def test_unknown_override_and_nonempty_out(tmp_path):
    code = ("import importlib.util, sys\n"
            "s = importlib.util.spec_from_file_location('t', sys.argv[1]); m = importlib.util.module_from_spec(s)\n"
            "s.loader.exec_module(m)\n"
            "try:\n    m.main(sys.argv[2], NO_SUCH_PARAMETER=1)\nexcept TypeError as e:\n    print('TypeError', e)\n"
            "else:\n    print('NO ERROR')\n")
    r = subprocess.run([sys.executable, "-B", "-c", code, PATH, str(tmp_path / "x")], capture_output=True, text=True)
    assert r.stdout.startswith("TypeError") and "NO_SUCH_PARAMETER" in r.stdout, r.stdout + r.stderr
    assert not os.path.exists(tmp_path / "x") or not os.listdir(tmp_path / "x")      # refused before any work
    full = tmp_path / "full"
    full.mkdir()
    (full / "keep.txt").write_text("x")
    r = subprocess.run([sys.executable, "-B", PATH, "--out", str(full)], capture_output=True, text=True)
    assert r.returncode == 2 and r.stderr.strip() != "" and len(r.stderr.strip().splitlines()) == 1, r.stderr
    assert sorted(os.listdir(full)) == ["keep.txt"]
    r = subprocess.run([sys.executable, "-B", PATH], capture_output=True, text=True)       # --out is required
    assert r.returncode == 2


# --- the branches the default run does not take (SPEC FIXES_D5_T_review, T3): no engine, stand-ins -----------------------
def _fake_module():
    mod = C.load_template(PATH)
    fake = C.fake_telescope(wfe=(1e-8,), names=("M1", "M2", "M3", "FP"))
    mod.build_j18 = lambda D, R, tb, lam, K, fp_ap_r=float("nan"): fake()
    mod.fold_station_report = lambda t, **kw: []             # no station: the pass `continue`s, as MATLAB's isempty(rep)
    return mod


def test_a_pass_with_no_station_leaves_no_name_it_never_made(tmp_path, capsys):
    mod = _fake_module()
    ws = mod.main(str(tmp_path / "o"), BIAS_STEPS=5, DM3_STEPS=0)         # a number each: a list of one
    lines = capsys.readouterr().out.split("\n")
    assert ws["BIAS_STEPS"].shape == (1,) and ws["DM3_STEPS"].shape == (1,) and ws["b"] == 5.0 and ws["dm3"] == 0.0
    assert "NO (dM3, bias) step met the clearance -- extend the ladders." in lines
    # made: stage 1, the [2] loop up to the failed station search, the [3] pass up to it
    for name in ("t0", "K0", "zFP", "EFL", "fpr", "bias_clear", "t", "yFP", "rep", "K", "zM3", "tK", "tb"):
        assert name in ws, name
    assert ws["rep"] == [] and np.isnan(ws["bias_clear"])
    # never made: not a None, not there (MATLAB's workspace)
    for name in ("edge", "gap", "ok", "gfile", "c3", "tf", "cc", "iM2", "pk", "z_img", "zz", "gaps", "qual", "legal",
                 "gl", "i", "g", "zstar", "fdist", "fmr"):
        assert name not in ws, name
    assert isinstance(ws["chosen"], np.ndarray) and ws["chosen"].size == 0         # MATLAB's chosen = []
    assert not os.path.exists(os.path.join(str(tmp_path / "o"), GEOM + ".json"))


def test_a_cached_conic_solve_is_there_after_the_second_pass(tmp_path, capsys):
    mod = _fake_module()
    ws = mod.main(str(tmp_path / "o"), BIAS_STEPS=[5, 10], DM3_STEPS=[0])
    assert "c3" in ws and set(ws["c3"]) == {"K", "zM3"} and list(ws["Kcache"]) == [0.0]
    capsys.readouterr()
