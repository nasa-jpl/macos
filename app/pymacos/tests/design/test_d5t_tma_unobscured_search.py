"""Step D5, closing check: the template `tma_unobscured_search` run whole in Python beside what MATLAB made of
it (`ref/d5/templates/tma_unobscured_search/`, SPEC_D5_T).  Comparisons are exact where `d5_cases.strict()` is
True.  The search writes the geometry another script reads (`chosen`): MATLAB a `.mat`, Python a `.json`."""
import os
import subprocess
import sys

import numpy as np
import pytest

import d5_cases
import d5t_common as C
from pymacos.design.telescope import Telescope

SCRIPT = "tma_unobscured_search"
NAME = "tma_unobscured"
PATH = os.path.join(C.TEMPLATES, NAME, SCRIPT + ".py")
GEOM = "tma_unobscured_geometry"
# what MATLAB's workspace holds that cannot be compared: the run's own folder and the file in it (`.mat` in MATLAB,
# `.json` in Python)
SKIP = ("exdir", "gfile")
# the solves made the Kr / Kc of the mirrors (used only where the engine is not MATLAB's bit for bit)
SOLVE_PATHS = [("elt", i, k) for i in range(3) for k in ("Kr", "Kc")]
# held to rounding (d5t_common.RTOL_ROUND): the angles ruled (an arccosine) and what is made from them (T8 of
# FIXES_D5_T_round2); the names this template makes of that kind, each with the call that makes it:
#   aoi.<AOI_ANGLE_FIELDS>        aoi_report: acosd of a scalar product (the last pass's report)
#   spr                           the largest aoi_spread_deg of a pass; best.aoi_spread, chosen.aoi_spread: the design
#                                 point's (the same number)
# (packaging, clearance, conics and radii are no angle and no fit.  Every other number stays exact.)
ROUNDING = ("spr", "best.aoi_spread", "chosen.aoi_spread") + C.aoi_angle_fields("aoi")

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
    assert len(ref) > 12 and not any("Warning" in x for x in ref)
    C.text_same(py, ref, SCRIPT + " text")


def test_warnings_equal_matlabs(run1):
    C.warnings_same(run1[3], C.ref_text(SCRIPT), SCRIPT + " warnings")


def test_every_variable_equals_matlabs(run1):
    ws = run1[1]
    ref = C.load_ws(SCRIPT)
    assert len(ref._fieldnames) > 25 and "chosen" in ref._fieldnames and "best" in ref._fieldnames
    C.ws_same(ws, ref, SCRIPT + " ws", skip=SKIP, solve_paths=SOLVE_PATHS, rounding=ROUNDING)
    seen = C.round_seen(SCRIPT)
    print("\n%s: numbers held to rounding that differ from MATLAB's: %d, the largest %.3g"
          % (SCRIPT, len(seen), max(seen.values()) if seen else 0.0))


def test_chosen_equals_the_geometry_mat_of_matlab(run1):
    # Python's `chosen` equals the .mat MATLAB saved (REF.ws is compared in the test of every variable); the two
    # records of MATLAB hold the same fields.  The `.mat` is read with MATLAB's own classes (`info.telecentric` is a
    # logical, a bool in Python), as the one reader `pymacos.design.geometry.read_geometry` reads it.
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
    ch["decenter"] = ch["decenter"] * (1 + 1e-12)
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


def test_the_geometry_file_holds_the_class_matlab_stores_for_telecentric(run1, out1):
    # T8: MATLAB's search stores `info.telecentric` as a logical; the one writer and reader keep a bool a bool
    from pymacos.design.geometry import read_geometry
    got = read_geometry(os.path.join(out1, GEOM + ".json"))["chosen"]["info"]["telecentric"]
    want = read_geometry(os.path.join(C.ref_dir(SCRIPT), GEOM + ".mat"))["chosen"]["info"]["telecentric"]
    assert type(got) is bool and type(want) is bool and got == want is False


# --- the branches the default run does not take (SPEC FIXES_D5_T_review, T3): no engine, stand-ins -----------------------
def _fake_module(spreads):
    mod = C.load_template(PATH)
    mod.Telescope = C.fake_telescope(wfe=(1e-8,), names=("M1", "M2", "M3", "FP"))
    mod.tma_layout = lambda D, f1, sysf, **kw: (np.array([10.0, 2.0, 3.0]), np.array([7.0, 8.0]),
                                                {"f1": f1, "telecentric": False, "stop": "M1", "m2": 4})
    mod.aoi_report = lambda t, **kw: [{"elt": i + 1, "aoi_spread_deg": v} for i, v in enumerate(spreads)]
    mod.packaging_report = lambda t, **kw: {"shroud_over_D": 1.2, "length_m": 5.0}
    return mod


def test_a_lost_spread_is_skipped_by_matlabs_max_and_a_scalar_ladder_is_a_list(tmp_path, capsys):
    from pymacos.design.geometry import read_geometry
    mod = _fake_module([float("nan"), 9.0, 8.0])
    out = str(tmp_path / "o")
    ws = mod.main(out, F1_STEPS=2.5)                       # a number: a list of one; the NaN spread of M1 is lost
    lines = capsys.readouterr().out.split("\n")
    assert ws["spr"] == 9.0 and ws["meets"] and ws["F1_STEPS"].shape == (1,)
    assert any(x.startswith("  2.5 |") and x.endswith("| MEETS") for x in lines), lines
    g = read_geometry(os.path.join(out, GEOM + ".json"))["chosen"]
    assert g["aoi_spread"] == 9.0 and g["info"]["telecentric"] is False and g["f1"] == 2.5
    C.geometry_file_equals(os.path.join(out, GEOM + ".json"), ws["chosen"])


def test_a_pick_that_is_not_in_the_ladder_stops(tmp_path):
    mod = _fake_module([9.0, 9.0, 9.0])
    with pytest.raises(RuntimeError, match=r"F1_PICK=2.5 is not in F1_STEPS"):
        mod.main(str(tmp_path / "o"), F1_STEPS=[2.0])
