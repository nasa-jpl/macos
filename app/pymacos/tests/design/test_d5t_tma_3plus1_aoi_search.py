"""Step D5, closing check: the template `tma_3plus1_aoi_search` run whole in Python beside what MATLAB made of it
(`ref/d5/templates/tma_3plus1_aoi_search/`, SPEC_D5_T part T3).  Comparisons are exact where `d5_cases.strict()` is
True.  The script makes no deck and no spec: its file is the geometry (`tma_3plus1_geometry.json`, MATLAB: `.mat`)."""
import importlib.util
import math
import os
import subprocess
import sys
import types

import numpy as np
import pytest
import scipy.io

import d5_cases
import d5t_common as C

SCRIPT = "tma_3plus1_aoi_search"
NAME = "tma_3plus1"
PATH = os.path.join(C.TEMPLATES, NAME, SCRIPT + ".py")
# what MATLAB's workspace holds that cannot be compared: the run's own folder and the geometry file's path (written
# <HERE>/tma_3plus1_geometry.mat in MATLAB, .json in Python)
SKIP = ("exdir", "gfile")
# the solves made the Kr / Kc of the mirrors (used only where the engine is not MATLAB's bit for bit)
SOLVE_PATHS = [("elt", i, k) for i in range(4) for k in ("Kr", "Kc")]
# held to rounding (d5t_common.RTOL_ROUND): the angles ruled (an arccosine) and what is made from them; the names this
# template makes of that kind (T8 of FIXES_D5_T_round2), each with the call that makes it:
#   aoi.<AOI_ANGLE_FIELDS>  aoi_report: acosd of a scalar product (the last pass's report)
#   spr                     the largest aoi_spread_deg of a pass; hist.spread, chosen.spread: each pass's three
#   rb.<..>                 optimize: the chief-ray angles and focal ratios (SOLVE_ROUNDING_FIELDS)
# (wpatch is the optimizer's own merit: no fit over a wavefront.)  Every other number stays exact.
ROUNDING = ("hist.spread", "chosen.spread", "spr") + C.aoi_angle_fields("aoi") + C.solve_rounding("rb")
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


def _module():
    spec = importlib.util.spec_from_file_location("aoi_search_under_test", PATH)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_printed_text_equals_matlabs(run1, out1):
    py = C.norm_text(run1[0], out1)
    ref = C.norm_text(C.ref_text(SCRIPT), "")
    # a line that points to another script names the Python file (rule R11)
    ref = [x.replace("tma_3plus1_optimize.m", "tma_3plus1_optimize.py") for x in ref]
    assert len(ref) > 10 and not any("Warning" in x for x in ref)
    C.text_same(py, ref, SCRIPT + " text")


def test_warnings_equal_matlabs(run1):
    # six library warnings in MATLAB's record (image_moved_, clearance_solve_): compared message by message
    ref = C.ref_text(SCRIPT)
    assert len(C.matlab_warning_messages(ref)) >= 5
    C.warnings_same(run1[3], ref, SCRIPT + " warnings")


def test_every_variable_equals_matlabs(run1):
    ref = C.load_ws(SCRIPT)
    assert len(ref._fieldnames) > 20 and "chosen" in ref._fieldnames and "hist" in ref._fieldnames
    C.ws_same(run1[1], ref, SCRIPT + " ws", skip=SKIP, solve_paths=SOLVE_PATHS, rounding=ROUNDING)
    seen = C.round_seen(SCRIPT)
    print("\n%s: numbers held to rounding that differ from MATLAB's: %d, the largest %.3g"
          % (SCRIPT, len(seen), max(seen.values()) if seen else 0.0))


def test_geometry_file_equals_matlabs(run1, out1):
    """The geometry file the search wrote (JSON) holds what MATLAB's `.mat` holds: `chosen` and `hist`, each read by
    the one reader (`pymacos.design.geometry.read_geometry`; the `.mat` with MATLAB's classes)."""
    from pymacos.design.geometry import read_geometry
    J = read_geometry(os.path.join(out1, "tma_3plus1_geometry.json"))
    assert sorted(J) == ["chosen", "hist"]
    M = scipy.io.loadmat(os.path.join(C.ref_dir(SCRIPT), "tma_3plus1_geometry.mat"), squeeze_me=True,
                         struct_as_record=False, mat_dtype=True)
    ref = types.SimpleNamespace(_fieldnames=["chosen", "hist"], chosen=M["chosen"], hist=M["hist"])
    assert len(J["hist"]) == len(ref.hist) > 3
    C.ws_same(J, ref, SCRIPT + " geometry file", solve_paths=SOLVE_PATHS, rounding=ROUNDING)


def test_geometry_file_is_what_the_run_returned(run1, out1):
    """The geometry file the search wrote holds `chosen` and `hist` of the `ws` the run returned."""
    C.geometry_file_equals(os.path.join(out1, "tma_3plus1_geometry.json"), run1[1]["chosen"], run1[1]["hist"])


def test_geometry_json_keeps_nan_and_inf(tmp_path):
    """The one writer writes NaN and Infinity and the one reader (tma_3plus1_optimize's too) gets them back."""
    from pymacos.design.geometry import read_geometry, write_geometry
    chosen = {"pf": 2.0, "R": np.array([1.0, np.nan, 3.0]), "info": {"exit_pupil_from_m3": math.inf,
                                                                    "telecentric": False, "n": np.int64(3)}}
    hist = [{"ok": np.bool_(True), "spread": np.array([-math.inf, 0.5])}]
    path = str(tmp_path / "g.json")
    write_geometry(path, chosen, hist)
    G = read_geometry(path)
    assert math.isnan(G["chosen"]["R"][1]) and G["chosen"]["R"][0] == 1.0 and G["chosen"]["R"][2] == 3.0
    assert G["chosen"]["info"]["exit_pupil_from_m3"] == math.inf and G["chosen"]["info"]["telecentric"] is False
    assert G["chosen"]["info"]["n"] == 3.0 and isinstance(G["chosen"]["info"]["n"], float)
    assert G["hist"][0]["spread"][0] == -math.inf and G["hist"][0]["ok"] is True


def test_the_ladder_is_matlabs_colon_as_values():
    """`PF_STEPS` of PARAMS holds the VALUES of MATLAB's `1.2:0.2:3.2` (its record's PF_STEPS): 2.8 is one bit above
    1.2 + 8*0.2, and 0.3 of `0:0.1:0.6` is 0.3, not 0.30000000000000004."""
    m = _module()
    ref = C.load_ws(SCRIPT).PF_STEPS
    v = np.asarray(m.PARAMS["PF_STEPS"])
    assert np.array_equal(v, ref) and v[8] != 1.2 + 8 * 0.2 and v.shape == (11,)
    from pymacos.design.mltext import colon
    assert colon(0, 0.1, 0.6)[3] == 0.3 and 0 + 3 * 0.1 != 0.3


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
def _fake_module(layout_raises=None, telescope_raises=None):
    mod = C.load_template(PATH)
    if layout_raises is not None:
        def layout(D, pf, sysf, **kw):
            raise layout_raises
    else:
        def layout(D, pf, sysf, **kw):
            return np.array([10.0, 2.0, 3.0]), np.array([7.0, 8.0]), {"f1": pf}
    mod.tma_layout = layout
    mod.Telescope = C.fake_telescope(wfe=(1e-8,), raises=telescope_raises)
    return mod


def test_a_pass_that_fails_at_once_leaves_only_the_loop_variable(tmp_path, capsys):
    mod = _fake_module(layout_raises=RuntimeError("layout boom"))
    ws = mod.main(str(tmp_path / "o"), PF_STEPS=[1.2, 1.4])
    lines = capsys.readouterr().out.split("\n")
    assert "    1.2   FAILED: layout boom" in lines and "    1.4   FAILED: layout boom" in lines
    assert "NO step met the 15-deg spread -- extend PF_STEPS." in lines
    assert ws["pf"] == 1.4 and ws["chosen"] is None and ws["hist"] == [] and "gfile" not in ws
    for name in ("R", "tt", "info", "t3", "K3", "bfd", "t", "dy", "optP", "rb", "wpatch", "rep", "okclear", "aoi", "pk",
                 "spr", "ok"):
        assert name not in ws, name                      # MATLAB never made them: not a None, not there
    assert not os.path.exists(os.path.join(str(tmp_path / "o"), "tma_3plus1_geometry.json"))


def test_a_pass_that_fails_part_way_leaves_the_variables_made_before_the_failure(tmp_path, capsys):
    mod = _fake_module(telescope_raises={"build": RuntimeError("build boom")})
    ws = mod.main(str(tmp_path / "o"), PF_STEPS=[2.0])
    lines = capsys.readouterr().out.split("\n")
    assert "    2.0   FAILED: build boom" in lines
    # made before the failing call: pf, R, tt, info (tma_layout) and t3 (the Telescope, before its build)
    assert ws["pf"] == 2.0 and list(ws["R"]) == [10.0, 2.0, 3.0] and ws["info"] == {"f1": 2.0} and "t3" in ws
    for name in ("K3", "bfd", "t", "dy", "optP", "rb", "wpatch", "rep", "okclear", "aoi", "pk", "spr", "ok"):
        assert name not in ws, name


def test_the_ladder_as_one_number_values_or_a_descending_range(tmp_path, capsys):
    from pymacos.design.mltext import colon
    mod = _fake_module(layout_raises=RuntimeError("x"))
    ws = mod.main(str(tmp_path / "a"), PF_STEPS=3)                       # a number: a list of one
    assert list(ws["PF_STEPS"]) == [3.0] and ws["pf"] == 3.0
    assert "    3.0   FAILED: x" in capsys.readouterr().out.split("\n")
    ws = mod.main(str(tmp_path / "b"), PF_STEPS=colon(3.2, -0.2, 2.8))     # a descending range of MATLAB's colon
    assert len(ws["PF_STEPS"]) == 3 and ws["PF_STEPS"][0] == 3.2
    out = capsys.readouterr().out
    assert out.count("FAILED") == 3 and "    3.2   FAILED: x" in out.split("\n")
    ws = mod.main(str(tmp_path / "c"), PF_STEPS=[])                      # nothing to step: MATLAB's loop does not run
    assert ws["pf"].size == 0 and "NO step met" in capsys.readouterr().out
