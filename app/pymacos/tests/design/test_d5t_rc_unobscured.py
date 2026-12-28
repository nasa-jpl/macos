"""Step D5, closing check: the template `rc_unobscured` run whole in Python beside what MATLAB made of it
(`ref/d5/templates/rc_unobscured/`, SPEC_D5_T).  Comparisons are exact where `d5_cases.strict()` is True."""
import os
import subprocess
import sys

import pytest

import d5_cases
import d5t_common as C
from pymacos.design.telescope import Telescope, specio

SCRIPT = "rc_unobscured"
NAME = "rc_unobscured"
PATH = os.path.join(C.TEMPLATES, NAME, SCRIPT + ".py")
# what MATLAB's workspace holds that cannot be compared: paths of the run's own folder (and the files in it, whose
# names the two sides write differently: .mat in MATLAB, .json in Python) and the figure handles; the other paths
# (rxfile, p1, p2) are compared with the folder written <HERE>
SKIP = ("exdir", "matfile", "f1", "f2")
# the solves made the Kr / Kc of the mirrors (used only where the engine is not MATLAB's bit for bit)
SOLVE_PATHS = [("elt", i, k) for i in range(2) for k in ("Kr", "Kc")]
SOLVED_ELTS = set(range(1, 2 + 1))
# held to rounding (d5t_common.RTOL_ROUND), the numbers made by a least-squares FIT over the rays of a wavefront (T8 of
# FIXES_D5_T_round2; MATLAB's backslash of a tall matrix is not reproduced to the last bit) and the angles ruled
# (an arccosine); the names this template makes of those kinds, each with the call that makes it:
#   wfe0, wfe_oa, wfe_ax    wf_waves(t, LAM): the rms third output of Telescope.wavefront(), tilt fitted out
#   scan.wfe                realize_apertures: the wfe of a scan
#   resf.<SOLVE_ROUNDING_FIELDS>   optimize(...): the chief-ray angles and focal ratios, acos / tan of a product
# (wfe_fb, wfe_fa are the optimizer's own merit, no fit over a wavefront: not here.  Every other number stays exact.)
ROUNDING = ("wfe0", "wfe_oa", "wfe_ax", "scan.wfe") + C.solve_rounding("resf")

pytestmark = pytest.mark.template


@pytest.fixture(scope="module")
def out1(tmp_path_factory):
    return str(tmp_path_factory.mktemp("run1") / "out")


@pytest.fixture(scope="module")
def run1(out1):
    text, ws, sec, warns = C.run_template(PATH, out1, False)
    print("\nrc_unobscured: %.1f s in Python (MATLAB: %.1f s); strict machine: %s"
          % (sec, C.ref_seconds(SCRIPT), d5_cases.strict()))
    return text, ws, sec, warns


def test_printed_text_equals_matlabs(run1, out1):
    text = run1[0]
    py = C.norm_text(text, out1)
    ref = C.norm_text(C.ref_text(SCRIPT), "")
    assert len(ref) > 15 and not any("Warning" in x for x in ref)
    C.text_same(py, ref, "rc_unobscured text")


def test_warnings_equal_matlabs(run1):
    # MATLAB's text holds graphics warnings only (dropped); the library's warnings of the two runs are compared
    C.warnings_same(run1[3], C.ref_text(SCRIPT), "rc_unobscured warnings")


def test_every_variable_equals_matlabs(run1, out1):
    ws = run1[1]
    ref = C.load_ws(SCRIPT)
    assert len(ref._fieldnames) > 15 and "scan" in ref._fieldnames
    C.ws_same(ws, ref, "rc_unobscured ws", skip=SKIP, solve_paths=SOLVE_PATHS, rounding=ROUNDING, here=out1)
    seen = C.round_seen(SCRIPT)
    print("\nrc_unobscured: numbers held to rounding that differ from MATLAB's: %d, the largest %.3g"
          % (len(seen), max(seen.values()) if seen else 0.0))


def test_saved_deck_equals_matlabs(run1, out1):
    C.deck_same(os.path.join(out1, "rc_unobscured.in"), os.path.join(C.ref_dir(SCRIPT), "rc_unobscured.in"),
                "rc_unobscured deck", solved_elts=SOLVED_ELTS, near_elts={3: d5_cases.ATOL_PUPIL})


def test_saved_spec_equals_matlabs(run1, out1):
    py = Telescope.load_spec(os.path.join(out1, "rc_unobscured.json")).spec
    ref = Telescope.load_spec(os.path.join(C.ref_dir(SCRIPT), "rc_unobscured.mat")).spec
    # load_spec rebuilds a telescope from the saved spec; the pupil, the apertures and rx_path are not restored
    # (FIXLIST A8), so both sides lack them: the two are compared as read back
    d5_cases.spec_equal_solved(py, ref, [], SOLVE_PATHS, "rc_unobscured saved spec")
    # and the saved files themselves, not only what load_spec keeps
    raw_py = specio.read_spec(os.path.join(out1, "rc_unobscured.json"))
    raw_ref = specio.read_spec(os.path.join(C.ref_dir(SCRIPT), "rc_unobscured.mat"))
    near_paths = list(d5_cases.engine_paths(raw_py)) + list(d5_cases._ap_paths(raw_py, raw_ref))
    d5_cases.spec_equal_solved(raw_py, raw_ref, near_paths, SOLVE_PATHS, "rc_unobscured saved spec (raw)")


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


def test_figures_write_the_pictures_of_matlabs_record(tmp_path):
    out = str(tmp_path / "fig")
    text, ws, _sec, _w = C.run_template(PATH, out, True)
    assert C.figures_exist(SCRIPT, out) == ["rc_unobscured_layout.png", "rc_unobscured_wfe.png"]
    assert "skipped (" not in text and "[8] WFE field map:" in text and "orthographic layout:" in text
    assert "f1" not in ws and "f2" not in ws and "p1" in ws and "p2" in ws


# --- the branches the default run does not take (SPEC FIXES_D5_T_review, T3): no engine, a stand-in telescope ---------
def _run_fake(tmp_path, capsys, figures=False, raises=None, opt_before=(2e-6, 1e-6, 1e-6), clip_ok=True, **kw):
    mod = C.load_template(PATH)
    fake = C.fake_telescope(wfe=(1e-8,), opt_before=opt_before, names=("M1", "M2", "FP"), clip_ok=clip_ok,
                            raises=raises)
    mod.Telescope = fake
    ws = mod.main(str(tmp_path / "o"), figures=figures, **kw)
    return ws, capsys.readouterr().out.split("\n"), fake


@pytest.mark.parametrize("empty", [None, [], ()])
def test_an_empty_off_axis_is_matlabs_empty_and_means_auto(tmp_path, capsys, empty):
    ws, lines, fake = _run_fake(tmp_path, capsys, OFF_AXIS_M=empty)
    assert ws["why"] == "auto: minimum to clear the secondary shadow" and ws["d"] == ws["dmin"]
    assert ws["OFF_AXIS_M"].size == 0
    assert not [k for name, _a, k in fake.log if name == "set_offaxis" and "dist" in k]       # no explicit distance


def test_an_off_axis_number_above_the_minimum_is_used_and_below_it_is_bumped(tmp_path, capsys):
    ws, _lines, fake = _run_fake(tmp_path, capsys, OFF_AXIS_M=2.0)             # the stand-in's minimum is 1.0 m
    assert ws["why"] == "your choice (minimum to clear = 1.00 D)"
    assert [k["dist"] for name, _a, k in fake.log if name == "set_offaxis" and "dist" in k] == [2.0]
    ws, _lines, _fake = _run_fake(tmp_path, capsys, OFF_AXIS_M=0.5)
    assert ws["why"] == "** 0.50 D requested < 1.00 D minimum -> bumped to minimum"


def test_a_lost_field_in_the_balance_is_skipped_by_matlabs_max(tmp_path, capsys):
    # resf.wfe_before = [NaN, 2e-6, 1e-6]: MATLAB's max skips the NaN (Python's max returns it)
    nan = float("nan")
    ws, lines, _fake = _run_fake(tmp_path, capsys, opt_before=(nan, 2e-6, 1e-6))
    assert ws["wfe_fb"] == pytest.approx(2e-6 / 633e-9)
    assert any(x.startswith("    worst-field WFE  3.160 -> ") for x in lines), lines


def test_an_obscured_design_is_an_error_even_under_python_dash_O(tmp_path):
    # MATLAB's assert is an error always; Python's `assert` statement is dropped by `python -O`
    code = ("import sys\n"
            "sys.path.insert(0, sys.argv[1])\n"
            "import where\n"                                   # the child needs the package's folder too
            "sys.path.insert(0, where.SRC)\n"
            "import d5t_common as C\n"
            "mod = C.load_template(sys.argv[2])\n"
            "mod.Telescope = C.fake_telescope(clip_ok=False, names=('M1', 'M2', 'FP'))\n"
            "try:\n"
            "    mod.main(sys.argv[3], figures=False)\n"
            "except RuntimeError as e:\n"
            "    print('RAISED', e)\n"
            "else:\n"
            "    print('NO ERROR')\n")
    r = subprocess.run([sys.executable, "-O", "-B", "-c", code, os.path.dirname(os.path.abspath(__file__)), PATH,
                        str(tmp_path / "o")], capture_output=True, text=True)
    assert "RAISED design is obscured -- increase OFF_AXIS_M" in r.stdout, r.stdout + r.stderr[-1500:]


def test_a_figure_that_fails_leaves_its_name_out_of_the_workspace(tmp_path, capsys):
    ws, lines, _fake = _run_fake(tmp_path, capsys, figures=True, raises={"view_field_map": RuntimeError("no map")})
    assert "[8] WFE map skipped (no map)" in lines
    assert "p1" not in ws and ws["p2"].endswith("rc_unobscured_layout.png")      # MATLAB sets p1 after f1 exists
