"""Step D5, closing check: the template `example_tma_widefield` run whole in Python beside what MATLAB made of it
(`ref/d5/templates/example_tma_widefield/`, SPEC_D5_T).  Comparisons are exact where `d5_cases.strict()` is True."""
import os
import subprocess
import sys

import pytest

import d5_cases
import d5t_common as C
from pymacos.design.telescope import Telescope, specio

SCRIPT = "example_tma_widefield"
NAME = "tma_widefield"
PATH = os.path.join(C.TEMPLATES, NAME, SCRIPT + ".py")
# what MATLAB's workspace holds that cannot be compared: paths of the run's own folder (and the files in it, whose
# names the two sides write differently: .mat in MATLAB, .json in Python) and the figure handle
SKIP = ("exdir", "fig", "png")
# the solves made the Kr / Kc of the mirrors (used only where the engine is not MATLAB's bit for bit): the TMA has
# three solved mirrors, the RC two (`SOLVE_PATHS` serves the variables of both)
SOLVE_RC = [("elt", i, k) for i in range(2) for k in ("Kr", "Kc")]
SOLVE_TMA = [("elt", i, k) for i in range(3) for k in ("Kr", "Kc")]
SOLVE_PATHS = SOLVE_TMA
SOLVED_RC = {1, 2}
SOLVED_TMA = {1, 2, 3}

pytestmark = pytest.mark.template

# held to rounding (T8 of FIXES_D5_T_round2): the angles and focal ratios of the two solves, `acos` / `1/(2*tan(acos))`
# of a product (SOLVE_ROUNDING_FIELDS of res_rc and res_tma, made by optimize)
ROUNDING = C.solve_rounding("res_rc", "res_tma")

# the lines of MATLAB's text that Python's text differs from, by design: MATLAB's line -> Python's
KNOWN_DIFFERENCES = {"  saved: tma_widefield.{in,mat}, rc_widefield.{in,mat}":
                     "  saved: tma_widefield.{in,json}, rc_widefield.{in,json}"}


@pytest.fixture(scope="module")
def out1(tmp_path_factory):
    return str(tmp_path_factory.mktemp("run1") / "out")


@pytest.fixture(scope="module")
def run1(out1):
    text, ws, sec, warns = C.run_template(PATH, out1, False)
    print("\nexample_tma_widefield: %.1f s in Python (MATLAB: %.1f s); strict machine: %s"
          % (sec, C.ref_seconds(SCRIPT), d5_cases.strict()))
    return text, ws, sec, warns


def test_printed_text_equals_matlabs(run1, out1):
    text = run1[0]
    py = C.norm_text(text, out1)
    ref = C.norm_text(C.ref_text(SCRIPT), "")
    assert len(ref) > 15 and not any("Warning" in x for x in ref)
    # a KNOWN DIFFERENCE from MATLAB's text, as the figure lines are declared elsewhere: MATLAB's line names the
    # `.mat` files it wrote; Python writes `.json` and its line names those
    for matlab, python in KNOWN_DIFFERENCES.items():
        assert ref.count(matlab) == 1, matlab
        ref = [python if x == matlab else x for x in ref]
    assert "  saved: tma_widefield.{in,json}, rc_widefield.{in,json}" in py
    C.text_same(py, ref, "example_tma_widefield text")


def test_warnings_equal_matlabs(run1):
    # MATLAB's text holds graphics warnings only (dropped); the library's warnings of the two runs are compared
    C.warnings_same(run1[3], C.ref_text(SCRIPT), "example_tma_widefield warnings")


def test_every_variable_equals_matlabs(run1):
    ws = run1[1]
    ref = C.load_ws(SCRIPT)
    assert len(ref._fieldnames) > 15 and "res_tma" in ref._fieldnames
    # held to rounding: the angles and focal ratios of the two solves, `acos` / `1/(2*tan(acos(...)))` of a product
    # (SOLVE_ROUNDING_FIELDS of res_rc and res_tma, made by optimize); wf_rc and wf_tm are the optimizer's own merit
    # (no fit over a wavefront), every other number stays exact
    C.ws_same(ws, ref, "example_tma_widefield ws", skip=SKIP, solve_paths=SOLVE_PATHS, rounding=ROUNDING)
    seen = C.round_seen(SCRIPT)
    print("\nexample_tma_widefield: numbers held to rounding that differ from MATLAB's: %d, the largest %.3g"
          % (len(seen), max(seen.values()) if seen else 0.0))


def test_saved_tma_deck_equals_matlabs(run1, out1):
    # the TMA's three mirrors are solved; element 4 is the exit pupil's return (add_pupil)
    C.deck_same(os.path.join(out1, "tma_widefield.in"), os.path.join(C.ref_dir(SCRIPT), "tma_widefield.in"),
                "tma_widefield deck", solved_elts=SOLVED_TMA, near_elts={4: d5_cases.ATOL_PUPIL})


def _spec_pair(out1, name):
    py = Telescope.load_spec(os.path.join(out1, name + ".json")).spec
    ref = Telescope.load_spec(os.path.join(C.ref_dir(SCRIPT), name + ".mat")).spec
    raw_py = specio.read_spec(os.path.join(out1, name + ".json"))
    raw_ref = specio.read_spec(os.path.join(C.ref_dir(SCRIPT), name + ".mat"))
    return py, ref, raw_py, raw_ref


def test_saved_tma_spec_equals_matlabs(run1, out1):
    py, ref, raw_py, raw_ref = _spec_pair(out1, "tma_widefield")
    # load_spec rebuilds a telescope from the saved spec; the pupil, the apertures and rx_path are not restored
    # (FIXLIST A8), so both sides lack them: the two are compared as read back
    d5_cases.spec_equal_solved(py, ref, [], SOLVE_TMA, "tma_widefield saved spec")
    # and the saved files themselves, not only what load_spec keeps
    near_paths = list(d5_cases.engine_paths(raw_py)) + list(d5_cases._ap_paths(raw_py, raw_ref))
    d5_cases.spec_equal_solved(raw_py, raw_ref, near_paths, SOLVE_TMA, "tma_widefield saved spec (raw)")


def test_saved_rc_deck_equals_matlabs(run1, out1):
    C.deck_same(os.path.join(out1, "rc_widefield.in"), os.path.join(C.ref_dir(SCRIPT), "rc_widefield.in"),
                "rc_widefield deck", solved_elts=SOLVED_RC, near_elts={})


def test_saved_rc_spec_equals_matlabs(run1, out1):
    py, ref, raw_py, raw_ref = _spec_pair(out1, "rc_widefield")
    d5_cases.spec_equal_solved(py, ref, [], SOLVE_RC, "rc_widefield saved spec")
    near_paths = list(d5_cases.engine_paths(raw_py)) + list(d5_cases._ap_paths(raw_py, raw_ref))
    d5_cases.spec_equal_solved(raw_py, raw_ref, near_paths, SOLVE_RC, "rc_widefield saved spec (raw)")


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


def test_figures_write_the_picture_of_matlabs_record(tmp_path):
    out = str(tmp_path / "fig")
    text, ws, _sec, _w = C.run_template(PATH, out, True)
    assert C.figures_exist(SCRIPT, out) == ["tma_widefield_wfe.png"]
    assert "WFE-vs-field plot saved" in text and "skipped (" not in text and "fig" not in ws


# --- the branches the default run does not take (SPEC FIXES_D5_T_review, T3): no engine, a stand-in telescope ---------
def _run_fake(tmp_path, capsys, opt_after, **kw):
    mod = C.load_template(PATH)
    waves = tuple(w * 633e-9 for w in opt_after)
    fake = C.fake_telescope(opt_after=waves, opt_before=waves, names=("M1", "M2", "M3", "FP"))
    mod.Telescope = fake
    ws = mod.main(str(tmp_path / "o"), figures=False, **kw)
    return ws, capsys.readouterr().out.split("\n"), fake


def test_no_fields_prints_the_line_with_the_number_left_out(tmp_path, capsys):
    # MATLAB's fprintf(' ... (0 - %g arcmin)\n', max([])) prints the text with the empty field left out
    ws, lines, _fake = _run_fake(tmp_path, capsys, (), FIELDS_ARCMIN=[])
    assert " Stage 3 -- multi-field conic optimization (0 -  arcmin)" in lines, [x for x in lines if "Stage 3" in x]
    assert ws["FIELDS_ARCMIN"].size == 0 and ws["rc_field"] == 0.0 and ws["tma_field"] == 0.0
    assert ws["i"].size == 0                               # MATLAB: `for i = 1:numel(fld)` leaves an empty i


def test_a_scalar_field_list_and_a_lost_field(tmp_path, capsys):
    nan = float("nan")
    ws, lines, fake = _run_fake(tmp_path, capsys, (nan, 0.0948, 0.0632), FIELDS_ARCMIN=5)
    assert " Stage 3 -- multi-field conic optimization (0 - 5 arcmin)" in lines
    kw = [k for name, _a, k in fake.log if name == "optimize"]
    assert len(kw) == 2 and all(list(k["fields_arcmin"]) == [5.0] for k in kw)         # a list of one field
    row = [x for x in lines if "NaNx" in x]
    assert row and row[0].split() == ["0.0", "NaN", "NaN", "NaNx"], lines            # %10.4f and %5.1f print NaN as NaN
    # the lost field is not in the well-corrected range (NaN <= limit is false); the largest field that is: 2.0
    assert ws["rc_field"] == 2.0 and ws["tma_field"] == 2.0
