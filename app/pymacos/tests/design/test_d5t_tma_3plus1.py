"""Step D5, closing check: the template `tma_3plus1` run whole in Python beside what MATLAB made of it
(`ref/d5/templates/tma_3plus1/`, SPEC_D5_T part T3).  Comparisons are exact where `d5_cases.strict()` is True."""
import os
import subprocess
import sys

import numpy as np
import pytest

import d5_cases
import d5t_common as C
from pymacos.design.telescope import Telescope, specio

SCRIPT = "tma_3plus1"
NAME = "tma_3plus1"
PATH = os.path.join(C.TEMPLATES, NAME, SCRIPT + ".py")
# what MATLAB's workspace holds that cannot be compared: paths of the run's own folder (and the files in it, whose
# names the two sides write differently: .mat in MATLAB, .json in Python) and the figure handle
SKIP = ("exdir", "rxfile", "matfile", "f1")
# the solves made the Kr / Kc of the mirrors (used only where the engine is not MATLAB's bit for bit)
SOLVE_PATHS = [("elt", i, k) for i in range(4) for k in ("Kr", "Kc")]
SOLVED_ELTS = set(range(1, 4 + 1))
# held to rounding (d5t_common.RTOL_ROUND), the numbers made by a least-squares FIT over the rays of a wavefront (T8 of
# FIXES_D5_T_round2) and the angles ruled (an arccosine); the names this template makes of those kinds:
#   rW, rA.wfe_axial        t.wavefront()'s rms third output, tilt fitted out (rA: tma_conic_recipe's on-axis rms)
#   pq.<PUPIL_FIT_FIELDS>   pupil_quality: the Zernike fit of the relayed pupil's surface and what is made from it
#   aoi.<AOI_ANGLE_FIELDS>  aoi_report: acosd of a scalar product
#   rb.<..>                 optimize: the chief-ray angles and focal ratios (SOLVE_ROUNDING_FIELDS)
# Every other number stays exact (rA.wfe_worst, rb.wfe_after are the optimizer's own merit).
ROUNDING = (("rW", "rA.wfe_axial") + C.pupil_fit_fields("pq") + C.aoi_angle_fields("aoi") + C.solve_rounding("rb"))

pytestmark = pytest.mark.template


@pytest.fixture(scope="module")
def out1(tmp_path_factory):
    return str(tmp_path_factory.mktemp("run1") / "out")


@pytest.fixture(scope="module")
def run1(out1):
    text, ws, sec, warns = C.run_template(PATH, out1, False)
    print("\ntma_3plus1: %.1f s in Python (MATLAB: %.1f s); strict machine: %s"
          % (sec, C.ref_seconds(SCRIPT), d5_cases.strict()))
    return text, ws, sec, warns


def test_printed_text_equals_matlabs(run1, out1):
    py = C.norm_text(run1[0], out1)
    ref = C.norm_text(C.ref_text(SCRIPT), "")
    # MATLAB prints this line when its figure succeeds; a Python run without figures (this one) prints none
    ref = [x for x in ref if x != "    layout: tma_3plus1_layout.png"]
    # a line that points to another script names the Python file (rule R11)
    ref = [x.replace("tma_3plus1_aoi_search.m", "tma_3plus1_aoi_search.py") for x in ref]
    assert len(ref) > 20 and not any("Warning" in x for x in ref)
    C.text_same(py, ref, "tma_3plus1 text")


def test_warnings_equal_matlabs(run1):
    # MATLAB's text holds graphics warnings only (dropped); the library's warnings of the two runs are compared
    C.warnings_same(run1[3], C.ref_text(SCRIPT), "tma_3plus1 warnings")


def test_every_variable_equals_matlabs(run1):
    ref = C.load_ws(SCRIPT)
    assert len(ref._fieldnames) > 20 and "pq" in ref._fieldnames and "aoi" in ref._fieldnames
    C.ws_same(run1[1], ref, "tma_3plus1 ws", skip=SKIP, solve_paths=SOLVE_PATHS, rounding=ROUNDING)
    seen = C.round_seen(SCRIPT)
    print("\ntma_3plus1: numbers held to rounding that differ from MATLAB's: %d, the largest %.3g"
          % (len(seen), max(seen.values()) if seen else 0.0))


def test_saved_deck_equals_matlabs(run1, out1):
    C.deck_same(os.path.join(out1, "tma_3plus1.in"), os.path.join(C.ref_dir(SCRIPT), "tma_3plus1.in"),
                "tma_3plus1 deck", solved_elts=SOLVED_ELTS, near_elts={6: d5_cases.ATOL_PUPIL})


def test_saved_spec_equals_matlabs(run1, out1):
    py = Telescope.load_spec(os.path.join(out1, "tma_3plus1.json")).spec
    ref = Telescope.load_spec(os.path.join(C.ref_dir(SCRIPT), "tma_3plus1.mat")).spec
    # load_spec rebuilds a telescope from the saved spec; the pupil, the apertures and rx_path are not restored
    # (FIXLIST A8), so both sides lack them: the two are compared as read back
    d5_cases.spec_equal_solved(py, ref, [], SOLVE_PATHS, "tma_3plus1 saved spec")
    # and the saved files themselves, not only what load_spec keeps
    raw_py = specio.read_spec(os.path.join(out1, "tma_3plus1.json"))
    raw_ref = specio.read_spec(os.path.join(C.ref_dir(SCRIPT), "tma_3plus1.mat"))
    near_paths = list(d5_cases.engine_paths(raw_py)) + list(d5_cases._ap_paths(raw_py, raw_ref))
    d5_cases.spec_equal_solved(raw_py, raw_ref, near_paths, SOLVE_PATHS, "tma_3plus1 saved spec (raw)")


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
    assert C.figures_exist(SCRIPT, out) == ["tma_3plus1_layout.png"]
    assert "skipped (" not in text and "    layout: tma_3plus1_layout.png" in text
    assert "f1" not in ws


# --- the branches the default run does not take (SPEC FIXES_D5_T_review, T3): no engine, stand-ins -----------------------
def _run_fake(tmp_path, pupil_quality, figures=False):
    mod = C.load_template(PATH)
    fake = C.fake_telescope(wfe=(1e-8,), names=("M1", "M2", "M3", "M4", "FP2"))
    mod.Telescope = fake
    mod.tma_conic_recipe = lambda **kw: (fake(), {"conics": np.array([-1.0, -2.0, -0.5]), "wfe_axial": 0.001})
    mod.aoi_report = lambda t, **kw: [{"aoi_spread_deg": float("nan")}, {"aoi_spread_deg": 13.5}]
    mod.pupil_quality = pupil_quality
    out = str(tmp_path / "o")
    ws = mod.main(out, figures=figures)
    return ws, out


def test_a_failed_pupil_quality_ends_the_run_with_the_files_written_and_no_pq(tmp_path, capsys):
    def boom(*a, **k):
        raise RuntimeError("pupil boom")
    ws, out = _run_fake(tmp_path, boom)
    lines = capsys.readouterr().out.split("\n")
    assert "[6] pupil_quality failed: pupil boom" in lines
    assert "pq" not in ws                                      # MATLAB: the failed try left no `pq`
    assert os.path.isfile(os.path.join(out, "tma_3plus1.in")) and os.path.isfile(os.path.join(out, "tma_3plus1.json"))
    assert [x for x in lines if x.startswith("[8] saved:")]
    # the AOI line: MATLAB's max skips the NaN spread; the rule R11 names the Python file
    assert "[7] worst AOI spread 13.5 deg -- OUT of the 15-deg preference on" in lines
    assert "    M1/M2 (f/1.2 parent; see tma_3plus1_aoi_search.py)." in lines


def test_a_working_pupil_quality_is_in_the_workspace_and_printed(tmp_path, capsys):
    ws, _out = _run_fake(tmp_path, lambda *a, **k: {"diameter": 0.01, "defocus": 0.001, "astig": [0.0005, -0.002]})
    lines = capsys.readouterr().out.split("\n")
    assert "pq" in ws
    assert "[6] relayed pupil: dia 10.0 mm, defocus +1.000 mm, astig 2.000 mm   (bare TMA: +0.7 / 1.1)" in lines
