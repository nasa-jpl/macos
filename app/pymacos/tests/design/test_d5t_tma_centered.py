"""Step D5, closing check: the template `tma_centered` run whole in Python beside what MATLAB made of it
(`ref/d5/templates/tma_centered/`, SPEC_D5_T).  Comparisons are exact where `d5_cases.strict()` is True."""
import os
import subprocess
import sys

import numpy as np
import pytest

import d5_cases
import d5t_common as C
from pymacos.design.telescope import Telescope, specio

SCRIPT = "tma_centered"
NAME = "tma_centered"
PATH = os.path.join(C.TEMPLATES, NAME, SCRIPT + ".py")
# what MATLAB's workspace holds that cannot be compared: paths of the run's own folder (and the files in it, whose
# names the two sides write differently: .mat in MATLAB, .json in Python) and the figure handles
SKIP = ("exdir", "rxfile", "matfile", "f1", "f2")
# the solves made the Kr / Kc of the mirrors (used only where the engine is not MATLAB's bit for bit)
SOLVE_PATHS = [("elt", i, k) for i in range(3) for k in ("Kr", "Kc")]
SOLVED_ELTS = set(range(1, 3 + 1))
# held to rounding (d5t_common.RTOL_ROUND), the numbers made by a least-squares FIT over the rays of a wavefront (T8 of
# FIXES_D5_T_round2; MATLAB's backslash of a tall matrix is not reproduced to the last bit, and which names differ
# moves from run to run, so every name of the kind is listed); the names this template makes of that kind:
#   dc.<FIT_FIELDS>, ds.<FIT_FIELDS>   wfe_field_diag after a fit: tilt, focus, astigmatism removed (rms and pv), z4, z56
#   rc.wfe_axial, rs.wfe_axial         tma_conic_recipe: t.wavefront()'s rms third output of the centered / section arm
#   scan.wfe                           realize_apertures: the wfe of a scan
# (rc.wfe_worst, rs.wfe_worst are the optimizer's own merit; `rms_raw`, `pv_raw` are no fit.  Every other number stays
# exact.)
ROUNDING = C.fit_fields("dc", "ds") + ("rc.wfe_axial", "rs.wfe_axial", "scan.wfe")

pytestmark = pytest.mark.template


@pytest.fixture(scope="module")
def out1(tmp_path_factory):
    return str(tmp_path_factory.mktemp("run1") / "out")


@pytest.fixture(scope="module")
def run1(out1):
    text, ws, sec, warns = C.run_template(PATH, out1, False)
    print("\ntma_centered: %.1f s in Python (MATLAB: %.1f s); strict machine: %s"
          % (sec, C.ref_seconds(SCRIPT), d5_cases.strict()))
    return text, ws, sec, warns


def test_printed_text_equals_matlabs(run1, out1):
    text = run1[0]
    py = C.norm_text(text, out1)
    ref = C.norm_text(C.ref_text(SCRIPT), "")
    # MATLAB prints this line when its figures succeed; a Python run without figures (this one) prints none
    ref = [x for x in ref if x != "    figures: tma_centered_wfe.png + tma_centered_layout.png"]
    assert len(ref) > 30 and not any("Warning" in x for x in ref)
    C.text_same(py, ref, "tma_centered text")


def test_warnings_equal_matlabs(run1):
    # MATLAB's text holds graphics warnings only (dropped); the library's warnings of the two runs are compared
    C.warnings_same(run1[3], C.ref_text(SCRIPT), "tma_centered warnings")


def test_every_variable_equals_matlabs(run1):
    ws = run1[1]
    ref = C.load_ws(SCRIPT)
    assert len(ref._fieldnames) > 15 and "tc" in ref._fieldnames and "ds" in ref._fieldnames
    C.ws_same(ws, ref, "tma_centered ws", skip=SKIP, solve_paths=SOLVE_PATHS, rounding=ROUNDING)
    seen = C.round_seen(SCRIPT)
    print("\ntma_centered: numbers held to rounding that differ from MATLAB's: %d, the largest %.3g"
          % (len(seen), max(seen.values()) if seen else 0.0))
    for k, v in sorted(seen.items()):
        print("   differs by %.3g: %s" % (v, k))


def test_saved_deck_equals_matlabs(run1, out1):
    C.deck_same(os.path.join(out1, "tma_centered.in"), os.path.join(C.ref_dir(SCRIPT), "tma_centered.in"),
                "tma_centered deck", solved_elts=SOLVED_ELTS, near_elts={4: d5_cases.ATOL_PUPIL})


def test_saved_spec_equals_matlabs(run1, out1):
    py = Telescope.load_spec(os.path.join(out1, "tma_centered.json")).spec
    ref = Telescope.load_spec(os.path.join(C.ref_dir(SCRIPT), "tma_centered.mat")).spec
    # load_spec rebuilds a telescope from the saved spec; the pupil, the apertures and rx_path are not restored
    # (FIXLIST A8), so both sides lack them: the two are compared as read back
    d5_cases.spec_equal_solved(py, ref, [], SOLVE_PATHS, "tma_centered saved spec")
    # and the saved files themselves, not only what load_spec keeps
    raw_py = specio.read_spec(os.path.join(out1, "tma_centered.json"))
    raw_ref = specio.read_spec(os.path.join(C.ref_dir(SCRIPT), "tma_centered.mat"))
    near_paths = list(d5_cases.engine_paths(raw_py)) + list(d5_cases._ap_paths(raw_py, raw_ref))
    d5_cases.spec_equal_solved(raw_py, raw_ref, near_paths, SOLVE_PATHS, "tma_centered saved spec (raw)")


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
    assert C.figures_exist(SCRIPT, out) == ["tma_centered_layout.png", "tma_centered_wfe.png"]
    assert "skipped (" not in text and "    figures: tma_centered_wfe.png + tma_centered_layout.png" in text
    assert "f1" not in ws and "f2" not in ws


# --- the branches the default run does not take (SPEC FIXES_D5_T_review, T3): no engine, stand-ins -----------------------
def test_a_ladder_with_every_field_lost_prints_NaN(tmp_path, capsys):
    nan = float("nan")
    mod = C.load_template(PATH)
    fake = C.fake_telescope(wfe=(1e-8,), names=("M1", "M2", "M3", "FP"))
    mod.Telescope = fake
    mod.tma_conic_recipe = lambda **kw: (fake(), {"wfe_axial": 0.01, "wfe_worst": 0.02, "decenter": 1.5})
    diag = {"rms_tilt": np.array([nan, 0.1, 0.2]), "rms_focus": np.array([nan, nan, nan]),
            "rms_astig": np.array([nan, nan, nan])}
    mod.wfe_field_diag = lambda t, F, **kw: diag
    ws = mod.main(str(tmp_path / "o"), figures=False)
    lines = capsys.readouterr().out.split("\n")
    row = [x for x in lines if x.startswith(" CENTERED (obscured)")][0]
    # MATLAB's max skips the NaN of the tilt column (0.2) and gives NaN for a column with no field left, printed NaN
    assert row.split()[-4:] == ["0.0200", "0.2000", "NaN", "NaN"], row
    assert ws["nblk"] == 0 and os.path.isfile(ws["rxfile"])
