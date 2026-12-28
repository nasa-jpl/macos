"""Step D5, closing check: the template `rc_onaxis` run whole in Python beside what MATLAB made of it
(`ref/d5/templates/rc_onaxis/`, SPEC_D5_T0).  Comparisons are exact where `d5_cases.strict()` is True."""
import os
import subprocess
import sys

import pytest

import d5_cases
import d5t_common as C
from pymacos.design.telescope import Telescope, specio

SCRIPT = "rc_onaxis"
PATH = C.template_path(SCRIPT)
# what MATLAB's workspace holds that cannot be compared: the template's own folder (and the files in it, whose
# names the two sides write differently: .mat in MATLAB, .json in Python) and the figure handles
SKIP = ("exdir", "rxfile", "matfile", "f1", "f2")
# a solve (dofs radius + conic) made the Kr and Kc of M1 and M2 (used only where the engine is not MATLAB's bit for bit)
SOLVE_PATHS = [("elt", i, k) for i in (0, 1) for k in ("Kr", "Kc")]
SOLVED_ELTS = {1, 2}
# held to rounding (d5t_common.RTOL_ROUND), the numbers made by a least-squares FIT over the rays of a wavefront (T8 of
# FIXES_D5_T_round2; MATLAB's backslash of a tall matrix is not reproduced to the last bit, ref/mlab/README.md); the
# names that this template makes of that kind, each with the call that makes it:
#   wfe0                    wf_waves(t, LAM): the rms third output of Telescope.wavefront(), tilt fitted out
#   scan.wfe, sb.wfe        realize_apertures: the wfe of a scan (the as-built RC; the field-balanced one)
#   w_rc, w_bal             scan.wfe, sb.wfe copied out
# Every other number stays exact (check_clipping's report `rep` and `eps_o` are no fit).
ROUNDING = ("wfe0", "scan.wfe", "sb.wfe", "w_rc", "w_bal")
# the printed text from stage [4] (the field balance, a solve) on holds numbers an optimizer made
SOLVED_FROM = r"^\[4\]"

pytestmark = pytest.mark.template


@pytest.fixture(scope="module")
def out1(tmp_path_factory):
    return str(tmp_path_factory.mktemp("rc_run1") / "out")


@pytest.fixture(scope="module")
def run1(out1):
    text, ws, sec, warns = C.run_template(PATH, out1, False)
    print("\nrc_onaxis: %.1f s in Python (MATLAB: %.1f s); strict machine: %s"
          % (sec, C.ref_seconds(SCRIPT), d5_cases.strict()))
    return text, ws, sec, warns


def test_printed_text_equals_matlabs(run1, out1):
    text = run1[0]
    py = C.norm_text(text, out1)
    ref = C.norm_text(C.ref_text(SCRIPT), "")
    assert len(ref) > 20 and not any("Warning" in x for x in ref)
    C.text_same(py, ref, "rc_onaxis text", solved_from=SOLVED_FROM)


def test_every_variable_equals_matlabs(run1):
    ws = run1[1]
    ref = C.load_ws(SCRIPT)
    assert "t" in ref._fieldnames and "scan" in ref._fieldnames and "rep" in ref._fieldnames
    C.ws_same(ws, ref, "rc_onaxis ws", skip=SKIP, solved=("w_bal", "dl_bal", "sb.wfe"), solve_paths=SOLVE_PATHS,
              rounding=ROUNDING)
    seen = C.round_seen(SCRIPT)
    print("\nrc_onaxis: numbers held to rounding that differ from MATLAB's: %d, the largest %.3g"
          % (len(seen), max(seen.values()) if seen else 0.0))


def test_saved_deck_equals_matlabs(run1, out1):
    C.deck_same(os.path.join(out1, "rc_onaxis.in"), os.path.join(C.ref_dir(SCRIPT), "rc_onaxis.in"),
                "rc_onaxis deck", solved_elts=SOLVED_ELTS, near_elts={3: d5_cases.ATOL_PUPIL})


def test_saved_spec_equals_matlabs(run1, out1):
    py = Telescope.load_spec(os.path.join(out1, "rc_onaxis.json")).spec
    ref = Telescope.load_spec(os.path.join(C.ref_dir(SCRIPT), "rc_onaxis.mat")).spec
    # load_spec rebuilds a telescope from the saved spec; the pupil, the apertures and rx_path are not restored
    # (FIXLIST A8), so both sides lack them: the two are compared as read back
    d5_cases.spec_equal_solved(py, ref, [], SOLVE_PATHS, "rc_onaxis saved spec")
    # and the saved files themselves, not only what load_spec keeps
    raw_py = specio.read_spec(os.path.join(out1, "rc_onaxis.json"))
    raw_ref = specio.read_spec(os.path.join(C.ref_dir(SCRIPT), "rc_onaxis.mat"))
    near_paths = list(d5_cases.engine_paths(raw_py)) + list(d5_cases._ap_paths(raw_py, raw_ref))
    d5_cases.spec_equal_solved(raw_py, raw_ref, near_paths, SOLVE_PATHS, "rc_onaxis saved spec (raw)")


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
    assert C.figures_exist(SCRIPT, out) == ["rc_onaxis_layout.png", "rc_onaxis_wfe.png"]      # both, not empty
    assert "skipped (" not in text and "WFE-vs-field figure" in text and "layout (YZ side view)" in text
    assert "ir" in ws and "ib" in ws and "f1" not in ws and "f2" not in ws
