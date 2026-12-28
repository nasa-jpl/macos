"""Step D5, closing check: the template `wf2_freeform` run whole in Python beside what MATLAB made of it
(`ref/d5/templates/wf2_freeform/`, SPEC_D5_T part T2).  Comparisons are exact where `d5_cases.strict()` is True."""
import os
import subprocess
import sys

import numpy as np
import pytest

import d5_cases
import d5t_common as C
from pymacos.design.telescope import Telescope, specio

SCRIPT = "wf2_freeform"
PATH = C.template_path(SCRIPT)
# what MATLAB's workspace holds that cannot be compared: the template's own folder, the files in it (their names
# differ: .mat in MATLAB, .json in Python) and the figure handles (mk is a function handle, not in `ws`); the other
# paths (rxfile, p1, p2, p3) are compared with the folder written <HERE>
SKIP = ("exdir", "matfile", "f1", "f2", "f3", "mk")
# the spec keys a solve made (used only where the engine is not MATLAB's bit for bit)
SOLVE_PATHS = [("elt", i, k) for i in (0, 1) for k in ("Kr", "Kc")]
SOLVE_PATHS += [("elt", 1, "freeform", "coef")]
SOLVE_PATHS_LOAD = [p for p in SOLVE_PATHS if "freeform" not in p]    # load_spec does not keep the freeform
SOLVED_ELTS = {1, 2}
# held to rounding (d5t_common.RTOL_ROUND), the numbers made by a least-squares FIT over the rays of a wavefront (T8 of
# FIXES_D5_T_round2) and the angles ruled (an arccosine); the names this template makes of those kinds:
#   scan.wfe                realize_apertures: the wfe of a scan
#   w_rc, w_conic, w_free   field_scan: each element made by wf_waves(t, LAM) (Telescope.wavefront's rms, tilt fitted
#                           out) at a biased field
#   rc2.<..>, rf2.<..>      optimize / optimize_freeform: the chief-ray angles and focal ratios (SOLVE_ROUNDING_FIELDS)
# (w_edge_conic, w_edge_free are the optimizer's own merit; r_conic, r_free are elements of the field list.  Every other
# number stays exact.)
ROUNDING = ("scan.wfe", "w_rc", "w_conic", "w_free") + C.solve_rounding("rc2", "rf2")
# names the optimizers made (used only where the engine is not MATLAB's bit for bit)
SOLVED_NAMES = ("w_conic", "w_free", "w_edge_conic", "w_edge_free", "r_conic", "r_free") + C.solve_fields("rc2", "rf2")

pytestmark = pytest.mark.template


@pytest.fixture(scope="module")
def out1(tmp_path_factory):
    return str(tmp_path_factory.mktemp("run1") / "out")


@pytest.fixture(scope="module")
def run1(out1):
    text, ws, sec, warns = C.run_template(PATH, out1, False)
    print("\nwf2_freeform: %.1f s in Python (MATLAB: %.1f s); strict machine: %s"
          % (sec, C.ref_seconds(SCRIPT), d5_cases.strict()))
    return text, ws, sec, warns


def test_printed_text_equals_matlabs(run1, out1):
    text, _ws, _sec, _w = run1
    py = C.norm_text(text, out1)
    ref = C.norm_text(C.ref_text(SCRIPT), "")
    assert len(ref) > 10 and not any("Warning" in x for x in ref)
    C.text_same(py, ref, "wf2_freeform text")


def test_every_variable_equals_matlabs(run1, out1):
    _text, ws, _sec, _w = run1
    ref = C.load_ws(SCRIPT)
    assert "t" in ref._fieldnames and "scan" in ref._fieldnames
    ws = C.squeeze_like_loadmat(ws)         # MATLAB's record was read with squeeze_me
    C.ws_same(ws, ref, "wf2_freeform ws", skip=SKIP, solved=SOLVED_NAMES, solve_paths=SOLVE_PATHS, rounding=ROUNDING,
              here=out1)
    seen = C.round_seen(SCRIPT)
    print("\nwf2_freeform: numbers held to rounding that differ from MATLAB's: %d, the largest %.3g"
          % (len(seen), max(seen.values()) if seen else 0.0))


def test_saved_deck_equals_matlabs(run1, out1):
    C.deck_same(os.path.join(out1, "wf2_freeform.in"), os.path.join(C.ref_dir(SCRIPT), "wf2_freeform.in"),
                "wf2_freeform deck", solved_elts=SOLVED_ELTS, near_elts={})


def test_saved_spec_equals_matlabs(run1, out1):
    py = Telescope.load_spec(os.path.join(out1, "wf2_freeform.json")).spec
    ref = Telescope.load_spec(os.path.join(C.ref_dir(SCRIPT), "wf2_freeform.mat")).spec
    # load_spec rebuilds a telescope from the saved spec; the pupil, the apertures and rx_path are not restored
    # (FIXLIST A8), so both sides lack them: the two are compared as read back
    d5_cases.spec_equal_solved(py, ref, [], SOLVE_PATHS_LOAD, "wf2_freeform saved spec")
    # and the saved files themselves, not only what load_spec keeps
    raw_py = specio.read_spec(os.path.join(out1, "wf2_freeform.json"))
    raw_ref = specio.read_spec(os.path.join(C.ref_dir(SCRIPT), "wf2_freeform.mat"))
    near_paths = list(d5_cases.engine_paths(raw_py)) + list(d5_cases._ap_paths(raw_py, raw_ref))
    d5_cases.spec_equal_solved(raw_py, raw_ref, near_paths, SOLVE_PATHS, "wf2_freeform saved spec (raw)")


def test_warnings_equal_matlabs(run1):
    _text, _ws, _sec, warns = run1
    C.warnings_same(warns, C.ref_text(SCRIPT), "wf2_freeform")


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
    assert C.figures_exist(SCRIPT, out) == ["wf2_freeform_fieldcurve.png", "wf2_freeform_layout.png",
                                            "wf2_freeform_wfe.png"]
    assert "skipped (" not in text and "before/after field curve" in text
    assert "f1" not in ws and "f2" not in ws and "f3" not in ws and "p1" in ws and "p2" in ws and "p3" in ws


# --- the branches the default run does not take (SPEC FIXES_D5_T_review, T3) ----------------------------------------
def test_the_band_edge_is_found_from_the_best_field_that_is_not_lost():
    mod = C.load_template(PATH)
    nan = float("nan")
    fov = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
    # MATLAB: [~, c] = min(w) skips the NaN, the band that starts at the best field (3) runs to the end: 4.  Python's
    # argmin returned the NaN's index (0), where the band has no field: 0
    assert mod.dl_radius(np.array([nan, 0.5, 0.5, 0.03, 0.04]), fov, 0.07) == 4.0
    assert mod.dl_radius(np.array([0.5, 0.5, 0.5, 0.5, 0.5]), fov, 0.07) == 0.0          # none in the band
    assert mod.dl_radius(np.array([0.01, 0.03, 0.5, 0.01, 0.01]), fov, 0.07) == 1.0       # the band is contiguous from the first best field


def test_matlabs_round_of_a_lost_ratio_is_NaN_not_an_error():
    mod = C.load_template(PATH)
    assert mod.matlab_round(2.5) == 3.0 and mod.matlab_round(-2.5) == -3.0 and mod.matlab_round(0.49) == 0.0
    assert mod.matlab_round(float("nan")) != mod.matlab_round(float("nan"))
    assert mod.matlab_round(float("inf")) == float("inf")


def _run_fake(tmp_path, capsys, figures=False, raises=None, **fake_kw):
    mod = C.load_template(PATH)
    mod.Telescope = C.fake_telescope(wfe=(1e-8,), names=("M1", "M2", "FP"), raises=raises, **fake_kw)
    ws = mod.main(str(tmp_path / "o"), figures=figures)
    return ws, capsys.readouterr().out.split("\n")


def test_a_lost_edge_field_prints_NaN_and_ranks_with_matlabs_max(tmp_path, capsys):
    nan = float("nan")
    # the freeform result at the edge field is lost: MATLAB's max(NaN, eps) is eps, so the ratio is conic/eps
    ws, lines = _run_fake(tmp_path, capsys, opt_after=(5e-8, 6e-8, 4e-8), ff_after=(5e-8, 6e-8, nan))
    assert ws["w_edge_free"] != ws["w_edge_free"] and ws["w_edge_conic"] == pytest.approx(4e-8 / 633e-9)
    ratio = ws["w_edge_conic"] / np.finfo(float).eps
    line = [x for x in lines if x.startswith("[4] single off-axis field")][0]
    assert line.endswith("freeform NaN waves  (%dx, residual)" % round(ratio)), line


def test_a_failed_field_scan_is_inside_the_same_try_as_the_map(tmp_path, capsys):
    ws, lines = _run_fake(tmp_path, capsys, raises={"realize_apertures": RuntimeError("boom")})
    assert "[5] WFE map skipped (boom)" in lines
    assert "scan" not in ws and "p1" not in ws and "p2" in ws and "p3" in ws and os.path.isfile(ws["rxfile"])
