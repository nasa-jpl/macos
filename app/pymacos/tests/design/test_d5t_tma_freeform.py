"""Step D5, closing check: the template `tma_freeform` run whole in Python beside what MATLAB made of it
(`ref/d5/templates/tma_freeform/`, SPEC_D5_T part T2).  Comparisons are exact where `d5_cases.strict()` is True."""
import os
import subprocess
import sys

import pytest

import d5_cases
import d5t_common as C
from pymacos.design.telescope import Telescope, specio

SCRIPT = "tma_freeform"
PATH = C.template_path(SCRIPT)
# what MATLAB's workspace holds that cannot be compared: the template's own folder, the files in it (their names
# differ: .mat in MATLAB, .json in Python) and the figure handles; the other paths (rxfile, p1, p2, p3) are compared
# with the folder written <HERE>
SKIP = ("exdir", "matfile", "f1", "f2", "f3")
# the spec keys a solve made (used only where the engine is not MATLAB's bit for bit)
SOLVE_PATHS = [("elt", i, k) for i in (0, 1, 2) for k in ("Kr", "Kc", "Vpt", "psi", "pole", "nrm")]
SOLVE_PATHS += [("elt", i, "freeform", "coef") for i in (1, 2)]
SOLVE_PATHS_LOAD = [p for p in SOLVE_PATHS if "freeform" not in p]    # load_spec does not keep the freeform
SOLVED_ELTS = {1, 2, 3}
# held to rounding (d5t_common.RTOL_ROUND), the numbers made by a least-squares FIT over the rays of a wavefront (T8 of
# FIXES_D5_T_round2) and the angles ruled (an arccosine); the names this template makes of those kinds:
#   scan.wfe                realize_apertures: the wfe of a scan
#   r0.<..>, rf.<..>        optimize / optimize_freeform: the chief-ray angles and focal ratios (SOLVE_ROUNDING_FIELDS)
# (w_conic, w_free are the optimizer's own merit, no fit over a wavefront.  Every other number stays exact.)
ROUNDING = ("scan.wfe",) + C.solve_rounding("r0", "rf")
# names the optimizers made (used only where the engine is not MATLAB's bit for bit)
SOLVED_NAMES = ("w_conic", "w_free") + C.solve_fields("r0", "rf")

pytestmark = pytest.mark.template


@pytest.fixture(scope="module")
def out1(tmp_path_factory):
    return str(tmp_path_factory.mktemp("run1") / "out")


@pytest.fixture(scope="module")
def run1(out1):
    text, ws, sec, warns = C.run_template(PATH, out1, False)
    print("\ntma_freeform: %.1f s in Python (MATLAB: %.1f s); strict machine: %s"
          % (sec, C.ref_seconds(SCRIPT), d5_cases.strict()))
    return text, ws, sec, warns


def test_printed_text_equals_matlabs(run1, out1):
    text, _ws, _sec, _w = run1
    py = C.norm_text(text, out1)
    ref = C.norm_text(C.ref_text(SCRIPT), "")
    assert len(ref) > 10 and not any("Warning" in x for x in ref)
    C.text_same(py, ref, "tma_freeform text")


def test_every_variable_equals_matlabs(run1, out1):
    _text, ws, _sec, _w = run1
    ref = C.load_ws(SCRIPT)
    assert "t" in ref._fieldnames and "scan" in ref._fieldnames
    ws = C.squeeze_like_loadmat(ws)         # MATLAB's record was read with squeeze_me
    C.ws_same(ws, ref, "tma_freeform ws", skip=SKIP, solved=SOLVED_NAMES, solve_paths=SOLVE_PATHS, rounding=ROUNDING,
              here=out1)
    seen = C.round_seen(SCRIPT)
    print("\ntma_freeform: numbers held to rounding that differ from MATLAB's: %d, the largest %.3g"
          % (len(seen), max(seen.values()) if seen else 0.0))


def test_saved_deck_equals_matlabs(run1, out1):
    C.deck_same(os.path.join(out1, "tma_freeform.in"), os.path.join(C.ref_dir(SCRIPT), "tma_freeform.in"),
                "tma_freeform deck", solved_elts=SOLVED_ELTS, near_elts={})


def test_saved_spec_equals_matlabs(run1, out1):
    py = Telescope.load_spec(os.path.join(out1, "tma_freeform.json")).spec
    ref = Telescope.load_spec(os.path.join(C.ref_dir(SCRIPT), "tma_freeform.mat")).spec
    # load_spec rebuilds a telescope from the saved spec; the pupil, the apertures and rx_path are not restored
    # (FIXLIST A8), so both sides lack them: the two are compared as read back
    d5_cases.spec_equal_solved(py, ref, [], SOLVE_PATHS_LOAD, "tma_freeform saved spec")
    # and the saved files themselves, not only what load_spec keeps
    raw_py = specio.read_spec(os.path.join(out1, "tma_freeform.json"))
    raw_ref = specio.read_spec(os.path.join(C.ref_dir(SCRIPT), "tma_freeform.mat"))
    near_paths = list(d5_cases.engine_paths(raw_py)) + list(d5_cases._ap_paths(raw_py, raw_ref))
    d5_cases.spec_equal_solved(raw_py, raw_ref, near_paths, SOLVE_PATHS, "tma_freeform saved spec (raw)")


def test_warnings_equal_matlabs(run1):
    _text, _ws, _sec, warns = run1
    C.warnings_same(warns, C.ref_text(SCRIPT), "tma_freeform")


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
    assert C.figures_exist(SCRIPT, out) == ["tma_freeform_fields.png", "tma_freeform_layout.png", "tma_freeform_wfe.png"]
    assert "skipped (" not in text and "per-field before/after" in text
    assert "f1" not in ws and "f2" not in ws and "f3" not in ws and "p1" in ws and "p2" in ws and "p3" in ws


# --- the branches the default run does not take (SPEC FIXES_D5_T_review, T3): no engine, a stand-in telescope ---------
def _run_fake(tmp_path, capsys, figures=False, raises=None, **fake_kw):
    mod = C.load_template(PATH)
    fake = C.fake_telescope(wfe=(1e-8,), names=("M1", "M2", "M3", "FP"), raises=raises, **fake_kw)
    mod.Telescope = fake
    out = str(tmp_path / "o")
    ws = mod.main(out, figures=figures)
    return ws, capsys.readouterr().out.split("\n"), out


def test_a_failed_field_scan_is_inside_the_same_try_as_the_map(tmp_path, capsys):
    # MATLAB: scan = t.realize_apertures(...) is the first statement of the try that draws the map: when it fails
    # the line `[6] WFE map skipped (...)` is printed, `scan` and `p1` are not set, and the script goes on
    ws, lines, out = _run_fake(tmp_path, capsys, raises={"realize_apertures": RuntimeError("boom")})
    assert "[6] WFE map skipped (boom)" in lines
    assert "scan" not in ws and "p1" not in ws
    assert "fov_lbl" in ws and ws["p2"].endswith("tma_freeform_fields.png") and ws["p3"].endswith("tma_freeform_layout.png")
    assert [x for x in lines if x.startswith("[7] saved:")] and os.path.isfile(ws["rxfile"])      # the run went on
    assert os.path.isfile(os.path.join(out, "tma_freeform.in"))


def test_a_lost_field_is_skipped_by_matlabs_max_and_printed_as_NaN(tmp_path, capsys):
    nan = float("nan")
    ws, lines, _out = _run_fake(tmp_path, capsys, opt_after=(nan, 6e-8, 4e-8), ff_after=(nan, nan, nan))
    # worst field of the three-conic result: the NaN is skipped; of the all-NaN freeform result: NaN
    assert any(x.startswith("    worst-field 0.0948 -> NaN waves  (NaNx) -> residual") for x in lines), \
        [x for x in lines if "worst-field" in x]
    assert ws["w_conic"][0] != ws["w_conic"][0] and any("+ freeform NaN waves" in x for x in lines)
