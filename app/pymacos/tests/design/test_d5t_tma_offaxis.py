"""Step D5, closing check: the template `tma_offaxis` run whole in Python beside what MATLAB made of it
(`ref/d5/templates/tma_offaxis/`, SPEC_D5_T).  Comparisons are exact where `d5_cases.strict()` is True."""
import os
import subprocess
import sys

import pytest

import d5_cases
import d5t_common as C
from pymacos.design.telescope import Telescope, specio

SCRIPT = "tma_offaxis"
NAME = "tma_offaxis"
PATH = os.path.join(C.TEMPLATES, NAME, SCRIPT + ".py")
# what MATLAB's workspace holds that cannot be compared: paths of the run's own folder (and the files in it, whose
# names the two sides write differently: .mat in MATLAB, .json in Python) and the figure handles; the other paths
# (rxfile, p1, p2) are compared with the folder written <HERE>
SKIP = ("exdir", "matfile", "f1", "f2")
# the solves made the Kr / Kc of the mirrors (used only where the engine is not MATLAB's bit for bit)
SOLVE_PATHS = [("elt", i, k) for i in range(3) for k in ("Kr", "Kc")]
SOLVED_ELTS = set(range(1, 3 + 1))
# held to rounding (d5t_common.RTOL_ROUND), the numbers made by a least-squares FIT over the rays of a wavefront (T8 of
# FIXES_D5_T_round2) and the angles ruled (an arccosine); the names this template makes of those kinds, each with the
# call that makes it:
#   wfe0, wfe_c, wfe_off, wfe_ax   wf_waves(t, LAM): the rms third output of Telescope.wavefront(), tilt fitted out
#   scan.wfe                       realize_apertures: the wfe of a scan
#   r2.<..>, resf.<..>             optimize(...): the chief-ray angles and focal ratios (SOLVE_ROUNDING_FIELDS)
# (wfe_fb, wfe_fa are the optimizer's own merit, no fit over a wavefront: not here.  Every other number stays exact.)
ROUNDING = ("wfe0", "wfe_c", "wfe_off", "wfe_ax", "scan.wfe") + C.solve_rounding("r2", "resf")

pytestmark = pytest.mark.template


@pytest.fixture(scope="module")
def out1(tmp_path_factory):
    return str(tmp_path_factory.mktemp("run1") / "out")


@pytest.fixture(scope="module")
def run1(out1):
    text, ws, sec, warns = C.run_template(PATH, out1, False)
    print("\ntma_offaxis: %.1f s in Python (MATLAB: 95.7 s); strict machine: %s" % (sec, d5_cases.strict()))
    return text, ws, sec, warns


def test_printed_text_equals_matlabs(run1, out1):
    text = run1[0]
    py = C.norm_text(text, out1)
    ref = C.norm_text(C.ref_text(SCRIPT), "")
    assert len(ref) > 15 and not any("Warning" in x for x in ref)
    C.text_same(py, ref, "tma_offaxis text")


def test_warnings_equal_matlabs(run1):
    # MATLAB's text holds graphics warnings only (dropped); the library's warnings of the two runs are compared
    C.warnings_same(run1[3], C.ref_text(SCRIPT), "tma_offaxis warnings")


def test_every_variable_equals_matlabs(run1, out1):
    ws = run1[1]
    ref = C.load_ws(SCRIPT)
    assert len(ref._fieldnames) > 15 and "scan" in ref._fieldnames
    C.ws_same(ws, ref, "tma_offaxis ws", skip=SKIP, solve_paths=SOLVE_PATHS, rounding=ROUNDING, here=out1)
    seen = C.round_seen(SCRIPT)
    print("\ntma_offaxis: numbers held to rounding that differ from MATLAB's: %d, the largest %.3g"
          % (len(seen), max(seen.values()) if seen else 0.0))


def test_saved_deck_equals_matlabs(run1, out1):
    C.deck_same(os.path.join(out1, "tma_offaxis.in"), os.path.join(C.ref_dir(SCRIPT), "tma_offaxis.in"),
                "tma_offaxis deck", solved_elts=SOLVED_ELTS, near_elts={4: d5_cases.ATOL_PUPIL})


def test_saved_spec_equals_matlabs(run1, out1):
    py = Telescope.load_spec(os.path.join(out1, "tma_offaxis.json")).spec
    ref = Telescope.load_spec(os.path.join(C.ref_dir(SCRIPT), "tma_offaxis.mat")).spec
    # load_spec rebuilds a telescope from the saved spec; the pupil, the apertures and rx_path are not restored
    # (FIXLIST A8), so both sides lack them: the two are compared as read back
    d5_cases.spec_equal_solved(py, ref, [], SOLVE_PATHS, "tma_offaxis saved spec")
    # and the saved files themselves, not only what load_spec keeps
    raw_py = specio.read_spec(os.path.join(out1, "tma_offaxis.json"))
    raw_ref = specio.read_spec(os.path.join(C.ref_dir(SCRIPT), "tma_offaxis.mat"))
    near_paths = list(d5_cases.engine_paths(raw_py)) + list(d5_cases._ap_paths(raw_py, raw_ref))
    d5_cases.spec_equal_solved(raw_py, raw_ref, near_paths, SOLVE_PATHS, "tma_offaxis saved spec (raw)")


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
    assert C.figures_exist(SCRIPT, out) == ["tma_offaxis_layout.png", "tma_offaxis_wfe.png"]
    assert "skipped (" not in text and "[8] WFE field map:" in text and "orthographic layout:" in text
    assert "f1" not in ws and "f2" not in ws and "p1" in ws and "p2" in ws


# --- the branches the default run does not take (SPEC FIXES_D5_T_review, T3): no engine, a stand-in telescope ---------
def _run_fake(tmp_path, capsys, figures=False, raises=None, opt_before=(2e-6, 1e-6, 1e-6), **kw):
    mod = C.load_template(PATH)
    mod.Telescope = C.fake_telescope(wfe=(1e-8,), opt_before=opt_before, names=("M1", "M2", "M3", "FP"), raises=raises)
    ws = mod.main(str(tmp_path / "o"), figures=figures, **kw)
    return ws, capsys.readouterr().out.split("\n")


def test_a_lost_field_is_skipped_by_matlabs_max_and_printed_as_NaN(tmp_path, capsys):
    nan = float("nan")
    par = C.load_template(PATH).PARAMS
    lam, fov = par["LAM"], par["FOV_ARCMIN"]
    # r2.wfe_before and resf.wfe_before both hold a lost field first: MATLAB's max skips it
    ws, lines = _run_fake(tmp_path, capsys, opt_before=(nan, 2e-6, 1e-6))
    assert ws["wfe_fb"] == pytest.approx(2e-6 / lam)
    assert any(x.startswith("[2] on-axis conic optimize: %.0f -> " % (2e-6 / lam)) for x in lines), \
        [x for x in lines if "[2]" in x]
    assert any(x.startswith("[5] +-%g' AREA (3x3): worst %.3f -> " % (fov, 2e-6 / lam)) for x in lines), \
        [x for x in lines if "[5]" in x]
    # all lost: MATLAB's max of an all-NaN vector is NaN, printed as NaN
    ws, lines = _run_fake(tmp_path, capsys, opt_before=(nan, nan))
    assert ws["wfe_fb"] != ws["wfe_fb"] and any("worst NaN -> " in x for x in lines), [x for x in lines if "[5]" in x]


def test_a_figure_that_fails_leaves_its_name_out_of_the_workspace(tmp_path, capsys):
    ws, lines = _run_fake(tmp_path, capsys, figures=True, raises={"view_orthoviews": RuntimeError("no view")})
    assert "    layout skipped (no view)" in lines
    assert ws["p1"].endswith("tma_offaxis_wfe.png") and "p2" not in ws          # MATLAB sets p2 after f2 exists
