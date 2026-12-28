"""Step D5, closing check: the template `tma_onaxis` run whole in Python beside what MATLAB made of it
(`ref/d5/templates/tma_onaxis/`, SPEC_D5_T).  Comparisons are exact where `d5_cases.strict()` is True."""
import os
import subprocess
import sys

import pytest

import d5_cases
import d5t_common as C
from pymacos.design.telescope import Telescope, specio

SCRIPT = "tma_onaxis"
NAME = "tma_onaxis"
PATH = os.path.join(C.TEMPLATES, NAME, SCRIPT + ".py")
# what MATLAB's workspace holds that cannot be compared: paths of the run's own folder (and the files in it, whose
# names the two sides write differently: .mat in MATLAB, .json in Python) and the figure handle
SKIP = ("exdir", "rxfile", "matfile", "f1")
# the solves made the Kr / Kc of the mirrors (used only where the engine is not MATLAB's bit for bit)
SOLVE_PATHS = [("elt", i, k) for i in range(3) for k in ("Kr", "Kc")]
SOLVED_ELTS = set(range(1, 3 + 1))
# held to rounding (d5t_common.RTOL_ROUND), the numbers made by a least-squares FIT over the rays of a wavefront (T8 of
# FIXES_D5_T_round2) and the angles ruled (an arccosine); the names this template makes of those kinds:
#   wfe, wfe_f              wf_waves(ti / t3, LAM): the rms third output of Telescope.wavefront(), tilt fitted out
#                           (wfe is the sweep's vector, one element a bias)
#   r4.<SOLVE_ROUNDING_FIELDS>     optimize(...): the chief-ray angles and focal ratios, acos / tan of a product
ROUNDING = ("wfe", "wfe_f") + C.solve_rounding("r4")

pytestmark = pytest.mark.template


@pytest.fixture(scope="module")
def out1(tmp_path_factory):
    return str(tmp_path_factory.mktemp("run1") / "out")


@pytest.fixture(scope="module")
def run1(out1):
    text, ws, sec, warns = C.run_template(PATH, out1, False)
    print("\ntma_onaxis: %.1f s in Python (MATLAB: 42.4 s); strict machine: %s" % (sec, d5_cases.strict()))
    return text, ws, sec, warns


def test_printed_text_equals_matlabs(run1, out1):
    text = run1[0]
    py = C.norm_text(text, out1)
    ref = C.norm_text(C.ref_text(SCRIPT), "")
    # MATLAB prints this line when its figure succeeds; a Python run without figures (this one) prints none
    ref = [x for x in ref if x != "    layout: tma_onaxis_layout.png"]
    assert len(ref) > 15 and not any("Warning" in x for x in ref)
    C.text_same(py, ref, "tma_onaxis text")


def test_warnings_equal_matlabs(run1):
    # MATLAB's text holds graphics warnings only (dropped); the library's warnings of the two runs are compared
    C.warnings_same(run1[3], C.ref_text(SCRIPT), "tma_onaxis warnings")


def test_every_variable_equals_matlabs(run1):
    ws = run1[1]
    ref = C.load_ws(SCRIPT)
    assert len(ref._fieldnames) > 15 and "t3" in ref._fieldnames
    C.ws_same(ws, ref, "tma_onaxis ws", skip=SKIP, solve_paths=SOLVE_PATHS, rounding=ROUNDING)
    seen = C.round_seen(SCRIPT)
    print("\ntma_onaxis: numbers held to rounding that differ from MATLAB's: %d, the largest %.3g"
          % (len(seen), max(seen.values()) if seen else 0.0))


def test_saved_deck_equals_matlabs(run1, out1):
    C.deck_same(os.path.join(out1, "tma_onaxis.in"), os.path.join(C.ref_dir(SCRIPT), "tma_onaxis.in"),
                "tma_onaxis deck", solved_elts=SOLVED_ELTS, near_elts={4: d5_cases.ATOL_PUPIL})


def test_saved_spec_equals_matlabs(run1, out1):
    py = Telescope.load_spec(os.path.join(out1, "tma_onaxis.json")).spec
    ref = Telescope.load_spec(os.path.join(C.ref_dir(SCRIPT), "tma_onaxis.mat")).spec
    # load_spec rebuilds a telescope from the saved spec; the pupil, the apertures and rx_path are not restored
    # (FIXLIST A8), so both sides lack them: the two are compared as read back
    d5_cases.spec_equal_solved(py, ref, [], SOLVE_PATHS, "tma_onaxis saved spec")
    # and the saved files themselves, not only what load_spec keeps
    raw_py = specio.read_spec(os.path.join(out1, "tma_onaxis.json"))
    raw_ref = specio.read_spec(os.path.join(C.ref_dir(SCRIPT), "tma_onaxis.mat"))
    near_paths = list(d5_cases.engine_paths(raw_py)) + list(d5_cases._ap_paths(raw_py, raw_ref))
    d5_cases.spec_equal_solved(raw_py, raw_ref, near_paths, SOLVE_PATHS, "tma_onaxis saved spec (raw)")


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
    assert C.figures_exist(SCRIPT, out) == ["tma_onaxis_layout.png"]      # the picture MATLAB's record has, not empty
    assert "skipped (" not in text and "    layout: tma_onaxis_layout.png" in text
    assert "f1" not in ws


# --- the branches the default run does not take (SPEC FIXES_D5_T_review, T3): no engine, a stand-in telescope ---------
def _run_fake(tmp_path, capsys, wfe_waves, **kw):
    """`main` of the template in this process with `Telescope` replaced by a stand-in whose k-th wavefront is
    `wfe_waves[k]` waves (NaN: a lost field)."""
    mod = C.load_template(PATH)
    lam = 633e-9
    fake = C.fake_telescope(wfe=tuple(w * lam for w in wfe_waves), names=("M1", "M2", "M3", "FP"))
    mod.Telescope = fake
    ws = mod.main(str(tmp_path / "o"), figures=False, **kw)
    return ws, capsys.readouterr().out, fake


def test_a_lost_field_prints_NaN_and_is_ranked_by_matlabs_min(tmp_path, capsys):
    # two biases, the first one lost (NaN); DIFFRACTION_LIMIT 0 so that none qualifies and the fallback ranks them
    nan = float("nan")
    ws, out, fake = _run_fake(tmp_path, capsys, (nan, 0.06, 0.05), BIAS_SWEEP_ARCMIN=[3, 4], DIFFRACTION_LIMIT=0.0)
    lines = out.split("\n")
    row = [x for x in lines if x.strip().startswith("3.0 ")]
    assert row and row[0].split() == ["3.0", "NaN", "YES"], lines       # MATLAB's %10.4f prints a NaN as NaN
    assert any(x.startswith("[3] none reached the diffraction limit") for x in lines)
    # MATLAB's [~, pick] = min(wfe + 1e3*(~clr)) skips the NaN: the second bias is chosen, not the lost one
    assert ws["pick"] == 2 and ws["bias"] == 4.0
    assert "[3] RECOMMENDED bias = 4' (least bias that clears the FP and is best-effort)" in lines
    sets = [a[0] for name, a, _k in fake.log if name == "set_field_bias"]
    assert sets[-1] == 4.0                                                  # the deliverable was built at that bias
    assert ws["wfe"][0] != ws["wfe"][0] and ws["wfe"][1] == pytest.approx(0.06)


def test_a_scalar_bias_sweep_is_a_list_of_one(tmp_path, capsys):
    ws, out, _fake = _run_fake(tmp_path, capsys, (0.05, 0.05), BIAS_SWEEP_ARCMIN=3, DIFFRACTION_LIMIT=0.07)
    assert ws["nb"] == 1 and ws["BIAS_SWEEP_ARCMIN"].shape == (1,) and ws["bias"] == 3.0 and ws["pick"] == 1
    assert "[3] RECOMMENDED bias = 3' (least bias that clears the FP and is diffraction-limited)" in out.split("\n")
