"""Step D5, closing check: the template `tma_unobscured` run whole in Python beside what MATLAB made of it
(`ref/d5/templates/tma_unobscured/`, SPEC_D5_T).  Comparisons are exact where `d5_cases.strict()` is True.
The script reads the geometry file of `tma_unobscured_search`: the test gives it MATLAB's recorded `.mat`, so the
comparison does not depend on the Python search; one more test runs it on the `.json` the Python search wrote."""
import os
import subprocess
import sys

import numpy as np
import pytest

import d5_cases
import d5t_common as C
from pymacos.design.telescope import Telescope, specio

SCRIPT = "tma_unobscured"
NAME = "tma_unobscured"
PATH = os.path.join(C.TEMPLATES, NAME, SCRIPT + ".py")
GEOM_MAT = os.path.join(C.ref_dir(SCRIPT), "tma_unobscured_geometry.mat")
SEARCH_PATH = os.path.join(C.TEMPLATES, NAME, "tma_unobscured_search.py")
# what MATLAB's workspace holds that cannot be compared: paths of the run's own folder and of the files in it (their
# names differ: .mat in MATLAB, .json in Python), the two MATLAB function handles (`ladder`, `lprint`: recorded as
# their text; Python's are local functions), and the figure handles and the colorbar (`cb`, `f2`, `fg`: the
# figures are matplotlib's, not in `ws`)
SKIP = ("exdir", "gfile", "rxfile", "matfile", "ladder", "lprint", "cb", "f2", "fg")
# the solves made the Kr / Kc of the mirrors (used only where the engine is not MATLAB's bit for bit)
SOLVE_PATHS = [("elt", i, k) for i in range(4) for k in ("Kr", "Kc")]
SOLVED_ELTS = set(range(1, 3 + 1))      # the mirrors; the detector rows are in DETECTOR_ELTS
# held to rounding (d5t_common.RTOL_ROUND), the numbers made by a least-squares FIT over the rays of a wavefront (T8 of
# FIXES_D5_T_round2; MATLAB's backslash of a tall matrix is not reproduced to the last bit, and which names differ
# moves from run to run, so every name of the kind is listed) and the angles ruled (an arccosine); the names this
# template makes of those kinds, each with the call that makes it:
#   d0, d1, d2, d3, dr .<FIT_FIELDS>   wfe_field_diag after a fit (the ladder of [2] and of [3])
#   wt                                 the largest -tilt rms of the last ring, made from dr.rms_tilt
#   scan.wfe                           realize_apertures: the wfe of a scan
#   rf.<..>                            optimize_freeform: the chief-ray angles and focal ratios (SOLVE_ROUNDING_FIELDS)
# (`rms_raw`, `pv_raw` and w0 are no fit: not here; `rep` is geometry.  Every other number stays exact.)
ROUNDING = C.fit_fields("d0", "d1", "d2", "d3", "dr") + ("wt", "scan.wfe") + C.solve_rounding("rf")
# the single field [0 0] is a 1 x 2 row in MATLAB, read squeezed (a vector of 2) from the record
ROWS = tuple("%s.%s" % (d, f) for d in ("d0", "d1", "d2", "d3") for f in ("fields", "z56"))

pytestmark = pytest.mark.template

FIGURE_LINES = ("    figures: tma_unobscured_layout.png + tma_unobscured_fpmap.png",)


@pytest.fixture(scope="module")
def out1(tmp_path_factory):
    return str(tmp_path_factory.mktemp("run1") / "out")


@pytest.fixture(scope="module")
def run1(out1):
    text, ws, sec, warns = C.run_template(PATH, out1, False, geometry=GEOM_MAT)
    print("\n%s: %.1f s in Python (MATLAB: %.1f s); strict machine: %s"
          % (SCRIPT, sec, C.ref_seconds(SCRIPT), d5_cases.strict()))
    return text, ws, sec, warns


def _lines(run1, out1):
    py = C.norm_text(run1[0], out1)
    ref = [x for x in C.norm_text(C.ref_text(SCRIPT), "") if x not in FIGURE_LINES]
    assert len(ref) > 60 and not any("Warning" in x for x in ref)
    return py, ref


def _head(lines):
    return C.first_line_with(lines, "[2e] true FP")


# Everything printed from stage [2e] on follows from the detector that `align_focal_plane` fitted ([2e]'s own call):
# [3] traces the ladder on the aligned telescope, [4] clips it, [5] and [6] save and report it.  The one line that does
# not: the field-centre line of [2d] (`w0`, made from the ladder `d3` before the call) is printed before [2e].
NOT_DOWNSTREAM = ()


def test_printed_text_before_the_alignment_equals_matlabs(run1, out1):
    py, ref = _lines(run1, out1)
    assert _head(py) == _head(ref) > 10
    C.text_same(py[:_head(py)], ref[:_head(ref)], SCRIPT + " text up to stage [2e]")


def test_printed_text_from_the_alignment_agrees_to_the_ruling(run1, out1):
    py, ref = _lines(run1, out1)
    C.text_same_after_align(py[_head(py):], ref[_head(ref):], SCRIPT + " text from stage [2e]", exact=NOT_DOWNSTREAM)
    print("\n" + C.align_report(SCRIPT))


def test_warnings_equal_matlabs(run1):
    # MATLAB's text holds a graphics warning only (dropped): the Python run raises no library warning either
    assert C.matlab_warning_messages(C.ref_text(SCRIPT)) == []
    C.warnings_same(run1[3], C.ref_text(SCRIPT), SCRIPT + " warnings")


# the variables by when they are made.  BEFORE: stages [1] to [2d].  AFFECTED: made from, or holding, the detector
# that `align_focal_plane` placed (stage [2e]); AFTER_OK: the others of the later stages.
BEFORE = ("DIFFRACTION_LIMIT", "c", "g", "e", "k", "d0", "d1", "d2", "d3", "optF", "iM1", "rf", "w0")
AFFECTED = ("t", "fa", "dr", "wt", "scan", "rep", "rpt")
AFTER_OK = ("NGRID", "SPAN", "rr")
# `t` holds the detector; `fa` is the method's result; `dr`, `wt` (the FOV ladder of [3]) are traced on the aligned
# telescope; `scan` (realize_apertures of [4]) sizes the apertures on it; `rep` (the clearance) and `rpt` (the design
# report) read it.  `NGRID`, `SPAN`, `rr` are constants and the loop's last value: exact.
# the detector's element and what follows it in the saved files: FP_return (4), ExitPupil (5), FP (6), which
# `align_focal_plane` placed and `add_pupil` then measured from
DETECTOR_ELTS = {4: C.ATOL_AFTER_ALIGN, 5: C.ATOL_AFTER_ALIGN, 6: C.ATOL_AFTER_ALIGN}
# What the detector's place does NOT enter, inside the variables held to the after-alignment bound (T9 of
# FIXES_D5_T_round2; read from the MATLAB of the calls that make each struct; the detector is the last row of a struct
# array).  `fa` (align_focal_plane): `fields` is the field grid it was given and `map.thx_arcmin`, `map.thy_arcmin`
# are that grid sorted; `foci`, `fp_vpt`, `psi`, the tilt, the defocus, the sag and the blur ARE the detector's place.
# `rep` (check_clipping): the names and kinds, and the aperture and footprint radius of each mirror row (the rays that
# reach a mirror come before the detector).  `rpt` (design_report): the inputs it echoes (D_m, lambda_m,
# bias_arcmin, rings_arcmin), the obstructor text and the indices of the pupil's elements.  `scan`
# (realize_apertures): the field list, the wavelength and the metric it was given (its `wfe` and `aperture` are read
# on the aligned detector).
EXACT = ("fa.fields", "fa.map.thx_arcmin", "fa.map.thy_arcmin", "dr.fields", "dr.lambda", "scan.fields", "scan.lambda",
         "scan.metric", "rep.name", "rep.kind", "rpt.D_m", "rpt.lambda_m", "rpt.bias_arcmin", "rpt.rings_arcmin",
         "rpt.obstructors", "rpt.pupil.img_elt", "rpt.pupil.ep_elt", "rpt.pupil.fp_elt"
         ) + tuple("rep[%d].%s" % (i, f) for i in range(3) for f in ("ap_r", "foot_r", "margin"))       # M1, M2, M3
# and (the second review, 2026-12-27): a mirror row's margin (its aperture less its footprint); the report's f/# at M1
# and lambda/D (made from M1's radius, D and the wavelength); the report's angle-of-incidence rows of the mirrors
# before the last (only the last mirror's outgoing ray ends on the detector); the aperture rows of the mirrors
EXACT += ("rpt.fno_m1", "rpt.lamD_mas", "rpt.aoi[0]", "rpt.aoi[1]", "scan.aperture[0]", "scan.aperture[1]", "scan.aperture[2]")
# what a variable is, where its name does not say (tests/align_bounds.py, `atol_after_align`)
ALIGN_KIND = {'wt': 'wfe'}


def _ws_part(run1, keep, **kw):
    ref = C.load_ws(SCRIPT)
    skip = SKIP + tuple(n for n in ref._fieldnames if n not in keep)
    C.ws_same(C.squeeze_like_loadmat(C.squeeze_paths(run1[1], ROWS, (1, 2))), ref, SCRIPT + " ws", skip=skip, solve_paths=SOLVE_PATHS,
              rounding=ROUNDING, **kw)


def test_the_variable_groups_cover_the_record():
    ref = C.load_ws(SCRIPT)
    names = set(ref._fieldnames) - set(SKIP)
    assert names == set(BEFORE) | set(AFFECTED) | set(AFTER_OK)
    assert not (set(BEFORE) & set(AFFECTED)) and not (set(AFTER_OK) & set(AFFECTED)) \
        and not (set(BEFORE) & set(AFTER_OK))


def test_variables_before_align_focal_plane_equal_matlabs(run1):
    _ws_part(run1, BEFORE)
    seen = C.round_seen(SCRIPT)
    print("\n%s: numbers held to rounding that differ from MATLAB's: %d, the largest %.3g"
          % (SCRIPT, len(seen), max(seen.values()) if seen else 0.0))
    for k, v in sorted(seen.items()):
        print("   differs by %.3g: %s" % (v, k))


def test_variables_after_it_not_affected_equal_matlabs(run1):
    _ws_part(run1, AFTER_OK)


@pytest.mark.parametrize("name", AFFECTED)
def test_variables_downstream_of_align_focal_plane_agree_to_the_ruling(run1, name):
    _ws_part(run1, (name,), after_align=(name,), exact=EXACT,
                     align_kind={k: v for k, v in ALIGN_KIND.items() if k == name})
    print("\n" + C.align_report(SCRIPT))


DECK_MARKER = "             iElt=  4"            # the first element after the mirrors: the detector's Return
N_MIRRORS_ELTS = 3


def test_saved_deck_before_the_detector_equals_matlabs(run1, out1):
    # exact: the header and the solved mirrors (conics, radii, freeform coefficients); the rows the detector's place
    # enters (the Return, the exit pupil, the detector) are compared at the after-align bound in the next test
    C.deck_head_same(os.path.join(out1, SCRIPT + ".in"), os.path.join(C.ref_dir(SCRIPT), SCRIPT + ".in"), DECK_MARKER, SCRIPT + " deck header", 60)


def test_saved_spec_before_the_detector_equals_matlabs(run1, out1):
    py = Telescope.load_spec(os.path.join(out1, SCRIPT + ".json")).spec
    ref = Telescope.load_spec(os.path.join(C.ref_dir(SCRIPT), SCRIPT + ".mat")).spec
    raw_py = specio.read_spec(os.path.join(out1, SCRIPT + ".json"))
    raw_ref = specio.read_spec(os.path.join(C.ref_dir(SCRIPT), SCRIPT + ".mat"))
    for a, b, lab in ((py, ref, "saved spec"), (raw_py, raw_ref, "saved spec (raw)")):
        a2, b2 = C.spec_without(a, N_MIRRORS_ELTS), C.spec_without(b, N_MIRRORS_ELTS)
        assert len(a2["elt"]) == N_MIRRORS_ELTS == len(b2["elt"])
        near_paths = list(d5_cases._ap_paths(a2, b2))
        paths = [p for p in SOLVE_PATHS if p[1] < N_MIRRORS_ELTS]
        d5_cases.spec_equal_solved(a2, b2, near_paths, paths, SCRIPT + " " + lab)


def test_saved_deck_agrees_to_the_ruling_at_the_detector(run1, out1):
    C.deck_same_after_align(os.path.join(out1, SCRIPT + ".in"), os.path.join(C.ref_dir(SCRIPT), SCRIPT + ".in"),
                            SCRIPT + " deck", set(DETECTOR_ELTS))
    print("\n" + C.align_report(SCRIPT))


def test_saved_spec_agrees_to_the_ruling_at_the_detector(run1, out1):
    py = Telescope.load_spec(os.path.join(out1, SCRIPT + ".json")).spec
    ref = Telescope.load_spec(os.path.join(C.ref_dir(SCRIPT), SCRIPT + ".mat")).spec
    d5_cases.spec_equal_solved(py, ref, C.align_spec_paths(py), SOLVE_PATHS, SCRIPT + " saved spec")
    raw_py = specio.read_spec(os.path.join(out1, SCRIPT + ".json"))
    raw_ref = specio.read_spec(os.path.join(C.ref_dir(SCRIPT), SCRIPT + ".mat"))
    near_paths = C.align_spec_paths(raw_py) + list(d5_cases.engine_paths(raw_py)) \
        + list(d5_cases._ap_paths(raw_py, raw_ref))
    d5_cases.spec_equal_solved(raw_py, raw_ref, near_paths, SOLVE_PATHS, SCRIPT + " saved spec (raw)")


def test_report_file_equals_matlabs(run1, out1):
    py = C.file_lines(os.path.join(out1, SCRIPT + "_report.txt"))
    ref = C.file_lines(os.path.join(C.ref_dir(SCRIPT), SCRIPT + "_report.txt"))
    assert len(ref) > 30 and "==================== DESIGN REPORT ====================" in ref
    # design_report reads the aligned telescope and `align=fa`: the numbers follow from the detector's place
    C.text_same_after_align(py, ref, SCRIPT + " report file")
    print("\n" + C.align_report(SCRIPT))


def test_unknown_override_missing_geometry_and_nonempty_out(tmp_path):
    code = ("import importlib.util, sys\n"
            "s = importlib.util.spec_from_file_location('t', sys.argv[1]); m = importlib.util.module_from_spec(s)\n"
            "s.loader.exec_module(m)\n"
            "try:\n    m.main(sys.argv[2], NO_SUCH_PARAMETER=1)\nexcept TypeError as e:\n    print('TypeError', e)\n"
            "else:\n    print('NO ERROR')\n"
            "try:\n    m.main(sys.argv[2])\nexcept RuntimeError as e:\n    print('RuntimeError', e)\n"
            "else:\n    print('NO ERROR')\n")
    x = str(tmp_path / "x")
    r = subprocess.run([sys.executable, "-B", "-c", code, PATH, x], capture_output=True, text=True)
    lines = r.stdout.splitlines()
    assert lines[0].startswith("TypeError") and "NO_SUCH_PARAMETER" in lines[0], r.stdout + r.stderr
    # the geometry file is required (the output folder must be new): the message names the file wanted and the
    # script that writes it
    assert lines[1] == ("RuntimeError run tma_unobscured_search.py first, then pass the file it wrote "
                        "(tma_unobscured_geometry.json): geometry=FILE (--geometry FILE)."), r.stdout + r.stderr
    assert not os.path.exists(x) or not os.listdir(x)      # refused before any work
    full = tmp_path / "full"
    full.mkdir()
    (full / "keep.txt").write_text("x")
    r = subprocess.run([sys.executable, "-B", PATH, "--out", str(full), "--geometry", GEOM_MAT],
                       capture_output=True, text=True)
    assert r.returncode == 2 and len(r.stderr.strip().splitlines()) == 1, r.stderr
    assert sorted(os.listdir(full)) == ["keep.txt"]
    r = subprocess.run([sys.executable, "-B", PATH], capture_output=True, text=True)       # --out is required
    assert r.returncode == 2
    # no --geometry on the command line: the file wanted and the script that writes it, not argparse's usage error
    r = subprocess.run([sys.executable, "-B", PATH, "--out", str(tmp_path / "z")], capture_output=True, text=True)
    assert r.returncode == 2 and "tma_unobscured_geometry.json" in r.stderr and "tma_unobscured_search.py" in r.stderr \
        and "usage:" not in r.stderr, r.stderr
    assert not os.path.exists(tmp_path / "z")
    # a --geometry that is not there: MATLAB's message
    r = subprocess.run([sys.executable, "-B", PATH, "--out", str(tmp_path / "y"), "--geometry",
                        str(tmp_path / "none.json")], capture_output=True, text=True)
    assert r.returncode != 0 and "run tma_unobscured_search.py first (no " in r.stderr, r.stderr


def test_figures_write_the_pictures_of_matlabs_record(tmp_path):
    out = str(tmp_path / "fig")
    text, ws, _sec, _w = C.run_template(PATH, out, True, geometry=GEOM_MAT)
    assert C.figures_exist(SCRIPT, out) == ["tma_unobscured_fpmap.png", "tma_unobscured_layout.png"]
    for f in ("fpmap", "layout"):
        assert os.path.getsize(os.path.join(out, "%s_%s.png" % (SCRIPT, f))) > 1000, f
    assert "skipped (" not in text
    # with the figures, MATLAB's text is reproduced whole (its graphics warning aside): the head exactly, the rest
    # to the ruling on what follows `align_focal_plane`
    py, ref = C.norm_text(text, out), C.norm_text(C.ref_text(SCRIPT), "")
    h = _head(py)
    assert h == _head(ref)
    C.text_same(py[:h], ref[:h], SCRIPT + " text with figures, up to stage [2e]")
    C.text_same_after_align(py[h:], ref[h:], SCRIPT + " text with figures, from stage [2e]", exact=NOT_DOWNSTREAM)
    for n in ("f2", "fg", "cb"):
        assert n not in ws


def test_runs_on_the_json_the_python_search_wrote(tmp_path):
    # only to show the JSON is read: not compared with MATLAB (the Python search's `chosen` is compared in its own
    # test)
    sd = str(tmp_path / "search")
    C.run_template(SEARCH_PATH, sd, False)
    gj = os.path.join(sd, "tma_unobscured_geometry.json")
    assert os.path.getsize(gj) > 100
    out = str(tmp_path / "run")
    text, ws, _sec, _w = C.run_template(PATH, out, False, geometry=gj)
    assert " Unobscured visible TMA | f/2.5 primary, 500 nm" in text
    from pymacos.design.geometry import read_geometry
    want = read_geometry(GEOM_MAT)["chosen"]                 # MATLAB's own search: the Python search chose the same
    assert ws["c"]["R"].shape == (3,) and ws["c"]["f1"] == want["f1"] == 2.5 and ws["c"]["decenter"] == want["decenter"]
    assert os.path.getsize(os.path.join(out, SCRIPT + "_report.txt")) > 500


# --- the loop variable of stage [3] is `ws['rr']` (addendum A10): no engine ------------------------------------------
def test_ws_rr_is_the_last_ring_the_loop_ran_not_a_constant(tmp_path):
    """MATLAB's `rr` is the loop variable, so `ws['rr']` and `ws['dr']` are the last ring's.  The ring list of the
    source is changed to one that ends on another value (the template's own last ring, 1.0, is what a constant
    would hold), the run goes against stand-ins, and `ws['rr']` must follow."""
    from pymacos.design.geometry import write_geometry
    mod = C.load_template_with(PATH, [("for rr in (0.1, 0.25, 0.5, 1.0):", "for rr in (0.1, 0.3):")])
    mod.Telescope = C.fake_telescope_with_alignment()
    rings = []

    def diag(t, F, **kw):
        rings.append(np.atleast_2d(F).shape[0])
        return C.fake_field_diag(t, F, **kw)
    mod.wfe_field_diag = diag
    mod.design_report = lambda *a, **k: {}
    gj = str(tmp_path / "g.json")
    write_geometry(gj, {"D": 6.605, "lambda": 5e-7, "f1": 2.5, "decenter": 3.0, "R": np.array([10.0, 2.0, 3.0]),
                        "TBET": np.array([7.0, 8.0]), "K": np.array([-1.0, -2.0, -0.5]), "field_rad": 0.5,
                        "margin": 0.05})
    ws = mod.main(str(tmp_path / "o"), geometry=gj, figures=False)
    assert ws["rr"] == 0.3 and len(rings) == 6 and "dr" in ws            # four ladder calls before the loop (3 + 1), then two rings
