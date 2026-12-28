"""Step D5, closing check: the template `freeform_unobscured` run whole in Python beside what MATLAB made of it
(`ref/d5/templates/freeform_unobscured/`, SPEC_D5_T part T5).  Comparisons are exact where `d5_cases.strict()` is True, but the
numbers held to rounding (below) and what is measured DOWNSTREAM of `align_focal_plane` (stage [4]), which is held
to the ruling of 2026-12-26 (`d5t_common.RTOL_AFTER_ALIGN`, `ATOL_AFTER_ALIGN`): the plane fit of 25 foci is
ill-conditioned (MATLAB itself warns "foci are near-collinear"), its detector place differs from MATLAB's in the last
digits, and what is measured after it follows.  Each test of those prints the largest relative difference it saw."""
import os
import subprocess
import sys

import pytest

import d5_cases
import d5t_common as C
from pymacos.design.telescope import Telescope, specio

SCRIPT = "freeform_unobscured"
PATH = C.template_path(SCRIPT)
# MATLAB's workspace holds names that cannot be compared: the template's own folder, the spec's file (.mat in
# MATLAB, .json in Python), the figure handles and the colorbar handle, and two function handles (recorded as text)
SKIP = ("exdir", "matfile", "f1", "f2", "fg", "cb", "Wt", "amin_")
# what is made at or after align_focal_plane (stage [4]) and follows from the detector's fitted place
AFTER = ("fa", "dmap", "scan", "rep", "t", "rv", "sv", "rpt")
# held to rounding (d5t_common.RTOL_ROUND), the numbers made by a least-squares FIT over the rays of a wavefront (T8 of
# FIXES_D5_T_round2; MATLAB's backslash of a tall matrix is not reproduced to the last bit) and the angles ruled (an
# arccosine); the names this template makes of those kinds, each with the call that makes it:
#   ci.linear_astig_m, fi.linear_astig_m   confocal_start / confocal_fold: the astigmatism linear in field, a fit
#                                          (the readings are 4e-10 m, the last bit 3e-22 m); la is their mean over LAM
#   wfe0, wfe_c                            wf_waves: the rms third output of Telescope.wavefront(), tilt fitted out
#   dmap.<FIT_FIELDS>                      wfe_field_diag after a fit (after the alignment: its own bound)
#   r2.<..>                                optimize_freeform: the chief-ray angles and focal ratios
# (scan.wfe here is dmap.rms_raw, no fit; wfe, wfe_f, wfe_aw are the optimizer's own merit.  Every other number stays
# exact.)
ROUNDING = (("ci.linear_astig_m", "fi.linear_astig_m", "la", "wfe0", "wfe_c") + C.fit_fields("dmap")
            + C.solve_rounding("r2"))
# the spec keys a solve made (used only where the engine is not MATLAB's bit for bit)
SOLVE_PATHS = [("elt", i, k) for i in (0, 1, 2) for k in ("Kr", "Kc", "Vpt", "psi", "pole", "nrm")]
SOLVE_PATHS += [("elt", i, "freeform", "coef") for i in (0, 1, 2)]
SOLVE_PATHS_LOAD = [p for p in SOLVE_PATHS if "freeform" not in p]    # load_spec does not keep the freeform
SOLVED_ELTS = {1, 2, 3}
DECK_MARKER = "             iElt=  4"            # the first element after the mirrors: the detector's Return
N_MIRRORS_ELTS = 3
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
# (realize_apertures) and `dmap` (wfe_field_diag): the field list and the wavelength they were given.
EXACT = ("fa.fields", "fa.map.thx_arcmin", "fa.map.thy_arcmin", "scan.fields", "dmap.fields", "dmap.lambda", "rep.name", "rep.kind",
         "rpt.D_m", "rpt.lambda_m", "rpt.bias_arcmin", "rpt.rings_arcmin", "rpt.obstructors", "rpt.pupil.img_elt",
         "rpt.pupil.ep_elt", "rpt.pupil.fp_elt"
         ) + tuple("rep[%d].%s" % (i, f) for i in range(3) for f in ("ap_r", "foot_r", "margin"))       # M1, M2, M3
# and (the second review, 2026-12-27): a mirror row's margin (its aperture less its footprint); the report's f/# at M1
# and lambda/D (made from M1's radius, D and the wavelength); the report's angle-of-incidence rows of the mirrors
# before the last (only the last mirror's outgoing ray ends on the detector)
EXACT += ("rpt.fno_m1", "rpt.lamD_mas", "rpt.aoi[0]", "rpt.aoi[1]")
# what a variable is, where its name does not say (tests/align_bounds.py, `atol_after_align`)
ALIGN_KIND = {}

# the printed lines from the alignment on that do not depend on the detector: none (every line of stages [4] to
# the report reads the aligned telescope, `fa`, or the files it saved)
NOT_DOWNSTREAM = ()

# the line the template prints only when its figures succeed (a run without figures prints none)
FIGURE_LINE = "    figures: wfe + layout + fpmap PNGs in the example dir"

pytestmark = [pytest.mark.template, pytest.mark.slow]


@pytest.fixture(scope="module")
def out1(tmp_path_factory):
    return str(tmp_path_factory.mktemp("run1") / "out")


@pytest.fixture(scope="module")
def run1(out1):
    text, ws, sec, warns = C.run_template(PATH, out1, False)
    print("\nfreeform_unobscured: %.1f s in Python (MATLAB: %.1f s); strict machine: %s"
          % (sec, C.ref_seconds(SCRIPT), d5_cases.strict()))
    return text, ws, sec, warns


def _lines(run1, out1):
    py = C.norm_text(run1[0], out1)
    ref = C.drop_lines(C.norm_text(C.ref_text(SCRIPT), ""), [FIGURE_LINE])
    assert len(ref) > 60 and not any("Warning" in x for x in ref)
    return py, ref


def _head(lines):
    return C.first_line_with(lines, "[4] true FP from")


# --- the printed text -------------------------------------------------------------------------------------------
def test_printed_text_before_the_alignment_equals_matlabs(run1, out1):
    py, ref = _lines(run1, out1)
    i, j = _head(py), _head(ref)
    assert i == j and i > 15
    C.text_same(py[:i], ref[:j], "freeform_unobscured text up to stage [4]")


def test_printed_text_from_the_alignment_agrees_to_the_ruling(run1, out1):
    py, ref = _lines(run1, out1)
    C.text_same_after_align(py[_head(py):], ref[_head(ref):], "freeform_unobscured text from stage [4]", exact=NOT_DOWNSTREAM)
    print("\n" + C.align_report(SCRIPT))


def test_warnings_equal_matlabs(run1):
    # MATLAB's text holds align_focal_plane's 'foci are near-collinear' and graphics warnings (dropped)
    assert len(C.matlab_warning_messages(C.ref_text(SCRIPT))) == 1
    C.warnings_same(run1[3], C.ref_text(SCRIPT), "freeform_unobscured warnings")


# --- the variables ----------------------------------------------------------------------------------------------
def test_variables_made_before_the_alignment_equal_matlabs(run1, out1):
    ws = run1[1]
    ref = C.load_ws(SCRIPT)
    names = [n for n in ref._fieldnames if n not in SKIP and n not in AFTER]
    assert len(names) > 30 and "t" not in names and "t0" in names and "r2" in names and "ci" in names
    C.ws_same_subset(ws, ref, names, "freeform_unobscured ws", skip=SKIP, solve_paths=SOLVE_PATHS_LOAD, rounding=ROUNDING,
                      here=out1)
    seen = C.round_seen(SCRIPT)
    print("\nfreeform_unobscured: numbers held to rounding that differ from MATLAB's: %d, the largest %.3g"
          % (len(seen), max(seen.values()) if seen else 0.0))
    for k, v in sorted(seen.items()):
        print("   differs by %.3g: %s" % (v, k))


RELOAD = ("rv", "sv")      # the saved deck loaded on its own: compared field by field below


@pytest.mark.parametrize("name", [n for n in AFTER if n not in RELOAD])
def test_variables_downstream_of_align_focal_plane_agree_to_the_ruling(run1, out1, name):
    ws = run1[1]
    ref = C.load_ws(SCRIPT)
    C.ws_same_subset(ws, ref, (name,), SCRIPT + " ws", solve_paths=SOLVE_PATHS, rounding=ROUNDING, here=out1,
                     after_align=(name,), exact=EXACT,
                     align_kind={k: v for k, v in ALIGN_KIND.items() if k == name})
    print("\n" + C.align_report(SCRIPT))


def test_reload_counts_and_flags_exact_and_numbers_at_the_ruling(run1, out1):
    # `sv.nRays` and the two flags of `rv` are compared exactly, with MATLAB's class (the record is read with
    # mat_dtype=True: a logical is a bool); the positions, directions, path lengths and the rms at the bound
    ref = C.load_ws(SCRIPT)
    print("\nMATLAB's classes: sv.nRays %s, rv.ok_trace %s, rv.ok_pass %s" % (
        type(ref.sv.nRays).__name__, ref.rv.ok_trace.dtype, ref.rv.ok_pass.dtype))
    assert ref.rv.ok_trace.dtype == bool and ref.rv.ok_pass.dtype == bool
    C.ws_same_subset(run1[1], ref, RELOAD, SCRIPT + " ws", here=out1,
                     after_align=("rv.pos", "rv.dir", "rv.opl", "sv.rmsWFE"))
    print("\n" + C.align_report(SCRIPT))


# --- the deck, the spec, the report ------------------------------------------------------------------------------
def test_saved_deck_before_the_detector_equals_matlabs(run1, out1):
    C.deck_head_same(os.path.join(out1, "freeform_unobscured.in"), os.path.join(C.ref_dir(SCRIPT), "freeform_unobscured.in"), DECK_MARKER, SCRIPT + " deck header", 100)


def test_saved_deck_agrees_to_the_ruling_at_the_detector(run1, out1):
    C.deck_same_after_align(os.path.join(out1, "freeform_unobscured.in"), os.path.join(C.ref_dir(SCRIPT), "freeform_unobscured.in"),
                            SCRIPT + " deck", set(DETECTOR_ELTS))
    print("\n" + C.align_report(SCRIPT))


def _specs(out1):
    py = Telescope.load_spec(os.path.join(out1, "freeform_unobscured.json")).spec
    ref = Telescope.load_spec(os.path.join(C.ref_dir(SCRIPT), "freeform_unobscured.mat")).spec
    raw_py = specio.read_spec(os.path.join(out1, "freeform_unobscured.json"))
    raw_ref = specio.read_spec(os.path.join(C.ref_dir(SCRIPT), "freeform_unobscured.mat"))
    return py, ref, raw_py, raw_ref


def test_saved_spec_before_the_detector_equals_matlabs(run1, out1):
    py, ref, raw_py, raw_ref = _specs(out1)
    # the three mirrors (this template does not realize apertures: nothing but the mirrors is compared here)
    for a, b, paths, lab in ((py, ref, SOLVE_PATHS_LOAD, "freeform_unobscured saved spec"), (raw_py, raw_ref, SOLVE_PATHS,
                                                                                 "freeform_unobscured saved spec (raw)")):
        a2, b2 = C.spec_without(a, N_MIRRORS_ELTS), C.spec_without(b, N_MIRRORS_ELTS)
        assert len(a2["elt"]) == N_MIRRORS_ELTS and len(b2["elt"]) == N_MIRRORS_ELTS
        near_paths = list(d5_cases._ap_paths(a2, b2))
        d5_cases.spec_equal_solved(a2, b2, near_paths, paths, lab)


def test_saved_spec_agrees_to_the_ruling_at_the_detector(run1, out1):
    py, ref, raw_py, raw_ref = _specs(out1)
    d5_cases.spec_equal_solved(py, ref, C.align_spec_paths(py), SOLVE_PATHS_LOAD, "freeform_unobscured saved spec")
    near_paths = C.align_spec_paths(raw_py) + list(d5_cases.engine_paths(raw_py)) \
        + list(d5_cases._ap_paths(raw_py, raw_ref))
    d5_cases.spec_equal_solved(raw_py, raw_ref, near_paths, SOLVE_PATHS, "freeform_unobscured saved spec (raw)")


def _report(path):
    with open(path, "rb") as fh:
        return fh.read().decode("utf-8").split("\n")


def test_report_file_before_the_detector_equals_matlabs(run1, out1):
    a = _report(os.path.join(out1, "freeform_unobscured_report.txt"))
    b = _report(os.path.join(C.ref_dir(SCRIPT), "freeform_unobscured_report.txt"))
    assert len(a) == len(b) > 30
    i = next(k for k, x in enumerate(b) if x.startswith("   FP_return"))
    assert i == 5 and a[:i] == b[:i]                   # the header and the three mirrors


def test_report_file_agrees_to_the_ruling_at_the_detector(run1, out1):
    a = _report(os.path.join(out1, "freeform_unobscured_report.txt"))
    b = _report(os.path.join(C.ref_dir(SCRIPT), "freeform_unobscured_report.txt"))
    # design_report reads the aligned telescope and `align=fa`: the numbers follow from the detector's place
    C.text_same_after_align([x.rstrip() for x in a], [x.rstrip() for x in b], "freeform_unobscured report file")
    print("\n" + C.align_report(SCRIPT))


# --- the script's own behaviour ---------------------------------------------------------------------------------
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
    # not compared with MATLAB: a shorter run (the fold typed, not searched; three polish iterations) that draws the
    # figures, so that the figure blocks run
    out = str(tmp_path / "fig")
    text, _ws, _sec, _w = C.run_template(PATH, out, True, FOLD_SOLVE=None, ITERS=3)
    assert C.figures_exist(SCRIPT, out) == ['freeform_unobscured_fpmap.png', 'freeform_unobscured_layout.png', 'freeform_unobscured_wfe.png']
    assert "skipped (" not in text, text
    for f in ("freeform_unobscured_report.txt", "freeform_unobscured.in", "freeform_unobscured.json"):
        p = os.path.join(out, f)
        assert os.path.isfile(p) and os.path.getsize(p) > 0, f


# --- what a user reaches by changing a parameter (addendum A5, A9, A10, A11): no engine ---------------------------------
def test_params_hold_matlabs_values_under_matlabs_names():
    ref = C.load_ws(SCRIPT)
    par = C.load_template(PATH).PARAMS
    assert list(par["R"]) == list(ref.R) and list(par["TBET"]) == list(ref.TBET)
    assert len(par["R"]) == 3 and len(par["TBET"]) == 2          # whatever the script derives, it derives in main


@pytest.mark.parametrize("fold", [2, 2.0, [2.0]])
def test_a_fold_solve_given_as_a_float_is_an_element_number(tmp_path, fold):
    mod = C.load_template(PATH)
    seen = []

    def stop(lay, k, **kw):
        seen.append(k)
        raise RuntimeError("stop here")
    mod.confocal_fold = stop
    with pytest.raises(RuntimeError, match="stop here"):
        mod.main(str(tmp_path / "o"), figures=False, FOLD_SOLVE=fold)
    assert seen == [2] and type(seen[0]) is int
