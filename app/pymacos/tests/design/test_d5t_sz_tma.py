"""Step D5, closing check: the template `sz_tma` run whole in Python beside what MATLAB made of it
(`ref/d5/templates/sz_tma/`, SPEC_D5_T part T5).  Comparisons are exact where `d5_cases.strict()` is True, but the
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

SCRIPT = "sz_tma"
PATH = C.template_path(SCRIPT)
# MATLAB's workspace holds names that cannot be compared: the template's own folder, the spec's file (.mat in
# MATLAB, .json in Python), the two figure handles, and two function handles (recorded as text)
SKIP = ("exdir", "matfile", "f1", "f2", "Wt", "amin_")
# what is made at or after align_focal_plane (stage [4]) and follows from the detector's fitted place
AFTER = ("fa", "rj", "pj", "scan", "rep", "sz", "rv", "sv", "rpt")
# held to rounding (d5t_common.RTOL_ROUND), the numbers made by a least-squares FIT over the rays of a wavefront (T8 of
# FIXES_D5_T_round2; MATLAB's backslash of a tall matrix is not reproduced to the last bit) and the angles ruled (an
# arccosine); the names this template makes of those kinds, each with the call that makes it:
#   ci.linear_astig_m, fi.linear_astig_m   confocal_start / confocal_fold: the astigmatism linear in field, a fit
#                                          (the readings are 4e-10 m, the last bit 3e-22 m); la is their mean over LAM
#   wfe0, wfe_c                            wf_waves: the rms third output of Telescope.wavefront(), tilt fitted out
#   scan.wfe                               realize_apertures: the wfe of a scan (after the alignment: its own bound)
#   r2.<..>                                optimize_freeform: the chief-ray angles and focal ratios
# (wfe, wfe_f, wfe_aw are the optimizer's own merit; rj, pj come after the alignment.  Every other number stays exact.)
ROUNDING = ("ci.linear_astig_m", "fi.linear_astig_m", "la", "wfe0", "wfe_c", "scan.wfe") + C.solve_rounding("r2")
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
EXACT = ("fa.fields", "fa.map.thx_arcmin", "fa.map.thy_arcmin", "scan.fields", "scan.lambda", "scan.metric", "rep.name", "rep.kind",
         "rpt.D_m", "rpt.lambda_m", "rpt.bias_arcmin", "rpt.rings_arcmin", "rpt.obstructors", "rpt.pupil.img_elt",
         "rpt.pupil.ep_elt", "rpt.pupil.fp_elt"
         ) + tuple("rep[%d].%s" % (i, f) for i in range(3) for f in ("ap_r", "foot_r", "margin"))       # M1, M2, M3
# and (the second review, 2026-12-27): a mirror row's margin (its aperture less its footprint); the report's f/# at M1
# and lambda/D (made from M1's radius, D and the wavelength); the report's angle-of-incidence rows of the mirrors
# before the last (only the last mirror's outgoing ray ends on the detector); the aperture rows of the mirrors
EXACT += ("rpt.fno_m1", "rpt.lamD_mas", "rpt.aoi[0]", "rpt.aoi[1]", "scan.aperture[0]", "scan.aperture[1]", "scan.aperture[2]")
# what a variable is, where its name does not say (tests/align_bounds.py, `atol_after_align`)
ALIGN_KIND = {'rj': 'wfe', 'pj': 'pv'}

# the printed lines from the alignment on that do not depend on the detector: none (every line of stages [4] to
# the report reads the aligned telescope, `fa`, or the files it saved)
NOT_DOWNSTREAM = ()

# the figures the template prints only when they succeed (a run without figures prints none), blank line included
FIGURE_BLOCKS = ["\n[7] orthographic layout: <HERE>/sz_tma_layout.png\n", "\n[9] WFE field map: <HERE>/sz_tma_wfe.png\n"]

pytestmark = [pytest.mark.template, pytest.mark.slow]


@pytest.fixture(scope="module")
def out1(tmp_path_factory):
    return str(tmp_path_factory.mktemp("run1") / "out")


@pytest.fixture(scope="module")
def run1(out1):
    text, ws, sec, warns = C.run_template(PATH, out1, False)
    print("\nsz_tma: %.1f s in Python (MATLAB: %.1f s); strict machine: %s"
          % (sec, C.ref_seconds(SCRIPT), d5_cases.strict()))
    return text, ws, sec, warns


def _lines(run1, out1):
    py = C.norm_text(run1[0], out1)
    ref = C.norm_text(C.strip_figure_blocks(C.ref_text(SCRIPT), FIGURE_BLOCKS), "")
    assert len(ref) > 60 and not any("Warning" in x for x in ref)
    return py, ref


def _head(lines):
    return C.first_line_with(lines, "[4] detector fitted")


# --- the printed text -------------------------------------------------------------------------------------------
def test_printed_text_before_the_alignment_equals_matlabs(run1, out1):
    py, ref = _lines(run1, out1)
    i, j = _head(py), _head(ref)
    assert i == j and i > 15
    C.text_same(py[:i], ref[:j], "sz_tma text up to stage [4]")


def test_printed_text_from_the_alignment_agrees_to_the_ruling(run1, out1):
    py, ref = _lines(run1, out1)
    C.text_same_after_align(py[_head(py):], ref[_head(ref):], "sz_tma text from stage [4]", exact=NOT_DOWNSTREAM)
    print("\n" + C.align_report(SCRIPT))


def test_warnings_equal_matlabs(run1):
    # MATLAB's text holds align_focal_plane's 'foci are near-collinear' and graphics warnings (dropped)
    assert len(C.matlab_warning_messages(C.ref_text(SCRIPT))) == 1
    C.warnings_same(run1[3], C.ref_text(SCRIPT), "sz_tma warnings")


# --- the variables ----------------------------------------------------------------------------------------------
def test_variables_made_before_the_alignment_equal_matlabs(run1, out1):
    ws = run1[1]
    ref = C.load_ws(SCRIPT)
    names = [n for n in ref._fieldnames if n not in SKIP and n not in AFTER]
    assert len(names) > 30 and "sz" not in names and "t0" in names and "r2" in names and "ci" in names
    C.ws_same_subset(ws, ref, names, "sz_tma ws", skip=SKIP, solve_paths=SOLVE_PATHS_LOAD, rounding=ROUNDING,
                      here=out1)
    seen = C.round_seen(SCRIPT)
    print("\nsz_tma: numbers held to rounding that differ from MATLAB's: %d, the largest %.3g"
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
    C.deck_head_same(os.path.join(out1, "sz_tma.in"), os.path.join(C.ref_dir(SCRIPT), "sz_tma.in"), DECK_MARKER, SCRIPT + " deck header", 100)


def test_saved_deck_agrees_to_the_ruling_at_the_detector(run1, out1):
    C.deck_same_after_align(os.path.join(out1, "sz_tma.in"), os.path.join(C.ref_dir(SCRIPT), "sz_tma.in"),
                            SCRIPT + " deck", set(DETECTOR_ELTS))
    print("\n" + C.align_report(SCRIPT))


def _specs(out1):
    py = Telescope.load_spec(os.path.join(out1, "sz_tma.json")).spec
    ref = Telescope.load_spec(os.path.join(C.ref_dir(SCRIPT), "sz_tma.mat")).spec
    raw_py = specio.read_spec(os.path.join(out1, "sz_tma.json"))
    raw_ref = specio.read_spec(os.path.join(C.ref_dir(SCRIPT), "sz_tma.mat"))
    return py, ref, raw_py, raw_ref


def test_saved_spec_before_the_detector_equals_matlabs(run1, out1):
    py, ref, raw_py, raw_ref = _specs(out1)
    # the three mirrors (the apertures realize_apertures made are held at the aperture tolerance d5_cases uses)
    for a, b, paths, lab in ((py, ref, SOLVE_PATHS_LOAD, "sz_tma saved spec"), (raw_py, raw_ref, SOLVE_PATHS,
                                                                                 "sz_tma saved spec (raw)")):
        a2, b2 = C.spec_without(a, N_MIRRORS_ELTS), C.spec_without(b, N_MIRRORS_ELTS)
        assert len(a2["elt"]) == N_MIRRORS_ELTS and len(b2["elt"]) == N_MIRRORS_ELTS
        near_paths = list(d5_cases._ap_paths(a2, b2))
        d5_cases.spec_equal_solved(a2, b2, near_paths, paths, lab)


def test_saved_spec_agrees_to_the_ruling_at_the_detector(run1, out1):
    py, ref, raw_py, raw_ref = _specs(out1)
    d5_cases.spec_equal_solved(py, ref, C.align_spec_paths(py), SOLVE_PATHS_LOAD, "sz_tma saved spec")
    near_paths = C.align_spec_paths(raw_py) + list(d5_cases.engine_paths(raw_py)) \
        + list(d5_cases._ap_paths(raw_py, raw_ref))
    d5_cases.spec_equal_solved(raw_py, raw_ref, near_paths, SOLVE_PATHS, "sz_tma saved spec (raw)")


def _report(path):
    with open(path, "rb") as fh:
        return fh.read().decode("utf-8").split("\n")


def test_report_file_before_the_detector_equals_matlabs(run1, out1):
    a = _report(os.path.join(out1, "sz_tma_report.txt"))
    b = _report(os.path.join(C.ref_dir(SCRIPT), "sz_tma_report.txt"))
    assert len(a) == len(b) > 30
    i = next(k for k, x in enumerate(b) if x.startswith("   FP_return"))
    assert i == 5 and a[:i] == b[:i]                   # the header and the three mirrors


def test_report_file_agrees_to_the_ruling_at_the_detector(run1, out1):
    a = _report(os.path.join(out1, "sz_tma_report.txt"))
    b = _report(os.path.join(C.ref_dir(SCRIPT), "sz_tma_report.txt"))
    # design_report reads the aligned telescope and `align=fa`: the numbers follow from the detector's place
    C.text_same_after_align([x.rstrip() for x in a], [x.rstrip() for x in b], "sz_tma report file")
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
    assert C.figures_exist(SCRIPT, out) == ['sz_tma_layout.png', 'sz_tma_wfe.png']
    assert "skipped (" not in text, text
    for f in ("sz_tma_report.txt", "sz_tma.in", "sz_tma.json"):
        p = os.path.join(out, f)
        assert os.path.isfile(p) and os.path.getsize(p) > 0, f


# --- what a user reaches by changing a parameter (addendum A5, A9, A10, A11): no engine ---------------------------------
def test_params_hold_matlabs_values_under_matlabs_names():
    ref = C.load_ws(SCRIPT)
    par = C.load_template(PATH).PARAMS
    # R and TBET are derived from R3 in main, as MATLAB does (None in PARAMS); R3 is MATLAB's own variable
    assert par["R"] is None and par["TBET"] is None and par["R3"] == ref.R3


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


def _mirrors_built(tmp_path, **kw):
    """Run `main` against the engine-free stand-in until `build` (no engine): the `add_mirror` calls it made."""
    mod = C.load_template(PATH)
    fake = C.fake_telescope(raises={"build": RuntimeError("stop at build")})
    mod.Telescope = fake
    with pytest.raises(RuntimeError, match="stop at build"):
        mod.main(str(tmp_path / "o"), figures=False, FOLD_SOLVE=None, **kw)
    return {a[0]: k for m, a, k in fake.log if m == "add_mirror"}


def test_m3_radius_and_spacing_follow_r3_as_matlabs_derivation(tmp_path):
    # MATLAB: R = [51.534, 8.871, R3];  TBET = [22.0, 25.0 + R3]
    got = _mirrors_built(tmp_path, R3=3.0)
    assert got["M3"]["radius_m"] == 3.0 and got["M2"]["spacing_after_m"] == 28.0
    assert got["M1"]["radius_m"] == 51.534 and got["M2"]["radius_m"] == 8.871 and got["M1"]["spacing_after_m"] == 22.0
    default = _mirrors_built(tmp_path / "d")
    assert default["M3"]["radius_m"] == 6.0 and default["M2"]["spacing_after_m"] == 31.0


def test_a_given_r_and_tbet_win_over_r3(tmp_path):
    got = _mirrors_built(tmp_path, R3=3.0, R=[10.0, 2.0, 5.0], TBET=[7.0, 9.0])
    assert got["M3"]["radius_m"] == 5.0 and got["M1"]["radius_m"] == 10.0
    assert got["M1"]["spacing_after_m"] == 7.0 and got["M2"]["spacing_after_m"] == 9.0


def test_rms_pv_fits_the_plane_with_matlabs_backslash(monkeypatch):
    """`rms_pv` (stage [5]) solves its plane fit with `pymacos.design.mlab.lsq` (MATLAB's `A\\b`), not numpy's lstsq."""
    import numpy as np
    mod = C.load_template(PATH)
    n = 6
    yy, xx = np.meshgrid(np.arange(1.0, n + 1), np.arange(1.0, n + 1), indexing="ij")
    resid = np.sin(3.0 * xx * yy)                                   # something a plane cannot hold
    W = 1e-7 + 2e-8 * xx - 3e-8 * yy + 1e-8 * resid
    mask = np.ones((n, n), dtype=bool)

    class T:
        def wavefront(self, field=None):
            return W, mask
    calls = []
    real = mod.lsq

    def spy(A, b):
        calls.append(np.asarray(A).shape)
        return real(A, b)
    monkeypatch.setattr(mod, "lsq", spy)
    r, pv = mod.rms_pv(T(), [0.0, 0.0], 1e-6)
    assert calls == [(n * n, 3)]
    # the residual of the plane, by an independent fit: rms of it in waves, and its peak to valley
    A = np.column_stack([np.ones(n * n), xx.T.reshape(-1) - xx.mean(), yy.T.reshape(-1) - yy.mean()])
    w = W.T.reshape(-1)
    e = w - A @ np.linalg.lstsq(A, w, rcond=None)[0]
    assert abs(r - np.sqrt(np.mean((e - e.mean()) ** 2)) / 1e-6) < 1e-9 * r
    assert abs(pv - (e.max() - e.min()) / 1e-6) < 1e-9 * pv


def test_an_empty_coefficient_list_prints_as_matlabs_empty_field(tmp_path, capsys):
    """MATLAB's `max([])` is `[]`, which fprintf prints as an empty field; `mltext.mmax` gives None there and Python
    would raise on `1e3 * None`.  The polish's departure line, with no coefficient, prints `largest coefficient  mm`."""
    import numpy as np
    mod = C.load_template(PATH)
    base = C.fake_telescope(opt_before=tuple([2e-6] * 11), opt_after=tuple([5e-8] * 11),
                            raises={"align_focal_plane": RuntimeError("stop here")})

    class Fk(base):
        def __init__(self, **kw):
            base.__init__(self, **kw)
            for el in self.spec["elt"]:
                el["freeform"] = {"coef": np.zeros(0), "lmon": 1.5}

        def optimize_freeform(self, *a, **kw):
            r = base.optimize_freeform(self, *a, **kw)
            r.update(beam_wt=1.0, plate_scale_change=0.0)
            return r
    mod.Telescope = Fk
    mod.confocal_start = lambda lay, **kw: (Fk(), {"linear_astig_m": np.array([0.0])})
    with pytest.raises(RuntimeError, match="stop here"):
        mod.main(str(tmp_path / "o"), figures=False, FOLD_SOLVE=None)
    lines = capsys.readouterr().out.split("\n")
    assert "    M1 departure: largest coefficient  mm on a radius of 1.5000 m" in lines
    assert mod.mmax_(np.zeros(0)).size == 0 and mod.mmax_(np.array([np.nan, 2.0])) == 2.0
