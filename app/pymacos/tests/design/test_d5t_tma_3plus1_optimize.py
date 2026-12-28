"""Step D5, closing check: the template `tma_3plus1_optimize` run whole in Python beside what MATLAB made of it
(`ref/d5/templates/tma_3plus1_optimize/`, SPEC_D5_T part T3).  Comparisons are exact where `d5_cases.strict()` is
True.

The script reads the geometry file of `tma_3plus1_aoi_search`.  The comparison with MATLAB runs it on MATLAB's own
geometry (`tma_3plus1_geometry.mat` of the record), so that it does not depend on the Python search; one more test
runs it on the JSON the Python search wrote, only to show that file is read (not compared with MATLAB)."""
import importlib.util
import os
import subprocess
import sys

import numpy as np
import pytest

import d5_cases
import d5t_common as C
from pymacos.design.errors import DesignError
from pymacos.design.telescope import Telescope, specio

SCRIPT = "tma_3plus1_optimize"
NAME = "tma_3plus1"
PATH = os.path.join(C.TEMPLATES, NAME, SCRIPT + ".py")
SEARCH = os.path.join(C.TEMPLATES, NAME, "tma_3plus1_aoi_search.py")
GEOMETRY = os.path.join(C.ref_dir(SCRIPT), "tma_3plus1_geometry.mat")      # MATLAB's search, as the record holds it
# what MATLAB's workspace holds that cannot be compared: paths of the run's own folder (and the files in it, whose
# names the two sides write differently: .mat in MATLAB, .json in Python), the geometry file's path and the figure
SKIP = ("exdir", "rxfile", "matfile", "gfile", "f1")
# the solves made the Kr / Kc of the mirrors (used only where the engine is not MATLAB's bit for bit)
SOLVE_PATHS = [("elt", i, k) for i in range(4) for k in ("Kr", "Kc")]
SOLVED_ELTS = set(range(1, 4 + 1))
# held to rounding (d5t_common.RTOL_ROUND), the numbers made by a least-squares FIT over the rays of a wavefront (T8 of
# FIXES_D5_T_round2) and the angles ruled (an arccosine); the names this template makes of those kinds (the same calls
# as `tma_3plus1`):
#   rW, rA.wfe_axial        t.wavefront()'s rms third output, tilt fitted out (rA: tma_conic_recipe's on-axis rms)
#   pq.<PUPIL_FIT_FIELDS>   pupil_quality: the Zernike fit of the relayed pupil's surface and what is made from it
#   aoi.<AOI_ANGLE_FIELDS>  aoi_report: acosd of a scalar product
#   rb.<..>                 optimize: the chief-ray angles and focal ratios (SOLVE_ROUNDING_FIELDS)
ROUNDING = (("rW", "rA.wfe_axial") + C.pupil_fit_fields("pq") + C.aoi_angle_fields("aoi") + C.solve_rounding("rb"))

pytestmark = pytest.mark.template


@pytest.fixture(scope="module")
def out1(tmp_path_factory):
    return str(tmp_path_factory.mktemp("run1") / "out")


@pytest.fixture(scope="module")
def run1(out1):
    text, ws, sec, warns = C.run_template(PATH, out1, False, geometry=GEOMETRY)
    print("\n%s: %.1f s in Python (MATLAB: %.1f s); strict machine: %s"
          % (SCRIPT, sec, C.ref_seconds(SCRIPT), d5_cases.strict()))
    return text, ws, sec, warns


def test_printed_text_equals_matlabs(run1, out1):
    py = C.norm_text(run1[0], out1)
    ref = C.norm_text(C.ref_text(SCRIPT), "")
    # MATLAB prints this line when its figure succeeds; a Python run without figures (this one) prints none
    ref = [x for x in ref if x != "    layout: tma_3plus1_polsafe_layout.png"]
    assert len(ref) > 40 and not any("Warning" in x for x in ref)
    C.text_same(py, ref, SCRIPT + " text")


def test_warnings_equal_matlabs(run1):
    ref = C.ref_text(SCRIPT)
    assert len(C.matlab_warning_messages(ref)) == 2
    C.warnings_same(run1[3], ref, SCRIPT + " warnings")


def test_every_variable_equals_matlabs(run1):
    ref = C.load_ws(SCRIPT)
    assert len(ref._fieldnames) > 20 and "pq" in ref._fieldnames and "G" in ref._fieldnames
    C.ws_same(run1[1], ref, SCRIPT + " ws", skip=SKIP, solve_paths=SOLVE_PATHS, rounding=ROUNDING)
    seen = C.round_seen(SCRIPT)
    print("\n%s: numbers held to rounding that differ from MATLAB's: %d, the largest %.3g"
          % (SCRIPT, len(seen), max(seen.values()) if seen else 0.0))


def test_saved_deck_equals_matlabs(run1, out1):
    C.deck_same(os.path.join(out1, "tma_3plus1_polsafe.in"), os.path.join(C.ref_dir(SCRIPT), "tma_3plus1_polsafe.in"),
                SCRIPT + " deck", solved_elts=SOLVED_ELTS, near_elts={6: d5_cases.ATOL_PUPIL})


def test_saved_spec_equals_matlabs(run1, out1):
    py = Telescope.load_spec(os.path.join(out1, "tma_3plus1_polsafe.json")).spec
    ref = Telescope.load_spec(os.path.join(C.ref_dir(SCRIPT), "tma_3plus1_polsafe.mat")).spec
    # load_spec rebuilds a telescope from the saved spec; the pupil, the apertures and rx_path are not restored
    # (FIXLIST A8), so both sides lack them: the two are compared as read back
    d5_cases.spec_equal_solved(py, ref, [], SOLVE_PATHS, SCRIPT + " saved spec")
    raw_py = specio.read_spec(os.path.join(out1, "tma_3plus1_polsafe.json"))
    raw_ref = specio.read_spec(os.path.join(C.ref_dir(SCRIPT), "tma_3plus1_polsafe.mat"))
    near_paths = list(d5_cases.engine_paths(raw_py)) + list(d5_cases._ap_paths(raw_py, raw_ref))
    d5_cases.spec_equal_solved(raw_py, raw_ref, near_paths, SOLVE_PATHS, SCRIPT + " saved spec (raw)")


def _module():
    spec = importlib.util.spec_from_file_location("optimize_under_test", PATH)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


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
    r = subprocess.run([sys.executable, "-B", PATH, "--out", str(full), "--geometry", GEOMETRY],
                       capture_output=True, text=True)
    assert r.returncode == 2 and r.stderr.strip() != "" and len(r.stderr.strip().splitlines()) == 1, r.stderr
    assert sorted(os.listdir(full)) == ["keep.txt"]
    r = subprocess.run([sys.executable, "-B", PATH], capture_output=True, text=True)       # --out is required
    assert r.returncode == 2


def test_no_geometry_is_matlabs_error(tmp_path):
    """MATLAB stops with `tma_3plus1_optimize:nogeom` and the file name when the geometry file is not there.  The
    geometry file is required here (the output folder must be new, so it cannot be looked for in it): the error
    names the file wanted and the script that writes it, in `main` and on the command line."""
    m = _module()
    out = str(tmp_path / "o")
    with pytest.raises(DesignError) as e:
        m.main(out)
    assert e.value.identifier == "tma_3plus1_optimize:nogeom"
    # a line that points to another script names the Python file (rule R11)
    assert str(e.value) == ("run tma_3plus1_aoi_search.py first, then pass the file it wrote "
                            "(tma_3plus1_geometry.json): geometry=FILE (--geometry FILE).")
    assert not os.path.exists(out)                                                   # stopped before any work
    # a file that is not the output folder's: nothing is looked for in `out` any more
    os.makedirs(out)
    with open(os.path.join(out, "tma_3plus1_geometry.json"), "w") as fh:
        fh.write("{}")
    with pytest.raises(DesignError):
        m.main(out)
    os.remove(os.path.join(out, "tma_3plus1_geometry.json"))
    os.rmdir(out)
    with pytest.raises(DesignError) as e:
        m.main(out, geometry=str(tmp_path / "nowhere.json"))
    assert "nowhere.json" in str(e.value)
    r = subprocess.run([sys.executable, "-B", PATH, "--out", str(tmp_path / "o2")], capture_output=True, text=True)
    assert r.returncode == 2 and "tma_3plus1_geometry.json" in r.stderr and "tma_3plus1_aoi_search.py" in r.stderr \
        and "usage:" not in r.stderr, r.stderr
    r = subprocess.run([sys.executable, "-B", PATH, "--out", str(tmp_path / "o3"), "--geometry", str(tmp_path / "x.json")],
                       capture_output=True, text=True)
    assert r.returncode == 1 and "tma_3plus1_optimize:nogeom" in r.stderr and "x.json" in r.stderr
    assert not os.path.exists(tmp_path / "o2" / "tma_3plus1_polsafe.in")


def test_reads_matlabs_geometry_as_the_ws_shows():
    """MATLAB's `.mat` is read into `{'chosen', 'hist'}`: the numbers of the record, and `hist` as a list."""
    m = _module()
    G = m.read_geometry(GEOMETRY)
    ref = C.load_ws(SCRIPT)
    assert sorted(G) == ["chosen", "hist"] and isinstance(G["hist"], list) and len(G["hist"]) == 5
    assert G["chosen"]["pf"] == ref.g.pf and list(G["chosen"]["t"]) == list(ref.g.t)


def test_runs_on_the_json_of_the_python_search(tmp_path):
    """The search (one pass, at the step MATLAB chose, f/2.0) writes its JSON; this script reads it: the first
    lines of the run show the geometry, and the 3-mirror stage runs on the file's radii.  Not compared with MATLAB."""
    sdir = str(tmp_path / "s")
    stext, sws, _sec, _w = C.run_template(SEARCH, sdir, False, PF_STEPS=[2.0])
    gj = os.path.join(sdir, "tma_3plus1_geometry.json")
    assert os.path.getsize(gj) > 0 and sws["chosen"]["pf"] == 2.0
    odir = str(tmp_path / "o")
    text, ws, _sec, _w = C.run_template(PATH, odir, False, geometry=gj)
    assert " polarization-safe 3+1 | D=6.61 m f/20 | primary f/2.0 (t1=11.83 m)" in text.split("\n")
    assert list(ws["g"]["t"]) == list(sws["chosen"]["t"]) and ws["g"]["pf"] == 2.0
    assert os.path.getsize(os.path.join(odir, "tma_3plus1_polsafe.in")) > 0


def test_figures_write_the_pictures_of_matlabs_record(tmp_path):
    out = str(tmp_path / "fig")
    text, ws, _sec, _w = C.run_template(PATH, out, True, geometry=GEOMETRY)
    assert C.figures_exist(SCRIPT, out) == ["tma_3plus1_polsafe_layout.png"]
    assert "skipped (" not in text and "    layout: tma_3plus1_polsafe_layout.png" in text
    assert "f1" not in ws


def test_reads_the_json_of_the_one_writer_with_the_same_values_as_matlabs_mat(tmp_path):
    """R9: the file the one writer makes from MATLAB's content is read back to the values of MATLAB's own `.mat`."""
    from pymacos.design.geometry import read_geometry, write_geometry
    mat = read_geometry(GEOMETRY)
    path = str(tmp_path / "g.json")
    write_geometry(path, mat["chosen"], mat["hist"])
    C.geometry_file_equals(path, mat["chosen"], mat["hist"])
    again = read_geometry(path)
    assert list(again["chosen"]["R"]) == list(mat["chosen"]["R"]) and len(again["hist"]) == len(mat["hist"]) == 5


# --- the branches the default run does not take (SPEC FIXES_D5_T_review, T3): no engine, stand-ins -----------------------
def _run_fake(tmp_path, pupil_quality):
    from pymacos.design.geometry import read_geometry, write_geometry
    mod = C.load_template(PATH)
    fake = C.fake_telescope(wfe=(1e-8,), names=("M1", "M2", "M3", "M4", "FP2"))
    mod.Telescope = fake
    mod.tma_conic_recipe = lambda **kw: (fake(), {"conics": np.array([-1.0, -2.0, -0.5]), "wfe_axial": 0.001})
    mod.aoi_report = lambda t, **kw: [{"aoi_spread_deg": float("nan")}, {"aoi_spread_deg": 13.5}]
    mod.packaging_report = lambda t, **kw: {"shroud_over_D": 1.25, "length_m": 8.5}
    mod.pupil_quality = pupil_quality
    g = read_geometry(GEOMETRY)
    gpath = str(tmp_path / "g.json")
    write_geometry(gpath, g["chosen"], g["hist"])
    out = str(tmp_path / "o")
    return mod.main(out, geometry=gpath, figures=False), out


def test_a_failed_pupil_quality_ends_the_run_with_the_files_written_and_no_pq(tmp_path, capsys):
    def boom(*a, **k):
        raise RuntimeError("pupil boom")
    ws, out = _run_fake(tmp_path, boom)
    lines = capsys.readouterr().out.split("\n")
    assert "[6] pupil_quality failed: pupil boom" in lines and "pq" not in ws
    assert os.path.isfile(os.path.join(out, "tma_3plus1_polsafe.in")) and os.path.isfile(
        os.path.join(out, "tma_3plus1_polsafe.json"))
    # MATLAB's max([aoi.aoi_spread_deg]) skips the NaN
    assert "[7] worst AOI spread 13.5 deg -> MEETS the preference (limit 15)" in lines and ws["gfile"].endswith("g.json")
