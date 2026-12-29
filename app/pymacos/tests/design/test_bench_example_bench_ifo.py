"""The bench example `example_bench_ifo` run whole in Python beside what MATLAB made of it
(`ref/benches/templates/example_bench_ifo/`, `ref/benches/README.md`).  Comparisons are EXACT (`bench_common.same`)
but where a test names a bound, with the measured value and its cause."""
import os

import pytest

import bench_common as B
import d5t_common as C

SCRIPT = "example_bench_ifo"
FOLDER = "bench_ifo"
PATH = B.template_path(FOLDER, SCRIPT)
# what MATLAB's workspace holds that cannot be compared, each by name with its reason
SKIP = {"bt": "a bench object: MATLAB's record holds its class name only (the chain it built is compared through "
              "the printed text and the decks)",
        "br": "a bench object: MATLAB's record holds its class name only (the chain it built is compared through "
              "the printed text and the decks)",
        "f1": "a figure handle", "f2": "a figure handle", "fs": "a figure handle"}
# What the complex arithmetic and the engine give is equal to MATLAB's (the quotient, product and abs are the package's
# `cdiv`, `cmul` and `cabs`, equal to MATLAB's on the record of `test_mlab_complex.py`; `Er`, `Et`, `E0`, `E1`, `Ed`, `M`,
# `I`, the phases and `h` are equal).  What remains is the least-squares fit `A\h(msk)`: MATLAB's backslash of a tall matrix
# (3001 x 4) is not reproduced to the last bit by `mlab.lsq` (its docstring).  The fit's results and what is made from
# them are bounded, each at ten times its value measured on 2026-12-28 (relative: |py - ml| / max|ml|), rounded up to one
# digit, each below 1e-6; not measured on another machine.  Measured: R_hat 8.75e-15, c 9.5e-18, h_res 5.01e-11, hf 1.3e-14,
# rmap 5.01e-11, tilt_hat 8.65e-07 (the length of two coefficients of 1e-16: noise of the fit), out.R_hat 8.75e-15,
# out.tilt_hat 8.65e-07, out.resid_nm 2.83e-13.
# Another machine (one Apple-silicon Mac, 2026-12-29: its rays differ from MATLAB's in the last bits).  A number with no
# bound above is within 1e-6 relative there, but for these.  Rule 2, ABSOLUTE second bounds for numbers that are zero but
# for rounding, each ten times the measured worst difference, one digit up (the quantity, its unit, measured, bound):
#   dphi      the phase difference of the two phase estimators (rad): 1.5e-9, 2e-8
#   tilt_hat  the fitted surface tilt, injected 0 (rad): 8.2e-17, 9e-16 (also `out.tilt_hat`)
# Rule 1, RELATIVE second bounds (largest |py - ml| over the largest |ml|), ten times the measured worst, one digit up, for
# the residual of the fit to the truth surface, which is not zero (it is the example's end-to-end processing error,
# 1.4e-3 nm rms) and which the Mac reproduces to 1.7e-4 of its size:
#   h_res (mm) and rmap (nm, the same residual as a map): 1.7e-4, 2e-3
#   out.resid_nm (nm, the rms of that residual): 1.7e-6, 2e-5
OTHER = {"dphi": B.Abs(2e-8), "tilt_hat": B.Abs(9e-16), "out.tilt_hat": B.Abs(9e-16), "h_res": 2e-3, "rmap": 2e-3,
         "out.resid_nm": 2e-5}
# printed lines whose number is zero but for rounding: masked off a strict machine
ZERO_LINES = (r"^deGroot-7 vs Hariharan-5 agreement:", r"^\s*tilt term:")
BOUNDS = {"R_hat": 9e-14, "c": 1e-16, "h_res": 6e-10, "hf": 2e-13, "rmap": 6e-10, "tilt_hat": 9e-6,
          "out.R_hat": 9e-14, "out.tilt_hat": 9e-6, "out.resid_nm": 3e-12}

pytestmark = pytest.mark.template


@pytest.fixture(scope="module")
def out1(tmp_path_factory):
    return str(tmp_path_factory.mktemp("ifo_run1") / "out")


@pytest.fixture(scope="module")
def run1(out1):
    text, ws, sec, counts = B.run_counted(PATH, out1, False)
    print("\n%s: %.1f s in Python (MATLAB: %.1f s)" % (SCRIPT, sec, float(B.load_ref(SCRIPT).seconds)))
    return text, ws, sec, counts


def test_printed_text_equals_matlabs(run1, out1):
    py = C.norm_text(run1[0], out1)
    ref = C.norm_text(B.ref_text(SCRIPT), "")
    assert len(ref) > 40 and not any("Warning" in x for x in ref)
    B.text_same(py, ref, "ifo text", zero_lines=ZERO_LINES)


def test_every_variable_equals_matlabs(run1, out1):
    ref = B.load_ref(SCRIPT).ws
    assert "Er" in ref._fieldnames and "phi7" in ref._fieldnames and "out" in ref._fieldnames
    n = B.same(run1[1], ref, "ifo ws", skip=SKIP, bounds=BOUNDS, here=out1, other=OTHER)
    assert run1[1]["bt"] == {"class": "Bench", "n_elt": 16, "name": "ifo_test"}
    assert run1[1]["br"] == {"class": "Bench", "n_elt": 14, "name": "ifo_ref"}
    print("\nifo: %d variables compared, %d skipped by name; bounded leaves that differ: %s"
          % (n, len(SKIP), B.seen_report("ifo ws")))


@pytest.mark.parametrize("deck", ["ifo_test_arm.in", "ifo_ref_arm.in"])
def test_saved_deck_equals_matlabs(run1, out1, deck):
    B.deck_same(os.path.join(out1, deck), os.path.join(B.ref_dir(SCRIPT), deck), "ifo " + deck)


def test_saved_output_equals_matlabs(run1, out1):
    B.json_equals_mat(os.path.join(out1, "bench_ifo.json"), B.ref_out(SCRIPT, "bench_ifo.mat"), "ifo out", BOUNDS, OTHER)
    assert not os.path.exists(os.path.join(out1, "bench_ifo.mat"))


def test_unknown_override_and_nonempty_out(tmp_path):
    B.cli_checks(PATH, tmp_path, SCRIPT)


def test_figures_write_the_pictures_of_matlabs_record(tmp_path):
    out = str(tmp_path / "fig")
    text, ws, _sec, _c = B.run_counted(PATH, out, True)
    assert B.pictures(SCRIPT, out) == ["ifo_frames_and_phase.png", "ifo_ref_arm_params.png", "ifo_surface_recovery.png",
                                       "ifo_test_arm_params.png"]          # all four, not empty
    assert "skipped (" not in text
    assert "f1" not in ws and "f2" not in ws and "fs" not in ws
