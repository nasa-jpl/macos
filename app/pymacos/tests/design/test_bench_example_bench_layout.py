"""The bench example `example_bench_layout` run whole in Python beside what MATLAB made of it
(`ref/benches/templates/example_bench_layout/`, `ref/benches/README.md`).  Comparisons are EXACT (`bench_common.same`)
but where a test names a bound, with the measured value and its cause."""
import os

import pytest

import bench_common as B
import d5t_common as C

SCRIPT = "example_bench_layout"
FOLDER = "bench_layout"
PATH = B.template_path(FOLDER, SCRIPT)
# what MATLAB's workspace holds that cannot be compared, each by name with its reason
SKIP = {"b": "the bench object: MATLAB's record holds its class name only (the chain it built is compared through "
             "the printed text and the decks)",
        "shift": "a function handle (MATLAB's record holds its text)",
        "f1": "a figure handle", "f2": "a figure handle", "fsk": "a figure handle"}
# A bound is {dotted name: largest relative difference of that number}, each with its measured value and its cause.
# Cause of all of them: `beam_focus` reads the wavefront by a least-squares fit over the 3001 rays of a tall matrix
# (MATLAB's backslash), which `pymacos.design.mlab.lsq` does not reproduce to the last bit (its docstring: within a few
# units in the last place of the largest coefficient).  `bf0` is the beam of the seed deck at the DM, `bfA` that of
# stage A's; `out.dm_focus_seed` and `out.dm_focus` hold the same two structs.  Measured 2026-12-28 (ten times the
# measured value, rounded up to one digit); not measured on another machine.  Every other number of the run is equal.
#   defocus 1.57e-16, rms_focus_out 6.31e-16, pv_focus_out 9.4e-14, curvature 7.81e-16, to_focus 1.89e-16 (of bf0);
#   pv_focus_out 1.69e-16 (of bfA)
_BF0 = {"defocus": 2e-15, "rms_focus_out": 7e-15, "pv_focus_out": 1e-12, "curvature": 8e-15, "to_focus": 2e-15}
_BFA = {"pv_focus_out": 2e-15}
BOUNDS = {}
for _v in ("bf0", "out.dm_focus_seed"):
    BOUNDS.update({"%s.%s" % (_v, k): x for k, x in _BF0.items()})
for _v in ("bfA", "out.dm_focus"):
    BOUNDS.update({"%s.%s" % (_v, k): x for k, x in _BFA.items()})

pytestmark = pytest.mark.template


@pytest.fixture(scope="module")
def out1(tmp_path_factory):
    return str(tmp_path_factory.mktemp("layout_run1") / "out")


@pytest.fixture(scope="module")
def run1(out1):
    text, ws, sec, counts = B.run_counted(PATH, out1, False)
    print("\n%s: %.1f s in Python (MATLAB: %.1f s); optimizer calls (search, evaluations, iterations): %s"
          % (SCRIPT, sec, float(B.load_ref(SCRIPT).seconds), counts))
    return text, ws, sec, counts


def test_printed_text_equals_matlabs(run1, out1):
    py = C.norm_text(run1[0], out1)
    ref = C.norm_text(B.ref_text(SCRIPT), "")
    assert len(ref) > 25 and not any("Warning" in x for x in ref)
    # off a strict machine the lines from Stage A on hold numbers the optimizers made
    B.text_same(py, ref, "layout text", solved_from=r"^=== Stage A")


def test_every_variable_equals_matlabs(run1, out1):
    ref = B.load_ref(SCRIPT).ws
    assert "L1s" in ref._fieldnames and "bfA" in ref._fieldnames and "out" in ref._fieldnames
    n = B.same(run1[1], ref, "layout ws", skip=SKIP, bounds=BOUNDS, here=out1)
    assert run1[1]["b"] == {"class": "Bench", "n_elt": 13, "name": "bench_layout"}
    print("\nlayout: %d variables compared, %d skipped by name; bounded leaves that differ: %s"
          % (n, len(SKIP), B.seen_report("layout ws")))


# the elements whose numbers a search made (used off a strict machine only): L1's powered surface (3) after stage A, L2's
# (10) after stage B, and the trimmed detector (13); the seed deck is the bench class's arithmetic alone
@pytest.mark.parametrize("deck,solved", [("bench_layout_seed.in", ()), ("bench_layout_stageA.in", (3,)),
                                         ("bench_layout_stageB.in", (3, 10)), ("bench_layout_opt.in", (3, 10, 13))])
def test_saved_deck_equals_matlabs(run1, out1, deck, solved):
    B.deck_same(os.path.join(out1, deck), os.path.join(B.ref_dir(SCRIPT), deck), "layout " + deck, set(solved))


def test_saved_output_equals_matlabs(run1, out1):
    B.json_equals_mat(os.path.join(out1, "bench_layout.json"), B.ref_out(SCRIPT, "bench_layout.mat"),
                      "layout out", BOUNDS)
    assert not os.path.exists(os.path.join(out1, "bench_layout.mat"))


def test_unknown_override_and_nonempty_out(tmp_path):
    B.cli_checks(PATH, tmp_path, SCRIPT)


def test_figures_write_the_pictures_of_matlabs_record(tmp_path):
    out = str(tmp_path / "fig")
    text, ws, _sec, _c = B.run_counted(PATH, out, True)
    assert B.pictures(SCRIPT, out) == ["bench_layout_params.png", "bench_layout_view_rx.png",
                                       "bench_layout_view_std.png"]          # all three, not empty
    assert "skipped (" not in text and "parameter schematic:" in text and "rendered:" in text
    assert "f1" not in ws and "f2" not in ws and "fsk" not in ws
