"""Step D8c: the template `singlet` run as a user runs it, beside MATLAB's own three runs of it
(ref/d8/templates/d8t_singlet.mat defaults, d8t_singlet_inf.mat NSCAN 0, d8t_singlet_fin.mat NSCAN 0 and OBJECT_MM 300).
Compared: the output struct, the printed text, the files; and the asserts of MATLAB's own tLensSinglet on the same runs.
Exact where d5_cases.strict() is True; elsewhere the rule of machine_spread.py (d8_cases: step D8d).  The leg of tLensSinglet that compares
the lens tools with the IODC 2010 evaluator needs MATLAB's challenges/iodc2010 and is not ported."""
import os

import pytest

import d5_cases
import d8_cases as D
from pymacos.design.errors import DesignError

GROUP, NAME = "35_lenses", "singlet"
RUNS = {"singlet": {}, "singlet_inf": {"NSCAN": 0}, "singlet_fin": {"NSCAN": 0, "OBJECT_MM": 300}}

MODNAME = "d8c singlet"

pytestmark = pytest.mark.template


@pytest.fixture(scope="module", autouse=True)
def _mode_line():
    """The one line naming the mode this module ran and what it compared (shown under -s)."""
    yield
    print("\n" + D.tally_line(MODNAME))


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    """Each run once, in its own folder: tag -> (text, out, seconds, folder)."""
    res = {}
    for tag, kw in RUNS.items():
        d = str(tmp_path_factory.mktemp(tag) / "out")
        text, out, sec, warns = D.run_template(GROUP, NAME, d, **kw)
        res[tag] = (text, out, sec, d, warns)
    return res


@pytest.mark.parametrize("tag", list(RUNS))
def test_output_equals_matlabs(runs, tag):
    text, out, sec, d, warns = runs[tag]
    R = D.template_ref(tag)
    c = D.compare_output(out, R, d, tag)
    D.tally(MODNAME, leaves=c.n)
    print("\n%s; Python %.1f s (MATLAB %.1f s); strict machine: %s" % (c, sec, float(R.seconds), d5_cases.strict()))
    assert c.n > 20
    c.check()


@pytest.mark.parametrize("tag", list(RUNS))
def test_printed_text_equals_matlabs(runs, tag):
    text, out, sec, d, warns = runs[tag]
    R = D.template_ref(tag)
    py = D.printed_lines(text, d)
    ref = D.printed_lines(str(R.printed))
    assert len(ref) > 15 and not any("Warning" in x for x in ref)
    print("\n%s: %d lines compared" % (tag, len(ref)))
    D.tally(MODNAME, lines=len(ref))
    D.same_text(py, ref, tag + " text")


@pytest.mark.parametrize("tag", list(RUNS))
def test_files_equal_matlabs(runs, tag):
    text, out, sec, d, warns = runs[tag]
    n, eq = D.files_same(d, D.template_ref(tag), tag)
    D.tally(MODNAME, files=n)
    print("\n%s: %d decks and reports compared, %d byte-equal" % (tag, n, eq))
    # the scan's deck only in the default run; byte-equal where the engine is MATLAB's bit for bit (else the rule of files_same)
    assert n == (8 if tag == "singlet" else 7) and (eq == n or not d5_cases.strict())


@pytest.mark.parametrize("tag", list(RUNS))
def test_library_warnings_equal_matlabs(runs, tag):
    warns = runs[tag][4]
    n = D.warnings_equal(warns, D.template_ref(tag), tag + " warnings")
    print("\n%s: %d library warnings in MATLAB's text, %d in Python's" % (tag, n, len(warns)))


def test_figure_is_written_by_the_default_run(runs):
    assert os.path.getsize(os.path.join(runs["singlet"][3], "singlet_bending.png")) > 0
    assert not os.path.exists(os.path.join(runs["singlet_inf"][3], "singlet_bending.png"))     # NSCAN 0: no figure


# ---- MATLAB's own asserts (tLensSinglet) --------------------------------------------------------------------------
def test_matlab_pins_at_infinity(runs):
    o = runs["singlet_inf"][1]
    n = o["n"]
    assert abs(o["X_textbook"] - 2 * (n * n - 1) / (n + 2)) <= 1e-14 * abs(2 * (n * n - 1) / (n + 2))
    assert abs(o["X_textbook"] - 0.7397) <= 1e-4
    assert abs(o["X_calib"] - o["X_textbook"]) <= 2e-3, "CALIB finds the textbook bending"
    assert abs(o["rms_textbook"] - 1.2941) <= 1e-3 * 1.2941, "best-form RMS at f/5 (paraxial focus)"
    assert o["rms_textbook"] < o["rms_convex_plano"] < o["rms_plano_convex"]
    assert o["rms_calib"] <= o["rms_textbook"] * (1 + 1e-4)
    assert abs(o["rms_textbook"] / o["rms_best_textbook"] - 4) <= 0.02 * 4, "balancing focus cuts the RMS fourfold"
    assert os.path.isfile(os.path.join(runs["singlet_inf"][3], "singlet_report.txt"))


def test_matlab_finite_conjugate(runs):
    o = runs["singlet_fin"][1]
    assert abs(o["X_calib"] - o["X_textbook"]) <= 5e-3
    assert o["X_textbook"] < 0.7397 - 0.3, "a near object moves the best form toward equi-convex"


def test_unknown_choice_is_refused_with_matlabs_message(tmp_path):
    mod = D.load_template_module(GROUP, NAME)
    with pytest.raises(DesignError) as ei:
        mod.singlet(OUTDIR=str(tmp_path / "x"), NO_SUCH_CHOICE=1)
    assert str(ei.value) == "singlet: unknown choice NO_SUCH_CHOICE" and ei.value.identifier == ""
    assert not os.path.exists(tmp_path / "x"), "refused before anything is written"
    with pytest.raises(DesignError) as ei:
        mod.singlet()                                   # OUTDIR is required here (MATLAB defaults it beside the file)
    assert "OUTDIR is required" in str(ei.value)
