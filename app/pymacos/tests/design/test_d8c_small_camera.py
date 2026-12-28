"""Step D8c: the template `small_camera` run as a user runs it, beside MATLAB's own two runs of it
(ref/d8/templates/d8t_small_camera.mat the defaults; d8t_small_camera_off.mat D_MM 200, EFL_MM 2400, PIXEL_UM 9).
Compared: the output struct, the printed text, the files; and the asserts of MATLAB's own tSmallCamera on the default run.
Exact where d5_cases.strict() is True; elsewhere the rule of machine_spread.py (d8_cases: step D8d).

`out.opts.DECK` is MATLAB's `<LIB>/templates/36_cameras/small_camera/small_camera.in`; the Python run's path is its own
and must end with the same tail.  The one note the Python template prints (the layout panels are not drawn in Python yet;
fix-list item B47) is MATLAB's `macos.view_rx` panels missing from the figure: it is dropped from the printed text after it
is asserted to appear exactly once; the figure is checked to exist and not be empty, and nothing else."""
import math
import os

import numpy as np
import pytest

import d5_cases
import d8_cases as D
from pymacos.design.errors import DesignError
from pymacos.design.glass import glass
from pymacos.design.mlmath import tand

GROUP, NAME = "36_cameras", "small_camera"
RUNS = {"small_camera": {}, "small_camera_off": {"D_MM": 200, "EFL_MM": 2400, "PIXEL_UM": 9}}
SKIP = ("out.opts.DECK",)                  # compared by its tail in test_the_deck_path_is_the_templates
NOTE = ("small_camera: the layout panels are not drawn in Python yet;",)
DECK_TAIL = "templates/36_cameras/small_camera/small_camera.in"
MODNAME = "d8c small_camera"

pytestmark = pytest.mark.template


@pytest.fixture(scope="module", autouse=True)
def _mode_line():
    """The one line naming the mode this module ran and what it compared (shown under -s)."""
    yield
    print("\n" + D.tally_line(MODNAME))


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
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
    c = D.compare_output(out, R, d, tag, skip=SKIP)
    D.tally(MODNAME, leaves=c.n)
    print("\n%s; Python %.1f s (MATLAB %.1f s); strict machine: %s" % (c, sec, float(R.seconds), d5_cases.strict()))
    assert c.n > 500
    c.check()


@pytest.mark.parametrize("tag", list(RUNS))
def test_printed_text_equals_matlabs(runs, tag):
    text, out, sec, d, warns = runs[tag]
    ref = D.printed_lines(str(D.template_ref(tag).printed))
    assert sum(x.startswith(NOTE[0]) for x in text.split("\n")) == 1, "the note appears exactly once"
    py = D.printed_lines(text, d, drop=NOTE)
    assert len(ref) > 40 and not any("Warning" in x for x in ref)
    print("\n%s: %d lines compared" % (tag, len(ref)))
    D.tally(MODNAME, lines=len(ref))
    D.same_text(py, ref, tag + " text")


@pytest.mark.parametrize("tag", list(RUNS))
def test_files_equal_matlabs(runs, tag):
    text, out, sec, d, warns = runs[tag]
    n, eq = D.files_same(d, D.template_ref(tag), tag)
    D.tally(MODNAME, files=n)
    print("\n%s: %d decks and reports compared, %d byte-equal" % (tag, n, eq))
    assert n == 10 and (eq == n or not d5_cases.strict())
    assert os.path.getsize(os.path.join(d, "small_camera_field.png")) > 0


def test_the_deck_of_the_folder_is_the_templates_input():
    mine = os.path.join(os.path.dirname(D.template_path("36_cameras", "small_camera")), "small_camera.in")
    with open(mine, "rb") as fh:
        raw = fh.read()
    assert raw.startswith(b"% small_camera.in -- the small dedicated imager") and b"\r" not in raw
    assert raw.count(b"EltName=") == 13 and raw.count(b"\n") == 264
    D.tally(MODNAME, lines=264)


@pytest.mark.parametrize("tag", list(RUNS))
def test_the_deck_path_is_the_templates(runs, tag):
    ml = str(D.template_ref(tag).out.opts.DECK)
    assert ml == "<LIB>/" + DECK_TAIL, ml
    py = runs[tag][1]["opts"]["DECK"].replace(os.sep, "/")
    assert py.endswith("/" + DECK_TAIL), py


@pytest.mark.parametrize("tag", list(RUNS))
def test_library_warnings_equal_matlabs(runs, tag):
    warns = runs[tag][4]
    n = D.warnings_equal(warns, D.template_ref(tag), tag + " warnings")
    print("\n%s: %d library warnings in MATLAB's text, %d in Python's" % (tag, n, len(warns)))


# ---- MATLAB's own asserts (tSmallCamera), on the default run --------------------------------------------------------
@pytest.fixture(scope="module")
def o(runs):
    return runs["small_camera"][1]


def test_matlab_deck_ab(o):
    ab = np.asarray(o["ab"])
    assert float(np.max(np.abs(ab[0, :] - ab[1, :]))) < 1e-8, "builder vs the deck"
    assert float(np.min(ab)) > 1e-3, "the A/B is not a vacuous zero"


def test_matlab_first_order_against_the_design(o):
    C = o["C1"]
    assert abs(C["par"]["yP_unit"] - 3500) <= 5e-3 * 3500
    assert abs(C["par"]["fno"] - 10) <= 0.05
    assert abs(13e-3 / C["par"]["yP_unit"] * 1e6 - 3.7) <= 0.05
    assert abs(2 * o["half0"] - 0.44) <= 0.01
    M = o["deck"]["M"]
    f1 = M["R1"] / 2
    m, b = o["m"], o["beta"]
    cs = ((m + 1) / (m - 1)) ** 2                                  # Schroeder Table 6.1
    K1rc = -1 - 2 * (1 + b) / (m ** 2 * (m - b))
    K2rc = -cs - 2 * m * (m + 1) / ((m - b) * (m - 1) ** 3)
    assert abs(M["sep"] - f1 * (m - b) / (m + 1)) <= 1e-10 * abs(f1 * (m - b) / (m + 1)), "the (m, beta) solve"
    assert abs(M["K1"] - K1rc) <= 0.005
    assert abs(M["K2"] - K2rc) <= 0.03
    assert abs(M["K2"] + cs) > 0.1


def test_matlab_in_focus(o):
    C = o["C1"]
    dof = 2 * 700e-6 * C["par"]["fno"] ** 2
    assert abs(C["par"]["z_paraxial"] - o["deck"]["z_img"]) < 0.25 * dof
    assert float(np.max(o["scan_deck"]["rms"])) < 0.0714
    assert C["par"]["hole"]["clears"]


def test_matlab_glasses_band(o):
    assert o["glasses"][:2] == ["BaF8", "SF19"]
    assert abs(float(glass("BaF8", 700)[0]) - 1.61783) <= 1e-5
    assert abs(float(glass("SF19", 700)[0]) - 1.657863) <= 3e-4
    assert float(np.max(o["scan_glass"]["rms"])) < 0.0714
    z = np.asarray(o["zpar_band"])
    assert float(z.max() - z.min()) < 2 * 700e-6 * o["C3"]["par"]["fno"] ** 2


def test_matlab_bare_rc(o):
    assert o["scan_bare"]["rms"][0][-1] > 10 * o["scan_deck"]["rms"][0][-1]
    assert abs(o["scan_bare"]["dist"][0][-1]) < 0.05
    assert o["scan_deck"]["dist"][0][-1] > 1


def test_matlab_spec_design(o):
    C = o["C5"]
    assert abs(C["par"]["efl"] - 3500) <= 1e-9 * 3500
    assert abs(C["par"]["fno"] - 10) <= 1e-9 * 10
    assert abs((C["par"]["z_img"] - C["surf"][-1]["z"]) - 0.127) <= 1e-4
    lost = np.asarray(o["scan_design"]["lost"])
    assert np.array_equal(lost, lost[0, 0] * np.ones(lost.shape)), "only the shadow"
    assert C["par"]["hole"]["clears"]
    assert o["merit"] < o["merit_seed"]
    assert float(np.max(o["scan_design"]["rms"])) < float(np.max(o["scan_glass"]["rms"]))
    assert abs(o["merit"] - 0.0447) <= 0.05 * 0.0447


def test_matlab_layout(o, runs):
    L = o["layout"]
    yR = o["C1"]["par"]["yP_unit"] * float(tand(o["half0"])) * (1 + o["scan_deck"]["dist"][0][-1] / 100)
    assert np.allclose(L["y_det"], [yR, -yR], rtol=2e-3, atol=0), "the edge bundles land at the field's chief height"
    assert os.path.isfile(os.path.join(runs["small_camera"][3], "small_camera_field.png"))


def test_matlab_sampling(o):
    Q = np.asarray(o["Q"])
    lams = np.asarray(o["lams"])
    assert np.allclose(Q, lams * 1e-6 * o["C5"]["par"]["fno"] / 13e-3, rtol=1e-12, atol=0)
    assert abs(Q[1] - 0.538) <= 1e-3


def test_unknown_choice_is_refused_with_matlabs_message(tmp_path):
    mod = D.load_template_module(GROUP, NAME)
    with pytest.raises(DesignError) as ei:
        mod.small_camera(OUTDIR=str(tmp_path / "x"), NO_SUCH_CHOICE=1)
    assert str(ei.value) == "small_camera: unknown choice NO_SUCH_CHOICE" and ei.value.identifier == ""
    assert not os.path.exists(tmp_path / "x"), "refused before anything is written"
    with pytest.raises(DesignError) as ei:
        mod.small_camera(OUTDIR=str(tmp_path / "y"), DECK=str(tmp_path / "no_deck.in"))
    assert "is not there (set DECK)" in str(ei.value) and not os.path.exists(tmp_path / "y")
