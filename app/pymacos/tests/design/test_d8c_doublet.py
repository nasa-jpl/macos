"""Step D9e: the template `doublet` run as a user runs it, beside MATLAB's own two runs of it (ref/d8/templates/d8t_doublet.mat,
the defaults with the vendor part PAC095AR.14, and d8t_doublet_novendor.mat, VENDOR_PART empty).  Compared: the output struct,
the printed text, the files; and the asserts of MATLAB's own tLensDoublet that belong to the template (`test_template_pins`,
`test_stop_on_a_vertex_goes_on_the_air_side`).  Exact where d5_cases.strict() is True; elsewhere the rule of machine_spread.py
(its two entries are None until the other machine is measured: the other-machine runs are then skipped).  The two legs of
tLensDoublet that test the lens catalogue are step D8's (test_d8a_lens.py)."""
import math
import os
import warnings

import numpy as np
import pytest

import d5_cases
import d8_cases as D
import machine_spread
from pymacos.design import session
from pymacos.design.errors import DesignError, DesignWarning
from pymacos.design.lens import lens_catalog, lens_emit, lens_eval, lens_pupils
from pymacos.design.system import _load_rx

GROUP, NAME = "35_lenses", "doublet"
RUNS = {"doublet": {}, "doublet_novendor": {"VENDOR_PART": ""}}
FILES = {"doublet": 8, "doublet_novendor": 7}          # the .in decks and the report MATLAB wrote (the .mat and the .png aside)
CATALOG_TAIL = "src/+macos/+design/lens_catalog.txt"

MODNAME = "d8c doublet"

pytestmark = pytest.mark.template


@pytest.fixture(scope="module", autouse=True)
def _mode_line():
    """The one line naming the mode this module ran and what it compared (shown under -s)."""
    yield
    print("\n" + D.tally_line(MODNAME))


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    """Each run once, in its own folder: tag -> (text, out, seconds, folder, warnings)."""
    res = {}
    for tag, kw in RUNS.items():
        d = str(tmp_path_factory.mktemp(tag) / "out")
        text, out, sec, warns = D.run_template(GROUP, NAME, d, **kw)
        res[tag] = (text, out, sec, d, warns)
    return res


def _need_measured(tag):
    """Off the strict machine a run whose table entry is None has no rule yet (the lead measures it): skip, unless
    this run IS the measurement (PYDESIGN_MEASURE)."""
    if not d5_cases.strict() and not d5_cases.measuring() and machine_spread.MACHINE_SPREAD.get(tag) is None:
        pytest.skip("%s: no other-machine spread measured yet (machine_spread.py)" % tag)


@pytest.mark.parametrize("tag", list(RUNS))
def test_output_equals_matlabs(runs, tag):
    _need_measured(tag)
    text, out, sec, d, warns = runs[tag]
    R = D.template_ref(tag)
    # the catalogue's table path is the library's own folder: MATLAB's record reads <LIB>/...; compared by its tail below
    skip = ("out.vendor.vendor.file",) if tag == "doublet" else ()
    c = D.compare_output(out, R, d, tag, skip=skip)
    D.tally(MODNAME, leaves=c.n)
    print("\n%s; Python %.1f s (MATLAB %.1f s); strict machine: %s" % (c, sec, float(R.seconds), d5_cases.strict()))
    assert c.n > 60
    c.check()


def test_the_catalog_table_path_is_the_librarys():
    R = D.template_ref("doublet")
    assert str(R.out.vendor.vendor.file) == "<LIB>/" + CATALOG_TAIL
    # the Python run's own path, from the library function the template calls
    f = lens_catalog("PAC095AR.14")[1]["file"].replace(os.sep, "/")
    assert f.endswith("/" + CATALOG_TAIL), f


def test_the_vendor_part_is_the_catalogs(runs):
    v = runs["doublet"][1]["vendor"]
    assert v["part"] == "PAC095AR.14" and v["vendor"]["vendor"] == "Newport"
    assert runs["doublet_novendor"][1]["vendor"] == {}


@pytest.mark.parametrize("tag", list(RUNS))
def test_printed_text_equals_matlabs(runs, tag):
    _need_measured(tag)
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
    _need_measured(tag)
    text, out, sec, d, warns = runs[tag]
    n, eq = D.files_same(d, D.template_ref(tag), tag)
    D.tally(MODNAME, files=n)
    print("\n%s: %d decks and reports compared, %d byte-equal" % (tag, n, eq))
    assert n == FILES[tag] and (eq == n or not d5_cases.strict())
    assert os.path.getsize(os.path.join(d, "doublet_focus.png")) > 0
    assert os.path.getsize(os.path.join(d, "doublet.json")) > 0


@pytest.mark.parametrize("tag", list(RUNS))
def test_library_warnings_equal_matlabs(runs, tag):
    _need_measured(tag)
    warns = runs[tag][4]
    n = D.warnings_equal(warns, D.template_ref(tag), tag + " warnings")
    print("\n%s: %d library warnings in MATLAB's text, %d in Python's" % (tag, n, len(warns)))


# ---- MATLAB's own asserts (tLensDoublet.test_template_pins), on the run with no vendor part -----------------------
def test_matlab_template_pins(runs):
    out = runs["doublet_novendor"][1]
    z0 = np.asarray(out["bfl_paraxial_achromat"])
    zE = np.asarray(out["bfl_engine_achromat"])
    assert abs(z0[0] - z0[2]) < 1e-10, "paraxial achromat: F and C at one focus"
    assert float(np.max(np.abs((zE - zE[1]) - (z0 - z0[1])))) <= 1e-6, "engine focal shift (3 traces) = y-nu"
    assert abs(out["secondary_engine"] - (-out["secondary_textbook"])) <= 0.03 * abs(-out["secondary_textbook"]), \
        "secondary spectrum vs textbook"
    rc, r0, r1 = np.asarray(out["rms_calib"]), np.asarray(out["rms_paraxial"]), np.asarray(out["rms_calib_d"])
    assert abs(float(rc.max()) - 0.0759) <= 0.02 * 0.0759
    assert float(rc.max()) < float(r0.max()) / 3
    assert r1[1] < 0.01, "d alone nulls d"
    assert r1[2] > 2 * rc[2], "... and lets C go"


# ---- MATLAB's tLensDoublet.test_stop_on_a_vertex_goes_on_the_air_side, whole (builds its own lens) ------------------
def test_matlab_stop_on_a_vertex_goes_on_the_air_side(tmp_path):
    session.macos(128)
    L = lens_catalog("PAC095AR.14")[0]
    lam, EPD, N = 632.8, 60, L.N
    zr = L.z[N - 1]

    def pup(zs):
        return lens_pupils(L, lam, stop=[zs, math.nan], epd=EPD)

    def deck(P, tag, **kw):
        return lens_emit(L, P, str(tmp_path / (tag + ".in")), nGridpts=63, stop_clips=True, **kw)

    # the rear vertex: air behind, so the stop follows the last surface
    Pr = pup(zr)
    Er = deck(Pr, "rear")
    assert Er["stop_after"] == N
    assert Er["iStop"] == Er["iSurf"][N - 1] + 1
    # the reference (a stop just behind the lens) and the old order (the stop inside the glass)
    Pb = pup(zr + 1e-6)
    Eb = deck(Pb, "behind")
    assert Eb["iStop"] == Eb["iSurf"][N - 1] + 1
    Eo = deck(Pr, "inglass", stop_after=N - 1)
    assert Eo["iStop"] == Eo["iSurf"][N - 1] - 1
    for th in (0, 5):
        _load_rx(Er["path"])
        Fr = lens_eval(Er, Pr, th)
        _load_rx(Eb["path"])
        Fb = lens_eval(Eb, Pb, th)
        _load_rx(Eo["path"])
        Fo = lens_eval(Eo, Pr, th)
        assert abs(Fr["rms_waves"] - Fb["rms_waves"]) <= 1e-7 * abs(Fb["rms_waves"]), "RMS at %g deg" % th
        assert Fr["nLost"] == Fb["nLost"], "lost rays at %g deg" % th
        assert Fo["nLost"] > Fr["nLost"] + 5, "the stop inside the glass clips more rays at %g deg" % th
        assert abs(Fo["rms_waves"] / Fr["rms_waves"] - 1) > 1e-3, "... and reads a different RMS at %g deg" % th

    # the front vertex: air ahead, the stop leads (the templates' case, unchanged)
    Ef = deck(pup(0), "front")
    assert Ef["stop_after"] == 0
    assert Ef["iStop"] == 1

    # the cemented vertex: glass on both sides -> the stop leads, with a warning
    Pc = pup(L.z[1])
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        Ec = deck(Pc, "cemented")
    ids = [x.message.identifier for x in w if isinstance(x.message, DesignWarning)]
    assert ids == ["macos:design:lens_emit:stopSide"], ids
    assert Ec["stop_after"] == 1
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        Ec2 = deck(Pc, "cemented2", stop_after=2)
    assert not [x for x in w if isinstance(x.message, DesignWarning)], "warning-free"
    assert Ec2["iStop"] == Ec2["iSurf"][1] + 1

    # must-fail: a side the stop is not on
    for sa in (1, N + 1):
        with pytest.raises(DesignError) as ei:
            deck(Pr, "bad", stop_after=sa)
        assert ei.value.identifier == "macos:design:lens_emit:stopAfter"


def test_unknown_choice_is_refused_with_matlabs_message(tmp_path):
    mod = D.load_template_module(GROUP, NAME)
    with pytest.raises(DesignError) as ei:
        mod.doublet(OUTDIR=str(tmp_path / "x"), NO_SUCH_CHOICE=1)
    assert str(ei.value) == "doublet: unknown choice NO_SUCH_CHOICE" and ei.value.identifier == ""
    assert not os.path.exists(tmp_path / "x"), "refused before anything is written"
    with pytest.raises(DesignError) as ei:
        mod.doublet()
    assert "OUTDIR is required" in str(ei.value)
