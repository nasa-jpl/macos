"""Step D5, slice S1: the spec's file forms (JSON, and MATLAB's .mat read), `describe`, MATLAB's own tests of the
class that this slice can run, and Diff's own sensitivity."""
import json
import math
import os

import numpy as np
import pytest
import scipy.io

from d5_cases import CASES, FIXTURES, TWO_MIRROR, Diff, fixture_designs, load_ref, make2_, ref_spec, REFDIR
from pymacos.design.errors import DesignError
from pymacos.design.telescope import Telescope, specio

REF = load_ref()
SPEC_IN = ("tma_asph", "tma_pole")
ALL = [(n, "spec") for n in CASES] + [(n, "spec_in") for n in SPEC_IN]


def _no_const(name):
    raise AssertionError("not strict JSON: " + name)


# ---- 5. JSON ----------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("name,field", ALL)
def test_json_roundtrip_exact(name, field):
    sp = ref_spec(REF, name, field)
    txt = specio.spec_to_json_text(sp)
    json.loads(txt, parse_constant=_no_const)               # strict JSON
    back = specio.spec_from_json_text(txt)
    assert Diff(back, sp, tol=0).out == []                   # exact: keys, types, shapes, values, NaN in place


def test_json_nan_inf_written_as_strings_and_read_back():
    sp = ref_spec(REF, "tma")
    sp["mirrors"][0]["conic"] = float("-inf")
    sp["mirrors"][1]["conic"] = float("inf")
    txt = specio.spec_to_json_text(sp)
    assert '"NaN"' in txt and '"Infinity"' in txt and '"-Infinity"' in txt
    back = specio.spec_from_json_text(txt)
    assert back["mirrors"][0]["conic"] == float("-inf") and back["mirrors"][1]["conic"] == float("inf")
    assert math.isnan(back["mirrors"][2]["t"])
    assert back["mirrors"][2]["t"] is not None


def test_json_reader_refuses_a_bare_nan_and_wrong_format(tmp_path):
    with pytest.raises(DesignError) as ei:
        specio.spec_from_json_text('{"format": "pydesign.telescope.spec", "version": 1, "spec": {"wavelength": NaN}}')
    assert ei.value.identifier == "pydesign:telescope:spec:badJson"
    with pytest.raises(DesignError) as ei:
        specio.spec_from_json_text('{"format": "other", "version": 1, "spec": {}}')
    assert ei.value.identifier == "pydesign:telescope:spec:format"
    with pytest.raises(DesignError) as ei:
        specio.spec_from_json_text('{"format": "pydesign.telescope.spec", "version": 2, "spec": {}}')
    assert ei.value.identifier == "pydesign:telescope:spec:version"


def test_json_reader_refuses_unknown_key():
    txt = '{"format": "pydesign.telescope.spec", "version": 1, "spec": {"surprise": 1}}'
    with pytest.raises(DesignError) as ei:
        specio.spec_from_json_text(txt)
    assert ei.value.identifier == "pydesign:telescope:spec:unknownKey"


@pytest.mark.parametrize("name", ["cass_hole", "tma_fold", "tma_declare", "mersenne"])
def test_save_load_spec_gives_from_spec(name, tmp_path):
    t = CASES[name]()
    path = str(tmp_path / "s.json")
    t.save_spec(path)
    with open(path, "r", encoding="utf-8") as fh:
        doc = json.load(fh)
    assert doc["format"] == "pydesign.telescope.spec" and doc["version"] == 1
    t2 = Telescope.load_spec(path)
    expect = Telescope.from_spec_(t.spec).spec
    assert Diff(t2.spec, expect, tol=0).out == []


def test_save_spec_refuses_mat(tmp_path):
    t = CASES["cass"]()
    p = str(tmp_path / "x.mat")
    with pytest.raises(DesignError) as ei:
        t.save_spec(p)
    assert ei.value.identifier == "pydesign:telescope:save_spec:mat"
    assert not os.path.exists(p)
    with pytest.raises(DesignError):
        t.save_spec(str(tmp_path / "X.MAT"))


@pytest.mark.parametrize("name", ["cass_hole", "tma_fold", "mersenne", "tma_declare"])
def test_load_spec_reads_a_mat_in_matlab_layout(name, tmp_path):
    """A .mat file with a variable `spec`, in the layout MATLAB's save gives (struct arrays as struct arrays, a
    cell of text as a cell, numbers as double), written by scipy from the stored MATLAB struct itself."""
    raw = scipy.io.loadmat(os.path.join(REFDIR, "d5_emit.mat"), struct_as_record=True)["REF"]
    spec_rec = raw[0, 0][name][0, 0]["spec"]
    p = str(tmp_path / "spec_in.mat")
    scipy.io.savemat(p, {"spec": spec_rec})
    got = Telescope.load_spec(p)
    expect = Telescope.from_spec_(ref_spec(REF, name))
    assert Diff(got.spec, expect.spec, tol=0).out == []
    # and the spec read straight from the file equals the stored one (rx_path included)
    assert Diff(specio.read_spec(p), ref_spec(REF, name), tol=0).out == []


# ---- 6. describe ------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", TWO_MIRROR)
def test_describe_matches_matlab_text(name, capsys):
    CASES[name]().describe()
    out = capsys.readouterr().out
    s = getattr(REF, name)
    assert out == s.describe


def test_describe_nmirror_prints_the_layout_table(capsys):
    """Slice S2 replaced the S1 stub (which raised NotImplementedError): the N-mirror describe prints; its text is
    compared with MATLAB's in test_d5s2_*.py."""
    CASES["tma"]().describe()
    out = capsys.readouterr().out
    assert out.startswith("macos.design.Telescope  (family=tma, 3 mirrors)\n")


# ---- 7. MATLAB's own tests (tests/tDesignTelescope.m) ------------------------------------------------------------
ABS_TOL_RK = 1e-5            # tDesignTelescope AbsTolRK: fixtures rounded to ~1e-6


def test_layout_conics_vs_fixtures():
    """tDesignTelescope.test_layout_conics_vs_fixtures: R1, R2, sep, BFD, K1, K2 of every fixture, AbsTol 1e-5."""
    designs = fixture_designs()
    assert len(designs) == 5
    for fx in designs:
        inp = fx["inputs"]
        t = make2_(fx["family"], inp["D_m"], inp["f_m"], inp["m"], inp["beta"])
        d = t.spec["derived"]
        fo, fc = fx["first_order"], fx["conics"]
        for got, want, nm in ((d["R1"], fo["R1_m"], "R1"), (d["R2"], fo["R2_m"], "R2"),
                              (d["sep"], fo["M1_M2_sep_m"], "sep"), (d["bfd"], fo["back_focal_dist_m"], "BFD"),
                              (d["K1"], fc["K1"], "K1"), (d["K2"], fc["K2"], "K2")):
            assert abs(got - want) <= ABS_TOL_RK, "%s: %s: %r vs %r" % (fx["name"], nm, got, want)


def test_describe_runs_clean(capsys):
    t = make2_("RC", 2.4, 57.6, 10.4, 0.271)
    t.describe()
    assert capsys.readouterr().out.startswith("macos.design.Telescope  (family=ritchey_chretien)")


def test_save_spec_roundtrip(tmp_path):
    """tDesignTelescope.test_save_spec_roundtrip, with the JSON file (a .mat is refused when Python writes)."""
    t = make2_("Dall-Kirkham", 1.0, 8.0, 4.0, 0.125)
    f = str(tmp_path / "dk.json")
    t.save_spec(f)
    t2 = Telescope.load_spec(f)
    assert t2.spec["family"] == t.spec["family"] == "dall_kirkham"
    assert abs(t2.spec["derived"]["K1"] - t.spec["derived"]["K1"]) <= 1e-12
    assert abs(t2.spec["derived"]["K2"] - t.spec["derived"]["K2"]) <= 1e-12


def test_unit_sugar_mm_equals_m():
    tm = make2_("Cassegrain", 1.0, 8.0, 4.0, 0.125)
    tmm = Telescope(family="Cassegrain", aperture_diameter_mm=1000, system_fnum=8, primary_fnum=2, BFD_mm=250,
                    model_size=128, grid_npts=21)
    assert abs(tmm.spec["derived"]["R1"] - tm.spec["derived"]["R1"]) <= 1e-12
    assert abs(tmm.spec["derived"]["bfd"] - tm.spec["derived"]["bfd"]) <= 1e-12
    assert tmm.spec["derived"]["bfd"] != 0 and tmm.spec["derived"]["R1"] != 0


# ---- the tests of the comparison itself: it can fail ---------------------------------------------------------------
def test_diff_sees_a_changed_number_a_type_and_a_key():
    ref = ref_spec(REF, "cass")
    sp = CASES["cass"]().spec
    assert Diff(sp, ref, ignore=("rx_path",)).out == []
    sp["derived"]["K2"] *= 1 + 1e-12
    assert Diff(sp, ref, ignore=("rx_path",)).out
    sp = CASES["cass"]().spec
    sp["model_size"] = float(sp["model_size"])
    assert Diff(sp, ref, ignore=("rx_path",)).out
    sp = CASES["cass"]().spec
    sp["extra"] = 1.0
    assert Diff(sp, ref, ignore=("rx_path",)).out
    sp = CASES["cass"]().spec
    sp["elt"][1]["Vpt"][2] = 0.0
    assert Diff(sp, ref, ignore=("rx_path",)).out


def test_largest_relative_difference_seen_is_reported():
    Diff.max_rel = 0.0
    for n in TWO_MIRROR:
        Diff(CASES[n]().spec, ref_spec(REF, n), ignore=("rx_path",))
    assert Diff.max_rel <= 1e-14
    print("largest relative difference, two-mirror specs: %.3g" % Diff.max_rel)
