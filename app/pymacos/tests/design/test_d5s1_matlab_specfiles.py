"""Step D5, slice S1: spec files written by MATLAB's own `Telescope.save_spec` (ref/d5/specfiles, made by
ref/d5/export_d5_specfiles.m), read by `specio.read_spec` and `Telescope.load_spec`.  The other tests of the reader
use files scipy wrote; these four are MATLAB's."""
import os

import pytest
import scipy.io

from d5_cases import Diff
from pymacos.design.telescope import Telescope, specio

REFDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref", "d5")
REF = scipy.io.loadmat(os.path.join(REFDIR, "d5_emit.mat"), squeeze_me=True, struct_as_record=False)["REF"]
NAMES = ("cass_hole", "tma_fold", "mersenne", "tma_declare")


def _stored(name):
    sp = specio.spec_from_matlab(getattr(REF, name).spec)
    sp.pop("rx_path")                                     # the export removed it before the save
    return sp


@pytest.mark.parametrize("name", NAMES)
def test_read_spec_of_matlabs_own_file(name):
    sp = specio.read_spec(os.path.join(REFDIR, "specfiles", name + "_spec.mat"))
    assert "rx_path" not in sp
    d = Diff(sp, _stored(name), tol=0.0)
    assert d.out == [], d.out


@pytest.mark.parametrize("name", NAMES)
def test_load_spec_of_matlabs_own_file(name):
    t = Telescope.load_spec(os.path.join(REFDIR, "specfiles", name + "_spec.mat"))
    ref = Telescope.from_spec_(_stored(name))
    d = Diff(t.spec, ref.spec, tol=0.0)
    assert d.out == [], d.out
    assert len(t.spec["elt"]) == len(_stored(name)["elt"])
    if name == "tma_fold":                                # the fold is carried, and the resolved elements with it
        assert [e["name"] for e in t.spec["elt"]] == ["M1", "M2", "FM", "M3", "FP"]


def test_values_by_hand_from_the_matlab_calls():
    """The two tests above compare two readings by the same converter.  These values come from the MATLAB calls of
    export_d5_specfiles.m, not from any reading."""
    rd = lambda n: specio.read_spec(os.path.join(REFDIR, "specfiles", n + "_spec.mat"))
    c = rd("cass_hole")
    assert c["family"] == "cassegrain" and "is_nmirror" not in c
    assert type(c["model_size"]) is int and c["model_size"] == 128 and c["sampling"] == 21
    assert c["in"] == {"D": 1.0, "system_fnum": 8.0, "primary_fnum": 2.0, "BFD": 0.25}
    assert c["holes"] == [{"name": "M1", "r": 0.15}]
    assert c["field_points"].shape == (1, 2) and c["field_points"].dtype == float
    assert [e["name"] for e in c["elt"]] == ["M1", "M2", "FP"] and c["elt"][0]["pole"] is None
    assert c["elt"][1]["Vpt"].tolist() == [0.0, 0.0, -1.55] and c["derived"]["R1"] == 4.0
    f = rd("tma_fold")
    assert f["is_nmirror"] is True and len(f["mirrors"]) == 3
    assert [m["R"] for m in f["mirrors"]] == [8.0, 2.0, 4.0] and f["mirrors"][1]["t"] == 4.5
    assert f["mirrors"][2]["derive"] is True and f["mirrors"][0]["derive"] is False
    assert f["mirrors"][2]["t"] != f["mirrors"][2]["t"]                      # NaN: the derived spacing
    assert len(f["folds"]) == 1 and f["folds"][0]["after"] == "M2" and f["folds"][0]["dist"] == 2.0
    assert f["folds"][0]["to"].tolist() == [0.0, 1.0, 0.0]
    assert type(f["derived"]["N"]) is int and f["derived"]["N"] == 3
    m = rd("mersenne")
    assert m["afocal"]["name"] == "ColdStop" and m["afocal"]["aligned"] is False
    assert m["mirrors"][1]["convex"] is True and m["mirrors"][1]["conic"] == -1.0
    assert m["derived"]["EFL"] == float("inf") and m["elt"][2]["kind"] == "Reference"
    d = rd("tma_declare")
    assert d["declare_apertures"] == ["M1"]
