"""Step D5, slice S1: the reader of MATLAB's stored spec (specio.spec_from_matlab), the two-mirror specs, the
N-mirror descriptions, and the path through a changed spec (from_spec_).  Known answers: ref/d5/d5_emit.mat."""
import copy

import numpy as np
import pytest

from d5_cases import CASES, NMIRROR, RESOLVED_BY_CALLS, TWO_MIRROR, Diff, load_ref, ref_spec
from pymacos.design.errors import DesignError
from pymacos.design.telescope import Telescope, specio

REF = load_ref()
NAMES = list(CASES)
SPEC_IN = ("tma_asph", "tma_pole")


def _all_specs():
    for n in NAMES:
        yield n, "spec"
    for n in SPEC_IN:
        yield n, "spec_in"


ALL = list(_all_specs())


# ---- 1. the reader ----------------------------------------------------------------------------------------------
def _check_forms(v, path, kind_of_key=None):
    """Forms of rule 2: only float / int / bool / str / None / list / dict / float64 arrays."""
    if isinstance(v, dict):
        for k, x in v.items():
            _check_forms(x, path + "." + k)
    elif isinstance(v, list):
        for i, x in enumerate(v):
            _check_forms(x, "%s[%d]" % (path, i))
    elif isinstance(v, np.ndarray):
        assert v.dtype == np.float64, path
        assert v.ndim in (1, 2), path
    else:
        assert v is None or type(v) in (float, int, bool, str), "%s: %r" % (path, type(v))


@pytest.mark.parametrize("name,field", ALL)
def test_reader_forms(name, field):
    sp = ref_spec(REF, name, field)
    _check_forms(sp, name)
    assert type(sp["model_size"]) is int and type(sp["sampling"]) is int
    assert sp["field_points"].shape == (1, 2) and sp["field_points"].dtype == np.float64
    assert type(sp["source"]) is str and type(sp["wavelength"]) is float
    assert type(sp["field_bias"]) is float and type(sp["aperture_decenter"]) is float
    assert type(sp["in"]["D"]) is float
    assert isinstance(sp["elt"], list) and len(sp["elt"]) >= 3
    for e in sp["elt"]:
        assert e["Vpt"].shape == (3,) and e["psi"].shape == (3,)
        assert type(e["Kr"]) is float and type(e["zElt"]) is float and type(e["provenance"]) is str
        for key in ("pole", "nrm", "ap", "ap_rect", "asph", "freeform"):
            assert key in e
    if "is_nmirror" in sp:
        assert sp["is_nmirror"] is True
        assert len(sp["mirrors"]) >= 3 or name == "mersenne"
        for m in sp["mirrors"]:
            assert type(m["derive"]) is bool and type(m["convex"]) is bool
            assert type(m["R"]) is float and type(m["t"]) is float and type(m["conic"]) is float
        assert type(sp["derived"]["N"]) is int
        assert sp["derived"]["R"].shape == (len(sp["mirrors"]),)
    else:
        assert "mirrors" not in sp and "derived" in sp and type(sp["derived"]["K1"]) is float


@pytest.mark.parametrize("name", NAMES)
def test_reader_same_without_squeeze(name):
    a = ref_spec(REF, name)
    b = ref_spec(load_ref(squeeze_me=False), name)
    assert Diff(a, b, tol=0).out == []


def test_reader_named_shapes():
    assert ref_spec(REF, "tma")["mirrors"][0]["name"] == "M1" and len(ref_spec(REF, "tma")["mirrors"]) == 3
    assert len(ref_spec(REF, "four_mirror")["mirrors"]) == 4
    assert len(ref_spec(REF, "mersenne")["mirrors"]) == 2
    s = ref_spec(REF, "cass_hole")
    assert isinstance(s["holes"], list) and len(s["holes"]) == 1 and s["holes"][0] == {"name": "M1", "r": 0.15}
    s = ref_spec(REF, "tma_fold")
    assert isinstance(s["folds"], list) and len(s["folds"]) == 1
    assert s["folds"][0]["to"].shape == (3,) and s["folds"][0]["name"] == "FM"
    assert ref_spec(REF, "tma_declare")["declare_apertures"] == ["M1"]
    assert ref_spec(REF, "tma_fp")["field_points"].shape == (1, 2)
    assert ref_spec(REF, "tma_bias_decenter")["field_bias"] == (np.pi / 180) * (20 / 60)
    s = ref_spec(REF, "tma_asph", "spec_in")
    assert s["elt"][0]["asph"].shape == (5,) and s["elt"][1]["ap_rect"].shape == (4,)
    assert s["elt"][2]["ap"].shape == (3,) and s["elt"][0]["pole"] is None and s["elt"][1]["freeform"] is None
    s = ref_spec(REF, "tma_pole", "spec_in")
    ff = s["elt"][1]["freeform"]
    assert isinstance(ff, dict) and ff["modes"].shape == (8,) and ff["coef"].shape == (8,)
    assert isinstance(ff["type"], str)
    assert s["elt"][1]["nrm"].shape == (3,) and s["elt"][1]["pole"].shape == (3,)
    s = ref_spec(REF, "mersenne")
    assert s["afocal"]["aligned"] is False and s["afocal"]["name"] == "ColdStop"
    assert type(s["afocal"]["dist"]) is float and s["afocal"]["dist"] != s["afocal"]["dist"]     # NaN: no distance given
    assert ref_spec(REF, "sz_tma")["base_sphere"] is True
    assert ref_spec(REF, "sz_tma")["derived"]["folded"] is True
    assert ref_spec(REF, "sz_tma")["derived"]["Vpt"].shape == (4, 3)
    assert np.isnan(ref_spec(REF, "tma")["mirrors"][2]["t"])


def test_reader_freeform_fields_listed():
    """The fields of an element's freeform struct in the stored specs (listed in the report)."""
    ff = ref_spec(REF, "tma_pole", "spec_in")["elt"][1]["freeform"]
    assert sorted(ff) == ["coef", "lmon", "modes", "type"]


def test_reader_refuses_unknown_key():
    sp = copy.deepcopy(REF.tma)
    sp.spec.surprise = np.array(1.0)
    sp.spec._fieldnames.append("surprise")
    with pytest.raises(DesignError) as ei:
        specio.spec_from_matlab(sp.spec)
    assert ei.value.identifier == "pydesign:telescope:spec:unknownKey"
    assert "surprise" in str(ei.value)


# ---- 2. two-mirror families: the whole spec --------------------------------------------------------------------
@pytest.mark.parametrize("name", TWO_MIRROR)
def test_two_mirror_spec_equals_matlab(name):
    ref = ref_spec(REF, name)
    py = CASES[name]().spec
    d = Diff(py, ref, ignore=("rx_path",))
    assert d.out == []
    assert set(py) | {"rx_path"} == set(ref)
    assert len(py["elt"]) == 3 and "derived" in py


# ---- 3. N-mirror cases: the description -------------------------------------------------------------------------
# What the layout writes into obj.spec (read in TEL 4211 to 4467, 4490 to 4531 and 4654 to 4696): `elt`
# (4368, 4461, 4531) and `derived` (4369, 4376 to 4379, 4462).  Nothing else: resolve_nmirror_ and apply_folds_
# assign no other field of obj.spec.  build() adds `rx_path` (703).  So the unresolved Python spec must equal
# MATLAB's resolved one in every other key.
LAYOUT_KEYS = ("elt", "derived", "rx_path")


@pytest.mark.parametrize("name", NMIRROR)
def test_nmirror_description_equals_matlab(name):
    ref = ref_spec(REF, name)
    py = CASES[name]().spec
    if name in RESOLVED_BY_CALLS:                          # slice S7: their calls resolve the layout: the whole spec
        assert Diff(py, ref, ignore=("rx_path",)).out == []
        return
    assert py["elt"] == []
    ref_cmp = {k: v for k, v in ref.items() if k not in LAYOUT_KEYS}
    py_cmp = {k: v for k, v in py.items() if k not in LAYOUT_KEYS}
    d = Diff(py_cmp, ref_cmp)
    assert d.out == []
    assert set(py) == set(ref) - {"derived", "rx_path"}      # an unresolved N-mirror spec holds no `derived`


# ---- 4. through a changed spec ---------------------------------------------------------------------------------
@pytest.mark.parametrize("name", SPEC_IN)
def test_from_spec_of_changed_spec_equals_matlab(name):
    sp_in = ref_spec(REF, name, "spec_in")
    got = Telescope.from_spec_(sp_in).spec
    d = Diff(got, ref_spec(REF, name), ignore=("rx_path",))
    assert d.out == []


# Keys TEL's from_spec_ (4654 to 4696) does not carry, by branch, from the MATLAB lines:
#  two-mirror (4686 to 4690, 4692 to 4695): everything is rebuilt from family, in.D, in.system_fnum,
#     in.primary_fnum, in.BFD, model_size, wavelength, then field_points, field_bias, aperture_decenter and
#     bandwidth are copied.  NOT carried: `sampling` (the constructor's default 41: the call passes no
#     grid_npts), `holes`, `declare_apertures`, `rx_path`, and anything the optimizer or the pupil set.
#  N-mirror (4656 to 4684): carried: mirrors, fp_name, fp_ap_r, afocal, folds, holes, base_sphere,
#     offaxis_section, elt (and derived with it) when elt is not empty, sampling (4655, 4660), then the four of
#     4692 to 4695.  NOT carried: `declare_apertures`, `rx_path`, the optimizer's state and the pupil.
@pytest.mark.parametrize("name", [n for n in NAMES if n not in SPEC_IN])
def test_from_spec_returns_the_spec_but_the_uncarried_keys(name):
    ref = ref_spec(REF, name)
    got = Telescope.from_spec_(ref).spec
    expect = copy.deepcopy(ref)
    expect.pop("rx_path")
    if "is_nmirror" in ref:
        expect.pop("declare_apertures", None)
    else:
        expect.pop("holes", None)
        expect["sampling"] = 41
    assert Diff(got, expect).out == []


def test_from_spec_does_not_restore_declare_apertures_holes_sampling_A8():
    """FIXLIST A8: load_spec does not restore everything a saved spec holds.  When A8 is repaired this one test
    changes (N-mirror: declare_apertures; two-mirror: also holes and the ray grid `sampling`)."""
    t = Telescope.from_spec_(ref_spec(REF, "tma_declare"))
    assert "declare_apertures" not in t.spec
    t = Telescope.from_spec_(ref_spec(REF, "cass_hole"))
    s = t.spec
    assert "holes" not in s
    assert ref_spec(REF, "cass_hole")["sampling"] == 21 and s["sampling"] == 41
