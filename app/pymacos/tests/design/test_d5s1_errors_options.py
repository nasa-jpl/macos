"""Step D5, slice S1: errors (by identifier), options and the setters of the Telescope description."""
import copy
import math
import os

import numpy as np
import pytest

from d5_cases import CASES, PARTIAL, make2_, tma_
from pymacos.design.errors import DesignError
from pymacos.design.telescope import Telescope
from pymacos.design.telescope.core import ALIASES, FAMILIES

CASS = dict(family="Cassegrain", aperture_diameter_m=1.0, system_fnum=8, primary_fnum=2, BFD_m=0.25)
TMA = dict(family="TMA", aperture_diameter_m=1.0)


def ident(fn, *a, **k):
    with pytest.raises(DesignError) as ei:
        fn(*a, **k)
    return ei.value.identifier


def kw(base, **over):
    d = dict(base)
    d.update(over)
    return d


# ---- constructor ------------------------------------------------------------------------------------------------
def test_family_required_and_unknown():
    assert ident(Telescope, aperture_diameter_m=1.0) == "macos:design:Telescope:family"
    assert ident(Telescope, **kw(CASS, family="")) == "macos:design:Telescope:family"
    assert ident(Telescope, **kw(CASS, family="Newtonian")) == "macos:design:Telescope:family"


def test_unknown_keyword_is_a_python_type_error():
    with pytest.raises(TypeError):
        Telescope(**kw(CASS, colour="red"))


MIXED = {"cass": "CaSs", "classicalcassegrain": "Classical-Cassegrain", "rc": "R C", "ritchey": "RITCHEY",
         "ritcheychretien": "Ritchey_Chretien", "greg": "Greg", "classicalgregorian": "classical gregorian",
         "dk": "D-K", "dallkirkham": "Dall Kirkham", "tma": "T_M-A", "threemirror": "Three Mirror",
         "korsch": "KORSCH", "threemirroranastigmat": "three-mirror_anastigmat"}


@pytest.mark.parametrize("alias", sorted(ALIASES))
def test_every_alias(alias):
    t = Telescope(**kw(CASS, family=MIXED[alias]) if ALIASES[alias] != "tma" else kw(TMA, family=MIXED[alias]))
    assert t.spec["family"] == ALIASES[alias]
    assert t.spec["family"] != alias or alias == "tma"


@pytest.mark.parametrize("fam", FAMILIES)
def test_every_family_name(fam):
    spaced = fam.replace("_", " ").upper()
    for name in (fam, spaced, fam.replace("_", "-").title(), fam.replace("_", "")):
        t = Telescope(**kw(TMA if fam == "tma" else CASS, family=name))
        assert t.spec["family"] == fam


def test_aperture_both_neither_negative():
    c = dict(CASS)
    del c["aperture_diameter_m"]
    assert ident(Telescope, **c) == "macos:design:Telescope:missing"
    assert ident(Telescope, **kw(c, aperture_diameter_m=1.0, aperture_diameter_mm=1000.0)) \
        == "macos:design:Telescope:dupUnit"
    assert ident(Telescope, **kw(CASS, aperture_diameter_m=-1.0)) == "macos:design:Telescope:sign"
    assert ident(Telescope, **kw(CASS, aperture_diameter_m=0.0)) == "macos:design:Telescope:sign"
    t = Telescope(**kw(c, aperture_diameter_mm=1000.0))
    assert t.spec["in"]["D"] == 1000.0 * 1e-3 == 1.0
    t = Telescope(**kw(c, aperture_diameter_mm=300.0))
    assert t.spec["in"]["D"] == 300.0 * 1e-3


def test_optical_axis():
    assert ident(Telescope, **kw(CASS, optical_axis=(0, 1, 0))) == "macos:design:Telescope:axis"
    assert ident(Telescope, **kw(CASS, optical_axis=(0, 0))) == "MATLAB:validation:IncompatibleSize"
    assert ident(Telescope, **kw(CASS, optical_axis=(0, 0, 1, 0))) == "MATLAB:validation:IncompatibleSize"
    Telescope(**kw(CASS, optical_axis=[0, 0, 1]))
    with pytest.raises(DesignError) as ei:
        Telescope(**kw(CASS, optical_axis=(0, 0.5, 1)))
    assert "[0 0.5 1]" in str(ei.value)


def test_validators():
    assert ident(Telescope, **kw(CASS, model_size=0)) == "MATLAB:validators:mustBePositive"
    assert ident(Telescope, **kw(CASS, model_size=2.5)) == "MATLAB:validators:mustBeInteger"
    assert ident(Telescope, **kw(CASS, grid_npts=-3)) == "MATLAB:validators:mustBePositive"
    assert ident(Telescope, **kw(CASS, grid_npts=4.5)) == "MATLAB:validators:mustBeInteger"
    assert ident(Telescope, **kw(CASS, wavelength_m=-1e-6)) == "MATLAB:validators:mustBePositive"
    assert ident(Telescope, **kw(CASS, wavelength_m=0.0)) == "MATLAB:validators:mustBePositive"
    t = Telescope(**kw(CASS, model_size=128.0, grid_npts=21.0, wavelength_m=1e-6))
    s = t.spec
    assert type(s["model_size"]) is int and s["model_size"] == 128 and s["sampling"] == 21
    assert s["wavelength"] == 1e-6


def test_two_mirror_needs_fnums_and_bfd():
    c = dict(CASS)
    del c["system_fnum"]
    assert ident(Telescope, **c) == "macos:design:Telescope:fnum"
    c = dict(CASS)
    del c["primary_fnum"]
    assert ident(Telescope, **c) == "macos:design:Telescope:fnum"
    assert ident(Telescope, **kw(CASS, system_fnum=-8)) == "macos:design:Telescope:fnumSign"
    assert ident(Telescope, **kw(CASS, primary_fnum=0)) == "macos:design:Telescope:fnumSign"
    c = dict(CASS)
    del c["BFD_m"]
    assert ident(Telescope, **c) == "macos:design:Telescope:missing"        # BFD is looked at first (TEL 108)
    assert ident(Telescope, **kw(c, BFD_m=0.25, BFD_mm=250)) == "macos:design:Telescope:dupUnit"
    assert ident(Telescope, **kw(CASS, BFD_m=-0.25)) == "macos:design:Telescope:sign"
    t = Telescope(**kw(c, BFD_mm=250))
    assert t.spec["in"]["BFD"] == 250 * 1e-3


def test_gregorian_needs_m_over_one_and_beta_over_zero():
    # m = system_fnum / primary_fnum
    g = dict(family="Gregorian", aperture_diameter_m=1.0, BFD_m=0.25)
    assert ident(Telescope, system_fnum=2, primary_fnum=3, **g) == "macos:design:Telescope:greg"
    assert ident(Telescope, system_fnum=3, primary_fnum=3, **g) == "macos:design:Telescope:greg"    # m == 1
    t = Telescope(system_fnum=8, primary_fnum=2, **g)
    assert t.spec["derived"]["R2"] < 0 and t.spec["elt"][1]["psi"][2] == 1.0
    # beta <= 0 cannot come through the constructor (BFD must be positive, TEL 4152); resolve_ itself refuses it
    t._spec["in"]["BFD"] = -0.25
    assert ident(t.resolve_) == "macos:design:Telescope:greg"
    t._spec["in"]["BFD"] = 0.0
    assert ident(t.resolve_) == "macos:design:Telescope:greg"


def test_two_mirror_elements_by_hand():
    t = Telescope(**kw(CASS, family="Cassegrain"))
    d = t.spec["derived"]
    e = t.spec["elt"]
    assert [x["name"] for x in e] == ["M1", "M2", "FP"]
    assert d["f"] == 8.0 and d["f1"] == 2.0 and d["m"] == 4.0 and d["R1"] == 4.0
    assert d["sep"] == pytest.approx(1.55, rel=1e-14) and d["R2"] == pytest.approx(1.2, rel=1e-14)
    assert d["K2"] == pytest.approx(-(5 / 3) ** 2, rel=1e-14) and d["K1"] == -1.0
    assert e[0]["Kr"] == -4.0 and e[1]["Kr"] == pytest.approx(-1.2, rel=1e-14)
    assert e[1]["ap_r"] == pytest.approx(0.3, rel=1e-14) and e[2]["ap_r"] == pytest.approx(0.2, rel=1e-14)
    assert e[0]["ap_r"] == 0.5 and e[2]["Kr"] == -1e22 and e[2]["zElt"] == 1e20
    assert e[0]["zElt"] == d["sep"] and e[1]["zElt"] == d["sep"] + d["bfd"]
    assert e[1]["Vpt"][2] == -d["sep"] and e[2]["Vpt"][2] == d["bfd"]
    t = Telescope(**kw(CASS, family="RC"))
    d = t.spec["derived"]
    K1 = -1 - 2 * (1 + d["beta"]) / (d["m"] ** 2 * (d["m"] - d["beta"]))
    assert d["K1"] == pytest.approx(K1, rel=1e-14)
    t = Telescope(**kw(CASS, family="DK"))
    assert t.spec["derived"]["K2"] == 0.0 and t.spec["derived"]["K1"] != -1.0


# ---- the N-mirror methods on a two-mirror family -----------------------------------------------------------------
def test_n_mirror_methods_refused_on_two_mirror():
    t = Telescope(**CASS)
    assert ident(t.add_mirror, "M1", radius_m=8.0, spacing_after_m=3.0) == "macos:design:Telescope:add_mirror:family"
    assert ident(t.add_focal_plane, "FP") == "macos:design:Telescope:add_focal_plane:family"
    assert ident(t.add_exit_reference, "X", dist_m=1.0) == "macos:design:Telescope:add_exit_reference:family"
    assert ident(t.add_fold, "FM", after="M2", dist_m=1.0) == "macos:design:Telescope:add_fold:family"
    assert t.spec["family"] == "cassegrain" and len(t.spec["elt"]) == 3


# ---- add_mirror ---------------------------------------------------------------------------------------------------
def test_add_mirror_radius_and_spacing():
    t = Telescope(**TMA)
    assert ident(t.add_mirror, "M1", radius_m=0.0, spacing_after_m=3.0) == "macos:design:Telescope:sign"
    assert ident(t.add_mirror, "M1", spacing_after_m=3.0) == "macos:design:Telescope:missing"
    assert ident(t.add_mirror, "M1", radius_m=8.0, radius_mm=8000.0, spacing_after_m=3.0) \
        == "macos:design:Telescope:dupUnit"
    t.add_mirror("M1", radius_m=-8.0, spacing_after_m=3.0)            # negative radius accepted (relay)
    assert t.spec["mirrors"][0]["R"] == -8.0
    assert ident(t.add_mirror, "M2", radius_m=2.0, spacing_after_m=-1.0) == "macos:design:Telescope:sign"
    assert ident(t.add_mirror, "M2", radius_m=2.0) == "macos:design:Telescope:missing"
    assert len(t.spec["mirrors"]) == 1                                 # a refused call adds nothing
    t.add_mirror("M2", radius_mm=2000.0, spacing_after_mm=4500.0)
    assert t.spec["mirrors"][1]["R"] == 2000.0 * 1e-3 and t.spec["mirrors"][1]["t"] == 4500.0 * 1e-3
    t.add_mirror("M3", radius_m=4.0, spacing_after=" Derive ")
    m3 = t.spec["mirrors"][2]
    assert m3["derive"] is True and math.isnan(m3["t"]) and m3["R"] == 4.0
    assert t.spec["mirrors"][0]["derive"] is False and t.spec["mirrors"][0]["convex"] is False
    t.add_mirror("M4", radius_m=1.0, spacing_after_m=1.0, tilt_deg=3.0, convex=True, conic=-0.5)
    m4 = t.spec["mirrors"][3]
    assert m4["tilt_deg"] == 3.0 and m4["convex"] is True and m4["conic"] == -0.5 and m4["name"] == "M4"


# ---- add_focal_plane, add_exit_reference ---------------------------------------------------------------------------
def test_focal_plane_and_exit_reference():
    t = Telescope(**TMA)
    assert t.spec["fp_name"] == "FP" and "fp_ap_r" not in t.spec
    t.add_focal_plane("DET", ap_r=0.11)
    s = t.spec
    assert s["fp_name"] == "DET" and s["fp_ap_r"] == 0.11
    t.add_exit_reference("ColdStop", dist_mm=1500.0, ap_r=0.2)
    a = t.spec["afocal"]
    assert a == {"name": "ColdStop", "dist": 1500.0 * 1e-3, "ap_r": 0.2, "aligned": False}
    assert t.is_afocal_()
    t.add_exit_reference()
    a = t.spec["afocal"]
    assert a["name"] == "ExitRef" and math.isnan(a["dist"]) and math.isnan(a["ap_r"])
    assert ident(t.add_exit_reference, "X", dist_m=-1.0) == "macos:design:Telescope:sign"
    assert ident(t.add_exit_reference, "X", dist_m=1.0, dist_mm=1000.0) == "macos:design:Telescope:dupUnit"
    t2 = Telescope(**TMA)
    assert not t2.is_afocal_() and t2.is_nmirror_()
    assert not Telescope(**CASS).is_nmirror_()


# ---- add_fold -------------------------------------------------------------------------------------------------------
def test_add_fold():
    t = Telescope(**TMA)
    assert ident(t.add_fold, "FM", dist_m=1.0) == "macos:design:Telescope:add_fold:args"
    assert ident(t.add_fold, "FM", after="M2") == "macos:design:Telescope:add_fold:args"
    assert ident(t.add_fold, "FM", after="M2", dist_m=0.0) == "macos:design:Telescope:add_fold:dist"
    assert ident(t.add_fold, "FM", after="M2", dist_m=-2.0) == "macos:design:Telescope:add_fold:dist"
    assert ident(t.add_fold, "FM", after="M2", dist_m=1.0, to=(0, 0, 0)) == "macos:design:Telescope:add_fold:to"
    assert ident(t.add_fold, "FM", after="M2", dist_m=1.0, to=(1e-17, 0, 0)) == "macos:design:Telescope:add_fold:to"
    assert ident(t.add_fold, "FM", after="M2", dist_m=1.0, to=(0, 1)) == "MATLAB:validation:IncompatibleSize"
    assert "folds" not in t.spec
    t.add_fold("FM", after="M2", dist_m=0.5, to=(0, 3, 4), ap_r=0.07)
    f = t.spec["folds"]
    assert len(f) == 1 and f[0]["name"] == "FM" and f[0]["after"] == "M2" and f[0]["dist"] == 0.5
    assert f[0]["to"].shape == (3,) and np.allclose(f[0]["to"], [0, 0.6, 0.8], rtol=1e-15, atol=0)
    assert f[0]["ap_r"] == 0.07
    t.add_fold("FM2", after="FM", dist_m=0.2)
    f = t.spec["folds"]
    assert [x["name"] for x in f] == ["FM", "FM2"] and list(f[1]["to"]) == [0.0, 1.0, 0.0]
    assert math.isnan(f[1]["ap_r"])


# ---- set_hole and the setters --------------------------------------------------------------------------------------
def test_set_hole():
    t = Telescope(**CASS)
    assert "holes" not in t.spec
    t.set_hole("M1", 0.15)
    t.set_hole("M2", 0.05)
    t.set_hole("M1", 0.2)
    h = t.spec["holes"]
    assert h == [{"name": "M1", "r": 0.2}, {"name": "M2", "r": 0.05}]
    assert ident(t.set_hole, "M1", -0.1) == "MATLAB:validators:mustBeNonnegative"
    t.set_hole("M2", 0.0)                                              # 0 removes the hole in check_clipping
    assert t.spec["holes"][1]["r"] == 0.0 and len(t.spec["holes"]) == 2
    assert len(t.spec["elt"]) == 3                                     # set_hole does not invalidate the layout


def test_set_bandwidth_field_points_bias_decenter():
    t = Telescope(**CASS)
    t.set_bandwidth([700e-9, 500e-9, 900e-9])
    s = t.spec
    assert s["wavelength"] == 700e-9 and s["bandwidth"].shape == (3,) and s["bandwidth"][2] == 900e-9
    assert ident(t.set_bandwidth, [500e-9, -1e-9]) == "MATLAB:validators:mustBePositive"
    t.set_field_points([[0, 0], [1e-4, -2e-4]])
    assert t.spec["field_points"].shape == (2, 2) and t.spec["field_points"][1, 1] == -2e-4
    t.set_field_points([1e-4, 2e-4])
    assert t.spec["field_points"].shape == (1, 2)
    assert ident(t.set_field_points, [[0, 0, 0]]) == "MATLAB:validation:IncompatibleSize"
    assert ident(t.set_field_points, [1, 2, 3]) == "MATLAB:validation:IncompatibleSize"
    t.set_field_bias(60)
    assert t.spec["field_bias"] == math.pi / 180                      # MATLAB's deg2rad(1), exactly
    t.set_field_bias(20)
    assert t.spec["field_bias"] == (math.pi / 180) * (20 / 60)
    t.set_field_bias(0)
    assert t.spec["field_bias"] == 0.0
    t.set_aperture_decenter(0.03)
    assert t.spec["aperture_decenter"] == 0.03
    t.declare_apertures(["M1", "M2"])
    assert t.spec["declare_apertures"] == ["M1", "M2"]
    t.declare_apertures([])
    assert t.spec["declare_apertures"] == []


def test_which_setters_invalidate_the_layout():
    """TEL: add_mirror (180), set_base_sphere (193), add_focal_plane (214), add_exit_reference (269) and add_fold
    (337) set spec.elt = [].  set_hole, set_field_points, set_bandwidth, set_field_bias, set_aperture_decenter and
    declare_apertures do not touch it."""
    calls_invalidating = [
        lambda t: t.add_mirror("MX", radius_m=3.0, spacing_after_m=1.0),
        lambda t: t.set_base_sphere(True),
        lambda t: t.set_base_sphere(False),
        lambda t: t.add_focal_plane("FP2"),
        lambda t: t.add_exit_reference("X", dist_m=1.0),
        lambda t: t.add_fold("FM", after="M2", dist_m=1.0),
    ]
    calls_keeping = [
        lambda t: t.set_hole("M1", 0.1),
        lambda t: t.set_field_points([[0, 0]]),
        lambda t: t.set_bandwidth([600e-9]),
        lambda t: t.set_field_bias(5),
        lambda t: t.set_aperture_decenter(0.1),
        lambda t: t.declare_apertures(["M1"]),
    ]
    for call in calls_invalidating:
        t = Telescope(**TMA)
        t._spec["elt"] = ["resolved"]
        call(t)
        assert t.spec["elt"] == []
    for call in calls_keeping:
        t = Telescope(**TMA)
        t._spec["elt"] = ["resolved"]
        call(t)
        assert t.spec["elt"] == ["resolved"]


def test_set_base_sphere_value():
    t = Telescope(**TMA)
    t.set_base_sphere()
    assert t.spec["base_sphere"] is True
    t.set_base_sphere(False)
    assert t.spec["base_sphere"] is False


def test_spec_is_a_copy():
    t = make2_("Cassegrain", 1.0, 8.0, 4.0, 0.125)
    s = t.spec
    s["family"] = "changed"
    s["elt"][0]["Vpt"][2] = 99.0
    s["derived"]["K1"] = 5.0
    s2 = t.spec
    assert s2["family"] == "cassegrain" and s2["elt"][0]["Vpt"][2] == 0.0 and s2["derived"]["K1"] == -1.0
    with pytest.raises(AttributeError):
        t.spec = {}
    t = tma_()
    t.spec["mirrors"].append({"name": "Z"})
    assert len(t.spec["mirrors"]) == 3


def test_new_elt_and_empty_mirror_list():
    t = Telescope(**TMA)
    e = t.new_elt_("R", "Return", [0, 0, 1], [0, 0, -1], -2.0, 0.1, "x", 3.0)
    assert list(e) == ["name", "kind", "Vpt", "psi", "Kr", "Kc", "ap_r", "provenance", "zElt", "pole", "nrm", "ap",
                       "ap_rect", "asph", "freeform"]
    assert e["Kc"] == 0.0 and e["pole"] is None and e["Vpt"].shape == (3,)
    assert t.empty_mirror_list_() == []


def test_every_stored_case_has_its_calls():
    """Every case of ref/d5/d5_emit.mat has a function in CASES; slice S7 finished tma_freeform and tma_pole, so
    the one partial case left is tma_asph."""
    import scipy.io
    ref = scipy.io.loadmat(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref", "d5",
                                        "d5_emit.mat"), squeeze_me=True, struct_as_record=False)["REF"]
    assert set(ref._fieldnames) <= set(CASES)
    assert set(PARTIAL) == {"tma_asph"}


def test_declare_apertures_refuses_a_bare_string():
    """A bare string would be split into its letters; MATLAB's `(1,:) cell` refuses a char."""
    t = Telescope(**TMA)
    with pytest.raises(DesignError) as ei:
        t.declare_apertures("M1")
    assert ei.value.identifier == "MATLAB:validation:UnableToConvert"
    assert "declare_apertures" not in t.spec


def test_three_vectors_of_any_orientation():
    """MATLAB's `(1,3) double` takes a 1 x 3 and a 3 x 1."""
    t = Telescope(**TMA)
    t.add_mirror("M1", radius_m=8.0, spacing_after_m=3.0)
    for to in ([0, 2, 0], np.array([[0.0, 2.0, 0.0]]), np.array([[0.0], [2.0], [0.0]])):
        t.add_fold("F", after="M1", dist_m=1.0, to=to)
        assert t.spec["folds"][-1]["to"].shape == (3,) and t.spec["folds"][-1]["to"].tolist() == [0.0, 1.0, 0.0]
    with pytest.raises(DesignError) as ei:
        t.add_fold("F", after="M1", dist_m=1.0, to=[0, 1])
    assert ei.value.identifier == "MATLAB:validation:IncompatibleSize"
    with pytest.raises(DesignError) as ei:
        t.add_fold("F", after="M1", dist_m=1.0, to=np.ones((3, 3)))
    assert ei.value.identifier == "MATLAB:validation:IncompatibleSize"
