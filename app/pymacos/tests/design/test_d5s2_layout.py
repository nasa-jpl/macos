"""Step D5, slice 2: the N-mirror layout (resolve_nmirror_, its fold form, apply_folds_, paraxial_afocal_) and the
N-mirror `describe`, against MATLAB's stored specs (ref/d5/d5_emit.mat, d5_layout.mat), closed forms, MATLAB's own
tests of the class that need no engine, and the errors."""
import copy
import json
import math
import os

import numpy as np
import pytest

from d5_cases import (ALL_CASES, CASES, LAYOUT_CASES, PARTIAL, TWO_MIRROR, Diff, load_ref, load_ref_layout, make2_,
                      ref_spec, REFDIR, resolve, tma_)
from pymacos.design.errors import DesignError
from pymacos.design.seeds import seidel_seed
from pymacos.design.telescope import Telescope, specio

REF1 = load_ref()
REF2 = load_ref_layout()
TOL = 0.0                                     # every stored number is reproduced bit for bit (the lead's ruling
                                              # of 2026-12-26, from a measurement: see pymacos/design/telescope/mlinalg.py)
NOT_BY_CALLS = tuple(PARTIAL)                 # cases whose last calls belong to a later slice
LAYOUT_NAMES = [n for n in ALL_CASES if n not in TWO_MIRROR and n not in NOT_BY_CALLS]
PFX = "macos:design:Telescope:"
SEEN = {"max_rel": 0.0, "zeros": 0}


def _ref(name, field="spec"):
    return ref_spec(REF2 if name in LAYOUT_CASES else REF1, name, field)


def _raw(name):
    R = REF2 if name in LAYOUT_CASES else REF1
    return getattr(R, name)


def _err(fn):
    with pytest.raises(DesignError) as ei:
        fn()
    return ei.value.identifier


# ---- 1. the whole spec -------------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", LAYOUT_NAMES)
def test_resolved_spec_equals_matlab(name):
    t = resolve(ALL_CASES[name]())
    d = Diff(t.spec, _ref(name), tol=TOL, ignore=("rx_path",))
    assert d.out == []
    SEEN["max_rel"] = max(SEEN["max_rel"], Diff.max_rel)


def test_resolved_spec_equals_matlab_freeform_case():
    """tma_freeform: made up to add_focal_plane, resolved, and (slice S7) element 2's `freeform` set by
    set_freeform: the whole spec, the freeform included (it was set aside on MATLAB's side before S7)."""
    ref = _ref("tma_freeform")
    assert ref["elt"][1]["freeform"] is not None
    d = Diff(resolve(CASES["tma_freeform"]()).spec, ref, tol=TOL, ignore=("rx_path",))
    assert d.out == []


# ---- 2. the sign of a zero ---------------------------------------------------------------------------------------
def _zero_slots(sp):
    for i, e in enumerate(sp["elt"]):
        for key in ("Vpt", "psi"):
            yield "elt[%d].%s" % (i, key), e[key]
    for key in ("Vpt", "psi"):
        if key in sp["derived"]:
            yield "derived." + key, sp["derived"][key]


@pytest.mark.parametrize("name", LAYOUT_NAMES)
def test_sign_of_zero_equals_matlab(name):
    ref = _ref(name)
    got = resolve(ALL_CASES[name]()).spec
    n = 0
    bad = []
    for (path, a), (_, b) in zip(_zero_slots(got), _zero_slots(ref)):
        assert a.shape == b.shape
        for idx in np.ndindex(*b.shape):
            if b[idx] == 0:
                n += 1
                if bool(np.signbit(a[idx])) != bool(np.signbit(b[idx])):
                    bad.append("%s%s: Python signbit %s, MATLAB %s" % (path, list(idx), np.signbit(a[idx]),
                                                                      np.signbit(b[idx])))
    SEEN["zeros"] += n
    assert bad == []


def test_sign_of_zero_test_can_fail():
    """The comparison sees a flipped sign bit (and the stored specs do hold negative zeros)."""
    ref = _ref("tma_tilted")
    neg = [(p, i) for p, a in _zero_slots(ref) for i in np.ndindex(*a.shape) if a[i] == 0 and np.signbit(a[i])]
    assert len(neg) > 0
    got = resolve(CASES["tma"]()).spec
    assert not np.signbit(got["elt"][0]["Vpt"][0])
    assert np.signbit(-got["elt"][0]["Vpt"][0])


# ---- 3. describe -------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", [n for n in ALL_CASES if n not in ("tma_asph", "tma_pole")])
def test_describe_text_equals_matlab(name, capsys):
    ALL_CASES[name]().describe()
    assert capsys.readouterr().out == _raw(name).describe


@pytest.mark.parametrize("name", ["tma_asph", "tma_pole"])
def test_describe_text_equals_matlab_through_a_changed_spec(name, capsys):
    t = Telescope.from_spec_(_ref(name, "spec_in"))
    t.describe()
    assert capsys.readouterr().out == _raw(name).describe


# ---- 4. repeatable, triggered only when needed -------------------------------------------------------------------
def test_resolve_twice_changes_nothing():
    for name in ("tma_fold", "sz_fold", "mersenne"):
        t = resolve(ALL_CASES[name]())
        a = t.spec
        resolve(t)
        assert Diff(t.spec, a, tol=0).out == []
        t.resolve_nmirror_()                                  # a second resolve itself, from the resolved state
        assert Diff(t.spec, a, tol=0).out == []


def test_each_change_empties_the_layout_and_the_next_resolve_follows_it():
    def check(t, name):
        assert t.spec["elt"] == []
        assert Diff(resolve(t).spec, _ref(name), tol=TOL, ignore=("rx_path",)).out == []

    t = resolve(tma_())
    assert len(t.spec["elt"]) == 4 and t.spec["elt"][3]["name"] == "FP"
    t.add_focal_plane("Det", ap_r=0.11)                        # the description of tma_fp_apr
    check(t, "tma_fp_apr")

    t = resolve(CASES["tma_fp"]())                             # resolved, so each call below is the one that empties
    assert len(t.spec["elt"]) == 4
    t.set_base_sphere(True)                                    # tma_base_sphere
    check(t, "tma_base_sphere")

    t = resolve(CASES["tma_fp"]())
    assert len(t.spec["elt"]) == 4
    t.add_fold("FM", after="M2", dist_m=2.0)                   # tma_fold
    check(t, "tma_fold")

    t = resolve(CASES["mersenne"]())
    assert len(t.spec["elt"]) == 3
    t.add_mirror("M3", radius_m=3.0, spacing_after_m=0.5, convex=True)   # afocal3_convex
    assert t.spec["elt"] == []                                 # add_mirror itself empties it
    t.add_exit_reference("XP")
    check(t, "afocal3_convex")

    t = resolve(CASES["mersenne"]())
    assert t.spec["derived"]["iface_dist"] == 1.0
    t.add_exit_reference("ColdStop", dist_mm=700, ap_r=0.12)   # mersenne_dist
    check(t, "mersenne_dist")


# ---- 5. closed forms ---------------------------------------------------------------------------------------------
def _vecs(sp, skip_folds=False):
    return [(e["name"], e["provenance"], e["Vpt"], e["psi"]) for e in sp["elt"]]


@pytest.mark.parametrize("folded,unfolded", [("tma_fold", "tma_fp"), ("tma_two_folds", "tma_fp"),
                                             ("sz_fold", "sz_tma")])
def test_a_fold_is_an_isometry(folded, unfolded):
    f = resolve(ALL_CASES[folded]()).spec["elt"]
    u = resolve(ALL_CASES[unfolded]()).spec["elt"]
    keep = [i for i, e in enumerate(f) if e["provenance"] != "derived(fold)"]
    assert [f[i]["name"] for i in keep] == [e["name"] for e in u]
    # distance between consecutive vertices of the unfolded train == the path through the folds
    for a in range(len(u) - 1):
        path = sum(np.linalg.norm(f[j + 1]["Vpt"] - f[j]["Vpt"]) for j in range(keep[a], keep[a + 1]))
        assert abs(path - np.linalg.norm(u[a + 1]["Vpt"] - u[a]["Vpt"])) < 1e-12
    # the fold's own segments: the station sits `dist` after the element
    for i, e in enumerate(f):
        if e["provenance"] == "derived(fold)":
            assert abs(np.linalg.norm(e["Vpt"] - f[i - 1]["Vpt"]) - f[i - 1]["zElt"]) < 1e-12
    # the angle of each element's normal with the incoming beam direction is the unfolded one
    for a, i in enumerate(keep):
        din_f = np.array([0.0, 0.0, 1.0]) if i == 0 else f[i]["Vpt"] - f[i - 1]["Vpt"]
        din_u = np.array([0.0, 0.0, 1.0]) if a == 0 else u[a]["Vpt"] - u[a - 1]["Vpt"]
        # atan2 of the cross and the dot product: the arc cosine loses half the digits for a normal along the
        # beam (an angle of pi), where one unit in the last place of the cosine is 1.5e-8 rad
        ang_f = math.atan2(np.linalg.norm(np.cross(din_f, f[i]["psi"])), np.dot(din_f, f[i]["psi"]))
        ang_u = math.atan2(np.linalg.norm(np.cross(din_u, u[a]["psi"])), np.dot(din_u, u[a]["psi"]))
        assert abs(ang_f - ang_u) < 1e-12


@pytest.mark.parametrize("name", ["sz_tma", "tma_tilted"])
def test_tilted_train_turns_the_chief_ray_by_twice_the_tilt(name):
    t = resolve(ALL_CASES[name]())
    sp = t.spec
    V = sp["derived"]["Vpt"]
    tilt = np.array([(math.pi / 180) * m["tilt_deg"] for m in sp["mirrors"]])
    N = len(tilt)
    assert V.shape == (N + 1, 3) and sp["derived"]["psi"].shape == (N, 3)
    for k in range(N):
        d_in = np.array([0.0, 0.0, 1.0]) if k == 0 else V[k] - V[k - 1]     # beam direction into mirror k
        d_out = V[k + 1] - V[k]
        c = np.dot(d_in, d_out) / (np.linalg.norm(d_in) * np.linalg.norm(d_out))
        # the angle between the two travel directions is pi - 2|tilt| (the reflection turns the ray by
        # pi - 2|tilt|; the two rays at the vertex are 2|tilt| apart)
        assert abs(math.acos(c) - (math.pi - 2 * abs(tilt[k]))) < 1e-12


def test_mersenne_afocal_first_order():
    d = resolve(CASES["mersenne"]()).spec["derived"]
    assert abs(d["mag"] - 4.0 / 0.8) < 1e-12 * 5 and abs(d["mag"] - 5.0) < 1e-12
    assert abs(d["u_out"]) < 1e-15
    assert abs(d["exit_dia"] - 1.0 / 5.0) < 1e-12 * 0.2
    assert d["EFL"] == float("inf") and d["iface_dist"] == 1.0


def test_tma_fixture_file_is_the_older_seeds():
    """ref/d5/fixtures/tma_fixture.json (the public repository's three-mirror fixture) holds the numbers of the
    OLDER seed, `seidel_seed_nflip`: that function reproduces the file to its own rounding.  The class uses the
    current seed, which for the same radii and spacings gives a virtual focus (the derived last spacing is
    negative) and lays it out without a warning: FIXLIST.md items A14 and A22.  This test states both facts; a
    repair of the fixture or of the class changes it."""
    from pymacos.design.seeds import seidel_seed_nflip
    with open(os.path.join(REFDIR, "fixtures", "tma_fixture.json"), "r", encoding="utf-8") as fh:
        J = json.load(fh)
    L, C = J["layout_m"], J["conics"]
    K, tf, EFL = seidel_seed_nflip([L["R1"], L["R2"], L["R3"]], [L["t_M1_M2"], L["t_M2_M3"]], L["D"])[:3]
    for got, want in zip(K, (C["K1"], C["K2"], C["K3"])):
        assert abs(got - want) < 1e-6
    assert abs(tf - L["t_M3_image"]) < 1e-6
    assert abs(abs(EFL) - J["derived"]["EFL_m"]) < 1e-4           # the file gives four decimals
    t = Telescope(family="TMA", aperture_diameter_m=L["D"], model_size=128, grid_npts=21)
    t.add_mirror("M1", radius_m=L["R1"], spacing_after_m=L["t_M1_M2"])
    t.add_mirror("M2", radius_m=L["R2"], spacing_after_m=L["t_M2_M3"])
    t.add_mirror("M3", radius_m=L["R3"], spacing_after="derive")
    d = resolve(t).spec["derived"]
    # thin lenses of focal length R1/2 = 1.5, -R2/2 = -0.14 and R3/2 = 1.4 at spacings 1.37 and 2.62 give a
    # marginal exit angle of -1/49 per unit height: the focus is at -28/15 m and the focal length is 49 m
    assert abs(d["t_focus"] - (-28.0 / 15.0)) < 1e-12 and abs(d["EFL"] - 49.0) < 1e-10
    assert t.spec["elt"][3]["Vpt"][2] > t.spec["elt"][2]["Vpt"][2]     # the focal plane lies behind M3


# ---- 6. MATLAB's own tests (tDesignTelescope.m, tDesignAfocal.m) -------------------------------------------------
def test_tma_builder_emits_coaxial_korsch_layout():           # tDesignTelescope 529 to 537
    t = resolve(tma_())
    sp = t.spec
    assert len(sp["elt"]) == 4
    Kref = seidel_seed([8, 2, 4], [3, 4.5], 1.0)[0]
    assert np.max(np.abs(sp["derived"]["K"] - Kref)) <= 1e-12
    for k in range(3):
        assert np.array_equal(sp["elt"][k]["psi"], [0, 0, -1])
    assert abs(sp["elt"][0]["Vpt"][2] - 0.0) <= 1e-12
    assert abs(sp["elt"][1]["Vpt"][2] + 3.0) <= 1e-12
    assert abs(sp["elt"][2]["Vpt"][2] - 1.5) <= 1e-12


def test_fourth_mirror_psi_parity_layout():                    # tDesignTelescope 1049 to 1088 (psi assertions)
    t3 = resolve(tma_())
    assert [e["psi"][2] for e in t3.spec["elt"][:3]] == [-1, -1, -1]       # AbsTol 1e-15: exact here
    # MATLAB takes the radii, spacings and conics after t3.optimize(...); optimize is slice S6, so the
    # un-optimized t3's own are used (a departure: the psi rule does not depend on their values)
    d = t3.spec["derived"]
    R3 = d["R"]
    t4 = Telescope(family="TMA", aperture_diameter_m=1.0, model_size=128, wavelength_m=633e-9)
    t4.add_mirror("M1", radius_m=R3[0], spacing_after_m=d["t"][0], conic=d["K"][0])
    t4.add_mirror("M2", radius_m=R3[1], spacing_after_m=d["t"][1], convex=True, conic=d["K"][1])
    t4.add_mirror("M3", radius_m=R3[2], spacing_after_m=d["t_focus"] + 0.6, conic=d["K"][2])
    t4.add_mirror("M4", radius_m=0.8, spacing_after="derive", conic=0)
    t4.add_focal_plane("FP2")
    assert abs(resolve(t4).spec["elt"][3]["psi"][2] - 1) <= 1e-15


def test_add_fold_neutral_and_geometry_layout():               # tDesignTelescope 1111 to 1117
    t1 = tma_()
    t1.add_focal_plane("FP")
    t1.add_fold("FM", after="M2", dist_m=2.0)
    e = resolve(t1).spec["elt"]
    assert [x["name"] for x in e] == ["M1", "M2", "FM", "M3", "FP"]
    assert np.linalg.norm(e[3]["Vpt"] - np.array([0, 2.5, -1])) < 1e-12
    assert np.linalg.norm(e[3]["psi"] - np.array([0, -1, 0])) < 1e-12
    assert abs(e[1]["zElt"] - 2.0) <= 1e-15


def test_add_fold_bad_args():
    t = tma_()
    t.add_focal_plane("FP")
    t.add_fold("FM", after="M2", dist_m=99)
    assert _err(lambda: resolve(t)) == PFX + "fold:dist"
    t2 = tma_()
    t2.add_focal_plane("FP")
    t2.add_fold("FM", after="NOPE", dist_m=1)
    assert _err(lambda: resolve(t2)) == PFX + "fold:after"


def test_load_spec_roundtrip_folded(tmp_path):
    t = tma_()
    t.add_focal_plane("FP", ap_r=0.11)
    t.add_fold("FM", after="M2", dist_m=2.0)
    t.set_hole("M1", 0.2)
    resolve(t)
    p = str(tmp_path / "s.json")                                # Python's save_spec writes JSON (a .mat is refused)
    t.save_spec(p)
    t2 = Telescope.load_spec(p)
    a, b = t.spec["elt"], t2.spec["elt"]
    assert [x["name"] for x in a] == [x["name"] for x in b]
    for x, y in zip(a, b):
        assert np.max(np.abs(x["Vpt"] - y["Vpt"])) <= 1e-15
    assert t2.spec["holes"][0]["name"] == "M1"
    assert abs(t2.spec["fp_ap_r"] - 0.11) <= 1e-15


def test_add_mirror_convex_secondary_layout():
    t = resolve(tma_())
    sp = t.spec
    assert abs(sp["elt"][0]["Kr"] + 8.0) <= 1e-9
    assert abs(sp["elt"][1]["Kr"] + 2.0) <= 1e-9
    assert sp["derived"]["t"][0] < abs(sp["elt"][0]["Kr"]) / 2
    t2 = Telescope(family="TMA", aperture_diameter_m=1.0, model_size=128, grid_npts=21)
    t2.add_mirror("M1", radius_m=8.0, spacing_after_m=3.0)
    t2.add_mirror("M2", radius_m=-2.0, spacing_after_m=4.5)
    t2.add_mirror("M3", radius_m=4.0, spacing_after="derive")
    assert resolve(t2).spec["elt"][1]["Kr"] < 0
    assert _err(lambda: t2.add_mirror("Mx", radius_m=0.0, spacing_after="derive")) == PFX + "sign"


def test_add_mirror_explicit_conic_seed():                     # tDesignTelescope 992 to 1008
    sp = resolve(CASES["tma_conics"]()).spec
    assert sp["elt"][0]["Kc"] == -0.5 and sp["elt"][2]["Kc"] == -2.0
    assert sp["elt"][1]["Kc"] != 0


def test_base_sphere_and_convex_focus_and_e5mono_psi():       # tDesignTelescope 171 to 200
    sp = resolve(CASES["sz_tma"]()).spec
    assert [sp["elt"][k]["Kc"] for k in range(3)] == [0.0, 0.0, 0.0]
    assert np.max(np.abs(sp["elt"][0]["psi"] - np.array([0, -0.125333, -0.992115]))) <= 1e-3
    assert np.max(np.abs(sp["elt"][1]["psi"] - np.array([0, -0.103482, -0.994631]))) <= 1e-3
    assert 18 < sp["derived"]["fnum"] < 25


def test_afocal_first_order_is_the_closed_form():              # tDesignAfocal 80 to 93
    d = resolve(CASES["mersenne"]()).spec["derived"]
    assert abs(d["u_out"]) <= 1e-14
    assert abs(d["mag"] - 5.0) <= 1e-12 * 5.0
    assert abs(d["exit_dia"] - 0.2) <= 1e-12 * 0.2
    assert abs(d["iface_dist"] - 1.0) <= 1e-12
    assert math.isinf(d["EFL"])


def test_afocal_terminal_is_a_reference():                      # the layout part of tDesignAfocal 95 to 114
    e = resolve(CASES["mersenne"]()).spec["elt"]
    assert e[-1]["name"] == "ColdStop" and e[-1]["kind"] == "Reference"


def test_focal_path_still_needs_derive():                      # tDesignAfocal 215 to 223
    f = Telescope(family="tma", aperture_diameter_m=1.0, model_size=256)
    f.add_mirror("M1", radius_m=8, spacing_after_m=3)
    f.add_mirror("M2", radius_m=2, spacing_after_m=4.5)
    f.add_mirror("M3", radius_m=4, spacing_after_m=1.0)
    assert _err(lambda: resolve(f)) == PFX + "nmirror:lastDerive"


# ---- 7. errors, each with the case beside it that does not raise -------------------------------------------------
def _mk(radii_spacings, **kw):
    t = Telescope(family="tma", aperture_diameter_m=1.0, model_size=128, grid_npts=21)
    for i, (R, s) in enumerate(radii_spacings):
        t.add_mirror("M%d" % (i + 1), radius_m=R, spacing_after=s) if isinstance(s, str) else \
            t.add_mirror("M%d" % (i + 1), radius_m=R, spacing_after_m=s, **kw)
    return t


def test_tooFew_both_messages():
    t = _mk([(8.0, 3.0), (2.0, "derive")])
    assert _err(lambda: t.resolve_nmirror_()) == PFX + "nmirror:tooFew"
    with pytest.raises(DesignError, match=r"TMA needs >= 3 mirrors via add_mirror \(have 2\)\."):
        t.resolve_nmirror_()
    t1 = _mk([(8.0, 3.0)])
    t1.add_exit_reference("X", dist_m=1.0)
    with pytest.raises(DesignError, match=r"an afocal train needs >= 2 mirrors \(have 1\)\.") as ei:
        t1.resolve_nmirror_()
    assert ei.value.identifier == PFX + "nmirror:tooFew"
    t0 = Telescope(family="tma", aperture_diameter_m=1.0)
    assert _err(lambda: t0.resolve_nmirror_()) == PFX + "nmirror:tooFew"
    # a tilted train of two mirrors: the fold form's own message
    t2 = _mk([(8.0, 3.0)], tilt_deg=3.0)
    t2.add_mirror("M2", radius_m=2.0, spacing_after="derive", tilt_deg=2.0)
    with pytest.raises(DesignError, match=r"have 2") as ei:
        t2.resolve_nmirror_()
    assert ei.value.identifier == PFX + "nmirror:tooFew"
    # does NOT raise: two mirrors with an afocal exit
    t3 = _mk([(4.0, 1.6)], conic=-1)
    t3.add_mirror("M2", radius_m=0.8, spacing_after_m=1.0, conic=-1, convex=True)
    t3.add_exit_reference("X")
    assert len(resolve(t3).spec["elt"]) == 3


def test_lastDerive_and_its_neighbours():
    t = _mk([(8.0, 3.0), (2.0, 4.5), (4.0, 1.0)])
    assert _err(lambda: t.resolve_nmirror_()) == PFX + "nmirror:lastDerive"
    # with an afocal exit the same description passes (the last spacing is the interface distance)
    t.add_exit_reference("X")
    assert resolve(t).spec["derived"]["iface_dist"] == 1.0
    # tilted: lastDerive too
    tt = _mk([(8.0, 3.0), (2.0, 4.5), (4.0, 1.0)], tilt_deg=2.0)
    assert _err(lambda: tt.resolve_nmirror_()) == PFX + "nmirror:lastDerive"


def test_afocalDist_and_midDerive():
    t = _mk([(4.0, 1.6), (0.8, "derive")])
    t.add_exit_reference("X")
    assert _err(lambda: t.resolve_nmirror_()) == PFX + "nmirror:afocalDist"
    t.add_exit_reference("X", dist_m=0.9)                       # passes: the distance given
    assert resolve(t).spec["derived"]["iface_dist"] == 0.9
    t2 = _mk([(4.0, 1.6), (0.8, 1.0)])                          # passes: a last spacing given, no derive
    t2.add_exit_reference("X")
    assert resolve(t2).spec["derived"]["iface_dist"] == 1.0
    m = _mk([(8.0, "derive"), (2.0, 4.5), (4.0, "derive")])
    assert _err(lambda: m.resolve_nmirror_()) == PFX + "nmirror:midDerive"
    mt = _mk([(8.0, "derive"), (2.0, 4.5), (4.0, "derive")])
    for q in mt._spec["mirrors"]:
        q["tilt_deg"] = 1.0
    assert _err(lambda: mt.resolve_nmirror_()) == PFX + "nmirror:midDerive"


def test_fold_errors_and_their_neighbours():
    def make(**kw):
        t = tma_()
        t.add_focal_plane("FP")
        t.add_fold("FM", **kw)
        return t
    assert _err(lambda: resolve(make(after="M2", dist_m=99))) == PFX + "fold:dist"
    assert _err(lambda: resolve(make(after="NOPE", dist_m=1))) == PFX + "fold:after"
    assert _err(lambda: resolve(make(after="FP", dist_m=1))) == PFX + "fold:last"
    assert _err(lambda: resolve(make(after="M2", dist_m=1, to=[0, 0, 1]))) == PFX + "fold:straight"
    # M2 -> M3 spacing is 4.5 m in z: just below passes, equal raises (the test is `dist < slen`)
    assert len(resolve(make(after="M2", dist_m=4.5 - 1e-9)).spec["elt"]) == 5
    assert _err(lambda: resolve(make(after="M2", dist_m=4.5))) == PFX + "fold:dist"
    # 'to' within 1e-9 of the incoming direction raises, one at 1e-6 passes
    assert _err(lambda: resolve(make(after="M2", dist_m=1, to=[1e-10, 0, 1]))) == PFX + "fold:straight"
    assert len(resolve(make(after="M2", dist_m=1, to=[1e-6, 0, 1])).spec["elt"]) == 5
    # section: set through the spec (set_offaxis is slice S8)
    t = make(after="M2", dist_m=1)
    t._spec["offaxis_section"] = True
    assert _err(lambda: resolve(t)) == PFX + "fold:section"
    # (fixed behaviour: the layout is stored once, after every fold has succeeded.  Before, the error left the
    # UNFOLDED layout in spec.elt and a second resolve took it as it was, FIXLIST A21.)  Now nothing is stored and
    # the same error comes again.
    assert len(t.spec["elt"]) == 0
    assert _err(lambda: resolve(t)) == PFX + "fold:section"
    assert len(t.spec["elt"]) == 0
    t._spec["offaxis_section"] = False
    t._spec["elt"] = []
    assert len(resolve(t).spec["elt"]) == 5


def test_describe_resolves_an_empty_layout(capsys):
    """TEL 4557 to 4560: describe on an unresolved N-mirror telescope resolves it first."""
    t = CASES["tma_fold"]()
    assert t.spec["elt"] == []
    t.describe()
    assert capsys.readouterr().out == _raw("tma_fold").describe
    assert [e["name"] for e in t.spec["elt"]] == ["M1", "M2", "FM", "M3", "FP"]


def test_convex_secondary_seed_layout():                      # tDesignTelescope 208 to 227, its layout assertions
    t = Telescope(family="TMA", aperture_diameter_m=6.605, model_size=128, grid_npts=21, wavelength_m=2.3e-6)
    t.add_mirror("M1", radius_m=15.879722, spacing_after_m=7.169041556)
    t.add_mirror("M2", radius_m=1.778913, spacing_after_m=7.965313479, convex=True)
    t.add_mirror("M3", radius_m=3.016227, spacing_after="derive")
    t.add_focal_plane("FP")
    sp = resolve(t).spec
    Kc = [sp["elt"][k]["Kc"] for k in range(3)]
    assert all(math.isfinite(k) for k in Kc) and any(k != 0 for k in Kc)
    assert 18 < sp["derived"]["fnum"] < 25


def test_mirrors_without_the_later_fields_are_laid_out():
    """MATLAB guards `tilt_deg`, `convex` and `conic` with isfield (TEL 4223, 4273, 4291): a mirror list saved before
    those fields existed is laid out as coaxial, not convex, seed conics."""
    t = tma_()
    t.add_focal_plane("FP")
    want = resolve(tma_()).spec["derived"]["K"]
    for m in t._spec["mirrors"]:
        for key in ("tilt_deg", "convex", "conic"):
            del m[key]
    got = resolve(t).spec
    assert np.array_equal(got["derived"]["K"], want) and len(got["elt"]) == 4
