"""Step D5, slice 3, test 5: the branches of emit_ that no stored deck reaches.  MATLAB reaches them only after
methods of later slices (optimize, add_pupil, set_freeform, ...) have run, so there is no MATLAB text for them yet:
each expected line below is derived BY HAND from TEL 3740 to 4113 (the line numbers are in the comments).  Every test
carries `# not yet compared with MATLAB: SLICE`, naming the slice whose export will bring MATLAB's text."""
import math

import numpy as np
import pytest

from d5_cases import ALL_CASES, resolve
from pymacos.design.errors import DesignError

E = "%.16E"


def e16(x):
    return E % x


def v3(a, b, c):
    return "%s  %s  %s" % (e16(a), e16(b), e16(c))


def base():
    """tma_fp, resolved: M1, M2, M3, FP; D = 1; the front optic is at z = -3 (M2)."""
    t = resolve(ALL_CASES["tma_fp"]())
    return t


def lines(t):
    return t.emit_().split("\n")


def stand_of(t):
    sp = t._spec
    zmin = min(e["Vpt"][2] for e in sp["elt"])
    return max(1.0 * sp["in"]["D"], -zmin + 0.25 * sp["in"]["D"])


def block(ls, name):
    """The lines of one element, from its EltName line to the next iElt line (or the end block)."""
    i = ls.index("          EltName=  " + name)
    j = i + 1
    while not (ls[j].startswith("             iElt=") or ls[j].startswith("% Output")):
        j += 1
    return ls[i:j]


def opt_dict(**kw):
    o = {"target": "WFE", "wf_elt": 4.0, "max_iters": 60.0, "fields": np.zeros((0, 3)), "weights": np.array([1.0]),
         "var_elts": np.array([2.0]), "dof_mask": np.array([0.0, 0, 0, 0, 0, 0, 0, 1])}
    o.update(kw)
    return o


# ---- the optimizer's header block (TEL 3802 to 3828) -----------------------------------------------------------------
def test_opt_header_with_tol_fex_true_two_off_axis_fields_and_weights():
    # compared with MATLAB in S6: test_stored_header_with_tol_fex_and_five_weights (o03_cross)
    t = base()
    f = np.array([[0.0, 0.5, 0.75], [0.25, -0.5, 0.125]])
    t._spec["opt"] = opt_dict(tol=1e-9, fex=True, fields=f, weights=np.array([1.0, 0.5, 0.25]))
    ls = lines(t)
    i = ls.index("            yGrid=  " + v3(0, 1, 0))
    s = stand_of(t)
    want = [
        "        OptTarget=  WFE",
        "         OptWFElt=  4",
        "       OptMaxItrs=  60",
        "           OptTol=  1.000000E-09",
        "           OptFEX=  Yes",
        "     OptChfRayDir=  " + v3(0.0, 0.5, 0.75),
        "     OptChfRayPos=  " + v3(0 - s * 0.0, 0 - s * 0.5, 0 - s * 0.75),
        "     OptChfRayDir=  " + v3(0.25, -0.5, 0.125),
        "     OptChfRayPos=  " + v3(0 - s * 0.25, 0 - s * -0.5, 0 - s * 0.125),
        "         OptFOVWt=  1  0.5  0.25",
        "% Element Definitions",
    ]
    assert ls[i + 1:i + 1 + len(want)] == want
    assert s == 3.25


def test_opt_header_without_tol_fex_false_and_absent():
    # compared with MATLAB in S6: test_stored_header_without_tol_fex_yes_and_no (o01_default, o15_afocal)
    for fex_kw in ({"fex": False}, {}, {"fex": None}):
        t = base()
        t._spec["opt"] = opt_dict(**fex_kw)
        ls = lines(t)
        i = ls.index("        OptTarget=  WFE")
        assert ls[i:i + 6] == ["        OptTarget=  WFE", "         OptWFElt=  4", "       OptMaxItrs=  60",
                               "           OptFEX=  No", "         OptFOVWt=  1", "% Element Definitions"]
        assert not any("OptTol" in x for x in ls)
    t = base()
    t._spec["opt"] = opt_dict(tol=None, fex=True)             # [] in MATLAB: no OptTol line
    ls = lines(t)
    assert not any("OptTol" in x for x in ls)
    assert "           OptFEX=  Yes" in ls


def test_opt_fields_as_a_flat_row_of_three_is_one_field():
    # compared with MATLAB in S6: test_stored_header_of_one_off_axis_field (o06_free)  (a (3,) array: MATLAB's 1 x 3 `fields` of one off-axis field)
    t = base()
    t._spec["opt"] = opt_dict(fields=np.array([0.0, 0.5, 0.75]), weights=np.array([1.0, 1.0]))
    ls = lines(t)
    assert sum("OptChfRayDir=" in x for x in ls) == 1
    assert "     OptChfRayDir=  " + v3(0.0, 0.5, 0.75) in ls


def test_opt_header_follows_a_decentered_stop():
    # compared with MATLAB in S6: test_stored_header_follows_a_decentered_stop (o13_bias_dec)
    t = base()
    t._spec["aperture_decenter"] = 0.03
    t._spec["opt"] = opt_dict(fields=np.array([[0.0, 0.5, 0.75]]), weights=np.array([1.0, 1.0]))
    ls = lines(t)
    s = stand_of(t)
    assert "     OptChfRayPos=  " + v3(0 - s * 0.0, 0.03 - s * 0.5, 0 - s * 0.75) in ls


# ---- the optimizer's element lines (TEL 3964 to 3997) ----------------------------------------------------------------
def test_varelt_from_dof_rows_per_element():
    # compared with MATLAB in S6: test_stored_varelt_per_element_and_shared (o04_per_elt, o01_default)
    t = base()
    rows = np.array([[1.0, 1, 0, 0, 0, 0, 0, 0], [0.0, 0, 0, 1, 1, 0, 0, 1]])
    t._spec["opt"] = opt_dict(var_elts=np.array([3.0, 2.0]), dof_rows=rows)
    ls = lines(t)
    b2, b3 = block(ls, "M2"), block(ls, "M3")
    assert "           VarElt=  0 0 0 1 1 0 0 1" in b2          # M2 is var_elts(2): row 2
    assert "           VarElt=  1 1 0 0 0 0 0 0" in b3          # M3 is var_elts(1): row 1
    assert not any("VarElt" in x for x in block(ls, "M1"))
    assert not any("VarElt" in x for x in block(ls, "FP"))
    # placed after Extinc and before nObs
    i = b2.index("           VarElt=  0 0 0 1 1 0 0 1")
    assert b2[i - 1] == "           Extinc=0.0E+00" and b2[i + 1] == "             nObs=  0"


def test_varelt_from_the_shared_dof_mask():
    # compared with MATLAB in S6: test_stored_varelt_per_element_and_shared (o04_per_elt, o01_default)
    t = base()
    t._spec["opt"] = opt_dict(var_elts=np.array([1.0, 3.0]), dof_mask=np.array([0.0, 1, 0, 1, 0, 1, 0, 1]))
    ls = lines(t)
    for name in ("M1", "M3"):
        assert "           VarElt=  0 1 0 1 0 1 0 1" in block(ls, name)
    assert not any("VarElt" in x for x in block(ls, "M2"))


def test_optasph_and_the_zero_asphere_surface():
    # compared with MATLAB in S6: test_stored_optasph_and_the_zero_asphere (o12_asph)
    t = base()
    t._spec["elt"][1]["asph"] = np.zeros(2)
    t._spec["opt"] = opt_dict(var_elts=np.array([2.0]), asph_elts=np.array([2.0]),
                              asph_terms=np.array([1.0, 2.0, 3.0]))
    b2 = block(lines(t), "M2")
    z = e16(0.0)
    assert "          Surface=  Aspheric" in b2                 # from a zero asphere listed in asph_elts
    assert "        nAsphCoef=  2" in b2
    assert "         AsphCoef=  %s %s" % (z, z) in b2
    i = b2.index("           VarElt=  0 0 0 0 0 0 0 1")
    assert b2[i + 1] == "          OptAsph=  3  1 2 3"          # follows the VarElt line
    # the same zero asphere with no asph_elts: a Conic mirror and no asphere lines
    t2 = base()
    t2._spec["elt"][1]["asph"] = np.zeros(2)
    b2 = block(lines(t2), "M2")
    assert "          Surface=  Conic" in b2 and not any("Asph" in x for x in b2)
    # and an asph_elts list that does not name element 2 leaves it Conic
    t3 = base()
    t3._spec["elt"][1]["asph"] = np.zeros(2)
    t3._spec["opt"] = opt_dict(asph_elts=np.array([1.0]), asph_terms=np.array([1.0]))
    assert "          Surface=  Conic" in block(lines(t3), "M2")


def test_optzern_lines():
    # compared with MATLAB in S7: test_optzern_lines_equal_the_stored_opt_txt (f07_repeat, f09_cross, f01_m3)
    t = base()
    t._spec["opt"] = opt_dict(var_elts=np.array([2.0, 3.0]), zern_elts=np.array([3.0, 2.0]),
                              zern_modes=[np.array([5.0, 6.0, 7.0]), np.array([4.0])])
    ls = lines(t)
    assert "          OptZern=  3  5 6 7" in block(ls, "M3")    # M3 is zern_elts(1)
    assert "          OptZern=  1  4" in block(ls, "M2")        # M2 is zern_elts(2)
    assert not any("OptZern" in x for x in block(ls, "M1"))


# ---- a deck for one field point (TEL 3769 to 3774) -------------------------------------------------------------------
def test_trace_field_both_components():
    # not yet compared with MATLAB: S4
    t = base()
    t._spec["trace_field"] = np.array([0.01, 0.02])
    ls = lines(t)
    bx, by = 0.01, 0.02
    cd = [math.sin(bx), math.sin(by), math.sqrt(1 - math.sin(bx) * math.sin(bx) - math.sin(by) * math.sin(by))]
    s = stand_of(t)
    assert "        ChfRayDir=  " + v3(*cd) in ls
    assert "        ChfRayPos=  " + v3(*[0 - s * c for c in cd]) in ls
    assert "         ApStop=  " + v3(0, 0, 0) in ls
    # by is not 0: the mirrors emit ApType= None (the off-axis design phase)
    assert "           ApType=  None" in block(ls, "M1")


def test_trace_field_overrides_field_bias_and_x_alone_is_not_off_axis():
    # not yet compared with MATLAB: S4
    t = base()
    t._spec["field_bias"] = 0.05
    t._spec["trace_field"] = np.array([0.01, 0.0])
    ls = lines(t)
    cd = [math.sin(0.01), 0.0, math.sqrt(1 - math.sin(0.01) * math.sin(0.01))]
    assert "        ChfRayDir=  " + v3(*cd) in ls               # by = 0 from trace_field, not field_bias
    # TEL 4022: offaxis = (by ~= 0) || (apst(2) ~= 0); an x tilt alone leaves the mirrors Circular
    assert "           ApType=  Circular" in block(ls, "M1")


# ---- the exit pupil and the Return kind (TEL 4063 to 4083) -------------------------------------------------------------
def _with_exit_pupil(pupil):
    t = base()
    e = t._spec["elt"][3]
    e["name"] = "ExitPupil"
    e["kind"] = "Return"
    e["Kr"] = -0.5
    if pupil is not None:
        t._spec["pupil"] = pupil
    return t


PUPIL = {"img_elt": 3.0, "ep_elt": 4.0, "fp_elt": 5.0, "ep_vpt": np.array([0.0, 0.0, 1.0]), "ep_radius": 0.5}


def test_farfield_on_the_exit_pupil_and_return_kind():
    # compared with MATLAB in test_d5s5_branches.py, test_matlab_decks_with_a_pupil_branch (same branch)
    b = block(lines(_with_exit_pupil(PUPIL)), "ExitPupil")
    assert "          Element=  Return" in b
    assert "          Surface=  Conic" in b                      # Kr = -0.5: not flat, not a focal plane
    assert "           ApType=  None" in b                       # a Return surface is reference geometry
    assert not any("ApVec" in x for x in b)
    assert "         PropType=  FarField" in b
    others = lines(_with_exit_pupil(PUPIL))
    assert sum("PropType=  FarField" in x for x in others) == 1


def test_no_farfield_without_pupil_or_for_another_name():
    # compared with MATLAB in test_d5s5_branches.py, test_matlab_decks_with_a_pupil_branch, for the other-name half
    # (the `FP_return` Return of a stored deck is Geometric); the no-pupil half stays hand-derived: MATLAB's
    # export holds no deck that has an ExitPupil element and no pupil
    b = block(lines(_with_exit_pupil(None)), "ExitPupil")
    assert "         PropType=  Geometric" in b and "           ApType=  None" in b
    t = base()
    t._spec["pupil"] = PUPIL
    assert not any("FarField" in x for x in lines(t))           # no element is named ExitPupil


# ---- a freeform (TEL 3863 to 3935) --------------------------------------------------------------------------------------
def _freeform(lmon="absent", **kw):
    ff = {"modes": np.arange(1.0, 9.0), "coef": np.array([1e-8, 0.0, -2.5e-9, 3.0, 4.0, 5.0, 6.0, 7.0])}
    if not (isinstance(lmon, str) and lmon == "absent"):
        ff["lmon"] = lmon
    ff.update(kw)
    return ff


@pytest.mark.parametrize("lmon", ["absent", None, float("nan"), np.zeros(0)])
def test_freeform_lmon_absent_empty_or_nan_uses_the_body_radius(lmon):
    # compared with MATLAB in S7: test_stored_lmon_not_given_is_the_body_radius (NaN, f09_cross opt_txt); absent and [] stay by hand
    t = base()
    t._spec["elt"][1]["freeform"] = _freeform(lmon)
    t._spec["elt"][1]["ap_r"] = 0.375
    b = block(lines(t), "M2")
    assert "             lMon=" + e16(0.375) in b
    assert "          Surface=  Zernike" in b


def test_freeform_lmon_given_wins_and_default_type_is_ansi():
    # compared with MATLAB in S7: test_stored_lmon_given_wins_and_default_type_is_ansi (f02_two opt_txt)
    t = base()
    t._spec["elt"][1]["freeform"] = _freeform(0.31)
    b = block(lines(t), "M2")
    assert "             lMon=" + e16(0.31) in b
    assert "         ZernType=  ANSI" in b
    assert "        nZernCoef=  8" in b
    assert "        ZernModes=  1 2 3 4 5 6 7 8" in b            # one line, one space apart
    c = [e16(x) for x in (1e-8, 0.0, -2.5e-9, 3.0, 4.0, 5.0)]
    i = b.index("         ZernCoef=  " + " ".join(c))           # six to a row
    assert b[i + 1] == "                   " + e16(6.0) + " " + e16(7.0)
    # the Mon frame: pole = Vpt, axes = the surface frame of psi = (0,0,-1)
    assert t._spec["elt"][1]["psi"].tolist() == [0.0, 0.0, -1.0]
    assert "             pMon=  " + v3(*t._spec["elt"][1]["Vpt"]) in b
    assert "             xMon=  " + v3(-1, 0, 0) in b
    assert "             yMon=  " + v3(0, 1, 0) in b
    assert "             zMon=  " + v3(0, 0, -1) in b


def test_freeform_type_other_than_default_and_empty_type():
    # compared with MATLAB in S7: test_stored_types_fringe_and_bornwolf (f09_cross, f11_far, tma_freeform_types); the empty type is by hand only
    t = base()
    t._spec["elt"][1]["freeform"] = _freeform(type="Fringe")
    assert "         ZernType=  Fringe" in block(lines(t), "M2")
    t._spec["elt"][1]["freeform"] = _freeform(type="")          # [] in MATLAB: the default
    assert "         ZernType=  ANSI" in block(lines(t), "M2")


def test_freeform_six_modes_make_one_coefficient_row():
    # not yet compared with MATLAB: no stored deck has exactly six coefficients (S7's runs have 2, 3, 4 or 8; the
    # eight-coefficient continuation row is compared in S7: test_stored_continuation_row_of_eight_modes)
    t = base()
    t._spec["elt"][1]["freeform"] = {"modes": np.arange(4.0, 10.0), "coef": np.arange(1.0, 7.0) * 1e-7}
    b = block(lines(t), "M2")
    i = [x.startswith("         ZernCoef=") for x in b].index(True)
    assert b[i + 1].startswith("             lMon=")           # no continuation row for exactly six
    assert "        nZernCoef=  6" in b


def test_freeform_pole_and_normal_frame():
    # compared with MATLAB in S7: test_stored_pole_and_normal_frame (the stored deck of tma_pole)
    t = base()
    e = t._spec["elt"][1]
    e["freeform"] = _freeform(0.31)
    e["pole"] = np.array([0.0, 0.2, 0.1])
    e["nrm"] = np.array([0.0, 1.0, 0.0])                         # by hand: z = (0,1,0) -> x = (0,0,1), y = (1,0,0)
    b = block(lines(t), "M2")
    assert "             pMon=  " + v3(0, 0.2, 0.1) in b
    assert "             xMon=  " + v3(0, 0, 1) in b
    assert "             yMon=  " + v3(1, 0, 0) in b
    assert "             zMon=  " + v3(0, 1, 0) in b
    assert "           RptElt=  " + v3(0, 0.2, 0.1) in b
    # TElt: the same frame, columns (TEL 4092 to 4102)
    assert "             TElt=  " + "  ".join(e16(x) for x in (0, 0, 1, 0, 0, 0)) in b      # x = (0,0,1)


# ---- holes, declared apertures, the refusal ----------------------------------------------------------------------------
def test_hole_of_radius_zero_has_no_obscuration():
    # MATLAB's own deck of this branch is ref/d5/decks/cass_hole_zero.in (test_d5s3_deck.py); this is by hand
    t = base()
    t.set_hole("M1", 0.0)
    b = block(lines(t), "M1")
    assert "             nObs=  0" in b and not any("ObsType" in x or "ObsVec" in x for x in b)
    t.set_hole("M1", 0.15)
    b = block(lines(t), "M1")
    assert "             nObs=  1" in b and "          ObsType=  Circle" in b and "           ObsVec=  " + v3(0.15, 0, 0) in b


def test_declare_apertures_empty_list_suppresses_every_element():
    # MATLAB's own deck of this branch is ref/d5/decks/tma_declare_none.in (test_d5s3_deck.py); this is by hand
    t = base()
    t.declare_apertures([])
    ls = lines(t)
    assert sum(x == "           ApType=  None" for x in ls) == 4
    assert not any("ApType=  Circular" in x or "ApVec" in x for x in ls)


def test_declared_name_keeps_its_aperture_and_a_realized_one_is_overridden():
    # not yet compared with MATLAB: S8 (realize_apertures)
    t = base()
    t._spec["elt"][0]["ap_rect"] = np.array([-0.1, 0.1, -0.2, 0.2])
    t._spec["elt"][1]["ap"] = np.array([0.3, 0.01, 0.02])
    b1, b2 = block(lines(t), "M1"), block(lines(t), "M2")
    assert "           ApType=  Rectangular" in b1
    assert "            ApVec=  " + "  ".join(e16(x) for x in (-0.1, 0.1, -0.2, 0.2)) in b1
    assert "            ApVec=  " + v3(0.3, 0.01, 0.02) in b2
    t.declare_apertures(["M2"])
    ls = lines(t)
    assert "           ApType=  None" in block(ls, "M1")         # declared list wins over a realized aperture
    assert "           ApType=  Circular" in block(ls, "M2")


def test_asphere_and_freeform_together_is_refused():
    # not yet compared with MATLAB: S7's export stores no refusal of this (MATLAB's error is read from TEL 3880 to 3899)
    t = base()
    t._spec["elt"][1]["asph"] = np.array([1e-3, 0.0])
    t._spec["elt"][1]["freeform"] = _freeform(0.31)
    with pytest.raises(DesignError) as ei:
        t.emit_()
    assert ei.value.identifier == "macos:design:Telescope:asphZernNotYet"
    assert "mirror M2 has BOTH an asphere and a Zernike freeform" in str(ei.value)
    # a zero asphere listed in asph_elts counts as an asphere (TEL 3836)
    t = base()
    t._spec["elt"][1]["asph"] = np.zeros(2)
    t._spec["elt"][1]["freeform"] = _freeform(0.31)
    t._spec["opt"] = opt_dict(asph_elts=np.array([2.0]), asph_terms=np.array([1.0]))
    with pytest.raises(DesignError) as ei:
        t.emit_()
    assert ei.value.identifier == "macos:design:Telescope:asphZernNotYet"
    # a zero asphere NOT listed does not: the freeform alone is written
    t = base()
    t._spec["elt"][1]["asph"] = np.zeros(2)
    t._spec["elt"][1]["freeform"] = _freeform(0.31)
    assert "          Surface=  Zernike" in block(lines(t), "M2")


def test_flat_fold_and_focal_plane_are_flat_even_with_a_freeform():
    # not yet compared with MATLAB: S7's export has no flat element with a freeform  (TEL 3847: the Flat test comes before the freeform test)
    t = base()
    t._spec["elt"][3]["freeform"] = _freeform(0.31)
    b = block(lines(t), "FP")
    assert "          Surface=  Flat" in b
    assert any(x.startswith("         ZernType=") for x in b)     # and the Zernike block is still written


# ---- numbers MATLAB prints differently (TEL 3 of the spec, rule 1) -------------------------------------------------------
def test_nonfinite_numbers_print_as_matlab_does():
    # not yet compared with MATLAB: S6 (no stored run has an Inf or NaN in a deck; MATLAB's documented rule: sprintf prints Inf and NaN): the weights line, a Kc
    t = base()
    t._spec["opt"] = opt_dict(weights=np.array([1.0, float("inf"), float("nan")]),
                              fields=np.array([[0.0, 0.5, 0.75]]))
    t._spec["elt"][0]["Kc"] = float("-inf")
    ls = lines(t)
    assert "         OptFOVWt=  1  Inf  NaN" in ls
    assert "            KcElt=-Inf" in ls
    t._spec["elt"][0]["Kc"] = float("nan")
    assert "            KcElt=NaN" in lines(t)


def test_negative_zero_and_large_numbers_print_as_c_does():
    # MATLAB's own decks hold both: -0 in the tilted trains' normals, 1e22 in every flat's KrElt (test_d5s3_deck.py)
    t = base()
    t._spec["elt"][0]["Kc"] = -0.0
    t._spec["elt"][1]["zElt"] = 1e22
    ls = lines(t)
    assert "            KcElt=-0.0000000000000000E+00" in block(ls, "M1")
    assert "             zElt=1.0000000000000000E+22" in block(ls, "M2")


def test_varelt_optasph_optzern_come_in_matlabs_order():
    # VarElt then OptAsph: compared with MATLAB in S6 (test_stored_optasph_and_the_zero_asphere, o12_asph); OptZern after VarElt: compared with MATLAB in S7 (test_stored_varelt_optzern_order, f02_two).  TEL 3964 to 3997: VarElt, then OptAsph (the parser keys it on the
    # VarElt line before it), then OptZern, all after Extinc and before nObs
    t = base()
    t._spec["elt"][1]["asph"] = np.array([0.0, 0.0])
    t._spec["opt"] = opt_dict(var_elts=np.array([2.0]), asph_elts=np.array([2.0]), asph_terms=np.array([1.0, 2.0]),
                              zern_elts=np.array([2.0]), zern_modes=[np.array([5.0, 6.0])])
    b = block(lines(t), "M2")
    key = [x.split("=")[0].strip() for x in b]
    i = [key.index(k) for k in ("Extinc", "VarElt", "OptAsph", "OptZern", "nObs")]
    assert i == sorted(i) and i[3] - i[0] == 3, key


def test_a_dof_mask_of_several_rows_prints_column_by_column():
    # not yet compared with MATLAB: S6 (optimize always sets dof_rows, so MATLAB never prints dof_mask itself; no stored deck reaches this branch).  TEL 3973 to 3976: sprintf('%d ', mask) of a matrix runs down the columns
    t = base()
    m = np.array([[1.0, 0, 0, 0, 0, 0, 0, 1], [0.0, 1, 0, 0, 0, 0, 1, 1]])
    o = opt_dict(var_elts=np.array([1.0]))
    o.pop("dof_rows", None)
    o["dof_mask"] = m
    t._spec["opt"] = o
    assert "           VarElt=  1 0 0 1 0 0 0 0 0 0 0 0 0 1 1 1" in block(lines(t), "M1")


def test_opt_matrices_keep_their_shape_through_json():
    """An empty `fields` (no off-axis field: 0 x 3) and a one-row `dof_mask` come back with their shapes."""
    from pymacos.design.telescope import specio
    t = base()
    o = opt_dict(var_elts=np.array([1.0]))
    o["fields"] = np.zeros((0, 3))
    o["weights"] = np.array([1.0])
    o["dof_mask"] = np.array([[1.0, 0, 0, 0, 0, 0, 0, 1]])
    t._spec["opt"] = o
    back = specio.spec_from_json_text(specio.spec_to_json_text(t._spec))
    assert back["opt"]["fields"].shape == (0, 3) and back["opt"]["dof_mask"].shape == (1, 8)
    assert back["derived"]["z"].shape == t._spec["derived"]["z"].shape


# ---- the same branches against the decks MATLAB wrote for a solve (ref/d5/d5_optimize.mat, slice S6) ---------------------
# Each test runs one stored call of `optimize` (d5_cases.run_optimize: the engine runs) and compares the lines of the
# deck the Python wrote for the solve with MATLAB's text.  Nothing here is derived by hand.
from d5_cases import ATOL_PUPIL, lines_equal_near, load_ref_optimize, run_optimize  # noqa: E402


def _stored(name):
    """`(python lines, MATLAB lines)` of the deck written for the solve of the stored run `name`."""
    o = run_optimize(name)
    txt = getattr(load_ref_optimize(), name).opt_txt
    return o["opt_txt"].split("\n"), str(txt).split("\n")


def _header(ls):
    i = ls.index("        OptTarget=  WFE")
    return ls[i:ls.index("% Element Definitions")]


@pytest.mark.needs_macos
def test_stored_header_with_tol_fex_and_five_weights():
    py, ref = _stored("o03_cross")
    lines_equal_near(_header(py), _header(ref), "header", ATOL_PUPIL)
    h = _header(ref)
    assert "           OptTol=  1.000000E-13" in h and "           OptFEX=  Yes" in h
    assert sum("OptChfRayDir=" in x for x in h) == 4 and "         OptFOVWt=  2  1  1  1  1" in h


@pytest.mark.needs_macos
def test_stored_header_without_tol_fex_yes_and_no():
    for name, fex in (("o01_default", "Yes"), ("o15_afocal", "No")):
        py, ref = _stored(name)
        lines_equal_near(_header(py), _header(ref), "header", ATOL_PUPIL)
        assert "           OptFEX=  " + fex in _header(ref)
        assert not any("OptTol" in x for x in ref) and not any("OptTol" in x for x in py)


@pytest.mark.needs_macos
def test_stored_header_of_one_off_axis_field():
    py, ref = _stored("o06_free")
    lines_equal_near(_header(py), _header(ref), "header", ATOL_PUPIL)
    assert sum("OptChfRayDir=" in x for x in ref) == 1
    py, ref = _stored("o20_one_field")                               # no off-axis field at all
    lines_equal_near(_header(py), _header(ref), "header", ATOL_PUPIL)
    assert not any("OptChfRayDir=" in x for x in ref)


@pytest.mark.needs_macos
def test_stored_header_follows_a_decentered_stop():
    py, ref = _stored("o13_bias_dec")
    lines_equal_near(_header(py), _header(ref), "header", ATOL_PUPIL)
    # OptChfRayPos runs through the decentered stop: the same lines as MATLAB's, and not those of a centred one
    pos = [x for x in ref if "OptChfRayPos=" in x]
    assert len(pos) == 2 and [x for x in py if "OptChfRayPos=" in x] == pos
    assert "         ApStop=  " + v3(0.0, 0.03, 0.0) in ref                  # the stop is decentered by 0.03 m


@pytest.mark.needs_macos
def test_stored_varelt_per_element_and_shared():
    py, ref = _stored("o04_per_elt")                                 # rows 0 0 0 0 0 0 0 1 / 1 0 0 0 1 0 0 1 (twice)
    for nm in ("M1", "M2", "M3", "FP_return", "ExitPupil", "FP"):
        lines_equal_near(block(py, nm), block(ref, nm), nm, ATOL_PUPIL)
    assert "           VarElt=  0 0 0 0 0 0 0 1" in block(ref, "M1")
    assert "           VarElt=  1 0 0 0 1 0 0 1" in block(ref, "M2")
    py, ref = _stored("o01_default")                                 # the shared mask on all three mirrors
    for nm in ("M1", "M2", "M3"):
        lines_equal_near(block(py, nm), block(ref, nm), nm, ATOL_PUPIL)
        assert "           VarElt=  0 0 0 0 0 0 0 1" in block(ref, nm)
    assert not any("VarElt" in x for x in block(ref, "FP"))


@pytest.mark.needs_macos
def test_stored_optasph_and_the_zero_asphere():
    py, ref = _stored("o12_asph")
    for nm in ("M1", "M2", "M3"):
        lines_equal_near(block(py, nm), block(ref, nm), nm, ATOL_PUPIL)
    b1 = block(ref, "M1")
    assert "          Surface=  Aspheric" in b1 and "        nAsphCoef=  2" in b1
    i = b1.index("           VarElt=  0 0 0 0 0 0 0 1")
    assert b1[i + 1] == "          OptAsph=  2  1 2"
    assert any(x.startswith("            ApVec=  5.13999") for x in b1)       # the enclosing circle, for the solve
    assert "          Surface=  Conic" in block(ref, "M2")


# ---- the same branches against the decks of MATLAB's freeform runs (slice S7; ref/d5/d5_freeform.mat) --------------------
from d5_cases import load_ref, load_ref_freeform, load_ref_layout, ml_str, ref_spec  # noqa: E402
from pymacos.design.telescope import Telescope, specio  # noqa: E402

REFF = load_ref_freeform()


def stored_block(run, name):
    """One element's lines of the deck MATLAB wrote for the solve of `run` (REF.(run).opt_txt)."""
    return block(ml_str(getattr(REFF, run).opt_txt).split("\n"), name)


def stored_lines(b, *keys):
    """The lines of a stored block that start with one of `keys` (a key as the deck writes it, before the `=`)."""
    return [x for x in b if x.split("=")[0].strip() in keys]


def test_optzern_lines_equal_the_stored_opt_txt():
    # f07_repeat: elts [3 3 2] -> zern_elts [3 2], modes [5 6] on both; the lines are the stored ones
    t = base()
    t._spec["opt"] = opt_dict(var_elts=np.array([3.0, 2.0]), zern_elts=np.array([3.0, 2.0]),
                              dof_mask=np.zeros((1, 8)), zern_modes=[np.array([5.0, 6.0]), np.array([5.0, 6.0])])
    ls = lines(t)
    for name in ("M3", "M2"):
        want = stored_lines(stored_block("f07_repeat", name), "VarElt", "OptZern")
        assert want == ["           VarElt=  0 0 0 0 0 0 0 0", "          OptZern=  2  5 6"]
        assert stored_lines(block(ls, name), "VarElt", "OptZern") == want
    assert stored_lines(stored_block("f07_repeat", "M1"), "OptZern", "VarElt") == []
    assert stored_lines(block(ls, "M1"), "OptZern", "VarElt") == []
    # f09_cross: three elements, eight modes
    t = base()
    t._spec["opt"] = opt_dict(var_elts=np.array([1.0, 2.0, 3.0]), zern_elts=np.array([1.0, 2.0, 3.0]),
                              dof_mask=np.zeros((1, 8)), zern_modes=[np.arange(4.0, 12.0)] * 3)
    ls = lines(t)
    for name in ("M1", "M2", "M3"):
        want = stored_lines(stored_block("f09_cross", name), "OptZern")
        assert want == ["          OptZern=  8  4 5 6 7 8 9 10 11"]
        assert stored_lines(block(ls, name), "OptZern") == want
    # f01_m3: one element
    assert stored_lines(stored_block("f01_m3", "M3"), "OptZern") == ["          OptZern=  2  5 6"]
    assert stored_lines(stored_block("f01_m3", "M2"), "OptZern") == []


def _zern_lines(b):
    return stored_lines(b, "ZernType", "nZernCoef", "ZernModes", "ZernCoef", "lMon", "pMon", "xMon", "yMon", "zMon")


def test_stored_lmon_not_given_is_the_body_radius():
    # f09_cross: lmon not said (NaN), nothing stored to inherit: lMon is M1's body radius ap_r (0.55)
    ap_r = specio.spec_from_matlab(REFF.f09_cross.after.spec)["elt"][0]["ap_r"]
    assert ap_r == 0.55
    stored = stored_lines(stored_block("f09_cross", "M1"), "lMon")
    assert stored == ["             lMon=" + e16(ap_r)]
    t = base()
    t._spec["elt"][0]["ap_r"] = ap_r
    t._spec["elt"][0]["freeform"] = {"modes": np.arange(4.0, 12.0), "coef": np.zeros(8), "type": "Fringe",
                                     "lmon": float("nan")}
    assert stored_lines(block(lines(t), "M1"), "lMon") == stored


def test_stored_lmon_given_wins_and_default_type_is_ansi():
    # f02_two: lmon [0.2 0.3] on M2, M3; type not said (ANSI); four modes 5..8; the Mon frame of M2 (psi = (0,0,-1))
    t = base()
    for k, lm in ((1, 0.2), (2, 0.3)):
        t._spec["elt"][k]["freeform"] = {"modes": np.array([5.0, 6.0, 7.0, 8.0]), "coef": np.zeros(4), "type": "ANSI",
                                         "lmon": lm}
    ls = lines(t)
    for name, lm in (("M2", 0.2), ("M3", 0.3)):
        want = _zern_lines(stored_block("f02_two", name))
        assert "             lMon=" + e16(lm) in want
        assert "         ZernType=  ANSI" in want and "        nZernCoef=  4" in want and "        ZernModes=  5 6 7 8" in want
        assert _zern_lines(block(ls, name)) == want


def test_stored_types_fringe_and_bornwolf():
    assert stored_lines(stored_block("f09_cross", "M1"), "ZernType") == ["         ZernType=  Fringe"]
    assert stored_lines(stored_block("f11_far", "M1"), "ZernType") == ["         ZernType=  BornWolf"]
    stored = ml_str(load_ref_layout().tma_freeform_types.txt).split("\n")
    assert stored_lines(block(stored, "M3"), "ZernType") == ["         ZernType=  BornWolf"]
    for ty in ("Fringe", "BornWolf"):
        t = base()
        t._spec["elt"][1]["freeform"] = _freeform(0.31, type=ty)
        assert "         ZernType=  " + ty in block(lines(t), "M2")


def test_stored_continuation_row_of_eight_modes():
    # f09_cross: eight zero coefficients: six on the ZernCoef line, two on the next
    t = base()
    t._spec["elt"][0]["freeform"] = {"modes": np.arange(4.0, 12.0), "coef": np.zeros(8), "type": "Fringe", "lmon": 0.55}
    b = block(lines(t), "M1")
    sb = stored_block("f09_cross", "M1")
    i, j = [x.startswith("         ZernCoef=") for x in b].index(True), [x.startswith("         ZernCoef=") for x in sb].index(True)
    assert b[i:i + 2] == sb[j:j + 2]
    assert sb[j + 1] == "                   " + e16(0.0) + " " + e16(0.0)
    assert sb[j + 2].startswith("             lMon=")


def test_stored_pole_and_normal_frame():
    # the stored deck of tma_pole: nrm = (0, sin 3 deg, -cos 3 deg), pole = vertex + (0, 0.05, 0)
    spec_in = ref_spec(load_ref(), "tma_pole", "spec_in")
    stored = block(ml_str(load_ref().tma_pole.txt).split("\n"), "M2")
    t = Telescope.from_spec_(spec_in)
    resolve(t)
    got = block(t.emit_().split("\n"), "M2")
    keys = ("pMon", "xMon", "yMon", "zMon", "RptElt", "TElt")
    assert stored_lines(got, *keys) == stored_lines(stored, *keys)
    assert stored_lines(stored, "pMon") == ["             pMon=  " + v3(*spec_in["elt"][1]["pole"])]
    assert stored_lines(stored, "RptElt") == ["           RptElt=  " + v3(*spec_in["elt"][1]["pole"])]


def test_stored_varelt_optzern_order():
    ls = stored_block("f02_two", "M2")
    key = [x.split("=")[0].strip() for x in ls]
    i = [key.index(k) for k in ("Extinc", "VarElt", "OptZern", "nObs")]
    assert i == sorted(i) and i[2] - i[0] == 2, key               # no OptAsph between them in a freeform solve
    t = base()
    t._spec["opt"] = opt_dict(var_elts=np.array([2.0]), dof_mask=np.zeros((1, 8)), zern_elts=np.array([2.0]),
                              zern_modes=[np.array([5.0, 6.0, 7.0, 8.0])])
    b = block(lines(t), "M2")
    k2 = [x.split("=")[0].strip() for x in b]
    assert [k2.index(k) for k in ("Extinc", "VarElt", "OptZern", "nObs")] == [k2.index("Extinc") + d for d in (0, 1, 2, 3)]
