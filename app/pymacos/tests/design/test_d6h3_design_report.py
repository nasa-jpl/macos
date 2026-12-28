"""Step D6, part H3: `reports.design_report` against MATLAB's stored answers (ref/d6/d6_helpers.mat), and by hand
where the record does not reach.

The calls of each of the six telescopes of `REF.rep_<telescope>` and the three of `REF.pup_<telescope>` are made ONCE,
in the export's order on one object (`d6_cases_h3.run_rep`, `run_pup`; the calls of parts H1 and H2 between them are
made and not compared here), and every output field, printed text, file text and state is compared.

Tolerances.  Everything is compared at 0 on this machine (`d5_cases.strict()`) EXCEPT:
- the numbers `wfe_field_diag` fits (`wfe_tilt`, `wfe_pv_tilt`): RTOL_FIT_TILT; the Strehl ratio (a fit and a complex
  sum of the de-tilted OPD): RTOL_LASTBIT plus the floor ATOL_STREHL; the AOI numbers: ATOL_AOI_DEG (all in
  `d6_cases_h3`);
- what follows `align_focal_plane` (`.dr_align`, `.pack_real`, and every call after them): ONLY the numbers the detector's
  place enters, at `d6_cases.RTOL_AFTER_ALIGN` (relative to the larger of the two) plus `ATOL_AFTER_ALIGN` (in the
  number's own unit), the lead's ruling of 2026-12-26: `d6_cases_h3.DETECTOR_FIELDS` and the last mirror's angles of
  incidence (the reasons are written beside them), the detector's body and beam in `packaging_report`, the lines of
  the report's text that print them (`align_rules`).  Every other number and every other line is compared as before the
  alignment.  The log of the differences is keyed by telescope, call and field (the last test prints it with -s).
On another machine every ray-made number is compared at ATOL_RAYS.  The record's report texts are compared as texts:
equal, line by line (`text_lines`)."""
import numpy as np
import pytest

from d5_cases import (ATOL_AFP_PSI, ATOL_AP, ATOL_OFFAXIS, ATOL_PUPIL, _ap_paths, deck_equal_keys, engine_elts,
                      engine_paths, near, spec_equal_except, state_equal_txt, strict)
from align_bounds import atol_after_align  # noqa: E402
from d6_cases import (ATOL_AFTER_ALIGN, ATOL_RAY_LENGTH_M, RTOL_AFTER_ALIGN, RTOL_HYPOT, RTOL_RAY_LENGTH, SEEN,
                      after_align, call_out, compare, err_of, seen_or_skip,
                      printed_of)
from d6_cases_h3 import (DETECTOR_FIELDS, PUP_NAMES, REF, REP_NAMES, TEXT_TOLERATED, align_rules, check_dr, ok,
                         run_pup, run_rep, soft_after_align, text_ok)
from pymacos.design import session
from pymacos.design.errors import DesignError
from pymacos.design.reports import design_report
from pymacos.design.telescope import specio

pytestmark = [pytest.mark.needs_macos]


# ---- the six telescopes of rep_<name> -----------------------------------------------------------------------------
@pytest.mark.parametrize("name", REP_NAMES)
def test_design_report(name):
    o, r = run_rep(name), getattr(REF, "rep_" + name)
    res = check_dr(o["dr"], r.dr, name + ".dr")
    assert o["dr"][3] == []                                      # no warning
    assert res["strehl"].shape == res["rings_arcmin"].shape and np.all(np.isnan(res["strehl"]))   # no pupil
    assert res["pupil"] is None
    assert type(res["clear_ok"]) is bool and isinstance(res["obstructors"], list)
    assert [type(x) for x in res["obstructors"]] == [str] * len(res["obstructors"])
    assert res["text"].endswith("=======================================================\n")


@pytest.mark.parametrize("name", REP_NAMES)
def test_design_report_with_align_and_yardstick(name):
    o, r = run_rep(name), getattr(REF, "rep_" + name)
    spec = o["t"].spec
    aoi = o["dr_align"][1]["aoi"]
    res = check_dr(o["dr_align"], r.dr_align, name + ".dr_align", soft=soft_after_align(spec, aoi),
                   rules=align_rules(spec, aoi))
    assert res["rings_arcmin"].tolist() == [0.0, 0.5, 1.0]
    txt = o["dr_align"][0]
    # quiet=True: only the AOI table of aoi_report reaches the screen, as MATLAB's does (the record has it too)
    assert txt.startswith("\naoi_report  (limit 15 deg, 1 field(s))") and "DESIGN REPORT" not in txt
    assert "aligned from" in res["text"] and "-tilt @2um" in res["text"]
    assert "Strehl" not in res["text"]                           # strehl=False


def _afp_state_args(t):
    fk = max(i for i, e in enumerate(t.spec["elt"]) if e["kind"] == "FocalPlane")
    return [(("elt", fk, "Vpt"), ATOL_OFFAXIS), (("elt", fk, "psi"), ATOL_AFP_PSI)], {fk + 1: ATOL_AFP_PSI}


def _end_state_equal(snp, S, label):
    """The state after `realize_apertures`: spec and deck equal but for the numbers the engine and the fit made: the
    detector's fitted place (S8's rulings) and the apertures (`ap`, `ap_rect`, the `ApVec` lines; S9's ATOL_AP)."""
    ref = specio.spec_from_matlab(S.spec)
    fk = max(i for i, e in enumerate(snp["spec"]["elt"]) if e["kind"] == "FocalPlane")
    paths = engine_paths(snp["spec"]) + _ap_paths(snp["spec"], ref)
    paths += [(("elt", fk, "Vpt"), ATOL_OFFAXIS), (("elt", fk, "psi"), ATOL_AFP_PSI)]
    spec_equal_except(snp["spec"], ref, paths, label + ".spec")
    keys = {k: ({"KrElt", "psiElt", "VptElt", "RptElt", "zElt", "TElt"}, a) for k, a in engine_elts(snp["spec"]).items()}
    old = keys.get(fk + 1, (set(), 0.0))
    keys[fk + 1] = (old[0] | {"KrElt", "psiElt", "VptElt", "RptElt", "zElt", "TElt"}, max(old[1], ATOL_AFP_PSI))
    for i, e in enumerate(ref["elt"]):
        if e["ap"] is not None or e["ap_rect"] is not None:
            old = keys.get(i + 1, (set(), ATOL_AP))
            keys[i + 1] = (old[0] | {"ApVec"}, max(old[1], ATOL_AP))
    deck_equal_keys(snp["txt"], str(S.txt), keys, label)


@pytest.mark.parametrize("name", REP_NAMES)
def test_state_after_design_report(name):
    o, r = run_rep(name), getattr(REF, "rep_" + name)
    extra = _afp_state_args(o["t"])
    state_equal_txt(o["state_dr"], r.state_dr, name + ".state_dr", *extra)


def _cmp_scan(scan, S, label):
    assert list(scan) == list(S._fieldnames)
    lam = float(getattr(S, "lambda"))
    assert scan["lambda"] == lam and scan["metric"] == str(S.metric)
    near(scan["fields"], np.atleast_2d(np.asarray(S.fields, dtype=float)), label + ".fields", 0.0)
    near(scan["wfe"] * lam, np.atleast_1d(np.asarray(S.wfe, dtype=float)) * lam, label + ".wfe_m", ATOL_PUPIL)
    ap = list(np.atleast_1d(S.aperture)) if np.size(S.aperture) else []
    assert len(scan["aperture"]) == len(ap)
    for a, s in zip(scan["aperture"], ap):
        assert a["name"] == str(s.name) and a["shape"] == str(s.shape)
        near(a["radius"], float(s.radius), label + ".ap.radius", ATOL_OFFAXIS)
        near(a["center"], np.asarray(s.center, dtype=float), label + ".ap.center", ATOL_OFFAXIS)


@pytest.mark.parametrize("name", REP_NAMES)
def test_realize_apertures_in_sequence(name):
    """`.real` follows `.dr_align` on the object (the aperture scan of slice S9, at its rulings)."""
    o, r = run_rep(name), getattr(REF, "rep_" + name)
    txt, res, _w = ok(o["real"], "real")
    assert txt == "" and printed_of(r.real) == ""
    _cmp_scan(res, r.real.out, name + ".real")


@pytest.mark.parametrize("name", REP_NAMES)
def test_pack_real(name):
    o, r = run_rep(name), getattr(REF, "rep_" + name)
    txt, res, _w = ok(o["pack_real"], "pack_real")
    assert err_of(r.pack_real)[0] == "" and txt == "" and printed_of(r.pack_real) == ""
    # after `align` and `realize_apertures`: the detector's body and beam (r_body, r_beam of its row), the shroud (the
    # detector may be its farthest body) and the train length (the beam ends on the detector) follow its fitted place;
    # every other element's body and beam do not
    fk = max(i for i, e in enumerate(o["t"].spec["elt"]) if e["kind"] == "FocalPlane")
    soft = {k: (RTOL_HYPOT, 0.0) for k in ("r_body", "r_beam")}
    if not strict():      # another machine: a length made of the rays differs by their last bits (cause 1)
        soft = {k: (float(RTOL_RAY_LENGTH), float(ATOL_RAY_LENGTH_M)) for k in ("r_body", "r_beam")}
    soft.update(after_align("shroud_radius_m", "shroud_over_D", "length_m", "elts[%d].r_body" % fk,
                            "elts[%d].r_beam" % fk))
    compare(res, call_out(r.pack_real), name + ".pack_real", soft=soft)


@pytest.mark.parametrize("name", REP_NAMES)
def test_state_and_wavefront_at_the_end(name):
    o, r = run_rep(name), getattr(REF, "rep_" + name)
    _end_state_equal(o["state_end"], r.state_end, name + ".state_end")
    w, S = o["w_end"], r.w_end
    assert w["err"] == ("" if np.size(S.err) == 0 else str(S.err))
    if w["err"] == "":
        near(w["W"], np.asarray(S.W, dtype=float), name + ".w_end.W", ATOL_PUPIL)
        assert np.array_equal(w["M"], np.asarray(S.M).astype(bool))
        near(w["rms"], float(S.rms), name + ".w_end.rms", ATOL_PUPIL)


# ---- the three telescopes of pup_<name> (a pupil in the deck: a Strehl column) -------------------------------------
@pytest.mark.parametrize("name", PUP_NAMES)
def test_design_report_with_pupil(name):
    o, r = run_pup(name), getattr(REF, "pup_" + name)
    res = check_dr(o["dr"], r.dr, name + ".dr")
    assert isinstance(res["pupil"], dict) and res["pupil"]["ep_elt"] == len(o["t"].spec["elt"]) - 1
    assert np.all(np.isfinite(res["strehl"])) and "Strehl" in res["text"]
    assert "-- exit pupil (add_pupil / FEX) --" in res["text"] and "(FP vs its own pupil-retrace legs excluded)" in res["text"]


@pytest.mark.parametrize("name", PUP_NAMES)
def test_design_report_file(name):
    o, r = run_pup(name), getattr(REF, "pup_" + name)
    txt, res, _w = ok(o["dr_file"], "dr_file")
    assert txt.startswith("\naoi_report") and "DESIGN REPORT" not in txt        # quiet: the AOI table only
    check_dr(o["dr_file"], r.dr_file, name + ".dr_file")
    assert o["dr_file_text"] == res["text"]                                       # the file holds rep.text
    text_ok(o["dr_file_text"], str(r.dr_file_text), name + ".dr_file_text")
    assert res["rings_arcmin"].tolist() == [0.0, 0.25, 1.0]


@pytest.mark.parametrize("name", PUP_NAMES)
def test_state_and_wavefront_after_pupil_reports(name):
    o, r = run_pup(name), getattr(REF, "pup_" + name)
    state_equal_txt(o["state_end"], r.state_end, name + ".state_end")
    w, S = o["w_end"], r.w_end
    assert w["err"] == ("" if np.size(S.err) == 0 else str(S.err))
    near(w["W"], np.asarray(S.W, dtype=float), name + ".w_end.W", ATOL_PUPIL)
    assert np.array_equal(w["M"], np.asarray(S.M).astype(bool))
    near(w["rms"], float(S.rms), name + ".w_end.rms", ATOL_PUPIL)


def test_zz_table_of_differences():
    """The largest differences of the numbers compared at a bound, by telescope, call and field (run with -s), and the
    lines of a text that needed the bound.  It asserts what it reports: every field of a call after the alignment that
    the detector's place enters was compared, and its largest difference is inside the bound; so is every number of the
    calls before it, at its own bound.  Run alone (`-k zz`) nothing was compared and it skips, with the reason."""
    for n in REP_NAMES:
        run_rep(n)
    for n in PUP_NAMES:
        run_pup(n)
    print()
    for label in sorted(SEEN):
        d, rel = SEEN[label]
        print("%-46s max |diff| %.3g   max rel %.3g" % (label, d, rel))
    for label in sorted(near.seen):
        a, rr = near.seen[label]
        if "w_end" in label or "align" in label or "real" in label:
            print("near %-40s abs %.3g  rel %.3g" % (label, a, rr))
    for label in sorted(TEXT_TOLERATED):
        print("text %-40s lines within the bounds: %s" % (label, TEXT_TOLERATED[label]))
    if not strict():
        return
    for n in REP_NAMES:
        for f in DETECTOR_FIELDS:
            d, rel = seen_or_skip(SEEN, "%s.dr_align.%s" % (n, f))
            assert d <= atol_after_align(f) or rel <= RTOL_AFTER_ALIGN, (n, f, d, rel)
        for f in ("elts[%d].r_body", "elts[%d].r_beam"):
            fk = max(i for i, e in enumerate(run_rep(n)["t"].spec["elt"]) if e["kind"] == "FocalPlane")
            d, rel = seen_or_skip(SEEN, "%s.pack_real.%s" % (n, f % fk))
            assert d <= atol_after_align(f) or rel <= RTOL_AFTER_ALIGN, (n, f, d, rel)
