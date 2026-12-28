"""Helpers of the tests of step D6, part H3 (`design_report`, `confocal_start`, `confocal_fold`) against
ref/d6/d6_helpers.mat.  The calls of one `REF.rep_<telescope>` and of one `REF.pup_<telescope>` were made in order on
ONE object; `run_rep` and `run_pup` make the same calls in the same order (the calls of parts H1 and H2 too, for
the engine's and the object's state, unseen) and keep the results of the calls that belong to this part."""
import contextlib
import io
import os
import tempfile
import warnings

import numpy as np

from d5_cases import ALL_CASES, PUPIL_CASES, snap_txt
from d6_cases import load_ref_helpers
from pymacos.design import session
from pymacos.design.errors import DesignError, DesignWarning
from pymacos.design.fieldzone import field_zone_lmon
from pymacos.design.pupilq import pupil_quality
from pymacos.design.reports import (aoi_report, design_report, fold_station_report, packaging_report,
                              wfe_field_diag)

REF = load_ref_helpers()
REP_NAMES = ["tma_fp", "sz_tma", "cass", "tma_bias_decenter", "tma_fold", "four_mirror"]
PUP_NAMES = ["tma_fp", "sz_tma", "tma_bias_decenter"]
_RUNS = {}


def call(f):
    """One call: (printed text, result or None, the DesignError or None, the DesignWarnings raised as a list)."""
    buf = io.StringIO()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try:
            with contextlib.redirect_stdout(buf):
                r = f()
            err = None
        except DesignError as e:
            r, err = None, e
    return buf.getvalue(), r, err, [x for x in w if isinstance(x.message, DesignWarning)]


def wf(t):
    """The export's `wf_try_`: the wavefront at the end, or the error."""
    try:
        W, M, rms = t.wavefront()
    except DesignError as e:
        return {"err": e.identifier}
    return {"W": W, "M": M, "rms": rms, "err": ""}


def run_rep(name):
    """The calls of `rep_<name>` in the export's order, on one object."""
    if ("rep", name) in _RUNS:
        return _RUNS[("rep", name)]
    r = getattr(REF, "rep_" + name)
    F3 = np.asarray(REF.F3, dtype=float)
    ring = np.asarray(REF.ring, dtype=float)
    t = ALL_CASES[name]()
    session.macos(t.spec["model_size"])                           # the telescope's own size, as MATLAB's build does
    t.build()
    mir = [int(v) for v in np.atleast_1d(r.mir)]
    # the calls of part H1: run for their effect on the object and the engine
    call(lambda: wfe_field_diag(t, F3, quiet=True))
    call(lambda: wfe_field_diag(t, ring, lambda_=2e-6, quiet=True))
    call(lambda: aoi_report(t, quiet=True))
    call(lambda: aoi_report(t, fields=F3[1:], limit_deg=5, quiet=True))
    call(lambda: packaging_report(t, quiet=True))
    call(lambda: field_zone_lmon(t, mir, F3[1:]))
    call(lambda: field_zone_lmon(t, mir[1], np.zeros((0, 2)), margin=1))
    call(lambda: fold_station_report(t, quiet=True))
    call(lambda: fold_station_report(t, mirror="M2", quiet=True, noload=True))
    if hasattr(r, "fold_z"):
        Z = np.atleast_1d(np.asarray(r.fold_zlist, dtype=float))
        call(lambda: fold_station_report(t, z=Z, quiet=True))
    call(lambda: fold_station_report(t, mirror="NoSuch", quiet=True))
    # the calls of this part
    o = {"t": t}
    o["dr"] = call(lambda: design_report(t))
    o["align"] = call(lambda: t.align_focal_plane())
    assert o["align"][2] is None
    fa = o["align"][1]
    o["dr_align"] = call(lambda: design_report(t, align=fa, rings_arcmin=[0.5, 1], yardstick_m=2e-6, dl_waves=0.05,
                                               strehl=False, quiet=True))
    o["state_dr"] = snap_txt(t)
    o["real"] = call(lambda: t.realize_apertures(quiet=True))
    o["pack_real"] = call(lambda: packaging_report(t, quiet=True))
    o["state_end"] = snap_txt(t)
    o["w_end"] = wf(t)
    _RUNS[("rep", name)] = o
    return o


def run_pup(name):
    """The calls of `pup_<name>`: build, add_pupil, H2's three `pupil_quality` calls and the wavefront, then
    `design_report` twice (the second writes a file)."""
    if ("pup", name) in _RUNS:
        return _RUNS[("pup", name)]
    session.macos(256)
    t = PUPIL_CASES[name]()
    t.build()
    t.add_pupil(len(t.spec["elt"]))
    n = len(t.spec["elt"]) - 1
    call(lambda: pupil_quality(n))                                # part H2's calls, for the state they leave
    call(lambda: pupil_quality())
    call(lambda: pupil_quality(n, quiet=True))
    wf(t)
    o = {"t": t}
    o["dr"] = call(lambda: design_report(t))
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "dr_" + name + ".txt")
        o["dr_file"] = call(lambda: design_report(t, rings_arcmin=[0.25, 1], file=f, quiet=True))
        o["dr_file_text"] = ""
        if os.path.exists(f):
            with open(f, "r", newline="") as fh:
                o["dr_file_text"] = fh.read()
    o["state_end"] = snap_txt(t)
    o["w_end"] = wf(t)
    _RUNS[("pup", name)] = o
    return o


# ---- what the tests of `design_report` (and of part 2's calls of it) compare with ------------------------------------
import re  # noqa: E402

import scipy.io  # noqa: E402

from d5_cases import measure_text, measuring, strict, text_equal_near  # noqa: E402
from d6_cases import (ATOL_AFTER_ALIGN, RTOL_AFTER_ALIGN, after_align, call_out, compare, err_of,  # noqa: E402,F401
                      printed_of)

from d6_cases import ATOL_AOI_DEG, ATOL_RAYS, RTOL_LASTBIT  # noqa: E402
from d6_cases import ATOL_FP_TILT_DEG, ATOL_RMS_WAVES, ATOL_STREHL_RAYS, RTOL_WAVE, ring_pv  # noqa: E402

# `wfe_tilt`, `wfe_pv_tilt` (waves, piston and tilt removed by a least-squares fit over thousands of samples: MATLAB's
# backslash of a long matrix is not reproduced to the last bit): measured largest relative differences 2.7e-16 and
# 4.1e-16 on the six telescopes; the smallest 1, 2, 5 x 10^k at least ten times that.
RTOL_FIT_TILT = 5e-15
ATOL_STREHL = 1e-13             # measured largest 5.3e-14, `sz_tma`, a Strehl of 0.0045: the phases are thousands of
#                                 waves, so the last bits of the fit that removes the tilt show

_AOI_KEYS = ("aoi_chief_deg", "aoi_min_deg", "aoi_max_deg", "aoi_spread_deg")
# The fields of the report the detector's place enters (read in the MATLAB, design_report.m): the plate-scale EFL (the
# chief ray's displacement ON the detector), the system EFL (SYSPROP at the detector), f/# at the FP and the plate scale
# made from the EFL; the wavefront numbers (read on the exit pupil's sphere, centred on the chief ray AT THE DETECTOR) and
# the Strehl ratio made from them; the focal plane's tilt; the shroud and the train length (the detector is a body and
# its beam ends there); and the angles of incidence of the last mirror (its outgoing ray ends on the detector).  Not:
# D, the wavelength, f/# at M1, lambda/D, the bias, the rings, the obstructors, the other mirrors' angles of incidence.
DETECTOR_FIELDS = ("EFL_m", "fno_fp", "plate_um_per_arcsec", "wfe_raw", "wfe_tilt", "wfe_pv_raw",
                   "wfe_pv_tilt", "strehl", "fp_tilt_deg", "shroud_over_D", "train_length_m")


def soft_dr():
    """The soft keys of a call before the detector was moved: the fits and the ACOSD of the angles of incidence."""
    if not strict():
        # another machine: the wavefront numbers, the Strehl ratio and the detector's tilt at the bounds of their causes
        # (tests/align_bounds.py: rays, a tie of two fields at a ring), every other ray-made number at ATOL_RAYS
        s = {k: (ATOL_RAYS, ATOL_RAYS) for k in (
            "EFL_m", "EFL_sys_m", "fno_fp", "plate_um_per_arcsec", "shroud_over_D", "train_length_m", "aoi_chief_deg",
            "aoi_min_deg", "aoi_max_deg", "aoi_spread_deg", "ep_radius", "ep_vpt")}
        s.update({"wfe_raw": (float(RTOL_WAVE), float(ATOL_RMS_WAVES)), "wfe_tilt": (float(RTOL_WAVE), float(ATOL_RMS_WAVES)),
                  "wfe_pv_raw": ring_pv, "wfe_pv_tilt": ring_pv, "strehl": (0.0, float(ATOL_STREHL_RAYS)),
                  "fp_tilt_deg": (0.0, float(ATOL_FP_TILT_DEG))})
        return s
    s = {k: (RTOL_FIT_TILT, 0.0) for k in ("wfe_tilt", "wfe_pv_tilt")}      # shroud_over_D: equal (measured 0)
    s["strehl"] = (RTOL_LASTBIT, ATOL_STREHL)
    s.update({k: (0.0, ATOL_AOI_DEG) for k in _AOI_KEYS})
    return s


def last_mirror_rows(spec, aoi):
    """The indices of the rows of `aoi` (a report's list) whose mirror is followed by the detector."""
    fk = max(i for i, e in enumerate(spec["elt"]) if e["kind"] == "FocalPlane") + 1       # MATLAB's number
    return [i for i, r in enumerate(aoi) if r["elt"] + 1 == fk]


def soft_after_align(spec, aoi):
    """The soft keys of a report made after `align_focal_plane` moved the detector: ONLY the fields the detector's place
    enters (DETECTOR_FIELDS and the angles of incidence of the mirror before the detector) at RTOL/ATOL_AFTER_ALIGN;
    every other field as `soft_dr` has it (equal, or the fits' and the ACOSD's own floors)."""
    s = soft_dr()
    if not strict():
        return s
    s.update(after_align(*DETECTOR_FIELDS))
    for i in last_mirror_rows(spec, aoi):
        s.update(after_align(*["aoi[%d].%s" % (i, k) for k in _AOI_KEYS]))
    return s


TEXT_TOLERATED = {}     # label -> the lines of a text whose numbers differ within the bounds (the log, by call)


def text_lines(py, ml, label, rules):
    """Two texts line by line.  A line is equal, or matches a rule `(predicate(MATLAB's line), ordinals)` of `rules`:
    then it has the same words and the same count of numbers with a decimal point, and the numbers whose ordinal is in
    `ordinals` (all, if None; a function of the line gives the set) are within the bounds of the detector's place
    (|a - b| <= ATOL_AFTER_ALIGN + RTOL_AFTER_ALIGN * max(|a|, |b|), no allowance for the last printed digit); every
    other number is equal.  A line that differs and matches no rule fails."""
    a, b = py.split("\n"), ml.split("\n")
    assert len(a) == len(b), "%s: %d lines vs %d" % (label, len(a), len(b))
    flt = re.compile(r"[-+]?\d+\.\d+(?:[eE][-+]?\d+)?")
    for i, (x, y) in enumerate(zip(a, b)):
        if x == y:
            continue
        if measuring():                       # the lines that differ are written (PYDESIGN_MEASURE), not judged
            measure_text("%s line %d" % (label, i + 1), x, y)      # written; then judged as outside the mode
        rule = next((r for r in rules if r[0](y)), None)
        msg = "%s line %d\n  python: %r\n  matlab: %r" % (label, i + 1, x, y)
        assert rule is not None, msg + "\n  (no number of this line depends on the detector's place)"
        skeleton = [re.sub(r"\s+", " ", flt.sub("#", z)) for z in (x, y)]      # the width of a number moves the blanks
        assert skeleton[0] == skeleton[1], msg
        nx, ny = flt.findall(x), flt.findall(y)
        ords = rule[1](y) if callable(rule[1]) else rule[1]
        for j, (p, q) in enumerate(zip(nx, ny)):
            if p == q:
                continue
            assert ords is None or j in ords, msg + "\n  (number %d does not depend on the detector's place)" % j
            fp, fq = float(p), float(q)
            assert abs(fp - fq) <= ATOL_AFTER_ALIGN + RTOL_AFTER_ALIGN * max(abs(fp), abs(fq)), msg
        TEXT_TOLERATED.setdefault(label, []).append(i + 1)


def align_rules(spec, aoi):
    """The lines of a report (or of its AOI table) after the alignment whose numbers the detector's place enters, with
    the ordinals of those numbers (among the numbers with a decimal point of the line)."""
    e = spec["elt"]
    fp = e[max(i for i, x in enumerate(e) if x["kind"] == "FocalPlane")]["name"]
    last = [aoi[i]["name"] for i in last_mirror_rows(spec, aoi)]
    return [
        (lambda l: l.startswith("   %-10s " % fp) and "(flat)" in l, None),                  # the detector's Vpt
        (lambda l: l.startswith("   plate-scale EFL"), {0, 3}),                         # not f/# at M1
        (lambda l: l.startswith("   plate scale "), {0}),                                  # not lambda/D
        (lambda l: re.match(r"^ +(center|\d+\.\d\d' ring) ", l) is not None,
         lambda l: set(range(1 if "ring" in l else 0, 12))),                                 # not the ring's radius
        (lambda l: l.startswith("   FP tilt"), None),
        (lambda l: l.startswith("   aligned from") or l.startswith("   sag "), None),
        (lambda l: l.startswith("   shroud "), None),
        (lambda l: any(l.startswith("   %-10s AOI " % n) for n in last), None),
        (lambda l: any(l.startswith("  %-8s " % n) and "AOI" not in l for n in last), None),   # the AOI table
    ]


def text_ok(py, ml, label):
    """A printed text equal to MATLAB's (strict).  On another machine the text may differ in the last digit of a
    number: the same lines, the numbers within ATOL_RAYS."""
    if strict():
        assert py == ml, "%s\n%s\n--- MATLAB\n%s" % (label, py, ml)
    else:
        text_equal_near(py, ml, label, atol=ATOL_RAYS)


def ok(c, key):
    """A `call` that raised no error: (printed text, result, DesignWarnings)."""
    txt, res, err, w = c
    assert err is None, "%s raised %s: %s" % (key, err.identifier, err)
    return txt, res, w


def check_dr(c, call_ref, label, soft=None, rules=None):
    """One recorded `design_report` call: every output field (the spec's pupil dict and MATLAB's `[]` handled), the
    printed text and the report text.  Texts equal to MATLAB's, except where `rules` (after the alignment) lets the
    numbers of the lines the detector's place enters be within the bounds of `text_lines`."""
    txt, res, _w = ok(c, label)
    assert err_of(call_ref)[0] == ""
    S = call_out(call_ref)
    names = list(S._fieldnames)
    assert list(res) == names, label
    skip = ("pupil", "text")
    rep = {k: v for k, v in res.items() if k not in skip}
    ref = scipy.io.matlab.mat_struct()
    for f in names:
        if f not in skip:
            setattr(ref, f, getattr(S, f))
    ref._fieldnames = [f for f in names if f not in skip]
    compare(rep, ref, label, soft=soft if soft is not None else soft_dr())
    if np.size(S.pupil) == 0:                                    # MATLAB's []
        assert res["pupil"] is None
    else:
        assert isinstance(res["pupil"], dict)
        compare(res["pupil"], S.pupil, label + ".pupil", soft=soft if soft is not None else soft_dr())
    ml = printed_of(call_ref)
    if rules is None:
        assert res["text"] == str(S.text), label + ".text\n%s\n--- MATLAB\n%s" % (res["text"], str(S.text))
        text_ok(txt, ml, label + " printed")
    else:
        text_lines(res["text"], str(S.text), label + ".text", rules)
        text_lines(txt, ml, label + " printed", rules)
    return res
