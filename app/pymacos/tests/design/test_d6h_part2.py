"""Step D6, the helpers' second record (ref/d6/d6_helpers2.mat, made by part 2 of ref/d6/export_d6_helpers.m): the
branches the first record does not reach, each against the port: outputs, printed text, error identifier, warning.

The calls are made ONCE, in the export's order (the engine carries state from call to call):
  confocal_fold on the layout `lay8` three times (`fold_secant`, `fold_secant_q`, `fold_cap`: the secant steps the
  first record never took and the stop at the cap), then `design_report` and `packaging_report` of the afocal
  `mersenne` (no focal plane), `wfe_field_diag` with a lost field and `fold_station_report` with stations outside
  both legs of `tma_fp`, `design_report` of it with a pupil and a ring whose fields are lost, `aoi_report` with a
  limit most rows exceed on `tma_fold`, and `fold_station_report` with no daylight on `tma`.

Every number is compared at 0 on this machine (`d5_cases.strict()`) except those the first record's tests compare at a
bound (`d6_cases.soft_*`, `d6_cases_h3.soft_dr`: the fits and the arc cosines), at the same bound.  The three folds
chain several solves: a reading that parts from MATLAB's changes the next tilt.  They are compared at 0 trial by
trial, in order, and the FIRST trial that differs is reported with both values (`_first_trial`); nothing is
loosened here.  MATLAB DID raise a warning in `fold_secant`: its `.warn` is the engine's
`MATLAB:nearlySingularMatrix` (the conic seed's matrix inverse, near-singular for a flat mirror).  `confocal_start`
switches that warning off inside `build_` for a start that figures fewer than N mirrors (confocal_start.m line 175,
`warning('off', 'MATLAB:nearlySingularMatrix')`), so it shows on the builds where it is not switched off.  The port
raises no `DesignWarning` for it (it is the engine's, not the library's), and the test says so: the port's list of
design warnings of `fold_secant` is empty, MATLAB's `.warn` is that identifier."""
import contextlib
import io
import re

import numpy as np
import pytest

from align_bounds import RTOL_FIT_COEF_TRIAL1, RTOL_FOLD_READING_LATER, RTOL_FOLD_TILT_LATER
from d5_cases import ALL_CASES, measure, measuring, strict
from d6_cases import (call_out, compare, err_of, load_ref_helpers2, printed_equal, printed_of, soft_aoi, soft_pack, soft_rays,
                      soft_wfd)
from d6_cases_h3 import call, check_dr, ok, soft_dr, text_ok
from pymacos.design import session
from pymacos.design.confocal import confocal_fold
from pymacos.design.reports import aoi_report, design_report, fold_station_report, packaging_report, wfe_field_diag

pytestmark = [pytest.mark.needs_macos]

REF = load_ref_helpers2()
_RUNS = {}


def _lay():
    L = REF.lay8
    return {"D": float(L.D), "wavelength": float(L.wavelength), "R": np.asarray(L.R, dtype=float),
            "spacing": np.asarray(L.spacing, dtype=float), "tilt_deg": np.asarray(L.tilt_deg, dtype=float),
            "convex": np.asarray(L.convex).astype(bool)}


def _build(name):
    t = ALL_CASES[name]()
    session.macos(t.spec["model_size"])
    t.build()
    return t


def _run():
    if _RUNS:
        return _RUNS
    session.macos(128)
    lay = _lay()
    o = dict(model_size=128, grid_npts=21)
    R = _RUNS
    R["fold_secant"] = call(lambda: confocal_fold(lay, 2, **o, max_steps=4))
    R["fold_secant_q"] = call(lambda: confocal_fold(lay, 2, **o, max_steps=3, step_deg=0.25, tol_waves=0.002,
                                                    quiet=True))
    R["fold_cap"] = call(lambda: confocal_fold(lay, 2, **o, max_steps=1, quiet=True))
    t = _build("mersenne")
    R["dr_afocal"] = call(lambda: design_report(t))
    R["pack_afocal"] = call(lambda: packaging_report(t))
    t = _build("tma_fp")
    F = np.array([[0.0, 0.0], [0.0, 0.02], [3e-4, 0.0]])
    R["wfd_lost"] = call(lambda: wfe_field_diag(t, F))
    R["fold_overlap"] = call(lambda: fold_station_report(t, z=[50.0, 60.0], quiet=True))
    t.add_pupil(len(t.spec["elt"]))
    R["dr_lost"] = call(lambda: design_report(t, rings_arcmin=[0.5, 40.0]))
    t = _build("tma_fold")
    R["aoi_tight"] = call(lambda: aoi_report(t, limit_deg=0.5))
    t = _build("tma")
    R["fold_nodaylight"] = call(lambda: fold_station_report(t, mirror="M3"))
    return R


# ---- H4: the secant steps of `confocal_fold` -------------------------------------------------------------------------
# The lead's ruling (2026-12-27, from the two recorded secant searches).  A reading `linear_astig_m` is a coefficient of
# a least-squares fit over thousands of samples (MATLAB's backslash of a tall matrix: not reproduced, one last bit),
# so it is compared at RTOL_LIN of the largest reading (measured here: 2.1e-22 m on 1.9e-6 m, 1.1e-16 of it; the bound
# is the smallest 1, 2, 5 x 10^k at least ten times that).  The first two tilts are given (the layout's own and the first step) and are EQUAL; a later tilt is the
# secant's root of the readings and may differ by its last bit (measured 1.3e-16 relative): RTOL_FOLD_TILT.
RTOL_LIN = 2e-15
RTOL_FOLD_TILT = 2e-15
RTOL_AFOCAL_WFE = 2e-11          # see test_design_report_afocal


def _first_trial(info, S, label):
    """The trials in order: the first whose tilt or reading is outside the bounds above fails the test, with both
    values."""
    ml_t = np.atleast_1d(np.asarray(S.tilts, dtype=float))
    ml_a = np.atleast_1d(np.asarray(S.linear_astig_m, dtype=float))
    py_t, py_a = info["tilts"], info["linear_astig_m"]
    scale = float(np.max(np.abs(ml_a)))
    if measuring():
        n = min(len(py_t), len(ml_t))
        measure(label + ".tilts", py_t[:n], ml_t[:n], kind="deg")
        measure(label + ".linear_astig_m", py_a[:n], ml_a[:n], kind="m")
        assert not strict() or len(py_t) == len(ml_t), "%s: %d trials, MATLAB %d" % (label, len(py_t), len(ml_t))
        return
    for i in range(min(len(py_t), len(ml_t))):
        if strict():
            tol_t = 0.0 if i < 2 else RTOL_FOLD_TILT * abs(float(ml_t[i]))
            tol_a = RTOL_LIN * scale
        else:
            # another machine's rays (B38b): trial 1 reads a fit coefficient of the start tilt (cause 1); the trials after
            # it are a short well-conditioned search on rays that differ (cause 5): the two given tilts stay equal
            tol_t = 0.0 if i < 2 else float(RTOL_FOLD_TILT_LATER) * abs(float(ml_t[i]))
            # trial 1: relative to its own MATLAB reading (as measured); later trials: to the largest reading
            tol_a = (float(RTOL_FIT_COEF_TRIAL1) * abs(float(ml_a[0])) if i == 0
                     else float(RTOL_FOLD_READING_LATER) * scale)
        assert abs(py_t[i] - ml_t[i]) <= tol_t and abs(py_a[i] - ml_a[i]) <= tol_a, (
            "%s: the FIRST trial that differs is trial %d: tilt python %r matlab %r; linear_astig_m python %r "
            "matlab %r (difference %.3g m).  All trials, python then matlab: tilts %r %r; readings %r %r" % (
                label, i + 1, float(py_t[i]), float(ml_t[i]), float(py_a[i]), float(ml_a[i]),
                float(py_a[i] - ml_a[i]), [float(x) for x in py_t], [float(x) for x in ml_t],
                [float(x) for x in py_a], [float(x) for x in ml_a]))
    # the number of trials is the search's path: compared where the engine is MATLAB's, not on another machine (cause 5)
    assert not strict() or len(py_t) == len(ml_t), "%s: %d trials, MATLAB %d" % (label, len(py_t), len(ml_t))


def _flat(text):
    return " ".join(text.split())


def _fold(name, quiet, converged):
    r, c = _run()[name], getattr(REF, name)
    txt, out, err, _w = r
    assert err_of(c)[0] == "" and err is None
    tilt, info = out
    S = call_out(c, 1, 2)
    assert list(info) == list(S._fieldnames) == ["tilts", "linear_astig_m", "converged"]
    assert info["converged"] is converged and bool(S.converged) is converged
    _first_trial(info, S, name)
    ml_tilt = float(call_out(c, 0, 2))
    ml_given = [float(x) for x in np.atleast_1d(np.asarray(S.tilts, dtype=float))[:2]]
    last_given = ml_tilt in ml_given                             # the answer is one of the two GIVEN tilts: equal
    rtol_tilt = RTOL_FOLD_TILT if strict() else float(RTOL_FOLD_TILT_LATER)
    assert type(tilt) is float and (measuring() or abs(tilt - ml_tilt) <= (0.0 if last_given else rtol_tilt * abs(ml_tilt))), (
        "%s: tilt python %r matlab %r" % (name, tilt, ml_tilt))
    if measuring():
        measure(name + ".tilt", tilt, ml_tilt, kind="deg")
    if not quiet:
        printed_equal(txt, printed_of(c), "%s\n--- MATLAB\n%s" % (txt, printed_of(c)))
    return r, c, info


def test_fold_secant():
    """Three trials: the layout's own tilt (8 deg), the first step (8.5), and the secant's root (7.0668), converged."""
    r, c, info = _fold("fold_secant", quiet=False, converged=True)
    assert info["tilts"].shape == (3,) and info["tilts"][0] == 8.0 and info["tilts"][1] == 8.5
    assert r[3] == [] and printed_of(c).count("\n") == 3              # three readings printed, no warning of ours


def test_fold_secant_quiet_reaches_the_cap():
    """`max_steps` 3, a step of 0.25 and a tolerance of 0.002 waves: three trials, not converged, the notConverged
    warning (its text is MATLAB's, wrapped at 80 columns in the record) and nothing printed by the port."""
    r, c, info = _fold("fold_secant_q", quiet=True, converged=False)
    _warning(r, c, 3)
    assert r[0] == ""


def test_fold_cap():
    """`max_steps` 1: one trial, the layout's own tilt, not converged: the warning names 1 trial."""
    r, c, info = _fold("fold_cap", quiet=True, converged=False)
    assert info["tilts"].shape == (1,) and info["tilts"][0] == 8.0
    assert r[0] == ""                                         # quiet: the port printed nothing
    _warning(r, c, 1)


def _warning(r, c, ntrials):
    assert str(c.warn) == "macos:design:confocal_fold:notConverged"
    assert len(r[3]) == 1 and r[3][0].message.identifier == str(c.warn)
    msg = str(r[3][0].message)
    shown = printed_of(c).replace("\x08", "")                 # MATLAB's bold on the console: a backspace each side
    m = re.search(r"\[Warning: (.*?)\]\s*\n\[> In confocal_fold", shown, re.S)
    assert m is not None, shown
    assert _flat(m.group(1)) == _flat(msg), "\n%s\n--- MATLAB\n%s" % (msg, m.group(1))
    assert msg.endswith("after %d trials." % ntrials)


# ---- H2, H6: the afocal design ---------------------------------------------------------------------------------------
def test_design_report_afocal():
    """No focal plane: the focal length is the seed's (Inf here), the system EFL is SYSPROP at the LAST element
    (MATLAB's `first_order_properties` of an empty `srf`), the field is restored, the tilt is NaN; text and every field."""
    r = _run()["dr_afocal"]
    # The lead's ruling (2026-12-27): on an afocal design the wavefront is read on the exit pupil that `exit_pupil`
    # finds with a pseudo-inverse of two nearly parallel chief lines (an SVD, not reproduced; the pupil's place
    # differs by 2e-14 m), so the two fitted wavefront numbers differ by 1.3e-12 relative (measured): 2e-11.
    soft = soft_dr()
    if strict():
        soft.update({k: (RTOL_AFOCAL_WFE, 0.0) for k in ("wfe_tilt", "wfe_pv_tilt")})
    res = check_dr(r, REF.dr_afocal, "mersenne.dr_afocal", soft=soft)
    assert np.isinf(res["EFL_m"]) and np.isinf(res["fno_fp"]) and np.isnan(res["fp_tilt_deg"])
    assert np.isfinite(res["EFL_sys_m"]) and res["EFL_sys_m"] > 1e20            # 1e22 m: an afocal system
    assert "(system EFL 10000000000000000000000.00 m)" in res["text"]
    assert "FP tilt NaN deg" in res["text"]


def test_design_report_afocal_restores_the_field(monkeypatch):
    """The first-order block moves the field to +0.1 arcmin for the focal length; with no focal plane its trace fails
    and MATLAB's SYSPROP block then restores the nominal field (`t.trace_at_field([])`).  Stopped right after that
    block (the ladder's first call), the telescope has been told the nominal field last and the engine traces the
    rays of a fresh build, to the bit."""
    import pymacos.design.reports as rp

    class _Stop(Exception):
        pass

    def stop(*a, **k):
        raise _Stop

    t = _build("mersenne")
    nE = len(t.spec["elt"])
    told = []
    real = t.trace_at_field

    def spy(f=None):
        told.append(None if f is None else tuple(np.asarray(f, dtype=float).reshape(-1)))
        real(f)
    monkeypatch.setattr(t, "trace_at_field", spy)
    monkeypatch.setattr(rp, "wfe_field_diag", stop)
    with pytest.raises(_Stop), contextlib.redirect_stdout(io.StringIO()):
        design_report(t, quiet=True)
    assert len(told) == 2 and told[0] is not None and told[0][0] == 0.0 and told[0][1] > 0 and told[1] is None, told
    after = _rays(nE)
    fresh = _build("mersenne")
    del fresh
    again = _rays(nE)
    assert np.array_equal(after[0], again[0]) and np.array_equal(after[1], again[1])


def _rays(n):
    m = session.engine()
    with session.quiet():
        _rms, nr, _np = m.trace_rays(int(n))
        pos, d, _opl, _ok, _okp = m.getRayInfo(int(nr))
    return np.array(pos), np.array(d)


def test_packaging_report_afocal():
    r = _run()["pack_afocal"]
    txt, res, _w = ok(r, "pack_afocal")
    c = REF.pack_afocal
    assert err_of(c)[0] == ""
    compare(res, call_out(c), "mersenne.pack_afocal", soft=soft_pack())
    printed_equal(txt, printed_of(c), "%s\n--- MATLAB\n%s" % (txt, printed_of(c)))
    assert [x["r_body"] for x in res["elts"]] == [x["r_beam"] for x in res["elts"]]   # no aperture realized


# ---- H6: a lost field, rows over the limit, no overlap, no daylight, lost fields in the report -----------------------
def test_wfe_field_diag_with_a_lost_field():
    """The second field (0.02 rad off) is nearly all lost: MATLAB's table row and its numbers as recorded; the worst
    row and every field of the ladder."""
    txt, res, _e, _w = _run()["wfd_lost"]
    c = REF.wfd_lost
    assert err_of(c)[0] == ""
    compare(res, call_out(c), "tma_fp.wfd_lost", soft=soft_wfd())
    printed_equal(txt, printed_of(c), "%s\n--- MATLAB\n%s" % (txt, printed_of(c)))


def test_aoi_report_with_rows_over_the_limit():
    txt, res, _e, _w = _run()["aoi_tight"]
    c = REF.aoi_tight
    assert err_of(c)[0] == ""
    compare(res, call_out(c), "tma_fold.aoi_tight", soft=soft_aoi())
    printed_equal(txt, printed_of(c), "%s\n--- MATLAB\n%s" % (txt, printed_of(c)))
    assert [x["ok"] for x in res] == [False, False, True, False]
    assert txt.count("** >limit") == 3


def test_fold_station_report_with_no_overlap():
    """Stations outside both legs: no row (MATLAB's empty struct array), the table has no line to print (quiet)."""
    txt, res, err, _w = _run()["fold_overlap"]
    c = REF.fold_overlap
    assert err is None and err_of(c)[0] == ""
    assert res == [] and txt == "" and printed_of(c) == ""
    compare(res, call_out(c), "tma_fp.fold_overlap")


def test_fold_station_report_with_no_daylight():
    """The legs ride the same axis (no field bias): every gap is negative and the report ends with the line that says
    so, naming the mirror."""
    txt, res, _e, _w = _run()["fold_nodaylight"]
    c = REF.fold_nodaylight
    assert err_of(c)[0] == ""
    compare(res, call_out(c), "tma.fold_nodaylight", soft=soft_rays("z", "c_in", "hw_in", "c_out", "hw_out", "gap"))
    printed_equal(txt, printed_of(c), "%s\n--- MATLAB\n%s" % (txt, printed_of(c)))
    assert all(x["gap"] < 0 for x in res) and len(res) == 12
    assert txt.rstrip("\n").endswith("pulls the exit pupil behind the primary).")
    assert "NO daylight at any station: increase the field bias and/or move M3 back" in txt


def test_design_report_with_lost_fields():
    """A ring of 40 arcmin whose fields are partly lost: MATLAB's rows and the Strehl column, as recorded; the printed
    AOI table and the report text equal.  Not reached here: the all-lost row with NaN in the table (every Strehl of
    this record is finite, as the test asserts); that row is tested by hand in
    `test_d6h1_reports.test_design_report_row_with_every_field_lost_prints_nan`."""
    res = check_dr(_run()["dr_lost"], REF.dr_lost, "tma_fp.dr_lost")
    assert res["rings_arcmin"].tolist() == [0.0, 0.5, 40.0] and np.all(np.isfinite(res["strehl"]))
    assert "40.00' ring" in res["text"]
