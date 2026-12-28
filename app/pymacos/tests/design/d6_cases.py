"""Readers of the known answers of step D6 (ref/d6/d6_helpers.mat, made by ref/d6/export_d6_helpers.m) and a
comparer of a Python result against a MATLAB one, shared by the tests of the parts of D6.

A recorded "call" is a struct: `.out` (the outputs), `.printed` (the text it printed), `.err` (MATLAB's error
identifier, empty if none), `.msg`; and, where the first output is a Telescope, `.state` and `.w`.  The calls of
one `REF.rep_<telescope>` were made in order on ONE object."""
import os

import numpy as np
import scipy.io

from d5_cases import Diff, measure, measuring, strict

REFDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref", "d6")

_REF = {}

# The bounds of the numbers the detector's place enters, from the call of `align_focal_plane` on: tests/align_bounds.py
from align_bounds import ATOL_AFTER_ALIGN, RTOL_AFTER_ALIGN, atol_after_align  # noqa: E402,F401
from align_bounds import (ATOL_FP_TILT_DEG, ATOL_PV_WAVES, ATOL_RAY_LENGTH_M, ATOL_RMS_WAVES,  # noqa: E402,F401
                          ATOL_STREHL_RAYS, RTOL_PV_RING, RTOL_RAY_LENGTH, RTOL_WAVE)


# The bounds of the numbers MATLAB and Python make in another order (measured 2026-12-26 on this machine; the
# largest differences seen are printed by the last test of each file with -s).  Each is the smallest of 1, 2, 5 x 10^k
# at least ten times the largest difference, EXCEPT the two that are tighter (the margin over the largest difference
# measured, from the numbers beside each bound): RTOL_LASTBIT, 3.6 (1e-13 over 2.8e-14), and ATOL_Z56, 4.7 (2e-18 over
# 4.3e-19).  The zero bounds are exact (an equality), and ATOL_RAYS has no measurement behind it (another machine's
# engine).  The cause: the fits of `wfe_field_diag` (`pymacos.design.mlab.lsq`: a least-squares solve of a long matrix is not
# reproduced to the last bit).
RTOL_LASTBIT = 1e-13       # rms_focus, rms_astig, pv_focus, pv_astig: largest 5.6e-15, 5.6e-15, 2.7e-14, 2.8e-14 (LSQ)
RTOL_RMS_TILT = 5e-15      # largest 2.7e-16 (LSQ)
RTOL_PV_TILT = 1e-14       # largest 6.5e-16 (LSQ)
RTOL_Z4 = 5e-14            # largest 3.2e-15 (LSQ)
ATOL_Z56 = 2e-18           # m: z56 is a rounding residue; largest 4.3e-19 (LSQ)
RTOL_HYPOT = 0.0           # r_body, r_beam of packaging_report: `mlmath.hypot` (fdlibm, MATLAB's), equal (was 5e-15)
ATOL_AOI_DEG = 0.0         # deg: the angles of incidence, `mlmath.acosd`, equal (was 3e-14)
ATOL_RAYS = 1e-9           # another machine: the engine's rays differ


def load_ref_helpers2():
    """REF of ref/d6/d6_helpers2.mat (made by part 2 of export_d6_helpers.m: the branches the first record does not
    reach), as `load_ref_helpers` reads the first."""
    if "part2" not in _REF:
        _REF["part2"] = scipy.io.loadmat(os.path.join(REFDIR, "d6_helpers2.mat"), squeeze_me=True,
                                         struct_as_record=False)["REF"]
    return _REF["part2"]


def load_ref_helpers(squeeze_me=True):
    """REF of ref/d6/d6_helpers.mat as scipy gives it (struct_as_record=False), read once."""
    if squeeze_me not in _REF:
        _REF[squeeze_me] = scipy.io.loadmat(os.path.join(REFDIR, "d6_helpers.mat"), squeeze_me=squeeze_me,
                                            struct_as_record=False)["REF"]
    return _REF[squeeze_me]


def call_out(call, i=0, nout=1):
    """The `i`-th output (0-based) of a recorded call made with `nout` outputs.  scipy unwraps a cell of ONE
    output, so with `nout == 1` the output is `call.out` itself."""
    if nout == 1:
        assert i == 0
        return call.out
    return call.out[i]


def is_struct(v):
    return isinstance(v, scipy.io.matlab.mat_struct)


def err_of(call):
    """The call's error identifier ('' if none) and message."""
    e = call.err
    m = call.msg
    return ("" if np.size(e) == 0 else str(e)), ("" if np.size(m) == 0 else str(m))


def printed_of(call):
    """The text the call printed ('' if nothing)."""
    return "" if np.size(call.printed) == 0 else str(call.printed)


def to_py(ref, like):
    """A MATLAB value as scipy gives it, in the form of the Python value `like` (rule 1 of SPEC D6 H): a struct
    is a dict, a struct array a list of dicts, a vector or matrix an array of `like`'s shape, a logical a bool.
    A value that cannot be made so is returned unchanged (the comparison then reports it)."""
    if isinstance(like, dict):
        if not is_struct(ref):
            return ref
        return {k: to_py(getattr(ref, k), like[k]) if k in like else getattr(ref, k) for k in ref._fieldnames}
    if isinstance(like, list):
        if is_struct(ref):
            if list(ref._fieldnames) == ["xx_empty_struct"]:
                return []                                  # MATLAB's empty struct array, as the export records it
            ref = [ref]
        elif isinstance(ref, np.ndarray) and ref.dtype == object:
            ref = list(ref.reshape(-1))
        elif isinstance(ref, np.ndarray) and ref.size == 0:
            ref = []
        elif isinstance(ref, str) and len(like) == 1 and isinstance(like[0], str):
            ref = [ref]                                    # a cell of ONE text, which `squeeze_me` makes a text
        else:
            return ref
        if len(ref) != len(like):
            return ref
        return [to_py(r, l) for r, l in zip(ref, like)]
    if isinstance(like, bool):
        return bool(ref) if np.size(ref) == 1 else ref
    if isinstance(like, str):
        return "" if np.size(ref) == 0 else str(ref)
    if isinstance(like, int):
        return int(ref) if np.size(ref) == 1 else ref
    if isinstance(like, float):
        return float(ref) if np.size(ref) == 1 else ref
    if isinstance(like, np.ndarray):
        a = np.asarray(ref)
        if a.dtype.kind in "biuf" and a.size == like.size:
            return a.astype(like.dtype).reshape(like.shape)
        return ref
    return ref


SEEN = {}          # label -> (largest absolute, largest relative difference) of the numbers compared with a tolerance


def seen_or_skip(seen, key):
    """`seen[key]`.  The `test_zz*` tests report what the other tests of their file compared (the comparisons depend on
    the engine's state the earlier tests leave).  Run alone (`-k zz`) NOTHING was compared in this process and the
    test is skipped with that reason; once anything was compared, a key that is missing is an error: that field's
    comparison never ran."""
    import pytest
    if not seen:
        pytest.skip("nothing was compared in this process: run the file's other tests first")
    assert key in seen, "%r was never compared (%d other labels were)" % (key, len(seen))
    return seen[key]
_CALL = [""]       # the call being compared ("dr", "dr_align", ...): the part of `compare`'s label after the telescope


def _soft(a, b, rtol, atol, label, larger=False):
    """Numbers `a` against `b`: `|a - b| <= atol + rtol * |b|` (`larger`: `rtol * max(|a|, |b|)`), NaNs in the same
    places, an equal infinity equal.  Records the largest differences in SEEN[label] (label = telescope, call and field).  Returns '' or the
    first failure."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.shape != b.shape:
        return "%s: shape %s vs %s" % (label, a.shape, b.shape)
    if not np.array_equal(np.isnan(a), np.isnan(b)):
        return "%s: NaNs are not in the same places" % label
    ok = ~np.isnan(a)
    a, b = a[ok], b[ok]
    with np.errstate(invalid="ignore"):
        d = np.where(a == b, 0.0, np.abs(a - b))
        sc = np.maximum(np.abs(a), np.abs(b)) if larger else np.abs(b)
        rel = np.where(sc != 0, d / np.where(sc != 0, sc, 1.0), d)
    old = SEEN.get(label, (0.0, 0.0))
    SEEN[label] = (max(old[0], float(d.max()) if d.size else 0.0), max(old[1], float(rel.max()) if d.size else 0.0))
    if measuring():
        measure(label, a, b, bound=float(np.max(atol + rtol * sc)) if d.size else float(atol))
        return ""
    bad = d > atol + rtol * sc
    if np.any(bad):
        i = int(np.argmax(bad))
        return "%s: %r vs %r (abs %.3g, rel %.3g; allowed rel %g abs %g)" % (label, a[i], b[i], d[i], rel[i], rtol, atol)
    return ""


def _walk(py, ref, path, soft, tol, errs):
    if isinstance(py, dict) and isinstance(ref, dict):
        for k in sorted(set(py) | set(ref)):
            p = path + "." + k if path else k
            if k not in py:
                errs.append("%s: missing in the first" % p)
            elif k not in ref:
                errs.append("%s: missing in the second" % p)
            elif p in soft or k in soft:
                key = p if p in soft else k                    # a path ("aoi[2].aoi_chief_deg") or a bare name
                lab = _CALL[0] + ("" if p.startswith("[") else ".") + p
                if callable(soft[key]):                        # a rule of its own: f(python, matlab, label, dicts)
                    e = soft[key](py[k], ref[k], lab, py, ref)
                else:
                    e = _soft(py[k], ref[k], soft[key][0], soft[key][1], lab,
                              larger=len(soft[key]) > 2 and soft[key][2] == "larger")
                if e:
                    errs.append(path + ": " + e if path else e)
            else:
                _walk(py[k], ref[k], p, soft, tol, errs)
    elif isinstance(py, list) and isinstance(ref, list) and len(py) == len(ref):
        for i, (a, b) in enumerate(zip(py, ref)):
            _walk(a, b, "%s[%d]" % (path, i), soft, tol, errs)
    else:
        errs.extend("%s%s" % (path, o) if o.startswith(("[", ".")) else "%s: %s" % (path, o)
                    for o in Diff(py, ref, tol=tol, label=_CALL[0] + ("." + path if path else "")).out)


def compare(py, ref, label, soft=None, tol=0):
    """A Python result against a MATLAB one: equal (`Diff`, tolerance `tol`, 0 by default) after `to_py`, except the
    numbers under the keys of `soft` ({key or path: (rtol, atol) or (rtol, atol, "larger")}; a path is like
    "aoi[2].aoi_chief_deg"; "larger": the relative part is of the larger magnitude of the two), which are compared
    with `_soft`.
    Raises AssertionError listing the first differences."""
    errs = []
    _CALL[0] = label                                           # the log is keyed by telescope, call and field
    _walk(py, to_py(ref, py), "", soft or {}, tol, errs)
    assert errs == [], "%s: %s" % (label, errs[:6])


def printed_equal(py, ml, msg, label="printed text"):
    """A printed text equal to MATLAB's, as the tests always held it (equal, with `msg` as the failure message); in the
    measurement mode (PYDESIGN_MEASURE) the lines that differ are written (kind `text`) and the test goes on."""
    if measuring() and py != ml:
        from d5_cases import measure_lines
        measure_lines(py.split("\n"), ml.split("\n"), label)      # written; then judged as outside the mode
    assert py == ml, msg


def after_align(*names):
    """The soft entries of the numbers the detector's place enters (see RTOL_AFTER_ALIGN)."""
    return {n: (RTOL_AFTER_ALIGN, atol_after_align(n), "larger") for n in names}


# ---- the soft keys of the first record (part H1), shared with the tests of part 2 ----------------------------------
def soft_wfd():
    if not strict():
        # another machine: the rays differ, and a wavefront number of a given design by ATOL_RMS_WAVES (an rms) and
        # ATOL_PV_WAVES (a peak to valley) at most, the causes of tests/align_bounds.py; the fit's z4 and z56 as before
        s = {k: (ATOL_RAYS, ATOL_RAYS) for k in ("z4", "z56")}
        s.update({k: (float(RTOL_WAVE), float(ATOL_RMS_WAVES)) for k in ("rms_raw", "rms_tilt", "rms_focus", "rms_astig")})
        s.update({k: (float(RTOL_WAVE), float(ATOL_PV_WAVES)) for k in ("pv_raw", "pv_tilt", "pv_focus", "pv_astig")})
        return s
    s = {k: (RTOL_LASTBIT, 0.0) for k in ("rms_focus", "rms_astig", "pv_focus", "pv_astig")}
    s.update({"rms_tilt": (RTOL_RMS_TILT, 0.0), "pv_tilt": (RTOL_PV_TILT, 0.0), "z4": (RTOL_Z4, 0.0)})
    s["z56"] = (RTOL_LASTBIT, ATOL_Z56)
    return s


def soft_aoi():
    if not strict():
        return {k: (ATOL_RAYS, ATOL_RAYS) for k in ("aoi_chief_deg", "aoi_min_deg", "aoi_max_deg",
                                                    "aoi_spread_deg")}
    return {k: (0.0, ATOL_AOI_DEG) for k in ("aoi_chief_deg", "aoi_min_deg", "aoi_max_deg", "aoi_spread_deg")}


def ring_pv(a, b, label, py, ref):
    """`wfe_pv_raw`, `wfe_pv_tilt` of `design_report` on another machine, row by row (`rings_arcmin` says the ring of
    each): a row of ring 0 (the field's own) within ATOL_PV_WAVES, as the rows of `wfe_field_diag`; a row of a ring
    passes if it is within RTOL_PV_RING of MATLAB's value OR within ATOL_PV_WAVES absolute (lead's ruling 2026-12-27: a
    peak to valley that differs by less than the ray-noise bound is not a failure, whatever its ratio).  The peak to valley of a ring is the one of the field of the largest rms, and two fields of rms equal
    to 5e-11 relative swap places (cause 3 of align_bounds.py): their peak to valley differ, whatever the rays are."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.shape != b.shape:
        return "%s: shape %s vs %s" % (label, a.shape, b.shape)
    if not np.array_equal(np.isnan(a), np.isnan(b)):
        return "%s: NaNs are not in the same places" % label
    rings = np.asarray(ref["rings_arcmin"], dtype=float).reshape(-1)
    if rings.shape != a.shape:
        return "%s: %d rows, %d rings" % (label, a.size, rings.size)
    ok = ~np.isnan(a)
    d = np.where(a == b, 0.0, np.abs(np.where(ok, a, 0.0) - np.where(ok, b, 0.0)))
    rel = float(RTOL_WAVE) * np.abs(b)                        # the relative term of every wavefront bound
    lim = np.where(rings == 0, float(ATOL_PV_WAVES) + rel,
                   np.maximum(float(ATOL_PV_WAVES) + rel, float(RTOL_PV_RING) * np.abs(b)))
    old = SEEN.get(label, (0.0, 0.0))
    SEEN[label] = (max(old[0], float(d[ok].max()) if ok.any() else 0.0), old[1])
    if measuring():
        measure(label, a, b, bound=float(np.max(lim)))
        return ""
    bad = ok & (d > lim)
    if bad.any():
        i = int(np.argmax(np.where(bad, d, 0.0)))
        return "%s: row %d (ring %g): %r vs %r (abs %.3g; allowed %.3g)" % (label, i, rings[i], a[i], b[i], d[i], lim[i])
    return ""


def soft_pack():
    if not strict():
        return {k: (ATOL_RAYS, ATOL_RAYS) for k in ("shroud_radius_m", "shroud_over_D", "length_m", "r_body",
                                                    "r_beam")}
    return {k: (RTOL_HYPOT, 0.0) for k in ("r_body", "r_beam")}                   # the shroud numbers: equal


def soft_rays(*keys):
    return {k: (ATOL_RAYS, ATOL_RAYS) for k in keys} if not strict() else {}


