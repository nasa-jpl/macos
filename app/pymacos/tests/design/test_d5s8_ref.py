"""Step D5, slice 8: check_clipping, set_offaxis and align_focal_plane of Telescope against MATLAB's stored answers
(ref/d5/d5_offaxis.mat, made by ref/d5/export_d5_offaxis.m).

All cases run in this process.  The engine's DRAW fans (what check_clipping reads) hold as many rays as the
engine's model size says, and `build` puts the engine at the telescope's own model size, in MATLAB and here.  The
export's clip cases (and its `afp` cases) ran with the engine at 128, because `check_clipping` does not
initialize the engine when a deck is loaded and the case before each one was a telescope of model size 128; so
`_run_clip` and `_run_afp` build a 128 telescope first (65 rays in the fans, the Mersenne pair's too, whose own
model size is 256).  Tolerance: ATOL_OFFAXIS of d5_cases (1e-11).
`a14_collinear` (fields on one line) is refused before the fit, by `macos:design:Telescope:align_fp:fieldsCollinear`
(the library of 2026-12-27; before it MATLAB turned the detector 90 degrees without a word)."""
import contextlib
import io
import os
import sys
import warnings

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
from where import SRC  # noqa: E402
PYDIR = SRC
for _p in (PYDIR, HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from d5_cases import (ALL_CASES, ATOL_AFP_PSI, ATOL_AFP_TILT_DEG, ATOL_OFFAXIS, ATOL_PUPIL, kwargs_of, load_ref_offaxis, ml_str, near,  # noqa: E402
                      snap_txt, state_equal_txt, text_equal_near)
from pymacos.design import session  # noqa: E402
from pymacos.design.errors import DesignError, DesignWarning  # noqa: E402
from pymacos.design.telescope import specio  # noqa: E402

pytestmark = pytest.mark.needs_macos

REF = load_ref_offaxis()
CLIP = list(REF.clip._fieldnames)
OFF = list(REF.off._fieldnames)
AFP = list(REF.afp._fieldnames)


def _last_id(w):
    ids = [str(x.message.identifier) for x in w if isinstance(x.message, DesignWarning)]
    return ids[-1] if ids else ""


# ---- what the cases run -------------------------------------------------------------------------------
def _run_clip(key):
    R = getattr(REF.clip, key)
    # The engine's size when MATLAB ran this case: 128.  check_clipping does not initialize the engine when a deck
    # is loaded, and the export's case before each one was a telescope of model size 128; that decides the number
    # of rays in the drawn fans (65), for the Mersenne pair too, whose own model size is 256.  The two last calls
    # of a clip case (`build('', check=True)`) put the engine at the telescope's own size, in MATLAB and here.
    ALL_CASES["tma_fp"]().build()
    t = ALL_CASES[str(R.base)]()
    if ml_str(R.prep) == "pupil":
        t.build()
        t.add_pupil()
    o = {}
    o["rep"] = t.check_clipping(quiet=True)
    o["state"] = snap_txt(t)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        t.check_clipping()
    o["printed"] = buf.getvalue()
    o["rep_tol"] = t.check_clipping(noload=True, quiet=True, tol=1e-3)
    nE = len(t.spec["elt"])
    m = session.engine()
    with session.quiet():
        o["byz"] = m.draw_rays("YZ", 0, nE)
        o["bxz"] = m.draw_rays("XZ", 0, nE)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        t.build("", check=True)
    o["check_warn"] = _last_id(w)
    return o


def _run_off(key):
    R = getattr(REF.off, key)
    t = ALL_CASES[str(R.base)]()
    t.build()
    cl = R.clear
    clear = str(cl) if isinstance(cl, str) else [str(x) for x in np.atleast_1d(cl)]
    kw = kwargs_of(R.args)
    o = {}
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try:
            o["d"] = t.set_offaxis(clear, **kw)
        except DesignError as e:
            o["err"] = e.identifier
            return o
    o["err"] = ""
    o["warn"] = _last_id(w)
    o["state"] = snap_txt(t)
    o["rep"] = t.check_clipping(quiet=True)
    W, M, rms = t.wavefront()
    o["w"] = {"W": W, "M": M, "rms": rms}
    return o


class _Lazy(dict):
    def __missing__(self, k):
        kind, key = k
        self[k] = (_run_clip if kind == "clip" else _run_off)(key)
        return self[k]


_CACHE = _Lazy()


def child_runs():
    """The cases of REF.clip and REF.off, each made once, in this process."""
    return _CACHE


# ---- comparison helpers ----------------------------------------------------------------------------------------
def cmp_rep(rep, S, label):
    S = np.atleast_1d(S)
    assert len(rep) == len(S), label
    for r, s in zip(rep, S):
        assert list(r) == ["name", "kind", "ap_r", "foot_r", "margin", "obstructs", "clearance", "ok"] \
            == list(s._fieldnames)
        assert r["name"] == str(s.name) and r["kind"] == str(s.kind), label
        assert type(r["obstructs"]) is int and r["obstructs"] == int(s.obstructs), "%s.%s obstructs" % (label, r["name"])
        assert type(r["ok"]) is bool and r["ok"] == bool(s.ok), label
        for k in ("ap_r", "foot_r", "margin", "clearance"):
            assert type(r[k]) is float
            with np.errstate(invalid="ignore"):
                near(r[k], float(getattr(s, k)), "%s.%s" % (label, k), ATOL_OFFAXIS)


def cmp_fan(b, S, label):
    assert b["nray"] == int(S.nray)
    assert np.array_equal(np.asarray(b["elt"]).astype(int), np.asarray(S.elt).astype(int)), label + ".elt"
    assert np.array_equal(np.asarray(b["nper"]).astype(int), np.asarray(S.nper).astype(int)), label + ".nper"
    near(b["U"], np.asarray(S.U, dtype=float), label + ".U", ATOL_OFFAXIS)
    near(b["V"], np.asarray(S.V, dtype=float), label + ".V", ATOL_OFFAXIS)


def section_paths(spec_ref):
    """Where the engine's footprint centres went: pole and nrm of the sections, and the deck lines of those
    elements."""
    paths, elts = [], {}
    for k, e in enumerate(spec_ref["elt"]):
        if e.get("pole") is not None:
            paths += [(("elt", k, "pole"), ATOL_OFFAXIS), (("elt", k, "nrm"), ATOL_OFFAXIS)]
            elts[k + 1] = ATOL_OFFAXIS
    return paths, elts


# ---- check_clipping --------------------------------------------------------------------------------------------
@pytest.mark.slow
@pytest.mark.parametrize("name", CLIP)
def test_clip_fans_and_report(name):
    o, R = child_runs()[("clip", name)], getattr(REF.clip, name)
    cmp_fan(o["byz"], R.byz, name + ".byz")                 # first: the reading of the binding's fans
    cmp_fan(o["bxz"], R.bxz, name + ".bxz")
    cmp_rep(o["rep"], R.rep, name + ".rep")
    cmp_rep(o["rep_tol"], R.rep_tol, name + ".rep_tol")
    text_equal_near(o["printed"], str(R.printed), name + " printed")
    assert o["check_warn"] == ml_str(R.check_warn)
    state_equal_txt(o["state"], R.state, name + ".state")


def test_clip_what_the_export_holds():
    """Nine of the ten have a body in a beam (the secondary stands in the incoming beam); only sz_tma is clear."""
    clear = [n for n in CLIP if ml_str(getattr(REF.clip, n).check_warn) == ""]
    assert clear == ["sz_tma"]


# ---- set_offaxis -----------------------------------------------------------------------------------------------
@pytest.mark.slow
@pytest.mark.parametrize("name", OFF)
def test_set_offaxis(name):
    o, R = child_runs()[("off", name)], getattr(REF.off, name)
    assert o["err"] == ml_str(R.err)
    assert o["warn"] == ml_str(R.warn)
    assert isinstance(o["d"], float)
    near(o["d"], float(R.d), name + ".d")                   # the bisection's result (rule 7)
    ref = specio.spec_from_matlab(R.state.spec)
    paths, elts = section_paths(ref)
    state_equal_txt(o["state"], R.state, name + ".state", paths, elts)
    cmp_rep(o["rep"], R.rep, name + ".rep")
    W = np.asarray(R.w.W, dtype=float)
    near(o["w"]["W"], W, name + ".w.W", ATOL_PUPIL)
    assert np.array_equal(o["w"]["M"], np.asarray(R.w.M).astype(bool))
    near(o["w"]["rms"], float(R.w.rms), name + ".w.rms", ATOL_PUPIL)


def test_set_offaxis_what_the_export_holds():
    d = {n: float(getattr(REF.off, n).d) for n in OFF if ml_str(getattr(REF.off, n).err) == ""}
    assert d["s01_m2"] == d["s02_all"] == 0.8917236328125
    assert d["s04_none"] == 0.0 and d["s12_decentered"] == 0.03
    assert d["s07_max"] == 0.3 and ml_str(REF.off.s07_max.warn) == "macos:design:Telescope:offaxis:noclear"


# ---- align_focal_plane -----------------------------------------------------------------------------------------
_AFP = {}


def _run_afp(name):
    if name in _AFP:
        return _AFP[name]
    ALL_CASES["tma_fp"]().build()           # the engine at 128, as MATLAB's export had it (no init when a deck is loaded)
    R = getattr(REF.afp, name)
    t = ALL_CASES[str(R.base)]()
    prep = ml_str(R.prep)
    if prep == "pupil":
        t.build()
        t.add_pupil()
    elif prep == "bias":
        t.set_field_bias(20)
    o = {}
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try:
            o["res"] = t.align_focal_plane(**kwargs_of(R.args))
        except DesignError as e:
            o["err"] = e.identifier
            _AFP[name] = o
            return o
    o["err"] = ""
    o["warn"] = _last_id(w)
    o["state"] = snap_txt(t)
    W, M, rms = t.wavefront()
    o["w"] = {"W": W, "M": M, "rms": rms}
    _AFP[name] = o
    return o


AFP_ERR = [n for n in AFP if ml_str(getattr(REF.afp, n).err) != ""]
AFP_OK = [n for n in AFP if n not in AFP_ERR]


@pytest.mark.parametrize("name", AFP_ERR)
def test_afp_refusals(name):
    o, R = _run_afp(name), getattr(REF.afp, name)
    assert o["err"] == ml_str(R.err) != ""


def test_afp_what_the_export_holds():
    assert AFP_ERR == ["a10_pupil", "a12_afocal", "a13_one_field", "a14_collinear"]
    assert ml_str(REF.afp.a14_collinear.err) == "macos:design:Telescope:align_fp:fieldsCollinear"
    assert ml_str(REF.afp.a08_cass.warn) == ml_str(REF.afp.a09_sz.warn) == "macos:design:Telescope:align_fp:collinear"


@pytest.mark.parametrize("name", AFP_OK)
def test_afp_result(name):
    """Every field of the result but psi (the next test): fields, foci, fp_vpt, tilt, defocus, sags, spots, map."""
    o, R = _run_afp(name), getattr(REF.afp, name)
    assert o["err"] == ""
    assert o["warn"] == ml_str(R.warn)
    res, S = o["res"], R.res
    assert list(res) == list(S._fieldnames)
    for k in res:
        if k == "map":
            for kk in res["map"]:
                near(res["map"][kk], np.asarray(getattr(S.map, kk), dtype=float), "%s.map.%s" % (name, kk),
                     ATOL_OFFAXIS)
            continue
        if k in ("psi", "tilt_deg"):
            continue
        assert isinstance(res[k], (float, np.ndarray)), k
        near(res[k], np.asarray(getattr(S, k), dtype=float), "%s.%s" % (name, k), ATOL_OFFAXIS)


@pytest.mark.parametrize("name", AFP_OK)
def test_afp_psi(name):
    """The plane's normal.  It is the third singular vector of the foci about their centre; the singular values are
    8e-4, 8e-4 and 4e-8 (a01), so a difference of 1e-13 m in a focus is 1e-10 in the normal's small components."""
    o, R = _run_afp(name), getattr(REF.afp, name)
    a, b = o["res"]["psi"], np.asarray(R.res.psi, dtype=float)
    print("%s psi: largest difference %.3g" % (name, float(np.max(np.abs(a - b)))))
    near(a, b, name + ".psi", ATOL_AFP_PSI)


@pytest.mark.parametrize("name", AFP_OK)
def test_afp_tilt(name):
    """tilt_deg = acosd(|n . chief|): the angle of a plane tilted by a few 1e-11 rad, from a cosine that is 1 to
    1e-16: its value is the rounding of the cosine (8e-7 degrees at a15_hole), not the tilt."""
    o, R = _run_afp(name), getattr(REF.afp, name)
    a, b = o["res"]["tilt_deg"], float(R.res.tilt_deg)
    print("%s tilt_deg: python %.6g, matlab %.6g" % (name, a, b))
    near(a, b, name + ".tilt_deg", ATOL_AFP_TILT_DEG)


@pytest.mark.parametrize("name", AFP_OK)
def test_afp_state(name):
    o, R = _run_afp(name), getattr(REF.afp, name)
    ref = specio.spec_from_matlab(R.state.spec)
    fk = max(i for i, e in enumerate(ref["elt"]) if e["kind"] == "FocalPlane")
    snp = o["state"]
    state_equal_txt(snp, R.state, name + ".state",
                    [(("elt", fk, "Vpt"), ATOL_OFFAXIS), (("elt", fk, "psi"), ATOL_AFP_PSI)], {fk + 1: ATOL_AFP_PSI})


def test_afp_a14_collinear_is_refused_before_the_fit():
    """Fields on one line: refused by name, before any trace (was: the detector turned 90 degrees, no warning)."""
    o, R = _run_afp("a14_collinear"), REF.afp.a14_collinear
    assert o["err"] == ml_str(R.err) == "macos:design:Telescope:align_fp:fieldsCollinear"
    assert "res" not in o and "state" not in o and "w" not in o
    assert "res" not in R._fieldnames and "state" not in R._fieldnames


@pytest.mark.parametrize("name", AFP_OK)
def test_afp_wavefront(name):
    """The wavefront of the design after the call."""
    o, R = _run_afp(name), getattr(REF.afp, name)
    tol = ATOL_PUPIL
    near(o["w"]["W"], np.asarray(R.w.W, dtype=float), name + ".w.W", tol)
    assert np.array_equal(o["w"]["M"], np.asarray(R.w.M).astype(bool))
    near(o["w"]["rms"], float(R.w.rms), name + ".w.rms", tol)


# ---- the largest differences seen (print with -s) --------------------------------------------------------------
def test_zz_table_of_differences():
    by = {}
    for label, (a, r) in near.seen.items():
        q = label.split(".", 1)[1] if "." in label else label
        x = by.get(q, (0.0, 0.0))
        by[q] = (max(x[0], a), max(x[1], r))
    for q in sorted(by):
        print("DIFF %-34s abs %.3g  rel %.3g" % (q, by[q][0], by[q][1]))
    assert ATOL_OFFAXIS == 1e-11 and ATOL_OFFAXIS.strict == 0.0
