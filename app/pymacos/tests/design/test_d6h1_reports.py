"""Step D6, part H1: `wfe_field_diag`, `aoi_report`, `packaging_report`, `fold_station_report` (pymacos.design.reports) and
`field_zone_lmon` (pymacos.design.fieldzone) against MATLAB's stored answers (ref/d6/d6_helpers.mat), and by hand where the
record does not reach.

For each of the six telescopes of `REF.rep_<telescope>` the calls are made ONCE, in the order of
ref/d6/export_d6_helpers.m on ONE object (the engine's state carries from call to call): wfd, wfd_opt, aoi, aoi_opt,
pack, lz, lz_foot, fold, fold_m2, fold_z, fold_bad, with the states recorded between them.  Every output field, every
printed text (equal), every recorded error and every state (spec and deck text) is compared.

Tolerances.  Everything is compared at 0 on this machine (`d5_cases.strict()`) EXCEPT the numbers below, whose last
bits MATLAB and Python make in another order (measured 2026-12-26 on this machine; the largest differences seen are
printed by the last test with -s):
- the fits of `wfe_field_diag` (`pymacos.design.mlab.lsq`, MATLAB's backslash to a few last bits; a long matrix is
  not reproduced to the last one): measured largest relative differences rms_tilt 2.7e-16, pv_tilt 6.5e-16, z4 3.2e-15
  (RTOL_RMS_TILT, RTOL_PV_TILT, RTOL_Z4: ten times that or more); rms_focus 5.2e-15, rms_astig 5.6e-15, pv_focus
  2.7e-14, pv_astig 2.8e-14 (RTOL_LASTBIT, 1e-13: the margin there is 3.5 to 19).  `rms_raw` and `pv_raw` (no fit)
  are equal.
- z56 of the fit: the coefficients are zero to rounding on most telescopes (1e-15 m), so a relative bound means
  nothing; largest absolute difference 4.3e-19 m.  ATOL_Z56 stays at its floor (margin 4.6).
- the AOI numbers: MATLAB's `acosd` and the libm `acos` differ by one unit in the last place of an angle near 180
  degrees (1.4e-14 deg); largest absolute difference 1.42e-14 deg.  ATOL_AOI_DEG stays (margin 2.1).  (A relative
  bound does not fit: the smallest angles are 0.01 deg.)
- `packaging_report`'s r_beam and r_body: `hypot(x, y)` of two numbers (not reproducible); largest relative
  difference 2.2e-16 (RTOL_HYPOT).  The shroud numbers are equal.
On a machine whose engine is not MATLAB's bit for bit every ray-made number is compared at ATOL_RAYS."""
import contextlib
import io
import math
import warnings

import numpy as np
import pytest

from d5_cases import ALL_CASES, snap_txt, state_equal_txt, strict
from d6_cases import (ATOL_AOI_DEG, ATOL_RAY_LENGTH_M, ATOL_RAYS, ATOL_Z56, RTOL_HYPOT, RTOL_LASTBIT, RTOL_PV_TILT,
                      RTOL_RAY_LENGTH, RTOL_RMS_TILT, RTOL_Z4, SEEN, _soft, call_out, compare, err_of, load_ref_helpers,
                      printed_equal, printed_of, seen_or_skip, to_py)
from d6_cases import soft_aoi as _soft_aoi, soft_pack as _soft_pack, soft_rays as _soft_rays, soft_wfd as _soft_wfd
from pymacos.design import session
from pymacos.design.errors import DesignError
from pymacos.design.fieldzone import field_zone_lmon
from pymacos.design.reports import aoi_report, design_report, fold_station_report, packaging_report, wfe_field_diag

pytestmark = [pytest.mark.needs_macos]

NAMES = ["tma_fp", "sz_tma", "cass", "tma_bias_decenter", "tma_fold", "four_mirror"]
REF = load_ref_helpers()
_RUNS = {}


def _printed(f):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        r = f()
    return buf.getvalue(), r


def _call(f):
    """(printed text, result or None, DesignError or None)."""
    try:
        txt, r = _printed(f)
        return txt, r, None
    except DesignError as e:
        return "", None, e


def _run(name):
    """The calls of `rep_<name>` that part H1 owns, in the export's order, on one object."""
    o = {}
    t = ALL_CASES[name]()
    session.macos(t.spec["model_size"])                         # the telescope's own size, as MATLAB's build does
    t.build()
    r = getattr(REF, "rep_" + name)
    F3 = np.asarray(REF.F3, dtype=float)
    ring = np.asarray(REF.ring, dtype=float)
    mir = [int(v) for v in np.atleast_1d(r.mir)]
    o["mir"] = mir
    o["state0"] = snap_txt(t)
    o["wfd"] = _call(lambda: wfe_field_diag(t, F3))
    o["wfd_opt"] = _call(lambda: wfe_field_diag(t, ring, lambda_=2e-6, quiet=True))
    o["state_wfd"] = snap_txt(t)
    o["aoi"] = _call(lambda: aoi_report(t))
    o["aoi_opt"] = _call(lambda: aoi_report(t, fields=F3[1:], limit_deg=5, quiet=True))
    o["state_aoi"] = snap_txt(t)
    o["pack"] = _call(lambda: packaging_report(t))
    o["lz"] = _call(lambda: field_zone_lmon(t, mir, F3[1:]))
    o["lz_foot"] = _call(lambda: field_zone_lmon(t, mir[1], np.zeros((0, 2)), margin=1))
    o["state_lz"] = snap_txt(t)
    o["fold"] = _call(lambda: fold_station_report(t))
    o["fold_m2"] = _call(lambda: fold_station_report(t, mirror="M2", quiet=True, noload=True))
    if hasattr(r, "fold_z"):
        Z = np.atleast_1d(np.asarray(r.fold_zlist, dtype=float))
        o["fold_z"] = _call(lambda: fold_station_report(t, z=Z, quiet=True))
    o["fold_bad"] = _call(lambda: fold_station_report(t, mirror="NoSuch", quiet=True))
    o["state_fold"] = snap_txt(t)
    return o


def run(name):
    if name not in _RUNS:
        _RUNS[name] = _run(name)
    return _RUNS[name]


def _ok(o, key):
    txt, res, err = o[key]
    assert err is None, "%s raised %s: %s" % (key, err.identifier, err)
    return txt, res


# --- the recorded calls --------------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", NAMES)
def test_wfe_field_diag(name):
    o, r = run(name), getattr(REF, "rep_" + name)
    for key in ("wfd", "wfd_opt"):
        txt, res = _ok(o, key)
        c = getattr(r, key)
        assert err_of(c)[0] == ""
        compare(res, call_out(c), name + "." + key, soft=_soft_wfd())
        if key == "wfd":
            printed_equal(txt, printed_of(c), "%s.wfd printed text\n%s\n--- MATLAB\n%s" % (name, txt, printed_of(c)))
        else:
            assert txt == "" and printed_of(c) == ""
    state_equal_txt(o["state_wfd"], r.state_wfd, name + ".state_wfd")


@pytest.mark.parametrize("name", NAMES)
def test_aoi_report(name):
    o, r = run(name), getattr(REF, "rep_" + name)
    for key in ("aoi", "aoi_opt"):
        txt, res = _ok(o, key)
        c = getattr(r, key)
        assert err_of(c)[0] == ""
        compare(res, call_out(c), name + "." + key, soft=_soft_aoi())
        if key == "aoi":
            printed_equal(txt, printed_of(c), "%s.aoi printed text\n%s\n--- MATLAB\n%s" % (name, txt, printed_of(c)))
        else:
            assert txt == ""
    state_equal_txt(o["state_aoi"], r.state_aoi, name + ".state_aoi")


@pytest.mark.parametrize("name", NAMES)
def test_packaging_report(name):
    o, r = run(name), getattr(REF, "rep_" + name)
    txt, res = _ok(o, "pack")
    assert err_of(r.pack)[0] == ""
    compare(res, call_out(r.pack), name + ".pack", soft=_soft_pack())
    printed_equal(txt, printed_of(r.pack), "%s.pack printed text\n%s\n--- MATLAB\n%s" % (name, txt, printed_of(r.pack)))


@pytest.mark.parametrize("name", NAMES)
def test_field_zone_lmon(name):
    o, r = run(name), getattr(REF, "rep_" + name)
    for key in ("lz", "lz_foot"):
        txt, res = _ok(o, key)
        c = getattr(r, key)
        assert err_of(c)[0] == ""
        assert txt == "" and printed_of(c) == ""
        assert isinstance(res, np.ndarray) and res.ndim == 1
        if strict():
            compare(res, call_out(c), name + "." + key, soft=_soft_rays("lz"))
        else:      # the zone radii are made of the rays (cause 1 of align_bounds.py): relative, with a floor in metres
            e = _soft(res, to_py(call_out(c), res), float(RTOL_RAY_LENGTH), float(ATOL_RAY_LENGTH_M),
                      "%s.%s" % (name, key))
            assert e == "", e
        assert res.shape == (len(o["mir"]),) if key == "lz" else res.shape == (1,)
    state_equal_txt(o["state_lz"], r.state_lz, name + ".state_lz")


@pytest.mark.parametrize("name", NAMES)
def test_fold_station_report(name):
    o, r = run(name), getattr(REF, "rep_" + name)
    keys = ["fold", "fold_m2"] + (["fold_z"] if "fold_z" in o else [])
    assert ("fold_z" in o) == hasattr(r, "fold_z")
    for key in keys:
        txt, res = _ok(o, key)
        c = getattr(r, key)
        assert err_of(c)[0] == ""
        compare(res, call_out(c), name + "." + key,
                soft=_soft_rays("z", "c_in", "hw_in", "c_out", "hw_out", "gap"))
        if key == "fold":
            printed_equal(txt, printed_of(c), "%s.fold printed text\n%s\n--- MATLAB\n%s" % (name, txt, printed_of(c)))
        else:
            assert txt == ""
    # the recorded error
    txt, res, err = o["fold_bad"]
    ident, msg = err_of(r.fold_bad)
    assert ident == "macos:design:fold_station_report:mirror"
    assert err is not None and err.identifier == ident and str(err) == msg
    state_equal_txt(o["state_fold"], r.state_fold, name + ".state_fold")


def test_state0():
    for name in NAMES:
        state_equal_txt(run(name)["state0"], getattr(REF, "rep_" + name).state0, name + ".state0")


def test_tma_fold_has_no_station():
    """The record's one empty answer: the folded TMA's last powered mirror has legs that never cross (MATLAB's
    empty struct array, recorded as a struct with the one field xx_empty_struct): an empty list, with the table's
    last line."""
    o = run("tma_fold")
    txt, res = _ok(o, "fold")
    assert res == []
    assert txt.endswith("  (no station where both legs cross -- widen 'z')\n")


# (`.pack_real` follows `.dr`, `.align`, `.dr_align` in the recorded order on the one object: its test is
# `test_d6h3_design_report.test_pack_real`, which makes those calls first.)


# --- by hand: what the record does not reach ----------------------------------------------------------------------
class _Stub:
    """A design as `wfe_field_diag` reads it: a wavefront per field and a wavelength."""

    def __init__(self, maps):
        self.spec = {"wavelength": 5e-7}
        self.maps = maps
        self.asked = []

    def wavefront(self, *, field=None, remove="tilt"):
        self.asked.append(np.array(field))
        W, M = self.maps[len(self.asked) - 1]
        return W, M, 0.0


def _grid_map(n=9, piston=2e-8, a=3e-8, b=-1e-8, d=1e-7, z5=4e-8, z6=-2e-8):
    """A wavefront on an n x n grid made of exactly the fit's terms in the fit's own normalization: x = X / sqrt 2
    (the grid's mean is 0 and its largest radius sqrt 2)."""
    X, Y = np.meshgrid(np.linspace(-1, 1, n), np.linspace(-1, 1, n))
    x, y = X / math.sqrt(2), Y / math.sqrt(2)
    W = piston + a * x + b * y + d * (2 * (x ** 2 + y ** 2) - 1) + z5 * (x ** 2 - y ** 2) + z6 * 2 * x * y
    return W, np.ones((n, n), dtype=bool), (x, y)


def test_wfd_known_coefficients_and_nan_field():
    """A map made of piston, tilt, defocus and astigmatism with known coefficients: the fit gives them back, each
    rung of the ladder removes exactly its terms (rms_tilt is the std of the defocus + astigmatism terms, rms_astig
    is rounding), pv_raw is max - min.  A second field with 3 lit samples is NaN in every number and the printed
    table has the NaN row; the worst row skips it."""
    d, z5, z6 = 1e-7, 4e-8, -2e-8
    W, M, (x, y) = _grid_map(d=d, z5=z5, z6=z6)
    Mbad = np.zeros_like(M)
    Mbad[0, :3] = True
    st = _Stub([(W, M), (W, Mbad)])
    F = np.array([[1e-4, 2e-4], [0.0, 0.0]])
    txt, diag = _printed(lambda: wfe_field_diag(st, F))
    lam = 5e-7
    assert diag["lambda"] == lam
    np.testing.assert_array_equal(diag["fields"], F)
    assert [list(a) for a in st.asked] == [[1e-4, 2e-4], [0.0, 0.0]]       # one read per field, as asked
    assert abs(diag["z4"][0] - d) < 1e-12 * d
    assert abs(diag["z56"][0, 0] - z5) < 1e-12 * z5 and abs(diag["z56"][0, 1] - z6) < 1e-12 * abs(z6)
    quad = d * (2 * (x ** 2 + y ** 2) - 1) + z5 * (x ** 2 - y ** 2) + z6 * 2 * x * y
    # raw: piston removed only (std); after tilt the same (the tilt of this map is exactly its linear term)
    assert abs(diag["rms_raw"][0] * lam - np.std(W, ddof=1)) < 1e-12 * 1e-7
    assert abs(diag["rms_tilt"][0] * lam - np.std(quad, ddof=1)) < 1e-12 * 1e-7
    ast = z5 * (x ** 2 - y ** 2) + z6 * 2 * x * y
    assert abs(diag["rms_focus"][0] * lam - np.std(ast, ddof=1)) < 1e-12 * 1e-7
    assert abs(diag["rms_astig"][0]) < 1e-12 * 1e-7 / lam
    assert abs(diag["pv_raw"][0] * lam - (W.max() - W.min())) < 1e-12 * 1e-7
    for k in ("rms_raw", "rms_tilt", "rms_focus", "rms_astig", "pv_raw", "pv_tilt", "pv_focus", "pv_astig", "z4"):
        assert diag[k].shape == (2,) and np.isnan(diag[k][1]), k
    assert diag["z56"].shape == (2, 2) and np.all(np.isnan(diag["z56"][1]))
    lines = txt.split("\n")
    assert lines[0] == "" and lines[1].startswith(" field(arcmin x,y)")
    assert lines[3].startswith(" ( +0.00, +0.00)") and lines[3].count("NaN") == 6   # the sign of a NaN: unverified
    assert lines[2].startswith(" ( +0.34, +0.69)")
    worst = lines[4]
    assert "NaN" not in worst and worst.endswith("(waves @ 0.5 um)")
    assert float(worst.split()[1]) == float("%.4f" % diag["rms_raw"][0])


def test_wfd_lambda_default_and_quiet():
    """`lambda_` of 0 or less is the design's wavelength; a given one scales; `quiet` prints nothing."""
    W, M, _ = _grid_map()
    a = wfe_field_diag(_Stub([(W, M)]), np.zeros((1, 2)), quiet=True)
    b = wfe_field_diag(_Stub([(W, M)]), np.zeros((1, 2)), lambda_=1e-6, quiet=True)
    c = wfe_field_diag(_Stub([(W, M)]), np.zeros((1, 2)), lambda_=-3.0, quiet=True)
    assert a["lambda"] == 5e-7 and b["lambda"] == 1e-6 and c["lambda"] == 5e-7
    assert abs(b["rms_tilt"][0] * 2 - a["rms_tilt"][0]) < 1e-15 * a["rms_tilt"][0]
    assert _printed(lambda: wfe_field_diag(_Stub([(W, M)]), np.zeros((1, 2)), quiet=True))[0] == ""


def test_wfd_refuses_bad_fields():
    with pytest.raises(DesignError) as e:
        wfe_field_diag(_Stub([]), np.zeros((3, 3)), quiet=True)
    assert e.value.identifier == "MATLAB:validation:IncompatibleSize"


def test_aoi_limit_marker_and_restore():
    """A limit below a spread flags that mirror ('** >limit', ok False) and only that one; every row's `ok` is
    spread <= limit; the nominal field is restored (no trace_field in the spec).  The folded TMA's fold mirror
    turns the beam by 90 degrees: its chief AOI is 45 degrees."""
    t = ALL_CASES["tma_fold"]()
    session.macos(t.spec["model_size"])
    t.build()
    txt, rep = _printed(lambda: aoi_report(t, limit_deg=1.0))
    assert [r["name"] for r in rep] == ["M1", "M2", "FM", "M3"]
    assert [r["elt"] for r in rep] == [1, 2, 3, 4]
    for r in rep:
        assert r["ok"] == (r["aoi_spread_deg"] <= 1.0)
        assert r["aoi_spread_deg"] == r["aoi_max_deg"] - r["aoi_min_deg"]
    assert [r["ok"] for r in rep] == [False, False, True, False]
    rows = [ln for ln in txt.split("\n") if ln.startswith("  M") or ln.startswith("  FM")]
    assert [ln.endswith("** >limit") for ln in rows] == [True, True, False, True]
    assert txt.split("\n")[1] == "aoi_report  (limit 1 deg, 1 field(s))"
    assert abs(rep[2]["aoi_chief_deg"] - 45.0) < 0.01
    assert "trace_field" not in t.spec


def test_aoi_restores_nominal_on_error(monkeypatch):
    """MATLAB's onCleanup: the nominal field is traced again whatever the way out."""
    t = ALL_CASES["tma_fp"]()
    session.macos(t.spec["model_size"])
    t.build()
    calls = []
    real = t.trace_at_field

    def spy(f=None):
        calls.append(None if f is None else tuple(np.asarray(f).reshape(-1)))
        real(f)
    monkeypatch.setattr(t, "trace_at_field", spy)
    import pymacos.design.reports as rp
    monkeypatch.setattr(rp, "_draw", lambda plane, nE: (_ for _ in ()).throw(RuntimeError("boom")))
    with pytest.raises(RuntimeError):
        aoi_report(t, fields=[[1e-4, 0.0]], quiet=True)
    assert calls == [None, None]            # the nominal read, then the cleanup; the field point never reached


def test_packaging_with_realized_apertures():
    """With realized apertures the bodies count: a disc of radius hw about its centre, the detector's square about
    its corners, from the axis (x = 0, y = the decenter).  Checked against the rim written out with numpy."""
    t = ALL_CASES["tma_bias_decenter"]()
    session.macos(t.spec["model_size"])
    t.build()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        t.realize_apertures(quiet=True)
    rep = packaging_report(t, quiet=True)
    dy = t.spec["aperture_decenter"]
    assert dy == 0.03
    best = 0.0
    seen_fp = False
    for k, e in enumerate(t.spec["elt"], start=1):
        c, hw, xo, yo = t.aperture_center(k)
        r = rep["elts"][k - 1]
        assert r["name"] == e["name"]
        if c is None:
            assert r["r_body"] == r["r_beam"]
            continue
        if e["kind"] == "FocalPlane":
            seen_fp = True
            rim = [c + hw * (sx * xo + sy * yo) for sx in (1, -1) for sy in (1, -1)]
        else:
            a = np.linspace(0, 2 * np.pi, 73)
            rim = [c + hw * (xo * np.cos(q) + yo * np.sin(q)) for q in a]
        want = max(math.hypot(p[0], p[1] - dy) for p in rim)
        assert abs(r["r_body"] - want) < 1e-12, (e["name"], r["r_body"], want)
        assert r["r_body"] > 0
        best = max(best, want)
    assert seen_fp
    assert rep["shroud_radius_m"] == max(max(x["r_beam"] for x in rep["elts"]), max(x["r_body"] for x in rep["elts"]))
    assert abs(rep["shroud_over_D"] - 2 * rep["shroud_radius_m"] / t.spec["in"]["D"]) < 1e-15
    assert rep["shroud_radius_m"] >= best


def test_fold_station_report_refusals():
    t = ALL_CASES["cass"]()
    session.macos(t.spec["model_size"])
    t.build()
    for name in ("M1", "FP"):            # no IN leg / no OUT leg
        with pytest.raises(DesignError) as e:
            fold_station_report(t, mirror=name, quiet=True, noload=True)
        assert e.value.identifier == "macos:design:fold_station_report:legs"
        assert str(e.value) == "'%s' needs both an IN leg and an OUT leg." % name
    # no powered mirror: every Reflector flat
    for el in t._spec["elt"]:
        if el["kind"] == "Reflector":
            el["Kr"] = -1e22
    with pytest.raises(DesignError) as e:
        fold_station_report(t, quiet=True, noload=True)
    assert e.value.identifier == "macos:design:fold_station_report:noMirror"
    assert str(e.value) == "no powered Reflector in the chain."
    with pytest.raises(DesignError) as e:
        fold_station_report("not a telescope", quiet=True)
    assert e.value.identifier == "MATLAB:validation:UnableToConvert"


def test_fold_stations_given_and_default():
    """`z` given: one row per station where both legs cross (the rows are those stations, in order); default: 12
    stations across the legs' z-overlap with a 2 % pad, the first and last in the overlap's interior."""
    t = ALL_CASES["tma_fp"]()
    session.macos(t.spec["model_size"])
    t.build()
    rep = fold_station_report(t, quiet=True)
    assert len(rep) == 12
    z = [r["z"] for r in rep]
    assert z == sorted(z)
    step = np.diff(z)
    assert np.allclose(step, step[0], rtol=1e-9)
    mid = [z[3], z[7]]
    rep2 = fold_station_report(t, z=np.array(mid), quiet=True, noload=True)
    assert [r["z"] for r in rep2] == mid
    for r in rep2:
        base = rep[z.index(r["z"])]
        assert r["gap"] == base["gap"] and r["c_in"] == base["c_in"]
        want = max((r["c_in"] - r["hw_in"]) - (r["c_out"] + r["hw_out"]),
                   (r["c_out"] - r["hw_out"]) - (r["c_in"] + r["hw_in"]))
        assert abs(r["gap"] - want) < 1e-12                       # gap = daylight between the two intervals
    # a station far outside both legs is skipped
    assert fold_station_report(t, z=[1e3], quiet=True, noload=True) == []
    txt, _ = _printed(lambda: fold_station_report(t, z=[1e3], noload=True))
    assert txt.endswith("  (no station where both legs cross -- widen 'z')\n")


def test_fold_station_report_default_stations_with_no_shared_z_raise(monkeypatch):
    """H1 of FIXES_D5_T_round2.  The default stations (`z` not given) span the z-overlap of the two legs; legs that
    share no z-range stop the report with `macos:design:fold_station_report:overlap` (MATLAB's `error`, line 97 of
    fold_station_report.m) and the text `the two legs share no z-range (already folded?).`.  The DRAW fan is replaced
    by one ray whose IN leg of the mirror (M2: elements 1 -> 2) lies in z 0 to 1 and whose OUT leg (2 -> 3) in z 2 to 3.
    A `z` that is given does not look for the overlap: it returns no row, as the record's `z=[50 60]` does."""
    t = ALL_CASES["tma_fp"]()
    session.macos(t.spec["model_size"])
    t.build()
    import pymacos.design.reports as rp

    def fan(plane, nE):                              # one ray: z 0 -> 1 on element 1 -> 2, then z 2 -> 3 on 2 -> 3
        return {"nray": 1, "nper": np.array([4]), "elt": np.array([[1], [2], [2], [3]]),
                "U": np.array([[0.0], [1.0], [2.0], [3.0]]), "V": np.array([[0.0], [0.1], [0.1], [0.2]])}
    monkeypatch.setattr(rp, "_draw", fan)
    with pytest.raises(DesignError) as e:
        fold_station_report(t, mirror="M2", quiet=True, noload=True)
    assert e.value.identifier == "macos:design:fold_station_report:overlap"
    assert str(e.value) == "the two legs share no z-range (already folded?)."
    assert fold_station_report(t, mirror="M2", z=[50.0, 60.0], quiet=True, noload=True) == []


def test_field_zone_lmon_norays_and_arguments():
    t = ALL_CASES["cass_hole"]()
    t.set_hole("M1", 0.6)                 # wider than the beam: no ray gets past M1
    session.macos(t.spec["model_size"])
    t.build()
    with pytest.raises(DesignError) as e:
        field_zone_lmon(t, [2])
    assert e.value.identifier == "macos:design:field_zone_lmon:norays"
    assert str(e.value) == "no surviving rays at elt 2 over the field set"
    assert "trace_field" not in t.spec                           # the nominal field is back
    for bad, ident in (([0], "MATLAB:validators:mustBePositive"), ([1.5], "MATLAB:validators:mustBeInteger"),
                       ([-1], "MATLAB:validators:mustBePositive")):
        with pytest.raises(DesignError) as e:
            field_zone_lmon(t, bad)
        assert e.value.identifier == ident
    with pytest.raises(DesignError) as e:
        field_zone_lmon(t, [1], margin=0)
    assert e.value.identifier == "MATLAB:validators:mustBePositive"


def test_field_zone_lmon_margin_and_field_walk():
    """The radius scales with `margin`; adding a field enlarges the pooled cloud (never shrinks it)."""
    t = ALL_CASES["tma_fp"]()
    session.macos(t.spec["model_size"])
    t.build()
    a = field_zone_lmon(t, [1, 2], margin=1.0)
    b = field_zone_lmon(t, [1, 2], margin=2.0)
    assert np.array_equal(b, 2.0 * a)
    c = field_zone_lmon(t, [1, 2], [[5e-4, 0.0]], margin=1.0)
    assert np.all(c >= a) and np.any(c > a)
    assert np.array_equal(field_zone_lmon(t, [1, 2], np.zeros((0, 2)), margin=1.0), a)


def test_zz_largest_differences():
    """Prints (with -s) the largest differences seen by the tolerance-bearing comparisons of this file, by telescope,
    call and field, and asserts what it reports: each field of the ladder, of the angles of incidence and of the bodies
    was compared on every telescope (so the bounds were applied, not skipped) and its largest difference is inside the
    bound it is compared at.  Run alone (`-k zz`) nothing was compared and it skips, with the reason."""
    for n in NAMES:
        run(n)
    print()
    for k in sorted(SEEN):
        if k.split(".")[0] in NAMES:
            print("  largest difference, %-34s abs %.3g  rel %.3g" % (k, SEEN[k][0], SEEN[k][1]))
    if not strict():
        return
    bounds = {"rms_focus": (RTOL_LASTBIT, 0.0), "rms_astig": (RTOL_LASTBIT, 0.0), "pv_focus": (RTOL_LASTBIT, 0.0),
              "pv_astig": (RTOL_LASTBIT, 0.0), "rms_tilt": (RTOL_RMS_TILT, 0.0), "pv_tilt": (RTOL_PV_TILT, 0.0),
              "z4": (RTOL_Z4, 0.0), "z56": (RTOL_LASTBIT, ATOL_Z56)}
    for n in NAMES:
        for call in ("wfd", "wfd_opt"):
            for f, (rt, at) in bounds.items():
                d, rel = seen_or_skip(SEEN, "%s.%s.%s" % (n, call, f))
                assert d <= at or rel <= rt, (n, call, f, d, rel)
        for call in ("aoi", "aoi_opt"):
            for i in range(np.size(call_out(getattr(getattr(REF, "rep_" + n), call)))):
                for f in ("aoi_chief_deg", "aoi_min_deg", "aoi_max_deg", "aoi_spread_deg"):
                    d, _rel = seen_or_skip(SEEN, "%s.%s[%d].%s" % (n, call, i, f))
                    assert d <= ATOL_AOI_DEG, (n, call, i, f, d)
        for i in range(len(run(n)["pack"][1]["elts"])):
            for f in ("r_body", "r_beam"):
                d, rel = seen_or_skip(SEEN, "%s.pack.elts[%d].%s" % (n, i, f))
                assert rel <= RTOL_HYPOT, (n, i, f, rel)


def test_z_and_elts_given_as_columns_are_rows_as_matlabs_arguments_block_makes_them(monkeypatch):
    """H3 of FIXES_D5_T_round2.  `opts.z (1,:) double` of fold_station_report.m and `elts (1,:) double` of
    field_zone_lmon.m: MATLAB takes a column vector for a `(1,:)` argument and makes it a row.  A matrix of two rows and
    two columns is refused with `MATLAB:validation:IncompatibleSize`."""
    t = ALL_CASES["tma_fp"]()
    session.macos(t.spec["model_size"])
    t.build()
    import pymacos.design.reports as rp

    def fan(plane, nE):                    # IN leg of M2: z 0 -> 1 (y 0 -> 0.1); OUT leg: z 1 -> 0 (y 0.1 -> 0.5)
        return {"nray": 1, "nper": np.array([3]), "elt": np.array([[1], [2], [3]]),
                "U": np.array([[0.0], [1.0], [0.0]]), "V": np.array([[0.0], [0.1], [0.5]])}
    monkeypatch.setattr(rp, "_draw", fan)
    row = fold_station_report(t, mirror="M2", z=[0.25, 0.5], quiet=True, noload=True)
    col = fold_station_report(t, mirror="M2", z=np.array([[0.25], [0.5]]), quiet=True, noload=True)
    assert [r["z"] for r in row] == [0.25, 0.5] and col == row
    with pytest.raises(DesignError) as e:
        fold_station_report(t, mirror="M2", z=np.array([[0.25, 0.5], [0.3, 0.6]]), quiet=True, noload=True)
    assert e.value.identifier == "MATLAB:validation:IncompatibleSize"
    monkeypatch.undo()
    lz_row = field_zone_lmon(t, [1, 2])
    lz_col = field_zone_lmon(t, np.array([[1], [2]]))
    assert lz_row.shape == (2,) and np.array_equal(lz_row, lz_col)
    with pytest.raises(DesignError) as e:
        field_zone_lmon(t, np.array([[1, 2], [3, 4]]))
    assert e.value.identifier == "MATLAB:validation:IncompatibleSize"


def test_design_report_row_with_every_field_lost_prints_nan(monkeypatch):
    """H2 of FIXES_D5_T_round2.  The record's all-lost row is not reached by its `design_report` call (every Strehl
    there is finite).  Here the ring's fields are all lost (`wfe_field_diag` and `strehl_` stood in for: NaN in every
    number, as they return for a field with fewer than 6 lit samples): the row of the table prints NaN in the
    four wavefront columns and in the Strehl column, `%9.3f` and `%8.3f` of MATLAB's NaN, and the report goes on."""
    import pymacos.design.reports as rp
    t = ALL_CASES["tma_fp"]()
    session.macos(t.spec["model_size"])
    t.build()
    t.add_pupil(len(t.spec["elt"]))
    real = rp.wfe_field_diag

    def lost(tt, F, **kw):
        if np.asarray(F).shape[0] > 1:                      # the ring: every field lost
            n = np.asarray(F).shape[0]
            nan = np.full(n, np.nan)
            return {"fields": np.asarray(F), "lambda": 1e-6, "rms_raw": nan, "rms_tilt": nan, "rms_focus": nan,
                    "rms_astig": nan, "pv_raw": nan, "pv_tilt": nan, "pv_focus": nan, "pv_astig": nan, "z4": nan,
                    "z56": np.full((n, 2), np.nan)}
        return real(tt, F, **kw)
    monkeypatch.setattr(rp, "wfe_field_diag", lost)
    monkeypatch.setattr(rp, "strehl_", lambda *a, **k: math.nan)       # no lit sample: `strehl_` returns NaN
    res = design_report(t, rings_arcmin=[0.5], quiet=True)
    want = "   " + "0.50' ring".rjust(13) + "".join(" " + "NaN".rjust(9) for _ in range(4)) + "  " + "NaN".rjust(8)
    assert want in res["text"].split("\n"), [x for x in res["text"].split("\n") if "ring" in x]
    assert np.isnan(res["wfe_raw"][1]) and np.isnan(res["strehl"][1]) and np.isfinite(res["wfe_raw"][0])
