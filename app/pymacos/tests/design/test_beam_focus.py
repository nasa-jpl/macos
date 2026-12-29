"""`pymacos.design.beam.beam_focus` against MATLAB's own `macos.beam_focus` (ref/benches/beam_focus_ref.mat, made by
ref/benches/export_beam_focus.m): the function at every element of the four stored decks of the bench-layout example
(52 calls: 50 results, 2 `spot` errors) and 120 calls with options on the last deck (106 results, 14 `spot` errors),
model size 256, lam 6.328e-4.  A call MATLAB refused must raise the same identifier; for a result every field is
compared (`rays`, `elt`, `collimated`, `allowed`, `lam`, `index` and the chief ray's point and direction exactly;
the others first with `==`, then within the bound below).

The bounds.  Measured 2026-12-28 on the Linux machine of the records (d5_cases.strict() true), over the 156 results:
the largest relative difference of each field (absolute where MATLAB's value is below 1e-9 in size), and the bound is
ten times that, rounded up to one digit.  The cause is one: the least-squares fits (`g \\ path`, a TALL backslash) are
LAPACK's QR in `mlab.lsq`, which is not MATLAB's last bit (its own sums are in another order); every figure that
comes out of a fit, or out of the residual of a fit, carries that, and the smaller the figure (a few 1e-5 waves in
the worst calls: a beam almost exactly flat) the larger the relative difference.  Everything before the fit (rays,
radius, the chief ray, the index found from the trace) is MATLAB's to the last bit.  For another machine the bounds
are those of the table below.
The finding rule (no field differs by 1e-6 relative or more) is asserted only where `strict()` is true: the second
bounds below are above it by design.

Another machine, measured on one Apple-silicon Mac, 2026-12-29 (the rays differ from MATLAB's in the last bits; see the
header of `machine_spread.py`), over the 156 results of the 172 calls.  Every compared number goes through
`d5_cases.measure` (label `beam_focus.CALL.FIELD`).  A number that comes out of a fit carries the rays' rounding, which is
about the same in waves whatever the value, so a RELATIVE bound is right for a large value and an ABSOLUTE one for a small
value (a flat beam: values from 8.9e-9 to 7.8e-6 waves occur, in calls with and without `within`).  Off a strict machine
each of `rms`, `pv`, `defocus`, `rms_focus_out`, `pv_focus_out` and `curvature` is held, where |MATLAB's| is at least a
threshold (1e-6 waves; 1e-4 per unit length for `curvature`, below which its absolute differences are all under 1.1e-13
whatever the value), to a relative bound, below it to an absolute one; each bound is ten times the Mac's worst on its side
of the threshold, one digit up:

| field | threshold | worst relative | bound | worst absolute | bound |
|---|---|---|---|---|---|
| `rms` | 1e-6 | 6.8e-6 | 7e-5 | 3.0e-11 | 4e-10 |
| `pv` | 1e-6 | 4.1e-5 | 5e-4 | 1.8e-10 | 2e-9 |
| `defocus` | 1e-6 | 1.1e-5 | 2e-4 | 1.1e-10 | 2e-9 |
| `rms_focus_out` | 1e-6 | 3.0e-6 | 4e-5 | 1.5e-10 | 2e-9 |
| `pv_focus_out` | 1e-6 | 1.5e-4 | 2e-3 | 2.4e-10 | 3e-9 |
| `curvature` | 1e-4 | 3.4e-11 | 4e-10 | 1.1e-13 | 2e-12 |
| `to_focus` | none | 1.1e-5 | 2e-4 | (not needed) | |

`to_focus` is a ratio, `radius ** 2 / (2 lam defocus)`, so it has no small values and only the relative bound.  The fields
before the fit (`radius`, `index`, `chief_pos`, `chief_dir`) differed by at most 1.8e-14 relative: the stand-in 1e-9 holds.

Hand tests (marked "not compared with MATLAB") at the end: the errors the record does not reach, the argument checks,
and a face that leads into glass."""
import math
import os

import numpy as np
import pytest
import scipy.io as sio

from d5_cases import measure, strict
from test_d2a_common import passes, tol
from where import REF as REFDIR
from pymacos.design import session
from pymacos.design.beam import beam_focus, beam_from_rays
from pymacos.design.bench import Bench
from pymacos.design.errors import DesignError

pytestmark = pytest.mark.needs_macos

_REF = sio.loadmat(os.path.join(REFDIR, "benches", "beam_focus_ref.mat"), squeeze_me=True,
                   struct_as_record=False)["REF"]
_DECKS = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir, os.pardir,
                                      "mmacos", "templates", "40_benches", "bench_layout"))

# the largest relative difference measured, and the bound (ten times it, one digit up); see the module text
_MEASURED = {"rms": 1.1205e-9, "pv": 9.9955e-8, "defocus": 3.2316e-9, "rms_focus_out": 1.4621e-9,
             "pv_focus_out": 1.5984e-7, "curvature": 1.0775e-15, "to_focus": 3.2316e-9}
_BOUND = {"rms": 2e-8, "pv": 1e-6, "defocus": 4e-8, "rms_focus_out": 2e-8, "pv_focus_out": 2e-6,
          "curvature": 2e-14, "to_focus": 4e-8}
# fields that are MATLAB's to the last bit on this machine (nothing before the fits differs); on another machine the
# rays differ in the last bits and the same 1e-9 relative stands in, NOT measured
_SAME = ("radius", "index", "chief_pos", "chief_dir")
# another machine only (see the module text): field -> (threshold on |MATLAB's|, relative bound at or above it, absolute
# bound below it)
_OTHER = {"rms": (1e-6, 7e-5, 4e-10), "pv": (1e-6, 5e-4, 2e-9), "defocus": (1e-6, 2e-4, 2e-9),
          "rms_focus_out": (1e-6, 4e-5, 2e-9), "pv_focus_out": (1e-6, 2e-3, 3e-9), "curvature": (1e-4, 4e-10, 2e-12),
          "to_focus": (0.0, 2e-4, 0.0)}
_EXACT = ("rays", "elt", "allowed", "lam")
_FIELDS = ["rms", "pv", "defocus", "rms_focus_out", "pv_focus_out", "radius", "curvature", "index", "to_focus",
           "allowed", "collimated", "rays", "elt", "lam", "chief_pos", "chief_dir"]


def _calls():
    """The 172 calls of the record, in the order MATLAB made them: (label, deck file, elt, kwargs, ref m, ref err)."""
    out = []
    for dk in _REF.deck:
        for e, ent in enumerate(dk.elt, 1):
            out.append(("%s/%d" % (dk.name, e), str(dk.name), e, {}, ent.m, _err(ent.err)))
    for j, o in enumerate(_REF.opt):
        args = np.atleast_1d(o.args)
        kw = {str(args[i]): float(args[i + 1]) for i in range(0, len(args), 2)}
        out.append(("opt%d/%s/%d/%s" % (j, o.name, o.elt, "+".join(sorted(kw))), str(o.name), int(o.elt), kw,
                    o.m, _err(o.err)))
    return out


def _err(v):
    return "" if isinstance(v, np.ndarray) and v.size == 0 else str(v)


CALLS = _calls()
_DONE = {}


def _run_all():
    """Every call, in MATLAB's order (the engine keeps its state from one call to the next), once."""
    if _DONE:
        return
    m = session.macos(int(_REF.model))
    loaded = None
    for label, deck, e, kw, _ref, _err_id in CALLS:
        if deck != loaded:
            with session.quiet():
                m.load(os.path.join(_DECKS, deck))
            loaded = deck
        try:
            _DONE[label] = beam_focus(e, float(_REF.lam), **kw)
        except DesignError as ex:
            _DONE[label] = ex


def test_the_record_is_what_the_spec_says():
    assert len(CALLS) == 172 and len(_REF.deck) == 4 and len(_REF.opt) == 120
    assert sum(1 for c in CALLS if c[5]) == 16 and {c[5] for c in CALLS} == {"", "macos:beam_focus:spot"}
    assert float(_REF.lam) == 6.328e-4 and int(_REF.model) == 256


def _diff(a, b):
    """The largest |a - b| / |b| over the entries (|a - b| where |b| < 1e-9); inf where a NaN or an Inf stands in one
    and not at the same place in the other."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if a.shape != b.shape or not np.array_equal(np.isnan(a), np.isnan(b)) or \
            not np.array_equal(np.isinf(a), np.isinf(b)):
        return math.inf
    k = np.isfinite(b)
    if not k.any():
        return 0.0
    den = np.where(np.abs(b[k]) < 1e-9, 1.0, np.abs(b[k]))
    return float(np.max(np.abs(a[k] - b[k]) / den))


@pytest.mark.parametrize("i", range(172))
def test_every_call_of_the_record(i):
    label, deck, e, kw, ref, ref_err = CALLS[i]
    _run_all()
    got = _DONE[label]
    if ref_err:
        assert isinstance(got, DesignError), "MATLAB refused with %s; got a result" % ref_err
        assert got.identifier == ref_err
        return
    assert not isinstance(got, DesignError), "refused: %s %s" % (got.identifier, got)
    assert list(got) == _FIELDS == list(ref._fieldnames)
    assert type(got["collimated"]) is bool and type(got["rays"]) is int and type(got["elt"]) is int
    assert got["chief_pos"].shape == (3,) and got["chief_dir"].shape == (3,)
    assert got["collimated"] == bool(ref.collimated)
    for f in _EXACT:
        assert got[f] == float(getattr(ref, f)), (label, f, got[f], getattr(ref, f))
    if "index" in kw:
        assert got["index"] == kw["index"] == float(ref.index)
    for f in _SAME:
        measure("beam_focus.%s.%s" % (label, f), got[f], getattr(ref, f))
        d = _diff(got[f], getattr(ref, f))
        assert passes(d, tol(0.0, 1e-9)), (label, f, d)
    for f, bound in _BOUND.items():
        a, b = got[f], float(getattr(ref, f))
        measure("beam_focus.%s.%s" % (label, f), a, b, None, bound)
        if a == b or (math.isnan(a) and math.isnan(b)):
            continue
        if not strict():
            thr, relb, absb = _OTHER[f]
            if not (math.isfinite(a) and math.isfinite(b)):
                d, lim = math.inf, absb
            elif b != 0 and abs(b) >= thr:
                d, lim = abs(a - b) / abs(b), relb
            else:
                d, lim = abs(a - b), absb
            assert passes(d, lim), (label, f, d, lim, a, b)
            continue
        d = _diff(a, b)
        assert passes(d, bound), (label, f, d, a, b)
        if strict():
            assert d < 1e-6, ("a finding: more than 1e-6 relative", label, f, a, b)


# ---- hand tests (not compared with MATLAB) ------------------------------------------------------------------------
LAM = 6.328e-4


def _load(tmp_path, b, name="b"):
    f = str(tmp_path / (name + ".in"))
    b.emit(f)
    m = session.macos(256)
    with session.quiet():
        m.load(f)
    return m


def test_the_arguments_are_checked():                                   # not compared with MATLAB
    cases = [((0, LAM), {}, "MATLAB:validators:mustBePositive"),
             ((-2, LAM), {}, "MATLAB:validators:mustBePositive"),
             ((1.5, LAM), {}, "MATLAB:validators:mustBeInteger"),
             ((float("inf"), LAM), {}, "MATLAB:validators:mustBeInteger"),
             (([1, 2], LAM), {}, "MATLAB:validation:IncompatibleSize"),
             ((1, 0.0), {}, "MATLAB:validators:mustBePositive"),
             ((1, -LAM), {}, "MATLAB:validators:mustBePositive"),
             ((1, LAM), {"allowed": 0.0}, "MATLAB:validators:mustBePositive"),
             ((1, LAM), {"allowed": float("nan")}, "MATLAB:validators:mustBePositive"),
             ((1, LAM), {"within": 0.0}, "MATLAB:validators:mustBePositive"),
             ((1, LAM), {"within": -1.0}, "MATLAB:validators:mustBePositive"),
             ((1, LAM), {"index": [1.0, 2.0]}, "MATLAB:validation:IncompatibleSize")]
    for args, kw, ident in cases:
        with pytest.raises(DesignError) as ei:
            beam_focus(*args, **kw)
        assert ei.value.identifier == ident, (args, kw)


def _rays(n=20, cone=0.1, opl=None):
    """Made-up rays of a beam along x: a chief ray and n - 1 rays on three rings (radius 1 to 1.6), `cone` rad off it."""
    pos = np.zeros((3, n))
    dr = np.zeros((3, n))
    dr[0, :] = 1.0
    for j in range(1, n):
        t = 2 * math.pi * j / (n - 1)
        rr = 1.0 + 0.3 * (j % 3)                                           # three rings: the r^2 column is not constant
        pos[1, j] = rr * math.cos(t)
        pos[2, j] = rr * math.sin(t)
        dr[:, j] = [math.cos(cone), math.sin(cone) * math.cos(t), math.sin(cone) * math.sin(t)]
    return {"pos": pos, "dir": dr, "opl": np.zeros(n) if opl is None else opl,
            "ok_trace": np.ones(n, dtype=bool), "ok_pass": np.ones(n, dtype=bool)}


def test_no_chief_ray_is_refused():                                      # not compared with MATLAB
    r = _rays()
    r["ok_trace"][0] = False
    with pytest.raises(DesignError) as ei:
        beam_from_rays(4, LAM, r, 1.0)
    assert ei.value.identifier == "macos:beam_focus:noChief"
    assert str(ei.value) == "beam_focus: the chief ray does not reach element 4."


def test_too_few_rays_are_refused_by_the_engine_and_by_the_count(tmp_path):   # not compared with MATLAB
    b = Bench("bf_pin", aperture=math.radians(14.25), ngridpts=63)
    iB = b.add_baffle(b.zsource + 100, 0.3)                               # a pinhole: a handful of rays pass
    b.add_detector(40, "Cam")
    _load(tmp_path, b)
    with pytest.raises(DesignError) as ei:
        beam_focus(iB, LAM, min_radius=1e-9)
    assert ei.value.identifier == "macos:beam_focus:tooFew"
    assert ei.value.args[0].startswith("beam_focus: ") and "reach element %d: too few" % iB in str(ei.value)
    r = _rays()
    r["ok_pass"][5:] = False                                              # 4 rays besides the chief: 4 < 6
    with pytest.raises(DesignError) as ei:
        beam_from_rays(2, LAM, r, 1.0)
    assert str(ei.value) == "beam_focus: 4 rays reach element 2: too few to read a wave from."
    beam_from_rays(2, LAM, _rays(), 1.0, min_radius=1e-9)                 # the same rays, whole, are read


def test_too_few_rays_within_the_radius_are_refused(tmp_path):            # not compared with MATLAB
    r = _rays(20)                                                         # rings of radius 1 to 1.6
    with pytest.raises(DesignError) as ei:
        beam_from_rays(3, LAM, r, 1.0, within=0.5, min_radius=1e-9)       # none lies inside 0.5
    assert ei.value.identifier == "macos:beam_focus:tooFew"
    assert str(ei.value) == ("beam_focus: 0 rays of element 3 lie within 0.5 of the chief ray: too few to read a "
                             "wave from.")


def test_a_ray_more_than_78_degrees_off_is_refused():                    # not compared with MATLAB
    r = _rays(cone=math.radians(80))
    with pytest.raises(DesignError) as ei:
        beam_from_rays(7, LAM, r, 1.0)
    assert ei.value.identifier == "macos:beam_focus:tooWide"
    assert str(ei.value) == "beam_focus: at element 7 a ray runs more than 78 degrees from the chief ray."
    beam_from_rays(7, LAM, _rays(cone=math.radians(70)), 1.0)             # 70 degrees is read


def test_a_spot_is_refused_with_its_size_in_the_message():               # not compared with MATLAB
    r = _rays()
    r["pos"][1:, 1:] *= 1e-4                                              # the outer ring 1.6e-4 in radius: 0.5 wavelengths across
    with pytest.raises(DesignError) as ei:
        beam_from_rays(5, LAM, r, 1.0)
    assert ei.value.identifier == "macos:beam_focus:spot"
    assert str(ei.value) == ("beam_focus: the rays are a spot on element 5 (0.00032 across, 0.506 wavelengths): "
                             "there is no wave to read on a plane.")


def test_the_made_up_rays_of_a_cone_have_the_defocus_of_a_sphere():       # not compared with MATLAB
    # rays that leave one point 100 behind the plane: the rays' optical path RISES toward the edge, by r^2/(2 L), for a beam that opens; the
    # defocus in waves at the edge is -R^2 / (2 L lam), negative as the beam opens
    n, L, R = 40, 100.0, 1.0
    pos = np.zeros((3, n))
    dr = np.zeros((3, n))
    opl = np.zeros(n)
    dr[0, 0] = 1.0
    opl[0] = L
    for j in range(1, n):
        t = 2 * math.pi * j / (n - 1)
        rr = R * (0.5 + 0.5 * (j % 3) / 2)
        pos[1, j], pos[2, j] = rr * math.cos(t), rr * math.sin(t)
        v = np.array([L, pos[1, j], pos[2, j]])
        opl[j] = float(np.linalg.norm(v))
        dr[:, j] = v / opl[j]
    r = {"pos": pos, "dir": dr, "opl": opl, "ok_trace": np.ones(n, dtype=bool), "ok_pass": np.ones(n, dtype=bool)}
    m = beam_from_rays(2, LAM, r, 1.0)
    Rm = m["radius"]
    assert abs(Rm - R) < 1e-12
    assert abs(m["defocus"] - (-Rm * Rm / (2 * L * LAM))) < 0.01 * abs(m["defocus"])
    assert not m["collimated"] and m["rms_focus_out"] < 1e-6
    assert abs(1.0 / m["curvature"] - (-L)) < 1e-6 * L


def test_a_face_that_leads_into_glass_is_read_in_the_glass(tmp_path):    # as tBeamFocus.m, the same bench
    # a collimator S, an objective O (f 100, curved face first), a relay singlet F, a camera: the beam is read INSIDE
    # the objective's glass (n 1.5), where a collimated beam refracted at a sphere of radius 50 closes on a point
    # n R / (n - 1) = 150 mm on.  The collimator is slid to the place that leaves its beam collimated (the
    # MATLAB test calls macos.design.place_collimated: a secant on the defocus here).
    def build(moved):
        b = Bench("bf_relay", aperture=math.radians(5.72), ngridpts=63)
        S = b.add_lens(b.zsource + 100 + 6 * (1 - 1 / 1.5) + moved, 100, 30, mode="collimate", n=1.5,
                       thickness=6, name="S")
        b.add_lens(40, 100, 30, mode="focus", n=1.5, Kc=0, thickness=6, name="O")
        b.add_reference(100 - 6 / 1.5, "Focus")
        b.add_lens(60 + 6 * (1 - 1 / 1.5), 60, 30, mode="collimate", n=1.5, thickness=6, name="F")
        b.add_detector(40, "Cam")
        _load(tmp_path, b)
        return S

    def defocus(moved):
        S = build(moved)
        return beam_focus(S["i_pow"], LAM)["defocus"]

    s0, s1 = 0.0, -0.5
    f0, f1 = defocus(s0), defocus(s1)
    for _ in range(8):
        s2 = s1 - f1 * (s1 - s0) / (f1 - f0)
        s0, f0, s1, f1 = s1, f1, s2, defocus(s2)
        if abs(f1) < 1e-6:
            break
    assert abs(f1) < 1e-5 and s1 < 0                                       # asserted here, not by the MATLAB test: the slide is toward the source
    S = build(s1)
    iO = S["i_pow"] + 1                                                    # the objective's powered face
    m = beam_focus(iO, LAM)
    assert abs(m["index"] - 1.5) < 1e-6
    assert abs(m["defocus"] - 1.5 * m["radius"] ** 2 / (2 * 150 * LAM)) <= 0.02 * m["defocus"]
    assert abs(m["to_focus"] - 150 / 1.5) <= 0.02 * 100
    assert abs(m["curvature"] - 1.5 / 150) <= 0.02 * 1.5 / 150
    air = beam_focus(iO, LAM, index=1.0)
    assert air["index"] == 1.0 and abs(air["defocus"] - m["defocus"]) > 50  # the face's sag read as focus


def test_the_session_is_left_at_the_traced_element(tmp_path):            # not compared with MATLAB
    # the index loop traces to later elements; the last trace is put back at ELT.  Here: element 2 of the first
    # stored deck (glass behind it, so the loop ran: index 1.5), after a trace to a later element.
    m = session.macos(256)
    with session.quiet():
        m.load(os.path.join(_DECKS, "bench_layout_seed.in"))
        _rms, n, _p = m.trace_rays(2)
        fresh = m.getRayInfo(n)
        m.trace_rays(5)
        later = m.getRayInfo(n)
    assert not np.array_equal(np.asarray(fresh[0]), np.asarray(later[0]))      # the two states do differ
    got = beam_focus(2, LAM)
    assert abs(got["index"] - 1.5) < 1e-6                                       # the loop ran
    with session.quiet():
        after = m.getRayInfo(n)
    for a, b in zip(fresh, after):
        assert np.array_equal(np.asarray(a), np.asarray(b))


def _face(b, d, n, psi=None, name="F"):
    e = b.blank(name, "Refractor")
    e["vpt"] = b.step(d)
    e["indref"] = n
    if psi is not None:
        e["psi"] = np.array(psi, dtype=float)
    return b.push(e)


def test_a_later_element_at_the_same_place_is_passed_over(tmp_path):     # not compared with MATLAB
    # a baffle, a flat face into glass (n 1.5), [a reference 1e-12 behind it], a flat face out, a camera
    out = []
    for twin in (False, True):
        b = Bench("bf_twin", aperture=math.radians(5.72), ngridpts=63)
        b.add_baffle(30, 10)
        iF = _face(b, 20, 1.5)
        if twin:
            b.add_reference(1e-12, "Twin")
        _face(b, 10, 1.0, name="B")
        b.add_detector(40)
        _load(tmp_path, b, "twin%d" % twin)
        out.append(beam_focus(iF, LAM, min_radius=1e-9)["index"])
    assert abs(out[0] - 1.5) < 1e-9 and abs(out[1] - 1.5) < 1e-9


def test_a_chief_ray_lost_later_leaves_the_index_at_one_and_at_the_element_it_is_refused(tmp_path):  # not compared
    # glass behind the face; then a face tilted 60 degrees to air: total internal reflection, the chief ray is lost
    b = Bench("bf_tir", aperture=math.radians(5.72), ngridpts=63)
    b.add_baffle(30, 10)
    iF = _face(b, 20, 1.5)
    a = math.radians(60)
    iT = _face(b, 10, 1.0, psi=[math.cos(a), math.sin(a), 0.0], name="T")
    b.add_detector(40)
    _load(tmp_path, b)
    m = beam_focus(iF, LAM, min_radius=1e-9)
    assert m["index"] == 1.0 and m["rays"] > 6                              # the loop broke at the lost chief ray
    with pytest.raises(DesignError) as ei:                                   # and noChief, through the engine
        beam_focus(iT, LAM, min_radius=1e-9)
    assert ei.value.identifier == "macos:beam_focus:noChief"
    assert str(ei.value) == "beam_focus: the chief ray does not reach element %d." % iT


def test_no_sphere_settled_on_gives_nan_figures():                       # not compared with MATLAB
    # an optical path of r^4 millimeters (about ten thousand waves at the edge): no sphere is settled on in
    # 40 passes, and the three figures that depend on one are NaN; the others are numbers
    r = _rays(30)
    r["opl"] = np.hypot(r["pos"][1], r["pos"][2]) ** 4
    m = beam_from_rays(2, LAM, r, 1.0)
    for f in ("rms_focus_out", "pv_focus_out", "curvature"):
        assert math.isnan(m[f]), f
    for f in ("rms", "pv", "defocus", "radius", "index", "to_focus", "allowed", "lam"):
        assert math.isfinite(m[f]), f
    assert m["rays"] == 29 and not m["collimated"]
    ok = _rays(30)                                                        # a flat path settles: numbers
    assert math.isfinite(beam_from_rays(2, LAM, ok, 1.0)["curvature"])


def test_a_nan_is_skipped_by_max_as_matlabs_documented_rule_says():      # MATLAB's documented rule, not a record
    # one ray's position is NaN: max(r2) skips it, so the radius is the largest of the others and the spot message
    # prints that radius (1.6 -> 3.2 across); a max that passed the NaN through would print NaN
    r = _rays(20)
    r["pos"][1, 3] = math.nan
    with pytest.raises(DesignError) as ei:
        beam_from_rays(5, LAM, r, 1.0, min_radius=100.0)
    assert ei.value.identifier == "macos:beam_focus:spot"
    assert "(3.2 across," in str(ei.value) and "nan" not in str(ei.value).lower()
