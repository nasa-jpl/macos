"""Step D6, part H3: `confocal.confocal_start` and `confocal.confocal_fold` against MATLAB's stored answers
(REF.confocal: six calls on one engine, in the export's order: start, start_opt, fold, fold_opt, bad_two, bad_len), and
by hand where the record does not reach.

What the record does not reach (hand tests below, by name): the SECANT steps of `confocal_fold` (both recorded
searches converge at the layout's own tilt), its `notConverged` warning and its `yn == y0` stop, `confocal_start`'s
`noRealImage` refusal, and the stand-in flats of `build_` seen in a built layout.

HOW A ROW MEAN WAS FOUND TO MATTER (2026-12-26).  MATLAB's `mean(P, 2)` of a 3 x N matrix, which `field_zone_lmon`
takes of the pooled ray positions, adds each row in BLOCKS OF 1,024 COLUMNS once N reaches 2,048.  The port added the
row left to right: the zone of mirror 2 over eight edge fields (2,493 columns) was 4.7e-15 m different, the last bits
of a number that goes INTO the next solve, and the solves parted (iteration counts 34 and 17 in MATLAB, 28 and 27 in
Python).  The builder of this part found the block size by trying every one from 2 to 2,600; the lead then measured
the rule in MATLAB (`ref/mlab/mlab_rows.mat`), put it in `pymacos.design.mlab.rowsum`, and `fieldzone.py` uses it.

Every number is compared at 0 on this machine (`strict()`; a solved number through `d5_cases.solve_near`, which is 0 here
and a sanity bound on another machine) EXCEPT `linear_astig_m`, which is made by the least-squares fit of
`wfe_field_diag` (`pymacos.design.mlab.lsq`, MATLAB's backslash to a few last bits): relative RTOL_LIN of the larger
coefficient."""
import contextlib
import io
import math
import warnings

import numpy as np
import pytest

import pymacos.design.confocal as cf
import pymacos.design.fieldzone as fieldzone
from d5_cases import ATOL_PUPIL, deck_equal_solved, measure_text, measuring, near, snap_txt, solve_near, spec_equal_solved, strict
from align_bounds import ATOL_CONFOCAL_COEF_M, RTOL_CONFOCAL_STATE
from d5_cases import masked_lines_equal, measure_lines, rel_near
from d6_cases import (ATOL_RAY_LENGTH_M, RTOL_RAY_LENGTH, _soft, call_out, err_of, load_ref_helpers, printed_equal,
                      printed_of)
from pymacos.design import session
from pymacos.design.confocal import build_, confocal_fold, confocal_start, image_distances_
from pymacos.design.errors import DesignError, DesignWarning
from pymacos.design.telescope import specio

pytestmark = [pytest.mark.needs_macos]

REF = load_ref_helpers().confocal
# `linear_astig_m` (m) is a difference of two Zernike coefficients from `wfe_field_diag`'s fit (MATLAB's backslash of a
# long matrix: not reproduced to the last bit).  Measured largest difference 1.9e-21 m, 2.0e-15 of the larger
# coefficient: compared at 2e-14 of it, the smallest 1, 2, 5 x 10^k at least ten times that, with no floor.
RTOL_LIN = 2e-14
_RUNS = {}


@contextlib.contextmanager
def blocked_zone_sum(on=True):
    """Kept as a name only.  Until 2026-12-26 `fieldzone.py` added a row of the pooled ray positions left to right
    and this replaced its sum by MATLAB's blocks of 1,024 columns; the rule is now in `pymacos.design.mlab.rowsum`
    (measured: `ref/mlab/mlab_rows.mat`) and `fieldzone.py` uses it."""
    yield


def _lay():
    L = REF.lay
    return {"D": float(L.D), "wavelength": float(L.wavelength), "R": np.asarray(L.R, dtype=float),
            "spacing": np.asarray(L.spacing, dtype=float), "tilt_deg": np.asarray(L.tilt_deg, dtype=float),
            "convex": np.asarray(L.convex).astype(bool)}


def _call(f):
    buf = io.StringIO()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try:
            with contextlib.redirect_stdout(buf):
                r = f()
            err = None
        except DesignError as e:
            r, err = None, e
    return {"printed": buf.getvalue(), "out": r, "err": err, "warn": [x for x in w if isinstance(x.message, DesignWarning)]}


def _run():
    """The six calls in the export's order, once."""
    if "start" in _RUNS:
        return _RUNS
    session.macos(128)
    lay = _lay()
    o = dict(model_size=128, grid_npts=21)
    with blocked_zone_sum():
        _run_calls(lay, o)
    return _RUNS


def _run_calls(lay, o):
    _RUNS["start"] = _call(lambda: confocal_start(lay, **o))
    _RUNS["start_opt"] = _call(lambda: confocal_start(lay, **o, modes=[3, 4, 5, 9, 10], field_arcmin=2, zone_margin=1.2,
                                                       max_iters=30, quiet=True))
    _RUNS["fold"] = _call(lambda: confocal_fold(lay, 2, **o, max_steps=4))
    _RUNS["fold_opt"] = _call(lambda: confocal_fold(lay, 3, **o, step_deg=0.25, tol_waves=0.05, max_steps=2,
                                                     quiet=True))
    l2 = dict(lay, R=lay["R"][:2], spacing=lay["spacing"][:1], tilt_deg=lay["tilt_deg"][:2], convex=lay["convex"][:2])
    _RUNS["bad_two"] = _call(lambda: confocal_start(l2, **o, quiet=True))
    l3 = dict(lay, spacing=np.array([22.0, 31.0, 5.0]))
    _RUNS["bad_len"] = _call(lambda: confocal_start(l3, **o, quiet=True))
    for k in ("start", "start_opt"):
        if _RUNS[k]["err"] is None:                                  # the returned telescope: state and wavefront
            t = _RUNS[k]["out"][0]
            _RUNS[k]["state"] = snap_txt(t)
            W, M, rms = t.wavefront()
            _RUNS[k]["w"] = (W, M, rms)


def test_field_zone_lmon_gives_matlabs_zone_radii():
    """`confocal_start`'s zone radii (through `field_zone_lmon`) equal MATLAB's: mirror 2's zone over the edge fields
    pools 2,493 ray positions, which MATLAB's `mean(P, 2)` adds in blocks of 1,024."""
    session.macos(128)
    t, info = confocal_start(_lay(), model_size=128, grid_npts=21, quiet=True)
    S = call_out(REF.start, 1, 2)
    if strict():
        assert np.array_equal(info["zone"], np.asarray(S.zone, dtype=float))
    else:      # the zone radii are made of the rays (cause 1 of align_bounds.py): relative, with a floor in metres
        rel_near(info["zone"], np.asarray(S.zone, dtype=float), "confocal.start.zone", float(RTOL_CONFOCAL_STATE))


def _lin(a, b, label):
    """`linear_astig_m`: relative RTOL_LIN of the larger coefficient (see the note above)."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float).reshape(np.shape(a))
    d = float(np.max(np.abs(a - b)))
    if strict():
        assert d <= RTOL_LIN * float(np.max(np.abs(b))), "%s: %r vs %r (diff %g)" % (label, a, b, d)
    else:
        solve_near(a, b, label)


def _check_info(info, S, label):
    assert list(info) == list(S._fieldnames) == ["before", "after", "zone", "lmon", "n_iter", "stop", "linear_astig_m"]
    for k in ("before", "after", "zone", "lmon", "n_iter"):
        a = info[k]
        assert isinstance(a, np.ndarray) and a.dtype == float
        if k == "n_iter" and not strict() and not measuring():
            continue            # the iteration counts are a solve's path: not compared on another machine (cause 5)
        if k in ("zone", "lmon") and not strict():       # the start is a solved design (cause 5): relative, RTOL_CONFOCAL_STATE
            rel_near(a, np.asarray(getattr(S, k), dtype=float).reshape(a.shape), label + "." + k, float(RTOL_CONFOCAL_STATE))
            continue
        solve_near(a, np.asarray(getattr(S, k), dtype=float).reshape(a.shape), label + "." + k)
    assert isinstance(info["stop"], list)
    want = [str(x) for x in np.atleast_1d(S.stop)]
    if strict():
        assert info["stop"] == want
    else:                                          # the stop reasons are the path's too (cause 5): written, not compared
        assert len(info["stop"]) == len(want)
        for x, y in zip(info["stop"], want):
            if x != y:
                measure_text(label + ".stop", x, y)
    _lin(info["linear_astig_m"], S.linear_astig_m, label + ".linear_astig_m")


@pytest.mark.parametrize("name", ["start", "start_opt"])
def test_confocal_start_info_and_text(name):
    r, c = _run()[name], getattr(REF, name)
    assert err_of(c)[0] == "" and r["err"] is None and r["warn"] == []
    t, info = r["out"]
    S = call_out(c, 1, 2)
    _check_info(info, S, "confocal." + name)
    if strict():
        printed_equal(r["printed"], printed_of(c), "%s\n--- MATLAB\n%s" % (r["printed"], printed_of(c)))
    else:      # another machine: the words and the count of numbers (the iteration counts are a path record, cause 5)
        measure_lines(r["printed"].split("\n"), printed_of(c).split("\n"), "confocal." + name + " printed")
        masked_lines_equal(r["printed"].split("\n"), printed_of(c).split("\n"), "confocal." + name + " printed")
    assert (r["printed"] == "") == (name == "start_opt")           # quiet prints nothing


@pytest.mark.parametrize("name", ["start", "start_opt"])
def test_confocal_start_telescope(name):
    """The returned telescope: its spec and deck (the conics are the layout's spheres, the Zernike departures are what
    the solves made) and its wavefront."""
    r, c = _run()[name], getattr(REF, name)
    sp = r["state"]["spec"]
    ref_spec = specio.spec_from_matlab(c.state.spec)
    n = len(sp["elt"])
    assert [e["kind"] for e in sp["elt"]][:3] == ["Reflector"] * 3 and [e["name"] for e in sp["elt"]][:3] == ["M1", "M2", "M3"]
    paths = []
    for k in range(n):
        for key in ("Kc", "Kr", "psi", "Vpt"):
            paths.append(("elt", k, key))
        # (the detector holds the key `freeform` too, with the value None on both sides: no coefficients to compare;
        # this list is used on another machine only, and the path of such an element reached `None["coef"]`)
        if isinstance(sp["elt"][k].get("freeform"), dict) and isinstance(ref_spec["elt"][k].get("freeform"), dict):
            paths.append(("elt", k, "freeform", "coef"))
            if sp["elt"][k]["freeform"].get("lmon") is not None and ref_spec["elt"][k]["freeform"].get("lmon") is not None:
                paths.append(("elt", k, "freeform", "lmon"))
    for i in range(len(sp.get("mirrors", []))):
        paths.extend([("mirrors", i, "conic"), ("mirrors", i, "R")])
    rel = {"lmon": float(RTOL_CONFOCAL_STATE)}           # the confocal start is a solved design: lmon, ZernCoef (cause 5)
    spec_equal_solved(sp, ref_spec, [], paths if not strict() else [], name + ".state.spec", rel_last=rel)
    if strict():
        a, b = r["state"]["txt"].split("\n"), str(c.state.txt).split("\n")
        assert a == b, [(i, x, y) for i, (x, y) in enumerate(zip(a, b)) if x != y][:3]
    else:
        deck_equal_solved(r["state"]["txt"], str(c.state.txt), {}, set(range(1, n + 1)), name + ".state",
                          rel_keys={"ZernCoef": (float(RTOL_CONFOCAL_STATE), ATOL_CONFOCAL_COEF_M),
                                    "lMon": float(RTOL_CONFOCAL_STATE)})
    W, M, rms = r["w"]
    S = c.w
    assert np.size(S.err) == 0
    solve_near(W, np.asarray(S.W, dtype=float), name + ".w.W")
    assert np.array_equal(M, np.asarray(S.M).astype(bool))
    near(rms, float(S.rms), name + ".w.rms", ATOL_PUPIL)         # the rms is a std made in numpy's order (as H2's recipe)


@pytest.mark.parametrize("name", ["fold", "fold_opt"])
def test_confocal_fold_recorded(name):
    r, c = _run()[name], getattr(REF, name)
    assert err_of(c)[0] == "" and r["err"] is None and r["warn"] == []
    tilt, info = r["out"]
    S = call_out(c, 1, 2)
    assert type(tilt) is float and tilt == float(call_out(c, 0, 2))
    assert list(info) == list(S._fieldnames) == ["tilts", "linear_astig_m", "converged"]
    assert info["converged"] is True and bool(S.converged)
    assert info["tilts"].shape == (1,) and info["tilts"][0] == float(S.tilts)         # converged at the layout's tilt
    _lin(info["linear_astig_m"], S.linear_astig_m, "confocal." + name + ".linear_astig_m")
    printed_equal(r["printed"], printed_of(c), "%s\n--- MATLAB\n%s" % (r["printed"], printed_of(c)))


def test_confocal_fold_reads_the_start_it_made():
    """The reading of the fold at the layout's own tilt IS the `start_opt`-free confocal start's `mean(linear_astig_m)`
    (nothing else enters it): `fold` (M2 at 7.06) read what `start` (the same layout and options) read, to the bit,
    and `fold_opt` (M3 at -4, quiet, the same layout) the same number again."""
    R = _run()
    a = R["fold"]["out"][1]["linear_astig_m"][0]
    b = R["fold_opt"]["out"][1]["linear_astig_m"][0]
    s = R["start"]["out"][1]["linear_astig_m"]
    assert a == b == (s[0] + s[1]) / 2


@pytest.mark.parametrize("name", ["bad_two", "bad_len"])
def test_confocal_start_layout_refusals(name):
    r, c = _run()[name], getattr(REF, name)
    ident, msg = err_of(c)
    assert ident == "macos:design:confocal_start:layout"
    assert r["err"] is not None and r["err"].identifier == ident and str(r["err"]) == msg
    assert r["printed"] == "" == printed_of(c)


# ---- by hand: what the record does not reach -----------------------------------------------------------------------
def test_image_distances_by_hand():
    """The paraxial chain: object at infinity, then s_k = 1/(1/f - 1/obj), obj = spacing - s_(k-1).  A concave
    R = 4 (f = 2), spacing 5, then a concave R = 2 (f = 1): s1 = 2, obj2 = 3, s2 = 1/(1 - 1/3) = 1.5; a convex third
    R = 6 (f = -3) at spacing 4: obj3 = 4 - 1.5 = 2.5, s3 = 1/(-1/3 - 1/2.5) = -1.3636...; a zero object distance
    (spacing = image distance) gives MATLAB's Inf, not an error."""
    lay = {"R": np.array([4.0, 2.0, 6.0]), "spacing": np.array([5.0, 4.0]), "convex": np.array([False, False, True])}
    s = image_distances_(lay)
    assert s[0] == 2.0 and abs(s[1] - 1.5) < 1e-15 and abs(s[2] - 1 / (-1 / 3 - 1 / 2.5)) < 1e-15 and s[2] < 0
    lay2 = {"R": np.array([4.0, 2.0, 6.0]), "spacing": np.array([2.0, 4.0]), "convex": np.zeros(3, dtype=bool)}
    s2 = image_distances_(lay2)                   # obj2 = 2 - 2 = 0: 1/(1/f - Inf) = 1/-Inf = -0
    assert s2[0] == 2.0 and s2[1] == 0.0 and math.copysign(1.0, s2[1]) == -1.0


def test_no_real_image_refusal():
    """A convex first mirror leaves a virtual image (s1 = f < 0): refused before any build, with MATLAB's text
    (`%.4g` of the distance), also for a layout of no `convex` field (all concave: collimated second leg)."""
    lay = {"D": 1.0, "wavelength": 5e-7, "R": np.array([8.0, 4.0, 6.0]), "spacing": np.array([3.0, 2.0]),
           "tilt_deg": np.array([1.0, 2.0, 3.0]), "convex": np.array([True, False, False])}
    with pytest.raises(DesignError) as e:
        confocal_start(lay, quiet=True)
    assert e.value.identifier == "macos:design:confocal_start:noRealImage"
    assert str(e.value) == ("mirror 1 leaves no real image (paraxial image -4 m after it): it cannot be figured "
                            "alone for a sharp image.")
    lay = dict(lay, convex=np.zeros(3, dtype=bool), spacing=np.array([4.0, 2.0]), R=np.array([8.0, 4.0, 6.0]))
    del lay["convex"]                             # the default: all concave; obj2 = 4 - 4 = 0 -> s2 = -0 : not > 0
    with pytest.raises(DesignError) as e:
        confocal_start(lay, quiet=True)
    assert e.value.identifier == "macos:design:confocal_start:noRealImage" and str(e.value).startswith("mirror 2 leaves")


def test_confocal_start_argument_checks():
    lay = _lay()
    for kw, ident in ((dict(field_arcmin=0), "MATLAB:validators:mustBePositive"),
                      (dict(zone_margin=0.9), "MATLAB:validators:mustBeGreaterThanOrEqual"),
                      (dict(modes=[3.5]), "MATLAB:validators:mustBeInteger"),
                      (dict(modes=[0, 3]), "MATLAB:validators:mustBePositive"),
                      (dict(model_size=[1, 2]), "MATLAB:validation:IncompatibleSize"),
                      (dict(type=5), "MATLAB:validation:UnableToConvert")):
        with pytest.raises(DesignError) as e:
            confocal_start(lay, **kw)
        assert e.value.identifier == ident, kw
    with pytest.raises(DesignError):
        confocal_start([1, 2])
    with pytest.raises(DesignError) as e:
        confocal_fold(lay, 0)
    assert e.value.identifier == "MATLAB:validators:mustBePositive"
    with pytest.raises(DesignError) as e:
        confocal_fold(lay, 1, tol_waves=0)
    assert e.value.identifier == "MATLAB:validators:mustBePositive"
    with pytest.raises(DesignError) as e:
        confocal_fold(lay, 4)
    assert e.value.identifier == "MATLAB:badsubscript"


def test_build_has_flats_after_the_mirror_being_figured():
    """While mirror 1 is figured the mirrors after it are FLAT (R = 1e9, concave) and spaced in equal steps of
    sImg(1) / (N - 1 + 1) toward its image; the layout's own spacing[0] is kept for mirror 1 -> 2 only until k:
    `sp(k:N-1)` replaces spacing k..N-1, so for k = 1 BOTH spacings are replaced (the second too)."""
    lay = _lay()
    lay["convex"] = np.asarray(lay["convex"]).astype(bool)
    sImg = image_distances_(lay)
    opts = {"modes": np.array([3.0]), "type": "BornWolf", "model_size": 128, "grid_npts": 21}
    t = build_(lay, 1, [None] * 3, sImg, opts)
    mir = t.spec["mirrors"]
    assert [m["R"] for m in mir] == [51.534, 1e9, 1e9]
    assert [m["convex"] for m in mir] == [False, False, False]
    step = sImg[0] / 3
    assert mir[0]["t"] == step and mir[1]["t"] == step and mir[2]["derive"] is True
    assert [m["tilt_deg"] for m in mir] == [-7.2, 7.06, -4.0]
    t2 = build_(lay, 2, [None] * 3, sImg, opts)
    mir = t2.spec["mirrors"]
    assert [m["R"] for m in mir] == [51.534, 8.871, 1e9] and [m["convex"] for m in mir] == [False, True, False]
    assert mir[0]["t"] == 22.0 and mir[1]["t"] == sImg[1] / 2          # mirror 1 -> 2 as laid out; 2 -> 3 a half step
    t3 = build_(lay, 3, [None] * 3, sImg, opts)
    assert [m["t"] for m in t3.spec["mirrors"][:2]] == [22.0, 31.0]    # k = N: the layout as given


def _fake_start(monkeypatch, f, seen):
    """Replace `confocal_start` in the module by a function of the tilt: `linear_astig_m = [f(tilt), f(tilt)]`."""
    def fake(lay, **kw):
        seen.append((np.array(lay["tilt_deg"], dtype=float), dict(kw)))
        v = f(float(lay["tilt_deg"][1]))
        return None, {"linear_astig_m": np.array([v, v])}
    monkeypatch.setattr(cf, "confocal_start", fake)


def test_fold_secant_steps(monkeypatch):
    """A fold whose astigmatism is linear in the tilt: y = 2e-6 * (x - 9): from 7 deg a step of 0.5 reads x = 7.5,
    then the secant lands on the root 9 at once; the reading there is 0 (<= tol) so the search stops converged with
    three trials.  The trials are [7, 7.5, 9], each read with the layout's other tilts as given, quiet, and
    confocal_start's options passed through."""
    seen = []
    _fake_start(monkeypatch, lambda x: 2e-6 * (x - 9.0), seen)
    lay = {"wavelength": 1e-6, "tilt_deg": np.array([1.0, 7.0, 3.0])}
    txt = io.StringIO()
    with contextlib.redirect_stdout(txt):
        tilt, info = confocal_fold(lay, 2, modes=[3, 4], field_arcmin=2, model_size=64, grid_npts=11)
    assert info["converged"] is True and tilt == info["tilts"][-1]
    assert info["tilts"].shape == (3,)
    assert info["tilts"][0] == 7.0 and info["tilts"][1] == 7.5
    assert info["tilts"][2] == 7.5 - (2e-6 * (7.5 - 9.0)) * (7.5 - 7.0) / ((2e-6 * (7.5 - 9.0)) - (2e-6 * (7.0 - 9.0)))
    assert abs(tilt - 9.0) < 1e-12 and abs(info["linear_astig_m"][-1]) <= 0.01 * 1e-6
    assert [list(s[0]) for s in seen] == [[1.0, 7.0, 3.0], [1.0, 7.5, 3.0], [1.0, tilt, 3.0]]
    for s in seen:                    # the options passed on: the modes the test ASKED for (not the default, not its own)
        kw = dict(s[1])
        modes = kw.pop("modes")
        assert np.array_equal(modes, np.array([3.0, 4.0])), modes
        assert kw == {"type": "BornWolf", "field_arcmin": 2.0, "model_size": 64.0, "grid_npts": 11.0, "quiet": True}
    lines = txt.getvalue().split("\n")
    assert lines[0] == "    M2 fold    7.0000 deg: astigmatism linear in field   -4.0000 waves at 2 arcmin"
    assert len(lines) == 4 and lines[3] == ""
    assert "waves at 2 arcmin" in lines[2]


def test_fold_not_converged_and_equal_readings(monkeypatch):
    """Not converged after max_steps trials: a DesignWarning with MATLAB's text and the BEST trial returned (the one of
    least |reading|, the first of equals).  A flat reading (y == y0) stops the search after the second trial."""
    seen = []
    _fake_start(monkeypatch, lambda x: 1e-5 * (x - 20.0) ** 2 + 1e-7, seen)       # no root: the minimum is 1e-7 at 20
    lay = {"wavelength": 1e-6, "tilt_deg": np.array([0.0, 17.0, 0.0])}
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        tilt, info = confocal_fold(lay, 2, step_deg=1.0, tol_waves=1e-9, max_steps=3, quiet=True)
    assert info["converged"] is False and info["tilts"].shape == (3,)
    best = int(np.argmin(np.abs(info["linear_astig_m"])))
    assert tilt == info["tilts"][best]
    assert len(w) == 1 and w[0].message.identifier == "macos:design:confocal_fold:notConverged"
    assert str(w[0].message) == "M2 fold: %.3g waves of linear astigmatism left at %.4f deg after 3 trials." % (
        abs(info["linear_astig_m"][best]) / 1e-6, tilt)
    # a flat reading: y(7.5) == y(7), so the step cannot be made: the search stops with two trials, not converged
    seen.clear()
    _fake_start(monkeypatch, lambda x: 5e-7, seen)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        tilt, info = confocal_fold({"wavelength": 1e-6, "tilt_deg": np.array([0.0, 7.0, 0.0])}, 2, quiet=True)
    assert info["tilts"].tolist() == [7.0, 7.5] and info["converged"] is False and tilt == 7.0     # first of equals
    assert len(w) == 1 and "after 2 trials" in str(w[0].message)


def test_fold_nan_reading_best_skips_nan(monkeypatch):
    """MATLAB's `min` skips NaN: a NaN reading is never the best trial."""
    seen = []
    vals = iter([float("nan"), 2e-6, 3e-6])
    monkeypatch.setattr(cf, "confocal_start", lambda lay, **kw: (None, {"linear_astig_m": np.array([next(vals)] * 2)}))
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        tilt, info = confocal_fold({"wavelength": 1e-6, "tilt_deg": np.array([0.0, 7.0, 0.0])}, 2, max_steps=3, quiet=True)
    # trials: 7 (NaN), 7.5 (2e-6); the secant step from a NaN reading is NaN, so the third trial is at NaN (3e-6)
    assert np.isnan(info["linear_astig_m"][0]) and np.isnan(info["tilts"][2]) and tilt == 7.5


def test_modes_given_as_a_column_are_a_row_as_matlabs_arguments_block_makes_them():
    """H3 of FIXES_D5_T_round2.  `modes (1,:) double` in confocal_start.m / confocal_fold.m: MATLAB takes a column vector
    for a `(1,:)` argument and makes it a row.  The matrix of two rows and two columns is refused."""
    row = cf._modes_arg([3, 4, 5, 9])
    col = cf._modes_arg(np.array([[3.0], [4.0], [5.0], [9.0]]))
    assert row.tolist() == col.tolist() == [3.0, 4.0, 5.0, 9.0] and col.shape == (4,)
    assert cf._modes_arg(np.zeros((0, 0))).size == 0                    # MATLAB's [] is accepted
    from pymacos.design.errors import DesignError
    with pytest.raises(DesignError) as e:
        cf._modes_arg(np.array([[3, 4], [5, 9]]))
    assert e.value.identifier == "MATLAB:validation:IncompatibleSize"
    with pytest.raises(DesignError) as e:
        cf._modes_arg(np.array([[3.0], [4.5]]))                          # a column is checked as a row is
    assert e.value.identifier == "MATLAB:validators:mustBeInteger"
