"""Step D6, part H2: `pupilq.pupil_quality` against MATLAB's stored answers (ref/d6/d6_helpers.mat, REF.pup_*).

Each of the three telescopes is run ONCE in the order of ref/d6/export_d6_helpers.m (`t.build()`,
`t.add_pupil(...)`, then `pupil_quality(n)`, `pupil_quality()`, `pupil_quality(n, quiet=True)`, the wavefront
after), because the engine carries its state from one call to the next.  The calls that follow in the export
(`design_report`) belong to part H3 and are not made here."""
import numpy as np
import pytest

from d6_cases import seen_or_skip
from d6_cases_h2 import (ATOL_PUPIL, PUPIL_CASES, SEEN, _flat, call_out, err_id, exact, fitted, load_ref_helpers,
                         printed, raised_id, run_printing)
from d5_cases import near, snap_txt, state_equal_txt, strict, text_equal_near
from pymacos.design import session
from pymacos.design.pupilq import perpbasis_, pupil_quality, zbasis_, zfit_

pytestmark = pytest.mark.needs_macos

REF = load_ref_helpers()
NAMES = ["tma_fp", "sz_tma", "tma_bias_decenter"]
EXACT_KEYS = ["vertex", "normal", "chief_vs_fex", "radius", "diameter", "sag_pv", "uv", "sag"]
# numbers that come out of the least-squares fit (and the rms of a vector): MATLAB's last bits are not numpy's
FIT_KEYS = ["defocus", "astig", "coma", "spherical", "tilt", "zern", "fit_resid"]
_RUNS = {}


def _run(name):
    if name in _RUNS:
        return _RUNS[name]
    session.macos(256)
    R = getattr(REF, "pup_" + name)
    t = PUPIL_CASES[name]()
    t.build()
    t.add_pupil(len(t.spec["elt"]))
    o = {"t": t, "state0": snap_txt(t)}
    n = len(t.spec["elt"]) - 1
    o["n"] = n
    o["pq"] = run_printing(pupil_quality, n)
    o["pq_def"] = run_printing(pupil_quality)
    o["pq_quiet"] = run_printing(pupil_quality, n, quiet=True)
    W, M, rms = t.wavefront()
    o["w_pq"] = (W, M, rms)
    _RUNS[name] = o
    return o


def _check_pq(py, call, label):
    ref = call_out(call)
    assert list(py) == list(ref._fieldnames), label
    for k in EXACT_KEYS:
        exact(py[k], _flat(getattr(ref, k)).reshape(np.shape(py[k])), "%s.%s" % (label, k))
    scale = float(np.max(np.abs(_flat(ref.zern))))
    for k in FIT_KEYS:
        fitted(py[k], _flat(getattr(ref, k)).reshape(np.shape(py[k])), "%s.%s" % (label, k), scale)
    exact(py["sag_rms"], float(ref.sag_rms), label + ".sag_rms")             # sqrt(mean(x.^2)): equal
    assert py["names"] == [str(s) for s in ref.names], label
    assert py["npass"] == int(ref.npass) and py["ep_elt"] == int(ref.ep_elt)
    assert type(py["npass"]) is int and type(py["ep_elt"]) is int


@pytest.mark.parametrize("name", NAMES)
def test_state_before(name):
    o, R = _run(name), getattr(REF, "pup_" + name)
    state_equal_txt(o["state0"], R.state0, name + ".state0")


@pytest.mark.parametrize("name", NAMES)
@pytest.mark.parametrize("call", ["pq", "pq_def", "pq_quiet"])
def test_recorded_call(name, call):
    o, R = _run(name), getattr(REF, "pup_" + name)
    c = getattr(R, call)
    assert err_id(c) == ""
    py, text = o[call]
    _check_pq(py, c, "%s.%s" % (name, call))
    if call == "pq_quiet":
        assert text == "" and printed(c) == ""
    else:
        if strict():
            assert text == printed(c), "%s.%s:\n%s\nMATLAB:\n%s" % (name, call, text, printed(c))
        else:
            text_equal_near(text, printed(c), "%s.%s printed" % (name, call))


@pytest.mark.parametrize("name", NAMES)
def test_default_element_is_the_one_before_the_last(name):
    o, R = _run(name), getattr(REF, "pup_" + name)
    assert o["pq_def"][0]["ep_elt"] == o["n"] == int(R.ep_elt) == int(call_out(R.pq_def).ep_elt)


@pytest.mark.parametrize("name", NAMES)
def test_three_calls_agree_with_each_other(name):
    """The nominal trace is restored after each call: a call after another gives the same pupil, to the bit."""
    o = _run(name)
    a, b, c = o["pq"][0], o["pq_def"][0], o["pq_quiet"][0]
    for k in a:
        assert np.array_equal(np.asarray(a[k], dtype=object) if k == "names" else a[k],
                              np.asarray(b[k], dtype=object) if k == "names" else b[k]), k
        assert np.array_equal(np.asarray(a[k], dtype=object) if k == "names" else a[k],
                              np.asarray(c[k], dtype=object) if k == "names" else c[k]), k


@pytest.mark.parametrize("name", NAMES)
def test_wavefront_after(name):
    o, R = _run(name), getattr(REF, "pup_" + name)
    W, M, rms = o["w_pq"]
    S = R.w_pq
    assert np.size(S.err) == 0
    exact(W, np.asarray(S.W, dtype=float), name + ".w_pq.W")
    assert np.array_equal(M, np.asarray(S.M).astype(bool)), name + ".w_pq.M"
    near(rms, float(S.rms), name + ".w_pq.rms", ATOL_PUPIL)


def test_zz_table_of_differences():
    """The largest difference from MATLAB of each fitted number, and the scale it is compared at (run with -s).  It
    reports what the recorded calls compared; run alone (`-k zz`) nothing was compared and it skips, with the reason."""
    for n in NAMES:
        _run(n)
    print()
    for label in sorted(SEEN):
        d, sc = SEEN[label]
        print("%-40s max |diff| %.3g   scale %.3g   rel %.2g" % (label, d, sc, d / sc if sc else 0.0))
    from d6_cases_h2 import FIT_RTOL
    for n in NAMES:                                   # it asserts what it reports: every fitted number was compared
        for call in ("pq", "pq_def", "pq_quiet"):
            for k in FIT_KEYS:
                d, sc = seen_or_skip(SEEN, "%s.%s.%s" % (n, call, k))
                assert sc > 0 and (d <= FIT_RTOL * sc or not strict()), (n, call, k, d, sc)


# ---- hand tests: branches the record does not reach ------------------------------------------------------------
def test_ep_elt_must_be_a_positive_integer():
    session.macos(256)
    assert raised_id(pupil_quality, 2.5, quiet=True) == "MATLAB:validators:mustBeInteger"
    assert raised_id(pupil_quality, 0, quiet=True) == "MATLAB:validators:mustBePositive"
    assert raised_id(pupil_quality, [1, 2], quiet=True) == "MATLAB:validation:IncompatibleSize"
    assert raised_id(pupil_quality, 3, quiet=[True, False]) == "MATLAB:validation:IncompatibleSize"


def test_zernike_fit_recovers_known_coefficients():
    """A surface made from the basis with known coefficients is fitted back, and the basis has the Zernike
    values at known points (unit disk: Z4 = 2 r^2 - 1; coma (3 r^2 - 2) u; spherical 6 r^4 - 6 r^2 + 1)."""
    rg = np.random.RandomState(3)
    r = np.sqrt(rg.rand(400))
    a = 2 * np.pi * rg.rand(400)
    u, v = r * np.cos(a), r * np.sin(a)
    c0 = np.array([0.3, -0.2, 0.5, 1.1, -0.7, 0.4, 0.25, -0.15, 0.05])
    B = zbasis_(u, v)
    c, names = zfit_(u, v, B @ c0)
    assert np.max(np.abs(c - c0)) < 1e-12
    assert names == ["piston", "tilt_x", "tilt_y", "defocus", "astig0", "astig45", "coma_x", "coma_y", "spherical"]
    b = zbasis_(np.array([0.5]), np.array([0.5]))[0]          # r^2 = 0.5
    assert np.allclose(b, [1, 0.5, 0.5, 0.0, 0.0, 0.5, (1.5 - 2) * 0.5, (1.5 - 2) * 0.5, 6 * 0.25 - 3 + 1])


def test_perpbasis_is_orthonormal_and_switches_axis_near_x():
    for n in (np.array([0.0, 0.0, 1.0]), np.array([0.3, -0.4, 0.8660254037844386]), np.array([1.0, 0.1, 0.0])):
        n = n / np.linalg.norm(n)
        a1, a2 = perpbasis_(n)
        assert abs(a1 @ n) < 1e-15 and abs(a2 @ n) < 1e-15 and abs(a1 @ a2) < 1e-15
        assert abs(np.linalg.norm(a1) - 1) < 1e-15 and abs(np.linalg.norm(a2) - 1) < 1e-15
        assert np.allclose(np.cross(n, a1), a2)
    a1, _ = perpbasis_(np.array([0.0, 0.0, 1.0]))
    assert np.allclose(a1, [1, 0, 0])                          # x is not near n
    a1, _ = perpbasis_(np.array([1.0, 0.0, 0.0]))
    assert np.allclose(a1, [0, 1, 0])                          # n along x: y is taken


# ---- H7: the errors of MATLAB's `fex` (read from fex.m; no record reaches them) ----------------------------------------
def _built(name):
    from d5_cases import ALL_CASES
    t = ALL_CASES[name]()
    session.macos(t.spec["model_size"])
    t.build()
    return t


def test_fex_too_few_elements():
    """A deck of three elements (M1, M2, FP): `macos:fex:tooFewElts`, with the element count in the message."""
    from pymacos.design.errors import DesignError
    _built("cass")
    assert session.engine().num_elt() == 3
    with pytest.raises(DesignError) as e:
        pupil_quality(2, quiet=True)
    assert e.value.identifier == "macos:fex:tooFewElts"
    assert str(e.value) == "fex: needs more than 3 elements (have 3)."


def test_fex_no_pupil_element():
    """A deck whose element nElt-1 is a mirror (no `add_pupil`): `macos:fex:noPupilElt`, naming the element and its type."""
    from pymacos.design.errors import DesignError
    _built("tma_fp")
    assert session.engine().num_elt() == 4
    with pytest.raises(DesignError) as e:
        pupil_quality(3, quiet=True)
    assert e.value.identifier == "macos:fex:noPupilElt"
    assert str(e.value) == (
        "fex could not find the exit pupil: element 3 (nElt-1) is a Reflector, not a Return/Reference surface, so "
        "this Rx has no exit-pupil element to place.  Add one -- macos.design.Telescope.add_pupil, or the "
        "FP-Return-before-ExitPupil 2-pass recipe.")


def test_fex_no_stop():
    """A deck with its exit pupil but no aperture stop (the `ApStop=` line taken out of the deck and the deck
    loaded): `macos:fex:noStop`."""
    import os
    import tempfile
    from pymacos.design.errors import DesignError
    t = _built("tma_fp")
    t.add_pupil(len(t.spec["elt"]))
    txt = snap_txt(t)["txt"]
    lines = txt.split("\n")
    keep = [x for x in lines if not x.strip().startswith("ApStop=")]
    assert len(keep) == len(lines) - 1
    pupil_quality(len(t.spec["elt"]) - 1, quiet=True)            # with the stop: fine
    fd, path = tempfile.mkstemp(suffix=".in")
    try:
        os.write(fd, "\n".join(keep).encode("utf-8"))
        os.close(fd)
        with session.quiet():
            session.engine().load(path)
        with pytest.raises(DesignError) as e:
            pupil_quality(len(t.spec["elt"]) - 1, quiet=True)
    finally:
        os.remove(path)
    assert e.value.identifier == "macos:fex:noStop"
    assert str(e.value).startswith("fex could not find the exit pupil: no aperture stop is set, so the chief ray")
    assert str(e.value).endswith('call macos.stop(iElt) before macos.fex.')
