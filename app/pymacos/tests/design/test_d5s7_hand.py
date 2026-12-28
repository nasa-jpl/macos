"""Step D5, slice 7: tests of the freeform and asphere methods that no stored run reaches, derived by hand from TEL 1512
to 1792.  Each carries `# not yet compared with MATLAB`.  The engine is patched out: no deck is loaded and no ray is
traced (the stored runs, which do both, are in test_d5s7_optimize_freeform.py and test_d5s7_aspheres.py)."""
import math

import numpy as np
import pytest

from d5_cases import ALL_CASES, Diff, resolve
from pymacos.design.errors import DesignError
from pymacos.design.telescope import freeform as freeform_mod


class Stop(BaseException):
    """Raised by a patched call to leave the method where the test wants it (not an Exception: chief_at_detector_
    swallows those)."""


def _no_pupil(t):
    """A resolved tma_fp whose `pupil_on_` adds nothing (so that no engine call is made before the seed is set)."""
    t = resolve(ALL_CASES["tma_fp"]())
    t.pupil_on_ = lambda: {"added": False, "at": None, "zElt": None}

    def stop(*a, **k):
        raise Stop()
    t.hold_image_ = stop                       # the first engine call after the seeds and the field set-up
    return t


def _run_to_the_seed(t, elts, **kw):
    with pytest.raises(Stop):
        t.optimize_freeform(elts, **kw)
    return t.spec["elt"]


# ---- optimize_freeform: the seed and the inherited lmon (TEL 1631 to 1648) ----------------------------------------------------
def test_an_omitted_lmon_inherits_the_stored_one_and_the_seed_is_the_stored_coefficients():
    # not yet compared with MATLAB: the stored run f04_seed shows the result of a solve from such a seed; this tests the
    # seed and the lmon directly
    t = _no_pupil(None)
    t.set_freeform(3, [5, 6, 7], [1e-8, 2e-8, 3e-8], lmon=0.31, type="Fringe")
    elt = _run_to_the_seed(t, 3, modes=[7, 5, 9])                 # lmon not said, type not said
    ff = elt[2]["freeform"]
    assert ff["modes"].tolist() == [7.0, 5.0, 9.0]
    assert ff["coef"].tolist() == [3e-8, 1e-8, 0.0]               # the stored value of each asked mode, 0 for mode 9
    assert ff["lmon"] == 0.31                                     # inherited
    assert ff["type"] == "ANSI"                                   # the type is the call's, not inherited


def test_a_given_lmon_wins_over_the_stored_one_and_a_stored_nan_stays_nan():
    # not yet compared with MATLAB: TEL 1642 to 1645
    t = _no_pupil(None)
    t.set_freeform(3, [5, 6], [1e-8, 2e-8], lmon=0.31)
    t.set_freeform(2, [5], [4e-8])                                # no lmon: NaN
    elt = _run_to_the_seed(t, [3, 2], modes=[5, 6], lmon=[0.2, float("nan")])
    assert elt[2]["freeform"]["lmon"] == 0.2
    assert elt[2]["freeform"]["coef"].tolist() == [1e-8, 2e-8]
    assert math.isnan(elt[1]["freeform"]["lmon"])                 # stored NaN: nothing to inherit
    assert elt[1]["freeform"]["coef"].tolist() == [4e-8, 0.0]


def test_a_repeated_element_keeps_its_first_lmon():
    # not yet compared with MATLAB: the stored run f07_repeat (elts [3 3 2], lmon [0.25 0.9 0.2]) shows it in its deck
    t = _no_pupil(None)
    elt = _run_to_the_seed(t, [3, 3, 2], modes=[5, 6], lmon=[0.25, 0.9, 0.2])
    assert elt[2]["freeform"]["lmon"] == 0.25 and elt[1]["freeform"]["lmon"] == 0.2
    assert elt[0]["freeform"] is None


def test_the_validators_of_optimize_freeform_run_before_anything_else():
    # not yet compared with MATLAB: the shapes of MATLAB's `arguments` block (the stored refusals are the ten of REF.errors)
    t = ALL_CASES["tma_fp"]()
    for kw, ident in (({"modes": [5.5]}, "MATLAB:validators:mustBeInteger"),
                      ({"modes": [0, 5]}, "MATLAB:validators:mustBePositive"),
                      ({"fields": [[1.0, 2.0, 3.0]]}, "MATLAB:validation:IncompatibleSize"),
                      ({"beam_pos_fov": np.zeros((2, 2))}, "MATLAB:validation:IncompatibleSize"),
                      ({"hold_image": [True, False]}, "MATLAB:validators:mustBeScalarOrEmpty"),
                      ({"max_iters": [1.0, 2.0]}, "MATLAB:validation:IncompatibleSize"),
                      ({"type": 3}, "MATLAB:validation:UnableToConvert")):
        with pytest.raises(DesignError) as ei:
            t.optimize_freeform(3, **kw)
        assert ei.value.identifier == ident, kw
    assert t.spec["elt"] == []                                    # nothing was resolved or built


def test_the_weights_and_lmon_refusals_name_their_counts():
    # not yet compared with MATLAB: the messages (the stored refusals compare identifiers)
    t = _no_pupil(None)
    with pytest.raises(DesignError) as ei:
        t.optimize_freeform([2, 3], lmon=[0.1, 0.2, 0.3])
    assert "(2)" in str(ei.value)
    with pytest.raises(DesignError) as ei:
        t.optimize_freeform(3, weights=[1, 1])
    assert ei.value.identifier == "macos:design:Telescope:optfree:weights" and "= 3 entries" in str(ei.value)


# ---- optimize_aspheres: the merit (TEL 1768 to 1792) -------------------------------------------------------------------------
def _stubbed(monkeypatch, rms=None):
    """A resolved tma_fp with no engine: `build` counts its calls, `pupil_opd_` and `fit_rms_` return what the test
    says, `pupil_on_` and `pupil_off_` do nothing, and `fminsearch` is a spy that evaluates the merit where told."""
    t = resolve(ALL_CASES["tma_fp"]())
    log = {"builds": [], "fits": 0, "nm": []}
    t.pupil_on_ = lambda: {"added": False, "at": None, "zElt": None}
    t.pupil_off_ = lambda tok, rebuild: log.setdefault("off", rebuild) and None
    t.build = lambda path="", **kw: log["builds"].append(kw)
    t.pupil_opd_ = lambda: (np.ones((5, 5)), np.ones((5, 5), dtype=bool))

    def fit(W, M, what):
        log["fits"] += 1
        assert what == "tilt"
        return rms(log["fits"]) if callable(rms) else rms
    t.fit_rms_ = fit
    return t, log


def test_the_merit_is_1e3_outside_xmax_and_leaves_the_spec_alone(monkeypatch):
    # not yet compared with MATLAB: TEL 1775 (the bound comes first)
    t, log = _stubbed(monkeypatch, rms=1e-8)
    seen = {}

    def spy(fun, x0, **kw):
        seen["kw"], seen["x0"] = kw, np.array(x0)
        before = t.spec
        n = len(log["builds"])
        seen["out"] = fun(np.array([0.0, 0.0, 0.0, 0.0, 26.0, 0.0]))     # one term over xmax = 25
        seen["out_neg"] = fun(np.array([-25.5, 0, 0, 0, 0, 0]))
        seen["same_builds"] = len(log["builds"]) == n
        seen["same_spec"] = Diff(t.spec, before, tol=0).out == []
        seen["edge"] = fun(np.array([25.0, 0, 0, 0, 0, 0]))               # |x| = xmax is inside (the test is >)
        return np.array(x0), 0.5, 1, {}
    monkeypatch.setattr(freeform_mod, "fminsearch", spy)
    t.optimize_aspheres([1, 3], nterms=3, max_evals=40)
    assert seen["out"] == 1e3 and seen["out_neg"] == 1e3
    assert seen["same_builds"] is True and seen["same_spec"] is True
    assert seen["edge"] == pytest.approx(1e-8 / 633e-9)
    assert seen["x0"].tolist() == [0.0] * 6
    assert seen["kw"] == {"max_fun_evals": 40, "max_iter": 40, "tol_fun": 1e-4, "tol_x": 1e-3}


def test_the_terms_are_laid_out_column_major_and_scaled(monkeypatch):
    # not yet compared with MATLAB: TEL 1770 and 1776 to 1778: reshape(x, nt, ne) is column-major
    t, log = _stubbed(monkeypatch, rms=1e-8)
    seen = {}

    def spy(fun, x0, **kw):
        fun(np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0]))
        seen["asph"] = {k: t._spec["elt"][k]["asph"].copy() for k in (0, 2)}
        seen["other"] = t._spec["elt"][1]["asph"]
        seen["build"] = log["builds"][-1]
        return np.array(x0), 0.5, 1, {}
    monkeypatch.setattr(freeform_mod, "fminsearch", spy)
    t.optimize_aspheres([1, 3], nterms=3)
    lam, h = 633e-9, 0.5
    scale = np.array([lam / h ** 4, lam / h ** 6, lam / h ** 8])
    assert np.array_equal(seen["asph"][0], np.array([1.0, 2.0, 3.0]) * scale)      # element 1: x[0:3]
    assert np.array_equal(seen["asph"][2], np.array([4.0, 5.0, 6.0]) * scale)      # element 3: x[3:6]
    assert seen["other"] is None                                                   # element 2 untouched
    assert seen["build"] == {"init": False}                                        # a build without init
    assert log["off"] is True                                                      # pupil_off_(tok, true) at the end


def test_a_nonfinite_merit_is_1e3(monkeypatch):
    # not yet compared with MATLAB: TEL 1783
    t, log = _stubbed(monkeypatch, rms=float("nan"))
    seen = {}

    def spy(fun, x0, **kw):
        seen["v"] = fun(np.array([1.0, 0.0]))
        return np.array(x0), 0.5, 1, {}
    monkeypatch.setattr(freeform_mod, "fminsearch", spy)
    res = t.optimize_aspheres(2, nterms=2, max_evals=7)
    assert seen["v"] == 1e3
    assert res["wfe_before"] == 1e3 and res["wfe_after"] == 0.5


def test_optimize_aspheres_result_and_validators(monkeypatch):
    # not yet compared with MATLAB: the shape of the result and the `arguments` block (TEL 1761 to 1767)
    t, log = _stubbed(monkeypatch, rms=2e-8)
    monkeypatch.setattr(freeform_mod, "fminsearch", lambda fun, x0, **kw: (np.array(x0), fun(np.array(x0)), 1, {}))
    res = t.optimize_aspheres([3, 1])
    assert list(res) == ["wfe_before", "wfe_after", "elts", "nterms"]
    assert res["elts"].tolist() == [3.0, 1.0] and res["nterms"] == 3.0
    assert res["wfe_before"] == res["wfe_after"] == pytest.approx(2e-8 / 633e-9)
    for bad, ident in ((0, "MATLAB:validators:mustBePositive"), (2.5, "MATLAB:validators:mustBeInteger")):
        with pytest.raises(DesignError) as ei:
            t.optimize_aspheres(bad)
        assert ei.value.identifier == ident
