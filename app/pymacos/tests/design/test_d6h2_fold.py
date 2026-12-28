"""Step D6, part H2: `confocal.linear_astig_fold` against MATLAB's stored answers (REF.fold: four layouts, k = 1, 2,
3), and hand tests of its branches."""
import math

import numpy as np
import pytest

from d6_cases_h2 import load_ref_helpers, raised_id, err_id, call_out
from pymacos.design.confocal import linear_astig_fold
from pymacos.design.errors import DesignError

REF = load_ref_helpers()
LAYS = [{f: np.atleast_1d(getattr(L, f)) if f != "D" and f != "wavelength" else float(getattr(L, f))
         for f in L._fieldnames} for L in REF.fold.lay]
CASES = [(a, k) for a in range(4) for k in (1, 2, 3)]


def _same(a, b):
    return np.array_equal(np.asarray(a, dtype=float), np.asarray(b, dtype=float), equal_nan=True)


@pytest.mark.parametrize("a,k", CASES)
def test_recorded_call(a, k):
    c = REF.fold.res[a, k - 1]
    assert err_id(c) == ""
    tilt, info = linear_astig_fold(LAYS[a], k)
    ref_tilt, ref_info = call_out(c, 0), call_out(c, 1)
    assert type(tilt) is float
    # the four fields of info: equal to the last bit
    assert list(info) == list(ref_info._fieldnames)
    for f in info:
        assert _same(info[f], getattr(ref_info, f)), "%d,%d info.%s: %r vs %r" % (a, k, f, info[f], getattr(ref_info, f))
    # the tilt: MATLAB's `atand` is `mlmath.atand` (fdlibm's arc tangent): equal to the last bit (it was compared at
    # relative 2e-15 on three of the twelve before the library used it)
    if np.isnan(ref_tilt):
        assert math.isnan(tilt)
    else:
        assert tilt == ref_tilt, (a, k, tilt, ref_tilt)


def test_the_four_layouts_are_the_recorded_ones():
    """The layouts read from the record are the four of the export (3, 3, 3 and 4 mirrors; the last with a convex
    second mirror), and the port's answer for each has one number a mirror in each of its vectors."""
    assert [len(l["R"]) for l in LAYS] == [3, 3, 3, 4]
    assert LAYS[3]["convex"].tolist() == [False, True, False, False]
    for a, lay in enumerate(LAYS):
        _t, info = linear_astig_fold(lay, 1)
        assert [len(info[f]) for f in ("m", "image_m", "weights")] == [len(lay["R"])] * 3


def test_layout_with_a_mirror_at_the_focus_gives_nan_not_an_error():
    """Layout 4's second mirror stands at the first's focus: Inf and NaN weights; MATLAB's `abs(NaN) < 1e-12` is
    false, so no error, and the result is NaN (as recorded)."""
    tilt, info = linear_astig_fold(LAYS[3], 1)
    assert math.isnan(tilt) and math.isnan(info["efl_m"]) and math.isinf(info["m"][1])


# ---- hand tests -------------------------------------------------------------------------------------------------------
def test_hand_two_mirror_chain():
    """R = [4, 2] (f = 2, 1), spacing 1: the second mirror sees a virtual object 1 m past it (s = -1), s' = 0.5,
    m2 = -0.5; weights (1+m1) m2 = -0.5 and 1+m2 = 0.5; so tan t2 = -(-0.5 tan t1)/0.5 = tan t1."""
    lay = {"R": [4.0, 2.0], "spacing": [1.0], "tilt_deg": [10.0, 0.0], "convex": [False, False]}
    tilt, info = linear_astig_fold(lay, 2)
    assert abs(tilt - 10.0) < 1e-12
    assert np.allclose(info["m"], [0.0, -0.5]) and np.allclose(info["image_m"], [2.0, 0.5])
    assert np.allclose(info["weights"], [-0.5, 0.5]) and abs(info["efl_m"] - 1.0) < 1e-15
    tilt1, _ = linear_astig_fold({**lay, "tilt_deg": [0.0, 10.0]}, 1)     # and the other way: w1 t1 = -w2 t2, tan t1 = tan t2
    assert abs(tilt1 - 10.0) < 1e-12


def test_convex_missing_or_empty_means_all_concave():
    lay = {"R": [4.0, 2.0], "spacing": [1.0], "tilt_deg": [10.0, 0.0]}
    a = linear_astig_fold(lay, 2)
    b = linear_astig_fold({**lay, "convex": [False, False]}, 2)
    c = linear_astig_fold({**lay, "convex": []}, 2)
    assert a[0] == b[0] == c[0] and _same(a[1]["m"], b[1]["m"])
    d = linear_astig_fold({**lay, "convex": [False, True]}, 2)           # a convex M2 (f = -1) changes it
    assert not _same(d[1]["m"], a[1]["m"])


def test_mirror_beyond_the_chain_is_refused():
    lay = {"R": [4.0, 2.0], "spacing": [1.0], "tilt_deg": [10.0, 0.0]}
    assert raised_id(linear_astig_fold, lay, 3) == "linear_astig_fold:mirror"
    with pytest.raises(DesignError, match="mirror 3 of 2."):
        linear_astig_fold(lay, 3)


def test_mirror_without_lever_is_refused():
    """An infinite spacing makes m2 = 0, so mirror 1 has weight (1+0)*0 = 0."""
    lay = {"R": [4.0, 2.0], "spacing": [math.inf], "tilt_deg": [10.0, 3.0]}
    assert raised_id(linear_astig_fold, lay, 1) == "linear_astig_fold:noLever"


def test_k_must_be_a_positive_integer():
    lay = {"R": [4.0, 2.0], "spacing": [1.0], "tilt_deg": [10.0, 0.0]}
    assert raised_id(linear_astig_fold, lay, 1.5) == "MATLAB:validators:mustBeInteger"
    assert raised_id(linear_astig_fold, lay, 0) == "MATLAB:validators:mustBePositive"
    assert raised_id(linear_astig_fold, lay, [1, 2]) == "MATLAB:validation:IncompatibleSize"
