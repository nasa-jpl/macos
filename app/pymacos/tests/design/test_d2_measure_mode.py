"""The measuring mode of the offset imager's tests (PYDESIGN_MEASURE) lets a finite numeric difference above its bound
through and nothing else: no engine.  In both modes a shape mismatch, a NaN-place mismatch, a count, a flag, a name and
any comparison whose bound is 0 still fail."""
import numpy as np
import pytest

from test_d2a_common import bad_entries, below, close_rel, maxabs, maxrel, passes
from test_d2b_common import abs_diff, rel_diff
from test_d2c_common import arr_rel_max, bad_diffs, design_diffs


@pytest.fixture(params=[False, True], ids=["normal", "measuring"])
def mode(request, monkeypatch, tmp_path):
    if request.param:
        monkeypatch.setenv("PYDESIGN_MEASURE", str(tmp_path / "m.csv"))
    else:
        monkeypatch.delenv("PYDESIGN_MEASURE", raising=False)
    return request.param


def test_a_shape_mismatch_fails_in_both_modes(mode):
    a, b = np.array([1.0, 2.0]), np.array([1.0, 2.0, 3.0])
    for f in (abs_diff, rel_diff):
        d = f(a, b, "x")
        assert d == np.inf and not passes(d, 1e-9) and not below(d, 1e-9)
    assert maxabs("x", a, b) == np.inf and maxrel("x", a, b) == np.inf and arr_rel_max(a, b, "x") == np.inf
    assert not close_rel("x", a, b, 1e-3)


def test_a_nan_place_mismatch_fails_in_both_modes(mode):
    a, b = np.array([1.0, np.nan]), np.array([1.0, 2.0])
    for f in (abs_diff, rel_diff):
        assert f(a, b, "x") == np.inf
    assert arr_rel_max(a, b, "x") == np.inf and not close_rel("x", a, b, 1e-3)
    assert abs_diff(a, a.copy(), "x") == 0.0                    # NaN in the same place is not a difference


def test_a_wrong_count_or_a_zero_bound_fails_in_both_modes(mode):
    assert not passes(abs_diff(3, 4), 0.0)                      # a count: bound 0
    assert not passes(1e-30, 0.0 - 1.0) and not below(1e-30, 0.0)
    assert bad_entries({"nrays": (1.0, 0.0, "count")}) == {"nrays": (1.0, 0.0, "count")}
    assert not close_rel("x", [1.0, 0.5], [1.0, 0.0], 1e-3)     # a stored 0 must be matched exactly


def test_a_finite_number_above_its_bound_is_let_through_only_when_measuring(mode):
    d = abs_diff([1.0 + 1e-3], [1.0], "x")
    assert d > 1e-9
    assert passes(d, 1e-9) is mode and below(d, 1e-9) is mode
    assert close_rel("x", [1.0 + 1e-3], [1.0], 1e-9) is mode
    assert (bad_entries({"a": (d, 1e-9, "m")}) == {}) is mode
    # not a finite number: never let through
    assert not passes(float("nan"), 1e-9) and not passes(float("inf"), 1e-9)


def test_a_design_with_a_wrong_name_or_modes_fails_in_both_modes(mode):
    z = dict(modes=np.array([4.0, 5.0]), coef=np.array([1.0, 2.0]), lMon=1.0)

    def X(**kw):
        d = dict(R=np.array([1.0, 2.0]), K=np.zeros(2), asph=np.zeros((2, 2)), yde=np.zeros(2), ade=np.zeros(2),
                 z_m1=1.0, spacings=np.ones(2), stopC=np.zeros(3), fpa_refit=np.zeros(2), EPD_m=1.0, WL_m=1e-6,
                 sampling=21.0, fpa=dict(Vpt=np.zeros(3), psi=np.array([0.0, 0.0, 1.0])), zern=[dict(z), None, None],
                 eliminate="R3", stop_fixed=True, name="a")
        d.update(kw)
        return d
    base = X()
    assert bad_diffs(design_diffs(base, X(), 1e-9)) == {}
    assert "name" in bad_diffs(design_diffs(X(name="b"), base, 1e-9))
    assert "zern0.modes" in bad_diffs(design_diffs(X(zern=[dict(z, modes=np.array([4.0, 6.0])), None, None]), base, 1e-9))
    # a numeric difference over its bound: caught normally, let through when measuring
    assert bool(bad_diffs(design_diffs(X(R=np.array([1.1, 2.0])), base, 1e-9))) is (not mode)
