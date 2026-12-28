"""Step D4: field_grid, field_cross, field_ring against MATLAB's stored answers and the shapes the MATLAB tests pin."""
import math
import os

import numpy as np
import pytest
import scipy.io

from pymacos.design.errors import DesignError
from pymacos.design.fields import field_cross, field_grid, field_ring

REFDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref", "d4")
REF = scipy.io.loadmat(os.path.join(REFDIR, "d4_ref.mat"), squeeze_me=True, struct_as_record=False)["REF"]
FUNCS = {"grid": field_grid, "cross": field_cross, "ring": field_ring}


def _call(s):
    pos = [float(p) for p in np.atleast_1d(s.pos)]
    kw = {}
    for nm, v in zip(np.atleast_1d(s.opt_names), np.atleast_1d(s.opt_values)):
        kw[str(nm)] = v if isinstance(v, str) else (bool(v) if nm == "origin" else float(v))
    return FUNCS[s.kind](*pos, **kw)


def diff_field(F, ref):
    """List of differences between F and the stored ref (same shape, same row order, every value)."""
    ref = np.asarray(ref, float).reshape(-1, 2)
    if F.shape != ref.shape:
        return [f"shape {F.shape} vs {ref.shape}"]
    bad = ~(np.abs(F - ref) <= 1e-14 * np.abs(ref) + 1e-18)       # a NaN is a difference
    return [f"value at {tuple(i)}: {F[tuple(i)]} vs {ref[tuple(i)]}" for i in np.argwhere(bad)]


@pytest.mark.parametrize("i", range(len(REF.field)))
def test_d4_field_matches_matlab(i):
    s = REF.field[i]
    if np.size(s.err) > 0:
        with pytest.raises(DesignError) as e:
            _call(s)
        assert e.value.identifier == s.err
    else:
        F = _call(s)
        assert diff_field(F, s.F) == []
        # the same bits as MATLAB: grid and cross are pure arithmetic, the ring's cos and sin are `mlmath`'s
        assert np.array_equal(F, np.asarray(s.F, float).reshape(-1, 2))


def test_d4_field_comparison_sees_exchanged_columns():
    s = next(x for x in REF.field if x.kind == "grid" and np.atleast_1d(x.pos).size == 1 and np.size(x.opt_names) == 0)
    assert np.asarray(s.F).shape == (9, 2)                        # the n = 3 default case
    F = _call(s)
    assert diff_field(F, s.F) == []
    assert diff_field(F[:, ::-1].copy(), s.F) != []


def test_d4_field_shapes_and_corners():
    f = 0.01
    G = field_grid(f, 3)
    assert G.shape == (9, 2)
    assert np.sum(np.all(np.abs(G) < 1e-15, axis=1)) == 1
    corners = {(sx, sy) for sx in (-f, f) for sy in (-f, f)}
    assert corners <= {(float(a), float(b)) for a, b in G}
    assert field_grid(f, 3, origin=False).shape == (8, 2)
    C0 = field_cross(f, 3, origin=False)
    assert C0.shape == (4, 2)
    assert sorted(C0[:, 0].tolist()) == [-f, 0.0, 0.0, f]
    r = 0.004
    Rg = field_ring(r)
    rad = np.hypot(Rg[:, 0], Rg[:, 1])
    assert Rg.shape == (10, 2)
    assert np.sum(np.abs(rad - r) < 1e-15) == 8 and np.sum(np.abs(rad - r / 2) < 1e-15) == 2


def test_d4_field_comparison_sees_a_nan():
    s = next(x for x in REF.field if x.kind == "grid")
    F = _call(s).copy()
    assert diff_field(F, s.F) == []
    F[2, 1] = math.nan
    assert diff_field(F, s.F) != []


@pytest.mark.parametrize("n", [3, 5, 7, 9, 11, 13])
def test_d4_grid_center_row_is_exactly_zero(n):
    F = field_grid(0.0123, n)
    assert F.shape == (n * n, 2)
    assert tuple(F[(n * n - 1) // 2]) == (0.0, 0.0)


def test_d4_field_refusals():
    with pytest.raises(ValueError) as e:
        field_grid(0.01, 0)
    assert not isinstance(e.value, DesignError)
    with pytest.raises(ValueError) as e:
        field_ring(0.01, units='deg')
    assert not isinstance(e.value, DesignError)
