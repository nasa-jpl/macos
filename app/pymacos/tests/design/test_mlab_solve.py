"""`pymacos.design.mlsolve.solve` against MATLAB's backslash (ref/mlab/mlab_solve.mat, made by
ref/mlab/export_mlab_solve.m): 3,000 systems of each of three kinds, every one EQUAL to the last bit."""
import os

import numpy as np
import pytest
import scipy.io as sio

from pymacos.design.mlsolve import solve


def same_bits(a, b):
    """Equal to the last bit and in shape: a NaN meets a NaN (any payload), a number meets the same number, -0 is not +0."""
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    if a.shape != b.shape:
        return False
    a = np.ascontiguousarray(a).reshape(-1)
    b = np.ascontiguousarray(b).reshape(-1)
    na, nb = np.isnan(a), np.isnan(b)
    return bool(np.all(na == nb) and np.all(a.view(np.uint64)[~na] == b.view(np.uint64)[~nb]))

S = sio.loadmat(os.path.join(os.path.dirname(__file__), "ref", "mlab", "mlab_solve.mat"),
                squeeze_me=True, struct_as_record=False)["S"]


@pytest.mark.parametrize("A, b, x, n", [("A2", "b2", "x2", 2), ("A3", "b3", "x3", 3), ("G3", "c3", "y3", 3)])
def test_every_system_equals_matlabs(A, b, x, n):
    Am, bm, xm = (np.asarray(getattr(S, k), dtype=float) for k in (A, b, x))
    N = Am.shape[2]
    assert N == 3000 and Am.shape[:2] == (n, n)
    bad = [k for k in range(N) if not same_bits(solve(Am[:, :, k], bm[:, k]), xm[:, k])]
    assert not bad, "%d systems differ from MATLAB's, the first %d" % (len(bad), bad[0])


def test_numpys_solve_is_not_matlabs():
    """Why this module exists: numpy's solve gives other last bits in a large share of the systems."""
    Am, bm, xm = (np.asarray(getattr(S, k), dtype=float) for k in ("G3", "c3", "y3"))
    differ = sum(not same_bits(np.linalg.solve(Am[:, :, k], bm[:, k]), xm[:, k]) for k in range(600))
    assert differ >= 100


def test_a_known_system_and_bad_shapes():
    assert same_bits(solve([[2.0, 0.0], [0.0, 4.0]], [1.0, 1.0]), np.array([0.5, 0.25]))
    assert same_bits(solve([[0.0, 1.0], [1.0, 0.0]], [3.0, 5.0]), np.array([5.0, 3.0]))      # a pivot swap
    with pytest.raises(ValueError):
        solve(np.zeros((2, 3)), [1.0, 2.0])
    with pytest.raises(ValueError):
        solve(np.eye(3), [1.0, 2.0])


def test_a_matrix_larger_than_3_x_3_and_a_complex_one_are_refused():
    with pytest.raises(ValueError):
        solve(np.eye(4), np.ones(4))
    with pytest.raises(TypeError):
        solve(np.array([[1.0 + 1j, 0.0], [0.0, 1.0]]), [1.0, 1.0])
