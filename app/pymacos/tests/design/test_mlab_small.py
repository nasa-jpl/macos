"""The small-vector arithmetic of `pymacos.design.telescope.mlinalg` and `pymacos.design.mlab` against MATLAB's own results
(ref/mlab/mlab_small.mat, made by ref/mlab/export_mlab_small.m: 3,000 random cases).  Every comparison is exact; for
each rule a second assertion shows that the OTHER order is wrong on at least 100 cases, so that the two orders cannot
be swapped unnoticed."""
import math
import os
import warnings

import numpy as np
import pytest
import scipy.io as sio

from pymacos.design.errors import DesignWarning
from pymacos.design.mlab import lsq
from pymacos.design.telescope.mlinalg import cross3, dot3, mtimes3, norm3, sumprod3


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

S = sio.loadmat(os.path.join(os.path.dirname(__file__), "ref", "mlab", "mlab_small.mat"),
                squeeze_me=True, struct_as_record=False)["S"]
A = np.asarray(S.A, dtype=float)
B = np.asarray(S.B, dtype=float)
N = A.shape[1]


def _lr(a, b):                                   # three products added left to right
    return float(a[0] * b[0] + a[1] * b[1] + a[2] * b[2])


def _p23(a, b):                                  # the second and third products first
    return float((a[1] * b[1] + a[2] * b[2]) + a[0] * b[0])


def test_the_record():
    assert N == 3000 and np.asarray(S.row_mat).shape == (20, 300) and np.asarray(S.mat_vec).shape == (3, N - 2)


@pytest.mark.parametrize("field", ["dot_tr", "dot_fn"])
def test_scalar_product_adds_the_second_and_third_first(field):
    ref = np.asarray(getattr(S, field), dtype=float)
    assert all(dot3(A[:, k], B[:, k]) == ref[k] for k in range(N))
    assert sum(_lr(A[:, k], B[:, k]) != ref[k] for k in range(N)) >= 100


def test_sum_of_the_products_adds_left_to_right():
    ref = np.asarray(S.dot_sum, dtype=float)
    assert all(sumprod3(A[:, k], B[:, k]) == ref[k] for k in range(N))
    assert sum(_p23(A[:, k], B[:, k]) != ref[k] for k in range(N)) >= 100


def test_row_times_matrix_is_left_to_right():
    ref = np.asarray(S.row_mat, dtype=float)
    assert all(sumprod3(A[:, k], B[:, j]) == ref[k, j] for k in range(20) for j in range(300))
    assert sum(_p23(A[:, k], B[:, j]) != ref[k, j] for k in range(20) for j in range(300)) >= 100


def test_matrix_times_vector_is_left_to_right():
    ref = np.asarray(S.mat_vec, dtype=float)
    bad = 0
    for k in range(N - 2):
        M = A[:, k:k + 3]                                    # reshape(A(:, k:k+2), 3, 3)
        assert same_bits(mtimes3(M, B[:, k]), ref[:, k])
        other = np.array([_p23(M[i, :], B[:, k]) for i in range(3)])
        bad += int(np.count_nonzero(other != ref[:, k]))
    assert bad >= 100


def test_matrix_times_matrix_is_left_to_right():
    ref = np.asarray(S.mat_mat, dtype=float)
    bad = 0
    for k in range(200):
        M1, M2 = A[:, k:k + 3], A[:, k + 1:k + 4]
        for i in range(3):
            for j in range(3):
                assert sumprod3(M1[i, :], M2[:, j]) == ref[i, j, k]
                bad += _p23(M1[i, :], M2[:, j]) != ref[i, j, k]
    assert bad >= 100


def test_norm_is_the_correctly_rounded_root():
    nrm, vecn = np.asarray(S.nrm, dtype=float), np.asarray(S.vecn, dtype=float)
    assert all(norm3(A[:, k]) == nrm[k] == vecn[k] for k in range(N))
    assert sum(float(np.sqrt(_lr(A[:, k], A[:, k]))) != nrm[k] for k in range(N)) >= 100      # a plain sum of squares


def test_root_of_the_sum_of_squares_adds_left_to_right():
    rss = np.asarray(S.rss, dtype=float)
    assert all(math.sqrt(sumprod3(A[:, k], A[:, k])) == rss[k] for k in range(N))
    assert sum(math.sqrt(_p23(A[:, k], A[:, k])) != rss[k] for k in range(N)) >= 100


def test_cross():
    ref = np.asarray(S.cross_, dtype=float)
    assert all(same_bits(cross3(A[:, k], B[:, k]), ref[:, k]) for k in range(N))
    # no other order exists: each component is one difference of two products (numpy's cross is the same); the
    # wrong form is a fused multiply-add, which MATLAB's cross does not use
    def fused(a, b):
        return np.array([math.fma(a[1], b[2], -(a[2] * b[1])), math.fma(a[2], b[0], -(a[0] * b[2])),
                         math.fma(a[0], b[1], -(a[1] * b[0]))])
    assert sum(not same_bits(fused(A[:, k], B[:, k]), ref[:, k]) for k in range(N)) >= 100


def test_deg2rad_is_a_times_pi_over_180():
    ang = np.asarray(S.ang, dtype=float)
    ref = np.asarray(S.deg2rad_a, dtype=float)
    assert same_bits(ang * (math.pi / 180), ref)
    assert np.count_nonzero(ang / 180 * math.pi != ref) >= 100


def test_lsq_repeats_and_agrees_with_numpys_least_squares_to_1e_12():
    """Not a claim about MATLAB's bits (the edge record holds those: test_mlab_edge.py): lsq gives the same bits on every
    run and the least-squares solution to 1e-12."""
    rng = np.random.default_rng(5)
    M = rng.standard_normal((40, 6))
    c0 = rng.standard_normal(6)
    y = M @ c0 + 1e-3 * rng.standard_normal(40)
    c = lsq(M, y)
    assert np.allclose(c, np.linalg.lstsq(M, y, rcond=None)[0], rtol=1e-12, atol=1e-14)
    for _ in range(5):
        assert same_bits(lsq(M, y), c)
    assert np.allclose(lsq(M, np.column_stack([y, 2 * y])), np.column_stack([c, 2 * c]), rtol=1e-12, atol=1e-14)


def test_lsq_rank_deficient_gives_a_basic_solution_and_warns():
    rng = np.random.default_rng(7)
    M = rng.standard_normal((30, 4))
    M[:, 3] = M[:, 0]                                      # two equal columns: rank 3
    y = M[:, :3] @ np.array([1.0, -2.0, 0.5])
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        c = lsq(M, y)
    hits = [x for x in w if issubclass(x.category, DesignWarning)]
    assert len(hits) == 1 and hits[0].message.identifier == "MATLAB:rankDeficientMatrix"
    assert np.count_nonzero(c == 0.0) == 1                 # one column pivoted out: its coefficient is zero
    assert np.allclose(M @ c, y, atol=1e-12)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        lsq(M[:, :3], y)                                   # full rank: no warning


def test_std_var_and_rms_are_matlabs_to_the_last_bit():
    """`mstd` against MATLAB's `std(x)` of 192 vectors of 2 to 20,000 numbers (ref/mlab/mlab_std.mat, made by
    export_mlab_std.m): a column, a row, `std(x, 1)`, `var(x)` and `rms(x)`; every column of `std(A, 0, 1)` and every
    row of `std(A, 0, 2)` of five matrices.  Adding left to right is wrong for more than 100 of the vectors."""
    from pymacos.design.mlab import msum, mstd, rowstd, seqsum
    d = sio.loadmat(os.path.join(os.path.dirname(__file__), "ref", "mlab", "mlab_std.mat"),
                    squeeze_me=True, struct_as_record=False)
    C = d["C"]
    assert len(C) == 192
    seq_wrong = 0
    for c in C:
        x = np.asarray(c.x, dtype=float)
        n = x.size
        assert n == int(c.n)
        assert mstd(x) == float(c.std_col) == float(c.std_row), n
        dev = x - msum(x) / n
        ss = msum(np.abs(dev) ** 2)
        assert ss / (n - 1) == float(c.var_col), n
        assert math.sqrt(ss / n) == float(c.std1_col), n
        assert math.sqrt(msum(x ** 2) / n) == float(c.rms_col), n
        dl = x - seqsum(x) / n
        seq_wrong += math.sqrt(seqsum(np.abs(dl) ** 2) / (n - 1)) != float(c.std_col)
    assert seq_wrong > 100
    nrow = ncol = 0
    for m in d["M"]:
        A_ = np.asarray(m.A, dtype=float)
        s1 = np.atleast_1d(m.std1)
        s2 = np.atleast_1d(m.std2)
        for j in range(A_.shape[1]):
            assert mstd(A_[:, j]) == float(s1[j]), (A_.shape, j)
            ncol += 1
        for i in range(A_.shape[0]):
            assert rowstd(A_[i, :]) == float(s2[i]), (A_.shape, i)
            nrow += 1
    assert ncol == 7 + 5 + 100 + 60 + 2500 and nrow == 276 + 1184 + 7 + 60 + 3
    assert mstd([1.0]) == 0.0 and np.isnan(mstd([])) and mstd([1.0, 3.0]) == math.sqrt(2.0)
