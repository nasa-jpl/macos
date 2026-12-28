"""`pymacos.design.mlab.msum`, `mmean`, `msum_dim`, `seqsum` against MATLAB's own sums (ref/mlab/mlab_sum.mat, made by
ref/mlab/export_mlab_sum.m: 183 vectors of 1 to 20,000 numbers and four matrices).  Every comparison is exact: the
functions exist to give MATLAB's last bit."""
import os

import numpy as np
import pytest
import scipy.io as sio

from pymacos.design.mlab import MSUM_SEQ_BELOW, mmean, msum, msum_dim, rowsum, seqsum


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

REF = sio.loadmat(os.path.join(os.path.dirname(__file__), "ref", "mlab", "mlab_sum.mat"),
                  squeeze_me=True, struct_as_record=False)
C = list(REF["C"])
M = list(REF["M"])


def _x(c):
    return np.atleast_1d(np.asarray(c.x, dtype=float))


def test_the_record_is_what_the_tests_expect():
    assert len(C) == 183 and len(M) == 4
    assert [int(c.n) for c in C[:140]] == list(range(1, 141)) and max(int(c.n) for c in C) == 20000
    assert all(_x(c).size == int(c.n) for c in C)


@pytest.mark.parametrize("what", ["sum_col", "sum_row"])
def test_sum_of_every_vector(what):
    bad = [int(c.n) for c in C if msum(_x(c)) != float(getattr(c, what))]
    assert not bad, "msum differs from MATLAB's sum for n = %s" % bad


def test_mean_sum_of_squares_rms_and_variance():
    for c in C:
        x = _x(c)
        assert mmean(x) == float(c.mean_col), c.n
        assert msum(x ** 2) == float(c.sumsq), c.n
        assert float(np.sqrt(mmean(x ** 2))) == float(c.rms), c.n
        assert mmean((x - mmean(x)) ** 2) == float(c.var1), c.n


def test_cumsum_is_left_to_right():
    assert all(seqsum(_x(c)) == float(c.cumsum_end) for c in C)


def test_the_rule_changes_at_44_elements():
    """Below 44 MATLAB adds left to right; from 44 on in four partial sums.  Each order is WRONG on the other side:
    this is what makes the two halves of msum testable."""
    def four(x):
        nb = x.size // 4
        acc = [seqsum(x[j:nb * 4:4]) for j in range(4)]
        for j in range(x.size - nb * 4):
            acc[j] += float(x[nb * 4 + j])
        return ((acc[0] + acc[1]) + acc[2]) + acc[3]
    assert MSUM_SEQ_BELOW == 44
    short = [c for c in C if c.n < 44]
    long_ = [c for c in C if c.n >= 44]
    assert all(seqsum(_x(c)) == float(c.sum_col) for c in short)
    assert all(four(_x(c)) == float(c.sum_col) for c in long_)
    assert sum(four(_x(c)) != float(c.sum_col) for c in short) >= 15        # four partial sums: wrong below 44
    assert sum(seqsum(_x(c)) != float(c.sum_col) for c in long_) >= 80      # left to right: wrong from 44 on
    assert sum(float(np.sum(_x(c))) != float(c.sum_col) for c in C) >= 80   # numpy's pairwise sum: wrong too


@pytest.mark.parametrize("i", range(4))
def test_matrix_sums(i):
    m = M[i]
    A = np.asarray(m.A, dtype=float)
    v = A.reshape(-1, order="F")
    mk = np.asarray(m.mask, dtype=bool).reshape(-1, order="F")
    assert same_bits(msum_dim(A, 1), np.atleast_1d(m.sum1))
    assert same_bits(msum_dim(A, 2), np.atleast_1d(m.sum2))
    assert same_bits(msum_dim(A, 1) / A.shape[0], np.atleast_1d(m.mean1))
    assert same_bits(msum_dim(A, 2) / A.shape[1], np.atleast_1d(m.mean2))
    assert msum(v) == float(m.sumall) == float(m.sumall2)
    assert mmean(v) == float(m.meanall)
    assert msum(v[mk]) == float(m.sum_mask) and mmean(v[mk]) == float(m.mean_mask)


def test_rows_of_100_are_left_to_right_and_columns_of_100_are_not():
    A = np.asarray(M[1].A, dtype=float)                 # 7 x 100: long rows
    assert sum(msum(A[i, :]) != float(np.atleast_1d(M[1].sum2)[i]) for i in range(7)) >= 3
    B = np.asarray(M[0].A, dtype=float)                 # 100 x 7: long columns
    assert sum(seqsum(B[:, j]) != float(np.atleast_1d(M[0].sum1)[j]) for j in range(7)) >= 3


def test_small_cases():
    assert msum([]) == 0.0 and seqsum([]) == 0.0
    assert np.isnan(mmean([]))
    assert msum([1.5]) == 1.5 and mmean([1.0, 2.0]) == 1.5
    with pytest.raises(ValueError):
        msum_dim(np.zeros(3), 1)
    with pytest.raises(ValueError):
        msum_dim(np.zeros((2, 2)), 3)


ROWS = list(sio.loadmat(os.path.join(os.path.dirname(__file__), "ref", "mlab", "mlab_rows.mat"),
                        squeeze_me=True, struct_as_record=False)["M"])


def test_sums_along_the_rows_of_wide_matrices():
    """`sum(A, 2)`: left to right below 2,048 columns, blocks of 1,024 from there on.  Each other order is wrong
    on its side of the line."""
    assert len(ROWS) == 20
    seq_wrong = blk_wrong = wide = narrow = 0
    for m in ROWS:
        A = np.asarray(m.A, dtype=float)
        n = A.shape[1]
        assert same_bits(msum_dim(A, 2), np.atleast_1d(m.sum2)), A.shape
        assert same_bits(msum_dim(A, 2) / n, np.atleast_1d(m.mean2)), A.shape
        assert same_bits(msum_dim(A, 1), np.atleast_1d(m.sum1)), A.shape
        assert msum(A[0, :]) == float(m.row_sum), A.shape                    # a row VECTOR is msum, not rowsum
        for i in range(A.shape[0]):
            blk = seqsum(A[i, :1024])
            for j in range(1024, n, 1024):
                blk = blk + seqsum(A[i, j:j + 1024])
            if n >= 2048:
                wide += 1
                seq_wrong += seqsum(A[i, :]) != np.atleast_1d(m.sum2)[i]
            elif n > 1025:
                narrow += 1
                blk_wrong += blk != np.atleast_1d(m.sum2)[i]
    assert wide == 40 and seq_wrong >= 30           # left to right: wrong from 2,048 columns on
    assert narrow == 20 and blk_wrong >= 15         # blocks of 1,024: wrong between 1,026 and 2,047 columns
    assert rowsum([1.0, 2.0, 3.5]) == 6.5
