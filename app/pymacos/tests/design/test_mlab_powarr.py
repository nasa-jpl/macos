"""MATLAB's whole powers of an array base, against ref/mlab/mlab_powarr.mat (export_mlab_powarr.m, 2026-12-27).

The record: 7,005 bases (positive over six decades, [0, 2], negative, 0, -0, 1, 2, 0.5), the whole exponents
-8 ... -1, 1 ... 12 and 16, each power taken three ways in MATLAB: the whole array at once (A), one element at a
time (S), with an array exponent (Y), and as the matrix power of a scalar (P).  In MATLAB the four are the same
number everywhere (the export prints the counts; the first test holds them).  `mlmath.power` must give that number.
Before this record the largest whole exponent held was 10, and 11, 12, 16 took the general path: 683, 699 and 678
of 7,005 differed there."""
from pathlib import Path

import numpy as np
import pytest
import scipy.io as sio

from pymacos.design import mlmath

REC = Path(__file__).resolve().parent / "ref" / "mlab" / "mlab_powarr.mat"
D = sio.loadmat(str(REC))
X = D["x"].ravel()
N = [int(v) for v in D["n"].ravel()]


def same(u, v):
    u = np.asarray(u, float)
    v = np.asarray(v, float)
    return (u == v) & (np.signbit(u) == np.signbit(v)) | (np.isnan(u) & np.isnan(v))


def test_record_shape_and_matlab_forms_agree():
    assert X.size == 7005 and N == list(range(-8, 0)) + list(range(1, 13)) + [16]
    for name in ("A", "Y", "P"):
        assert bool(np.all(same(D[name], D["S"]))), name + " differs from the one-element form"


@pytest.mark.parametrize("j", range(len(N)))
def test_power_array_base(j):
    got = mlmath.power(X, float(N[j]))
    bad = ~same(got, D["A"][:, j])
    assert int(bad.sum()) == 0, "n = %d: %d of %d differ, first x = %r" % (N[j], bad.sum(), X.size, X[bad][:1])


@pytest.mark.parametrize("j", range(len(N)))
def test_power_scalar_base(j):
    idx = np.arange(0, X.size, 37)
    got = np.array([mlmath.power(float(X[i]), float(N[j])) for i in idx])
    assert bool(np.all(same(got, D["S"][idx, j]))), "n = %d" % N[j]


def test_power_matrix_base():
    for j, n in enumerate(N):
        got = mlmath.power(D["X2"], float(n))
        assert np.shape(got) == (40, 50)
        assert bool(np.all(same(got, D["A2"][:, :, j]))), "n = %d" % n


def test_power_short_arrays():
    k = 0
    for c in D["sm"].ravel():
        c = c[0, 0]
        x = c["x"].ravel()
        for name, n in (("p3", 3), ("p4", 4), ("p6", 6), ("p8", 8)):
            assert bool(np.all(same(mlmath.power(x, float(n)), c[name].ravel()))), (x.size, n)
            k += x.size
    assert k == 612
