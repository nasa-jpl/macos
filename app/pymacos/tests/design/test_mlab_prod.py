"""`pymacos.design.mlab.mtimes` against MATLAB's own products (ref/mlab/mlab_prod.mat, made by export_mlab_prod.m): 285
shapes (m x k) times (k x n).  Every element is equal where `mtimes_reproduced` says so; the shapes it says are not
reproduced (14 of the 285) are shown to differ, so that a rule found later is noticed here."""
import math
import os

import numpy as np
import scipy.io as sio

from pymacos.design.mlab import msum, mtimes, mtimes_reproduced
from pymacos.design.telescope.mlinalg import dot3, norm3, rowtimes3, sumprod3

REC = sio.loadmat(os.path.join(os.path.dirname(__file__), "ref", "mlab", "mlab_prod.mat"),
                  squeeze_me=False, struct_as_record=False, mat_dtype=True)


def _shapes():
    for s in REC["P"].reshape(-1):
        s = s[0, 0]
        m, k, n, K = (int(np.asarray(getattr(s, f)).reshape(-1)[0]) for f in ("m", "k", "n", "K"))
        yield (m, k, n, K, np.asarray(s.A, dtype=float).reshape(m, k, K), np.asarray(s.B, dtype=float).reshape(k, n, K),
               np.asarray(s.C, dtype=float).reshape(m, n, K))


def _same_bits(a, b):
    a = np.ascontiguousarray(a, dtype=np.float64)
    b = np.ascontiguousarray(b, dtype=np.float64)
    return a.shape == b.shape and bool(np.all(a.view(np.uint64) == b.view(np.uint64)))


def test_every_reproduced_shape_is_matlabs_to_the_last_bit():
    done = elements = 0
    for m, k, n, K, A, B, C in _shapes():
        if not mtimes_reproduced(m, k, n):
            continue
        for i in range(K):
            got = np.asarray(mtimes(A[:, :, i], B[:, :, i]), dtype=float).reshape(m, n)
            assert _same_bits(got, C[:, :, i]), "(%d x %d) times (%d x %d), case %d" % (m, k, k, n, i)
            elements += m * n
        done += 1
    assert done == 271 and elements == 78563, (done, elements)


def test_the_shapes_not_reproduced_do_differ():
    """If one of these became equal, `mtimes_reproduced` is out of date (good news: widen it and say so)."""
    shapes = same = 0
    for m, k, n, K, A, B, C in _shapes():
        if mtimes_reproduced(m, k, n):
            continue
        shapes += 1
        same += all(_same_bits(np.asarray(mtimes(A[:, :, i], B[:, :, i]), dtype=float).reshape(m, n), C[:, :, i])
                    for i in range(K))
    assert shapes == 14 and same == 0, (shapes, same)


def test_the_dimensions_of_the_result():
    A = np.arange(6.0).reshape(2, 3)
    assert mtimes(A, np.ones(3)).shape == (2,)
    assert mtimes(np.ones(2), A).shape == (3,)
    assert isinstance(mtimes(np.ones(3), np.ones(3)), float)
    assert mtimes(A, np.ones((3, 4))).shape == (2, 4)
    assert mtimes(np.zeros((2, 0)), np.zeros((0, 3))).shape == (2, 3)


def test_rowtimes3_is_the_row_of_3_times_a_matrix():
    n_seen = set()
    for m, k, n, K, A, B, C in _shapes():
        if (m, k) != (1, 3):
            continue
        n_seen.add(n)
        for i in range(K):
            assert _same_bits(rowtimes3(A[0, :, i], B[:, :, i]), C[0, :, i]), (n, i)
    assert {1, 2, 14, 15, 16, 300, 5000} <= n_seen


def _norm_sets():
    for n in REC["Nrm"].reshape(-1):
        n = n[0, 0]
        k = int(np.asarray(n.k).reshape(-1)[0])
        X = np.asarray(n.X, dtype=float).reshape(k, -1)
        Y = np.asarray(n.Y, dtype=float).reshape(k, -1)
        yield (k, X, Y, np.asarray(n.norm, dtype=float).reshape(-1), np.asarray(n.vecnorm, dtype=float).reshape(-1),
               np.asarray(n.dot, dtype=float).reshape(-1), np.asarray(n.rss, dtype=float).reshape(-1))


def test_norm_vecnorm_dot_and_the_root_of_the_sum_of_squares_of_vectors_of_2_to_276_numbers():
    """16 lengths (2 ... 12, 16, 32, 64, 100, 276), 12 vectors each.  Found: `norm(x)` and `vecnorm(X)` are the
    correctly rounded root, `math.hypot(*x)` (192 of 192); `dot(X, Y)` of two matrices is `msum` of the products (192 of
    192: left to right below 44 terms, four sums from there); `sqrt(sum(X.^2, 1))` is the root of `msum(x.^2)` (192 of 192).
    NOT these: `norm` as the root of a left-to-right sum (wrong in 2 to 8 of every 12), `dot(X, Y)` left to right from 64
    terms (wrong in 7 to 12 of 12).  Not reproduced (README): `x.'*y` of 5 terms or more."""
    lengths, n = [], 0
    lr_norm_wrong = lr_dot_wrong = 0
    for k, X, Y, nrm, vec, dot, rss in _norm_sets():
        lengths.append(k)
        for i in range(X.shape[1]):
            x, y = X[:, i], Y[:, i]
            assert _same_bits(math.hypot(*x), nrm[i]) and _same_bits(nrm[i], vec[i]), (k, i)
            assert _same_bits(msum(x * y), dot[i]), (k, i)
            assert _same_bits(math.sqrt(msum(x ** 2)), rss[i]), (k, i)
            s_norm = x[0] * x[0]
            s_dot = x[0] * y[0]
            for j in range(1, k):
                s_norm = s_norm + x[j] * x[j]
                s_dot = s_dot + x[j] * y[j]
            lr_norm_wrong += not _same_bits(math.sqrt(s_norm), nrm[i])
            lr_dot_wrong += not _same_bits(s_dot, dot[i])
            n += 1
    assert lengths == [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 16, 32, 64, 100, 276] and n == 192
    assert lr_norm_wrong >= 50 and lr_dot_wrong >= 25


def test_norm3_and_the_three_row_scalar_products_against_the_norm_record():
    """`norm3` is `norm` and `vecnorm` of 3-vectors (12 of 12).  `dot(X, Y)` of two 3 x K matrices is `sumprod3`, left to
    right (12 of 12); `dot3` (the second and third products first: `dot(a, b)` of two vectors, `a.'*b`) differs in 2 of
    the 12, so it must not be used for the matrix form."""
    for k, X, Y, nrm, vec, dot, rss in _norm_sets():
        if k != 3:
            continue
        assert all(_same_bits(norm3(X[:, i]), nrm[i]) and _same_bits(norm3(X[:, i]), vec[i]) for i in range(12))
        assert all(_same_bits(sumprod3(X[:, i], Y[:, i]), dot[i]) for i in range(12))
        assert sum(not _same_bits(dot3(X[:, i], Y[:, i]), dot[i]) for i in range(12)) == 2
        return
    raise AssertionError("no 3-row set in the record")


# --- a transpose written in the product (ref/mlab/mlab_prodt.mat, made by export_mlab_prodt.m) ---------------------------
RECT = sio.loadmat(os.path.join(os.path.dirname(__file__), "ref", "mlab", "mlab_prodt.mat"),
                   squeeze_me=True, struct_as_record=False)


def test_x_times_its_own_transpose_written_in_the_product_is_matlabs_to_the_last_bit():
    """`D*D.'`, D of 3 rows: 93 widths of random numbers (2 to 5,000), every element.  The same numbers stored transposed
    first (`Dt = D.'; D*Dt`) are another sum in MATLAB itself for 6 to 9 terms and from 40 on: 69 widths of the 93."""
    widths, n, differs_from_stored = [], 0, 0
    for t in RECT["T"]:
        k, K = int(t.k), int(t.K)
        D = t.D.reshape(3, k, K)
        widths.append(k)
        for i in range(K):
            Di = np.ascontiguousarray(D[:, :, i])
            got = mtimes(Di, Di.T, transposed=True)
            assert got.shape == (3, 3) and all(_same_bits(got[a, b], t.B_inl[a, b, i]) for a in range(3)
                                               for b in range(3)), (k, i)
            assert all(_same_bits(mtimes(Di, Di.T)[a, b], t.B_st[a, b, i]) for a in range(3) for b in range(3)), (k, i)
            n += 9
        differs_from_stored += not np.array_equal(t.B_inl, t.B_st)
        assert mtimes_reproduced(3, k, 3, transposed=True)
    assert len(widths) == 93 and max(widths) == 5000 and n == 4275
    assert differs_from_stored == 69
    assert not mtimes_reproduced(4, 50, 4, transposed=True) and not mtimes_reproduced(2, 50, 2, transposed=True)


def test_a_transposed_vector_written_in_the_product_changes_nothing():
    """`D*r.'` (r a row) and `D*sum(D.*P, 1).'`, the line of `align_focal_plane`, against the same numbers stored as a
    column first: equal in MATLAB itself in 38 widths of 38 (2 to 1,184), and `mtimes` gives them."""
    widths = 0
    for t in RECT["T"]:
        if not np.size(t.r):
            continue
        k, K = int(t.k), int(t.K)
        D, r, P = t.D.reshape(3, k, K), t.r.reshape(k, K), t.P.reshape(3, k, K)
        assert np.array_equal(t.a_inl, t.a_col) and np.array_equal(t.a_sum, t.a_sumc), k
        for i in range(K):
            Di = np.ascontiguousarray(D[:, :, i])
            a = mtimes(Di, np.ascontiguousarray(r[:, i]))
            assert all(_same_bits(a[j], t.a_inl[j, i]) for j in range(3)), (k, i)
            DP = Di * P[:, :, i]
            s = DP[0, :] + DP[1, :] + DP[2, :]                       # sum(D.*P, 1): three rows, left to right
            a = mtimes(Di, s)
            assert all(_same_bits(a[j], t.a_sum[j, i]) for j in range(3)), (k, i)
        widths += 1
    assert widths == 38


def test_the_probes_of_the_cuts_of_x_times_its_transpose():
    """D all ones but D(1, j) = 2^53: the elements (1, 2) and (1, 3) of `D*D.'` less 2^53 count the ones added to the
    large term before a rounding lost them: 24 widths (40 to 5,000).  Every j to 1,000 terms; above, every 13th j and
    the three on each side of a multiple of 192 (the cuts)."""
    from pymacos.design.mlab import _dot_t
    n = 0
    for q in RECT["Q"]:
        k = int(q.k)
        ones = [1.0] * k
        for j in range(k):
            if k > 1000 and j % 13 and min(j % 192, 192 - j % 192) > 3:
                continue
            u = list(ones)
            u[j] = 2.0 ** 53
            assert _dot_t(u, ones, False) - 2.0 ** 53 == q.r12[j] and _dot_t(u, ones, True) - 2.0 ** 53 == q.r13[j], (k, j)
            n += 1
    assert len(RECT["Q"]) == 24 and n > 8000
    D = np.ones((3, 300))
    D[0, 149] = 2.0 ** 53
    B = mtimes(D, D.T, transposed=True)                                   # and through `mtimes` itself, once
    q = [x for x in RECT["Q"] if int(x.k) == 300][0]
    assert B[0, 1] - 2.0 ** 53 == q.r12[149] and B[0, 2] - 2.0 ** 53 == q.r13[149]


def test_transposed_is_refused_for_any_other_product():
    X = np.arange(12.0).reshape(3, 4)
    Y = X + 1.0
    for A, B in ((X, Y.T), (X[:2], X[:2].T), (X.T, X)):
        try:
            mtimes(A, B, transposed=True)
        except ValueError as e:
            assert "X*X.'" in str(e)
        else:
            raise AssertionError("no error")
