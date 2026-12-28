"""MATLAB functions whose numbers differ from numpy's."""
import math
import warnings

import numpy as np
from scipy.linalg import lapack

from .errors import DesignWarning


def as_real(x, name="this function"):
    """`x` as a float64 array; a complex `x` raises TypeError (numpy would drop the imaginary part with a warning, and
    MATLAB's result for complex input is another function)."""
    a = np.asarray(x)
    if a.dtype.kind == "c":
        raise TypeError("%s takes real numbers, not complex ones" % name)
    return np.asarray(a, dtype=float)


def linspace(d1, d2, n):
    """Port of MATLAB R2026a linspace(d1, d2, n) for finite scalars and integer n >= 1 (MATLAB's overflow branches
    are not needed here and are not ported).  n = 1 gives d2.  For d1 == -d2 and n > 2 the points are symmetric and
    an odd n has its center exactly 0.  n < 1 gives an empty array (MATLAB's 1 x 0).  Otherwise y = d1 + (0:n-1)*(d2-d1)/(n-1), multiplying first, then dividing."""
    n = int(n)
    n1 = n - 1
    if isinstance(d1, complex) or isinstance(d2, complex):
        raise TypeError("linspace takes real numbers, not complex ones")
    d1 = float(d1)
    d2 = float(d2)
    if n < 1:
        return np.zeros(0)                         # MATLAB: an empty 1 x 0 for n < 1 (record `lin`)
    if d1 == -d2 and n > 2:
        y = np.arange(-n1, n1 + 1, 2, dtype=float) * (d2 / n1)
        y[0] = d1
        y[-1] = d2
        if n1 % 2 == 0:
            y[n1 // 2] = 0.0                       # odd n: the center is exactly 0
    else:
        y = d1 + np.arange(0, n1 + 1, dtype=float) * (d2 - d1) / n1 if n1 > 0 else np.array([0.0])
        if y.size == 1:
            y[0] = d2                              # n = 1 gives d2
        elif d1 == d2:
            y[:] = d1
        else:
            y[0] = d1
            y[-1] = d2
    return y


# --- MATLAB's sum ------------------------------------------------------------------------------------------------
# Measured 2026-12-26 on MATLAB R2026a (Linux, x86-64, AVX2, 16 threads).  Found on 196 vectors of 1 to 200,000
# numbers spread over six decades, then checked on a second, independent record of 183 vectors and four matrices
# (ref/mlab/export_mlab_sum.m, tests/test_mlab_sum.py: every one equal to the last bit):
#   * fewer than 44 elements: added left to right;
#   * 44 to 88,999 elements: FOUR partial sums, partial sum j taking elements j, j+4, j+8, ...; the one to three
#     elements left over after the last whole group of four go to partial sums 0, 1, 2 in order; the result is
#     ((s0 + s1) + s2) + s3;
#   * 89,000 elements and more: another order (several threads), NOT reproduced here (three vectors of that
#     length differed).
# The same holds for a row and a column, for `mean` (the sum divided by the count), for `sum(x.^2)`, `var(x, 1)`,
# `sum(A(:))`, `sum(A, 'all')` and a masked `sum(A(mask))`.  `sum(A, 1)` adds each column by this rule (columns of
# 100: four partial sums).  `cumsum` is left to right.  `x.'*y` and `norm(x)` go through the BLAS and follow
# neither rule (not reproduced).
# `sum(A, 2)` and `mean(A, 2)`, along the ROWS of a matrix of 2 rows or more, follow a third rule (measured on
# matrices of 2, 3 and 7 rows and 100 to 6,000 columns, ref/mlab/export_mlab_rows.m; found on a 3 x 2493 array of
# ray positions whose row mean was 4.7e-15 m off and sent two solves another way): fewer than 2,048 columns, each
# row LEFT TO RIGHT; 2,048 columns or more, each row in blocks of 1,024 columns, a block added left to right, the
# blocks' sums added left to right (the last block the shorter one).
# THE LIMIT: the record of 20,001 to 100,000 numbers (ref/mlab/export_mlab_edge.m, `vec`) shows the four-sum rule
# equal to MATLAB's `sum`, `mean`, `std` at 20,001 ... 88,999 and different at 89,000, 89,001, 89,004 and
# 100,000 (4 of 4).  No error is raised from 89,000 on (a large pupil must still work): `msum` of such a vector is
# a good sum, not MATLAB's last bit.  A search over a split into T = 2 ... 32 threads, each thread's elements added
# by the four-sum rule, the partial sums added left to right, found no T that fits the four lengths together.
# `msum_dim(A, 2)` of a matrix of ONE row is the vector rule (`msum`), as MATLAB's `sum(A, 2)` of a row (record
# `row`, 1 x N: the row rule differs); from two rows on it is `rowsum`.
# Another MATLAB release or another processor family may add in another order: the test says so if it does.
MSUM_SEQ_BELOW = 44
MSUM_THREADS_FROM = 89000
ROWSUM_BLOCKS_FROM = 2048
ROWSUM_BLOCK = 1024


def seqsum(x):
    """The elements of `x` added left to right (MATLAB's `cumsum(x)(end)`; `sum` of fewer than 44 elements)."""
    x = as_real(x, "seqsum").reshape(-1)
    if x.size == 0:
        return 0.0
    return float(np.cumsum(x)[-1])


def msum(x):
    """MATLAB's `sum` of a real vector `x` (a row or a column; a matrix is taken as `x(:)` only if it was
    flattened column-major by the caller), to the last bit for fewer than 89,000 elements (88,999 measured, 89,000
    not: see the note above).  From 89,000 elements on MATLAB adds in an order not found; the same four-sum rule is
    used and no error is raised."""
    x = as_real(x, "msum").reshape(-1)
    n = x.size
    if n < MSUM_SEQ_BELOW:
        return seqsum(x)
    nb = n // 4
    acc = [seqsum(x[j:nb * 4:4]) for j in range(4)]
    for j in range(n - nb * 4):
        acc[j] += float(x[nb * 4 + j])
    return ((acc[0] + acc[1]) + acc[2]) + acc[3]


def mmean(x):
    """MATLAB's `mean` of a real vector: `msum(x)` divided by the count (NaN for an empty `x`, as MATLAB)."""
    x = as_real(x, "mmean").reshape(-1)
    if x.size == 0:
        return math.nan
    return msum(x) / x.size


def mstd(x):
    """MATLAB's `std(x)` of a vector (column or row), and one column of `std(A, 0, 1)` (normalised by n - 1):
    `sqrt(sum(|x - mean(x)|.^2) / (n - 1))`, the mean and the sum added by `msum`.  NaN for an empty `x`, 0 for one
    element.  Measured (ref/mlab/mlab_std.mat): 192 of 192 vectors of 2 to 20,000 numbers, and every column of five
    matrices.  `std(x, 1)` is the same with n for n - 1, and `rms(x)` is `sqrt(msum(x.^2) / n)`.  One ROW of
    `std(A, 0, 2)` is `rowstd`."""
    x = as_real(x, "mstd").reshape(-1)
    n = x.size
    if n == 0:
        return math.nan
    if n == 1:
        return 0.0
    d = x - msum(x) / n
    return math.sqrt(msum(np.abs(d) ** 2) / (n - 1))


def rowstd(x):
    """One row of MATLAB's `std(A, 0, 2)` (A of 2 rows or more): as `mstd`, the mean and the sum added by `rowsum`
    (measured, ref/mlab/mlab_std.mat: every row of five matrices of 3 to 1,184 rows and 5 to 2,500 columns).  A
    matrix of ONE row is not this: MATLAB uses the vector rule (`mstd`; record `row`, 1 x 2,048 and 1 x 5,000 differ
    here); `mstd_dim` chooses by the number of rows."""
    x = as_real(x, "rowstd").reshape(-1)
    n = x.size
    if n == 0:
        return math.nan
    if n == 1:
        return 0.0
    d = x - rowsum(x) / n
    return math.sqrt(rowsum(np.abs(d) ** 2) / (n - 1))


def rowsum(x):
    """One row of MATLAB's `sum(A, 2)` (A of 2 rows or more): `x` added left to right when it has fewer than 2,048
    elements, else in blocks of 1,024 (each block left to right, the blocks' sums left to right).  NOT the sum of a
    row VECTOR, which is `msum`."""
    x = as_real(x, "rowsum").reshape(-1)
    if x.size < ROWSUM_BLOCKS_FROM:
        return seqsum(x)
    s = seqsum(x[:ROWSUM_BLOCK])
    for i in range(ROWSUM_BLOCK, x.size, ROWSUM_BLOCK):
        s = s + seqsum(x[i:i + ROWSUM_BLOCK])
    return s


def msum_dim(A, dim):
    """MATLAB's `sum(A, dim)` of a real matrix, `dim` 1 (down each column: `msum` of the column) or 2 (along each
    row: `rowsum` for a matrix of 2 rows or more; for ONE row MATLAB uses the vector rule, so `msum`).  Returns a
    1-D array.  Measured: ref/mlab/mlab_rows.mat, mlab_edge.mat (`row`: 2, 4, 5, 16, 100 rows and one row)."""
    A = as_real(A, "msum_dim")
    if A.ndim != 2:
        raise ValueError("msum_dim takes a matrix")
    if dim == 1:
        return np.array([msum(A[:, j]) for j in range(A.shape[1])], dtype=float)
    if dim == 2:
        if A.shape[0] == 1:
            return np.array([msum(A[0, :])], dtype=float)
        return np.array([rowsum(A[i, :]) for i in range(A.shape[0])], dtype=float)
    raise ValueError("dim is 1 or 2")


def mstd_dim(A, dim):
    """MATLAB's `std(A, 0, dim)` of a real matrix: `dim` 1, each column by `mstd`; `dim` 2, each row by `rowstd`,
    or by `mstd` for a matrix of ONE row (measured, record `row`).  Returns a 1-D array."""
    A = as_real(A, "mstd_dim")
    if A.ndim != 2:
        raise ValueError("mstd_dim takes a matrix")
    if dim == 1:
        return np.array([mstd(A[:, j]) for j in range(A.shape[1])], dtype=float)
    if dim == 2:
        f = mstd if A.shape[0] == 1 else rowstd
        return np.array([f(A[i, :]) for i in range(A.shape[0])], dtype=float)
    raise ValueError("dim is 1 or 2")


# --- MATLAB's matrix product, shape by shape -------------------------------------------------------------------
try:
    _fma = math.fma                                  # Python 3.13 and later
except AttributeError:                               # an exact fused multiply-add from rational arithmetic
    from fractions import Fraction

    def _fma(a, b, c):
        if not (math.isfinite(a) and math.isfinite(b) and math.isfinite(c)):
            return a * b + c
        r = Fraction(a) * Fraction(b) + Fraction(c)
        return float(r) if r != 0 else a * b + c

MTIMES_SMALL = 14        # every dimension at most this: MATLAB's own small product; above it, its BLAS
MTIMES_SPLIT = 1024      # a matrix of at most 12 rows times a column: from this many columns MATLAB splits the sum
MTIMES_THREADS = 16      # ... among its threads; the records were made with 16
MTIMES_SPLIT_ROWS = 12   # with more rows the split starts at fewer columns (16 rows: 384; 32 rows: 258): not reproduced
MTIMES_UNSPLIT = 257     # ... so with more than 12 rows only up to this many columns are reproduced
MTIMES_PAIR = 6          # 3 x k times k x 3: from this k on, two fused sums, in blocks of at most 256 terms
MTIMES_BLOCK = 256
MTIMES_DOT = 50          # a row times a column: the pair rule holds to this many terms (51 is not reproduced)
MTIMES_T_PLAIN = 9       # `X*X.'` (the transpose written in the product): to this many terms the plain left-to-right sum
MTIMES_T_ROWS = 40       # ... from this many terms on, `_dot_t` (between the two, as the same numbers stored transposed)
MTIMES_T_ONE = 256       # ... one block to this many terms; two halves below 2 x MTIMES_T_BLOCK; then blocks of
MTIMES_T_BLOCK = 192     #     MTIMES_T_BLOCK terms, the rest last


def mtimes_reproduced(m, k, n, transposed=False):
    """True where `mtimes` gives MATLAB's last bit for an (m x k) times (k x n) product: the shapes measured in
    ref/mlab/mlab_prod.mat (MATLAB R2026a, 16 threads).  `transposed`: MATLAB's expression has the transpose
    written on a MATRIX operand; reproduced for `X*X.'` with X of 3 rows only (ref/mlab/mlab_prodt.mat, 93 widths
    to 5,000), and `mtimes` raises for any other product so marked."""
    if transposed and m > 1 and n > 1:
        return m == 3 and n == 3
    if m == 1 and n == 1:
        return k <= MTIMES_DOT
    if m == 1:
        return k <= 4 if n <= MTIMES_SMALL else k in (2, 3, 4)
    if n == 1:
        return m <= MTIMES_SPLIT_ROWS or k <= MTIMES_UNSPLIT
    if max(m, k, n) <= 5:
        return True
    return m == 3 and n == 3 and k >= MTIMES_PAIR


def _dot_small(u, v):
    """A row times a column in MATLAB's small product, 2 to 50 terms: the products are added in adjacent pairs, the
    pairs' sums left to right; with an odd number of terms the FIRST product stands alone and is added after the
    first pair.  So 3 terms are (p2 + p3) + p1, 4 terms (p1 + p2) + (p3 + p4), 5 terms ((p2 + p3) + p1) + (p4 + p5).
    From 51 terms on MATLAB's order is another (16 interleaved sums; not reproduced: the pair rule is used)."""
    k = len(u)
    if k == 1:
        return u[0] * v[0]
    h = k % 2
    t = u[h] * v[h] + u[h + 1] * v[h + 1]
    if h:
        t = t + u[0] * v[0]
    for j in range(h + 2, k, 2):
        t = t + (u[j] * v[j] + u[j + 1] * v[j + 1])
    return t


def _dot_plain(u, v):
    t = u[0] * v[0]
    for j in range(1, len(u)):
        t = t + u[j] * v[j]
    return t


def _dot_fma(u, v):
    t = u[0] * v[0]
    for j in range(1, len(u)):
        t = _fma(u[j], v[j], t)
    return t


def _dot_threads(u, v):
    """One element of a matrix times a column as MATLAB's threads add it (1,024 columns or more): the terms are cut
    in `MTIMES_THREADS` runs of equal length (the first runs one longer when the count does not divide), each run
    fused left to right; then, in each half of the runs, run i is added to run i + 4, those sums i to i + 2, those
    to each other; the two halves are added last."""
    k = len(u)
    T = MTIMES_THREADS
    q, r = divmod(k, T)
    p = []
    lo = 0
    for t in range(T):
        hi = lo + q + (1 if t < r else 0)
        s = 0.0
        for j in range(lo, hi):
            s = _fma(u[j], v[j], s)
        p.append(s)
        lo = hi

    def halve(s):
        while len(s) > 1:
            h = len(s) // 2
            s = [s[i] + s[i + h] for i in range(h)]
        return s[0]
    return halve(p[:T // 2]) + halve(p[T // 2:])


def _pair_block(u, v, lo, hi):
    s0 = s1 = 0.0
    n = hi - lo
    for j in range(lo, lo + n - n % 2, 2):
        s0 = _fma(u[j], v[j], s0)
        s1 = _fma(u[j + 1], v[j + 1], s1)
    t = s0 + s1
    if n % 2:
        t = _fma(u[hi - 1], v[hi - 1], t)
    return t


def _dot_pair(u, v):
    """Two fused sums, of the terms 1, 3, 5, ... and 2, 4, 6, ...; added; an odd last term fused onto the total.
    More than 256 terms are cut in blocks as the classic level-3 product cuts them (256 terms while 512 or more are
    left, then two halves, the first the larger), each block summed so, the blocks' sums added left to right."""
    k = len(u)
    lo = 0
    t = None
    while lo < k:
        rem = k - lo
        size = MTIMES_BLOCK if rem >= 2 * MTIMES_BLOCK else ((rem + 1) // 2 if rem > MTIMES_BLOCK else rem)
        b = _pair_block(u, v, lo, lo + size)
        t = b if t is None else t + b
        lo += size
    return t


def _dot_t(u, v, third):
    """One element of MATLAB's `X*X.'` (X of 3 rows, 40 terms or more; the transpose written in the product).  The
    terms are cut in blocks: one block to 256 terms; two halves, the first the larger, to 383; from 384 blocks of 192
    with the rest last.  In a block an element of the first two rows is ONE fused sum left to right; an element of
    the third row or column (`third`) is two fused sums, of the terms 1, 3, 5, ... and 2, 4, 6, ..., over the largest
    multiple of four terms, added, and the one to three terms left fused onto that total one at a time.  The
    blocks' sums are added left to right."""
    k = len(u)
    if k <= MTIMES_T_ONE:
        cuts = [(0, k)]
    elif k < 2 * MTIMES_T_BLOCK:
        h = (k + 1) // 2
        cuts = [(0, h), (h, k)]
    else:
        cuts = [(lo, min(lo + MTIMES_T_BLOCK, k)) for lo in range(0, k, MTIMES_T_BLOCK)]
    t = None
    for lo, hi in cuts:
        if third:
            s0 = s1 = 0.0
            body = lo + (hi - lo) // 4 * 4
            for j in range(lo, body, 2):
                s0 = _fma(u[j], v[j], s0)
                s1 = _fma(u[j + 1], v[j + 1], s1)
            b = s0 + s1
            for j in range(body, hi):
                b = _fma(u[j], v[j], b)
        else:
            b = 0.0
            for j in range(lo, hi):
                b = _fma(u[j], v[j], b)
        t = b if t is None else t + b
    return t


def mtimes(A, B, transposed=False):
    """MATLAB's `A*B` of two real matrices, each element added in the order MATLAB adds it.  `A` is m x k (a 1-D `A`
    is a ROW of k); `B` is k x n (a 1-D `B` is a COLUMN of k); the result has the dimensions that are left (a row
    times a column is a float).  Measured, ref/mlab/mlab_prod.mat (285 sets), every element equal where
    `mtimes_reproduced(m, k, n)` is True (the record was made with 16 threads):

    - a matrix (2 rows or more) times a column: left to right; with every dimension at most 14 the plain sum,
      otherwise each product fused into the sum (one rounding a term), to 5,000 rows; with at most 12 rows and
      1,024 columns or more, `_dot_threads` (the sum is split among 16 threads; another thread count gives other
      bits in MATLAB itself);
    - a row times a column: `_dot_small` (2 to 50 terms);
    - a row times a matrix of n columns: up to n = 14 each element as a row times a column; from n = 15 a row of 3
      adds left to right and a row of 4 in two pairs (a row of 3 measured to n = 5,000);
    - two matrices, every dimension at most 5: each element left to right;
    - 3 x k times k x 3, k from 6 (measured to 1,184): `_dot_pair`.

    `transposed=True` says that MATLAB's expression is `X*X.'`, the transpose WRITTEN in the product (pass `X` and
    `X.T`).  MATLAB then hands the transpose to its product as a flag (a symmetric rank-k update) and adds in another
    order than for the same numbers stored transposed.  Measured for X of 3 rows (ref/mlab/mlab_prodt.mat: 93 widths
    of random numbers, 2 to 5,000, every element equal; 24 widths of probes for the cuts): to 9 terms the plain sum
    left to right; 10 to 39 terms as the stored form (`_dot_pair`); from 40 terms `_dot_t`.  Only this product is
    known: `transposed=True` with other operands raises ValueError.  A transposed VECTOR in the expression
    (`D*r.'`, `D*sum(X, 1).'`) changes nothing (38 widths of 38, k to 1,184): leave `transposed` False for it.

    Any other shape is NOT MATLAB's last bit (its BLAS adds in an order not found): the plain left-to-right sum is
    returned, the same bits on every run."""
    A = as_real(A, "mtimes")
    B = as_real(B, "mtimes")
    rowA, colB = A.ndim == 1, B.ndim == 1
    A2 = A.reshape(1, -1) if rowA else A
    B2 = B.reshape(-1, 1) if colB else B
    if A2.ndim != 2 or B2.ndim != 2 or A2.shape[1] != B2.shape[0]:
        raise ValueError("mtimes: %s times %s" % (A.shape, B.shape))
    m, k = A2.shape
    n = B2.shape[1]
    if transposed and not (m == 3 and n == 3 and np.array_equal(A2, B2.T, equal_nan=True)):
        raise ValueError("mtimes: transposed=True is MATLAB's X*X.' with X of 3 rows (the only product with a "
                         "transpose written in it whose order of adding is known); got %s times %s"
                         % (A.shape, B.shape))
    if k == 0:
        C = np.zeros((m, n))
    else:
        if m == 1 and n == 1:
            f = _dot_small
        elif m == 1:
            f = _dot_small if n <= MTIMES_SMALL else (_dot_small if k == 4 else _dot_plain)
        elif n == 1:
            if max(m, k) <= MTIMES_SMALL:
                f = _dot_plain
            elif k >= MTIMES_SPLIT and m <= MTIMES_SPLIT_ROWS:
                f = _dot_threads
            else:
                f = _dot_fma
        elif m == 3 and n == 3 and k >= MTIMES_PAIR:
            f = _dot_plain if transposed and k <= MTIMES_T_PLAIN else _dot_pair
        else:
            f = _dot_plain
        rows = A2.tolist()
        cols = B2.T.tolist()
        if transposed and m == 3 and n == 3 and k >= MTIMES_T_ROWS:
            C = np.array([[_dot_t(rows[i], cols[j], i == 2 or j == 2) for j in range(3)] for i in range(3)])
        else:
            C = np.array([[f(r, c) for c in cols] for r in rows], dtype=float).reshape(m, n)
    if rowA and colB:
        return float(C[0, 0])
    if rowA:
        return C[0, :]
    if colB:
        return C[:, 0]
    return C


# --- MATLAB's backslash for a tall matrix -----------------------------------------------------------------------
def lsq(A, b):
    """MATLAB's `A\\b` for a TALL (more rows than columns) real matrix `A` and a vector or matrix `b`: Householder QR with
    column pivoting (LAPACK `dgeqp3`), `Q'*b` (`dormqr`), back substitution (`dtrtrs`).  The same bits on every run
    (no threaded BLAS in the path).  MATLAB's own LAPACK sums in another order for a long matrix, so over many rows
    the answer agrees with MATLAB's to a few units in the last place of the largest coefficient (record `lsq` of
    ref/mlab/mlab_edge.mat, 11 fits of 6 to 5,000 rows: every coefficient within 5e-15 relative of MATLAB's, the
    largest measured 8.2e-16; none equal to the bit), and `mtimes(B, c)` with MATLAB's own `c` is MATLAB's `B*c`.
    A SQUARE matrix raises ValueError: MATLAB's square backslash is an LU solve, not this (use `mlsolve.solve` for 2 x 2
    and 3 x 3).

    A rank-deficient `A` (a diagonal element of R at most `max(size(A)) * eps(|R(1,1)|)`): MATLAB's BASIC solution,
    zero for the columns pivoted out, and the warning `MATLAB:rankDeficientMatrix` (a `DesignWarning`)."""
    A = np.array(as_real(A, "lsq"), dtype=float, order="F")
    b = as_real(b, "lsq")
    vec = b.ndim == 1
    bb = np.array(b.reshape(-1, 1) if vec else b, dtype=float, order="F")
    m, n = A.shape
    if m < n:
        raise ValueError("lsq takes a tall matrix")
    if m == n:
        raise ValueError("lsq takes a tall matrix; MATLAB's backslash of a square matrix is an LU solve: use "
                         "pymacos.design.mlsolve.solve (2 x 2 and 3 x 3)")
    qr, jpvt, tau, _work, info = lapack.dgeqp3(A)
    d = np.abs(np.diag(qr[:n, :n]))
    tol = np.spacing(d[0]) * max(m, n)
    r = int(np.count_nonzero(d > tol)) if d[0] > 0 else 0
    qtb, _work, info = lapack.dormqr("L", "T", qr, tau, bb, max(1, 64 * m))
    x = np.zeros((n, bb.shape[1]))
    if r > 0:
        xr, info = lapack.dtrtrs(np.asfortranarray(qr[:r, :r]), np.asfortranarray(qtb[:r]), lower=0)
        x[:r] = xr
    c = np.zeros_like(x)
    c[jpvt - 1] = x
    if r < n:
        warnings.warn(DesignWarning("MATLAB:rankDeficientMatrix",
                                    "Rank deficient, rank = %d, tol = %.4e." % (r, tol)))
    return c.reshape(-1) if vec else c

