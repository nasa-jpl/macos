"""MATLAB's backslash for a small square system, to the last bit.

Measured 2026-12-26 on MATLAB R2026a (Linux, x86-64, Intel MKL 2025.0.1): 3,000 systems of 2 x 2, 3,000 general
3 x 3 and 3,000 3 x 3 with rows of very different scale (ref/mlab/export_mlab_solve.m, tests/test_mlab_solve.py).
`A \\ b` equals, in every one of them, Gaussian elimination with partial pivoting written the plain way:

  * the pivot of a column is its entry of largest magnitude (the first of equals), rows swapped;
  * a multiplier is a DIVISION by the pivot (not a product with its reciprocal);
  * an update is `a - l*u` as two operations (no fused multiply-add);
  * forward and back substitution go COLUMN by column (the solved unknown is taken out of the rows above or
    below it at once), and an unknown is a division by its pivot.

`numpy.linalg.solve` (LAPACK through another BLAS) gave MATLAB's bits in 57 % of the 3 x 3 systems only.  Found
through the closing check of step D5: the three starting conics of a three-mirror telescope come from such a
solve (`seidel_seed`), one of them differed by one unit in the last place (1.1e-16) for one geometry, and the
solve that follows ended at conics different by 6e-6.

Also measured (ref/mlab/mlab_edge.mat, `sv`: 4,012 solves of 2 x 2 and 3 x 3 matrices by kind; `solve` equals every
one, values and warnings):

  * a LOWER triangular matrix (a diagonal one too) is solved by forward substitution with no pivoting; the general
    elimination gave MATLAB's bits for only 150 of the 250 2 x 2 and 67 of the 250 3 x 3 lower matrices.  An upper
    triangular, a symmetric positive definite, a symmetric indefinite, a permuted triangular and a general matrix
    are the elimination above;
  * a zero pivot is not an error: the division is IEEE (a / 0 is +-Inf, 0 / 0 is NaN) and the multipliers below a
    zero pivot are left as they are, so `[1 2; 2 4] \\ [1; 2]` is [NaN; NaN] and `[1 0; 0 0] \\ [1; 2]` is [1; Inf].
    MATLAB warns `MATLAB:singularMatrix` then (a `DesignWarning` carrying that identifier);
  * `MATLAB:nearlySingularMatrix` where the reciprocal condition number in the 1-norm is below eps (2.2e-16): 3 of the
    3 recorded cases, and none of the 4,000 others.  MATLAB estimates the 1-norm of the inverse; here it is computed
    from the inverse itself, which agrees for a 2 x 2 and a 3 x 3 except, perhaps, in a case within a few percent of
    eps (no record there);
  * `inv` is NOT offered: n solves of the columns of the identity differ from MATLAB's `inv` in 523 of 600 cases.

Not measured: systems larger than 3 x 3 (they raise ValueError); a matrix MATLAB recognises as banded or Hessenberg
(only 2 x 2 and 3 x 3 are taken, where these are the full matrix)."""
import math
import warnings

import numpy as np

from .errors import DesignWarning
from .mlab import as_real

SINGULAR = "MATLAB:singularMatrix"
NEARLY_SINGULAR = "MATLAB:nearlySingularMatrix"
_EPS = 2.220446049250313e-16


def _div(a, b):
    """IEEE division (Python's raises on a zero divisor)."""
    if b != 0.0:
        return a / b
    if a != a or a == 0.0:
        return math.nan
    return math.copysign(math.inf, a) * math.copysign(1.0, b)


def _lu_solve(A, b):
    """Elimination with partial pivoting; returns (x, zero_pivot, A_lu_rows) with the factors for the condition."""
    n = len(A)
    A = [row[:] for row in A]
    b = b[:]
    zero = False
    for k in range(n - 1):
        p = k
        for i in range(k + 1, n):                      # the first entry of largest magnitude
            if abs(A[i][k]) > abs(A[p][k]):
                p = i
        if p != k:
            A[k], A[p] = A[p], A[k]
            b[k], b[p] = b[p], b[k]
        if A[k][k] != 0.0:
            for i in range(k + 1, n):
                A[i][k] = A[i][k] / A[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = A[i][j] - A[i][k] * A[k][j]
    for k in range(n - 1):                             # forward, column by column
        for i in range(k + 1, n):
            b[i] = b[i] - A[i][k] * b[k]
    for k in range(n - 1, -1, -1):                     # back, column by column
        if A[k][k] == 0.0:
            zero = True
        b[k] = _div(b[k], A[k][k])
        for i in range(k):
            b[i] = b[i] - A[i][k] * b[k]
    return b, zero


def _forward(A, b):
    """Forward substitution of a lower triangular matrix, column by column."""
    n = len(A)
    b = b[:]
    zero = False
    for k in range(n):
        if A[k][k] == 0.0:
            zero = True
        b[k] = _div(b[k], A[k][k])
        for i in range(k + 1, n):
            b[i] = b[i] - A[i][k] * b[k]
    return b, zero


def _norm1(M):
    n = len(M)
    return max(sum(abs(M[i][j]) for i in range(n)) for j in range(n))


def _rcond(A):
    """1 / (norm1(A) * norm1(inv(A))), the inverse from `solve` of the columns of the identity; NaN when not finite."""
    n = len(A)
    cols = []
    for j in range(n):
        e = [1.0 if i == j else 0.0 for i in range(n)]
        cols.append(_solve_plain(A, e))
    inv = [[cols[j][i] for j in range(n)] for i in range(n)]
    nA, nI = _norm1(A), _norm1(inv)
    if not (math.isfinite(nA) and math.isfinite(nI)) or nA == 0.0 or nI == 0.0:
        return math.nan
    return 1.0 / (nA * nI)


def _solve_plain(A, b):
    if all(A[i][j] == 0.0 for i in range(len(A)) for j in range(i + 1, len(A))):
        return _forward(A, b)[0]
    return _lu_solve(A, b)[0]


def solve(A, b):
    """MATLAB `A \\ b` for a square `A` (n x n, n = 1, 2 or 3) and a vector `b`: a 1-D array of n numbers.  A larger
    `A` raises ValueError.  A matrix with a zero pivot gives MATLAB's Inf or NaN and the warning
    `MATLAB:singularMatrix`; a reciprocal condition number below eps the warning `MATLAB:nearlySingularMatrix` (both a
    `DesignWarning`, with MATLAB's identifier)."""
    A = np.asarray(as_real(A, "solve"))
    b = as_real(b, "solve").reshape(-1)
    n = A.shape[0]
    if A.ndim != 2 or A.shape != (n, n) or b.size != n:
        raise ValueError("solve takes an n x n matrix and n numbers")
    if n > 3:
        raise ValueError("solve is measured for 2 x 2 and 3 x 3 matrices only (n = %d)" % n)
    Al = [[float(A[i, j]) for j in range(n)] for i in range(n)]
    bl = [float(v) for v in b]
    lower = all(Al[i][j] == 0.0 for i in range(n) for j in range(i + 1, n))
    x, zero = _forward(Al, bl) if lower else _lu_solve(Al, bl)
    if zero:
        warnings.warn(DesignWarning(SINGULAR, "Matrix is singular to working precision."))
    else:
        rc = _rcond(Al)
        if rc < _EPS:
            warnings.warn(DesignWarning(NEARLY_SINGULAR, "Matrix is close to singular or badly scaled. "
                                        "Results may be inaccurate. RCOND = %e." % rc))
    return np.array(x, dtype=float)
