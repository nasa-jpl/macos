"""Three small products of 3-vectors, written out so that they round as MATLAB's do.

Measured 2026-12-26 on the layouts of ref/d5: numpy's `@` and `numpy.linalg.norm` differ from MATLAB in the last
bit of some results and in the sign of a zero (a sum started from +0 turns a row of negative zeros into +0 where
MATLAB gives -0).  The forms below reproduce MATLAB bit for bit: first on the 48 stored numbers of two tilted
layouts, where the choice was made among several forms, then on all 1857 stored numbers of the 25 N-mirror layouts
the tests build.  The deck writer prints 17 significant digits and the sign of a zero, so the last bit shows in a
deck.  Not shown: that they agree on every input.  Nothing here calls the platform's math library for a sine or a
cosine (`pymacos.design.mlmath` holds those); `norm3` relies on Python's `math.hypot` of three numbers, which equalled
MATLAB's `norm` in 3,000 of 3,000 random 3-vectors (ref/mlab/mlab_small.mat) and in 192 of 192 vectors of 2 to 276
numbers (ref/mlab/mlab_prod.mat, `Nrm`) on Python 3.13: another Python's `hypot` may round differently.

A complex argument raises TypeError (numpy would drop the imaginary part with a warning)."""
import math

import numpy as np

from ..mlab import as_real


def norm3(v):
    """MATLAB `norm(v)` of a 3-vector: `math.hypot`, which agreed with MATLAB in every stored number; the square
    root of a plain sum of squares (numpy's norm) did not.  The same `math.hypot(*v)` is MATLAB's `norm` and
    `vecnorm` of vectors of 2 to 276 numbers (192 of 192, record `Nrm`), the length of the vector being the number of
    arguments."""
    v = as_real(v, "norm3").reshape(-1)
    return math.hypot(float(v[0]), float(v[1]), float(v[2]))


def normv(v):
    """MATLAB `norm(v)` and `vecnorm` of a real vector of 2 to 276 numbers: `math.hypot(*v)` (record `Nrm`, 192 of
    192; see `norm3`).  NOT known to be MATLAB's last bit: a longer vector, and a vector holding a NaN or an Inf
    (`math.hypot(inf, nan)` is Inf); for those numpy's norm is returned, the value this package gave before the
    function existed."""
    v = as_real(v, "normv").reshape(-1)
    if 2 <= v.size <= 276 and np.all(np.isfinite(v)):
        return math.hypot(*[float(t) for t in v])
    return float(np.linalg.norm(v))


def dot3(a, b):
    """MATLAB's scalar product of two 3-vectors: `a.'*b`, `a*b.'` of a row and a column, `dot(a, b)`.  Measured
    (ref/mlab/mlab_small.mat, 3000 of 3000 cases): the second and third products are added first, then the first,
    `(a2*b2 + a3*b3) + a1*b1`.  For `sum(a.*b)`, or one element of a row times a matrix, use `sumprod3`.  NOT the
    column-wise `dot(X, Y)` of two 3 x K matrices: that one is a sum of the products, left to right (`sumprod3`;
    12 of 12 columns, record `Nrm`, where this form differs in 2 of the 12)."""
    a = as_real(a, "dot3")
    b = as_real(b, "dot3")
    return float((a[1] * b[1] + a[2] * b[2]) + a[0] * b[0])


def sumprod3(a, b):
    """MATLAB `sum(a.*b)` of two 3-vectors, and one element of a row times a 3 x N matrix: the three products
    summed left to right, `(a1*b1 + a2*b2) + a3*b3` (3000 of 3000 cases), and each column of `dot(X, Y)` of two 3 x K
    matrices (12 of 12, record `Nrm`)."""
    a = as_real(a, "sumprod3")
    b = as_real(b, "sumprod3")
    return float(a[0] * b[0] + a[1] * b[1] + a[2] * b[2])


def rowtimes3(a, D):
    """MATLAB `a.' * D` of a 3-vector and a 3 x N matrix, as a 1-D array of N numbers.  Measured
    (ref/mlab/mlab_prod.mat): up to N = 14 each element is added as a scalar product of two vectors (`dot3`); from
    N = 15 on (to 5,000) the three products are added left to right (`sumprod3`)."""
    a = as_real(a, "rowtimes3")
    D = as_real(D, "rowtimes3").reshape(3, -1)
    if D.shape[1] <= 14:
        return np.array([dot3(a, D[:, j]) for j in range(D.shape[1])], dtype=float)
    return np.array([a[0] * D[0, j] + a[1] * D[1, j] + a[2] * D[2, j] for j in range(D.shape[1])], dtype=float)


def mtimes3(M, v):
    """MATLAB `M*v` of a 3 x 3 matrix and a 3-vector: each row's three products summed left to right, with no
    zero to start the sum from."""
    M = as_real(M, "mtimes3")
    v = as_real(v, "mtimes3")
    return np.array([M[i, 0] * v[0] + M[i, 1] * v[1] + M[i, 2] * v[2] for i in range(3)], dtype=float)


def cross3(a, b):
    """MATLAB `cross(a, b)` of two 3-vectors, written out as MATLAB's cross.m computes it (each component a
    difference of two products); numpy's cross is not used."""
    a = as_real(a, "cross3")
    b = as_real(b, "cross3")
    return np.array([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]], dtype=float)
