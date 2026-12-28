"""probe_mkl.py LIBMKL_RT : does Intel's public library give MATLAB's stored `svd` and tall `A\\b`, bit for bit?

MATLAB R2026a's linear algebra is Intel oneMKL 2025.0.1 (`version -lapack`; record `info` of mlab_svd.mat).  The
same version is public (`pip install mkl==2025.0.1` puts `libmkl_rt.so.2` in the environment's `lib`).  This script
loads that file by ctypes (no numpy or scipy build is involved) and calls the LAPACK routines MATLAB's results
point to: `dgesdd` for `[U,S,V] = svd(A,'econ')` (a wide matrix through its transpose) and `dgeqp3`, `dormqr`,
`dtrtrs` for a tall `A\\b`.  It prints how many stored results are reproduced whole.

Measured 2026-12-27 on the Linux machine that made the records (AVX2, 16 threads): svd 432 of 432; tall fits
10 of 11 (not the one of 5,000 rows).  With one thread: svd 416 of 432.  numpy and scipy from PyPI (OpenBLAS)
with the same routines: svd 0 of 432; fits 0 of 11 (within 8.2e-16 relative).  Not a test: the library does
not use this, see FIXLIST B39.
"""
import ctypes as C
import os
import sys

import numpy as np
import scipy.io as sio

HERE = os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault("MKL_INTERFACE_LAYER", "ILP64")
os.environ.setdefault("MKL_THREADING_LAYER", "INTEL")
mkl = C.CDLL(sys.argv[1], mode=C.RTLD_GLOBAL)
i64 = C.c_int64
P = lambda a: a.ctypes.data_as(C.POINTER(C.c_double))                # noqa: E731
IP = lambda a: a.ctypes.data_as(C.POINTER(i64))                      # noqa: E731
I = lambda v: C.byref(i64(v))                                        # noqa: E731,E741


def svd(a):
    A = np.array(a, dtype=float, order="F")
    m, n = A.shape
    r = min(m, n)
    s, U, Vt = np.zeros(r), np.zeros((m, r), order="F"), np.zeros((r, n), order="F")
    lw = 200 * (m + n) + 5000
    work, iw, info = np.zeros(lw), np.zeros(8 * r, dtype=np.int64), i64(0)
    mkl.dgesdd_(b"S", I(m), I(n), P(A), I(m), P(s), P(U), I(m), P(Vt), I(r), P(work), I(lw), IP(iw), C.byref(info))
    assert info.value == 0
    return U, s, Vt.T


def lsq(A, b):
    A = np.array(A, dtype=float, order="F")
    bb = np.array(b, dtype=float, order="F").reshape(-1, 1).copy(order="F")
    m, n = A.shape
    jpvt, tau, lw, info = np.zeros(n, dtype=np.int64), np.zeros(n), 64 * (m + n) + 1000, i64(0)
    work = np.zeros(lw)
    mkl.dgeqp3_(I(m), I(n), P(A), I(m), IP(jpvt), P(tau), P(work), I(lw), C.byref(info))
    mkl.dormqr_(b"L", b"T", I(m), I(1), I(n), P(A), I(m), P(tau), P(bb), I(m), P(work), I(lw), C.byref(info))
    mkl.dtrtrs_(b"U", b"N", b"N", I(n), I(1), P(A), I(m), P(bb), I(m), C.byref(info))
    c = np.zeros(n)
    c[jpvt - 1] = bb[:n, 0]
    return c


buf = C.create_string_buffer(200)
mkl.mkl_get_version_string(buf, C.c_int(200))
mkl.mkl_get_max_threads.restype = C.c_int
print(buf.value.decode().strip(), "|", mkl.mkl_get_max_threads(), "threads")
R = sio.loadmat(os.path.join(HERE, "mlab_svd.mat"), squeeze_me=True, struct_as_record=False)
ok = n = 0
for v in R["V"]:
    for k in range(int(v.K)):
        a, Ue, Se, Ve = v.A[:, :, k], v.Ue[:, :, k], np.atleast_1d(v.Se[:, k]), v.Ve[:, :, k]
        if v.m < v.n:
            Vv, s, U = svd(np.ascontiguousarray(a.T))
        else:
            U, s, Vv = svd(a)
        n += 1
        ok += int(np.array_equal(U, Ue) and np.array_equal(s, Se) and np.array_equal(Vv, Ve))
print("svd(A, 'econ'): U, S and V all MATLAB's in %d of %d" % (ok, n))
E = sio.loadmat(os.path.join(HERE, "mlab_edge.mat"), squeeze_me=True, struct_as_record=False)
fits = []
for s_ in E["lsq"]:
    xq, yq = np.asarray(s_.xq, float), np.asarray(s_.yq, float)
    B = np.column_stack([np.ones_like(xq), xq, yq] + ([2 * (xq**2 + yq**2) - 1] if int(s_.ncol) == 4 else []))
    fits.append(int(np.array_equal(lsq(B, np.asarray(s_.w, float)), np.asarray(s_.c, float))))
print("tall A\\b: every coefficient MATLAB's in %d of %d fits %s" % (sum(fits), len(fits), fits))
