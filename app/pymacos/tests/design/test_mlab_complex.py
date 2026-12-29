"""MATLAB's complex arithmetic in `pymacos.design.mlmath` (`cmul`, `cdiv`, `cabs`, `cangle`, `csum`, `cmean`) against the
record of MATLAB itself, `ref/mlab/mlab_complex.mat` (made by `ref/mlab/export_mlab_complex.m`: 6000 pairs, the first
5500 ordinary, the last 500 special: zeros and signed zeros, Inf, NaN, 1e300, 1e-300).  Both parts are compared with
`==` (NaN in the same places).  Every ordinary pair must be equal.  For the special pairs the functions reproduce all
of `abs` and `angle` and the following numbers of the 500 (the rest is NOT reproduced and not forced; the test pins
the count of those that differ, so that a change of the rule shows):
    a.*b 62 differ, conj(a).*b 68, complex.*real 81, a./b 50, complex./real 30, real./complex 31.
Not implemented, so not tested: `sqrt(a)`, `exp`, `cos` and `sin` of a complex argument (no count: they were not
tried).  The scalar form is tested on the record's own scalar results."""
import numpy as np
import pytest
import scipy.io

import where
from pymacos.design import mlmath as M

S = scipy.io.loadmat(where.REF + "/mlab/mlab_complex.mat", squeeze_me=True, struct_as_record=False)["S"]
A, B, X = S.a, S.b, S.x
IS = np.asarray(getattr(S, "is"), dtype=int) - 1            # the pairs the scalar results are of (0-based)
ORD = 5500


def _bad(got, ref):
    got = np.asarray(got, dtype=complex)
    ref = np.asarray(ref, dtype=complex)
    eq = (((got.real == ref.real) | (np.isnan(got.real) & np.isnan(ref.real)))
          & ((got.imag == ref.imag) | (np.isnan(got.imag) & np.isnan(ref.imag))))
    return ~eq


CASES = {          # name: (function of the arrays, array record, special pairs that differ, scalar record or None)
    "mul": (lambda: M.cmul(A, B), S.mul, 62, S.mul_s, lambda i: M.cmul(complex(A[i]), complex(B[i]))),
    "conj_mul": (lambda: M.cmul(np.conj(A), B), S.conj_mul, 68, None, None),
    "mulr": (lambda: M.cmul(A, X), S.mulr, 81, None, None),
    "div": (lambda: M.cdiv(A, B), S.div, 50, S.div_s, lambda i: M.cdiv(complex(A[i]), complex(B[i]))),
    "divr": (lambda: M.cdiv(A, X), S.divr, 30, S.divr_s, lambda i: M.cdiv(complex(A[i]), float(X[i]))),
    "rdiv": (lambda: M.cdiv(X, B), S.rdiv, 31, S.rdiv_s, lambda i: M.cdiv(float(X[i]), complex(B[i]))),
    "abs": (lambda: M.cabs(A) + 0j, S.abs_a + 0j, 0, S.abs_s + 0j, lambda i: M.cabs(complex(A[i])) + 0j),
    "angle": (lambda: M.cangle(A) + 0j, S.angle_a + 0j, 0, None, None),
}


@pytest.mark.parametrize("name", list(CASES))
def test_array_form(name):
    f, ref, nspecial, _s, _g = CASES[name]
    bad = _bad(f(), ref)
    assert not bad[:ORD].any(), "%s: %d of %d ordinary pairs differ" % (name, bad[:ORD].sum(), ORD)
    assert bad[ORD:].sum() == nspecial, "%s: %d special pairs differ, documented %d" % (name, bad[ORD:].sum(), nspecial)


@pytest.mark.parametrize("name", [k for k, v in CASES.items() if v[3] is not None])
def test_scalar_form(name):
    _f, ref_arr, nspecial, ref_s, g = CASES[name]
    got = np.array([g(i) for i in IS], dtype=complex)
    bad = _bad(got, ref_s)
    n1 = 1500
    assert not bad[:n1].any(), "%s: %d of the %d ordinary scalar results differ" % (name, bad[:n1].sum(), n1)
    assert bad[n1:].sum() == nspecial, "%s: %d special scalar results differ, documented %d" % (name, bad[n1:].sum(), nspecial)


def test_sum_and_mean():
    for k, n in enumerate(S.ks):
        assert M.csum(A[:n]) == S.sum_a[k], n
        assert M.cmean(A[:n]) == S.mean_a[k], n

