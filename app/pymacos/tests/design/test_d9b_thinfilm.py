"""Step D9b: `thinfilm_rt` against MATLAB's record (REF.thinfilm, 49 cases: 46 accepted, 3 refused)."""
import numpy as np
import pytest

from d9_cases import (ATOL_COMPLEX, check_err, compare_rt, d9_tally_report, getattr_lambda, load_ref,  # noqa: F401
                      near_complex, refused)
from pymacos.design import coating
from pymacos.design.coating import thinfilm_rt
from pymacos.design.errors import DesignError

REF = load_ref().thinfilm
GROUP = __name__


def layers_of(c):
    a = np.asarray(c.layers)
    if a.size == 0:
        return np.zeros((0, 2))
    if a.ndim == 1:
        a = a.reshape(1, -1)
    return a


def call(c):
    return thinfilm_rt(layers_of(c), complex(c.n_inc), complex(c.n_sub), float(c.aoi), float(getattr_lambda(c)))


@pytest.mark.parametrize("i", range(len(REF)))
def test_case(i):
    c = REF[i]
    if refused(c):
        with pytest.raises(DesignError) as ei:
            call(c)
        check_err(ei.value, c.err)
        return
    compare_rt(GROUP, "tf%02d" % i, call(c), c.out)


def test_counts():
    assert len(REF) == 49
    assert sum(refused(c) for c in REF) == 3
    assert list(REF[0].out._fieldnames) == ["rs", "ts", "Rs", "Ts", "eta0s", "etasubs", "rp", "tp", "Rp", "Tp",
                                            "eta0p", "etasubp"]


# ---- hand tests, made-up numbers: not compared with MATLAB ----------------------------------------------------------
def test_near_complex_kind_both_ways():                   # not compared with MATLAB
    with pytest.raises(AssertionError):                   # MATLAB complex, Python real
        near_complex(0.5, np.complex128(0.5 + 0.25j), "x")
    with pytest.raises(AssertionError):                   # MATLAB real, Python complex with a non-zero imaginary part
        near_complex(0.5 + 0.25j, 0.5, "x")
    near_complex(0.5 + 0.25j, np.complex128(0.5 + 0.25j), "x")
    near_complex(complex(0.5, 0.0), 0.5, "x")


def test_near_complex_parts_nan_inf():                    # not compared with MATLAB
    n, inf = float("nan"), float("inf")
    near_complex(complex(n, 1.0), np.complex128(complex(n, 1.0)), "x")
    for a, b in ((complex(n, 1.0), complex(2.0, 1.0)),          # NaN against a finite part
                 (complex(n, 1.0), complex(1.0, n)),            # NaN in the other part
                 (complex(n, 1.0), complex(n, 1.0 + 1e-3)),     # NaN in one part must not excuse the other
                 (complex(inf, 1.0), complex(-inf, 1.0)),       # the other infinity
                 (complex(inf, 1.0), complex(1e300, 1.0))):     # infinity against a finite part
        with pytest.raises(AssertionError):
            near_complex(a, np.complex128(b), "x")
    near_complex(complex(inf, 1.0), np.complex128(complex(inf, 1.0)), "x")
    near_complex(complex(1.0, 1.0), np.complex128(complex(1.0 + 0.5 * ATOL_COMPLEX, 1.0)), "x")
    with pytest.raises(AssertionError):
        near_complex(complex(1.0, 1.0), np.complex128(complex(1.0 + 2 * ATOL_COMPLEX, 1.0)), "x")


def test_one_layer_flat_pair():                           # not compared with MATLAB
    flat = thinfilm_rt([1.38, 1e-4], 1.0, 1.5, 30.0, 6e-4)
    row = thinfilm_rt([[1.38, 1e-4]], 1.0, 1.5, 30.0, 6e-4)
    assert flat == row
    assert flat["Rs"] != thinfilm_rt(np.zeros((0, 2)), 1.0, 1.5, 30.0, 6e-4)["Rs"]


def test_frustrated_gap_overflow_no_exception():          # not compared with MATLAB, NOT PINNED
    lay = [[1.0, 1.0]]                                    # an air gap of 1 mm between glass 1.5 and glass 1.5, 60 deg
    out = thinfilm_rt(lay, 1.5, 1.5, 60.0, 6.328e-4)
    for f in ("Rs", "Rp"):
        assert out[f] == 1.0 or out[f] != out[f], out[f]
    # the helpers return MATLAB's formula: cos(x+iy) = cos x cosh y - i sin x sinh y, 0*Inf = NaN
    c = coating._ccos(complex(0.0, 800.0))
    assert c.real == float("inf") and c.imag != c.imag    # sin 0 = 0, 0 * Inf = NaN
    s = coating._csin(complex(0.0, -800.0))
    assert s.real != s.real and s.imag == -float("inf")
