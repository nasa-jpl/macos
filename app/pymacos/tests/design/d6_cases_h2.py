"""Helpers of the tests of step D6, part H2 (`pupil_quality`, `tma_conic_recipe`, `linear_astig_fold`) against
ref/d6/d6_helpers.mat.  Part H1 writes its own `d6_cases.py`; this file stands apart so that the two parts can be
merged without a clash."""
import contextlib
import io
import os

import numpy as np
import scipy.io

from d5_cases import ALL_CASES, PUPIL_CASES, ATOL_PUPIL, measure, measuring, near, strict  # noqa: F401
from pymacos.design.errors import DesignError

REF_D6 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref", "d6", "d6_helpers.mat")

# A number MATLAB and numpy both make by summing over many samples, or by a least-squares solve, differs from the
# other's in the last bit or two (the MATLAB library is MKL; numpy is not).  Measured 2026-12-26 on the Linux
# machine that made the answers: see the table `test_zz_table_of_differences` prints (run with -s).  Such a number
# is compared at relative FIT_RTOL (of itself, or of the largest coefficient where the number is a coefficient
# that may be a rounding residue), the lead's ruling of 2026-12-26 in SPEC_D6_H section 3 rule 6.
FIT_RTOL = 1e-14      # measured largest 8.2e-16 (relative to the largest coefficient): the least-squares fit

_CACHE = {}


def load_ref_helpers():
    """REF of ref/d6/d6_helpers.mat as scipy gives it (squeezed, struct_as_record=False)."""
    if "ref" not in _CACHE:
        _CACHE["ref"] = scipy.io.loadmat(REF_D6, squeeze_me=True, struct_as_record=False)["REF"]
    return _CACHE["ref"]


def call_out(call, i=0):
    """The i-th (0-based) output of a recorded call: a call with one output stores it bare (squeezed), one with
    several stores an object array."""
    out = call.out
    if isinstance(out, np.ndarray) and out.dtype == object:
        return out[i]
    assert i == 0, "the call has one output"
    return out


def err_id(call):
    """The identifier of the error MATLAB raised in a recorded call ('' if none)."""
    return "" if np.size(call.err) == 0 else str(call.err)


def printed(call):
    """The text a recorded call printed."""
    return "" if np.size(call.printed) == 0 else str(call.printed)


def run_printing(f, *a, **k):
    """`(result, text)`: the value of f(*a, **k) and what it printed (the engine's own console output goes to
    fd 1, which `session.quiet` silences; Python's `print` goes here)."""
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        r = f(*a, **k)
    return r, buf.getvalue()


def raised_id(f, *a, **k):
    """The identifier of the DesignError f(*a, **k) raises ('' where it raises none)."""
    try:
        f(*a, **k)
    except DesignError as e:
        return e.identifier
    return ""


def _flat(x):
    return np.asarray(x, dtype=float).reshape(-1)


def exact(a, b, label):
    """Equal to the last bit (NaNs in the same places, and an infinity equal on both sides): the rule where the
    engine is MATLAB's bit for bit; elsewhere `near` at ATOL_PUPIL."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    assert a.shape == b.shape, "%s: shape %s vs %s" % (label, a.shape, b.shape)
    if strict():
        assert np.array_equal(a, b, equal_nan=True), "%s: largest difference %g" % (
            label, float(np.nanmax(np.abs(a - b))) if a.size else 0.0)
    else:
        near(a, b, label, ATOL_PUPIL)


SEEN = {}     # label -> (largest absolute difference, scale), for the table


def fitted(a, b, label, scale=None):
    """A number made by a sum over many samples or a least-squares solve.  Equal where the engine is not MATLAB's
    and the arithmetic is (not reached here); else within FIT_RTOL of `scale` (default: its own largest |b|) in
    strict mode, ATOL_PUPIL elsewhere.  The difference is recorded in SEEN."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    assert a.shape == b.shape, "%s: shape %s vs %s" % (label, a.shape, b.shape)
    if measuring():
        assert np.array_equal(np.isnan(a), np.isnan(b)), "%s: NaNs are not in the same places" % label
        assert not ((np.isinf(a) | np.isinf(b)) & (a != b)).any(), "%s: an infinity against another value" % label
    d = float(np.max(np.abs(a - b))) if a.size else 0.0
    sc = float(np.max(np.abs(b))) if scale is None else float(scale)
    old = SEEN.get(label, (0.0, 0.0))
    SEEN[label] = (max(old[0], d), max(old[1], sc))
    bound = FIT_RTOL * sc if strict() else max(ATOL_PUPIL, FIT_RTOL * sc)
    if measuring():
        measure(label, a, b, bound=bound)
        return
    assert d <= bound, "%s: largest difference %g (scale %g, bound %g)" % (label, d, sc, bound)
