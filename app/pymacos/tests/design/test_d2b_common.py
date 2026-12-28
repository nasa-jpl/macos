"""Shared pieces of the D2b tests (no test in this file): the stored MATLAB answers of `ref/d2/d2_parts.mat`
(variable REF), the stored deck text of a stage, the offset of a stage, and the comparison helpers."""
import os

import numpy as np
import pytest
import scipy.io as sio

from pymacos.design.oi.state import _conv
from test_d2a_common import REFDIR, RUNS, STAGES, deck_in, stored  # noqa: F401

_REF = {}


def ref():
    """REF of d2_parts.mat as plain Python (struct = dict, cell = list, number = float); read once per process."""
    if "REF" not in _REF:
        m = sio.loadmat(os.path.join(REFDIR, "d2_parts.mat"), squeeze_me=True, struct_as_record=False)
        _REF["REF"] = _conv(m["REF"])
    return _REF["REF"]


def parts(run, stage):
    return ref()[run][stage]


def deck_txt(run, stage):
    with open(deck_in(run, stage)) as f:
        return f.read()


def offset_of(run, stage):
    """The offset (deg) of a stage: 0 for s1, P.offset_deg after (REF.(run).(stage).offset_deg holds it)."""
    return float(parts(run, stage)["offset_deg"])


def rel_diff(a, b):
    """Largest |a - b| / |b| over the elements; NaN positions must agree (else inf)."""
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    if a.shape != b.shape:
        return np.inf
    if not np.array_equal(np.isnan(a), np.isnan(b)):
        return np.inf
    k = ~np.isnan(b)
    if not np.any(k):
        return 0.0
    return float(np.max(np.abs(a[k] - b[k]) / np.abs(b[k])))


def abs_diff(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    if a.shape != b.shape:
        return np.inf
    if not np.array_equal(np.isnan(a), np.isnan(b)):
        return np.inf
    k = ~np.isnan(b)
    if not np.any(k):
        return 0.0
    return float(np.max(np.abs(a[k] - b[k])))


# ---- the fast tier (FIXES_D2b item 11): these cases run always; the cases beyond them are marked slow --------------------------------------
_FAST = {"t1": {("d2c", "s1"), ("d2c", "s3"), ("d2a", "s4")},
         "t25": {("d2c", "s2"), ("d2c", "s4")},
         "t4": {("d2c", "s3")},
         "t6": {("d2c", "s4"), ("d2a", "s5")},
         "t7": {("d2c", "s3"), ("d2a", "s1")}}

# Tolerance of the PER-FIELD anchor (tests 2 and 5), relative.  MATLAB's own per-field number is defined only to a few
# parts in 1e8 at d2c s1 and s2: the two chief rays of the anchor (fex_cross_) are 1e-5 rad apart, so 1 - b^2 is about
# 1.5e-11 and is formed from a b within 1.5e-11 of 1; moving b by ONE unit in its last place moves the per-field
# wavefront error by 1.0e-8 (d2c s1) and 1.7e-8 (d2c s2) relative.  Observed differences from MATLAB: 3.1e-8 and
# 6.1e-8, three to four such units (the last-place differences of numpy's and MATLAB's dot and norm).  The rays the
# engine traces are bit-identical to MATLAB's, and with the shared anchor the agreement is 1e-13 to 8e-10.
# Repeatable with a study's own script, not in this repository.  The lead's ruling: 2e-7.
PERFIELD_TOL = 2e-7


def cases(key):
    """pytest parameters (run, stage) of all ten cases, the slow ones marked."""
    return [pytest.param(r, s, marks=() if (r, s) in _FAST[key] else pytest.mark.slow, id="%s-%s" % (s, r))
            for r in RUNS for s in STAGES]


def map_call(run, stage):
    """oi_map(stored X, G, P, offset): the per-field score of the map's fields, computed ONCE per process (tests 2
    and 5 share it)."""
    from pymacos.design.oi.map import oi_map
    k = ("map", run, stage)
    if k not in _REF:
        S = stored(run, stage)
        _REF[k] = oi_map(S.X, S.G, S.P, offset_of(run, stage))
    return _REF[k]
