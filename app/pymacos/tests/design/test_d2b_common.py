"""Shared pieces of the D2b tests (no test in this file): the stored MATLAB answers of `ref/d2/d2_parts.mat`
(variable REF), the stored deck text of a stage, the offset of a stage, and the comparison helpers."""
import os

import numpy as np
import pytest
import scipy.io as sio

from pymacos.design.oi.state import _conv
from test_d2a_common import (REFDIR, RUNS, STAGES, bad_entries, below, deck_in, maxabs, maxrel, passes, stored,  # noqa: F401
                             tol)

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


def rel_diff(a, b, label=None, kind=None, bound=None):
    """Largest |a - b| / |b| over the elements; inf for a shape or NaN-place mismatch.  With a `label` the comparison is
    recorded by `measure` (PYDESIGN_MEASURE); without one it is not (a comparison of two Python numbers)."""
    return maxrel(label, a, b, kind, bound, record=label is not None)


def abs_diff(a, b, label=None, kind=None, bound=None):
    """Largest |a - b|; inf for a shape or NaN-place mismatch; recorded by `measure` when a `label` is given."""
    return maxabs(label, a, b, kind, bound, record=label is not None)


# ---- the fast tier (FIXES_D2b item 11): these cases run always; the cases beyond them are marked slow --------------------------------------
_FAST = {"t1": {("d2c", "s1"), ("d2c", "s3"), ("d2a", "s4")},
         "t25": {("d2c", "s2"), ("d2c", "s4")},
         "t4": {("d2c", "s3")},
         "t6": {("d2c", "s4"), ("d2a", "s5")},
         "t7": {("d2c", "s3"), ("d2a", "s1")}}

# Tolerance of the PER-FIELD anchor (tests 2 and 5), relative.  Since 2026-12-28 the denominator of the anchor
# (fex_cross_: the crossing of two chief rays 1e-5 rad apart) is |d1 x d2|^2 (`sin2_`), which has no cancellation, and the
# stored MATLAB records were remade on that library.  On a strict machine (the engine's rays are MATLAB's to the last bit)
# the largest difference of the per-field wavefront numbers from the record is now 3.9e-11 relative (d2a s4; 0 in most
# cases, measured over all ten cases and the map statistics on 2026-12-28), so the bound is 4e-10, ten times that rounded
# up to one digit.  Until 2026-12-28 the denominator was `1 - b^2`, about 1.5e-11 formed from a b within 1.5e-11 of 1
# (five of sixteen digits kept): one unit in the last place of b moved the per-field number by 1.0e-8 (d2c s1) and 1.7e-8
# (d2c s2), the observed differences from MATLAB were 3.1e-8 and 6.1e-8, and the bound was 2e-7.  The 2e-7 stays the
# bound of another machine (not measured after the fix).
PERFIELD_TOL = 2e-7           # the bound of a machine whose rays are not MATLAB's (strict() false); the strict one is 4e-10
PERFIELD_TOL_STRICT = 4e-10


def perfield_tol():
    """The per-field anchor's bound on this machine: 4e-10 where the engine's rays are MATLAB's, else 2e-7."""
    return tol(PERFIELD_TOL_STRICT, PERFIELD_TOL)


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
