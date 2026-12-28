"""Step D9a: the 44 calls of the static functions (REF.statics): outputs ==, and the 6 refusals."""
import numpy as np
import pytest

from d9a_cases import Bench, L, TOTALS, cell, check_err, exact, load_ref, rec_dict, txt
from pymacos.design.errors import DesignError

REF = load_ref()
CASES = L(REF.statics)


def _args(c):
    out = []
    for a in cell(c.args):
        if hasattr(a, "_fieldnames"):
            out.append(rec_dict(a))
        elif isinstance(a, np.ndarray) and a.dtype.kind in "iuf":
            out.append(a.astype(float))
        elif isinstance(a, (int, np.integer, np.floating)):
            out.append(float(a))
        else:
            out.append(a)
    return out


def test_record_size():
    assert len(CASES) == TOTALS["statics"]
    assert sum(1 for c in CASES if hasattr(c.err, "id")) == TOTALS["statics_refused"]


@pytest.mark.parametrize("i", range(len(CASES)), ids=["%d_%s" % (i, c.fn) for i, c in enumerate(CASES)])
def test_static(i):
    c = CASES[i]
    fn = txt(c.fn)
    args = _args(c)
    what = "%d %s" % (i, fn)
    f = getattr(Bench, fn)
    if hasattr(c.err, "id"):
        with pytest.raises(DesignError) as ei:
            f(*args)
        check_err(ei.value, c.err, what)
        return
    got = f(*args)
    if fn == "sphere_hit":
        P, s = got
        assert len(L(c.ret)) == 2
        exact(P, c.ret[0], what + " P")
        exact(s, c.ret[1], what + " s")
    else:
        exact(got, c.ret, what)
