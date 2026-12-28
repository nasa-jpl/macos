"""Step D9b: `pbs_macneille` against MATLAB's record (REF.pbs, 33 cases: 20 accepted, 13 refused)."""
import numpy as np
import pytest

from d9_cases import (check_err, compare_rt, d9_tally_report, exact, load_ref, refused, txt)  # noqa: F401
from pymacos.design.coating import pbs_macneille
from pymacos.design.errors import DesignError

REF = load_ref().pbs
GROUP = __name__
FIELDS = ["n_glass", "n_glass_mn", "layers", "thk", "theta", "theta_H", "theta_L", "brewster_resid", "design",
          "nperiod", "qw_total", "lambda", "aoi", "rt"]


def kwargs_of(c):
    a = list(np.asarray(c.args, dtype=object).reshape(-1)) if np.size(c.args) else []
    kw = {}
    for k in range(0, len(a), 2):
        name = str(a[k])
        v = a[k + 1]
        kw["lambda_" if name == "lambda" else name] = str(v) if isinstance(v, str) else float(v)
    return kw


@pytest.mark.parametrize("i", range(len(REF)))
def test_case(i):
    c = REF[i]
    kw = kwargs_of(c)
    if refused(c):
        with pytest.raises(DesignError) as ei:
            pbs_macneille(**kw)
        check_err(ei.value, c.err)
        return
    S = pbs_macneille(**kw)
    R = c.S
    assert list(S.keys()) == FIELDS == list(R._fieldnames)
    for f in ("n_glass", "n_glass_mn", "theta_H", "theta_L", "brewster_resid", "nperiod", "qw_total", "lambda", "aoi"):
        exact(S[f], getattr(R, f), "%s %s" % (i, f))
    assert S["design"] == txt(R.design)
    n = S["layers"].shape[0]
    assert S["layers"].shape == (n, 3) and np.shape(R.layers) == (n, 3)
    exact(S["layers"], R.layers, "layers")
    for f in ("thk", "theta"):
        assert S[f].shape == (n, 1)
        exact(S[f].reshape(-1), np.asarray(getattr(R, f)).reshape(-1), f)
    compare_rt(GROUP, "pbs%02d" % i, S["rt"], R.rt)


def test_counts():
    assert len(REF) == 33
    assert sum(refused(c) for c in REF) == 13


def test_negative_snell_term_is_not_a_math_domain_error():      # not compared with MATLAB
    # n_glass = -5 at 45 degrees: inv_s = -3.54 passes the guard (inv_s < every index) but 1 - (inv_s/nL)^2 < 0.
    # MATLAB's sqrt is complex there; the layer arithmetic must not raise math.sqrt's ValueError.  (The asind of the
    # same invariant is complex too and the package's mlmath refuses it with its own text; that is what raises.)
    with pytest.raises(ValueError) as ei:
        pbs_macneille(n_glass=-5.0)
    assert "math domain" not in str(ei.value)
    assert "complex" in str(ei.value)
