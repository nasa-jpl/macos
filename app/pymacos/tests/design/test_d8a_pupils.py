"""Step D8a: `lens_pupils` against MATLAB's record (REF.pupils, 156 cases): every field of P with == (Inf and NaN
equal), or the refusal."""
import numpy as np
import pytest

from d8_cases import all_lenses, check_err, exact, is_empty, load_ref, maxdiff, pupil_call, txt, L
from pymacos.design.errors import DesignError

REF = L(load_ref().pupils)
FIELDS = ["efl", "bfl", "z_focus", "z_img", "z_ep", "D", "z_xp", "Dxp", "fno", "fno_w", "u_img", "yP_unit", "z_obj",
          "cone", "object", "n", "c", "z", "z_s", "a_s", "lambda_nm"]


def test_all_cases():
    assert len(REF) == 156
    LL = all_lenses()
    n_ok = n_err = 0
    for i, o in enumerate(REF):
        lens = LL[txt(o.lens)]
        if is_empty(o.err):
            P = pupil_call(lens, o.lam, o.opts)
            assert list(P) == FIELDS, i
            for k in FIELDS:
                a, b = P[k], getattr(o.P, k)
                assert maxdiff(a, b) == 0.0, "case %d %s: %r vs MATLAB %r" % (i, k, a, b)
                exact(a, b, "case %d %s" % (i, k))
            n_ok += 1
        else:
            with pytest.raises(DesignError) as ei:
                pupil_call(lens, o.lam, o.opts)
            check_err(ei.value, o.err)
            n_err += 1
    assert n_ok + n_err == 156 and n_err == 8


def test_stop_is_required_and_keyword_is_object():
    from pymacos.design.lens import lens_pupils
    LL = all_lenses()
    with pytest.raises(DesignError) as ei:
        lens_pupils(LL["sing"], 587.5618, epd=10.0)
    assert ei.value.identifier == "MATLAB:nonExistentField"
    P = lens_pupils(LL["sing"], 587.5618, stop=[-10.0, 4.0], object=300.0)
    assert P["object"] == 300.0 and P["z_obj"] == -300.0


def test_height_at_a_vertex_uses_the_gap_that_starts_there():     # not compared with MATLAB
    """`height_` finds the LAST vertex with z <= zq: at a vertex the gap that starts there is used (h = y(j) itself).
    The two gaps agree in exact arithmetic, so a real lens cannot tell them apart; the arrays here do (y(3) = 5, but
    the gap before the vertex would give 0.2 * 1e16)."""
    from pymacos.design.lens import _height
    z = np.array([0.0, 0.1, 0.30000000000000004])
    y = np.array([0.0, 0.0, 5.0])
    u = np.array([0.0, 1e16, 0.0])
    assert _height(z, y, u, 0, float(z[2])) == 5.0
    assert _height(z, y, u, 0, float(z[1])) == 0.0
    assert _height(z, y, u, 0, -1.0) == 0.0 + (-1.0 - 0.0) * 0       # ahead of surface 1: y(1) + (zq - z(1)) u0
