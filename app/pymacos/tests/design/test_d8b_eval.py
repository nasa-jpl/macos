"""Step D8b: the emitted cameras evaluated (REF.cam.eval, 6 decks): each deck is emitted by `camera_emit` (its text
asserted equal to the stored text first), loaded once with the engine at model size 128, then the stored steps run in
order through `lens_eval`.  Strict machine: every number of F == MATLAB's; elsewhere the bounds of d8_cases.check_F
(the rule of tests/test_d8a_eval.py).  E is compared with the stored E."""
import numpy as np
import pytest

from d8_cases import L, check_F, check_err, emit_camera, emit_equal, is_empty, load_ref, pairs, rule_text, txt
from pymacos.design import session
from pymacos.design.errors import DesignError
from pymacos.design.lens import lens_eval
from pymacos.design.system import _load_rx

pytestmark = pytest.mark.needs_macos
REF = L(load_ref().cam.eval)
FFIELDS = ["xp_virtual", "rms_mm", "rms_waves", "rms_waves_opd", "W", "M", "nLaunched", "nLost", "yR", "yP",
           "dist_pct", "xp", "theta_deg"]


def _opts(a):
    a = list(a) if isinstance(a, np.ndarray) else ([] if is_empty(a) else [a])
    return {str(a[q]): float(a[q + 1]) for q in range(0, len(a), 2)}


def test_record_size():
    assert len(REF) == 6
    assert [txt(o.cam) for o in REF] == ["c_cass", "c_rc", "c_relay", "c_glass", "c_two", "c_opts"]
    assert [len(L(o.steps)) for o in REF] == [3, 3, 2, 4, 2, 2]


@pytest.mark.parametrize("i", range(len(REF)))
def test_deck(i, tmp_path):
    print(rule_text())
    session.macos(128)
    o = REF[i]
    path = str(tmp_path / ("cameval%d.in" % i))
    kw = {k: float(v) for k, v in pairs(o.opts).items()}
    E = emit_camera(txt(o.cam), path, kw)
    emit_equal(E, o.E, "deck %d E" % i, path)
    with open(path, "r", encoding="utf-8", newline="") as fh:
        assert fh.read() == txt(o.text), "deck %d text" % i
    _load_rx(path)
    n = 0
    for j, s in enumerate(L(o.steps)):
        what = "deck %d step %d" % (i, j)
        n += 1
        extra = _opts(s.opts)
        if not is_empty(s.err):
            with pytest.raises(DesignError) as ei:
                lens_eval(E, E["P"], float(s.theta), **extra)
            check_err(ei.value, s.err)
            continue
        F = lens_eval(E, E["P"], float(s.theta), **extra)
        R = s.F
        assert list(F) == FFIELDS, what
        lam_mm = float(extra["lambda_nm"]) * 1e-6 if "lambda_nm" in extra else E["lambda_mm"]
        check_F(F, R, lam_mm, what)
    assert n == len(L(o.steps))
