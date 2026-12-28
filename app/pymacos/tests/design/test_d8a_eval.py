"""Step D8a: `lens_eval` against MATLAB's record (REF.eval, 18 decks): each deck is emitted by `lens_emit` (its text
asserted equal to the stored text first), loaded once, then the stored steps run in order with the stored options.
Where d5_cases.strict() every number of F is == MATLAB's; elsewhere `M`, `nLaunched`, `nLost`, `xp_virtual`, `yP` and
`theta_deg` are equal and each other number is within the bound of its kind (d8_cases.check_F, align_bounds.py).  E is
compared with the stored E (every field but the path, which is the one passed)."""
import numpy as np
import pytest

from d8_cases import all_lenses, check_F, check_err, emit_call, is_empty, lens_E_equal, load_ref, pupil_call, rule_text, txt, L
from pymacos.design import session
from pymacos.design.errors import DesignError
from pymacos.design.lens import lens_eval
from pymacos.design.system import _load_rx

pytestmark = pytest.mark.needs_macos
REF = L(load_ref().eval)
FFIELDS = ["xp_virtual", "rms_mm", "rms_waves", "rms_waves_opd", "W", "M", "nLaunched", "nLost", "yR", "yP",
           "dist_pct", "xp", "theta_deg"]


def _opts(a):
    a = list(a) if isinstance(a, np.ndarray) else ([] if is_empty(a) else [a])
    return {str(a[q]): float(a[q + 1]) for q in range(0, len(a), 2)}


def test_record_size():
    assert len(REF) == 18
    assert sum(len(L(o.steps)) for o in REF) == 55          # 54 evaluations and one refusal (deck 11, its third step)


@pytest.mark.parametrize("i", range(len(REF)))
def test_deck(i, tmp_path):
    """Deck i of the record: emitted, its text equal to the stored text, loaded once, the stored steps in order."""
    print(rule_text())
    session.macos(128)
    LL = all_lenses()
    nsteps = nerr = 0
    if True:
        o = REF[i]
        path = str(tmp_path / ("eval%d.in" % i))
        lens = LL[txt(o.lens)]
        P = pupil_call(lens, o.lam, o.pup)
        E = emit_call(lens, P, path, o.opts)
        lens_E_equal(E, o.E, path, "deck %d E" % i)
        with open(path, "r", encoding="utf-8", newline="") as fh:
            assert fh.read() == txt(o.text), "deck %d text" % i
        _load_rx(path)
        for j, s in enumerate(L(o.steps)):
            what = "deck %d step %d" % (i, j)
            kw = _opts(s.opts)
            nsteps += 1
            if not is_empty(s.err):
                with pytest.raises(DesignError) as ei:
                    lens_eval(E, P, float(s.theta), **kw)
                check_err(ei.value, s.err)
                nerr += 1
                continue
            F = lens_eval(E, P, float(s.theta), **kw)
            R = s.F
            assert list(F) == FFIELDS, what
            lam_mm = float(kw["lambda_nm"]) * 1e-6 if "lambda_nm" in kw else E["lambda_mm"]
            check_F(F, R, lam_mm, what)
    assert nsteps == len(L(o.steps))
