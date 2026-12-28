"""Step D7a: hand-derived checks of `System` (made-up numbers, no stored MATLAB result).  Each test carries
`# not compared with MATLAB`.  The first block starts no engine (a System whose spec is made by hand, the engine's
part replaced by a stand-in); the last two blocks use the engine (needs_macos)."""
import math
import warnings

import numpy as np
import pytest

from d7_cases import E5
from pymacos.design import session
from pymacos.design.errors import DesignError, DesignWarning
from pymacos.design.system import System


def bare(n=6):
    """A System with a hand-made spec and no engine."""
    s = System()
    s._spec = {"source": "import", "rx_path": "x.in", "model_size": 128, "n_elt": n}
    return s


# ---- vary: bookkeeping for a call the record does not have ----------------------------------------------------------
def test_vary_decenter_two_records_with_their_own_bounds():
    # not compared with MATLAB.  decenter -> Tx and Ty, same bounds, unit, role, elt; the arrays are independent
    s = bare()
    s.vary(4, "DeCenter", bounds=[-2, 2], unit="um", role="compensator")
    v = s.design_vars()
    assert [q["dof_name"] for q in v] == ["Tx", "Ty"]
    assert all(q["elt"] == 4 and q["family"] == "rigid" and q["param"] == "DeCenter" and q["unit"] == "um"
               and q["role"] == "compensator" and math.isnan(q["mode"]) for q in v)
    v[0]["bounds"][0] = 99.0
    assert list(v[1]["bounds"]) == [-2.0, 2.0] and list(s.design_vars()[0]["bounds"]) == [-2.0, 2.0]   # copies


def test_vary_accumulates_and_clear_empties():
    # not compared with MATLAB
    s = bare()
    assert s.design_vars() == []
    s.vary(1, "Rz")
    s.vary(5, "tilt")
    s.vary(2, "zern", mode=9)
    assert [(q["elt"], q["dof_name"], q["family"]) for q in s.design_vars()] == [
        (1, "Rz", "rigid"), (5, "Rx", "rigid"), (5, "Ry", "rigid"), (2, "", "zern")]
    assert s.design_vars()[3]["mode"] == 9.0
    s.clear_vars()
    assert s.design_vars() == []


def test_vary_refusal_leaves_the_variables_alone_and_names_the_numbers():
    # not compared with MATLAB
    s = bare()
    s.vary(1, "Tx")
    with pytest.raises(DesignError) as e:
        s.vary(9, "Tz")
    assert e.value.identifier == "macos:design:System:eltRange" and str(e.value) == \
        "vary: element 9 out of range (n_elt=6)."
    with pytest.raises(DesignError) as e:
        s.vary(2, "Tz", bounds=[0.5, -1.25])
    assert str(e.value) == "vary: bounds must be [lo hi] with lo<hi; got [0.5 -1.25]."
    assert len(s.design_vars()) == 1


def test_vary_surface_param_warns_with_its_identifier():
    # not compared with MATLAB
    s = bare()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        s.vary(3, "Conic")
    ws = [x.message for x in w if isinstance(x.message, DesignWarning)]
    assert len(ws) == 1 and ws[0].identifier == "macos:design:System:noChannel"
    assert str(ws[0]).startswith("vary(3,'Conic'): surface param has no Phase 7")
    assert s.design_vars()[0]["family"] == "surface"


# ---- the unit factors and the axes ----------------------------------------------------------------------------------
def test_unit_factors_are_matlabs_left_to_right_products():
    # not compared with MATLAB.  pi/180/3600 is (pi/180)/3600: a different double from pi/(180*3600)
    s = bare()
    assert s.unit_factor_("arcsec", True) == (math.pi / 180) / 3600
    assert s.unit_factor_("ARCMIN", True) == (math.pi / 180) / 60
    assert s.unit_factor_("deg", True) == math.pi / 180
    assert s.unit_factor_("mrad", True) == 1e-3 and s.unit_factor_("urad", True) == 1e-6
    assert s.unit_factor_("rad", True) == 1
    assert [s.unit_factor_(u, False) for u in ("m", "MM", "um", "micron", "micrometer", "nm")] == \
        [1, 1e-3, 1e-6, 1e-6, 1e-6, 1e-9]
    with pytest.raises(DesignError) as e:
        s.unit_factor_("mm", True)
    assert e.value.identifier == "macos:design:System:unit" and str(e.value) == "unknown rotation unit 'mm'."
    with pytest.raises(DesignError) as e:
        s.unit_factor_("mrad", False)
    assert str(e.value) == "unknown translation unit 'mrad'."


def test_empty_unit_is_the_bare_si_unit():
    # the record's REF.units 1 and 8 are compared in test_d7_ref.  (A47, fixed: the test asserted the refusal.)
    s = bare()
    for rot in (True, False):
        f = s.unit_factor_("", rot)
        assert f == 1 and f == s.unit_factor_("rad" if rot else "m", rot)


def test_axes_and_rotation_flags():
    # not compared with MATLAB
    s = bare()
    assert [s.dof_axis_(n) for n in ("Rx", "Ry", "Rz", "Tx", "Ty", "Tz")] == [0, 1, 2, 0, 1, 2]
    assert [s.is_rotation_(n) for n in ("Rx", "Ry", "Rz", "Tx", "Ty", "Tz")] == [True] * 3 + [False] * 3


# ---- the perturbations: order, accumulation, one conversion ----------------------------------------------------------
class _Api:
    def __init__(self, cbm):
        self.cbm, self.calls = cbm, []

    def base_unit_to_metres(self):
        return True, self.cbm

    def perturb_elt(self, e, rot, dl, local):
        self.calls.append((e, np.array(rot), np.array(dl), local))
        return True


def test_perturbations_one_per_element_in_increasing_order(monkeypatch):
    # not compared with MATLAB.  Variables on elements 3, 2, 2, 3: calls come as 2, 3; values accumulate by axis
    api = _Api(0.001)

    class Eng:
        lib = type("L", (), {"api": api})
    monkeypatch.setattr(session, "engine", lambda: Eng)
    s = bare()
    s.vary(3, "Rz", unit="arcsec")
    s.vary(2, "Tz", unit="mm")
    s.vary(2, "Tz", unit="um")
    s.vary(3, "Rz", unit="deg")
    s.vary(3, "Tx", unit="mm")
    x = np.array([10.0, 2.0, 500.0, 0.5, 4.0])
    s.apply_perturbations_(s.design_vars(), x)
    assert [c[0] for c in api.calls] == [2, 3]
    assert all(c[3] is True for c in api.calls)                       # the local frame
    e2, e3 = api.calls
    assert list(e2[1]) == [0.0, 0.0, 0.0]
    assert e2[2][2] == (0.0 + 2.0 * 1e-3 + 500.0 * 1e-6) / 0.001 and e2[2][0] == 0.0
    assert list(e3[1]) == [0.0, 0.0, 0.0 + 10.0 * ((math.pi / 180) / 3600) + 0.5 * (math.pi / 180)]
    assert e3[2][0] == 4.0 * 1e-3 / 0.001 and e3[2][2] == 0.0


# ---- the ray-loss penalty ---------------------------------------------------------------------------------------
def test_ray_loss_penalty_through_a_stand_in_evaluate():
    # not compared with MATLAB.  Rays lost: merit + 1e6 * (nRays0 - nRays); equal or more rays: the merit as it is
    s = bare()
    seen = []

    def stand_in(x):
        seen.append(x)
        return {"merit": 0.25, "nRays": 97, "x": x}
    s.evaluate = stand_in
    assert s.ray_penalised_merit_(np.array([1.0]), 100) == 0.25 + 1e6 * (100 - 97)
    assert s.ray_penalised_merit_(np.array([1.0]), 97) == 0.25
    assert s.ray_penalised_merit_(np.array([1.0]), 90) == 0.25
    assert len(seen) == 3


def test_optimize_checks_before_the_engine():
    # not compared with MATLAB.  No variable, a NaN bound: refused before any evaluate
    s = bare()
    with pytest.raises(DesignError) as e:
        s.optimize()
    assert e.value.identifier == "macos:design:System:noVars"
    s.vary(1, "Tz")
    with pytest.raises(DesignError) as e:
        s.optimize()
    assert e.value.identifier == "macos:design:System:bounds"


# ---- from_rx's argument checks ---------------------------------------------------------------------------------------
def test_from_rx_argument_errors_come_before_any_engine_call():
    # not compared with MATLAB (the ids are MATLAB's; the texts of these arguments errors are not compared)
    for size, ident in ((2.5, "MATLAB:validators:mustBeInteger"), (0, "MATLAB:validators:mustBePositive"),
                        (-128, "MATLAB:validators:mustBePositive")):
        with pytest.raises(DesignError) as e:
            System.from_rx("x.in", model_size=size)
        assert e.value.identifier == ident
    with pytest.raises(DesignError) as e:
        System.from_rx("x.in", model_size=100)
    assert e.value.identifier == "macos:init:badModelSize" and "got 100" in str(e.value)


# ---- the engine ---------------------------------------------------------------------------------------------------
@pytest.mark.needs_macos
def test_evaluate_reloads_the_prescription():
    # not compared with MATLAB.  A big step, then the nominal point: the nominal's merit comes back exactly, and
    # two calls at one point agree (evaluate starts from the reloaded prescription each time)
    s = System.from_rx(E5, model_size=128)
    s.vary(2, "Tz", bounds=[-1, 1], unit="mm")
    a = s.evaluate([0.3])
    b = s.evaluate([0.3])
    n = s.evaluate([0.0])
    n2 = s.evaluate([0.0])
    assert a["merit"] == b["merit"] and n["merit"] == n2["merit"]
    assert a["merit"] > 100 * n["merit"]                    # the step is felt: the perturbation is applied
    assert a["nRays"] == n["nRays"]
    assert s.evaluate(np.array([0.3]))["merit"] == a["merit"]


@pytest.mark.needs_macos
def test_translation_in_two_units_is_one_physical_step():
    # not compared with MATLAB.  1 mm and 1000 um are the same step: x*f = 1*1e-3 and 1000*1e-6 differ by one
    # rounding at most, so the merits agree to 1e-9 relative (not bitwise: the two products are not one double)
    s = System.from_rx(E5, model_size=128)
    s.vary(2, "Tz", unit="mm")
    a = s.evaluate([0.1])["merit"]
    s.clear_vars()
    s.vary(2, "Tz", unit="um")
    b = s.evaluate([100.0])["merit"]
    assert a == pytest.approx(b, rel=1e-9)
    s.clear_vars()
    s.vary(2, "Tz", unit="mm")
    assert s.evaluate([0.2])["merit"] > 1.5 * a           # a larger step costs more
