"""Step D7a: `System.optimize` (scipy's SLSQP in place of MATLAB's fmincon 'sqp') against ref/d7/d7_ref.mat.

The method is compared by what it achieves, not bit for bit: MATLAB's own test inequalities (tDesignOptimize and
the telescope's test), and `merit_opt <= merit0` for the four recorded runs.  What is MATLAB's EXACTLY is compared
exactly: merit0, x0, vars, and `evaluate` before and after.  The table of the four runs against MATLAB's is only
PRINTED (run with -s), never asserted on: the lead sets any bound against it afterwards."""
import numpy as np
import pytest

from d7_cases import E5, TEL, exact, f64, ints, L, load_ref, same, var_equal
from pymacos.design.errors import DesignError
from pymacos.design.system import System

pytestmark = pytest.mark.needs_macos
REF = load_ref()
TABLE = []


def _row(name, ml, py):
    TABLE.append((name, ml, py))


@pytest.fixture(scope="module")
def runs():
    """The four recorded runs of export_d7.m, in its order, on one System."""
    s = System.from_rx(E5, model_size=128)
    s.vary(2, "despace", bounds=[-1, 1], unit="mm")
    out = {"before": s.evaluate(0)}
    out["opt1"] = s.optimize(x0=0.10, MaxIter=25)
    out["after_opt1"] = s.evaluate(0)
    out["opt0"] = s.optimize()
    out["opt_clamped"] = s.optimize(x0=3, MaxIter=5)
    s.clear_vars()
    s.vary(2, "tilt", bounds=[-50, 50], unit="urad")
    out["opt2"] = s.optimize(x0=[20, -10], MaxIter=40)
    out["system"] = s
    return out


@pytest.mark.parametrize("name", ["opt1", "opt0", "opt_clamped", "opt2"])
def test_what_is_matlabs_exactly(runs, name):
    rec = getattr(REF.e5, name)
    r, m = runs[name], rec.res
    same(r["merit0"], m.merit0, name + " merit0")           # the start's merit: the engine's
    exact(r["x0"], np.atleast_1d(f64(m.x0)), name + " x0")
    got, want = r["vars"], L(m.vars)
    assert len(got) == len(want)
    for j, (g, v) in enumerate(zip(got, want)):
        var_equal(g, v, "%s var %d" % (name, j + 1))
    assert list(r) == ["x_opt", "merit_opt", "merit0", "x0", "exitflag", "output", "vars"]
    assert list(r["output"]) == ["iterations", "funcCount", "algorithm", "message"]
    assert r["output"]["algorithm"] == "SLSQP"
    assert r["exitflag"] in (1, 0, -2)


@pytest.mark.parametrize("name", ["opt1", "opt0", "opt_clamped", "opt2"])
def test_the_merit_does_not_get_worse(runs, name):
    r = runs[name]
    assert r["merit_opt"] <= r["merit0"]
    assert np.all(np.abs(r["x_opt"]) <= 1e9)                 # finite
    lo = np.array([v["bounds"][0] for v in r["vars"]])
    hi = np.array([v["bounds"][1] for v in r["vars"]])
    assert np.all(r["x_opt"] >= lo) and np.all(r["x_opt"] <= hi)     # SLSQP held the bounds


def test_evaluate_before_and_after_equals_matlabs(runs):
    same(runs["before"]["merit"], REF.e5.ev1.out[0].merit, "evaluate(0) before")
    same(runs["after_opt1"]["merit"], REF.e5.ev1_after_opt.merit, "evaluate(0) after optimize")
    assert runs["after_opt1"]["nRays"] == ints(REF.e5.ev1_after_opt.nRays) == runs["before"]["nRays"]


def test_opt1_matlabs_own_inequalities(runs):
    # tDesignOptimize: x0 = 0.10, MaxIter = 25
    r = runs["opt1"]
    m_nom = runs["before"]["merit"]
    assert r["merit_opt"] < r["merit0"]
    assert r["merit_opt"] <= 1.5 * m_nom
    assert abs(r["x_opt"][0]) < 0.10


# The lead's ruling of 2026-12-27, from the first table of these runs: scipy's SLSQP ended at a merit no larger
# than MATLAB's fmincon in all five recorded runs (four here, the telescope below; the largest ratio was 1.0000, at
# a bound, and 0.006 where MATLAB stopped at its iteration cap).  Held: not worse than MATLAB's by more than 1 %.
RTOL_MERIT_VS_MATLAB = 0.01


def test_the_table_of_the_four_runs(runs, capsys):
    """Printed; and Python's merit at the solution is no worse than MATLAB's by more than RTOL_MERIT_VS_MATLAB."""
    for name in ("opt1", "opt0", "opt_clamped", "opt2"):
        assert runs[name]["merit_opt"] <= (1 + RTOL_MERIT_VS_MATLAB) * float(getattr(REF.e5, name).res.merit_opt), name
    lines = ["%-12s %-7s %-26s %-24s %-8s %-6s %-6s" % ("run", "by", "x_opt", "merit_opt", "exitflag", "iter", "nfev")]
    for name in ("opt1", "opt0", "opt_clamped", "opt2"):
        m = getattr(REF.e5, name).res
        r = runs[name]
        lines.append("%-12s %-7s %-26s %-24.17g %-8d %-6d %-6d" % (
            name, "MATLAB", np.array2string(np.atleast_1d(f64(m.x_opt)), precision=10), float(m.merit_opt),
            ints(m.exitflag), ints(m.output.iterations), ints(m.output.funcCount)))
        lines.append("%-12s %-7s %-26s %-24.17g %-8d %-6d %-6d" % (
            "", "Python", np.array2string(r["x_opt"], precision=10), r["merit_opt"], r["exitflag"],
            r["output"]["iterations"], r["output"]["funcCount"]))
        lines.append("%-12s merit0 MATLAB %.17g Python %.17g" % ("", float(m.merit0), r["merit0"]))
    with capsys.disabled():
        print("\n" + "\n".join(lines))


# ---- the telescope (REF.tel.b: the deck stored, a new init) ------------------------------------------------------
@pytest.fixture(scope="module")
def tel():
    T = REF.tel.b
    s = System.from_rx(TEL, model_size=ints(REF.tel.model_size))
    s.vary(2, "despace", bounds=[-2, 2], unit="mm")
    base = s.evaluate(0)
    bad = s.evaluate(0.5)
    res = s.optimize(x0=0.5, MaxIter=40)
    again = s.evaluate(0)
    return {"T": T, "base": base, "bad": bad, "res": res, "again": again}


def test_tel_equals_matlab_before_and_after(tel):
    T = tel["T"]
    same(tel["base"]["merit"], T.base.merit, "tel base")
    same(tel["bad"]["merit"], T.bad.merit, "tel bad")
    same(tel["again"]["merit"], T.again.merit, "tel again")
    assert tel["base"]["nRays"] == ints(T.base.nRays) == tel["bad"]["nRays"] == tel["again"]["nRays"]
    same(tel["res"]["merit0"], T.res.merit0, "tel merit0")
    exact(tel["res"]["x0"], np.atleast_1d(f64(T.res.x0)), "tel x0")


def test_tel_matlabs_own_inequalities(tel):
    base, bad, res = tel["base"], tel["bad"], tel["res"]
    assert base["merit"] < 1e-9
    assert bad["merit"] > 1e3 * base["merit"] + 1e-9
    assert res["merit_opt"] < bad["merit"] / 10
    assert abs(res["x_opt"][0]) < 0.05


def test_tel_table_row(tel, capsys):
    m = tel["T"].res
    r = tel["res"]
    assert r["merit_opt"] <= (1 + RTOL_MERIT_VS_MATLAB) * float(m.merit_opt)
    assert len(r["vars"]) == 1 and r["vars"][0]["dof_name"] == str(m.vars.dof_name) == "Tz"
    assert r["vars"][0]["unit"] == str(m.vars.unit) and list(r["vars"][0]["bounds"]) == [float(v) for v in m.vars.bounds]
    with capsys.disabled():
        print("\ntel (x0=0.5, MaxIter=40)  MATLAB: x_opt %.17g merit_opt %.17g exitflag %d iter %d nfev %d"
              % (float(m.x_opt), float(m.merit_opt), ints(m.exitflag), ints(m.output.iterations),
                 ints(m.output.funcCount)))
        print("                          Python: x_opt %.17g merit_opt %.17g exitflag %d iter %d nfev %d"
              % (r["x_opt"][0], r["merit_opt"], r["exitflag"], r["output"]["iterations"],
                 r["output"]["funcCount"]))


# ---- the refusals ---------------------------------------------------------------------------------------------------
def test_optimize_refusals(runs):
    s = runs["system"]
    with pytest.raises(DesignError) as e:
        s.optimize(algorithm="interior-point")
    assert e.value.identifier == "pydesign:System:algorithm"           # Python-only
    with pytest.raises(DesignError) as e:
        s.optimize(UseParallel=True)
    assert e.value.identifier == "pydesign:System:parallel"            # Python-only
