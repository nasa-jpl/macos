"""Step D7a: `System` (import, variables, evaluate, describe) against MATLAB's record ref/d7/d7_ref.mat.

Every stored case is compared in a loop over the record.  Engine-made numbers (spec readback, merit, rays) are
compared with `same` (== where d5_cases.strict(), else within d7_cases.TOL relative); bookkeeping with `exact`.
The message text of the three `arguments` errors (MATLAB:validators:mustBeInteger, mustBePositive, mustBeMember)
is NOT compared with MATLAB's (the port's texts are its own); their identifiers are.  The text of
`macos:load_rx:notFound` and the `rx_path` line of `describe` name a file: the record keeps the base name only, so
they are compared by identifier and base name."""
import os
import warnings

import numpy as np
import pytest

from d7_cases import (CASS, DECKS, E5, exact, e5_vars7, ints, L, load_ref, same, spec_equal, txt, var_equal,
                      vary_call, f64)
from pymacos.design.errors import DesignError, DesignWarning
from pymacos.design.system import System

pytestmark = pytest.mark.needs_macos
REF = load_ref()
ARGS_IDS = ("MATLAB:validators:mustBeInteger", "MATLAB:validators:mustBePositive",
            "MATLAB:validators:mustBeMember")


@pytest.fixture(scope="module")
def cass():
    return System.from_rx(CASS, model_size=128)


@pytest.fixture(scope="module")
def e5():
    return System.from_rx(E5, model_size=128)


def ident(f):
    """The identifier and message of the DesignError that f() raises."""
    with pytest.raises(DesignError) as ei:
        f()
    return ei.value.identifier, str(ei.value)


def strip_deck(text):
    """What export_d7.m's strip_paths_ did to a printed text: the record's deck folder is not in it."""
    return text.replace(DECKS + os.sep, "")


# ---- from_rx -----------------------------------------------------------------------------------------------
def test_cass_spec(cass):
    spec_equal(cass.spec, REF.cass.spec)
    assert cass.n_elt() == ints(REF.cass.n_elt)


def test_e5_spec(e5):
    spec_equal(e5.spec, REF.e5.spec)


def test_tel_spec_both_ways():
    # REF.tel.a (init False after a build) and .b (a new init) hold the same spec but for rx_path (a temp file in a)
    import d7_cases
    from pymacos.design import session
    b = System.from_rx(d7_cases.TEL, model_size=ints(REF.tel.model_size))
    spec_equal(b.spec, REF.tel.b.spec)
    a = System.from_rx(d7_cases.TEL, model_size=ints(REF.tel.model_size), init=False)
    ra = REF.tel.a.spec
    ra.rx_path = REF.tel.b.spec.rx_path                       # the stored a is made from a temp name
    spec_equal(a.spec, ra)
    assert session.size() == ints(REF.tel.model_size)


# ---- vary, design_vars, clear_vars ----------------------------------------------------------------------------
def test_vary_all_stored_calls(cass):
    cases = L(REF.cass.vary)
    assert len(cases) == 15
    for i, c in enumerate(cases):
        cass.clear_vars()
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            vary_call(cass, c.args)
        ids = [x.message.identifier for x in w if isinstance(x.message, DesignWarning)]
        assert (ids[-1] if ids else "") == txt(c.warn), "vary call %d" % (i + 1)
        got = cass.design_vars()
        want = L(c.vars)
        assert len(got) == len(want), "vary call %d" % (i + 1)
        for j, (g, r) in enumerate(zip(got, want)):
            var_equal(g, r, "vary call %d record %d" % (i + 1, j + 1))


def test_clear_vars_and_accumulation(cass):
    cass.clear_vars()
    assert cass.design_vars() == [] and bool(REF.cass.cleared_is_empty)
    cass.vary(2, "despace", bounds=[-1, 1], unit="mm")
    cass.vary(3, "tilt", unit="urad")
    cass.vary(2, "zern", mode=5, role="compensator")
    want = L(REF.cass.accum.vars)
    got = cass.design_vars()
    assert len(got) == len(want) == 4
    for j, (g, r) in enumerate(zip(got, want)):
        var_equal(g, r, "accum %d" % (j + 1))
    assert strip_deck(_printed(cass)) == str(REF.cass.accum.describe)


def _printed(s):
    import contextlib
    import io
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        s.describe()
    return buf.getvalue()


# ---- describe ---------------------------------------------------------------------------------------------------
def test_describe_cass(cass):
    cass.clear_vars()
    got = _printed(cass)
    want = str(REF.cass.describe)
    assert strip_deck(got) == want
    # the rx_path line: by base name only (the record's text has no folder)
    line = [x for x in got.split("\n") if x.startswith("  rx_path    : ")][0]
    assert os.path.basename(line.split(": ", 1)[1]) == "Rx_Cass_FarField.in"


def test_describe_e5(e5):
    e5.clear_vars()
    assert strip_deck(_printed(e5)) == str(REF.e5.describe)


# ---- errors of the cass block ---------------------------------------------------------------------------------------
def _cass_error_calls(s):
    return {
        "vary(2, zern)": lambda: s.vary(2, "zern"),
        "vary(7, Tz)": lambda: s.vary(7, "Tz"),
        "vary(2, wobble)": lambda: s.vary(2, "wobble"),
        "vary(2, Tz, bounds [2 -2])": lambda: s.vary(2, "Tz", bounds=[2, -2]),
        "vary(2, Tz, bounds [1 1])": lambda: s.vary(2, "Tz", bounds=[1, 1]),
        "vary(2.5, Tz)": lambda: s.vary(2.5, "Tz"),
        "vary(0, Tz)": lambda: s.vary(0, "Tz"),
        "vary(2, Tz, role spare)": lambda: s.vary(2, "Tz", role="spare"),
        "evaluate(0) with no variables": lambda: s.evaluate(0),
        "optimize() with no variables": lambda: s.optimize(),
        "sensitivities(dofs {Rq})": lambda: s.sensitivities(families=["rigid"], dofs=["Rq"]),
        "from_rx(no_such_file.in)": lambda: System.from_rx(os.path.join(DECKS, "no_such_file.in"), model_size=128),
    }


def test_cass_errors_all_stored(cass):
    cass.clear_vars()
    calls = _cass_error_calls(cass)
    stored = L(REF.cass.errors)
    assert len(stored) == len(calls) == 12
    for e in stored:
        call = txt(e.call)
        i, m = ident(calls[call])
        assert i == txt(e.id), call
        if i in ARGS_IDS:
            continue                                         # the text of an `arguments` error is not compared
        if i == "macos:load_rx:notFound":
            assert m.startswith("Rx file not found: ") and os.path.basename(m) == "no_such_file.in", m
            # the record's text: the exporter strips the output folder from the message when MATLAB prints it
            # as the exporter spells it ("Rx file not found: NAME"), else it keeps the base name only
            assert txt(e.msg) in ("no_such_file.in", "Rx file not found: no_such_file.in")
            continue
        assert m == txt(e.msg), call
    assert cass.design_vars() == [] and bool(REF.cass.vars_after_errors_empty)


# ---- evaluate ---------------------------------------------------------------------------------------------------
def test_e5_ev1_all_points(e5):
    e5.clear_vars()
    e5.vary(2, "despace", bounds=[-1, 1], unit="mm")
    xs, outs = L(REF.e5.ev1.x), L(REF.e5.ev1.out)
    assert len(xs) == len(outs) == 6
    for x, o in zip(xs, outs):
        r = e5.evaluate(x)
        same(r["merit"], o.merit, "merit at %r" % x)
        assert r["nRays"] == ints(o.nRays) and isinstance(r["nRays"], int)
        assert r["x"].shape == (1,)
        exact(r["x"], np.atleast_1d(f64(o.x)), "x echo")


def test_e5_ev2_seven_variables(e5):
    e5_vars7(e5)
    got = e5.design_vars()
    want = L(REF.e5.ev2.vars)
    assert len(got) == len(want) == 7
    for j, (g, r) in enumerate(zip(got, want)):
        var_equal(g, r, "ev2 var %d" % (j + 1))
    xs, outs = L(REF.e5.ev2.x), L(REF.e5.ev2.out)
    assert len(xs) == len(outs) == 6
    for x, o in zip(xs, outs):
        r = e5.evaluate(x)
        same(r["merit"], o.merit, "merit at %r" % (x,))
        assert r["nRays"] == ints(o.nRays)
        exact(r["x"], f64(o.x), "x echo")
        assert r["x"].shape == (7,)


def test_units_all_stored(e5):
    units = L(REF.units)
    assert len(units) == 15
    for u in units:
        e5.clear_vars()
        e5.vary(2, txt(u.dof), unit=txt(u.unit))
        if txt(u.err):
            i, _m = ident(lambda: e5.evaluate(f64(u.x)))
            assert i == txt(u.err), (txt(u.dof), txt(u.unit))
        else:
            r = e5.evaluate(f64(u.x))
            same(r["merit"], u.out.merit, "%s in %r" % (txt(u.dof), txt(u.unit)))
            assert r["nRays"] == ints(u.out.nRays)
    # the library of 2026-12-27: a unit '' is the bare SI unit (fix list A47), so the two empty-unit entries (1 and 8)
    # hold results, equal to those of 'rad' (2) and 'm' (9); before the fix they were refusals
    assert [txt(units[i].err) for i in (0, 7)] == ["", ""]
    assert txt(units[0].unit) == txt(units[7].unit) == ""
    for k, j in ((0, 1), (7, 8)):
        assert float(units[k].out.merit) == float(units[j].out.merit)
        assert int(units[k].out.nRays) == int(units[j].out.nRays)


def test_default_unit_is_the_bare_si_unit(e5):
    """(fixed behaviour; before the fix `evaluate` refused a variable declared with no unit.)"""
    e5.clear_vars()
    e5.vary(2, "Tz")
    assert e5.design_vars()[0]["unit"] == ""
    assert txt(REF.e5.default_unit.err.id) == "" and txt(REF.e5.default_unit.err.msg) == ""
    r = e5.evaluate(1e-4)
    u = L(REF.units)[7]                                      # Tz with no unit, evaluated in the record
    same(r["merit"], u.out.merit, "merit of Tz with no unit")
    assert r["nRays"] == ints(u.out.nRays)
    e5.clear_vars()
    e5.vary(2, "Tz", unit="m")
    assert e5.evaluate(1e-4)["merit"] == r["merit"]          # the same as metres


def test_e5_errors_all_stored(e5):
    stored = L(REF.e5.errors)
    assert len(stored) == 5
    seq = []
    e5.clear_vars()
    e5.vary(2, "despace", bounds=[-1, 1], unit="mm")
    seq.append(lambda: e5.evaluate([0, 0]))

    def zern():
        e5.vary(2, "zern", mode=5)
        return e5.evaluate([0, 0])
    seq.append(zern)

    def nan_bounds():
        e5.clear_vars()
        e5.vary(2, "Tz", unit="mm")
        return e5.optimize()
    seq.append(nan_bounds)

    def furlong():
        e5.clear_vars()
        e5.vary(2, "Tz", unit="furlong")
        return e5.evaluate(1)
    seq.append(furlong)

    def rot_mm():
        e5.clear_vars()
        e5.vary(2, "Rx", unit="mm")
        return e5.evaluate(1)
    seq.append(rot_mm)
    for e, f in zip(stored, seq):
        i, m = ident(f)
        assert i == txt(e.id), txt(e.call)
        assert m == txt(e.msg), txt(e.call)

