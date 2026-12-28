"""Step D6, part H2: `recipes.tma_conic_recipe` against MATLAB's stored answers (REF.recipe.centered and
REF.recipe.section: two runs made in this order on one engine, about fifteen seconds in MATLAB), and hand tests of
its arguments.

The returned telescope's spec and deck, the result struct and the wavefront are compared as slice S6 compares what
`optimize` leaves: numbers that come out of a solve go through `d5_cases.solve_near` (equal where the engine is
MATLAB's bit for bit, a sanity bound elsewhere)."""
import warnings

import numpy as np
import pytest

from align_bounds import ATOL_RECIPE_POLE_M, RTOL_RECIPE_STATE
from d5_cases import (ATOL_PUPIL, deck_walk, spec_walk, deck_equal_solved, near, snap_txt, solve_near, spec_equal_solved, strict)
from d6_cases_h2 import call_out, err_id, load_ref_helpers, printed, raised_id, run_printing
from pymacos.design import session
from pymacos.design.errors import DesignError, DesignWarning
from pymacos.design.fields import field_ring
from pymacos.design.recipes import tma_conic_recipe
from pymacos.design.telescope import specio

pytestmark = pytest.mark.needs_macos

REF = load_ref_helpers()
RUNS = ["centered", "section"]
_CACHE = {}


def _kwargs(call):
    a = list(call.args)
    out = {}
    for i in range(0, len(a), 2):
        v = a[i + 1]
        out[str(a[i])] = v if isinstance(v, str) else (np.asarray(v, dtype=float) if np.ndim(v) else float(v))
    out["section"] = bool(out.get("section", 0))
    return out


def _run(name):
    if "centered" not in _CACHE:
        session.macos(256)
        for nm in RUNS:                                   # the order of the export, on one engine
            kw = _kwargs(getattr(REF.recipe, nm))
            if "section" in kw and not kw["section"]:
                del kw["section"]
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                (t, res), text = run_printing(tma_conic_recipe, **kw)
            o = {"t": t, "res": res, "text": text, "warns": [x for x in caught if isinstance(x.message, DesignWarning)]}
            o["state"] = snap_txt(t)
            o["w"] = t.wavefront()
            _CACHE[nm] = o
    return _CACHE[name]


@pytest.mark.parametrize("name", RUNS)
def test_no_error_and_nothing_printed(name):
    c, o = getattr(REF.recipe, name), _run(name)
    assert err_id(c) == "" and printed(c) == ""
    assert o["text"] == ""
    assert o["warns"] == [], [str(w.message) for w in o["warns"]]


@pytest.mark.parametrize("name", RUNS)
def test_result(name):
    c, o = getattr(REF.recipe, name), _run(name)
    S, r = call_out(c, 1), o["res"]
    assert list(r) == list(S._fieldnames) == ["wfe_axial", "wfe_worst", "wfe_fields", "decenter", "conics"]
    assert type(r["wfe_axial"]) is float and type(r["wfe_worst"]) is float and type(r["decenter"]) is float
    assert r["wfe_fields"].ndim == 1 and r["conics"].shape == (3,)
    for k in ("wfe_axial", "wfe_worst", "wfe_fields", "decenter", "conics"):
        solve_near(r[k], np.asarray(getattr(S, k), dtype=float).reshape(np.shape(r[k])), "%s.res.%s" % (name, k))
    if name == "centered":
        assert r["decenter"] == 0.0 == float(S.decenter)
    else:
        assert r["decenter"] > 0.0                         # the section's decenter is a +y shift


def _solve_paths(sp):
    out = []
    for k in range(len(sp["elt"])):
        for key in ("Kc", "Kr", "psi", "Vpt"):
            out.append(("elt", k, key))
    for i in range(len(sp.get("mirrors", []))):
        out.append(("mirrors", i, "conic"))
        out.append(("mirrors", i, "R"))
    if "K" in sp["derived"]:
        out.append(("derived", "K"))
    return out


@pytest.mark.parametrize("name", RUNS)
def test_returned_telescope_state(name):
    c, o = getattr(REF.recipe, name), _run(name)
    S = c.state
    sp = o["state"]["spec"]
    ref_spec = specio.spec_from_matlab(S.spec)
    if strict():
        # every number of the spec and every line of the deck equal to the last bit
        spec_equal_solved(sp, ref_spec, [], [], name + ".state.spec")
        a, b = o["state"]["txt"].split("\n"), str(S.txt).split("\n")
        assert a == b, [(i, x, y) for i, (x, y) in enumerate(zip(a, b)) if x != y][:3]
    else:
        # another machine: the state after a recipe is a SOLVED design (cause 5 of align_bounds.py): the structure
        # exactly, and every number of the spec and the deck within RTOL_RECIPE_STATE of its array's largest |MATLAB
        # value| or ATOL_RECIPE_POLE_M absolute
        rule = (float(RTOL_RECIPE_STATE), float(ATOL_RECIPE_POLE_M))
        spec_walk(sp, ref_spec, name + ".state.spec", rule=rule)
        deck_walk(o["state"]["txt"], str(S.txt), name + ".state", rule=rule)


@pytest.mark.parametrize("name", RUNS)
def test_returned_telescope_wavefront(name):
    c, o = getattr(REF.recipe, name), _run(name)
    S = c.w
    assert np.size(S.err) == 0
    W, M, rms = o["w"]
    solve_near(W, np.asarray(S.W, dtype=float), name + ".w.W")
    assert np.array_equal(M, np.asarray(S.M).astype(bool)), name + ".w.M"
    if strict():
        near(rms, float(S.rms), name + ".w.rms", ATOL_PUPIL)
    else:
        solve_near(rms, float(S.rms), name + ".w.rms")


def test_the_two_runs_are_what_the_export_says():
    """The stored calls: centered with model 128 and 40 iterations, section with a ring of 0.5 arcmin (10 fields); the
    port's runs were made with those arguments (`_run` reads them from the record) and give one balanced number a
    field."""
    a, b = _kwargs(REF.recipe.centered), _kwargs(REF.recipe.section)
    assert a == {"model": 128.0, "max_iters": 40.0, "section": False}
    assert b["section"] is True and b["fields"].shape == (10, 2) and b["model"] == 128.0
    c, sct = _run("centered"), _run("section")
    for nm, o in (("centered", c), ("section", sct)):            # one balanced number a field of the balance, as MATLAB's
        assert o["res"]["wfe_fields"].shape == (np.size(call_out(getattr(REF.recipe, nm), 1).wfe_fields),)
    assert sct["res"]["wfe_fields"].size >= b["fields"].shape[0]
    assert c["res"]["wfe_fields"].size >= field_ring(1.0, units="arcmin").shape[0]           # the default ring
    assert c["t"].spec["model_size"] == 128 and sct["t"].spec["model_size"] == 128


def test_the_section_is_not_the_centered_design():
    """The recipe's two families differ: a decenter, other conics, and a larger worst-field error than the axial
    one; and the telescope returned is built and solved (its spec holds the solved conics)."""
    c, s = _run("centered"), _run("section")
    assert not np.array_equal(c["res"]["conics"], s["res"]["conics"])
    assert s["res"]["decenter"] != c["res"]["decenter"]
    for o in (c, s):
        assert [e["Kc"] for e in o["t"].spec["elt"][:3]] == list(o["res"]["conics"])
        assert o["res"]["wfe_worst"] == float(np.max(o["res"]["wfe_fields"]))


# ---- hand tests of the arguments ----------------------------------------------------------------------------------------
def test_argument_checks():
    assert raised_id(tma_conic_recipe, D=[1.0, 2.0]) == "MATLAB:validation:IncompatibleSize"
    assert raised_id(tma_conic_recipe, R=[1.0, 2.0]) == "MATLAB:validation:IncompatibleSize"
    assert raised_id(tma_conic_recipe, spacings=[1.0, 2.0, 3.0]) == "MATLAB:validation:IncompatibleSize"
    assert raised_id(tma_conic_recipe, fields=[[1e-4, 2e-4, 3e-4]]) == "MATLAB:validation:IncompatibleSize"
    assert raised_id(tma_conic_recipe, section=[True, False]) == "MATLAB:validation:IncompatibleSize"
    with pytest.raises(TypeError):
        tma_conic_recipe(bogus=1)
    with pytest.raises(TypeError):
        tma_conic_recipe(lam=1e-6, **{"lambda": 1e-6})


class _Stop(Exception):
    pass


def test_lambda_has_three_spellings_and_two_at_once_are_refused(monkeypatch):
    """H8: the wavelength is `lambda_` (as `wfe_field_diag`'s), or `lam` (the templates', until they change), or
    `**{'lambda': ...}`; every one reaches the Telescope as `wavelength_m`; two at once are a TypeError; none is 1e-6."""
    import pymacos.design.recipes as rc
    seen = []

    class Fake:
        def __init__(self, **kw):
            seen.append(kw["wavelength_m"])
            raise _Stop

    monkeypatch.setattr(rc, "Telescope", Fake)
    for kw in ({"lambda_": 2.5e-6}, {"lam": 2.5e-6}, {"lambda": 2.5e-6}, {}):
        with pytest.raises(_Stop):
            tma_conic_recipe(**kw)
    assert seen == [2.5e-6, 2.5e-6, 2.5e-6, 1e-6]
    for kw in ({"lambda_": 1e-6, "lam": 2e-6}, {"lambda_": 1e-6, "lambda": 2e-6}, {"lam": 1e-6, "lambda": 2e-6}):
        with pytest.raises(TypeError, match="lambda given twice"):
            tma_conic_recipe(**kw)
    assert seen == [2.5e-6, 2.5e-6, 2.5e-6, 1e-6]                  # none reached the builder
