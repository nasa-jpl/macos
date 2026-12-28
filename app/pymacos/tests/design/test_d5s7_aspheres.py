"""Step D5, slice 7: `Telescope.optimize_aspheres` against MATLAB's stored answers (ref/d5/d5_freeform.mat): five runs
of a simplex search (MATLAB's fminsearch, here pymacos.design.neldermead.fminsearch) on even asphere terms, whose merit comes
from the engine.  `n_decks` (the decks MATLAB's run wrote into the temporary folder) is not a known answer: other
programs wrote decks there too; it is not tested.  Numbers that the search finds go through `solve_near` (0); a
wavefront rms is a fit, not a number of the solve, and goes through `near(..., ATOL_PUPIL)` (in metres)."""
import numpy as np
import pytest

from d5_cases import (ATOL_PUPIL, deck_equal_except, deck_equal_solved, engine_elts, engine_paths, load_ref_freeform,
                      ml_str, near, run_freeform, solve_near, spec_equal_except, spec_equal_solved, strict)
from pymacos.design.telescope import specio

pytestmark = pytest.mark.needs_macos

REF = load_ref_freeform()
NAMES = [n for n in REF._fieldnames if n.startswith("a") and n[1:3].isdigit()]


def _flat(x):
    return np.asarray(x, dtype=float).reshape(-1)


def test_the_runs_are_a01_to_a05():
    assert NAMES == ["a01_m1", "a02_two", "a03_cass", "a04_default", "a05_own_pupil"]
    assert all(ml_str(getattr(REF, n).err) == "" and ml_str(getattr(REF, n).method) == "optimize_aspheres"
               for n in NAMES)


@pytest.mark.parametrize("name", NAMES)
def test_state_before(name):
    o, R = run_freeform(name), getattr(REF, name)
    b, S = o["before"], R.before
    spec_equal_except(b["spec"], specio.spec_from_matlab(S.spec), engine_paths(b["spec"]), name + ".before.spec")
    deck_equal_except(b["txt"], ml_str(S.txt), engine_elts(b["spec"]), name + ".before")


@pytest.mark.parametrize("name", NAMES)
def test_result(name):
    o, R = run_freeform(name), getattr(REF, name)
    r, S = o["res"], R.res
    assert list(r) == ["wfe_before", "wfe_after", "elts", "nterms"] == list(S._fieldnames)
    assert type(r["wfe_before"]) is float and type(r["wfe_after"]) is float and type(r["nterms"]) is float
    assert isinstance(r["elts"], np.ndarray) and r["elts"].dtype == float and r["elts"].ndim == 1
    assert np.array_equal(r["elts"], _flat(S.elts)) and r["nterms"] == float(S.nterms)
    lam = o["t"].spec["wavelength"]
    # the merit is a fit's rms / lambda: in metres (x lambda), at the tolerance of the wavefront fit
    near(r["wfe_before"] * lam, float(S.wfe_before) * lam, name + ".res.wfe_before", ATOL_PUPIL)
    near(r["wfe_after"] * lam, float(S.wfe_after) * lam, name + ".res.wfe_after", ATOL_PUPIL)
    assert r["wfe_after"] <= r["wfe_before"]


@pytest.mark.parametrize("name", NAMES)
def test_the_search_followed_matlabs_path(name):
    """The terms the search found equal MATLAB's (the search follows the merit, which the engine makes, step by
    step): a difference here means the path left MATLAB's."""
    o, R = run_freeform(name), getattr(REF, name)
    sp = o["after"]["spec"]
    ref = specio.spec_from_matlab(R.after.spec)
    for k in o["res"]["elts"]:
        solve_near(sp["elt"][int(k) - 1]["asph"], ref["elt"][int(k) - 1]["asph"], "%s.asph[%d]" % (name, int(k)))
    if strict():
        near(o["res"]["wfe_after"], float(R.res.wfe_after), name + ".res.wfe_after (waves)", 1e-15)
    else:                                        # another engine: another path of the search (a sanity bound)
        assert abs(o["res"]["wfe_after"] - float(R.res.wfe_after)) <= 0.3 * abs(float(R.res.wfe_after)) + 1e-6


@pytest.mark.parametrize("name", NAMES)
def test_warning(name):
    o, R = run_freeform(name), getattr(REF, name)
    assert ml_str(R.warn) == "" and o["warns"] == []


@pytest.mark.parametrize("name", NAMES)
def test_state_after(name):
    o, R = run_freeform(name), getattr(REF, name)
    a, S = o["after"], R.after
    ref = specio.spec_from_matlab(S.spec)
    solve_paths = [("elt", int(k) - 1, "asph") for k in o["res"]["elts"]]
    spec_equal_solved(a["spec"], ref, engine_paths(a["spec"]), solve_paths, name + ".after.spec")
    deck_equal_solved(a["txt"], ml_str(S.txt), engine_elts(a["spec"]), set(int(v) for v in o["res"]["elts"]),
                      name + ".after")


@pytest.mark.parametrize("name", NAMES)
def test_no_optimizer_block_and_pupil_as_it_came(name):
    """The optimum is left set and LOADED, and a pupil added for the search goes (the design comes back as it came)."""
    o, R = run_freeform(name), getattr(REF, name)
    sp = o["after"]["spec"]
    assert "opt" not in sp
    assert ("pupil" in sp) == ("pupil" in specio.spec_from_matlab(R.after.spec))
    assert len(sp["elt"]) == len(specio.spec_from_matlab(R.after.spec)["elt"])


@pytest.mark.parametrize("name", NAMES)
def test_wavefront_after_the_search(name):
    o, R = run_freeform(name), getattr(REF, name)
    w, S = o["w"], R.w
    W = np.asarray(S.W, dtype=float)
    assert w["W"].shape == W.shape and w["W"].dtype == float
    solve_near(w["W"], W, name + ".w.W")
    assert w["M"].dtype == bool and np.array_equal(w["M"], np.asarray(S.M).astype(bool)), name + ".w.M"
    assert type(w["rms"]) is float
    near(w["rms"], float(S.rms), name + ".w.rms", ATOL_PUPIL)


def test_the_three_runs_that_end_where_they_began_and_the_two_that_improve():
    """What the export says: a03, a04 and a05 end where they began (to the digits printed)."""
    for n in ("a03_cass", "a05_own_pupil"):
        r = run_freeform(n)["res"]
        assert r["wfe_after"] == r["wfe_before"], n
    r = run_freeform("a04_default")["res"]
    assert abs(r["wfe_after"] - r["wfe_before"]) < 1e-5 * r["wfe_before"]
    for n in ("a01_m1", "a02_two"):
        r = run_freeform(n)["res"]
        assert r["wfe_after"] < 0.25 * r["wfe_before"], n


def test_zz_table_of_differences():
    for label in sorted(solve_near.seen):
        if label[0] == "a" and label[1:3].isdigit():
            a, s = solve_near.seen[label]
            print("SOLVE %-46s abs %.3g  scale %.3g  rel %.3g" % (label, a, s, a / s if s else 0.0))
    for label in sorted(near.seen):
        if label[0] == "a" and label[1:3].isdigit():
            print("NEAR  %-46s abs %.3g  rel %.3g" % (label, near.seen[label][0], near.seen[label][1]))
    assert solve_near.seen
