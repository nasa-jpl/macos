"""Step D5, slice 7: `Telescope.optimize_freeform` against MATLAB's stored answers (ref/d5/d5_freeform.mat): thirteen
runs of the engine's own optimizer (CALIB) on Zernike coefficients, and the ten refused calls of REF.errors.

Each run is made ONCE (d5_cases.run_freeform: the telescope, `prep`, the stored `args`, the call, then the states of
the export) and the tests compare its parts, as the tests of slice S6 do: the state before, the result, the warning,
the deck written for the solve, the state after, the wavefront after the solve.  Numbers that come out of the solve go
through `d5_cases.solve_near` (RTOL_SOLVE, ATOL_SOLVE: both 0, the engine being MATLAB's bit for bit on this machine);
the others keep the tolerances of slices S4 and S5.  `test_zz_table_of_differences` prints the largest differences
(run with -s)."""
import numpy as np
import pytest

from d5_cases import (ALL_CASES, ATOL_PUPIL, SOLVE_DECK_KEYS_FREEFORM, args_to_kwargs, deck_equal_except,
                      deck_equal_solved, engine_elts, engine_paths, load_ref_freeform, ml_str, near, run_freeform,
                      solve_near, spec_equal_except, spec_equal_solved, strict)
from pymacos.design import session
from pymacos.design.errors import DesignError
from pymacos.design.telescope import specio

pytestmark = pytest.mark.needs_macos

REF = load_ref_freeform()
NAMES = [n for n in REF._fieldnames if n.startswith("f") and n[1:3].isdigit()]
ERRORS = list(REF.errors)


def _flat(x):
    return np.asarray(x, dtype=float).reshape(-1)


# ---- the export has the runs we think ----------------------------------------------------------------------------------
def test_the_runs_are_f01_to_f13():
    assert NAMES == ["f01_m3", "f02_two", "f03_default", "f04_seed", "f05_dir", "f06_targets", "f07_repeat",
                     "f08_afocal", "f09_cross", "f10_bias_dec", "f11_far", "f12_free", "f13_cass"]
    assert all(ml_str(getattr(REF, n).err) == "" and ml_str(getattr(REF, n).method) == "optimize_freeform"
               for n in NAMES)


# ---- 1. the state before the call --------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", NAMES)
def test_state_before(name):
    o, R = run_freeform(name), getattr(REF, name)
    b, S = o["before"], R.before
    ref_spec = specio.spec_from_matlab(S.spec)
    spec_equal_except(b["spec"], ref_spec, engine_paths(b["spec"]), name + ".before.spec")
    deck_equal_except(b["txt"], ml_str(S.txt), engine_elts(b["spec"]), name + ".before")


# ---- 2. the result -----------------------------------------------------------------------------------------------------
RES_ORDER = ["converged", "stop", "n_iter", "n_fov", "wfe_before", "wfe_after", "fields_arcmin", "modes", "elts",
             "wavelength", "chief_shift_m", "chief_turn_deg", "chief_off_normal_deg", "fnum_before", "fnum_after",
             "plate_scale_change", "image_held", "beam_wt"]


@pytest.mark.parametrize("name", NAMES)
def test_result_fields_types_and_exact_values(name):
    r, S = run_freeform(name)["res"], getattr(REF, name).res
    assert list(r) == RES_ORDER == list(S._fieldnames)
    assert type(r["converged"]) is bool and type(r["image_held"]) is bool
    assert type(r["stop"]) is str and type(r["n_iter"]) is int and type(r["n_fov"]) is int
    assert r["image_held"] is bool(S.image_held)
    if strict():                                 # the optimizer's path is MATLAB's only on MATLAB's engine
        assert r["converged"] is bool(S.converged)
        assert r["stop"] == str(S.stop), "%s: stop %s vs MATLAB's %s" % (name, r["stop"], S.stop)
        assert r["n_iter"] == int(S.n_iter), "%s: n_iter %d vs MATLAB's %d" % (name, r["n_iter"], int(S.n_iter))
    else:
        assert r["stop"] in ("converged", "floor", "cap", "stalled") and r["n_iter"] >= 0
    assert r["n_fov"] == int(S.n_fov)
    for k in ("wfe_before", "wfe_after", "fields_arcmin", "modes", "elts"):
        assert isinstance(r[k], np.ndarray) and r[k].dtype == float and r[k].ndim == 1, k
    assert np.array_equal(r["modes"], _flat(S.modes)) and np.array_equal(r["elts"], _flat(S.elts))
    for k in ("wavelength", "chief_shift_m", "chief_turn_deg", "chief_off_normal_deg", "fnum_before", "fnum_after",
              "plate_scale_change", "beam_wt"):
        assert type(r[k]) is float, k


@pytest.mark.parametrize("name", NAMES)
def test_result_numbers_not_from_the_solve(name):
    r, S = run_freeform(name)["res"], getattr(REF, name).res
    near(r["fields_arcmin"], _flat(S.fields_arcmin), name + ".res.fields_arcmin")
    near(r["wfe_before"], _flat(S.wfe_before), name + ".res.wfe_before", 1e-15 if strict() else ATOL_PUPIL)
    near(r["wavelength"], float(S.wavelength), name + ".res.wavelength")
    near(r["fnum_before"], float(S.fnum_before), name + ".res.fnum_before")
    near(r["beam_wt"], float(S.beam_wt), name + ".res.beam_wt")


@pytest.mark.parametrize("name", NAMES)
def test_result_numbers_from_the_solve(name):
    r, S = run_freeform(name)["res"], getattr(REF, name).res
    solve_near(r["wfe_after"], _flat(S.wfe_after), name + ".res.wfe_after")
    for k in ("chief_shift_m", "fnum_after", "plate_scale_change"):
        solve_near(r[k], float(getattr(S, k)), "%s.res.%s" % (name, k))


@pytest.mark.parametrize("name", NAMES)
def test_result_angles_of_the_image_moved(name):
    """The two angles of `image_moved_` (slice S6), MATLAB's acosd of a dot product: kept apart so that a last-bit
    difference of that arithmetic does not hide the other numbers.  Three runs differ from MATLAB's in the last bit
    (relative 1.4e-16 to 1.8e-16); by the lead's ruling the two angles are compared to two units in the last
    place where the engine is MATLAB's bit for bit (d5_cases.SolveNear)."""
    r, S = run_freeform(name)["res"], getattr(REF, name).res
    for k in ("chief_turn_deg", "chief_off_normal_deg"):
        solve_near(r[k], float(getattr(S, k)), "%s.res.%s" % (name, k))


# ---- 3. the warning ----------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", NAMES)
def test_last_warning(name):
    o, R = run_freeform(name), getattr(REF, name)
    want = ml_str(R.warn)
    got = [w.identifier for w in o["warns"]]
    if want == "":
        assert got == [], "%s: warnings %s where MATLAB raised none" % (name, got)
    else:
        assert got and got[-1] == want, "%s: warnings %s, MATLAB's last is %s" % (name, got, want)
        assert all(str(w) for w in o["warns"])


def test_the_one_warning_run_is_what_the_export_says():
    assert {n: ml_str(getattr(REF, n).warn) for n in NAMES if ml_str(getattr(REF, n).warn)} == {
        "f11_far": "macos:design:Telescope:plateScaleMoved"}


# ---- 4. the deck of the solve ---------------------------------------------------------------------------------------------
def _opt_engine_elts(o):
    """The elements of the solve's deck whose numbers the engine found (as test_d5s6_optimize._opt_engine_elts)."""
    sp = o["after"]["spec"]
    if sp.get("pupil") or sp.get("afocal"):
        return engine_elts(sp)
    n = len(sp["elt"])
    return {n: ATOL_PUPIL, n + 1: ATOL_PUPIL}


@pytest.mark.parametrize("name", NAMES)
def test_deck_written_for_the_solve(name):
    o, R = run_freeform(name), getattr(REF, name)
    txt = ml_str(R.opt_txt)
    assert "OptTarget" in txt and "OptZern=" in txt and "OptZern=" in o["opt_txt"]
    deck_equal_except(o["opt_txt"], txt, _opt_engine_elts(o), name + ".opt_txt")


def test_the_spec_keeps_no_optimizer_block_and_the_deck_is_kept():
    for name in NAMES:
        o = run_freeform(name)
        assert "opt" not in o["after"]["spec"]
        assert "OptTarget" not in o["after"]["txt"] and "OptZern" not in o["after"]["txt"]


# ---- 5. the state after the call ---------------------------------------------------------------------------------------
def _solve_paths(o):
    """The keys of the spec after the call that come out of the solve: the coefficients of the solved elements."""
    return [("elt", int(k) - 1, "freeform", "coef") for k in o["res"]["elts"]]


@pytest.mark.parametrize("name", NAMES)
def test_state_after(name):
    o, R = run_freeform(name), getattr(REF, name)
    a, S = o["after"], R.after
    ref_spec = specio.spec_from_matlab(S.spec)
    spec_equal_solved(a["spec"], ref_spec, engine_paths(a["spec"]), _solve_paths(o), name + ".after.spec")
    deck_equal_solved(a["txt"], ml_str(S.txt), engine_elts(a["spec"]), set(int(v) for v in o["res"]["elts"]),
                      name + ".after", SOLVE_DECK_KEYS_FREEFORM)


@pytest.mark.parametrize("name", NAMES)
def test_the_solved_freeform_is_in_the_spec(name):
    """What the solve found is written back: modes in the call's order, a float coefficient row, the call's type,
    and the lmon the call (or the stored figure) gave."""
    o = run_freeform(name)
    sp, r, kw = o["after"]["spec"], o["res"], o["kw"]
    for j, k in enumerate(r["elts"]):
        ff = sp["elt"][int(k) - 1]["freeform"]
        assert ff["modes"].tolist() == r["modes"].tolist()
        assert ff["coef"].dtype == float and ff["coef"].shape == r["modes"].shape
        assert ff["type"] == kw.get("type", "ANSI")
        assert type(ff["lmon"]) is float
    solved = [int(k) for k in r["elts"]]
    for i, e in enumerate(sp["elt"]):
        if i + 1 not in solved and e["kind"] != "Reflector":
            assert e["freeform"] is None


# ---- 6. the wavefront after the solve ----------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", NAMES)
def test_wavefront_after_the_solve(name):
    o, R = run_freeform(name), getattr(REF, name)
    w, S = o["w"], R.w
    W = np.asarray(S.W, dtype=float)
    assert w["W"].shape == W.shape and w["W"].dtype == float
    solve_near(w["W"], W, name + ".w.W")
    assert w["M"].dtype == bool and np.array_equal(w["M"], np.asarray(S.M).astype(bool)), name + ".w.M"
    assert type(w["rms"]) is float
    if strict():
        near(w["rms"], float(S.rms), name + ".w.rms", ATOL_PUPIL)  # a fit of W (slice S5), not a number of the solve
    else:                                        # on another engine the map after a solve is another solve's
        solve_near(w["rms"], float(S.rms), name + ".w.rms")


# ---- 7. the refusals -------------------------------------------------------------------------------------------------------
def _fresh():
    session.macos(256)
    t = ALL_CASES["tma_fp"]()
    t.build()
    return t


@pytest.mark.parametrize("i", range(len(ERRORS)))
def test_refusals(i):
    E = ERRORS[i]
    want = ml_str(E.id)
    assert want != ""
    kw = args_to_kwargs(E.args)
    elts = np.atleast_1d(np.asarray(E.elts, dtype=float))
    t = _fresh()
    with pytest.raises(DesignError) as ei:
        t.optimize_freeform(elts, **kw)
    assert ei.value.identifier == want, "%s %s: %s" % (elts, kw, ei.value.identifier)


def test_the_ten_refusals_are_these():
    assert [ml_str(E.id) for E in ERRORS] == [
        "macos:design:Telescope:optfree:lmon", "macos:design:Telescope:optfree:kind",
        "macos:design:Telescope:optfree:kind", "macos:design:Telescope:optfree:weights",
        "macos:design:Telescope:optfree:beamPosFov", "macos:design:Telescope:optfree:beamDir",
        "macos:design:Telescope:optfree:beamDir", "macos:design:Telescope:holdImage",
        "MATLAB:validators:mustBePositive", "MATLAB:validators:mustBeInteger"]


# ---- the engine's getter of Zernike coefficients (macos.get_elt_zrn_coef = binding m.elt_zrn_coef as a getter) -------------
def test_the_getter_returns_the_coefficients_of_the_modes_asked_in_the_order_asked():
    """tma_freeform has set_freeform(2, [5 6], [1e-8 0]): the engine's coefficient of mode 5 is 1e-8, of mode 6 is 0.
    Asking [6 5 7] gives [0, 1e-8, 0] (the order of the ask; a mode not in the deck reads 0)."""
    session.macos(256)
    t = ALL_CASES["tma_freeform"]()
    t.build()
    m = session.engine()
    got = np.array(m.elt_zrn_coef(2, np.array([6, 5, 7], dtype=np.int32)), dtype=float)
    assert got.tolist() == [0.0, 1e-8, 0.0]
    got = np.array(m.elt_zrn_coef(2, np.array([5, 6], dtype=np.int32)), dtype=float)
    assert got.tolist() == [1e-8, 0.0]


# ---- the largest differences seen (print with -s) -----------------------------------------------------------------------------
def test_zz_table_of_differences():
    from d5_cases import ATOL_SOLVE, RTOL_SOLVE
    for label in sorted(solve_near.seen):
        if ".f" in label[:1] or label[0] == "f":
            a, s = solve_near.seen[label]
            print("SOLVE %-46s abs %.3g  scale %.3g  rel %.3g" % (label, a, s, a / s if s else 0.0))
    for label in sorted(near.seen):
        if label[0] == "f" and label[1:3].isdigit():
            print("NEAR  %-46s abs %.3g  rel %.3g" % (label, near.seen[label][0], near.seen[label][1]))
    assert solve_near.seen
    assert RTOL_SOLVE >= 0 and ATOL_SOLVE >= 0
