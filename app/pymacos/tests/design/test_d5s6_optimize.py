"""Step D5, slice 6: `Telescope.optimize` against MATLAB's stored answers (ref/d5/d5_optimize.mat): twenty runs of
the engine's own optimizer (CALIB) and the sixteen refused calls of REF.errors.

Each run is made ONCE (d5_cases.run_optimize: the telescope, `prep`, the stored `args`, the call, then the states of
the export) and the tests compare its parts: the state before, the result, the warning, the deck written for the
solve, the state after, the wavefront and the image points after the solve.  Numbers that come out of the solve go
through `d5_cases.solve_near` (RTOL_SOLVE, ATOL_SOLVE: both 0 until the lead sets them from the table printed by
`test_zz_table_of_differences`, run with -s); the others keep the tolerances of slices S4 and S5."""
import numpy as np
import pytest

from d5_cases import (ALL_CASES, ATOL_PUPIL, args_to_kwargs, deck_equal_except, deck_equal_solved, engine_elts,
                      engine_paths, load_ref_optimize, near, run_optimize, snap, solve_near, spec_equal_except,
                      spec_equal_solved, strict)
from pymacos.design import session
from pymacos.design.errors import DesignError
from pymacos.design.telescope import specio

pytestmark = pytest.mark.needs_macos

REF = load_ref_optimize()
NAMES = [n for n in REF._fieldnames if n != "errors"]
ERRORS = list(REF.errors)


def _flat(x):
    return np.asarray(x, dtype=float).reshape(-1)


def _str(x):
    return "" if np.size(x) == 0 else str(x)


# ---- 1. the state before the call ------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", NAMES)
def test_state_before(name):
    o, R = run_optimize(name), getattr(REF, name)
    assert _str(R.err) == ""
    b = o["before"]
    S = R.before
    ref_spec = specio.spec_from_matlab(S.spec)
    spec_equal_except(b["spec"], ref_spec, engine_paths(b["spec"]), name + ".before.spec")
    deck_equal_except(b["txt"], _str(S.txt), engine_elts(b["spec"]), name + ".before")
    if _str(R.prep) != "":                                # where prep is '' no deck of this telescope is loaded
        f, g = b["fov"], S.fov
        near(f["zSrc"], float(g.zSrc), name + ".before.fov.zSrc", ATOL_PUPIL)
        near(f["src_pos"], _flat(g.src_pos), name + ".before.fov.src_pos", ATOL_PUPIL)
        near(f["src_dir"], _flat(g.src_dir), name + ".before.fov.src_dir", ATOL_PUPIL)
        assert f["src_finite"] == bool(g.src_finite)


# ---- 2. the result -----------------------------------------------------------------------------------------------------
RES_ORDER = ["converged", "stop", "n_iter", "n_fov", "fields_xy_arcmin", "fields_arcmin", "wfe_before", "wfe_after",
             "conics", "var_elts", "wavelength", "chief_shift_m", "chief_turn_deg", "chief_off_normal_deg",
             "fnum_before", "fnum_after", "plate_scale_change", "image_held", "beam_wt"]


@pytest.mark.parametrize("name", NAMES)
def test_result_fields_types_and_exact_values(name):
    r, S = run_optimize(name)["res"], getattr(REF, name).res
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
    for k in ("fields_xy_arcmin", "fields_arcmin", "wfe_before", "wfe_after", "conics", "var_elts"):
        assert isinstance(r[k], np.ndarray) and r[k].dtype == float, k
    assert r["fields_xy_arcmin"].ndim == 2 and r["fields_xy_arcmin"].shape[1] == 2
    for k in ("fields_arcmin", "wfe_before", "wfe_after", "conics", "var_elts"):
        assert r[k].ndim == 1, k
    assert np.array_equal(r["var_elts"], _flat(S.var_elts))
    for k in ("wavelength", "chief_shift_m", "chief_turn_deg", "chief_off_normal_deg", "fnum_before", "fnum_after",
              "plate_scale_change", "beam_wt"):
        assert type(r[k]) is float, k


@pytest.mark.parametrize("name", NAMES)
def test_result_numbers_not_from_the_solve(name):
    r, S = run_optimize(name)["res"], getattr(REF, name).res
    near(r["fields_xy_arcmin"], _flat(S.fields_xy_arcmin).reshape(-1, 2), name + ".res.fields_xy_arcmin")
    near(r["fields_arcmin"], _flat(S.fields_arcmin), name + ".res.fields_arcmin")
    near(r["wfe_before"], _flat(S.wfe_before), name + ".res.wfe_before", 1e-15 if strict() else ATOL_PUPIL)
    near(r["wavelength"], float(S.wavelength), name + ".res.wavelength")
    near(r["fnum_before"], float(S.fnum_before), name + ".res.fnum_before")
    near(r["beam_wt"], float(S.beam_wt), name + ".res.beam_wt")


@pytest.mark.parametrize("name", NAMES)
def test_result_numbers_from_the_solve(name):
    r, S = run_optimize(name)["res"], getattr(REF, name).res
    for k in ("wfe_after", "conics"):
        solve_near(r[k], _flat(getattr(S, k)), "%s.res.%s" % (name, k))
    for k in ("chief_shift_m", "chief_turn_deg", "chief_off_normal_deg", "fnum_after", "plate_scale_change"):
        solve_near(r[k], float(getattr(S, k)), "%s.res.%s" % (name, k))


# ---- 3. the warning ------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", NAMES)
def test_last_warning(name):
    o, R = run_optimize(name), getattr(REF, name)
    want = _str(R.warn)
    got = [w.identifier for w in o["warns"]]
    if want == "":
        assert got == [], "%s: warnings %s where MATLAB raised none" % (name, got)
    else:
        assert got and got[-1] == want, "%s: warnings %s, MATLAB's last is %s" % (name, got, want)
        assert all(str(w) for w in o["warns"])


def test_the_three_warning_runs_are_what_the_export_says():
    assert {n: _str(getattr(REF, n).warn) for n in NAMES if _str(getattr(REF, n).warn)} == {
        "o11_beam_dir": "macos:design:Telescope:imageMoved", "o16_hole": "macos:design:Telescope:imageNotHeld",
        "o19_scale": "macos:design:Telescope:focalRatioMoved"}


# ---- 4. the deck of the solve --------------------------------------------------------------------------------------------
def _opt_engine_elts(o):
    """The elements of the solve's deck whose numbers the engine found (the exit-pupil pair, the design's own or the
    one optimize added: the two elements before the FocalPlane of the design as it came back)."""
    sp = o["after"]["spec"]
    if sp.get("pupil"):
        return engine_elts(sp)
    if sp.get("afocal"):
        return engine_elts(sp)
    n = len(sp["elt"])
    return {n: ATOL_PUPIL, n + 1: ATOL_PUPIL}


@pytest.mark.parametrize("name", NAMES)
def test_deck_written_for_the_solve(name):
    o, R = run_optimize(name), getattr(REF, name)
    txt = _str(R.opt_txt)
    assert "OptTarget" in txt and "OptTarget" in o["opt_txt"]
    deck_equal_except(o["opt_txt"], txt, _opt_engine_elts(o), name + ".opt_txt")


def test_the_spec_keeps_no_optimizer_block_and_the_deck_is_kept():
    for name in NAMES:
        o = run_optimize(name)
        assert "opt" not in o["after"]["spec"]
        assert "OptTarget" not in o["after"]["txt"]


# ---- 5. the state after the call ---------------------------------------------------------------------------------------
def _solve_paths(o, name):
    """The keys of the spec after the call that come out of the solve."""
    sp, r = o["after"]["spec"], o["res"]
    out = []
    ve = [int(v) for v in r["var_elts"]]
    asph = _flat(o["kw"].get("asph_elts", []))
    nopt = 0
    for k in ve:
        e = sp["elt"][k - 1]
        for key in ("Kc", "Kr", "psi", "Vpt"):
            out.append(("elt", k - 1, key))
        if k in asph:
            out.append(("elt", k - 1, "asph"))
        if e["kind"] == "Reflector":
            nopt += 1
            for i, mi in enumerate(sp.get("mirrors", [])):
                if mi["name"] == e["name"]:
                    out.append(("mirrors", i, "conic"))
                    out.append(("mirrors", i, "R"))
                    break
    if "K" in sp["derived"]:
        out.append(("derived", "K"))
    return out


@pytest.mark.parametrize("name", NAMES)
def test_state_after(name):
    o, R = run_optimize(name), getattr(REF, name)
    a, S = o["after"], R.after
    ref_spec = specio.spec_from_matlab(S.spec)
    spec_equal_solved(a["spec"], ref_spec, engine_paths(a["spec"]), _solve_paths(o, name), name + ".after.spec")
    deck_equal_solved(a["txt"], _str(S.txt), engine_elts(a["spec"]), set(int(v) for v in o["res"]["var_elts"]),
                      name + ".after")
    f, g = a["fov"], S.fov
    near(f["zSrc"], float(g.zSrc), name + ".after.fov.zSrc", ATOL_PUPIL)
    near(f["src_pos"], _flat(g.src_pos), name + ".after.fov.src_pos", ATOL_PUPIL)
    near(f["src_dir"], _flat(g.src_dir), name + ".after.fov.src_dir", ATOL_PUPIL)
    assert f["src_finite"] == bool(g.src_finite)


def _starting_conic(before_spec, sp, k):
    """The conic element `k` (1-based) had before the solve: the deck's own `Kc` where the spec before the call has
    its element list, else the `conic` of the mirror of that name; None where it is not a number yet (an N-mirror
    layout that is not resolved: the build derives it)."""
    if len(before_spec["elt"]) >= k:
        v = before_spec["elt"][k - 1]["Kc"]
    else:
        v = [mi["conic"] for mi in before_spec.get("mirrors", []) if mi["name"] == sp["elt"][k - 1]["name"]]
        v = v[0] if v else float("nan")
    return None if np.isnan(float(v)) else float(v)


@pytest.mark.parametrize("name", NAMES)
def test_the_solved_values_are_in_the_spec(name):
    """The solve's numbers reach the spec: Kc and Kr of the varied elements equal the result's conics (and are not
    the starting ones), and `derived.K` and the mirror list carry them (N-mirror)."""
    o = run_optimize(name)
    sp, r = o["after"]["spec"], o["res"]
    ve = [int(v) for v in r["var_elts"] if sp["elt"][int(v) - 1]["kind"] == "Reflector"]
    assert [sp["elt"][k - 1]["Kc"] for k in ve] == list(r["conics"])
    # "not the starting ones": where MATLAB's solved conic differs from its starting one, so does the Python's
    for k in ve:
        was_ml = _starting_conic(specio.spec_from_matlab(getattr(REF, name).before.spec), sp, k)
        was_py = _starting_conic(o["before"]["spec"], sp, k)
        assert (was_ml is None) == (was_py is None), name
        solved_ml = specio.spec_from_matlab(getattr(REF, name).after.spec)["elt"][k - 1]["Kc"]
        if was_ml is not None and solved_ml != was_ml:
            assert sp["elt"][k - 1]["Kc"] != was_py, "%s: element %d kept its starting conic" % (name, k)
    if "K" in sp["derived"]:
        assert np.array_equal(sp["derived"]["K"], r["conics"])
        for k in ve:
            mi = [m for m in sp["mirrors"] if m["name"] == sp["elt"][k - 1]["name"]][0]
            assert mi["conic"] == sp["elt"][k - 1]["Kc"] and mi["R"] == abs(sp["elt"][k - 1]["Kr"])


def test_the_solved_conics_moved_in_some_runs():
    """The check above is not empty: in the stored answers some solve changed a conic that had a starting value."""
    moved = 0
    for name in NAMES:
        sb = specio.spec_from_matlab(getattr(REF, name).before.spec)
        sa = specio.spec_from_matlab(getattr(REF, name).after.spec)
        for k, el in enumerate(sa["elt"], 1):
            was = _starting_conic(sb, sa, k) if el["kind"] == "Reflector" else None
            if was is not None and float(el["Kc"]) != was:
                moved += 1
    assert moved > 0


# ---- 6. the wavefront and the image points after the solve ---------------------------------------------------------------
@pytest.mark.parametrize("name", NAMES)
def test_wavefront_after_the_solve(name):
    o, R = run_optimize(name), getattr(REF, name)
    w, S = o["w"], R.w
    W = np.asarray(S.W, dtype=float)
    assert w["W"].shape == W.shape and w["W"].dtype == float
    solve_near(w["W"], W, name + ".w.W")
    assert w["M"].dtype == bool and np.array_equal(w["M"], np.asarray(S.M).astype(bool)), name + ".w.M"
    assert type(w["rms"]) is float
    # rms is a fit of W (slice S5's fit_rms_), not a number of the solve: W above is compared at the solve's
    # tolerance and the fit keeps slice S5's (ATOL_PUPIL); in seven runs it differs from MATLAB's in the last bit
    if strict():
        near(w["rms"], float(S.rms), name + ".w.rms", ATOL_PUPIL)
    else:                                        # on another engine the map after a solve is another solve's
        solve_near(w["rms"], float(S.rms), name + ".w.rms")


@pytest.mark.parametrize("name", NAMES)
def test_image_points_after_the_solve(name):
    o, R = run_optimize(name), getattr(REF, name)
    assert o["T"].shape == (3, 2)
    solve_near(o["T"], np.asarray(R.T, dtype=float).reshape(3, 2), name + ".T")


def test_the_hole_run_has_no_image():
    """o16: the chief ray is in the hole: T is NaN in MATLAB and in the Python, and the result's chief entries and
    both focal ratios are NaN."""
    o = run_optimize("o16_hole")
    assert np.all(np.isnan(o["T"]))
    r = o["res"]
    for k in ("chief_shift_m", "chief_turn_deg", "chief_off_normal_deg", "fnum_before", "fnum_after"):
        assert np.isnan(r[k]), k
    assert r["image_held"] is False and r["beam_wt"] == 1.0


# ---- 7. the refusals (REF.errors) --------------------------------------------------
def _fresh():
    session.macos(256)
    t = ALL_CASES["tma_fp"]()
    t.build()
    return t


@pytest.mark.parametrize("i", range(len(ERRORS)))
def test_refusals(i):
    E = ERRORS[i]
    want = _str(E.id)
    kw = args_to_kwargs(E.args)
    t = _fresh()
    assert want != ""                                       # every call is refused (number 13 was not, before the fix)
    with pytest.raises(DesignError) as ei:
        t.optimize(**kw)
    assert ei.value.identifier == want, "%s: %s" % (kw, ei.value.identifier)


def test_every_call_is_refused_and_number_13_is_the_hold_image_refusal():
    """Number 13 (hold_image true with fpa_dofs) used to run the solve and return no error; it is refused now."""
    assert [i + 1 for i, E in enumerate(ERRORS) if _str(E.id) == ""] == []
    assert _str(ERRORS[12].id) == "macos:design:Telescope:holdImage"


# ---- the largest differences seen (print with -s) -----------------------------------------------------------------------------
def test_zz_table_of_differences():
    from d5_cases import RTOL_SOLVE, ATOL_SOLVE
    for label in sorted(solve_near.seen):
        a, s = solve_near.seen[label]
        print("SOLVE %-46s abs %.3g  scale %.3g  rel %.3g" % (label, a, s, a / s if s else 0.0))
    by = {}
    for label, (a, r) in near.seen.items():
        if ".res." in label or ".before" in label or ".after" in label or ".opt_txt" in label or ".w." in label:
            by[label] = (a, r)
    for label in sorted(by):
        print("NEAR  %-46s abs %.3g  rel %.3g" % (label, by[label][0], by[label][1]))
    assert RTOL_SOLVE >= 0 and ATOL_SOLVE >= 0
    if not solve_near.seen:
        pytest.skip("nothing was recorded: the tests that compare did not run in this process")
