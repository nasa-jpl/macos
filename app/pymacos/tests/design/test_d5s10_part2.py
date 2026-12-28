"""Step D5, slice 10, after its review: the figures where the first record did not reach them
(ref/d5/d5_figures2.mat, made by PART 2 of ref/d5/export_d5_figures.m).

Four telescopes (h01 to h04), each made as the export makes it: build, `add_pupil` (the deck now has Return
elements), the two pupil figures, `realize_apertures` on the 2 x 3 field grid (the elements now have MEASURED
apertures when a view is drawn), then the rest, fourteen figure calls in order on ONE object (`d5_cases.run_figures2`).
Each scene is compared with the record by the comparer of test_d5s10_figures (`_cmp_scene`: tolerance ATOL_FIG, 0 on a
machine whose engine is MATLAB's to the last bit), the object's state and wavefront after them, the scans the maps
were made from, and which branch of the port each call reaches (the colour of a Return element, `fans='x'` on an XY
panel, a third zoom entry of one number, the contour's levels of a constant map / of one finite field / of none, a
scan whose fields are a grid only within `uniquetol`'s tolerance, a scan that is not a grid)."""
import os
import tempfile

import numpy as np
import pytest

from align_bounds import ATOL_FIG
from d5_cases import (ATOL_PUPIL, FIGURE2_CALLS, FIGURE2_RUNS, ap_state_equal, load_ref_figures2, near,
                      png_size, run_figures2)
from test_d5s10_figures import METHOD, STATS, _cmp_scene, _num, _st, _strict, _tol
from pymacos.design.telescope.figures import BEAM_COLOR, GREEN, draw_scene_

pytestmark = [pytest.mark.needs_macos]

REF2 = load_ref_figures2()
RUNS2 = list(FIGURE2_RUNS)
EYE_RUN = "h03_fold"


def _m(call):
    return "part2:" + METHOD[call.split("_")[0]]


def _rax(rec):
    """The axes of a record, as a list."""
    return list(np.atleast_1d(rec.ax))


def _objs(ax):
    return list(ax["obj"]) if isinstance(ax, dict) else list(np.atleast_1d(ax.obj))


def _is_beam(o):
    """A drawn ray: a hidden line of the beam colour and width 0.5 (scene or record)."""
    g = (lambda k: o[k]) if isinstance(o, dict) else (lambda k: getattr(o, k))
    return str(g("type")) == "line" and tuple(np.asarray(g("Color"), dtype=float)) == BEAM_COLOR \
        and float(g("LineWidth")) == 0.5


def _is_green(o):
    g = (lambda k: o[k]) if isinstance(o, dict) else (lambda k: getattr(o, k))
    return str(g("type")) == "line" and tuple(np.asarray(g("Color"), dtype=float)) == GREEN


def _texts(ax):
    return [o for o in _objs(ax) if (o["type"] if isinstance(o, dict) else str(o.type)) == "text"]


# Eight calls of h02_bias_dec used to differ from MATLAB's drawing by one last bit (1.1e-16 in a y of order 1): the
# exit pupil's `psi` is (-2.258e-7, 3.747256e-3, 0.999992979) and Python's `math.hypot` of its in-plane part is not
# MATLAB's `hypot`.  With `mlmath.hypot` (fdlibm's, measured against MATLAB) they are equal: the mark is gone, and an
# empty set stays so that a call that fails again is a failure and not an expected one.
KNOWN_HYPOT = set()


@pytest.mark.parametrize("call", FIGURE2_CALLS)
@pytest.mark.parametrize("name", RUNS2)
def test_scene_equals_what_matlab_drew(name, call):
    o = run_figures2(name)
    R = getattr(getattr(REF2, name), call)
    c = o["calls"][call]
    label = "%s.%s" % (name, call)
    assert np.size(R.err) == 0, "%s: MATLAB refused the call (%s)" % (label, R.err)
    assert c["err"] == "", "%s: refused with %s: %s" % (label, c["err"], c["msg"])
    zr = o["zoom_rect"] if call == "ortho_zoom1" else None
    if (name, call) in KNOWN_HYPOT and _tol() == 0.0:
        with pytest.raises(AssertionError, match=r"largest difference from MATLAB [0-9.e-]+ "):
            _cmp_scene(c["scene"], R, label, _m(call), zr)
        pytest.xfail("known: one last bit of hypot(psi) (see KNOWN_HYPOT)")
    _cmp_scene(c["scene"], R, label, _m(call), zr)


@pytest.mark.parametrize("name", RUNS2)
def test_the_run_is_the_one_matlab_made(name):
    o = run_figures2(name)
    G = getattr(REF2, name)
    assert not hasattr(G, "fatal"), "MATLAB's run stopped: %s" % G.fatal_msg
    assert o["nE"] == int(G.nE)
    np.testing.assert_array_equal(np.asarray(o["zoom_rect"], dtype=float), np.asarray(G.zoom_rect, dtype=float))


@pytest.mark.parametrize("name", RUNS2)
def test_state_and_wavefront(name):
    """The deck with its pupil, after the apertures were measured, and after the views: equal to MATLAB's."""
    o = run_figures2(name)
    G = getattr(REF2, name)
    ap_state_equal(o["state0"], G.state0, name + ".state0")
    ap_state_equal(o["state_ap"], G.state_ap, name + ".state_ap")
    ap_state_equal(o["state_end"], G.state_end, name + ".state_end")
    S = G.w_end
    w = o["w_end"]
    assert w["err"] == ("" if np.size(S.err) == 0 else str(S.err))
    if w["err"] == "":
        W = np.asarray(S.W, dtype=float)
        assert w["W"].shape == W.shape
        near(w["W"], W, name + ".w_end.W", ATOL_PUPIL)
        assert np.array_equal(np.asarray(w["M"], dtype=bool), np.asarray(S.M).astype(bool))
        near(w["rms"], float(S.rms), name + ".w_end.rms", ATOL_PUPIL)


@pytest.mark.parametrize("name", RUNS2)
def test_the_scans_the_maps_read(name):
    """The object's own scan against the stored one (fields to the last bit, WFE in metres), and the two scans made
    from it (jittered fields, one field moved) equal to the ones the export made."""
    o = run_figures2(name)
    G = getattr(REF2, name)
    lam = float(G.scan.__dict__["lambda"])
    np.testing.assert_array_equal(np.atleast_2d(o["scan"]["fields"]), np.atleast_2d(G.scan.fields))
    assert o["scan"]["lambda"] == lam and o["scan"]["metric"] == str(G.scan.metric)
    near(np.asarray(o["scan"]["wfe"], dtype=float) * lam, np.atleast_1d(G.scan.wfe) * lam, name + ".scan.wfe (m)",
         ATOL_PUPIL)
    for key, rkey in (("scan_jitter", "scan_jitter"), ("scan_offgrid", "scan_offgrid")):
        np.testing.assert_array_equal(o[key]["fields"], np.atleast_2d(getattr(G, rkey).fields), err_msg=key)


@pytest.mark.parametrize("name", RUNS2)
def test_the_branches_the_first_record_did_not_reach(name):
    """Each branch of the port named by the review is shown by an object of the record AND of the scene."""
    o = run_figures2(name)
    G = getattr(REF2, name)
    sc = {k: o["calls"][k]["scene"] for k in FIGURE2_CALLS}
    # 1. the colour of a Return element: the body in the diagram, the profile in the layout (TEL 1830, 3105)
    for call in ("diagram_pupil", "layout_pupil"):
        gs = [i for i, x in enumerate(sc[call]["ax"][0]["obj"]) if _is_green(x)]
        gr = [i for i, x in enumerate(_objs(_rax(getattr(G, call))[0])) if _is_green(x)]
        assert len(gs) >= 2 and gs == gr, "%s.%s: green objects %s vs MATLAB's %s" % (name, call, gs, gr)
    # 2. fans='x' on an XY panel (TEL 3042): fewer rays than the 'both' fans of the XY layout at the same nrays
    nx = sum(_is_beam(x) for x in sc["ortho_fans_x"]["ax"][0]["obj"])
    nb = sum(_is_beam(x) for x in sc["layout_ap_xy"]["ax"][0]["obj"])
    rx = sum(_is_beam(x) for x in _objs(_rax(G.ortho_fans_x)[0]))
    rb = sum(_is_beam(x) for x in _objs(_rax(G.layout_ap_xy)[0]))
    assert 0 < nx < nb and (nx, nb) == (rx, rb), "%s: fans x %d rays, both %d (MATLAB's %d, %d)" % (name, nx, nb, rx, rb)
    # 3. a third zoom entry of ONE number: the detail panel starts at element 2, the main panel at the source
    main, det = sc["ortho_zoom1"]["ax"]
    nE = o["nE"]
    rmain, rdet = (_texts(a) for a in _rax(G.ortho_zoom1))
    assert (len(_texts(main)), len(_texts(det))) == (len(rmain), len(rdet))
    assert len(_texts(main)) == nE and len(_texts(det)) == nE - 1, (len(_texts(main)), len(_texts(det)), nE)
    # the map branches: levels of a constant map, of one field, of none; a jittered grid; a scan that is no grid
    lv = {k: np.asarray(sc[k]["ax"][0]["obj"][-1]["LevelList"]).size for k in ("map_const", "map_allnan", "map_one")}
    assert lv == {"map_const": 1, "map_allnan": 0, "map_one": 1}, lv
    assert [x["type"] for x in sc["map_offgrid"]["ax"][0]["obj"]] == ["scatter"]
    assert [x["type"] for x in sc["map_jitter"]["ax"][0]["obj"]] == ["contour"]
    z = np.asarray(sc["map_jitter"]["ax"][0]["obj"][0]["ZData"])
    assert z.shape == (3, 3) and np.all(np.isnan(z))              # MATLAB's own result: no field matches `ux` within 1e-9


@pytest.mark.parametrize("call", FIGURE2_CALLS)
@pytest.mark.parametrize("name", RUNS2)
def test_every_scene_draws(name, call):
    """`draw_scene_(scene, False)` runs: as many axes as the scene (and a colorbar's, where a contour or scatter makes
    one), in each as many lines and texts as the scene has.  A contour of fewer than two levels draws no bands: MATLAB
    drew none either (a warning); the others have one ContourSet each."""
    from matplotlib.collections import PathCollection
    from matplotlib.contour import ContourSet
    scene = run_figures2(name)["calls"][call]["scene"]
    fig = draw_scene_(scene, False)
    n = len(scene["ax"])
    assert n <= len(fig.axes) <= n + len(scene["colorbar"])
    for ax, a in zip(fig.axes, scene["ax"]):
        cnt = {t: sum(o["type"] == t for o in a["obj"]) for t in ("line", "text", "patch", "scatter")}
        bands = sum(o["type"] == "contour" and np.size(o["LevelList"]) > 1 and np.any(np.isfinite(o["ZData"]))
                    for o in a["obj"])
        assert len(ax.lines) == cnt["line"] and len(ax.texts) == cnt["text"] and len(ax.patches) == cnt["patch"]
        assert sum(isinstance(c, ContourSet) for c in ax.collections) == bands
        assert sum(isinstance(c, PathCollection) for c in ax.collections) == cnt["scatter"]


def test_save_pictures_of_h03_fold_for_the_eye():
    """The fourteen figures of h03_fold as RUN_CALL.png (150 dpi) into $D5S10_PNG_DIR (a temporary folder when it is
    not set); each file has the pixel size of its scene's Position at 150 dpi, to within 2 pixels."""
    out = os.environ.get("D5S10_PNG_DIR") or tempfile.mkdtemp(prefix="d5s10_part2_png_")
    os.makedirs(out, exist_ok=True)
    o = run_figures2(EYE_RUN)
    for call in FIGURE2_CALLS:
        s = o["calls"][call]["scene"]
        path = os.path.join(out, "%s_%s.png" % (EYE_RUN, call))
        draw_scene_(s, False).savefig(path, dpi=150)
        got = png_size(path)
        want = [s["position"][2] * 150 / 96, s["position"][3] * 150 / 96]
        assert max(abs(got[0] - want[0]), abs(got[1] - want[1])) <= 2, "%s: %s vs %s" % (path, got, want)
    print("\nS10 part 2: the pictures of %s are in %s" % (EYE_RUN, out))


def test_zz_summary_part2():
    """What part 2 covered (run with -s): it makes its own pass, so it asserts what it prints."""
    strict = _strict()
    for m in [k for k in STATS if k.startswith("part2:")]:
        del STATS[m]
    ncalls = 0
    for name in RUNS2:
        o = run_figures2(name)
        for call in FIGURE2_CALLS:
            if strict and (name, call) in KNOWN_HYPOT:
                ncalls += 1
                continue
            R = getattr(getattr(REF2, name), call)
            zr = o["zoom_rect"] if call == "ortho_zoom1" else None
            _cmp_scene(o["calls"][call]["scene"], R, "%s.%s" % (name, call), _m(call), zr)
            ncalls += 1
    print("\nS10 part 2 summary: this run is %s; tolerance %g" % ("STRICT" if strict else "NOT strict (%g)" % float(ATOL_FIG), _tol()))
    assert _tol() == (0.0 if strict else float(ATOL_FIG))
    known = []
    if strict:
        # the known disagreements, measured (not accepted): each one must fail at 0, and the largest difference of
        # the whole scene is printed
        import test_d5s10_figures as F
        for (name, call) in sorted(KNOWN_HYPOT):
            o = run_figures2(name)
            F.TOL_OVERRIDE[0] = float("inf")
            F._st("known").update(maxdiff=0.0)
            try:
                _cmp_scene(o["calls"][call]["scene"], getattr(getattr(REF2, name), call), name + "." + call, "known",
                           o["zoom_rect"] if call == "ortho_zoom1" else None)
            finally:
                F.TOL_OVERRIDE[0] = None
            known.append((name, call, STATS["known"]["maxdiff"]))
            assert STATS["known"]["maxdiff"] > 0.0, "%s.%s: equal to MATLAB's: the known difference is gone" % (name, call)
        STATS.pop("known", None)
    tot_objs = 0
    for m in sorted(k for k in STATS if k.startswith("part2:")):
        st = STATS[m]
        tot_objs += st["objs"]
        print("  %-24s calls %3d  objects %5d  largest difference from MATLAB %s"
              % (m, st["calls"], st["objs"], "equal" if st["maxdiff"] == 0 else "%.3g" % st["maxdiff"]))
        assert st["calls"] > 0 and st["objs"] > 0 and st["maxdiff"] <= max(_tol(), st["bound"])
        if strict:
            assert st["maxdiff"] == 0.0
    nknown = len(KNOWN_HYPOT) if strict else 0
    assert ncalls == len(RUNS2) * len(FIGURE2_CALLS) == nknown + sum(
        STATS[m]["calls"] for m in STATS if m.startswith("part2:"))
    for name, call, d in known:
        print("  KNOWN DIFFERENCE (hypot of psi, not tuned): %s.%s largest difference %.3g" % (name, call, d))
    print("  in all: %d calls, %d objects" % (ncalls, tot_objs))
