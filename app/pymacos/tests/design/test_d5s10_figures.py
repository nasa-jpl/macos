"""Step D5, slice 10: the figures of Telescope against what MATLAB drew (ref/d5/d5_figures.mat).

Ten telescopes, 22 figure calls each, made ONCE per telescope on ONE object in the order of ref/d5/export_d5_figures.m
(`d5_cases.run_figures`).  For every call the SCENE the Python method makes is compared with the record of MATLAB's
axes and objects: the number of axes and objects, their order and types, every number (`XData`, `YData`, `ZData`,
`CData`, `SizeData`, `LevelList`, `Vertices`, `Position` ...), every text, color and style the scene holds; and every
property the record has that the scene has not must be MATLAB's DEFAULT for that kind of object (a table below, with
the reason).  Tolerance: ATOL_FIG of d5_cases: 0 where the engine is MATLAB's bit for bit (`strict()`: this machine).
The three refused calls, the object's state and wavefront after the views, the PNG sizes of the saved calls, and the
drawing of every scene (`draw_scene_(scene, False)`: as many axes as the scene, in each as many artists as objects)
are tested too.  The pictures are judged by eye: the run of g01_tma and g06_fold is saved as RUN_CALL.png into
`$D5S10_PNG_DIR` (or a temporary folder)."""
import os
import tempfile

import numpy as np
import pytest

from align_bounds import ATOL_FIG, ATOL_FIG_FOLD_PUPIL_M
from d5_cases import (ATOL_PUPIL, FIGURE_RUNS, SAVE_CALLS, ap_state_equal, load_ref_figures, measure, measuring, near,
                      run_figures)
from pymacos.design.telescope.figures import LEADER_COLOR

pytestmark = [pytest.mark.needs_macos]

REF = load_ref_figures()
RUNS = list(FIGURE_RUNS)
CALLS = ["diagram0", "diagram", "layout_yz", "layout_xz", "layout_xy", "layout_opt", "layout_def", "ortho", "ortho3",
         "ortho_cell", "ortho_zoom", "ortho_zoom3", "ortho_fans", "ortho_badzoom", "ortho_badpl", "map", "map_surf",
         "map_nan", "map_scatter", "map_scatter_nan", "map_nometric", "map_badkind"]
METHOD = {"diagram": "diagram", "layout": "view_layout", "ortho": "view_orthoviews", "map": "view_field_map"}
EYE_RUNS = ("g01_tma", "g06_fold")

# MATLAB's defaults of the properties a scene does not hold: kind of object -> {property: (value, why)}.  A record's
# value must EQUAL it.  The light grey of a text and of a patch's CData is R2026a's default text color.
_TXT = (0.12941176470588237,) * 3
DEFAULTS = {
    "line": {"ZData": ([], "2-D data"), "Marker": ("none", "plot's default"), "MarkerSize": (6, "plot's default"),
             "MarkerFaceColor": ("none", "plot's default"), "MarkerEdgeColor": ("auto", "plot's default"),
             "DisplayName": ("", "unset: no legend entry"), "HandleVisibility": ("on", "unset"),
             "LineStyle": ("-", "plot's default")},
    "text": {"Color": (_TXT, "axes' text color"), "LineStyle": ("-", "default"), "LineWidth": (0.5, "default"),
             "DisplayName": ("", "default"), "HandleVisibility": ("on", "default"),
             "FontWeight": ("normal", "default"), "VerticalAlignment": ("middle", "text's default"),
             "HorizontalAlignment": ("left", "text's default"), "Rotation": (0, "default"),
             "Interpreter": ("tex", "text's default"), "EdgeColor": ("none", "default")},
    "patch": {"ZData": ([], "2-D"), "CData": (_TXT, "default color"), "LineStyle": ("-", "default"),
              "LineWidth": (0.5, "default"), "Marker": ("none", "default"), "MarkerSize": (6, "default"),
              "MarkerFaceColor": ("none", "default"), "MarkerEdgeColor": ("auto", "default"),
              "DisplayName": ("", "default"), "FaceAlpha": (1, "default"), "EdgeAlpha": (1, "default")},
    "contour": {"Color": ("none", "follows LineColor 'none'"), "LineStyle": ("-", "default"),
                "LineWidth": (0.5, "default"), "DisplayName": ("", "default"), "HandleVisibility": ("on", "default"),
                "FaceColor": ("flat", "contourf's default"), "EdgeColor": ("none", "follows LineColor"),
                "FaceAlpha": (1, "default"), "EdgeAlpha": (1, "default")},
    "surface": {"LineStyle": ("-", "default"), "LineWidth": (0.5, "default"), "Marker": ("none", "default"),
                "MarkerSize": (6, "default"), "MarkerFaceColor": ("none", "default"),
                "MarkerEdgeColor": ("auto", "default"), "DisplayName": ("", "default"),
                "HandleVisibility": ("on", "default"), "FaceAlpha": (1, "default"), "EdgeAlpha": (1, "default")},
    "scatter": {"ZData": ([], "2-D"), "LineWidth": (0.5, "default"), "Marker": ("o", "scatter's default"),
                "MarkerFaceColor": ("none", "unfilled scatter's default"),
                "MarkerEdgeColor": ("flat", "unfilled scatter's default"), "DisplayName": ("", "default"),
                "HandleVisibility": ("on", "default")},
}
# the two properties of an axes that the scene holds as the MATLAB code sets them, and the record's own value when it
# does not: color white, view [0 90]
AXES_DEFAULT_COLOR = [1, 1, 1]
AXES_DEFAULT_VIEW = [0, 90]

STATS = {m: {"calls": 0, "objs": 0, "maxdiff": 0.0, "bound": 0.0} for m in METHOD.values()}
SKIPPED = {}

# the rectangle the zoom call gave, by call: None where the call has no zoom (the record's zoom_rect is the run's)
ZOOM_RECT = {"ortho_zoom": "run", "ortho_zoom3": [-0.3, 0.3, -0.3, 0.3]}


def _st(method):
    """The statistics of a method (a key not seen before gets its own: part 2 keeps its own)."""
    return STATS.setdefault(method, {"calls": 0, "objs": 0, "maxdiff": 0.0, "bound": 0.0})


TOL_OVERRIDE = [None]       # set by part 2's summary only, to MEASURE a reported disagreement (never to accept one)


def _tol(label=""):
    """0 where the engine is MATLAB's bit for bit or PYDESIGN_STRICT=1 says so (ATOL_FIG.strict), else ATOL_FIG
    (tests/align_bounds.py); on another machine every number of the part-2 scenes of `h03_fold`, made after the exit
    pupil of the folded telescope was found from two nearly parallel chief rays (cause 2), ATOL_FIG_FOLD_PUPIL_M."""
    if TOL_OVERRIDE[0] is not None:
        return TOL_OVERRIDE[0]
    if ATOL_FIG.strict is not None and _strict():
        return ATOL_FIG.strict
    return ATOL_FIG_FOLD_PUPIL_M if label.startswith("h03_fold.") else float(ATOL_FIG)


def _strict():
    from d5_cases import strict
    return strict()


def _txt(v):
    """A record's text as a str: a char row, '' for an empty one, the lines of a cell joined by a newline."""
    if isinstance(v, str):
        return v
    a = np.asarray(v)
    if a.size == 0:
        return ""
    return "\n".join(str(s) for s in a.reshape(-1))


def _method(call):
    return METHOD[call.split("_")[0].rstrip("0123456789")]


def _num(a, b, label, method):
    """A scene's numbers against the record's: the same shape, the NaNs in the same places, and no difference above
    the tolerance.  Records the largest difference.  MATLAB's row and column vectors are both 1-D after `squeeze_me`
    (and a scalar is one number): only those are one shape; a matrix is never compared with a vector."""
    a = np.atleast_1d(np.asarray(a, dtype=float))
    b = np.atleast_1d(np.asarray(b, dtype=float))
    assert a.shape == b.shape, "%s: shape %s vs MATLAB's %s" % (label, a.shape, b.shape)
    assert np.array_equal(np.isnan(a), np.isnan(b)), "%s: NaNs in other places" % label
    ok = ~np.isnan(a)
    d = float(np.max(np.abs(a[ok] - b[ok]))) if np.any(ok) else 0.0
    _st(method)["maxdiff"] = max(_st(method)["maxdiff"], d)
    tol = _tol(label)
    _st(method)["bound"] = max(_st(method)["bound"], tol)
    if measuring():
        measure(label, a[ok], b[ok], kind="m", bound=tol)
        return
    assert d <= tol, "%s: largest difference from MATLAB %g (python %r, matlab %r)" % (label, d, a[ok][:3], b[ok][:3])


def _cmp_value(key, a, b, label, method):
    if key == "Position":
        b = np.asarray(b, dtype=float).reshape(-1)
        _num(a[:2], b[:2], label, method)
        assert b[2] == 0 and a[2] == 0, label + ": the third number of a text's position"
    elif isinstance(a, str) or isinstance(b, str) or (isinstance(b, np.ndarray) and b.dtype.kind in "UO"):
        assert isinstance(a, str), "%s: python %r is not text" % (label, a)
        assert a == _txt(b), "%s: %r vs MATLAB's %r" % (label, a, _txt(b))
    else:
        _num(a, b, label, method)


def _is_leader(o):
    """The leader of a label (`TelescopeFigures.layout_...`: `_line([lu0, lu], [lv0, lv], LEADER_COLOR, 0.4, "-")`,
    drawn when the label was lengthened off its mirror): a line of LEADER_COLOR, width 0.4, of two points.  `o` is a
    scene's object (a dict) or a record's (a struct)."""
    g = (lambda k: o[k]) if isinstance(o, dict) else (lambda k: getattr(o, k, None))
    if str(g("type")) != "line" or g("Color") is None or g("XData") is None:
        return False
    return (tuple(float(c) for c in np.asarray(g("Color"), dtype=float).reshape(-1)) == tuple(LEADER_COLOR)
            and float(g("LineWidth")) == 0.4 and np.size(g("XData")) == 2)


def _cmp_object(o, r, label, method, placed=None):
    """One object of a scene against the record's.  `placed` (another machine only): "leader" for a label's leader, "text"
    for the text it ends at.  The leader is lengthened in steps until the label is clear of the others, and a step is
    taken or not on a last bit of a position (the `FP` label of g05_bias_dec: 0.0369 on the machine that made the record,
    0.0277 on another; h03_fold: 0.893 against 0.697): so of the leader only its FIRST point (the mirror's) is compared,
    and of the text only its `String`; the far end and the text's `Position` are not."""
    t = str(r.type)
    assert o["type"] == t, "%s: type %s vs MATLAB's %s" % (label, o["type"], t)
    props = [p for p in r._fieldnames if p != "type"]
    for k in o:
        if k == "type":
            continue
        assert k in props, "%s: the scene holds %s, MATLAB's %s has no such property" % (label, k, t)
        if placed == "leader" and k in ("XData", "YData"):
            assert np.size(o[k]) == np.size(getattr(r, k)) == 2, label + ": the leader is not of two points"
            _num(np.asarray(o[k], dtype=float)[:1], np.asarray(getattr(r, k), dtype=float)[:1], "%s.%s[0]" % (label, k),
                 method)
            continue
        if placed == "text" and k == "Position":
            continue
        _cmp_value(k, o[k], getattr(r, k), "%s.%s" % (label, k), method)
    for p in props:
        if p in o:
            continue
        assert p in DEFAULTS[t], "%s: MATLAB's %s has %s, the scene has not and no default is listed" % (label, t, p)
        val, why = DEFAULTS[t][p]
        got = getattr(r, p)
        if isinstance(val, str):
            assert _txt(got) == val, "%s.%s: MATLAB's %r is not the default %r" % (label, p, _txt(got), val)
        else:
            _num(val, got, "%s.%s (default)" % (label, p), method)
        SKIPPED.setdefault((t, p), why)
    _st(method)["objs"] += 1


def _cmp_scene(scene, rec, label, method, zoom_rect=None):
    """The scene against the record.  `zoom_rect`: the rectangle the call gave to `zoom` (None: no zoom): the axes
    whose title ends "detail" must hold `xlim` and `ylim`, equal to it, and no other axes may."""
    assert str(rec.err) == "" or np.size(rec.err) == 0
    _num(scene["position"], rec.position, label + ".position", method)
    assert scene["sgtitle"] == _txt(rec.sgtitle), label + ".sgtitle"
    axs = list(np.atleast_1d(rec.ax)) if np.size(rec.ax) else []
    assert len(scene["ax"]) == len(axs), "%s: %d axes vs MATLAB's %d" % (label, len(scene["ax"]), len(axs))
    assert (zoom_rect is None) == (not any(a["title"].endswith(" detail") for a in scene["ax"])), \
        label + ": a zoom was asked and no detail panel was made (or the reverse)"
    for i, (a, r) in enumerate(zip(scene["ax"], axs)):
        here = "%s.ax%d" % (label, i + 1)
        assert a["title"] == _txt(r.title), "%s.title: %r vs %r" % (here, a["title"], _txt(r.title))
        for k in ("xlabel", "ylabel", "zlabel"):
            assert a[k] == _txt(getattr(r, k)), "%s.%s: %r vs %r" % (here, k, a[k], _txt(getattr(r, k)))
        assert a["grid"] == (str(r.xgrid) == "on") == (str(r.ygrid) == "on"), here + ".grid"
        assert a["box"] == (str(r.box) == "on"), here + ".box"
        assert a["equal"] == bool(np.array_equal(np.asarray(r.dar, dtype=float), [1, 1, 1])), here + ".equal"
        assert str(r.xdir) == "normal" and str(r.ydir) == "normal"
        _num(AXES_DEFAULT_COLOR if a["color"] is None else a["color"], r.color, here + ".color", method)
        _num(AXES_DEFAULT_VIEW if a["view"] is None else a["view"], r.view, here + ".view", method)
        if a["title"].endswith(" detail"):
            assert zoom_rect is not None, here + ": a detail panel but the call gave no zoom rectangle"
            assert a["xlim"] is not None and a["ylim"] is not None, here + ": the zoom panel holds no xlim/ylim"
            _num(a["xlim"], zoom_rect[0:2], here + ".xlim (the rectangle given)", method)
            _num(a["ylim"], zoom_rect[2:4], here + ".ylim (the rectangle given)", method)
            _num(a["xlim"], r.xlim, here + ".xlim", method)
            _num(a["ylim"], r.ylim, here + ".ylim", method)
        else:
            assert a["xlim"] is None and a["ylim"] is None, here + ": limits on a panel that is no zoom"
        objs = list(np.atleast_1d(r.obj)) if np.size(r.obj) else []
        assert len(a["obj"]) == len(objs), "%s: %d objects vs MATLAB's %d" % (here, len(a["obj"]), len(objs))
        for j, (o, ro) in enumerate(zip(a["obj"], objs)):
            placed = None
            if not _strict():                 # the placement of a label (cause 4): only on a machine whose rays differ
                if _is_leader(o) and _is_leader(ro):
                    placed = "leader"
                elif j > 0 and o["type"] == "text" and _is_leader(a["obj"][j - 1]) and _is_leader(objs[j - 1]):
                    placed = "text"
            _cmp_object(o, ro, "%s.obj%d" % (here, j + 1), method, placed)
    lg = list(np.atleast_1d(rec.legend)) if np.size(rec.legend) else []
    assert len(scene["legend"]) == len(lg), label + ".legend"
    for s, r in zip(scene["legend"], lg):
        assert s["strings"] == [str(x) for x in np.atleast_1d(r.strings)], label + ".legend strings"
    cb = list(np.atleast_1d(rec.colorbar)) if np.size(rec.colorbar) else []
    assert len(scene["colorbar"]) == len(cb), label + ".colorbar"
    for s, r in zip(scene["colorbar"], cb):
        assert s["label"] == _txt(r.label), label + ".colorbar label"
    _st(method)["calls"] += 1


@pytest.mark.parametrize("call", CALLS)
@pytest.mark.parametrize("name", RUNS)
def test_scene_equals_what_matlab_drew(name, call):
    o = run_figures(name)
    R = getattr(getattr(REF, name), call)
    c = o["calls"][call]
    label = "%s.%s" % (name, call)
    if np.size(R.err):
        assert c["err"] == str(R.err), "%s: refused with %r, MATLAB with %r" % (label, c["err"], str(R.err))
        assert c["scene"] is None
        assert c["msg"] == str(R.msg), "%s: message %r vs MATLAB's %r" % (label, c["msg"], str(R.msg))
        return
    assert c["err"] == "", "%s: refused with %s: %s" % (label, c["err"], c["msg"])
    zr = ZOOM_RECT.get(call)
    zr = o["zoom_rect"] if zr == "run" else zr
    _cmp_scene(c["scene"], R, label, _method(call), zr)


@pytest.mark.parametrize("name", RUNS)
def test_the_run_ends_where_matlab_did(name):
    o = run_figures(name)
    G = getattr(REF, name)
    assert o["map_err"] == ("" if np.size(G.map_err) == 0 else str(G.map_err))
    assert o["nE"] == int(G.nE)
    np.testing.assert_array_equal(np.asarray(o["zoom_rect"], dtype=float), np.asarray(G.zoom_rect, dtype=float))


@pytest.mark.parametrize("name", RUNS)
def test_state_and_wavefront_after_the_views(name):
    """The views leave the design as it was: the spec, the deck and the wavefront after them equal MATLAB's."""
    o = run_figures(name)
    G = getattr(REF, name)
    ap_state_equal(o["state0"], G.state0, name + ".state0")
    ap_state_equal(o["state_views"], G.state_views, name + ".state_views")
    S = G.w_views
    w = o["w_views"]
    assert w["err"] == ("" if np.size(S.err) == 0 else str(S.err))
    if w["err"] == "":
        W = np.asarray(S.W, dtype=float)
        assert w["W"].shape == W.shape
        near(w["W"], W, name + ".w_views.W", ATOL_PUPIL)
        assert np.array_equal(np.asarray(w["M"], dtype=bool), np.asarray(S.M).astype(bool))
        near(w["rms"], float(S.rms), name + ".w_views.rms", ATOL_PUPIL)
    ap_state_equal(o["state_end"], G.state_end, name + ".state_end")


@pytest.mark.parametrize("name", RUNS)
def test_the_scans_the_maps_read(name):
    """The scans the maps were made from are the stored ones (their fields, which no ray makes, to the last bit)."""
    o = run_figures(name)
    G = getattr(REF, name)
    for key, rkey in (("scan_grid", "scan_grid"), ("scan_line", "scan_line")):
        np.testing.assert_array_equal(np.atleast_2d(o[key]["fields"]), np.atleast_2d(getattr(G, rkey).fields))
        assert o[key]["metric"] == str(getattr(G, rkey).metric)
        lam = float(getattr(G, rkey).__dict__["lambda"])
        assert o[key]["lambda"] == lam, "%s.%s: wavelength %r vs MATLAB's %r" % (name, key, o[key]["lambda"], lam)
        # the scan's WFE in METRES (waves times the wavelength), at the tolerance meant for metres
        near(np.asarray(o[key]["wfe"], dtype=float) * lam, np.atleast_1d(getattr(G, rkey).wfe) * lam,
             name + "." + key + ".wfe (m)", ATOL_PUPIL)


@pytest.mark.parametrize("call", SAVE_CALLS)
@pytest.mark.parametrize("name", RUNS)
def test_saved_png_has_matlabs_size(name, call):
    """`save` writes a PNG of MATLAB's pixel size (150 dpi of the figure's Position), to within 2 pixels."""
    o = run_figures(name)
    R = getattr(getattr(REF, name), call)
    size = o["calls"][call]["png"]
    assert size is not None
    assert np.max(np.abs(np.array(size) - np.asarray(R.png, dtype=float))) <= 2, "%s %s: %s vs MATLAB's %s" % (
        name, call, size, list(R.png))


def _artists(ax):
    from matplotlib.collections import PathCollection
    from matplotlib.contour import ContourSet
    return {"lines": len(ax.lines), "texts": len(ax.texts), "patches": len(ax.patches),
            "collections": len(ax.collections),
            "contours": sum(isinstance(c, ContourSet) for c in ax.collections),
            "scatters": sum(isinstance(c, PathCollection) for c in ax.collections)}


@pytest.mark.parametrize("call", [c for c in CALLS if not c.endswith(("badzoom", "badpl", "badkind"))])
@pytest.mark.parametrize("name", RUNS)
def test_every_scene_draws(name, call):
    """`draw_scene_(scene, False)`: a Figure not in pyplot, of MATLAB's size in inches at 96 pixels an inch, with as
    many axes as the scene (and a colorbar's), in each as many artists as the scene has objects."""
    from matplotlib._pylab_helpers import Gcf
    from matplotlib.figure import Figure
    from pymacos.design.telescope.figures import draw_scene_
    scene = run_figures(name)["calls"][call]["scene"]
    n0 = len(Gcf.get_all_fig_managers())
    fig = draw_scene_(scene, False)
    assert isinstance(fig, Figure) and len(Gcf.get_all_fig_managers()) == n0
    assert len(fig.axes) == len(scene["ax"]) + len(scene["colorbar"])
    w, h = fig.get_size_inches() * 96
    assert abs(w - scene["position"][2]) < 1e-9 and abs(h - scene["position"][3]) < 1e-9
    for ax, a in zip(fig.axes, scene["ax"]):
        n = {t: sum(o["type"] == t for o in a["obj"]) for t in ("line", "text", "patch", "contour", "scatter",
                                                                "surface")}
        got = _artists(ax)
        assert got["lines"] == n["line"] and got["texts"] == n["text"] and got["patches"] == n["patch"], (got, n)
        assert got["contours"] == n["contour"] and got["scatters"] == n["scatter"], (got, n)
        assert got["collections"] == n["contour"] + n["scatter"] + n["surface"], (got, n)
        if a["title"]:
            assert ax.get_title() == a["title"]
        assert ax.get_xlabel() != "" or not a["xlabel"]
    assert [c["label"] for c in scene["colorbar"]] == [fig.axes[len(scene["ax"]) + i].get_ylabel()
                                                       for i in range(len(scene["colorbar"]))]
    if scene["sgtitle"]:
        assert fig._suptitle.get_text() == scene["sgtitle"]
    for lg in scene["legend"]:
        leg = fig.axes[lg["ax"]].get_legend()
        assert [t.get_text() for t in leg.get_texts()] == lg["strings"]


@pytest.mark.parametrize("name", EYE_RUNS)
def test_save_pictures_for_the_eye(name):
    """The 19 figures of each of g01_tma and g06_fold as PNGs (RUN_CALL.png, 150 dpi) into $D5S10_PNG_DIR (a
    temporary folder when it is not set), for a look beside MATLAB's (ref/d5/figures_png).  Each file exists, is a
    PNG, and has the pixel size of its scene's Position at 150 dpi (to within 2 pixels), as MATLAB's `print -r150`."""
    from d5_cases import png_size
    from pymacos.design.telescope.figures import draw_scene_
    out = os.environ.get("D5S10_PNG_DIR") or tempfile.mkdtemp(prefix="d5s10_png_")
    os.makedirs(out, exist_ok=True)
    o = run_figures(name)
    n = 0
    for call in CALLS:
        s = o["calls"][call]["scene"]
        if s is None:
            continue
        path = os.path.join(out, "%s_%s.png" % (name, call))
        draw_scene_(s, False).savefig(path, dpi=150)
        want = [s["position"][2] * 150 / 96, s["position"][3] * 150 / 96]
        got = png_size(path)
        assert max(abs(got[0] - want[0]), abs(got[1] - want[1])) <= 2, "%s: %s vs %s" % (path, got, want)
        n += 1
    assert n == 19, "%s: %d pictures, 19 expected" % (name, n)


def test_zz_summary():
    """What the comparisons covered (run with -s).  It makes its own pass over every recorded call, so that it
    asserts what it reports whichever tests ran before: the tolerance is 0 when this run is strict (and the
    comparisons failed otherwise, so the largest difference printed is 0), and the counts are those of the record."""
    strict = _strict()
    STATS.clear()
    SKIPPED.clear()
    for m in METHOD.values():
        _st(m)
    n_ok = 0
    for name in RUNS:
        o = run_figures(name)
        for call in CALLS:
            R = getattr(getattr(REF, name), call)
            if np.size(R.err):
                continue
            zr = ZOOM_RECT.get(call)
            zr = o["zoom_rect"] if zr == "run" else zr
            _cmp_scene(o["calls"][call]["scene"], R, "%s.%s" % (name, call), _method(call), zr)
            n_ok += 1
    print("\nS10 comparison summary: this run is %s; tolerance %g (%s):"
          % ("STRICT" if strict else "NOT strict", _tol(), "MATLAB's numbers to the last bit" if strict
             else "the engine of this machine is not MATLAB's to the last bit: %g (align_bounds.ATOL_FIG)"
             % float(ATOL_FIG)))
    assert _tol() == (0.0 if strict else float(ATOL_FIG)), "the tolerance does not follow the strict probe"
    for m, st in STATS.items():
        print("  %-16s calls %3d  objects %5d  largest difference from MATLAB %s"
              % (m, st["calls"], st["objs"], "equal" if st["maxdiff"] == 0 else "%.3g" % st["maxdiff"]))
        assert st["calls"] > 0 and st["objs"] > 0, m + ": nothing compared"
        assert st["maxdiff"] <= max(_tol(), st["bound"])
        if strict:
            assert st["maxdiff"] == 0.0, "%s: strict run, yet a difference of %g" % (m, st["maxdiff"])
    assert n_ok == sum(st["calls"] for st in STATS.values()) == len(RUNS) * 19
    for (t, p), why in sorted(SKIPPED.items()):
        print("  default, not in the scene: %s.%s (%s)" % (t, p, why))
