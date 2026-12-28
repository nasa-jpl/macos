"""Step D5, slice 10: the helpers of the figures on values worked by hand (no stored answers), the drawing's
contract, and that importing `pymacos.design.telescope` leaves matplotlib alone."""
import math
import os
import subprocess
import sys

import numpy as np
import pytest

from d5_cases import tma_
from pymacos.design.errors import DesignError
from pymacos.design.telescope import Telescope
from pymacos.design.telescope import figures
from pymacos.design.telescope.figures import draw_scene_, new_axes_, slice_, uniquetol

from where import SRC as PKG_ROOT  # noqa: E402     (the folder that holds the package pymacos)


def _elt(Kr, z, psi=(0.0, 0.0, 1.0), ap_r=1.0, Kc=0.0, y=0.0, kind="Reflector", name="E"):
    return {"name": name, "kind": kind, "Vpt": np.array([0.0, y, z]), "psi": np.array(psi, dtype=float), "Kr": Kr,
            "Kc": Kc, "ap_r": ap_r}


def _telescope_with(elts, D=2.0):
    t = tma_()
    t._spec["elt"] = elts
    t._spec["in"] = {"D": D}
    return t


# --- plane_list_ -------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("arg,want", [("YZ XZ XY", ["YZ", "XZ", "XY"]), ("YZXZ", ["YZ", "XZ"]), ("yz, xz", ["yz", "xz"]),
                                      (("YZ",), ["YZ"]), (["XZ", "XY"], ["XZ", "XY"]), ("YZ", ["YZ"])])
def test_plane_list(arg, want):
    assert tma_().plane_list_(arg) == want


@pytest.mark.parametrize("arg", ["", "Y", "1 2", [], ()])
def test_plane_list_refuses_none(arg):
    with pytest.raises(DesignError) as e:
        tma_().plane_list_(arg)
    assert e.value.identifier == "macos:design:Telescope:view_orthoviews:planes"


# --- uniquetol: relative to the largest magnitude, the smallest member of each group, sorted ---------------------
def test_uniquetol_groups_and_relative_scale():
    got = uniquetol([3.0, 1.0, 1.0000000005, 0.0, 3.0000000001], 1e-9)       # tolerance 3e-9: three groups
    np.testing.assert_array_equal(got, [0.0, 1.0, 3.0])
    np.testing.assert_array_equal(uniquetol([2.0000000001, 2.0], 1e-9), [2.0])        # the SMALLEST member
    np.testing.assert_array_equal(uniquetol([0.0, 1e-8, 1e3], 1e-9), [0.0, 1e3])      # 1e-8 < 1e-9 * 1e3: one group
    np.testing.assert_array_equal(uniquetol([0.0, 1e-8, 1.0], 1e-9), [0.0, 1e-8, 1.0])  # ... but not against 1


def test_uniquetol_group_is_measured_from_its_smallest_member():
    # tolerance 0.9 (0.5 * 1.8): 0 takes 0.6 (0.6 <= 0.9) but not 1.2; 1.2 takes 1.8; a chain would join all four
    np.testing.assert_array_equal(uniquetol([1.8, 0.0, 1.2, 0.6], 0.5), [0.0, 1.2])


# --- slice_ ------------------------------------------------------------------------------------------------------
def test_slice_orders_along_the_fan():
    pa = [0.5, 0.0, -0.1, 0.05, 0.9, -0.02]
    pb = [5, 3, 1, 4, 2, 0]
    np.testing.assert_array_equal(slice_(pa, pb, 0.2, 10), [5, 2, 1, 3])      # |pa| < 0.2: 1, 2, 3, 5; by pb 0,1,3,4
    assert slice_(pa, pb, 0.0, 10).size == 0                  # |pa| < 0 holds for none


def test_slice_subsamples_evenly_and_rounds_halves_up():
    pa = np.zeros(7)
    pb = [6, 5, 4, 3, 2, 1, 0]
    np.testing.assert_array_equal(slice_(pa, pb, 1.0, 3), [6, 3, 0])          # positions 1, 4, 7 of the sorted fan
    np.testing.assert_array_equal(slice_(pa, pb, 1.0, 1), [6, 0])             # at least two rays: positions 1, 7
    # four rays, three wanted: positions linspace(1, 4, 3) = 1, 2.5, 4: MATLAB's round(2.5) = 3 (not Python's 2)
    np.testing.assert_array_equal(slice_(np.zeros(4), [0, 1, 2, 3], 1.0, 3), [0, 2, 3])


# --- paraxial_heights_: a three-element trace worked by hand ----------------------------------------------------
def test_paraxial_heights():
    # D = 2 (y = 1).  E1: c = 1/4 at z = 0; E2: c = 1 at z = -1; E3: flat at z = -0.5.
    #  k=1: h=1, phi=(-1-1)/4=-1/2, u=(0-1*(-1/2))/(-1)=-1/2, y=1+1*(-1/2)=1/2, n=-1
    #  k=2: h=1/2, phi=(1+1)*1=2, u=((-1)(-1/2)-(1/2)*2)/1=-1/2, y=1/2+(1/2)(-1/2)=1/4
    #  k=3: h=1/4
    t = _telescope_with([_elt(-4.0, 0.0), _elt(-1.0, -1.0), _elt(-1e20, -0.5, kind="FocalPlane")])
    np.testing.assert_array_equal(t.paraxial_heights_(), [1.0, 0.5, 0.25])


# --- surface_profile_ ---------------------------------------------------------------------------------------------
def test_profile_parabola_in_the_zy_plane():
    e = _elt(-4.0, 0.0, Kc=-1.0)                    # R = 4, c = 1/4; Kc = -1: disc = 1, s = c h^2 / 2 = h^2 / 8
    t = tma_()
    su, sv = t.surface_profile_(e, 3, 2)
    assert su.shape == sv.shape == (41,)
    np.testing.assert_allclose(sv, np.linspace(-1, 1, 41), rtol=0, atol=1e-15)
    np.testing.assert_allclose(su, np.linspace(-1, 1, 41) ** 2 / 8, rtol=0, atol=1e-15)
    su, sv = t.surface_profile_(e, 3, 2, 0.5)       # the extent replaces ap_r
    assert sv[0] == -0.5 and sv[-1] == 0.5 and su[0] == 0.5 ** 2 / 8
    su, sv = t.surface_profile_(e, 3, 2, 0.25, [0.0, 0.5])      # about the section centre, 0.5 above the vertex
    assert sv[0] == 0.25 and sv[-1] == 0.75 and su[-1] == 0.75 ** 2 / 8
    su, sv = t.surface_profile_(e, 3, 2, 0.5, [], 0.5)          # the out-of-plane offset w: r^2 = h^2 + 1/4
    assert abs(su[20] - 0.25 / 8) < 1e-17           # at h = 0: sag = (1/4)(1/4)/2


def test_profile_sphere_and_its_clip():
    t = tma_()
    e = _elt(-2.0, 0.0)                               # R = 2, c = 1/2, Kc = 0
    su, sv = t.surface_profile_(e, 3, 2, 1.0)
    # h = 1: disc = 1 - 1/4 = 3/4; s = (1/2) / (1 + sqrt(3/4))
    assert abs(su[-1] - 0.5 / (1 + math.sqrt(0.75))) < 1e-16
    su, sv = t.surface_profile_(e, 3, 2, 3.0)        # |h| = 3 beyond the sphere: disc < 0 is made 0: s = c h^2 = 4.5
    assert su[-1] == 0.5 * 9 / (1 + 0.0)


def test_profile_flat_tilted_element():
    t = tma_()
    e = _elt(-1e16, 0.0, psi=(0.0, 1.0, 1.0), ap_r=1.0)            # |Rsig| > 1e15: flat; the section is perpendicular
    su, sv = t.surface_profile_(e, 3, 2)                          # to psi in (z, y): along (-1, 1) / sqrt(2)... t = (-pv, pu)
    r = 1 / math.sqrt(2)
    np.testing.assert_allclose(su, -np.linspace(-1, 1, 41) * r, rtol=0, atol=1e-15)
    np.testing.assert_allclose(sv, np.linspace(-1, 1, 41) * r, rtol=0, atol=1e-15)


# --- beam_offplane_: the out-of-plane centre from a fan of the orthogonal plane ----------------------------------
def test_beam_offplane(monkeypatch):
    calls = []

    def fake(plane, i0, i1):
        calls.append((plane, i0, i1))
        return {"U": np.array([[10.0, 20.0], [30.0, 40.0]]), "V": np.array([[1.0, 2.0], [5.0, 7.0]]),
                "elt": np.array([[1, 2], [1, 3]]), "nper": np.array([2, 2]), "nray": 2}
    monkeypatch.setattr(figures, "_draw_rays", fake)
    t = tma_()
    c = t.beam_offplane_("YZ", 1, 2, 4, 4)           # YZ view: the XZ fan, V = x; element 1: x in {1, 5}
    assert calls[-1] == ("XZ", 2, 4)
    np.testing.assert_array_equal(c[:3], [3.0, 2.0, 7.0])
    assert math.isnan(c[3])
    c = t.beam_offplane_("XZ", 2, 0, 4, 4)           # XZ view: the YZ fan, V = y
    assert calls[-1] == ("YZ", 0, 4)
    np.testing.assert_array_equal(c[:3], [3.0, 2.0, 7.0])
    c = t.beam_offplane_("XY", 3, 0, 4, 4)           # XY view: the YZ fan, U = z: element 1: z in {10, 30}
    assert calls[-1] == ("YZ", 0, 4)
    assert c[0] == 20.0 and c[1] == 20.0 and c[2] == 40.0


# --- the field map from a hand scan (no engine) -----------------------------------------------------------------
def test_field_map_grid_orientation_levels_and_lost_fields():
    t = tma_()
    scan = {"fields": np.array([[-1.0, -1.0], [-1.0, 1.0], [1.0, -1.0], [1.0, 1.0]]),
            "wfe": np.array([1.0, 3.0, 2.0, 4.0]), "metric": "refsphere"}
    s = t.field_map_scene_(scan)
    a = s["ax"][0]
    c = a["obj"][0]
    assert [o["type"] for o in a["obj"]] == ["contour"]
    np.testing.assert_array_equal(c["XData"], [-1, 1])
    np.testing.assert_array_equal(c["ZData"], [[1.0, 2.0], [3.0, 4.0]])      # W(iy, ix): rows y, columns x
    assert len(c["LevelList"]) == 13 and c["LevelList"][0] == 1.0
    np.testing.assert_allclose(c["LevelList"], 1 + np.arange(13) * 3 / 13, rtol=1e-15)
    assert a["title"] == "tma -- RMS WFE over field  [metric: refsphere]"
    assert a["color"] is None and a["box"] is True and a["equal"] and a["tight"]
    # a lost field: grey patch under the contour, the title says so
    scan2 = dict(scan, wfe=np.array([1.0, np.nan, 2.0, 4.0]))
    a = t.field_map_scene_(scan2)["ax"][0]
    assert [o["type"] for o in a["obj"]] == ["patch", "contour"]
    assert a["color"] == (0.75, 0.75, 0.75) and a["box"] is False
    assert a["title"].endswith("\n(1/4 fields lost -- grey)")
    assert np.isnan(a["obj"][1]["ZData"][1, 0]) and a["obj"][1]["LevelList"][0] == 1.0
    np.testing.assert_array_equal(a["obj"][0]["XData"], [-1, 1, 1, -1])
    np.testing.assert_array_equal(a["obj"][0]["YData"], [-1, -1, 1, 1])


def test_field_map_jittered_grid_and_scatter_and_surf():
    t = tma_()
    f = np.array([[-1.0, -1.0], [-1.0, 1.0 + 5e-10], [1.0, -1.0], [1.0 - 5e-10, 1.0]])     # within 1e-9 of the grid
    s = t.field_map_scene_({"fields": f, "wfe": np.array([1.0, 3.0, 2.0, 4.0])})
    np.testing.assert_array_equal(s["ax"][0]["obj"][0]["ZData"], [[1.0, 2.0], [3.0, 4.0]])
    assert s["ax"][0]["title"].endswith("[metric: global]")                     # no metric: 'global'
    # three fields do not fill a grid: a scatter of the finite ones and an x for the lost one
    s = t.field_map_scene_({"fields": np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]]), "wfe": np.array([1.0, np.nan, 2.0])})
    a = s["ax"][0]
    assert [o["type"] for o in a["obj"]] == ["scatter", "scatter"]
    np.testing.assert_array_equal(a["obj"][0]["XData"], [0.0, 0.0])
    np.testing.assert_array_equal(a["obj"][0]["CData"], [1.0, 2.0])
    np.testing.assert_array_equal(a["obj"][1]["XData"], [1.0])
    assert a["obj"][1]["Marker"] == "x" and a["obj"][1]["SizeData"] == 45.0
    s = t.field_map_scene_({"fields": f, "wfe": np.array([1.0, 3.0, 2.0, 4.0])}, kind="surf")
    a = s["ax"][0]
    assert a["obj"][0]["type"] == "surface" and a["view"] == [40.0, 30.0] and a["zlabel"] == "RMS WFE (waves)"
    assert not a["equal"]


def test_field_map_refuses_a_kind_and_a_non_struct():
    t = tma_()
    with pytest.raises(DesignError) as e:
        t.view_field_map({"fields": np.zeros((1, 2)), "wfe": np.zeros(1)}, kind="image", visible=False)
    assert e.value.identifier == "MATLAB:validators:mustBeMember"
    with pytest.raises(DesignError) as e:                    # `scan struct` given a number: MATLAB's conversion error
        t.view_field_map([1, 2], visible=False)
    assert e.value.identifier == "MATLAB:validation:UnableToConvert"


def test_orthoviews_refusals_come_before_the_engine():
    t = tma_()                                       # never built: a refusal must not need the engine
    # a logical array is not `isnumeric` in MATLAB, though it holds four numbers
    for kw in ({"zoom": ("YZ", np.array([True, False, True, True]))}, {"zoom": ("YZ", [True, False, True, True])}):
        with pytest.raises(DesignError) as e:
            t.orthoviews_scene_(["YZ"], **kw)
        assert e.value.identifier == "macos:design:Telescope:orthoviews:zoom"
    for kw in ({"zoom": ("YZ", [0, 1, 2])}, {"zoom": ("YZ",)}, {"zoom": ("YZ", "abcd")}, {"zoom": ("YZ", [0, 1, 2, 3], 1, 2)}):
        with pytest.raises(DesignError) as e:
            t.orthoviews_scene_(["YZ"], **kw)
        assert e.value.identifier == "macos:design:Telescope:orthoviews:zoom"
    with pytest.raises(DesignError) as e:
        t.orthoviews_scene_("")
    assert e.value.identifier == "macos:design:Telescope:view_orthoviews:planes"


def test_mat2str():
    assert figures._mat2str([1, 4]) == "[1 4]"
    assert figures._mat2str(2) == "2"
    assert figures._mat2str([0.1, -2.5]) == "[0.1 -2.5]"


# --- the diagram needs no engine ---------------------------------------------------------------------------------
def test_diagram_scene_without_the_engine():
    t = tma_()
    t.add_focal_plane("FP")
    s = t.diagram_scene_()                           # resolves the N-mirror layout itself
    a = s["ax"][0]
    names = [o.get("String") for o in a["obj"] if o["type"] == "text"]
    assert names == ["  M1", "  M2", "  M3", "  FP"]
    assert [o["type"] for o in a["obj"]] == ["line"] * 3 + ["line", "text"] * 4
    assert a["obj"][0]["DisplayName"] == "chief ray" and a["obj"][1]["DisplayName"] == "marginal beam"
    assert a["obj"][2]["HandleVisibility"] == "off" and "DisplayName" not in a["obj"][2]
    np.testing.assert_array_equal(a["obj"][2]["YData"], a["obj"][0]["YData"] - (a["obj"][1]["YData"] - a["obj"][0]["YData"]))
    assert s["position"] == [80, 80, 980, 520] and s["legend"][0]["strings"] == ["chief ray", "marginal beam"]
    assert a["obj"][-2]["Color"] == (1.0, 0.0, 1.0)  # the focal plane's body is magenta


# --- the drawing -------------------------------------------------------------------------------------------------
def _hand_scene():
    a = new_axes_()
    a["obj"] = [{"type": "line", "XData": np.array([0.0, 1.0, 2.0]), "YData": np.array([0.0, 1.0, 4.0]),
                 "Color": (1.0, 0.0, 0.0), "LineWidth": 1.2, "LineStyle": "-", "DisplayName": "curve"},
                {"type": "line", "XData": np.array([0.0, 2.0]), "YData": np.array([1.0, 1.0]), "Color": (0.0, 0.0, 1.0),
                 "LineWidth": 0.8, "HandleVisibility": "off"},
                {"type": "text", "Position": [1.0, 1.0, 0.0], "String": "  E1", "FontSize": 8,
                 "VerticalAlignment": "bottom"}]
    a["title"], a["xlabel"], a["ylabel"] = "T", "\\theta_x (arcmin)", "y"
    a["equal"], a["grid"], a["box"], a["xlim"] = True, True, True, [-1.0, 3.0]
    return {"position": [480, 288, 480, 288], "sgtitle": "", "ax": [a],
            "legend": [{"ax": 0, "strings": ["curve"], "location": "best"}], "colorbar": []}


def test_draw_scene_hand_scene_not_in_pyplot_and_backend_untouched():
    import matplotlib
    from matplotlib._pylab_helpers import Gcf
    before = (matplotlib.get_backend(), len(Gcf.get_all_fig_managers()))
    fig = draw_scene_(_hand_scene(), False)
    assert (matplotlib.get_backend(), len(Gcf.get_all_fig_managers())) == before
    ax = fig.axes[0]
    np.testing.assert_array_equal(ax.lines[0].get_ydata(), [0.0, 1.0, 4.0])
    assert ax.lines[0].get_color() == (1.0, 0.0, 0.0) and ax.lines[0].get_linewidth() == 1.2
    assert ax.lines[1].get_linewidth() == 0.8
    assert ax.texts[0].get_text() == "  E1" and ax.texts[0].get_va() == "bottom" and ax.texts[0].get_fontsize() == 8
    assert ax.get_xlim()[0] <= -1.0 and ax.get_xlabel() == "$\\theta_x$ (arcmin)"
    assert [t.get_text() for t in ax.get_legend().get_texts()] == ["curve"]
    assert tuple(fig.get_size_inches() * 96) == (480.0, 288.0)


def test_draw_scene_saves_the_png_size(tmp_path):
    """A scene saved at 150 dpi has MATLAB's pixel size (480 x 288 at 96 an inch, printed at 150: 750 x 450); the
    figure is made as the library makes it with visible=False (no backend is chosen here)."""
    from d5_cases import png_size
    fig = draw_scene_(_hand_scene(), False)
    p = tmp_path / "a.png"
    fig.savefig(str(p), dpi=150)
    assert png_size(str(p)) == [750, 450]


def test_draw_scene_visible_uses_pyplot():
    """`visible=True` makes a pyplot figure.  In a child process with the Agg backend chosen there, so that this
    process's backend is not touched."""
    code = ("import sys; sys.path.insert(0, %r)\n"
            "import matplotlib.pyplot as plt\n"
            "from matplotlib._pylab_helpers import Gcf\n"
            "from test_d5s10_hand import _hand_scene\n"
            "from pymacos.design.telescope.figures import draw_scene_\n"
            "n0 = len(Gcf.get_all_fig_managers())\n"
            "fig = draw_scene_(_hand_scene(), True)\n"
            "assert len(Gcf.get_all_fig_managers()) == n0 + 1\n"
            "assert tuple(fig.get_size_inches() * 96) == (480.0, 288.0)\n"
            "print('ok')\n") % os.path.dirname(os.path.abspath(__file__))
    r = subprocess.run([sys.executable, "-B", "-c", code], capture_output=True, text=True,
                       env=dict(os.environ, PYTHONPATH=PKG_ROOT + os.pathsep + os.path.dirname(os.path.abspath(__file__)),
                                MPLBACKEND="agg"), cwd=PKG_ROOT)
    assert r.returncode == 0 and "ok" in r.stdout, r.stderr


# --- matplotlib stays out of the import ----------------------------------------------------------------------------
def test_importing_pydesign_telescope_does_not_import_matplotlib():
    r = subprocess.run([sys.executable, "-B", "-c",
                        "import sys; import pymacos.design.telescope as t; "
                        "assert 'matplotlib' not in sys.modules, 'matplotlib imported'; print('ok')"],
                       capture_output=True, text=True, env=dict(os.environ, PYTHONPATH=PKG_ROOT), cwd=PKG_ROOT)
    assert r.returncode == 0 and "ok" in r.stdout, r.stderr


def test_the_telescope_class_has_the_figure_methods():
    for m in ("diagram", "view_layout", "view_orthoviews", "view_field_map", "plane_list_", "draw_plane_",
              "beam_offplane_", "paraxial_heights_", "surface_profile_"):
        assert hasattr(Telescope, m)
    assert Telescope.__mro__[1] is figures.TelescopeFigures


@pytest.mark.needs_macos
def test_a_bad_plane_is_refused_as_draw_plane_refuses_it():
    t = tma_()
    t.add_focal_plane("FP")
    t.build()
    with pytest.raises(DesignError) as e:
        t.view_layout("AB", visible=False)
    assert e.value.identifier == "macos:design:drawFrame:plane"
    s1 = t.layout_scene_("yz", nrays=5)              # a lower-case name draws, titled with the upper-case one
    s2 = t.layout_scene_("YZ", nrays=5)
    assert s1["ax"][0]["title"] == s2["ax"][0]["title"] == "tma layout -- YZ plane (real rays)"
    assert len(s1["ax"][0]["obj"]) == len(s2["ax"][0]["obj"])


# --- the contour's levels when the values are not a range (found in ref/d5/d5_figures2.mat) -----------------------
def _grid_scan(w):
    return {"fields": np.array([[-1.0, -1.0], [-1.0, 1.0], [1.0, -1.0], [1.0, 1.0]]), "wfe": np.array(w, dtype=float)}


def test_levels_of_a_constant_map_are_one_level():
    a = tma_().field_map_scene_(_grid_scan([0.25] * 4))["ax"][0]
    assert [o["type"] for o in a["obj"]] == ["contour"]
    np.testing.assert_array_equal(a["obj"][0]["LevelList"], [0.25])


def test_levels_of_one_finite_field_are_one_level_and_of_none_are_none():
    a = tma_().field_map_scene_(_grid_scan([np.nan, 0.7, np.nan, np.nan]))["ax"][0]
    assert [o["type"] for o in a["obj"]] == ["patch", "contour"]
    np.testing.assert_array_equal(a["obj"][1]["LevelList"], [0.7])
    a = tma_().field_map_scene_(_grid_scan([np.nan] * 4))["ax"][0]
    assert [o["type"] for o in a["obj"]] == ["patch", "contour"] and a["obj"][1]["LevelList"].size == 0
    assert a["title"].endswith("\n(4/4 fields lost -- grey)")
    a = tma_().field_map_scene_(_grid_scan([1.0, 2.0, 3.0, 5.0]))["ax"][0]       # a real range keeps its 13 levels
    np.testing.assert_allclose(a["obj"][0]["LevelList"], 1 + np.arange(13) * 4 / 13, rtol=1e-15)


def test_the_degenerate_maps_draw_without_a_contour():
    for w in ([0.25] * 4, [np.nan, 0.7, np.nan, np.nan], [np.nan] * 4):
        scene = tma_().field_map_scene_(_grid_scan(w))
        fig = draw_scene_(scene, False)
        assert len(fig.axes) >= 1 and fig.axes[0].get_xlabel() != ""


# --- the numbers MATLAB's min / max skip NaN for (draw_plane_, beam_offplane_) ------------------------------------
def _nan_fan(V, U=None):
    V = np.array(V, dtype=float).reshape(-1, 1)
    U = np.linspace(0.1, 0.3, V.size).reshape(-1, 1) if U is None else np.array(U, dtype=float).reshape(-1, 1)
    return {"U": U, "V": V, "elt": np.ones(V.shape, dtype=int), "nper": np.array([V.size]), "nray": 1}


def test_beam_offplane_skips_nan_as_matlab_does(monkeypatch):
    import warnings
    monkeypatch.setattr(figures, "_draw_rays", lambda p, a, b: _nan_fan([0.5, np.nan, -0.25],
                                                                      [np.nan, 4.0, 2.0]))
    t = tma_()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        c = t.beam_offplane_("YZ", 1, 0, 4, 2)          # YZ view: V = x:   (-0.25 + 0.5) / 2
        assert c[0] == 0.125 and np.isnan(c[1])
        c = t.beam_offplane_("XY", 3, 0, 4, 2)          # XY view: the YZ fan, U = z: (2 + 4) / 2
        assert c[0] == 3.0
        monkeypatch.setattr(figures, "_draw_rays", lambda p, a, b: _nan_fan([np.nan, np.nan]))
        assert np.isnan(t.beam_offplane_("YZ", 1, 0, 4, 2)[0])      # nothing finite: NaN, as MATLAB's min and max


def test_draw_plane_footprint_skips_nan_as_matlab_does(monkeypatch):
    import warnings
    e = _elt(-4.0, 0.0, ap_r=2.0, name="M")
    t = _telescope_with([e])
    monkeypatch.setattr(figures, "assert_draw_frame_global", lambda *a: None)
    monkeypatch.setattr(figures, "_draw_rays", lambda p, a, b: _nan_fan([0.5, np.nan, -0.25]))
    ax = new_axes_()
    t.draw_plane_(ax, "YZ", (), 0, 0, 5)
    prof = [o for o in ax["obj"] if o["type"] == "line" and o.get("LineWidth") == 2.4][0]
    # footprint: half-width (0.5 - (-0.25)) / 2 = 0.375, centre 0.125; drawn to 1.15 of it; woff = (-0.25+0.5)/2 - 0
    ext = 0.375 * 1.15
    su, sv = t.surface_profile_(e, 3, 2, ext, [0.0, 0.125], 0.125)
    np.testing.assert_array_equal(prof["XData"], su)
    np.testing.assert_array_equal(prof["YData"], sv)
    monkeypatch.setattr(figures, "_draw_rays", lambda p, a, b: _nan_fan([np.nan, np.nan]))
    ax = new_axes_()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        t.draw_plane_(ax, "YZ", (), 0, 0, 5)           # every value NaN: no footprint, the element's own size
    prof = [o for o in ax["obj"] if o["type"] == "line" and o.get("LineWidth") == 2.4][0]
    np.testing.assert_array_equal(prof["YData"], t.surface_profile_(e, 3, 2, 2.0, None, 0.0)[1])


# --- whole-valued floats are MATLAB's doubles (istart, iend, hide, the third zoom entry) -------------------------
@pytest.mark.needs_macos
def test_whole_valued_floats_are_taken_as_matlab_takes_doubles():
    t = tma_()
    t.add_focal_plane("FP")
    t.build()
    for plane in ("YZ", "XY"):
        a = t.layout_scene_(plane, hide=[2], istart=1, iend=3, nrays=5)
        b = t.layout_scene_(plane, hide=[2.0], istart=1.0, iend=3.0, nrays=5.0)
        assert len(a["ax"][0]["obj"]) == len(b["ax"][0]["obj"]) and a["ax"][0]["title"] == b["ax"][0]["title"]
        for oa, ob in zip(a["ax"][0]["obj"], b["ax"][0]["obj"]):
            for k in oa:
                np.testing.assert_array_equal(oa[k], ob[k])
    a = t.orthoviews_scene_(["YZ"], nrays=5, zoom=("YZ", [-3.0, 0.0, -1.0, 1.0], [2, 3]))
    b = t.orthoviews_scene_(["YZ"], nrays=5, zoom=("YZ", [-3.0, 0.0, -1.0, 1.0], [2.0, 3.0]))
    assert [len(x["obj"]) for x in a["ax"]] == [len(x["obj"]) for x in b["ax"]]
    c = t.orthoviews_scene_(["YZ"], nrays=5, zoom=("YZ", [-3.0, 0.0, -1.0, 1.0], 2.0))     # one number: istart only
    d = t.orthoviews_scene_(["YZ"], nrays=5, zoom=("YZ", [-3.0, 0.0, -1.0, 1.0]), istart=2)
    assert len(c["ax"][1]["obj"]) == len(d["ax"][1]["obj"]) < len(c["ax"][0]["obj"])      # only the detail starts at 2


# --- the comparer of the record tests (test_d5s10_figures._num) must see shapes -----------------------------------
@pytest.mark.skipif(bool(os.environ.get("PYDESIGN_MEASURE")),
                    reason="a measurement run: the size of a number's difference does not fail, which this test shows it does")
def test_the_comparer_compares_shapes_not_flattened_numbers():
    from test_d5s10_figures import _num
    _num([1.0, 2.0, 3.0, 4.0], np.array([1.0, 2.0, 3.0, 4.0]).reshape(4, 1).squeeze(), "row vs column", "hand")
    _num(2.0, [2.0], "scalar vs one number", "hand")
    for a, b in ((np.arange(4.0).reshape(2, 2), np.arange(4.0)),      # a matrix is not a vector
                 (np.arange(4.0).reshape(1, 4), np.arange(4.0)),
                 (np.arange(4.0).reshape(2, 2), np.arange(4.0).reshape(2, 2).T + 1e-3),
                 (np.arange(3.0), np.arange(4.0))):
        with pytest.raises(AssertionError):
            _num(a, b, "x", "hand")
    _num(np.array([[1.0, np.nan], [3.0, 4.0]]), np.array([[1.0, np.nan], [3.0, 4.0]]), "nan in place", "hand")
    with pytest.raises(AssertionError):
        _num(np.array([1.0, np.nan]), np.array([np.nan, 1.0]), "nan moved", "hand")
