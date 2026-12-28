"""Step B42: the twelve tests MATLAB's library gained with its 22 small fixes (2026-12-27), as Python tests.

Each test makes the calls of the MATLAB test of the same name and holds the same thing: the same error identifier,
the same warning identifier, the same state.  The tests that need the engine are marked `needs_macos` and start it
as the neighbouring D5 and D7 tests do.  Where a MATLAB test is in tDesignTelescope.m, tDesignAfocal.m,
tDesignOptimize.m or tWavefrontAtPupil.m is said in each docstring."""
import warnings

import numpy as np
import pytest

from d7_cases import E5
from pymacos.design import session
from pymacos.design.errors import DesignError, DesignWarning
from pymacos.design.system import System
from pymacos.design.telescope import Telescope

PFX = "macos:design:Telescope:"
RC = dict(family="RC", aperture_diameter_m=1.0, primary_fnum=2.0, system_fnum=10.0, BFD_m=0.30,
          wavelength_m=633e-9, model_size=128)


def _rc():
    return Telescope(**RC)


def _tma():
    """tDesignTelescope make_tma_: the standard 3-mirror TMA, not resolved."""
    t = Telescope(family="TMA", aperture_diameter_m=1.0, model_size=128, grid_npts=21)
    t.add_mirror("M1", radius_m=8.0, spacing_after_m=3.0)
    t.add_mirror("M2", radius_m=2.0, spacing_after_m=4.5)
    t.add_mirror("M3", radius_m=4.0, spacing_after="derive")
    return t


def _ident(f):
    with pytest.raises(DesignError) as e:
        f()
    return e.value.identifier


def _warnings(f):
    """The DesignWarnings f() raises: [(identifier, text)]."""
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        f()
    return [(x.message.identifier, str(x.message)) for x in w if isinstance(x.message, DesignWarning)]


def _any_warnings(f):
    """Every warning f() raises, of any kind (MATLAB's verifyWarningFree looks at all of them): [text]."""
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        f()
    return ["%s: %s" % (type(x.message).__name__, x.message) for x in w]


# ---- tDesignAfocal -------------------------------------------------------------------------------------------------
def test_a_tilted_mirror_with_an_exit_reference_is_refused(capsys):
    """The tilted-fold layout used to ignore the exit reference and end on a focal plane without a word."""
    t = Telescope(family="tma", aperture_diameter_m=1.0, wavelength_m=1e-6, grid_npts=21, model_size=256)
    t.add_mirror("M1", radius_m=4.0, spacing_after_m=1.6, conic=-1, tilt_deg=2)
    t.add_mirror("M2", radius_m=0.8, spacing_after_m=1.0, conic=-1, convex=True)
    t.add_mirror("M3", radius_m=4.0, spacing_after="derive", conic=0)
    t.add_exit_reference("ColdStop", dist_m=1.0)
    assert _ident(lambda: t.describe()) == PFX + "nmirror:afocalTilt"          # describe resolves the layout
    assert len(t.spec["elt"]) == 0                                              # and stored nothing
    # the same train without the tilt resolves (the refusal is the tilt's, not the train's)
    t2 = Telescope(family="tma", aperture_diameter_m=1.0, wavelength_m=1e-6, grid_npts=21, model_size=256)
    t2.add_mirror("M1", radius_m=4.0, spacing_after_m=1.6, conic=-1)
    t2.add_mirror("M2", radius_m=0.8, spacing_after_m=1.0, conic=-1, convex=True)
    t2.add_mirror("M3", radius_m=4.0, spacing_after="derive", conic=0)
    t2.add_exit_reference("ColdStop", dist_m=1.0)
    t2.describe()
    assert t2.spec["elt"][-1]["kind"] == "Reference"


# ---- tDesignOptimize -----------------------------------------------------------------------------------------------
@pytest.mark.needs_macos
def test_variable_with_no_unit_is_bare_si():
    """A variable declared with no unit evaluates, to exactly what 'm' and '' give."""
    s = System.from_rx(E5, model_size=128)
    s.vary(2, "Tz")
    a = s.evaluate(1e-4)["merit"]
    s.clear_vars()
    s.vary(2, "Tz", unit="m")
    b = s.evaluate(1e-4)["merit"]
    s.clear_vars()
    s.vary(2, "Tz", unit="")
    c = s.evaluate(1e-4)["merit"]
    assert a == b
    assert c == b
    assert b != s.evaluate(0)["merit"], "the poke must move the merit, or the test says nothing"


# ---- tDesignTelescope ----------------------------------------------------------------------------------------------
def test_set_base_sphere_refuses_a_two_mirror_family():
    t = _rc()
    assert _ident(lambda: t.set_base_sphere(True)) == PFX + "set_base_sphere:family"
    assert "base_sphere" not in t.spec                                          # nothing was stored


def test_an_n_mirror_family_warns_of_two_mirror_options():
    """A value given for system_fnum, primary_fnum or BFD is not used by an N-mirror family: say so, naming it.
    Nothing given: no warning."""
    w = _warnings(lambda: Telescope(family="TMA", aperture_diameter_m=1.0, system_fnum=20.0, model_size=128))
    assert [i for i, _ in w] == [PFX + "ignoredOption"]
    assert "system_fnum" in w[0][1]
    w = _warnings(lambda: Telescope(family="TMA", aperture_diameter_m=1.0, BFD_mm=300, model_size=128))
    assert [i for i, _ in w] == [PFX + "ignoredOption"]
    assert "BFD_mm" in w[0][1]
    w = _warnings(lambda: Telescope(family="TMA", aperture_diameter_m=1.0, primary_fnum=2.0, BFD_m=0.3,
                                    model_size=128))
    assert [i for i, _ in w] == [PFX + "ignoredOption"] * 2                      # one warning for each value given
    assert "primary_fnum" in w[0][1] and "BFD_m" in w[1][1]
    assert _any_warnings(lambda: Telescope(family="TMA", aperture_diameter_m=1.0, model_size=128)) == []
    # a two-mirror family uses all of them: no warning
    assert _any_warnings(lambda: _rc()) == []


def test_set_bandwidth_refuses_an_empty_list():
    """An empty list used to fail with an index error at wvl(1); the validator refuses it by its own identifier,
    before anything is stored."""
    t = _rc()
    before = t.spec
    assert _ident(lambda: t.set_bandwidth(np.zeros(0))) == "MATLAB:validators:mustBeNonempty"
    assert t.spec["wavelength"] == before["wavelength"] and "bandwidth" not in t.spec


def test_a_refused_fold_leaves_no_layout_stored():
    """A fold that errors must not leave the UNFOLDED layout stored, or the next build would load it without a
    word."""
    t = _tma()
    t.add_focal_plane("FP")
    t.add_fold("FM", after="M2", dist_m=99)
    assert _ident(lambda: t.build()) == PFX + "fold:dist"
    assert len(t.spec["elt"]) == 0, "the unfolded layout was stored"
    assert _ident(lambda: t.build()) == PFX + "fold:dist"                       # and it refuses again


@pytest.mark.needs_macos
def test_set_freeform_refuses_a_flat_surface():
    """A flat fold mirror is emitted as Surface= Flat, which cannot carry a Zernike block."""
    session.macos(128)
    t = _tma()
    t.add_focal_plane("FP")
    t.add_fold("FM", after="M2", dist_m=2.0)
    t.build()
    names = [e["name"] for e in t.spec["elt"]]
    assert "FM" in names, "fixture: the fold element"
    k = names.index("FM") + 1                                                   # MATLAB's number
    assert _ident(lambda: t.set_freeform(k, [5], [1e-8])) == PFX + "freeform:flat"
    assert t.spec["elt"][k - 1]["freeform"] is None


@pytest.mark.needs_macos
def test_add_pupil_resolves_the_layout_and_refuses_a_second_pair():
    """add_pupil on a telescope never built resolves the layout first; a second add_pupil would insert a second
    pair: refused."""
    session.macos(128)
    t = _tma()
    t.add_focal_plane("FP")
    assert len(t.spec["elt"]) == 0, "fixture: layout not resolved yet"
    t.add_pupil()
    assert len(t.spec["elt"]) == 6, "M1 M2 M3 + the pupil pair + the detector"
    assert t.spec["pupil"]
    assert _ident(lambda: t.add_pupil()) == PFX + "add_pupil:exists"
    assert len(t.spec["elt"]) == 6, "a refused add_pupil must leave the design alone"
    # a setter that empties the layout leaves spec.pupil behind; after the rebuild the pair is gone from the
    # layout, and add_pupil is accepted again
    t.add_fold("FM", after="M2", dist_m=2.0)
    t.build()
    assert len(t.spec["elt"]) == 5, "M1 M2 FM M3 FP: the rebuilt layout has no pupil pair"
    t.add_pupil()
    assert len(t.spec["elt"]) == 7, "the pair is inserted again"


@pytest.mark.needs_macos
def test_align_focal_plane_refuses_fields_on_one_line():
    """Fields that, with the center anchor, all lie on one line cannot identify the tilt: refused before any
    trace."""
    session.macos(128)
    t = _tma()
    t.add_focal_plane("FP")
    t.build()
    before = t.spec["elt"][-1]["psi"].copy()
    r = 0.25 * np.pi / 180 / 60
    assert _ident(lambda: t.align_focal_plane(fields=[[r, 0], [-r, 0]])) == PFX + "align_fp:fieldsCollinear"
    assert _ident(lambda: t.align_focal_plane(fields=[[r, r], [-r, -r]])) == PFX + "align_fp:fieldsCollinear"
    assert np.array_equal(t.spec["elt"][-1]["psi"], before)                     # the detector was not turned
    # three fields, not on one line: accepted (the refusal is the collinearity, not the count)
    t.align_focal_plane(fields=[[r, 0], [0, r]])


@pytest.mark.needs_macos
def test_set_offaxis_names_a_list_in_its_no_clearance_warning():
    """A list of names, and a max_dist too small to clear: the warning joins the names."""
    session.macos(128)
    t = _rc()
    t.build()
    w = _warnings(lambda: t.set_offaxis(["M1", "M2"], max_dist=0.01))
    assert PFX + "offaxis:noclear" in [i for i, _ in w]
    assert any(i == PFX + "offaxis:noclear" and text.startswith("M1, M2 does not clear by ") for i, text in w)


# ---- tWavefrontAtPupil ---------------------------------------------------------------------------------------------
def _tma41():
    t = Telescope(family="TMA", aperture_diameter_m=1.0, model_size=128, grid_npts=41)
    t.add_mirror("M1", radius_m=8.0, spacing_after_m=3.0)
    t.add_mirror("M2", radius_m=2.0, spacing_after_m=4.5)
    t.add_mirror("M3", radius_m=4.0, spacing_after="derive")
    t.build()
    return t


@pytest.mark.needs_macos
def test_image_points_resolves_an_unbuilt_layout():
    """image_points on a telescope never built counts its elements after resolving the layout."""
    session.macos(128)
    t0 = _tma41()
    nE = len(t0.spec["elt"])
    T0 = t0.image_points([[0, 0]])
    t = Telescope(family="TMA", aperture_diameter_m=1.0, model_size=128, grid_npts=41)
    t.add_mirror("M1", radius_m=8.0, spacing_after_m=3.0)
    t.add_mirror("M2", radius_m=2.0, spacing_after_m=4.5)
    t.add_mirror("M3", radius_m=4.0, spacing_after="derive")
    assert len(t.spec["elt"]) == 0, "fixture: layout not resolved yet"
    T = t.image_points([[0, 0]])
    assert len(t.spec["elt"]) == nE
    assert np.all(np.isfinite(T)), "the chief ray must land on the detector"
    assert np.max(np.abs(T - T0)) <= 1e-12, "the same design, built or not, lands in the same place"


@pytest.mark.needs_macos
def test_hold_image_true_with_fpa_dofs_is_refused():
    """The image targets would pin the detector that is being solved for: said true, it is an error (not said, it
    is only declined)."""
    session.macos(128)
    f = [0.0, (np.pi / 180) * (2.4 / 60)]
    t = _tma41()
    assert _ident(lambda: t.optimize(fields=[f], max_iters=3, hold_image=True,
                                     fpa_dofs=[[0, 0, 0, 0, 0, 1, 0, 0]])) == PFX + "holdImage"
