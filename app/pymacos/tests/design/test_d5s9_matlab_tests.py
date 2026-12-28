"""Step D5, slice 9: MATLAB's own tests of the apertures, ported with their numbers and tolerances: `tApertureFrame.m`
and two tests of `tDesignTelescope.m` of app/mmacos/tests.

Ported: tApertureFrame test_centres_are_element_local_not_global, test_frame_matches_the_engine_construction,
test_applied_apertures_survive_a_standalone_reload, test_realized_apertures_survive_a_standalone_reload,
test_realized_apertures_pass_the_scan_edge_field, test_global_frame_numbers_would_break_the_reload (the
non-vacuity gate); tDesignTelescope test_aperture_full_field_sizes_and_centers,
test_aperture_full_field_grows_with_fov.

Left, and why: tApertureFrame test_the_layout_draws_a_realized_aperture_on_its_rays (view_layout),
test_the_envelope_counts_each_body_where_it_sits (packaging_report), test_a_detector_is_not_charged_with_its_own_
pupil_legs (check_clipping, design_report: slice S8 and later); tDesignTelescope test_realize_apertures_metric_and_
idempotent (it needs align_focal_plane, slice S8; the idempotence it states is tested against MATLAB's
stored second call in test_d5s9_apertures.py), test_view_field_map_renders_lost_fields (view_field_map).

The engine is put at each telescope's own model size by its `build`."""
import math
import os
import re
import tempfile

import numpy as np
import pytest

from d5_cases import tma_
from pymacos.design import session
from pymacos.design.telescope import Telescope

pytestmark = pytest.mark.needs_macos

MODEL = 128


def _fixture():
    """tApertureFrame's class fixture: a small tilted-fold three-mirror telescope."""
    t = Telescope(family="TMA", aperture_diameter_m=1.0, model_size=MODEL, wavelength_m=500e-9, grid_npts=21)
    t.set_base_sphere(True)
    t.add_mirror("M1", radius_m=6.4, spacing_after_m=2.9, tilt_deg=-5.6)
    t.add_mirror("M2", radius_m=0.633, spacing_after_m=2.33, tilt_deg=5.9, convex=True)
    t.add_mirror("M3", radius_m=0.583, spacing_after="derive", tilt_deg=8.0)
    t.add_focal_plane("FP")
    return t


def _pass_count(t, nE):
    n_rays, _ = t._trace_(nE)
    _pos, _dr, _opl, ok_trace, ok_pass = t._ray_info_(n_rays)
    return int(np.count_nonzero(ok_pass & ok_trace)), n_rays


@pytest.fixture
def fx():
    session.macos(MODEL)
    t = _fixture()
    t.build()
    nbase, n_rays = _pass_count(t, len(t.spec["elt"]))
    assert nbase > 0.9 * n_rays, "fixture does not trace cleanly with apertures off"
    return t, nbase


def _reload_count(t):
    """Save the deck, start the engine again, load the saved file, trace and count (the standalone reload)."""
    fd, f = tempfile.mkstemp(suffix=".in")
    os.close(fd)
    try:
        t.save(f)
        session.restart()
        m = session.engine()
        with session.quiet():
            m.load(f)
        n = int(m.num_elt())
        n_re, n_rays = _pass_count(t, n)
    finally:
        os.remove(f)
    t.build("", init=False)
    return n_re, n_rays


def test_centres_are_element_local_not_global(fx):
    t, _ = fx
    rep = t.aperture_full_field(quiet=True)
    for k, r in enumerate(rep):
        e = t.spec["elt"][k]
        v = float(np.linalg.norm(e["Vpt"]))
        if v < 1e-9:
            continue                                            # M1 is at the origin
        assert np.linalg.norm(r["center"]) < 0.25 * v, (r["name"], np.linalg.norm(r["center"]), v)


def test_frame_matches_the_engine_construction(fx):
    t, _ = fx
    for e in t.spec["elt"]:
        psi = np.asarray(e["psi"], dtype=float)
        xo, yo, zo = t.obs_frame_(psi)
        zr = psi / np.linalg.norm(psi)
        seed = np.array([zr[2], zr[0], zr[1]])                  # iosub.inc ChkDf2 default
        yr = np.cross(zr, seed)
        yr = yr / np.linalg.norm(yr)
        xr = np.cross(yr, zr)
        assert abs(np.linalg.norm(xo) - 1) < 1e-12 and abs(np.linalg.norm(yo) - 1) < 1e-12
        assert abs(xo @ yo) < 1e-12
        assert np.allclose(zo, zr, rtol=0, atol=1e-12)
        assert np.allclose(np.cross(xo, yo), zo, rtol=0, atol=1e-12)
        assert np.allclose(yo, yr, rtol=0, atol=1e-12)
        assert np.allclose(xo, xr, rtol=0, atol=1e-12)


def test_applied_apertures_survive_a_standalone_reload(fx):
    t, nbase = fx
    t.apply_full_field_apertures(margin=0.10, quiet=True, skip=["FP"])
    n_in, _ = _pass_count(t, len(t.spec["elt"]))
    assert n_in > 0.98 * nbase, "apertures clip the beam in session"
    n_re, n_rays = _reload_count(t)
    assert n_re > 0.98 * nbase, "the SAVED deck lost the beam: %d/%d rays pass on reload against %d" \
        % (n_re, n_rays, nbase)


def test_realized_apertures_survive_a_standalone_reload(fx):
    t, nbase = fx
    t.realize_apertures(margin=0.10, quiet=True)
    n_in, _ = _pass_count(t, len(t.spec["elt"]))
    assert n_in > 0.9 * nbase, "realized apertures clip the beam in session"
    n_re, n_rays = _reload_count(t)
    assert n_re == n_in, "the saved deck must trace as the session does (the frame round trip)"
    assert n_re > 0.9 * nbase
    t.clear_realized_apertures()


def test_realized_apertures_pass_the_scan_edge_field():
    session.macos(MODEL)
    t2 = Telescope(family="RC", aperture_diameter_m=1.0, primary_fnum=2.0, system_fnum=10.0, BFD_m=0.30,
                   wavelength_m=633e-9, model_size=MODEL)
    fov = np.linspace(0, 4.0, 7)                                # arcmin, +y
    F = np.column_stack([np.zeros(fov.size), (math.pi / 180) * (fov / 60)])
    t2.set_field_points(F)
    t2.build()
    nE = len(t2.spec["elt"])
    n_off = []
    for j in range(F.shape[0]):
        t2.trace_at_field(F[j])
        n_off.append(_pass_count(t2, nE)[0])
    assert min(n_off) > 0, "fixture loses a scan field with apertures off"
    t2.realize_apertures(fields=F, margin=0.05, quiet=True)
    for j in range(F.shape[0]):
        t2.trace_at_field(F[j])
        n, _ = _pass_count(t2, nE)
        assert n >= 0.98 * n_off[j], "field %.2f arcmin: %d rays pass against %d" % (fov[j], n, n_off[j])


def test_global_frame_numbers_would_break_the_reload(fx):
    """NON-VACUITY (tApertureFrame): patch each ApVec centre of the emitted deck to the global x, y beam centre,
    which is what the old code returned, then reload: the beam is lost."""
    t, nbase = fx
    nE = len(t.spec["elt"])
    t.apply_full_field_apertures(margin=0.10, quiet=True, skip=["FP"])
    fd, f = tempfile.mkstemp(suffix=".in")
    os.close(fd)
    try:
        t.save(f)
        t._trace_(nE)
        m = session.engine()
        with session.quiet():
            b = m.draw_rays("XY", 0, nE)
        gc = np.full((nE, 2), np.nan)
        for k in range(1, nE + 1):
            msk = np.asarray(b["elt"]) == k
            if not msk.any():
                continue
            U, V = np.asarray(b["U"])[msk], np.asarray(b["V"])[msk]
            gc[k - 1] = [(U.min() + U.max()) / 2, (V.min() + V.max()) / 2]
        assert np.nanmax(np.abs(gc[:, 1])) > 0.5, "fixture has no element far enough off axis to discriminate"
        txt = open(f).read()
        parts = re.split(r"(?m)^(\s*iElt=)", txt)               # [head, sep, body, sep, body ...]
        for i in range(1, len(parts), 2):
            k = (i - 1) // 2
            if k >= nE or not np.all(np.isfinite(gc[k])):
                continue
            parts[i + 1] = re.sub(r"(ApVec=\s*)(\S+)(\s+)(\S+)(\s+)(\S+)",
                                  lambda mt: "%s%s%s%.16E%s%.16E" % (mt.group(1), mt.group(2), mt.group(3),
                                                                      gc[k, 0], mt.group(5), gc[k, 1]),
                                  parts[i + 1], count=1)
        with open(f, "w") as fh:
            fh.write("".join(parts))
        session.restart()
        with session.quiet():
            m.load(f)
        n_re, _ = _pass_count(t, int(m.num_elt()))
    finally:
        os.remove(f)
    assert n_re < 0.5 * nbase, "the global-XY centres did NOT break the reload: this gate is vacuous"
    t.build("", init=False)
    t.clear_realized_apertures()


# ---- tDesignTelescope.m -------------------------------------------------------------------------------------------
def test_aperture_full_field_sizes_and_centers():
    session.macos(MODEL)
    dy = 0.03
    t = tma_()
    t.set_aperture_decenter(dy)
    t.build()
    rep = t.aperture_full_field(quiet=True)
    assert len(rep) == 4, "one entry per element"
    assert all(r["radius"] > 0 for r in rep) and all(math.isfinite(r["radius"]) for r in rep)
    assert abs(rep[0]["center"][1] - dy) <= 0.02, "M1 aperture center not tracking the decenter"


def test_aperture_full_field_grows_with_fov():
    session.macos(MODEL)
    t = tma_()
    t.set_field_bias(2.0)
    t.build()
    d = math.pi / 180
    r1 = t.aperture_full_field(fields=[[0.0, d * (2 / 60)]], quiet=True)
    wide = [[0.0, d * (0 / 60)], [0.0, d * (4 / 60)], [d * (2 / 60), d * (2 / 60)], [d * (-2 / 60), d * (2 / 60)]]
    r2 = t.aperture_full_field(fields=wide, quiet=True)
    assert r2[-1]["radius"] >= r1[-1]["radius"], "FP aperture should not shrink with a wider field set"
