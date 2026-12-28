"""The staged conic-TMA design recipe.  Port of `design/src/tma_conic_recipe.m` of the MATLAB library.  Lengths in
metres, wavelength in metres, field angles in radians, wavefront errors in waves."""
import math

import numpy as np

from .errors import DesignError
from .fields import field_ring
from .telescope import Telescope


def _scalar_(x, name):
    """A `(1,1) double`."""
    a = np.asarray(x, dtype=float)
    if a.size != 1:
        raise DesignError("MATLAB:validation:IncompatibleSize", "%s must be a scalar (1x1)." % name)
    return float(a.reshape(-1)[0])


def _row_(x, n, name):
    """A `(1,n) double`: n numbers (a flat sequence, 1 x n or n x 1 array)."""
    a = np.asarray(x, dtype=float)
    if a.size != n or a.ndim > 2 or (a.ndim == 2 and min(a.shape) != 1):
        raise DesignError("MATLAB:validation:IncompatibleSize", "%s must be 1 x %d." % (name, n))
    return a.reshape(-1)


def tma_conic_recipe(*, D=6.605, R=(15.879722, 1.778913, 3.016227), spacings=(7.169041556, 7.965313479),
                     lambda_=None, lam=None, model=256, grid_npts=41, section=False, fields=None, max_iters=150,
                     **kw):
    """The staged conic-TMA design recipe, both families (MATLAB `tma_conic_recipe`, tma_conic_recipe.m).

    Builds and optimizes a convex-secondary Korsch TMA (j18mono geometry by default) through the validated stage
    sequence, for either basic design family: CENTERED (`section=False`), the classical on-axis anastigmat
    (rotational symmetry intact, so three conics null spherical, coma AND astigmatism about the axis; price: the
    central obscuration) or SECTION (`section=True`), the unobscured eccentric-pupil off-axis section of the same
    parent (price: field-dependent, binodal astigmatism the balance can only partially trade).

    Stages: build, on-axis conic optimize, [set_offaxis('all'), axial radius+conic refigure]* (section only),
    multi-field balance (tip/tilt/dy + radius+conic) over the given field set.

    Keyword options (MATLAB's name-value pairs; `lambda` is a Python keyword, so pass it as `lambda_=`, as
    `wfe_field_diag` takes it; `lam=` and `**{'lambda': ...}` are two more spellings of it, and giving two of the
    three is a TypeError): `D` aperture diameter, m (6.605); `R` |radii| of M1 M2 M3, m; `spacings` [M1->M2,
    M2->M3], m; `lambda` wavelength, m (1e-6); `model` MACOS model size (256); `grid_npts` source grid (41);
    `section`; `fields` Kx2 (thx, thy) OFF-axis balance set, rad (default `field_ring(1.0, units='arcmin')`);
    `max_iters` CALIB cap per optimize (150).

    Returns `(t, res)`: the optimized Telescope and a dict `wfe_axial` (on-axis RMS WFE after the axial stages,
    waves), `wfe_worst` (worst balanced field, waves), `wfe_fields` (per-field balanced WFE, waves, 1-D),
    `decenter` (section decenter, m; 0 for centered), `conics` (final [K1 K2 K3], 1-D)."""
    given = [v is not None for v in (lambda_, lam)] + ["lambda" in kw]
    if sum(given) > 1:
        raise TypeError("lambda given twice (lambda_, lam and 'lambda' are one option)")
    if "lambda" in kw:
        lam = kw.pop("lambda")
    if lambda_ is not None:
        lam = lambda_
    if kw:
        raise TypeError("unexpected option(s): %s" % ", ".join(sorted(kw)))
    D = _scalar_(D, "D")
    R = _row_(R, 3, "R")
    spacings = _row_(spacings, 2, "spacings")
    lam = 1.0e-6 if lam is None else _scalar_(lam, "lambda")
    model = _scalar_(model, "model")
    grid_npts = _scalar_(grid_npts, "grid_npts")
    section = bool(np.asarray(section).reshape(-1)[0]) if np.size(section) == 1 else _bad_logical_()
    if fields is None:
        fields = field_ring(1.0, units="arcmin")
    fields = np.asarray(fields, dtype=float)
    if fields.size == 0:
        fields = np.zeros((0, 2))
    elif fields.ndim == 1 and fields.size == 2:
        fields = fields.reshape(1, 2)
    if fields.ndim != 2 or fields.shape[1] != 2:
        raise DesignError("MATLAB:validation:IncompatibleSize", "fields must be N x 2.")
    max_iters = _scalar_(max_iters, "max_iters")

    t = Telescope(family="TMA", aperture_diameter_m=D, model_size=model, wavelength_m=lam, grid_npts=grid_npts)
    t.add_mirror("M1", radius_m=R[0], spacing_after_m=spacings[0])
    t.add_mirror("M2", radius_m=R[1], spacing_after_m=spacings[1], convex=True)
    t.add_mirror("M3", radius_m=R[2], spacing_after="derive")
    t.add_focal_plane("FP")
    t.build()

    # on-axis conic optimize (small field keeps the solve well-posed)
    t.optimize(fields_arcmin=[0.5, 1.0], dofs=[0, 0, 0, 0, 0, 0, 0, 1], max_iters=max_iters)

    dy = 0.0
    if section:
        dy = t.set_offaxis("all")
        t.optimize(fields_arcmin=[], dofs=[0, 0, 0, 0, 0, 0, 1, 1], max_iters=max_iters)
        t.set_offaxis("none")
    _w, _m, rax = t.wavefront()                    # exit pupil's sphere, tilt out
    wfe_ax = rax / lam                             # (the focal plane until 2026-11-27)

    # multi-field balance over the given field set; 'hold_image': the balance frees tilts, a decenter and the
    # radii; the pupil merit alone would trade the plate scale for wavefront (f/20.1 in, f/25.2 out on the
    # centered j18, 2026-11-27).
    rb = t.optimize(fields=fields, dofs=[1, 1, 0, 0, 1, 0, 1, 1], max_iters=max_iters, hold_image=True)
    if section:
        t.set_offaxis("none")

    elt = t.spec["elt"]
    wfe_after = np.asarray(rb["wfe_after"], dtype=float).reshape(-1)
    res = {"wfe_axial": wfe_ax,
           "wfe_worst": _max_(wfe_after) / lam,
           "wfe_fields": wfe_after / lam,
           "decenter": float(dy),
           "conics": np.array([elt[0]["Kc"], elt[1]["Kc"], elt[2]["Kc"]], dtype=float)}
    return t, res


def _bad_logical_():
    raise DesignError("MATLAB:validation:IncompatibleSize", "section must be a scalar (1x1).")


def _max_(x):
    """MATLAB `max(x)` of a vector: the largest element, NaNs skipped (NaN if all are NaN or x is empty)."""
    ok = x[~np.isnan(x)]
    return float(np.max(ok)) if ok.size else math.nan
