"""Field-zone Zernike normalization radii (step D6, part H1): the port of `field_zone_lmon.m` of the MATLAB design
library (`app/mmacos/design/src/`).  The engine calls MATLAB makes (`macos.trace`, `macos.get_ray_info`) are the
functions of the binding `pymacos.macos`, reached through `pymacos.design.session`, inside `session.quiet()`.  Element
numbers are MATLAB's (1-based); lengths are metres, field offsets radians."""
import math

import numpy as np

from . import session
from .errors import DesignError
from .telescope.mlinalg import norm3
from .mlab import rowsum
from .telescope.trace import _fields_nx2


def field_zone_lmon(t, elts, F=None, *, margin=1.05):
    """FIELD_ZONE_LMON (field_zone_lmon.m): per-mirror field-zone Zernike normalization radii.

    `lz = field_zone_lmon(t, elts, F)` measures, for each mirror in `elts` (MATLAB's element numbers, integers
    above 0), the FIELD-ZONE radius: the radius of the pooled ray-footprint cloud over the field set `F` -- the
    beam footprint PLUS the chief-ray field walk.  This is the lMon the sphere+Zernike solve doctrine fixes ONCE
    before the first freeform solve (a body-radius lMon gives ill-conditioned coefficient pairs, a centre-footprint
    one stalls field solves).  Pass the SAME lz to every `optimize_freeform` stage.

    `t` a built Telescope (its Rx loaded in-session); `F` (nf x 2) `[thx thy]` field offsets in RADIANS, as
    `Telescope.trace_at_field` takes them (default none: footprint only); the on-axis point is ALWAYS included.
    Keyword-only: `margin` (default 1.05, above 0) scales the measured radius.  Returns `lz`, a 1-D array of
    `len(elts)` radii in metres, ready for `optimize_freeform(..., lmon=lz)`.  `DesignError`
    'macos:design:field_zone_lmon:norays' when no ray survives at an element.  The nominal field is restored."""
    a = np.asarray(elts, dtype=float)
    # `elts (1,:)`: MATLAB's `arguments` block makes a column vector a row; two rows and two columns or more are refused
    if a.ndim > 2 or (a.ndim == 2 and min(a.shape) != 1 and a.size > 0):
        raise DesignError("MATLAB:validation:IncompatibleSize", "elts must be 1 x n.")
    a = a.reshape(-1)
    if not bool(np.all(np.isfinite(a) & (a == np.floor(a)))):
        raise DesignError("MATLAB:validators:mustBeInteger", "elts must be integer-valued.")
    if not bool(np.all(a > 0)):
        raise DesignError("MATLAB:validators:mustBePositive", "elts must be positive.")
    elts = [int(v) for v in a]
    F = _fields_nx2(np.zeros((0, 2)) if F is None else F, "F")
    mg = np.asarray(margin)
    if mg.dtype.kind not in "biuf" or mg.size != 1:
        raise DesignError("MATLAB:validation:IncompatibleSize", "margin must be a scalar.")
    margin = float(mg.reshape(-1)[0])
    if not (margin > 0):
        raise DesignError("MATLAB:validators:mustBePositive", "margin must be positive.")

    fields = np.vstack([np.zeros((1, 2)), F])
    m = session.engine()
    P = [[] for _ in elts]
    for i in range(fields.shape[0]):
        if bool(np.any(np.abs(fields[i]) > 1e-15)):
            t.trace_at_field(fields[i])
        else:
            t.trace_at_field(None)
        for j, ej in enumerate(elts):
            with session.quiet():
                _rms, n_rays, _n_pts = m.trace_rays(ej)
                pos, _dr, _opl, ok_trace, ok_pass = m.getRayInfo(int(n_rays))
            keep = np.asarray(ok_pass, dtype=bool).reshape(-1) & np.asarray(ok_trace, dtype=bool).reshape(-1)
            P[j].append(np.asarray(pos, dtype=float)[:, keep])
    t.trace_at_field(None)                                       # restore the nominal field
    lz = np.zeros(len(elts))
    for j, ej in enumerate(elts):
        Pj = np.hstack(P[j]) if len(P[j]) > 0 else np.zeros((3, 0))
        if Pj.shape[1] == 0:
            raise DesignError("macos:design:field_zone_lmon:norays",
                              "no surviving rays at elt %d over the field set" % ej)
        n = Pj.shape[1]
        c = np.array([rowsum(Pj[r]) / n for r in range(3)])      # MATLAB's mean(P, 2): mlab.rowsum
        d = Pj - c.reshape(3, 1)
        lz[j] = margin * max(norm3(d[:, q]) for q in range(n))
    return lz
