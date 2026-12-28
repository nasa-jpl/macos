"""Port of +macos/+design/assert_draw_frame_global.m: refuse to read `draw_rays`' U and V as global x, y, z unless
the deck's source frame is the global frame.  Generic: no telescope in it.

`draw_rays` projects each crossing onto the source / ray-grid basis, not the global one: plane 'XY' gives U along
xGrid and V along yGrid, 'XZ' gives U along zGrid and V along xGrid, 'YZ' gives U along zGrid and V along yGrid.  A
deck whose xGrid is (-1, 0, 0) (a heritage deck) would be read mirrored.  The test is on orientation (dot > 0.99,
about 8.1 degrees), not on equality: the engine re-derives the grid frame from the chief ray's direction, so a
field point tilts it.  An axis whose vector is still all zero (nothing traced yet) is skipped."""
import math

import numpy as np

from . import session
from .errors import DesignError


def assert_draw_frame_global(plane, caller):
    """Raise `DesignError('macos:design:drawFrame:plane')` for a plane that is not YZ, XZ or XY, and
    `DesignError('macos:design:drawFrame:notGlobal')` when the source frame's axes that `draw_rays` uses for U and V
    are not the global ones.  `caller` names the caller in the message."""
    with session.quiet():
        x_dir, y_dir, z_dir = session.engine().src_csys()
    xd = np.asarray(x_dir, dtype=float).reshape(-1)
    yd = np.asarray(y_dir, dtype=float).reshape(-1)
    zd = np.asarray(z_dir, dtype=float).reshape(-1)
    key = str(plane).upper()
    if key == "XY":
        uv = (xd, 1, yd, 2)
    elif key == "XZ":
        uv = (zd, 3, xd, 1)
    elif key == "YZ":
        uv = (zd, 3, yd, 2)
    else:
        raise DesignError("macos:design:drawFrame:plane", "plane must be YZ, XZ or XY (got %s)." % plane)
    axn = "XYZ"
    uvn = "UV"
    for q in (1, 3):
        v = uv[q - 1]
        c = uv[q]                                                 # MATLAB's 1-based axis number
        nm = uvn[(q + 1) // 2 - 1]
        want = np.zeros(3)
        want[c - 1] = 1.0
        n = math.hypot(float(v[0]), float(v[1]), float(v[2]))      # MATLAB's norm of a 3-vector
        if n < 1e-9:
            continue                                              # not populated yet: skipped
        u = v / n
        dt = float(u[0] * want[0] + u[1] * want[1] + u[2] * want[2])
        if dt < 0.99:
            ang = math.degrees(math.acos(max(-1.0, min(1.0, dt))))
            raise DesignError(
                "macos:design:drawFrame:notGlobal",
                ("%s reads macos.draw_rays' %s axis as global %s, but this deck's source frame is not the global "
                 "frame:\n"
                 "  draw '%s' %s-axis = [%+.6g %+.6g %+.6g], expected [%+.6g %+.6g %+.6g] (%.2f deg off)\n"
                 "  (xGrid=[%+.6g %+.6g %+.6g]  yGrid=[%+.6g %+.6g %+.6g]  zGrid=[%+.6g %+.6g %+.6g])\n"
                 "draw_rays projects onto the SOURCE/RAY-GRID basis, not the global one, so U/V would be silently "
                 "mirrored here.  Heritage/SegMirMaker decks and macos.design.segment_rx output carry "
                 "xGrid=(-1,0,0).  Use macos.draw_rays3d (global x,y,z) instead.")
                % ((caller, nm, axn[c - 1], key, nm, v[0], v[1], v[2], want[0], want[1], want[2], ang)
                   + tuple(xd) + tuple(yd) + tuple(zd)))
