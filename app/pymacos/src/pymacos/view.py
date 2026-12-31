"""Layout viewers: the Python port of the MATLAB ``macos.view_rx`` and ``macos.view_std``.

The loaded prescription is drawn as solid bodies (mirrors as thin sag-following shells, glass
as joined solids or cross-sections, passive elements as outlines), a sparse traced ray bundle,
element labels, and the metrology beams if the prescription declares any.

Two layers:

``scene(**opts)``
    Numbers only, no graphics.  Everything ``view_rx.m`` does up to its drawing calls; returns a
    dict whose ``objs`` is the list of plain dicts MATLAB creates, in MATLAB's order::

        {"type": "patch", "V": (n, 3), "F": [index lists, 0-based], "face": rgb | "none",
         "face_alpha", "edge": rgb | "none", "edge_alpha", "lw"}
        {"type": "line",  "P": (n, 3) (NaN rows break the line), "color": rgb, "alpha", "lw",
         "ls": "-" | "--" | "none", "marker", "msize", "mface"}
        {"type": "text",  "pos": (3,), "str", "color", "size"}

    plus ``title``, ``n_elt``, ``n_rays_drawn``, ``n_met_beams``, ``view``.  Coordinates are global,
    in the prescription's base units.

``render(scene, ax, view)`` / ``view_rx(**opts)`` / ``view_std(**opts)``
    Matplotlib drawing by an orthographic projection of the module's own (``camera``) and a
    painter's algorithm (every face, every line segment and every text is one item, drawn from
    the farthest to the nearest).  mplot3d is not used: it sorts whole collections by depth.

``view_check(names=())``
    Numbers only: tests each drawn outline against the traced rays (the port of ``view_check.m``).

Aperture type codes (``elt_info``'s ``ap_type``, as ``get_elt_info.m`` states them): 0 None, 1 Circular,
2 Rectangular, 3 Tapered_Circular, 4 Elliptical, 5 Tapered_Elliptical, 6 Hexagonal, 7 Polygonal,
8 Tapered_Polygonal, 9 SunBlades.

Numbering.  Element numbers given to the engine are 1-based; the ray history's slot 0 is the
source plane and slot k is element k.  Ray indices inside this module are 0-based.

Engine side effects.  ``scene`` (and so ``view_rx`` / ``view_std``) TRACES: it runs one trace to
every element and one full trace with the ray history on, and leaves the history off, as MATLAB
does.  The trace is marked modified (``modify()``) by every ``ray_hist`` call.  Positions and
sizes are the prescription's base units.

Departure from MATLAB: the ray bundle's orientation.  ``pick_bundle_`` takes the pupil's axes from an
SVD of the source-plane rays; for a round pupil the two leading singular values are equal, so the
orientation of the axes in the pupil plane is rounding noise (in MATLAB as in numpy), and MATLAB's own
picture would differ between machines.  Python does not imitate the noise: the axes are fixed by a rule
(see ``pick_bundle_``), or given with ``bundle_basis=(u1, u2)``; with MATLAB's own basis every object
equals MATLAB's.

Departure from MATLAB: ties.  The nearest-ray pick (``pick_bundle_``, for every target and for the chief
ray) treats values within 1e-9 relative of the minimum as equal and takes the first; MATLAB's ``min`` decides
such ties by rounding.

Projection.  A camera is ``right``, ``up``, ``fwd``; ``up`` need not be perpendicular to ``fwd``
(MATLAB's CameraUpVector is not), so the screen axes are ``u = up - (up . fwd) fwd`` normalized and
``right = fwd x u``, with screen x = ``right . p``, screen y = ``u . p`` and depth = ``fwd . p``
(``screen_axes``).  ``right x u = -fwd``.

Arrays keep MATLAB's orientation internally (3 x N points), so each function reads like its
MATLAB original; only the objects returned in ``objs`` use (n, 3).
"""
from __future__ import annotations

import math
import warnings

import numpy as np
import scipy.linalg
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.figure import Figure

from . import macos as _macos

__all__ = ['scene', 'render', 'view_rx', 'view_std', 'std_scene', 'view_check', 'OutlineReplaced', 'camera',
           'paint_order', 'screen_axes', 'scene_size']


class OutlineReplaced(UserWarning):
    """view_rx.m 232-244 (``macos:view_rx:outlineReplaced``): an element's declared outline lies off its
    surface and the ray footprint hull is drawn in its place."""


# MATLAB warns every time.  Python's default filter shows a warning from one code line once, so a second deck with
# a replaced outline would be drawn with no warning and view_std would not warn once a panel.  append=True leaves a
# user's own filters in front.
warnings.simplefilter('always', OutlineReplaced, append=True)

_EPS = float(np.finfo(float).eps)

# view_rx.m 177-179: element classes
_SOLID_M = ("Reflector", "Segment", "NSReflector", "Grating", "RfPolarizer")
# the element types the engine does not evaluate at (a trace cannot end on one)
_NO_TRACE = ("Segment", "NSRefractor", "NSReflector")
_GLASS = ("Refractor", "NSRefractor", "TrGrating", "TrPolarizer",
          "CGHNullPlate", "DoeTrGrating", "LensArray", "HOE")

_DEFAULTS = dict(
    bundle='rings', nrings=3, nspokes=8, nrays=25, bodies='solid', glass='solid',
    section_up=(0.0, 1.0, 0.0), thick_frac=1.0 / 25.0, ray_color=(0.0, 0.62, 0.10),
    vignetted_color=(0.85, 0.25, 0.20), xtra_hist=(), xtra_color=None, show='beam+met',
    elts=(), hide=(), returns=False, labels=True, met=True, ax=None, view=(-35.0, 18.0),
    title='', save='', visible=True, bundle_basis=None, label_by='number', names=(), geometry=False)
_CHOICES = dict(bundle=('rings', 'rim', 'fans'), bodies=('solid', 'outline', 'patch'),
                glass=('solid', 'section'), show=('beam', 'beam+met', 'met'), label_by=('number', 'name'))


# =====================================================================================
# small helpers
# =====================================================================================
def _vec(x):
    return np.asarray(x, dtype=float).ravel()


def _svd_matlab(A, full):
    """The left singular vectors (3 x 3, or 3 x min(3, n) for ``full=False``) and the singular
    values of the 3 x n matrix A, with the sign and order MATLAB's ``svd`` gives.

    numpy's default (gesdd) and scipy's gesvd of A itself give the opposite sign of MATLAB's
    third left singular vector on the camera deck (the normal of the label plane; the reference
    decides).  The SVD of the transpose by gesvd, with U := V of the transpose, gives MATLAB's sign
    on both reference decks, which fits MATLAB handling a wide matrix as a tall one.  Where two
    singular values are equal (a round pupil: the source-plane basis of ``pick_bundle_``) the
    orientation of the pair is set by rounding noise and no choice reproduces MATLAB's; see
    ``pick_bundle_``."""
    A = np.asarray(A, dtype=float)
    if A.shape[1] > A.shape[0]:
        _, s, Vt = scipy.linalg.svd(A.T, full_matrices=False, lapack_driver='gesvd')
        return Vt.T, s
    U, s, _ = scipy.linalg.svd(A, full_matrices=full, lapack_driver='gesvd')
    return U, s


def _linspace_matlab(a, b, n):
    """MATLAB ``linspace(a, b, n)``: for n = 1 the result is b (numpy's is a)."""
    if int(n) == 1:
        return np.array([float(b)])
    return np.linspace(a, b, int(n))


def _round_half_up(x):
    """MATLAB round for positive x (half away from zero)."""
    return np.floor(np.asarray(x, dtype=float) + 0.5)


def _vecnorm(A):
    return np.sqrt(np.sum(np.asarray(A) ** 2, axis=0))


def _line(P, color, lw, ls='-', alpha=1.0, marker='none', msize=6.0, mface='none', medge='none'):
    """A plot3 line object (P is 3 x n, MATLAB orientation); ``medge`` is the marker's edge color
    (MATLAB's MarkerEdgeColor; the reference does not export it)."""
    return {"type": "line", "P": np.asarray(P, dtype=float).T.copy(),
            "color": np.asarray(color, dtype=float).copy(), "alpha": float(alpha),
            "lw": float(lw), "ls": ls, "marker": marker, "msize": float(msize), "mface": mface,
            "medge": medge if isinstance(medge, str) else np.asarray(medge, dtype=float).copy()}


def _patch(V, F, face, face_alpha, edge, edge_alpha=1.0, lw=0.5):
    """A patch / fill3 object (V is n x 3, F a list of 0-based index lists)."""
    return {"type": "patch", "V": np.asarray(V, dtype=float).copy(), "F": [list(map(int, f)) for f in F],
            "face": face if isinstance(face, str) else np.asarray(face, dtype=float).copy(),
            "face_alpha": float(face_alpha),
            "edge": edge if isinstance(edge, str) else np.asarray(edge, dtype=float).copy(),
            "edge_alpha": float(edge_alpha), "lw": float(lw)}


def _text(pos, s, color, size):
    return {"type": "text", "pos": np.asarray(pos, dtype=float).ravel().copy(), "str": s,
            "color": np.asarray(color, dtype=float), "size": float(size)}


def _fill3(Q, face, face_alpha, edge):
    """MATLAB fill3(x, y, z, color, ...): ONE patch, one face through all n points."""
    n = Q.shape[1]
    return _patch(Q.T, [list(range(n))], face, face_alpha, edge)


# =====================================================================================
# camera / painter's order
# =====================================================================================
def camera(az, el):
    """MATLAB's ``view(az, el)`` as unit vectors (degrees).

    az turns about +z from -y (az = 0: the camera sits on -y looking along +y, screen x = +X,
    screen y = +Z; az = 90: camera on +x, screen x = +Y); el is the elevation above the x-y
    plane (el = 90 looks down -z with +Y up).  Returns ``dict(right, up, fwd)``; ``fwd`` is the
    direction the camera looks along.
    """
    a, e = math.radians(az), math.radians(el)
    fwd = -np.array([math.sin(a) * math.cos(e), -math.cos(a) * math.cos(e), math.sin(e)])
    up = np.array([-math.sin(a) * math.sin(e), math.cos(a) * math.sin(e), math.cos(e)])
    right = np.cross(fwd, up)
    right = right / np.linalg.norm(right)
    return {"right": right, "up": up, "fwd": fwd}


def _camera_from(f, yb):
    """view_std.m 104-105: fw = f/|f|, up = yb, right = fw x yb normalized."""
    fw = np.asarray(f, dtype=float) / np.linalg.norm(f)
    up = np.asarray(yb, dtype=float)
    right = np.cross(fw, up)
    right = right / np.linalg.norm(right)
    return {"right": right, "up": up, "fwd": fw}


def screen_axes(cam):
    """The orthonormal screen axes of a camera ``dict(right, up, fwd)``: ``u = up - (up . fwd) fwd``
    normalized (an up vector is not perpendicular to the viewing direction when the camera is
    elevated), ``right = fwd x u``.  Returns ``(right, u, fwd)``; screen x = ``right . p``, screen y =
    ``u . p``, depth = ``fwd . p``; ``right x u = -fwd``."""
    fw = np.asarray(cam["fwd"], dtype=float)
    fw = fw / np.linalg.norm(fw)
    u = np.asarray(cam["up"], dtype=float)
    u = u - np.dot(u, fw) * fw
    u = u / np.linalg.norm(u)
    right = np.cross(fw, u)
    return right / np.linalg.norm(right), u, fw


def scene_size(objs):
    """The largest coordinate range over all objects of a scene's ``objs`` (patch V, line P, text pos)."""
    pts = []
    for o in objs:
        if o["type"] == "patch":
            pts.append(np.asarray(o["V"], dtype=float))
        elif o["type"] == "line":
            pts.append(np.asarray(o["P"], dtype=float))
        else:
            pts.append(np.asarray(o["pos"], dtype=float)[None, :])
    if not pts:
        return 0.0
    P = np.vstack(pts)
    P = P[np.all(np.isfinite(P), axis=1)]
    return float(np.max(P.max(axis=0) - P.min(axis=0))) if len(P) else 0.0


# painter's sort only (never the drawn position): a line segment lies on the body it belongs to, a text
# on its anchor; they are moved toward the camera by these fractions of the scene's size
_SEG_BIAS = 2e-3
_TEXT_BIAS = 4e-3


def _items(sc, cam):
    """Every face, line segment, marker point and text of a scene as a painter's item
    ``dict(kind, depth, obj, xy, ...)``, in creation order.  For the sort, a segment's depth is
    reduced by 2e-3 of the scene's size and a text's by 4e-3 (toward the camera)."""
    R, U, Fw = screen_axes(cam)
    size = scene_size(sc["objs"])
    out = []
    for io, o in enumerate(sc["objs"]):
        t = o["type"]
        if t == "patch":
            V = np.asarray(o["V"], dtype=float)
            sx, sy, dz = V @ R, V @ U, V @ Fw
            for f in o["F"]:
                f = np.asarray(f, dtype=int)
                out.append({"kind": "face", "depth": float(np.mean(dz[f])), "obj": io,
                            "xy": np.column_stack([sx[f], sy[f]])})
        elif t == "line":
            P = np.asarray(o["P"], dtype=float)
            sx, sy, dz = P @ R, P @ U, P @ Fw
            fin = np.all(np.isfinite(P), axis=1)
            if o["ls"] != "none":
                for i in range(len(P) - 1):
                    if fin[i] and fin[i + 1]:
                        out.append({"kind": "seg", "depth": float(0.5 * (dz[i] + dz[i + 1])) - _SEG_BIAS * size, "obj": io,
                                    "xy": np.array([[sx[i], sy[i]], [sx[i + 1], sy[i + 1]]])})
            if o["marker"] != "none":
                for i in range(len(P)):
                    if fin[i]:
                        out.append({"kind": "pt", "depth": float(dz[i]), "obj": io,
                                    "xy": np.array([[sx[i], sy[i]]])})
        elif t == "text":
            p = np.asarray(o["pos"], dtype=float)
            out.append({"kind": "text", "depth": float(p @ Fw) - _TEXT_BIAS * size, "obj": io,
                        "xy": np.array([[p @ R, p @ U]])})
    return out


def paint_order(sc, cam):
    """The drawing order of a scene: its items sorted from the largest depth (farthest;
    depth = fwd . p, mean over a face's / segment's vertices) to the smallest.  The sort is
    stable, so items of equal depth keep MATLAB's creation order (the later one on top)."""
    items = _items(sc, cam)
    order = sorted(range(len(items)), key=lambda i: -items[i]["depth"])   # sorted() is stable
    return [items[i] for i in order]


# =====================================================================================
# the scene
# =====================================================================================
def scene(**opts):
    """Port of ``view_rx.m`` lines 140-523 up to the drawing calls.

    Options are view_rx's name-value pairs as keywords (``bundle``, ``nrings``, ``nspokes``,
    ``nrays``, ``bodies``, ``glass``, ``section_up``, ``thick_frac``, ``ray_color``,
    ``vignetted_color``, ``xtra_hist``, ``xtra_color``, ``show``, ``elts``, ``hide``,
    ``returns``, ``labels``, ``label_by``, ``names``, ``met``, ``view``, ``title``, ``geometry``, and
    ``bundle_basis=(u1, u2)``, the bundle's axes in the source plane; see :func:`pick_bundle_`);
    ``ax``, ``save`` and ``visible`` are accepted and ignored here.  Raises RuntimeError when no
    prescription is loaded.

    ``returns`` (default False): when False, Return elements are not drawn and the drawn rays have no
    vertex on them (a ray's last reached point is always kept).  ``label_by`` is ``'number'`` (E<k>) or
    ``'name'`` (``names[k-1]``, E<k> where that is empty).  ``names`` holds one element name per element
    in element order; another length raises ValueError (``macos:view_rx:namesLength``).

    Warns :class:`OutlineReplaced` when a declared outline lies off its surface and the footprint hull
    is drawn instead.

    ``geometry=True``: no drawing objects are made; returns ``dict(E, h, clip_at)`` in place of the
    scene: the elements to be drawn (``k``, ``kind``, ``B`` = :func:`elt_geom_`'s dict, ``ctr``), the
    ray history and the stopping element of each ray (0 = none).

    Engine: traces to every element (1-based), then once with the ray history on; leaves the
    history off and the trace marked modified.

    Returns the scene dict (see the module docstring).
    """
    o = dict(_DEFAULTS)
    for key, val in opts.items():
        if key not in o:
            raise TypeError(f"scene() got an unexpected option '{key}'")
        o[key] = val
    for key, ch in _CHOICES.items():
        if o[key] not in ch:
            raise ValueError(f"option '{key}' must be one of {ch} (got {o[key]!r})")
    o['ray_color'] = _vec(o['ray_color'])
    o['vignetted_color'] = _vec(o['vignetted_color'])
    o['section_up'] = _vec(o['section_up'])

    if not _macos.has_rx():
        raise RuntimeError('macos:view_rx:noRx -- no prescription is loaded in the engine')

    nE = int(_macos.num_elt())
    names = list(o['names'])
    if names and len(names) != nE:                  # view_rx.m 145-149
        raise ValueError(f"macos:view_rx:namesLength -- 'names' has {len(names)} entries; "
                         f"the prescription has {nE} elements")
    k0, k1 = 0, nE
    elts = list(o['elts'])
    if len(elts) > 0:
        k0 = max(0, int(elts[0]))
        if len(elts) > 1:
            k1 = min(nE, int(elts[1]))

    # ---- harvest (view_rx.m 127-162) ------------------------------------------
    clip_at, h, nGap, n_rays = _harvest()
    hs = [h] + list(o['xtra_hist'])
    fans = []
    if o['bundle'] == 'fans':
        fans = [_macos.draw_rays3d('YZ', k0, k1), _macos.draw_rays3d('XZ', k0, k1)]

    # ---- optics (view_rx.m 174-289) -------------------------------------------
    objs = []
    hide = [int(x) for x in np.atleast_1d(o['hide'])] if len(np.atleast_1d(o['hide'])) else []
    kk = [k for k in range(max(1, k0), k1 + 1) if k not in hide]
    tile = seg_tiling_(kk)
    E = []
    for k in kk:
        g = elt_geom_(k, hs, tile)
        if g is None:
            continue
        if g['type'] == 'Return' and not o['returns']:
            continue
        if g['type'] in _SOLID_M:
            g['kind'] = 'mirror'
        elif g['type'] in _GLASS:
            g['kind'] = 'glass'
        else:
            g['kind'] = 'passive'
        E.append({'k': k, 'kind': g['kind'], 'B': g, 'ctr': g['ctr']})
    # a footprint hull drawn in place of an outline must not pass for it (view_rx.m 232-244)
    k_rep = [e['k'] for e in E if e['B']['replaced']]
    if k_rep:
        warnings.warn('macos:view_rx:outlineReplaced -- view_rx: drawn as the ray footprint, NOT the '
                      'declared outline, which lies off the surface (no real sag there, or reaching over '
                      '50 times the larger of 1 BaseUnit and the footprint): '
                      + ' '.join(f'E{k}' for k in k_rep), OutlineReplaced, stacklevel=2)
    if o['geometry']:                               # view_rx.m 245-248
        return {'E': E, 'h': h, 'clip_at': clip_at}

    if o['bodies'] == 'patch':
        for e in E:
            objs += curves_legacy_(e['k'], h)
    elif o['bodies'] == 'outline':
        for e in E:
            objs.append(_line(e['B']['rim'], [0.2, 0.3, 0.5], 1.2))
    else:   # 'solid'
        objs += _solids(E, nGap, o)

    # Rx-declared obscurations (view_rx.m 266-289)
    for e in E:
        B = e['B']
        for C2 in B['obs2']:
            Q = B['lift'](C2)
            nudge = B['ps'][:, None] * (0.004 * max(B['D'], _EPS))
            objs.append(_line(Q, [0.1, 0.1, 0.12], 1.2))
            if o['bodies'] == 'solid':
                Qf = Q + nudge
                objs.append(_fill3(Qf, [0.16, 0.16, 0.2], 1.0, [0.1, 0.1, 0.12]))
                Qb = Q - B['ps'][:, None] * (o['thick_frac'] * B['D']) - nudge
                objs.append(_fill3(Qb, [0.16, 0.16, 0.2], 1.0, [0.1, 0.1, 0.12]))

    if o['labels']:
        objs += _labels(E, names, o['label_by'])

    # ---- beam (view_rx.m 326-394) ---------------------------------------------
    ndrawn = 0
    ray_col = o['ray_color']
    # a Return that is not drawn gets no ray vertex either (view_rx.m 400-409); element numbers
    hidden = [] if o['returns'] else [k for k in range(1, nE + 1) if _macos.elt_info(k)['type'] == 'Return']
    if o['show'] == 'met':
        pass
    elif o['bundle'] == 'fans':
        for b in fans:
            nper = np.asarray(b['nper']).ravel()
            live = np.nonzero(nper > 1)[0]
            if len(live) == 0:
                continue
            nn = min(int(o['nrays']), len(live))
            pick = live[_round_half_up(_linspace_matlab(1, len(live), nn)).astype(int) - 1]
            for r in np.unique(pick):
                n = int(nper[r])
                be = np.asarray(b['elt'])[:n, r]     # element number of each crossing, 0 = source
                p = np.asarray(b['P'])[:, :n, r][:, ray_keep_(np.ones(n, bool), ~np.isin(be, hidden))]
                objs.append(_line(p, ray_col, 0.5, alpha=0.8))
                ndrawn += 1
    else:
        sel, ring3 = pick_bundle_(h, o, o['bundle_basis'])
        s0, s1 = max(1, k0 + 1), k1 + 1             # history slots, 1-based (MATLAB)
        shown = ~np.isin(np.arange(s0 - 1, s1), hidden)     # 0-based slot k = element k
        for r in sel:
            m = h['ok'][r, s0 - 1:s1]
            if np.count_nonzero(m) < 3:
                continue
            p = h['P'][:, r, s0 - 1:s1][:, ray_keep_(m, shown)]
            if clip_at is not None and clip_at[r] > 0 and clip_at[r] <= k1:
                objs.append(_line(p, o['vignetted_color'], 0.6, alpha=0.9))
            else:
                objs.append(_line(p, ray_col, 0.5, alpha=0.8))
            ndrawn += 1
        if k0 == 0 and ring3.shape[1] > 0:
            objs.append(_line(ring3, 0.7 * ray_col, 1.4))
        pal = np.array([[0.15, 0.45, 0.80], [0.85, 0.50, 0.10], [0.55, 0.25, 0.75], [0.80, 0.15, 0.35]])
        xc = o['xtra_color']
        xc = np.zeros((0, 3)) if xc is None else np.asarray(xc, dtype=float).reshape(-1, 3)
        for ih, hx in enumerate(o['xtra_hist']):
            cx = xc[ih] if ih < xc.shape[0] else pal[ih % 4]
            selx, _ = pick_bundle_(hx, o, None)     # the basis is the main history's only
            for r in selx:
                m = hx['ok'][r, s0 - 1:s1]
                if np.count_nonzero(m) < 3:
                    continue
                p = hx['P'][:, r, s0 - 1:s1][:, ray_keep_(m, shown)]
                objs.append(_line(p, cx, 0.5, alpha=0.8))
                ndrawn += 1

    # ---- MET paths (view_rx.m 396-423) ----------------------------------------
    nbeam = 0
    if o['met'] and o['show'] != 'beam':
        gm = _macos.met_geom()
        nbeam = int(gm['n'])
        if nbeam > 0:
            objs += _met_objs(gm)

    title = o['title']
    if not title:
        title = f'{nE} elements, {ndrawn} rays drawn'
        if nbeam > 0:
            title = f'{title}, {nbeam} MET beams'
    return {"objs": objs, "title": title, "n_elt": nE, "n_rays_drawn": ndrawn,
            "n_met_beams": nbeam, "view": tuple(float(v) for v in o['view'])}


# MATLAB lines(7) as release R2026a prints it (read from MATLAB's own output, 2026-12-23; releases before
# 2025 have another palette, beginning [0 0.447 0.741; 0.85 0.325 0.098; 0.929 0.694 0.125; 0.494 0.184 0.556]).
_LINES7 = np.array([[0.0660, 0.4430, 0.7450], [0.8660, 0.3290, 0.0], [0.9290, 0.6940, 0.1250],
                    [0.5210, 0.0860, 0.8190], [0.2310, 0.6660, 0.1960], [0.1840, 0.7450, 0.9370],
                    [0.8190, 0.0150, 0.5450]])


def _met_objs(g):
    """view_rx.m 401-422: one NaN-separated line per source element, the launcher markers and
    the fiducial markers (black marker edge).
    The marker lines' Color is never set in MATLAB (the axes color order supplies it, first and
    second entries); it is not visible (LineStyle none, MarkerEdgeColor none for 'o')."""
    objs = []
    src, tgt = np.asarray(g['src_pts'], dtype=float), np.asarray(g['tgt_pts'], dtype=float)
    se = np.asarray(g['src_elt'])
    ue = np.unique(se)
    for e, u in enumerate(ue):
        m = se == u
        S, T = src[:, m], tgt[:, m]
        n = S.shape[1]
        pts = np.full((3, 3 * n), np.nan)
        pts[:, 0::3] = S
        pts[:, 1::3] = T
        col = _LINES7[e % 7]
        objs.append(_line(pts, col, 0.7, alpha=0.5))
    objs.append(_line(src, _LINES7[0], 0.5, ls='none', marker='o', msize=4,
                      mface=np.array([0.1, 0.6, 0.2]), medge='none'))
    # unique(g.tgt_pts.', 'rows', 'stable').'
    seen, keep = set(), []
    for i in range(tgt.shape[1]):
        key = tuple(tgt[:, i])
        if key not in seen:
            seen.add(key)
            keep.append(i)
    fid = tgt[:, keep]
    objs.append(_line(fid, _LINES7[1], 0.5, ls='none', marker='square', msize=7,
                      mface=np.array([0.85, 0.15, 0.15]), medge=np.zeros(3)))   # view_rx.m 420: MarkerEdgeColor 'k'
    return objs


def _harvest():
    """view_rx.m, the harvest: the ray history, the clipping element of each ray, the gap index.

    Engine: one trace to the last element with the history on, and the engine's own record of
    that trace for the element that stopped each ray (``ray_status``: the ``fail_elt`` of an
    Obscured ray; the clipping element for a sequential element and for a Segment, the group's
    last element for a ray stopped inside a non-sequential group).  A ray with the engine's
    end-of-trace stamp (stopped, no element recorded; no case is known) is drawn as unstopped,
    with a warning.  Before it, stepped traces ``trace_rays(k)``
    measure the medium between consecutive elements; they pass over a Segment or non-sequential
    element.  The history is OFF at the end on every path (``try/finally``).  Returns
    ``(clip_at, h, nGap, n_rays)``: ``clip_at`` (nRays,) the 1-based element that stopped each
    ray (0 = none), ``h`` = ``dict(P (3, nRays, nElt+1), ok (nRays, nElt+1))``.
    """
    nE_ = int(_macos.num_elt())
    opl = pos = okp = None
    for k in range(1, nE_ + 1):
        if _macos.elt_info(k)['type'] in _NO_TRACE:
            # as view_rx.m: the engine does not evaluate at a Segment or a non-sequential element.
            # Asked to, it fails if nothing has been traced since the load, and otherwise answers
            # with the rays of the trace before.  Such an element is not stepped to: its columns
            # stay as initialized, and the gaps beside it are unmeasured.
            continue
        _, nr, _ = _macos.trace_rays(k)
        rpos, _, ropl, rok_trace, rok_pass = _macos.getRayInfo(int(nr))
        if opl is None:
            opl = np.full((int(nr), nE_), np.nan)
            pos = np.full((3, int(nr), nE_), np.nan)
            okp = np.zeros((int(nr), nE_), dtype=bool)
        rok_trace = np.asarray(rok_trace, dtype=bool).ravel()
        rok_pass = np.asarray(rok_pass, dtype=bool).ravel()
        opl[:, k - 1] = _vec(ropl)
        pos[:, :, k - 1] = rpos
        okp[:, k - 1] = rok_pass & rok_trace
    nGap = np.full(max(nE_ - 1, 0), np.nan) if opl is None else gap_index_(opl, pos, okp)
    _macos.ray_hist('on')
    try:
        _, nr, _ = _macos.trace_rays(nE_)
        hh = _macos.ray_pos_hist(int(nr))
        st = _macos.ray_status(int(nr))
    finally:
        _macos.ray_hist('off')
    h = {'P': np.array(hh['P'], dtype=float), 'ok': np.array(hh['ok'], dtype=bool)}
    clip_at = np.where(np.asarray(st['status']) == 1, np.asarray(st['fail_elt']), 0).astype(int)
    if np.any(clip_at > nE_):
        warnings.warn(f'view: {int(np.count_nonzero(clip_at > nE_))} stopped ray(s) have no recorded '
                      'stopping element; they are drawn as unstopped.', stacklevel=2)
    for r in np.nonzero(clip_at)[0]:
        h['ok'][r, clip_at[r] + 1:] = False          # slots after the clipping element
    return clip_at, h, nGap, int(nr)


def _solids(E, nGap, o):
    """view_rx.m 206-264: the 'solid' bodies, with lens joins."""
    objs = []
    n = len(E)
    glass_gap = [False] * n
    for e in range(n - 1):
        if E[e]['kind'] == 'glass' and E[e + 1]['kind'] == 'glass' and E[e + 1]['k'] == E[e]['k'] + 1:
            ng = nGap[min(E[e]['k'], len(nGap)) - 1]
            if np.isnan(ng):
                glass_gap[e] = joinable_(E[e]['B'], E[e + 1]['B']) and (e == 0 or not glass_gap[e - 1])
            else:
                glass_gap[e] = bool(ng > 1 + 1e-3)
    e, si = 0, 0
    while e < n:
        in_lens = glass_gap[e] or (e > 0 and glass_gap[e - 1])
        if E[e]['kind'] == 'glass' and in_lens:
            if glass_gap[e]:
                if o['glass'] == 'section':
                    objs += lens_section_(E[e]['B'], E[e + 1]['B'], o['section_up'])
                else:
                    objs += lens_(E[e]['B'], E[e + 1]['B'])
            e += 1
        elif E[e]['kind'] == 'passive':
            objs += passive_(E[e]['B'])
            e += 1
        elif E[e]['B']['type'] == 'Segment':
            si += 1
            if si == 1:
                dt = -0.16
            else:
                tints = [0.0, 0.06, -0.07]
                dt = tints[(si - 2) % 3]
            objs += plate_(E[e]['B'], o['thick_frac'], dt, False)
            e += 1
        else:
            objs += plate_(E[e]['B'], o['thick_frac'])
            e += 1
    return objs


def _labels(E, names=(), label_by='number'):
    """view_rx.m 357-395: element labels offset off the beam, with a leader line each.  Element k
    (1-based) is labeled ``names[k-1]`` when ``label_by`` is 'name' and that entry is not empty,
    else E<k>."""
    objs = []
    nEE = len(E)
    C = np.zeros((3, nEE))
    for e in range(nEE):
        C[:, e] = _vec(E[e]['ctr'])
    span = 0.0
    for e in range(nEE):
        span = max(span, E[e]['B']['D'])
    off = 1.1 * span
    if nEE >= 3:
        U3, _ = _svd_matlab(C - C.mean(axis=1, keepdims=True), True)
        npl = U3[:, 2]
    else:
        npl = np.array([0.0, 0.0, 1.0])
    for e in range(nEE):                      # e is 0-based; MATLAB's e is e + 1
        c = C[:, e]
        a = C[:, max(e - 1, 0)]
        b = C[:, min(e + 1, nEE - 1)]
        t = b - a
        if np.linalg.norm(t) < _EPS:
            t = E[e]['B']['ps'].copy()
        t = t / np.linalg.norm(t)
        perp = np.cross(t, npl)
        if np.linalg.norm(perp) < 1e-6:
            perp = E[e]['B']['ps'].copy()
        perp = perp / np.linalg.norm(perp)
        s = 1 - 2 * ((e + 1) % 2)
        p = c + s * off * perp
        objs.append(_line(np.column_stack([c, p]), [0.7, 0.72, 0.78], 0.5))
        lab = f"E{E[e]['k']}"
        if label_by == 'name' and len(names) and names[E[e]['k'] - 1]:
            lab = str(names[E[e]['k'] - 1])
        objs.append(_text(p, lab, [0.15, 0.2, 0.35], 8))
    return objs


# =====================================================================================
# the test of a picture (view_check.m)
# =====================================================================================
def _in_polygon(x, y, px, py):
    """MATLAB ``inpolygon(x, y, px, py)`` for one closed polygon (the last vertex joins the first):
    True for a point inside (even-odd rule) OR on the boundary.  A point counts as on the boundary
    when its distance to an edge is at most 1e-12 times the largest absolute coordinate of the
    polygon (at least 1e-12); vertices are on the boundary.  Returns a boolean array like x.

    This is not MATLAB's algorithm.  MATLAB (R2026a) rejects by bounding box first, uses the nonzero
    winding number and calls a point "on" when a cross product is below 3 eps times a scale; here the
    rule is even-odd and "on" is a distance of 1e-12 of the largest coordinate.  The two differ only
    within about 1e-12 of an edge or on a self-crossing polygon."""
    x, y = np.asarray(x, dtype=float).ravel(), np.asarray(y, dtype=float).ravel()
    px, py = np.asarray(px, dtype=float).ravel(), np.asarray(py, dtype=float).ravel()
    tol = 1e-12 * max(1.0, float(np.max(np.abs(np.concatenate([px, py])))))
    inside = np.zeros(x.size, dtype=bool)
    on = np.zeros(x.size, dtype=bool)
    for ax_, ay_, bx_, by_ in zip(px, py, np.roll(px, -1), np.roll(py, -1)):
        ex, ey = bx_ - ax_, by_ - ay_
        L2 = ex * ex + ey * ey
        t = np.clip(((x - ax_) * ex + (y - ay_) * ey) / L2, 0.0, 1.0) if L2 > 0 else 0.0
        on |= np.hypot(x - ax_ - t * ex, y - ay_ - t * ey) <= tol
        if ey != 0:                       # a horizontal edge crosses no horizontal ray
            cross = (ay_ > y) != (by_ > y)
            inside ^= cross & (x < ax_ + (y - ay_) * ex / ey)
    return inside | on


def view_check(names=()):
    """Port of ``view_check.m`` (lines 1-84): test the outlines :func:`view_rx` draws against the rays of
    the LOADED prescription; nothing is drawn.  ``names`` is as for :func:`scene`.

    Returns a list of dicts, one for each element ``view_rx`` draws with its default options: ``k``,
    ``name`` (``names[k-1]``, else ''), ``type``, ``ap_type``, ``n_pass`` (rays reaching the element and
    not stopped at it), ``inside`` (share of those inside the outline), ``n_stopped_here``,
    ``stopped_inside`` (share of those inside), ``offset`` (distance of the outline's center from the
    passed rays' center, in outline half-widths), ``width_ratio`` (outline width over footprint width),
    ``replaced``.  A share or distance with no ray to measure is nan.

    For ``inside`` a circle's or ellipse's 48-sided polygon is grown about its center by
    1/cos(pi/48), to circumscribe the curve; for ``stopped_inside`` it is taken as drawn.
    """
    names = list(names)
    G = scene(geometry=True, names=names)

    def extent(P):                        # the larger of the x and y extents of P (2 x M)
        return float(np.max(P.max(axis=1) - P.min(axis=1)))

    def share(m):
        return float(np.mean(m)) if m.size else math.nan

    T = []
    for e in G['E']:
        k, B = e['k'], e['B']
        on = G['h']['ok'][:, k]
        here = on & (G['clip_at'] == k)
        passed = on & ~here
        A = np.vstack([B['xa'], B['ya']])
        P = A @ (G['h']['P'][:, passed, k] - B['vp'][:, None])
        S = A @ (G['h']['P'][:, here, k] - B['vp'][:, None])
        c = B['B2'].mean(axis=1)
        Bg = B['B2']
        if B['ap_type'] in (1, 3, 4, 5) and not B['replaced']:        # a curve's polygon
            Bg = c[:, None] + (B['B2'] - c[:, None]) / math.cos(math.pi / 48)
        offset = math.nan
        if P.shape[1]:
            offset = float(np.linalg.norm(c - P.mean(axis=1)) / (extent(B['B2']) / 2))
        wr = math.nan
        if B['U'].shape[1] >= 2:
            # a footprint of one point (equal crossings) has no width: inf, as MATLAB (view_check.m 61)
            with np.errstate(divide='ignore', invalid='ignore'):
                wr = float(np.float64(extent(B['B2'])) / np.float64(extent(B['U'])))
        T.append({'k': k, 'name': str(names[k - 1]) if names and names[k - 1] else '', 'type': B['type'],
                  'ap_type': B['ap_type'], 'n_pass': int(np.count_nonzero(passed)),
                  'inside': share(_in_polygon(P[0], P[1], Bg[0], Bg[1])),
                  'n_stopped_here': int(np.count_nonzero(here)),
                  'stopped_inside': share(_in_polygon(S[0], S[1], B['B2'][0], B['B2'][1])),
                  'offset': offset, 'width_ratio': wr, 'replaced': B['replaced']})
    return T


# =====================================================================================
# per-element geometry
# =====================================================================================
def elt_geom_(k, hs, tile):
    """``elt_geom_`` (view_rx.m 526-682): per-element drawing geometry from engine truth.

    k is the 1-based element; ``hs`` a list of ray histories (the loaded trace and any extras;
    the footprint is their union).  Returns a dict (type, vp, ps, xa, ya, B2 (2 x M), rim
    (3 x M+1), lift, sagf, D, ctr, obs2, ap_type, U (2 x n crossings in the (xa, ya) frame),
    replaced (True where the footprint hull is drawn for an outline off the surface)) or None when
    the element has no usable boundary.  The aperture type codes are in the module docstring.
    """
    info = _macos.elt_info(k)
    vp = _vec(_macos.elt_vpt(k))
    ps = _vec(_macos.elt_psi(k))
    if np.linalg.norm(ps) == 0:
        ps = np.array([0.0, 0.0, 1.0])
    else:
        ps = ps / np.linalg.norm(ps)
    xa = _vec(info['x_obs']).copy()
    if np.linalg.norm(xa) < 1e-9:
        i0 = int(np.argmin(np.abs(ps)))           # first minimum, as MATLAB's min
        xa = np.zeros(3)
        xa[i0] = 1.0
    xa = xa - np.dot(xa, ps) * ps
    xa = xa / np.linalg.norm(xa)
    ya = np.cross(ps, xa)

    # ray crossings at this element: union over the histories
    Q = np.zeros((3, 0))
    for hq in hs:
        m = hq['ok'][:, k]
        Qi = hq['P'][:, m, k]
        if Qi.size:
            Q = np.hstack([Q, Qi])
    U = np.vstack([xa, ya]) @ (Q - vp[:, None])

    nb = 48
    th = 2 * np.pi * np.arange(nb) / nb
    apt = int(info['ap_type'])
    apv = _vec(info['ap_vec'])
    # The aperture as the engine clips it (ChkRayTrans): (px, py) = the crossing from the vertex on
    # xObs, yObs (src/elemsub.F:3384), which is this (xa, ya) frame.  apv[i] is MATLAB's av(i+1).
    B2 = None
    is_hull = False                                  # B2 is the footprint hull
    if apt in (1, 3):           # Circular, Tapered_Circular: radius about (av 2,3)
        # src/elemsub.F:3386-3389 and 3393-3398 (the taper, 3403-3412,
        # only weights the amplitude inside the same circle)
        B2 = apv[1:3][:, None] + abs(apv[0]) * np.vstack([np.cos(th), np.sin(th)])
    elif apt == 2:              # Rectangular: xmin xmax ymin ymax
        # src/elemsub.F:3390-3392.  48 points so the outline follows
        # the sag, in the circle's order (lens_ joins two rims index to
        # index): from mid-height of the right side, counter-clockwise
        # seen along +psi
        x0, x1, y0, y1 = apv[:4]
        t, u = np.arange(12) / 12, np.arange(6) / 6
        o_, q = np.ones(12), np.ones(6)
        ym = (y0 + y1) / 2
        B2 = np.vstack([
            np.concatenate([x1 * q, x1 + (x0 - x1) * t, x0 * o_, x0 + (x1 - x0) * t, x1 * q]),
            np.concatenate([ym + (y1 - ym) * u, y1 * o_, y1 + (y0 - y1) * t, y0 * o_, y0 + (ym - y0) * u])])
    elif apt in (4, 5):         # Elliptical, Tapered_Elliptical: a b xc yc
        # src/elemsub.F:3424-3426 and 3431-3434
        B2 = apv[2:4][:, None] + np.vstack([abs(apv[0]) * np.cos(th), abs(apv[1]) * np.sin(th)])
    elif apt == 6:              # Hexagonal: apothem, xc, yc, rotation (radians)
        # src/elemsub.F:3449-3458: the point is turned by -rotation and
        # (xc, yc) is subtracted IN THE TURNED FRAME; the six sides are
        # src/utilsub.F:773-783 (a vertex on +y before the rotation).
        # 48 points from +x of the center, as the circle; the sample
        # nearest each corner is moved onto it
        rot = apv[3]
        phi = th.copy()
        for v in rot + np.pi / 6 + np.arange(6) * np.pi / 3:
            i = int(np.argmin(np.abs(np.angle(np.exp(1j * (phi - v))))))     # first minimum, as MATLAB
            phi[i] = v
        rr = abs(apv[0]) / np.cos(np.mod(phi - rot + np.pi / 6, np.pi / 3) - np.pi / 6)
        Rh = np.array([[np.cos(rot), -np.sin(rot)], [np.sin(rot), np.cos(rot)]])
        B2 = (Rh @ apv[1:3])[:, None] + np.vstack([rr * np.cos(phi), rr * np.sin(phi)])
    elif apt in (7, 8):         # Polygonal, Tapered_Polygonal
        # src/elemsub.F:3507-3527 and 3532-3551: vertices about
        # (ApVec(1), ApVec(2)); the engine tests the side lines one by
        # one, which is this polygon when it is convex
        B2 = apv[0:2][:, None] + np.asarray(info['poly'], dtype=float)
    elif apt == 9:              # SunBlades: xc yc R1 R2 N
        # src/elemsub.F:3577-3628: the disc R1 and N triangles with
        # corners at R1, (k-1) and k times 2 pi/N, and at R2 half way
        B2 = apv[0:2][:, None] + sun_blades_(abs(apv[2]), apv[3], math.trunc(apv[4]))
    else:
        if info['type'] == 'Segment' and tile['kind'] == 'hex':
            rp = _vec(_macos.elt_rpt(k))
            phic = tile['flat_ang'] + np.pi / 6 + np.arange(6) * np.pi / 3
            C3 = rp[:, None] + (tile['a'] / np.cos(np.pi / 6)) * (
                np.outer(tile['xa'], np.cos(phic)) + np.outer(tile['ya'], np.sin(phic)))
            B2 = np.vstack([xa, ya]) @ (C3 - vp[:, None])
        elif info['type'] == 'Segment' and tile['kind'] == 'pie' and k in tile['ks']:
            B2 = np.vstack([xa, ya]) @ (pie_tile_(tile, k) - vp[:, None])
        elif U.shape[1] >= 3:
            B2 = smooth_hull_(U)
            is_hull = True
        elif info['lmon'] > 0:
            B2 = info['lmon'] * np.vstack([np.cos(th), np.sin(th)])
    if B2 is None or B2.shape[1] < 3:
        return None

    kr = float(_vec(_macos.elt_kr(k))[0])
    kc = float(_vec(_macos.elt_kc(k))[0])
    c = 0.0
    if np.isfinite(kr) and abs(kr) > 0 and abs(kr) < 1e15:
        c = 1.0 / kr

    # an outline the surface cannot carry is replaced by the footprint hull: a point with no real sag,
    # or an unset (1e22-style) size: one reaching over 50 times the larger of 1 BaseUnit and the
    # footprint's reach.  An outline that is merely wide is drawn as declared.  The radicand's margin
    # of 1e-6 keeps an aperture written exactly to a hemisphere's rim, with numbers of 7 or more
    # figures, from being replaced by their rounding.
    replaced = False
    if not is_hull and U.shape[1] >= 3:
        huge = np.max(_vecnorm(B2)) > 50 * max(1.0, np.max(_vecnorm(U)))
        s2 = np.linalg.svd(U - U.mean(axis=1, keepdims=True), compute_uv=False)  # a point or a line has no hull
        no_sag = (s2[1] > 1e-12 * max(1.0, np.linalg.norm(vp))
                  and np.any(1 - (1 + kc) * c ** 2 * np.sum(B2 ** 2, axis=0) < -1e-6))
        if huge or no_sag:
            B2 = smooth_hull_(U)
            replaced = True

    def sag(r2):
        r2 = np.asarray(r2, dtype=float)
        return (c * r2) / (1 + np.sqrt(np.maximum(1 - (1 + kc) * c ** 2 * r2, 0)))

    sgn = 1.0
    if c != 0 and Q.shape[1] >= 3:
        w = ps @ (Q - vp[:, None])
        sp = sag(np.sum(U ** 2, axis=0))
        if np.dot(w, sp) < 0:
            sgn = -1.0

    def sagf(r2):
        return sgn * sag(r2)

    def lift(P2):
        P2 = np.asarray(P2, dtype=float)
        return (vp[:, None] + np.outer(xa, P2[0]) + np.outer(ya, P2[1])
                + np.outer(ps, sagf(np.sum(P2 ** 2, axis=0))))

    rim = lift(B2[:, list(range(B2.shape[1])) + [0]])

    # Rx-declared circular obscurations
    obs2 = []
    ob = _macos.elt_obs(k)
    th_c = np.concatenate([th, th[:1]])
    for i in range(len(ob['type'])):
        if int(ob['type'][i]) == 1 and ob['vec'][0, i] > 0:
            obs2.append(ob['vec'][1:3, i][:, None]
                        + ob['vec'][0, i] * np.vstack([np.cos(th_c), np.sin(th_c)]))

    return {'type': info['type'], 'vp': vp, 'ps': ps, 'xa': xa, 'ya': ya, 'B2': B2, 'rim': rim,
            'lift': lift, 'sagf': sagf,
            'D': float(np.max(_vecnorm(B2 - B2.mean(axis=1, keepdims=True))) * 2),
            'ctr': rim.mean(axis=1), 'obs2': obs2, 'kind': '',
            'ap_type': apt, 'U': U, 'replaced': replaced}


def ray_keep_(m, shown):
    """``ray_keep_`` (view_rx.m 685-691): the slots of one ray's polyline: those reached (``m``) on a
    drawn surface (``shown``), and always the last reached, where the ray ends: a ray stopped at a
    hidden Return, or a drawn range ending on one.  Both are boolean vectors over the same slots."""
    m = np.asarray(m, dtype=bool).ravel()
    keep = m & np.asarray(shown, dtype=bool).ravel()
    reached = np.nonzero(m)[0]
    if len(reached):
        keep[reached[-1]] = True
    return keep


def sun_blades_(r1, r2, n):
    """``sun_blades_`` (view_rx.m 694-709): the outline (2 x M, about the center) of the disc r1 joined
    to n triangles reaching r2, the first between azimuths 0 and 2 pi/n."""
    if n < 2 or r2 <= r1:
        th = 2 * np.pi * np.arange(48) / 48
        return r1 * np.vstack([np.cos(th), np.sin(th)])
    dth = 2 * np.pi / n
    th = 2 * np.pi * np.arange(12 * n) / (12 * n)
    phi = -np.abs(np.mod(th, dth) - dth / 2)                 # from the blade's mid line
    A = r1 * np.array([np.cos(dth / 2), -np.sin(dth / 2)])   # a corner on the disc
    nv = np.array([-A[1], A[0] - r2])                        # normal of the side to (r2, 0)
    r = np.maximum(r1, np.dot(nv, A) / (nv[0] * np.cos(phi) + nv[1] * np.sin(phi)))
    return np.vstack([r * np.cos(th), r * np.sin(th)])


def surf_mesh_(g, nr):
    """``surf_mesh_`` (view_rx.m 546-573): the sag-lifted surface disc (nr boundary-shaped rings
    scaled toward the centroid + a centre vertex).  Returns ``(V (3 x nv), F (list of 0-based
    index lists), ring (0-based boundary ring indices))``."""
    B2 = g['B2']
    c2 = B2.mean(axis=1, keepdims=True)
    M = B2.shape[1]
    sc = np.linspace(1, 0.18, nr)
    Vs = []
    for j in range(nr):
        Vs.append(g['lift'](c2 + sc[j] * (B2 - c2)))
    Vs.append(g['lift'](c2))
    V = np.hstack(Vs)
    icen = V.shape[1] - 1
    F = []
    for j in range(nr - 1):
        a, b = j * M, (j + 1) * M
        for q in range(M):
            q2 = (q + 1) % M
            F.append([a + q, a + q2, b + q2, b + q])
    a = (nr - 1) * M
    for q in range(M):
        q2 = (q + 1) % M
        F.append([a + q, a + q2, icen])
    return V, F, list(range(M))


def draw_solid_(V, F, col, alpha):
    """``draw_solid_`` (view_rx.m 575-590): triangulate mixed quad/tri faces
    ([1 2 3] and [1 3 4] of a quad) and return ONE flat-shaded patch, no edges."""
    T = []
    for f in F:
        if len(f) == 3:
            T.append(list(f))
        else:
            T.append([f[0], f[1], f[2]])
            T.append([f[0], f[2], f[3]])
    return _patch(V.T, T, col, alpha, 'none')


def profiles_(g, offs=None):
    """``profiles_`` (view_rx.m 592-610): meridian profile curves along the aperture x and y
    axes (33 points); one curve per offset in ``offs`` (list of 3-vectors)."""
    if offs is None:
        offs = [np.zeros(3)]
    out = []
    c2 = g['B2'].mean(axis=1, keepdims=True)
    for d in (np.array([1.0, 0.0]), np.array([0.0, 1.0])):
        pr = d @ (g['B2'] - c2)
        tt = np.linspace(pr.min(), pr.max(), 33)
        P0 = g['lift'](c2 + np.outer(d, tt))
        for off in offs:
            out.append(_line(P0 + np.asarray(off)[:, None], [0.3, 0.34, 0.42], 1.1))
    return out


def plate_(g, tf, dtint=0.0, do_prof=True):
    """``plate_`` (view_rx.m 612-645): a mirror as a constant-thickness shell that follows the
    sag; the optical face (light, shifted by ``dtint``), the back and rim wall (dark), the rim
    and back-rim curves and, if ``do_prof``, the profile curves on both faces."""
    V, F, ring = surf_mesh_(g, 8)
    tt = tf * g['D']
    nV = V.shape[1]
    V = np.hstack([V, V - g['ps'][:, None] * tt])
    Fb = [[i + nV for i in f] for f in F]
    M = len(ring)
    for q in range(M):
        q2 = (q + 1) % M
        Fb.append([ring[q], ring[q2], nV + ring[q2], nV + ring[q]])
    fcol = np.minimum(np.maximum(np.array([0.72, 0.74, 0.92]) + dtint, 0), 1)
    out = [draw_solid_(V, F, fcol, 1.0), draw_solid_(V, Fb, [0.42, 0.44, 0.50], 1.0)]
    out.append(_line(g['rim'], [0.25, 0.3, 0.4], 0.8))
    Rb = g['rim'] - g['ps'][:, None] * tt
    out.append(_line(Rb, [0.25, 0.3, 0.4], 0.5))
    if do_prof:
        out += profiles_(g, [np.zeros(3), -g['ps'] * tt])
    return out


def gap_index_(opl, pos, ok):
    """``gap_index_`` (view_rx.m 647-660): the refractive index of the medium between element k
    and k+1 (1-based k; entry k-1 of the result) from the trace: the OPL step over the geometric
    path, median over the rays that reach both; NaN where none does or the faces coincide.
    ``opl`` (nRays, nE), ``pos`` (3, nRays, nE), ``ok`` (nRays, nE)."""
    nE = opl.shape[1]
    n = np.full(max(nE - 1, 0), np.nan)
    for k in range(nE - 1):
        m = ok[:, k] & ok[:, k + 1]
        if not np.any(m):
            continue
        L = _vecnorm(pos[:, m, k + 1] - pos[:, m, k])
        dO = opl[m, k + 1] - opl[m, k]
        u = L > 1e-9 * max(1.0, np.max(L))
        if np.any(u):
            n[k] = np.median(np.abs(dO[u]) / L[u])
    return n


def joinable_(g1, g2):
    """``joinable_`` (view_rx.m 662-673): two consecutive refracting faces are one piece of
    glass only when their normals agree within 5 deg and they sit closer than half the larger
    aperture."""
    n1 = g1['ps'] / np.linalg.norm(g1['ps'])
    n2 = g2['ps'] / np.linalg.norm(g2['ps'])
    d = np.linalg.norm(g2['vp'] - g1['vp'])
    a = max(g1['D'], g2['D'], 1.0)
    return bool(abs(np.dot(n1, n2)) > math.cos(math.radians(5)) and d < 0.5 * a)


_GLASS_COL = [0.55, 0.75, 0.95]
_GLASS_EDGE = [0.25, 0.45, 0.65]


def lens_(g1, g2):
    """``lens_`` (view_rx.m 675-696): joined glass solid (front surface at g1, back at g2, barrel
    wall between the rims): one translucent patch (alpha 0.35), then for each face its rim line
    and profile curves."""
    V1, F1, r1 = surf_mesh_(g1, 5)
    V2, F2, r2 = surf_mesh_(g2, 5)
    n1 = V1.shape[1]
    V = np.hstack([V1, V2])
    F = list(F1) + [[i + n1 for i in f] for f in F2]
    M = len(r1)
    for q in range(M):
        q2 = (q + 1) % M
        F.append([r1[q], r1[q2], n1 + r2[q2], n1 + r2[q]])
    out = [draw_solid_(V, F, _GLASS_COL, 0.35)]
    for g in (g1, g2):
        out.append(_line(g['rim'], _GLASS_EDGE, 0.8))
        out += profiles_(g)
    return out


def lens_section_(g1, g2, up):
    """``lens_section_`` (view_rx.m 698-721): the glass between g1 and g2 as its cross-section
    in the plane through the lens axis and ``up``: one translucent polygon (alpha 0.35) bounded
    by the two 65-point face profiles, the profiles, and the two edges."""
    P = []
    for g in (g1, g2):
        d = np.array([np.dot(up, g['xa']), np.dot(up, g['ya'])])
        if np.linalg.norm(d) < 1e-6:
            d = np.array([0.0, 1.0])
        else:
            d = d / np.linalg.norm(d)
        c2 = g['B2'].mean(axis=1, keepdims=True)
        pr = d @ (g['B2'] - c2)
        P.append(g['lift'](c2 + np.outer(d, np.linspace(pr.min(), pr.max(), 65))))
    Q = np.hstack([P[0], P[1][:, ::-1]])
    out = [_fill3(Q, _GLASS_COL, 0.35, 'none')]
    for i in range(2):
        out.append(_line(P[i], _GLASS_EDGE, 1.0))
    for j in (0, 64):
        out.append(_line(np.column_stack([P[0][:, j], P[1][:, j]]), _GLASS_EDGE, 1.0))
    return out


def passive_(g):
    """``passive_`` (view_rx.m 723-734): Reference / Return / FocalPlane / Obscuring as an outline
    frame only (Obscuring also a translucent fill, alpha 0.25)."""
    R = g['rim']
    st, col = '--', [0.55, 0.55, 0.6]
    out = []
    if g['type'] == 'FocalPlane':
        st, col = '-', [0.15, 0.15, 0.2]
    if g['type'] == 'Obscuring':
        st, col = '-', [0.4, 0.25, 0.25]
        out.append(_fill3(R, [0.45, 0.3, 0.3], 0.25, 'none'))
    out.append(_line(R, col, 1.0, ls=st))
    return out


def curves_legacy_(k, h):
    """``curves_legacy_`` (view_rx.m 736-743): the pre-solid look, the crossings of element k
    (1-based) from the history as dots (marker '.', size 3, no line)."""
    m = h['ok'][:, k]
    Q = h['P'][:, m, k]
    if Q.shape[1] < 2:
        return []
    return [_line(Q, [0.2, 0.3, 0.5], 0.5, ls='none', marker='.', msize=3)]


# =====================================================================================
# bundle selection
# =====================================================================================
def wrap_(a):
    """``wrap_`` (view_rx.m 789-791): angle wrapped to [-pi, pi)."""
    return np.mod(np.asarray(a, dtype=float) + np.pi, 2 * np.pi) - np.pi


def pick_bundle_(h, opts, basis=None):
    """``pick_bundle_`` (view_rx.m 746-787): the sparse-but-filled ray selection from the source
    plane (slot 0).  Returns ``(sel, ring3)``: 0-based ray indices (first occurrences, in order)
    and the 3 x 91 ring about the beam at the source plane.

    The pupil's axes ``(u1, u2)`` in the source plane:

    * ``basis=(u1, u2)``: those axes are used (MATLAB's own, read back from its picture, reproduce
      MATLAB's objects).
    * ``basis=None``: a fixed rule.  ``n`` = the plane's normal (the cross product of the two leading
      singular vectors); ``u1`` = the global unit axis least aligned with ``n`` (smallest ``|n_i|``;
      ties: the first), made perpendicular to ``n`` and normalized; ``u2 = n x u1`` (the rule of
      ``view_std.m`` lines 46-48 for its frame).  MATLAB takes the SVD's own leading pair, whose
      orientation for a round pupil (two equal leading singular values) is rounding noise.  If the two
      leading singular values differ by more than 1e-6 of the larger (a pupil that is not round), the
      SVD's axes are kept."""
    P0 = h['P'][:, :, 0]
    ok0 = h['ok'][:, 0]
    if not np.any(ok0):
        return [], np.zeros((3, 0))
    c = P0[:, ok0].mean(axis=1)
    A = P0[:, ok0] - c[:, None]
    Ub, sv = _svd_matlab(A, False)
    if basis is not None:
        Ub = np.column_stack([np.asarray(basis[0], dtype=float).ravel(),
                              np.asarray(basis[1], dtype=float).ravel()])
    elif len(sv) >= 2 and abs(sv[0] - sv[1]) <= 1e-6 * sv[0]:       # a round pupil: fix by rule
        nrm = np.cross(Ub[:, 0], Ub[:, 1])
        nrm = nrm / np.linalg.norm(nrm)
        i0 = int(np.argmin(np.abs(nrm)))                              # first on ties
        u1 = np.zeros(3)
        u1[i0] = 1.0
        u1 = u1 - np.dot(u1, nrm) * nrm
        u1 = u1 / np.linalg.norm(u1)
        Ub = np.column_stack([u1, np.cross(nrm, u1)])
    uv = Ub[:, :2].T @ (P0 - c[:, None])
    r = _vecnorm(uv)
    thr = np.arctan2(uv[1], uv[0])
    rmax = np.max(r[ok0])
    live = np.nonzero(ok0)[0]
    sel = []

    def grab(rt, at):
        d2 = (r[live] - rt) ** 2 + (rt * wrap_(thr[live] - at)) ** 2
        # first occurrence of the minimum; values equal to rounding noise count as equal
        # (a square lattice is symmetric: the targets at 45 deg tie exactly in exact arithmetic)
        i = int(np.argmax(d2 <= np.min(d2) * (1 + 1e-9)))
        sel.append(int(live[i]))

    if opts['bundle'] == 'rim':
        na = max(6, int(opts['nrays']))
        for a in 2 * np.pi * np.arange(na) / na:
            grab(0.98 * rmax, a)
    else:
        rl = r[live]
        i0 = int(np.argmax(rl <= np.min(rl) * (1 + 1e-9)))     # first of the ties (see the module docstring)
        sel = [int(live[i0])]
        nr, ns = int(opts['nrings']), int(opts['nspokes'])
        for j in range(1, nr + 1):
            rt = j / nr * 0.98 * rmax
            st = np.pi / ns * (j % 2)
            for a in st + 2 * np.pi * np.arange(ns) / ns:
                grab(rt, a)
    seen, out = set(), []
    for s in sel:                                  # unique(sel, 'stable')
        if s not in seen:
            seen.add(s)
            out.append(s)
    thr2 = np.linspace(0, 2 * np.pi, 91)
    ring3 = c[:, None] + rmax * (np.outer(Ub[:, 0], np.cos(thr2)) + np.outer(Ub[:, 1], np.sin(thr2)))
    return out, ring3


def _convhull_idx(x, y):
    """MATLAB ``convhull(x, y)``: counterclockwise indices (0-based), closed (first = last),
    collinear boundary points dropped.  MATLAB starts the list at the hull vertex of the
    smallest input index (found by comparison with the reference: every hull body of both
    reference decks, 14 outlines, starts there; a start at the smallest x or y does not match,
    and ties in x or y are rounding noise on a symmetric footprint).  The start matters: the
    outline is resampled from it."""
    pts = sorted(range(len(x)), key=lambda i: (x[i], y[i]))

    def cross(o, a, b):
        return (x[a] - x[o]) * (y[b] - y[o]) - (y[a] - y[o]) * (x[b] - x[o])
    lower = []
    for i in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], i) <= 0:
            lower.pop()
        lower.append(i)
    upper = []
    for i in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], i) <= 0:
            upper.pop()
        upper.append(i)
    hull = lower[:-1] + upper[:-1]
    i0 = hull.index(min(hull))
    hull = hull[i0:] + hull[:i0]
    return hull + [hull[0]]


def smooth_hull_(U):
    """``smooth_hull_`` (view_rx.m 793-812): the ray-footprint boundary: convex hull, grown 8 %
    about the mean of its vertices, resampled to 48 points by arc length (linear interpolation)
    and smoothed by a closed 5-point moving average.  U is 2 x n; returns B2 (2 x 48)."""
    Kh = _convhull_idx(U[0], U[1])
    H = U[:, Kh[:-1]]
    c2 = H.mean(axis=1, keepdims=True)
    H = c2 + 1.08 * (H - c2)
    Hc = np.hstack([H, H[:, :1]])
    d = np.concatenate([[0.0], np.cumsum(_vecnorm(np.diff(Hc, axis=1)))])
    tq = np.linspace(0, d[-1], 49)[:-1]
    B2 = np.vstack([np.interp(tq, d, Hc[0]), np.interp(tq, d, Hc[1])])
    w = 5
    kern = np.ones(w) / w
    for i in range(2):
        x = np.concatenate([B2[i, -w:], B2[i], B2[i, :w]])
        x = np.convolve(x, kern, mode='same')
        B2[i] = x[w:-w]
    return B2


# =====================================================================================
# segment tiling (in the reference: the hexagon and pie decks, view_ref seg_default, seg_std, pie_default)
# =====================================================================================
def _uniquetol(a, tol):
    """MATLAB ``uniquetol(a, tol, 'DataScale', 1)``: sorted values, one (the smallest) per run of
    values within tol of the run's first value."""
    a = np.sort(np.asarray(a, dtype=float))
    out = []
    i = 0
    while i < len(a):
        seed = a[i]
        out.append(seed)
        j = i
        while j < len(a) and a[j] - seed <= tol:
            j += 1
        i = j
    return np.array(out)


def _pie_rings(C2, w):
    """``macos.design.pie_rings`` (pie_rings.m): ring classification of the segment centres
    (2 x n) for the pie tiling.  Returns dict(rc, isctr, rings, iring (1-based, 0 = centre
    cell), nmem)."""
    rc = _vecnorm(C2)
    tol = max(0.05 * w, 1e-6 * np.max(rc))
    isctr = rc < tol
    rings = _uniquetol(rc[~isctr], tol)
    n = len(rc)
    iring = np.zeros(n, dtype=int)
    nmem = np.zeros(len(rings), dtype=int)
    for s in range(n):
        if isctr[s]:
            continue
        j = int(np.argmin(np.abs(rings - rc[s])))
        iring[s] = j + 1
        nmem[j] += 1
    return {'rc': rc, 'isctr': isctr, 'rings': rings, 'iring': iring, 'nmem': nmem}


def _pie_wedge_geom(a0, dth, rc, w, g, off, has_outer, has_center_hex):
    """``macos.design.pie_wedge_geom`` (pie_wedge_geom.m): physical pie-wedge edge geometry with
    uniform gaps; the fields of its W struct (go, ro, er, et, th1, th2, d, A, B, ri, ti1, ti2, X)."""
    go = g / 2 - off
    ro = rc + w / 2 + off
    if has_outer:
        ro = ro - g / 2
    b1, b2 = a0 - dth / 2, a0 + dth / 2
    er = np.array([math.cos(a0), math.sin(a0)])
    et = np.array([-math.sin(a0), math.cos(a0)])
    asn = math.asin(min(max(go / ro, -1), 1))
    W = {'go': go, 'ro': ro, 'er': er, 'et': et, 'th1': b1 + asn, 'th2': b2 - asn,
         'd': None, 'A': None, 'B': None, 'ri': None, 'ti1': None, 'ti2': None,
         'X': (go / math.sin(dth / 2)) * er}
    if has_center_hex:
        d = (w + g) / 2 - off
        t1 = (d - go * math.sin(dth / 2)) / math.cos(dth / 2)
        W['d'] = d
        W['A'] = t1 * np.array([math.cos(b1), math.sin(b1)]) + go * np.array([-math.sin(b1), math.cos(b1)])
        W['B'] = t1 * np.array([math.cos(b2), math.sin(b2)]) + go * np.array([math.sin(b2), -math.cos(b2)])
    else:
        ri = max(rc - w / 2 + g / 2 - off, 1e-9)
        asi = math.asin(min(max(go / ri, -1), 1))
        W['ri'] = ri
        W['ti1'] = b1 + asi
        W['ti2'] = b2 - asi
    return W


def seg_tiling_(kk):
    """``seg_tiling_`` (view_rx.m 814-867): the engine's segmentation-tiling truth for exact
    Segment tiles (hex: one global clocking from the nearest-neighbour directions; pie: centre
    hexagon + wedge rings).  ``kk`` are 1-based element numbers.  Returns a dict with ``kind``
    'none' | 'hex' | 'pie'."""
    tile = {'kind': 'none'}
    sg = _macos.src_seg()
    gid, nsg, w, gp = sg['grid_type'], sg['n_seg'], sg['width'], sg['gap']
    if nsg < 2 or w <= 0 or gid not in (3, 4):
        return tile
    ks, Cs = [], []
    for k in kk:
        if _macos.elt_info(k)['type'] == 'Segment':
            ks.append(k)
            Cs.append(_vec(_macos.elt_rpt(k)))
    if len(ks) < 2:
        return tile
    Cs = np.array(Cs).T
    ps = _vec(_macos.elt_psi(ks[0]))
    if np.linalg.norm(ps) == 0:
        return tile
    ps = ps / np.linalg.norm(ps)
    i0 = int(np.argmin(np.abs(ps)))
    xa = np.zeros(3)
    xa[i0] = 1.0
    xa = xa - np.dot(xa, ps) * ps
    xa = xa / np.linalg.norm(xa)
    ya = np.cross(ps, xa)
    c0 = Cs.mean(axis=1)
    C2 = np.vstack([xa, ya]) @ (Cs - c0[:, None])
    if gid == 3:
        n = C2.shape[1]
        D = np.sqrt(np.sum((C2[:, :, None] - C2[:, None, :]) ** 2, axis=0))
        np.fill_diagonal(D, np.inf)
        # MATLAB's find(D < t) lists (row iq, col jq) in column-major order: read D.T row-major
        jq, iq = np.nonzero(D.T < 1.05 * np.min(D))
        angs = np.zeros(len(iq))
        for q in range(len(iq)):
            dv = C2[:, jq[q]] - C2[:, iq[q]]
            angs[q] = np.mod(math.atan2(dv[1], dv[0]), np.pi / 3)
        tile = {'kind': 'hex', 'a': w / 2, 'flat_ang': float(np.angle(np.mean(np.exp(1j * 6 * angs))) / 6),
                'ps': ps, 'xa': xa, 'ya': ya}
    else:
        R = _pie_rings(C2, w)
        sel = R['iring'] == 1
        az = np.arctan2(C2[1, sel], C2[0, sel])
        tile = {'kind': 'pie', 'w': w, 'g': gp, 'ks': ks, 'C2': C2, 'c0': c0, 'rc': R['rc'],
                'isctr': R['isctr'], 'rings': R['rings'], 'iring': R['iring'], 'nmem': R['nmem'],
                'flat_ang': float(np.angle(np.mean(np.exp(1j * 6 * az))) / 6),
                'ps': ps, 'xa': xa, 'ya': ya}
    return tile


def pie_tile_(tile, k):
    """``pie_tile_`` (view_rx.m 869-897): the global boundary polyline (3 x n, open) of pie
    Segment element k (1-based)."""
    i = tile['ks'].index(k)
    w, g = tile['w'], tile['g']

    def lift(P2):
        return tile['c0'][:, None] + np.outer(tile['xa'], P2[0]) + np.outer(tile['ya'], P2[1])
    if tile['isctr'][i]:
        phic = tile['flat_ang'] + np.pi / 6 + np.arange(6) * np.pi / 3
        return lift(((w - g) / 2 / np.cos(np.pi / 6)) * np.vstack([np.cos(phic), np.sin(phic)]))
    rc = tile['rc'][i]
    a0 = math.atan2(tile['C2'][1, i], tile['C2'][0, i])
    ir = int(tile['iring'][i])
    has_outer = ir < len(tile['rings'])
    inner_ring = ir == 1
    ctr_any = bool(np.any(tile['isctr']))
    W = _pie_wedge_geom(a0, 2 * np.pi / tile['nmem'][ir - 1], rc, w, g, 0.0, has_outer,
                        inner_ring and ctr_any)
    tho = np.linspace(W['th1'], W['th2'], 25)
    if inner_ring and ctr_any:
        P2 = np.hstack([W['A'][:, None], W['ro'] * np.vstack([np.cos(tho), np.sin(tho)]), W['B'][:, None]])
    else:
        thi = np.linspace(W['ti2'], W['ti1'], 25)
        P2 = np.hstack([W['ro'] * np.vstack([np.cos(tho), np.sin(tho)]),
                        W['ri'] * np.vstack([np.cos(thi), np.sin(thi)])])
    return lift(P2)


# =====================================================================================
# drawing
# =====================================================================================
def _rgba(c, a):
    c = np.asarray(c, dtype=float)
    return (float(c[0]), float(c[1]), float(c[2]), float(a))


def render(sc, ax, view=(-35.0, 18.0), pad=0.05, triad=False, frame=True):
    """Draw a scene into the 2-D matplotlib axes ``ax`` by an orthographic projection.

    ``view`` is ``(az, el)`` in MATLAB's ``view`` convention, or a camera dict
    (``right``, ``up``, ``fwd``).  Painter's algorithm: every face, line segment, marker point
    and text is one item at the mean depth of its vertices, drawn from the farthest to the
    nearest; consecutive items of one kind are batched into one collection, with increasing
    zorder.  Equal aspect; the limits frame the projected content plus ``pad`` (fraction).
    ``triad`` adds the small X, Y, Z direction triad at the lower left.  Returns ``ax``.
    """
    cam = view if isinstance(view, dict) else camera(*view)
    order = paint_order(sc, cam)
    objs = sc["objs"]
    ax.set_aspect('equal', adjustable='datalim')
    pts = [it["xy"] for it in order]
    if pts:
        allp = np.vstack(pts)
        allp = allp[np.all(np.isfinite(allp), axis=1)]
        lo, hi = allp.min(axis=0), allp.max(axis=0)
        ext = np.maximum(hi - lo, 1e-12)
        lo, hi = lo - pad * ext, hi + pad * ext
        ax.set_xlim(lo[0], hi[0])
        ax.set_ylim(lo[1], hi[1])

    z = 1.0
    i = 0
    n = len(order)
    while i < n:
        it = order[i]
        kind = it["kind"]
        o = objs[it["obj"]]
        key = (kind, o["ls"]) if kind == "seg" else (kind, o["marker"]) if kind == "pt" else (kind,)
        j = i
        while j < n:
            oj = objs[order[j]["obj"]]
            kj = order[j]["kind"]
            kj_key = (kj, oj["ls"]) if kj == "seg" else (kj, oj["marker"]) if kj == "pt" else (kj,)
            if kj_key != key:
                break
            j += 1
        run = order[i:j]
        if kind == "face":
            polys, fcs, ecs, lws = [], [], [], []
            for r in run:
                po = objs[r["obj"]]
                polys.append(r["xy"])
                fcs.append((0, 0, 0, 0) if isinstance(po["face"], str) else _rgba(po["face"], po["face_alpha"]))
                if isinstance(po["edge"], str):
                    # no edge color: the edge in the face's own color and alpha, 0.3 pt, closes the seams
                    # between adjacent faces (antialiasing)
                    # only on opaque faces: on translucent ones the strokes add up to a dark mesh
                    seam = not isinstance(po["face"], str) and po["face_alpha"] >= 1.0
                    ecs.append(_rgba(po["face"], po["face_alpha"]) if seam else (0, 0, 0, 0))
                    lws.append(0.3 if seam else po["lw"])
                else:
                    ecs.append(_rgba(po["edge"], po["edge_alpha"]))
                    lws.append(po["lw"])
            ax.add_collection(PolyCollection(polys, facecolors=fcs, edgecolors=ecs, linewidths=lws,
                                             antialiaseds=True, zorder=z))
        elif kind == "seg":
            segs = [r["xy"] for r in run]
            cols = [_rgba(objs[r["obj"]]["color"], objs[r["obj"]]["alpha"]) for r in run]
            lws = [objs[r["obj"]]["lw"] for r in run]
            ls = {"-": "solid", "--": "dashed", ":": "dotted", "-.": "dashdot"}.get(o["ls"], "solid")
            ax.add_collection(LineCollection(segs, colors=cols, linewidths=lws, linestyles=ls, zorder=z))
        elif kind == "pt":
            xy = np.vstack([r["xy"] for r in run])
            mk = {"o": "o", "square": "s", ".": "."}.get(o["marker"], "o")
            fc = [(_rgba(objs[r["obj"]]["mface"], 1.0) if not isinstance(objs[r["obj"]]["mface"], str)
                   else _rgba(objs[r["obj"]]["color"], objs[r["obj"]]["alpha"])) for r in run]
            ec = [(_rgba(objs[r["obj"]]["medge"], 1.0) if not isinstance(objs[r["obj"]].get("medge", "none"), str)
                   else (0, 0, 0, 0)) for r in run]
            ax.scatter(xy[:, 0], xy[:, 1], s=[max(objs[r["obj"]]["msize"], 1.0) ** 2 for r in run],
                       c=fc, marker=mk, edgecolors=ec, linewidths=0.5, zorder=z)
        else:   # text
            for r in run:
                to = objs[r["obj"]]
                ax.text(r["xy"][0, 0], r["xy"][0, 1], to["str"], fontsize=to.get("size", 8),
                        color=tuple(to.get("color", (0.15, 0.2, 0.35))), ha='center', va='center',
                        zorder=z, clip_on=True)
        z += 0.001
        i = j

    if frame:
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_color('#c8c8c8')
            sp.set_linewidth(0.8)
    else:
        ax.set_axis_off()
    if triad:
        _draw_triad(ax, cam)
    return ax


def _draw_triad(ax, cam):
    """The small X/Y/Z triad at the lower left: the projected directions of +X, +Y, +Z (MATLAB
    shows a 3-D box with X, Y, Z labels; this is the stated departure)."""
    R, U, _ = screen_axes(cam)
    ox, oy, L = 0.07, 0.10, 0.06
    for name, e in (('X', np.array([1.0, 0, 0])), ('Y', np.array([0, 1.0, 0])), ('Z', np.array([0, 0, 1.0]))):
        sx, sy = float(R @ e), float(U @ e)
        tip = (ox + L * sx, oy + L * sy)
        ax.annotate('', xy=tip, xytext=(ox, oy), xycoords='axes fraction', textcoords='axes fraction',
                    arrowprops=dict(arrowstyle='-|>', color='#555555', lw=0.8, shrinkA=0, shrinkB=0),
                    zorder=1000)
        ax.annotate(name, xy=(ox + 1.35 * L * sx, oy + 1.35 * L * sy), xycoords='axes fraction',
                    ha='center', va='center', fontsize=7, color='#333333', zorder=1000)


def _split_opts(opts):
    ax = opts.pop('ax', None)
    save = opts.pop('save', '')
    opts.pop('visible', None)
    return ax, save


def view_rx(**opts):
    """3-D visualization of the LOADED prescription (port of ``macos.view_rx``): the optics as
    solid bodies, the traced ray bundle, labels and the metrology beams if any.

    Keyword options are MATLAB's name-value pairs (see :func:`scene`), plus ``ax`` (a matplotlib
    axes to draw into instead of a new 980 x 640 px figure), ``save`` (a PNG path, written at 150
    dpi) and ``visible`` (accepted, ignored).  ``view=(az, el)`` is MATLAB's ``view``.  Returns
    the matplotlib Figure.

    With ``geometry=True`` no figure is made and :func:`scene`'s geometry dict is returned.

    Engine: traces (see :func:`scene`); leaves the ray history off.
    """
    ax, save = _split_opts(opts)
    sc = scene(**opts)
    if opts.get('geometry'):
        return sc
    if ax is None:
        fig = Figure(figsize=(980 / 96, 640 / 96), dpi=150)
        FigureCanvasAgg(fig)
        ax = fig.add_subplot(1, 1, 1)
        fig.subplots_adjust(left=0.03, right=0.97, bottom=0.04, top=0.92)
    else:
        fig = ax.figure
    render(sc, ax, view=sc["view"], pad=0.05, triad=True, frame=True)
    ax.set_title(sc["title"], fontsize=10, fontweight='bold')
    if save:
        fig.savefig(save, dpi=150)
    return fig


def std_scene(front=(75, 12), back=(-75, 12), iso=(-35, 22), side=(0, 0), args=None, title=''):
    """The data of ``view_std.m`` lines 38-61 and 74-79 and 116-118: the beam frame, and for each
    panel its scene, camera and title.

    ``front``/``back``/``iso``/``side`` are ``(az, el)`` in degrees in the beam frame (None or
    empty omits the panel); ``args`` is a dict of view_rx options forwarded to every panel.
    Returns ``dict(title, beam=(b, xb, yb), panels=[dict(title, az, el, scene, camera)])``.

    Engine: one trace with the history on (off again), then one :func:`scene` per panel.
    """
    if not _macos.has_rx():
        raise RuntimeError('macos:view_std:noRx -- no prescription is loaded in the engine')
    args = dict(args or {})
    _macos.ray_hist('on')
    try:
        _, nr, _ = _macos.trace_rays(int(_macos.num_elt()))
        hh = _macos.ray_pos_hist(int(nr))
    finally:
        _macos.ray_hist('off')
    P, ok = hh['P'], hh['ok']
    c0 = P[:, ok[:, 0], 0].mean(axis=1)
    jj = int(np.nonzero(np.any(ok[:, 1:], axis=0))[0][0]) + 1       # first reached surface (slot)
    c1 = P[:, ok[:, jj], jj].mean(axis=1)
    b = c1 - c0
    b = b / np.linalg.norm(b)
    i0 = int(np.argmin(np.abs(b)))
    xb = np.zeros(3)
    xb[i0] = 1.0
    xb = xb - np.dot(xb, b) * b
    xb = xb / np.linalg.norm(xb)
    yb = np.cross(b, xb)

    spec = [(front, 'front view (behind source)'), (back, 'back view'), (iso, 'iso view'),
            (side, 'side view')]
    panels = []
    for ang, name in spec:
        if ang is None or len(ang) == 0:
            continue
        sc = scene(**dict(dict(title=name), **args))      # a title in args wins, as in MATLAB
        a1, a2 = math.radians(ang[0]), math.radians(ang[1])
        f = math.cos(a2) * (math.cos(a1) * xb + math.sin(a1) * b) + math.sin(a2) * yb
        panels.append({'title': sc['title'], 'az': float(ang[0]), 'el': float(ang[1]), 'scene': sc,
                       'camera': _camera_from(f, yb)})
    if not title:
        title = f'{int(_macos.num_elt())} elements -- standard views'
    return {'title': title, 'beam': (b, xb, yb), 'panels': panels}


def view_std(front=(75, 12), back=(-75, 12), iso=(-35, 22), side=(0, 0), args=None, title='',
             save='', visible=True):
    """Standard 3-view layout figure of the LOADED prescription (port of ``macos.view_std``):
    four beam-aligned panels (front, back, iso, side) in a near-square grid of 720 x 620 px
    tiles (capped at 2400 x 1800), light source at the left in the iso and side panels.

    ``args`` is a dict of :func:`view_rx` options for every panel (e.g. ``dict(glass='section')``);
    ``save`` a PNG path (150 dpi); ``visible`` is accepted and ignored.  Returns the Figure.
    Engine: traces (see :func:`std_scene`); leaves the ray history off.
    """
    ss = std_scene(front, back, iso, side, args, title)
    panels = ss['panels']
    np_ = len(panels)
    ncol = int(math.ceil(math.sqrt(np_)))
    nrow = int(math.ceil(np_ / ncol))
    W, H = min(ncol * 720, 2400), min(nrow * 620, 1800)
    fig = Figure(figsize=(W / 96, H / 96), dpi=150)
    FigureCanvasAgg(fig)
    axs = fig.subplots(nrow, ncol, squeeze=False)
    fig.subplots_adjust(left=0.01, right=0.99, bottom=0.01, top=0.93, wspace=0.02, hspace=0.08)
    for q, pn in enumerate(panels):
        ax = axs[q // ncol][q % ncol]
        render(pn['scene'], ax, view=pn['camera'], pad=0.10, triad=False, frame=False)
        ax.set_title(pn['title'], fontsize=10, fontweight='bold')
    for q in range(np_, nrow * ncol):
        axs[q // ncol][q % ncol].set_axis_off()
    fig.suptitle(ss['title'], fontsize=12)
    if save:
        fig.savefig(save, dpi=150)
    return fig
