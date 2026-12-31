"""pymacos.view against MATLAB's own drawn objects.

The reference (view_ref/*.mat, exported by view_ref/export_view_ref.m) holds every patch, line and
text MATLAB's macos.view_rx / macos.view_std created, with coordinates: twenty-three cases on eleven decks, and
macos.view_check's table for each deck.  The Python
scene must build the same objects: same sequence, same coordinates to 1e-9 of the scene's size.

Tests 1 to 5 build the scene with MATLAB's own bundle basis (read back from the reference's
source-plane ring: for a round pupil the SVD's orientation is rounding noise, and the Python viewer
fixes it by a rule instead; test 3c checks the default basis).

Run from this folder:  MPLBACKEND=Agg python -m pytest test_view.py -q -p no:cacheprovider -rs
"""
import contextlib
import os
import re
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest
import scipy.io as sio

import context  # noqa: F401  (puts SRC on sys.path)
import pymacos.macos as pymacos
import pymacos.view as view

HERE = Path(__file__).resolve().parent
REF = HERE / 'view_ref'
ROOT = HERE.parents[2]
CASS = ROOT / 'docs' / 'macos-manual' / 'examples' / 'CassWithExitPupil.in'
CAM = ROOT / 'app' / 'mmacos' / 'templates' / '36_cameras' / 'small_camera' / 'small_camera.in'
DEMO = ROOT / 'app' / 'mmacos' / 'templates' / '60_visualization' / 'view_rx_demo'
# the decks of the demo folder name a grid file beside them: the engine must have that folder as its working
# directory when the deck is loaded and traced
RX = ROOT / 'app' / 'mmacos' / 'tests' / 'Rx'
APERTURE_DECKS = ('offaxis', 'clip_xy', 'rect', 'ellipse', 'hex', 'oversize')     # tst_view_<name>.in
DECKS = {'cass': CASS, 'cam': CAM, 'hex': DEMO / 'e5hex1.in', 'pie': DEMO / 'e5pie.in',
         'met': DEMO / 'e5mono_met.in', **{f'ap_{n}': RX / f'tst_view_{n}.in' for n in APERTURE_DECKS}}
CASS_NAMES = [f'P{k}' for k in range(1, 7)]       # the Cassegrain deck has 6 elements
IN_DEMO = ('hex', 'pie', 'met')

TOL = 1e-9          # of the scene's size, for coordinates
GLASS = np.array([0.55, 0.75, 0.95])
GAPS = np.array([[39.88054, 41.38168], [41.38168, 45.33138], [47.63008, 51.63058]])  # the deck's glass VptElt z


# -----------------------------------------------------------------------------------------
# the reference
# -----------------------------------------------------------------------------------------
def load_ref(name):
    """The reference file as ``dict(axes=[...], name, suptitle, figpos)``; each axes has ``objs``
    (a list of the mat_struct objects), ``title``, ``cam_pos``, ``cam_tgt``, ``cam_up``, ``view``."""
    d = sio.loadmat(str(REF / f'{name}.mat'), squeeze_me=True, struct_as_record=False)
    ax = d['axes']
    ax = list(ax) if isinstance(ax, np.ndarray) else [ax]
    for a in ax:
        o = a.objs
        a.objs = list(o) if isinstance(o, np.ndarray) else [o]
    return {'axes': ax, 'name': str(d['name']), 'suptitle': str(d['suptitle']), 'figpos': d['figpos']}


def _points(sc_objs):
    pts = []
    for o in sc_objs:
        if o['type'] == 'patch':
            pts.append(np.asarray(o['V']))
        elif o['type'] == 'line':
            pts.append(np.asarray(o['P']))
        else:
            pts.append(np.asarray(o['pos'])[None, :])
    P = np.vstack(pts)
    P = np.where(np.isfinite(P), P, np.nan)
    return P


def scene_size_of(sc):
    return scene_size(sc['objs'])


def scene_size(objs):
    """The largest coordinate range over all objects."""
    P = _points(objs)
    return float(np.max(np.nanmax(P, axis=0) - np.nanmin(P, axis=0)))


def _rgb_eq(a, b, tol=1e-12):
    if isinstance(a, str) or isinstance(b, str):
        return isinstance(a, str) and isinstance(b, str) and a == b
    return np.max(np.abs(np.asarray(a, float) - np.asarray(b, float))) <= tol


def _ref_faces(F):
    F = np.asarray(F, dtype=float)
    if F.ndim == 1:
        F = F[None, :]
    return [[int(x) - 1 for x in row if np.isfinite(x)] for row in F]


def compare_types(objs, ref_objs):
    """Test 1: the same number of objects, the same sequence of types."""
    got = [o['type'] for o in objs]
    ref = [str(o.type) for o in ref_objs]
    return got == ref, f'{len(got)} objects vs reference {len(ref)}; first difference at ' + \
        str(next((i for i, (a, b) in enumerate(zip(got, ref)) if a != b), min(len(got), len(ref))))


def compare_patches(objs, ref_objs):
    """Test 2: every patch.  Returns (failures, worst V difference / scene size, index of the worst)."""
    size = scene_size(objs)
    fails, worst, where = [], 0.0, None
    for i, (o, r) in enumerate(zip(objs, ref_objs)):
        if o['type'] != 'patch' or str(r.type) != 'patch':
            continue
        V = np.asarray(r.V, float).reshape(-1, 3)
        if o['V'].shape != V.shape:
            fails.append(f'patch {i}: V shape {o["V"].shape} vs {V.shape}')
            continue
        dv = float(np.max(np.abs(o['V'] - V))) / size if V.size else 0.0
        if dv > worst:
            worst, where = dv, i
        if dv > TOL:
            fails.append(f'patch {i}: V differs by {dv:.3g} of the scene size')
        if o['F'] != _ref_faces(r.F):
            fails.append(f'patch {i}: F differs')
        if not _rgb_eq(o['face'], r.face):
            fails.append(f'patch {i}: face {o["face"]} vs {r.face}')
        if not _rgb_eq(o['edge'], r.edge):
            fails.append(f'patch {i}: edge {o["edge"]} vs {r.edge}')
        for key in ('face_alpha', 'edge_alpha', 'lw'):
            if abs(o[key] - float(getattr(r, key))) > 1e-12:
                fails.append(f'patch {i}: {key} {o[key]} vs {getattr(r, key)}')
    return fails, worst, where


def compare_lines(objs, ref_objs):
    """Test 3: every line (color rgb only; MATLAB does not export a line's alpha)."""
    size = scene_size(objs)
    fails, worst, where = [], 0.0, None
    for i, (o, r) in enumerate(zip(objs, ref_objs)):
        if o['type'] != 'line' or str(r.type) != 'line':
            continue
        R = np.column_stack([np.atleast_1d(np.asarray(r.X, float)), np.atleast_1d(np.asarray(r.Y, float)),
                             np.atleast_1d(np.asarray(r.Z, float))])
        if o['P'].shape != R.shape:
            fails.append(f'line {i}: P shape {o["P"].shape} vs {R.shape}')
            continue
        if not np.array_equal(np.isnan(o['P']), np.isnan(R)):
            fails.append(f'line {i}: NaN rows differ')
            continue
        fin = np.isfinite(R)
        dv = float(np.max(np.abs(o['P'][fin] - R[fin]))) / size if fin.any() else 0.0
        if dv > worst:
            worst, where = dv, i
        if dv > TOL:
            fails.append(f'line {i}: P differs by {dv:.3g} of the scene size')
        # A marker-only line (LineStyle none) shows its marker's face and edge, never its Color: MATLAB leaves that
        # Color to the axes' color order (whatever index is current), so it is not compared.  The marker's face is.
        if str(r.ls) != 'none':
            if not _rgb_eq(o['color'], np.asarray(r.color, float)[:3]):
                fails.append(f'line {i}: color {o["color"]} vs {r.color}')
        else:
            if isinstance(r.mface, str) or isinstance(o['mface'], str):
                same = isinstance(r.mface, str) and isinstance(o['mface'], str) and str(r.mface) == o['mface']
            else:
                same = _rgb_eq(o['mface'], np.asarray(r.mface, float)[:3])
            if not same:
                fails.append(f'line {i}: marker face {o.get("mface")} vs {r.mface}')
            if abs(float(o['msize']) - float(r.msize)) > 1e-12:
                fails.append(f'line {i}: marker size {o["msize"]} vs {r.msize}')
        if abs(o['lw'] - float(r.lw)) > 1e-12:
            fails.append(f'line {i}: lw {o["lw"]} vs {r.lw}')
        if o['ls'] != str(r.ls):
            fails.append(f'line {i}: ls {o["ls"]!r} vs {r.ls!r}')
        if o['marker'] != str(r.marker):
            fails.append(f'line {i}: marker {o["marker"]!r} vs {r.marker!r}')
    return fails, worst, where


def compare_texts(objs, ref_objs):
    """Test 4: every text."""
    size = scene_size(objs)
    fails, worst, where = [], 0.0, None
    for i, (o, r) in enumerate(zip(objs, ref_objs)):
        if o['type'] != 'text' or str(r.type) != 'text':
            continue
        if o['str'] != str(r.str).strip():
            fails.append(f'text {i}: {o["str"]!r} vs {r.str!r}')
        dv = float(np.max(np.abs(o['pos'] - np.asarray(r.pos, float)))) / size
        if dv > worst:
            worst, where = dv, i
        if dv > TOL:
            fails.append(f'text {i}: pos differs by {dv:.3g} of the scene size')
    return fails, worst, where


# -----------------------------------------------------------------------------------------
# the engine session: one process, init once; the decks are loaded on demand
# -----------------------------------------------------------------------------------------
class Session:
    def __init__(self):
        pymacos.init(256)
        self.deck = None
        self.cache = {}

    @contextlib.contextmanager
    def at(self, deck):
        """Load the deck if it is not the loaded one and, for a demo deck, hold its folder as the working
        directory (loading and tracing); the working directory is restored afterwards."""
        old = os.getcwd()
        try:
            if deck in IN_DEMO:
                os.chdir(DEMO)
            self.use(deck)
            yield
        finally:
            os.chdir(old)

    def use(self, deck):
        if self.deck != deck:
            if deck in IN_DEMO:
                assert Path(os.getcwd()).resolve() == DEMO.resolve(), 'use sess.at() for a demo deck'
            pymacos.load(DECKS[deck])
            if deck == 'cam':
                pymacos.stop(4)
            self.deck = deck

    def get(self, key, deck, fn):
        if key not in self.cache:
            with self.at(deck):
                self.cache[key] = fn()
        return self.cache[key]


def ref_ring_basis(ref_objs):
    """The (u1, u2, u3) basis MATLAB's svd gave pick_bundle_, read back from the reference's own
    source-plane ring (the last 91-point line: c + rmax (u1 cos t + u2 sin t), t = 0..2 pi).

    For a round pupil the two leading singular values are equal, so the orientation of u1, u2 in
    their plane is set by rounding noise and differs between LAPACK builds; it cannot be derived
    from the data.  Given the basis, everything else of the bundle is determined."""
    ring = [o for o in ref_objs if str(o.type) == 'line' and np.atleast_1d(o.X).size == 91]
    if not ring:
        return None
    r = ring[-1]
    R = np.column_stack([np.asarray(r.X, float), np.asarray(r.Y, float), np.asarray(r.Z, float)])
    c = R[:-1].mean(axis=0)
    rm = np.linalg.norm(R[0] - c)
    u1 = (R[0] - c) / rm
    t = 2 * np.pi / 90
    u2 = ((R[1] - c) / rm - u1 * np.cos(t)) / np.sin(t)
    u2 = u2 / np.linalg.norm(u2)
    u3 = np.cross(u1, u2)
    return np.column_stack([u1, u2, u3])


def ref_basis_pair(ref_objs):
    """MATLAB's (u1, u2), the ``bundle_basis`` that makes the Python scene equal MATLAB's."""
    B = ref_ring_basis(ref_objs)
    return None if B is None else (B[:, 0], B[:, 1])


@pytest.fixture(scope='module')
def sess():
    return Session()


# name -> (deck, kwargs of scene, the reference)
SCENE_CASES = {
    'cass_default': ('cass', dict()),
    'cass_returns': ('cass', dict(returns=True)),
    'cass_outline_rim': ('cass', dict(bodies='outline', bundle='rim', nrays=10)),
    'cass_side_2x6': ('cass', dict(view=(0, 0), nrings=2, nspokes=6)),
    'cam_solid': ('cam', dict(show='beam', labels=False, glass='solid')),
    'cam_section': ('cam', dict(show='beam', labels=False, glass='section', view=(0, 0))),
    'seg_default': ('hex', dict()),
    'pie_default': ('pie', dict()),
    'met_default': ('met', dict()),
    'met_only': ('met', dict(show='met')),
    'met_patch_fans': ('met', dict(bodies='patch', bundle='fans', nrays=7)),
    'cass_patch_fans': ('cass', dict(bodies='patch', bundle='fans')),
    'cass_elts_hide': ('cass', dict(elts=(2, 5), hide=[3])),
    'cass_names': ('cass', dict(label_by='name', names=CASS_NAMES)),
    **{f'ap_{n}': (f'ap_{n}', dict()) for n in APERTURE_DECKS},       # ap_oversize warns OutlineReplaced
}
BASIS_FROM = {'cass_elts_hide': 'cass_default'}
# Rays of an exact tie.  pick_bundle_ takes the FIRST ray among those equally near a ring target; MATLAB's min takes
# whichever rounding leaves smallest.  The ap_oversize deck is symmetric in x and two targets lie on the y axis: the
# rays at x = -0.1026 and x = +0.1026 tie (their distances differ by 3e-15 and 4e-14 of themselves).  MATLAB drew
# the +x ray, Python draws the -x one.  Measured 2026-12-31: Python's lines 44 and 48 are MATLAB's with x mirrored,
# to 6e-17 of the scene size; unmirrored they differ by 6.8e-3.  Test 3 compares those two lines mirrored, so it
# fails if either ray changes, in either language.  case -> {object index: mirrored axis}
MIRROR_TIES = {'ap_oversize': {44: 0, 48: 0}}
STD_CASES = {'cass_std': ('cass', dict()), 'cam_std': ('cam', dict(args=dict(glass='section'))),
             'seg_std': ('hex', dict())}


def get_scene(sess, name):
    """The scene with MATLAB's bundle basis (tests 1 to 4, 6, 8, ...)."""
    deck, kw = SCENE_CASES[name]
    # an element range draws no source ring (k0 > 0): MATLAB's basis is then read from the same deck's full scene
    src = BASIS_FROM.get(name, name)
    return sess.get(name, deck, lambda: view.scene(bundle_basis=ref_basis_pair(load_ref(src)['axes'][0].objs), **kw))


def get_scene_default(sess, name):
    """The scene with the default (rule-fixed) bundle basis."""
    deck, kw = SCENE_CASES[name]
    return sess.get(name + '/default', deck, lambda: view.scene(**kw))


def get_std(sess, name):
    """view_std's data with the default bundle basis (cameras, beam frame)."""
    deck, kw = STD_CASES[name]
    return sess.get(name, deck, lambda: view.std_scene(**kw))


# -----------------------------------------------------------------------------------------
# 1-4: the scene against the reference
# -----------------------------------------------------------------------------------------
@pytest.mark.parametrize('name', list(SCENE_CASES))
def test_1_objects_and_title(sess, name):
    sc = get_scene(sess, name)
    ref = load_ref(name)['axes'][0]
    ok, msg = compare_types(sc['objs'], ref.objs)
    assert ok, msg
    assert sc['title'] == str(ref.title)


@pytest.mark.parametrize('name', list(SCENE_CASES))
def test_2_patches(sess, name):
    sc = get_scene(sess, name)
    ref = load_ref(name)['axes'][0]
    fails, _, _ = compare_patches(sc['objs'], ref.objs)
    assert not fails, fails[:5]


def _tie_gaps(sess, name, objs, ref_objs):
    """For each line of MIRROR_TIES: that Python's ray a and MATLAB's ray b (the lines' source-plane points) are
    both minimizers of one ring target of pick_bundle_, rebuilt here with its own arithmetic (default rings and
    spokes).  Returns {object index: (|d2b - d2a| / d2a, d2a / min d2 over the live rays - 1)}."""
    deck, kw = SCENE_CASES[name]
    u1, u2 = ref_basis_pair(ref_objs)
    with sess.at(deck):
        G = view.scene(geometry=True, bundle_basis=(u1, u2), **kw)
    P0, ok0 = G['h']['P'][:, :, 0], G['h']['ok'][:, 0]
    d = P0 - P0[:, ok0].mean(axis=1, keepdims=True)
    x, y = np.asarray(u1) @ d, np.asarray(u2) @ d
    r, th = np.hypot(x, y), np.arctan2(y, x)
    live = np.nonzero(ok0)[0]
    targets = []
    for j in range(1, 4):                                   # nrings = 3, nspokes = 8
        rt = j / 3 * 0.98 * r[live].max()
        for at in np.pi / 8 * (j % 2) + 2 * np.pi * np.arange(8) / 8:
            targets.append((r - rt) ** 2 + (rt * (np.mod(th - at + np.pi, 2 * np.pi) - np.pi)) ** 2)
    size = scene_size(objs)

    def ray(point):
        dist = np.linalg.norm(P0.T - point, axis=1)
        i = int(np.argmin(dist))
        assert dist[i] <= 1e-9 * size
        return i
    out = {}
    for i in MIRROR_TIES[name]:
        o = ref_objs[i]
        a = ray(np.asarray(objs[i]['P'], float)[0])
        b = ray(np.array([np.atleast_1d(o.X)[0], np.atleast_1d(o.Y)[0], np.atleast_1d(o.Z)[0]], float))
        assert a != b
        d2 = min(targets, key=lambda q: q[a])
        out[i] = (float(abs(d2[b] - d2[a]) / d2[a]), float(d2[a] / d2[live].min() - 1))
    return out


@pytest.mark.parametrize('name', list(SCENE_CASES))
def test_3_lines(sess, name):
    sc = get_scene(sess, name)
    ref = load_ref(name)['axes'][0]
    objs = sc['objs']
    if name in MIRROR_TIES:
        for i, (gap, above) in _tie_gaps(sess, name, objs, ref.objs).items():
            assert gap <= 1e-9 and above <= 1e-9, (i, gap, above)
        objs = list(objs)
        for i, axis in MIRROR_TIES[name].items():
            P = np.array(objs[i]['P'], dtype=float)
            P[:, axis] = -P[:, axis]
            objs[i] = dict(objs[i], P=P)
    fails, _, _ = compare_lines(objs, ref.objs)
    assert not fails, fails[:5]


@pytest.mark.parametrize('name', list(SCENE_CASES))
def test_4_texts(sess, name):
    sc = get_scene(sess, name)
    ref = load_ref(name)['axes'][0]
    fails, _, _ = compare_texts(sc['objs'], ref.objs)
    assert not fails, fails[:5]


def _ray_lines(objs, ray_cols):
    """Indices of the lines that are drawn rays (colors of the ray and vignetted rays)."""
    out = []
    for i, o in enumerate(objs):
        t = o['type'] if isinstance(o, dict) else str(o.type)
        if t != 'line':
            continue
        col = np.asarray(o['color'] if isinstance(o, dict) else o.color, float)[:3]
        if any(np.max(np.abs(col - c)) < 1e-12 for c in ray_cols):
            out.append(i)
    return out


RAY_COLS = [np.array([0.0, 0.62, 0.10]), np.array([0.85, 0.25, 0.20])]


def _first_pts(objs, idx, ref):
    pts = []
    for i in idx:
        o = objs[i]
        pts.append([float(np.atleast_1d(o.X)[0]), float(np.atleast_1d(o.Y)[0]), float(np.atleast_1d(o.Z)[0])]
                   if ref else o['P'][0])
    return np.array(pts)


@pytest.mark.parametrize('name', list(SCENE_CASES))
def test_3c_default_basis(sess, name):
    """The default bundle basis (a rule, not MATLAB's rounding noise): the same line objects (count, colors,
    widths) as the reference; the source ring has the reference's centre and radius and lies in its plane;
    every drawn ray starts at a source-plane point of the ray history; the sorted radial distances of the
    drawn rays from the chief ray equal the reference's to within one grid pitch of the source plane.
    (A scene without a source ring has no basis to compare: legacy fans, metrology only, an element range.)"""
    from scipy.spatial import cKDTree
    sc = get_scene_default(sess, name)
    ref = load_ref(name)['axes'][0]
    size = scene_size_of(sc)
    lines = [o for o in sc['objs'] if o['type'] == 'line']
    rlines = [o for o in ref.objs if str(o.type) == 'line']
    assert len(lines) == len(rlines)
    for a, b in zip(lines, rlines):
        assert abs(a['lw'] - float(b.lw)) < 1e-12
        if str(b.ls) != 'none':                  # a marker-only line's Color is not drawn (see compare_lines)
            assert _rgb_eq(a['color'], np.asarray(b.color, float)[:3])
    rr = [o for o in ref.objs if str(o.type) == 'line' and np.atleast_1d(o.X).size == 91]
    ring = [o for o in sc['objs'] if o['type'] == 'line' and len(o['P']) == 91]
    assert len(ring) == len(rr)
    if not rr:
        return                              # no source-plane ring (legacy fans, metrology only, an element range)
    rr, ring = rr[-1], ring[-1]['P']
    rring = np.column_stack([np.asarray(rr.X, float), np.asarray(rr.Y, float), np.asarray(rr.Z, float)])
    c, rc = ring[:-1].mean(axis=0), rring[:-1].mean(axis=0)
    rad, rrad = np.linalg.norm(ring[0] - c), np.linalg.norm(rring[0] - rc)
    assert np.max(np.abs(c - rc)) / size < 1e-9
    assert abs(rad - rrad) / size < 1e-9
    nrm = np.cross(rring[0] - rc, rring[23] - rc)
    nrm = nrm / np.linalg.norm(nrm)
    assert np.max(np.abs((ring - rc) @ nrm)) / size < 1e-9               # in the reference ring's plane
    # the drawn rays
    deck = SCENE_CASES[name][0]
    with sess.at(deck):
        _, h, _, _ = view._harvest()
    P0 = h['P'][:, :, 0][:, h['ok'][:, 0]].T
    idx = _ray_lines(sc['objs'], RAY_COLS)
    ridx = _ray_lines(ref.objs, RAY_COLS)
    assert len(idx) == len(ridx) and len(idx) > 0
    first = _first_pts(sc['objs'], idx, False)
    d, _ = cKDTree(P0).query(first)
    assert np.max(d) / size < 1e-9                                       # a source-plane point of the history
    pitch = float(np.median(cKDTree(P0).query(P0, k=2)[0][:, 1]))
    chief = P0[np.argmin(np.linalg.norm(P0 - c, axis=1))]                # the chief ray at the source plane
    rs = np.sort(np.linalg.norm(first - chief, axis=1))
    rrs = np.sort(np.linalg.norm(_first_pts(ref.objs, ridx, True) - chief, axis=1))
    assert np.max(np.abs(rs - rrs)) <= pitch, (np.max(np.abs(rs - rrs)), pitch)


# -----------------------------------------------------------------------------------------
# 5: view_std cameras and panels
# -----------------------------------------------------------------------------------------
@pytest.mark.parametrize('name', list(STD_CASES))
def test_5_view_std_cameras_and_panels(sess, name):
    """Cameras against MATLAB's exported camera; each panel's scene (MATLAB's bundle basis from that panel's
    reference ring) equals the reference axes' objects by the rules of tests 1 to 4."""
    ss = get_std(sess, name)
    deck, kw = STD_CASES[name]
    ref = load_ref(name)
    assert len(ss['panels']) == len(ref['axes']) == 4
    assert ss['title'] == ref['suptitle']
    for pn, ra in zip(ss['panels'], ref['axes']):
        d = np.asarray(ra.cam_tgt, float) - np.asarray(ra.cam_pos, float)
        d = d / np.linalg.norm(d)
        assert np.max(np.abs(pn['camera']['fwd'] - d)) < 1e-9, pn['title']
        assert np.max(np.abs(pn['camera']['up'] - np.asarray(ra.cam_up, float))) < 1e-9, pn['title']
        assert pn['title'] == str(ra.title)
        assert pn['scene']['title'] == str(ra.title)
        with sess.at(deck):
            sc = view.scene(**dict(kw.get('args', {}), title=pn['title'], bundle_basis=ref_basis_pair(ra.objs)))
        ok, msg = compare_types(sc['objs'], ra.objs)
        assert ok, (pn['title'], msg)
        for fn in (compare_patches, compare_lines, compare_texts):
            fails, worst, where = fn(sc['objs'], ra.objs)
            assert not fails, (pn['title'], fn.__name__, worst, where, fails[:5])


# -----------------------------------------------------------------------------------------
# 6: camera conventions
# -----------------------------------------------------------------------------------------
def test_6_camera_conventions():
    c = view.camera(0, 0)
    assert np.allclose(c['right'], [1, 0, 0]) and np.allclose(c['up'], [0, 0, 1])
    assert np.allclose(c['fwd'], [0, 1, 0])
    c = view.camera(90, 0)
    assert np.allclose(c['right'], [0, 1, 0]) and np.allclose(c['up'], [0, 0, 1])
    assert np.allclose(c['fwd'], [-1, 0, 0])
    c = view.camera(0, 90)
    assert np.allclose(c['fwd'], [0, 0, -1]) and np.allclose(c['up'], [0, 1, 0])
    assert np.allclose(c['right'], [1, 0, 0])
    for az, el in ((-35, 18), (0, 0), (20, -40), (160, 70)):
        c = view.camera(az, el)
        M = np.vstack([c['right'], c['up'], c['fwd']])
        assert np.allclose(M @ M.T, np.eye(3), atol=1e-12)
        assert np.allclose(np.cross(c['right'], c['up']), -c['fwd'], atol=1e-12)   # the camera looks along fwd
    # MATLAB's own axes: the vector from the target to the camera position is -fwd of the stated view
    for name in ('cass_default', 'cass_side_2x6', 'cam_solid', 'cam_section'):
        ra = load_ref(name)['axes'][0]
        az, el = (float(v) for v in ra.view)
        d = np.asarray(ra.cam_pos, float) - np.asarray(ra.cam_tgt, float)
        d = d / np.linalg.norm(d)
        assert np.max(np.abs(-view.camera(az, el)['fwd'] - d)) < 1e-6, name


def test_6a_screen_axes_orthonormal_right_handed(sess):
    """right, u, fwd orthonormal to 1e-12; right x u = -fwd for every camera (the same sign for all)."""
    cams = [view.camera(az, el) for az, el in ((-35, 18), (75, 12), (0, 0), (20, -40), (160, 70))]
    for nm in STD_CASES:
        cams += [pn['camera'] for pn in get_std(sess, nm)['panels']]
    assert len(cams) == 5 + 4 * len(STD_CASES)
    for cam in cams:
        R, U, F = view.screen_axes(cam)
        M = np.vstack([R, U, F])
        assert np.max(np.abs(M @ M.T - np.eye(3))) < 1e-12
        assert np.max(np.abs(np.cross(R, U) + F)) < 1e-12


def test_6b_front_panel_beam_projection(sess):
    """view_std front panel (az 75, el 12) of the Cassegrain deck: the beam direction b projects to the
    screen components (cos az, -sin el sin az) (b is a unit vector, so the factor is 1)."""
    ss = get_std(sess, 'cass_std')
    b = ss['beam'][0]
    pn = ss['panels'][0]
    assert (pn['az'], pn['el']) == (75.0, 12.0)
    R, U, _ = view.screen_axes(pn['camera'])
    az, el = np.radians(75.0), np.radians(12.0)
    want = np.array([np.cos(az), -np.sin(el) * np.sin(az)])
    got = np.array([R @ b, U @ b])
    assert np.max(np.abs(got - want)) < 1e-9
    fwb = pn['camera']['fwd'] @ b                                          # b = right, u, fwd components
    assert abs(got @ got + fwb ** 2 - 1.0) < 1e-9


def test_6c_matlab_view_z_axis_and_el90():
    """MATLAB's view(az, el): the projected +Z axis is (0, cos el); at el = 90 (az 0) +Y is screen-up."""
    z = np.array([0.0, 0.0, 1.0])
    for az, el in ((-35, 18), (75, 12), (0, 0), (20, -40), (160, 70), (0, 90)):
        R, U, _ = view.screen_axes(view.camera(az, el))
        assert abs(R @ z) < 1e-12 and abs(U @ z - np.cos(np.radians(el))) < 1e-12, (az, el)
    R, U, _ = view.screen_axes(view.camera(0, 90))
    assert np.max(np.abs(U - [0, 1, 0])) < 1e-12 and np.max(np.abs(R - [1, 0, 0])) < 1e-12


# -----------------------------------------------------------------------------------------
# 7: painter's order
# -----------------------------------------------------------------------------------------
def _made_up_scene():
    def square(z):
        V = np.array([[0, 0, z], [1, 0, z], [1, 1, z], [0, 1, z]], float)
        return {"type": "patch", "V": V, "F": [[0, 1, 2, 3]], "face": np.array([.2 * z, .5, .5]),
                "face_alpha": 1.0, "edge": "none", "edge_alpha": 1.0, "lw": 0.5}
    line = {"type": "line", "P": np.array([[0, 0, 1.5], [1, 1, 1.5]], float), "color": np.zeros(3),
            "alpha": 1.0, "lw": 1.0, "ls": "-", "marker": "none", "msize": 6.0, "mface": "none"}
    return {"objs": [square(1.0), square(2.0), line]}      # objs: 0 = square(1), 1 = square(2), 2 = line


def test_7_painters_order():
    sc = _made_up_scene()
    cam = {"right": np.array([1.0, 0, 0]), "up": np.array([0, 1.0, 0]), "fwd": np.array([0, 0, 1.0])}
    assert [it['obj'] for it in view.paint_order(sc, cam)] == [1, 2, 0]     # square(2), line, square(1)
    back = {"right": np.array([-1.0, 0, 0]), "up": np.array([0, 1.0, 0]), "fwd": np.array([0, 0, -1.0])}
    assert [it['obj'] for it in view.paint_order(sc, back)] == [0, 2, 1]    # reversed
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    fig = Figure()
    FigureCanvasAgg(fig)
    ax = fig.add_subplot(1, 1, 1)
    view.render(sc, ax, view=cam)
    # the items in drawing order (by zorder): the far square (red .4), the line, the near square (red .2)
    seq = []
    for c in sorted(ax.collections, key=lambda c: c.get_zorder()):
        if type(c).__name__ == 'PolyCollection':
            seq.append(('face', round(float(c.get_facecolor()[0][0]), 6)))
        else:
            seq.append((type(c).__name__, None))
    assert seq == [('face', 0.4), ('LineCollection', None), ('face', 0.2)], seq


def test_7b_line_in_the_plane_of_a_square_is_drawn_after_it():
    """The text and the line are created BEFORE the square at the same depth: creation order alone would
    draw them under it, so the order below holds only through the sort's bias toward the camera."""
    sc = _made_up_scene()
    square = sc['objs'][0]                                                   # the square at depth 1
    sc['objs'] = [{"type": "text", "pos": np.array([0.5, 0.5, 1.0]), "str": "t"},
                  {"type": "line", "P": np.array([[0, 0, 1.0], [1, 1, 1.0]], float), "color": np.zeros(3),
                   "alpha": 1.0, "lw": 1.0, "ls": "-", "marker": "none", "msize": 6.0, "mface": "none"},
                  square]
    for sgn in (1.0, -1.0):                                                  # two opposite cameras
        cam = {"right": np.array([sgn, 0, 0]), "up": np.array([0, 1.0, 0]), "fwd": np.array([0, 0, sgn])}
        order = [it['obj'] for it in view.paint_order(sc, cam)]
        assert order == [2, 1, 0], (sgn, order)                              # square, its line, its text


# -----------------------------------------------------------------------------------------
# 8: MATLAB's own tests (tViewRx.m lines 80 to 163) on the Python scene
# -----------------------------------------------------------------------------------------
def test_8a_solids_lines_and_png(sess, tmp_path):
    sc = get_scene(sess, 'cass_default')
    assert sum(o['type'] == 'patch' for o in sc['objs']) >= 2
    assert sum(o['type'] == 'line' for o in sc['objs']) > 10
    sess.use('cass')
    f = tmp_path / 'a.png'
    fig = view.view_rx(save=str(f))
    assert fig is not None and f.stat().st_size > 1000


def test_8b_returns_hidden_by_default(sess):
    sess.use('cass')
    nE = pymacos.num_elt()
    kr = [k for k in range(1, nE + 1) if pymacos.elt_info(k)['type'] == 'Return']
    assert kr, 'fixture must declare a Return'
    lab = [o['str'].strip() for o in get_scene(sess, 'cass_default')['objs'] if o['type'] == 'text']
    assert f'E{kr[0]}' not in lab
    lab2 = [o['str'].strip() for o in get_scene(sess, 'cass_returns')['objs'] if o['type'] == 'text']
    assert f'E{kr[0]}' in lab2


@pytest.mark.parametrize('style', ['solid', 'section'])
def test_8c_glass_joins(sess, style):
    sc = get_scene(sess, 'cam_solid' if style == 'solid' else 'cam_section')
    pt = [o for o in sc['objs'] if o['type'] == 'patch']
    isg = [o for o in pt if not isinstance(o['face'], str) and np.allclose(np.round(o['face'], 2), GLASS)]
    assert len(isg) == 3, f'{style}: three glass solids'
    if style == 'section':
        got = np.array([sorted([o['V'][32, 2], o['V'][65 + 32, 2]]) for o in isg])
        got = got[np.lexsort((got[:, 1], got[:, 0]))]
        assert np.max(np.abs(got - GAPS)) < 1e-2


def test_8d_legacy_modes_run(sess):
    sess.use('cass')
    s1 = view.scene(bodies='outline', bundle='rim', nrays=10)
    assert s1['n_rays_drawn'] > 0
    s2 = view.scene(bodies='patch', bundle='fans')
    assert s2['n_rays_drawn'] > 0
    assert any(o['type'] == 'line' and o['marker'] == '.' for o in s2['objs'])


# -----------------------------------------------------------------------------------------
# 9: pictures written
# -----------------------------------------------------------------------------------------
def _png_info(path):
    import matplotlib.image as mpimg
    im = np.asarray(mpimg.imread(str(path)))
    h, w = im.shape[:2]
    flat = np.ascontiguousarray((im.reshape(-1, im.shape[2]) * 255).round().astype(np.uint8))
    ncol = len(np.unique(flat.view(np.uint32).ravel() if flat.shape[1] == 4 else
                         np.pad(flat, ((0, 0), (0, 1))).view(np.uint32).ravel()))
    return w, h, ncol


def _px(n):          # MATLAB pixels at 96 dpi printed at 150 dpi
    return n * 150 / 96


@pytest.mark.parametrize('deck', ['cass', 'cam'])
def test_9_pictures(sess, tmp_path, deck):
    sess.use(deck)
    kw = {} if deck == 'cass' else dict(show='beam', labels=False, glass='section')
    f1 = tmp_path / f'{deck}_rx.png'
    view.view_rx(save=str(f1), **kw)
    w, h, nc = _png_info(f1)
    assert abs(w - _px(980)) <= 1 and abs(h - _px(640)) <= 1, (w, h)
    assert nc > 50, nc
    f2 = tmp_path / f'{deck}_std.png'
    view.view_std(save=str(f2), args=kw)
    w, h, nc = _png_info(f2)
    assert abs(w - _px(1440)) <= 1 and abs(h - _px(1240)) <= 1, (w, h)     # 2 x 2 tiles of 720 x 620
    assert nc > 50, nc


# -----------------------------------------------------------------------------------------
# 10: the engine is left as found
# -----------------------------------------------------------------------------------------
@pytest.mark.parametrize('deck', ['cass', 'cam'])
def test_10_engine_left_as_found(sess, tmp_path, monkeypatch, deck):
    sess.use(deck)
    nE = pymacos.num_elt()
    rms0, n0, _ = pymacos.trace_rays(nE)
    calls = []
    orig = pymacos.ray_hist

    def spy(state):
        calls.append(state)
        return orig(state)
    monkeypatch.setattr(pymacos, 'ray_hist', spy)
    view.view_rx(save=str(tmp_path / 'x.png'))
    view.view_std(save=str(tmp_path / 'y.png'))
    monkeypatch.undo()
    assert calls and calls[-1] == 'off'
    assert calls.count('on') == calls.count('off')
    rms1, n1, _ = pymacos.trace_rays(nE)
    assert n1 == n0
    assert rms1 == rms0


# -----------------------------------------------------------------------------------------
# 11: no prescription loaded
# -----------------------------------------------------------------------------------------
def test_11_no_rx_raises(monkeypatch):
    monkeypatch.setattr(pymacos, 'has_rx', lambda: False)
    with pytest.raises(RuntimeError):
        view.scene()
    with pytest.raises(RuntimeError):
        view.std_scene()
    with pytest.raises(RuntimeError):
        view.view_rx()


# -----------------------------------------------------------------------------------------
# 12: the second round of fixes
# -----------------------------------------------------------------------------------------
SEGDEMO = ROOT / 'docs' / 'macos-manual' / 'examples' / 'SegDemo.in'      # seven segments; names no other file


def _segments():
    return [k for k in range(1, pymacos.num_elt() + 1) if pymacos.elt_info(k)['type'] == 'Segment']


def test_12a_segmented_deck_with_nothing_traced(sess):
    """The engine does not evaluate at a Segment element; with nothing traced since the load the call
    fails.  The harvest steps to no such element, so the scene is built.  (A guard: a harvest that
    steps to every element stops here with the engine's error, as MATLAB's did; one that catches
    the error passes this test and fails the next.)"""
    sess.deck = None                                 # this test loads its own deck
    pymacos.load(SEGDEMO)
    seg = _segments()
    assert len(seg) == 7
    with pytest.raises(Exception):                   # the state is real: without it the test checks nothing
        pymacos.trace_rays(seg[0])
    sc = view.scene()
    labels = {str(o['str']).strip() for o in sc['objs'] if o['type'] == 'text'}
    assert all(f'E{k}' in labels for k in seg), sorted(labels)
    assert sc['n_rays_drawn'] > 0


def _plant(name, radius, folder, source=SEGDEMO):
    """SegDemo.in (or ``source``) with the element NAME, which has no aperture, given a Circular one of RADIUS."""
    rows = source.read_text().split('\n')
    at = [i for i, r in enumerate(rows) if r.split() == ['EltName=', name]]
    assert len(at) == 1
    ap = next(i for i in range(at[0] + 1, len(rows)) if rows[i].split() == ['ApType=', 'None'])
    assert not any(r.split()[:1] == ['iElt='] for r in rows[at[0] + 1:ap])
    rows[ap] = f'ApType= Circular\nApVec= {radius:.15g} 0 0'
    deck = folder / f'{source.stem}_{name}.in'
    deck.write_text('\n'.join(rows))
    return deck


def _reach(k):
    """SegDemo.in loaded and traced: the rays on element k, and each one's distance from its vertex
    (the element's axis is z)."""
    n = pymacos.load(SEGDEMO)
    pymacos.ray_hist('on')
    try:
        _, nr, _ = pymacos.trace_rays(n)
        hh = pymacos.ray_pos_hist(int(nr))
    finally:
        pymacos.ray_hist('off')
    vpt = np.asarray(pymacos.elt_vpt(k), float).ravel()
    on = hh['ok'][:, k]
    return n, vpt, on, np.hypot(hh['P'][0, on, k] - vpt[0], hh['P'][1, on, k] - vpt[1])


def _red(sc):
    return [o for o in sc['objs'] if o['type'] == 'line'
            and np.allclose(np.asarray(o['color'], float)[:3], (0.85, 0.25, 0.20))]


def test_12b_stopped_rays_on_a_segmented_deck(sess, tmp_path):
    """After a trace, the engine answers a call to a Segment element with the rays of the trace before.
    A harvest that steps a trace to the segments then marks a ray an aperture stops ANYWHERE as stopped
    at the first segment.  Planted: the secondary of SegDemo.in with an aperture of 0.6 of its beam.  The
    stopped rays are marked at the secondary and drawn, in the vignetted color, as far as it."""
    sess.deck = None
    k2 = 8
    n, vpt, on, d = _reach(k2)
    assert pymacos.elt_info(k2)['type'] == 'Reflector'
    assert pymacos.load(_plant('SecMir', 0.6 * d.max(), tmp_path)) == n
    pymacos.trace_rays(n)                            # the state in which the engine answers with the trace before
    clip_at, h, nGap, nr = view._harvest()
    assert np.count_nonzero(clip_at) > 0
    assert set(np.unique(clip_at).tolist()) == {0, k2}, np.unique(clip_at)
    red = _red(view.scene())
    assert red, 'the stopped rays are drawn'
    for o in red:
        assert abs(np.asarray(o['P'])[-1, 2] - vpt[2]) < 0.05 * abs(vpt[2])


def test_12c_a_segments_own_aperture(sess, tmp_path):
    """A ray that a segment's own aperture stops is marked at that segment, from the engine's record of
    the full trace, and no ray is drawn past the segment that stopped it.  A harvest that finds the
    stopping element by stepping traces cannot step to a segment: it marked these rays at the next
    element after the segments and drew them in the vignetted color as far as the secondary.  Planted:
    segment S3 of SegDemo.in with an aperture half as wide as its nearest ray, so that it stops every
    ray it meets."""
    sess.deck = None
    k3 = 3
    n, vpt, on, d = _reach(k3)
    assert pymacos.elt_info(k3)['type'] == 'Segment' and on.sum() > 10
    sc0 = view.scene()
    assert not _red(sc0)
    assert pymacos.load(_plant('S3', 0.5 * d.min(), tmp_path)) == n
    pymacos.trace_rays(n)
    clip_at, h, nGap, nr = view._harvest()
    assert set(np.unique(clip_at).tolist()) == {0, k3}, np.unique(clip_at)
    assert np.count_nonzero(clip_at == k3) == on.sum()
    sc = view.scene()
    assert not _red(sc), 'no stopped ray is drawn on to the secondary'
    assert sc['n_rays_drawn'] < sc0['n_rays_drawn'], 'the drawn rays that met S3 are gone'



def _spy_history(monkeypatch):
    calls = []
    orig = pymacos.ray_hist
    orig_trace = pymacos.trace_rays

    def spy(state):
        calls.append(state)
        return orig(state)

    def failing(srf):
        if calls and calls[-1] == 'on':
            raise RuntimeError('trace failed with the history on')
        return orig_trace(srf)
    monkeypatch.setattr(pymacos, 'ray_hist', spy)
    monkeypatch.setattr(pymacos, 'trace_rays', failing)
    return calls


def test_12b_history_off_when_the_trace_raises(sess, monkeypatch):
    sess.use('cass')
    calls = _spy_history(monkeypatch)
    with pytest.raises(RuntimeError):
        view.scene()
    assert calls == ['on', 'off']
    del calls[:]
    with pytest.raises(RuntimeError):
        view.std_scene()
    assert calls == ['on', 'off']


def test_12c_fans_with_one_ray_takes_the_last(sess):
    """MATLAB's linspace(1, n, 1) is n: the one fan ray drawn is the last live ray of each fan.  Its vertices
    on the hidden Returns are left out, its last point kept (the code before drew all of them)."""
    sess.use('cass')
    nE = pymacos.num_elt()
    sc = view.scene(bodies='patch', bundle='fans', nrays=1)
    rays = [o['P'] for o in sc['objs'] if o['type'] == 'line' and _rgb_eq(o['color'], RAY_COLS[0])]
    assert len(rays) == 2
    for plane, P in zip(('YZ', 'XZ'), rays):
        b = pymacos.draw_rays3d(plane, 0, nE)
        nper = np.asarray(b['nper']).ravel()
        last = np.nonzero(nper > 1)[0][-1]
        first = np.nonzero(nper > 1)[0][0]
        n = int(nper[last])
        keep = ~np.isin(np.asarray(b['elt'])[:n, last], _returns())      # elt: element numbers, 0 = source
        keep[-1] = True
        assert np.count_nonzero(keep) < n                                # the fan does cross a Return
        want = np.asarray(b['P'])[:, :n, last][:, keep].T
        assert P.shape == want.shape and np.max(np.abs(P - want)) == 0.0
        assert first != last


def test_12d_args_title_wins(sess):
    sess.use('cass')
    ss = view.std_scene(args=dict(title='mine'))
    assert [pn['title'] for pn in ss['panels']] == ['mine'] * 4
    assert [pn['scene']['title'] for pn in ss['panels']] == ['mine'] * 4


def test_12e_fiducial_marker_edge_is_black(sess):
    sc = get_scene(sess, 'met_default')
    mk = [o for o in sc['objs'] if o['type'] == 'line' and o['marker'] != 'none']
    assert [o['marker'] for o in mk] == ['o', 'square']
    assert mk[0]['medge'] == 'none'
    assert np.array_equal(mk[1]['medge'], np.zeros(3))
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    fig = Figure()
    FigureCanvasAgg(fig)
    ax = fig.add_subplot(1, 1, 1)
    view.render({'objs': mk}, ax, view=(-35, 18))
    edges = [c.get_edgecolor() for c in ax.collections]
    assert len(edges) == 2 and edges[0].shape[0] == 0 or edges[0][0][3] == 0.0       # circles: no edge
    assert np.allclose(edges[1][0], [0, 0, 0, 1])                                     # squares: black edge


def test_12f_seams_only_on_opaque_faces():
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    V = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], float)

    def patch(alpha):
        return {"type": "patch", "V": V, "F": [[0, 1, 2, 3]], "face": np.array([.3, .6, .9]),
                "face_alpha": alpha, "edge": "none", "edge_alpha": 1.0, "lw": 0.5}
    cam = view.camera(0, 0)
    got = {}
    for alpha in (1.0, 0.35):
        fig = Figure()
        FigureCanvasAgg(fig)
        ax = fig.add_subplot(1, 1, 1)
        view.render({'objs': [patch(alpha)]}, ax, view=cam)
        c = ax.collections[0]
        got[alpha] = (np.asarray(c.get_edgecolor())[0], float(c.get_linewidth()[0]))
    assert np.allclose(got[1.0][0], [.3, .6, .9, 1.0]) and abs(got[1.0][1] - 0.3) < 1e-12
    assert got[0.35][0][3] == 0.0


def test_12g_bundle_basis_is_the_main_history_only(sess):
    sess.use('cass')
    _, h, _, _ = view._harvest()
    ok0 = h['ok'][:, 0]
    P0 = h['P'][:, ok0, 0]
    A = P0 - P0.mean(axis=1, keepdims=True)
    n = np.linalg.svd(A)[0][:, 2]
    u1 = np.cross(n, [1.0, 0.0, 0.0] if abs(n[0]) < 0.9 else [0.0, 1.0, 0.0])
    u1 /= np.linalg.norm(u1)
    u2 = np.cross(n, u1)
    t = np.radians(17.0)
    basis = (np.cos(t) * u1 + np.sin(t) * u2, -np.sin(t) * u1 + np.cos(t) * u2)
    base = view.scene(xtra_hist=[h])
    rot = view.scene(xtra_hist=[h], bundle_basis=basis)
    xc = np.array([0.15, 0.45, 0.80])             # the first extra bundle's color

    def pick(sc, col):
        return [o['P'] for o in sc['objs'] if o['type'] == 'line' and _rgb_eq(o['color'], col)]
    xb, xr = pick(base, xc), pick(rot, xc)
    assert len(xb) > 3 and len(xb) == len(xr)
    assert all(a.shape == b.shape and np.max(np.abs(a - b)) == 0.0 for a, b in zip(xb, xr))
    mb, mr = pick(base, RAY_COLS[0]), pick(rot, RAY_COLS[0])
    assert len(mb) != len(mr) or any(a.shape != b.shape or np.max(np.abs(a - b)) > 0 for a, b in zip(mb, mr))


def test_12h_chief_ray_tie_rule():
    """Values within 1e-9 of the minimum are equal and the first is taken (np.argmin would take the second)."""
    h = {'P': np.zeros((3, 4, 1)), 'ok': np.ones((4, 1), dtype=bool)}
    h['P'][:, :, 0] = np.array([[3.0, 1.0 + 1e-12, 1.0, -3.0], [0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 0.0]])
    # centroid x = 0.5 + ...: use an axis through the origin so the ranks are explicit
    h['P'][:, :, 0] -= h['P'][:, :, 0].mean(axis=1, keepdims=True)
    h['P'][1, :, 0] = np.array([0.0, 0.0, 0.0, 0.0])
    r = np.abs(h['P'][0, :, 0])
    live = [1, 2]
    assert abs(r[1] - r[2]) < 1e-9 * r[2] and r[2] < r[1]
    sel, _ = view.pick_bundle_(h, dict(bundle='rings', nrings=1, nspokes=2), None)
    assert sel[0] == 1


# -----------------------------------------------------------------------------------------
# 13: the viewer draws each part where the engine has it (MATLAB commit 5a8a64e8)
# -----------------------------------------------------------------------------------------
def _returns():
    return [k for k in range(1, pymacos.num_elt() + 1) if pymacos.elt_info(k)['type'] == 'Return']


def _history():
    n = pymacos.num_elt()
    pymacos.ray_hist('on')
    try:
        _, nr, _ = pymacos.trace_rays(n)
        hh = pymacos.ray_pos_hist(int(nr))
        st = pymacos.ray_status(int(nr))
    finally:
        pymacos.ray_hist('off')
    return np.asarray(hh['P'], float), np.asarray(hh['ok'], bool), st


def _count_on(V, R, tol):
    """How many of the points V (n x 3) lie within tol of one of the points R (m x 3)."""
    return sum(bool(np.min(np.linalg.norm(R - v, axis=1)) <= tol) for v in V)


@pytest.mark.parametrize('deck', ['cass', 'cam', 'hex', 'pie', 'met'] + [f'ap_{n}' for n in APERTURE_DECKS])
def test_13a_view_check_against_matlab(sess, deck):
    """view_check's table equals MATLAB's (view_check.mat).  The code before had no view_check, and drew the
    off-axis and moved circles about the vertex, the rectangle as an ellipse and types 4 and 6 otherwise."""
    rec = sio.loadmat(str(REF / 'view_check.mat'), squeeze_me=True, struct_as_record=False)[deck]
    names = CASS_NAMES if deck == 'cass' else ()
    with sess.at(deck):
        T = view.view_check(names=names)
    col = {f: np.atleast_1d(getattr(rec, f)) for f in rec._fieldnames}
    assert [t['k'] for t in T] == [int(k) for k in col['k']]
    assert [t['type'] for t in T] == [str(v) for v in col['type']]
    for f in ('ap_type', 'n_pass', 'n_stopped_here', 'replaced'):
        assert [int(t[f]) for t in T] == [int(v) for v in col[f]], f
    for f in ('inside', 'stopped_inside'):
        got = np.array([t[f] for t in T])
        assert np.array_equal(got, col[f].astype(float), equal_nan=True), (f, got, col[f])
    for f in ('offset', 'width_ratio'):
        got, want = np.array([t[f] for t in T]), col[f].astype(float)
        assert np.array_equal(np.isnan(got), np.isnan(want)), f
        inf = np.isinf(want)
        assert np.array_equal(np.isinf(got), inf) and np.array_equal(got[inf], want[inf]), (f, got, want)
        fin = np.isfinite(want)
        # relative 1e-9.  For offset only, a floor of 1e-12 (of a half-width): a centered outline on a symmetric
        # footprint has offset 1e-16 in MATLAB and in Python, rounding noise, never the same digits
        floor = 1e-12 if f == 'offset' else 0.0
        assert np.all(np.abs(got[fin] - want[fin]) <= np.maximum(1e-9 * np.abs(want[fin]), floor)), (f, got, want)
    if deck == 'cass':
        assert [t['name'] for t in T] == [str(v) for v in col['name']]


@pytest.mark.parametrize('name', APERTURE_DECKS)
def test_13b_outline_replaced_warning(sess, name):
    """The oversize deck's tertiary lies off its surface: OutlineReplaced names E3 only, and no other aperture
    deck warns, as MATLAB's record of warn_<name>.  The code before had no such warning (it drew a funnel)."""
    rec = sio.loadmat(str(REF / 'view_check.mat'), squeeze_me=True)[f'warn_{name}']
    wid = str(rec) if np.size(rec) else ''
    assert wid == ('macos:view_rx:outlineReplaced' if name == 'oversize' else '')
    with sess.at(f'ap_{name}'), warnings.catch_warnings(record=True) as got:
        warnings.simplefilter('always')
        view.scene()
    got = [str(w.message) for w in got if issubclass(w.category, view.OutlineReplaced)]
    if not wid:
        assert not got
        return
    assert len(got) == 1 and got[0].startswith(wid + ' -- '), got
    assert re.findall(r'E\d+', got[0]) == ['E3']


def test_13c_cass_names_labels(sess):
    """label_by='name' writes names[k-1] where the number labels write E<k> (the code before had no option)."""
    lab = [o['str'] for o in get_scene(sess, 'cass_default')['objs'] if o['type'] == 'text']
    lab2 = [o['str'] for o in get_scene(sess, 'cass_names')['objs'] if o['type'] == 'text']
    assert lab and lab2 == ['P' + t[1:] for t in lab]


def test_13d_names_of_the_wrong_length(sess):
    """One name an element, or ValueError (the code before did not know the option: TypeError)."""
    sess.use('cass')
    for fn in (view.scene, view.view_rx, view.view_check):
        with pytest.raises(ValueError, match='macos:view_rx:namesLength'):
            fn(names=CASS_NAMES[:-1])


def test_13e_geometry_makes_no_drawing(sess, monkeypatch):
    """scene(geometry=True) returns the elements, history and stopping elements, no drawing objects, and
    leaves the ray history off; view_rx then makes no figure (the code before did not know the option)."""
    sess.use('cass')
    calls = []
    orig = pymacos.ray_hist

    def spy(state):
        calls.append(state)
        return orig(state)
    monkeypatch.setattr(pymacos, 'ray_hist', spy)
    G = view.scene(geometry=True)
    assert set(G) == {'E', 'h', 'clip_at'}
    assert G['E'] and all(set(e) == {'k', 'kind', 'B', 'ctr'} for e in G['E'])
    assert calls == ['on', 'off']
    G2 = view.view_rx(geometry=True)
    assert isinstance(G2, dict) and set(G2) == set(G)


def test_13f_rays_skip_hidden_returns(sess):
    """No vertex of a drawn ray (main or extra bundle) on a hidden Return; with returns=True some are.  The
    Python form of MATLAB's test_view_rx_rays_skip_returns.  The code before had a vertex at each Return.
    A Return's crossing that lies on another element or the source plane is left out of the test."""
    sess.use('cass')
    kr = _returns()
    assert kr
    P, ok, _ = _history()
    R = np.vstack([P[:, ok[:, k], k].T for k in kr])
    other = np.vstack([P[:, ok[:, k], k].T for k in range(P.shape[2]) if k not in kr])
    S = np.vstack([R, other])
    tol = 1e-9 * np.max(S.max(axis=0) - S.min(axis=0))
    R = np.array([r for r in R if np.min(np.linalg.norm(other - r, axis=1)) > tol])
    assert len(R)
    cols = RAY_COLS + [np.array([0.15, 0.45, 0.80])]        # the last: the first extra bundle
    hx = view._harvest()[1]

    def polylines(**kw):
        objs = view.scene(xtra_hist=[hx], **kw)['objs']
        assert len(_ray_lines(objs, cols[-1:])) > 0              # the extra bundle is drawn
        return [objs[i]['P'] for i in _ray_lines(objs, cols)]
    V0 = polylines()
    assert V0
    for V in V0:
        assert _count_on(V, R, tol) == 0
    assert _count_on(np.vstack(polylines(returns=True)), R, tol) > 0


def test_13g_ray_stopped_at_a_hidden_return(sess, tmp_path):
    """A ray that a hidden Return stops is drawn to that Return.  Planted as MATLAB's
    test_view_rx_ray_stopped_at_return: the exit pupil (element 5) given a circle of the median reach of its
    crossings.  Without "the last reached point is always kept" these rays end at the secondary."""
    sess.deck = None
    n = pymacos.load(CASS)
    assert pymacos.elt_info(5)['type'] == 'Return'
    P, ok, _ = _history()
    vp = np.asarray(pymacos.elt_vpt(5), float).ravel()
    X = P[:, ok[:, 5], 5]
    radius = float(np.median(np.hypot(X[0] - vp[0], X[1] - vp[1])))
    assert pymacos.load(_plant('ExitPupil', radius, tmp_path, CASS)) == n
    P, ok, st = _history()
    stopped = (np.asarray(st['status']) == 1) & (np.asarray(st['fail_elt']) == 5)
    assert np.count_nonzero(stopped) > 0
    R4, R5 = P[:, stopped, 4].T, P[:, stopped, 5].T
    tol = 1e-9 * np.linalg.norm(vp)
    red = _red(view.scene())
    assert red, 'stopped rays are drawn'
    for o in red:
        assert _count_on(o['P'][-1:], R5, tol) == 1                          # ends on the exit pupil
        assert _count_on(o['P'][:-1], np.vstack([R4, R5]), tol) == 0         # no other vertex on a Return


def test_13h_sun_blades():
    """sun_blades_ (aperture type 9).  NOT a comparison with MATLAB: no type-9 outline is stored.  For r1 = 1,
    r2 = 2, n = 6: 72 points, radius r1 at the blade corners, r2 at each blade's mid line, all between, and the
    half blade straight.  For n < 2 or r2 <= r1: the circle r1.  The code before had no sun_blades_."""
    P = view.sun_blades_(1.0, 2.0, 6)
    assert P.shape == (2, 72)
    r = np.hypot(P[0], P[1])
    assert np.allclose(r[0::12], 1.0, atol=1e-12) and np.allclose(r[6::12], 2.0, atol=1e-12)
    assert np.all(r >= 1 - 1e-12) and np.all(r <= 2 + 1e-12)
    d = P[:, 1:7] - P[:, :1]
    assert np.max(np.abs(d[0] * d[1, -1] - d[1] * d[0, -1])) < 1e-12        # corner to tip on one line
    assert np.all((np.diff(r[:7]) > 0))
    for n, r2 in ((1, 2.0), (6, 1.0), (6, 0.5)):
        C = view.sun_blades_(1.0, r2, n)
        assert C.shape == (2, 48) and np.allclose(np.hypot(C[0], C[1]), 1.0, atol=1e-12)


def test_13i_in_polygon_counts_the_boundary():
    """MATLAB inpolygon's rule, on a concave polygon: inside and on the boundary (edge, vertex) are True."""
    px, py = [0.0, 2.0, 2.0, 1.0, 0.0], [0.0, 0.0, 2.0, 1.0, 2.0]
    x = [1.0, 1.0, 2.0, 0.0, 1.5, 0.5, 1.0, 3.0, -1.0]
    y = [0.5, 0.0, 1.0, 2.0, 1.5, 1.5, 1.5, 1.0, 0.0]
    got = view._in_polygon(x, y, px, py)
    assert got.tolist() == [True, True, True, True, True, True, False, False, False]


def test_13j_width_ratio_of_a_one_point_footprint(sess, monkeypatch):
    """A footprint that is one point (equal crossings) has no width: width_ratio is inf, as MATLAB's division
    gives; a plain Python division raises ZeroDivisionError.  The geometry is the Cassegrain deck's, with each
    element's crossings replaced by two equal points."""
    sess.use('cass')
    G = view.scene(geometry=True)
    for e in G['E']:
        e['B']['U'] = np.ones((2, 2))
    monkeypatch.setattr(view, 'scene', lambda **kw: G)
    T = view.view_check()
    assert T and all(t['width_ratio'] == np.inf for t in T)


def test_13k_outline_replaced_warns_every_time():
    """Two scenes of the oversize deck in a child Python with no warning filter set warn twice, as MATLAB.  The
    code before the module's 'always' filter warned once (Python shows a warning from one code line once)."""
    code = ('import sys; sys.path.insert(0, {src!r})\n'
            'import pymacos.macos as pymacos, pymacos.view as view\n'
            'pymacos.init(256); pymacos.load({deck!r})\n'
            'view.scene(); view.scene()\n').format(src=context.SRC, deck=str(DECKS['ap_oversize']))
    env = {k: v for k, v in os.environ.items() if k not in ('MACOS_HOME', 'PYTHONWARNINGS')}
    r = subprocess.run([sys.executable, '-c', code], cwd=HERE, env=env, capture_output=True, text=True,
                       timeout=300)
    assert r.returncode == 0, r.stderr
    assert r.stderr.count('macos:view_rx:outlineReplaced') == 2, r.stderr
