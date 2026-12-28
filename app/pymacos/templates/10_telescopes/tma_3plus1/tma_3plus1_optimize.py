"""tma_3plus1_optimize.py
=====================================================================
 POLARIZATION-SAFE 3+1: full optimization at the geometry found by
 tma_3plus1_aoi_search.py (run that FIRST -- it writes
 tma_3plus1_geometry.json; MATLAB's twin writes .mat).
=====================================================================
 Same staged flow as the j18-geometry demo (tma_3plus1.py), at the
 slower-primary / longer PM-SM geometry that meets the < 15 deg
 per-mirror AOI-spread preference: 3-mirror conic optimize -> carry
 conics into the 4-mirror chain -> compact unobscured section ->
 coronagraph-patch balance with M4 varying -> clearance + relayed
 pupil + AOI verification -> deliverables
 (tma_3plus1_polsafe.in/.json + layout figure).

 Run:  $ python tma_3plus1_optimize.py --out DIR --geometry FILE [--no-figures]
 FILE is the geometry file the search wrote (tma_3plus1_geometry.json)
 or MATLAB's .mat.  --geometry is required (MATLAB looks beside the
 script, but here DIR must be new); without it the script says which file
 it wants and which script writes it.  (DIR is created and must be new or
 empty; the deck, the spec and the figure are written there, nothing
 beside this file.)
=====================================================================
"""
import os
import sys

import numpy as np

# this repository's app/pymacos/src (PYMACOS_SRC names another build's), first on the path
_SRC = os.environ.get("PYMACOS_SRC") or os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                                     os.pardir, os.pardir, os.pardir, "src"))
if not sys.path or sys.path[0] != _SRC:
    sys.path.insert(0, _SRC)
_m = sys.modules.get("pymacos")
if _m is not None and getattr(_m, "__file__", None) is None:     # an empty namespace found by accident: not the package
    for _k in [k for k in sys.modules if k == "pymacos" or k.startswith("pymacos.")]:
        del sys.modules[_k]

from pymacos.design.errors import DesignError  # noqa: E402
from pymacos.design.fields import field_ring  # noqa: E402
from pymacos.design.geometry import read_geometry  # noqa: E402
from pymacos.design.mltext import mmax, sprintf  # noqa: E402
from pymacos.design.pupilq import pupil_quality  # noqa: E402
from pymacos.design.recipes import tma_conic_recipe  # noqa: E402
from pymacos.design.reports import aoi_report, packaging_report  # noqa: E402
from pymacos.design.telescope import Telescope  # noqa: E402
from pymacos.design.telescope.mlinalg import norm3  # noqa: E402

# ====================  USER DESIGN CHOICES  ==========================
PARAMS = {
    # M4 past the TMA focus (m); MUST exceed f4.  Overridden by the search's chosen geometry when present (the
    # finder verifies clearance on the FULL 4-mirror chain -- M4 lives inside the M2->M3 corridor, so its
    # clearance is mm-level and geometry-specific).
    "DPAST": 1.2,
    "R4": 1.5,                   # M4 radius (concave; f4 = 0.75 m)
    "PATCH_RAD_ASEC": 15,        # coronagraph patch RADIUS (arcsec)
}
# =====================================================================

GEOMETRY_FILE = 'tma_3plus1_geometry.json'            # what tma_3plus1_aoi_search.py writes
NEED_GEOMETRY = ('run tma_3plus1_aoi_search.py first, then pass the file it wrote (%s): geometry=FILE (--geometry FILE).'
                 % GEOMETRY_FILE)


def main(out_dir, *, geometry=None, figures=True, **overrides):
    """Run the template; write its files into `out_dir`; return `ws`, the variables MATLAB's script leaves.
    `geometry`: REQUIRED, the path of the geometry file of tma_3plus1_aoi_search (the `.json` the Python search
    wrote, or MATLAB's `.mat`; MATLAB looks beside the script, but here the output folder must be new).  Without
    it, or with a file that is not there, the script stops with MATLAB's error `tma_3plus1_optimize:nogeom` (a
    DesignError) naming the file wanted and the script that writes it, before anything is written.  `overrides` replace values
    of PARAMS by name (an unknown name is a TypeError)."""
    for k in overrides:
        if k not in PARAMS:
            raise TypeError("tma_3plus1_optimize.main() got an unexpected parameter %r" % k)
    P = dict(PARAMS)
    P.update(overrides)

    exdir = str(out_dir)
    if geometry is None:                         # required (a departure from MATLAB: the output folder must be new)
        raise DesignError('tma_3plus1_optimize:nogeom', NEED_GEOMETRY)
    gfile = str(geometry)
    if not os.path.isfile(gfile):
        raise DesignError('tma_3plus1_optimize:nogeom', sprintf('run tma_3plus1_aoi_search.py first (no %s).', gfile))
    G = read_geometry(gfile)
    g = G['chosen']
    os.makedirs(exdir, exist_ok=True)

    DPAST = P["DPAST"]
    R4 = P["R4"]
    PATCH_RAD_ASEC = P["PATCH_RAD_ASEC"]
    D = g['D']
    LAM = g['lambda']
    if 'dpast' in g:
        DPAST = g['dpast']
    if 'r4' in g:
        R4 = g['r4']
    optF = field_ring(PATCH_RAD_ASEC / 60, units='arcmin')

    print('====================================================================')
    print(sprintf(' polarization-safe 3+1 | D=%.2f m f/%g | primary f/%.1f (t1=%.2f m)', D, g['sys_fnum'], g['pf'], g['t'][0]))
    print('====================================================================')

    # -- [1] the 3-mirror TMA at the chosen geometry ----------------------
    tA, rA = tma_conic_recipe(D=D, R=g['R'], spacings=g['t'], lambda_=LAM, section=False,
                              fields=field_ring(0.5, units='arcmin'))
    K3 = rA['conics']
    bfd = norm3(np.asarray(tA.spec['elt'][-1]['Vpt']) - np.asarray(tA.spec['elt'][2]['Vpt']))
    print(sprintf('\n[1] TMA: axial %.4f waves; K=[%.4f %.4f %.4f]; M3->focus %.3f m', rA['wfe_axial'], K3, bfd))

    # -- [2] the 3+1 chain ------------------------------------------------
    t = Telescope(family='TMA', aperture_diameter_m=D, model_size=256, wavelength_m=LAM, grid_npts=41)
    t.add_mirror('M1', radius_m=g['R'][0], spacing_after_m=g['t'][0], conic=K3[0])
    t.add_mirror('M2', radius_m=g['R'][1], spacing_after_m=g['t'][1], convex=True, conic=K3[1])
    t.add_mirror('M3', radius_m=g['R'][2], spacing_after_m=bfd + DPAST, conic=K3[2])
    t.add_mirror('M4', radius_m=R4, spacing_after='derive', conic=0)
    t.add_focal_plane('FP2')
    t.build()
    nE = len(t.spec['elt'])
    _, _, rW = t.wavefront()         # on the exit pupil's reference sphere, tilt out
    print(sprintf('[2] 3+1 coaxial, conics carried: %.4f waves at FP2', rW / LAM))
    t.optimize(fields_arcmin=[0.5, 1.0], dofs=[0, 0, 0, 0, 0, 0, 0, 1], elts=[1, 2, 3], max_iters=80)

    # -- [3] compact section + axial refigure -----------------------------
    dy = t.set_offaxis('all', margin=g['sect_margin'])
    # Refigured over the PATCH's own fields, not on the axial field alone: with the
    # radii free, one field cannot hold the plate scale (the image hold then holds
    # only the pointing), and the axial solve left f/30.6 anywhere between f/33.7
    # and f/65.7 (2026-11-27/28).  With the patch's ring the hold has a scale to hold.
    t.optimize(fields=optF, dofs=[0, 0, 0, 0, 0, 0, 1, 1], elts=[1, 2, 3, 4], max_iters=100)
    t.set_offaxis('none')
    _, _, rW = t.wavefront()
    print(sprintf('[3] compact section (%.2f D) + refigure: %.4f waves', dy / D, rW / LAM))

    # -- [4] coronagraph-patch balance ------------------------------------
    # 'hold_image': the pupil merit alone trades the plate scale for wavefront
    # when radii or rigid-body moves are free (f/33.7 in, f/28.4 out at FP2, 2026-11-27).
    rb = t.optimize(fields=optF, dofs=[1, 1, 0, 0, 1, 0, 1, 1], elts=[1, 2, 3, 4], max_iters=200,
                    hold_image=True)
    t.set_offaxis('none')
    print(sprintf('[4] %g"-dia patch balance: worst %.4f waves', 2 * PATCH_RAD_ASEC, mmax(rb['wfe_after'])[0] / LAM))

    # -- [5] verify: clearance, pupil, AOI --------------------------------
    t.realize_apertures(fields=np.vstack([np.zeros((1, 2)), optF]), margin=0.05, quiet=True)
    rep = t.check_clipping(noload=True, quiet=False)
    print(sprintf('[5] clearance: %d/%d clear -> %s', sum(1 for r in rep if r['ok']), len(rep), ternary(all(r['ok'] for r in rep), 'UNOBSCURED', '** OBSCURED')))

    t.add_pupil(len(t.spec['elt']))
    try:
        pq = pupil_quality(len(t.spec['elt']) - 1)
        print(sprintf('[6] relayed pupil: dia %.1f mm, defocus %+.3f mm, astig %.3f mm', pq['diameter'] * 1e3, pq['defocus'] * 1e3, mmax(np.abs(np.asarray(pq['astig'], dtype=float)))[0] * 1e3))
    except Exception as ME:
        print(sprintf('[6] pupil_quality failed: %s', str(ME)))

    pk = packaging_report(t)
    print(sprintf('[6b] shroud: %.2f x D diameter, %.1f m long (launch-shroud metric)', pk['shroud_over_D'], pk['length_m']))

    aoi = aoi_report(t, fields=optF)
    worst = mmax([a['aoi_spread_deg'] for a in aoi])[0]
    print(sprintf('[7] worst AOI spread %.1f deg -> %s (limit 15)', worst, ternary(worst <= 15, 'MEETS the preference', '** over')))

    # -- [8] deliverables --------------------------------------------------
    rxfile = os.path.join(exdir, 'tma_3plus1_polsafe.in')
    matfile = os.path.join(exdir, 'tma_3plus1_polsafe.json')
    t.save(rxfile)
    t.save_spec(matfile)
    print(sprintf('[8] saved: %s\n           + %s', rxfile, matfile))
    if figures:
        try:
            f1 = t.view_orthoviews(['YZ', 'XZ'], nrays=9)
            f1.savefig(os.path.join(exdir, 'tma_3plus1_polsafe_layout.png'))
            print('    layout: tma_3plus1_polsafe_layout.png')
        except Exception as ME:
            print(sprintf('    layout skipped (%s)', str(ME)))

    ws = {'gfile': gfile, 'G': G, 'g': g, 'DPAST': DPAST, 'R4': R4, 'PATCH_RAD_ASEC': PATCH_RAD_ASEC, 'D': D,
            'LAM': LAM, 'exdir': exdir, 'optF': optF, 'tA': tA, 'rA': rA, 'K3': K3, 'bfd': bfd, 't': t, 'nE': nE,
            'rW': rW, 'dy': dy, 'rb': rb, 'rep': rep, 'pk': pk, 'aoi': aoi, 'rxfile': rxfile,
          'matfile': matfile}
    loc = locals()
    if 'pq' in loc:                              # a pupil_quality that failed left no `pq`, as in MATLAB
        ws['pq'] = loc['pq']
    return ws


# ---- helpers --------------------------------------------------------
def ternary(c, a, b):
    """MATLAB's local function: a if c else b."""
    return a if c else b


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description='Polarization-safe 3+1: full optimization at the searched geometry.')
    ap.add_argument('--out', required=True, help='folder for the deck, the spec and the figure (new or empty)')
    ap.add_argument('--geometry', default=None,
                    help='REQUIRED: the geometry file of the search (tma_3plus1_geometry.json, or MATLAB .mat)')
    ap.add_argument('--no-figures', action='store_true', help='do not draw the figure')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('tma_3plus1_optimize: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    if a.geometry is None:                       # not argparse's usage error alone: say which file and which script
        sys.stderr.write(sprintf('tma_3plus1_optimize: %s\n', NEED_GEOMETRY))
        sys.exit(2)
    try:
        main(a.out, geometry=a.geometry, figures=not a.no_figures)
    except DesignError as e:
        sys.stderr.write(sprintf('%s: %s\n', e.identifier, str(e)))
        sys.exit(1)
