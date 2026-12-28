"""tma_3plus1.py
=====================================================================
 3+1 CORONAGRAPH FRONT END -- unobscured conic TMA + M4 pupil relay
 (the j18-geometry DEMO; see tma_3plus1_aoi_search.py /
 tma_3plus1_optimize.py for the polarization-safe sibling)
=====================================================================
 ARCHITECTURE.  Three conic mirrors (j18mono-geometry Korsch, 6.6 m
 f/20, unobscured eccentric-pupil section) form the SCIENCE FOCUS --
 the shared focal plane where instrument pickoffs live (the 3-mirror
 holds a 5'-diameter circular field at ~0.095 waves @ 1 um; see
 ../tma_centered).  A 4th FIELD MIRROR just past that focus relays
 the CORONAGRAPH CHANNEL (a ~30 arcsec patch) to FP2 and -- the
 point -- relays the exit pupil to an accessible plane and FLATTENS
 it (the bare TMA pupil carries +0.7 mm defocus / 1.1 mm astig,
 pupil_quality; the relayed pupil comes out ~10x flatter with
 M4 varying in the patch balance).  A relay cannot carry the wide
 field: at EFL=132 m a 2.5' half-field walks +-96 mm across M4 --
 wide field stays at the TMA focus, the relay serves the small-field
 channel.

 BUILD MECHANICS (the parts that were hard to get right):
  - seidel cannot seed a relay-past-focus 4-mirror chain (the
    degenerate-reimager regime): optimize the 3-mirror TMA first and
    CARRY its conics via add_mirror(...,conic=K); M4 seeds K=0.
  - M4 must exceed its focal length past the focus (DPAST > f4) or
    the relay conjugate is VIRTUAL and the derive places FP2 behind
    M4.
  - hold M4 out of the AXIAL image solves (elts=1:3) but let it
    vary in the PATCH balance -- the intermediate image walks across
    M4 with field, so it has real field leverage (and flattens the
    pupil almost for free).
  - packaging (Dave): clear with a body-scaled margin -- the 0.05*D
    default demands 330 mm around a 25 mm relay mirror and drives
    the section to 1.5*D; 0.01*D keeps it at 0.84*D.

 KNOWN OUT-OF-PREFERENCE (kept as a demo; see the _aoi_search
 sibling): coronagraph polarization prefers the per-mirror AOI
 SPREAD across the beam < 15 deg.  The j18 parent is an f/1.2
 primary, whose convergence alone puts ~21 deg on M1 and ~24 deg on
 M2 (spread ~ D/R1 -- decenter barely moves it).  Meeting 15 deg
 needs a slower primary / longer PM-SM separation: that trade study
 is tma_3plus1_aoi_search.

 Run:  $ python tma_3plus1.py --out DIR [--no-figures]
 (DIR is created and must be new or empty; the deck, the spec and the
 figure are written there, nothing beside this file.)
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

from pymacos.design.mltext import mmax, sprintf  # noqa: E402
from pymacos.design.fields import field_ring  # noqa: E402
from pymacos.design.pupilq import pupil_quality  # noqa: E402
from pymacos.design.recipes import tma_conic_recipe  # noqa: E402
from pymacos.design.reports import aoi_report  # noqa: E402
from pymacos.design.telescope import Telescope  # noqa: E402
from pymacos.design.telescope.mlinalg import norm3  # noqa: E402

# ====================  USER DESIGN CHOICES  ==========================
PARAMS = {
    "D": 6.605,                            # aperture (m) -- j18mono parent
    "R": [15.879722, 1.778913, 3.016227],  # |radii| M1 / M2(convex) / M3
    "TBET": [7.169041556, 7.965313479],    # spacings (m)
    "LAM": 1.0e-6,                         # score at 1 um
    "DPAST": 1.2,                          # M4 past the TMA focus (m); > f4!
    "R4": 1.5,                             # M4 radius (concave; f4 = 0.75 m)
    "PATCH_RAD_ASEC": 15,                  # coronagraph patch RADIUS (arcsec)
    "SECT_MARGIN": 0.01,                   # clearance margin (fraction of D)
}
# =====================================================================


def main(out_dir, *, figures=True, **overrides):
    """Run the template; write its files into `out_dir`; return `ws`, the variables MATLAB's script leaves.
    `overrides` replace values of PARAMS by name (an unknown name is a TypeError)."""
    for k in overrides:
        if k not in PARAMS:
            raise TypeError("tma_3plus1.main() got an unexpected parameter %r" % k)
    P = dict(PARAMS)
    P.update(overrides)
    D = P["D"]
    R = np.array(P["R"], dtype=float)
    TBET = np.array(P["TBET"], dtype=float)
    LAM = P["LAM"]
    DPAST = P["DPAST"]
    R4 = P["R4"]
    PATCH_RAD_ASEC = P["PATCH_RAD_ASEC"]
    SECT_MARGIN = P["SECT_MARGIN"]

    exdir = str(out_dir)
    os.makedirs(exdir, exist_ok=True)

    optF = field_ring(PATCH_RAD_ASEC / 60, units='arcmin')

    print('====================================================================')
    print(sprintf(' 3+1 coronagraph front end | D=%.2f m f/20 | %g" patch | j18 parent', D, 2 * PATCH_RAD_ASEC))
    print('====================================================================')

    # -- [1] the 3-mirror TMA, centered, conic-optimized ------------------
    tA, rA = tma_conic_recipe(D=D, R=R, spacings=TBET, lambda_=LAM, section=False,
                              fields=field_ring(0.5, units='arcmin'))
    K3 = rA['conics']
    bfd = norm3(np.asarray(tA.spec['elt'][-1]['Vpt']) - np.asarray(tA.spec['elt'][2]['Vpt']))
    print(sprintf('\n[1] TMA: axial %.4f waves; K=[%.4f %.4f %.4f]; M3->focus %.3f m', rA['wfe_axial'], K3, bfd))

    # -- [2] the 3+1 chain: conics carried, M4 sphere ---------------------
    t = Telescope(family='TMA', aperture_diameter_m=D, model_size=256, wavelength_m=LAM, grid_npts=41)
    t.add_mirror('M1', radius_m=R[0], spacing_after_m=TBET[0], conic=K3[0])
    t.add_mirror('M2', radius_m=R[1], spacing_after_m=TBET[1], convex=True, conic=K3[1])
    t.add_mirror('M3', radius_m=R[2], spacing_after_m=bfd + DPAST, conic=K3[2])
    t.add_mirror('M4', radius_m=R4, spacing_after='derive', conic=0)
    t.add_focal_plane('FP2')
    t.build()
    nE = len(t.spec['elt'])
    _, _, rW = t.wavefront()         # on the exit pupil's reference sphere, tilt out
    print(sprintf('[2] 3+1 coaxial, conics carried: %.4f waves on-axis at FP2', rW / LAM))
    t.optimize(fields_arcmin=[0.5, 1.0], dofs=[0, 0, 0, 0, 0, 0, 0, 1], elts=[1, 2, 3], max_iters=80)

    # -- [3] COMPACT unobscured section (packaging rule) ------------------
    dy = t.set_offaxis('all', margin=SECT_MARGIN)
    # Refigured over the PATCH's own fields, not on the axial field alone: with the
    # radii free, one field cannot hold the plate scale (the image hold then holds
    # only the pointing), and the axial solve left f/30.6 anywhere between f/33.7
    # and f/65.7 (2026-11-27/28).  With the patch's ring the hold has a scale to hold.
    t.optimize(fields=optF, dofs=[0, 0, 0, 0, 0, 0, 1, 1], elts=[1, 2, 3, 4], max_iters=100)
    t.set_offaxis('none')
    _, _, rW = t.wavefront()
    print(sprintf('[3] compact section (%.2f D) + axial refigure: %.4f waves', dy / D, rW / LAM))

    # -- [4] coronagraph-patch balance (M4 varying) -----------------------
    # 'hold_image': the pupil merit alone trades the plate scale for wavefront
    # when radii or rigid-body moves are free (f/33.7 in, f/28.4 out at FP2, 2026-11-27).
    rb = t.optimize(fields=optF, dofs=[1, 1, 0, 0, 1, 0, 1, 1], elts=[1, 2, 3, 4], max_iters=200,
                    hold_image=True)
    t.set_offaxis('none')
    print(sprintf('[4] %g"-dia patch balance: worst %.4f waves', 2 * PATCH_RAD_ASEC, mmax(rb['wfe_after'])[0] / LAM))

    # -- [5] clearance + the relayed pupil --------------------------------
    t.realize_apertures(fields=np.vstack([np.zeros((1, 2)), optF]), margin=0.05, quiet=True)
    rep = t.check_clipping(noload=True, quiet=True)
    print(sprintf('[5] clearance: %d/%d clear -> %s', sum(1 for r in rep if r['ok']), len(rep), ternary(all(r['ok'] for r in rep), 'UNOBSCURED', '** OBSCURED')))

    t.add_pupil(len(t.spec['elt']))
    try:
        pq = pupil_quality(len(t.spec['elt']) - 1)
        print(sprintf('[6] relayed pupil: dia %.1f mm, defocus %+.3f mm, astig %.3f mm'
              '   (bare TMA: +0.7 / 1.1)', pq['diameter'] * 1e3, pq['defocus'] * 1e3, mmax(np.abs(np.asarray(pq['astig'], dtype=float)))[0] * 1e3))
    except Exception as ME:
        print(sprintf('[6] pupil_quality failed: %s', str(ME)))

    # -- [7] AOI report (polarization: SPREAD < 15 deg preferred) ---------
    aoi = aoi_report(t, fields=optF)
    print(sprintf('[7] worst AOI spread %.1f deg -- OUT of the 15-deg preference on\n'
          '    M1/M2 (f/1.2 parent; see tma_3plus1_aoi_search.py).', mmax([a['aoi_spread_deg'] for a in aoi])[0]))

    # -- [8] deliverables -------------------------------------------------
    rxfile = os.path.join(exdir, 'tma_3plus1.in')
    matfile = os.path.join(exdir, 'tma_3plus1.json')
    t.save(rxfile)
    t.save_spec(matfile)
    print(sprintf('[8] saved: %s\n           + %s', rxfile, matfile))
    if figures:
        try:
            f1 = t.view_orthoviews(['YZ', 'XZ'], nrays=9)
            f1.savefig(os.path.join(exdir, 'tma_3plus1_layout.png'))
            print('    layout: tma_3plus1_layout.png')
        except Exception as ME:
            print(sprintf('    layout skipped (%s)', str(ME)))

    ws = {'D': D, 'R': R, 'TBET': TBET, 'LAM': LAM, 'DPAST': DPAST, 'R4': R4, 'PATCH_RAD_ASEC': PATCH_RAD_ASEC,
            'SECT_MARGIN': SECT_MARGIN, 'exdir': exdir, 'optF': optF, 'tA': tA, 'rA': rA, 'K3': K3, 'bfd': bfd,
            't': t, 'nE': nE, 'rW': rW, 'dy': dy, 'rb': rb, 'rep': rep, 'aoi': aoi, 'rxfile': rxfile,
          'matfile': matfile}
    loc = locals()
    if 'pq' in loc:                              # a pupil_quality that failed left no `pq`, as in MATLAB
        ws['pq'] = loc['pq']
    return ws


def ternary(c, a, b):
    """MATLAB's local function: a if c else b."""
    return a if c else b


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description='3+1 coronagraph front end: unobscured conic TMA + M4 pupil relay.')
    ap.add_argument('--out', required=True, help='folder for the deck, the spec and the figure (new or empty)')
    ap.add_argument('--no-figures', action='store_true', help='do not draw the figure')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('tma_3plus1: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    os.makedirs(a.out, exist_ok=True)
    main(a.out, figures=not a.no_figures)
