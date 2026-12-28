"""tma_offaxis.py
====================================================================
 MACOS DESIGN LAYER -- UNOBSCURED OFF-AXIS CONVEX-SECONDARY TMA
 j18mono-geometry 3-mirror anastigmat (M1 concave, M2 CONVEX, M3
 concave, f/20): exercise the convex-secondary seidel_seed fix (K=0
 seed + correct unfolded focus), conic-optimize to a diffraction-
 limited on-axis anastigmat, then take it OFF-AXIS as an eccentric-
 pupil section, clear the beam, and re-balance over a 2-D field.
====================================================================
 THE CONVEX-SECONDARY FIX.  The n-flip |radii| Seidel model bakes in a
 concave-convex-concave alternation and CANNOT model a convex secondary
 that forms a real intermediate image -- it mis-derives the focus
 (f/20 -> f/0.9) and returns garbage conics (brute-forcing all 8 radius
 signs recovers neither; confirmed vs an independent Gaussian imaging
 chain).  seidel_seed's 'convex' flag (add_mirror ...,convex=True)
 returns the correct UNFOLDED paraxial focus (signed curvature, convex =
 negative lens) + a SAFE K=0 sphere seed; optimize(engine='native')
 over the conics then refines to diffraction-limited.  The geometry +
 recovered conics reproduce j18mono.in (f/20 JWST-class, 2.3 um).

 THE OFF-AXIS RECIPE ("design on-axis, then move off-axis").  A coaxial
 TMA self-obscures (M1 + FP sit in the M2->M3 beam).  set_offaxis('all')
 extracts an eccentric-pupil SECTION -- RptElt != VptElt on the SAME
 parent conic (the engine-true j18sc / JWST-segment primitive) --
 decentering the used sub-aperture until every mirror body clears, then
 re-optimize for the off-axis zone + balance over the field.

 Run:  $ python tma_offaxis.py --out DIR [--no-figures]
 (DIR is created and must be new or empty; the deck, the spec and the
 figures are written there, nothing beside this file.)
====================================================================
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
from pymacos.design.fields import field_grid  # noqa: E402
from pymacos.design.telescope import Telescope  # noqa: E402

# ---- CONFIG: the j18mono f/20 convex-secondary TMA (edit for yours) ---
PARAMS = {
    "MODEL": 256,                          # diffraction grid model size
    "LAM": 2.3e-6,                         # j18mono band (2.3 um)
    "D": 6.605,                            # aperture (m)
    "R": [15.879722, 1.778913, 3.016227],  # |radii| m: M1 concave, M2 CONVEX, M3 concave
    "TBET": [7.169041556, 7.965313479],    # M1->M2, M2->M3 (m, along the folded chief ray)
    "FOV_ARCMIN": 2.0,                     # design HALF-field (arcmin)
    "NMAP": 7,                             # WFE field-map / aperture-scan grid
    "DIFFRACTION_LIMIT": 0.07,             # ~lambda/14 (waves)
}
# ======================================================================


def main(out_dir, *, figures=True, **overrides):
    """Run the template; write its files into `out_dir`; return `ws`, the variables MATLAB's script leaves.
    `overrides` replace values of PARAMS by name (an unknown name is a TypeError)."""
    for k in overrides:
        if k not in PARAMS:
            raise TypeError("tma_offaxis.main() got an unexpected parameter %r" % k)
    P = dict(PARAMS)
    P.update(overrides)
    MODEL = P["MODEL"]
    LAM = P["LAM"]
    D = P["D"]
    R = np.array(P["R"], dtype=float)
    TBET = np.array(P["TBET"], dtype=float)
    FOV_ARCMIN = P["FOV_ARCMIN"]
    NMAP = P["NMAP"]
    DIFFRACTION_LIMIT = P["DIFFRACTION_LIMIT"]

    exdir = str(out_dir)
    os.makedirs(exdir, exist_ok=True)

    optF = field_grid(FOV_ARCMIN, 3, units='arcmin', origin=False)       # 3x3 AREA

    print('====================================================================')
    print(' Unobscured off-axis convex-secondary TMA (j18mono geometry, f/20)')
    print('====================================================================')

    # -- [0] build the on-axis coaxial layout (convex-secondary fix) -----
    t = Telescope(family='TMA', aperture_diameter_m=D, model_size=MODEL, wavelength_m=LAM, grid_npts=41)
    t.add_mirror('M1', radius_m=R[0], spacing_after_m=TBET[0])
    t.add_mirror('M2', radius_m=R[1], spacing_after_m=TBET[1], convex=True)
    t.add_mirror('M3', radius_m=R[2], spacing_after='derive')
    t.add_focal_plane('FP')
    t.build()
    d = t.spec['derived']
    nE = len(t.spec['elt'])
    e = t.spec['elt']
    print(sprintf('\n[0] built: f/%.2f (EFL=%.1f m); convex-fix seed K=[%g %g %g] + correct focus', d['fnum'], d['EFL'], e[0]['Kc'], e[1]['Kc'], e[2]['Kc']))

    # -- [1] all-sphere baseline (uncorrected) ---------------------------
    wfe0 = wf_waves(t, LAM)
    print(sprintf('[1] all-sphere baseline: RMS WFE = %.0f waves (uncorrected)', wfe0))

    # -- [2] on-axis conic optimize -> diffraction-limited anastigmat ----
    #  3 conics null 3rd-order spherical+coma+astig -- the convex-fix payoff.
    r2 = t.optimize(fields_arcmin=[0.5, 1.0], dofs=[0, 0, 0, 0, 0, 0, 0, 1], max_iters=150)
    wfe_c = wf_waves(t, LAM)
    e = t.spec['elt']
    print(sprintf('[2] on-axis conic optimize: %.0f -> %.4f waves -> %s  (K=[%.4f %.4f %.4f])', mmax(r2['wfe_before'])[0] / LAM, wfe_c, ternary(wfe_c < DIFFRACTION_LIMIT, 'DIFFRACTION-LIMITED', 'residual'), e[0]['Kc'], e[1]['Kc'], e[2]['Kc']))

    # -- [3] take it OFF-AXIS as an eccentric-pupil section --------------
    dy = t.set_offaxis('all')
    wfe_off = wf_waves(t, LAM)
    print(sprintf("[3] set_offaxis('all'): decenter %.3f m (%.2f*D); eccentric-pupil WFE = %.3f waves", dy, dy / D, wfe_off))

    # -- [4] refigure radius+conic for the off-axis zone (axial field) ---
    t.optimize(fields_arcmin=np.zeros(0), dofs=[0, 0, 0, 0, 0, 0, 1, 1], max_iters=100)
    t.set_offaxis('none')                       # refresh section poles at the new figure
    wfe_ax = wf_waves(t, LAM)
    print(sprintf('[4] off-axis axial refigure (radius+conic): %.4f waves -> %s', wfe_ax, ternary(wfe_ax < DIFFRACTION_LIMIT, 'DIFFRACTION-LIMITED', 'residual')))

    # -- [5] balance over the +-FOV AREA (tip/tilt/dy+radius+conic) ------
    # 'hold_image': the pupil merit alone trades the plate scale for wavefront
    # when radii or rigid-body moves are free (f/20.1 in, f/27.6 out here, 2026-11-27).
    resf = t.optimize(fields=optF, dofs=[1, 1, 0, 0, 1, 0, 1, 1], max_iters=150, hold_image=True)
    t.set_offaxis('none')
    wfe_fb = mmax(resf['wfe_before'])[0] / LAM
    wfe_fa = mmax(resf['wfe_after'])[0] / LAM
    print(sprintf("[5] +-%g' AREA (3x3): worst %.3f -> %.3f waves -> %s", FOV_ARCMIN, wfe_fb, wfe_fa, ternary(wfe_fa < DIFFRACTION_LIMIT, 'DIFFRACTION-LIMITED', 'residual')))

    # -- [6] field scan + clear apertures + clearance check -------------
    scan = t.realize_apertures(fields=field_grid(FOV_ARCMIN, NMAP, units='arcmin'), margin=0.05, quiet=True)
    rep = t.check_clipping(noload=True, quiet=True)
    n_ok = sum(1 for r in rep if r['ok'])
    all_ok = all(r['ok'] for r in rep)
    print(sprintf('[6] clearance: %d/%d optics clear -> %s', n_ok, len(rep), ternary(all_ok, 'UNOBSCURED', '** OBSCURED (see check_clipping)')))

    # -- [7] exit pupil + save deliverable ------------------------------
    t.add_pupil(len(t.spec['elt']))
    rxfile = os.path.join(exdir, 'tma_offaxis.in')
    matfile = os.path.join(exdir, 'tma_offaxis.json')
    t.save(rxfile)
    t.save_spec(matfile)
    print(sprintf('[7] saved: %s\n           + %s', rxfile, matfile))

    # -- [8] design-report figures --------------------------------------
    # (the figure code runs only with `figures`; the file names are set where MATLAB sets them, after the figure
    # exists, and are in `ws` with or without figures; a figure that fails leaves its name out, as in MATLAB)
    try:
        if figures:
            f1 = t.view_field_map(scan, kind='contour')
        p1 = os.path.join(exdir, 'tma_offaxis_wfe.png')
        if figures:
            f1.savefig(p1)
            print(sprintf('[8] WFE field map: %s', p1))
    except Exception as ME:
        print(sprintf('[8] WFE map skipped (%s)', str(ME)))
    try:
        if figures:
            f2 = t.view_orthoviews(['YZ', 'XZ'], nrays=9)
        p2 = os.path.join(exdir, 'tma_offaxis_layout.png')
        if figures:
            f2.savefig(p2)
            print(sprintf('    orthographic layout: %s', p2))
    except Exception as ME:
        print(sprintf('    layout skipped (%s)', str(ME)))

    # -- summary --------------------------------------------------------
    print('\n--------------------------------------------------------------------')
    print(sprintf(' D=%.1f m | f/%.1f | convex-secondary TMA, j18mono geometry, %s lambda=%.2g um', D, d['fnum'], 'unobscured off-axis', LAM * 1e6))
    print(sprintf(" RMS WFE: baseline %.0f -> on-axis %.4f -> off-axis +-%g' worst %.4f waves", wfe0, wfe_c, FOV_ARCMIN, wfe_fa))
    print(' convex-secondary fix: K=0 seed + correct f/20 focus; conics from optimize.')
    print('====================================================================')

    ws = {'MODEL': MODEL, 'LAM': LAM, 'D': D, 'R': R, 'TBET': TBET, 'FOV_ARCMIN': FOV_ARCMIN, 'NMAP': NMAP,
            'DIFFRACTION_LIMIT': DIFFRACTION_LIMIT, 'exdir': exdir, 'optF': optF, 't': t, 'd': d, 'nE': nE,
            'wfe0': wfe0, 'r2': r2, 'wfe_c': wfe_c, 'dy': dy, 'wfe_off': wfe_off, 'wfe_ax': wfe_ax,
            'resf': resf, 'wfe_fb': wfe_fb, 'wfe_fa': wfe_fa, 'scan': scan, 'rep': rep, 'rxfile': rxfile,
            'matfile': matfile}
    loc = locals()
    ws.update({n: loc[n] for n in ('p1', 'p2') if n in loc})     # a figure that failed left no name, as in MATLAB
    return ws


# ---- helpers --------------------------------------------------------
def wf_waves(t, lam):
    """WF_WAVES  rms wavefront error (waves) of the design as it stands, read on
    the exit pupil's reference sphere with piston and tilt removed
    (Telescope.wavefront; NOT the focal plane, where the engine's path
    differences are not the wavefront)."""
    _, _, r = t.wavefront()
    return r / lam


def ternary(c, a, b):
    """MATLAB's local function: a if c else b."""
    return a if c else b


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description='Unobscured off-axis convex-secondary TMA.')
    ap.add_argument('--out', required=True, help='folder for the deck, the spec and the figures (new or empty)')
    ap.add_argument('--no-figures', action='store_true', help='do not draw the figures')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('tma_offaxis: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    os.makedirs(a.out, exist_ok=True)
    main(a.out, figures=not a.no_figures)
