"""tma_centered_foldfp.py  (templates/10_telescopes/tma_centered/)
=====================================================================
 THE FOLDED, FIELD-BIASED CENTERED TMA -- the buildable j18.
=====================================================================
 Companion to tma_centered_fold_search.py (run that FIRST -- it scans
 the M3-pushback x field-bias ladders and saves the compliant
 geometry).  This script rebuilds the chosen design, balances the
 conics over the science ring AROUND THE BIASED FIELD CENTER,
 re-verifies the full 3-D clearance, and saves the deliverables.

 The design story (Dave's knobs + packaging, 2026-07-05):
  - the coaxial Korsch's FP lands ON AXIS in the middle of the beam;
  - a FIELD BIAS (source tilt) separates the feed and return bundles;
  - M3 pushed back opens fold room behind the primary;
  - a FLAT FOLD in the M2->M3 FEED (add_fold -- exactly WFE-neutral)
    turns the beam 90 deg into +x with its normal in the X-Z plane,
    so M3, the image, and the FP all sit on a FLAT X-Y BENCH behind
    the primary: no body left in any beam except M2's own accepted
    central obscuration, and the whole back end packages flat.

 The geometry comes from the search: its file tma_centered_fold_geometry.json
 (MATLAB: the .mat of the same name, which this script reads too).

 Run:  $ python tma_centered_foldfp.py --out DIR --geometry FILE [--no-figures]
 (DIR is created and must be new or empty; the deck, the spec, the report and the
 figures are written there, nothing beside this file.  FILE is the .json the
 Python search wrote, or MATLAB's .mat.)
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

import copy  # noqa: E402

from pymacos.design.fields import field_ring  # noqa: E402
from pymacos.design.geometry import read_geometry  # noqa: E402
from pymacos.design.mltext import colon, mmax, mmin, sprintf  # noqa: E402
from pymacos.design.reports import aoi_report, design_report, packaging_report, wfe_field_diag  # noqa: E402
from pymacos.design.telescope import Telescope  # noqa: E402

# ====================  USER DESIGN CHOICES  ==========================
PARAMS = {
    "DIFFRACTION_LIMIT": 0.071,        # Marechal, waves RMS
}
# =====================================================================

# what a user is told when the geometry file is not given: the file wanted and the script that writes it
NEED_GEOMETRY = ('run tma_centered_fold_search.py first, then pass the file it wrote (tma_centered_fold_geometry.json): geometry=FILE (--geometry FILE).')


def main(out_dir, *, geometry=None, figures=True, **overrides):
    """Run the template; write its files into `out_dir`; return `ws`, the variables MATLAB's script leaves.
    `geometry`: REQUIRED (MATLAB looks beside the script; the output folder here must be new): the file of the search (the .json of tma_centered_fold_search.py or MATLAB's .mat); without it the
    script stops as MATLAB's does when the file is missing.  `overrides` replace values of PARAMS by name (an
    unknown name is a TypeError)."""
    for k in overrides:
        if k not in PARAMS:
            raise TypeError("tma_centered_foldfp.main() got an unexpected parameter %r" % k)
    P = dict(PARAMS)
    P.update(overrides)
    DIFFRACTION_LIMIT = P["DIFFRACTION_LIMIT"]

    exdir = str(out_dir)
    if geometry is None:                         # required (a departure from MATLAB: the output folder must be new)
        raise RuntimeError(NEED_GEOMETRY)
    gfile = str(geometry)
    if not os.path.isfile(gfile):                # MATLAB's error comes before anything is written
        raise RuntimeError(sprintf('run tma_centered_fold_search.py first (no %s).', gfile))
    os.makedirs(exdir, exist_ok=True)
    g = read_geometry(gfile)
    c = g['chosen']

    print('====================================================================')
    print(sprintf(" Folded centered TMA | M3 back %.1f m, bias %.1f', fold at z=%.2f m", c['dm3'], c['bias'], c['zfold']))
    print('====================================================================')

    # -- [1] rebuild the chosen geometry ----------------------------------
    t = Telescope(family='TMA', aperture_diameter_m=c['D'], model_size=256, wavelength_m=c['lambda'], grid_npts=41)
    t.add_mirror('M1', radius_m=c['R'][0], spacing_after_m=c['TBET'][0], conic=c['K'][0])
    t.add_mirror('M2', radius_m=c['R'][1], spacing_after_m=c['TBET'][1], convex=True, conic=c['K'][1])
    t.add_mirror('M3', radius_m=c['R'][2], spacing_after='derive', conic=c['K'][2])
    t.add_focal_plane('FP', ap_r=c['fp_ap_r'])
    t.set_field_bias(c['bias'])
    t.add_fold('FM', after='M2', dist_m=c['fold_dist'], to=[1, 0, 0], ap_r=c['fold_ap_r'])
    t.set_hole('M1', c['hole_r'])
    t.build()
    t.center_focal_plane()
    e = copy.deepcopy(t.spec['elt'])
    print('\n[1] chain (M3 + image + FP on the X-Y bench behind the PM):')
    for k in range(1, len(e) + 1):
        ek = e[k - 1]
        print(sprintf('    %-4s %-10s Vpt=[%8.3f %8.3f %8.3f]', ek['name'], ek['kind'], ek['Vpt'][0], ek['Vpt'][1], ek['Vpt'][2]))

    # -- [2] performance-first correction at the biased field --------------
    # Dave 2026-07-05: optical performance over FOV.  The OPD at the bias
    # point is dominated by the symmetric parent's FIELD ASTIGMATISM
    # (~bias^2) -- the earlier ring balance spread 6 DOFs over an 11-point
    # ring and left the bias point astigmatic.  Two corrections stack, each
    # shown as its own step:
    #   [2a] diagnose the raw bias-point ladder (the "before");
    #   [2b] conics+ROC re-derived AT THE BIAS FIELD ONLY -- the classic
    #        annular-field-anastigmat solve (three conics can null coma +
    #        astig at ONE field radius; the FOV pays, stage [3] shows it);
    #   [2c] freeform Zernike departures on M2+M3 -- at a single field the
    #        residual is a FIXED pupil map, so a static mirror figure nulls
    #        it; only the DIFFERENTIAL aberration across the field remains.
    # Pointing DOFs stay out throughout (tip/tilt/decenter would re-center
    # the telescope INTO the bias and put the feed back on the fold --
    # check_clipping guards that trade).
    def ladder(F):
        return wfe_field_diag(t, F, quiet=True)

    def lprint(tag, d):
        print(sprintf('    %-22s raw %7.3f | -tilt %7.3f | -focus %7.3f | -astig %7.3f', tag, mmax(d['rms_raw'])[0], mmax(d['rms_tilt'])[0], mmax(d['rms_focus'])[0], mmax(d['rms_astig'])[0]))

    print(sprintf('\n[2] bias-point correction ladder (waves RMS @ %g um):', c['lambda'] * 1e6))
    d0 = ladder(np.zeros((1, 2)))
    lprint('[2a] as found:', d0)

    rb1 = t.optimize(fields_arcmin=[], dofs=[0, 0, 0, 0, 0, 0, 1, 1], max_iters=120)
    d1 = ladder(np.zeros((1, 2)))
    lprint('[2b] conics at bias:', d1)

    # ONE mirror, center-only -- and the mirror is M1 (Dave 2026-07-05:
    # a Zernike surface on M1 is fine).  M1 IS the aperture stop, so its
    # figure is exactly pupil-conjugate: a field-constant correction with
    # the least field damage, and it is FULLY lit (no normalization
    # degeneracy).  Four lessons from the ways this failed first, kept
    # visible per Dave:
    #  (i)  a RING-balanced freeform trades the center away (0.061 -> 0.122
    #       over a 0.5' ring, mode 4 fighting the detector conjugate);
    #  (ii) TWO mirrors at a single field over-fit -- 14 DOFs for one field
    #       put huge canceling figures on M2/M3 (center 0.044 but the 0.25'
    #       ring collapsed 0.16 -> 0.85 waves);
    #  (iii) modes normalized to a 3.3 m BODY over a 0.32 m lit patch (M2)
    #       are degenerate there -- ill-conditioned OptZern nulls the
    #       center with steep canceling figures that beam walk turns into
    #       field damage.  'lmon' = the measured footprint conditions the
    #       basis when a small-patch mirror must be used;
    #  (iv) M2's conditioned modes 5:11 could not reach the post-conic
    #       higher-order residual at all (0.061 -> 0.060, a no-op) -- the
    #       stop surface with a deeper mode set can.
    names = [el['name'] for el in t.spec['elt']]
    iM1 = float(names.index('M1') + 1)
    rf = t.optimize_freeform(int(iM1), modes=colon(5, 15), fields_arcmin=[], max_iters=100)
    d2 = ladder(np.zeros((1, 2)))
    lprint('[2c] + freeform M1:', d2)

    # [2d] the TRUE focal plane (Dave 2026-07-06): for a biased field the
    # focal plane is TILTED wrt the chief ray, and one focus point cannot
    # identify the tilt -- align_focal_plane maps best-focus points over a
    # FIELD GRID (2x2 for prelim analysis; 5x5 here = final design), fits
    # the detector plane through the foci, and sets FP Vpt + psi from it.
    # Replaces the translate-only center_focal_plane; defocus_m answers
    # "do the plots show a defocused spot?" honestly, and sag_m is the
    # residual FIELD-CURVATURE map the flat detector cannot follow.
    NGRID = 5.0
    SPAN = 0.25                                  # arcmin half-span
    fa = t.align_focal_plane(grid=int(NGRID), span_arcmin=SPAN)
    print(sprintf('[2d] true FP from %dx%d field foci (+center): tilt %.3f deg wrt chief,\n'
          '     defocus removed %+.3f mm; field-curvature sag %+.1f to %+.1f um (rms %.1f um);\n'
          '     best-focus blur RMS %.2e m at the field center', NGRID, NGRID, fa['tilt_deg'], fa['defocus_m'] * 1e3, mmin(fa['sag_m'])[0] * 1e6, mmax(fa['sag_m'])[0] * 1e6, fa['fit_rms_m'] * 1e6, fa['spot_rms_m'][0]))
    if figures:
        try:
            from matplotlib.backends.backend_agg import FigureCanvasAgg
            from matplotlib.figure import Figure
            fg = Figure(figsize=(7.0, 5.6))
            FigureCanvasAgg(fg)
            ax = fg.add_subplot(1, 1, 1)
            cs = ax.contourf(fa['map']['thx_arcmin'], fa['map']['thy_arcmin'], np.asarray(fa['map']['sag_m']) * 1e6,
                             15)
            ax.set_aspect('equal')
            cb = fg.colorbar(cs, ax=ax)
            cb.set_label(r'focus sag from fitted FP  [$\mu$m]')
            ax.set_xlabel(r'$\theta_x$  [arcmin]')
            ax.set_ylabel(r'$\theta_y$  [arcmin]')
            ax.set_title(sprintf("field-curvature map about the %g' bias (FP tilt %.3f$^\\circ$)", c['bias'], fa['tilt_deg']))
            fg.savefig(os.path.join(exdir, 'tma_centered_foldfp_fpmap.png'))
            print('     field map: tma_centered_foldfp_fpmap.png')
        except Exception as ME:
            print(sprintf('     field map skipped (%s)', str(ME)))
    w23 = mmax(d2['rms_raw'])[0] * c['lambda'] / 2.3e-6
    print(sprintf("    bias point at j18's own 2.3 um yardstick: %.3f waves -> %s", w23, ternary(w23 < DIFFRACTION_LIMIT, 'DIFFRACTION-LIMITED', 'residual')))

    # -- [3] what the correction costs in FOV ------------------------------
    # The bias-point solve nulls the aberration AT the bias; the field
    # around it keeps the differential part.  Judge BLUR on the -tilt
    # column: the raw number at a ring field is dominated by the field-
    # dependent TILT the single-point solve no longer balances -- that is
    # distortion / plate scale (calibrated out in imaging), not image
    # quality.  This is the honest performance-vs-FOV curve.
    print(sprintf('\n[3] FOV ladder (worst on ring, waves RMS @ %g um):\n    %9s %9s %9s %12s', c['lambda'] * 1e6, 'ring', 'raw', '-tilt', '-tilt @2.3um'))
    for rr in (0.25, 0.5, 1.0, 2.5):
        dr = ladder(field_ring(rr, units='arcmin'))
        w1 = mmax(dr['rms_raw'])[0]
        wt = mmax(dr['rms_tilt'])[0]
        print(sprintf("    %8.2f' %9.3f %9.3f %12.3f%s", rr, w1, wt, wt * c['lambda'] / 2.3e-6, ternary(wt * c['lambda'] / 2.3e-6 < DIFFRACTION_LIMIT, '  <- DL @2.3um', '')))

    # -- [4] the buildability verdict (re-checked AFTER the correction) ----
    rep = t.check_clipping(noload=True)
    names = [r['name'] for r in rep]
    i2 = float(names.index('M2') + 1)
    others_ok = all(r['obstructs'] == 0 for j, r in enumerate(rep) if j != int(i2) - 1)
    print(sprintf("\n[4] M2's central obscuration is the centered family's accepted\n"
          "    price; every OTHER body %s.", ternary(others_ok, 'is CLEAR of every beam', 'still CONFLICTS')))

    aoi = aoi_report(t)
    pk = packaging_report(t)
    fm = [a for a in aoi if a['name'] == 'FM'][0]
    print(sprintf('    fold AOI %.1f deg (spread %.1f); shroud %.2f x D', fm['aoi_chief_deg'], fm['aoi_spread_deg'], pk['shroud_over_D']))

    # -- [5] deliverables --------------------------------------------------
    t.add_pupil(len(t.spec['elt']))
    rxfile = os.path.join(exdir, 'tma_centered_foldfp.in')
    matfile = os.path.join(exdir, 'tma_centered_foldfp.json')
    t.save(rxfile)
    t.save_spec(matfile)
    print(sprintf('\n[5] saved: %s\n           + %s', rxfile, matfile))

    # (MATLAB makes the next seven variables inside its figure block; here they are made before it, so that `ws`
    # is the same with and without figures)
    enames = [el['name'] for el in t.spec['elt']]
    ib = np.array([float(j + 1) for j, n in enumerate(enames) if n in ('FM', 'M3', 'FP')])
    xx = np.array([t.spec['elt'][int(k) - 1]['Vpt'][0] for k in ib])
    yy = np.array([t.spec['elt'][int(k) - 1]['Vpt'][1] for k in ib])
    lo = mmin(np.concatenate([xx, yy]))[0] - 0.6       # MATLAB: min([xx yy])
    hi = mmax(np.concatenate([xx, yy]))[0] + 0.6
    hid = np.array([float(j + 1) for j, el in enumerate(t.spec['elt']) if el['kind'] == 'Return'])
    iFM = float(enames.index('FM') + 1)
    iFP = float(enames.index('FP') + 1)
    if figures:
        try:
            # ALL figures land in the example directory (usual practice, Dave
            # 2026-07-05) -- the layout, the bench detail, AND the verification
            # views of the pupil retrace.
            # (1) layout + X-Y bench detail.  XY panels render TRUE ray
            # positions from ray_bundle.  Slice choice matters (Dave
            # 2026-07-05): the fold swaps z<->x and PRESERVES y, so the pupil-X
            # slice's spread maps into z -- invisible in an XY view -- while
            # the pupil-Y slice fans out in y along the bench and SHOWS the
            # beam width.  All XY panels start AT THE FOLD: the M1-M2-FM legs
            # project on top of the bench and bury the detail.
            f2 = t.view_orthoviews(['YZ', 'XZ'], nrays=9, hide=[int(h) for h in hid], iend=int(iFP),
                                   zoom=('XY', [lo, hi, lo, hi], [int(iFM), int(iFP)]), zoom_fans='y')
            f2.savefig(os.path.join(exdir, 'tma_centered_foldfp_layout.png'))
            # (2) XY from the fold onward incl. the FP -> ExitPupil -> FP pupil
            # retrace (Returns drawn): the retrace legs must OVERLAY the M3->FP
            # band -- a Return retro-reflects (rhat = -ihat), verified by eye.
            f3 = t.view_orthoviews(['XY'], nrays=9, istart=int(iFM), fans='y', zoom=('XY', [lo, hi, lo, hi]),
                                   zoom_fans='y')
            f3.savefig(os.path.join(exdir, 'tma_centered_foldfp_xy_retrace.png'))
            print('    figures: tma_centered_foldfp_layout.png (bench detail)\n'
                  '             tma_centered_foldfp_xy_retrace.png (pupil retrace)')
        except Exception as ME:
            print(sprintf('    figures skipped (%s)', str(ME)))

    # -- [6] the design report ---------------------------------------------
    # One page: first-order properties (EFL, f/# at M1 and at the FP, plate
    # scale, lambda/D), the WFE-vs-field ladder WITH Strehl (PSF peak over
    # the unaberrated-aperture peak -- real far-field INT through the
    # PropType=FarField exit pupil add_pupil just emitted), the FP tilt,
    # the exit-pupil handle, and packaging/clearance (Dave 2026-07-06).
    print('\n[6] design report:')
    rpt = design_report(t, rings_arcmin=[0.25, 0.5, 1.0, 2.5], align=fa, yardstick_m=2.3e-6,
                        file=os.path.join(exdir, 'tma_centered_foldfp_report.txt'))
    print('    report: tma_centered_foldfp_report.txt')

    return {'exdir': exdir, 'gfile': gfile, 'g': g, 'c': c, 'DIFFRACTION_LIMIT': DIFFRACTION_LIMIT, 't': t,
            'e': e, 'k': float(len(e)), 'd0': d0, 'rb1': rb1, 'd1': d1, 'iM1': iM1, 'rf': rf, 'd2': d2,
            'NGRID': NGRID, 'SPAN': SPAN, 'fa': fa, 'w23': w23, 'rr': rr, 'dr': dr, 'w1': w1, 'wt': wt,
            'rep': rep, 'i2': i2, 'others_ok': others_ok, 'aoi': aoi, 'pk': pk, 'rxfile': rxfile,
            'matfile': matfile, 'ib': ib, 'xx': xx, 'yy': yy, 'lo': lo, 'hi': hi, 'hid': hid, 'iFM': iFM,
            'iFP': iFP, 'rpt': rpt}


# ---- helpers --------------------------------------------------------
def ternary(c, a, b):
    """MATLAB's local function: a if c else b."""
    return a if c else b


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description='Folded, field-biased centered TMA (the buildable j18).')
    ap.add_argument('--out', required=True, help='folder for the deck, the spec, the report and the figures '
                                                 '(new or empty)')
    ap.add_argument('--geometry', default=None, help='REQUIRED: the search\'s geometry file: the .json of '
                    'tma_centered_fold_search.py or MATLAB\'s .mat')
    ap.add_argument('--no-figures', action='store_true', help='do not draw the figures')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('tma_centered_foldfp: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    if a.geometry is None:                       # not argparse's usage error alone: say which file and which script
        sys.stderr.write(sprintf('tma_centered_foldfp: %s\n', NEED_GEOMETRY))
        sys.exit(2)
    main(a.out, geometry=a.geometry, figures=not a.no_figures)
