"""tma_unobscured.py  (templates/10_telescopes/tma_unobscured/)
=====================================================================
 THE VISIBLE-BAND UNOBSCURED TMA -- coronagraph / imager /
 spectrometer front end.
=====================================================================
 Companion to tma_unobscured_search.py (run that FIRST -- it walks the
 slower-M1 ladder and saves the geometry that is all-clear with every
 mirror's AOI spread under the coronagraph polarization preference).
 This script rebuilds the chosen design, runs the visible-band
 correction ladder with every step visible, aligns the true focal
 plane from a grid of field foci, places the exit pupil (emitted
 PropType=FarField -- the PSF/Strehl hook), and emits the design
 report.

 The design story (Dave, 2026-07-06):
  - visible telescope: 500 nm center wavelength -- the same figure is
    4.6x more waves than at j18's 2.3 um, so the correction ladder
    has to work harder for the same DL verdict;
  - SLOWER M1 than the centered j18: gentler section AOI (< 15 deg
    spread per mirror, the coronagraph polarization rule) and a
    smaller clearing decenter;
  - M2 stays CLOSE to the source->M1 beam: the minimal-clearance
    eccentric section IS that rule (plus the launch-shroud metric);
  - deliverable: an unobscured front end with an accessible exit
    pupil for the coronagraph, and a flat, correctly-TILTED focal
    plane for the imager / spectrometer pickoffs.

 The geometry comes from the search: its file tma_unobscured_geometry.json
 (MATLAB: the .mat of the same name, which this script reads too).

 Run:  $ python tma_unobscured.py --out DIR --geometry FILE [--no-figures]
 (DIR is created and must be new or empty; the deck, the spec, the report and the
 figures are written there, nothing beside this file.  FILE is the .json the
 Python search wrote, or MATLAB's .mat.)
=====================================================================
"""
import copy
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

from pymacos.design.fields import field_grid, field_ring  # noqa: E402
from pymacos.design.geometry import read_geometry  # noqa: E402
from pymacos.design.mltext import colon, mmax, mmin, sprintf  # noqa: E402
from pymacos.design.reports import design_report, wfe_field_diag  # noqa: E402
from pymacos.design.telescope import Telescope  # noqa: E402

# ====================  USER DESIGN CHOICES  ==========================
PARAMS = {
    "DIFFRACTION_LIMIT": 0.071,        # Marechal, waves RMS
}
# =====================================================================

# what a user is told when the geometry file is not given: the file wanted and the script that writes it
NEED_GEOMETRY = ('run tma_unobscured_search.py first, then pass the file it wrote (tma_unobscured_geometry.json): geometry=FILE (--geometry FILE).')


def main(out_dir, *, geometry=None, figures=True, **overrides):
    """Run the template; write its files into `out_dir`; return `ws`, the variables MATLAB's script leaves.
    `geometry`: REQUIRED (MATLAB looks beside the script; the output folder here must be new): the file of the search (the .json of tma_unobscured_search.py or MATLAB's .mat); without it the
    script stops as MATLAB's does when the file is missing.  `overrides` replace values of PARAMS by name (an
    unknown name is a TypeError)."""
    for k in overrides:
        if k not in PARAMS:
            raise TypeError("tma_unobscured.main() got an unexpected parameter %r" % k)
    P = dict(PARAMS)
    P.update(overrides)
    DIFFRACTION_LIMIT = P["DIFFRACTION_LIMIT"]

    exdir = str(out_dir)
    if geometry is None:                         # required (a departure from MATLAB: the output folder must be new)
        raise RuntimeError(NEED_GEOMETRY)
    gfile = str(geometry)
    if not os.path.isfile(gfile):                # MATLAB's error comes before anything is written
        raise RuntimeError(sprintf('run tma_unobscured_search.py first (no %s).', gfile))
    os.makedirs(exdir, exist_ok=True)
    g = read_geometry(gfile)
    c = g['chosen']

    print('====================================================================')
    print(sprintf(' Unobscured visible TMA | f/%.1f primary, %g nm, decenter %.2f x D', c['f1'], c['lambda'] * 1e9, c['decenter'] / c['D']))
    print('====================================================================')

    # -- [1] rebuild the chosen geometry ----------------------------------
    t = Telescope(family='TMA', aperture_diameter_m=c['D'], model_size=256, wavelength_m=c['lambda'], grid_npts=41)
    t.add_mirror('M1', radius_m=c['R'][0], spacing_after_m=c['TBET'][0], conic=c['K'][0])
    t.add_mirror('M2', radius_m=c['R'][1], spacing_after_m=c['TBET'][1], convex=True, conic=c['K'][1])
    t.add_mirror('M3', radius_m=c['R'][2], spacing_after='derive', conic=c['K'][2])
    t.add_focal_plane('FP')
    t.build()
    t.set_offaxis('none', dist=c['decenter'])    # replay the found section
    e = copy.deepcopy(t.spec['elt'])
    print(sprintf('\n[1] chain (eccentric-pupil sections, decenter %.3f m):', c['decenter']))
    for k in range(1, len(e) + 1):
        ek = e[k - 1]
        print(sprintf('    %-4s %-10s Vpt=[%8.3f %8.3f %8.3f]', ek['name'], ek['kind'], ek['Vpt'][0], ek['Vpt'][1], ek['Vpt'][2]))

    # -- [2] the visible-band correction ladder ----------------------------
    # Every step visible (Dave 2026-07-05).  At 500 nm the DL bar is 35 nm
    # RMS -- the same ladder that cruised at 2.3 um has to earn it here.
    def ladder(F):
        return wfe_field_diag(t, F, quiet=True)

    def lprint(tag, d):
        print(sprintf('    %-24s raw %7.3f | -tilt %7.3f | -focus %7.3f | -astig %7.3f', tag, mmax(d['rms_raw'])[0], mmax(d['rms_tilt'])[0], mmax(d['rms_focus'])[0], mmax(d['rms_astig'])[0]))

    print(sprintf('\n[2] correction ladder (waves RMS @ %g nm, field center):', c['lambda'] * 1e9))
    d0 = ladder(np.zeros((1, 2)))
    lprint('[2a] as found:', d0)

    # [2b] refigure radius+conic for the off-axis zone (axial field): the
    # finder's conics were solved for the CENTERED parent; the eccentric
    # section sees a different zone of it.
    t.optimize(fields_arcmin=[], dofs=[0, 0, 0, 0, 0, 0, 1, 1], max_iters=120)
    t.set_offaxis('none')                        # refresh section poles
    d1 = ladder(np.zeros((1, 2)))
    lprint('[2b] off-axis refigure:', d1)

    # [2c] balance over the science field (tip/tilt/dy + radius + conic --
    # pointing DOFs are safe here: no field bias to eat, clearance is
    # re-verified in [4]).
    optF = field_grid(c['field_rad'], 3, units='arcmin', origin=False)
    t.optimize(fields=optF, dofs=[1, 1, 0, 0, 1, 0, 1, 1], max_iters=150)
    t.set_offaxis('none')
    d2 = ladder(np.zeros((1, 2)))
    lprint('[2c] field balance:', d2)

    # [2d] M1 stop-surface freeform, balanced over the field: at 500 nm
    # the conic residual is usually still above the DL bar; the stop
    # surface takes the field-constant part with the least field damage.
    names = [el['name'] for el in t.spec['elt']]
    iM1 = float(names.index('M1') + 1)
    rf = t.optimize_freeform(int(iM1), modes=colon(5, 15), fields_arcmin=[c['field_rad'] / 2, c['field_rad']],
                             max_iters=100)
    d3 = ladder(np.zeros((1, 2)))
    lprint('[2d] + freeform M1:', d3)
    w0 = mmax(d3['rms_raw'])[0]
    print(sprintf('    field center: %.3f waves @ %g nm -> %s', w0, c['lambda'] * 1e9, ternary(w0 < DIFFRACTION_LIMIT, 'DIFFRACTION-LIMITED', 'residual')))

    # [2e] the TRUE focal plane from a grid of field foci (2x2 prelim,
    # 5x5 = final design): the off-axis section's FP is tilted wrt the
    # chief just like the biased centered design's.
    NGRID = 5.0
    SPAN = 0.25
    fa = t.align_focal_plane(grid=int(NGRID), span_arcmin=SPAN)
    print(sprintf('[2e] true FP from %dx%d field foci (+center): tilt %.3f deg, defocus removed %+.3f mm,\n'
          '     field-curvature sag %+.1f to %+.1f um', NGRID, NGRID, fa['tilt_deg'], fa['defocus_m'] * 1e3, mmin(fa['sag_m'])[0] * 1e6, mmax(fa['sag_m'])[0] * 1e6))

    # -- [3] what the field costs ------------------------------------------
    print(sprintf('\n[3] FOV ladder (worst on ring, waves RMS @ %g nm; blur on -tilt):\n    %9s %9s %9s', c['lambda'] * 1e9, 'ring', 'raw', '-tilt'))
    for rr in (0.1, 0.25, 0.5, 1.0):
        dr = ladder(field_ring(rr, units='arcmin'))
        wt = mmax(dr['rms_tilt'])[0]
        print(sprintf("    %8.2f' %9.3f %9.3f%s", rr, mmax(dr['rms_raw'])[0], wt, ternary(wt < DIFFRACTION_LIMIT, '  <- DL', '')))

    # -- [4] clearance + packaging (re-checked AFTER the correction) -------
    scan = t.realize_apertures(fields=field_grid(c['field_rad'], 5, units='arcmin'), margin=0.05, quiet=True)
    rep = t.check_clipping(noload=True)
    print(sprintf('\n[4] clearance: %s (minimal decenter = M2 as close to the', ternary(all(r['obstructs'] == 0 for r in rep), 'UNOBSCURED -- every body clear', '** OBSCURED **')))
    print(sprintf('    source->M1 beam as the %.0f%%-of-D margin allows)', c['margin'] * 100))

    # -- [5] deliverables ---------------------------------------------------
    t.add_pupil(len(t.spec['elt']))              # EP emits PropType=FarField
    rxfile = os.path.join(exdir, 'tma_unobscured.in')
    matfile = os.path.join(exdir, 'tma_unobscured.json')
    t.save(rxfile)
    t.save_spec(matfile)
    print(sprintf('\n[5] saved: %s\n           + %s', rxfile, matfile))
    if figures:
        try:
            from matplotlib.backends.backend_agg import FigureCanvasAgg
            from matplotlib.figure import Figure
            f2 = t.view_orthoviews(['YZ', 'XZ'], nrays=9)
            f2.savefig(os.path.join(exdir, 'tma_unobscured_layout.png'))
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
            ax.set_title(sprintf('field curvature (FP tilt %.3f$^\\circ$)', fa['tilt_deg']))
            fg.savefig(os.path.join(exdir, 'tma_unobscured_fpmap.png'))
            print('    figures: tma_unobscured_layout.png + tma_unobscured_fpmap.png')
        except Exception as ME:
            print(sprintf('    figures skipped (%s)', str(ME)))

    # -- [6] the design report ----------------------------------------------
    print('\n[6] design report:')
    # rings stay INSIDE the designed field: realize_apertures ([4]) sized
    # the clear apertures to the +-FIELD_RAD envelope, so a wider ring
    # loses all rays at the realized stops.
    rpt = design_report(t, rings_arcmin=[0.1, 0.25, c['field_rad']], align=fa,
                        file=os.path.join(exdir, 'tma_unobscured_report.txt'))
    print('    report: tma_unobscured_report.txt')

    return {'exdir': exdir, 'gfile': gfile, 'g': g, 'c': c, 'DIFFRACTION_LIMIT': DIFFRACTION_LIMIT, 't': t,
            'e': e, 'k': float(len(e)), 'd0': d0, 'd1': d1, 'optF': optF, 'd2': d2, 'iM1': iM1, 'rf': rf,
            'd3': d3, 'w0': w0, 'NGRID': NGRID, 'SPAN': SPAN, 'fa': fa, 'rr': rr, 'dr': dr, 'wt': wt,
            'scan': scan, 'rep': rep, 'rxfile': rxfile, 'matfile': matfile, 'rpt': rpt}


# ---- helpers --------------------------------------------------------
def ternary(c, a, b):
    """MATLAB's local function: a if c else b."""
    return a if c else b


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description='The visible-band unobscured TMA front end.')
    ap.add_argument('--out', required=True, help='folder for the deck, the spec, the report and the figures '
                                                 '(new or empty)')
    ap.add_argument('--geometry', default=None, help="REQUIRED: the search's geometry file: the .json of "
                    "tma_unobscured_search.py or MATLAB's .mat")
    ap.add_argument('--no-figures', action='store_true', help='do not draw the figures')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('tma_unobscured: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    if a.geometry is None:                       # not argparse's usage error alone: say which file and which script
        sys.stderr.write(sprintf('tma_unobscured: %s\n', NEED_GEOMETRY))
        sys.exit(2)
    main(a.out, geometry=a.geometry, figures=not a.no_figures)
