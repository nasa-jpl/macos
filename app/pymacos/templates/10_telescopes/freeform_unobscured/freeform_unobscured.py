"""freeform_unobscured.py  (templates/10_telescopes/freeform_unobscured/)
=====================================================================
 SPHERE + ZERNIKE (freeform) UNOBSCURED TELESCOPE -- the visible-band
 3+n front end (coronagraph + imager + spectrometer).
=====================================================================
 Dave 2026-07-06: the conic eccentric-pupil section approach
 (../tma_unobscured) does not meet requirements -- its AOI-safe
 sections are shroud-expensive and the conic/telecentric coupling
 fights every repackaging move.  The SPHERE+ZERNIKE strategy
 (../sz_tma, e5mono-derived) is the direction for 3+n mirrors:
   * 0th-order layout = base SPHERES placed for packaging; the fold
     TILTS unobscure the beam while M2 stays CLOSE to the source->M1
     beam (the tilted-fold topology is the shroud-cheap alternative
     the eccentric section can't reach);
   * aberration correction = Zernike (freeform) departures on the
     mirrors.
 This example is the 3-mirror front end at 500 nm; the "+n" relay
 mirrors (per-instrument coronagraph / imager / spectrometer feeds
 off the shared field) are the roadmap stages that follow it.

 HOW IT IS SOLVED (2026-11-28; the README has the measurements):
   [1] ONE FOLD IS FOUND, NOT TYPED.  A chain of tilted mirrors has
       astigmatism LINEAR in field, set by the fold angles and the
       mirrors' magnifications.  The freeforms cannot remove it without
       tilting the image by tens of degrees, so it is removed in the
       layout: M2's fold is searched until it is gone (confocal_fold).
   [2] THE START IS BUILT MIRROR BY MIRROR.  Each mirror is figured
       ALONE for a sharp image of the axial point -- M1 for its focus,
       M2 for the intermediate image, M3 for the final image
       (confocal_start): seconds each, millimeter coefficients, each on
       a normalization radius measured from its own beams.
   [3] ONE POLISH OVER THE FIELD, all three mirrors together, with each
       field's image held where it is.

 Run:  $ python freeform_unobscured.py --out DIR [--no-figures]
 (DIR is created and must be new or empty; the deck, the spec, the
 report and the figures are written there, nothing beside this file.)
=====================================================================
"""
import math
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

from pymacos.design import session  # noqa: E402
from pymacos.design.confocal import confocal_fold, confocal_start  # noqa: E402
from pymacos.design.fields import field_grid  # noqa: E402
from pymacos.design.mlab import mmean, msum  # noqa: E402
from pymacos.design.mltext import mmax, mmin, sprintf  # noqa: E402
from pymacos.design.reports import design_report, wfe_field_diag  # noqa: E402
from pymacos.design.telescope import Telescope  # noqa: E402

# ====================  KNOBS  ========================================
PARAMS = {
    "D": 8.0,                  # aperture diameter (m)   -- e5mono heritage
    "LAM": 0.5e-6,             # 500 nm center wavelength: VISIBLE telescope
    "MODEL": 256,              # engine model size
    "GRIDN": 41,               # circular ray-grid points (~1200 rays)
    "FOV_ARCMIN": 1.0,         # design HALF-field (arcmin); the visible
                               # diffraction limit is 35 nm RMS
    "DIFFRACTION_LIMIT": 0.071,
    # --- 0th-order all-sphere layout (|radii| m, spacings m, fold tilts deg)
    # M1 f/3.2 (slower than the centered j18's f/1.2 -- gentle AOI), convex
    # M2 slows the cone to a real f/21 intermediate image between M2 and M3
    # (the metrology-injection point), M3 reimages it 1:1 beside itself.
    "R": [51.534, 8.871, 3.0],   # M1 concave, M2 CONVEX, M3 concave
    "TBET": [22.0, 28.0],        # M1->M2, M2->M3 along the folded chief
    "TILT": [-7.2, 7.06, -4.0],  # fold about x.  M1: e5mono's.  M3: small,
                               # and turned so the fold found for M2
                               # brings M3 IN toward the axis (+4 or more
                               # sends it out: the envelope grows from
                               # 1.5 D to 2.0 D and beyond).  M2: a
                               # starting guess when FOLD_SOLVE = 2.
    "FOLD_SOLVE": 2,           # the mirror whose fold is found for no
                               # linear astigmatism (None = keep TILT as
                               # typed, and see what [2] reports)
    # --- correction: e5mono's BornWolf Zernike set (piston dropped) = every
    # term even across the fold plane, through radial order 6
    "MODES": [3, 4, 5, 9, 10, 11, 12, 13, 19, 20, 21, 22, 23, 24, 25],
    "ZTYPE": "BornWolf",
    "ITERS": 200,
}
# =====================================================================


def main(out_dir, *, figures=True, **overrides):
    """Run the template; write its files into `out_dir`; return `ws`, the variables MATLAB's script leaves.
    `overrides` replace values of PARAMS by name (an unknown name is a TypeError)."""
    for k_ in overrides:
        if k_ not in PARAMS:
            raise TypeError("freeform_unobscured.main() got an unexpected parameter %r" % k_)
    P_ = dict(PARAMS)
    P_.update(overrides)
    D = P_["D"]
    LAM = P_["LAM"]
    MODEL = P_["MODEL"]
    GRIDN = P_["GRIDN"]
    FOV_ARCMIN = P_["FOV_ARCMIN"]
    DIFFRACTION_LIMIT = P_["DIFFRACTION_LIMIT"]
    R = np.asarray(P_["R"], dtype=float).reshape(-1)
    TBET = np.asarray(P_["TBET"], dtype=float).reshape(-1)
    TILT = np.array(P_["TILT"], dtype=float).reshape(-1)
    FOLD_SOLVE = P_["FOLD_SOLVE"]
    if FOLD_SOLVE is None or np.size(FOLD_SOLVE) == 0:
        FOLD_SOLVE = np.zeros(0)                 # MATLAB's []: None and any empty list mean "keep TILT as typed"
    else:
        FOLD_SOLVE = int(np.asarray(FOLD_SOLVE).ravel()[0])
    MODES = np.asarray(P_["MODES"], dtype=float).reshape(-1)
    ZTYPE = P_["ZTYPE"]
    ITERS = P_["ITERS"]

    exdir = str(out_dir)
    os.makedirs(exdir, exist_ok=True)

    print('====================================================================')
    print(sprintf(' Freeform (sphere+Zernike) unobscured telescope | D=%.1f m | %g nm', D, LAM * 1e9))
    print('====================================================================')
    lay = {'D': D, 'wavelength': LAM, 'R': R, 'spacing': TBET, 'tilt_deg': TILT.copy(),
           'convex': np.array([False, True, False])}
    copt = ['modes', MODES, 'type', ZTYPE, 'field_arcmin', FOV_ARCMIN, 'model_size', MODEL, 'grid_npts', GRIDN]
    kw = dict(zip(copt[0::2], copt[1::2]))                     # MATLAB: copt{:}

    # -- [1] the fold that leaves no linear astigmatism --------------------
    ws = {}
    if np.size(FOLD_SOLVE) != 0:
        print(sprintf("\n[1] M%d's fold for no astigmatism linear in field:", FOLD_SOLVE))
        tk, fi = confocal_fold(lay, FOLD_SOLVE, **kw)
        lay['tilt_deg'][FOLD_SOLVE - 1] = tk
        print(sprintf('    -> fold tilts [%.2f  %.4f  %.2f] deg (%d confocal starts)', lay['tilt_deg'], np.size(fi['tilts'])))
        ws['fi'] = fi
    else:
        print(sprintf('\n[1] fold tilts as typed: [%.2f  %.4f  %.2f] deg', lay['tilt_deg']))
    TILT = lay['tilt_deg'].copy()

    # -- [2] the all-sphere layout, then each mirror figured alone ----------
    t0 = Telescope(family='TMA', aperture_diameter_m=D, model_size=MODEL, wavelength_m=LAM, grid_npts=GRIDN)
    t0.set_base_sphere(True)                    # hold base spheres (Kc=0)
    t0.add_mirror('M1', radius_m=R[0], spacing_after_m=TBET[0], tilt_deg=TILT[0])
    t0.add_mirror('M2', radius_m=R[1], spacing_after_m=TBET[1], tilt_deg=TILT[1], convex=True)
    t0.add_mirror('M3', radius_m=R[2], spacing_after='derive', tilt_deg=TILT[2])
    t0.add_focal_plane('FP')
    t0.build()
    wfe0 = wf_waves(t0, LAM)
    print(sprintf('\n[2] all-sphere layout: real intermediate focus between M2 and '
          'M3 (met injection);\n    uncorrected baseline %.0f waves @ %g nm\n'
          '    each mirror figured alone for a sharp axial image:', wfe0, LAM * 1e9))
    t, ci = confocal_start(lay, **kw)
    nE = len(t.spec['elt'])
    wfe_c = wf_waves(t, LAM)
    la = mmean(ci['linear_astig_m']) / LAM
    print(sprintf("    confocal start: %.5f waves on axis; linear astigmatism %+.3f waves at %g'", wfe_c, la, FOV_ARCMIN))
    if abs(la) > 0.25:
        print(sprintf('    ** %.1f waves of astigmatism linear in field is in the LAYOUT: the polish '
              'below can only\n       trade it for a tilted image.  Set FOLD_SOLVE.', abs(la)))

    # -- [3] one polish over the field, the three mirrors together ---------
    # Fields are 2-D area-weighted (mirror symmetry about the y-z fold plane:
    # sample thx >= 0, weight thx > 0 twice).  Each mirror keeps the
    # normalization radius [2] gave it.  Every field's image is HELD where the
    # confocal start puts it (Telescope's default hold, at its own weight: the
    # merit is taken about each field's own chief ray and by itself leaves the
    # image free to move over the detector).
    h = FOV_ARCMIN
    base = np.array([[1.0, 0.0], [0.0, 1.0], [0.0, -1.0], [1.0, 1.0], [1.0, -1.0]])
    F1 = (h / 2) * base
    F2 = h * base
    F = np.vstack([F1, F2])
    w = Wt(F)
    print(sprintf('\n[3] field polish (waves RMS @ %g nm), three mirrors, %d fields:', LAM * 1e9, 1 + F.shape[0]))
    r2 = t.optimize_freeform([1, 2, 3], modes=MODES, type=ZTYPE, fields=amin_(F), weights=w, max_iters=ITERS)
    wfe = np.asarray(r2['wfe_after'], dtype=float).reshape(-1) / LAM
    wfe_f = float(mmax(wfe)[0])
    wfe_aw = math.sqrt(msum(w * wfe ** 2) / msum(w))
    print(sprintf("    +-%g': worst %.4f -> %.4f, area-wtd %.4f waves -> %s", FOV_ARCMIN, mmax(np.asarray(r2['wfe_before'], dtype=float))[0] / LAM, wfe_f, wfe_aw, ternary(wfe_f < DIFFRACTION_LIMIT, 'DIFFRACTION-LIMITED', 'residual')))
    print(sprintf('    image held at weight %.3g: plate scale %+.3f %%, chief ray turned %.3f deg', r2['beam_wt'], 100 * r2['plate_scale_change'], r2['chief_turn_deg']))
    for k in range(1, 4):
        ff = t.spec['elt'][k - 1]['freeform']
        print(sprintf('    M%d departure: largest coefficient %.4f mm on a radius of %.4f m', k, 1e3 * mmax_(np.abs(np.asarray(ff['coef'], dtype=float))), ff['lmon']))

    # -- [4] the TRUE focal plane (grid of field foci) ---------------------
    # 2x2 for prelim, 5x5 = final design (Dave 2026-07-06); the folded
    # chain's FP is tilted wrt the chief.  Runs BEFORE add_pupil.
    NGRID = 5
    SPAN = FOV_ARCMIN
    fa = t.align_focal_plane(grid=NGRID, span_arcmin=SPAN)
    sag = np.asarray(fa['sag_m'], dtype=float)
    print(sprintf('\n[4] true FP from %dx%d field foci (+center): tilt %.3f deg, defocus removed %+.3f mm,\n'
          '    field-curvature sag %+.1f to %+.1f um', NGRID, NGRID, fa['tilt_deg'], fa['defocus_m'] * 1e3, mmin(sag)[0] * 1e6, mmax(sag)[0] * 1e6))

    # -- [5] field map + clearance ------------------------------------------
    # NO apertures at this design stage (Dave 2026-07-06: run without
    # apertures for the first design steps; add them once the design
    # approaches its objectives).  This also sidesteps the
    # realize_apertures frame bug on tilted-fold designs -- footprint
    # centers measured in GLOBAL XY but emitted as LOCAL ApVec offsets, so
    # the saved .in loses every ray on reload (sz_tma.in carries this
    # latent; see Telescope.clear_realized_apertures).  The WFE field map
    # comes straight from the field diagnostic instead.
    Fmap = field_grid(FOV_ARCMIN, 7, units='arcmin')
    dmap = wfe_field_diag(t, Fmap, quiet=True)
    scan = {'fields': Fmap * 180 * 60 / math.pi, 'wfe': np.asarray(dmap['rms_raw'], dtype=float).reshape(-1)}
    rep = t.check_clipping(noload=True, quiet=True)
    allok = all(bool(r['ok']) for r in rep)
    print(sprintf('\n[5] clearance (bodies vs beams): %d/%d optics clear -> %s', sum(1 for r in rep if r['ok']), len(rep), ternary(allok, 'UNOBSCURED', '** OBSCURED **')))

    # -- [6] deliverables ---------------------------------------------------
    t.add_pupil(len(t.spec['elt']))              # EP emits PropType=FarField
    rxfile = os.path.join(exdir, 'freeform_unobscured.in')
    matfile = os.path.join(exdir, 'freeform_unobscured.json')
    t.save(rxfile)
    t.save_spec(matfile)
    print(sprintf('\n[6] saved: %s\n           + %s', rxfile, matfile))
    # Standalone verification of the SAVE (the tma_centered_foldfp lesson:
    # the in-session model can be healthy while the .in is not).
    # macos.init(256) starts the model afresh at the same size; `session.macos(256)` returns the running engine,
    # so the public call cannot do it and `session.restart` is used
    session.restart(256)                         # macos.init(256)
    m = session.engine()
    with session.quiet():
        nv = m.load(rxfile)                      # macos.load_rx
        rms_, nrays_, _npts = m.trace_rays(nv)   # macos.trace
        sv = {'nRays': int(nrays_), 'rmsWFE': float(rms_)}
        pos, dr, opl, ok_trace, ok_pass = m.getRayInfo(sv['nRays'])      # macos.get_ray_info
    rv = {'pos': np.asarray(pos, dtype=float), 'dir': np.asarray(dr, dtype=float),
          'opl': np.asarray(opl, dtype=float).reshape(-1),
          'ok_trace': np.asarray(ok_trace, dtype=bool).reshape(-1),
          'ok_pass': np.asarray(ok_pass, dtype=bool).reshape(-1)}
    npass = int(np.count_nonzero(rv['ok_pass'] & rv['ok_trace']))
    print(sprintf('    standalone reload: %d elts, %d/%d rays pass -> %s', nv, npass, sv['nRays'], ternary(npass > 0.9 * sv['nRays'], 'VERIFIED', '** BROKEN **')))
    t.build('', init=False)                      # back to the session model
    if figures:
        try:
            f1 = t.view_field_map(scan, kind='contour')
            f1.savefig(os.path.join(exdir, 'freeform_unobscured_wfe.png'))
            f2 = t.view_orthoviews(['YZ', 'XZ'], nrays=9)
            f2.savefig(os.path.join(exdir, 'freeform_unobscured_layout.png'))
            import matplotlib
            matplotlib.use('Agg')
            import matplotlib.pyplot as plt
            fg = plt.figure(figsize=(7.0, 5.5))
            ax = fg.add_subplot(1, 1, 1)
            cs = ax.contourf(np.asarray(fa['map']['thx_arcmin'], dtype=float),
                             np.asarray(fa['map']['thy_arcmin'], dtype=float),
                             np.asarray(fa['map']['sag_m'], dtype=float) * 1e6, 15)
            ax.set_aspect('equal')
            cb = fg.colorbar(cs, ax=ax)
            cb.set_label(r'focus sag from fitted FP  [$\mu$m]')
            ax.set_xlabel(r'$\theta_x$  [arcmin]')
            ax.set_ylabel(r'$\theta_y$  [arcmin]')
            ax.set_title(sprintf('field curvature (FP tilt %.3f$^\\circ$)', fa['tilt_deg']))
            fg.savefig(os.path.join(exdir, 'freeform_unobscured_fpmap.png'))
            plt.close(fg)
            print('    figures: wfe + layout + fpmap PNGs in the example dir')
        except Exception as ME:
            print(sprintf('    figures skipped (%s)', str(ME)))

    # -- [7] the design report ----------------------------------------------
    print('\n[7] design report:')
    rpt = design_report(t, rings_arcmin=np.array([0.25, 0.5, 1.0, 1.4]) * FOV_ARCMIN, align=fa,
                        file=os.path.join(exdir, 'freeform_unobscured_report.txt'))
    print('    report: freeform_unobscured_report.txt')

    # -- [8] roadmap (the "+n") ---------------------------------------------
    print('\n[8] +n roadmap: relay mirrors feed each instrument a small patch of the shared\n'
          '    field at the aligned FP -- coronagraph at the FarField exit pupil, imager\n'
          '    and spectrometer pickoffs; per-mirror AOI spread stays under the 15 deg\n'
          '    polarization preference (see the report).  Next stages of this example.')

    ws.update({'exdir': exdir, 'D': D, 'LAM': LAM, 'MODEL': MODEL, 'GRIDN': GRIDN, 'FOV_ARCMIN': FOV_ARCMIN,
               'DIFFRACTION_LIMIT': DIFFRACTION_LIMIT, 'R': R, 'TBET': TBET, 'TILT': TILT,
               'FOLD_SOLVE': FOLD_SOLVE, 'MODES': MODES, 'ZTYPE': ZTYPE, 'ITERS': ITERS, 'lay': lay,
               'copt': copt, 't0': t0, 'wfe0': wfe0, 't': t, 'ci': ci, 'nE': nE, 'wfe_c': wfe_c, 'la': la,
               'h': h, 'F1': F1, 'F2': F2, 'F': F, 'w': w, 'r2': r2, 'wfe': wfe, 'wfe_f': wfe_f,
               'wfe_aw': wfe_aw, 'k': k, 'ff': ff, 'NGRID': NGRID, 'SPAN': SPAN, 'fa': fa, 'Fmap': Fmap,
               'dmap': dmap, 'scan': scan, 'rep': rep, 'rxfile': rxfile, 'matfile': matfile, 'nv': nv,
               'sv': sv, 'rv': rv, 'np': npass, 'rpt': rpt})
    return ws


# ---- helpers --------------------------------------------------------
def amin_(A):
    """MATLAB's anonymous function amin_ = @(A) deg2rad(A/60): arcmin -> rad."""
    return (math.pi / 180) * (np.asarray(A, dtype=float) / 60)


def Wt(Fam):
    """MATLAB's anonymous function Wt = @(Fam) [1, 1 + (Fam(:,1).' > 0)]: on-axis 1; thx=0 -> 1; thx>0 -> 2."""
    return np.concatenate([[1.0], 1.0 + (np.asarray(Fam, dtype=float)[:, 0] > 0)])


def wf_waves(t, lam):
    """WF_WAVES  rms wavefront error (waves) of the design as it stands, read on
    the exit pupil's reference sphere with piston and tilt removed
    (Telescope.wavefront; NOT the focal plane, where the engine's path
    differences are not the wavefront)."""
    _, _, r = t.wavefront()
    return r / lam


def mmax_(x):
    """MATLAB's `max(x)` of a vector as an argument of `sprintf`: the largest element, NaN skipped; for an empty
    `x` MATLAB's `[]`, which `sprintf` prints as an empty field (`mltext.mmax` gives None there)."""
    v = mmax(x)[0]
    return np.zeros(0) if v is None else v


def ternary(c, a, b):
    """MATLAB's local function: a if c else b."""
    return a if c else b


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description='Sphere + Zernike (freeform) unobscured telescope, visible band.')
    ap.add_argument('--out', required=True, help='folder for the deck, the spec, the report and the figures '
                                                 '(new or empty)')
    ap.add_argument('--no-figures', action='store_true', help='do not draw the figures')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('freeform_unobscured: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    os.makedirs(a.out, exist_ok=True)
    main(a.out, figures=not a.no_figures)
