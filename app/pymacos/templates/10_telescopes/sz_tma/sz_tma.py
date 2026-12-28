"""sz_tma.py  (templates/10_telescopes/sz_tma/)
=====================================================================
 SPHERE + ZERNIKE unobscured three-mirror telescope (e5mono-derived)
=====================================================================
 A design strategy where GEOMETRY and CORRECTION decouple:
   * 0th-order layout = three BASE SPHERES (Kc=0).  The sphere radii
     set first-order power (f/#, EFL); the fold tilts unobscure the
     beam and keep it compact.  No conics -> none of the conic/
     telecentric coupling that bogs down a Korsch search.
   * CORRECTION = Zernike departures on each mirror (CALIB OptZern
     through Telescope.optimize_freeform).

 GEOMETRY (M1, M2 lifted from e5mono; M3 designed to replace its lens
 relay).  M2 is a CONVEX secondary that slows -- but does not reverse
 -- the M1 cone, forming a real f/21 intermediate image 25 m past M2
 (the metrology-injection point).  M3 sits its own radius past that
 image and reimages it 1:1 to a focal plane beside the intermediate
 image.

 HOW IT IS SOLVED (2026-11-29; the method is freeform_unobscured's,
 and the README has the measurements):
   [1] ONE FOLD IS FOUND, NOT TYPED.  A chain of tilted mirrors has
       astigmatism LINEAR in field, set by the fold angles; the
       freeforms cannot remove it without tilting the image, so M2's
       fold is searched until it is gone (confocal_fold).
   [2] THE START IS BUILT MIRROR BY MIRROR: each mirror figured ALONE
       for a sharp image of the axial point (confocal_start).
   [3] ONE POLISH OVER THE FIELD, the three mirrors together, each
       field's image held where it is.
 What is left after that is field curvature and astigmatism quadratic
 in field, and M3's RADIUS sets both: 3 m leaves 0.12 waves at 2',
 6 m leaves 0.035 (the README's table).  The radius is a layout knob.

 Run:  $ python sz_tma.py --out DIR [--no-figures]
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
from pymacos.design.mlab import lsq, mmean, msum  # noqa: E402
from pymacos.design.mltext import mmax, mmin, sprintf  # noqa: E402
from pymacos.design.reports import design_report  # noqa: E402
from pymacos.design.telescope import Telescope  # noqa: E402

# ====================  KNOBS  ========================================
PARAMS = {
    "D": 8.0,                  # aperture diameter (m)  -- e5mono
    "LAM": 1e-6,               # wavelength (m)         -- 1 um
    "MODEL": 256,              # engine model size
    "GRIDN": 41,               # circular ray-grid points (~1200 rays)
    "FOV_ARCMIN": 2.0,         # design HALF-field (arcmin)
    "DIFFRACTION_LIMIT": 0.07,  # "well-corrected" RMS WFE (waves)
    # --- 0th-order all-sphere layout (|radii| m, spacings m, fold tilts deg)
    "R3": 6.0,                 # M3's radius: THE FIELD KNOB.  Longer =
                               # flatter field and a longer train
                               # (3 m: 0.12 waves at 2'; 4.5 m: 0.062;
                               # 6 m: 0.035)
    # None = derived from R3, as MATLAB: R = [51.534, 8.871, R3];  M1 concave, M2 CONVEX, M3 concave.  A value
    # given by the caller is used as given.
    "R": None,
    # None = derived from R3, as MATLAB: TBET = [22.0, 25.0 + R3];  M1->M2; M2->M3 = the intermediate image (25 m
    # past M2) + M3's radius, so M3 images it 1:1.  A value given by the caller is used as given.
    "TBET": None,
    "TILT": [-7.2, 7.06, -4.0],  # fold about x.  M1: e5mono's.  M3: small,
                               # and turned so M3 comes IN beside M1.
                               # M2: a starting guess when FOLD_SOLVE = 2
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
            raise TypeError("sz_tma.main() got an unexpected parameter %r" % k_)
    P_ = dict(PARAMS)
    P_.update(overrides)
    D = P_["D"]
    LAM = P_["LAM"]
    MODEL = P_["MODEL"]
    GRIDN = P_["GRIDN"]
    FOV_ARCMIN = P_["FOV_ARCMIN"]
    DIFFRACTION_LIMIT = P_["DIFFRACTION_LIMIT"]
    R3 = P_["R3"]
    # MATLAB: R = [51.534, 8.871, R3];  TBET = [22.0, 25.0 + R3];  (a name the caller gives is used as given)
    R = np.array([51.534, 8.871, R3]) if P_["R"] is None else np.asarray(P_["R"], dtype=float).reshape(-1)
    TBET = np.array([22.0, 25.0 + R3]) if P_["TBET"] is None else np.asarray(P_["TBET"], dtype=float).reshape(-1)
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
    print(sprintf(' Sphere+Zernike unobscured TMA | D=%.1f m | lambda=%.2g um | e5mono-derived', D, LAM * 1e6))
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
    print(sprintf('\n[2] all-sphere baseline (Kc=0, no Zernikes): RMS WFE = %.0f waves '
          '(uncorrected)\n    each mirror figured alone for a sharp axial image:', wfe0))
    sz, ci = confocal_start(lay, **kw)
    wfe_c = wf_waves(sz, LAM)
    la = mmean(ci['linear_astig_m']) / LAM
    print(sprintf("    confocal start: %.5f waves on axis; linear astigmatism %+.3f waves at %g'", wfe_c, la, FOV_ARCMIN))
    if abs(la) > 0.25:
        print(sprintf('    ** %.1f waves of astigmatism linear in field is in the LAYOUT: the polish '
              'below can only\n       trade it for a tilted image.  Set FOLD_SOLVE.', abs(la)))

    # -- [3] one polish over the field, the three mirrors together ---------
    # 2-D field samples spanning +-FOV in X AND Y.  The system is
    # mirror-symmetric about the y-z (fold) plane, so thx >= 0 only is
    # sampled and each thx > 0 point is weighted twice (it stands for its
    # mirror image): an area-weighted merit over the square field.  Each
    # mirror keeps the normalization radius [2] gave it, and every field's
    # image is HELD where the confocal start puts it (Telescope's default
    # hold: the wavefront merit is taken about each field's own chief ray and
    # by itself leaves the image free to move over the detector).
    h = FOV_ARCMIN
    base = np.array([[1.0, 0.0], [0.0, 1.0], [0.0, -1.0], [1.0, 1.0], [1.0, -1.0]])
    F1 = (h / 2) * base                                    # inner ring (h/2)
    F2 = h * base                                          # outer ring (h)
    F = np.vstack([F1, F2])
    w = Wt(F)
    print(sprintf('\n[3] field polish (waves RMS @ %g um), three mirrors, %d fields:', LAM * 1e6, 1 + F.shape[0]))
    r2 = sz.optimize_freeform([1, 2, 3], modes=MODES, type=ZTYPE, fields=amin_(F), weights=w, max_iters=ITERS)
    wfe = np.asarray(r2['wfe_after'], dtype=float).reshape(-1) / LAM        # per-field, waves
    wfe_f = float(mmax(wfe)[0])                                              # worst field
    wfe_aw = math.sqrt(msum(w * wfe ** 2) / msum(w))                        # area-weighted RMS over the field
    print(sprintf("    +-%g': worst %.4f -> %.4f, area-wtd %.4f waves -> %s", FOV_ARCMIN, mmax(np.asarray(r2['wfe_before'], dtype=float))[0] / LAM, wfe_f, wfe_aw, ternary(wfe_f < DIFFRACTION_LIMIT, 'DIFFRACTION-LIMITED', 'residual')))
    print(sprintf('    image held at weight %.3g: plate scale %+.3f %%, chief ray turned %.3f deg', r2['beam_wt'], 100 * r2['plate_scale_change'], r2['chief_turn_deg']))
    for k in range(1, 4):
        ff = sz.spec['elt'][k - 1]['freeform']
        print(sprintf('    M%d departure: largest coefficient %.4f mm on a radius of %.4f m', k, 1e3 * mmax_(np.abs(np.asarray(ff['coef'], dtype=float))), ff['lmon']))

    # -- [4] the detector, fitted to the field's foci ----------------------
    fa = sz.align_focal_plane(grid=5, span_arcmin=FOV_ARCMIN)
    sag = np.asarray(fa['sag_m'], dtype=float)
    print(sprintf('\n[4] detector fitted to 5x5 field foci (+center): tilt %.3f deg to the chief ray,\n'
          '    defocus removed %+.3f mm, field-curvature sag %+.1f to %+.1f um', fa['tilt_deg'], fa['defocus_m'] * 1e3, mmin(sag)[0] * 1e6, mmax(sag)[0] * 1e6))

    # -- [5] the wavefront by field: RMS and peak-to-valley -----------------
    P = h * np.array([[0, 0], [0.5, 0], [0, 0.5], [0, -0.5], [1, 0], [0, 1], [0, -1], [1, 1], [1, -1]], dtype=float)
    print(sprintf("\n[5] wavefront on the exit pupil's sphere, piston and tilt fitted out "
          "(waves @ %g um):\n      field (arcmin)      RMS      PV", LAM * 1e6))
    for j in range(1, P.shape[0] + 1):
        rj, pj = rms_pv(sz, amin_(P[j - 1]), LAM)
        print(sprintf('     (%+5.2f, %+5.2f)   %6.3f  %6.3f', P[j - 1, 0], P[j - 1, 1], rj, pj))

    # -- [6] field scan (WFE map + clear apertures), then clearance --------
    print(sprintf("\n[6] field scan over +-%g' -> WFE map + apertures", FOV_ARCMIN))
    scan = sz.realize_apertures(fields=field_grid(FOV_ARCMIN, 7, units='arcmin'), margin=0.05, quiet=True)
    rep = sz.check_clipping(noload=True, quiet=True)
    allok = all(bool(r['ok']) for r in rep)
    print(sprintf('    clearance: %d/%d optics clear -> %s', sum(1 for r in rep if r['ok']), len(rep), ternary(allok, 'UNOBSCURED', '** OBSCURED (see check_clipping)')))

    # -- [7] the layout, each mirror drawn to its clear aperture ------------
    # (the figure code runs only with `figures`; the file names are set where MATLAB sets them, after the figure
    # exists, and are in `ws` with or without figures; a figure that fails leaves its name out, as in MATLAB)
    try:
        if figures:
            f2 = sz.view_orthoviews(['YZ', 'XZ'], nrays=9)
        p2 = os.path.join(exdir, 'sz_tma_layout.png')
        if figures:
            f2.savefig(p2)
            print(sprintf('\n[7] orthographic layout: %s', p2))
    except Exception as ME:
        print(sprintf('\n[7] layout skipped (%s)', str(ME)))

    # -- [8] exit pupil + save deliverable, checked on reload ---------------
    sz.add_pupil(len(sz.spec['elt']))
    rxfile = os.path.join(exdir, 'sz_tma.in')
    matfile = os.path.join(exdir, 'sz_tma.json')
    sz.save(rxfile)
    sz.save_spec(matfile)
    print(sprintf('\n[8] saved: %s\n           + %s', rxfile, matfile))
    # the saved deck, loaded on its own (the session's model can be healthy
    # while the file is not)
    # macos.init(MODEL) starts the model afresh at the same size; `session.macos(MODEL)` returns the running engine
    # when the size is not larger, so the public call cannot do it and `session.restart` is used
    session.restart(MODEL)                       # macos.init(MODEL)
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
    sz.build('', init=False)                     # back to the session model

    # -- [9] the WFE field map ----------------------------------------------
    try:
        if figures:
            f1 = sz.view_field_map(scan, kind='contour')
        p1 = os.path.join(exdir, 'sz_tma_wfe.png')
        if figures:
            f1.savefig(p1)
            print(sprintf('\n[9] WFE field map: %s', p1))
    except Exception as ME:
        print(sprintf('\n[9] WFE map skipped (%s)', str(ME)))

    # -- [10] the design report (first order, field, focal plane, packaging)
    print('\n[10] design report:')
    rpt = design_report(sz, rings_arcmin=np.array([0.25, 0.5, 1.0, 1.4]) * FOV_ARCMIN, align=fa,
                        file=os.path.join(exdir, 'sz_tma_report.txt'))
    print('    report: sz_tma_report.txt')

    ws.update({'exdir': exdir, 'D': D, 'LAM': LAM, 'MODEL': MODEL, 'GRIDN': GRIDN, 'FOV_ARCMIN': FOV_ARCMIN,
               'DIFFRACTION_LIMIT': DIFFRACTION_LIMIT, 'R3': R3, 'R': R, 'TBET': TBET, 'TILT': TILT,
               'FOLD_SOLVE': FOLD_SOLVE, 'MODES': MODES, 'ZTYPE': ZTYPE, 'ITERS': ITERS, 'lay': lay,
               'copt': copt, 't0': t0, 'wfe0': wfe0, 'sz': sz, 'ci': ci, 'wfe_c': wfe_c, 'la': la, 'h': h,
               'F1': F1, 'F2': F2, 'F': F, 'w': w, 'r2': r2, 'wfe': wfe, 'wfe_f': wfe_f, 'wfe_aw': wfe_aw,
               'k': k, 'ff': ff, 'fa': fa, 'P': P, 'j': j, 'rj': rj, 'pj': pj, 'scan': scan, 'rep': rep,
               'rxfile': rxfile, 'matfile': matfile, 'nv': nv, 'sv': sv, 'rv': rv,
               'np': npass, 'rpt': rpt})
    loc = locals()
    ws.update({n: loc[n] for n in ('p1', 'p2') if n in loc})     # a figure that failed left no name, as in MATLAB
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


def rms_pv(t, f, lam):
    """RMS_PV  rms and peak-to-valley (waves) of the wavefront at field offset F
    (rad), piston and tilt fitted out over the rays."""
    W, M = t.wavefront(field=f)[:2]
    W = np.asarray(W, dtype=float)
    m = np.asarray(M).astype(bool) & np.isfinite(W)
    ix, iy = np.nonzero(m.T)                       # MATLAB's find: column-major order, 1-based
    ix = ix.astype(float) + 1.0
    iy = iy.astype(float) + 1.0
    Wm = W.T[m.T]                                  # W(m), column-major
    A = np.column_stack([np.ones(ix.size), ix - mmean(ix), iy - mmean(iy)])
    e = Wm - A @ lsq(A, Wm)
    d = e - mmean(e)
    r = math.sqrt(msum(np.abs(d) ** 2) / e.size) / lam                      # std(e, 1)
    pv = (mmax(e)[0] - mmin(e)[0]) / lam
    return r, pv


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
    ap = argparse.ArgumentParser(description='Sphere + Zernike unobscured three-mirror telescope.')
    ap.add_argument('--out', required=True, help='folder for the deck, the spec, the report and the figures '
                                                 '(new or empty)')
    ap.add_argument('--no-figures', action='store_true', help='do not draw the figures')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('sz_tma: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    os.makedirs(a.out, exist_ok=True)
    main(a.out, figures=not a.no_figures)
