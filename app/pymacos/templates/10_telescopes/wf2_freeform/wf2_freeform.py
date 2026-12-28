"""wf2_freeform.py  (templates/10_telescopes/ -- a parameterized design driver)
=====================================================================
 WIDE-FIELD 2-MIRROR FREEFORM DESIGNER
=====================================================================
 Pick the knobs below; the script builds an aplanatic Ritchey-Chretien
 and shows what a freeform Zernike departure on the secondary buys --
 in two views, holding every radius and conic (the layout) FIXED:

   A. PER-FIELD POWER.  At a single off-axis field, freeform NULLS the
      astigmatism the 2-mirror conics leave behind -- ~25x, to
      diffraction-limited.
   B. WIDE-FIELD REALITY.  Over a symmetric +-FOV field, freeform
      extends the diffraction-limited field only modestly: a 2-mirror
      has just ONE surface away from the pupil, so its departure gives
      field-LINEAR astigmatism control, which cannot cancel the field-
      SQUARED astigmatism across a wide field.  That is exactly what a
      THIRD mirror buys (-> the off-axis 3-mirror freeform driver).

 Deliverable: the wide-field design (.in + .json).  Headline figure:
 the RMS-WFE-across-field map (modeled on rc_unobscured_wfe.png --
 realize_apertures + view_field_map), plus a before/after field curve.
 Method ref: optical_design/TELESCOPE_DESIGN_REFERENCE.md 7.2 (fix the
 geometry, then correct the wavefront with departures that don't move
 the first order) + 7.3 (NAT: a surface away from the pupil acts
 field-dependently).

 Run:  $ python wf2_freeform.py --out DIR [--no-figures]
 (DIR is created and must be new or empty; the deck, the spec and the
 figures are written there, nothing beside this file.)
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

from pymacos.design.fields import field_grid  # noqa: E402
from pymacos.design.mlab import linspace  # noqa: E402
from pymacos.design.mltext import mat2str, mmax, mmin, sprintf  # noqa: E402
from pymacos.design.telescope import Telescope  # noqa: E402

# ====================  USER DESIGN CHOICES  ==========================
PARAMS = {
    "APERTURE_M": 1.0,         # aperture diameter D (m)
    "PRIMARY_FNUM": 2.0,       # M1 f/#
    "SYSTEM_FNUM": 8.0,        # system f/#  (mag = SYSTEM/PRIMARY)
    "BFD_M": 0.25,             # back focal distance: focus this far behind M1 (m)
    "FOV_ARCMIN": 7.0,         # design HALF-field (arcmin): optimize + evaluate over +-this
    "FREEFORM_ELT": 2,         # mirror(s) to make freeform (2 = secondary, away from pupil).
                               #   Try [1, 2] for both; M1 is at the pupil (field-constant).
    "FREEFORM_MODES": [5, 6, 11],   # ANSI Zernike DOF: 5 defocus, 6 astig, 11 spherical
    "LAM": 633e-9,             # wavelength (m)
    "MODEL": 256,              # diffraction grid model size
    "DIFFRACTION_LIMIT": 0.071,   # ~lambda/14 (waves RMS) -- the Marechal criterion
}
# =====================================================================

EPS = float(np.finfo(float).eps)         # MATLAB's eps


def main(out_dir, *, figures=True, **overrides):
    """Run the template; write its files into `out_dir`; return `ws`, the variables MATLAB's script leaves.
    `overrides` replace values of PARAMS by name (an unknown name is a TypeError)."""
    for k in overrides:
        if k not in PARAMS:
            raise TypeError("wf2_freeform.main() got an unexpected parameter %r" % k)
    P = dict(PARAMS)
    P.update(overrides)
    APERTURE_M = P["APERTURE_M"]
    PRIMARY_FNUM = P["PRIMARY_FNUM"]
    SYSTEM_FNUM = P["SYSTEM_FNUM"]
    BFD_M = P["BFD_M"]
    FOV_ARCMIN = P["FOV_ARCMIN"]
    FREEFORM_ELT = np.asarray(P["FREEFORM_ELT"], dtype=float).reshape(-1)
    FREEFORM_MODES = np.asarray(P["FREEFORM_MODES"], dtype=float).reshape(-1)
    LAM = P["LAM"]
    MODEL = P["MODEL"]
    DIFFRACTION_LIMIT = P["DIFFRACTION_LIMIT"]

    exdir = str(out_dir)
    os.makedirs(exdir, exist_ok=True)

    D = APERTURE_M
    fov_scan = linspace(0, FOV_ARCMIN, 8)               # field-scan sample half-angles
    opt_fov = np.array([FOV_ARCMIN / 2, FOV_ARCMIN])    # off-axis fields fed to the optimizer

    def mk():
        return Telescope(family='RC', aperture_diameter_m=D, primary_fnum=PRIMARY_FNUM,
                         system_fnum=SYSTEM_FNUM, BFD_m=BFD_M, wavelength_m=LAM, model_size=MODEL)

    print('====================================================================')
    print(sprintf(" Wide-field 2-mirror freeform | D=%.2f m | primary f/%.1f | system f/%.1f | +-%g'", D, PRIMARY_FNUM, SYSTEM_FNUM, FOV_ARCMIN))
    print('====================================================================')

    # -- Stage 1 -- aplanatic RC parent + nominal field WFE --------------
    t = mk()
    nE = len(t.spec['elt'])
    t.build()
    print(sprintf('\n[1] aplanatic RC: on-axis %.4f waves; nominal field scan (astig wall)', wf_waves(t, LAM)))
    w_rc = field_scan(t, fov_scan, nE, LAM)

    # -- Stage 2 -- field-balance the conics (the 2-mirror LIMIT) --------
    # 'hold_image': the pupil merit alone trades the plate scale for wavefront
    # when radii or rigid-body moves are free (f/8.0 in, f/7.6 out here, 2026-11-27).
    t.optimize(fields_arcmin=opt_fov, dofs=[0, 0, 0, 0, 0, 0, 1, 1], max_iters=100, hold_image=True)
    w_conic = field_scan(t, fov_scan, nE, LAM)
    print(sprintf('[2] conic field-balance (radius+conic): worst-field %.4f waves (2-mirror astig limit)', mmax(w_conic)[0]))

    # -- Stage 3 -- freeform the secondary, re-optimize over the field ---
    t.optimize_freeform(FREEFORM_ELT, modes=FREEFORM_MODES, fields_arcmin=opt_fov, max_iters=150)
    w_free = field_scan(t, fov_scan, nE, LAM)
    r_conic = dl_radius(w_conic, fov_scan, DIFFRACTION_LIMIT)
    r_free = dl_radius(w_free, fov_scan, DIFFRACTION_LIMIT)
    print(sprintf("[3] + freeform on M%s (modes %s, CALIB OptZern, radii/conics held):\n"
          "    worst-field %.4f waves; diffraction-limited field %.1f' -> %.1f'  (%.2fx area)", mat2str(FREEFORM_ELT), mat2str(FREEFORM_MODES), mmax(w_free)[0], r_conic, r_free, (r_free / mmax([r_conic, EPS])[0]) ** 2))

    # -- Stage 4 -- PER-FIELD POWER: null one off-axis field (the 25x) ---
    # A fresh copy, biased to the field EDGE: conic-optimize there (aplanatic,
    # residual = astigmatism), then freeform that single field to the floor.
    t2 = mk()
    t2.set_field_bias(FOV_ARCMIN)
    rc2 = t2.optimize(fields_arcmin=[], dofs=[0, 0, 0, 0, 0, 0, 1, 1], max_iters=80)
    rf2 = t2.optimize_freeform(FREEFORM_ELT, modes=[5, 6, 8, 11], fields_arcmin=[], max_iters=150)
    w_edge_conic = float(np.asarray(rc2['wfe_after']).reshape(-1)[-1]) / LAM
    w_edge_free = float(np.asarray(rf2['wfe_after']).reshape(-1)[-1]) / LAM
    print(sprintf("[4] single off-axis field (%g'): conic-limit %.4f -> freeform %.4f waves  (%dx, %s)", FOV_ARCMIN, w_edge_conic, w_edge_free, matlab_round(w_edge_conic / mmax([w_edge_free, EPS])[0]), ternary(w_edge_free < DIFFRACTION_LIMIT, 'DIFFRACTION-LIMITED', 'residual')))

    # -- Stage 5 -- WFE-across-field MAP (rc_unobscured model) -----------
    # realize_apertures over a 2-D field grid, then view_field_map -- the same
    # RMS-WFE-over-field report figure rc_unobscured produces.
    # (MATLAB's three try blocks.  What is not a drawing runs with or without `figures`, inside the same try, so that
    # a failure prints MATLAB's "skipped" line and leaves the names after it unset; a name is in `ws` only where
    # MATLAB sets it.)
    try:
        scan = t.realize_apertures(fields=field_grid(FOV_ARCMIN, 7, units='arcmin'), margin=0.05, quiet=True)
        if figures:
            f1 = t.view_field_map(scan, kind='contour')
        p1 = os.path.join(exdir, 'wf2_freeform_wfe.png')
        if figures:
            f1.savefig(p1)
            print(sprintf('[5] WFE-across-field map: %s', p1))
    except Exception as ME:
        print(sprintf('[5] WFE map skipped (%s)', str(ME)))

    # before/after field curve (the freeform-extends-the-field comparison)
    try:
        if figures:
            import matplotlib
            matplotlib.use('Agg')
            import matplotlib.pyplot as plt
            f2 = plt.figure(figsize=(7.8, 5.4))
            ax = f2.add_subplot(1, 1, 1)
            ax.grid(True)
            ax.plot(fov_scan, w_rc, '-o', linewidth=1.3, label='RC nominal')
            ax.plot(fov_scan, w_conic, '-s', linewidth=1.3, label='conic field-balance (2-mirror limit)')
            ax.plot(fov_scan, w_free, '-^', linewidth=1.9, label=sprintf('+ freeform M%s', mat2str(FREEFORM_ELT)))
            ax.axhline(DIFFRACTION_LIMIT, linestyle='--', color='k')
            ax.text(fov_scan[0], DIFFRACTION_LIMIT, r'diffraction limit ($\lambda$/14)', va='bottom')
            ax.set_xlabel('field half-angle (arcmin)')
            ax.set_ylabel('RMS WFE (waves)')
            ax.set_title(sprintf('WFE vs field: freeform on a 2-mirror (D=%g m, f/%g)', D, SYSTEM_FNUM))
            ax.legend(loc='upper left')
            ax.set_yscale('log')
            ax.set_ylim(1e-3, mmax(w_rc)[0] * 1.5)
        p2 = os.path.join(exdir, 'wf2_freeform_fieldcurve.png')
        if figures:
            f2.savefig(p2)
            plt.close(f2)
            print(sprintf('    before/after field curve: %s', p2))
    except Exception as ME:
        print(sprintf('    field curve skipped (%s)', str(ME)))

    # orthographic layout
    try:
        if figures:
            f3 = t.view_orthoviews(['YZ', 'XZ'], nrays=9)
        p3 = os.path.join(exdir, 'wf2_freeform_layout.png')
        if figures:
            f3.savefig(p3)
            print(sprintf('    orthographic layout: %s', p3))
    except Exception as ME:
        print(sprintf('    layout skipped (%s)', str(ME)))

    # -- Stage 6 -- save the deliverable ---------------------------------
    t.add_pupil(len(t.spec['elt']))
    rxfile = os.path.join(exdir, 'wf2_freeform.in')
    matfile = os.path.join(exdir, 'wf2_freeform.json')
    t.save(rxfile)
    t.save_spec(matfile)
    print(sprintf('[6] saved: %s\n           + %s', rxfile, matfile))

    # -- Summary ---------------------------------------------------------
    print('\n--------------------------------------------------------------------')
    print(sprintf(" D=%.2f m | primary f/%.1f | system f/%.1f | BFD=%.0f mm | half-field +-%g'", D, PRIMARY_FNUM, SYSTEM_FNUM, BFD_M * 1000, FOV_ARCMIN))
    print(sprintf(' PER-FIELD : a single off-axis field nulls %.4f -> %.4f waves (%dx, diffraction-limited)', w_edge_conic, w_edge_free, matlab_round(w_edge_conic / mmax([w_edge_free, EPS])[0])))
    print(sprintf(" WIDE-FIELD: diffraction-limited half-field %.1f' -> %.1f' (%.2fx area), worst %.3f->%.3f waves", r_conic, r_free, (r_free / mmax([r_conic, EPS])[0]) ** 2, mmax(w_conic)[0], mmax(w_free)[0]))
    print(sprintf(' freeform on M%s holds all radii/conics (layout unchanged); full wide-field needs a 3rd mirror', mat2str(FREEFORM_ELT)))
    print('====================================================================')

    ws = {'exdir': exdir, 'APERTURE_M': APERTURE_M, 'PRIMARY_FNUM': PRIMARY_FNUM, 'SYSTEM_FNUM': SYSTEM_FNUM,
          'BFD_M': BFD_M, 'FOV_ARCMIN': FOV_ARCMIN, 'FREEFORM_ELT': FREEFORM_ELT,
          'FREEFORM_MODES': FREEFORM_MODES, 'LAM': LAM, 'MODEL': MODEL, 'DIFFRACTION_LIMIT': DIFFRACTION_LIMIT,
          'D': D, 'fov_scan': fov_scan, 'opt_fov': opt_fov, 't': t, 'nE': nE, 'w_rc': w_rc, 'w_conic': w_conic,
          'w_free': w_free, 'r_conic': r_conic, 'r_free': r_free, 't2': t2, 'rc2': rc2, 'rf2': rf2,
          'w_edge_conic': w_edge_conic, 'w_edge_free': w_edge_free, 'rxfile': rxfile,
          'matfile': matfile}
    loc = locals()
    ws.update({n: loc[n] for n in ('scan', 'p1', 'p2', 'p3') if n in loc})     # set where MATLAB sets them
    return ws


# ---- helpers --------------------------------------------------------
def field_scan(t, fovs, nE, lam):
    """FIELD_SCAN  RMS WFE (waves) at each +y field half-angle, via the EMITTED
    biased chief ray (set_field_bias -> build) -- the working off-axis
    mechanism (set_src_fov does NOT move the field for a design trace)."""
    w = np.zeros(np.size(fovs))
    for i in range(w.size):
        t.set_field_bias(fovs[i])
        t.build('', init=False)
        w[i] = wf_waves(t, lam)
    t.set_field_bias(0)
    t.build('', init=False)                             # restore on-axis
    return w


def dl_radius(w, fov, dl):
    """DL_RADIUS  Outer edge of the in-spec band, contiguous from the best
    field (after field-balancing the curve dips mid-field, so measure
    the width of the diffraction-limited band)."""
    inb = w < dl
    if not inb.any():
        return 0.0
    c = mmin(w)[1] - 1                           # MATLAB's [~, c] = min(w): a NaN is skipped
    hi = c
    while hi < inb.size - 1 and inb[hi + 1]:
        hi += 1
    return float(fov[hi])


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


def matlab_round(x):
    """MATLAB's round (halves away from zero), a float; a NaN or an infinity stays (`sprintf('%d', NaN)` prints NaN)."""
    if not math.isfinite(x):
        return float(x)
    return float(math.floor(abs(x) + 0.5)) * (1 if x >= 0 else -1)


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description='Wide-field two-mirror freeform designer.')
    ap.add_argument('--out', required=True, help='folder for the deck, the spec and the figures (new or empty)')
    ap.add_argument('--no-figures', action='store_true', help='do not draw the figures')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('wf2_freeform: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    os.makedirs(a.out, exist_ok=True)
    main(a.out, figures=not a.no_figures)
