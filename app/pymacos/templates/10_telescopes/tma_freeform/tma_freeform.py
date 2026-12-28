"""tma_freeform.py  (templates/10_telescopes/ -- a parameterized design driver)
=====================================================================
 OFF-AXIS UNOBSCURED THREE-MIRROR FREEFORM DESIGNER
=====================================================================
 The companion to wf2_freeform, where freeform genuinely earns its
 keep.  Pick the knobs below; the script seeds a coaxial Korsch TMA
 (3 conics null 3rd-order S_I/II/III), takes an UNOBSCURED off-axis
 section (eccentric pupil), refigures the 3 conics + rigid bodies to
 the best a 3-mirror can do over the field, then layers freeform
 Zernike departures on M2 + M3 -- holding every radius and conic --
 and re-optimizes.  Verifies it is unobscured and saves the
 deliverable (.in + .json + figures).

 WHY THE THIRD MIRROR CHANGES EVERYTHING (ref: optical_design/
 TELESCOPE_DESIGN_REFERENCE.md 6.4, 7).  A 2-mirror has just ONE
 surface away from the pupil, so a freeform there gives only field-
 LINEAR aberration control (wf2_freeform: ~1x field-area gain over a
 wide symmetric field).  An off-axis TMA has TWO surfaces away from
 the pupil (M2, M3), and unobscuring breaks rotational symmetry, so
 the residual is non-rotationally-symmetric -- exactly the regime
 where freeform Zernike departures (placed per Nodal Aberration
 Theory) cancel the field-dependent nodes the conics cannot reach.
 Freeform breaks the 3-conic limit by ~8x here, to diffraction-
 limited over a wide unobscured field.

 Run:  $ python tma_freeform.py --out DIR [--no-figures]
 (DIR is created and must be new or empty; the deck, the spec and the
 figures are written there, nothing beside this file.)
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

from pymacos.design.mltext import mat2str, mmax, sprintf  # noqa: E402
from pymacos.design.fields import field_grid  # noqa: E402
from pymacos.design.telescope import Telescope  # noqa: E402

# ====================  USER DESIGN CHOICES  ==========================
PARAMS = {
    "APERTURE_M": 1.0,         # aperture diameter D (m)
    # Coaxial Korsch TMA seed (validated proof_korsch f/8 fixture, scales with D):
    "M1_RADIUS_M": 8.0, "M1_SPACING_M": 3.0,    # M1 radius + M1->M2 spacing
    "M2_RADIUS_M": 2.0, "M2_SPACING_M": 4.5,    # M2 radius + M2->M3 spacing
    "M3_RADIUS_M": 4.0,                         # M3 radius (M3->focus derived)
    "FOV_ARCMIN": 3.0,         # design HALF-field (arcmin): optimize + evaluate over +-this
    "FREEFORM_ELT": [2, 3],    # mirrors to make freeform (M2, M3 -- both off the pupil)
    "FREEFORM_MODES": [5, 6, 7, 8, 11],   # ANSI Zernike DOF: defocus, astig, coma, spherical
    "LAM": 633e-9,             # wavelength (m)
    "MODEL": 256,              # diffraction grid model size
    "DIFFRACTION_LIMIT": 0.071,   # ~lambda/14 (waves RMS) -- the Marechal criterion
}
# =====================================================================


def main(out_dir, *, figures=True, **overrides):
    """Run the template; write its files into `out_dir`; return `ws`, the variables MATLAB's script leaves.
    `overrides` replace values of PARAMS by name (an unknown name is a TypeError)."""
    for k in overrides:
        if k not in PARAMS:
            raise TypeError("tma_freeform.main() got an unexpected parameter %r" % k)
    P = dict(PARAMS)
    P.update(overrides)
    APERTURE_M = P["APERTURE_M"]
    M1_RADIUS_M, M1_SPACING_M = P["M1_RADIUS_M"], P["M1_SPACING_M"]
    M2_RADIUS_M, M2_SPACING_M = P["M2_RADIUS_M"], P["M2_SPACING_M"]
    M3_RADIUS_M = P["M3_RADIUS_M"]
    FOV_ARCMIN = P["FOV_ARCMIN"]
    FREEFORM_ELT = np.asarray(P["FREEFORM_ELT"], dtype=float).reshape(-1)
    FREEFORM_MODES = np.asarray(P["FREEFORM_MODES"], dtype=float).reshape(-1)
    LAM = P["LAM"]
    MODEL = P["MODEL"]
    DIFFRACTION_LIMIT = P["DIFFRACTION_LIMIT"]

    exdir = str(out_dir)
    os.makedirs(exdir, exist_ok=True)

    D = APERTURE_M
    opt_fov = np.array([FOV_ARCMIN / 2, FOV_ARCMIN])    # off-axis fields fed to the optimizer
    print('====================================================================')
    print(sprintf(" Off-axis unobscured 3-mirror freeform | D=%.2f m | half-field +-%g'", D, FOV_ARCMIN))
    print('====================================================================')

    # -- Stage 1 -- coaxial Korsch TMA seed ------------------------------
    t = Telescope(family='TMA', aperture_diameter_m=D, wavelength_m=LAM, model_size=MODEL)
    t.add_mirror('M1', radius_m=M1_RADIUS_M, spacing_after_m=M1_SPACING_M)
    t.add_mirror('M2', radius_m=M2_RADIUS_M, spacing_after_m=M2_SPACING_M)
    t.add_mirror('M3', radius_m=M3_RADIUS_M, spacing_after='derive')
    t.build()
    nE = len(t.spec['elt'])                            # elts exist only after resolve
    print(sprintf('\n[1] coaxial Korsch TMA seeded: on-axis %.4f waves (%d elts)', wf_waves(t, LAM), nE))

    # -- Stage 2 -- unobscured off-axis section --------------------------
    d = t.set_offaxis('all')
    t.build('', init=False)
    print(sprintf('[2] unobscured off-axis: decenter %.2f m (%.2f D); eccentric-pupil WFE %.1f waves', d, d / D, wf_waves(t, LAM)))

    # -- Stage 3 -- refigure the 3 conics to the 3-mirror LIMIT ----------
    t.optimize(fields_arcmin=[], dofs=[0, 0, 0, 0, 0, 0, 1, 1], max_iters=80)    # axial refigure
    t.set_offaxis('none')
    # 'hold_image': the pupil merit alone may trade the plate scale for wavefront
    # when radii or rigid-body moves are free (see Telescope.optimize, 2026-11-27).
    r0 = t.optimize(fields_arcmin=opt_fov, dofs=[1, 1, 0, 0, 1, 0, 1, 1], max_iters=150, hold_image=True)
    t.set_offaxis('none')
    w_conic = np.asarray(r0['wfe_after'], dtype=float).reshape(-1) / LAM    # per-field (on-axis + opt_fov)
    print(sprintf('[3] 3-conic + rigid optimize: worst-field %.4f waves (3-mirror limit)', mmax(w_conic)[0]))

    # -- Stage 4 -- freeform M2 + M3, re-optimize over the field ---------
    rf = t.optimize_freeform(FREEFORM_ELT, modes=FREEFORM_MODES, fields_arcmin=opt_fov, max_iters=200)
    w_free = np.asarray(rf['wfe_after'], dtype=float).reshape(-1) / LAM
    print(sprintf("[4] + freeform M%s (modes %s, CALIB OptZern, radii/conics held):\n"
          "    worst-field %.4f -> %.4f waves  (%.1fx) -> %s", mat2str(FREEFORM_ELT), mat2str(FREEFORM_MODES), mmax(w_conic)[0], mmax(w_free)[0], mmax(w_conic)[0] / mmax(w_free)[0], ternary(mmax(w_free)[0] < DIFFRACTION_LIMIT, 'DIFFRACTION-LIMITED', 'residual')))

    # -- Stage 5 -- verify UNOBSCURED ------------------------------------
    rep = t.check_clipping(noload=True, quiet=True)
    allok = all(bool(r['ok']) for r in rep)
    print(sprintf('[5] clearance: %d/%d optics clear -> %s', sum(1 for r in rep if r['ok']), len(rep), ternary(allok, 'UNOBSCURED', '** OBSCURED')))

    # -- Stage 6 -- WFE-across-field map (rc_unobscured model) -----------
    # (MATLAB's three try blocks.  What is not a drawing runs with or without `figures`, inside the same try, so that
    # a failure prints MATLAB's "skipped" line and leaves the names after it unset; a name is in `ws` only where
    # MATLAB sets it.)
    try:
        scan = t.realize_apertures(fields=field_grid(FOV_ARCMIN, 7, units='arcmin'), margin=0.05, quiet=True)
        if figures:
            f1 = t.view_field_map(scan, kind='contour')
        p1 = os.path.join(exdir, 'tma_freeform_wfe.png')
        if figures:
            f1.savefig(p1)
            print(sprintf('[6] WFE-across-field map: %s', p1))
    except Exception as ME:
        print(sprintf('[6] WFE map skipped (%s)', str(ME)))

    # before/after field bars (3-conic limit vs + freeform, per field)
    try:
        fov_lbl = np.concatenate([[0.0], opt_fov])
        if figures:
            import matplotlib
            matplotlib.use('Agg')
            import matplotlib.pyplot as plt
            f2 = plt.figure(figsize=(7.2, 5.0))
            ax = f2.add_subplot(1, 1, 1)
            x = np.arange(fov_lbl.size)
            ax.bar(x - 0.2, w_conic, 0.4, label='3-conic limit')
            ax.bar(x + 0.2, w_free, 0.4, label='+ freeform')
            ax.set_xticks(x)
            ax.set_xticklabels([sprintf("%g'", v) for v in fov_lbl])
            ax.grid(True)
            ax.axhline(DIFFRACTION_LIMIT, linestyle='--', color='k')
            ax.text(x[0] - 0.4, DIFFRACTION_LIMIT, r'diffraction limit ($\lambda$/14)', va='bottom')
            ax.set_xlabel('field half-angle (arcmin)')
            ax.set_ylabel('RMS WFE (waves)')
            ax.set_title(sprintf('Off-axis TMA: freeform M%s breaks the 3-conic limit', mat2str(FREEFORM_ELT)))
            ax.legend(loc='upper left')
        p2 = os.path.join(exdir, 'tma_freeform_fields.png')
        if figures:
            f2.savefig(p2)
            plt.close(f2)
            print(sprintf('    per-field before/after: %s', p2))
    except Exception as ME:
        print(sprintf('    field bars skipped (%s)', str(ME)))

    # orthographic layout
    try:
        if figures:
            f3 = t.view_orthoviews(['YZ', 'XZ'], nrays=9)
        p3 = os.path.join(exdir, 'tma_freeform_layout.png')
        if figures:
            f3.savefig(p3)
            print(sprintf('    orthographic layout: %s', p3))
    except Exception as ME:
        print(sprintf('    layout skipped (%s)', str(ME)))

    # -- Stage 7 -- save the deliverable ---------------------------------
    t.add_pupil(len(t.spec['elt']))
    rxfile = os.path.join(exdir, 'tma_freeform.in')
    matfile = os.path.join(exdir, 'tma_freeform.json')
    t.save(rxfile)
    t.save_spec(matfile)
    print(sprintf('[7] saved: %s\n           + %s', rxfile, matfile))

    # -- Summary ---------------------------------------------------------
    print('\n--------------------------------------------------------------------')
    print(sprintf(" D=%.2f m | off-axis %.2f D (unobscured) | half-field +-%g'", D, d / D, FOV_ARCMIN))
    print(sprintf(' worst-field RMS WFE: 3-conic limit %.4f -> + freeform %.4f waves  (%.1fx)', mmax(w_conic)[0], mmax(w_free)[0], mmax(w_conic)[0] / mmax(w_free)[0]))
    print(sprintf(' freeform on M%s holds all radii/conics; the 3rd mirror gives the field-', mat2str(FREEFORM_ELT)))
    print(' dependent control a 2-mirror cannot (cf. wf2_freeform: ~1x over a wide field)')
    print('====================================================================')

    ws = {'exdir': exdir, 'APERTURE_M': APERTURE_M, 'M1_RADIUS_M': M1_RADIUS_M, 'M1_SPACING_M': M1_SPACING_M,
          'M2_RADIUS_M': M2_RADIUS_M, 'M2_SPACING_M': M2_SPACING_M, 'M3_RADIUS_M': M3_RADIUS_M,
          'FOV_ARCMIN': FOV_ARCMIN, 'FREEFORM_ELT': FREEFORM_ELT, 'FREEFORM_MODES': FREEFORM_MODES,
          'LAM': LAM, 'MODEL': MODEL, 'DIFFRACTION_LIMIT': DIFFRACTION_LIMIT, 'D': D, 'opt_fov': opt_fov,
          't': t, 'nE': nE, 'd': d, 'r0': r0, 'w_conic': w_conic, 'rf': rf, 'w_free': w_free, 'rep': rep,
          'rxfile': rxfile, 'matfile': matfile}
    loc = locals()
    ws.update({n: loc[n] for n in ('scan', 'fov_lbl', 'p1', 'p2', 'p3') if n in loc})   # set where MATLAB sets them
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
    ap = argparse.ArgumentParser(description='Off-axis unobscured three-mirror freeform designer.')
    ap.add_argument('--out', required=True, help='folder for the deck, the spec and the figures (new or empty)')
    ap.add_argument('--no-figures', action='store_true', help='do not draw the figures')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('tma_freeform: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    os.makedirs(a.out, exist_ok=True)
    main(a.out, figures=not a.no_figures)
