"""rc_onaxis.py  (templates/10_telescopes/ -- a parameterized design driver)
=====================================================================
 PARAMETERIZED ON-AXIS RITCHEY-CHRETIEN DESIGNER
=====================================================================
 The classical Cassegrain-form RC: a two-mirror APLANAT (zero 3rd-order
 spherical AND coma by construction), so it is diffraction-limited
 on-axis.  Its field is limited by ASTIGMATISM, which two conics cannot
 null -- that limit is precisely why wide-field telescopes add a third
 mirror (a TMA).  This driver builds the RC from your aperture + f-
 numbers, reports its first-order properties (including the central
 obscuration the secondary casts), shows WFE vs field, then field-balances
 the conics for a WIDER corrected field and saves that as the deliverable
 (better-across-the-field usually beats perfect-on-axis for a real
 instrument).

 This is the OBSCURED baseline.  For the unobscured (coronagraph-feed)
 version that decenters to an eccentric pupil, see ../rc_unobscured.

 Run:  $ python rc_onaxis.py --out DIR [--no-figures]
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

from pymacos.design.mlab import linspace  # noqa: E402
from pymacos.design.mltext import mmax0, sprintf  # noqa: E402
from pymacos.design.telescope import Telescope  # noqa: E402

# ====================  USER DESIGN CHOICES  ==========================
PARAMS = {
    "APERTURE_M": 1.0,       # aperture diameter D (m)
    "PRIMARY_FNUM": 2.0,     # M1 f/#
    "SYSTEM_FNUM": 10.0,     # system f/#
    "BFD_M": 0.30,           # back focal distance: focus this far behind M1 (m)
    "FOV_ARCMIN": 4.0,       # evaluate WFE out to this field half-angle (arcmin)
    "BALANCE_FIELD": True,   # field-balance the conics (radius+conic) for a WIDER
                             # corrected field -- giving up a little on-axis WFE to
                             # gain performance across the field is usually the better
                             # deal for a real instrument than a perfect-on-axis
                             # aplanat.  This balanced design is the saved deliverable.
    "BALANCE_FOV": 4.0,      # balance over +-this; keep it SHORT of FOV_ARCMIN
    # -----------------------------------------------------------------
    "LAM": 633e-9,           # wavelength (m)
    "MODEL": 256,            # diffraction grid model size
    "DIFFRACTION_LIMIT": 0.07,   # ~lambda/14 (waves)
}
# =====================================================================


def main(out_dir, *, figures=True, **overrides):
    """Run the template; write its files into `out_dir`; return `ws`, the variables MATLAB's script leaves.
    `overrides` replace values of PARAMS by name (an unknown name is a TypeError)."""
    for k in overrides:
        if k not in PARAMS:
            raise TypeError("rc_onaxis.main() got an unexpected parameter %r" % k)
    P = dict(PARAMS)
    P.update(overrides)
    APERTURE_M = P["APERTURE_M"]
    PRIMARY_FNUM = P["PRIMARY_FNUM"]
    SYSTEM_FNUM = P["SYSTEM_FNUM"]
    BFD_M = P["BFD_M"]
    FOV_ARCMIN = P["FOV_ARCMIN"]
    BALANCE_FIELD = P["BALANCE_FIELD"]
    BALANCE_FOV = P["BALANCE_FOV"]
    LAM = P["LAM"]
    MODEL = P["MODEL"]
    DIFFRACTION_LIMIT = P["DIFFRACTION_LIMIT"]

    exdir = str(out_dir)
    os.makedirs(exdir, exist_ok=True)

    D = APERTURE_M
    print('====================================================================')
    print(sprintf(' On-axis Ritchey-Chretien | D=%.2f m | primary f/%.1f | system f/%.1f | BFD=%.0f mm', D, PRIMARY_FNUM, SYSTEM_FNUM, BFD_M * 1000))
    print('====================================================================')

    # -- Stage 1 -- build the on-axis RC ---------------------------------
    fov = linspace(0, FOV_ARCMIN, 7)                   # +y field samples (rot. symmetric)
    scanF = np.column_stack([np.zeros(fov.size), (fov / 60) * (math.pi / 180)])
    t = Telescope(family='RC', aperture_diameter_m=D,
                  primary_fnum=PRIMARY_FNUM, system_fnum=SYSTEM_FNUM, BFD_m=BFD_M,
                  wavelength_m=LAM, model_size=MODEL)
    t.set_field_points(scanF)
    nE = len(t.spec['elt'])
    t.build()
    wfe0 = wf_waves(t, LAM)
    print(sprintf('\n[1] on-axis RC built (%d elements): RMS WFE = %.4f waves (aplanat)', nE, wfe0))

    # -- Stage 2 -- first-order properties -------------------------------
    EFL = SYSTEM_FNUM * D                              # effective focal length (m)
    m = SYSTEM_FNUM / PRIMARY_FNUM                     # secondary magnification
    pscl = 206265 / (EFL * 1000)                       # plate scale (arcsec/mm)
    rep = t.check_clipping(noload=True, quiet=True)
    iM2 = [i + 1 for i, r in enumerate(rep) if r['name'] == 'M2'][:1]
    eps_o = float('nan')
    if iM2:
        eps_o = 2 * rep[iM2[0] - 1]['foot_r'] / D
    iM2 = iM2[0] if iM2 else np.zeros(0)
    print('[2] first-order properties:')
    print(sprintf('      EFL = %.3f m   (f/%.1f)        secondary mag m = %.2f', EFL, SYSTEM_FNUM, m))
    print(sprintf('      plate scale = %.2f arcsec/mm   back focal dist = %.0f mm (behind M1)', pscl, BFD_M * 1000))
    print(sprintf('      central obscuration ~ %.2f (secondary diam / aperture)', eps_o))

    # -- Stage 3 -- WFE vs field (as-built RC) ---------------------------
    scan = t.realize_apertures(fields=scanF, margin=0.05, quiet=True)
    w_rc = np.asarray(scan['wfe'], dtype=float).reshape(-1)        # waves, per field
    fld = np.asarray(scan['fields'], dtype=float)[:, 1].reshape(-1)   # arcmin
    dl_rc = mmax0(fld[w_rc <= DIFFRACTION_LIMIT])
    print('\n[3] WFE vs field (as-built RC, +y):')
    print('      field(arcmin):' + sprintf(' %5.1f', fld))
    print('      WFE  (waves) :' + sprintf(' %5.3f', w_rc))
    print(sprintf('      diffraction-limited (< %.2f lambda) out to %.1f arcmin', DIFFRACTION_LIMIT, dl_rc))

    # -- Stage 4 -- optionally field-balance the conics ------------------
    w_bal = np.zeros(0)
    dl_bal = dl_rc
    extra = {}
    if BALANCE_FIELD:
        bfov = linspace(0, BALANCE_FOV, 4)             # balance points, short of FOV
        t.optimize(fields_arcmin=bfov[1:], dofs=[0, 0, 0, 0, 0, 0, 1, 1], max_iters=80)
        sb = t.realize_apertures(fields=scanF, margin=0.05, quiet=True)
        w_bal = np.asarray(sb['wfe'], dtype=float).reshape(-1)
        dl_bal = mmax0(fld[w_bal <= DIFFRACTION_LIMIT])
        print(sprintf("[4] field-balanced (radius+conic over +-%g'):", BALANCE_FOV))
        print('      WFE  (waves) :' + sprintf(' %5.3f', w_bal))
        print(sprintf('      diffraction-limited out to %.1f arcmin (was %.1f)', dl_bal, dl_rc))
        extra = {'bfov': bfov, 'sb': sb}

    # -- Stage 5 -- save deliverable + figures ---------------------------
    t.add_pupil(len(t.spec['elt']))
    rxfile = os.path.join(exdir, 'rc_onaxis.in')
    matfile = os.path.join(exdir, 'rc_onaxis.json')
    t.save(rxfile)
    t.save_spec(matfile)
    print(sprintf('\n[5] saved: %s\n           + %s', rxfile, matfile))
    # MATLAB computes these two inside the figure's try; here they are made before it, so that `ws` is the same
    # with and without figures (SPEC_D5_T0 section 4 test 2 compares every variable MATLAB left)
    ir = ~np.isnan(w_rc)
    ib = ~np.isnan(w_bal) if w_bal.size > 0 else None
    if figures:
        try:
            import matplotlib
            matplotlib.use('Agg')
            import matplotlib.pyplot as plt
            f1 = plt.figure(figsize=(6.6, 4.3))
            ax = f1.add_subplot(1, 1, 1)
            ax.plot(fld[ir], w_rc[ir], '-o', linewidth=1.5, label='as-built RC')
            ax.grid(True)
            if w_bal.size > 0:
                ax.plot(fld[ib], w_bal[ib], '-s', linewidth=1.5, label='field-balanced')
            ax.axhline(DIFFRACTION_LIMIT, linestyle='--', color=(.6, 0, 0))
            ax.text(fld[-1], DIFFRACTION_LIMIT, r'$\lambda$/14', color=(.6, 0, 0), ha='right', va='bottom')
            ax.set_xlabel('field half-angle (arcmin)')
            ax.set_ylabel('RMS WFE (waves)')
            ax.legend(loc='upper left')
            ax.set_title(sprintf('On-axis RC -- WFE vs field (D=%.1f m, f/%.0f, obsc %.2f)', D, SYSTEM_FNUM, eps_o))
            f1.savefig(os.path.join(exdir, 'rc_onaxis_wfe.png'))
            plt.close(f1)
            print(sprintf('    WFE-vs-field figure: %s', os.path.join(exdir, 'rc_onaxis_wfe.png')))
        except Exception as ME:
            print(sprintf('    WFE plot skipped (%s)', str(ME)))
        try:
            f2 = t.view_layout('YZ', nrays=11)         # Cassegrain side view (M2 = obscuration)
            f2.savefig(os.path.join(exdir, 'rc_onaxis_layout.png'))
            print(sprintf('    layout (YZ side view): %s', os.path.join(exdir, 'rc_onaxis_layout.png')))
        except Exception as ME:
            print(sprintf('    layout skipped (%s)', str(ME)))

    # -- Summary ---------------------------------------------------------
    print('\n--------------------------------------------------------------------')
    print(sprintf(' D=%.2f m | f/%.0f | EFL %.2f m | mag %.1f | central obscuration %.2f', D, SYSTEM_FNUM, EFL, m, eps_o))
    print(' aplanatic: diffraction-limited on-axis; field-limited by astigmatism')
    print(sprintf(' diffraction-limited out to %.1f arcmin%s', dl_bal, ternary(BALANCE_FIELD, ' (field-balanced)', ' (as-built RC)')))
    print('====================================================================')

    ws = {'APERTURE_M': APERTURE_M, 'PRIMARY_FNUM': PRIMARY_FNUM, 'SYSTEM_FNUM': SYSTEM_FNUM, 'BFD_M': BFD_M,
          'FOV_ARCMIN': FOV_ARCMIN, 'BALANCE_FIELD': BALANCE_FIELD, 'BALANCE_FOV': BALANCE_FOV, 'LAM': LAM,
          'MODEL': MODEL, 'DIFFRACTION_LIMIT': DIFFRACTION_LIMIT, 'exdir': exdir, 'D': D, 'fov': fov,
          'scanF': scanF, 't': t, 'nE': nE, 'wfe0': wfe0, 'EFL': EFL, 'm': m, 'pscl': pscl, 'rep': rep,
          'iM2': iM2, 'eps_o': eps_o, 'scan': scan, 'w_rc': w_rc, 'fld': fld, 'dl_rc': dl_rc, 'w_bal': w_bal,
          'dl_bal': dl_bal, 'rxfile': rxfile, 'matfile': matfile}
    ws.update(extra)
    ws['ir'] = ir
    if ib is not None:
        ws['ib'] = ib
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
    ap = argparse.ArgumentParser(description='On-axis Ritchey-Chretien designer.')
    ap.add_argument('--out', required=True, help='folder for the deck, the spec and the figures (new or empty)')
    ap.add_argument('--no-figures', action='store_true', help='do not draw the figures')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('rc_onaxis: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    os.makedirs(a.out, exist_ok=True)
    main(a.out, figures=not a.no_figures)
