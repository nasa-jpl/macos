"""tma_centered.py  (templates/10_telescopes/ -- an adaptable design study)
=====================================================================
 CENTERED (OBSCURED) THREE-MIRROR ANASTIGMAT -- the j18 / early-JWST
 design family -- and WHY it out-fields the unobscured section.
=====================================================================
 The two BASIC conic-TMA design families share one parent geometry:

  CENTERED (this example): rotational symmetry intact.  Three conics
    null spherical + coma + astigmatism ABOUT THE AXIS, so the
    residual field astigmatism is high-order and the corrected field
    is wide.  The price is the central obscuration (M2 in the beam)
    -- fine for IR imaging (JWST), costly for coronagraphy.

  UNOBSCURED SECTION (see ../tma_offaxis): an eccentric-pupil
    off-axis section of the same parent clears the beam, but BREAKS
    the rotational symmetry -- inducing field-dependent (binodal)
    astigmatism that a fixed mirror Zernike cannot null (its
    magnitude/orientation vary over the field).  The field wall
    arrives sooner; wfe_field_diag shows the astig signature.

 This example builds the CENTERED family on the j18mono geometry
 (6.6 m f/20 convex-secondary Korsch), balances it over a CIRCULAR
 field (pymacos.design.fields.field_ring -- a square grid's corners over-ask
 by sqrt(2)), diagnoses the per-field aberration ladder, then runs
 the SECTION arm of the same recipe and prints the A/B -- the
 quantitative answer to "why does j18 do better?".

 Run:  $ python tma_centered.py --out DIR [--no-figures]
 (DIR is created and must be new or empty; the deck and the spec are
 written there, nothing beside this file.)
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
from pymacos.design.recipes import tma_conic_recipe  # noqa: E402
from pymacos.design.reports import wfe_field_diag  # noqa: E402

# ====================  USER DESIGN CHOICES  ==========================
PARAMS = {
    "D": 6.605,                              # aperture (m) -- j18mono
    "R": [15.879722, 1.778913, 3.016227],    # |radii| M1/M2(convex)/M3
    "TBET": [7.169041556, 7.965313479],      # spacings (m)
    "LAM": 1.0e-6,                           # score at 1 um (j18's own band is 2.3 um: /2.3)
    "FIELD_RAD": 2.5,                        # circular-field RADIUS (arcmin) (= 5' diameter)
    "DIFFRACTION_LIMIT": 0.071,              # Marechal, waves RMS
}
# =====================================================================


def main(out_dir, *, figures=True, **overrides):
    """Run the template; write its files into `out_dir`; return `ws`, the variables MATLAB's script leaves.
    `overrides` replace values of PARAMS by name (an unknown name is a TypeError)."""
    for k in overrides:
        if k not in PARAMS:
            raise TypeError("tma_centered.main() got an unexpected parameter %r" % k)
    P = dict(PARAMS)
    P.update(overrides)
    D = P["D"]
    R = np.array(P["R"], dtype=float)
    TBET = np.array(P["TBET"], dtype=float)
    LAM = P["LAM"]
    FIELD_RAD = P["FIELD_RAD"]
    DIFFRACTION_LIMIT = P["DIFFRACTION_LIMIT"]

    exdir = str(out_dir)
    os.makedirs(exdir, exist_ok=True)

    optF = field_ring(FIELD_RAD, units='arcmin')

    print('====================================================================')
    print(sprintf(" Centered (obscured) TMA -- j18 family | D=%.2f m | %g'-dia circular field", D, 2 * FIELD_RAD))
    print('====================================================================')

    # -- [1] the CENTERED family through the shared recipe ---------------
    tc, rc = tma_conic_recipe(D=D, R=R, spacings=TBET, lambda_=LAM, section=False, fields=optF)
    print(sprintf('\n[1] CENTERED: axial %.4f | worst ring field %.4f waves -> %s', rc['wfe_axial'], rc['wfe_worst'], ternary(rc['wfe_worst'] < DIFFRACTION_LIMIT, 'DIFFRACTION-LIMITED', 'residual')))

    # -- [2] per-field aberration ladder (what limits the field?) --------
    dc = wfe_field_diag(tc, optF)
    print("[2] ladder: the centered family's residual survives the astig fit\n"
          "    only at high order -- symmetric anastigmat behaviour.")

    # -- [3] the obscuration price ---------------------------------------
    scan = tc.realize_apertures(fields=np.vstack([np.zeros((1, 2)), optF]), margin=0.05, quiet=True)
    rep = tc.check_clipping(noload=True, quiet=True)
    nblk = sum(1 for r in rep if not r['ok'])
    print(sprintf('[3] clearance: %d/%d optics clear -- the CENTERED price is the', sum(1 for r in rep if r['ok']), len(rep)))
    print('    central obscuration (M2 shadows the pupil).')

    # -- [4] the A/B: the SECTION arm of the same recipe -----------------
    ts, rs = tma_conic_recipe(D=D, R=R, spacings=TBET, lambda_=LAM, section=True, fields=optF)
    ds = wfe_field_diag(ts, optF, quiet=True)
    print(sprintf('\n[4] SECTION (unobscured, decenter %.2f D): worst ring field %.4f waves', rs['decenter'] / D, rs['wfe_worst']))

    print(sprintf("\n================== A/B: %g'-dia circular field @ %g um ==================", 2 * FIELD_RAD, LAM * 1e6))
    print('                       worst    -tilt   -focus  -astig    (waves)')
    print(sprintf(' CENTERED (obscured)  %7.4f  %7.4f %7.4f %7.4f', rc['wfe_worst'], mmax(dc['rms_tilt'])[0], mmax(dc['rms_focus'])[0], mmax(dc['rms_astig'])[0]))
    print(sprintf(' SECTION (unobscured) %7.4f  %7.4f %7.4f %7.4f', rs['wfe_worst'], mmax(ds['rms_tilt'])[0], mmax(ds['rms_focus'])[0], mmax(ds['rms_astig'])[0]))
    print(" Read: the section's wavefront collapses once ASTIG is removed --\n"
          " the unobscured cut buys its clear pupil with induced field\n"
          " astigmatism.  j18's remaining edge is its 2.3 um yardstick\n"
          " (divide the waves by 2.3).")
    print('==========================================================================')

    # -- [5] deliverable: the centered design ----------------------------
    tc.add_pupil(len(tc.spec['elt']))
    rxfile = os.path.join(exdir, 'tma_centered.in')
    matfile = os.path.join(exdir, 'tma_centered.json')
    tc.save(rxfile)
    tc.save_spec(matfile)
    print(sprintf('[5] saved: %s\n           + %s', rxfile, matfile))

    if figures:
        try:
            f1 = tc.view_field_map(scan, kind='contour')
            f1.savefig(os.path.join(exdir, 'tma_centered_wfe.png'))
            f2 = tc.view_orthoviews(['YZ', 'XZ'], nrays=9)
            f2.savefig(os.path.join(exdir, 'tma_centered_layout.png'))
            print('    figures: tma_centered_wfe.png + tma_centered_layout.png')
        except Exception as ME:
            print(sprintf('    figures skipped (%s)', str(ME)))

    return {'D': D, 'R': R, 'TBET': TBET, 'LAM': LAM, 'FIELD_RAD': FIELD_RAD,
            'DIFFRACTION_LIMIT': DIFFRACTION_LIMIT, 'exdir': exdir, 'optF': optF, 'tc': tc, 'rc': rc,
            'dc': dc, 'scan': scan, 'rep': rep, 'nblk': nblk, 'ts': ts, 'rs': rs, 'ds': ds, 'rxfile': rxfile,
            'matfile': matfile}


# ---- helpers --------------------------------------------------------
def ternary(c, a, b):
    """MATLAB's local function: a if c else b."""
    return a if c else b


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description='Centered (obscured) three-mirror anastigmat, j18 family.')
    ap.add_argument('--out', required=True, help='folder for the deck and the spec (new or empty)')
    ap.add_argument('--no-figures', action='store_true', help='do not draw the figures')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('tma_centered: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    os.makedirs(a.out, exist_ok=True)
    main(a.out, figures=not a.no_figures)
