"""example_tma_widefield.py
===================================================================
 MACOS DESIGN LAYER -- "DOES EACH MIRROR EARN ITS KEEP?"
 Wide-field 2-mirror (Ritchey-Chretien) vs 3-mirror (Korsch TMA)
===================================================================
 Multi-mirror telescopes exist to widen the corrected field of view.
 This example makes that quantitative: it builds a 2-mirror RC and a
 3-mirror TMA at the same aperture and f/#, optimises BOTH over the
 same wide field, and compares the residual wavefront error vs field.

 The physics: an RC nulls 3rd-order spherical AND coma with its two
 conics, so it is excellent on-axis -- but it has NO degree of freedom
 left for field astigmatism, which grows ~field^2.  A TMA's third conic
 supplies exactly that DOF (a Korsch anastigmat nulls spherical + coma
 + astigmatism).  So as the field opens up the 2-mirror hits a "wall"
 and the 3-mirror sails past it.

 What the builder does for you:
   * RC  : closed-form layout + conics from (D, f/#, primary f/#, BFD).
   * TMA : add_mirror() the three radii + spacings; the builder solves
           the paraxial focus and SEIDEL-SEEDS the three conics (null
           S_I/II/III), then optimize() refines them multi-field.
   * optimize(fields_arcmin=...) varies ONLY the conics (radii and
     spacings stay fixed -- one shared physical system) to minimise the
     FoV-weighted RMS WFE via MACOS's native CALIB optimizer.

 NOTE the design is at D = 1 m for clarity; aberrations in waves depend
 on f/# and field angle, not absolute size, so the table below is
 scale-invariant -- multiply every length by your real aperture.

 Run:  $ python example_tma_widefield.py --out DIR [--no-figures]
 (DIR is created and must be new or empty; the decks, the specs and the
 figure are written there, nothing beside this file.)
===================================================================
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
from pymacos.design.telescope import Telescope  # noqa: E402

PARAMS = {
    "MODEL": 256,
    "LAM": 633e-9,                            # HeNe, for waves
    "FIELDS_ARCMIN": [2, 5, 10, 15, 20],      # off-axis half-angles
    "DIFFRACTION_LIMIT": 0.1,                 # "well-corrected" (waves)
}


def main(out_dir, *, figures=True, **overrides):
    """Run the template; write its files into `out_dir`; return `ws`, the variables MATLAB's script leaves.
    `overrides` replace values of PARAMS by name (an unknown name is a TypeError)."""
    for k in overrides:
        if k not in PARAMS:
            raise TypeError("example_tma_widefield.main() got an unexpected parameter %r" % k)
    P = dict(PARAMS)
    P.update(overrides)
    MODEL = P["MODEL"]
    LAM = P["LAM"]
    FIELDS_ARCMIN = np.atleast_1d(np.array(P["FIELDS_ARCMIN"], dtype=float)).ravel()   # a number, a list or MATLAB's []
    DIFFRACTION_LIMIT = P["DIFFRACTION_LIMIT"]

    exdir = str(out_dir)                       # MATLAB: pwd; save artifacts here
    os.makedirs(exdir, exist_ok=True)

    # -- Stage 1 -- build the 2-mirror Ritchey-Chretien (f/8) ----------
    print('==================================================================')
    print(' Stage 1 -- 2-mirror Ritchey-Chretien, D=1 m, f/8')
    print('==================================================================')
    rc = Telescope(family='RC', aperture_diameter_m=1.0, primary_fnum=2.0,
                   system_fnum=8.0, BFD_m=0.25, model_size=MODEL)
    rc.build()
    rc.describe()

    # -- Stage 2 -- build the 3-mirror Korsch TMA (f/8) ---------------
    print('\n Stage 2 -- 3-mirror Korsch TMA, D=1 m, f/8 (Seidel-seeded)')
    print('------------------------------------------------------------------')
    tma = Telescope(family='TMA', aperture_diameter_m=1.0, model_size=MODEL)
    tma.add_mirror('M1', radius_m=8.0, spacing_after_m=3.0)
    tma.add_mirror('M2', radius_m=2.0, spacing_after_m=4.5)
    tma.add_mirror('M3', radius_m=4.0, spacing_after='derive')      # focus
    tma.build()
    tma.describe()

    # -- Stage 3 -- optimise BOTH over the same wide field ------------
    print(sprintf('\n Stage 3 -- multi-field conic optimization (0 - %g arcmin)', mmax_(FIELDS_ARCMIN)))
    print('------------------------------------------------------------------')
    res_rc = rc.optimize(fields_arcmin=FIELDS_ARCMIN, max_iters=80)
    res_tma = tma.optimize(fields_arcmin=FIELDS_ARCMIN, max_iters=80)

    # -- Stage 4 -- compare residual WFE vs field --------------------
    print('\n Stage 4 -- residual RMS wavefront error vs field')
    print('------------------------------------------------------------------')
    fld = np.asarray(res_tma['fields_arcmin'], dtype=float).reshape(-1)
    wf_rc = np.asarray(res_rc['wfe_after'], dtype=float).reshape(-1) / LAM        # waves
    wf_tm = np.asarray(res_tma['wfe_after'], dtype=float).reshape(-1) / LAM
    print('  field(arcmin)   RC 2-mirror(lambda)   TMA 3-mirror(lambda)   gain')
    i = np.zeros(0)                              # MATLAB: `for i = 1:numel(fld)` leaves an empty i when fld is empty
    for i in range(1, fld.size + 1):
        print(sprintf('     %5.1f          %10.4f            %10.4f         %5.1fx', fld[i - 1], wf_rc[i - 1], wf_tm[i - 1], wf_rc[i - 1] / wf_tm[i - 1]))
    rc_field = mmax(fld[wf_rc <= DIFFRACTION_LIMIT])[0]       # max of an empty selection is MATLAB's [] ...
    if rc_field is None:
        rc_field = 0.0                                             # ... and then 0
    tma_field = mmax(fld[wf_tm <= DIFFRACTION_LIMIT])[0]
    if tma_field is None:
        tma_field = 0.0
    print(sprintf("\n  well-corrected field (< %.2f lambda RMS):  RC <= %g' ,  TMA <= %g'", DIFFRACTION_LIMIT, rc_field, tma_field))
    print("  => the 3rd mirror's conic nulls field astigmatism the RC cannot:")
    print('     the 2-mirror walls at ~0.5-1.6 lambda; the TMA holds the field.')

    # -- Stage 5 -- plot WFE vs field --------------------------------
    png = os.path.join(exdir, 'tma_widefield_wfe.png')
    print()                                      # the blank line MATLAB's fprintf('\n  WFE-vs-field...') begins with
    if figures:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig = plt.figure(figsize=(7.2, 4.8))
        ax = fig.add_subplot(1, 1, 1)
        ax.semilogy(fld, wf_rc, 'o-', linewidth=1.6, label='RC (2-mirror)')
        ax.semilogy(fld, wf_tm, 's-', linewidth=1.6, label='Korsch TMA (3-mirror)')
        ax.axhline(DIFFRACTION_LIMIT, color='k', linestyle='--')
        ax.text(fld[0] if fld.size else 0.0, DIFFRACTION_LIMIT, r'0.1$\lambda$ diffraction limit', va='bottom')
        ax.grid(True)
        ax.set_xlabel('field half-angle (arcmin)')
        ax.set_ylabel('RMS WFE (waves @ 633 nm)')
        ax.set_title('Wide-field correction: each mirror earns its keep')
        ax.legend(loc='upper left')
        fig.savefig(png, dpi=150)
        plt.close(fig)
        print(sprintf('  WFE-vs-field plot saved: %s', png))

    # -- Stage 6 -- add the exit pupil + export the TMA design --------
    print('\n Stage 6 -- add exit pupil + export the optimised TMA')
    print('------------------------------------------------------------------')
    tma.add_pupil()                                    # deliverable exit pupil
    p = tma.spec['pupil']
    print(sprintf('  TMA exit pupil @ z = %.4f m,  reference radius = %.4f m', p['ep_vpt'][2], p['ep_radius']))
    tma.save(os.path.join(exdir, 'tma_widefield.in'))
    tma.save_spec(os.path.join(exdir, 'tma_widefield.json'))
    rc.save(os.path.join(exdir, 'rc_widefield.in'))         # the comparison RC
    rc.save_spec(os.path.join(exdir, 'rc_widefield.json'))
    # MATLAB's line names the files MATLAB wrote (`.{in,mat}`); this one names the files Python wrote (`.json`: the
    # test declares the line a known difference)
    print('  saved: tma_widefield.{in,json}, rc_widefield.{in,json}')

    print('\n  done.  (designs + plot on disk; MATLAB stays open)')

    return {'MODEL': MODEL, 'LAM': LAM, 'FIELDS_ARCMIN': FIELDS_ARCMIN, 'DIFFRACTION_LIMIT': DIFFRACTION_LIMIT,
            'exdir': exdir, 'rc': rc, 'tma': tma, 'res_rc': res_rc, 'res_tma': res_tma, 'fld': fld,
            'wf_rc': wf_rc, 'wf_tm': wf_tm, 'i': i, 'rc_field': rc_field, 'tma_field': tma_field, 'png': png,
            'p': p}


# ---- helpers --------------------------------------------------------
def mmax_(x):
    """MATLAB's `max(x)` of a vector as an argument of `sprintf`: the largest element, NaN skipped; for an empty
    `x` MATLAB's `[]`, which `sprintf` prints as an empty field."""
    v = mmax(x)[0]
    return np.zeros(0) if v is None else v


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description='Wide-field RC vs Korsch TMA.')
    ap.add_argument('--out', required=True, help='folder for the decks, the specs and the figure (new or empty)')
    ap.add_argument('--no-figures', action='store_true', help='do not draw the figure')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('example_tma_widefield: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    os.makedirs(a.out, exist_ok=True)
    main(a.out, figures=not a.no_figures)
