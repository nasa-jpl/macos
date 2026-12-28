"""example_telescope_design.py
===================================================================
 MACOS DESIGN LAYER -- TELESCOPE DESIGN WALKTHROUGH
===================================================================
 A template for designing a telescope from scratch with the MACOS
 design layer, and the worked example for the manual.

 The idea: you state design *intent* (which family, a handful of
 first-order numbers); the builder derives the full prescription in
 closed form (first-order layout + conic constants, Schroeder (m,beta)
 convention) and hands MACOS a ready-to-trace `.in`.  Everything
 downstream -- evaluate, vary, optimize -- is the same analysis surface
 an imported CodeV/Zemax prescription uses.

 Reference (the optics): optical_design/
     TELESCOPE_DESIGN_REFERENCE.md   (closed forms, families)
     fixtures/                       (regression ground truth)
 Plan: macos/PLAN_DESIGN_LAYER.md  2 (this flow), 5 (the math).

 To adapt this template: change the family + the four first-order
 numbers in Stage 1.  Everything else follows.  It leaves the design
 (a .in + a .json) in the folder you name with --out.

 Run:  $ python example_telescope_design.py --out DIR [--no-figures]
 (DIR is created and must be new or empty; the deck and the spec are
 written there, nothing beside this file.  MATLAB's `exdir = pwd` is DIR.)
===================================================================
"""
import os
import sys

# this repository's app/pymacos/src (PYMACOS_SRC names another build's), first on the path
_SRC = os.environ.get("PYMACOS_SRC") or os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                                     os.pardir, os.pardir, os.pardir, "src"))
if not sys.path or sys.path[0] != _SRC:
    sys.path.insert(0, _SRC)
_m = sys.modules.get("pymacos")
if _m is not None and getattr(_m, "__file__", None) is None:     # an empty namespace found by accident: not the package
    for _k in [k for k in sys.modules if k == "pymacos" or k.startswith("pymacos.")]:
        del sys.modules[_k]

from pymacos.design.mltext import sprintf  # noqa: E402
from pymacos.design.system import System  # noqa: E402
from pymacos.design.telescope import Telescope  # noqa: E402

PARAMS = {
    "MODEL": 256,
}


def main(out_dir, *, figures=True, **overrides):
    """Run the template; write its files into `out_dir` (MATLAB's `exdir = pwd`); return `ws`, the variables
    MATLAB's script leaves that Python makes.  `figures` is accepted and unused (the script draws none).
    `overrides` replace values of PARAMS by name (an unknown name is a TypeError)."""
    for k in overrides:
        if k not in PARAMS:
            raise TypeError("example_telescope_design.main() got an unexpected parameter %r" % k)
    P = dict(PARAMS)
    P.update(overrides)
    MODEL = P["MODEL"]

    exdir = str(out_dir)
    os.makedirs(exdir, exist_ok=True)

    # -- Stage 1 ---------------------------------------------------------
    #  DECLARE INTENT.  A 6 m f/20 Ritchey-Chretien on an f/2 primary,
    #  1 m back focal distance.  (Families: Cassegrain | RC | Gregorian |
    #  Dall-Kirkham.  Lengths take _m or _mm; f/#'s are dimensionless.)
    print('==================================================================')
    print(' Stage 1 — design intent: 6 m f/20 Ritchey-Chretien')
    print('==================================================================')
    t = Telescope(family='RC', aperture_diameter_mm=6000, primary_fnum=2.0,
                  system_fnum=20.0, BFD_mm=1000, model_size=MODEL)

    # -- Stage 2 ---------------------------------------------------------
    #  BUILD + INSPECT.  build() derives the table, emits the .in, and
    #  validates it by loading through SMACOS.  describe() shows every
    #  derived value with its provenance -- audit it before you trust it.
    print('\n Stage 2 — build + describe')
    print('------------------------------------------------------------------')
    rx = t.build()
    t.describe()
    print(sprintf('\n  emitted + SMACOS-validated prescription: %s', rx))

    # -- Stage 3 ---------------------------------------------------------
    #  TRUST BEFORE OPTIMIZING.  Hand the emitted Rx to the analysis core
    #  (the same surface from_rx gives an imported design) and confirm the
    #  nominal is well-corrected.  An RC nulls spherical AND coma, so the
    #  on-axis wavefront error is at the trace floor.
    print('\n Stage 3 — single-point evaluation (on-axis)')
    print('------------------------------------------------------------------')
    s = System.from_rx(rx, model_size=MODEL, init=False)
    s.vary(2, 'despace', bounds=[-5, 5], unit='mm')   # M2 despace = the DOF
    wfe_nom = s.evaluate(0)['merit']
    print(sprintf('  on-axis RMS WFE (nominal) = %.3e m   (RC: spherical + coma corrected)', wfe_nom))

    # -- Stage 4 ---------------------------------------------------------
    #  THE FAMILY IDEA.  The named families share the SAME first-order
    #  layout for given (D, f/#, primary f/#, BFD) and differ only in the
    #  conic constants.  Build a classical Cassegrain on the identical
    #  layout and compare what the builder derives.
    print('\n Stage 4 — same layout, different conics (RC vs classical Cassegrain)')
    print('------------------------------------------------------------------')
    tc = Telescope(family='Cassegrain', aperture_diameter_mm=6000, primary_fnum=2.0,
                   system_fnum=20.0, BFD_mm=1000, model_size=MODEL)
    dR = t.spec['derived']
    dC = tc.spec['derived']
    print(sprintf('  shared layout : R1 = %.4f m   R2 = %.4f m   M1-M2 sep = %.4f m', dR['R1'], dR['R2'], dR['sep']))
    print(sprintf('  RC          : K1 = % .6f   K2 = % .6f   (primary slightly hyperbolic)', dR['K1'], dR['K2']))
    print(sprintf('  Cassegrain  : K1 = % .6f   K2 = % .6f   (parabolic primary)', dC['K1'], dC['K2']))
    print('  => RC trades a slightly-hyperbolic primary to also null coma (aplanat),')
    print('     widening the usable field; the classical Cass is simpler but coma-limited.')

    # -- Stage 5 ---------------------------------------------------------
    #  ALIGN.  Put a 2 mm despace on the secondary and let the optimizer
    #  drive it back to minimum wavefront error -- the inner loop a real
    #  build/alignment campaign runs.
    print('\n Stage 5 — align a perturbed secondary (M2 despace)')
    print('------------------------------------------------------------------')
    wfe_off = s.evaluate(2.0)['merit']                 # +2 mm M2 despace
    res = s.optimize(x0=2.0, MaxIter=40)
    print(sprintf('  perturbed (+2.000 mm) : RMS WFE = %.3e m', wfe_off))
    print(sprintf('  recovered             : RMS WFE = %.3e m   at despace = % .4f mm', res['merit_opt'], res['x_opt']))
    print(sprintf('  (optimizer returned the secondary to within %.1f um of nominal)', abs(res['x_opt']) * 1e3))

    # -- Stage 6 ---------------------------------------------------------
    #  ADD AN ACCESSIBLE EXIT PUPIL.  Insert reference surfaces so the exit
    #  pupil is available to downstream instruments (coronagraph, spectro-
    #  graph, metrology).  add_pupil(ielt) puts a FLAT Return at the focal
    #  plane and a SPHERICAL Return at the paraxial exit pupil (located by
    #  FEX; radius = chief-ray distance focus->pupil), and KEEPS the focal
    #  plane (it shifts down by 2 -- "don't lose the FP").
    #  Note: the optimiser does NOT need this -- the focal-plane OPD over the
    #  ray grid is already the exit-pupil-referenced wavefront; the pupil
    #  surfaces are for the DELIVERABLE.
    print('\n Stage 6 — add an accessible exit pupil (deliverable)')
    print('------------------------------------------------------------------')
    t.add_pupil()                                    # default: terminal FocalPlane
    p = t.spec['pupil']
    print(sprintf('  exit pupil @ z = %.4f m,  reference radius = %.4f m', p['ep_vpt'][2], p['ep_radius']))
    print(sprintf('  elements now: image-return #%d, exit-pupil #%d, detector #%d', p['img_elt'], p['ep_elt'], p['fp_elt']))

    # -- Stage 7 ---------------------------------------------------------
    #  EXPORT.  save() writes a stand-alone .in (loadable in interactive
    #  macos, shareable, diffable); save_spec() persists the design struct
    #  so the builder state can be reloaded and re-optimized later.  Both
    #  land in the folder you named (MATLAB: the working directory).
    print('\n Stage 7 — export (saved to your working directory)')
    print('------------------------------------------------------------------')
    out_rx = os.path.join(exdir, 'rc_6m_f20.in')
    out_spec = os.path.join(exdir, 'rc_6m_f20.json')
    t.save(out_rx)
    t.save_spec(out_spec)
    print(sprintf('  prescription : %s', out_rx))
    print(sprintf('  design spec  : %s', out_spec))

    print('\n  done.  (the design + exit pupil are on disk; MATLAB stays open)')

    return {'exdir': exdir, 'MODEL': MODEL, 't': t, 'rx': rx, 's': s, 'wfe_nom': wfe_nom, 'tc': tc, 'dR': dR,
            'dC': dC, 'wfe_off': wfe_off, 'res': res, 'p': p, 'out_rx': out_rx, 'out_spec': out_spec}


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description='Telescope design walkthrough (design layer).')
    ap.add_argument('--out', required=True, help='folder for the deck and the spec (new or empty)')
    ap.add_argument('--no-figures', action='store_true', help='accepted and ignored: the script draws no figure')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('example_telescope_design: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    os.makedirs(a.out, exist_ok=True)
    main(a.out, figures=not a.no_figures)
