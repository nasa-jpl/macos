"""example_telescope_align.py
-------------------------------------------------------------------
Sprint 2A-ii worked example: the de-novo BUILDER feeding the same
analysis core the importer (Sprint 2A-i) uses.  Declare design intent
for a classical Cassegrain, build the prescription from closed-form
optics, then align an M2 despace error back to minimum WFE.

  Telescope(...)  ->  build()  ->  System.from_rx  ->  vary
                   ->  evaluate  ->  optimize

The builder owns the geometry (layout + conics, Schroeder (m,beta),
PLAN_DESIGN_LAYER 5); everything downstream is the shared
front-end-agnostic analysis surface (1.0).  No CodeV/Zemax step.

Run:  $ python example_telescope_align.py --out DIR [--no-figures]
(DIR is created and must be new or empty; the deck and the spec are written
there, nothing beside this file.  MATLAB's `exdir = pwd` is DIR.)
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
from pymacos.design.system import System  # noqa: E402
from pymacos.design.telescope import Telescope  # noqa: E402

_EPS = float(np.finfo(float).eps)       # MATLAB's eps

PARAMS = {}                              # the MATLAB script has no named constants


def main(out_dir, *, figures=True, **overrides):
    """Run the template; write its files into `out_dir` (MATLAB's `exdir = pwd`); return `ws`, the variables
    MATLAB's script leaves that Python makes.  `figures` is accepted and unused (the script draws none).
    `overrides` replace values of PARAMS by name (it has none: any name is a TypeError)."""
    for k in overrides:
        if k not in PARAMS:
            raise TypeError("example_telescope_align.main() got an unexpected parameter %r" % k)

    exdir = str(out_dir)                             # save artifacts here
    os.makedirs(exdir, exist_ok=True)

    # 1. Declare design intent (no engine calls) -- a 1 m f/8 classical Cass.
    t = Telescope(family='Cassegrain', aperture_diameter_m=1.0, system_fnum=8.0,
                  primary_fnum=2.0, BFD_m=0.25, model_size=256, grid_npts=41)
    print('=== built design ===')
    t.describe()

    # 2. Build: derive -> emit .in -> validate by loading through SMACOS.
    rx = t.build()
    print(sprintf('\n  emitted + loaded: %s', rx))

    # 3. Hand the emitted Rx to the analysis core (same surface as import).
    s = System.from_rx(rx, model_size=256, init=False)

    # 4. Align: M2 (element 2) despace is the free DOF.
    s.vary(2, 'despace', bounds=[-2, 2], unit='mm')
    m_nom = s.evaluate(0)['merit']        # aligned baseline (spherical-free)
    m_off = s.evaluate(0.5)['merit']      # +0.5 mm M2 despace
    print(sprintf('\n  WFE aligned baseline   : %.6e m', m_nom))
    print(sprintf('  WFE +0.5 mm M2 despace : %.6e m  (%.0fx worse)', m_off, m_off / mmax([m_nom, _EPS])[0]))

    # 5. Optimize the despace back to alignment.
    res = s.optimize(x0=0.5, MaxIter=40)
    print(sprintf('\n  optimize() from the 0.5 mm disturbance:'))
    print(sprintf('   merit0 (start)        : %.6e m', res['merit0']))
    print(sprintf('   merit_opt (end)       : %.6e m', res['merit_opt']))
    print(sprintf('   recovered despace     : % .4e mm   (target ~0)', res['x_opt']))
    print(sprintf('   exitflag              : %d', res['exitflag']))

    # 6. Add an accessible exit pupil + export the (nominal) design.
    #  The exit pupil is the deliverable handle for downstream instruments;
    #  add_pupil keeps the focal plane and inserts the image + pupil refs
    #  before it.  (The alignment above ran on the imported copy `s`; the
    #  builder `t` holds the clean nominal design we export.)
    print('\n=== export the design ===')
    t.add_pupil()
    p = t.spec['pupil']
    print(sprintf('  exit pupil @ z = %.4f m,  reference radius = %.4f m', p['ep_vpt'][2], p['ep_radius']))
    out_rx = os.path.join(exdir, 'cass_1m_f8.in')
    out_spec = os.path.join(exdir, 'cass_1m_f8.json')
    t.save(out_rx)
    t.save_spec(out_spec)
    print(sprintf('  saved: %s\n         %s', out_rx, out_spec))

    print('\n  done.  (design + exit pupil on disk; MATLAB stays open)')

    return {'exdir': exdir, 't': t, 'rx': rx, 's': s, 'm_nom': m_nom, 'm_off': m_off, 'res': res, 'p': p,
            'out_rx': out_rx, 'out_spec': out_spec}


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description='Build a Cassegrain and align an M2 despace (design layer).')
    ap.add_argument('--out', required=True, help='folder for the deck and the spec (new or empty)')
    ap.add_argument('--no-figures', action='store_true', help='accepted and ignored: the script draws no figure')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('example_telescope_align: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    os.makedirs(a.out, exist_ok=True)
    main(a.out, figures=not a.no_figures)
