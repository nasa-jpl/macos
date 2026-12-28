"""tma_unobscured_search.py  (templates/10_telescopes/tma_unobscured/)
=====================================================================
 CONSTRAINT FINDER: the visible-band UNOBSCURED TMA front end --
 how slow does M1 need to be?
=====================================================================
 THE BRIEF (Dave, 2026-07-06): an unobscured TMA for a VISIBLE
 (500 nm) telescope -- the front end for a coronagraph, plus imager
 and spectrometer.  Two rules drive the geometry:
  1. SLOWER M1 than the centered j18 (f/1.2): a slower primary makes
     the eccentric-pupil section's per-mirror AOI SPREAD gentler --
     the coronagraph polarization preference is < 15 deg across the
     beam on every mirror -- and shrinks the clearing decenter.  The
     price is tube length (t1 grows with f1).
  2. KEEP M2 CLOSE TO THE SOURCE->M1 BEAM (packaging): the whole
     train must fit a cylindrical launch shroud.  set_offaxis('all')
     already finds the MINIMAL clearing decenter (M2 as close to the
     incoming beam as the margin allows); slower M1 shrinks it.

 The finder walks the primary-f/# ladder, builds each candidate from
 the closed-form Korsch layout (pymacos.design.seeds.tma_layout), solves the
 conics, extracts the minimal unobscured section, and judges each on
 the full 3-D clearance + per-mirror AOI spread + shroud -- the
 slower-M1 trade table.  The design point is F1_PICK = f/2.5 (Dave
 2026-07-06), verified MEETS and saved to tma_unobscured_geometry.json
 (MATLAB: .mat) for tma_unobscured.

 Run:  $ python tma_unobscured_search.py --out DIR
 (DIR is created and must be new or empty; the geometry file is written
 there, nothing beside this file.)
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

from pymacos.design.geometry import write_geometry  # noqa: E402
from pymacos.design.mltext import mmax, sprintf  # noqa: E402
from pymacos.design.reports import aoi_report, packaging_report  # noqa: E402
from pymacos.design.seeds import tma_layout  # noqa: E402
from pymacos.design.telescope import Telescope  # noqa: E402

# ====================  USER DESIGN CHOICES  ==========================
PARAMS = {
    "D": 6.605,             # aperture (m)
    "LAM": 0.5e-6,          # center wavelength: 500 nm (visible)
    "SYS_FNUM": 20,         # system f/# (EFL = 132 m; lambda*F = 10 um -> Nyquist at ~5 um detector pixels)
    "F1_STEPS": [1.5, 2.0, 2.5, 3.0],   # the slower-M1 ladder (primary f/#)
    "F1_PICK": 2.5,         # the design point (Dave 2026-07-06: "go with f/2.5" -- comfortably under the AOI
                            # rule with margin for the coronagraph, at acceptable tube)
    "FEED_FNUM": 10,        # Cassegrain FEED f/# (= f1 * m2), held constant across the ladder (j18: 1.2 x 8 =
                            # 9.6).  Holding m2 instead drives the feed toward the system f/# as M1 slows --
                            # the M3 relay degenerates to 1:1 and the clearing decenter blows up (seen at
                            # m2=8: f/2.5 needs > 2.5*D).
    "FIELD_RAD": 0.5,       # science-field RADIUS (arcmin) for the conic solve + the demo's FOV ladder
    "AOI_MAX": 15,          # per-mirror AOI SPREAD preference (deg, coronagraph polarization rule)
    "MARGIN": 0.05,         # section clearance margin (x D)
}
# =====================================================================


def main(out_dir, *, figures=True, **overrides):
    """Run the finder; write `tma_unobscured_geometry.json` (the content of MATLAB's .mat: the struct `chosen`)
    into `out_dir`; return `ws`, the variables MATLAB's script leaves.  `figures` is accepted for the common entry
    point and unused (the script draws nothing).  `overrides` replace values of PARAMS by name (an unknown name is
    a TypeError)."""
    for k in overrides:
        if k not in PARAMS:
            raise TypeError("tma_unobscured_search.main() got an unexpected parameter %r" % k)
    P = dict(PARAMS)
    P.update(overrides)
    D = P["D"]
    LAM = P["LAM"]
    SYS_FNUM = P["SYS_FNUM"]
    F1_STEPS = np.atleast_1d(np.array(P["F1_STEPS"], dtype=float)).ravel()   # a number or a list
    F1_PICK = P["F1_PICK"]
    FEED_FNUM = P["FEED_FNUM"]
    FIELD_RAD = P["FIELD_RAD"]
    AOI_MAX = P["AOI_MAX"]
    MARGIN = P["MARGIN"]

    exdir = str(out_dir)
    os.makedirs(exdir, exist_ok=True)

    print('====================================================================')
    print(sprintf(' Unobscured visible TMA finder | D=%.2f m | %g nm | system f/%g', D, LAM * 1e9, SYS_FNUM))
    print('====================================================================')
    print('\n slower M1 -> gentler section AOI + smaller clearing decenter\n'
          ' (M2 stays close to the source->M1 beam), but a longer tube.\n')
    print(sprintf(' %4s | %6s %7s %7s | %9s %8s %8s | %s', 'f/1', 't1 (m)', 'dy (m)', 'dy/D', 'AOIspread', 'shroud*D', 'len (m)', 'verdict'))

    best = None
    K = None
    for f1 in F1_STEPS:
        m2 = FEED_FNUM / f1                  # constant-feed secondary mag
        R, tt, info = tma_layout(D, f1, SYS_FNUM, secondary_mag=m2)
        t = Telescope(family='TMA', aperture_diameter_m=D, model_size=256, wavelength_m=LAM, grid_npts=41)
        t.add_mirror('M1', radius_m=R[0], spacing_after_m=tt[0])
        t.add_mirror('M2', radius_m=R[1], spacing_after_m=tt[1], convex=True)
        t.add_mirror('M3', radius_m=R[2], spacing_after='derive')
        t.add_focal_plane('FP')
        t.build()
        t.optimize(fields_arcmin=[FIELD_RAD / 2, FIELD_RAD], dofs=[0, 0, 0, 0, 0, 0, 0, 1], max_iters=80)
        # AOI-safe sections are shroud-expensive: the clearing decenter can
        # exceed the solver's default 1.5*D bisection bound -- raise it and
        # let the trade show honestly in the shroud column.
        dy = t.set_offaxis('all', margin=MARGIN, max_dist=2.5 * D)

        aoi = aoi_report(t, quiet=True)
        elts = t.spec['elt']
        pow_ = np.array([abs(e['Kr']) < 1e21 for e in elts])
        sel = [a['aoi_spread_deg'] for a in aoi if a['elt'] <= pow_.size and pow_[a['elt'] - 1]]
        spr = mmax(sel)[0]
        pk = packaging_report(t, quiet=True)
        cc = t.check_clipping(noload=True, quiet=True)
        ok = all(c['obstructs'] == 0 for c in cc)
        meets = ok and spr < AOI_MAX
        print(sprintf(' %4.1f | %6.2f %7.3f %7.3f | %8.1f%s %8.2f %8.2f | %s', f1, tt[0], dy, dy / D, spr, ternary(spr < AOI_MAX, ' ', '*'), pk['shroud_over_D'], pk['length_m'], ternary(meets, 'MEETS', ternary(ok, 'clear, AOI high', 'OBSCURED'))))
        if abs(f1 - F1_PICK) < 1e-9:         # the design point (Dave)
            if not meets:
                raise RuntimeError(sprintf('the f/%.1f design point does not meet (clear=%d, AOI spread %.1f deg).', f1, int(ok), spr))
            K = np.array([elts[0]['Kc'], elts[1]['Kc'], elts[2]['Kc']])
            best = {'D': D, 'lambda': LAM, 'sys_fnum': SYS_FNUM,
                    'f1': f1, 'sec_mag': m2, 'feed_fnum': FEED_FNUM,
                    'R': R, 'TBET': tt, 'K': K,
                    'decenter': dy, 'margin': MARGIN, 'field_rad': FIELD_RAD,
                    'aoi_spread': spr, 'shroud_over_D': pk['shroud_over_D'],
                    'info': info}

    if best is None:
        raise RuntimeError(sprintf('F1_PICK=%.1f is not in F1_STEPS.', F1_PICK))
    gfile = os.path.join(exdir, 'tma_unobscured_geometry.json')
    chosen = best
    write_geometry(gfile, chosen)
    print(sprintf("\n chosen: f/%.1f primary (design point, AOI spread %.1f deg < %g), decenter %.3f m\n"
          " (%.2f x D); shroud %.2f x D -- the AOI-safe section's honest packaging price.\n"
          " saved -> %s", best['f1'], best['aoi_spread'], AOI_MAX, best['decenter'], best['decenter'] / D, best['shroud_over_D'], gfile))

    return {'D': D, 'LAM': LAM, 'SYS_FNUM': SYS_FNUM, 'F1_STEPS': F1_STEPS, 'F1_PICK': F1_PICK,
            'FEED_FNUM': FEED_FNUM, 'FIELD_RAD': FIELD_RAD, 'AOI_MAX': AOI_MAX, 'MARGIN': MARGIN,
            'exdir': exdir, 'best': best, 'f1': f1, 'm2': m2, 'R': R, 'tt': tt, 'info': info, 't': t,
            'dy': dy, 'aoi': aoi, 'pow': pow_, 'spr': spr, 'pk': pk, 'cc': cc, 'ok': ok, 'meets': meets,
            'K': K, 'gfile': gfile, 'chosen': chosen}


# ---- helpers --------------------------------------------------------
def ternary(c, a, b):
    """MATLAB's local function: a if c else b."""
    return a if c else b


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description='Unobscured visible TMA front-end finder (the slower-M1 ladder).')
    ap.add_argument('--out', required=True, help='folder for the geometry file (new or empty)')
    ap.add_argument('--no-figures', action='store_true', help='accepted for the common entry point; unused')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('tma_unobscured_search: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    os.makedirs(a.out, exist_ok=True)
    main(a.out, figures=not a.no_figures)
