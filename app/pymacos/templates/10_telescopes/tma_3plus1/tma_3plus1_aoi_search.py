"""tma_3plus1_aoi_search.py
=====================================================================
 CONSTRAINT FINDER: step the PM-SM separation (primary f/#) until
 the coronagraph polarization preference is met.
=====================================================================
 THE CONSTRAINT (Dave, 2026-07-04): to keep polarization coupling
 manageable a coronagraph front end prefers the per-mirror AOI
 SPREAD across the rays of the beam < 15 deg.  The spread at M1 is
 the primary's own convergence, ~ D/R1 -- independent of decenter --
 so the ONLY real knob is a SLOWER primary, i.e. a LONGER PM-SM
 separation.  That acts directly against packaging (compactness),
 so this script reports BOTH metrics per step and stops at the
 first (most compact) geometry that meets the AOI preference.

 Per step: tma_layout(D, pf, 20) derives a consistent Korsch
 (Cassegrain feed + M3 relay, j18 form) -> conic-optimize -> carry
 the conics into the FULL 4-mirror chain (M4 relay) -> compact
 unobscured section -> verify ALL THREE constraints: per-mirror AOI
 spread, body-in-beam clearance (M4 lives inside the M2->M3
 corridor -- mm-level, so only the full chain can judge it), and
 the launch-shroud envelope.  The chosen geometry is saved to
 tma_3plus1_geometry.json (MATLAB: .mat) for tma_3plus1_optimize.

 Run:  $ python tma_3plus1_aoi_search.py --out DIR [--no-figures]
 (DIR is created and must be new or empty; the geometry file is
 written there, nothing beside this file.  Pass it to
 tma_3plus1_optimize.py with --geometry.)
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

from pymacos.design.fields import field_ring  # noqa: E402
from pymacos.design.geometry import write_geometry  # noqa: E402
from pymacos.design.mltext import colon, mmax, mmin, sprintf  # noqa: E402
from pymacos.design.reports import aoi_report, packaging_report  # noqa: E402
from pymacos.design.seeds import tma_layout  # noqa: E402
from pymacos.design.telescope import Telescope  # noqa: E402
from pymacos.design.telescope.mlinalg import norm3  # noqa: E402

# ====================  USER DESIGN CHOICES  ==========================
PARAMS = {
    "D": 6.605,                 # aperture (m)
    "SYS_FNUM": 20,             # system f/#
    "PF_STEPS": colon(1.2, 0.2, 3.2),   # primary f/# ladder (PM-SM ~ pf*D): MATLAB's 1.2:0.2:3.2, its values
    "AOI_LIMIT": 15,            # max per-mirror AOI spread (deg)
    "LAM": 1.0e-6,
    "SECT_MARGIN": 0.01,        # compact clearance margin (fraction of D)
    "DPAST": 1.2,               # M4 past the TMA focus (m); > f4
    "R4": 1.5,                  # M4 radius (concave, f4=0.75 m)
}
# =====================================================================

GEOMETRY_FILE = 'tma_3plus1_geometry.json'


def main(out_dir, *, figures=True, **overrides):
    """Run the template; write `tma_3plus1_geometry.json` into `out_dir` (when a step meets the limit); return
    `ws`, the variables MATLAB's script leaves (`chosen` and `hist` among them).  `overrides` replace values of
    PARAMS by name (an unknown name is a TypeError); `PF_STEPS` is the list of the values (a number or a list; for
    a range write `pymacos.design.mltext.colon(1.2, 0.2, 3.2)`).  `figures` is accepted and has no effect (the script
    draws nothing)."""
    for k in overrides:
        if k not in PARAMS:
            raise TypeError("tma_3plus1_aoi_search.main() got an unexpected parameter %r" % k)
    P = dict(PARAMS)
    P.update(overrides)
    D = P["D"]
    SYS_FNUM = P["SYS_FNUM"]
    PF_STEPS = np.atleast_1d(np.array(P["PF_STEPS"], dtype=float)).ravel()       # a number or a list
    AOI_LIMIT = P["AOI_LIMIT"]
    LAM = P["LAM"]
    SECT_MARGIN = P["SECT_MARGIN"]
    DPAST = P["DPAST"]
    R4 = P["R4"]

    exdir = str(out_dir)
    os.makedirs(exdir, exist_ok=True)

    print('====================================================================')
    print(sprintf(' AOI-spread constraint finder | D=%.2f m f/%g | limit %g deg', D, SYS_FNUM, AOI_LIMIT))
    print('====================================================================')
    print(sprintf(' %6s %9s %9s %9s | %6s %6s %6s %6s | %5s %8s | %s', 'prim f/#', 't1(m)', 'dy/D', 'shroud/D', 'sprM1', 'sprM2', 'sprM3', 'sprM4', 'clear', 'patchWFE', 'verdict'))

    chosen = None
    hist = []
    pf = np.zeros(0)                     # MATLAB: `for pf = PF_STEPS` leaves an empty pf when the list is empty
    for pf in PF_STEPS:
        pf = float(pf)
        try:
            R, tt, info = tma_layout(D, pf, SYS_FNUM)
            # 3-mirror conic optimize (the conic source)
            t3 = Telescope(family='TMA', aperture_diameter_m=D, model_size=256, wavelength_m=LAM, grid_npts=41)
            t3.add_mirror('M1', radius_m=R[0], spacing_after_m=tt[0])
            t3.add_mirror('M2', radius_m=R[1], spacing_after_m=tt[1], convex=True)
            t3.add_mirror('M3', radius_m=R[2], spacing_after='derive')
            t3.add_focal_plane('FP')
            t3.build()
            t3.optimize(fields_arcmin=[0.5, 1.0], dofs=[0, 0, 0, 0, 0, 0, 0, 1], max_iters=120)
            e3 = t3.spec['elt']
            K3 = np.array([e3[0]['Kc'], e3[1]['Kc'], e3[2]['Kc']], dtype=float)
            bfd = norm3(np.asarray(e3[-1]['Vpt']) - np.asarray(e3[2]['Vpt']))

            # the FULL 4-mirror chain (M4 relay carried in)
            t = Telescope(family='TMA', aperture_diameter_m=D, model_size=256, wavelength_m=LAM, grid_npts=41)
            t.add_mirror('M1', radius_m=R[0], spacing_after_m=tt[0], conic=K3[0])
            t.add_mirror('M2', radius_m=R[1], spacing_after_m=tt[1], convex=True, conic=K3[1])
            t.add_mirror('M3', radius_m=R[2], spacing_after_m=bfd + DPAST, conic=K3[2])
            t.add_mirror('M4', radius_m=R4, spacing_after='derive', conic=0)
            t.add_focal_plane('FP2')
            t.build()
            dy = t.set_offaxis('all', margin=SECT_MARGIN)
            t.optimize(fields_arcmin=np.zeros(0), dofs=[0, 0, 0, 0, 0, 0, 1, 1], elts=[1, 2, 3, 4], max_iters=80)
            t.set_offaxis('none')
            optP = field_ring(0.25, units='arcmin')
            rb = t.optimize(fields=optP, dofs=[1, 1, 0, 0, 1, 0, 1, 1], elts=[1, 2, 3, 4], max_iters=120)
            t.set_offaxis('none')
            wpatch = mmax(rb['wfe_after'])[0] / LAM

            t.realize_apertures(fields=np.vstack([np.zeros((1, 2)), optP]), margin=0.05, quiet=True)
            rep = t.check_clipping(noload=True, quiet=True)
            okclear = all(r['ok'] for r in rep)
            aoi = aoi_report(t, quiet=True)
            pk = packaging_report(t, quiet=True)
            spr = np.array([a['aoi_spread_deg'] for a in aoi], dtype=float)
            ok = bool(all(spr <= AOI_LIMIT) and okclear)
            hist.append({'pf': pf, 'R': R, 't': tt, 'dy': dy, 'spread': spr, 'shroud_over_D': pk['shroud_over_D'],
                         'clear': okclear, 'ok': ok})
            print(sprintf(' %6.1f %9.3f %9.2f %9.2f | %6.1f %6.1f %6.1f %6.1f | %5s %8.4f | %s', pf, tt[0], dy / D, pk['shroud_over_D'], spr[0], spr[1], spr[2], spr[int(mmin([4, len(spr)])[0]) - 1], ternary(okclear, 'yes', 'NO'), wpatch, ternary(ok, 'MEETS', 'over')))
            if ok and chosen is None:
                chosen = {'pf': pf, 'R': R, 't': tt, 'dy': dy, 'spread': spr,
                          'shroud_over_D': pk['shroud_over_D'], 'D': D, 'sys_fnum': SYS_FNUM, 'lambda': LAM,
                          'sect_margin': SECT_MARGIN, 'dpast': DPAST, 'r4': R4, 'info': info}
                break                    # first (most compact) compliant step
        except Exception as ME:
            print(sprintf(' %6.1f   FAILED: %s', pf, str(ME)))

    gfile = os.path.join(exdir, GEOMETRY_FILE)
    if chosen is None:
        print(sprintf('\nNO step met the %g-deg spread -- extend PF_STEPS.', AOI_LIMIT))
    else:
        write_geometry(gfile, chosen, hist)
        print(sprintf('\nCHOSEN: primary f/%.1f (t1 = %.2f m, %.1fx the j18 7.17 m) --\n'
              '  spreads [%.1f %.1f %.1f] deg, decenter %.2f D.\n'
              '  Geometry saved: %s\n'
              '  Next: run tma_3plus1_optimize.py', chosen['pf'], chosen['t'][0], chosen['t'][0] / 7.169, chosen['spread'][0], chosen['spread'][1], chosen['spread'][2], chosen['dy'] / D, gfile))

    # MATLAB's workspace: a name the loop made stays, also after a pass that failed part way, and a name a pass never
    # reached is not there (`locals()` holds exactly the names Python has bound)
    loc = locals()
    out = {'D': D, 'SYS_FNUM': SYS_FNUM, 'PF_STEPS': PF_STEPS, 'AOI_LIMIT': AOI_LIMIT, 'LAM': LAM,
           'SECT_MARGIN': SECT_MARGIN, 'DPAST': DPAST, 'R4': R4, 'exdir': exdir, 'chosen': chosen, 'hist': hist}
    out.update({n: loc[n] for n in ('pf', 'R', 'tt', 'info', 't3', 'K3', 'bfd', 't', 'dy', 'optP', 'rb', 'wpatch',
                                    'rep', 'okclear', 'aoi', 'pk', 'spr', 'ok') if n in loc})
    if chosen is not None:
        out['gfile'] = gfile
    return out


# ---- helpers --------------------------------------------------------
def ternary(c, a, b):
    """MATLAB's local function: a if c else b."""
    return a if c else b


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description='Constraint finder: step the primary f/# until the AOI spread meets '
                                             'the limit.')
    ap.add_argument('--out', required=True, help='folder for the geometry file (new or empty)')
    ap.add_argument('--no-figures', action='store_true', help='accepted and ignored: the script draws no figure')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('tma_3plus1_aoi_search: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    os.makedirs(a.out, exist_ok=True)
    main(a.out, figures=not a.no_figures)
