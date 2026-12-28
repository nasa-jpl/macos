"""tma_centered_fold_search.py  (templates/10_telescopes/tma_centered/)
=====================================================================
 CONSTRAINT FINDER: extract the centered TMA's focal plane from the
 beam -- field bias + M3 pushback + a flat fold behind the primary.
=====================================================================
 THE PROBLEM (see tma_centered.py [3]): the coaxial Korsch's focal
 plane lands ON AXIS in the middle of everything -- at j18's own
 geometry the FP sits at z=-4.07 m, inside the incoming beam, inside
 the M1->M2 cone, and dead on the M2->M3 science beam (which it
 swallows whole).  Unbuildable as derived.

 THREE KNOBS (Dave, 2026-07-05):
  1. FIELD BIAS -- use the field a little off-axis: the image walks
     EFL*theta off the axis, so the FP body can move out of the
     science beam ("would a slight shift off-axis move it out of the
     beam?" -- stage [2] answers with the minimum bias).
  2. A FLAT FOLD (add_fold) in the M2->M3 FEED at a station BEHIND
     the primary, turning the beam 90 deg into +x with its normal in
     the X-Z plane: M3, the image, and the FP all land on a FLAT X-Y
     BENCH behind the PM (Dave's packaging).  The catch: the M3 ->
     image RETURN re-crosses the fold station and only separates from
     the feed (by the bias) away from the mirror --
     fold_station_report finds where a fold of a given mount margin
     fits.
  3. M3 FURTHER BEHIND M1 -- j18's own spacings put the exit pupil
     ~1 m IN FRONT of the primary, where no fold can live.  Pushing
     M3 back drags the exit pupil behind the PM and opens the gap.

 The finder scans (M3 pushback) x (field bias), verifies each folded
 candidate with the FULL 3-D clearance judge (check_clipping, with
 set_hole declaring the perforated primary and an honestly-sized FP
 body), and keeps the first (most compact) geometry that is clear.
 Saved to tma_centered_fold_geometry.json (MATLAB: .mat) for
 tma_centered_foldfp.

 Run:  $ python tma_centered_fold_search.py --out DIR
 (DIR is created and must be new or empty; the geometry file is written
 there, nothing beside this file.)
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

from pymacos.design.geometry import write_geometry  # noqa: E402
from pymacos.design.mlab import linspace  # noqa: E402
from pymacos.design.mltext import mmax, sprintf  # noqa: E402
from pymacos.design.reports import fold_station_report, packaging_report  # noqa: E402
from pymacos.design.telescope import Telescope  # noqa: E402

# ====================  USER DESIGN CHOICES  ==========================
PARAMS = {
    "D": 6.605,                              # aperture (m) -- j18mono
    "R": [15.879722, 1.778913, 3.016227],    # |radii| M1/M2(convex)/M3
    "TBET": [7.169041556, 7.965313479],      # spacings (m)
    "LAM": 1.0e-6,
    "FIELD_RAD": 2.5,               # science-field RADIUS about the biased center (arcmin; = 5' diameter ring)
    "BIAS_STEPS": [5, 10, 15, 20],  # field-bias ladder (arcmin)
    "DM3_STEPS": [0, 1, 2, 3, 4],   # M3 pushback ladder (m, added to t2)
    "FM_MARGIN": 0.08,              # fold mount margin beyond its bundle (m)
                                    # (0.08 approved by Dave 2026-07-05: lets the 10' bias close at dM3=2 --
                                    # ~2.25x less bias astigmatism than 15')
    "FP_HOUSING": 0.15,             # detector housing beyond the image (m)
    "ARM_MIN": 0.40,                # min fold->image arm (m): a fold right AT the image (where the return
                                    # bundle pinches and the gap peaks) leaves no room for the detector
                                    # housing -- body-body interference check_clipping (bodies vs BEAMS)
                                    # cannot see
    "M1_KEEPOUT": 0.60,             # no fold body within this of the M1 vertex plane: the primary's support
                                    # structure (backplane/whiffle trees) owns that region (Dave 2026-07-05)
}
# =====================================================================


def main(out_dir, *, figures=True, **overrides):
    """Run the finder; write `tma_centered_fold_geometry.json` (the content of MATLAB's .mat: the struct `chosen`)
    into `out_dir` when a step meets; return `ws`, the variables MATLAB's script leaves.  `figures` is accepted for
    the common entry point and unused (the script draws nothing).  `overrides` replace values of PARAMS by name (an
    unknown name is a TypeError)."""
    for k in overrides:
        if k not in PARAMS:
            raise TypeError("tma_centered_fold_search.main() got an unexpected parameter %r" % k)
    P = dict(PARAMS)
    P.update(overrides)
    D = P["D"]
    R = np.array(P["R"], dtype=float)
    TBET = np.array(P["TBET"], dtype=float)
    LAM = P["LAM"]
    FIELD_RAD = P["FIELD_RAD"]
    BIAS_STEPS = np.atleast_1d(np.array(P["BIAS_STEPS"], dtype=float)).ravel()   # a number or a list
    DM3_STEPS = np.atleast_1d(np.array(P["DM3_STEPS"], dtype=float)).ravel()
    FM_MARGIN = P["FM_MARGIN"]
    FP_HOUSING = P["FP_HOUSING"]
    ARM_MIN = P["ARM_MIN"]
    M1_KEEPOUT = P["M1_KEEPOUT"]

    exdir = str(out_dir)
    os.makedirs(exdir, exist_ok=True)

    print('====================================================================')
    print(sprintf(" Centered-TMA FP extraction finder | D=%.2f m | %g'-dia science field", D, 2 * FIELD_RAD))
    print('====================================================================')

    # -- [1] the baseline verdict (why this finder exists) ----------------
    t0 = build_j18(D, R, TBET, LAM, None)
    t0.optimize(fields_arcmin=[0.5, 1.0], dofs=[0, 0, 0, 0, 0, 0, 0, 1], max_iters=120)
    e0 = t0.spec['elt']
    K0 = np.array([e0[0]['Kc'], e0[1]['Kc'], e0[2]['Kc']])
    zFP = e0[-1]['Vpt'][2]
    EFL = t0.spec['derived']['EFL']
    fpr = EFL * ((FIELD_RAD / 60) * (math.pi / 180)) + FP_HOUSING     # honest FP body radius
    print(sprintf("\n[1] baseline: FP on axis at z=%.2f m -- inside the incoming beam,\n"
          "    the M1->M2 cone, and ON the M2->M3 science beam (it swallows\n"
          "    it whole).  EFL=%.1f m; honest FP body radius %.2f m.", zFP, EFL, fpr))

    # -- [2] "would a slight shift off-axis move it out of the beam?" -----
    # Bias the field, put the FP body at the biased image, and ask whether
    # the SCIENCE beam (M2->M3) now clears it.  (The FP still shadows the
    # incoming and M1->M2 cones -- an extra off-center obscuration bite the
    # fold in [3] removes entirely.)
    print("\n[2] bias-only (no fold): min bias that lifts the FP off the science beam")
    print(sprintf("    %6s | %9s %9s | %s", "bias'", 'FP ctr y', 'sci edge', 'verdict'))
    bias_clear = math.nan
    b = np.zeros(0)                                  # MATLAB: `for b = BIAS_STEPS` leaves an empty b when the list is empty
    for b in BIAS_STEPS:
        t = build_j18(D, R, TBET, LAM, K0, fpr)
        t.set_field_bias(b)
        t.build()
        t.center_focal_plane()                       # FP body -> biased image
        yFP = t.spec['elt'][-1]['Vpt'][1]
        # feed-beam interval just above the FP plane (the M3->FP leg ends AT
        # the plane, so probe a hair upstream for both-leg crossings)
        rep = fold_station_report(t, mirror='M3', z=zFP + 0.01, quiet=True, noload=True)
        if len(rep) == 0:
            continue
        # the M3->FP leg IS the science beam converging onto the FP; the FP
        # body must clear the M2->M3 FEED that also crosses this plane
        edge = rep[0]['c_in'] + float(np.sign(yFP - rep[0]['c_in'])) * rep[0]['hw_in']
        gap = abs(yFP - edge) - fpr
        ok = gap > 0
        print(sprintf('    %6.1f | %9.3f %9.3f | %s (gap %+.2f m)', b, yFP, edge, ternary(ok, 'CLEARS', 'blocked'), gap))
        if ok and math.isnan(bias_clear):
            bias_clear = b
    if math.isnan(bias_clear):
        print('    -> no ladder bias clears the feed; the fold is the real fix.')
    else:
        print(sprintf("    -> %g' bias lifts the FP body off the science beam (the\n"
              "       incoming/M1->M2 shadow bites remain -- see [3]).", bias_clear))

    # -- [3] the fold finder: (M3 pushback) x (bias) ----------------------
    # Fold the M2->M3 FEED leg at a station behind the PM, turning it 90 deg
    # into +x (Dave 2026-07-05: the better packaging).  The fold normal then
    # lies in the X-Z plane, so y maps to y and EVERYTHING downstream -- M3,
    # the image, the FP, any instrument -- lands on a FLAT X-Y bench at the
    # fold's z-height behind the primary (instead of M3 on a 2.8 m axial
    # stalk with only the focus arm folded out).  The clearance physics is
    # unchanged by the isometry: the fold body must cover the FEED bundle
    # (+ mount margin) while the RETURN (M3 -> image) clears it -- the same
    # fold_station_report gap, read on the UNFOLDED biased design.  Verify
    # every candidate with the full 3-D judge.  M2's own central obscuration
    # is the accepted price of the centered family, excluded from the verdict.
    print('\n[3] fold finder: fold the M2->M3 feed into the X-Y bench behind the PM')
    print(sprintf("    %5s %6s | %8s %8s %8s | %6s %9s | %s", 'dM3', "bias'", 'z*', 'gap', 'fm ap_r', 'clear', 'shroud/D', 'verdict'))
    # BIAS is the outer loop: bias costs image quality across the science
    # ring (field curvature/astig variation grows with bias radius) while
    # M3 pushback costs only train length -- so take the SMALLEST bias that
    # works, then the most compact dM3.  The per-dM3 conic solve is
    # bias-independent and cached.
    chosen = None
    Kcache = {}                                      # MATLAB: containers.Map (key dM3 -> {K, zM3})
    dm3 = np.zeros(0)                                # (as b above)
    for b in BIAS_STEPS:
        for dm3 in DM3_STEPS:
            tb = np.array([TBET[0], TBET[1] + dm3])
            if float(dm3) in Kcache:
                c3 = Kcache[float(dm3)]
                K = c3['K']
                zM3 = c3['zM3']
            else:
                tK = build_j18(D, R, tb, LAM, None)
                tK.optimize(fields_arcmin=[0.5, 1.0], dofs=[0, 0, 0, 0, 0, 0, 0, 1], max_iters=120)
                eK = tK.spec['elt']
                K = np.array([eK[0]['Kc'], eK[1]['Kc'], eK[2]['Kc']])
                zM3 = eK[2]['Vpt'][2]
                Kcache[float(dm3)] = {'K': K, 'zM3': zM3}
            t = build_j18(D, R, tb, LAM, K)
            t.set_field_bias(b)
            t.build()
            rep = fold_station_report(t, mirror='M3', z=linspace(0.05, zM3 - 0.05, 24), quiet=True, noload=True)
            if len(rep) == 0:
                continue
            # station selection (Dave's placement rules, 2026-07-05): among
            # stations with (a) daylight > the fold mount margin, (b) outside
            # the M1 support-structure keep-out, and (c) a real arm between
            # the fold and the image (detector housing -- body-body clearance
            # check_clipping's body-vs-BEAM test cannot see), take the one
            # NEAREST the keep-out: the shortest backbone, the whole bench as
            # close behind the primary as its support structure allows.
            z_img = t.spec['elt'][-1]['Vpt'][2]      # unfolded image station
            zz = np.array([r['z'] for r in rep])
            gaps = np.array([r['gap'] for r in rep])
            qual = (gaps > FM_MARGIN) & (zz >= M1_KEEPOUT) & (np.abs(zz - z_img) >= ARM_MIN)
            if qual.any():
                i = int(np.flatnonzero(qual)[0]) + 1     # stations ascend z: first = shortest backbone
            else:
                legal = (zz >= M1_KEEPOUT) & (np.abs(zz - z_img) >= ARM_MIN)
                gl = gaps.copy()
                gl[~legal] = -np.inf
                i = mmax(gl)[1]                          # best legal gap, for the row (MATLAB's max skips a NaN)
            g = rep[i - 1]['gap']
            zstar = rep[i - 1]['z']
            if not qual.any():
                print(sprintf('    %5.1f %6.1f | %8.3f %8.3f %8s | %6s %9s | over', dm3, b, zstar, g, '--', '--', '--'))
                continue
            # full folded candidate: the fold sits IN THE FEED (after M2, at
            # t1 + z* along the beam) and covers the feed bundle; psi lands in
            # the X-Z plane automatically (feed +z, 'to' +x), so the bench is
            # flat in X-Y; the perforated primary passes the feed; FP sized
            # to the field.
            fdist = tb[0] + zstar                    # M2 -> station, along beam
            fmr = rep[i - 1]['hw_in'] + FM_MARGIN    # body covers the FEED
            tf = build_j18(D, R, tb, LAM, K, fpr)
            tf.set_field_bias(b)
            tf.add_fold('FM', after='M2', dist_m=fdist, to=[1, 0, 0], ap_r=fmr)
            tf.set_hole('M1', abs(rep[0]['c_in']) + rep[0]['hw_in'] + 0.05 * D)
            tf.build()
            tf.center_focal_plane()
            cc = tf.check_clipping(noload=True, quiet=True)
            iM2 = [r['name'] for r in cc].index('M2') + 1
            ok = (all(c['obstructs'] == 0 for n, c in enumerate(cc, 1) if n != iM2)
                  and all(c['margin'] >= 0 for c in cc))
            pk = packaging_report(tf, quiet=True)
            print(sprintf('    %5.1f %6.1f | %8.3f %8.3f %8.3f | %6s %9.2f | %s', dm3, b, zstar, g, fmr, ternary(ok, 'yes', 'NO'), pk['shroud_over_D'], ternary(ok, 'MEETS', 'over')))
            if ok and chosen is None:
                chosen = {'dm3': dm3, 'bias': b, 'zfold': zstar, 'fold_dist': fdist, 'fold_ap_r': fmr,
                          'hole_r': abs(rep[0]['c_in']) + rep[0]['hw_in'] + 0.05 * D,
                          'fp_ap_r': fpr, 'K': K, 'R': R, 'TBET': tb, 'D': D,
                          'lambda': LAM, 'field_rad': FIELD_RAD,
                          'shroud_over_D': pk['shroud_over_D'], 'bias_only_clear': bias_clear}
                break                                # lowest bias, then most compact dM3
        if chosen is not None:
            break

    if chosen is None:
        print('\nNO (dM3, bias) step met the clearance -- extend the ladders.')
    else:
        gfile = os.path.join(exdir, 'tma_centered_fold_geometry.json')       # (MATLAB sets gfile only here)
        write_geometry(gfile, chosen)
        print(sprintf("\nCHOSEN: M3 back %.1f m, bias %.1f' -- feed folded into +x at\n"
              "  z=%.2f m behind the PM (body r=%.2f m): M3, image, and FP on\n"
              "  the flat X-Y bench behind the primary.\n"
              "  Geometry saved: %s\n"
              "  Next: run tma_centered_foldfp.py", chosen['dm3'], chosen['bias'], chosen['zfold'], chosen['fold_ap_r'], gfile))

    # MATLAB's workspace: only the names the run reached (`locals()` holds exactly the names Python has bound, so a
    # name a pass never reached, or `gfile` when no step met, is not there), and MATLAB's `chosen` is [] when no step met
    loc = locals()
    ws = {n: loc[n] for n in ('D', 'R', 'TBET', 'LAM', 'FIELD_RAD', 'BIAS_STEPS', 'DM3_STEPS', 'FM_MARGIN',
                              'FP_HOUSING', 'ARM_MIN', 'M1_KEEPOUT', 'exdir', 't0', 'K0', 'zFP', 'EFL', 'fpr',
                              'bias_clear', 'b', 't', 'yFP', 'rep', 'edge', 'gap', 'Kcache', 'gfile', 'c3', 'tK', 'K',
                              'zM3', 'tb', 'tf', 'cc', 'iM2', 'pk', 'z_img', 'zz', 'gaps', 'qual', 'legal', 'gl', 'i',
                              'g', 'zstar', 'fdist', 'fmr', 'ok', 'dm3') if n in loc}
    ws['chosen'] = chosen if chosen is not None else np.zeros(0)
    return ws


# ---- helpers --------------------------------------------------------
def build_j18(D, R, tb, lam, K, fp_ap_r=math.nan):
    """j18-family centered TMA; K = None (MATLAB: []) -> Seidel/derive, else explicit seeds.
    fp_ap_r (optional) sizes the FP BODY for the clearance judge."""
    t = Telescope(family='TMA', aperture_diameter_m=D, model_size=256, wavelength_m=lam, grid_npts=41)
    for k in range(3):
        kw = {} if K is None else {'conic': float(K[k])}
        if k == 0:
            t.add_mirror('M1', radius_m=R[0], spacing_after_m=tb[0], **kw)
        elif k == 1:
            t.add_mirror('M2', radius_m=R[1], spacing_after_m=tb[1], convex=True, **kw)
        else:
            t.add_mirror('M3', radius_m=R[2], spacing_after='derive', **kw)
    t.add_focal_plane('FP', ap_r=fp_ap_r)
    return t


def ternary(c, a, b):
    """MATLAB's local function: a if c else b."""
    return a if c else b


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description='Centered-TMA focal-plane extraction finder (fold + bias + M3 pushback).')
    ap.add_argument('--out', required=True, help='folder for the geometry file (new or empty)')
    ap.add_argument('--no-figures', action='store_true', help='accepted for the common entry point; unused')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('tma_centered_fold_search: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    os.makedirs(a.out, exist_ok=True)
    main(a.out, figures=not a.no_figures)
