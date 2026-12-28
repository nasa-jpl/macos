"""tma_onaxis.py  (templates/10_telescopes/ -- a parameterized design driver)
=====================================================================
 PARAMETERIZED THREE-MIRROR ANASTIGMAT DESIGNER (Korsch / j18mono form)
=====================================================================
 A j18mono-form TMA -- concave primary, CONVEX secondary (convex by
 GEOMETRY: it sits before the M1 focus, KrElt=-|R|), concave tertiary
 BEHIND the primary -- with the three j18 features:
   1. the Cassegrain feed forms a REAL intermediate focus BETWEEN M1 and
      M2 (the field-stop / metrology-injection plane);
   2. a SLIGHT off-axis field bias tips the focal plane OUT of the M2->M3
      beam (the j18 "slightly off-axis detector"); the central obscuration
      (M2 in the incoming beam) remains -- this is the obscured baseline,
      whose unobscured eccentric-pupil cousin is templates/10_telescopes/tma_offaxis;
   3. the exit pupil after M3 is ASSESSED (FEX), NOT constrained.

 THE BIAS TRADEOFF (why this is a SWEEP).  The bias must be large enough
 to clear the FP, but off-axis aberration grows ~QUADRATICALLY with it, so
 the LEAST bias that clears the FP gives the best wavefront.  This script
 SWEEPS the bias, prints the clearance-vs-WFE table, and RECOMMENDS (and
 builds) the smallest bias that both clears the FP and is diffraction-
 limited.

 THE LAYOUT + CORRECTION.  tma_layout gives the first-order
 Korsch (closed-form Cassegrain feed + M3 relay; convex-secondary aware --
 the unfolded paraxial, not the n-flip).  add_mirror(...,convex=True)
 makes seidel_seed return the correct unfolded focus + a K=0 sphere seed
 (the n-flip |radii| conic seed is unreliable for a convex reimager), and
 optimize(engine='native') over the 3 conics nulls 3rd-order spherical +
 coma + astigmatism -> diffraction-limited.

 Run:  $ python tma_onaxis.py --out DIR [--no-figures]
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

from pymacos.design.mlab import linspace  # noqa: E402
from pymacos.design.mltext import mmax, mmin, sprintf  # noqa: E402
from pymacos.design.seeds import tma_layout  # noqa: E402
from pymacos.design.telescope import Telescope  # noqa: E402

# ====================  USER DESIGN CHOICES  ==========================
PARAMS = {
    "APERTURE_M": 1.0,       # aperture diameter D (m)
    "PRIMARY_FNUM": 1.5,     # M1 f/#  (f1 = PRIMARY_FNUM*D, R1 = 2*f1)
    "SYSTEM_FNUM": 8.0,      # system f/#  (EFL = SYSTEM_FNUM*D)
    "SECONDARY_MAG": 8.0,    # Cassegrain feed magnification (> 1)
    "INT_FOCUS_D": -0.125,   # intermediate-focus z, units of D (between M1 & M2)
    "M3_BEHIND_D": 0.6,      # tertiary this far behind the primary, units of D
    "FOV_ARCMIN": 2.0,       # half-field optimized/evaluated about the bias
    "BIAS_SWEEP_ARCMIN": [1, 2, 3, 4, 6],   # off-axis biases to explore (arcmin)
    # ---------------------------------------------------------------------
    "LAM": 633e-9,           # wavelength (m)
    "MODEL": 256,            # diffraction grid model size
    "DIFFRACTION_LIMIT": 0.07,   # ~lambda/14 RMS (waves)
}
# =====================================================================


def main(out_dir, *, figures=True, **overrides):
    """Run the template; write its files into `out_dir`; return `ws`, the variables MATLAB's script leaves.
    `overrides` replace values of PARAMS by name (an unknown name is a TypeError)."""
    for k in overrides:
        if k not in PARAMS:
            raise TypeError("tma_onaxis.main() got an unexpected parameter %r" % k)
    P = dict(PARAMS)
    P.update(overrides)
    APERTURE_M = P["APERTURE_M"]
    PRIMARY_FNUM = P["PRIMARY_FNUM"]
    SYSTEM_FNUM = P["SYSTEM_FNUM"]
    SECONDARY_MAG = P["SECONDARY_MAG"]
    INT_FOCUS_D = P["INT_FOCUS_D"]
    M3_BEHIND_D = P["M3_BEHIND_D"]
    FOV_ARCMIN = P["FOV_ARCMIN"]
    BIAS_SWEEP_ARCMIN = np.atleast_1d(np.array(P["BIAS_SWEEP_ARCMIN"], dtype=float)).ravel()   # a number or a list
    LAM = P["LAM"]
    MODEL = P["MODEL"]
    DIFFRACTION_LIMIT = P["DIFFRACTION_LIMIT"]

    exdir = str(out_dir)
    os.makedirs(exdir, exist_ok=True)

    D = APERTURE_M
    print('====================================================================')
    print(sprintf(' Korsch TMA designer (j18 form) | D=%.2f m | primary f/%.1f | system f/%.1f', D, PRIMARY_FNUM, SYSTEM_FNUM))
    print('====================================================================')

    # -- [1] first-order Korsch layout (bias-independent) ----------------
    R, t, lay = tma_layout(D, PRIMARY_FNUM, SYSTEM_FNUM, secondary_mag=SECONDARY_MAG,
                           int_focus_m=INT_FOCUS_D * D, m3_behind_m=M3_BEHIND_D * D)
    print(sprintf('\n[1] layout: R=[%.3f %.3f %.3f] m  t=[%.3f %.3f] m  EFL=%.3f m (f/%.2f)', R[0], R[1], R[2], t[0], t[1], lay['EFL'], lay['fnum']))
    print(sprintf('    intermediate focus z=%.3f m (between M1 at 0 and M2 at %.3f); M3 z=%.3f m behind M1', lay['int_focus_z'], -t[0], lay['m3_z']))

    # -- [2] SWEEP the off-axis bias: clearance vs WFE -------------------
    print('\n[2] bias sweep (least bias that clears the FP wins -- WFE grows ~bias^2):')
    print('      bias(arcmin)   RMS WFE(waves)   FP out of beam?')
    nb = BIAS_SWEEP_ARCMIN.size
    wfe = np.full(nb, np.nan)
    clr = np.zeros(nb, dtype=bool)
    pick = 0
    i = np.zeros(0)                             # MATLAB: `for i = 1:nb` leaves an empty i when nb is 0
    for i in range(1, nb + 1):                  # MATLAB's 1-based loop index, kept (it is in `ws`)
        bias = BIAS_SWEEP_ARCMIN[i - 1]
        ti = build_tma_(R, t, D, LAM, MODEL)    # fresh K=0 convex TMA
        ti.set_field_bias(bias)
        ti.optimize(fields_arcmin=linspace(0, FOV_ARCMIN, 3),
                    dofs=[0, 0, 0, 0, 0, 0, 0, 1], max_iters=120)
        wfe[i - 1] = wf_waves(ti, LAM)
        rep = ti.check_clipping(noload=True, quiet=True)
        clr[i - 1] = rep[-1]['ok']              # FP is the last optic
        print(sprintf('      %8.1f       %10.4f       %s', bias, wfe[i - 1], ternary(clr[i - 1], 'YES', 'no  (FP in beam)')))
        if pick == 0 and clr[i - 1] and wfe[i - 1] < DIFFRACTION_LIMIT:     # first (= least) that qualifies
            pick = i

    # -- [3] recommend the least bias that clears AND is diffraction-limited
    if pick == 0:
        pick = mmin(wfe + 1e3 * (~clr))[1]               # fallback: best clearing WFE (MATLAB's min skips a NaN)
        print('\n[3] none reached the diffraction limit -- using the best clearing bias.')
    bias = BIAS_SWEEP_ARCMIN[pick - 1]
    print(sprintf("\n[3] RECOMMENDED bias = %g' (least bias that clears the FP and is %s)", bias, ternary(wfe[pick - 1] < DIFFRACTION_LIMIT, 'diffraction-limited', 'best-effort')))

    # -- [4] build the recommended design + assess the exit pupil --------
    t3 = build_tma_(R, t, D, LAM, MODEL)
    t3.set_field_bias(bias)
    r4 = t3.optimize(fields_arcmin=linspace(0, FOV_ARCMIN, 3),
                     dofs=[0, 0, 0, 0, 0, 0, 0, 1], max_iters=150)
    nE = len(t3.spec['elt'])
    wfe_f = wf_waves(t3, LAM)
    e = t3.spec['elt']
    print(sprintf("[4] design @ bias %g': %.0f -> %.4f waves -> %s  (K=[%.4f %.4f %.4f])", bias, mmax(r4['wfe_before'])[0] / LAM, wfe_f, ternary(wfe_f < DIFFRACTION_LIMIT, 'DIFFRACTION-LIMITED', 'residual'), e[0]['Kc'], e[1]['Kc'], e[2]['Kc']))

    rep = t3.check_clipping(noload=True, quiet=True)
    print('    clearance (obscured baseline -- M2 central obscuration expected):')
    for k in range(1, len(rep) + 1):
        print(sprintf('      %-10s : %s', rep[k - 1]['name'], ternary(rep[k - 1]['ok'], 'clear', 'OBSTRUCTS beam')))

    t3.add_pupil()
    ep = t3.spec['pupil']['ep_vpt'][2]
    epr = t3.spec['pupil']['ep_radius']
    print(sprintf('    exit pupil after M3 (FEX, assessed): z=%.3f m (%.2f*D from M1), radius=%.3f m%s', ep, ep / D, epr, ternary(abs(ep / D) > 5, '  [near-telecentric -> freeform driver]', '')))

    # -- [5] save deliverable + layout figure ---------------------------
    rxfile = os.path.join(exdir, 'tma_onaxis.in')
    matfile = os.path.join(exdir, 'tma_onaxis.json')
    t3.save(rxfile)
    t3.save_spec(matfile)
    print(sprintf('\n[5] saved: %s\n           + %s', rxfile, matfile))
    if figures:
        try:
            f1 = t3.view_orthoviews(['YZ', 'XZ'], nrays=11)
            f1.savefig(os.path.join(exdir, 'tma_onaxis_layout.png'))
            print('    layout: tma_onaxis_layout.png')
        except Exception as ME:
            print(sprintf('    layout skipped (%s)', str(ME)))

    # -- Summary --------------------------------------------------------
    print('\n--------------------------------------------------------------------')
    print(sprintf(" D=%.2f m | f/%.0f | EFL %.2f m | Cass focus between M1 & M2 | bias %g' | WFE %.4f wv", D, SYSTEM_FNUM, lay['EFL'], bias, wfe_f))
    print(' obscured baseline (M2 central obscuration); FP biased out of beam; EP after M3 assessed.')
    print(' Unobscured eccentric-pupil cousin: templates/10_telescopes/tma_offaxis.')
    print('====================================================================')

    return {'APERTURE_M': APERTURE_M, 'PRIMARY_FNUM': PRIMARY_FNUM, 'SYSTEM_FNUM': SYSTEM_FNUM,
            'SECONDARY_MAG': SECONDARY_MAG, 'INT_FOCUS_D': INT_FOCUS_D, 'M3_BEHIND_D': M3_BEHIND_D,
            'FOV_ARCMIN': FOV_ARCMIN, 'BIAS_SWEEP_ARCMIN': BIAS_SWEEP_ARCMIN, 'LAM': LAM, 'MODEL': MODEL,
            'DIFFRACTION_LIMIT': DIFFRACTION_LIMIT, 'exdir': exdir, 'D': D, 'R': R, 't': t, 'lay': lay,
            'nb': nb, 'wfe': wfe, 'clr': clr, 'pick': pick, 'i': i, 'bias': bias, 'ti': ti, 't3': t3, 'r4': r4,
            'nE': nE, 'wfe_f': wfe_f, 'rep': rep, 'k': k, 'ep': ep, 'epr': epr, 'rxfile': rxfile,
            'matfile': matfile}


# ---- helpers --------------------------------------------------------
def build_tma_(R, t_sp, D, LAM, MODEL):
    """BUILD_TMA_  A fresh convex-secondary Korsch TMA (K=0 seed) from the layout."""
    t = Telescope(family='TMA', aperture_diameter_m=D, wavelength_m=LAM, model_size=MODEL)
    t.add_mirror('M1', radius_m=R[0], spacing_after_m=t_sp[0])
    t.add_mirror('M2', radius_m=R[1], spacing_after_m=t_sp[1], convex=True)
    t.add_mirror('M3', radius_m=R[2], spacing_after='derive')
    t.add_focal_plane('FP')
    t.build()
    return t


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
    ap = argparse.ArgumentParser(description='Three-mirror anastigmat (Korsch / j18mono form) designer.')
    ap.add_argument('--out', required=True, help='folder for the deck, the spec and the figures (new or empty)')
    ap.add_argument('--no-figures', action='store_true', help='do not draw the figures')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('tma_onaxis: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    os.makedirs(a.out, exist_ok=True)
    main(a.out, figures=not a.no_figures)
