"""rc_unobscured.py  (templates/10_telescopes/ -- a parameterized design driver)
=====================================================================
 PARAMETERIZED UNOBSCURED OFF-AXIS RITCHEY-CHRETIEN DESIGNER
=====================================================================
 Pick the four design knobs below; the script builds the on-axis RC
 parent, takes an UNOBSCURED off-axis section (eccentric pupil),
 refigures + field-optimizes it to diffraction-limited, verifies it is
 unobscured, and saves the deliverable (.in + spec + figures).

 THE OFF-AXIS TRADE (why these knobs).  An on-axis Cassegrain/RC has a
 central obscuration: the secondary M2 shadows the incoming beam.  To
 make it unobscured you use an eccentric (decentered) sub-aperture of
 the same parent so the used cone misses M2's shadow.  The decenter
 needed is set by the SECONDARY's size:
       off-axis decenter ~ D/2 + (secondary radius)      [floor ~ D/2]
 so you go LESS off-axis by SHRINKING the secondary, i.e. a FASTER
 primary and/or SLOWER system f/# (higher magnification).  Measured
 (D=1 m, BFD=0.3 m):
       primary f/2  + system f/10  ->  0.89 D
       primary f/2  + system f/20  ->  0.67 D
       primary f/1.5 + system f/20 ->  0.64 D   (near the D/2 floor)
       primary f/3  (slow)          ->  secondary too big, cannot clear
 The focus sits BEHIND M1 by BFD (Cassegrain back focus), so the focal
 plane / instrument is accessible behind the primary.

 Because an RC is APLANATIC, the eccentric sub-aperture is spherical-
 AND coma-free at the axial field by construction; the radius+conic
 refigure cleans up the residual and the rigid-body DOFs then balance
 the linear off-axis astigmatism over the design field.

 Run:  $ python rc_unobscured.py --out DIR [--no-figures]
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

from pymacos.design.mltext import mmax, sprintf  # noqa: E402
from pymacos.design.fields import field_grid  # noqa: E402
from pymacos.design.telescope import Telescope  # noqa: E402

# ====================  USER DESIGN CHOICES  ==========================
PARAMS = {
    "APERTURE_M": 1.0,       # aperture diameter D (m)
    "PRIMARY_FNUM": 1.5,     # M1 f/#    (FASTER -> smaller secondary -> less off-axis)
    "SYSTEM_FNUM": 20.0,     # system f/# (SLOWER -> smaller secondary -> less off-axis)
    "OFF_AXIS_M": None,      # off-axis decenter (m).  None or [] (MATLAB's []) = AUTO (minimum to clear);
                             # a number sets it explicitly (>= the minimum).
    # ---- secondary choices ------------------------------------------
    "BFD_M": 0.30,           # back focal distance: focus this far BEHIND M1 (m)
    "FOV_ARCMIN": 0.5,       # design HALF-field (arcmin): optimize + evaluate over +-this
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
            raise TypeError("rc_unobscured.main() got an unexpected parameter %r" % k)
    P = dict(PARAMS)
    P.update(overrides)
    APERTURE_M = P["APERTURE_M"]
    PRIMARY_FNUM = P["PRIMARY_FNUM"]
    SYSTEM_FNUM = P["SYSTEM_FNUM"]
    OFF_AXIS_M = P["OFF_AXIS_M"]
    if OFF_AXIS_M is None or np.size(OFF_AXIS_M) == 0:
        OFF_AXIS_M = np.zeros(0)             # MATLAB's []: isempty(OFF_AXIS_M) is true for None and for any empty list
    else:
        OFF_AXIS_M = float(np.asarray(OFF_AXIS_M, dtype=float).ravel()[0])
    BFD_M = P["BFD_M"]
    FOV_ARCMIN = P["FOV_ARCMIN"]
    LAM = P["LAM"]
    MODEL = P["MODEL"]
    DIFFRACTION_LIMIT = P["DIFFRACTION_LIMIT"]

    exdir = str(out_dir)
    os.makedirs(exdir, exist_ok=True)

    D = APERTURE_M
    print('====================================================================')
    print(sprintf(' Unobscured off-axis RC | D=%.2f m | primary f/%.1f | system f/%.1f | BFD=%.0f mm', D, PRIMARY_FNUM, SYSTEM_FNUM, BFD_M * 1000))
    print('====================================================================')

    # -- Stage 1 -- on-axis RC parent ------------------------------------
    t = Telescope(family='RC', aperture_diameter_m=D,
                  primary_fnum=PRIMARY_FNUM, system_fnum=SYSTEM_FNUM, BFD_m=BFD_M,
                  wavelength_m=LAM, model_size=MODEL)
    t.set_field_points(field_grid(FOV_ARCMIN, 3, units='arcmin'))
    nE = len(t.spec['elt'])
    t.build()
    wfe0 = wf_waves(t, LAM)
    print(sprintf('\n[1] on-axis RC built: RMS WFE = %.4f waves (aplanatic)', wfe0))

    # -- Stage 2 -- unobscured off-axis section --------------------------
    dmin = t.set_offaxis('all')                  # minimum decenter to clear (applies it)
    if np.size(OFF_AXIS_M) == 0:
        d = dmin
        why = 'auto: minimum to clear the secondary shadow'
    elif OFF_AXIS_M + 1e-9 >= dmin:
        d = t.set_offaxis('all', dist=OFF_AXIS_M)
        why = sprintf("your choice (minimum to clear = %.2f D)", dmin / D)
    else:
        d = dmin                                 # keep the minimum (already applied)
        why = sprintf('** %.2f D requested < %.2f D minimum -> bumped to minimum', OFF_AXIS_M / D, dmin / D)
    wfe_oa = wf_waves(t, LAM)
    print(sprintf('[2] off-axis decenter = %.3f m (%.2f D)  [floor ~0.50 D]\n    %s', d, d / D, why))
    print(sprintf('    eccentric-pupil WFE (un-refigured) = %.3f waves', wfe_oa))

    # -- Stage 3 -- axial refigure (radius + conic) ----------------------
    t.optimize(fields_arcmin=np.zeros(0), dofs=[0, 0, 0, 0, 0, 0, 1, 1], max_iters=80)
    t.set_offaxis('none')
    wfe_ax = wf_waves(t, LAM)
    print(sprintf('[3] axial optimize (radius+conic): RMS WFE = %.4f waves -> %s', wfe_ax, ternary(wfe_ax < DIFFRACTION_LIMIT, 'DIFFRACTION-LIMITED', 'residual')))

    # -- Stage 4 -- balance over the design field ------------------------
    optF = field_grid(FOV_ARCMIN, 3, units='arcmin', origin=False)
    # 'hold_image': the pupil merit alone may trade the plate scale for wavefront
    # when radii or rigid-body moves are free (see Telescope.optimize, 2026-11-27).
    resf = t.optimize(fields=optF, dofs=[1, 1, 0, 0, 1, 0, 1, 1], max_iters=150, hold_image=True)
    t.set_offaxis('none')
    wfe_fb = mmax(resf['wfe_before'])[0] / LAM
    wfe_fa = mmax(resf['wfe_after'])[0] / LAM
    print(sprintf("[4] field optimize (+-%g' area, tip/tilt/dy+radius+conic):\n    worst-field WFE  %.3f -> %.4f waves -> %s", FOV_ARCMIN, wfe_fb, wfe_fa, ternary(wfe_fa < DIFFRACTION_LIMIT, 'DIFFRACTION-LIMITED', 'residual')))

    # -- Stage 5 -- field scan: WFE map + clear apertures ----------------
    print(sprintf("\n[5] field scan over the +-%g' field -> WFE map + apertures", FOV_ARCMIN))
    scan = t.realize_apertures(fields=field_grid(FOV_ARCMIN, 7, units='arcmin'), margin=0.05, quiet=True)

    # -- Stage 6 -- verify UNOBSCURED ------------------------------------
    rep = t.check_clipping(noload=True, quiet=True)
    n_ok = sum(1 for r in rep if r['ok'])
    all_ok = all(r['ok'] for r in rep)
    print(sprintf('[6] clearance: %d/%d optics clear -> %s', n_ok, len(rep), ternary(all_ok, 'UNOBSCURED', '** OBSCURED')))
    if not all_ok:                               # MATLAB's assert(all([rep.ok]), msg): an error, also under python -O
        raise RuntimeError('design is obscured -- increase OFF_AXIS_M')

    # -- Stage 7 -- exit pupil + save deliverable ------------------------
    t.add_pupil(len(t.spec['elt']))
    rxfile = os.path.join(exdir, 'rc_unobscured.in')
    matfile = os.path.join(exdir, 'rc_unobscured.json')
    t.save(rxfile)
    t.save_spec(matfile)
    print(sprintf('[7] saved: %s\n           + %s', rxfile, matfile))

    # -- Stage 8 -- design-report figures --------------------------------
    # (the figure code runs only with `figures`; the file names are set where MATLAB sets them, after the figure
    # exists, and are in `ws` with or without figures; a figure that fails leaves its name out, as in MATLAB)
    try:
        if figures:
            f1 = t.view_field_map(scan, kind='contour')
        p1 = os.path.join(exdir, 'rc_unobscured_wfe.png')
        if figures:
            f1.savefig(p1)
            print(sprintf('[8] WFE field map: %s', p1))
    except Exception as ME:
        print(sprintf('[8] WFE map skipped (%s)', str(ME)))
    try:
        if figures:
            f2 = t.view_orthoviews(['YZ', 'XZ'], nrays=9)
        p2 = os.path.join(exdir, 'rc_unobscured_layout.png')
        if figures:
            f2.savefig(p2)
            print(sprintf('    orthographic layout: %s', p2))
    except Exception as ME:
        print(sprintf('    layout skipped (%s)', str(ME)))

    # -- Summary ---------------------------------------------------------
    print('\n--------------------------------------------------------------------')
    print(sprintf(' D=%.2f m | primary f/%.1f | system f/%.1f (mag %.1f) | BFD=%.0f mm', D, PRIMARY_FNUM, SYSTEM_FNUM, SYSTEM_FNUM / PRIMARY_FNUM, BFD_M * 1000))
    print(sprintf(' off-axis decenter = %.3f m (%.2f D)   [geometric floor ~0.50 D]', d, d / D))
    print(sprintf(' RMS WFE: on-axis %.4f -> eccentric %.2f -> axial %.4f -> field %.4f waves', wfe0, wfe_oa, wfe_ax, wfe_fa))
    print(sprintf(" UNOBSCURED, focus %.0f mm behind M1, diffraction-limited over +-%g arcmin", BFD_M * 1000, FOV_ARCMIN))
    print('====================================================================')

    ws = {'APERTURE_M': APERTURE_M, 'PRIMARY_FNUM': PRIMARY_FNUM, 'SYSTEM_FNUM': SYSTEM_FNUM,
            'OFF_AXIS_M': OFF_AXIS_M, 'BFD_M': BFD_M, 'FOV_ARCMIN': FOV_ARCMIN, 'LAM': LAM, 'MODEL': MODEL,
            'DIFFRACTION_LIMIT': DIFFRACTION_LIMIT, 'exdir': exdir, 'D': D, 't': t, 'nE': nE, 'wfe0': wfe0,
            'dmin': dmin, 'd': d, 'why': why, 'wfe_oa': wfe_oa, 'wfe_ax': wfe_ax, 'optF': optF, 'resf': resf,
            'wfe_fb': wfe_fb, 'wfe_fa': wfe_fa, 'scan': scan, 'rep': rep, 'rxfile': rxfile, 'matfile': matfile}
    loc = locals()
    ws.update({n: loc[n] for n in ('p1', 'p2') if n in loc})     # a figure that failed left no name, as in MATLAB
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
    ap = argparse.ArgumentParser(description='Unobscured off-axis Ritchey-Chretien designer.')
    ap.add_argument('--out', required=True, help='folder for the deck, the spec and the figures (new or empty)')
    ap.add_argument('--no-figures', action='store_true', help='do not draw the figures')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('rc_unobscured: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    os.makedirs(a.out, exist_ok=True)
    main(a.out, figures=not a.no_figures)
