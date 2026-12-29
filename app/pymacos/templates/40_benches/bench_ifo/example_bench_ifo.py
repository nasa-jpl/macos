"""example_bench_ifo.py  (templates/40_benches/ -- a worked example of the bench class)
=====================================================================
 MACOS DESIGN LAYER -- TWYMAN-GREEN INTERFEROMETER ON A BENCH,
 WITH PHASE-SHIFTING (de GROOT) DATA PROCESSING
=====================================================================
 A generic Twyman-Green IFO built with the pymacos.design.bench.Bench
 add-optic utilities, then RUN as an instrument: simulate 7
 phase-shifted interferograms and recover the test-optic surface
 with windowed phase-shifting-interferometry (PSI) processing --
 the full simulate -> detect -> process -> compare-to-truth loop.

 LAYOUT (two sequential prescriptions sharing one source + output):

   TEST ARM   source -> baffle -> L1 (collimator) -> BS reflect
              (45 deg AOI, front-coated 1.5 mm plate) -> COMPENSATOR
              plate (double-passed) -> TEST OPTIC (retro; carries a
              known weak-sphere figure + tilt = the "unknown") ->
              back through the compensator -> BS transmit -> Recomb
              plane -> L2 -> focal mask (focus) -> detector at the
              TEST-OPTIC PUPIL IMAGE (fringes imaged there).
   REF ARM    same source/L1 -> BS transmit -> PZT MIRROR (retro;
              the phase shifter, BS->PZT = BS->test optic) -> BS
              return-reflect (real glass path: back-face in,
              internal reflect at the coating, back-face out) ->
              the SAME Recomb plane -> same output train.

 PLATE BALANCE (the classic Twyman-Green compensator): with a
 front-coated plate BS, the reference arm crosses glass 3x (forward
 transit + the internal V on return) while the bare test arm would
 cross only 1x (output transit).  The COMPENSATOR -- an identical
 plate at the identical 45-deg orientation, double-passed in the
 test leg -- brings the test arm to 3 equal transits: glass paths
 balance EXACTLY (same plate, same internal angles), so plate
 piston/shear/aberration cancel between the arms.  (A pellicle
 would dodge the bookkeeping but is aberration-challenged in real
 instruments -- modeled the honest way instead.)

 Both arms are built from ONE parameter set; the BS and compensator
 are shared geometric plate TOKENS, so both prescriptions reference
 the same physical planes.  MACOS is a sequential tracer, so the two
 arms are two Rx; interference is a coherent COMPLEX ADD of their
 fields.  Per the spec the add happens at the recombination plane
 just after the BS and the sum is then propagated down the test-arm
 continuation: implemented by injecting the sum into the test arm at
 the Recomb plane via apodize_complex (multiply E_test by
 M = 1 + E_ref/E_test) and propagating on.  The driver first PROBES
 that the injection is active; if the engine's (geometric)
 propagation rebuilds the field from ray OPD and ignores it, it
 falls back to superposing the two arms' fields AT the detector --
 wave propagation is linear, so with a COMMON output train the two
 are the same field.  The run prints which path ran.

 PHASE SHIFTING + PROCESSING:
 - The PZT mirror steps along its normal by lambda/8 per frame
   (double pass -> pi/2 of fringe phase), 7 frames k = -3..3.
 - Primary estimator: de Groot windowed PSI (P. de Groot, "Derivation
   of algorithms for phase-shifting interferometry using the concept
   of a data-sampling window", Appl. Opt. 34, 4723 (1995)): windowed
   synchronous detection with the triangular 7-frame window
   [1 2 3 4 3 2 1].  Exact identity at pi/2 steps:
     sum(w I sin th) = -8 b sin(phi),  sum(w I cos th) = 8 b cos(phi).
 - Comparison estimator: the Hariharan/Schwider 5-frame.
 - Surface recovery: h = phi * lambda / (4*pi)  (double pass), then a
   least-squares fit of {piston, tip, tilt, defocus} in test-optic
   coordinates: the defocus coefficient recovers the sphere radius
   (h = r^2/(2R)), the tilt term the injected tilt, and the post-fit
   residual is the end-to-end processing error.

 Run:  $ python example_bench_ifo.py --out DIR [--no-figures]
 (DIR is created and must be new or empty; the decks, the output
 bench_ifo.json and the figures are written there, nothing beside
 this file.)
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

from pymacos.design import session  # noqa: E402
from pymacos.design.bench import Bench  # noqa: E402
from pymacos.design.errors import DesignError  # noqa: E402
from pymacos.design.mlab import lsq, mstd, msum, mtimes  # noqa: E402
from pymacos.design.mlmath import atan, atan2, cabs, cangle, cdiv, cmean, cmul, cos, hypot, sin  # noqa: E402
from pymacos.design.mltext import mat2str, mmax, mmin, sprintf  # noqa: E402
from pymacos.design.system import check_model_size  # noqa: E402
from pymacos.design.telescope.mlinalg import dot3, mtimes3, norm3, rowtimes3  # noqa: E402

# ====================  USER DESIGN CHOICES  ==========================
PARAMS = {
    "MODEL": 256,
    # ---- parameters (mm) ----------------------------------------------
    "F1": 500, "F2": 250, "D_LENS": 60, "N_GLASS": 1.5,
    "R_BAFFLE": 12.5, "D_SB": 250, "FILL": 0.95,
    "BS_T": 1.5,                # front-coated plate (compensated below)
    "D_L1_BS": 150,
    "D_BS_TO": 250,             # BS -> test optic  (= BS -> PZT, symmetric)
    "D_BS_CMP": 100,            # BS -> compensator plate (test leg)
    "D_RECOMB": 5,              # BS exit -> recombination plane
    "D_RC_L2": 200,             # recomb -> L2
    "R_TO_AP": 30,              # test-optic aperture radius
    # L1/L2 conics: bench_layout optimized values (same conjugates)
    "L1_Kr": 236.866, "L1_Kc": -0.5829,
    "L2_Kr": -124.076, "L2_Kc": -0.5826,
    # the "unknown" figure on the test optic (truth to recover):
    #   A weak SPHERE, sized so the double-pass phase stays within +/-pi
    #   across the pupil -- the PSI arctangent output is WRAPPED, and
    #   keeping the truth inside one branch keeps this example free of 2-D
    #   phase unwrapping.  (A full-scale figure -- many fringes -- works
    #   identically through the interferometer; you then feed the wrapped
    #   phi into a real 2-D unwrapper before the surface fit.)
    #   Two calibration facts established while building this example:
    #   - NULL: with a FLAT test optic the two arms match to ~2.5e-9 rad
    #     -- the compensated-plate balance is exact, so what is recovered
    #     below is genuinely the injected truth.
    #   - TILT: a rigid tilt of the test optic is measured too, but its
    #     phase signature through this folded 45-deg-plate double-pass is
    #     NOT the naive 2*theta*x: it is ~2x larger and carries geometric
    #     cross terms (pupil tilt plus an even astigmatism-like term), so
    #     a tilt big enough for visible fringes wraps the phase.  The
    #     demo therefore injects SPHERE ONLY and uses the fitted tilt
    #     term as a null check; tilt metrology through this geometry (with
    #     an unwrapper + a calibrated tilt model) is a natural extension.
    "R_FIG": -2.0e7,            # weak sphere: sag ~ 13 nm at the edge
    "TILT": 0,                  # rad (see TILT note; 0 = null check)
    "LAM": 6.328e-4,            # mm
    "NFRAME": 7,
}
# The MATLAB script keeps the choices from F1 to TILT in the struct P; LAM, NFRAME and MODEL stand alone.
_P_FIELDS = ("F1", "F2", "D_LENS", "N_GLASS", "R_BAFFLE", "D_SB", "FILL", "BS_T", "D_L1_BS", "D_BS_TO", "D_BS_CMP",
             "D_RECOMB", "D_RC_L2", "R_TO_AP", "L1_Kr", "L1_Kc", "L2_Kr", "L2_Kc", "R_FIG", "TILT")
# =====================================================================

# Complex arithmetic (the injected field's quotient, the phase steps' product, abs, the mean and its angle) is the
# package's `cmul`, `cdiv`, `cabs`, `cmean`, `cangle` (`pymacos.design.mlmath`), which give MATLAB's last bit.  A
# matrix indexed by a mask is read in MATLAB's order (down the columns, `A(mask)`), which for numpy is the order of the
# transposed matrix.
_EPS = 2.220446049250313e-16                      # MATLAB's eps


def main(out_dir, *, figures=True, **overrides):
    """Run the example; write its files into `out_dir`; return `ws`, the variables MATLAB's script leaves.
    `overrides` replace values of PARAMS by name (an unknown name is a TypeError)."""
    for k in overrides:
        if k not in PARAMS:
            raise TypeError("example_bench_ifo.main() got an unexpected parameter %r" % k)
    Q = dict(PARAMS)
    Q.update(overrides)
    MODEL = Q["MODEL"]
    LAM = Q["LAM"]
    NFRAME = Q["NFRAME"]
    P = {k: Q[k] for k in _P_FIELDS}

    exdir = str(out_dir)
    os.makedirs(exdir, exist_ok=True)

    check_model_size(MODEL)                                   # MATLAB: macos.init refuses a bad model size
    session.macos(MODEL) if session.size() is None else session.restart(MODEL)

    # ---- build both arms with the Bench builder ------------------------
    bt, T, bs, det_leg = build_test_arm(P)
    br, R = build_ref_arm(P, bs, bt.elt(T["iRC"])["vpt"], det_leg)
    sys.stdout.write(sprintf('--- test arm ---\n'))
    bt.print_chain()
    sys.stdout.write(sprintf('--- ref arm ----\n'))
    br.print_chain()
    # glass-balance audit: equal in-glass path in both arms (compensation)
    sys.stdout.write(sprintf('glass path: test %.4f mm, ref %.4f mm (diff %.2g)\n',
            glass_path(bt), glass_path(br), glass_path(bt) - glass_path(br)))
    rx_test = os.path.join(exdir, 'ifo_test_arm.in')
    bt.emit(rx_test)
    rx_ref = os.path.join(exdir, 'ifo_ref_arm.in')
    br.emit(rx_ref)

    # input-parameter schematics for both arms
    if figures:
        for bb, title, name in (
                (bt, 'IFO test arm -- BS reflect -> compensator (2x) -> test optic -> BS transmit out',
                 'ifo_test_arm_params.png'),
                (br, 'IFO reference arm -- BS transmit -> PZT (phase shifter) -> BS internal-reflect out',
                 'ifo_ref_arm_params.png')):
            try:
                fs = bb.sketch(title=title)
                fs.savefig(os.path.join(exdir, name), dpi=150)
            except Exception as ME:
                print(sprintf('    %s skipped (%s)', name, str(ME)))

    # ---- apply the tilt part of the "unknown" (sphere is in the Rx) -----
    if P["TILT"] != 0:
        load_rx_(rx_test)
        psi0 = get_elt_psi_(T["iTO"])
        Rz = np.array([[cos(P["TILT"]), -sin(P["TILT"]), 0.0], [sin(P["TILT"]), cos(P["TILT"]), 0.0],
                       [0.0, 0.0, 1.0]])
        set_elt_psi_(T["iTO"], mtimes3(Rz, psi0))
        rx_testf = os.path.join(exdir, 'ifo_test_arm_fig.in')
        save_rx_(rx_testf)
    else:
        rx_testf = rx_test

    # beam radius at the test optic (physical scale for the truth fit)
    load_rx_(rx_testf)
    s = trace_(T["iTO"])
    info = get_ray_info_(s["nRays"])
    ok = info["ok_trace"] & info["ok_pass"]
    d = info["pos"][:, ok] - info["pos"][:, [0]]
    dch = info["dir"][:, 0] / norm3(info["dir"][:, 0])
    d = d - dch.reshape(3, 1) * rowtimes3(dch, d).reshape(1, -1)
    r_beam = mmax(np.sqrt(d[0] ** 2 + d[1] ** 2 + d[2] ** 2))[0]
    sys.stdout.write(sprintf('beam radius at test optic: %.2f mm\n', r_beam))

    # ---- reference-arm fields at the recomb plane, 7 PZT steps ---------
    load_rx_(rx_ref)
    pzt_psi = get_elt_psi_(R["iPZT"])
    pzt_vpt = get_elt_vpt_(R["iPZT"])
    Er = [None] * NFRAME
    for k in range(1, NFRAME + 1):
        load_rx_(rx_ref)
        dz = (k - (NFRAME + 1) / 2) * LAM / 8                 # lambda/8 -> pi/2 double-pass
        set_elt_vpt_(R["iPZT"], pzt_vpt + dz * pzt_psi)
        Er[k - 1] = complex_field_(R["iRC"])
    # self-check: realized phase step between consecutive frames
    msk0 = cabs(Er[3]) > 0.1 * mmax(cabs(Er[3]).reshape(-1, order='F'))[0]
    step = np.zeros(NFRAME - 1)
    for k in range(1, NFRAME):
        q = cmul(cmask(Er[k], msk0), np.conj(cmask(Er[k - 1], msk0)))
        step[k - 1] = cangle(cmean(q))
    sys.stdout.write(sprintf('realized PZT phase steps (want |step| = pi/2 = 1.571): %s rad\n', mat2str(np.abs(step), 4)))

    # ---- test-arm field at the recomb plane ----------------------------
    load_rx_(rx_testf)
    Et = complex_field_(T["iRC"])
    msk = cabs(Et) > 0.1 * mmax(cabs(Et).reshape(-1, order='F'))[0]

    # ---- interferograms: complex add at Recomb, propagate to detector --
    #  Probe whether the recomb-plane injection reaches the detector (a
    #  pure phase mask must change the detector field).
    load_rx_(rx_testf)
    E0 = complex_field_(T["iDET"])
    load_rx_(rx_testf)
    complex_field_(T["iRC"])
    # exp(1i*ones(size(Et))): exp(0) is 1, so the mask is cos(1) + i sin(1) in every pixel
    apodize_complex_(T["iRC"], np.full(Et.shape, complex(cos(1.0), sin(1.0))))
    E1 = complex_field_(T["iDET"], reset_trace=False)
    inject_works = bool(mmax(cabs(E1.reshape(-1, order='F') - E0.reshape(-1, order='F')))[0]
                        > 1e-6 * mmax(cabs(E0).reshape(-1, order='F'))[0])
    sys.stdout.write(sprintf('recomb-plane injection %s\n', ternstr(
        inject_works, 'ACTIVE: complex add at the BS, then propagate',
        'inert under geometric propagation -> superposing at the detector (equal by linearity)')))

    I = [None] * NFRAME
    extra = {}
    if inject_works:
        for k in range(1, NFRAME + 1):
            load_rx_(rx_testf)
            Etk = complex_field_(T["iRC"])
            M = np.ones(Etk.shape, dtype=complex)
            M.T[msk.T] = 1 + cdiv(cmask(Er[k - 1], msk), cmask(Etk, msk))
            apodize_complex_(T["iRC"], M)
            Ed = complex_field_(T["iDET"], reset_trace=False)
            I[k - 1] = cabs(Ed) ** 2
        extra = {'Etk': Etk, 'M': M, 'Ed': Ed}
    else:
        load_rx_(rx_testf)
        Etd = complex_field_(T["iDET"])
        for k in range(1, NFRAME + 1):
            load_rx_(rx_ref)
            dz = (k - (NFRAME + 1) / 2) * LAM / 8
            set_elt_vpt_(R["iPZT"], pzt_vpt + dz * pzt_psi)
            Erd = complex_field_(R["iDET"])
            I[k - 1] = cabs(Etd + Erd) ** 2
        extra = {'Etd': Etd, 'Erd': Erd}

    # fringe visibility in the pupil
    Imax = elmax(I)                         # max(cat(3, I{:}), [], 3)
    Imin = elmin(I)
    vis = (cmask(Imax, msk) - cmask(Imin, msk)) / vmax_(cmask(Imax, msk) + cmask(Imin, msk), _EPS)
    sys.stdout.write(sprintf('fringe visibility (median in pupil): %.3f\n', median_odd(vis)))

    # ---- PSI processing ------------------------------------------------
    phi7 = psi_degroot7(I)                  # primary (windowed, 7-frame)
    phi5 = psi_hariharan5(I[1:6])           # comparison (5-frame)
    # angle(exp(1i*x)) with exp(0) = 1: atan2(sin x, cos x)
    xdiff = phi7 - phi5
    dphi = atan2(sin(xdiff), cos(xdiff))
    sys.stdout.write(sprintf('deGroot-7 vs Hariharan-5 agreement: %.3g rad rms (in pupil)\n', mstd(cmask(dphi, msk))))

    # surface height: OPD = 2 h  ->  h = phi * lam / (4 pi).  The injected
    # truth keeps phi within one branch of the arctangent, so no 2-D
    # unwrapping is needed (see the R_FIG/TILT sizing note above).
    h = phi7 * LAM / (4 * math.pi)          # mm (surface height, single pass)

    # ---- fit the truth model in test-optic coordinates -----------------
    #  basis {1, X, Y, X^2+Y^2}; pixel -> mm scale from the measured pupil
    #  radius (pixels) vs the traced beam radius at the test optic (mm).
    N = h.shape[0]
    xx, yy = np.meshgrid(np.arange(1, N + 1, dtype=float), np.arange(1, N + 1, dtype=float))
    nmsk = int(np.count_nonzero(msk))
    cx = msum(cmask(xx, msk)) / nmsk
    cy = msum(cmask(yy, msk)) / nmsk
    r_pix = mmax(np.sqrt((cmask(xx, msk) - cx) ** 2 + (cmask(yy, msk) - cy) ** 2))[0]
    sc = r_beam / r_pix                     # mm per pixel, at the test optic
    X = (xx - cx) * sc
    Y = (yy - cy) * sc
    R2 = X ** 2 + Y ** 2
    A = np.column_stack([np.ones(nmsk), cmask(X, msk), cmask(Y, msk), cmask(R2, msk)])
    c = lsq(A, cmask(h, msk))
    h_res = cmask(h, msk) - mtimes(A, c)
    R_hat = 1 / (2 * c[3])                  # h = r^2/(2R)  ->  R = 1/(2 c4)
    tilt_hat = hypot(c[1], c[2])            # surface tilt magnitude
    sys.stdout.write(sprintf('\n=== recovered test-optic figure (deGroot-7) ===\n'))
    sys.stdout.write(sprintf('  sphere radius: |R_hat| = %.4g mm   (truth |R| = %.4g; %.2f%% error)\n',
            abs(R_hat), abs(P["R_FIG"]), 100 * abs((abs(R_hat) - abs(P["R_FIG"])) / abs(P["R_FIG"]))))
    sys.stdout.write(sprintf('  tilt term: %.4g rad   (injected %.4g -- null check, expect ~0)\n', tilt_hat, P["TILT"]))
    sys.stdout.write(sprintf('  post-fit residual: %.3g nm rms surface (%.3g waves)\n', 1e6 * mstd(h_res), mstd(h_res) / LAM))

    out = {'params': P, 'lambda': LAM, 'r_beam': r_beam, 'visibility': median_odd(vis), 'steps': step,
           'R_hat': R_hat, 'tilt_hat': tilt_hat, 'resid_nm': 1e6 * mstd(h_res), 'inject_works': inject_works,
           'rx_test': rx_testf, 'rx_ref': rx_ref}

    # ---- figures -------------------------------------------------------
    # MATLAB makes these four maps inside its figure code; here they are made before it, so that `ws` is the same
    # with and without figures
    pw = np.full((N, N), np.nan)
    pw.T[msk.T] = cmask(phi7, msk)
    hm = np.full((N, N), np.nan)
    hm.T[msk.T] = 1e6 * (cmask(h, msk) - c[0])
    hf = np.full((N, N), np.nan)
    hf.T[msk.T] = 1e6 * (mtimes(A, c) - c[0])
    rmap = np.full((N, N), np.nan)
    rmap.T[msk.T] = 1e6 * h_res
    if figures:
        try:
            import matplotlib
            matplotlib.use('Agg')
            import matplotlib.pyplot as plt
            f1 = plt.figure(figsize=(1500 / 96, 500 / 96), facecolor='w')
            for i, (img, ttl) in enumerate(((I[3], r'interferogram, frame 4 ($\delta$ = 0)'),
                                            (pw, 'recovered phase (deGroot-7, wrapped, rad)'),
                                            (hm, 'recovered surface, piston removed (nm)'))):
                ax = f1.add_subplot(1, 3, i + 1)
                im = ax.imshow(np.ma.masked_invalid(img), aspect='equal', interpolation='nearest')
                f1.colorbar(im, ax=ax)
                ax.set_title(ttl, fontsize=9)
            f1.savefig(os.path.join(exdir, 'ifo_frames_and_phase.png'), dpi=150)
            plt.close(f1)
            f2 = plt.figure(figsize=(1200 / 96, 500 / 96), facecolor='w')
            for i, (img, ttl) in enumerate(((hf, 'fitted truth model: tilt + sphere (nm)'),
                                            (rmap, sprintf('residual after truth fit: %.2g nm rms',
                                                           1e6 * mstd(h_res))))):
                ax = f2.add_subplot(1, 2, i + 1)
                im = ax.imshow(np.ma.masked_invalid(img), aspect='equal', interpolation='nearest')
                f2.colorbar(im, ax=ax)
                ax.set_title(ttl, fontsize=9)
            f2.savefig(os.path.join(exdir, 'ifo_surface_recovery.png'), dpi=150)
            plt.close(f2)
        except Exception as ME:
            print(sprintf('    figures skipped (%s)', str(ME)))

    save_(os.path.join(exdir, 'bench_ifo.json'), out)
    sys.stdout.write(sprintf('\nDONE.  Interferometer example artifacts in %s\n', exdir))

    ws = {'exdir': exdir, 'MODEL': MODEL, 'P': P, 'LAM': LAM, 'NFRAME': NFRAME, 'bt': bt, 'T': T, 'bs': bs,
          'det_leg': det_leg, 'br': br, 'R': R, 'rx_test': rx_test, 'rx_ref': rx_ref, 'rx_testf': rx_testf,
          's': s, 'info': info, 'ok': ok, 'd': d, 'dch': dch, 'r_beam': r_beam, 'pzt_psi': pzt_psi,
          'pzt_vpt': pzt_vpt, 'Er': Er, 'dz': dz, 'msk0': msk0, 'step': step, 'k': NFRAME, 'q': q, 'Et': Et,
          'msk': msk, 'E0': E0, 'E1': E1, 'inject_works': inject_works, 'I': I, 'Imax': Imax, 'Imin': Imin,
          'vis': vis, 'phi7': phi7, 'phi5': phi5, 'dphi': dphi, 'h': h, 'N': N, 'xx': xx, 'yy': yy, 'cx': cx,
          'cy': cy, 'r_pix': r_pix, 'sc': sc, 'X': X, 'Y': Y, 'R2': R2, 'A': A, 'c': c, 'h_res': h_res,
          'R_hat': R_hat, 'tilt_hat': tilt_hat, 'out': out, 'pw': pw, 'hm': hm, 'hf': hf, 'rmap': rmap}
    if P["TILT"] != 0:
        ws.update({'psi0': psi0, 'Rz': Rz})
    ws.update(extra)
    return ws


# ===================================================================
#  LOCAL FUNCTIONS
# ===================================================================
def build_test_arm(P):
    """BUILD_TEST_ARM  Probe leg: BS reflect -> compensator (down) -> test
    optic -> compensator (up) -> BS transmit, then the output train.
    Returns the shared BS token and the detector leg length so the
    reference arm lands on the SAME planes."""
    b = common_front(P, 'ifo_test')
    _, bs = b.add_bs_reflect(P["D_L1_BS"], [0, -1, 0], thickness=P["BS_T"], n=P["N_GLASS"])
    cmp_ = b.plate(P["D_BS_CMP"], bs["psi"], thickness=P["BS_T"], n=P["N_GLASS"], name='Comp')
    b.add_bs_transmit(cmp_, tag='d')                          # down toward the test optic
    ix = {}
    ix["iTO"] = b.add_mirror(P["D_BS_TO"] - P["D_BS_CMP"] - P["BS_T"], name='TestOptic', aprad=P["R_TO_AP"],
                             Kr=P["R_FIG"])
    b.add_bs_transmit(cmp_, tag='u')                          # back up through the comp
    b.add_bs_transmit(bs, tag='o')                            # out through the BS
    ix["iRC"] = b.add_reference(P["D_RECOMB"], 'Recomb')
    ox, det_leg = output_train(b, P, ix["iTO"], None)
    ix = merge_ix(ix, ox)
    return b, ix, bs, det_leg


def build_ref_arm(P, bs, rc_vpt, det_leg):
    """BUILD_REF_ARM  Reference leg: transmit through the SAME plate (shared
    token), PZT retro symmetric to the test optic, internal-reflect
    return off the coating into the output port, recombine on the SAME
    plane as the test arm, then the same output train to the same
    detector plane."""
    b = common_front(P, 'ifo_ref')
    b.add_bs_transmit(bs, tag='f')                            # straight through, +x
    ix = {}
    ix["iPZT"] = b.add_mirror(P["D_BS_TO"], name='PZT')       # retro phase shifter
    b.add_bs_reflect_return(bs)                               # coating reflect -> +y out
    d_rc = dot3(rc_vpt - b.pos, b.dir)                        # land on the test arm's plane
    if not d_rc > 0:
        raise DesignError("", 'ref arm: recomb plane is behind the return beam')
    ix["iRC"] = b.add_reference(d_rc, 'Recomb')
    ox, _ = output_train(b, P, None, det_leg)
    ix = merge_ix(ix, ox)
    return b, ix


def common_front(P, name):
    """COMMON_FRONT  Shared source + baffle + collimator (identical in both
    arms; identical source grid => pixel-registered fields)."""
    AP = 2 * atan(P["R_BAFFLE"] / P["D_SB"]) * P["FILL"]
    b = Bench(name, aperture=AP, ngridpts=63)
    b.add_baffle(P["D_SB"], P["R_BAFFLE"])
    L1 = b.add_lens(P["F1"] - P["D_SB"], P["F1"], P["D_LENS"], mode='collimate', n=P["N_GLASS"], name='L1')
    b.elt(L1["i_pow"])["Kr"] = P["L1_Kr"]
    b.elt(L1["i_pow"])["Kc"] = P["L1_Kc"]
    return b


def output_train(b, P, conj_elt, det_leg):
    """OUTPUT_TRAIN  Recomb -> L2 -> focal mask -> detector.  If CONJ_ELT is
    given (test arm), the detector leg is computed so the detector is
    CONJUGATE to that element through L2 (thin lens); the returned
    det_leg is then reused verbatim by the reference arm so both
    prescriptions share the detector plane."""
    L2 = b.add_lens(P["D_RC_L2"], P["F2"], P["D_LENS"], mode='focus', n=P["N_GLASS"], name='L2')
    b.elt(L2["i_pow"])["Kr"] = P["L2_Kr"]
    b.elt(L2["i_pow"])["Kc"] = P["L2_Kc"]
    ix = {}
    ix["iMASK"] = b.add_reference(P["F2"] - L2["thickness"], 'FocalMask')
    if conj_elt is not None:
        s_o = b.elt(L2["i_pow"])["s"] - b.elt(conj_elt)["s"]
        s_i = 1 / (1 / P["F2"] - 1 / s_o)
        det_leg = s_i - (b.elt(ix["iMASK"])["s"] - b.elt(L2["i_pow"])["s"])
    ix["iDET"] = b.add_detector(det_leg, 'Detector')
    return ix, det_leg


def glass_path(b):
    """GLASS_PATH  Total chief path spent inside glass (legs whose PRECEDING
    element left the ray in a medium with index > 1)."""
    g = 0.0
    prev_s = 0.0
    n_now = 1.0
    for k in range(1, len(b.E) + 1):
        leg = b.elt(k)["s"] - prev_s
        prev_s = b.elt(k)["s"]
        if n_now > 1:
            g = g + leg
        n_now = b.elt(k)["indref"]
    return g


def merge_ix(a, b):
    for f in b:
        a[f] = b[f]
    return a


def psi_degroot7(I):
    """PSI_DEGROOT7  de Groot windowed 7-frame PSI, pi/2 steps, triangular
    window w = [1 2 3 4 3 2 1] (Appl. Opt. 34, 4723 (1995)).  With
    theta_k = (k-4)*pi/2:  sum(w I sin) = -8 b sin(phi),
    sum(w I cos) = 8 b cos(phi)  (exact; the window kills the DC term)."""
    w = [1, 2, 3, 4, 3, 2, 1]
    th = [(k - 4) * math.pi / 2 for k in range(1, 8)]
    num = np.zeros(I[0].shape)
    den = np.zeros(I[0].shape)
    for k in range(7):
        num = num + w[k] * I[k] * sin(th[k])
        den = den + w[k] * I[k] * cos(th[k])
    phi = atan2(-num, den)
    return phi


def psi_hariharan5(I):
    """PSI_HARIHARAN5  Hariharan/Schwider 5-frame PSI, pi/2 steps
    (frames at -pi..pi):  tan(phi) = 2(I2-I4) / (2 I3 - I1 - I5)."""
    phi = atan2(2 * (I[1] - I[3]), 2 * I[2] - I[0] - I[4])
    return phi


def ternstr(c, a, b):
    return a if c else b


# ---- small helpers for MATLAB's indexing and complex numbers -------------------------------------------------------
def cmask(A, mask):
    """MATLAB's `A(mask)`: the elements under the mask, down the columns first, as a vector."""
    return A.T[mask.T]


def vmax_(x, c):
    """MATLAB's `max(x, c)` of an array and a number: the larger, and `c` where `x` is NaN."""
    return np.where(x > c, x, c)


def elmax(frames):
    """MATLAB's `max(cat(3, F{:}), [], 3)`: the largest of each pixel over the frames, a NaN skipped."""
    r = frames[0]
    for f in frames[1:]:
        r = np.where(np.isnan(r) | (f > r), f, r)
    return r


def elmin(frames):
    """MATLAB's `min(cat(3, F{:}), [], 3)`."""
    r = frames[0]
    for f in frames[1:]:
        r = np.where(np.isnan(r) | (f < r), f, r)
    return r


def median_odd(x):
    """MATLAB's `median` of a vector of an ODD count (3001 here: the pupil's pixels): the middle value of the sorted
    numbers.  An even count would be the mean of the two middle values, a rule not coded here: it is refused, so a
    change of the mask cannot silently change the rule."""
    x = np.asarray(x, dtype=float).reshape(-1)
    if np.mod(x.size, 2) != 1:
        raise DesignError("", sprintf('median of an even count (%d) is not coded', x.size))
    return float(np.sort(x)[x.size // 2])


# ---- the engine's calls the example makes (MATLAB: macos.load_rx, macos.complex_field, ...) -------------------------
def load_rx_(rx_path):
    """macos.load_rx: the binding's `load` adds the '.in' that MATLAB's wrapper takes off."""
    if not os.path.exists(rx_path):
        raise DesignError("macos:load_rx:notFound", sprintf("Rx file not found: %s", rx_path))
    with session.quiet():
        return session.engine().load(rx_path)


def save_rx_(rx_path):
    with session.quiet():
        session.engine().save(rx_path)


def trace_(srf):
    """macos.trace: `nRays` and `rmsWFE` of the trace to element `srf`."""
    with session.quiet():
        rms, n_rays, _n_pts = session.engine().trace_rays(int(srf))
    return {"nRays": int(n_rays), "rmsWFE": float(rms)}


def get_ray_info_(n_rays):
    """macos.get_ray_info: `pos`, `dir` (3, n), `opl` (n,), `ok_trace`, `ok_pass` (n,) bool."""
    with session.quiet():
        pos, dr, opl, ok_trace, ok_pass = session.engine().getRayInfo(int(n_rays))
    return {"pos": np.asarray(pos, dtype=float).reshape(3, -1), "dir": np.asarray(dr, dtype=float).reshape(3, -1),
            "opl": np.asarray(opl, dtype=float).reshape(-1), "ok_trace": np.asarray(ok_trace, dtype=bool).reshape(-1),
            "ok_pass": np.asarray(ok_pass, dtype=bool).reshape(-1)}


def get_elt_psi_(k):
    with session.quiet():
        return np.asarray(session.engine().elt_psi(int(k)), dtype=float).reshape(-1)


def set_elt_psi_(k, v):
    with session.quiet():
        session.engine().elt_psi(int(k), np.asfortranarray(np.asarray(v, dtype=float).reshape(3, 1)))


def get_elt_vpt_(k):
    with session.quiet():
        return np.asarray(session.engine().elt_vpt(int(k)), dtype=float).reshape(-1)


def set_elt_vpt_(k, v):
    with session.quiet():
        session.engine().elt_vpt(int(k), np.asfortranarray(np.asarray(v, dtype=float).reshape(3, 1)))


def complex_field_(srf, reset_trace=True):
    with session.quiet():
        return np.asarray(session.engine().complex_field(int(srf), reset_trace=bool(reset_trace)), dtype=complex)


def apodize_complex_(srf, mask):
    with session.quiet():
        session.engine().apodize_complex(int(srf), np.asarray(mask, dtype=complex))


def plain_(x):
    """The output made plain for JSON: a dict of plain values, an array a list."""
    if isinstance(x, dict):
        return {k: plain_(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [plain_(v) for v in x]
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, (np.bool_, np.integer, np.floating)):
        return x.item()
    return x


def save_(path, out):
    """MATLAB's save(..., 'out'): here the JSON file of the output (NaN and Infinity as Python's json writes them)."""
    import json
    with open(path, 'w', encoding='utf-8') as fh:
        json.dump(plain_(out), fh)


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description='Twyman-Green interferometer with phase-shifted frames and a surface fit.')
    ap.add_argument('--out', required=True, help='folder for the decks, the output and the figures (new or empty)')
    ap.add_argument('--no-figures', action='store_true', help='do not draw the figures')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('example_bench_ifo: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    os.makedirs(a.out, exist_ok=True)
    main(a.out, figures=not a.no_figures)
