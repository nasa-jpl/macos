"""example_bench_layout.py  (templates/40_benches/ -- a worked example of the bench class)
=====================================================================
 MACOS DESIGN LAYER -- LAYING OUT AND OPTIMIZING AN OPTICAL BENCH
=====================================================================
 A generic folded-bench worked example: build a complete test-bench
 train SEQUENTIALLY with the pymacos.design.bench.Bench add-optic utilities,
 then optimize it in three physically-staged steps.  The bench is the
 classic surface-gauge / interferometer test-arm topology:

   point source -> baffle (pupil stop) -> L1 (collimating singlet)
     -> beam-splitter REFLECT -> DM (test mirror, retro)
     -> beam-splitter TRANSMIT (through the tilted plate, real
     walk-off) -> Fold1 -> Fold2 -> L2 (imaging singlet)
     -> focal-mask Reference (internal focus) -> Detector at the
     DM-PUPIL IMAGE.

 Everything is laid out in the X-Y plane with REAL angles of
 incidence -- a folded 3-D bench, not an unfolded paraxial stack.
 The Bench builder tracks the chief ray analytically (mirror turns,
 Snell refraction through the BS plate) so every element is emitted
 already centered on the beam.

 THE THREE STAGES (why staged: each conjugate condition lives on its
 own plane, and a single wavefront solve at the detector could trade
 them against each other -- e.g. mis-collimate at the DM and hide it
 at focus, which is fatal for a surface gauge):

   Stage A  COLLIMATE AT THE DM.  Solve L1 (Kr,Kc) to minimize the
            ray-direction spread vs the chief at the DM.  A geometric
            cost -- a WFE cost is gamed by the reference sphere
            absorbing defocus (the optimizer runs to a flat lens).
            The result is then READ by its wavefront with
            beam_focus: the defocus in waves at the beam's
            edge and the wavefront against a PLANE wave, both by
            least squares over the beam, which no reference sphere
            can absorb.  (This stage makes its own lens, so it can
            change the lens's shape.  A BOUGHT lens cannot be
            changed: slide it instead, with
            place_collimated, which is what an alignment
            does.  A lens placed from its focal length alone is at
            its paraxial focus, where a real beam is not collimated.)
   Stage B  FOCUS AT THE MASK.  Freeze L1, solve L2 (Kr,Kc) to
            minimize the TRANSVERSE ray spot on the flat mask plane.
   Stage C  DETECTOR AT THE DM-PUPIL IMAGE.  The detector must be
            CONJUGATE to the DM so DM surface detail maps sharply.
            Seeded by the thin-lens conjugate, then trimmed with the
            engine using the classic conjugate test: TILT the DM a
            little -- at the DM's image plane the beam does NOT
            translate (tilt at a pupil changes only angle).  Minimize
            the tilt-induced chief displacement over detector
            position.

 Conventions baked in (engine-verified; see the Bench help):
 collimator = flat front / powered back, Kr=+(n-1)f; imager = powered
 front, Kr=-(n-1)f with psi=+chief; point-source Aperture = FULL cone
 angle in RADIANS; every Rx ends with the nOutCord/Tout terminator.

 Run:  $ python example_bench_layout.py --out DIR [--no-figures]
 (DIR is created and must be new or empty; the decks, the output
 bench_layout.json and the figures are written there, nothing beside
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
from pymacos.design.beam import beam_focus  # noqa: E402
from pymacos.design.bench import Bench  # noqa: E402
from pymacos.design.errors import DesignError  # noqa: E402
from pymacos.design.mlab import mmean  # noqa: E402
from pymacos.design.mlfminbnd import fminbnd  # noqa: E402
from pymacos.design.mlmath import acos, atan, cos, sin  # noqa: E402
from pymacos.design.mltext import mat2str, mmax, sprintf  # noqa: E402
from pymacos.design.neldermead import fminsearch  # noqa: E402
from pymacos.design.system import check_model_size  # noqa: E402
from pymacos.design.telescope.mlinalg import dot3, mtimes3, norm3, rowtimes3  # noqa: E402

# ====================  USER DESIGN CHOICES  ==========================
PARAMS = {
    "MODEL": 256,
    # ---- bench parameters (all lengths mm; edit and re-run) ------------
    "F1": 500,          # L1 collimator EFL
    "F2": 250,          # L2 imager EFL
    "D_LENS": 60,       # lens clear diameter
    "N_GLASS": 1.5,
    "R_BAFFLE": 12.5,   # pupil-stop radius -> collimated beam ~ 2*R*F1/D_SB
    "D_SB": 250,        # source -> baffle
    "FILL": 0.95,       # source cone fill of the baffle (<1: no vignetting)
    "BS_T": 8,          # beam-splitter plate thickness
    "D_L1_BS": 150,     # L1 powered surface -> BS
    "D_BS_DM": 250,     # BS -> DM
    "D_BS_F1": 300,     # BS back face -> Fold1
    "D_F1_F2": 300,     # Fold1 -> Fold2
    "D_F2_L2": 200,     # Fold2 -> L2 powered surface
    "DM_TILT": 2e-4,    # Stage-C probe tilt (rad)
}
# =====================================================================


def main(out_dir, *, figures=True, **overrides):
    """Run the example; write its files into `out_dir`; return `ws`, the variables MATLAB's script leaves.
    `overrides` replace values of PARAMS by name (an unknown name is a TypeError)."""
    for k in overrides:
        if k not in PARAMS:
            raise TypeError("example_bench_layout.main() got an unexpected parameter %r" % k)
    P = dict(PARAMS)
    P.update(overrides)
    MODEL = P["MODEL"]
    F1 = P["F1"]
    F2 = P["F2"]
    D_LENS = P["D_LENS"]
    N_GLASS = P["N_GLASS"]
    R_BAFFLE = P["R_BAFFLE"]
    D_SB = P["D_SB"]
    FILL = P["FILL"]
    BS_T = P["BS_T"]
    D_L1_BS = P["D_L1_BS"]
    D_BS_DM = P["D_BS_DM"]
    D_BS_F1 = P["D_BS_F1"]
    D_F1_F2 = P["D_F1_F2"]
    D_F2_L2 = P["D_F2_L2"]
    DM_TILT = P["DM_TILT"]

    exdir = str(out_dir)
    os.makedirs(exdir, exist_ok=True)

    check_model_size(MODEL)                                   # MATLAB: macos.init refuses a bad model size
    session.macos(MODEL) if session.size() is None else session.restart(MODEL)

    # ---- build the bench sequentially ----------------------------------
    AP = 2 * atan(R_BAFFLE / D_SB) * FILL         # full cone angle (rad), fills FILL of stop
    b = Bench('bench_layout', aperture=AP, ngridpts=63)

    iBAF = b.add_baffle(D_SB, R_BAFFLE)
    L1s = b.add_lens(F1 - D_SB, F1, D_LENS, mode='collimate', n=N_GLASS, name='L1')
    _, bs = b.add_bs_reflect(D_L1_BS, [0, -1, 0], thickness=BS_T, n=N_GLASS)
    iDM = b.add_mirror(D_BS_DM, name='DM', aprad=30)          # retro test mirror
    b.add_bs_transmit(bs)
    b.add_fold(D_BS_F1, [1, 0, 0], name='Fold1')
    b.add_fold(D_F1_F2, [0, -1, 0], name='Fold2')
    L2s = b.add_lens(D_F2_L2, F2, D_LENS, mode='focus', n=N_GLASS, name='L2')
    iMASK = b.add_reference(F2 - L2s["thickness"], 'FocalMask')

    # detector seed: thin-lens conjugate of the DM through L2
    s_o = b.elt(L2s["i_pow"])["s"] - b.elt(iDM)["s"]          # DM -> L2 chief path
    s_i = 1 / (1 / F2 - 1 / s_o)                              # L2 -> pupil image
    iDET = b.add_detector(s_i - (b.elt(iMASK)["s"] - b.elt(L2s["i_pow"])["s"]), 'Detector')
    mag = s_i / s_o                                           # pupil-image magnification
    b.print_chain()

    rx_seed = os.path.join(exdir, 'bench_layout_seed.in')
    b.emit(rx_seed)
    sys.stdout.write(sprintf('seed prescription: %s\n', rx_seed))

    # ---- input-parameter schematic (what a user must specify) ----------
    #  Every leg is labeled with the parameter that set it; unlabeled legs
    #  are derived (lens thicknesses, the plate crossing, conjugates).
    leg_labels = ['D_SB',              # 1  Baffle
                  '',                  # 2  L1flat (F1 - D_SB - t, derived)
                  '(L1 thickness)',    # 3  L1pow
                  'D_L1_BS',           # 4  BSrefl
                  'D_BS_DM',           # 5  DM
                  '(retro to BS)',     # 6  BStxf
                  '(thru BS_T)',       # 7  BStxb
                  'D_BS_F1',           # 8  Fold1
                  'D_F1_F2',           # 9  Fold2
                  'D_F2_L2',           # 10 L2pow
                  '(L2 thickness)',    # 11 L2flat
                  'F2 - t (focus)',    # 12 FocalMask
                  's_i (conjugate)']   # 13 Detector
    png0 = os.path.join(exdir, 'bench_layout_params.png')
    if figures:
        try:
            fsk = b.sketch(labels=leg_labels, title='bench_layout inputs -- legs = add_* DIST args (mm); '
                                                    'source cone + stop set the pupil')
            fsk.set_size_inches(1500 / 96, 1000 / 96)
            fsk.savefig(png0, dpi=150)
            sys.stdout.write(sprintf('parameter schematic: %s\n', png0))
        except Exception as ME:
            print(sprintf('    parameter schematic skipped (%s)', str(ME)))

    # ---- verify: load, trace, builder-vs-engine chief agreement --------
    load_rx_(rx_seed)
    nE = num_elt_()
    if not nE == len(b.E):
        raise DesignError("", sprintf('engine read %d elements, builder has %d', nE, len(b.E)))
    s1 = trace_(1)
    sN = trace_(nE)
    sys.stdout.write(sprintf('rays: %d at baffle, %d at detector\n', s1["nRays"], sN["nRays"]))
    if not sN["nRays"] == s1["nRays"]:
        raise DesignError("", sprintf('vignetting: %d rays lost past the baffle', s1["nRays"] - sN["nRays"]))
    dchief = np.zeros(nE)
    for k in range(1, nE + 1):
        sk = trace_(k)
        info = get_ray_info_(sk["nRays"])
        dchief[k - 1] = norm3(info["pos"][:, 0] - b.elt(k)["vpt"])
    sys.stdout.write(sprintf("builder-vs-engine chief agreement: max %.3g mm\n", mmax(dchief)[0]))
    if not mmax(dchief)[0] < 1e-6:
        raise DesignError("", 'chief-ray model disagrees with the engine')

    out = {'params': {'F1': F1, 'F2': F2, 'AP': AP, 'mag_seed': mag},
           'rx_seed': rx_seed, 'nrays': sN["nRays"], 'chief_err': mmax(dchief)[0]}

    # ---- Stage A: collimate at the DM (solve L1) -----------------------
    sys.stdout.write(sprintf('\n=== Stage A: collimate at DM (elt %d), solve L1 ===\n', iDM))
    c0 = eval_at(rx_seed, lambda: collimation_cost(iDM))
    out['L1_Kr'], out['L1_Kc'] = optimize_conic(rx_seed, L1s["i_pow"], lambda: collimation_cost(iDM))
    rxA = os.path.join(exdir, 'bench_layout_stageA.in')
    save_rx_(rxA)
    cA = eval_at(rxA, lambda: collimation_cost(iDM))
    sys.stdout.write(sprintf('  L1: Kr %.6g -> %.6g, Kc %.3g -> %.4g;  ray spread %.3g -> %.3g mrad rms\n',
            L1s["Kr"], out['L1_Kr'], L1s["Kc"], out['L1_Kc'], 1e3 * math.sqrt(c0), 1e3 * math.sqrt(cA)))
    # The same beam by its WAVEFRONT (beam_focus): the defocus in waves at the beam's edge, and the wavefront
    # against a plane wave with its focus left in.  Both are least-squares fits over the beam, so no reference sphere
    # can take the defocus up.  A beam is collimated when its defocus is within a quarter wave.
    bf0 = eval_at(rx_seed, lambda: beam_focus(iDM, b.wavelen))
    bfA = eval_at(rxA, lambda: beam_focus(iDM, b.wavelen))
    out['dm_focus_seed'] = bf0
    out['dm_focus'] = bfA
    sys.stdout.write(sprintf("  at the DM, by the wavefront: defocus %+.3f -> %+.3f wave at the beam's edge (%.1f mm);  "
            "%.4f -> %.4f wave rms (%.3f -> %.3f PV) against a plane wave;  collimated: %s\n",
            bf0["defocus"], bfA["defocus"], bfA["radius"], bf0["rms"], bfA["rms"], bf0["pv"], bfA["pv"],
            mat2str(bfA["collimated"])))

    # ---- Stage B: focus at the mask (solve L2, L1 frozen) --------------
    sys.stdout.write(sprintf('\n=== Stage B: focus at mask (elt %d), solve L2 ===\n', iMASK))
    f0 = eval_at(rxA, lambda: spot_cost(iMASK))
    out['L2_Kr'], out['L2_Kc'] = optimize_conic(rxA, L2s["i_pow"], lambda: spot_cost(iMASK))
    rxB = os.path.join(exdir, 'bench_layout_stageB.in')
    save_rx_(rxB)
    fB = eval_at(rxB, lambda: spot_cost(iMASK))
    sys.stdout.write(sprintf('  L2: Kr %.6g -> %.6g, Kc %.3g -> %.4g;  focus spot %.3g -> %.3g um rms\n',
            L2s["Kr"], out['L2_Kr'], L2s["Kc"], out['L2_Kc'], 1e3 * f0, 1e3 * fB))

    # ---- Stage C: detector at the DM-pupil image -----------------------
    #  Tilt the DM; at the DM's conjugate the beam does not translate.
    sys.stdout.write(sprintf('\n=== Stage C: detector at the DM pupil image ===\n'))
    load_rx_(rxB)
    psi0 = get_elt_psi_(iDM)
    Rz = np.array([[cos(DM_TILT), -sin(DM_TILT), 0.0], [sin(DM_TILT), cos(DM_TILT), 0.0], [0.0, 0.0, 1.0]])
    psi_t = mtimes3(Rz, psi0)
    vdet0 = b.elt(iDET)["vpt"].copy()
    cdet = b.dir.copy()                                       # chief direction at the detector

    def shift(dz):
        return tilt_shift(rxB, iDM, psi_t, iDET, vdet0, cdet, dz)
    sh0 = shift(0.0)
    dz = fminbnd(shift, -0.6 * s_i, 0.6 * s_i, tolx=1e-3)[0]
    shN = shift(dz)
    sys.stdout.write(sprintf('  thin-lens seed off by %.3f mm; tilt-induced beam shift %.3g -> %.3g um\n',
            dz, 1e3 * sh0, 1e3 * shN))

    # final prescription: stage-B conics + trimmed detector, DM untouched
    load_rx_(rxB)
    set_elt_vpt_(iDET, vdet0 + dz * cdet)
    rx_opt = os.path.join(exdir, 'bench_layout_opt.in')
    save_rx_(rx_opt)
    out['rx_opt'] = rx_opt
    out['det_trim_mm'] = dz

    # pupil-image size check vs the thin-lens magnification
    load_rx_(rx_opt)
    sD = trace_(iDET)
    info = get_ray_info_(sD["nRays"])
    ok = info["ok_trace"] & info["ok_pass"]
    d = info["pos"][:, ok] - info["pos"][:, [0]]
    d = d - cdet.reshape(3, 1) * rowtimes3(cdet, d).reshape(1, -1)
    r_img = mmax(np.sqrt(d[0] ** 2 + d[1] ** 2 + d[2] ** 2))[0]
    sB = trace_(iDM)
    infoB = get_ray_info_(sB["nRays"])
    okB = infoB["ok_trace"] & infoB["ok_pass"]
    dB = infoB["pos"][:, okB] - infoB["pos"][:, [0]]
    r_dm = mmax(np.sqrt(dB[0] ** 2 + dB[1] ** 2 + dB[2] ** 2))[0]
    out['r_pupil_dm'] = r_dm
    out['r_pupil_img'] = r_img
    out['mag_engine'] = r_img / r_dm
    sys.stdout.write(sprintf('  pupil: %.2f mm radius at DM -> %.2f mm at detector (mag %.3f, thin-lens %.3f)\n',
            r_dm, r_img, r_img / r_dm, mag))

    # ---- render + save -------------------------------------------------
    load_rx_(rx_opt)
    modify_()                                                 # dirty the trace so ray_hist populates
    trace_(num_elt_())
    png1 = os.path.join(exdir, 'bench_layout_view_rx.png')
    png2 = os.path.join(exdir, 'bench_layout_view_std.png')
    if figures:
        try:
            from pymacos.view import view_rx, view_std
            with session.quiet():                             # the engine prints while it traces
                f1 = view_rx(show='beam', bundle='rings', nrings=3, nspokes=12, bodies='solid',
                             view=(0.0, 90.0), title='bench_layout -- beam through optics (fold plane)')
            f1.set_size_inches(1400 / 96, 1000 / 96)
            f1.savefig(png1, dpi=150, facecolor='w')
            with session.quiet():
                f2 = view_std()
            f2.set_size_inches(1600 / 96, 1100 / 96)
            f2.savefig(png2, dpi=150, facecolor='w')
            sys.stdout.write(sprintf('rendered: %s\n          %s\n', png1, png2))
        except Exception as ME:
            print(sprintf('    rendering skipped (%s)', str(ME)))

    save_(os.path.join(exdir, 'bench_layout.json'), out)
    sys.stdout.write(sprintf('\nDONE.  Optimized prescription: %s\n', rx_opt))

    return {'MODEL': MODEL, 'F1': F1, 'F2': F2, 'D_LENS': D_LENS, 'N_GLASS': N_GLASS, 'R_BAFFLE': R_BAFFLE,
            'D_SB': D_SB, 'FILL': FILL, 'BS_T': BS_T, 'D_L1_BS': D_L1_BS, 'D_BS_DM': D_BS_DM, 'D_BS_F1': D_BS_F1,
            'D_F1_F2': D_F1_F2, 'D_F2_L2': D_F2_L2, 'DM_TILT': DM_TILT, 'exdir': exdir, 'AP': AP, 'b': b,
            'iBAF': iBAF, 'L1s': L1s, 'bs': bs, 'iDM': iDM, 'L2s': L2s, 'iMASK': iMASK, 's_o': s_o, 's_i': s_i,
            'iDET': iDET, 'mag': mag, 'rx_seed': rx_seed, 'leg_labels': leg_labels, 'png0': png0, 'nE': nE,
            's1': s1, 'sN': sN, 'dchief': dchief, 'k': nE, 'sk': sk, 'info': info, 'out': out, 'c0': c0,
            'rxA': rxA, 'cA': cA, 'bf0': bf0, 'bfA': bfA, 'f0': f0, 'rxB': rxB, 'fB': fB, 'psi0': psi0, 'Rz': Rz,
            'psi_t': psi_t, 'vdet0': vdet0, 'cdet': cdet, 'sh0': sh0, 'dz': dz, 'shN': shN, 'rx_opt': rx_opt,
            'sD': sD, 'ok': ok, 'd': d, 'r_img': r_img, 'sB': sB, 'infoB': infoB, 'okB': okB, 'dB': dB,
            'r_dm': r_dm, 'png1': png1, 'png2': png2}


# ===================================================================
#  LOCAL FUNCTIONS
# ===================================================================
def optimize_conic(rx, pow_elt, costfn):
    """OPTIMIZE_CONIC  fminsearch over (Kr,Kc) of POW_ELT minimizing COSTFN;
    RX is reloaded fresh each evaluation.  Leaves the engine loaded at
    the optimum (caller saves with save_rx)."""
    load_rx_(rx)
    x0 = np.array([get_elt_kr_(pow_elt), get_elt_kc_(pow_elt)])

    def f(x):
        return eval_conic(rx, pow_elt, x, costfn)
    # MATLAB: optimset('Display','off','TolX',1e-6,'TolFun',1e-16,'MaxFunEvals',500)
    x = fminsearch(f, x0, max_fun_evals=500, tol_fun=1e-16, tol_x=1e-6)[0]
    load_rx_(rx)
    set_elt_kr_(pow_elt, x[0])
    set_elt_kc_(pow_elt, x[1])
    Kr = x[0]
    Kc = x[1]
    return Kr, Kc


def eval_conic(rx, pow_elt, x, costfn):
    load_rx_(rx)
    set_elt_kr_(pow_elt, x[0])
    set_elt_kc_(pow_elt, x[1])
    c = costfn()
    return c


def eval_at(rx, costfn):
    load_rx_(rx)
    c = costfn()
    return c


def collimation_cost(dm_elt):
    """COLLIMATION_COST  Mean-squared ray angle vs the chief at DM_ELT (rad^2)."""
    s = trace_(dm_elt)
    if s["nRays"] < 10:
        return 1e6
    info = get_ray_info_(s["nRays"])
    ok = info["ok_trace"] & info["ok_pass"]
    D = info["dir"][:, ok]
    D = D / np.array([norm3(D[:, j]) for j in range(D.shape[1])]).reshape(1, -1)
    dch = info["dir"][:, 0] / norm3(info["dir"][:, 0])
    ct = rowtimes3(dch, D)
    ct = np.where(ct < 1.0, ct, 1.0)                          # min(., 1) and max(., -1): a NaN gives the bound
    ct = np.where(ct > -1.0, ct, -1.0)
    c = mmean(acos(ct) ** 2)
    return c


def spot_cost(foc_elt):
    """SPOT_COST  RMS TRANSVERSE ray spread on the flat plane at FOC_ELT (mm).
    Transverse (perp to the chief), so defocus cannot be hidden the way
    a WFE-vs-reference-sphere metric hides it."""
    s = trace_(foc_elt)
    if s["nRays"] < 10:
        return 1e6
    info = get_ray_info_(s["nRays"])
    ok = info["ok_trace"] & info["ok_pass"]
    P = info["pos"][:, ok]
    pch = info["pos"][:, [0]]
    dch = info["dir"][:, 0] / norm3(info["dir"][:, 0])
    d = P - pch
    dt = d - dch.reshape(3, 1) * rowtimes3(dch, d).reshape(1, -1)
    r = math.sqrt(mmean(dt[0] ** 2 + dt[1] ** 2 + dt[2] ** 2))
    return r


def tilt_shift(rx, dm_elt, psi_t, det_elt, vdet0, cdet, dz):
    """TILT_SHIFT  Transverse chief displacement at the (moved) detector when
    the DM is tilted -- zero when the detector sits at the DM conjugate."""
    load_rx_(rx)
    set_elt_vpt_(det_elt, vdet0 + dz * cdet)
    set_elt_psi_(dm_elt, psi_t)
    s = trace_(det_elt)
    if s["nRays"] < 10:
        return 1e6
    info = get_ray_info_(s["nRays"])
    d = info["pos"][:, 0] - (vdet0 + dz * cdet)
    d = d - cdet * dot3(cdet, d)
    sh = norm3(d)
    return sh


# ---- the engine's calls the example makes (MATLAB: macos.load_rx, macos.trace, ...) ----------------------------------
# The binding's own functions, called through the session; `trace_` is macos.trace (a struct of nRays and rmsWFE).
def load_rx_(rx_path):
    """macos.load_rx: the binding's `load` adds the '.in' that MATLAB's wrapper takes off."""
    if not os.path.exists(rx_path):
        raise DesignError("macos:load_rx:notFound", sprintf("Rx file not found: %s", rx_path))
    with session.quiet():
        return session.engine().load(rx_path)


def save_rx_(rx_path):
    with session.quiet():
        session.engine().save(rx_path)


def num_elt_():
    with session.quiet():
        return int(session.engine().num_elt())


def modify_():
    with session.quiet():
        session.engine().modify()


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


def get_elt_kr_(k):
    with session.quiet():
        return float(np.asarray(session.engine().elt_kr(int(k)), dtype=float).reshape(-1)[0])


def get_elt_kc_(k):
    with session.quiet():
        return float(np.asarray(session.engine().elt_kc(int(k)), dtype=float).reshape(-1)[0])


def set_elt_kr_(k, v):
    with session.quiet():
        session.engine().elt_kr(int(k), np.array([float(v)]))


def set_elt_kc_(k, v):
    with session.quiet():
        session.engine().elt_kc(int(k), np.array([float(v)]))


def get_elt_psi_(k):
    with session.quiet():
        return np.asarray(session.engine().elt_psi(int(k)), dtype=float).reshape(-1)


def set_elt_psi_(k, v):
    with session.quiet():
        session.engine().elt_psi(int(k), np.asfortranarray(np.asarray(v, dtype=float).reshape(3, 1)))


def set_elt_vpt_(k, v):
    with session.quiet():
        session.engine().elt_vpt(int(k), np.asfortranarray(np.asarray(v, dtype=float).reshape(3, 1)))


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
    ap = argparse.ArgumentParser(description='Folded bench laid out with the bench class and optimized in three stages.')
    ap.add_argument('--out', required=True, help='folder for the decks, the output and the figures (new or empty)')
    ap.add_argument('--no-figures', action='store_true', help='do not draw the figures')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('example_bench_layout: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    os.makedirs(a.out, exist_ok=True)
    main(a.out, figures=not a.no_figures)
