"""singlet.py  (templates/35_lenses/singlet/ -- a parameterized design runner)
=====================================================================
 BEST-FORM SINGLET: the bending that minimizes spherical aberration
=====================================================================
 A singlet of given focal length, f-number and glass can still be bent:
 the two radii trade against each other at constant power, and the
 spherical aberration depends on the split.  Coddington's shape factor
 X = (c1 + c2)/(c1 - c2) names the bending (X = +1 convex-plano with the
 curved face toward the object, 0 equi-convex, -1 plano-convex the other
 way round); the thin-lens third-order theory gives the minimum-SA shape
 at the position factor p = (m + 1)/(m - 1) of the conjugates as

     X_min = -2 (n^2 - 1) p / (n + 2)        (p = -1 for a distant object)

 (Kingslake & Johnson, Lens Design Fundamentals, 2nd ed., Sec. 4.3;
 Smith, Modern Optical Engineering, 4th ed., Sec. 6.3).  This driver
 builds the plano singlet the benches use (Bench.add_lens's form, both
 ways round), the textbook best form, then lets the ENGINE find the
 bending -- MACOS CALIB on both radii from an equi-convex start -- and
 reports the two shape factors side by side with a bending scan.

 METRIC (stated before the numbers): RMS wavefront error in waves at
 LAMBDA_NM over the full aperture, on the exit-pupil reference sphere
 centred on the CHIEF ray's image point (macos.opd_ref('chief')), piston
 removed, tilt and focus KEPT, with the image plane at the lens's own
 PARAXIAL focus; "best focus" lines move the image plane to the RMS
 minimum (CALIB on the image plane alone).

 Run:  >>> singlet(OUTDIR=DIR)                  the defaults below
       >>> out = singlet(OUTDIR=DIR, FNUM=4, GLASS='N-SF6')   any choice overridden
       $ python singlet.py --out DIR [NAME=VALUE ...]
 Returns OUT (also saved as OUTDIR/singlet.json) and writes
 OUTDIR/singlet_report.txt and OUTDIR/singlet_bending.png.
 (MATLAB's OUTDIR defaults to a folder beside the template; here it is required.)
=====================================================================
"""
import copy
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
from pymacos.design.errors import DesignError  # noqa: E402
from pymacos.design.glass import glass  # noqa: E402
from pymacos.design.lens import Lens, lens_emit, lens_eval, lens_pupils, _div  # noqa: E402
from pymacos.design.mlab import linspace  # noqa: E402
from pymacos.design.mlfzero import fzero  # noqa: E402
from pymacos.design.mltext import mmin, sprintf  # noqa: E402
from pymacos.design.system import _load_rx, check_model_size  # noqa: E402


def fprintf(fmt, *args):
    """MATLAB's fprintf to the screen."""
    sys.stdout.write(sprintf(fmt, *args))


def singlet(EFL_MM=100, FNUM=5, GLASS='N-BK7', LAMBDA_NM=587.5618, THICK_MM=4, OBJECT_MM=math.inf,
            NGRID=63, MODEL=128, NSCAN=41, OUTDIR=None, **unknown):
    """The template.  Options by MATLAB's names (see the header); OUTDIR is required.  Returns the dict `out`."""
    # ====================  USER DESIGN CHOICES  ==========================
    #  EFL_MM     focal length (mm)
    #  FNUM       f-number EFL / EPD (the stop at the first surface)
    #  GLASS      any name in data/macos_glass_list.txt
    #  LAMBDA_NM  the design wavelength (He d line)
    #  THICK_MM   centre thickness (mm)
    #  OBJECT_MM  object distance in front of the lens (Inf = collimated)
    #  NGRID      rays across the entrance pupil
    #  MODEL      engine model size
    #  NSCAN      lenses in the bending scan (0 = skip the scan and its figure)
    #  OUTDIR     the folder written into
    # =====================================================================
    for k in unknown:
        raise DesignError("", sprintf("singlet: unknown choice %s", k))
    if OUTDIR is None:
        raise DesignError("", "singlet: OUTDIR is required (the folder to write into)")
    o = {"NSCAN": NSCAN}
    os.makedirs(OUTDIR, exist_ok=True)
    check_model_size(MODEL)                                   # MATLAB: macos.init refuses a bad model size
    session.macos(MODEL) if session.size() is None else session.restart(MODEL)
    n = float(glass(GLASS, LAMBDA_NM)[0])
    EPD = _div(EFL_MM, FNUM)
    if math.isfinite(OBJECT_MM):
        s_i = _div(1, _div(1, EFL_MM) - _div(1, OBJECT_MM))
        m = _div(-s_i, OBJECT_MM)
    else:
        m = 0
    p_pos = _div(m + 1, m - 1)
    fprintf('====================================================================\n')
    fprintf(' Best-form singlet | f = %g mm | f/%g (EPD %.3g mm) | %s n = %.6f at %g nm | t = %g mm\n',
            EFL_MM, FNUM, EPD, GLASS, n, LAMBDA_NM, THICK_MM)
    fprintf(' object %s (magnification %.4g, position factor p = %.4g)\n',
            tern(math.isfinite(OBJECT_MM), sprintf('at %g mm', OBJECT_MM), 'at infinity'), m, p_pos)
    fprintf('====================================================================\n')

    def ev(L, tag):
        return eval_singlet(L, EPD, LAMBDA_NM, OBJECT_MM, NGRID, os.path.join(OUTDIR, tag + '.in'))

    # -- Stage 1 -- the plano singlet, both ways round ---------------------
    Lcp = shape_lens(1, EFL_MM, THICK_MM, GLASS, LAMBDA_NM, EPD, 'convex_plano')
    Lpc = Lcp.flip()
    Lpc.name = 'plano_convex'
    Lpc.surf_names = []
    r_cp = ev(Lcp, 'convex_plano')
    r_pc = ev(Lpc, 'plano_convex')
    fprintf("\n[1] the plano singlet (R = %.4f mm, the benches' add_lens form with a sphere):\n", Lcp.R[0])
    fprintf('      curved face to the object (X = +1): RMS %.4f waves\n', r_cp["rms"])
    fprintf('      flat face to the object   (X = -1): RMS %.4f waves  (%.1fx worse)\n', r_pc["rms"],
            _div(r_pc["rms"], r_cp["rms"]))

    # -- Stage 2 -- Coddington's best form (thin-lens third order) ---------
    X_tb = _div(-2 * (n * n - 1) * p_pos, n + 2)
    Ltb = shape_lens(X_tb, EFL_MM, THICK_MM, GLASS, LAMBDA_NM, EPD, 'textbook')
    r_tb = ev(Ltb, 'textbook')
    fprintf('\n[2] textbook minimum-SA bending: X = -2(n^2-1)p/(n+2) = %.4f\n', X_tb)
    fprintf('      R1 = %.4f  R2 = %.4f mm (R2/R1 = %.3f), scaled to EFL %.6f mm\n', Ltb.R,
            _div(Ltb.R[1], Ltb.R[0]), Ltb.paraxial(LAMBDA_NM)["efl"])
    fprintf('      RMS %.4f waves at the paraxial focus (%.2fx better than convex-plano)\n', r_tb["rms"],
            _div(r_cp["rms"], r_tb["rms"]))

    # -- Stage 3 -- the engine finds the bending: CALIB on both radii -------
    L0 = shape_lens(0, EFL_MM, THICK_MM, GLASS, LAMBDA_NM, EPD, 'equiconvex')
    r0 = ev(L0, 'equiconvex')
    P0 = lens_pupils(L0, LAMBDA_NM, stop=[0, math.nan], epd=EPD, object=OBJECT_MM)
    cal = {"var_R": [1, 2], "max_iters": 3000, "ray_grid": 31}
    E0 = lens_emit(L0, P0, os.path.join(OUTDIR, 'calib_bending.in'), nGridpts=NGRID, calib=cal)
    _load_rx(E0["path"])
    res = calib_()
    Rs = np.array([-get_elt_kr_(E0["iSurf"][0]), -get_elt_kr_(E0["iSurf"][1])])
    modify_()
    Lc = copy.copy(L0)
    Lc.R = Rs
    Lc.name = 'calib'
    X_c = shape_factor(Lc)
    efl_c = Lc.paraxial(LAMBDA_NM)["efl"]
    # CALIB held the image plane, so it could trade a little power for focus;
    # put the solved bending back at the asked EFL and re-score it like the others
    Lcs = shape_lens(X_c, EFL_MM, THICK_MM, GLASS, LAMBDA_NM, EPD, 'calib')
    r_c = ev(Lcs, 'calib')
    fprintf('\n[3] CALIB on R1, R2 from the equi-convex start (RMS %.4f waves at X = 0):\n', r0["rms"])
    fprintf("      %d iterations (%s), image plane held at the start's paraxial focus\n", res["n_iter"],
            res["stop_reason"])
    fprintf('      solved R1 = %.4f  R2 = %.4f mm, EFL %.4f mm -> X = %.4f\n', Rs, efl_c, X_c)
    fprintf('      re-scaled to EFL %g: RMS %.4f waves at the paraxial focus\n', EFL_MM, r_c["rms"])
    fprintf('      shape factor: engine %.4f vs textbook %.4f (difference %+.4f)\n', X_c, X_tb, X_c - X_tb)

    # -- Stage 4 -- the bending scan ----------------------------------------
    Xs = linspace(-1.5, 2.5, o["NSCAN"])
    rs = np.zeros(Xs.shape)
    rb = np.zeros(Xs.shape)
    for i in range(Xs.size):
        r = ev(shape_lens(Xs[i], EFL_MM, THICK_MM, GLASS, LAMBDA_NM, EPD, 'scan'), 'scan')
        rs[i] = r["rms"]
        rb[i] = r["rms_best"]
    if Xs.size == 0:
        ib = None
        ibb = None
    else:
        ib = mmin(rs)[1]
        ibb = mmin(rb)[1]
    if Xs.size > 0:
        fprintf('\n[4] bending scan, X = %.2f .. %.2f (%d lenses at EFL %g):\n', Xs[0], Xs[-1], Xs.size, EFL_MM)
        fprintf('      minimum on the grid: X = %.2f at the paraxial focus, X = %.2f at best focus\n',
                Xs[ib - 1], Xs[ibb - 1])
    fprintf('      best focus: textbook %.4f, convex-plano %.4f, plano-convex %.4f waves\n', r_tb["rms_best"],
            r_cp["rms_best"], r_pc["rms_best"])
    if Xs.size > 0:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig = plt.figure(figsize=(6.4, 4.2))
        ax = fig.add_subplot(1, 1, 1)
        ax.semilogy(Xs, rs, 'b-', linewidth=1.4, label='paraxial focus')
        ax.semilogy(Xs, rb, 'b--', linewidth=1.4, label='best focus')
        ax.semilogy(X_tb, r_tb["rms"], 'ko', label=sprintf('textbook X = %.3f', X_tb))
        ax.semilogy(X_c, r_c["rms"], 'rs', markersize=9, markeredgewidth=1.4, markerfacecolor='none',
                    label=sprintf('CALIB X = %.3f', X_c))
        ax.semilogy([1, -1], [r_cp["rms"], r_pc["rms"]], 'g^', label=r'plano (X = $\pm$1)')
        ax.grid(True)
        ax.set_xlabel('Coddington shape factor X = (c$_1$ + c$_2$)/(c$_1$ - c$_2$)')
        ax.set_ylabel(sprintf('RMS wavefront error (waves at %g nm)', LAMBDA_NM))
        ax.legend(loc='upper center')
        ax.set_title(sprintf('%s singlet, f = %g mm, f/%g', GLASS, EFL_MM, FNUM))
        fig.savefig(os.path.join(OUTDIR, 'singlet_bending.png'), dpi=110)
        plt.close(fig)

    # -- Report --------------------------------------------------------------
    out = {"n": n, "X_textbook": X_tb, "X_calib": X_c, "rms_textbook": r_tb["rms"], "rms_calib": r_c["rms"],
           "rms_convex_plano": r_cp["rms"], "rms_plano_convex": r_pc["rms"], "rms_best_textbook": r_tb["rms_best"],
           "R_textbook": Ltb.R, "R_calib": Rs, "calib": res, "scan_X": Xs, "scan_rms": rs, "scan_rms_best": rb,
           "lens_textbook": Ltb, "lens_calib": Lcs}
    with open(os.path.join(OUTDIR, 'singlet_report.txt'), 'w', encoding='utf-8', newline='') as fid:
        def w(fmt, *args):
            fid.write(sprintf(fmt, *args))
        w('Best-form singlet: %s, f = %g mm, f/%g, %g nm, t = %g mm, object %g mm\n\n', GLASS, EFL_MM, FNUM,
          LAMBDA_NM, THICK_MM, OBJECT_MM)
        w('METRIC: RMS WFE (waves) on the chief-ray-centred exit-pupil sphere, piston removed,\n')
        w('        tilt and focus kept, image at the paraxial focus; best focus = RMS-minimum image plane.\n\n')
        w('  lens            X        R1 (mm)     R2 (mm)    RMS paraxial  RMS best focus\n')
        rows = [('convex-plano', 1, Lcp, r_cp), ('plano-convex', -1, Lpc, r_pc), ('textbook', X_tb, Ltb, r_tb),
                ('CALIB', X_c, Lcs, r_c)]
        for row in rows:
            w('  %-13s %7.4f  %10.4f  %10.4f    %9.5f     %9.5f\n', row[0], row[1], row[2].R, row[3]["rms"],
              row[3]["rms_best"])
        w('\nshape factor: CALIB %.4f vs textbook %.4f (%+.4f); CALIB %d iterations, %s\n', X_c, X_tb, X_c - X_tb,
          res["n_iter"], res["stop_reason"])
    save_(os.path.join(OUTDIR, 'singlet.json'), out)
    fprintf('\nDONE.  Report %s\n', os.path.join(OUTDIR, 'singlet_report.txt'))
    return out


# =====================================================================
def shape_lens(X, f, t, glass_name, lam, epd, name):
    """the singlet of shape factor X and thickness t at EFL f exactly: thin-lens
    curvatures c1 = (X+1)/2 k, c2 = (X-1)/2 k, then k solved on the thick lens"""
    def cc(k):
        return np.array([_div(X + 1, 2), _div(X - 1, 2)]) * k

    def mk(k):
        with np.errstate(all="ignore"):
            R = 1.0 / cc(k)
        return Lens(R=R, t=t, glass=[glass_name], D=1.05 * epd, name=name)
    n = float(glass(glass_name, lam)[0])
    k0 = _div(1, (n - 1) * f)
    k = fzero(lambda kk: mk(kk).paraxial(lam)["efl"] - f, k0)[0]
    return mk(k)


def shape_factor(L):
    c = L.curv()
    return _div(c[0] + c[1], c[0] - c[1])


def eval_singlet(L, epd, lam, obj, ngrid, deck):
    """RMS on axis at the paraxial focus, then at best focus (CALIB on the image plane)"""
    P = lens_pupils(L, lam, stop=[0, math.nan], epd=epd, object=obj)
    E = lens_emit(L, P, deck, nGridpts=ngrid)
    _load_rx(E["path"])
    F = lens_eval(E, P, 0)
    if not F["nLost"] == 0:
        raise DesignError("", sprintf('singlet: %s lost %d rays', L.name, F["nLost"]))
    r = {"rms": F["rms_waves"]}
    Eb = lens_emit(L, P, deck, nGridpts=ngrid, calib={"var_fp": True, "max_iters": 50})
    _load_rx(Eb["path"])
    calib_()
    zb = get_elt_vpt_(Eb["iFP"])
    modify_()
    Pb = lens_pupils(L, lam, stop=[0, math.nan], epd=epd, object=obj, image=zb[2])
    Eb = lens_emit(L, Pb, deck, nGridpts=ngrid)   # the image plane (and its Return) at best focus
    _load_rx(Eb["path"])
    Fb = lens_eval(Eb, Pb, 0)
    r["rms_best"] = Fb["rms_waves"]
    r["dz_best"] = zb[2] - P["z_img"]
    r["F"] = F
    return r


def tern(c, a, b):
    return a if c else b


# ---- the engine's calls the template makes (MATLAB: macos.calib, macos.get_elt_kr, ...) --------------------------
def calib_():
    with session.quiet():
        return session.engine().calib()


def get_elt_kr_(k):
    with session.quiet():
        return float(np.asarray(session.engine().elt_kr(int(k)), dtype=float).reshape(-1)[0])


def get_elt_vpt_(k):
    with session.quiet():
        return np.asarray(session.engine().elt_vpt(int(k)), dtype=float).reshape(-1)


def modify_():
    with session.quiet():
        session.engine().modify()


def plain_(x):
    """The output made plain for JSON: a Lens is the dict of its properties, an array a list."""
    if isinstance(x, Lens):
        return {"R": plain_(x.R), "K": plain_(x.K), "t": plain_(x.t), "glass": plain_(x.glass), "D": x.D,
                "semidia": plain_(x.semidia), "surf_names": list(x.surf_names), "name": x.name, "source": x.source}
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
    import ast
    ap = argparse.ArgumentParser(description='Best-form singlet.  Options as NAME=VALUE (MATLAB names), '
                                             'for example FNUM=4 GLASS=N-SF6 OBJECT_MM=300.')
    ap.add_argument('--out', required=True, help='folder for the decks, the report, the figure and the output')
    ap.add_argument('choices', nargs='*', metavar='NAME=VALUE')
    a = ap.parse_args()
    kw = {}
    for item in a.choices:
        name, _, val = item.partition('=')
        try:
            kw[name] = ast.literal_eval(val)
        except (ValueError, SyntaxError):
            kw[name] = float(val) if val.lower() in ('inf', '-inf', 'nan') else val
    singlet(OUTDIR=a.out, **kw)
