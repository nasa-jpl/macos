"""doublet.py  (templates/35_lenses/doublet/ -- a parameterized design runner)
=====================================================================
 CEMENTED ACHROMAT: the Fraunhofer doublet from its glass pair
=====================================================================
 Two glasses of different dispersion bring two wavelengths to one focus.
 With Abbe numbers V = (n_d - 1)/(n_F - n_C) the thin-lens element powers
 that make the F and C foci coincide at total power phi are

     phi_1 = phi V1/(V1 - V2),     phi_2 = -phi V2/(V1 - V2)

 and what is left, the d focus off the common F/C focus, is the SECONDARY
 SPECTRUM, f (P1 - P2)/(V1 - V2) with the partial dispersion
 P = (n_d - n_C)/(n_F - n_C) (Kingslake & Johnson, Lens Design
 Fundamentals, 2nd ed., Sec. 5.3; Smith, Modern Optical Engineering,
 4th ed., Sec. 6.5).  A cemented pair has three radii: power and color
 fix two, the third -- the BENDING -- is free, and it sets the spherical
 aberration.  This driver
   [1] takes the powers from the Abbe numbers (catalog glasses, the
       engine's own table),
   [2] solves the THICK lens paraxially (y-nu) so that the EFL is EFL_MM
       at d and the F and C foci coincide exactly, for an equi-convex
       crown -- the textbook achromat,
   [3] lets the ENGINE find the bending: MACOS CALIB on the three radii,
       with the three wavelengths F, d, C in the solve so the color the
       paraxial step set is held (a one-wavelength solve frees the color:
       see the README),
   [4] measures the focal shift across F, d, C from THREE engine traces
       (one wavelength per trace) and the secondary spectrum against the
       textbook value,
   [5] places a VENDOR achromat from the lens catalog
       (pymacos.design.lens.lens_catalog) on the same bench and reports its
       EFL / BFL against the vendor's numbers.

 METRIC (stated before the numbers): RMS wavefront error in waves at the
 wavelength named, over the full aperture, on the exit-pupil sphere
 centred on the chief ray's image point (macos.opd_ref('chief')), piston
 removed, tilt and focus kept, image plane at the d-line paraxial focus.
 Focal positions are the engine's near-axis back focal distances.

 Run:  >>> doublet(OUTDIR=DIR)                 the defaults below
       >>> out = doublet(OUTDIR=DIR, FLINT='SF2', FNUM=4)
       $ python doublet.py --out DIR [NAME=VALUE ...]
 Returns OUT (also OUTDIR/doublet.json) and writes OUTDIR/doublet_report.txt and
 OUTDIR/doublet_focus.png (the chromatic focal-shift curve).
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
from pymacos.design.bench import Bench  # noqa: E402
from pymacos.design.errors import DesignError  # noqa: E402
from pymacos.design.glass import glass  # noqa: E402
from pymacos.design.lens import Lens, lens_catalog, lens_emit, lens_eval, lens_pupils, _div  # noqa: E402
from pymacos.design.mlab import linspace, mmean  # noqa: E402
from pymacos.design.mlsolve import solve  # noqa: E402
from pymacos.design.mltext import mmax, sprintf  # noqa: E402
from pymacos.design.system import _load_rx, check_model_size  # noqa: E402
from pymacos.design.telescope.mlinalg import dot3, norm3  # noqa: E402


def fprintf(fmt, *args):
    """MATLAB's fprintf to the screen."""
    sys.stdout.write(sprintf(fmt, *args))


def doublet(EFL_MM=100, FNUM=5, CROWN='N-BK7', FLINT='F2', T_MM=(6, 2.5),
            LAM_NM=(486.1327, 587.5618, 656.2725), VENDOR_PART='PAC095AR.14', NGRID=63, MODEL=128,
            OUTDIR=None, **unknown):
    """The template.  Options by MATLAB's names (see the header); OUTDIR is required.  Returns the dict `out`."""
    # ====================  USER DESIGN CHOICES  ==========================
    #  EFL_MM       focal length at d (mm)
    #  FNUM         f-number (stop at the first surface)
    #  CROWN        front element (positive)
    #  FLINT        rear element (negative); any catalog name
    #  T_MM         centre thicknesses crown, flint (mm)
    #  LAM_NM       F, d, C (the achromat's pair is F and C)
    #  VENDOR_PART  a lens_catalog part ('' = skip stage 5)
    #  NGRID, MODEL, OUTDIR
    # =====================================================================
    for k in unknown:
        raise DesignError("", sprintf("doublet: unknown choice %s", k))
    if OUTDIR is None:
        raise DesignError("", "doublet: OUTDIR is required (the folder to write into)")
    T_MM = np.asarray(T_MM, dtype=float).reshape(-1)
    LAM_NM = np.asarray(LAM_NM, dtype=float).reshape(-1)

    os.makedirs(OUTDIR, exist_ok=True)
    check_model_size(MODEL)                                   # MATLAB: macos.init refuses a bad model size
    session.macos(MODEL) if session.size() is None else session.restart(MODEL)
    lF = LAM_NM[0]
    ld = LAM_NM[1]
    lC = LAM_NM[2]
    EPD = _div(EFL_MM, FNUM)

    def nn(g, l):
        return float(glass(g, l)[0])

    def V(g):
        return _div(nn(g, ld) - 1, nn(g, lF) - nn(g, lC))

    def Pd(g):
        return _div(nn(g, ld) - nn(g, lC), nn(g, lF) - nn(g, lC))
    V1 = V(CROWN)
    V2 = V(FLINT)
    P1 = Pd(CROWN)
    P2 = Pd(FLINT)
    fprintf('====================================================================\n')
    fprintf(' Cemented achromat | f = %g mm f/%g | %s (V %.2f) + %s (V %.2f) | t = [%g %g] mm\n',
            EFL_MM, FNUM, CROWN, V1, FLINT, V2, T_MM)
    fprintf('====================================================================\n')

    # -- Stage 1 -- thin-lens powers from the Abbe numbers -----------------
    ph1 = _div(_div(V1, V1 - V2), EFL_MM)
    ph2 = _div(_div(-V2, V1 - V2), EFL_MM)
    ss_tb = _div(EFL_MM * (P1 - P2), V1 - V2)
    fprintf('\n[1] thin lens: phi1 = %.6f, phi2 = %.6f /mm (f1 = %.3f, f2 = %.3f mm)\n', ph1, ph2, _div(1, ph1),
            _div(1, ph2))
    fprintf('      partial dispersions P = (n_d - n_C)/(n_F - n_C): %.4f, %.4f\n', P1, P2)
    fprintf('      textbook secondary spectrum f (P1 - P2)/(V1 - V2) = %.4f mm\n', ss_tb)

    # -- Stage 2 -- the thick lens, solved paraxially at F and C -----------
    k1 = _div(ph1, nn(CROWN, ld) - 1)
    k2 = _div(ph2, nn(FLINT, ld) - 1)

    def mk(c):
        c = np.asarray(c, dtype=float).reshape(-1)
        with np.errstate(all="ignore"):
            return Lens(R=1.0 / c, t=T_MM, glass=[CROWN, FLINT], D=1.1 * EPD, name='ach')
    c0 = achromat(k1 / 2, [k1 / 2 - k1, k1 / 2 - k1 - k2], mk, EFL_MM, lF, ld, lC)
    L0 = mk(c0)
    z0 = np.array([L0.paraxial(l)["bfl"] for l in LAM_NM])
    z_img = L0.z[-1] + z0[1]                          # the d paraxial focus: the image plane every lens is scored at
    r0 = eval_rms(L0, EPD, LAM_NM, NGRID, z_img, os.path.join(OUTDIR, 'achromat_paraxial.in'))
    fprintf('\n[2] thick-lens achromat, equi-convex crown (y-nu, EFL %.6f at d, BFL_F - BFL_C = %.1e mm):\n',
            L0.paraxial(ld)["efl"], z0[0] - z0[2])
    fprintf('      R = [%.4f %.4f %.4f] mm\n', L0.R)
    fprintf('      RMS at F / d / C: %.4f / %.4f / %.4f waves\n', r0)

    # -- Stage 3 -- the engine finds the bending: CALIB at F, d, C -----------
    P0 = lens_pupils(L0, ld, stop=[0, math.nan], epd=EPD)
    E0 = lens_emit(L0, P0, os.path.join(OUTDIR, 'calib_bending.in'), nGridpts=NGRID,
                   calib={"var_R": np.array([1.0, 2.0, 3.0]), "max_iters": 3000, "ray_grid": 21,
                          "wavelengths_nm": LAM_NM})
    _load_rx(E0["path"])
    res = calib_()
    Rc = np.array([-get_elt_kr_(E0["iSurf"][k]) for k in range(3)])
    modify_()
    Lc = copy.copy(L0)
    Lc.R = Rc
    Lc.name = 'calib'
    rc = eval_rms(Lc, EPD, LAM_NM, NGRID, z_img, os.path.join(OUTDIR, 'achromat_calib.in'))
    fprintf('\n[3] CALIB on R1..R3 at F, d, C (%d iterations, %s):\n', res["n_iter"], res["stop_reason"])
    fprintf('      R = [%.4f %.4f %.4f] mm, EFL %.4f at d\n', Lc.R, Lc.paraxial(ld)["efl"])
    fprintf('      RMS at F / d / C: %.4f / %.4f / %.4f waves (paraxial achromat: %.4f / %.4f / %.4f)\n', rc, r0)

    # for contrast: the same solve at d alone -- it nulls the spherical
    # aberration and lets the color go (the three radii have one direction the
    # d light cannot see: the color)
    E1 = lens_emit(L0, P0, os.path.join(OUTDIR, 'calib_bending_d.in'), nGridpts=NGRID,
                   calib={"var_R": np.array([1.0, 2.0, 3.0]), "max_iters": 3000, "ray_grid": 21})
    _load_rx(E1["path"])
    res1 = calib_()
    R1 = np.array([-get_elt_kr_(E1["iSurf"][k]) for k in range(3)])
    modify_()
    L1 = copy.copy(L0)
    L1.R = R1
    z1 = np.array([L1.paraxial(l)["bfl"] for l in LAM_NM])
    r1 = eval_rms(L1, EPD, LAM_NM, NGRID, z_img, os.path.join(OUTDIR, 'achromat_calib_d.in'))
    fprintf('      contrast, CALIB at d alone (%d iterations, %s): RMS F/d/C %.4f / %.4f / %.4f, '
            'BFL_F - BFL_C %+.4f mm\n', res1["n_iter"], res1["stop_reason"], r1, z1[0] - z1[2])

    # -- Stage 4 -- focal shift across the band, one trace per wavelength ---
    # the engine's near-axis back focal distance at F, d, C (three decks, three
    # traces) for the paraxial achromat -- whose F and C foci coincide, so the
    # d focus's offset IS the secondary spectrum the textbook formula predicts --
    # and for the CALIB lens, whose solve traded a little of that color for the
    # spherochromatism
    zE0 = np.zeros(3)
    zEc = np.zeros(3)
    zPc = np.zeros(3)
    for i in range(3):
        zE0[i] = engine_bfl(L0, LAM_NM[i], os.path.join(OUTDIR, 'focus.in'))
        zEc[i] = engine_bfl(Lc, LAM_NM[i], os.path.join(OUTDIR, 'focus.in'))
        zPc[i] = Lc.paraxial(LAM_NM[i])["bfl"]
    ss_e = zE0[1] - mmean(zE0[[0, 2]])
    fprintf('\n[4] focal shift, back focal distance minus its d value (mm), one engine trace per wavelength:\n')
    fprintf('      paraxial achromat:  F %+.5f   C %+.5f   (y-nu: F %+.5f  C %+.5f)\n', zE0[0] - zE0[1],
            zE0[2] - zE0[1], z0[0] - z0[1], z0[2] - z0[1])
    fprintf('      CALIB lens:         F %+.5f   C %+.5f   (y-nu: F %+.5f  C %+.5f)\n', zEc[0] - zEc[1],
            zEc[2] - zEc[1], zPc[0] - zPc[1], zPc[2] - zPc[1])
    fprintf('      secondary spectrum (paraxial achromat, d focus - F/C focus): engine %+.5f mm, '
            'textbook -%.5f mm (thin lens)\n', ss_e, ss_tb)
    zs_e = zEc
    zs_p = zPc
    fprintf('      worst RMS across the band: CALIB %.4f, paraxial achromat %.4f waves\n', mmax(rc)[0], mmax(r0)[0])
    # the chromatic focal-shift curve, paraxial (y-nu) over the band, the engine's three traces marked
    lam_c = linspace(450, 700, 51)
    f0 = np.array([L0.paraxial(l)["bfl"] for l in lam_c]) - z0[1]
    fc = np.array([Lc.paraxial(l)["bfl"] for l in lam_c]) - zPc[1]
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(6.4, 4.0))
    ax = fig.add_subplot(1, 1, 1)
    ax.plot(lam_c, 1e3 * f0, 'b-', linewidth=1.4, label='paraxial achromat (y-nu)')
    ax.plot(lam_c, 1e3 * fc, 'r-', linewidth=1.4, label='CALIB at F, d, C (y-nu)')
    ax.plot(LAM_NM, 1e3 * (zE0 - zE0[1]), 'bo', linewidth=1.3, markersize=8, label='engine, one trace per wavelength')
    ax.plot(LAM_NM, 1e3 * (zEc - zEc[1]), 'rs', linewidth=1.3, markersize=8, label='_nolegend_')
    ax.grid(True)
    ax.set_xlabel('wavelength (nm)')
    ax.set_ylabel('back focal distance minus its d value (µm)')
    ax.legend(loc='upper center')
    ax.set_title(sprintf('%s + %s achromat, f = %g mm: chromatic focal shift', CROWN, FLINT, EFL_MM))
    fig.savefig(os.path.join(OUTDIR, 'doublet_focus.png'), dpi=110)
    plt.close(fig)

    # -- Stage 5 -- a vendor achromat from the catalog ------------------------
    vend = {}
    if len(VENDOR_PART) > 0:
        Lv, iv = lens_catalog(VENDOR_PART)
        Pv = Lv.paraxial(iv["lambda_nm"])
        efl_e = engine_efl(Lv, iv["lambda_nm"], os.path.join(OUTDIR, 'vendor.in'))
        fprintf('\n[5] %s (%s): R = [%s] mm, t = [%s] mm, %s\n', iv["part"], iv["vendor"],
                sprintf('%.3f ', Lv.R), sprintf('%.2f ', Lv.t), ' / '.join(gname(g) for g in Lv.glass))
        fprintf('      at %g nm: EFL paraxial %.3f / engine %.3f / vendor %g mm; BFL paraxial %.3f / vendor %g mm\n',
                iv["lambda_nm"], Pv["efl"], efl_e, iv["efl"], Pv["bfl"], iv["bfl"])
        vend = {"part": iv["part"], "efl": Pv["efl"], "efl_engine": efl_e, "bfl": Pv["bfl"], "vendor": iv}

    # -- Report --------------------------------------------------------------
    out = {"V": np.array([V1, V2]), "P": np.array([P1, P2]), "phi": np.array([ph1, ph2]), "R_paraxial": L0.R,
           "rms_paraxial": r0, "R_calib": Lc.R, "rms_calib": rc, "calib": res, "bfl_engine": zs_e,
           "bfl_paraxial": zs_p, "bfl_engine_achromat": zE0, "bfl_paraxial_achromat": z0, "z_img": z_img,
           "secondary_engine": ss_e, "secondary_textbook": ss_tb, "vendor": vend, "lens": Lc, "lens_paraxial": L0,
           "R_calib_d": R1, "rms_calib_d": r1, "FC_calib_d": z1[0] - z1[2], "calib_d": res1}
    save_(os.path.join(OUTDIR, 'doublet.json'), out)
    with open(os.path.join(OUTDIR, 'doublet_report.txt'), 'w', encoding='utf-8', newline='') as fid:
        def w(fmt, *args):
            fid.write(sprintf(fmt, *args))
        w('Cemented achromat: %s + %s, f = %g mm, f/%g, t = [%g %g] mm\n\n', CROWN, FLINT, EFL_MM, FNUM, T_MM)
        w('METRIC: RMS WFE (waves at each wavelength) on the chief-ray-centred exit-pupil sphere, piston\n')
        w('        removed, tilt and focus kept, image at the d paraxial focus; one trace per wavelength.\n\n')
        w('  lens        R1 (mm)    R2 (mm)    R3 (mm)     RMS F     RMS d     RMS C\n')
        w('  paraxial %9.4f  %9.4f  %9.4f   %7.4f   %7.4f   %7.4f\n', L0.R, r0)
        w('  CALIB    %9.4f  %9.4f  %9.4f   %7.4f   %7.4f   %7.4f\n', Lc.R, rc)
        w('  CALIB d  %9.4f  %9.4f  %9.4f   %7.4f   %7.4f   %7.4f   (d alone: BFL_F - BFL_C %+.4f mm)\n', R1, r1,
          z1[0] - z1[2])
        w('\nfocal shift (engine, one trace per wavelength, mm, re d):\n')
        w('  paraxial achromat F %+.5f  C %+.5f;  CALIB lens F %+.5f  C %+.5f\n', zE0[0] - zE0[1], zE0[2] - zE0[1],
          zEc[0] - zEc[1], zEc[2] - zEc[1])
        w('secondary spectrum (paraxial achromat): engine %+.5f mm, textbook (thin lens) -%.5f mm\n', ss_e, ss_tb)
        if len(vend) > 0:
            w('%s: EFL paraxial %.3f, engine %.3f, vendor %g; BFL paraxial %.3f, vendor %g (at %g nm)\n',
              vend["part"], vend["efl"], vend["efl_engine"], vend["vendor"]["efl"], vend["bfl"],
              vend["vendor"]["bfl"], vend["vendor"]["lambda_nm"])
    fprintf('\nDONE.  Report %s\n', os.path.join(OUTDIR, 'doublet_report.txt'))
    return out


# =====================================================================
def achromat(c1, x0, mk, f, lF, ld, lC):
    """the thick-lens achromat with front curvature c1: (c2, c3) so that EFL(d) = f and BFL(F) = BFL(C)"""
    def res(x):
        c = np.concatenate([[c1], np.asarray(x, dtype=float).reshape(-1)])
        return np.array([mk(c).paraxial(ld)["efl"] - f,
                         mk(c).paraxial(lF)["bfl"] - mk(c).paraxial(lC)["bfl"]])
    x = np.asarray(x0, dtype=float).reshape(-1)
    for it in range(50):                                # Newton on two equations, central differences
        r = res(x)
        if mmax(np.abs(r))[0] < 1e-12:
            break
        J = np.zeros((2, 2))
        h = 1e-7 * mmax(np.abs(x))[0]
        for j in range(2):
            e = np.zeros(2)
            e[j] = h
            J[:, j] = (res(x + e) - res(x - e)) / (2 * h)
        x = x - solve(J, r)
    if not (mmax(np.abs(res(x)))[0] < 1e-9):
        raise DesignError("", 'doublet: the achromat solve did not converge')
    return np.concatenate([[c1], x])


def eval_rms(L, epd, lams, ngrid, z_img, deck):
    """RMS at each wavelength on the image plane z_img (the paraxial achromat's d
    focus, the plane CALIB held), one trace per wavelength"""
    P = lens_pupils(L, lams[1], stop=[0, math.nan], epd=epd, image=z_img)
    E = lens_emit(L, P, deck, nGridpts=ngrid)
    _load_rx(E["path"])
    r = np.zeros(lams.size)
    for i in range(lams.size):
        set_src_wvl_(lams[i])
        F = lens_eval(E, P, 0, lambda_nm=lams[i])
        if not F["nLost"] == 0:
            raise DesignError("", sprintf('doublet: rays lost at %g nm', lams[i]))
        r[i] = F["rms_waves"]
    return r


def engine_bfl(L, lam, deck):
    """the engine's near-axis back focal distance at ONE wavelength: the lens on a
    collimated bench (surface 1 at z = 50), two srt heights, the axis crossing
    behind the last vertex extrapolated to zero height (the h^2 term out)"""
    O = lens_bench_(L, lam, deck)
    efl, zc = near_axis_(O)
    return zc - (50 + O["thickness"])


def engine_efl(L, lam, deck):
    O = lens_bench_(L, lam, deck)
    return near_axis_(O)[0]


def lens_bench_(L, lam, deck):
    b = Bench('lens', dir=[0, 0, 1], zsource=1e22, aperture=0.5 * L.D, wavelen=lam * 1e-6, ngridpts=21)
    O = b.add_optic(L, 50)
    b.add_detector(L.paraxial(lam)["bfl"], 'FP')
    b.emit(deck)
    _load_rx(deck)
    return O


def near_axis_(O):
    """EFL and axis crossing from two srt heights, Richardson on h^2 (tLens's gate)"""
    hs = [1e-4, 2e-4]
    E = np.zeros(2)
    Z = np.zeros(2)
    ax = np.array([0.0, 0.0, 1.0])
    for i in range(2):
        r = srt_(hs[i], 0, O["i_last"])
        p1 = r["pos"][:, O["i_first"] - 1]
        hv = p1 - ax * dot3(ax, p1)
        e1 = hv / norm3(hv)
        d = r["dir"][:, O["i_last"] - 1]
        u = dot3(e1, d) / dot3(ax, d)
        pl = r["pos"][:, O["i_last"] - 1]
        E[i] = -norm3(hv) / u
        Z[i] = dot3(ax, pl) - dot3(e1, pl) / u
    efl = (4 * E[0] - E[1]) / 3
    zc = (4 * Z[0] - Z[1]) / 3
    return efl, zc


def gname(g):
    if isinstance(g, dict):
        return g["name"]
    if isinstance(g, (int, float, np.integer, np.floating)):
        return sprintf('n=%g', g)
    return g


# ---- the engine's calls the template makes (MATLAB: macos.calib, macos.srt, macos.set_src_wvl, ...) ---------------
# The binding's own functions are called, not its generated ones: `srt` is the binding's `macos.srt` (it traces one ray
# and marks the trace modified, as MATLAB's +macos/srt.m does), `src_wvl` is `macos.set_src_wvl`'s mmacos('src_wvl', w, 1).
def srt_(x, y, end_elt):
    with session.quiet():
        return session.engine().srt(float(x), float(y), int(end_elt))


def set_src_wvl_(wvl):
    with session.quiet():
        session.engine().src_wvl(float(wvl))


def calib_():
    with session.quiet():
        return session.engine().calib()


def get_elt_kr_(k):
    with session.quiet():
        return float(np.asarray(session.engine().elt_kr(int(k)), dtype=float).reshape(-1)[0])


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
    ap = argparse.ArgumentParser(description='Cemented achromat.  Options as NAME=VALUE (MATLAB names), '
                                             "for example FLINT=SF2 FNUM=4 VENDOR_PART=''.")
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
    doublet(OUTDIR=a.out, **kw)
