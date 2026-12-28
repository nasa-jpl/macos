"""triplet.py  (templates/35_lenses/triplet/ -- a parameterized design runner)
=====================================================================
 COOKE TRIPLET: the first lens that carries a field
=====================================================================
 A singlet or a cemented doublet corrects the axis; off axis their field
 is set by astigmatism and the Petzval curvature, which no bending
 removes.  H. Dennis Taylor's triplet (Cooke, 1893) spreads the power over
 a positive - negative - positive train with air spaces: the separation
 lets the negative element flatten the Petzval sum while the outer pair
 keep the power, and the near-symmetry about the central stop cancels coma,
 distortion and lateral color to first order.

 The thin-lens SEED is the textbook construction (Kingslake & Johnson,
 Lens Design Fundamentals, 2nd ed., Ch. 12; Smith, Modern Optical
 Engineering, 4th ed., Sec. 12.6): outer crowns of equal power phi_a, a
 central flint phi_b at the stop, two equal air spaces d, solved for
     the total power             phi(phi_a, phi_b, d) = 1/EFL
     zero axial color            sum y_i^2 phi_i / V_i = 0
     the Petzval sum             sum phi_i / n_i = PETZVAL / EFL
 (lateral color and distortion vanish by the symmetry).  Then the thick
 lens: each element at its centre thickness, crowns equi-convex, the flint
 equi-concave, scaled to EFL_MM; then MACOS CALIB on the six radii and the
 axial positions of the last four surfaces at three fields, d light; then
 the field scan.

 Lessons carried from the IODC 2010 lane (challenges/iodc2010): CALIB has
 no distortion row, so distortion is REPORTED, never fitted; the seed's air
 spaces sit well off any floor (a gap on its floor clamps the first move).

 METRIC (stated before the numbers): per field, RMS wavefront error in
 waves at LAMBDA_NM over the full entrance pupil, on the exit-pupil sphere
 centred on the chief ray's image point (macos.opd_ref('chief')), piston
 removed, tilt and focus kept, image plane fixed; distortion
 100 (yR - yP)/yP with yP the paraxial chief height.  Rays are uniform
 over the paraxial entrance pupil; a lost ray is reported.

 Run:  >>> triplet(OUTDIR=DIR)                  the defaults below
       >>> out = triplet(OUTDIR=DIR, HALF_FIELD=15, FNUM=4)
       $ python triplet.py --out DIR [NAME=VALUE ...]
 Returns OUT (also OUTDIR/triplet.json); writes OUTDIR/triplet_report.txt and
 OUTDIR/triplet_field.png.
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
from pymacos.design.mlab import linspace, mmean, msum  # noqa: E402
from pymacos.design.mlfzero import fzero  # noqa: E402
from pymacos.design.mlsolve import solve  # noqa: E402
from pymacos.design.mltext import mat2str, mmin, sprintf  # noqa: E402
from pymacos.design.system import _load_rx, check_model_size  # noqa: E402
from pymacos.design.telescope.mlinalg import norm3  # noqa: E402


def fprintf(fmt, *args):
    """MATLAB's fprintf to the screen."""
    sys.stdout.write(sprintf(fmt, *args))


def triplet(EFL_MM=100, FNUM=5, HALF_FIELD=20, CROWN='SK16', FLINT='F4', PETZVAL=0.2, T_MM=(5, 2, 5),
            LAMBDA_NM=587.5618, CAL_FIELDS=(0, 0.7, 1), N_CYCLES=3, FLOOR_MM=1.0, NGRID=45, MODEL=128,
            OUTDIR=None, **unknown):
    """The template.  Options by MATLAB's names (see the header); OUTDIR is required.  Returns the dict `out`."""
    # ====================  USER DESIGN CHOICES  ==========================
    #  EFL_MM      focal length (mm)
    #  FNUM        f-number
    #  HALF_FIELD  semi-field (deg)
    #  CROWN       outer elements (Taylor's classic pair: SK16 / F4)
    #  FLINT       central element
    #  PETZVAL     Petzval sum x EFL (0 = flat; 0.2-0.3 is the classic compromise)
    #  T_MM        centre thicknesses (mm)
    #  LAMBDA_NM   design wavelength (d); color is set by the seed
    #  CAL_FIELDS  CALIB fields as fractions of HALF_FIELD
    #  N_CYCLES    CALIB cycles (a radii round + a spacings round each)
    #  FLOOR_MM    smallest axial gap, glass or air (mm)
    #  NGRID, MODEL, OUTDIR
    # =====================================================================
    for k in unknown:
        raise DesignError("", sprintf("triplet: unknown choice %s", k))
    if OUTDIR is None:
        raise DesignError("", "triplet: OUTDIR is required (the folder to write into)")
    T_MM = np.asarray(T_MM, dtype=float).reshape(-1)
    CAL_FIELDS = np.asarray(CAL_FIELDS, dtype=float).reshape(-1)

    os.makedirs(OUTDIR, exist_ok=True)
    check_model_size(MODEL)                                   # MATLAB: macos.init refuses a bad model size
    session.macos(MODEL) if session.size() is None else session.restart(MODEL)
    lF = 486.1327
    lC = 656.2725
    ld = LAMBDA_NM

    def nn(g, l):
        return float(glass(g, l)[0])
    na = nn(CROWN, ld)
    nb = nn(FLINT, ld)
    Va = _div(na - 1, nn(CROWN, lF) - nn(CROWN, lC))
    Vb = _div(nb - 1, nn(FLINT, lF) - nn(FLINT, lC))
    EPD = _div(EFL_MM, FNUM)
    fprintf('====================================================================\n')
    fprintf(' Cooke triplet | f = %g mm f/%g | +/-%g deg | %s (V %.1f) / %s (V %.1f) / %s\n',
            EFL_MM, FNUM, HALF_FIELD, CROWN, Va, FLINT, Vb, CROWN)
    fprintf('====================================================================\n')

    # -- Stage 1 -- the thin-lens power split --------------------------------
    x = cooke_thin(na, nb, Va, Vb, EFL_MM, PETZVAL)
    fprintf('\n[1] thin-lens seed: f_a = f_c = %.3f mm, f_b = %.3f mm, air spaces %.3f mm\n', _div(1, x[0]),
            _div(1, x[1]), x[2])
    fprintf('      (power 1/%g, axial color 0, Petzval sum %.2f/f)\n', EFL_MM, PETZVAL)

    # -- Stage 2 -- the thick seed, scaled to the EFL --------------------------
    L0 = thick_seed(x, T_MM, CROWN, FLINT, na, nb, EFL_MM, ld, EPD)
    z_s = L0.z[2] + T_MM[1] / 2                        # the stop mid-flint
    z_img = lens_pupils(L0, ld, stop=[z_s, math.nan], epd=EPD)["z_img"]   # the image plane, held by every solve
    S0 = scan(L0, z_s, z_img, EPD, ld, HALF_FIELD, NGRID, os.path.join(OUTDIR, 'seed.in'))
    fprintf('\n[2] thick seed: R = [%s] mm, gaps [%s] mm\n', sprintf('%.3f ', L0.R), sprintf('%.3f ', L0.t))
    print_scan(S0)

    # -- Stage 3 -- CALIB on the radii and the spacings, in alternating rounds --
    # The engine cannot take a radius and a position DOF on the SAME element in
    # one solve (calib_run fails at its first step; the calib_pist_roc note
    # of 2026-11-01), and its WFE merit does not charge lost rays, so
    # a free spacing can collapse an air gap onto its neighbour and "win" on the
    # few rays left.  So the solve alternates, as challenges/iodc2010's solve does:
    # a round on the six radii, then a round on the axial positions of surfaces
    # 3-6 (surface 1 and the stop stay put), each round ACCEPTED only when every
    # gap clears its floor, every edge thickness at the clear radius is positive,
    # the full field loses no ray, and the worst field's RMS (lens_eval, the
    # independent score) went down.
    cal_f = CAL_FIELDS * HALF_FIELD
    L1 = L0
    z_s1 = z_s
    z_img1 = z_img
    best = merit(L1, z_s1, z_img1, EPD, ld, cal_f, HALF_FIELD, NGRID, os.path.join(OUTDIR, 'round.in'))[0]
    merit0 = best
    rounds = []
    mt = None
    for cyc in range(1, int(N_CYCLES) + 1):
        for kind in ('radii', 'spacings'):
            Lt, res = calib_round(L1, z_s1, z_img1, EPD, ld, cal_f, kind, NGRID,
                                  os.path.join(OUTDIR, 'calib_' + kind + '.in'))
            # back to the asked EFL at once (the image plane and the stop scale with it)
            sc = _div(EFL_MM, Lt.paraxial(ld)["efl"])
            Lt = Lt.scale(sc)
            zst = z_s1 * sc
            zit = z_img1 * sc
            nclamp = 0
            if kind == 'spacings':             # a gap under its floor is CLAMPED there (the IODC rule)
                nclamp = int(np.count_nonzero(Lt.t < FLOOR_MM))
                Lt.t = np.fmax(Lt.t, FLOOR_MM)             # MATLAB max(t, FLOOR): the number that is not NaN
            why = check_lens(Lt, FLOOR_MM, 1.3 * EPD / 2)
            if not why:
                mt, lost = merit(Lt, zst, zit, EPD, ld, cal_f, HALF_FIELD, NGRID,
                                 os.path.join(OUTDIR, 'round.in'))
                if lost:
                    why = sprintf('%d rays lost', lost)
                elif mt >= best:
                    why = sprintf('merit %.4f not below %.4f', mt, best)
            ok = not why
            if ok:
                L1 = Lt
                z_s1 = zst
                z_img1 = zit
                best = mt
            rounds.append({"kind": kind, "n_iter": res["n_iter"], "stop": res["stop_reason"], "accepted": ok,
                           "merit": best, "why": why, "clamped": nclamp})
            fprintf('      cycle %d %-8s: %4d it (%s) -> %s\n', cyc, kind, res["n_iter"], res["stop_reason"],
                    tern(ok, sprintf('accepted, merit %.4f waves', best), 'rejected: ' + why)
                    + tern(nclamp > 0, sprintf(' (%d gap(s) clamped to the floor)', nclamp), ''))
    S1 = scan(L1, z_s1, z_img1, EPD, ld, HALF_FIELD, NGRID, os.path.join(OUTDIR, 'triplet.in'))
    res = rounds
    fprintf('\n[3] CALIB rounds at %s deg, EFL held at %g: %d of %d accepted; merit (RMS over the CALIB fields) '
            '%.3f -> %.4f waves\n', mat2str(cal_f), EFL_MM, sum(1 for q in rounds if q["accepted"]), len(rounds),
            merit0, best)
    fprintf('      R = [%s] mm, gaps [%s] mm\n', sprintf('%.3f ', L1.R), sprintf('%.3f ', L1.t))
    print_scan(S1)
    fprintf('      edge of the field: RMS %.3f waves, distortion %+.3f %%, reported not fitted\n', S1["rms"][-1],
            S1["dist"][-1])

    # -- Figure + report -------------------------------------------------------
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(7.2, 3.6))
    ax = fig.add_subplot(1, 2, 1)
    ax.semilogy(S0["theta"], S0["rms"], 'b--o', S1["theta"], S1["rms"], 'r-s', linewidth=1.3)
    ax.grid(True)
    ax.set_xlabel('field (deg)')
    ax.set_ylabel(sprintf('RMS WFE (waves at %g nm)', ld))
    ax.legend(['thick seed', 'CALIB'], loc='upper left')
    ax = fig.add_subplot(1, 2, 2)
    ax.plot(S0["theta"], S0["dist"], 'b--o', S1["theta"], S1["dist"], 'r-s', linewidth=1.3)
    ax.grid(True)
    ax.set_xlabel('field (deg)')
    ax.set_ylabel('distortion (%)')
    fig.suptitle(sprintf('Cooke triplet %s/%s/%s, f = %g mm, f/%g', CROWN, FLINT, CROWN, EFL_MM, FNUM))
    fig.savefig(os.path.join(OUTDIR, 'triplet_field.png'), dpi=110)
    plt.close(fig)
    out = {"thin": x, "lens_seed": L0, "lens": L1, "stop_z": z_s1, "image_z": z_img1, "scan_seed": S0, "scan": S1,
           "rounds": res, "merit_seed": merit0, "merit": best, "efl": L1.paraxial(ld)["efl"]}
    save_(os.path.join(OUTDIR, 'triplet.json'), out)
    with open(os.path.join(OUTDIR, 'triplet_report.txt'), 'w', encoding='utf-8', newline='') as fid:
        def w(fmt, *args):
            fid.write(sprintf(fmt, *args))
        w('Cooke triplet %s/%s/%s, f = %g mm, f/%g, semi-field %g deg, %g nm\n\n', CROWN, FLINT, CROWN, EFL_MM, FNUM,
          HALF_FIELD, ld)
        w('METRIC: per field, RMS WFE (waves) on the chief-ray-centred exit-pupil sphere, piston removed,\n')
        w('        tilt and focus kept, image plane fixed; distortion 100 (yR - yP)/yP.  CALIB has no\n')
        w('        distortion row: distortion is reported, not fitted.\n\n')
        w('seed   R [%s] t [%s]\n', sprintf('%.4f ', L0.R), sprintf('%.4f ', L0.t))
        w('CALIB  R [%s] t [%s] stop z %.4f\n\n', sprintf('%.4f ', L1.R), sprintf('%.4f ', L1.t), z_s1)
        w('  field   RMS seed   RMS CALIB   dist seed %%  dist CALIB %%\n')
        for i in range(S1["theta"].size):
            w('  %5.1f   %8.4f   %9.4f   %+10.4f  %+11.4f\n', S1["theta"][i], S0["rms"][i], S1["rms"][i],
              S0["dist"][i], S1["dist"][i])
    fprintf('\nDONE.  Report %s\n', os.path.join(OUTDIR, 'triplet_report.txt'))
    return out


# =====================================================================
def cooke_thin(na, nb, Va, Vb, f, ptz):
    """[phi_a phi_b d]: symmetric thin triplet (phi_c = phi_a, equal spaces), Newton"""
    def F(x):
        return eqs_(x, na, nb, Va, Vb, f, ptz)
    x = np.array([_div(1.1, f), _div(-2, f), 0.11 * f])
    for it in range(60):
        r = F(x)
        if norm3(r) < 1e-13:
            break
        J = np.zeros((3, 3))
        for j in range(3):
            h = 1e-7 * float(np.fmax(abs(x[j]), 1e-6))
            e = np.zeros(3)
            e[j] = h
            J[:, j] = (F(x + e) - F(x - e)) / (2 * h)
        x = x - solve(J, r)
    if not (norm3(F(x)) < 1e-10 and x[2] > 0):
        raise DesignError("", 'triplet: the thin-lens solve failed')
    return x


def eqs_(x, na, nb, Va, Vb, f, ptz):
    p = np.array([x[0], x[1], x[0]])
    y = np.zeros(3)
    u = 0.0
    yy = 1.0
    for k in range(3):
        y[k] = yy
        u = u - yy * p[k]
        if k < 2:
            yy = yy + x[2] * u
    Vs = np.array([Va, Vb, Va])
    ns = np.array([na, nb, na])
    return np.array([-u * f - 1, f * msum(y * y * p / Vs), f * msum(p / ns) - ptz])


def thick_seed(x, t, crown, flint, na, nb, f, lam, epd):
    """crowns equi-convex, flint equi-concave at the thin powers; vertex gaps
    = the thin spaces less half of each neighbour's thickness; scaled to f"""
    ca = _div(_div(x[0], na - 1), 2)
    cb = _div(_div(x[1], nb - 1), 2)
    with np.errstate(all="ignore"):
        R = 1.0 / np.array([ca, -ca, cb, -cb, ca, -ca])
    g = x[2] - np.array([t[0] + t[1], t[1] + t[2]]) / 2
    if not bool(np.all(g > 0.1 * x[2])):
        raise DesignError("", 'triplet: the thicknesses eat the air spaces')

    def mk(s):
        return Lens(R=R * s, t=[t[0], g[0] * s, t[1], g[1] * s, t[2]], glass=[crown, 'air', flint, 'air', crown],
                    D=1.3 * epd, name='triplet')
    s = fzero(lambda ss: mk(ss).paraxial(lam)["efl"] - f, 1)[0]
    return mk(s)


def scan(L, z_s, z_img, epd, lam, th_max, ngrid, deck):
    th = linspace(0, th_max, 6)
    P = lens_pupils(L, lam, stop=[z_s, math.nan], epd=epd, image=z_img)
    E = lens_emit(L, P, deck, nGridpts=ngrid)
    _load_rx(E["path"])
    S = {"theta": th, "rms": np.zeros(th.shape), "dist": np.zeros(th.shape), "lost": np.zeros(th.shape), "P": P}
    for i in range(th.size):
        F = lens_eval(E, P, th[i])
        S["rms"][i] = F["rms_waves"]
        S["dist"][i] = F["dist_pct"]
        S["lost"][i] = F["nLost"]
    S["dist"][0] = 0
    return S


def print_scan(S):
    fprintf('      field (deg):  %s\n', sprintf('%7.1f', S["theta"]))
    fprintf('      RMS (waves):  %s\n', sprintf('%7.3f', S["rms"]))
    fprintf('      dist (%%):     %s\n', sprintf('%+7.3f', S["dist"]))
    if bool(np.any(S["lost"])):
        fprintf('      rays lost:    %s\n', sprintf('%7d', S["lost"]))


def calib_round(L, z_s, z_img, epd, lam, fields, kind, ngrid, deck):
    """one CALIB solve on the radii OR the positions of surfaces 3-6 (image plane
    held at z_img); the lens read back"""
    P = lens_pupils(L, lam, stop=[z_s, math.nan], epd=epd, image=z_img)
    c = {"fields_deg": fields, "max_iters": 3000, "ray_grid": 21}
    if kind == 'radii':
        c["var_R"] = np.arange(1, L.N + 1, dtype=float)
    else:
        c["var_pos"] = np.arange(3, L.N + 1, dtype=float)
    E = lens_emit(L, P, deck, nGridpts=ngrid, calib=c)
    _load_rx(E["path"])
    try:
        res = calib_()
    except Exception as err:
        res = {"n_iter": -1, "stop_reason": 'failed: ' + str(err)}
        modify_()
        return L, res
    R = np.array([-get_elt_kr_(E["iSurf"][k]) for k in range(L.N)])
    z = np.array([get_elt_vpt_(E["iSurf"][k])[2] for k in range(L.N)])
    modify_()
    Lt = copy.copy(L)
    Lt.R = R
    Lt.t = np.diff(z)
    return Lt, res


def check_lens(L, floor_mm, r_clear):
    """'' when every axial gap clears the floor and every edge thickness is positive"""
    why = ''
    if bool(np.any(L.t < floor_mm)):
        return sprintf('gap %.3f mm below the %.1f mm floor', mmin(L.t)[0], floor_mm)
    e = L.edge_thickness(r_clear)
    if bool(np.any(~(e > 0))):
        why = sprintf('edge thickness %.3f mm at r = %.1f mm', mmin(e)[0], r_clear)
    return why


def merit(L, z_s, z_img, epd, lam, fields, th_max, ngrid, deck):
    """CALIB's objective scored independently: the RMS over FIELDS of each field's
    RMS WFE (lens_eval).  LOST = the most rays lost at any of FIELDS or th_max."""
    P = lens_pupils(L, lam, stop=[z_s, math.nan], epd=epd, image=z_img)
    E = lens_emit(L, P, deck, nGridpts=ngrid)
    _load_rx(E["path"])
    # np.unique is MATLAB's unique here: finite numbers, sorted ascending, equal values only (no tolerance)
    ths = np.unique(np.concatenate([fields, [th_max]]))
    r = np.zeros(ths.shape)
    lost = 0
    for i in range(ths.size):
        F = lens_eval(E, P, ths[i])
        r[i] = F["rms_waves"]
        lost = max(lost, F["nLost"])
    sel = np.isin(ths, fields)
    rr = r[sel]
    m = math.sqrt(mmean(rr * rr))
    return m, lost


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
    ap = argparse.ArgumentParser(description='Cooke triplet.  Options as NAME=VALUE (MATLAB names), '
                                             'for example HALF_FIELD=15 FNUM=4.')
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
    triplet(OUTDIR=a.out, **kw)
