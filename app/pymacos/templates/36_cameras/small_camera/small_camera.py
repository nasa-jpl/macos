"""small_camera.py  (templates/36_cameras/small_camera/ -- a parameterized design runner)
=====================================================================
 THE SMALL DEDICATED IMAGER: a Cassegrain with a refractive field corrector
=====================================================================
 A single-purpose camera whose telescope and instrument are ONE design: two
 mirrors, a corrector behind the primary's hole, a filter, one detector.  The
 worked case is the deck beside this runner, small_camera.in: a 350 mm, f/10
 Ritchey-Chretien imager with a 2048-pixel line array of 13 um pixels and a
 500-900 nm band -- the design values the defaults below carry, and the deck
 is checked against.

 The stages:
   1  the deck: the builder (macos.design.cass_camera) rebuilds it from its own
      numbers and the two trace alike (the A/B); the field at the design
      wavelength, the clear apertures the beam needs, the primary's hole
   2  the glasses: the deck's fixed indices matched to the engine's catalog,
      and the band traced with the matched glasses' dispersion
   3  the bare telescope: the closed-form Ritchey-Chretien of the same m and
      beta without the relay -- what the corrector is for
   4  the camera from its SPEC (aperture, focal length, pixel, band): the RC
      closed form, the deck's corrector scaled and in catalog glass, the
      first-order solve that sets the focal length and puts the focus behind
      the filter, then CALIB rounds over the band and the field
   5  the sampling: lambda F / pixel at each wavelength -- the camera is
      undersampled by design, and by how much

 METRIC (stated before the numbers): per field and wavelength, RMS wavefront
 error in waves over the annular pupil, on the exit-pupil sphere centred on
 the chief ray's image point (macos.opd_ref('chief')), piston removed, tilt
 and focus kept, image plane fixed (macos.design.lens_eval); distortion
 100 (yR - yP)/yP with yP the paraxial chief height on that plane.  The
 diffraction limit quoted is Marechal's 0.0714 wave.

 Run:  >>> small_camera(OUTDIR=DIR)             the defaults (small_camera.in's camera)
       >>> out = small_camera(OUTDIR=DIR, D_MM=200, EFL_MM=2400, PIXEL_UM=9)
       $ python small_camera.py --out DIR [NAME=VALUE ...]
 Returns OUT (also OUTDIR/small_camera.json); writes OUTDIR/small_camera_report.txt
 and OUTDIR/small_camera_field.png (the deck's layout with the axis and
 field-edge bundles are not drawn in Python yet: the figure holds the field curves).
 (MATLAB's OUTDIR defaults to a folder beside the template; here it is required.)
=====================================================================
"""
import math
import os
import re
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
from pymacos.design.camera import camera_emit, cass_camera  # noqa: E402
from pymacos.design.errors import DesignError  # noqa: E402
from pymacos.design.glass import glass  # noqa: E402
from pymacos.design.lens import Lens, lens_eval, _div, _str2double  # noqa: E402
from pymacos.design.mlab import linspace, msum  # noqa: E402
from pymacos.design.mlfzero import fzero  # noqa: E402
from pymacos.design.mlmath import atand, cosd, sind, tand  # noqa: E402
from pymacos.design.mltext import mat2str, mmax, mmin, sprintf  # noqa: E402
from pymacos.design.system import _load_rx, check_model_size  # noqa: E402

EXDIR = os.path.dirname(os.path.abspath(__file__))


def fprintf(fmt, *args):
    """MATLAB's fprintf to the screen."""
    sys.stdout.write(sprintf(fmt, *args))


def small_camera(DECK='', D_MM=350, EFL_MM=3500, PRIMARY_FNUM=math.nan, PIXEL_UM=13, NPIX=2048,
                 BAND_NM=(500, 700, 900), GLASSES=(), CAL_FIELDS=(0, 0.5, 1), N_ROUNDS=4, NGRID=33, MODEL=128,
                 OUTDIR=None, **unknown):
    """The template.  Options by MATLAB's names (see the header); OUTDIR is required.  Returns the dict `out`."""
    # ====================  USER DESIGN CHOICES  ==========================
    #  DECK          the deck ('' = small_camera.in beside this runner)
    #  D_MM          aperture (mm)
    #  EFL_MM        camera focal length (mm)
    #  PRIMARY_FNUM  primary f-number (NaN = the deck's)
    #  PIXEL_UM      detector pitch (um)
    #  NPIX          pixels across the field (a line array)
    #  BAND_NM       band; the middle entry is the design wavelength
    #  GLASSES       corrector + filter glasses (empty = the catalog matches of the deck's indices)
    #  CAL_FIELDS    CALIB fields as fractions of the half field
    #  N_ROUNDS      stage-4 rounds (CALIB, then the first-order re-solve; the best is kept)
    #  NGRID, MODEL, OUTDIR
    # =====================================================================
    for k in unknown:
        raise DesignError("", sprintf("small_camera: unknown choice %s", k))
    if OUTDIR is None:
        raise DesignError("", "small_camera: OUTDIR is required (the folder to write into)")
    o = {"DECK": DECK, "D_MM": D_MM, "EFL_MM": EFL_MM, "PRIMARY_FNUM": PRIMARY_FNUM, "PIXEL_UM": PIXEL_UM,
         "NPIX": NPIX, "BAND_NM": np.asarray(BAND_NM, dtype=float).reshape(-1),
         "GLASSES": list(GLASSES), "CAL_FIELDS": np.asarray(CAL_FIELDS, dtype=float).reshape(-1),
         "N_ROUNDS": N_ROUNDS, "NGRID": NGRID, "MODEL": MODEL, "OUTDIR": OUTDIR}
    lams = o["BAND_NM"]
    l0 = lams[1]
    if not o["DECK"]:
        o["DECK"] = os.path.join(EXDIR, 'small_camera.in')
    if not os.path.isfile(o["DECK"]):
        raise DesignError("", sprintf('small_camera: the deck %s is not there (set DECK)', o["DECK"]))
    os.makedirs(OUTDIR, exist_ok=True)
    check_model_size(MODEL)                                   # MATLAB: macos.init refuses a bad model size
    session.macos(MODEL) if session.size() is None else session.restart(MODEL)
    mar = 0.0714
    buf = []

    def say(fmt, *args):
        """print a report line and keep it for small_camera_report.txt"""
        s = sprintf(fmt, *args)
        sys.stdout.write(sprintf('%s\n', s))
        buf.append(s)

    fprintf('====================================================================\n')
    dn, de = os.path.splitext(os.path.basename(o["DECK"]))
    fprintf(' Small dedicated imager | the deck %s\n', dn + de)
    fprintf(' spec: D %g mm, f %g mm (f/%.4g), %d x %g um pixels, band %s nm\n', o["D_MM"], o["EFL_MM"],
            _div(o["EFL_MM"], o["D_MM"]), o["NPIX"], o["PIXEL_UM"], mat2str(lams))
    fprintf('====================================================================\n')

    # -- Stage 1 -- the deck, rebuilt; the field; the apertures ----------------
    F0, info = read_deck_(o["DECK"], os.path.join(OUTDIR, 'deck_ab.in'))
    lf = F0["lambda_nm"]
    M1 = F0["M"]
    C1 = cass_camera(mirrors=M1, D=F0["D"], relay=relay_(F0, F0["n"]), obscuration=F0["obs"], image=F0["z_img"],
                     lambda_nm=lf)
    half0 = float(atand(o["NPIX"] * o["PIXEL_UM"] * 1e-3 / 2 / C1["par"]["yP_unit"]))
    C1 = cass_camera(mirrors=M1, D=F0["D"], relay=relay_(F0, F0["n"]), obscuration=F0["obs"], image=F0["z_img"],
                     lambda_nm=lf, field_deg=half0)
    abf = np.array([0, 0.5, 1]) * half0
    Eb = camera_emit(C1, os.path.join(OUTDIR, 'deck_built.in'), nGridpts=info["nGridpts"])
    ab = np.zeros((2, abf.size))
    _load_rx(Eb["path"])
    for j in range(abf.size):
        ab[0, j] = lens_eval(Eb, Eb["P"], abf[j])["rms_waves"]
    Ef = {"iStop": info["iM1"], "iImgRet": info["iImgRet"], "iXP": info["iXP"], "iFP": info["iFP"], "finite": False,
          "standoff": -info["z_src"], "z_src": info["z_src"], "lambda_mm": lf * 1e-6}
    _load_rx(os.path.join(OUTDIR, 'deck_ab.in'))
    for j in range(abf.size):
        ab[1, j] = lens_eval(Ef, Eb["P"], abf[j])["rms_waves"]
    m0, b0 = mbeta_(F0["M"])
    scf = linspace(0, half0, 5)
    S1 = scan_(C1, os.path.join(OUTDIR, 'deck_scan.in'), lf, scf, o["NGRID"])
    par1 = C1["par"]
    say('\n[1] the deck:')
    say('      mirrors R1 %.7g K1 %.7g, R2 %.7g K2 %.7g, separation %.7g mm; D %g, obscuration %.4f',
        F0["M"]["R1"], F0["M"]["K1"], F0["M"]["R2"], F0["M"]["K2"], F0["M"]["sep"], F0["D"], F0["obs"])
    say("      paraxial at %g nm: f %.2f mm (f/%.3f), chief height %.2f mm per tan(theta) on the deck's plane; "
        "two-mirror f %.2f, relay x%.4f", lf, par1["efl"], par1["fno"], par1["yP_unit"], par1["telescope"]["efl"],
        par1["telescope"]["relay_mag"])
    say('      the paraxial focus is %.4f mm %s the detector plane (depth of focus +/-%.4f mm)',
        abs(par1["z_paraxial"] - F0["z_img"]), ternary_(par1["z_paraxial"] < F0["z_img"], 'in front of', 'behind'),
        2 * lf * 1e-6 * (par1["fno"] * par1["fno"]))
    say('      builder vs deck (spiders and the overfilled beam dropped from both), RMS waves at %s deg:',
        mat2str(abf, 3))
    say('        deck %s | builder %s | max |diff| %.2g', mat2str(ab[1, :], 6), mat2str(ab[0, :], 6),
        mmax(np.abs(ab[1, :] - ab[0, :]))[0])
    print_scan_(say, scf, lf, S1)
    semi = np.abs(par1["y"]) + np.abs(par1["yc"]) * tand(half0)
    say('      clear semi-diameters the beam needs at %.3f deg (paraxial): %s', half0,
        ', '.join(sprintf('%s %.2f', C1["surf"][k]["name"], semi[k]) for k in range(semi.size)))
    say("      the primary's hole: %.2f mm radius needed at %.3f deg, inside the %.2f mm shadow (%s)",
        par1["hole"]["r_need"], half0, par1["hole"]["r_shadow"],
        ternary_(par1["hole"]["clears"], 'clears', 'DOES NOT CLEAR'))

    # -- Stage 2 -- the glasses and the band ------------------------------------
    if len(o["GLASSES"]) == 0:
        G, gm = match_glasses_(F0["n"], lf)
    else:
        G = list(o["GLASSES"])
        gm = []
    C3 = cass_camera(mirrors=M1, D=F0["D"], relay=relay_(F0, G), obscuration=F0["obs"], image=F0["z_img"],
                     lambda_nm=l0)
    S3 = scan_(C3, os.path.join(OUTDIR, 'deck_glass.in'), lams, scf, o["NGRID"])
    zc3 = np.array([cass_camera(mirrors=M1, D=F0["D"], relay=relay_(F0, G), obscuration=F0["obs"],
                                lambda_nm=l)["par"]["z_paraxial"] for l in lams])
    say("\n[2] the glasses: the deck's indices at %g nm against the engine's catalog:", lf)
    for k in range(len(gm)):
        say('      %s', gm[k])
    say("      the deck's design in %s over the band:", ' / '.join(G))
    print_scan_(say, scf, lams, S3)
    say('      paraxial focus %s mm at %s nm: spread %.4f mm against the +/-2 lambda N^2 = %.4f mm depth of focus '
        'at %g nm', mat2str(zc3, 7), mat2str(lams), mmax(zc3)[0] - mmin(zc3)[0],
        2 * l0 * 1e-6 * (C3["par"]["fno"] * C3["par"]["fno"]), l0)

    # -- Stage 3 -- the bare telescope ------------------------------------------
    R1 = F0["M"]["R1"]
    Ct = cass_camera(family='rc', D=F0["D"], primary_fnum=R1 / 2 / F0["D"], telescope_fnum=m0 * R1 / 2 / F0["D"],
                     bfd=b0 * R1 / 2, obscuration=F0["obs"], lambda_nm=l0)
    St = scan_(Ct, os.path.join(OUTDIR, 'bare_rc.in'), l0, scf * par1["yP_unit"] / Ct["par"]["yP_unit"],
               o["NGRID"])
    say("\n[3] the bare Ritchey-Chretien (closed form at the deck's m = %.4f, beta = %.4f: K1 %.6f, K2 %.6f; "
        "the deck's %.6f, %.6f)", m0, b0, Ct["mirrors"]["K1"], Ct["mirrors"]["K2"], F0["M"]["K1"], F0["M"]["K2"])
    say('      f %.2f mm at its own paraxial focus, the same image heights:', Ct["par"]["efl"])
    print_scan_(say, scf * par1["yP_unit"] / Ct["par"]["yP_unit"], l0, St)

    # -- Stage 4 -- the camera from its spec -------------------------------------
    D = o["D_MM"]
    s = D / F0["D"]
    P1 = o["PRIMARY_FNUM"]
    if math.isnan(P1):
        P1 = F0["M"]["R1"] / 2 / F0["D"]
    F5 = dict(F0)
    F5["R"] = [x * s for x in F0["R"]]
    F5["t"] = [x * s for x in F0["t"]]
    F5["z0"] = F0["z0"] * s
    gap = (F0["z_img"] - (F0["z0"][-1] + msum(F0["t"][-1]))) * s          # filter to detector, scaled
    half = float(atand(o["NPIX"] * o["PIXEL_UM"] * 1e-3 / 2 / o["EFL_MM"]))
    calf5 = o["CAL_FIELDS"] * half
    scf5 = linspace(0, half, 5)
    # Each round: CALIB from the previous round's design, then the first-order
    # re-solve (focal length and focus back where the spec puts them).  CALIB's
    # radii move the relay's magnification, so the first re-solves shift the
    # two-mirror m and undo part of the balance; the rounds settle as the re-solve's
    # move shrinks.  The design KEPT is the best one seen -- the independent merit,
    # the worst lens_eval RMS over the band at the CALIB fields and the full field,
    # lowest -- among those that lose no ray beyond the shadow (the LM merit does
    # not charge lost rays: the lens templates' lesson).  A failed CALIB, a failed
    # re-solve or a round that loses rays ends the rounds.
    K = [math.nan, math.nan]                                          # the seed: the RC's own conics
    C5, Nt, bfd = first_order_(D, P1, K, F5, G, o["EFL_MM"], gap, l0, F0["obs"], half)
    C5seed = C5
    # np.unique is MATLAB's unique here: finite numbers, sorted ascending, equal values only (no tolerance)
    mfld = np.unique(np.concatenate([calf5, [half]]))
    best, okb = merit_(C5, os.path.join(OUTDIR, 'design_merit.in'), lams, mfld, o["NGRID"])
    merit_seed = best
    rounds = []
    Cw = C5
    Fw = F5
    # (MATLAB's loop below assigns its candidate to the variable `Ct` that held the bare RC of stage 3: the bare RC
    # is gone from stage 4 on, `out.Ct` is the last round's candidate and the figure's bare-RC curve is scaled by
    # that candidate's chief height.  Reproduced: the same variable.)
    for rr in range(1, int(o["N_ROUNDS"]) + 1):
        E5 = camera_emit(Cw, os.path.join(OUTDIR, 'design_calib.in'), nGridpts=o["NGRID"],
                         calib={"fields_deg": calf5, "var_R": np.array([1.0, 2.0, 3.0]),
                                "var_K": np.array([1.0, 2.0]), "ray_grid": 21.0, "wavelengths_nm": lams})
        _load_rx(E5["path"])
        try:
            r5 = calib_()
        except Exception as err:
            rounds.append({"n_iter": math.nan, "stop": 'failed', "calib_worst": math.nan, "merit": math.nan,
                           "accepted": False, "why": 'CALIB failed (' + str(err) + ')'})
            break
        Ft = dict(Fw)
        Ft["R"] = [np.array([-get_elt_kr_(E5["iSurf"][k]) for k in range(3)]), Fw["R"][1]]
        Kt = [get_elt_kc_(E5["iM1"]), get_elt_kc_(E5["iM2"])]
        why = ''
        mt = math.nan
        try:
            Ct, Ntt, bft = first_order_(D, P1, Kt, Ft, G, o["EFL_MM"], gap, l0, F0["obs"], half)
            mt, okt = merit_(Ct, os.path.join(OUTDIR, 'design_merit.in'), lams, mfld, o["NGRID"])
            if not okt:
                why = 'rays lost beyond the shadow'
            elif not (mt < best):
                why = 'not the best yet'
        except Exception as err:
            why = 'the first-order re-solve failed: ' + str(err)
        acc = not why
        rounds.append({"n_iter": r5["n_iter"], "stop": r5["stop_reason"],
                       "calib_worst": mmax(np.asarray(r5["new_wfe"], dtype=float).reshape(-1, order='F'))[0]
                       / (l0 * 1e-6), "merit": mt, "accepted": acc, "why": why})
        if why.startswith('the first-order') or why.startswith('rays lost'):
            break
        Cw = Ct
        Fw = Ft
        if acc:
            C5 = Ct
            F5 = Ft
            K = Kt
            Nt = Ntt
            bfd = bft
            best = mt
    S5s = scan_(C5seed, os.path.join(OUTDIR, 'design_seed.in'), lams, scf5, o["NGRID"])
    S5 = scan_(C5, os.path.join(OUTDIR, 'design.in'), lams, scf5, o["NGRID"])
    say("\n[4] the camera from its spec: D %g mm, f %g mm, primary f/%.4g, %s, the deck's corrector x%.4g", D,
        o["EFL_MM"], P1, ' / '.join(G), s)
    say('      merit = the worst RMS over %s nm at %s deg; seed (RC conics, the deck\'s corrector) %.4f waves%s',
        mat2str(lams), mat2str(mfld, 3), merit_seed, ternary_(okb, '', ', RAYS LOST'))
    for rr in range(1, len(rounds) + 1):
        q = rounds[rr - 1]
        if q["accepted"]:
            v = 'KEPT (best so far)'
        else:
            v = q["why"]
        if math.isnan(q["n_iter"]):
            say('      round %d: %s -- the rounds end', rr, q["why"])
            continue
        say('      round %d: CALIB (corrector radii, both conics) %d iterations, %s; after the re-solve %.4f waves '
            '-- %s', rr, q["n_iter"], q["stop"], q["merit"], v)
    say('      result: two-mirror f/%.5g, BFD %.4f mm -> separation %.4f, R1 %.4f, R2 %.4f, K1 %.6f, K2 %.6f', Nt,
        bfd, C5["mirrors"]["sep"], C5["mirrors"]["R1"], C5["mirrors"]["R2"], C5["mirrors"]["K1"],
        C5["mirrors"]["K2"])
    say('      corrector R %s mm; f %.4f mm (asked %g), f/%.4f, image %.4f mm behind the filter',
        mat2str(F5["R"][0], 7), C5["par"]["efl"], o["EFL_MM"], C5["par"]["fno"],
        C5["par"]["z_img"] - (F5["z0"][-1] + msum(F5["t"][-1])))
    print_scan_(say, scf5, lams, S5)

    # -- Stage 5 -- the sampling ------------------------------------------------
    p_mm = o["PIXEL_UM"] * 1e-3
    Q = lams * 1e-6 * C5["par"]["fno"] / p_mm
    say('\n[5] sampling: pixel %g um = %.3f urad (f %.1f mm); field %d pixels = %.4f deg full', o["PIXEL_UM"],
        1e3 * p_mm / C5["par"]["efl"] * 1e3, C5["par"]["efl"], o["NPIX"], 2 * half)
    say('      Q = lambda N / p at %s nm: %s; Nyquist sampling is Q = 2, so the camera is undersampled x%s',
        mat2str(lams), mat2str(Q, 3), mat2str(2 / Q, 3))
    say('      (lambda/D at %g nm is %.3f urad: the pixel is %.2f lambda/D)', l0, l0 * 1e-6 / D * 1e6,
        p_mm / C5["par"]["efl"] / (l0 * 1e-6 / D))

    # -- the figure: the deck's layout, then the field curves ------------------------
    # The layout is macos.view_rx on the deck itself, seen from the side: the
    # axis bundle, plus the two field-edge bundles from the engine's ray history
    # (macos.ray_hist), each aimed the way lens_eval aims a field.
    m = session.engine()
    fl = [half0, -half0]
    hx = [None, None]
    ydet = np.zeros(2)
    for q in range(2):
        with session.quiet():
            m.load(o["DECK"])
        d = np.array([0.0, float(sind(fl[q])), float(cosd(fl[q]))])
        with session.quiet():
            zsrc = float(m.src_fov()[0])
            # the generated function is called directly on purpose: the binding's own src_fov normalises the
            # direction with numpy's norm, MATLAB's wrapper (+macos/set_src_fov.m) passes it as given, and the
            # result must be MATLAB's to the last bit
            if not m.lib.api.set_src_fov(zsrc, info["z_src"] * d, d):
                raise DesignError("", "MACOS execution error")
            m.stop(int(info["iM1"]))
            m.ray_hist('on')
            _rms, n_rays, _np = m.trace_rays(int(m.num_elt()))
            hx[q] = m.ray_pos_hist(int(n_rays))
            m.ray_hist('off')
        okd = hx[q]["ok"][:, int(info["iFP"])]
        ydet[q] = mean_(hx[q]["P"][1, okd, int(info["iFP"])])         # the bundle's centroid on the detector
    with session.quiet():
        m.load(o["DECK"])
        m.stop(int(info["iM1"]))
    draw_figure_(os.path.join(OUTDIR, 'small_camera_field.png'), scf, scf5, S1, S3, St, S5, G, lams, l0, lf, mar,
                 par1, Ct["par"], hx, fl, ydet, F0, info)

    out = {"deck": F0, "info": info, "ab": ab, "ab_fields": abf, "half0": half0, "C1": C1, "scan_deck": S1,
           "glasses": G, "glass_match": gm, "C3": C3, "scan_glass": S3, "zpar_band": zc3, "m": m0, "beta": b0,
           "Ct": Ct, "scan_bare": St, "C5seed": C5seed, "scan_seed": S5s, "C5": C5, "scan_design": S5,
           "rounds": rounds, "merit_seed": merit_seed, "merit": best, "merit_fields": mfld,
           "corrector_R": F5["R"][0], "half": half, "fields": scf, "fields5": scf5, "Q": Q, "lams": lams,
           "layout": {"fields_deg": np.array(fl), "y_det": ydet}, "opts": o}
    save_(os.path.join(OUTDIR, 'small_camera.json'), out)
    with open(os.path.join(OUTDIR, 'small_camera_report.txt'), 'w', encoding='utf-8', newline='') as fid:
        fid.write(''.join(x + '\n' for x in buf))
    return out


def mean_(x):
    from pymacos.design.mlab import mmean
    return mmean(np.asarray(x, dtype=float).reshape(-1))


# =========================================================================
def read_deck_(src, out_ab):
    """Read the numbers the builder needs from the deck, and write OUT_AB: the same
    deck with the spider vanes and the outer baffle ring removed and the beam cut
    to the aperture -- the deck the builder's is A/B'd against (camera_emit
    writes neither).  The deck's light travels +z (cass_camera's frame)."""
    o = readlines_(src)
    B = parse_(o)
    names = {}
    elt = 0
    for i in range(len(o)):
        s = o[i].strip()
        t = re.match(r'iElt=\s*(\d+)', s)
        if t:
            elt = int(_str2double(t.group(1)))
        t = re.match(r'EltName=\s*(\S+)', s)
        if t:
            names[elt] = t.group(1)
    D = 2 * B["SEC_OBS"]["ApVec"][0]
    a = []
    elt = 0
    drop = 0
    for i in range(len(o)):
        s = o[i].strip()
        ln = o[i]
        t = re.match(r'iElt=\s*(\d+)', s)
        if t:
            elt = int(_str2double(t.group(1)))
        if drop > 0:
            drop = drop - 1
            continue
        if elt == 0 and s.startswith('Aperture='):
            ln = sprintf('Aperture= %.15E', D)
        if elt > 0 and names[elt] in ('SEC_OBS', 'SPIDER_2', 'SPIDER_3'):
            if s.startswith('ObsType=') and 'Rectangle' in s:
                drop = 2                                     # ObsVec + xObs
                continue
            if s.startswith('nObs='):
                ln = sprintf('    nObs= %d', int(names[elt] == 'SEC_OBS'))
            if s.startswith('ApType='):
                ln = "  ApType= None"
            if s.startswith('ApVec='):
                continue
        a.append(ln)
    with open(out_ab, 'w', encoding='utf-8', newline='') as fh:
        fh.write(''.join(x + '\n' for x in a))
    M = {"R1": abs(B["PRI_MIR"]["KrElt"][0]), "K1": B["PRI_MIR"]["KcElt"][0], "R2": abs(B["SEC_MIR"]["KrElt"][0]),
         "K2": B["SEC_MIR"]["KcElt"][0], "sep": -B["SEC_MIR"]["VptElt"][2]}
    cr = ['COR_S1', 'COR_S2', 'COR_S3']
    fl = ['FLT_S1', 'FLT_S2']
    Rc = np.array([-B[nm]["KrElt"][0] * B[nm]["psiElt"][2] for nm in cr])     # CODE V radius along +z
    zc = np.array([B[nm]["VptElt"][2] for nm in cr])
    zf = np.array([B[nm]["VptElt"][2] for nm in fl])
    F = {"M": M, "D": D, "obs": B["SEC_OBS"]["ObsVec"][0] / (D / 2),
         "R": [Rc, np.array([math.inf, math.inf])], "t": [np.diff(zc), np.diff(zf)],
         "z0": np.array([zc[0], zf[0]]),
         "n": [B["COR_S1"]["IndRef"][0], B["COR_S2"]["IndRef"][0], B["FLT_S1"]["IndRef"][0]],
         "z_img": B["IMG_RET"]["VptElt"][2], "lambda_nm": B["src"]["Wavelen"][0] * 1e6}
    info = {"nGridpts": B["src"]["nGridpts"][0], "iM1": B["PRI_MIR"]["iElt"], "iImgRet": B["IMG_RET"]["iElt"],
            "iXP": B["EXIT_RET"]["iElt"], "iFP": B["IMG_PL"]["iElt"], "z_src": B["src"]["ChfRayPos"][2],
            "ab": out_ab}
    return F, info


def readlines_(path):
    """MATLAB's readlines: the lines of a text file, without the line ends (a last line end starts no new line)."""
    with open(path, 'rb') as fh:
        raw = fh.read()
    try:
        text = raw.decode('utf-8')
    except UnicodeDecodeError:
        text = raw.decode('latin-1')
    lines = re.split(r'\r\n|\n|\r', text)
    if lines and lines[-1] == '':
        lines = lines[:-1]
    return lines


def parse_(lines):
    """element name -> numeric values of its keys (the first ObsVec only); 'src' = the header"""
    num = re.compile(r'[-+]?[0-9.]+(?:[dDeE][-+]?[0-9]+)?')
    B = {"src": {}}
    cur = 'src'
    ie = 0
    for i in range(len(lines)):
        s = lines[i].strip()
        if '=' not in s:
            continue
        key, _, val = s.partition('=')
        key = key.strip()
        val = val.strip()
        if key == 'iElt':
            ie = _str2double(val)
            continue
        if key == 'EltName':
            cur = val
            B[cur] = {"iElt": ie}
            continue
        if not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*', key) or key in B[cur]:
            continue
        v = np.array([_str2double(x.replace('d', 'e').replace('D', 'e')) for x in num.findall(val)])
        if v.size > 0 and bool(np.all(np.isfinite(v))):
            B[cur][key] = v
    return B


def relay_(F, g):
    """the corrector + filter as Lens objects at their stations; G = media
    (numeric indices or catalog names): corrector 1-2, filter"""
    Lc = Lens(R=F["R"][0], t=F["t"][0], glass=list(g[0:2]), name='COR')
    Lf = Lens(R=F["R"][1], t=F["t"][1], glass=list(g[2:3]), name='FLT')
    return [(Lc, F["z0"][0]), (Lf, F["z0"][1])]


def match_glasses_(n, lam):
    """the nearest catalog glass (macos_glass_list.txt) to each fixed index at LAM"""
    T = readlines_(fileparts_glass_())
    names = []
    for line in T:
        tok = line.strip().split()
        if len(tok) >= 7 and all(math.isfinite(_str2double(x)) for x in tok[1:7]):
            names.append(tok[0])
    nv = np.array([float(glass(g, lam)[0]) for g in names])
    G = []
    txt = []
    for k in range(len(n)):
        ix = np.argsort(np.abs(nv - n[k]), kind='stable')
        G.append(names[ix[0]])
        txt.append(sprintf('n = %.6f: %s %.6f (%+.1e), then %s %.6f (%+.1e)', n[k], names[ix[0]], nv[ix[0]],
                           nv[ix[0]] - n[k], names[ix[1]], nv[ix[1]], nv[ix[1]] - n[k]))
    return G, txt


def fileparts_glass_():
    return glass('N-BK7', 587.56)[1]["file"]


def mbeta_(M):
    """the two-mirror (m, beta) of given mirrors: sep = f1 (m - beta)/(m + 1),
    R2 = 2 m f1 (1 + beta)/(m^2 - 1) (Schroeder's Cassegrain relations)"""
    f1 = M["R1"] / 2

    def g(m):
        return 2 * m * f1 * (1 + (m - M["sep"] * (m + 1) / f1)) / (m * m - 1) - M["R2"]
    m = fzero(g, [1.01, 100])[0]
    b = m - M["sep"] * (m + 1) / f1
    return m, b


def first_order_(D, P1, K, F, G, efl, gap, lam, obs, half):
    """the RC with primary f/P1 whose camera focal length is EFL with the focus GAP
    behind the filter: the two-mirror f-number Nt and back focal distance bfd,
    one nested 1-D solve each (bfd for the focus inside, Nt for the focal length)"""
    rl = relay_(F, G)
    z_t = F["z0"][-1] + msum(F["t"][-1]) + gap

    def mk(Nt, bfd):
        return cass_camera(family='rc', D=D, primary_fnum=P1, telescope_fnum=Nt, bfd=bfd, K1=K[0], K2=K[1],
                           relay=rl, obscuration=obs, lambda_nm=lam, image=math.nan, field_deg=half)

    def fb(Nt):
        return fzero(lambda b: mk(Nt, b)["par"]["z_paraxial"] - z_t, [z_t * 0.5, z_t * 1.2])[0]
    Nt = fzero(lambda Nt_: mk(Nt_, fb(Nt_))["par"]["efl"] - efl, [efl / D * 0.8, efl / D * 0.98])[0]
    bfd = fb(Nt)
    C = mk(Nt, bfd)                  # MATLAB line 411: the result is overwritten below, but the call can warn
    C = cass_camera(family='rc', D=D, primary_fnum=P1, telescope_fnum=Nt, bfd=bfd, K1=K[0], K2=K[1], relay=rl,
                    obscuration=obs, lambda_nm=lam, image=z_t, field_deg=half)
    return C, Nt, bfd


def merit_(C, path, lams, ths, ngrid):
    """the acceptance merit: worst RMS over LAMS x THS, and no ray lost beyond the
    on-axis count (the shadow)"""
    S = scan_(C, path, lams, ths, ngrid)
    flat = S["rms"].reshape(-1, order='F')
    m = mmax(flat)[0]
    ok = bool(np.all(np.isfinite(flat))) and bool(np.all(S["lost"].reshape(-1, order='F') == S["lost"][0, 0]))
    return m, ok


def scan_(C, path, lams, ths, ngrid):
    """RMS (waves) per wavelength x field on C's image plane, and distortion"""
    lams = np.atleast_1d(np.asarray(lams, dtype=float))
    ths = np.atleast_1d(np.asarray(ths, dtype=float))
    E = camera_emit(C, path, nGridpts=ngrid)
    _load_rx(E["path"])
    S = {"rms": np.zeros((lams.size, ths.size))}
    S["dist"] = S["rms"].copy()
    S["lost"] = S["rms"].copy()
    F = None
    for i in range(lams.size):
        with session.quiet():
            session.engine().src_wvl(float(lams[i]))
        for j in range(ths.size):
            F = lens_eval(E, E["P"], ths[j], lambda_nm=lams[i])
            S["rms"][i, j] = F["rms_waves"]
            S["dist"][i, j] = F["dist_pct"]
            S["lost"][i, j] = F["nLost"]
    S["dist"][:, 0] = 0
    S["launched"] = F["nLaunched"]
    return S


def print_scan_(say, ths, lams, S):
    lams = np.atleast_1d(np.asarray(lams, dtype=float))
    say('        field (deg)   %s', sprintf('%8.4f', ths))
    for i in range(lams.size):
        say('        RMS %4g nm   %s', lams[i], sprintf('%8.4f', S["rms"][i, :]))
    say('        distortion %%  %s', sprintf('%8.3f', S["dist"][min(2, S["dist"].shape[0]) - 1, :]))
    say('        rays lost     %s of %d (the shadow)', sprintf('%8d', S["lost"][0, :]), S["launched"])


def ternary_(c, a, b):
    return a if c else b


# ---- the figure -----------------------------------------------------------------------------------------------
def draw_figure_(path, scf, scf5, S1, S3, St, S5, G, lams, l0, lf, mar, par1, parT, hx, fl, ydet, F0, info):
    """The field curves (MATLAB's lower two axes).  The layout panels (macos.view_rx of the deck) are not drawn in
    Python yet: the figure holds the field curves only and one line says so, once."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    sys.stdout.write("small_camera: the layout panels are not drawn in Python yet; the figure holds "
                     "the field curves only\n")
    fig = plt.figure(figsize=(10, 4.5))
    ax = fig.add_subplot(1, 2, 1)
    cols = [(0, 0.4470, 0.7410), (0.8500, 0.3250, 0.0980), (0.9290, 0.6940, 0.1250), (0.4940, 0.1840, 0.5560),
            (0.4660, 0.6740, 0.1880), (0.3010, 0.7450, 0.9330), (0.6350, 0.0780, 0.1840)]
    for i in range(lams.size):
        c = cols[i % len(cols)]
        ax.plot(scf, S3["rms"][i, :], '-o', color=c, label=sprintf('the deck, in %s, %g nm', '/'.join(G), lams[i]))
        ax.plot(scf5, S5["rms"][i, :], '--s', color=c, label=sprintf('from the spec, %g nm', lams[i]))
    ax.plot(scf * par1["yP_unit"] / parT["yP_unit"], St["rms"][0, :], ':k^',
            label=sprintf('bare RC (same image heights), %g nm', l0))
    ax.axhline(mar, color='k', linestyle='-')
    ax.text(ax.get_xlim()[0], mar, 'Marechal', va='bottom')
    ax.set_yscale('log')
    ax.grid(True)
    ax.set_xlabel('field angle (deg)')
    ax.set_ylabel('RMS wavefront error (waves)')
    ax.set_title('Wavefront error across the field')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.15), fontsize=7)
    ax = fig.add_subplot(1, 2, 2)
    ax.plot(scf, S1["dist"][0, :], '-o', label=sprintf("the deck (%g nm)", lf))
    ax.plot(scf5, S5["dist"][min(2, S5["dist"].shape[0]) - 1, :], '--s', label=sprintf('from the spec (%g nm)', l0))
    ax.grid(True)
    ax.set_xlabel('field angle (deg)')
    ax.set_ylabel('distortion (%)')
    ax.set_title('Distortion')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.15), fontsize=7)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ---- the engine's calls the template makes (MATLAB: macos.calib, macos.get_elt_kr, ...) --------------------------
def calib_():
    with session.quiet():
        return session.engine().calib()


def get_elt_kr_(k):
    with session.quiet():
        return float(np.asarray(session.engine().elt_kr(int(k)), dtype=float).reshape(-1)[0])


def get_elt_kc_(k):
    with session.quiet():
        return float(np.asarray(session.engine().elt_kc(int(k)), dtype=float).reshape(-1)[0])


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
    ap = argparse.ArgumentParser(description='Small dedicated imager.  Options as NAME=VALUE (MATLAB names), '
                                             'for example D_MM=200 EFL_MM=2400 PIXEL_UM=9.')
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
    small_camera(OUTDIR=a.out, **kw)
