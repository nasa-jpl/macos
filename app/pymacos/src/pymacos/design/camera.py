"""Step D8b: the small camera of MATLAB's design library (app/mmacos/src/+macos/+design/): `cass_camera.m` (a two-mirror
telescope with a refractive relay behind the primary, traced paraxially) and `camera_emit.m` (its prescription as a
MACOS deck).  One Python function per MATLAB function, the same names, MATLAB's arithmetic in MATLAB's order.

Units and frames: lengths in mm, wavelengths in nm, field angles in degrees.  Light enters along +z, the primary's
vertex is at z = 0 (the aperture stop), the secondary's at z = -sep; the relay lies behind the primary (z > 0).
Mirror radii are unsigned in `mirrors` (R1 the concave primary, R2 the convex secondary); the relay's radii are CODE V
signs along the light (as `Lens` and `lens_emit` have them); the deck writes KrElt = -R.

Neither function calls the engine.  MATLAB's `tand` is `mlmath._tand`, `sin`, `cos` and `deg2rad` are
`mlmath.sin`, `mlmath.cos` and `x*(pi/180)`; every number in the deck goes through `mltext.sprintf`.  `Telescope` is
`pymacos.design.telescope.Telescope` (the closed form: `.spec["derived"]`, in metres).
"""
import math
import warnings

import numpy as np

from . import mlmath
from .errors import DesignError, DesignWarning
from .glass import glass
from .lens import Lens, _any_eq, _div, _fail, _nm, _scalar
from .mltext import sprintf
from .telescope import Telescope

_NAN = math.nan


# ---- the validators of MATLAB's `arguments` blocks -------------------------------------------------------------------
def _verr(ident, name, what):
    return DesignError("MATLAB:validators:" + ident,
                       "Invalid value for '%s' argument. Value must be %s." % (name, what))


def _positive(x, name):
    if not (x > 0):
        raise _verr("mustBePositive", name, "positive")


def _nonnegative(x, name):
    if not (x >= 0):
        raise _verr("mustBeNonnegative", name, "nonnegative")


def _char(x, name):
    if not isinstance(x, str):
        raise DesignError("MATLAB:validation:UnableToConvert", "Invalid value for '%s' argument. Value must be text."
                          % name)
    return x


def _arr(x):
    """A calib value as a flat float array (None is MATLAB's [])."""
    if x is None:
        return np.zeros(0)
    return np.asarray(x, dtype=float).reshape(-1)


# =====================================================================================================================
# cass_camera
# =====================================================================================================================
def ynu_(S, y1, u0):
    """cass_camera.m `ynu_`: y-nu in global z with signed indices: y(k) at surface k, u(k) after it.  `S` is the list
    of surface dicts (`z`, `c`, `n_after`).  Returns the arrays `y`, `u`."""
    N = len(S)
    y = np.zeros(N)
    u = np.zeros(N)
    n = 1.0
    uu = u0
    y[0] = y1
    for k in range(N):
        if k > 0:
            y[k] = y[k - 1] + u[k - 1] * (S[k]["z"] - S[k - 1]["z"])
        np_ = S[k]["n_after"]
        uu = _div(n * uu - (y[k] * (np_ - n)) * S[k]["c"], np_)
        u[k] = uu
        n = np_
    return y, u


def cass_camera(family="rc", D=350, primary_fnum=_NAN, telescope_fnum=_NAN, bfd=_NAN, mirrors=None, K1=_NAN, K2=_NAN,
                relay=None, obscuration=0, lambda_nm=700, image=_NAN, field_deg=0, name="camera"):
    """MATLAB `C = macos.design.cass_camera(...)` (cass_camera.m): a two-mirror camera with a refractive relay, traced
    paraxially in global z (signed indices: n < 0 while the light travels -z).  Lengths mm, `lambda_nm` nm,
    `field_deg` degrees.  Light enters along +z; primary vertex z = 0, secondary vertex z = -sep.

    The mirrors come from `family` ('cassegrain' or 'rc'), `D`, `primary_fnum`, `telescope_fnum` and `bfd` through
    `Telescope`'s closed form, or are given outright in `mirrors` (a dict `R1 K1 R2 K2 sep`; radii unsigned in the
    result; None or {} is MATLAB's empty struct); `K1`, `K2` (when finite) override the conics.  `relay` is a list of
    `(Lens, z_front)` pairs: each lens's surface 1 sits `z_front` behind the primary vertex.  `obscuration` is the
    secondary's shadow radius as a fraction of D/2.  `image` NaN: the paraxial focus.

    Returns the dict `C`: `name D mirrors telescope relay obscuration surf par lambda_nm`.  `surf` is a list of dicts
    (`name kind z c K n_after lens k`, `lens` and `k` 1-based, 0 for a mirror); `par` is a dict `efl fno z_img
    z_paraxial bfl yP_unit z_xp Dxp telescope hole lambda_nm y u yc uc` (`telescope`: `efl z_focus relay_mag`; `hole`:
    `r_beam_axis r_need field_deg r_shadow clears`; the four arrays are the marginal and chief heights `y`, `yc` at
    and slopes `u`, `uc` after each surface).  Warns `macos:design:cass_camera:hole` (a `DesignWarning`) when the
    returning beam needs a larger hole than the shadow.  Refusals are MATLAB's: the validators'
    `MATLAB:validators:*` and the asserts' empty identifier."""
    # ---- the `arguments` block, in its order
    family = _char(family, "family")
    D = _scalar(D, "D")
    _positive(D, "D")
    primary_fnum = _scalar(primary_fnum, "primary_fnum")
    telescope_fnum = _scalar(telescope_fnum, "telescope_fnum")
    bfd = _scalar(bfd, "bfd")
    if mirrors is None:
        mirrors = {}
    if not isinstance(mirrors, dict):
        raise DesignError("MATLAB:validation:UnableToConvert", "Invalid value for 'mirrors' argument. Value must be a "
                          "struct.")
    K1 = _scalar(K1, "K1")
    K2 = _scalar(K2, "K2")
    if relay is None:
        relay = []
    if not isinstance(relay, (list, tuple)):
        raise DesignError("MATLAB:validation:UnableToConvert", "Invalid value for 'relay' argument. Value must be a "
                          "cell array.")
    obscuration = _scalar(obscuration, "obscuration")
    _nonnegative(obscuration, "obscuration")
    if not (obscuration < 1):
        raise _verr("mustBeLessThan", "obscuration", "less than 1")
    lambda_nm = _scalar(lambda_nm, "lambda_nm")
    _positive(lambda_nm, "lambda_nm")
    image = _scalar(image, "image")
    field_deg = _scalar(field_deg, "field_deg")
    _nonnegative(field_deg, "field_deg")
    name = _char(name, "name")

    tel = {"family": family, "m": _NAN, "beta": _NAN, "source": ""}
    if len(mirrors) == 0:
        if not all(math.isfinite(v) for v in (primary_fnum, telescope_fnum, bfd)):
            _fail("cass_camera: give primary_fnum, telescope_fnum and bfd (or 'mirrors')")
        t = Telescope(family=family, aperture_diameter_mm=D, system_fnum=telescope_fnum, primary_fnum=primary_fnum,
                      BFD_mm=bfd)
        # An N-mirror family (`tma`) has no two-mirror `derived` values: MATLAB's outcome is not evident from the source
        # (cass_camera.m 77 to 81), so the identifier is the field-name error's and the text is NOT PINNED.
        d = t.spec.get("derived", None)
        if d is None:
            raise DesignError("MATLAB:nonExistentField", 'Unrecognized field name "derived".')
        for fld in ("R1", "K1", "R2", "K2", "sep", "m", "beta"):      # MATLAB reads them in this order
            if fld not in d:
                raise DesignError("MATLAB:nonExistentField", 'Unrecognized field name "%s".' % fld)
        M = {"R1": abs(d["R1"]) * 1e3, "K1": d["K1"], "R2": abs(d["R2"]) * 1e3, "K2": d["K2"], "sep": d["sep"] * 1e3}
        tel["m"] = d["m"]
        tel["beta"] = d["beta"]
        tel["family"] = t.spec["family"]
        tel["source"] = "macos.design.Telescope closed form"
    else:
        M = dict(mirrors)
        if not all(k in M for k in ("R1", "K1", "R2", "K2", "sep")):
            _fail("cass_camera: mirrors needs R1 K1 R2 K2 sep")
        M["R1"] = abs(M["R1"])
        M["R2"] = abs(M["R2"])
        tel["family"] = "given"
        tel["source"] = "mirrors given"
    if math.isfinite(K1):
        M["K1"] = K1
    if math.isfinite(K2):
        M["K2"] = K2
    if not (M["sep"] > 0 and M["sep"] < M["R1"] / 2):
        _fail("cass_camera: the secondary must sit inside the primary focus (0 < sep < R1/2)")

    # ---- the surface list in light order, global z
    S = [{"name": "M1", "kind": "mirror", "z": 0.0, "c": _div(-1, M["R1"]), "K": M["K1"], "n_after": -1.0,
          "lens": 0, "k": 0},
         {"name": "M2", "kind": "mirror", "z": -M["sep"], "c": _div(-1, M["R2"]), "K": M["K2"], "n_after": 1.0,
          "lens": 0, "k": 0}]
    relay = list(relay)
    if len(relay) == 2 and isinstance(relay[0], Lens):    # the flat [L, z] is MATLAB's 1 x 2 cell {L, z}: one row
        relay = [tuple(relay)]
    if not (len(relay) == 0 or all(isinstance(r, (list, tuple)) and len(r) == 2 for r in relay)):
        _fail("cass_camera: relay is an N x 2 cell {Lens, z_front}")
    zlast = -math.inf
    for j in range(1, len(relay) + 1):
        L = relay[j - 1][0]
        z0 = relay[j - 1][1]
        if not isinstance(L, Lens):
            _fail(sprintf("cass_camera: relay{%d,1} must be a macos.design.Lens", j))
        if not (z0 > zlast):
            _fail(sprintf("cass_camera: relay element %d starts at z = %g, inside the element before it", j, z0))
        n = np.concatenate([L.index(lambda_nm), [1.0]])
        nm = L.names()
        for k in range(1, L.N + 1):
            S.append({"name": nm[k - 1], "kind": "lens", "z": z0 + L.z[k - 1], "c": _div(1, L.R[k - 1]),
                      "K": L.K[k - 1], "n_after": n[k - 1], "lens": j, "k": k})
        zlast = z0 + L.span
    if len(relay) > 0:
        if not (S[2]["z"] > 0):
            _fail("cass_camera: the relay must sit behind the primary vertex (z > 0)")

    # ---- paraxial: the marginal ray (y = D/2 at the primary) and the chief (through its vertex)
    ym, um = ynu_(S, D / 2, 0)
    yc, uc = ynu_(S, 0, 1)
    efl = _div(-(D / 2), S[-1]["n_after"] * um[-1])
    z_par = S[-1]["z"] - _div(ym[-1], um[-1])
    z_img = image
    if math.isnan(z_img):
        z_img = z_par
    # the two-mirror telescope alone
    ym2, um2 = ynu_(S[0:2], D / 2, 0)
    f_tel = _div(-(D / 2), um2[-1])
    z_tel = S[1]["z"] - _div(ym2[-1], um2[-1])
    # the chief at the image plane, per tan(theta) (u0 = 1: linear in the slope)
    yP_unit = yc[-1] + uc[-1] * (z_img - S[-1]["z"])
    # exit pupil: where the image-space chief crosses the axis
    z_xp = S[-1]["z"] - _div(yc[-1], uc[-1])
    Dxp = 2 * abs(ym[-1] + um[-1] * (z_xp - S[-1]["z"]))

    # ---- the primary's hole: the returning beam at z = 0 against the shadow there (after surface 2)
    r_beam0 = abs(ym[1] + um[1] * (0 - S[1]["z"]))
    r_chief = abs(yc[1] + uc[1] * (0 - S[1]["z"])) * float(mlmath._tand(field_deg))
    r_need = r_beam0 + r_chief
    r_shadow = obscuration * D / 2
    hole = {"r_beam_axis": float(r_beam0), "r_need": float(r_need), "field_deg": field_deg,
            "r_shadow": float(r_shadow), "clears": bool(r_need <= r_shadow)}
    if r_shadow > 0 and not hole["clears"]:
        warnings.warn(DesignWarning(
            "macos:design:cass_camera:hole",
            sprintf("cass_camera: the returning beam needs a %.4g mm hole at the primary, larger than the %.4g mm "
                    "shadow (aperture is lost to the hole)", r_need, r_shadow)))

    par = {"efl": float(efl), "fno": _div(efl, D), "z_img": float(z_img), "z_paraxial": float(z_par),
           "bfl": float(z_par - S[-1]["z"]), "yP_unit": float(yP_unit), "z_xp": float(z_xp), "Dxp": float(Dxp),
           "telescope": {"efl": float(f_tel), "z_focus": float(z_tel), "relay_mag": _div(efl, f_tel)},
           "hole": hole, "lambda_nm": lambda_nm, "y": ym, "u": um, "yc": yc, "uc": uc}
    return {"name": name, "D": D, "mirrors": M, "telescope": tel, "relay": relay, "obscuration": obscuration,
            "surf": S, "par": par, "lambda_nm": lambda_nm}


# =====================================================================================================================
# camera_emit
# =====================================================================================================================
def hdr_(w, ie, name, elt, srf, kr, kc, psi, z, nm):
    """camera_emit.m `hdr_`: the first lines of an element (name, type, surface, KrElt, KcElt, psiElt, VptElt, RptElt)."""
    w("             iElt=  %d", ie)
    w("          EltName=  %s", name)
    w("          Element=  %s", elt)
    w("          Surface=  %s", srf)
    w("            KrElt=  %s", nm(kr))
    w("            KcElt=  %s", nm(kc))
    w("           psiElt=  %s  %s  %s", nm(psi[0]), nm(psi[1]), nm(psi[2]))
    w("           VptElt=  0.0E+00  0.0E+00  %s", nm(z))
    w("           RptElt=  0.0E+00  0.0E+00  %s", nm(z))


def ftr_(w):
    """camera_emit.m `ftr_`: the last lines of a mirror, relay or shadow element."""
    w("           ApType=  None")
    w("         PropType=  Geometric")
    w("             zElt=  1.0E+22")
    w("          nECoord=  -6")


def tail_(w, nm, ie, name, elt, srf, kr, z, extinc, zelt, var_fp):
    """camera_emit.m `tail_`: one element of the deck's tail (image Return, exit-pupil Return, FocalPlane)."""
    w("             iElt=  %d", ie)
    w("          EltName=  %s", name)
    w("          Element=  %s", elt)
    w("          Surface=  %s", srf)
    w("            KrElt=  %s", nm(kr))
    w("            KcElt=  0.0E+00")
    w("           psiElt=  0.0E+00  0.0E+00  1.0E+00")
    w("           VptElt=  0.0E+00  0.0E+00  %s", nm(z))
    w("           RptElt=  0.0E+00  0.0E+00  %s", nm(z))
    w("           IndRef=  1.0E+00")
    w("           Extinc=  %s", nm(extinc))
    if var_fp:
        w("           VarElt=  0 0 0 0 0 1 0 0")
    w("            nCoat=  0")
    w("             xObs=  1.0E+00  0.0E+00  0.0E+00")
    w("             nObs=  0")
    w("           ApType=  None")
    w("         PropType=  Geometric")
    w("             zElt=  %s", nm(zelt))
    w("          nECoord=  -6")


def camera_emit(C, path, nGridpts=63, standoff=100, calib=None, title=""):
    """MATLAB `E = macos.design.camera_emit(C, path, ...)` (camera_emit.m): write the camera `C` of `cass_camera` as a
    MACOS deck at `path` (BaseUnits mm, WaveUnits nm, light along +z, primary vertex z = 0, secondary z = -sep; the
    mirrors' KrElt = -R, KcElt = K, psiElt both -z; the relay as `lens_emit` writes it, KrElt = -R, psiElt +z) and
    return the element map `E`, a dict `iObs iM1 iM2 iStop iSurf iImgRet iXP iFP nElt path z_img z_src lambda_mm D
    finite standoff semidia P` (`P` = `z_ep`, `yP_unit`, for `lens_eval`).  `standoff` (mm) is the source's distance
    in front of the secondary's plane; `nGridpts` the pupil grid; `calib` a dict (None or {} = no CALIB block) with
    `fields_deg var_K var_sep var_R var_pos var_fp max_iters tol ray_grid fov_weights fex wavelengths_nm`.
    A refusal part-way leaves the file as MATLAB leaves it (the lines written so far).  Refusals: the validators'
    `MATLAB:validators:*` and the asserts' and errors' empty identifier."""
    # ---- the `arguments` block
    if not isinstance(C, dict):
        raise DesignError("MATLAB:validation:UnableToConvert", "Invalid value for 'C' argument. Value must be a "
                          "struct.")
    path = _char(path, "path")
    nGridpts = _scalar(nGridpts, "nGridpts")
    if not (math.isfinite(nGridpts) and nGridpts == math.floor(nGridpts)):
        raise _verr("mustBeInteger", "nGridpts", "integer")
    _positive(nGridpts, "nGridpts")
    standoff = _scalar(standoff, "standoff")
    _positive(standoff, "standoff")
    cal = {} if calib is None else calib
    if not isinstance(cal, dict):
        raise DesignError("MATLAB:validation:UnableToConvert", "Invalid value for 'calib' argument. Value must be a "
                          "struct.")
    title = _char(title, "title")
    do_opt = len(cal) > 0
    dflt = {"fields_deg": 0, "var_K": [], "var_sep": False, "var_R": [], "var_pos": [], "var_fp": False,
            "max_iters": 3000, "tol": [], "ray_grid": [], "fov_weights": [], "fex": True, "wavelengths_nm": []}
    if do_opt:
        for key in cal:
            if key not in dflt:
                _fail(sprintf("camera_emit: unknown calib field %s", key))
            dflt[key] = cal[key]
        for key in ("var_K", "var_R", "var_pos", "tol", "ray_grid", "fov_weights", "wavelengths_nm"):
            if dflt[key] is None:                         # None is MATLAB's [] ("not given")
                dflt[key] = np.zeros(0)
        cal = dflt
    S = C["surf"]
    M = C["mirrors"]
    D = C["D"]
    lam = C["lambda_nm"]
    iR = [q for q in range(len(S)) if S[q]["kind"] == "lens"]        # relay surfaces in S
    NR = len(iR)
    if do_opt:
        both = np.intersect1d(_arr(cal["var_R"]), _arr(cal["var_pos"]))
        if both.size > 0:
            _fail(sprintf("camera_emit: relay surface %d carries both a radius and a position DOF (CALIB fails; "
                          "notes/calib.md)", both[0]))
        rng = np.arange(1, NR + 1, dtype=float)
        if not (bool(np.all(np.isin(_arr(cal["var_R"]), rng))) and bool(np.all(np.isin(_arr(cal["var_pos"]), rng)))):
            _fail(sprintf("camera_emit: relay surface index out of 1..%d", NR))
        if not bool(np.all(np.isin(_arr(cal["var_K"]), [1.0, 2.0]))):
            _fail("camera_emit: var_K names mirrors 1 (primary) and 2 (secondary)")
    z_img = C["par"]["z_img"]
    z_xp0 = C["par"]["z_xp"]
    if not math.isfinite(z_xp0):
        z_xp0 = z_img - 1e6
    z_xp0 = z_img - abs(z_img - z_xp0)
    z_src = -M["sep"] - standoff
    nm = _nm

    try:
        fh = open(path, "w", encoding="utf-8", newline="")
    except OSError:
        _fail(sprintf("camera_emit: cannot write %s", path))
    buf = []

    def w(fmt, *args):                                    # MATLAB: fprintf(fid, [fmt '\n'], args...)
        buf.append(sprintf(fmt + "\n", *args))

    try:
        E = _camera_emit_body(C, path, w, nm, cal, do_opt, S, M, D, lam, iR, NR, z_img, z_xp0, z_src, standoff,
                              nGridpts, title)
    finally:
        fh.write("".join(buf))
        fh.close()
    return E


def _camera_emit_body(C, path, w, nm, cal, do_opt, S, M, D, lam, iR, NR, z_img, z_xp0, z_src, standoff, nGridpts,
                      title):
    ttl = title
    if len(ttl) == 0:
        ttl = C["name"]
    w("%% %s -- emitted by macos.design.cass_camera / camera_emit", ttl)
    w("%% Mirrors (%s): R1 %.10g K1 %.10g, R2 %.10g K2 %.10g, separation %.10g mm; D %.6g mm, obscuration %.6g.",
      C["telescope"]["source"], M["R1"], M["K1"], M["R2"], M["K2"], M["sep"], D, C["obscuration"])
    for j in range(1, len(C["relay"]) + 1):
        L = C["relay"][j - 1][0]
        w("%% Relay %d (%s) at z = %.10g: R [%s] t [%s]", j, L.name, C["relay"][j - 1][1],
          " ".join(sprintf("%.10g", r) for r in L.R), " ".join(sprintf("%.10g", v) for v in L.t))
    w("%% Paraxial at %.6g nm: EFL %.10g mm, f/%.6g, image z %.10g, exit pupil z %.10g.", lam,
      C["par"]["efl"], C["par"]["fno"], z_img, C["par"]["z_xp"])
    w("%% Source Definition")
    w("        ChfRayDir=  0.0E+00  0.0E+00  1.0E+00")
    w("        ChfRayPos=  0.0E+00  0.0E+00  %s", nm(z_src))
    w("          zSource=  1.0E+22")
    w("        BaseUnits=  mm")
    w("        WaveUnits=  nm")
    w("           IndRef=  1.0E+00")
    w("           Extinc=  0.0E+00")
    wls = _arr(cal["wavelengths_nm"]) if do_opt else np.zeros(0)
    if do_opt and wls.size > 0:
        wl = [lam] + [float(v) for v in wls if v != lam]
        for q in wl:
            w("       OptWaveLen=  %s", nm(q))
    else:
        w("          Wavelen=  %s", nm(lam))
    w("             Flux=  1.0E+00")
    w("         Aperture=  %s", nm(D))
    w("         Obscratn=  0.0E+00")
    w("         GridType=  Circular")
    w("         nGridpts=  %d", nGridpts)
    w("            xGrid=  1.0E+00  0.0E+00  0.0E+00")
    w("            yGrid=  0.0E+00  1.0E+00  0.0E+00")
    hasObs = 1 if C["obscuration"] > 0 else 0
    nElt = hasObs + 2 + NR + 3
    iObs = 0
    ie = 0
    iXPe = hasObs + 2 + NR + 2
    if do_opt:
        w("        OptTarget=  WFE")
        w("         OptWFElt=  %d", iXPe)
        w("       OptMaxItrs=  %d", cal["max_iters"])
        if _arr(cal["tol"]).size > 0:
            w("           OptTol=  %s", nm(_arr(cal["tol"])))
        if cal["fex"]:
            w("           OptFEX=  Yes")
        else:
            w("           OptFEX=  No")
        if _arr(cal["ray_grid"]).size > 0:
            w("       OptRayGrid=  %d", _arr(cal["ray_grid"]))
        fd = _arr(cal["fields_deg"])
        fo = [float(v) for v in fd if v > 0]
        for th in fo:
            rad = th * (math.pi / 180)
            d = [0.0, float(mlmath.sin(rad)), float(mlmath.cos(rad))]
            fac = -_div(0 - z_src, d[2])
            cp = [fac * d[0], fac * d[1], fac * d[2]]         # on the source plane, aimed at the primary vertex
            w("     OptChfRayDir=  %s  %s  %s", nm(d[0]), nm(d[1]), nm(d[2]))
            w("     OptChfRayPos=  %s  %s  %s", nm(cp[0]), nm(cp[1]), nm(cp[2]))
        fw = _arr(cal["fov_weights"])
        if fw.size > 0:
            if not (fw.size == 1 + len(fo) and bool(np.all(fw > 0))):
                _fail(sprintf("camera_emit: fov_weights needs %d positive weights (on-axis first)", 1 + len(fo)))
            w("         OptFOVWt=  %s", "  ".join(nm(v) for v in fw))
        else:
            w("         OptFOVWt=  %s", ("1 " * (1 + len(fo))).strip())
    w("%% Element Definitions")
    w("             nElt=  %d", nElt)
    if hasObs:
        ie = ie + 1
        iObs = ie
        hdr_(w, ie, "SecObs", "Obscuring", "Flat", -1e22, 0, [0, 0, 1], -M["sep"], nm)
        w("           IndRef=  1.0E+00")
        w("           Extinc=  1.0E+22")
        w("            nCoat=  0")
        w("             xObs=  1.0E+00  0.0E+00  0.0E+00")
        w("             nObs=  1")
        w("          ObsType=  Circle")
        w("           ObsVec=  %s  0.0E+00  0.0E+00", nm(C["obscuration"] * D / 2))
        ftr_(w)
    mir = [("M1", M["R1"], M["K1"], 0.0), ("M2", M["R2"], M["K2"], -M["sep"])]
    iMir = [0, 0]
    for q in (1, 2):
        ie = ie + 1
        iMir[q - 1] = ie
        hdr_(w, ie, mir[q - 1][0], "Reflector", "Conic", -mir[q - 1][1], mir[q - 1][2], [0, 0, -1], mir[q - 1][3], nm)
        w("           IndRef=  1.0E+00")
        w("           Extinc=  1.0E+22")
        if do_opt:
            m = [0] * 8
            m[7] = int(_any_eq(cal["var_K"], q))
            m[5] = int(q == 2 and bool(cal["var_sep"]))
            if any(m):
                w("           VarElt=  %s", " ".join(sprintf("%d", v) for v in m))
            if q == 1:
                w("           ApStop=  0.0E+00  0.0E+00")
        w("            nCoat=  0")
        w("             xObs=  1.0E+00  0.0E+00  0.0E+00")
        w("             nObs=  0")
        ftr_(w)
    iSurf = np.zeros(NR)
    for r in range(1, NR + 1):
        s = S[iR[r - 1]]
        ie = ie + 1
        iSurf[r - 1] = ie
        L = C["relay"][s["lens"] - 1][0]
        k = s["k"]
        if math.isfinite(L.R[k - 1]):
            hdr_(w, ie, s["name"], "Refractor", "Conic", -L.R[k - 1], L.K[k - 1], [0, 0, 1], s["z"], nm)
        else:
            hdr_(w, ie, s["name"], "Refractor", "Flat", -1e22, 0, [0, 0, 1], s["z"], nm)
        if k < L.N:
            n_k, G = glass(L.glass[k - 1], lam)
        else:
            n_k = 1.0
            G = {"B": np.zeros(0)}
        w("           IndRef=  %s", nm(n_k))
        if np.size(G["B"]) > 0:
            w("         GlassElt=  %s", G["name"])
            w("        GlassType=  Sellmeier")
            w("        GlassCoef=  %s", "  ".join(sprintf("%.12G", v) for v in np.concatenate([G["B"], G["C"]])))
        w("           Extinc=  0.0E+00")
        if do_opt:
            m = [0] * 8
            m[5] = int(_any_eq(cal["var_pos"], r))
            m[6] = int(_any_eq(cal["var_R"], r))
            if m[6] and not math.isfinite(L.R[k - 1]):
                _fail(sprintf("camera_emit: relay surface %d is plano; a radius DOF needs a curved seed", r))
            if any(m):
                w("           VarElt=  %s", " ".join(sprintf("%d", v) for v in m))
        w("            nCoat=  0")
        w("             xObs=  1.0E+00  0.0E+00  0.0E+00")
        w("             nObs=  0")
        ftr_(w)
    var_fp = bool(do_opt and cal["var_fp"])
    tail_(w, nm, ie + 1, "ImgReturn", "Return", "Flat", -1e22, z_img, 1e22, 1e22, False)
    tail_(w, nm, ie + 2, "ExitPupil", "Return", "Conic", -(z_img - z_xp0), z_xp0, 1e22, abs(z_img - z_xp0), False)
    tail_(w, nm, ie + 3, "Image", "FocalPlane", "Flat", -1e22, z_img, 0, 1e22, var_fp)
    w("")
    w("         nOutCord=  5")
    w("             Tout=  1.0D+00  0.0D+00  0.0D+00  0.0D+00  0.0D+00  0.0D+00  0.0D+00")
    w("                    0.0D+00  1.0D+00  0.0D+00  0.0D+00  0.0D+00  0.0D+00  0.0D+00")
    w("                    0.0D+00  0.0D+00  0.0D+00  1.0D+00  0.0D+00  0.0D+00  0.0D+00")
    w("                    0.0D+00  0.0D+00  0.0D+00  0.0D+00  1.0D+00  0.0D+00  0.0D+00")
    w("                    0.0D+00  0.0D+00  0.0D+00  0.0D+00  0.0D+00  0.0D+00  1.0D+00")
    if not (ie + 3 == nElt and ie + 2 == iXPe):
        _fail("camera_emit: element count")
    return {"iObs": iObs, "iM1": iMir[0], "iM2": iMir[1], "iStop": iMir[0], "iSurf": iSurf, "iImgRet": ie + 1,
            "iXP": ie + 2, "iFP": ie + 3, "nElt": nElt, "path": path, "z_img": z_img, "z_src": z_src,
            "lambda_mm": lam * 1e-6, "D": D, "finite": False, "standoff": -z_src, "semidia": np.full(NR, math.inf),
            "P": {"z_ep": 0.0, "yP_unit": C["par"]["yP_unit"]}}
