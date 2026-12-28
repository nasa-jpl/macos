"""Slice S3 of step D5: the deck writer (a port of `emit_`, `surf_frame_`, and the parts of `build` and `save` that
need no engine).  TEL is app/mmacos/src/+macos/+design/Telescope.m of the MATLAB library.

The text is MATLAB's, character for character.  MATLAB's `sprintf` formats are C's; Python's `%` is the same for
finite numbers.  Where they differ (Inf and NaN print as `Inf`, `NaN` in MATLAB and as `inf`/`INF`, `nan`/`NAN` in
Python; `%d` of a number that is not whole prints in `%e` form in MATLAB) the helpers below follow MATLAB.
"""
import math

import numpy as np

from ..errors import DesignError
from ..mlmath import sin as ml_sin
from ..mltext import sprintf
from .mlinalg import cross3, dot3, norm3


# --- MATLAB's sprintf, for one number ------------------------------------------------------------------------------
def _f(fmt, x):
    """`sprintf(fmt, x)` for an `%.nE` or `%.ng` format."""
    return sprintf(fmt, float(x))


def _E16(x):
    return _f("%.16E", x)


def _d(x):
    """`sprintf('%d', x)` of a double: a whole number prints as an integer, any other number in `%e` form."""
    return sprintf("%d", float(x))


def _v3(a, b, c):
    """TEL 3756: `v3`."""
    return sprintf("%s  %s  %s", _E16(a), _E16(b), _E16(c))


def _v6(u, w):
    """TEL 3757: `v6`."""
    return "  ".join(_E16(x) for x in (u[0], u[1], u[2], w[0], w[1], w[2]))


def _row(fmt, vals):
    """`strtrim(sprintf('<fmt> ', vals))`: the numbers joined with one space."""
    return " ".join(fmt(x) for x in vals)


def _has(v):
    """`~isempty(v)` for a field that is None or an array."""
    return v is not None and np.size(v) > 0


def _any_eq(vec, k):
    """`any(vec == k)`."""
    return vec is not None and bool(np.any(np.asarray(vec, dtype=float) == k))


def _find_first(vec, k):
    """`find(vec == k, 1)` as a 0-based index."""
    return int(np.flatnonzero(np.asarray(vec, dtype=float) == k)[0])


class TelescopeEmit:
    """Slice S3.  Writes the prescription file ("deck") of a telescope: `emit_`, `surf_frame_`, `save`.  No ray is
    traced and the engine is never started here; `build` (which also loads the deck) moved to slice S4's
    TelescopeTrace (trace.py)."""

    # --------------------------------------------------------------------------------------------------------
    def save(self, path):
        """TEL 707 to 711: write the deck without validating it: `build(path, validate=False)`.  `build` itself
        is in trace.py (slice S4: it loads the deck into the engine)."""
        return self.build(path, validate=False)

    # --------------------------------------------------------------------------------------------------------
    def surf_frame_(self, psi):
        """TEL 3192 to 3205: the local surface frame [x y z] (columns, global coordinates) for the element's TElt:
        Z along the outward surface normal `psi` at the pole, X and Y tangent, right-handed.  Returns a 3 x 3
        array.  Arithmetic as MATLAB rounds it (mlinalg)."""
        psi = np.asarray(psi, dtype=float).reshape(-1)
        n = norm3(psi)
        z = np.array([psi[0] / n, psi[1] / n, psi[2] / n])
        yhat = np.array([0.0, 1.0, 0.0])
        if abs(z[1]) > 0.95:
            yhat = np.array([1.0, 0.0, 0.0])                      # avoid psi ~ y degeneracy
        c = dot3(yhat, z)
        y = np.array([yhat[0] - c * z[0], yhat[1] - c * z[1], yhat[2] - c * z[2]])
        ny = norm3(y)
        y = np.array([y[0] / ny, y[1] / ny, y[2] / ny])
        x = cross3(y, z)                                          # right-handed: x = y x z
        return np.column_stack([x, y, z])

    # --------------------------------------------------------------------------------------------------------
    def emit_(self):
        """TEL 3740 to 4113: render the spec to MACOS .in text (full double precision).  Lengths in metres, angles
        in radians, as the spec holds them.  Element numbers `k` in the optimizer's lists (`var_elts`,
        `asph_elts`, `zern_elts`) are MATLAB's 1-based ones, as in the spec."""
        sp = self._spec
        D = sp["in"]["D"]
        # Source standoff: the collimated source just ahead of the FRONTMOST optic (TEL 3746 to 3755)
        zmin = min(float(e["Vpt"][2]) for e in sp["elt"])
        stand = max(1.0 * D, -zmin + 0.25 * D)
        opt = sp.get("opt")
        has_opt = "opt" in sp

        by = 0.0
        if "field_bias" in sp:
            by = sp["field_bias"]
        bx = 0.0                                                  # no x field-bias design knob
        apdy = 0.0
        if "aperture_decenter" in sp:
            apdy = sp["aperture_decenter"]
        if "trace_field" in sp:                                   # transient: emit for ONE field point
            tf = sp["trace_field"]
            bx = float(tf[0])
            by = float(tf[1])
        sbx = ml_sin(bx)
        sby = ml_sin(by)
        cdir = [sbx, sby, math.sqrt(max(0.0, 1 - sbx * sbx - sby * sby))]
        apst = [0.0, apdy, 0.0]                                   # aperture-stop centre (global)
        cpos = [apst[i] - stand * cdir[i] for i in range(3)]      # chief ray back-projected through the stop
        L = []
        L.append("% MACOS prescription emitted by macos.design.Telescope (family=" + sp["family"] + ")")
        L.append("% Source Definition")
        L.append("        ChfRayDir=  " + _v3(*cdir))
        L.append("        ChfRayPos=  " + _v3(*cpos))
        L.append("          zSource=1.0E+22")
        L.append("        BaseUnits=  m")
        L.append("        WaveUnits=  m")
        L.append("           IndRef=1.0E+00")
        L.append("           Extinc=0.0E+00")
        L.append("          Wavelen=" + _E16(sp["wavelength"]))
        L.append("             Flux=1.0E+00")
        L.append("         Aperture=" + _E16(D))
        L.append("         Obscratn=0.0E+00")
        L.append("         ApStop=  " + _v3(*apst))
        L.append("         GridType=  Circular")
        L.append("         nGridpts=  " + _d(sp["sampling"]))
        L.append("            xGrid=  " + _v3(1, 0, 0))
        L.append("            yGrid=  " + _v3(0, 1, 0))
        # --- native multi-field optimization block (when configured; TEL 3802 to 3828) ---
        if has_opt:
            o = opt
            L.append("        OptTarget=  " + o["target"])
            L.append("         OptWFElt=  " + _d(o["wf_elt"]))
            L.append("       OptMaxItrs=  " + _d(o["max_iters"]))
            if "tol" in o and _has(o["tol"]):
                L.append("           OptTol=  " + _f("%.6E", o["tol"]))
            fex = False
            if "fex" in o and _has(o["fex"]):
                fex = bool(o["fex"])
            if fex:
                L.append("           OptFEX=  Yes")
            else:
                L.append("           OptFEX=  No")
            fields = np.asarray(o["fields"], dtype=float)
            if fields.ndim == 1:
                fields = fields.reshape(-1, 3) if fields.size else fields.reshape(0, 3)
            for j in range(fields.shape[0]):
                d = fields[j]
                cp = [apst[i] - stand * d[i] for i in range(3)]   # through the (decentered) stop
                L.append("     OptChfRayDir=  " + _v3(d[0], d[1], d[2]))
                L.append("     OptChfRayPos=  " + _v3(cp[0], cp[1], cp[2]))
            L.append("         OptFOVWt=  " + "  ".join(_f("%.6g", w) for w in np.asarray(o["weights"], float).reshape(-1)))
        L.append("% Element Definitions")
        L.append("             nElt=  " + _d(len(sp["elt"])))
        for k0, e in enumerate(sp["elt"]):
            k = k0 + 1                                            # MATLAB's element number
            L.append("             iElt=  " + _d(k))
            L.append("          EltName=  " + e["name"])
            L.append("          Element=  " + e["kind"])
            asph = e.get("asph")
            hasAsph = (_has(asph)
                       and (bool(np.any(np.asarray(asph, dtype=float) != 0))
                            or (has_opt and "asph_elts" in opt and _any_eq(opt["asph_elts"], k))))
            ff = e.get("freeform")
            hasFree = isinstance(ff, dict) and "modes" in ff and _has(ff["modes"])
            if e["kind"] == "FocalPlane" or abs(e["Kr"]) >= 1e21:
                L.append("          Surface=  Flat")
            elif hasFree:
                L.append("          Surface=  Zernike")
            elif hasAsph:
                L.append("          Surface=  Aspheric")
            else:
                L.append("          Surface=  Conic")
            L.append("            KrElt=" + _E16(e["Kr"]))
            L.append("            KcElt=" + _E16(e["Kc"]))
            if hasFree:
                ft = "ANSI"
                if "type" in ff and ff["type"] is not None and len(ff["type"]) > 0:
                    ft = ff["type"]
                zm = np.asarray(ff["modes"], dtype=float).reshape(-1)
                zc = np.asarray(ff["coef"], dtype=float).reshape(-1)
                # an asphere AND a freeform cannot yet be emitted exactly: REFUSE (TEL 3880 to 3899)
                if hasAsph:
                    raise DesignError(
                        "macos:design:Telescope:asphZernNotYet",
                        "mirror %s has BOTH an asphere and a Zernike freeform; "
                        "exact co-emit (FreeForm MonZern channel) is not landed yet "
                        "-- see challenges/dyson5/NOTE_asph_zernike_fold.md. "
                        "Solve the symmetric content as Zernike modes {defocus, spherical} "
                        "instead, or clear .asph." % e["name"])
                nz = zc.size
                L.append("         ZernType=  " + ft)
                L.append("        nZernCoef=  " + _d(nz))
                # ZernModes on ONE line (TEL 3903 to 3907)
                L.append("        ZernModes=  " + _row(_d, zm))
                L.append("         ZernCoef=  " + _row(_E16, zc[:min(6, nz)]))
                for g in range(7, nz + 1, 6):                     # MATLAB: for g = 7:6:nz
                    L.append("                   " + _row(_E16, zc[g - 1:min(g + 5, nz)]))
                # an explicit freeform lmon wins over the body ap_r (TEL 3915 to 3919)
                lz = e["ap_r"]
                if "lmon" in ff and _has(ff["lmon"]) and not math.isnan(float(np.asarray(ff["lmon"]).reshape(-1)[0])):
                    lz = float(np.asarray(ff["lmon"]).reshape(-1)[0])
                L.append("             lMon=" + _E16(lz))
                nrmz = e["psi"]
                if _has(e.get("nrm")):
                    nrmz = e["nrm"]
                Rz = self.surf_frame_(nrmz)
                pz = e["Vpt"]
                if _has(e.get("pole")):
                    pz = e["pole"]
                L.append("             pMon=  " + _v3(pz[0], pz[1], pz[2]))
                L.append("             xMon=  " + _v3(Rz[0, 0], Rz[1, 0], Rz[2, 0]))
                L.append("             yMon=  " + _v3(Rz[0, 1], Rz[1, 1], Rz[2, 1]))
                L.append("             zMon=  " + _v3(Rz[0, 2], Rz[1, 2], Rz[2, 2]))
            if hasAsph and not hasFree:
                # conic base + AsphCoef, in groups of 4 per line; the count first (TEL 3937 to 3947)
                a = np.asarray(asph, dtype=float).reshape(-1)
                na = a.size
                L.append("        nAsphCoef=  " + _d(na))
                L.append("         AsphCoef=  " + _row(_E16, a[:min(4, na)]))
                for g in range(5, na + 1, 4):                     # MATLAB: for g = 5:4:na
                    L.append("                    " + _row(_E16, a[g - 1:min(g + 3, na)]))
            # Off-axis section: RptElt is the section pole (TEL 3949 to 3961)
            pole = e["Vpt"]
            if _has(e.get("pole")):
                pole = e["pole"]
            L.append("           psiElt=  " + _v3(e["psi"][0], e["psi"][1], e["psi"][2]))
            L.append("           VptElt=  " + _v3(e["Vpt"][0], e["Vpt"][1], e["Vpt"][2]))
            L.append("           RptElt=  " + _v3(pole[0], pole[1], pole[2]))
            L.append("           IndRef=1.0E+00")
            L.append("           Extinc=0.0E+00")
            if has_opt and _any_eq(opt["var_elts"], k):
                # VarElt mask over [TIP TILT CLOCK DX DY PIST ROC CONIC] (TEL 3965 to 3977)
                if "dof_rows" in opt:
                    vi = _find_first(opt["var_elts"], k)
                    mask = np.asarray(opt["dof_rows"], dtype=float).reshape(-1, 8)[vi]
                else:
                    # MATLAB prints a matrix column by column; `dof_mask` is one row in every call the class
                    # makes (TEL 1690), and may be the user's N x 8 `dofs` (TEL 1168, 1353)
                    mask = np.asarray(opt["dof_mask"], dtype=float).reshape(-1, order="F")
                L.append("           VarElt=  " + _row(_d, mask))
            # CALIB even-asphere DOF: must FOLLOW the VarElt line (TEL 3983 to 3990)
            if has_opt and "asph_elts" in opt and _any_eq(opt["asph_elts"], k):
                at = np.asarray(opt["asph_terms"], dtype=float).reshape(-1)
                L.append("          OptAsph=  " + _d(at.size) + "  " + _row(_d, at))
            if has_opt and "zern_elts" in opt and _any_eq(opt["zern_elts"], k):
                zi = _find_first(opt["zern_elts"], k)
                zmd = np.asarray(opt["zern_modes"][zi], dtype=float).reshape(-1)
                L.append("          OptZern=  " + _d(zmd.size) + "  " + _row(_d, zmd))
            # Central perforation (set_hole): a real circular obscuration (TEL 3998 to 4014)
            hr = 0.0
            if "holes" in sp and len(sp["holes"]) > 0:
                for h in sp["holes"]:
                    if h["name"] == e["name"]:
                        hr = h["r"]
                        break
            if hr > 0:
                L.append("             nObs=  1")
                L.append("          ObsType=  Circle")
                L.append("           ObsVec=  " + _v3(hr, 0, 0))
            else:
                L.append("             nObs=  0")
            # Aperture (TEL 4015 to 4073)
            offaxis = (by != 0) or (apst[1] != 0)
            hasRect = _has(e.get("ap_rect"))
            hasCirc = _has(e.get("ap"))
            suppressed = ("declare_apertures" in sp and isinstance(sp["declare_apertures"], (list, tuple))
                          and e["name"] not in sp["declare_apertures"])
            if suppressed:
                L.append("           ApType=  None")
            elif hasRect:
                r = e["ap_rect"]
                L.append("           ApType=  Rectangular")
                L.append("            ApVec=  " + "  ".join(_E16(r[i]) for i in range(4)))
            elif hasCirc:
                L.append("           ApType=  Circular")
                L.append("            ApVec=  " + _v3(e["ap"][0], e["ap"][1], e["ap"][2]))
            elif e["kind"] == "Reflector" and (offaxis or abs(e["Kr"]) >= 1e21):
                L.append("           ApType=  None")
            elif e["kind"] == "FocalPlane":
                L.append("           ApType=  None")
            elif e["kind"] == "Reference":
                L.append("           ApType=  None")
            elif e["kind"] == "Return":
                L.append("           ApType=  None")
            else:
                L.append("           ApType=  Circular")
                L.append("            ApVec=  " + _v3(e["ap_r"], 0, 0))
            # PropType: FarField only at the add_pupil exit-pupil sphere (TEL 4074 to 4083)
            if "pupil" in sp and _has_pupil(sp["pupil"]) and e["name"] == "ExitPupil":
                L.append("         PropType=  FarField")
            else:
                L.append("         PropType=  Geometric")
            L.append("             zElt=" + _E16(e["zElt"]))
            # Element coordinate frame TElt (TEL 4085 to 4102); each line is one COLUMN
            nrm = e["psi"]
            if _has(e.get("nrm")):
                nrm = e["nrm"]
            R = self.surf_frame_(nrm)
            z0 = [0.0, 0.0, 0.0]
            L.append("          nECoord=  6")
            L.append("             TElt=  " + _v6(R[:, 0], z0))
            L.append("                    " + _v6(R[:, 1], z0))
            L.append("                    " + _v6(R[:, 2], z0))
            L.append("                    " + _v6(z0, R[:, 0]))
            L.append("                    " + _v6(z0, R[:, 1]))
            L.append("                    " + _v6(z0, R[:, 2]))
        # REQUIRED trailing block (else SMACOS load -> nElt=0)
        L.append("% Output Coordinate System Definition")
        L.append("         nOutCord=  5")
        L.append("             Tout=  " + _v3(1, 0, 0) + "  " + _v3(0, 0, 0) + "  0.0E+00")
        L.append("                    " + _v3(0, 1, 0) + "  " + _v3(0, 0, 0) + "  0.0E+00")
        L.append("                    " + _v3(0, 0, 0) + "  " + _v3(1, 0, 0) + "  0.0E+00")
        L.append("                    " + _v3(0, 0, 0) + "  " + _v3(0, 1, 0) + "  0.0E+00")
        L.append("                    " + _v3(0, 0, 0) + "  " + _v3(0, 0, 0) + "  1.0E+00")
        return "\n".join(L) + "\n"


def _has_pupil(p):
    """`~isempty(obj.spec.pupil)`: a struct (dict) with fields, or a non-empty array."""
    if isinstance(p, dict):
        return len(p) > 0
    return _has(p)
