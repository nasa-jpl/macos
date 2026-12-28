"""Slice S1 of step D5: the description of a telescope (a port of part of macos.design.Telescope).

TEL below is app/mmacos/src/+macos/+design/Telescope.m of the MATLAB library.  One Python method per MATLAB method,
the same name, the same order of arithmetic.  The spec is a dict, `self._spec`, with MATLAB's field names (the
forms are in specio.py).  No ray is traced and the engine is never started in this slice.
"""
import copy
import math
import re
import sys
import warnings

import numpy as np

from ..errors import DesignError, DesignWarning
from ..mlmath import power as _pw          # MATLAB's `x^n`: the exactly rounded whole power
from ..mltext import sprintf
from . import specio
from .mlinalg import norm3

_NAN = float("nan")
_EPS = sys.float_info.epsilon                        # MATLAB's eps

# TEL 36 to 44
FAMILIES = ("cassegrain", "ritchey_chretien", "gregorian", "dall_kirkham", "tma")
NMIRROR_FAMILIES = ("tma",)                          # built via add_mirror (vs auto 2-mirror)
ALIASES = {"cass": "cassegrain", "classicalcassegrain": "cassegrain",
           "rc": "ritchey_chretien", "ritchey": "ritchey_chretien", "ritcheychretien": "ritchey_chretien",
           "greg": "gregorian", "classicalgregorian": "gregorian",
           "dk": "dall_kirkham", "dallkirkham": "dall_kirkham",
           "tma": "tma", "threemirror": "tma", "korsch": "tma", "threemirroranastigmat": "tma"}


# --- the validators of MATLAB's `arguments` blocks (TEL 61 to 73 and the other methods') ---------------------------
def _must_be_integer(x, name):
    x = float(x)
    if not (math.isfinite(x) and x == math.floor(x)):
        raise DesignError("MATLAB:validators:mustBeInteger", "%s must be integer-valued." % name)


def _must_be_positive(x, name):
    if not (float(x) > 0):
        raise DesignError("MATLAB:validators:mustBePositive", "%s must be positive." % name)


def _must_be_nonnegative(x, name):
    if not (float(x) >= 0):
        raise DesignError("MATLAB:validators:mustBeNonnegative", "%s must be nonnegative." % name)


def _scalar(x, name):
    """A `(1,1) double`."""
    a = np.asarray(x, dtype=float)
    if a.size != 1:
        raise DesignError("MATLAB:validation:IncompatibleSize", "%s must be a scalar (1x1)." % name)
    return float(a.reshape(-1)[0])


def _row3(x, name):
    """A `(1,3) double`."""
    a = np.asarray(x, dtype=float)
    a = a.reshape(-1) if (a.size == 3 and max(a.shape, default=0) == 3) else None    # 3, 1 x 3 or 3 x 1
    if a is None:
        raise DesignError("MATLAB:validation:IncompatibleSize", "%s must be 1x3." % name)
    return a.copy()


class TelescopeCore:
    """Slice S1.  The constructor, the two-mirror closed form, the methods that describe a telescope, the spec's
    files and `describe` for the two-mirror families.  Later slices add the rest."""

    # TEL 31 to 33: `spec` is a plain struct, read-only to the user (SetAccess = private); a value, so a copy.
    @property
    def spec(self):
        return copy.deepcopy(self._spec)

    # --------------------------------------------------------------------------------------------------------
    def __init__(self, *, family=None, aperture_diameter_m=_NAN, aperture_diameter_mm=_NAN,
                 system_fnum=_NAN, primary_fnum=_NAN, BFD_m=_NAN, BFD_mm=_NAN, optical_axis=(0, 0, 1),
                 model_size=256, wavelength_m=633e-9, grid_npts=41):
        """TEL 48 to 123: construct a telescope from design intent.  Units: lengths in metres (the `_mm` forms
        are 1e-3 times), wavelength in metres, `optical_axis` unit-less (only [0 0 1])."""
        aperture_diameter_m = _scalar(aperture_diameter_m, "aperture_diameter_m")
        aperture_diameter_mm = _scalar(aperture_diameter_mm, "aperture_diameter_mm")
        system_fnum = _scalar(system_fnum, "system_fnum")
        primary_fnum = _scalar(primary_fnum, "primary_fnum")
        BFD_m = _scalar(BFD_m, "BFD_m")
        BFD_mm = _scalar(BFD_mm, "BFD_mm")
        optical_axis = _row3(optical_axis, "optical_axis")
        model_size = _scalar(model_size, "model_size")
        _must_be_integer(model_size, "model_size")
        _must_be_positive(model_size, "model_size")
        wavelength_m = _scalar(wavelength_m, "wavelength_m")
        _must_be_positive(wavelength_m, "wavelength_m")
        grid_npts = _scalar(grid_npts, "grid_npts")
        _must_be_integer(grid_npts, "grid_npts")
        _must_be_positive(grid_npts, "grid_npts")
        if family is None or len(family) == 0:
            raise DesignError("macos:design:Telescope:family",
                              "family is required (Cassegrain/RC/Gregorian/Dall-Kirkham/TMA).")
        fam = self.canon_family_(family)
        D = self.pick_len_(aperture_diameter_m, aperture_diameter_mm, "aperture_diameter")
        if not np.array_equal(optical_axis, np.array([0.0, 0.0, 1.0])):
            raise DesignError("macos:design:Telescope:axis",
                              "MVP supports optical_axis [0 0 1] only (got [%g %g %g])."
                              % (optical_axis[0], optical_axis[1], optical_axis[2]))

        sp = {}
        sp["source"] = "builder"
        sp["family"] = fam
        sp["model_size"] = int(model_size)
        sp["wavelength"] = wavelength_m                           # SI metres
        sp["field_points"] = np.array([[0.0, 0.0]])               # on-axis (rad); set_field_points overrides
        sp["field_bias"] = 0.0                                    # +y field-bias half-angle (rad)
        sp["aperture_decenter"] = 0.0                             # +y beam/stop offset from the on-axis vertex (m)
        sp["sampling"] = int(grid_npts)                           # circular grid (geometric default)
        sp["in"] = {"D": D}

        if fam in NMIRROR_FAMILIES:
            # N-mirror (TMA...): mirrors come via add_mirror; the layout resolves at build() time (slice S2).
            # system_fnum, primary_fnum and a back focal distance are two-mirror intent: the N-mirror focus is
            # derived from the mirrors, so a value the caller gave is not used.
            given = []
            if not math.isnan(system_fnum):
                given.append("system_fnum")
            if not math.isnan(primary_fnum):
                given.append("primary_fnum")
            if not math.isnan(BFD_m):
                given.append("BFD_m")
            if not math.isnan(BFD_mm):
                given.append("BFD_mm")
            for g in given:
                warnings.warn(DesignWarning("macos:design:Telescope:ignoredOption",
                                            "%s is ignored for the N-mirror family %s (the focus is derived from "
                                            "the mirrors): remove it." % (g, fam)), stacklevel=2)
            sp["is_nmirror"] = True
            sp["mirrors"] = self.empty_mirror_list_()
            sp["fp_name"] = "FP"
            sp["elt"] = []                                        # unresolved until build()
            self._spec = sp
        else:
            # 2-mirror families: full closed form from the intent numbers.
            BFD = self.pick_len_(BFD_m, BFD_mm, "BFD")
            if math.isnan(system_fnum) or math.isnan(primary_fnum):
                raise DesignError("macos:design:Telescope:fnum",
                                  "both system_fnum and primary_fnum are required (2-mirror).")
            if not (system_fnum > 0) or not (primary_fnum > 0):
                raise DesignError("macos:design:Telescope:fnumSign",
                                  "system_fnum and primary_fnum must be positive.")
            sp["in"]["system_fnum"] = system_fnum
            sp["in"]["primary_fnum"] = primary_fnum
            sp["in"]["BFD"] = BFD
            self._spec = sp
            self.resolve_()                                       # derive layout + conics + elements

    # --------------------------------------------------------------------------------------------------------
    def add_mirror(self, name, *, radius_m=_NAN, radius_mm=_NAN, spacing_after_m=_NAN, spacing_after_mm=_NAN,
                   spacing_after="", tilt_deg=0.0, convex=False, conic=_NAN):
        """TEL 125 to 181: append a coaxial mirror to an N-mirror telescope.  Radius: a magnitude (negative
        accepted for a relay mirror, never zero), metres; spacing_after: metres to the next mirror, or the text
        'derive' for the last; tilt_deg degrees (fold tilt about x); conic: explicit Kc seed (NaN = seidel)."""
        radius_m = _scalar(radius_m, "radius_m")
        radius_mm = _scalar(radius_mm, "radius_mm")
        spacing_after_m = _scalar(spacing_after_m, "spacing_after_m")
        spacing_after_mm = _scalar(spacing_after_mm, "spacing_after_mm")
        tilt_deg = _scalar(tilt_deg, "tilt_deg")
        conic = _scalar(conic, "conic")
        convex = bool(convex)
        if not self.is_nmirror_():
            raise DesignError("macos:design:Telescope:add_mirror:family",
                              "add_mirror is for N-mirror families (family=%s)." % self._spec["family"])
        R = self.pick_len_(radius_m, radius_mm, "radius", True)
        derive = spacing_after.strip().lower() == "derive"
        if derive:
            t = _NAN
        else:
            t = self.pick_len_(spacing_after_m, spacing_after_mm, "spacing_after")
        self._spec["mirrors"].append({"name": name, "R": R, "t": t, "derive": derive, "tilt_deg": tilt_deg,
                                      "convex": convex, "conic": conic})
        self._spec["elt"] = []                                    # invalidate -> re-resolve

    def set_base_sphere(self, tf=True):
        """TEL 183 to 194: hold all mirror base surfaces as spheres (Kc=0) when true.  For N-mirror families only:
        a two-mirror family derives its conics in closed form."""
        if not self.is_nmirror_():
            raise DesignError("macos:design:Telescope:set_base_sphere:family",
                              "set_base_sphere is for N-mirror families (family=%s); a two-mirror family derives "
                              "its conics in closed form." % self._spec["family"])
        self._spec["base_sphere"] = bool(tf)
        self._spec["elt"] = []                                    # invalidate -> re-resolve

    def add_focal_plane(self, name="FP", *, ap_r=_NAN):
        """TEL 196 to 215: name the terminal focal plane of an N-mirror telescope.  ap_r: physical body radius
        (m); NaN -> the default 0.3*D."""
        ap_r = _scalar(ap_r, "ap_r")
        if not self.is_nmirror_():
            raise DesignError("macos:design:Telescope:add_focal_plane:family",
                              "add_focal_plane is for N-mirror families.")
        self._spec["fp_name"] = name
        self._spec["fp_ap_r"] = ap_r                              # NaN -> 0.3*D default
        self._spec["elt"] = []

    def add_exit_reference(self, name="ExitRef", *, dist_m=_NAN, dist_mm=_NAN, ap_r=_NAN):
        """TEL 217 to 270: terminate an N-mirror telescope afocally.  dist: last mirror to the interface plane
        (m); ap_r: physical body radius (m), NaN -> 0.3*D."""
        dist_m = _scalar(dist_m, "dist_m")
        dist_mm = _scalar(dist_mm, "dist_mm")
        ap_r = _scalar(ap_r, "ap_r")
        if not self.is_nmirror_():
            raise DesignError("macos:design:Telescope:add_exit_reference:family",
                              "add_exit_reference is for N-mirror families.")
        d = _NAN
        if not math.isnan(dist_m) or not math.isnan(dist_mm):
            d = self.pick_len_(dist_m, dist_mm, "dist")
        self._spec["afocal"] = {"name": name, "dist": d, "ap_r": ap_r, "aligned": False}
        self._spec["elt"] = []

    def add_fold(self, name, *, after=None, dist_m=None, to=(0, 1, 0), ap_r=_NAN):
        """TEL 272 to 338: insert a flat fold mirror into an N-mirror chain.  after: name of the element the fold
        follows (required); dist_m: station distance in metres along the beam after that element (required,
        positive); to: outgoing beam direction, global (stored normalized); ap_r: fold body radius (m), NaN ->
        0.1*D."""
        to = _row3(to, "to")
        ap_r = _scalar(ap_r, "ap_r")
        if dist_m is not None:
            dist_m = _scalar(dist_m, "dist_m")
        if not self.is_nmirror_():
            raise DesignError("macos:design:Telescope:add_fold:family",
                              "add_fold is for N-mirror families (family=%s)." % self._spec["family"])
        if after is None or dist_m is None:
            raise DesignError("macos:design:Telescope:add_fold:args",
                              "add_fold requires 'after' (element name) and 'dist_m'.")
        if not (dist_m > 0):
            raise DesignError("macos:design:Telescope:add_fold:dist",
                              sprintf("dist_m must be positive (got %g).", dist_m))
        if norm3(to) < _EPS:
            raise DesignError("macos:design:Telescope:add_fold:to", "'to' direction must be non-zero.")
        f = {"name": name, "after": after, "dist": dist_m, "to": to / norm3(to), "ap_r": ap_r}
        if "folds" not in self._spec or len(self._spec["folds"]) == 0:
            self._spec["folds"] = [f]
        else:
            self._spec["folds"].append(f)
        self._spec["elt"] = []                                    # invalidate -> re-resolve

    # --------------------------------------------------------------------------------------------------------
    def set_hole(self, name, r_m):
        """TEL 527 to 549: declare a central perforation of radius r_m (metres, >= 0) in the named element's
        body; a hole of the same name is replaced.  r_m = 0 replaces an earlier hole of that element by a
        zero-radius one, which the deck and check_clipping treat as no hole (the entry stays in spec.holes; nothing
        is deleted).  Geometry is unchanged here (the layout is not invalidated)."""
        r_m = _scalar(r_m, "r_m")
        _must_be_nonnegative(r_m, "r_m")
        h = {"name": name, "r": r_m}
        if "holes" not in self._spec or len(self._spec["holes"]) == 0:
            self._spec["holes"] = [h]
        else:
            i = None
            for j, hh in enumerate(self._spec["holes"]):
                if hh["name"] == name:
                    i = j
                    break
            if i is None:
                self._spec["holes"].append(h)
            else:
                self._spec["holes"][i] = h

    def set_field_points(self, fp):
        """TEL 551 to 557: field points (N x 2, radians) for evaluation."""
        a = np.asarray(fp, dtype=float)
        if a.ndim == 1 and a.size == 2:
            a = a.reshape(1, 2)
        if a.ndim != 2 or a.shape[1] != 2:
            raise DesignError("MATLAB:validation:IncompatibleSize", "fp must be N x 2.")
        self._spec["field_points"] = a.copy()

    def set_bandwidth(self, wvl):
        """TEL 559 to 565: wavelength list (metres, all positive); the first is the layout wavelength."""
        a = np.atleast_1d(np.asarray(wvl, dtype=float)).reshape(-1).copy()
        if a.size == 0:
            raise DesignError("MATLAB:validators:mustBeNonempty", "wvl must not be empty.")
        for x in a:
            _must_be_positive(x, "wvl")
        self._spec["wavelength"] = float(a[0])
        self._spec["bandwidth"] = a

    def set_field_bias(self, bias_arcmin):
        """TEL 567 to 579: bias the nominal chief ray in +y by bias_arcmin (arc minutes, a half-angle); stored in
        radians as deg2rad(bias_arcmin/60)."""
        bias_arcmin = _scalar(bias_arcmin, "bias_arcmin")
        self._spec["field_bias"] = (math.pi / 180) * (bias_arcmin / 60)   # MATLAB deg2rad(x) = x*(pi/180)

    def set_aperture_decenter(self, dy_m):
        """TEL 581 to 592: offset the beam/aperture-stop centre in +y by dy_m (metres)."""
        self._spec["aperture_decenter"] = _scalar(dy_m, "dy_m")

    def declare_apertures(self, names=()):
        """TEL 713 to 732: restrict which elements emit a hard aperture; a list of element names ([] = none)."""
        if isinstance(names, (str, bytes)):
            # MATLAB's `(1,:) cell` refuses a char; a bare string here would be split into its letters
            raise DesignError("MATLAB:validation:UnableToConvert",
                              "names must be a list of element names (got the text %r)." % (names,))
        names = [str(x) for x in names]
        self._spec["declare_apertures"] = names

    # --------------------------------------------------------------------------------------------------------
    def save_spec(self, path):
        """TEL 734 to 739: persist the spec.  Python writes JSON (a .mat name is refused); see specio."""
        specio.write_spec(self._spec, path)

    @classmethod
    def load_spec(cls, path):
        """TEL 2940 to 2945: reconstruct a telescope from a saved spec: MATLAB's .mat (variable `spec`) when the
        path ends in .mat, else the JSON of save_spec.  (A classmethod, called as Telescope.load_spec(path), as a
        static method would be.)"""
        return cls.from_spec_(specio.read_spec(path))

    @classmethod
    def from_spec_(cls, sp):
        """TEL 4654 to 4696.  Ported as it is, including what it does NOT restore (FIXLIST A8): in both branches
        `declare_apertures`, `rx_path`, the optimizer's state and the pupil; in the two-mirror branch also
        `sampling` (it returns to 41) and the holes."""
        sp = copy.deepcopy(sp)
        npts = 41
        if "sampling" in sp:
            npts = sp["sampling"]
        if "is_nmirror" in sp and sp["is_nmirror"]:
            obj = cls(family=sp["family"], aperture_diameter_m=sp["in"]["D"], model_size=sp["model_size"],
                      wavelength_m=sp["wavelength"], grid_npts=npts)
            obj._spec["mirrors"] = sp["mirrors"]
            if "fp_name" in sp:
                obj._spec["fp_name"] = sp["fp_name"]
            if "fp_ap_r" in sp:
                obj._spec["fp_ap_r"] = sp["fp_ap_r"]
            if "afocal" in sp:
                obj._spec["afocal"] = sp["afocal"]
            if "folds" in sp:
                obj._spec["folds"] = sp["folds"]
            if "holes" in sp:
                obj._spec["holes"] = sp["holes"]
            if "base_sphere" in sp:
                obj._spec["base_sphere"] = sp["base_sphere"]
            if "offaxis_section" in sp:
                obj._spec["offaxis_section"] = sp["offaxis_section"]
            # keep the RESOLVED elements verbatim (TEL 4673 to 4678); build() re-resolves only when elt is empty
            if "elt" in sp and len(sp["elt"]) > 0:
                obj._spec["elt"] = sp["elt"]
                if "derived" in sp:
                    obj._spec["derived"] = sp["derived"]
            else:
                obj._spec["elt"] = []                             # re-resolve at build
        else:
            obj = cls(family=sp["family"], aperture_diameter_m=sp["in"]["D"],
                      system_fnum=sp["in"]["system_fnum"], primary_fnum=sp["in"]["primary_fnum"],
                      BFD_m=sp["in"]["BFD"], model_size=sp["model_size"], wavelength_m=sp["wavelength"])
        if "field_points" in sp:
            obj._spec["field_points"] = sp["field_points"]
        if "field_bias" in sp:
            obj._spec["field_bias"] = sp["field_bias"]
        if "aperture_decenter" in sp:
            obj._spec["aperture_decenter"] = sp["aperture_decenter"]
        if "bandwidth" in sp:
            obj._spec["bandwidth"] = sp["bandwidth"]
        return obj

    # --------------------------------------------------------------------------------------------------------
    def describe(self):
        """TEL 741 to 767: print the resolved design table with provenance.  An N-mirror telescope goes to
        describe_nmirror_ (slice S2)."""
        if self.is_nmirror_():
            self.describe_nmirror_()
            return
        sp = self._spec
        d = sp["derived"]
        print(sprintf("macos.design.Telescope  (family=%s)", sp["family"]))
        print(sprintf("  inputs [user]:  D=%.6g m  system f/%.4g  primary f/%.4g  BFD=%.6g m",
                      sp["in"]["D"], sp["in"]["system_fnum"], sp["in"]["primary_fnum"], sp["in"]["BFD"]))
        print(sprintf("  derived(layout): EFL=%.6g m  f1=%.6g m  m=%.6g  beta=%.6g", d["f"], d["f1"], d["m"], d["beta"]))
        print(sprintf("  %-8s %14s %14s   [provenance]", "quantity", "value", "units"))
        rows = [("R1", d["R1"], "m"), ("R2", d["R2"], "m"), ("M1_M2_sep", d["sep"], "m"), ("BFD", d["bfd"], "m"),
                ("K1", d["K1"], ""), ("K2", d["K2"], ""), ("k_ratio", d["k"], ""), ("p_ratio", d["p"], "")]
        for r in rows:
            print(sprintf("  %-8s %14.8g %14s   [derived(%s)]", r[0], r[1], r[2], sp["family"]))
        print(sprintf("  %d elements:", len(sp["elt"])))
        for k, e in enumerate(sp["elt"], start=1):
            print(sprintf("   %2d  %-10s %-10s Vpt=[% .4g % .4g % .4g]  [%s]",
                          k, e["name"], e["kind"], e["Vpt"][0], e["Vpt"][1], e["Vpt"][2], e["provenance"]))

    # --------------------------------------------------------------------------------------------------------
    def resolve_(self):
        """TEL 3672 to 3720: closed-form first-order layout + conics of a two-mirror family (Schroeder (m, beta)
        convention).  Lengths in metres; light travels +z, source at -z; element vertices in metres.

        A square is written as a product: MATLAB's `x^2` is the correctly rounded product, and Python's `x ** 2`
        is the C library's `pow`, which differs from it in the last bit on some machines (seen on an
        Apple-silicon Mac, 2026-12-27: R2 of a Cassegrain with m = 6.000000000000001)."""
        sp = self._spec
        D = sp["in"]["D"]
        f = sp["in"]["system_fnum"] * D                           # EFL
        f1 = sp["in"]["primary_fnum"] * D                         # primary focal length
        m = f / f1                                                # secondary magnification
        beta = sp["in"]["BFD"] / f1                               # back-focal-dist parameter
        greg = sp["family"] == "gregorian"

        R1 = 2 * f1
        if greg:
            # beta > 0 is a guard only: the constructor's BFD must be positive already
            if not (beta > 0) or not (m > 1):
                raise DesignError("macos:design:Telescope:greg",
                                  "Gregorian needs m>1 and beta>0 (intermediate focus).")
            sep = f1 * (m + beta) / (m - 1)                       # > f1 (past prime focus)
            R2 = -2 * f * (1 + beta) / (m * m - 1)                # concave secondary (R2<0)
            k = (1 + beta) / (m - 1)
        else:
            sep = f1 * (m - beta) / (m + 1)
            R2 = 2 * f * (1 + beta) / (m * m - 1)                 # convex secondary (R2>0)
            k = (1 + beta) / (m + 1)
        bfd = beta * f1
        p = R2 / R1
        K1, K2 = self.conics_(sp["family"], m, beta, k, p)

        d = {"f": f, "f1": f1, "m": m, "beta": beta, "R1": R1, "R2": R2, "sep": sep, "bfd": bfd, "k": k, "p": p,
             "K1": K1, "K2": K2}
        self._spec["derived"] = d

        # --- expand to MACOS elements (light +z, source -z) ---
        psi_M2 = -1.0
        if greg:
            psi_M2 = +1.0                                         # concave secondary -> CoC at +z

        def mk(name, kind, Vz, psz, Kr, Kc, apr):
            return {"name": name, "kind": kind, "Vpt": np.array([0.0, 0.0, Vz]), "psi": np.array([0.0, 0.0, psz]),
                    "Kr": Kr, "Kc": Kc, "ap_r": apr, "provenance": "derived(" + sp["family"] + ")"}

        e1 = mk("M1", "Reflector", 0.0, -1.0, -abs(R1), K1, D / 2)
        e2 = mk("M2", "Reflector", -sep, psi_M2, -abs(R2), K2, 0.6 * D / 2)
        e3 = mk("FP", "FocalPlane", bfd, -1.0, -1.0e22, 0.0, 0.2 * D)
        e1["zElt"] = sep
        e2["zElt"] = sep + bfd
        e3["zElt"] = 1.0e20
        # pole/nrm/ap/ap_rect complete the canonical schema (None = on-axis section, no measured aperture)
        for e in (e1, e2, e3):
            for key in ("pole", "nrm", "ap", "ap_rect", "asph", "freeform"):
                e[key] = None
        self._spec["elt"] = [e1, e2, e3]

    def conics_(self, fam, m, beta, k, p):
        """TEL 3722 to 3738: the family's conic constants (K1, K2), beta-dependent forms."""
        q = (m + 1) / (m - 1)
        cs = q * q                                               # MATLAB's x^2 is the product
        if fam == "cassegrain":
            K1 = -1.0
            K2 = -cs
        elif fam == "ritchey_chretien":
            K1 = -1.0 - 2 * (1 + beta) / (m * m * (m - beta))
            K2 = -cs - 2 * m * (m + 1) / ((m - beta) * _pw(m - 1, 3.0))
        elif fam == "gregorian":
            K1 = -1.0
            q2 = (m - 1) / (m + 1)
            K2 = -(q2 * q2)
        elif fam == "dall_kirkham":
            K1 = -1.0 + (_pw(k, 4.0) / _pw(p, 3.0)) * cs
            K2 = 0.0                                              # spherical secondary
        else:
            raise DesignError("macos:design:Telescope:family", "unknown family %s" % fam)
        return K1, K2

    # --------------------------------------------------------------------------------------------------------
    def canon_family_(self, fam):
        """TEL 4115 to 4127: normalise a family name (lowercase, spaces/_/- removed, aliases)."""
        key = re.sub(r"[\s_-]", "", fam).lower()
        if key in ALIASES:
            return ALIASES[key]
        stripped = [x.replace("_", "") for x in FAMILIES]
        if key in stripped:
            return FAMILIES[stripped.index(key)]
        raise DesignError("macos:design:Telescope:family",
                          "unknown family '%s' (Cassegrain/RC/Gregorian/Dall-Kirkham for two-mirror trains, TMA "
                          "for N-mirror and afocal trains)." % fam)

    def pick_len_(self, v_m, v_mm, name, allow_signed=False):
        """TEL 4129 to 4155: resolve a length given in the _m and/or _mm form (metres out).  allow_signed permits
        a negative value (a relay mirror's radius); zero is refused then."""
        has_m = not math.isnan(v_m)
        has_mm = not math.isnan(v_mm)
        if has_m and has_mm:
            raise DesignError("macos:design:Telescope:dupUnit", "specify %s in metres OR mm, not both." % name)
        elif has_m:
            L = v_m
        elif has_mm:
            L = v_mm * 1e-3
        else:
            raise DesignError("macos:design:Telescope:missing",
                              "%s is required (give %s_m or %s_mm)." % (name, name, name))
        if allow_signed:
            if L == 0:
                raise DesignError("macos:design:Telescope:sign", "%s must be nonzero." % name)
        elif not (L > 0):
            raise DesignError("macos:design:Telescope:sign", "%s must be positive." % name)
        return L

    def new_elt_(self, name, kind, Vpt, psi, Kr, ap_r, prov, zElt):
        """TEL 4157 to 4168: a spec element with the canonical field set (matches resolve_'s mk()); Kc fixed at
        0; pole/nrm/ap/ap_rect/asph/freeform None."""
        return {"name": name, "kind": kind, "Vpt": np.asarray(Vpt, float).reshape(-1).copy(),
                "psi": np.asarray(psi, float).reshape(-1).copy(), "Kr": Kr, "Kc": 0.0, "ap_r": ap_r,
                "provenance": prov, "zElt": zElt, "pole": None, "nrm": None, "ap": None, "ap_rect": None,
                "asph": None, "freeform": None}

    def is_nmirror_(self):
        """TEL 4170 to 4173: true for add_mirror-built families (TMA, ...)."""
        return "is_nmirror" in self._spec and bool(self._spec["is_nmirror"])

    def is_afocal_(self):
        """TEL 4175 to 4181: true once add_exit_reference has declared an afocal terminal."""
        return "afocal" in self._spec and isinstance(self._spec["afocal"], dict) and len(self._spec["afocal"]) > 0

    def empty_mirror_list_(self):
        """TEL 4205 to 4209: the empty mirror list (fields: name, R, t, derive, tilt_deg, convex, conic)."""
        return []
