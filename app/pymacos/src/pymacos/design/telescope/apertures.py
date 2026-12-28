"""Slice S9 of step D5: the clear apertures of a telescope, sized from the beam each element carries over the field.
TEL is app/mmacos/src/+macos/+design/Telescope.m of the MATLAB library.

`aperture_full_field`, `apply_full_field_apertures`, `realize_apertures`, `aperture_center`,
`clear_realized_apertures` and the aperture frame `obs_frame_`.  The engine wrappers MATLAB calls (`draw_rays3d`,
`opd`, `opd_mask`, `trace`) are the functions of the binding `pymacos.macos`, reached through `pymacos.design.session`;
every engine call is inside `session.quiet()`.  Engine element numbers are MATLAB's (1-based); lists are 0-based.
An element's `ap` is a float array (3,) = [radius, xc, yc] or None, `ap_rect` a float array (4,) or None."""
import math

import numpy as np

from .. import session
from ..errors import DesignError
from ..mlab import mstd
from ..mlmath import hypot as ml_hypot
from ..mltext import mmax, mmin, sprintf
from .core import _scalar
from .mlinalg import cross3, norm3, rowtimes3
from .pupil import _logical_scalar
from .trace import _fields_nx2

_DEG2RAD = math.pi / 180          # MATLAB deg2rad(x) = x*(pi/180)
_RAD2DEG = 180 / math.pi          # MATLAB rad2deg(x) = x*(180/pi)


def _has(x):
    """MATLAB `~isempty(x)` of an `ap` or `ap_rect`."""
    return x is not None and np.size(x) > 0


def _fmt(spec, x):
    """MATLAB's `sprintf(spec, x)` of one number (`mltext.sprintf`, measured against MATLAB)."""
    return sprintf(spec, float(x))


def _names(x, name):
    """`(1,:) cell` of names: a list or tuple of str."""
    if isinstance(x, str) or not isinstance(x, (list, tuple)):
        raise DesignError("MATLAB:validation:UnableToConvert", "%s must be a cell array of names." % name)
    for s in x:
        if not isinstance(s, str):
            raise DesignError("MATLAB:validation:UnableToConvert", "%s must be a cell array of names." % name)
    return list(x)


class TelescopeApertures:
    """Slice S9.  The apertures: measured from the beam over the field (`aperture_full_field`), applied
    (`apply_full_field_apertures`), realized with the field scan's WFE (`realize_apertures`), read back
    (`aperture_center`) and dropped (`clear_realized_apertures`)."""

    # --------------------------------------------------------------------------------------------------------
    def obs_frame_(self, psi, xseed=None):
        """TEL 3157 to 3190: the element aperture triad `(xo, yo, zo)` (each (3,)) as the engine builds it:
        `zo` = psi / |psi|, `yo` = unit(zo x xseed), `xo` = yo x zo.  Without a seed (or an empty one) the ChkDf2
        default (psi_z, psi_x, psi_y) seeds it; a seed parallel to psi falls back to x = (1,0,0), or (0,1,0) where
        |zo_x| > 0.9."""
        psi = np.asarray(psi, dtype=float).reshape(-1)
        n = norm3(psi)
        zo = np.array([psi[0] / n, psi[1] / n, psi[2] / n])
        if xseed is None or np.size(xseed) == 0:
            xseed = np.array([zo[2], zo[0], zo[1]])
        else:
            xseed = np.asarray(xseed, dtype=float).reshape(-1)
        yo = cross3(zo, xseed)
        ny = norm3(yo)
        if ny < 1e-12:                                             # seed parallel to psi
            xseed = np.array([1.0, 0.0, 0.0])
            if abs(zo[0]) > 0.9:
                xseed = np.array([0.0, 1.0, 0.0])
            yo = cross3(zo, xseed)
            ny = norm3(yo)
        yo = np.array([yo[0] / ny, yo[1] / ny, yo[2] / ny])
        xo = cross3(yo, zo)
        return xo, yo, zo

    # --------------------------------------------------------------------------------------------------------
    def aperture_center(self, k):
        """TEL 2487 to 2522: where element `k`'s (MATLAB's 1-based number) realized clear aperture sits, in global
        coordinates: `(c, hw, xo, yo)`: `c` = Vpt + xc*xo + yc*yo (3,), `hw` the radius (or the square's
        half-width), `xo`, `yo` the aperture axes (3,).  All four None where the element has no aperture."""
        kk = _scalar(k, "k")
        if not (math.isfinite(kk) and kk == math.floor(kk)):
            raise DesignError("MATLAB:validators:mustBeInteger", "k must be integer-valued.")
        if not (kk > 0):
            raise DesignError("MATLAB:validators:mustBePositive", "k must be positive.")
        k = int(kk)
        elt = self._spec["elt"]
        if k > len(elt):
            raise DesignError("MATLAB:badsubscript", "Index exceeds the number of elements (%d)." % len(elt))
        e = elt[k - 1]
        ap, rr = e.get("ap"), e.get("ap_rect")
        if ap is not None and np.size(ap) >= 3:
            ap = np.asarray(ap, dtype=float).reshape(-1)
            hw = float(ap[0])
            o = (float(ap[1]), float(ap[2]))
        elif rr is not None and np.size(rr) == 4:
            rr = np.asarray(rr, dtype=float).reshape(-1)
            hw = 0.5 * max(float(rr[1] - rr[0]), float(rr[3] - rr[2]))
            o = (0.5 * float(rr[0] + rr[1]), 0.5 * float(rr[2] + rr[3]))
        else:
            return None, None, None, None
        xo, yo, _zo = self.obs_frame_(e["psi"])
        v = np.asarray(e["Vpt"], dtype=float).reshape(-1)
        c = v + o[0] * xo + o[1] * yo
        return c, hw, xo, yo

    # --------------------------------------------------------------------------------------------------------
    def clear_realized_apertures(self):
        """TEL 2524 to 2539: drop every element's `ap` and `ap_rect` and re-emit and reload the design."""
        for e in self._spec["elt"]:
            e["ap"] = None
            e["ap_rect"] = None
        self.build("", init=False)

    # --------------------------------------------------------------------------------------------------------
    def aperture_full_field(self, *, fields=None, margin=0.05, quiet=False):
        """TEL 2541 to 2638: per element, the smallest circle in the element's own aperture plane (centre and
        radius) that holds every field point's beam footprint (the whole ray grid of `ray_bundle`), grown by
        `margin`.  `fields` (K x 2, rad, ABSOLUTE: including any field bias; default the design's field points
        shifted onto the bias, or the bias alone).  Returns a list of dicts (`name`, `center` (2,), `radius`,
        `nfield`), one an element; prints a table unless `quiet`."""
        Fin = _fields_nx2(np.zeros((0, 2)) if fields is None else (np.zeros((0, 2)) if np.size(fields) == 0
                                                                       else fields), "fields")
        margin = _scalar(margin, "margin")
        quiet = _logical_scalar(quiet, "quiet")
        by = 0.0
        if "field_bias" in self._spec:
            by = self._spec["field_bias"]
        F = Fin
        if F.shape[0] == 0:
            fp = self._spec.get("field_points")
            if fp is not None and bool(np.any(np.asarray(fp))):
                fp = np.asarray(fp, dtype=float)
                F = np.column_stack([fp[:, 0], by + fp[:, 1]])
            else:
                F = np.array([[0.0, by]])
        nE = len(self._spec["elt"])
        B = self.ray_bundle(fields=np.column_stack([F[:, 0], F[:, 1] - by]))

        rep = []
        for k in range(1, nE + 1):
            e = self._spec["elt"][k - 1]
            xo, yo, _zo = self.obs_frame_(e["psi"])
            vpt = np.asarray(e["Vpt"], dtype=float).reshape(-1)
            u, v = [], []
            for i in range(len(B["pos"])):
                m = B["ok"][i][:, k - 1]
                if not bool(np.any(m)):
                    continue
                d = B["pos"][i][:, m, k - 1] - vpt.reshape(3, 1)
                u.extend(rowtimes3(xo, d).tolist())               # xo.' * d: a row times a matrix
                v.extend(rowtimes3(yo, d).tolist())
            if len(u) == 0:
                c = np.array([0.0, 0.0])
                r = 0.0
            else:
                c = np.array([(min(u) + max(u)) / 2, (min(v) + max(v)) / 2])
                r = max(ml_hypot(a - c[0], b - c[1]) for a, b in zip(u, v)) * (1 + margin)
            rep.append({"name": e["name"], "center": c, "radius": float(r), "nfield": int(F.shape[0])})
        if not quiet:
            txt = sprintf("aperture_full_field  (%d field point(s), family=%s; element-local ApVec frame)\n",
                          F.shape[0], self._spec["family"])
            txt += sprintf("  %-10s %12s %12s %12s\n", "element", "radius", "xc", "yc")
            for r in rep:
                txt += sprintf("  %-10s %12.5g %12.5g %12.5g\n", r["name"], r["radius"],
                               r["center"][0], r["center"][1])
            print(txt, end="")
        return rep

    # --------------------------------------------------------------------------------------------------------
    def apply_full_field_apertures(self, *, fields=None, margin=0.05, quiet=False, skip=(), only=()):
        """TEL 2640 to 2681: `aperture_full_field`'s measure stored on each element as its circular `ap` (radius,
        xc, yc) and the design re-emitted and reloaded.  `skip`, `only`: lists of element names (`only` empty =
        all).  An element with no beam (radius 0) or a non-finite centre is left alone.  Returns the list of
        `aperture_full_field`."""
        skip = _names(skip, "skip")
        only = _names(only, "only")
        rep = self.aperture_full_field(fields=fields, margin=margin, quiet=quiet)
        for k, r in enumerate(rep):
            nm = r["name"]
            if len(only) > 0 and nm not in only:
                continue
            if nm in skip:
                continue
            if not (r["radius"] > 0) or not bool(np.all(np.isfinite(r["center"]))):
                continue
            self._spec["elt"][k]["ap"] = np.array([r["radius"], r["center"][0], r["center"][1]], dtype=float)
            self._spec["elt"][k]["ap_rect"] = None
        self.build("", init=False)
        return rep

    # --------------------------------------------------------------------------------------------------------
    def realize_apertures(self, *, fields_arcmin=None, fields=None, margin=0.05, quiet=False, metric="global"):
        """TEL 2683 to 2937: the field scan: for each field the WFE (waves) and the footprint of both DRAW meridian
        fans on every element, in the element's aperture frame; a circular aperture (radius, xc, yc) on each
        Reflector and a square on the FocalPlane are stored on the spec and the design re-emitted at the end.
        Any realized aperture is dropped first (idempotent).  The field set: `fields_arcmin` (+y half-angles,
        arcmin) before `fields` (K x 2, rad, absolute) before the design's field points before on-axis.
        `metric` is `'global'` (piston + tilt removed, one image plane) or `'refsphere'` (a second pass over the
        realized apertures with defocus removed too).  A design with no exit pupil gets one for the scan.  The
        traced field is restored when the method ends in any way.  Returns a dict: `fields` (K x 2, arcmin),
        `wfe` (K,, waves, NaN where lost), `lambda`, `metric`, `aperture` (list of dicts `name`, `shape`,
        `radius`, `center` (2,), `rect` (4,) or None)."""
        if fields_arcmin is None:
            fa = np.zeros(0)
        else:
            fa = np.asarray(fields_arcmin, dtype=float)
            if fa.ndim > 1 and not (fa.ndim == 2 and fa.shape[0] == 1):
                if fa.size != 0:
                    raise DesignError("MATLAB:validation:IncompatibleSize", "fields_arcmin must be 1xN.")
            fa = fa.reshape(-1)
        Fin = _fields_nx2(np.zeros((0, 2)) if (fields is None or np.size(fields) == 0) else fields, "fields")
        margin = _scalar(margin, "margin")
        quiet = _logical_scalar(quiet, "quiet")
        if not isinstance(metric, str) or metric not in ("global", "refsphere"):
            raise DesignError("MATLAB:validators:mustBeMember", "metric must be one of global, refsphere.")

        by0 = 0.0
        if "field_bias" in self._spec:
            by0 = self._spec["field_bias"]
        nE = len(self._spec["elt"])
        lam = float(self._spec["wavelength"])
        if fa.size > 0:
            F = np.column_stack([np.zeros(fa.size), by0 + _DEG2RAD * (fa / 60)])
        elif Fin.shape[0] > 0:
            F = Fin
        else:
            fp = self._spec.get("field_points")
            if fp is not None and bool(np.any(np.asarray(fp))):
                fp = np.asarray(fp, dtype=float)
                F = np.column_stack([fp[:, 0], by0 + fp[:, 1]])
            else:
                F = np.array([[0.0, by0]])
        nF = F.shape[0]

        # Idempotency: drop any realized apertures first, so the scan sees the clean design
        hadAp = False
        for e in self._spec["elt"]:
            if _has(e.get("ap")) or _has(e.get("ap_rect")):
                e["ap"] = None
                e["ap_rect"] = None
                hadAp = True
        if hadAp:
            self.build("", init=False)

        tok = self.pupil_on_()
        nE = len(self._spec["elt"])
        afocal = self.is_afocal_()

        saved = None
        if "trace_field" in self._spec:
            saved = np.array(self._spec["trace_field"], dtype=float)
        m = session.engine()
        try:                                                       # MATLAB's onCleanup: restore at any exit
            xlo = np.full(nE, np.inf)
            xhi = np.full(nE, -np.inf)
            ylo = np.full(nE, np.inf)
            yhi = np.full(nE, -np.inf)
            wfe = np.full(nF, np.nan)
            for j in range(nF):
                self._spec["trace_field"] = np.array(F[j], dtype=float)
                self.build("", init=False)
                if afocal:
                    self._trace_(nE)
                    with session.quiet():
                        W = np.array(m.opd(), dtype=float)
                        Mk = np.array(m.opd_mask(), dtype=bool)
                    v = W.ravel(order="F")[(np.isfinite(W) & Mk).ravel(order="F")]
                    if v.size > 0:
                        wfe[j] = mstd(v) / lam
                else:
                    W, M = self.pupil_opd_()
                    r = self.fit_rms_(W, M, "tilt")
                    if not math.isnan(r):
                        wfe[j] = r / lam
                    self._trace_(nE)
                with session.quiet():
                    byz = m.draw_rays3d("YZ", 0, nE)
                    bxz = m.draw_rays3d("XZ", 0, nE)
                Pyz = np.asarray(byz["P"], dtype=float).reshape(3, -1, order="F")
                Pxz = np.asarray(bxz["P"], dtype=float).reshape(3, -1, order="F")
                eyz = np.asarray(byz["elt"]).reshape(-1, order="F")
                exz = np.asarray(bxz["elt"]).reshape(-1, order="F")
                for k in range(1, nE + 1):
                    my = eyz == k
                    mx = exz == k
                    if not bool(np.any(my)) and not bool(np.any(mx)):
                        continue
                    e = self._spec["elt"][k - 1]
                    P = np.concatenate([Pyz[:, my], Pxz[:, mx]], axis=1)
                    xo, yo, _zo = self.obs_frame_(e["psi"])
                    vpt = np.asarray(e["Vpt"], dtype=float).reshape(-1)
                    d = P - vpt.reshape(3, 1)
                    u = rowtimes3(xo, d)                              # xo.' * d: a row times a matrix
                    v = rowtimes3(yo, d)
                    # MATLAB's min and max skip a NaN: `mmin`, `mmax` of the vector, then the two numbers (a NaN
                    # second, as Python's min and max leave the first)
                    xlo[k - 1] = min(xlo[k - 1], mmin(u)[0])
                    xhi[k - 1] = max(xhi[k - 1], mmax(u)[0])
                    ylo[k - 1] = min(ylo[k - 1], mmin(v)[0])
                    yhi[k - 1] = max(yhi[k - 1], mmax(v)[0])

            ap = []
            for k in range(1, nE + 1):
                e = self._spec["elt"][k - 1]
                if not math.isfinite(xlo[k - 1]) and not math.isfinite(ylo[k - 1]):
                    continue
                xs = max(0.0, float(xhi[k - 1] - xlo[k - 1]))
                ys = max(0.0, float(yhi[k - 1] - ylo[k - 1]))
                cx = float((xlo[k - 1] + xhi[k - 1]) / 2)
                cy = float((ylo[k - 1] + yhi[k - 1]) / 2)
                hw = 0.5 * (1 + margin) * max(xs, ys)
                if e["kind"] == "FocalPlane":
                    rect = np.array([cx - hw, cx + hw, cy - hw, cy + hw], dtype=float)
                    e["ap_rect"] = rect.copy()
                    e["ap"] = None
                    ap.append({"name": e["name"], "shape": "rect", "radius": float(hw),
                               "center": np.array([cx, cy]), "rect": rect.copy()})
                elif e["kind"] == "Reflector":
                    e["ap"] = np.array([hw, cx, cy], dtype=float)
                    e["ap_rect"] = None
                    ap.append({"name": e["name"], "shape": "circ", "radius": float(hw),
                               "center": np.array([cx, cy]), "rect": None})

            if metric == "refsphere":
                fpsave = {}
                for k in range(1, nE + 1):
                    e = self._spec["elt"][k - 1]
                    if e["kind"] == "FocalPlane":
                        fpsave[k] = (e["ap"], e["ap_rect"])
                        e["ap"] = None
                        e["ap_rect"] = None
                self.build("", init=False)                         # mirror apertures only
                for j in range(nF):
                    self._spec["trace_field"] = np.array(F[j], dtype=float)
                    self.build("", init=False)
                    if afocal:
                        self._trace_(nE)
                        with session.quiet():
                            W = np.array(m.opd(), dtype=float)
                            Mk = np.array(m.opd_mask(), dtype=bool)
                        r = self.refsphere_rms_(W, Mk)
                    else:
                        W, M = self.pupil_opd_()
                        r = self.fit_rms_(W, M, "focus")
                    wfe[j] = r / lam if not math.isnan(r) else float("nan")
                for k, (a, ar) in fpsave.items():                  # restore the FocalPlane clip
                    self._spec["elt"][k - 1]["ap"] = a
                    self._spec["elt"][k - 1]["ap_rect"] = ar

            self.pupil_off_(tok, False)                            # the restore at exit re-emits the design
            scan = {"fields": ((_RAD2DEG * F) * 60).copy(), "wfe": wfe.copy(), "lambda": lam, "metric": metric,
                    "aperture": ap}

            if not quiet:
                fa2 = (_RAD2DEG * F[:, 1]) * 60
                txt = sprintf("realize_apertures  (%d fields, +y %g..%g arcmin, family=%s, metric=%s)\n",
                              nF, mmin(fa2)[0], mmax(fa2)[0], self._spec["family"], metric)
                txt += "  field WFE (waves):"
                for w in wfe:
                    txt += sprintf(" %.4f", w)
                txt += "\n"
                txt += sprintf("  %-10s %-5s %10s %10s %10s\n", "optic", "shape", "radius", "xc", "yc")
                for a in ap:
                    txt += sprintf("  %-10s %-5s %10.4g %10.4g %10.4g\n", a["name"], a["shape"], a["radius"],
                                   a["center"][0], a["center"][1])
                print(txt, end="")
        finally:
            self.restore_trace_field_(saved)
        return scan
