"""Slice S10 of step D5: the figures of `Telescope`.  TEL is app/mmacos/src/+macos/+design/Telescope.m of the MATLAB
library.

`diagram`, `view_layout`, `view_orthoviews` and `view_field_map`, with `plane_list_`, `draw_plane_`,
`beam_offplane_`, `paraxial_heights_`, `surface_profile_` and the module-level `slice_`.

Each figure is made in two steps.  The SCENE is a plain dict that says what is drawn, in the words of MATLAB's
graphics objects (an axes' title and labels; for each object its `type` and the properties MATLAB's code sets or
that carry data: `XData`, `YData`, `Color`, `LineWidth`, `String`, `Position` ...), in the order MATLAB makes the
objects.  `draw_scene_(scene, visible)` renders a scene with matplotlib.  The private methods `diagram_scene_`,
`layout_scene_`, `orthoviews_scene_` and `field_map_scene_` return scenes: that is what the tests compare, number
for number, with what MATLAB drew (ref/d5/d5_figures.mat).

A scene: `{'position': [x, y, w, h] (MATLAB's pixels), 'sgtitle': str, 'ax': [axes], 'legend': [{'ax', 'strings',
'location'}], 'colorbar': [{'ax', 'label'}]}`.  An axes: `{'title', 'xlabel', 'ylabel', 'zlabel', 'equal', 'tight',
'grid', 'box', 'xlim', 'ylim', 'color', 'view', 'obj'}`; a title of two lines holds a newline.  A property that
MATLAB's code leaves at its default is not in the scene; the drawing supplies the default.

matplotlib is imported inside the functions that draw, never when `pymacos.design.telescope` is imported, and the
backend is never set here.  Engine element numbers are MATLAB's (1-based); lists and arrays are 0-based; a
`plane`'s element range `istart`, `iend` is MATLAB's (`iend` 0 = the last element)."""
import math
import re

import numpy as np

from .. import session
from ..drawframe import assert_draw_frame_global
from ..errors import DesignError
from ..mlab import linspace
from ..mlmath import hypot as ml_hypot
from ..mltext import mat2str, sprintf
from .offaxis import _fan

# MATLAB R2026a: the first color of the axes' default color order (the color of a scatter whose data are empty:
# `scatter(x, y, 45, w, 'filled')` of no finite field).  Read from ref/d5/d5_figures.mat, `g01_tma.map_scatter_nan`.
MATLAB_COLOR_ORDER_1 = (0.066, 0.443, 0.745)

BEAM_COLOR = (0.0, 0.45, 0.85)          # TEL 3049: the real rays
LEADER_COLOR = (0.65, 0.65, 0.65)       # TEL 3123: the label's leader
GREEN = (0.0, 0.6, 0.0)                 # TEL 1830, 3105: a Return element
GREY_FILL = (0.75, 0.75, 0.75)          # TEL 2263: the lost-field grey
GREY_LOST = (0.5, 0.5, 0.5)             # TEL 2281: a lost field's x
_LETTER = {"r": (1.0, 0.0, 0.0), "b": (0.0, 0.0, 1.0), "k": (0.0, 0.0, 0.0), "m": (1.0, 0.0, 1.0)}


# ------------------------------------------------------------------------------------------------------------
# small MATLAB functions
# ------------------------------------------------------------------------------------------------------------
def _mround(x):
    """MATLAB's `round` of a non-negative number: halves go up."""
    return np.floor(np.asarray(x, dtype=float) + 0.5)


def uniquetol(x, tol):
    """MATLAB `uniquetol(x, tol)` of a vector of finite numbers: two values are the same when they differ by no more
    than `tol` times the largest magnitude of `x` (MATLAB's relative DataScale); the result holds the SMALLEST
    member of each group, sorted (a group is every value within that distance of its smallest member)."""
    x = np.sort(np.asarray(x, dtype=float).reshape(-1))
    if x.size == 0:
        return x
    scale = float(np.max(np.abs(x)))
    t = tol * scale
    out = []
    i = 0
    n = x.size
    while i < n:
        c = x[i]
        out.append(c)
        j = i + 1
        while j < n and abs(x[j] - c) <= t:
            j += 1
        i = j
    return np.array(out, dtype=float)


def slice_(pa, pb, tol, nrays):
    """TEL 4700 to 4710 (a file-level function): the rays within one grid pitch of a pupil meridian (`abs(pa) <
    tol`), ordered ALONG the fan (by `pb`, stable) and evenly subsampled to about `nrays`.  Returns 0-based indices
    (an int array; MATLAB's `find` is 1-based)."""
    pa = np.asarray(pa, dtype=float).reshape(-1)
    pb = np.asarray(pb, dtype=float).reshape(-1)
    m = np.nonzero(np.abs(pa) < tol)[0]
    if m.size == 0:
        return m
    o = np.argsort(pb[m], kind="stable")
    m = m[o]
    n = max(2, nrays)
    if m.size > n:
        k = _mround(linspace(1, m.size, n)).astype(int) - 1
        m = m[k]
    return m


def _mat2str(v):
    """MATLAB `mat2str` of a real row vector or scalar (15 significant digits): `mltext.mat2str`."""
    return mat2str(np.asarray(v, dtype=float).reshape(-1))


def _row(x):
    return np.asarray(x, dtype=float).reshape(-1)


def _cm(a):
    """The elements of a 2-D array in MATLAB's order (column by column)."""
    return np.asarray(a).T.reshape(-1)


def _numel(x):
    return int(np.size(x))


def _whole(x):
    """MATLAB's `double` scalar as Python's integer where it is whole-valued (2.0 -> 2); anything else unchanged."""
    if isinstance(x, (float, np.floating)) and math.isfinite(float(x)) and float(x) == math.floor(float(x)):
        return int(x)
    return x


def _nmin(a):
    """MATLAB `min(a(:))`: NaNs are skipped; NaN when every value is NaN (or there is none)."""
    a = np.asarray(a, dtype=float).reshape(-1)
    a = a[~np.isnan(a)]
    return float("nan") if a.size == 0 else float(np.min(a))


def _nmax(a):
    """MATLAB `max(a(:))`: NaNs are skipped; NaN when every value is NaN (or there is none)."""
    a = np.asarray(a, dtype=float).reshape(-1)
    a = a[~np.isnan(a)]
    return float("nan") if a.size == 0 else float(np.max(a))


# ------------------------------------------------------------------------------------------------------------
# the scene
# ------------------------------------------------------------------------------------------------------------
def new_axes_():
    """An axes of a scene with nothing in it."""
    return {"title": "", "xlabel": "", "ylabel": "", "zlabel": "", "equal": False, "tight": False, "grid": False,
            "box": False, "xlim": None, "ylim": None, "color": None, "view": None, "obj": []}


def _line(x, y, color, lw, ls=None, name=None, hidden=False):
    o = {"type": "line", "XData": _row(x), "YData": _row(y), "Color": tuple(float(c) for c in color),
         "LineWidth": float(lw)}
    if ls is not None:
        o["LineStyle"] = ls
    if name is not None:
        o["DisplayName"] = name
    if hidden:
        o["HandleVisibility"] = "off"
    return o


def _text(x, y, s, size, **kw):
    o = {"type": "text", "Position": [float(x), float(y), 0.0], "String": s, "FontSize": float(size)}
    o.update(kw)
    return o


def _draw_rays(plane, i0, i1):
    """MATLAB `macos.draw_rays(plane, i0, i1)`: a fan as a dict of arrays (offaxis._fan)."""
    with session.quiet():
        b = session.engine().draw_rays(plane, int(i0), int(i1))
    return _fan(b)


class TelescopeFigures:
    """Slice S10.  The four figure methods of the class and what they use."""

    # --------------------------------------------------------------------------------------------------------
    def paraxial_heights_(self):
        """TEL 4588 to 4608: the marginal ray's radius at each element from a folded paraxial trace (collimated
        full-aperture input; a mirror flips the index; the distance between elements is |dz| between vertices; a
        flat element, |Kr| huge, passes the ray).  A (n,) array."""
        e = self._spec["elt"]
        n = len(e)
        z = [float(x["Vpt"][2]) for x in e]
        h = np.zeros(n)
        nn = 1.0
        yy = self._spec["in"]["D"] / 2
        u = 0.0
        for k in range(n):
            h[k] = abs(yy)
            R = abs(float(e[k]["Kr"]))
            c = math.inf if R == 0 else 1 / R                     # a flat element: R huge, c ~ 0
            npp = -nn
            phi = (npp - nn) * c
            u = (nn * u - yy * phi) / npp
            if k < n - 1:
                yy = yy + abs(z[k + 1] - z[k]) * u
            nn = npp
        return h

    def surface_profile_(self, e, cU, cV, extent=None, cenUV=None, woff=None):
        """TEL 4610 to 4650: the conic-sag profile of element `e` projected on the axes `cU`, `cV` (MATLAB's 1-based
        numbers: 1 x, 2 y, 3 z).  `extent` (> 0) replaces the aperture radius; `cenUV` = [u v] is the centre of the
        used section in the plane (the profile is drawn about it); `woff` is the out-of-plane offset of that centre
        from the vertex (the sag uses the full transverse radius).  Returns `(su, sv)`, 41 points each."""
        Rsig = -float(e["Kr"])
        Kc = float(e["Kc"])
        apr = float(e["ap_r"])
        if extent is not None and extent > 0:
            apr = float(extent)
        vu = float(e["Vpt"][cU - 1])
        vv = float(e["Vpt"][cV - 1])
        pu = float(e["psi"][cU - 1])
        pv = float(e["psi"][cV - 1])
        npn = ml_hypot(pu, pv)
        if npn > 0:
            pu = pu / npn
            pv = pv / npn
        tu = -pv
        tv = pu
        h0 = 0.0
        if cenUV is not None and np.size(cenUV) > 0:
            h0 = (cenUV[0] - vu) * tu + (cenUV[1] - vv) * tv
        w = 0.0
        if woff is not None and np.size(woff) > 0:
            w = float(woff)
        h = linspace(h0 - apr, h0 + apr, 41)
        if abs(Rsig) > 1e15:
            s = np.zeros(h.shape)                                 # flat (FP / Return)
        else:
            c = 1 / Rsig
            r2 = h * h + w * w
            disc = 1 - (1 + Kc) * (c * c) * r2
            disc[disc < 0] = 0.0
            s = c * r2 / (1 + np.sqrt(disc))
        su = vu + h * tu + s * pu
        sv = vv + h * tv + s * pv
        return su, sv

    def beam_offplane_(self, plane, cW, istart, iend, nE):
        """TEL 3136 to 3155: the out-of-plane (axis `cW`) beam centre of each element, from a DRAW fan in the plane
        orthogonal to `plane`.  A (nE,) array, NaN for an element with no rays."""
        oplane = "YZ"
        if str(plane).upper() == "YZ":
            oplane = "XZ"
        oc = (3, 2) if oplane == "YZ" else (3, 1)
        cwc = np.full(nE, np.nan)
        bo = _draw_rays(oplane, istart, iend)
        for k in range(1, nE + 1):
            m = bo["elt"] == k
            if not bool(np.any(m)):
                continue
            if oc[0] == cW:
                cwc[k - 1] = 0.5 * (_nmin(bo["U"][m]) + _nmax(bo["U"][m]))
            elif oc[1] == cW:
                cwc[k - 1] = 0.5 * (_nmin(bo["V"][m]) + _nmax(bo["V"][m]))
        return cwc

    def plane_list_(self, planes):
        """TEL 2959 to 2970: a planes argument (a sequence of names, or a text of two-letter tokens) as a list of
        names.  `DesignError('macos:design:Telescope:view_orthoviews:planes')` when it holds none."""
        if isinstance(planes, str):
            pl = re.findall(r"[A-Za-z][A-Za-z]", planes)
        else:
            pl = [str(p) for p in planes]
        if len(pl) == 0:
            raise DesignError("macos:design:Telescope:view_orthoviews:planes",
                              "planes must be a cellstr or token list of YZ/XZ/XY.")
        return pl

    # --------------------------------------------------------------------------------------------------------
    def draw_plane_(self, ax, plane, hide, istart, iend, nrays, fans="both"):
        """TEL 2972 to 3134: the real-ray layout of ONE plane into `ax` (a scene's axes dict, filled here): the ray
        bundle, each element's conic profile to its measured or real footprint, its label.  The design must be
        loaded (see `ensure_loaded_`).  `fans` applies to the XY view only: 'both', 'x' or 'y'."""
        nE = len(self._spec["elt"])
        istart, iend, nrays = _whole(istart), _whole(iend), _whole(nrays)     # MATLAB's doubles: 2.0 is element 2
        if iend <= 0:
            iend = nE
        assert_draw_frame_global(plane, "draw_plane_")
        b = _draw_rays(plane, istart, iend)
        up = str(plane).upper()
        if up == "YZ":
            cU, cV = 3, 2
        elif up == "XZ":
            cU, cV = 3, 1
        elif up == "XY":
            cU, cV = 1, 2
        else:
            raise DesignError("macos:design:Telescope:view_layout:plane", "plane must be YZ, XZ or XY.")
        axn = "XYZ"
        elts = self._spec["elt"]
        foot = np.zeros(nE)
        cenU_b = np.full(nE, np.nan)
        cenV_b = np.full(nE, np.nan)
        for k in range(1, nE + 1):
            mask = b["elt"] == k
            if not bool(np.any(mask)):
                continue
            e = elts[k - 1]
            pu = float(e["psi"][cU - 1])
            pv = float(e["psi"][cV - 1])
            npn = ml_hypot(pu, pv)
            if npn > 0:
                pu = pu / npn
                pv = pv / npn
            tu = -pv
            tv = pu
            tperp = (b["U"][mask] - float(e["Vpt"][cU - 1])) * tu + (b["V"][mask] - float(e["Vpt"][cV - 1])) * tv
            tlo = _nmin(tperp)
            thi = _nmax(tperp)
            foot[k - 1] = 0.5 * (thi - tlo)
            hc = 0.5 * (thi + tlo)
            cenU_b[k - 1] = float(e["Vpt"][cU - 1]) + hc * tu
            cenV_b[k - 1] = float(e["Vpt"][cV - 1]) + hc * tv
        obj = ax["obj"]
        # --- the real ray bundle ---
        if up == "XY":
            B = self.ray_bundle()
            i0 = max(1, istart)
            tol = 1.2 / max(2, self._spec["sampling"] - 1)
            sel = np.zeros(0, dtype=int)
            f = str(fans).lower()
            pup = B["pup"]
            if f in ("y", "both"):
                sel = np.concatenate([sel, slice_(pup[0, :], pup[1, :], tol, nrays)])
            if f in ("x", "both"):
                sel = np.concatenate([sel, slice_(pup[1, :], pup[0, :], tol, nrays)])
            for r in np.unique(sel):
                P = np.array(B["pos"][0][:, r, i0 - 1:iend], dtype=float)
                okr = B["ok"][0][r, i0 - 1:iend]
                P[:, ~okr] = np.nan                               # break the lost segments
                obj.append(_line(P[0, :], P[1, :], BEAM_COLOR, 0.5, "-", hidden=True))
        else:
            step = max(1, int(math.floor(b["nray"] / max(2, nrays))))
            for r in range(0, b["nray"], step):
                m = int(b["nper"][r])
                if m >= 2:
                    obj.append(_line(b["U"][:m, r], b["V"][:m, r], BEAM_COLOR, 0.5, "-", hidden=True))
        # --- the conic surfaces and the labels ---
        cW = 6 - cU - cV
        cwc = self.beam_offplane_(plane, cW, istart, iend, nE)
        Vspan = _nmax(b["V"]) - _nmin(b["V"])
        if Vspan <= 0:
            Vspan = 1.0
        gap = 0.075 * Vspan
        cw = 0.022 * Vspan
        placed = []
        hide = _row(hide)
        for k in range(max(1, istart), iend + 1):
            if k in hide:
                continue
            e = elts[k - 1]
            cen = None
            G3, hwk, _xo, _yo = self.aperture_center(k)
            if G3 is not None:
                ext = hwk
                cen = [float(G3[cU - 1]), float(G3[cV - 1])]
            elif foot[k - 1] > 0:
                ext = foot[k - 1] * 1.15
                cen = [cenU_b[k - 1], cenV_b[k - 1]]
            else:
                ext = float(e["ap_r"])
            woff = 0.0
            if not math.isnan(cwc[k - 1]):
                woff = cwc[k - 1] - float(e["Vpt"][cW - 1])
            su, sv = self.surface_profile_(e, cU, cV, ext, cen, woff)
            col = (0.0, 0.0, 0.0)
            if e["kind"] == "FocalPlane":
                col = _LETTER["m"]
            elif e["kind"] == "Return":
                col = GREEN
            obj.append(_line(su, sv, col, 2.4, hidden=True))
            lu0 = float(e["Vpt"][cU - 1])
            lv0 = float(e["Vpt"][cV - 1])
            if cen is not None:
                lu0, lv0 = cen[0], cen[1]
            lu, lv = lu0, lv0
            w = (len(e["name"]) + 2) * cw
            bumped = True
            while bumped:
                bumped = False
                for p in placed:
                    xov = (lu < p[0] + p[2]) and (p[0] < lu + w)
                    if xov and abs(lv - p[1]) < gap:
                        lv = lv + gap
                        bumped = True
                        break
            placed.append((lu, lv, w))
            if abs(lv - lv0) > 1e-9:
                obj.append(_line([lu0, lu], [lv0, lv], LEADER_COLOR, 0.4, "-", hidden=True))
            obj.append(_text(lu, lv, "  " + e["name"], 8, Interpreter="none"))
        ax["equal"] = True
        ax["grid"] = True
        ax["box"] = True
        ax["xlabel"] = axn[cU - 1] + " axis"
        ax["ylabel"] = axn[cV - 1] + " axis"
        ttl = "%s layout -- %s plane (real rays)" % (self._spec["family"], up)
        if hide.size > 0:
            ttl = ttl + "  [hidden: %s]" % _mat2str(hide)
        ax["title"] = ttl

    # --------------------------------------------------------------------------------------------------------
    def diagram_scene_(self):
        """TEL 1808 to 1839: the scene of `diagram`."""
        if self.is_nmirror_() and ("elt" not in self._spec or len(self._spec["elt"]) == 0):
            self.resolve_nmirror_()
        e = self._spec["elt"]
        n = len(e)
        z = np.array([float(x["Vpt"][2]) for x in e])
        y = np.array([float(x["Vpt"][1]) for x in e])
        h = self.paraxial_heights_()
        ax = new_axes_()
        obj = ax["obj"]
        obj.append(_line(z, y, _LETTER["r"], 1.2, "-", name="chief ray"))
        obj.append(_line(z, y + h, _LETTER["b"], 0.8, "-", name="marginal beam"))
        obj.append(_line(z, y - h, _LETTER["b"], 0.8, "-", hidden=True))
        for k in range(n):
            p = e[k]["psi"]
            apr = float(e[k]["ap_r"])
            bdir = np.array([-float(p[1]), float(p[2])])
            nb = ml_hypot(float(p[1]), float(p[2]))
            if nb > 0:
                bdir = bdir / nb
            sgn = np.array([-1.0, 1.0])
            zz = z[k] + apr * sgn * bdir[0]
            yy = y[k] + apr * sgn * bdir[1]
            col = _LETTER["k"]
            if e[k]["kind"] == "FocalPlane":
                col = _LETTER["m"]
            if e[k]["kind"] == "Return":
                col = GREEN
            obj.append(_line(zz, yy, col, 2.5, hidden=True))
            obj.append(_text(z[k], y[k], "  " + e[k]["name"], 8, VerticalAlignment="bottom"))
        ax["equal"] = True
        ax["grid"] = True
        ax["box"] = True
        ax["xlabel"] = "z  (optical axis)"
        ax["ylabel"] = "y  (transverse)"
        ax["title"] = "%s layout (side view) -- bodies black, FP magenta" % self._spec["family"]
        return {"position": [80, 80, 980, 520], "sgtitle": "", "ax": [ax],
                "legend": [{"ax": 0, "strings": ["chief ray", "marginal beam"], "location": "best"}],
                "colorbar": []}

    def layout_scene_(self, plane="YZ", *, hide=(), istart=0, iend=0, nrays=25):
        """TEL 1868 to 1872: the scene of `view_layout`."""
        self.ensure_loaded_()
        ax = new_axes_()
        self.draw_plane_(ax, plane, hide, istart, iend, nrays)
        return {"position": [60, 60, 1000, 560], "sgtitle": "", "ax": [ax], "legend": [], "colorbar": []}

    def orthoviews_scene_(self, planes=("YZ", "XZ"), *, hide=(), istart=0, iend=0, nrays=25, zoom=(), fans="both",
                          zoom_fans="both"):
        """TEL 1905 to 1937: the scene of `view_orthoviews`."""
        pl = self.plane_list_(planes)
        nz = len(zoom) > 0
        if nz:
            z2 = zoom[1] if len(zoom) >= 2 else None
            # MATLAB's `isnumeric`: false for a logical array (and for text)
            numeric = z2 is not None and not isinstance(z2, str) and \
                np.asarray(z2).dtype.kind in "iuf"
            if len(zoom) < 2 or len(zoom) > 3 or not numeric or _numel(z2) != 4:
                raise DesignError("macos:design:Telescope:orthoviews:zoom",
                                  "zoom must be {'PLANE',[Ulo Uhi Vlo Vhi]} or {...,[istart iend]}.")
        npn = len(pl) + (1 if nz else 0)
        self.ensure_loaded_()
        axes = []
        for p in pl:
            ax = new_axes_()
            self.draw_plane_(ax, p, hide, istart, iend, nrays, fans)
            axes.append(ax)
        if nz:
            zp = self.plane_list_(zoom[0])
            zi, ze = istart, iend
            if len(zoom) == 3:
                zr = _row(zoom[2])
                zi = _whole(float(zr[0]))
                if zr.size > 1:
                    ze = _whole(float(zr[1]))
            ax = new_axes_()
            self.draw_plane_(ax, zp[0], hide, zi, ze, nrays, zoom_fans)
            r = _row(zoom[1])
            ax["xlim"] = [float(r[0]), float(r[1])]
            ax["ylim"] = [float(r[2]), float(r[3])]
            ax["title"] = "%s detail" % zp[0]
            axes.append(ax)
        return {"position": [40, 60, min(520 * npn, 1560), 540],
                "sgtitle": "%s -- orthographic layout (real rays)" % self._spec["family"],
                "ax": axes, "legend": [], "colorbar": []}

    def field_map_scene_(self, scan, *, kind="contour"):
        """TEL 2240 to 2292: the scene of `view_field_map`.  `scan` is a `realize_apertures` result (a dict with
        `fields` (K x 2, arcmin) and `wfe` (K,), and optionally `metric`).  A grid of fields is a filled contour
        (`kind='contour'`) or a surface (`'surf'`), anything else a scatter; a lost field (NaN) is grey."""
        if not (isinstance(kind, str) and kind in ("contour", "surf")):
            raise DesignError("MATLAB:validators:mustBeMember",
                              "Invalid value for 'kind' argument. Value must be a member of this set:\n"
                              "    'contour'\n    'surf'\n")
        fields = np.asarray(scan["fields"], dtype=float)
        fx = fields[:, 0].copy()
        fy = fields[:, 1].copy()
        w = np.asarray(scan["wfe"], dtype=float).reshape(-1)
        ux = uniquetol(fx, 1e-9)
        uy = uniquetol(fy, 1e-9)
        metric = "global"
        if "metric" in scan and scan["metric"] is not None and len(scan["metric"]) > 0:
            metric = scan["metric"]
        isgrid = ux.size >= 2 and uy.size >= 2 and w.size == ux.size * uy.size
        nlost = int(np.count_nonzero(~np.isfinite(w)))
        ax = new_axes_()
        obj = ax["obj"]
        if isgrid:
            W = np.full((uy.size, ux.size), np.nan)
            for i in range(w.size):
                ix = np.nonzero(np.abs(ux - fx[i]) < 1e-9)[0]
                iy = np.nonzero(np.abs(uy - fy[i]) < 1e-9)[0]
                if ix.size > 0 and iy.size > 0:
                    W[iy[0], ix[0]] = w[i]
            if kind == "surf":
                obj.append({"type": "surface", "XData": ux.copy(), "YData": uy.copy(), "ZData": W.copy(),
                            "CData": W.copy(), "FaceColor": "interp", "EdgeColor": "none"})
                ax["view"] = [40.0, 30.0]
                ax["zlabel"] = "RMS WFE (waves)"
                ax["grid"] = True                                 # MATLAB's surf axes: grid on, box off
            else:
                if nlost > 0:
                    ax["color"] = GREY_FILL
                    X = [ux[0], ux[-1], ux[-1], ux[0]]
                    Y = [uy[0], uy[0], uy[-1], uy[-1]]
                    obj.append({"type": "patch", "XData": _row(X), "YData": _row(Y), "FaceColor": GREY_FILL,
                                "EdgeColor": "none", "HandleVisibility": "off",
                                "Vertices": np.column_stack([_row(X), _row(Y)]), "Faces": [1, 2, 3, 4]})
                fin = W[np.isfinite(W)]
                if fin.size > 0:
                    zmin = float(np.min(fin))
                    zmax = float(np.max(fin))
                    # contourf(x, y, Z, 12): 13 levels, the least value and then twelve equal steps of a 13th of
                    # the range (the greatest value is the top of the last band).  Measured on the ten records of
                    # ref/d5/d5_figures.mat: equal to the last bit with MATLAB's linspace(zmin, zmax, 14)(1:13).
                    levels = linspace(zmin, zmax, 14)[:13]
                    if not zmax > zmin:
                        # every finite value equal (a constant map, or one finite field): MATLAB draws no bands and
                        # keeps ONE level, the value (records h*.map_const, h*.map_one of ref/d5/d5_figures2.mat)
                        levels = levels[:1]
                else:
                    levels = np.zeros(0)
                obj.append({"type": "contour", "XData": ux.copy(), "YData": uy.copy(), "ZData": W.copy(),
                            "LevelList": levels, "LineColor": "none", "Fill": 1})
                ax["equal"] = True
                ax["tight"] = True
                # MATLAB's axes of a contour: grid off, box on; but where `hold(ax, 'on')` made the axes first (the
                # grey underlay of a lost field) the box stays off
                ax["box"] = nlost == 0
        else:
            fin = np.isfinite(w)
            cd = w[fin] if np.any(fin) else np.array(MATLAB_COLOR_ORDER_1)
            obj.append({"type": "scatter", "XData": fx[fin].copy(), "YData": fy[fin].copy(), "SizeData": 45.0,
                        "CData": cd, "MarkerFaceColor": "flat", "MarkerEdgeColor": "none"})
            if not bool(np.all(fin)):
                obj.append({"type": "scatter", "XData": fx[~fin].copy(), "YData": fy[~fin].copy(), "SizeData": 45.0,
                            "CData": np.array(GREY_LOST), "Marker": "x", "LineWidth": 1.2})
            ax["equal"] = True
            ax["tight"] = True
        ax["xlabel"] = "\\theta_x (arcmin)"
        ax["ylabel"] = "\\theta_y (arcmin)"
        ttl = "%s -- RMS WFE over field  [metric: %s]" % (self._spec["family"], metric)
        if nlost > 0:
            ttl = sprintf("%s\n(%d/%d fields lost -- grey)", ttl, nlost, w.size)
        ax["title"] = ttl
        return {"position": [60, 60, 620, 500], "sgtitle": "", "ax": [ax], "legend": [],
                "colorbar": [{"ax": 0, "label": "RMS WFE (waves)"}]}

    # --------------------------------------------------------------------------------------------------------
    def diagram(self, *, save="", visible=True):
        """TEL 1794 to 1841: the side view (z horizontal, y vertical): each element's body, the chief ray and the
        marginal beam of a paraxial trace.  Does not touch the engine.  Returns the matplotlib Figure; `save` is a
        PNG path (150 dpi); `visible=False` makes a Figure that is not in pyplot."""
        fig = draw_scene_(self.diagram_scene_(), visible)
        if save:
            fig.savefig(save, dpi=150)
        return fig

    def view_layout(self, plane="YZ", *, hide=(), istart=0, iend=0, nrays=25, save="", visible=True):
        """TEL 1843 to 1874: the real-ray layout in one plane ('YZ', 'XZ' or 'XY') with each element's conic
        profile.  `hide`: element numbers (1-based) whose surface is not drawn; `istart`, `iend`: the element range
        (0 = from the source, 0 = to the last); `nrays`: about how many rays are drawn."""
        fig = draw_scene_(self.layout_scene_(plane, hide=hide, istart=istart, iend=iend, nrays=nrays), visible)
        if save:
            fig.savefig(save, dpi=150)
        return fig

    def view_orthoviews(self, planes=("YZ", "XZ"), *, hide=(), istart=0, iend=0, nrays=25, save="", visible=True,
                        zoom=(), fans="both", zoom_fans="both"):
        """TEL 1876 to 1939: `view_layout` in several planes side by side (`planes`: a sequence of names or a text of
        tokens such as 'YZ XZ XY'), and with `zoom=(plane, [Ulo, Uhi, Vlo, Vhi])` or `(plane, rect, [istart,
        iend])` one more panel of that plane cropped to the window.  `fans` and `zoom_fans`: the XY panels' fans,
        'both', 'x' or 'y'."""
        fig = draw_scene_(self.orthoviews_scene_(planes, hide=hide, istart=istart, iend=iend, nrays=nrays,
                                                 zoom=zoom, fans=fans, zoom_fans=zoom_fans), visible)
        if save:
            fig.savefig(save, dpi=150)
        return fig

    def view_field_map(self, scan, *, kind="contour", save="", visible=True):
        """TEL 2215 to 2294: the map of the RMS WFE over the field from a `realize_apertures` scan: a filled contour
        or a surface (`kind` 'contour' or 'surf') where the fields lie on a grid, a coloured scatter otherwise; a
        lost field is grey.  Reads only `scan`; does not touch the engine."""
        if not isinstance(scan, dict):
            raise DesignError("MATLAB:validation:UnableToConvert", "scan must be a struct (a dict).")
        fig = draw_scene_(self.field_map_scene_(scan, kind=kind), visible)
        if save:
            fig.savefig(save, dpi=150)
        return fig


# ------------------------------------------------------------------------------------------------------------
# the drawing
# ------------------------------------------------------------------------------------------------------------
# An approximation of MATLAB's default colormap `parula` by nine anchors (matplotlib has none).
_PARULA = [(0.2422, 0.1504, 0.6603), (0.2810, 0.3228, 0.9579), (0.1786, 0.5289, 0.9682), (0.0689, 0.6948, 0.8394),
           (0.2161, 0.7843, 0.5923), (0.6720, 0.7793, 0.2227), (0.9970, 0.7659, 0.2199), (0.9763, 0.9831, 0.0538)]


def _parula():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("parula_approx", _PARULA)


def _tex(s):
    """MATLAB's TeX text (`\\theta_x`) as matplotlib's mathtext."""
    return re.sub(r"(\\[A-Za-z]+(?:_[A-Za-z0-9]|_\{[^}]*\})?)", r"$\1$", s)


def draw_scene_(scene, visible):
    """Render a scene (see the module's note) with matplotlib; return the `matplotlib.figure.Figure`.  `visible`
    False: a Figure with an Agg canvas that pyplot does not know (no window, no global state); True: a pyplot
    figure (it shows in an interactive session).  The figure is MATLAB's Position width and height in pixels at 96
    pixels an inch.  The scene's axes are `fig.axes[:len(scene['ax'])]`; a colorbar's axes follow them."""
    pos = scene["position"]
    figsize = (pos[2] / 96.0, pos[3] / 96.0)
    if visible:
        import matplotlib.pyplot as plt
        fig = plt.figure(figsize=figsize, dpi=96, layout="constrained")
    else:
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure
        fig = Figure(figsize=figsize, dpi=96, layout="constrained")
        FigureCanvasAgg(fig)
    n = len(scene["ax"])
    axs = []
    mappables = {}
    for i, a in enumerate(scene["ax"]):
        has3d = any(o["type"] == "surface" for o in a["obj"])
        ax = fig.add_subplot(1, n, i + 1, projection="3d") if has3d else fig.add_subplot(1, n, i + 1)
        axs.append(ax)
        _draw_axes(fig, ax, a, i, mappables)
    if scene["sgtitle"]:
        fig.suptitle(scene["sgtitle"])
    for lg in scene["legend"]:
        ax = axs[lg["ax"]]
        h = [ln for ln in ax.lines if not ln.get_label().startswith("_")]
        if h:
            ax.legend(handles=h, loc=lg["location"])
    for cb in scene["colorbar"]:
        m = mappables.get(cb["ax"])
        if m is not None:
            fig.colorbar(m, ax=axs[cb["ax"]], label=cb["label"])
    return fig


def _draw_axes(fig, ax, a, ia, mappables):
    from matplotlib.patches import Polygon
    cmap = _parula()
    is3d = any(o["type"] == "surface" for o in a["obj"])
    if a["color"] is not None:
        ax.set_facecolor(a["color"])
    for o in a["obj"]:
        t = o["type"]
        if t == "line":
            hidden = o.get("HandleVisibility", "on") == "off"
            label = o.get("DisplayName", "")
            ax.plot(o["XData"], o["YData"], color=o["Color"], linewidth=o["LineWidth"],
                    linestyle=o.get("LineStyle", "-"), label="_nolegend_" if (hidden or not label) else label)
        elif t == "text":
            va = {"middle": "center"}.get(o.get("VerticalAlignment", "middle"), o.get("VerticalAlignment", "middle"))
            # MATLAB does not show a label whose anchor lies outside fixed limits (the zoom panel)
            clip = a["xlim"] is not None or a["ylim"] is not None
            tx = ax.text(o["Position"][0], o["Position"][1], o["String"], fontsize=o["FontSize"], va=va,
                         ha=o.get("HorizontalAlignment", "left"), clip_on=clip)
            if clip:
                tx.set_in_layout(False)
        elif t == "patch":
            ax.add_patch(Polygon(o["Vertices"], closed=True, facecolor=o["FaceColor"], edgecolor="none", zorder=0))
        elif t == "contour":
            lv = np.asarray(o["LevelList"], dtype=float)
            Z = np.ma.masked_invalid(o["ZData"])
            if lv.size > 1 and lv[-1] > lv[0] and Z.count() > 0:
                top = float(np.nextafter(np.nanmax(o["ZData"]), np.inf))
                cs = ax.contourf(o["XData"], o["YData"], Z, levels=list(lv) + [top], cmap=cmap)
                mappables[ia] = cs
        elif t == "surface":
            xs, ys, Zs = np.asarray(o["XData"], dtype=float), np.asarray(o["YData"], dtype=float), np.asarray(o["ZData"])
            if np.all(np.isfinite(Zs)):
                # MATLAB's `shading interp` colors by vertex; plot_surface colors a face by its mean: draw the
                # bilinear surface on a finer grid so that the colors vary across a cell
                nx, ny = max(len(xs), 41), max(len(ys), 41)
                xf, yf = np.linspace(xs[0], xs[-1], nx), np.linspace(ys[0], ys[-1], ny)
                tmp = np.array([np.interp(xf, xs, Zs[i, :]) for i in range(len(ys))])
                Zs = np.array([np.interp(yf, ys, tmp[:, j]) for j in range(nx)]).T
                xs, ys = xf, yf
            X, Y = np.meshgrid(xs, ys)
            Z = np.ma.masked_invalid(Zs)
            lim = {}
            if Z.count() > 0:
                lim = {"vmin": float(Z.min()), "vmax": float(Z.max())}
            sf = ax.plot_surface(X, Y, Z, cmap=cmap, linewidth=0, antialiased=True, **lim)
            mappables[ia] = sf
        elif t == "scatter":
            c = np.asarray(o["CData"], dtype=float)
            x, y = np.asarray(o["XData"], dtype=float), np.asarray(o["YData"], dtype=float)
            if o.get("Marker", "o") == "x":
                ax.scatter(x, y, s=o["SizeData"], c=[tuple(c)], marker="x", linewidths=o.get("LineWidth", 0.5))
            else:
                if x.size > 0:
                    sc = ax.scatter(x, y, s=o["SizeData"], c=c, cmap=cmap)
                else:
                    sc = ax.scatter(x, y, s=o["SizeData"])
                    sc.set_cmap(cmap)
                    sc.set_clim(0.0, 1.0)
                mappables.setdefault(ia, sc)
    if a["xlabel"]:
        ax.set_xlabel(_tex(a["xlabel"]))
    if a["ylabel"]:
        ax.set_ylabel(_tex(a["ylabel"]))
    if a["zlabel"] and is3d:
        ax.set_zlabel(a["zlabel"])
    if a["title"]:
        ax.set_title(a["title"], fontsize=10)
    if a["grid"]:
        ax.grid(True, color="0.15", alpha=0.15, linewidth=0.5)
    if not a["box"] and not is3d:
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    if a["equal"] and not is3d:
        # MATLAB's `axis equal`; where the scene fixes the limits (the zoom panel) the box takes the shape instead
        fixed = a["xlim"] is not None or a["ylim"] is not None
        ax.set_aspect("equal", adjustable="box" if fixed else "datalim")
    if a["tight"] and not is3d:
        ax.margins(0)
        ax.autoscale(tight=True)
    if a["xlim"] is not None:
        ax.set_xlim(a["xlim"])
    if a["ylim"] is not None:
        ax.set_ylim(a["ylim"])
    if a["view"] is not None and is3d:
        ax.view_init(elev=a["view"][1], azim=a["view"][0] - 90)
        ax.set_box_aspect(None, zoom=0.85)
