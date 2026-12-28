"""Slice S8 of step D5: clipping, off-axis sections and the placement of the detector.  TEL is
app/mmacos/src/+macos/+design/Telescope.m of the MATLAB library.

`check_clipping`, `fan_pt_`, `set_offaxis`, `resolve_section_poles_`, `clearance_solve_`, `probe_clearance_`,
`clear_targets_`, `restore_decenter_` and `align_focal_plane`.  The engine wrappers MATLAB calls (`draw_rays`) are
the functions of the binding `pymacos.macos`, reached through `pymacos.design.session`; every engine call is inside
`session.quiet()`.  Engine element numbers are MATLAB's (1-based); lists and arrays are 0-based."""
import math
import warnings

import numpy as np

from .. import session
from ..drawframe import assert_draw_frame_global
from ..errors import DesignError, DesignWarning
from ..fields import field_grid
from ..mlab import mmean, mtimes, rowsum
from ..mlmath import acosd as ml_acosd
from ..mlsolve import solve as ml_solve
from ..mltext import sprintf
from .mlinalg import dot3, norm3, rowtimes3
from .trace import _fields_nx2

_INF = math.inf


def _cm(a):
    """The elements of a 2-D array in MATLAB's order (column by column), as a 1-D array."""
    return np.asarray(a).T.reshape(-1)


def _mean(x):
    """MATLAB's `mean` of a vector, to the last bit (`pymacos.design.mlab.mmean`: MATLAB adds a vector of 44 elements or
    more in four partial sums, not left to right)."""
    return mmean(x)


def _is_name(x):
    return isinstance(x, str)


def _fan(b):
    """A fan of `draw_rays`: U, V floats (nDE x nRay), `elt` and `nper` integers, `nray` an int."""
    return {"U": np.asarray(b["U"], dtype=float), "V": np.asarray(b["V"], dtype=float),
            "elt": np.asarray(b["elt"]).astype(np.int64), "nper": np.asarray(b["nper"]).astype(np.int64).reshape(-1),
            "nray": int(b["nray"])}


class TelescopeOffaxis:
    """Slice S8.  Is a body standing in a beam that is not its own (`check_clipping`), the unobscured off-axis
    section (`set_offaxis` and its search), and the detector placed on the best foci of several fields
    (`align_focal_plane`)."""

    # --------------------------------------------------------------------------------------------------------
    def draw_fan_(self, plane, nE):
        """MATLAB `macos.draw_rays(plane, 0, nE)` as a dict of arrays (see `_fan`)."""
        with session.quiet():
            b = session.engine().draw_rays(plane, 0, int(nE))
        return _fan(b)

    def fan_pt_(self, bb, i, r, isy, ctr, nE):
        """TEL 3651 to 3664: the 3-D point of crossing `i` (0-based) on ray `r` of a meridian fan `bb`.  y-fan
        (`isy`): off-plane x = the beam centre x at the crossed element; x-fan: off-plane y = the centre y.
        `ctr` column 0 is the source (element 0), column k the element k."""
        ke = int(bb["elt"][i, r])
        cx = 0.0
        cy = 0.0
        if 0 <= ke <= nE:
            cx = ctr[0, ke]
            cy = ctr[1, ke]
        if isy:
            return np.array([cx, bb["V"][i, r], bb["U"][i, r]])
        return np.array([bb["V"][i, r], cy, bb["U"][i, r]])

    # --------------------------------------------------------------------------------------------------------
    def check_clipping(self, *, quiet=False, noload=False, tol=1e-9):
        """TEL 2296 to 2485: the 3-D body-in-beam obscuration and the footprint margin.  Returns a list of dicts,
        one per element: `name`, `kind`, `ap_r` (aperture radius), `foot_r` (realised footprint radius),
        `margin` (`ap_r - foot_r`), `obstructs` (int: the beam segments the body pierces), `clearance` (float,
        `inf` where no foreign beam crosses the body's plane), `ok` (bool: `obstructs == 0`).  Prints the table and
        the verdict unless `quiet`.  `noload` skips the build when the design is already loaded."""
        if not noload:
            if not self.has_rx_():
                self.build()
            else:
                self.build("", init=False)
        sp = self._spec
        e = sp["elt"]
        nE = len(e)

        Vpt = np.zeros((3, nE))
        psi = np.zeros((3, nE))
        apr = np.zeros(nE)
        is_body = [False] * nE
        hole = np.zeros(nE)
        for k in range(nE):
            Vpt[:, k] = np.asarray(e[k]["Vpt"], dtype=float).reshape(-1)
            p = np.asarray(e[k]["psi"], dtype=float).reshape(-1)
            npn = norm3(p)
            if npn > 0:
                p = np.array([p[0] / npn, p[1] / npn, p[2] / npn])
            psi[:, k] = p
            apr[k] = float(e[k]["ap_r"])
            is_body[k] = e[k]["kind"] in ("Reflector", "FocalPlane")
            if "holes" in sp and sp["holes"] is not None and len(sp["holes"]) > 0:
                for h in sp["holes"]:
                    if h["name"] == e[k]["name"]:
                        hole[k] = float(h["r"])
                        break

        byz = self.draw_fan_("YZ", nE)                            # y-fan: V = Y, U = Z
        bxz = self.draw_fan_("XZ", nE)                            # x-fan: V = X, U = Z

        ctr = Vpt.copy()
        foot = np.zeros(nE)
        for k in range(nE):
            kk = k + 1
            my = byz["elt"] == kk
            mx = bxz["elt"] == kk
            any_y = bool(np.any(my))
            any_x = bool(np.any(mx))
            if not any_y and not any_x:
                continue
            cx = Vpt[0, k]
            if any_x:
                cx = _mean(_cm(bxz["V"])[_cm(mx)])
            cy = Vpt[1, k]
            if any_y:
                cy = _mean(_cm(byz["V"])[_cm(my)])
            zz = np.concatenate([_cm(byz["U"])[_cm(my)], _cm(bxz["U"])[_cm(mx)]])
            cz = _mean(zz)
            ctr[:, k] = [cx, cy, cz]
            ry = 0.0
            if any_y:
                ry = float(np.max(np.abs(_cm(byz["V"])[_cm(my)] - cy)))
            rx = 0.0
            if any_x:
                rx = float(np.max(np.abs(_cm(bxz["V"])[_cm(mx)] - cx)))
            foot[k] = max(rx, ry)

        # the source point (crossing 1 of every ray, element 0) needs its own beam centre (row 1 only)
        ctr0 = np.zeros(3)
        s0x = (bxz["nper"] >= 1) & (bxz["elt"][0, :] == 0)
        s0y = (byz["nper"] >= 1) & (byz["elt"][0, :] == 0)
        if np.any(s0x):
            ctr0[0] = _mean(bxz["V"][0, s0x])
        if np.any(s0y):
            ctr0[1] = _mean(byz["V"][0, s0y])
        ctr = np.hstack([ctr0.reshape(3, 1), ctr])                # column 0 = the source, column k = element k

        obstructs = [0] * nE
        clr = [_INF] * nE
        own = [[False] * nE for _ in range(nE)]
        for k in range(2, nE):                                    # MATLAB k = 3:nE
            if e[k]["kind"] == "FocalPlane" and e[k - 1]["kind"] == "Return" and e[k - 2]["kind"] == "Return":
                own[k][k - 2] = True
                own[k][k - 1] = True
        is_ret = [el["kind"] == "Return" for el in e]
        for pss in (1, 2):
            isy = pss == 1
            bb = byz if isy else bxz
            for r in range(bb["nray"]):
                npr = int(bb["nper"][r])
                for i in range(npr - 1):                          # crossings i and i + 1 (0-based)
                    ea = int(bb["elt"][i, r])
                    eb = int(bb["elt"][i + 1, r])
                    if 1 <= ea <= nE and is_ret[ea - 1]:
                        continue                                  # construction, not light
                    A = self.fan_pt_(bb, i, r, isy, ctr, nE)
                    B = self.fan_pt_(bb, i + 1, r, isy, ctr, nE)
                    AB = B - A
                    for k in range(nE):
                        kk = k + 1
                        if not is_body[k] or kk == ea or kk == eb:
                            continue
                        if (ea >= 1 and own[k][ea - 1]) or (eb >= 1 and own[k][eb - 1]):
                            continue                              # its own retrace leg
                        den = dot3(psi[:, k], AB)
                        if abs(den) < 1e-30:
                            continue                              # grazes the plane
                        t = dot3(psi[:, k], ctr[:, kk] - A) / den
                        if t <= tol or t >= 1 - tol:
                            continue
                        Q = A + t * AB
                        rho = norm3(Q - ctr[:, kk])
                        if rho < hole[k]:
                            continue                              # through the hole
                        clr[k] = min(clr[k], rho)
                        if rho < foot[k]:
                            obstructs[k] += 1

        rep = []
        for k in range(nE):
            margin = apr[k] - foot[k]
            clearance = clr[k] - foot[k]
            rep.append({"name": e[k]["name"], "kind": e[k]["kind"], "ap_r": float(apr[k]), "foot_r": float(foot[k]),
                        "margin": float(margin), "obstructs": int(obstructs[k]), "clearance": float(clearance),
                        "ok": obstructs[k] == 0})

        if not quiet:
            print(sprintf("check_clipping  (family=%s, %d elements)", sp["family"], nE))
            print(sprintf("  %-10s %-10s %9s %9s %9s %9s %8s  %s", "name", "kind", "ap_r", "foot_r", "margin",
                          "clearnce", "obstruct", "status"))
            for k in range(nE):
                st = "OK" if rep[k]["ok"] else "** CLIP"
                cstr = sprintf("%9.4g", rep[k]["clearance"])
                if math.isinf(rep[k]["clearance"]):
                    cstr = sprintf("%9s", "--")
                print(sprintf("  %-10s %-10s %9.4g %9.4g %9.4g %s %8d  %s",
                              rep[k]["name"], rep[k]["kind"], rep[k]["ap_r"], rep[k]["foot_r"], rep[k]["margin"],
                              cstr, rep[k]["obstructs"], st))
            if all(x["ok"] for x in rep):
                print("  => layout is CLEAR (no body-in-beam, beams fit apertures)")
            else:
                print("  => layout has CONFLICTS: margin<0 = own beam overfills aperture; clearance<0 = body cuts "
                      "a foreign beam")
        return rep

    # --------------------------------------------------------------------------------------------------------
    def set_offaxis(self, clear, *, dist=math.nan, margin=0.05, max_dist=math.nan):
        """TEL 594 to 656: build an unobscured off-axis section.  `clear` (required) names what the off-axis is
        for: a name, a list of names, `'all'` (every mirror) or `'none'` (no search: keep the decenter, or take
        `dist`).  `dist`: an explicit +y decenter (m); omitted: the smallest decenter that clears the named
        bodies by `margin` times D (a bisection on [0, `max_dist`], default 1.5 D).  Returns the decenter (m)."""
        dist = _scalar_arg(dist, "dist")
        margin = _scalar_arg(margin, "margin")
        max_dist = _scalar_arg(max_dist, "max_dist")
        D = self._spec["in"]["D"]
        if not math.isnan(dist):
            d = dist
        elif _is_name(clear) and clear.lower() == "none":
            d = self._spec["aperture_decenter"]
        else:
            hi = max_dist
            if math.isnan(hi):
                hi = 1.5 * D
            d = self.clearance_solve_(clear, margin * D, hi)
        self._spec["aperture_decenter"] = d
        self._spec["offaxis_section"] = True
        self.resolve_section_poles_()
        return float(d)

    def resolve_section_poles_(self):
        """TEL 3546 to 3587: for every mirror, set the pole (the beam-footprint centre on the parent surface) and
        `nrm` (the analytic outward normal there), so that `emit_` writes a true off-axis section."""
        self.build("", init=False)
        nE = len(self._spec["elt"])
        assert_draw_frame_global("XY", "resolve_section_poles_")
        b = self.draw_fan_("XY", nE)                              # U = X, V = Y (frame asserted)
        for k in range(nE):
            e = self._spec["elt"][k]
            if e["kind"] != "Reflector":
                continue
            m = _cm(b["elt"] == k + 1)
            if not bool(np.any(m)):
                continue
            xc = _mean(_cm(b["U"])[m])
            yc = _mean(_cm(b["V"])[m])
            Vpt = np.asarray(e["Vpt"], dtype=float).reshape(-1)
            ps = np.asarray(e["psi"], dtype=float).reshape(-1)
            nps = norm3(ps)
            psi = np.array([ps[0] / nps, ps[1] / nps, ps[2] / nps])
            off = np.array([xc - Vpt[0], yc - Vpt[1], 0.0])
            off = off - dot3(psi, off) * psi
            d = norm3(off)
            R = abs(float(e["Kr"]))
            K = float(e["Kc"])
            if d < 1e-12 or R >= 1e21:
                self._spec["elt"][k]["pole"] = None
                self._spec["elt"][k]["nrm"] = None
                continue
            that = off / d
            q = d / R
            u = min((1 + K) * (q * q), 1 - 1e-12)
            sag = (d * d) / (R * (1 + math.sqrt(1 - u)))
            sp = q / math.sqrt(1 - u)
            pole = Vpt + d * that + sag * psi
            nrm = psi - sp * that
            nrm = nrm / norm3(nrm)
            self._spec["elt"][k]["pole"] = pole.copy()
            self._spec["elt"][k]["nrm"] = nrm.copy()
        self.build("", init=False)

    def clearance_solve_(self, target, margin_m, hi):
        """TEL 3589 to 3611: the smallest +y decenter (m) at which the body `target` clears every foreign beam by
        at least `margin_m` (a bisection on [0, `hi`]).  The decenter the object had is put back when this ends,
        however it ends."""
        saved_d = self._spec["aperture_decenter"]
        try:
            if self.probe_clearance_(0, target) >= margin_m:
                return 0.0                                        # already clear
            if self.probe_clearance_(hi, target) < margin_m:
                # a cell `target` is joined into one text, as MATLAB now does (it used to raise an error here)
                tn = target if _is_name(target) else ", ".join(target)
                warnings.warn(DesignWarning(
                    "macos:design:Telescope:offaxis:noclear",
                    sprintf("%s does not clear by %.3g m even at decenter %.3g m; using the max.", tn, margin_m, hi)))
                return hi
            lo = 0
            d = hi
            for _ in range(40):
                d = 0.5 * (lo + hi)
                if self.probe_clearance_(d, target) >= margin_m:
                    hi = d
                else:
                    lo = d
                if (hi - lo) < 1e-4 * max(1, self._spec["in"]["D"]):
                    break
            return hi                                             # the cleared side
        finally:
            self.restore_decenter_(saved_d)

    def probe_clearance_(self, d, target):
        """TEL 3613 to 3632: the worst signed clearance (m) over the target set at the +y decenter `d`: negative
        when a targeted body still pierces a foreign beam; 1e9 when every target is infinitely clear."""
        self._spec["aperture_decenter"] = d
        self.build("", init=False)
        rep = self.check_clipping(noload=True, quiet=True)
        names = self.clear_targets_(target)
        c = _INF
        for r in rep:
            if r["name"] not in names:
                continue
            ck = r["clearance"]
            if r["obstructs"] > 0:
                ck = -abs(ck)                                     # pierced -> negative
            if math.isinf(ck) and ck > 0:
                continue                                          # infinitely clear
            c = min(c, ck)
        if math.isinf(c) and c > 0:
            c = 1e9                                               # all targets clear (a -Inf stays)
        return c

    def clear_targets_(self, target):
        """TEL 3634 to 3649: a `clear` argument (a name, a list of names, `'all'`) as a list of mirror names."""
        if isinstance(target, (list, tuple)):
            return list(target)
        if _is_name(target) and target.lower() != "all":
            return [target]
        return [el["name"] for el in self._spec["elt"] if el["kind"] == "Reflector"]

    def restore_decenter_(self, d):
        """TEL 3666 to 3670: put the decenter back after the probing."""
        self._spec["aperture_decenter"] = d

    # --------------------------------------------------------------------------------------------------------
    def align_focal_plane(self, *, grid=0, span_arcmin=0.25, fields=None, allow_pupil=False):
        """TEL 375 to 525: place and tilt the focal plane from the best foci of several fields.  The fields are the
        centre (always, as the anchor) and a 4-point cross of radius `span_arcmin` (default), or an `grid` x `grid`
        grid over +/- `span_arcmin`, or the explicit `fields` (N x 2, rad, at least 2 and not collinear with the
        centre).  Each field's best focus is the least-squares closest point to its ray bundle; a plane is fitted
        through the foci; the FocalPlane's `Vpt` (the centre focus projected on the plane) and `psi` (the plane's
        normal, along the arriving chief ray) are set and the deck is written again.  Run BEFORE `add_pupil`
        unless `allow_pupil`.  Returns a dict: `fields` (nF x 2, row 0 the centre), `foci` (3 x nF), `fp_vpt`,
        `psi` (3,), `tilt_deg`, `defocus_m`, `sag_m`, `spot_rms_m` (nF,), `fit_rms_m`, and with `grid > 0` the
        dict `map` of `thx_arcmin`, `thy_arcmin`, `sag_m` (each grid x grid)."""
        gr = _scalar_arg(grid, "grid")
        if not math.isfinite(gr) or gr != math.floor(gr):         # NaN and Inf: mustBeInteger refuses them
            raise DesignError("MATLAB:validators:mustBeInteger", "grid must be an integer.")
        if gr < 0:
            raise DesignError("MATLAB:validators:mustBeNonnegative", "grid must be nonnegative.")
        grid = int(gr)
        span_arcmin = _scalar_arg(span_arcmin, "span_arcmin")
        if not span_arcmin > 0:
            raise DesignError("MATLAB:validators:mustBePositive", "span_arcmin must be positive.")
        F = _fields_nx2(np.zeros((0, 2)) if fields is None else fields, "fields")
        allow_pupil = bool(np.asarray(allow_pupil).reshape(-1)[0])

        self.ensure_loaded_()
        e = self._spec["elt"]
        if any(el["name"] == "FP_return" for el in e) and not allow_pupil:
            raise DesignError("macos:design:Telescope:align_fp:afterPupil",
                              "align_focal_plane must run BEFORE add_pupil.")
        fk = None
        for i, el in enumerate(e):
            if el["kind"] == "FocalPlane":
                fk = i + 1                                        # MATLAB's find(..., 1, 'last'), 1-based
        if fk is None:
            raise DesignError("macos:design:Telescope:align_fp:none", "no FocalPlane element.")
        if F.shape[0] == 0:
            if grid > 0:
                F = field_grid(span_arcmin, grid, units="arcmin")
                F = F[np.any(np.abs(F) > 1e-12, axis=1), :]       # the centre is added below
            else:
                r = span_arcmin * math.pi / 180 / 60
                F = np.array([[r, 0.0], [-r, 0.0], [0.0, r], [0.0, -r]])
        F = np.vstack([np.zeros((1, 2)), F])                      # field 1 = the centre anchor
        if F.shape[0] < 3:
            raise DesignError("macos:design:Telescope:align_fp:nfields",
                              "need >= 3 field points to identify the FP tilt.")
        Fc = F - np.array([_mean(F[:, 0]), _mean(F[:, 1])]).reshape(1, 2)    # mean(F, 1) removed
        sF = np.linalg.svd(Fc, compute_uv=False)                  # the field set's own rank
        if sF[1] <= 1e-6 * sF[0]:
            raise DesignError("macos:design:Telescope:align_fp:fieldsCollinear",
                              sprintf("the %d field points (with the center anchor) lie on one line, so the "
                                      "detector tilt cannot be identified: give fields that do not all lie on "
                                      "one line.", F.shape[0]))
        nF = F.shape[0]
        foci = np.zeros((3, nF))
        blur = np.zeros(nF)
        dch = np.zeros(3)
        for f in range(nF):
            self.trace_at_field(F[f, :])
            n_rays, _ = self._trace_(fk - 1)
            a_pos, _d, _o, a_ot, a_op = self._ray_info_(n_rays)
            self._trace_(fk)
            b_pos, _d, _o, b_ot, b_op = self._ray_info_(n_rays)
            ok = a_ot & a_op & b_ot & b_op
            nok = int(np.count_nonzero(ok))
            if nok < 10:
                self.trace_at_field([])
                raise DesignError("macos:design:Telescope:align_fp:rays",
                                  sprintf("field [%g %g]: only %d rays reach the FP.", F[f, 0], F[f, 1], nok))
            P = b_pos[:, ok]
            Dv = b_pos[:, ok] - a_pos[:, ok]
            Dv = Dv / np.array([math.hypot(float(Dv[0, j]), float(Dv[1, j]), float(Dv[2, j]))
                                for j in range(nok)])     # D ./ vecnorm(D): the correctly rounded root
            # least-squares closest point to the ray bundle: min_X sum ||(I - d d')(X - p)||^2
            # D*D.': MATLAB adds a product with a transposed operand in an order of its own (not found from 50
            # terms: ref/mlab/README.md), so this matrix is MATLAB's to a few last bits only, and the foci to 1e-13 m
            A = nok * np.eye(3) - mtimes(Dv, Dv.T, transposed=True)
            sP = np.array([rowsum(P[i, :]) for i in range(3)])             # sum(P, 2)
            sDP = (Dv * P)[0, :] + (Dv * P)[1, :] + (Dv * P)[2, :]
            bb = sP - mtimes(Dv, sDP)                                # D*sum(D.*P,1).' (3 x N times a column)
            X = ml_solve(A, bb)                                       # A \ bb (3 x 3)
            foci[:, f] = X
            R = X.reshape(3, 1) - P                               # ray -> focus offsets
            sDR = (Dv * R)[0, :] + (Dv * R)[1, :] + (Dv * R)[2, :]
            R = R - Dv * sDR                                      # the transverse part
            blur[f] = math.sqrt(mmean((R * R)[0, :] + (R * R)[1, :] + (R * R)[2, :]))   # mean(sum(R.^2, 1)): a row
            if f == 0:
                dch = np.array([rowsum(Dv[i, :]) / nok for i in range(3)])        # mean(D, 2)
                dch = dch / norm3(dch)
        self.trace_at_field([])                                   # restore nominal
        C = np.array([rowsum(foci[i, :]) / nF for i in range(3)])           # mean(foci, 2)
        dev = foci - C.reshape(3, 1)
        U, sv, _Vt = np.linalg.svd(dev, full_matrices=False)
        if sv[1] < 1e3 * sv[2] or sv[1] < 1e-12:
            warnings.warn(DesignWarning(
                "macos:design:Telescope:align_fp:collinear",
                sprintf("foci are near-collinear (sv2/sv3 = %.1e); the fitted tilt is poorly determined.",
                        sv[1] / max(sv[2], float(np.finfo(float).eps)))))
        nrmv = U[:, 2].copy()
        nrmv = nrmv * float(np.sign(dot3(nrmv, dch)))             # FP psi convention: along the arriving chief
        sag = rowtimes3(nrmv, dev)                                # nrmv.' * (foci - C): a row times a matrix
        Vnew = foci[:, 0] - nrmv * dot3(nrmv, foci[:, 0] - C)     # the centre focus on the plane
        oldV = np.asarray(e[fk - 1]["Vpt"], dtype=float).reshape(-1)
        res = {"fields": F.copy(), "foci": foci.copy(), "fp_vpt": Vnew.copy(), "psi": nrmv.copy(),
               "tilt_deg": ml_acosd(min(1.0, abs(dot3(nrmv, dch)))),
               "defocus_m": dot3(Vnew - oldV, dch), "sag_m": sag.copy(), "spot_rms_m": blur.copy(),
               "fit_rms_m": math.sqrt(mmean(sag * sag))}
        if grid > 0:
            gm = F[1:, :]
            sv_ = sag[1:]
            if grid % 2 == 1:
                gm = np.vstack([gm, [0.0, 0.0]])
                sv_ = np.append(sv_, sag[0])
            io = np.lexsort((gm[:, 1], gm[:, 0]))                 # sortrows: column 1, then column 2
            gm = gm[io, :]
            sv_ = sv_[io]
            n = grid
            res["map"] = {"thx_arcmin": gm[:, 0].reshape(n, n, order="F") * 180 * 60 / math.pi,
                          "thy_arcmin": gm[:, 1].reshape(n, n, order="F") * 180 * 60 / math.pi,
                          "sag_m": sv_.reshape(n, n, order="F")}
        self._spec["elt"][fk - 1]["Vpt"] = Vnew.copy()
        self._spec["elt"][fk - 1]["psi"] = nrmv.copy()
        self.build("", init=False)                                # re-emit the tilted FP
        return res


def _scalar_arg(x, name):
    """A `(1,1) double` name-value argument."""
    a = np.asarray(x, dtype=float)
    if a.size != 1:
        raise DesignError("MATLAB:validation:IncompatibleSize", "%s must be a scalar (1x1)." % name)
    return float(a.reshape(-1)[0])
