"""Slice S2 of step D5: the N-mirror layout (a port of part of macos.design.Telescope).

TEL below is app/mmacos/src/+macos/+design/Telescope.m of the MATLAB library.  One Python method per MATLAB method,
the same name, the same order of arithmetic.  The spec is read and written through `self._spec` only (`self.spec`
is a deep copy).  No ray is traced and the engine is never started.

Arithmetic: the tilted train and the folds are 3 x 3 matrix products on column vectors.  They and `norm` are
written out in mlinalg.py so that they round as MATLAB's do: numpy's own `@` and `numpy.linalg.norm` gave a
different last bit and a different sign of zero in the tilted layouts.  With them every stored number of the 25
N-mirror layouts the tests build (1857 numbers) is reproduced bit for bit, which the deck writer needs (it prints
17 digits and the sign of a zero).
"""
import copy
import math
import sys

import numpy as np

from ..errors import DesignError
from ..mlmath import cos as ml_cos, sin as ml_sin
from ..mltext import sprintf
from ..seeds import seidel_seed
from .mlinalg import dot3, mtimes3, norm3

_NAN = float("nan")
_REALMIN = sys.float_info.min                                 # MATLAB's realmin


def _norm(v):
    return norm3(v)                                       # MATLAB's norm, to the last bit: see mlinalg.py


class TelescopeLayout:
    """Slice S2.  The N-mirror layout: coaxial, tilted, afocal, flat folds; and the N-mirror `describe`."""

    def paraxial_afocal_(self, R, t, convex):
        """TEL 4183 to 4203: the marginal ray LEAVING the last mirror of an N-mirror train, by the unfolded
        thin-lens model (mirror f = R/2, convex = negative lens), collimated unit-height input.  Returns
        (u_out, y_out, M): the exit angle (the afocal-condition residual), the exit height and the angular
        magnification M = 1/|y_out|.  Units: R and t in one length unit (metres in the design layer); y_out is
        relative to the unit input height, u_out in 1/length unit (as the source does not state: relative)."""
        R = np.asarray(R, dtype=float).reshape(-1)
        t = np.asarray(t, dtype=float).reshape(-1)
        convex = np.asarray(convex, dtype=bool).reshape(-1)
        N = R.size
        f = R / 2
        f[convex] = -f[convex]
        y = 1.0
        u = 0.0
        for k in range(N):
            u = u - y / f[k]
            if k < N - 1:
                y = y + u * t[k]
        ay = abs(y)
        if not (ay > _REALMIN):                               # MATLAB's max ignores a NaN: max(NaN, realmin) = realmin
            ay = _REALMIN
        return float(u), float(y), 1 / ay

    # --------------------------------------------------------------------------------------------------------
    def resolve_nmirror_(self):
        """TEL 4211 to 4382: layout + Seidel-seed conics of an N-mirror coaxial telescope.  Spacings 1..N-1 are
        the user's; the last is the derived paraxial focus (or the afocal interface distance).  Lengths in metres;
        vertices fold along z; KrElt = -|R|, KcElt = K; psi per the parity rule of TEL 4313 to 4336.  A tilted
        train goes to resolve_nmirror_fold_."""
        sp = self._spec
        mir = sp["mirrors"]
        N = len(mir)
        if N > 0 and any(m.get("tilt_deg", 0) != 0 for m in mir):   # isfield(mir,'tilt_deg') && ...
            if self.is_afocal_():
                raise DesignError("macos:design:Telescope:nmirror:afocalTilt",
                                  "tilt_deg on a mirror cannot be combined with add_exit_reference (the tilted "
                                  "layout has no afocal branch and would end on a focal plane): remove "
                                  "tilt_deg, or tilt the mirrors after the build.")
            self.resolve_nmirror_fold_()                      # Bauer tilted-fold unobscuring
            return
        afoc = self.is_afocal_()
        if N < 3 and not afoc:
            raise DesignError("macos:design:Telescope:nmirror:tooFew",
                              "TMA needs >= 3 mirrors via add_mirror (have %d)." % N)
        if N < 2:
            raise DesignError("macos:design:Telescope:nmirror:tooFew",
                              "an afocal train needs >= 2 mirrors (have %d)." % N)
        if not mir[N - 1]["derive"] and not afoc:
            raise DesignError("macos:design:Telescope:nmirror:lastDerive",
                              "the last mirror (%s) spacing must be 'derive' (the focus)." % mir[N - 1]["name"])
        t_last = _NAN
        if afoc:
            t_last = sp["afocal"]["dist"]                     # add_exit_reference wins
            if math.isnan(t_last) and not mir[N - 1]["derive"]:
                t_last = mir[N - 1]["t"]
            if math.isnan(t_last):
                raise DesignError("macos:design:Telescope:nmirror:afocalDist",
                                  "an afocal train has no derived focus: give the interface distance as "
                                  "add_exit_reference(...,'dist_m',D) or spacing_after_m on %s."
                                  % mir[N - 1]["name"])
        D = sp["in"]["D"]
        R = np.array([m["R"] for m in mir], dtype=float)      # 1xN radii (magnitudes)
        t_between = np.zeros(N - 1)
        for k in range(N - 1):
            if mir[k]["derive"]:
                raise DesignError("macos:design:Telescope:nmirror:midDerive",
                                  "only the LAST mirror spacing may be 'derive' (%s is)." % mir[k]["name"])
            t_between[k] = mir[k]["t"]

        cvx = np.array([bool(m.get("convex", False)) for m in mir], dtype=bool)   # false without the field
        Mang = _NAN
        u_out = _NAN
        if afoc:
            # An afocal train has no paraxial focus, so the Seidel seed is not defined: conics come from
            # add_mirror(...,'conic',K) or set_base_sphere; anything unset seeds as a sphere.
            K = np.zeros(N)
            u_out, _, Mang = self.paraxial_afocal_(R, t_between, cvx)
            t_focus = t_last
            EFL = float("inf")
        else:
            K, t_focus, EFL, _ = seidel_seed(R, t_between, D, cvx)
            K = np.array(K, dtype=float).reshape(-1)
            t_focus = float(t_focus)
            EFL = float(EFL)
        if "base_sphere" in sp and sp["base_sphere"]:
            K = np.zeros(N)                                   # sphere+Zernike: hold base spheres
        for k in range(N):                                    # explicit per-mirror Kc seeds win
            if not math.isnan(mir[k].get("conic", _NAN)):               # isfield(mir,'conic')
                K[k] = mir[k]["conic"]
        t = np.concatenate([t_between, [t_focus]])

        # fold vertices: propagation dir after mirror k is (-1)^k (k 1-based)
        z = np.zeros(N + 1)
        for k in range(1, N + 1):
            z[k] = z[k - 1] + ((-1) ** k) * t[k - 1]
        apr = np.full(N, 0.5 * D)
        apr[0] = 0.55 * D                                     # generous defaults

        # psi: -z for mirrors 1 and 2; from the third on psi_z = -dir_in (concave) / +dir_in (convex),
        # dir_in = (-1)^(k-1) the beam direction into mirror k (k 1-based)
        psiz = -np.ones(N)
        for k in range(3, N + 1):
            dir_in = (-1) ** (k - 1)
            if cvx[k - 1]:
                psiz[k - 1] = dir_in
            else:
                psiz[k - 1] = -dir_in
        elts = []
        for k in range(1, N + 1):
            e = self.new_elt_(mir[k - 1]["name"], "Reflector", [0.0, 0.0, z[k - 1]], [0.0, 0.0, psiz[k - 1]],
                              -float(abs(R[k - 1])), float(apr[k - 1]), "derived(tma+seidel)", float(t[k - 1]))
            e["Kc"] = float(K[k - 1])
            elts.append(e)
        if afoc:
            # `Element= Reference`, FLAT, on the folded paraxial axis at the interface distance (a seed whose
            # normal ALIGN_EXIT_REFERENCE puts on the traced exit chief); psi = -dir_out.  Never `Return`.
            apr_x = 0.3 * D
            if not math.isnan(sp["afocal"]["ap_r"]):
                apr_x = sp["afocal"]["ap_r"]
            dir_out = (-1) ** N                               # beam direction after mirror N
            elts.append(self.new_elt_(sp["afocal"]["name"], "Reference", [0.0, 0.0, z[N]],
                                      [0.0, 0.0, -dir_out], -1.0e22, apr_x, "derived(afocal)", 1.0e20))
        else:
            fpr = 0.3 * D
            if "fp_ap_r" in sp and not math.isnan(sp["fp_ap_r"]):
                fpr = sp["fp_ap_r"]
            elts.append(self.new_elt_(sp["fp_name"], "FocalPlane", [0.0, 0.0, z[N]], [0.0, 0.0, -1.0],
                                      -1.0e22, fpr, "derived(tma)", 1.0e20))

        d = {"N": int(N), "R": R, "K": K, "t": t, "z": z, "EFL": EFL, "fnum": float(EFL / D), "t_focus": t_focus}
        if afoc:
            # An afocal train's first-order deliverables: the angular magnification and the residual marginal
            # angle (the afocal condition).  EFL/fnum are Inf and mean nothing here.
            d["mag"] = float(Mang)
            d["u_out"] = float(u_out)
            d["exit_dia"] = float(D / abs(Mang))
            d["iface_dist"] = float(t_last)
        self._spec["derived"] = d
        # stored once, after every queued fold has succeeded
        self._spec["elt"] = self.apply_folds_(elts)           # flat folds (no-op if none)

    # --------------------------------------------------------------------------------------------------------
    def resolve_nmirror_fold_(self):
        """TEL 4384 to 4466: tilted-fold N-mirror layout (Bauer/Schiesser/Rolland 2018 unobscuring).  Each
        mirror's normal = the normal-incidence normal (-d_in) rotated by tilt_deg about x; the chief ray turns by
        twice the tilt.  Radii are the user's values, conics the Seidel seed.  Lengths in metres, tilt in degrees
        (converted with deg2rad); the vertices are in the global frame, beam entering along +z."""
        sp = self._spec
        mir = sp["mirrors"]
        N = len(mir)
        if N < 3:
            raise DesignError("macos:design:Telescope:nmirror:tooFew",
                              "TMA needs >= 3 mirrors via add_mirror (have %d)." % N)
        if not mir[N - 1]["derive"]:
            raise DesignError("macos:design:Telescope:nmirror:lastDerive",
                              "the last mirror (%s) spacing must be 'derive'." % mir[N - 1]["name"])
        D = sp["in"]["D"]
        R = np.array([m["R"] for m in mir], dtype=float)
        tilt = np.array([(math.pi / 180) * m["tilt_deg"] for m in mir], dtype=float)   # deg2rad
        t_between = np.zeros(N - 1)
        for k in range(N - 1):
            if mir[k]["derive"]:
                raise DesignError("macos:design:Telescope:nmirror:midDerive",
                                  "only the LAST mirror spacing may be 'derive' (%s is)." % mir[k]["name"])
            t_between[k] = mir[k]["t"]
        cvx = np.array([bool(m.get("convex", False)) for m in mir], dtype=bool)   # false without the field
        K, t_focus, EFL, _ = seidel_seed(R, t_between, D, cvx)
        K = np.array(K, dtype=float).reshape(-1)
        t_focus = float(t_focus)
        EFL = float(EFL)
        if "base_sphere" in sp and sp["base_sphere"]:
            K = np.zeros(N)                                   # sphere+Zernike: hold base spheres
        for k in range(N):
            if not math.isnan(mir[k].get("conic", _NAN)):               # isfield(mir,'conic')
                K[k] = mir[k]["conic"]
        t = np.concatenate([t_between, [t_focus]])

        def rotx(a):
            return np.array([[1.0, 0.0, 0.0], [0.0, ml_cos(a), -ml_sin(a)], [0.0, ml_sin(a), ml_cos(a)]])

        Vpt = np.zeros((N + 1, 3))
        psi = np.zeros((N, 3))
        din = np.array([0.0, 0.0, 1.0])
        v = np.array([0.0, 0.0, 0.0])
        for k in range(N):
            Vpt[k, :] = v
            nk = mtimes3(rotx(tilt[k]), -din)                      # psiElt = tilted normal
            nk = nk / _norm(nk)
            if mir[k].get("convex", False):
                nk = -nk                                      # convex: psiElt -> downstream CoC
            psi[k, :] = nk
            dout = din - 2 * dot3(din, nk) * nk                 # reflect the chief ray
            dout = dout / _norm(dout)
            v = v + t[k] * dout
            din = dout
        Vpt[N, :] = v

        apr = np.full(N, 0.5 * D)
        apr[0] = 0.55 * D
        elts = []
        for k in range(N):
            e = self.new_elt_(mir[k]["name"], "Reflector", Vpt[k, :], psi[k, :], -float(abs(R[k])), float(apr[k]),
                              "derived(tma+fold)", float(t[k]))
            e["Kc"] = float(K[k])
            elts.append(e)
        fpr = 0.3 * D
        if "fp_ap_r" in sp and not math.isnan(sp["fp_ap_r"]):
            fpr = sp["fp_ap_r"]
        elts.append(self.new_elt_(sp["fp_name"], "FocalPlane", Vpt[N, :], -din, -1.0e22, fpr, "derived(tma)",
                                  1.0e20))                    # FP faces the beam

        self._spec["derived"] = {"N": int(N), "R": R, "K": K, "t": t, "Vpt": Vpt, "psi": psi,
                                 "tilt_deg": np.array([m["tilt_deg"] for m in mir], dtype=float),
                                 "EFL": EFL, "fnum": float(EFL / D), "t_focus": t_focus, "folded": True}
        # stored once, after every queued fold has succeeded
        self._spec["elt"] = self.apply_folds_(elts)           # flat folds (no-op if none)

    # --------------------------------------------------------------------------------------------------------
    def apply_folds_(self, elts):
        """TEL 4468 to 4533: insert the queued flat folds (add_fold) into the resolved element chain.  Fold
        station P sits `dist` (m) along the beam after the named element; the outgoing direction is `to`.
        Everything downstream is mapped by the reflection isometry M = I - 2 n n' (n = unit(d_in - d_out)), an
        exact unfold; psi of the flat = -n.  Folds are applied in add_fold order.  Takes the resolved chain and
        returns it with the folds in; the caller stores it."""
        sp = self._spec
        if "folds" not in sp or len(sp["folds"]) == 0:
            return elts
        if "offaxis_section" in sp and sp["offaxis_section"]:
            raise DesignError("macos:design:Telescope:fold:section",
                              "add_fold + set_offaxis sections do not compose yet -- apply folds to the "
                              "centered design.")
        D = sp["in"]["D"]
        for f in copy.deepcopy(sp["folds"]):
            e = copy.deepcopy(elts)
            k = None
            for i, x in enumerate(e):
                if x["name"] == f["after"]:
                    k = i
                    break
            if k is None:
                raise DesignError("macos:design:Telescope:fold:after",
                                  "add_fold 'after' element '%s' not found." % f["after"])
            if k == len(e) - 1:
                raise DesignError("macos:design:Telescope:fold:last",
                                  "cannot fold after the last element (%s)." % f["after"])
            seg = e[k + 1]["Vpt"] - e[k]["Vpt"]
            slen = _norm(seg)
            if not (f["dist"] < slen):
                raise DesignError("macos:design:Telescope:fold:dist",
                                  sprintf("fold '%s': dist %.4g m >= the %s->%s spacing %.4g m -- move the next "
                                          "element back or shorten dist.", f["name"], f["dist"], f["after"],
                                          e[k + 1]["name"], slen))
            din = seg / slen
            dout = np.asarray(f["to"], dtype=float).reshape(-1) / _norm(f["to"])
            if _norm(dout - din) < 1e-9:
                raise DesignError("macos:design:Telescope:fold:straight",
                                  "fold '%s': 'to' equals the incoming direction." % f["name"])
            P = e[k]["Vpt"] + f["dist"] * din
            n = din - dout
            n = n / _norm(n)                                  # reflection normal
            M = np.eye(3) - 2 * np.outer(n, n)                # fold-plane isometry
            for j in range(k + 1, len(e)):
                e[j]["Vpt"] = P + mtimes3(M, e[j]["Vpt"] - P)
                e[j]["psi"] = mtimes3(M, e[j]["psi"])
                if e[j].get("pole") is not None:
                    e[j]["pole"] = P + mtimes3(M, e[j]["pole"] - P)
                if e[j].get("nrm") is not None:
                    e[j]["nrm"] = mtimes3(M, e[j]["nrm"])
            apr = f["ap_r"]
            if math.isnan(apr):
                apr = 0.1 * D
            fe = self.new_elt_(f["name"], "Reflector", P, -n, -1.0e22, apr, "derived(fold)", slen - f["dist"])
            e[k]["zElt"] = f["dist"]
            elts = e[:k + 1] + [fe] + e[k + 1:]
        return elts

    # --------------------------------------------------------------------------------------------------------
    def describe_nmirror_(self):
        """TEL 4555 to 4586: print the resolved N-mirror design table with provenance (resolves first when the
        layout is empty).  Lengths in metres."""
        if "derived" not in self._spec or "elt" not in self._spec or len(self._spec["elt"]) == 0:
            self.resolve_nmirror_()
        sp = self._spec
        d = sp["derived"]
        print(sprintf("macos.design.Telescope  (family=%s, %d mirrors)", sp["family"], d["N"]))
        print(sprintf("  inputs [user]:  D=%.6g m", sp["in"]["D"]))
        if self.is_afocal_():
            print(sprintf("  derived(layout): AFOCAL  M=%.6g x  exit beam %.6g m  interface %.6g m  "
                          "(marginal u_out=%.3g)", d["mag"], d["exit_dia"], d["iface_dist"], d["u_out"]))
        else:
            print(sprintf("  derived(layout): EFL=%.6g m  (f/%.4g)  focus=%.6g m", d["EFL"], d["fnum"], d["t_focus"]))
        print(sprintf("  %-6s %13s %13s %13s", "mirror", "R (m)", "conic K", "spacing (m)"))
        for k in range(d["N"]):
            print(sprintf("  %-6s %13.6g %13.6g %13.6g   [seidel]", sp["mirrors"][k]["name"], d["R"][k], d["K"][k],
                          d["t"][k]))
        print(sprintf("  %d elements:", len(sp["elt"])))
        for k, e in enumerate(sp["elt"], start=1):
            print(sprintf("   %2d  %-10s %-10s Vpt=[% .4g % .4g % .4g]  [%s]",
                          k, e["name"], e["kind"], e["Vpt"][0], e["Vpt"][1], e["Vpt"][2], e["provenance"]))
