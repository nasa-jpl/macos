"""Slice S5 of step D5: the exit pupil of a telescope and the wavefront read there.  TEL is
app/mmacos/src/+macos/+design/Telescope.m of the MATLAB library.

`add_pupil`, `align_exit_reference`, `exit_pupil`, `wavefront`, `wavefront_rms`, `wavefront_open`,
`wavefront_loaded`, `wavefront_close` and the private helpers `pupil_on_`, `pupil_off_`, `pupil_opd_`, `fit_rms_`,
`refsphere_rms_`, `stop_at_apstop_`.  The engine wrappers MATLAB calls (`get_src_fov`, `set_src_fov`, `stop`,
`stop_obj`, `fex`, `opd`, `opd_mask`) are the functions of the binding `pymacos.macos`, reached through
`pymacos.design.session`; every engine call is inside `session.quiet()`.  Engine element numbers are MATLAB's (1-based);
lists are 0-based.  `spec['pupil']` holds MATLAB's 1-based numbers."""
import copy
import math

import numpy as np

from .. import session
from ..errors import DesignError
from ..mlab import linspace, lsq, mmean, mstd, mtimes
from ..mlmath import atan2 as ml_atan2, cos as ml_cos, hypot as ml_hypot, sin as ml_sin
from ..mltext import sprintf
from .core import _scalar
from .mlinalg import cross3, dot3, mtimes3, norm3


def _pinv(A):
    """MATLAB `pinv(A)`: the singular value decomposition with the singular values below
    `max(size(A)) * eps(largest)` dropped (`eps(x)` is the spacing of the doubles at x)."""
    U, s, Vt = np.linalg.svd(A)
    tol = max(A.shape) * float(np.spacing(s[0]))
    r = int(np.count_nonzero(s > tol))
    if r == 0:
        return np.zeros((A.shape[1], A.shape[0]))
    Vs = Vt[:r].T * (1.0 / s[:r])                        # MATLAB: s = 1./s; (V.*s.')*U'
    Ur = U[:, :r]
    X = np.zeros((A.shape[1], A.shape[0]))
    for i in range(X.shape[0]):                          # a matrix product: each element summed left to right
        for j in range(X.shape[1]):
            t = Vs[i, 0] * Ur[j, 0]
            for q in range(1, r):
                t = t + Vs[i, q] * Ur[j, q]
            X[i, j] = t
    return X


def _logical_scalar(x, name):
    """A `(1,1) logical` of an `arguments` block (a bool, or a number MATLAB converts)."""
    a = np.asarray(x)
    if a.size != 1:
        raise DesignError("MATLAB:validation:IncompatibleSize", "%s must be a scalar (1x1)." % name)
    return bool(a.reshape(-1)[0])


def _positive_scalar(x, name):
    v = _scalar(x, name)
    if not (v > 0):
        raise DesignError("MATLAB:validators:mustBePositive", "%s must be positive." % name)
    return v


def _mode_arg(mode):
    """`mode double {mustBeScalarOrEmpty, mustBeMember(mode, [0 1])}`: None for MATLAB's `[]`, else 0 or 1."""
    if mode is None:
        return None
    a = np.asarray(mode, dtype=float).reshape(-1)
    if a.size == 0:
        return None
    if a.size > 1:
        raise DesignError("MATLAB:validators:mustBeScalarOrEmpty", "mode must be a scalar or empty.")
    if a[0] not in (0.0, 1.0):
        raise DesignError("MATLAB:validators:mustBeMember", "mode must be 0 or 1.")
    return int(a[0])


def _remove_arg(remove):
    """`remove (1,:) char {mustBeMember(remove, {'piston','tilt','focus'})}`."""
    if not isinstance(remove, str) or remove not in ("piston", "tilt", "focus"):
        raise DesignError("MATLAB:validators:mustBeMember", "remove must be one of piston, tilt, focus.")
    return remove


class TelescopePupil:
    """Slice S5.  The exit pupil (`add_pupil`) and the wavefront read on it (`wavefront` and its session forms),
    the afocal terminal's placement (`align_exit_reference`, `exit_pupil`)."""

    # --------------------------------------------------------------------------------------------------------
    def stop_at_apstop_(self):
        """TEL 3535 to 3544: set the system stop at the deck's own ApStop point, `(0, aperture_decenter, 0)`."""
        apdy = 0.0
        if "aperture_decenter" in self._spec:
            apdy = self._spec["aperture_decenter"]
        m = session.engine()
        with session.quiet():
            m.stop_obj(0.0, float(apdy), 0.0)

    def add_pupil(self, ielt=-1, *, stop_elt=1, field_rad=2.908882e-4, mode=None):
        """TEL 769 to 884: insert the exit-pupil pair BEFORE the FocalPlane at element `ielt` (MATLAB's 1-based
        number; default the terminal one): a flat `Return` at the focal plane's place and a spherical `Return` at
        the exit pupil the engine's FEX finds from an off-axis chief ray; the FocalPlane is kept and moves to
        `ielt + 2`.  `stop_elt` (default 1: the deck's own stop), `field_rad` (the probe field) and `mode` (FEX's:
        1 chief ray, 0 centroid, None the session's) as in MATLAB."""
        ielt = _scalar(ielt, "ielt")
        stop_elt = _scalar(stop_elt, "stop_elt")
        if not (math.isfinite(stop_elt) and stop_elt == math.floor(stop_elt)):
            raise DesignError("MATLAB:validators:mustBeInteger", "stop_elt must be integer-valued.")
        if not (stop_elt > 0):
            raise DesignError("MATLAB:validators:mustBePositive", "stop_elt must be positive.")
        field_rad = _positive_scalar(field_rad, "field_rad")
        mode = _mode_arg(mode)
        if self.is_nmirror_() and ("elt" not in self._spec or len(self._spec["elt"]) == 0):
            self.resolve_nmirror_()                                # layout not resolved yet
        # refuse only when the pair add_pupil makes is really in the layout (a setter that re-resolves the layout
        # leaves spec.pupil behind)
        if "pupil" in self._spec and self._spec["pupil"] is not None and len(self._spec["pupil"]) > 0:
            pp = self._spec["pupil"]
            ne = len(self._spec["elt"])
            if max(pp["img_elt"], pp["ep_elt"]) <= ne \
                    and self._spec["elt"][int(pp["img_elt"]) - 1]["name"] == "FP_return" \
                    and self._spec["elt"][int(pp["ep_elt"]) - 1]["name"] == "ExitPupil" \
                    and self._spec["elt"][int(pp["img_elt"]) - 1]["kind"] == "Return" \
                    and self._spec["elt"][int(pp["ep_elt"]) - 1]["kind"] == "Return":
                raise DesignError("macos:design:Telescope:add_pupil:exists",
                                  sprintf("this design already carries an exit pupil (elements %d and %d); "
                                          "add_pupil inserts a second pair only by mistake: build a new "
                                          "Telescope to start again.", int(pp["img_elt"]), int(pp["ep_elt"])))
        n0 = len(self._spec["elt"]) if "elt" in self._spec else 0
        if ielt < 0:
            ielt = float(n0)                                       # default: terminal FocalPlane
        # validateattributes(ielt, {'double'}, {'integer','positive','<=',n0}, 'add_pupil', 'ielt')
        if not (math.isfinite(ielt) and ielt == math.floor(ielt)):
            raise DesignError("MATLAB:add_pupil:expectedInteger", "Expected ielt to be integer-valued.")
        if not (ielt > 0):
            raise DesignError("MATLAB:add_pupil:expectedPositive", "Expected ielt to be positive.")
        if not (ielt <= n0):
            raise DesignError("MATLAB:add_pupil:notLessEqual", "Expected ielt to be less than or equal to %d." % n0)
        ielt = int(ielt)
        elt = self._spec["elt"]
        fp = elt[ielt - 1]
        if fp["kind"] != "FocalPlane":
            raise DesignError("macos:design:Telescope:add_pupil:notFP",
                              "element %d is %s, not a FocalPlane." % (ielt, fp["kind"]))
        if ielt < 2:
            raise DesignError("macos:design:Telescope:add_pupil:noOptic",
                              "need at least one optic before the focal plane.")
        FP_Vpt = np.asarray(fp["Vpt"], dtype=float).reshape(-1).copy()
        aps = [float(e["ap_r"]) for e in elt if not math.isnan(float(e["ap_r"]))]   # MATLAB's max skips NaN
        apR = max(aps) if aps else float("nan")
        prev = elt[ielt - 2]                                       # last optic before the FP

        seed = np.asarray(prev["Vpt"], dtype=float).reshape(-1).copy()
        rSeed = norm3(seed - FP_Vpt)
        uIn = (FP_Vpt - seed) / rSeed                              # chief prev -> FP
        flatRet = self.new_elt_("FP_return", "Return", FP_Vpt, -uIn, -1.0e22, apR, "derived(add_pupil)", rSeed)
        sphRet = self.new_elt_("ExitPupil", "Return", seed, uIn, -abs(rSeed), apR, "derived(fex)", rSeed)
        self._spec["elt"] = elt[:ielt - 1] + [flatRet, sphRet] + elt[ielt - 1:]
        self.build()                                               # emit + load the augmented Rx

        iEP = ielt + 1
        iFPnew = ielt + 2
        nE = len(self._spec["elt"])
        m = session.engine()
        with session.quiet():
            src_dist, src_pos, src_dir, _finite = m.src_fov()
        src_pos = np.array(src_pos, dtype=float).reshape(-1)
        cur_dir = np.array(src_dir, dtype=float).reshape(-1)
        d0 = cur_dir / norm3(cur_dir)
        px = np.array([1.0, 0.0, 0.0])
        if abs(dot3(px, d0)) > 0.9:
            px = np.array([0.0, 1.0, 0.0])
        px = px - dot3(px, d0) * d0
        px = px / norm3(px)
        v = d0 * ml_cos(field_rad) + px * ml_sin(field_rad)
        with session.quiet():
            m.src_fov(src_pos.copy(), v.copy(), float(src_dist))   # off-axis field first ...
        if int(stop_elt) == 1:
            self.stop_at_apstop_()                                 # ... then aim the chief through the DECK's stop
        else:
            with session.quiet():
                m.stop(int(stop_elt))
        self._trace_(nE)
        with session.quiet():
            m.fex(mode)
            ep_vpt, _psi, _rad = m.xp()
            # restore on-axis.  MATLAB's set_src_fov('src_dir', ...) reads the source's position and distance
            # AGAIN before it sets the direction (the stop moved the chief ray's start), so the same is done here
            now_dist, now_pos, _now_dir, _f = m.src_fov()
            m.src_fov(np.array(now_pos, dtype=float).reshape(-1), cur_dir.copy(), float(now_dist))
        EP_Vpt = np.array(ep_vpt, dtype=float).reshape(-1)

        d = EP_Vpt - FP_Vpt                                        # FP -> EP
        radius = norm3(d)
        psi = -d / radius                                          # -unit(FP->EP), toward CoC@FP
        e = self._spec["elt"]
        e[iEP - 1]["Vpt"] = EP_Vpt.copy()
        e[iEP - 1]["psi"] = psi.copy()
        e[iEP - 1]["Kr"] = -radius                                 # sphere, CoC at the image
        e[iEP - 1]["zElt"] = radius                                # EP -> detector
        e[ielt - 1]["zElt"] = radius                               # flat image -> EP
        e[iFPnew - 1]["zElt"] = 1.0e20                             # detector terminal
        self._spec["pupil"] = {"img_elt": float(ielt), "ep_elt": float(iEP), "fp_elt": float(iFPnew),
                               "ep_vpt": EP_Vpt.copy(), "ep_radius": radius}
        self.build("", init=False)                                 # re-emit + reload (validate)

    # --------------------------------------------------------------------------------------------------------
    def align_exit_reference(self, *, quiet=True):
        """TEL 886 to 932: put the afocal terminal on the TRACED exit chief (pass 2 of the 2-pass pattern):
        trace the box-centre field, take the chief ray leaving the last mirror and re-place the terminal at the
        declared interface distance along it, normal to it.  Idempotent.  Returns a dict: `vpt`, `psi`,
        `chief_dir` ((3,) float), `dist_m`, `moved_m` (float)."""
        quiet = _logical_scalar(quiet, "quiet")
        if not self.is_afocal_():
            raise DesignError("macos:design:Telescope:align_exit_reference:notAfocal",
                              "no afocal terminal -- call add_exit_reference first.")
        self.build()                                               # emit + load
        nE = len(self._spec["elt"])
        p0, d0 = self.exit_chief_(nE, [0.0, 0.0])
        e = self._spec["elt"]
        Vm = np.asarray(e[nE - 2]["Vpt"], dtype=float).reshape(-1)
        dist = self._spec["derived"]["iface_dist"]
        V = p0 + d0 * (dot3(Vm - p0, d0) + dist)
        old = np.asarray(e[nE - 1]["Vpt"], dtype=float).reshape(-1).copy()
        e[nE - 1]["Vpt"] = V.copy()
        e[nE - 1]["psi"] = -d0
        e[nE - 1]["provenance"] = "derived(afocal,chief-aligned)"
        self._spec["afocal"]["aligned"] = True
        self.build("", init=False)
        res = {"vpt": V.copy(), "psi": -d0, "chief_dir": d0.copy(), "dist_m": float(dist),
               "moved_m": norm3(V - old)}
        if not quiet:
            print(sprintf("align_exit_reference: chief [% .6f % .6f % .6f], plane moved %.4g m",
                          d0[0], d0[1], d0[2], res["moved_m"]))
        return res

    def exit_pupil(self, *, field_rad=2.908882e-4, place=False, quiet=True):
        """TEL 934 to 1014: locate the afocal exit pupil by chief-ray crossing: two probe fields at +-`field_rad`
        about the box centre, the chief ray leaving the last mirror read at each, the closest point of the two
        lines (`pinv`).  With `place` the terminal moves onto the pupil.  Returns a dict (`vpt`, `miss_m`, `mag`,
        `offset_m`, `chief_dir`, `dist_m`, `iface_vpt`, `iface_psi`, `placed`) and stores it in
        `spec['afocal']['pupil']`."""
        field_rad = _positive_scalar(field_rad, "field_rad")
        place = _logical_scalar(place, "place")
        quiet = _logical_scalar(quiet, "quiet")
        if not self.is_afocal_():
            raise DesignError("macos:design:Telescope:exit_pupil:notAfocal",
                              "no afocal terminal -- call add_exit_reference first.")
        self.align_exit_reference()                                # pass 2 first
        nE = len(self._spec["elt"])
        fr = field_rad
        p0, d0 = self.exit_chief_(nE, [0.0, 0.0])
        p1, d1 = self.exit_chief_(nE, [0.0, +fr])
        p2, d2 = self.exit_chief_(nE, [0.0, -fr])
        self.trace_at_field([])                                    # restore the nominal field

        A = np.zeros((3, 3))
        b = np.zeros(3)
        for p, d in ((p1, d1), (p2, d2)):
            Mq = np.eye(3) - np.outer(d, d)
            A = A + Mq
            b = b + mtimes3(Mq, p)
        X = mtimes3(_pinv(A), b)
        miss = 0.5 * (norm3(cross3(d1, X - p1)) + norm3(cross3(d2, X - p2)))

        cosang = max(-1.0, min(1.0, dot3(d1, d2)))
        Mtr = ml_atan2(norm3(cross3(d1, d2)), cosang) / (2 * fr)

        e = self._spec["elt"]
        V = np.asarray(e[nE - 1]["Vpt"], dtype=float).reshape(-1).copy()
        n = np.asarray(e[nE - 1]["psi"], dtype=float).reshape(-1)
        n = n / norm3(n)
        off = dot3(X - V, d0)                                      # signed, along the chief
        res = {"vpt": X.copy(), "miss_m": miss, "mag": Mtr, "offset_m": off, "chief_dir": d0.copy(),
               "dist_m": dot3(X - np.asarray(e[nE - 2]["Vpt"], dtype=float).reshape(-1), d0),
               "iface_vpt": V, "iface_psi": n, "placed": bool(place)}
        if place:
            e[nE - 1]["Vpt"] = X.copy()
            e[nE - 1]["psi"] = -d0
            e[nE - 1]["provenance"] = "derived(afocal,at exit pupil)"
            self.build("", init=False)
        self._spec["afocal"]["pupil"] = copy.deepcopy(res)
        if not quiet:
            print(sprintf("exit_pupil: M = %.6f traced, pupil %.6g m past the last mirror (%+.4g m from the "
                          "interface plane), chief-line miss %.3g m", Mtr, res["dist_m"], off, miss))
        return res

    # --------------------------------------------------------------------------------------------------------
    def wavefront(self, *, field=None, remove="tilt"):
        """TEL 2092 to 2165: the design's wavefront at one field, on the exit pupil's reference sphere.
        `(W, M, rms)`: `W` (metres) the engine's OPD at the ExitPupil after FEX centred the sphere on this
        field's chief ray (the raw layout), `M` the valid-ray mask (bool), `rms` (metres) the rms of `W` over
        `M` after `remove` (`'tilt'` default: piston + tilt; `'piston'`; `'focus'`: piston + tilt + focus).
        `field=[thx, thy]` (rad, about any field bias) reads at that field offset and leaves the design's field
        as it was.  A design with no exit pupil gets one for the read and is left as it came; an afocal one is
        read at its terminal Reference.  A failed read hands the design back as it came and raises again."""
        remove = _remove_arg(remove)
        f = np.zeros(0) if field is None else np.asarray(field, dtype=float)
        given = f.size > 0
        saved = None
        if given:
            if f.size != 2:
                raise DesignError("macos:design:Telescope:wavefront:field", "field must be [thx thy] (rad).")
            f = f.reshape(-1)
            if "trace_field" in self._spec:
                saved = np.array(self._spec["trace_field"], dtype=float)
            by = 0.0
            if "field_bias" in self._spec:
                by = self._spec["field_bias"]
            self._spec["trace_field"] = np.array([f[0], by + f[1]], dtype=float)
        tok = self.pupil_on_()                                     # builds when it adds one
        try:
            if not tok["added"]:
                self.ensure_loaded_()
            W, M = self.pupil_opd_()
        except Exception:
            # a failed read hands the design back as it came (the transient pupil and the field), not rebuilt
            self.pupil_off_(tok, False)
            if given:
                if saved is None:
                    del self._spec["trace_field"]
                else:
                    self._spec["trace_field"] = saved
            raise
        rms = self.fit_rms_(W, M, remove)
        self.pupil_off_(tok, not given)
        if given:
            self.restore_trace_field_(saved)
        return W, M, rms

    def wavefront_rms(self, W, M, what="tilt"):
        """TEL 2167 to 2180: the rms `wavefront` reports, for a map in hand: `W` (metres) over its valid rays `M`
        after `'piston'`, `'tilt'` (piston + tilt) or `'focus'` (piston + tilt + focus) is fitted out."""
        W = np.asarray(W, dtype=float)
        what = _remove_arg(what)
        return self.fit_rms_(W, M, what)

    def wavefront_open(self):
        """TEL 2182 to 2196: ready the design for `wavefront_loaded`: a design with no exit-pupil pair (and not
        afocal) gets one and keeps it until `wavefront_close(tok)`.  Returns the token, a dict
        `{'added': bool, 'at': int or None, 'zElt': float or None}`."""
        return self.pupil_on_()

    def wavefront_loaded(self):
        """TEL 2198 to 2207: `(W, M)` of the deck AS IT STANDS IN THE ENGINE, with no re-emit.  Needs the pair
        (`wavefront_open` first)."""
        return self.pupil_opd_()

    def wavefront_close(self, tok):
        """TEL 2209 to 2213: take off the pair `wavefront_open` added (nothing when the design had its own) and
        re-emit the design."""
        self.pupil_off_(tok, True)

    # --------------------------------------------------------------------------------------------------------
    def pupil_on_(self):
        """TEL 3417 to 3442: make sure the design carries the exit-pupil pair a read needs.  A design that has
        one, and an afocal design, are left alone.  Returns the token for `pupil_off_`."""
        tok = {"added": False, "at": None, "zElt": None}
        if self.is_afocal_():
            return tok
        if "pupil" in self._spec and self._spec["pupil"] is not None and len(self._spec["pupil"]) > 0:
            return tok
        if self.is_nmirror_() and ("elt" not in self._spec or len(self._spec["elt"]) == 0):
            self.resolve_nmirror_()
        e = self._spec["elt"]
        k = len(e)
        if k < 2 or e[k - 1]["kind"] != "FocalPlane":
            raise DesignError("macos:design:Telescope:noPupil",
                              "the wavefront is read at the exit pupil, and this design has neither a pupil nor "
                              "a terminal FocalPlane to place one before (last element: %s)." % e[k - 1]["kind"])
        tok["at"] = k                                              # where the pair goes; the FocalPlane moves to k+2
        tok["zElt"] = e[k - 1]["zElt"]
        self.add_pupil(k)
        tok["added"] = True
        return tok

    def pupil_off_(self, tok, rebuild):
        """TEL 3444 to 3454: remove the pair `pupil_on_` added, keeping the FocalPlane as it now is."""
        if not tok["added"]:
            return
        at = tok["at"]
        fp = self._spec["elt"][at + 1]                             # MATLAB elt(tok.at + 2)
        fp["zElt"] = tok["zElt"]
        self._spec["elt"] = self._spec["elt"][:at - 1] + [fp]
        del self._spec["pupil"]
        if rebuild:
            self.build("", init=False)

    def pupil_opd_(self):
        """TEL 3456 to 3483: the wavefront of the LOADED deck at its field: the engine's OPD at the ExitPupil
        (nElt-1) after FEX centred the sphere on this field's chief ray at the focal plane; an afocal design is
        read at its terminal Reference.  `(W, M)`: metres, bool.  The trace is left at the read element."""
        nE = len(self._spec["elt"])
        if self.is_afocal_():
            self._trace_(nE)
        else:
            if "pupil" not in self._spec or self._spec["pupil"] is None or len(self._spec["pupil"]) == 0:
                raise DesignError("macos:design:Telescope:noPupil",
                                  "pupil_opd_ needs the exit-pupil pair (pupil_on_).")
            if self._spec["pupil"]["ep_elt"] != nE - 1:
                raise DesignError("macos:design:Telescope:epNotPenultimate",
                                  "the wavefront read needs the ExitPupil at nElt-1 (FEX writes there) -- it is "
                                  "at %d of %d." % (self._spec["pupil"]["ep_elt"], nE))
            self.stop_at_apstop_()                                 # FEX needs the stop set
            self._trace_(nE)
            with session.quiet():
                session.engine().fex(1)                            # chief-ray axis
            self._trace_(nE - 1)
        m = session.engine()
        with session.quiet():
            W = np.array(m.opd(), dtype=float)
            Mk = np.array(m.opd_mask(), dtype=bool)
        M = Mk & np.isfinite(W) & (np.abs(W) < 1e30)
        return W, M

    # --------------------------------------------------------------------------------------------------------
    @staticmethod
    def _fit_basis_(W, m):
        """The samples of `m` (column-major, as MATLAB's `X(m)`) of the grid `meshgrid(linspace(-1,1,nx),
        linspace(-1,1,ny))`, centred on their mean and scaled to the largest radius: `(x, y, w)`."""
        ny, nx = W.shape
        X, Y = np.meshgrid(linspace(-1.0, 1.0, nx), linspace(-1.0, 1.0, ny))
        mf = m.ravel(order="F")
        x = X.ravel(order="F")[mf]
        y = Y.ravel(order="F")[mf]
        w = W.ravel(order="F")[mf]
        n = x.size
        x = x - mmean(x)                                           # x - mean(x)
        y = y - mmean(y)
        s = float(np.max(ml_hypot(x, y)))                          # max(hypot(x, y))
        if s > 0:
            x = x / s
            y = y / s
        return x, y, w

    def fit_rms_(self, W, M, what):
        """TEL 3485 to 3505: the rms of a wavefront map over its valid rays after a least-squares fit is removed:
        `'piston'`, `'tilt'` (piston + tilt) or `'focus'` (piston + tilt + focus).  Metres.  NaN with fewer than
        6 valid rays.  `std` is normalized by N-1."""
        W = np.asarray(W, dtype=float)
        m = np.asarray(M).astype(bool) & np.isfinite(W) & (np.abs(W) < 1e30)
        if int(np.count_nonzero(m)) < 6:
            return float("nan")
        x, y, w = self._fit_basis_(W, m)
        if what == "piston":
            B = np.ones((x.size, 1))
        elif what == "tilt":
            B = np.column_stack([np.ones(x.size), x, y])
        elif what == "focus":
            B = np.column_stack([np.ones(x.size), x, y, 2 * ((x * x) + (y * y)) - 1])
        else:
            raise DesignError("macos:design:Telescope:fit_rms", "unknown fit '%s'." % what)
        c = lsq(B, w)
        return mstd(w - mtimes(B, c))                  # std(w - B*c): N x k times a column

    def refsphere_rms_(self, W, M=None):
        """TEL 3507 to 3533: per-field best-focus reference-sphere rms of an OPD map: piston, tilt and defocus
        removed over the lit pupil.  `M` the engine's valid-ray mask (`None` or empty: `W != 0`).  NaN with fewer
        than 6 lit samples.  Metres."""
        W = np.asarray(W, dtype=float)
        if M is None or np.size(M) == 0:
            Mk = W != 0
        else:
            Mk = np.asarray(M).astype(bool)
        m = np.isfinite(W) & Mk & (np.abs(W) < 1e30)
        if int(np.count_nonzero(m)) < 6:
            return float("nan")
        x, y, w = self._fit_basis_(W, m)
        B = np.column_stack([np.ones(x.size), x, y, 2 * ((x * x) + (y * y)) - 1])
        c = lsq(B, w)
        return mstd(w - mtimes(B, c))                  # std(w - B*c): N x k times a column
