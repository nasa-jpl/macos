"""Slice S7 of step D5: freeform (Zernike) and asphere figures of a telescope's mirrors.  TEL is
app/mmacos/src/+macos/+design/Telescope.m of the MATLAB library.

`set_freeform` (a Zernike departure on a mirror), `optimize_freeform` (the engine's own optimizer, CALIB, on the
Zernike coefficients of the given mirrors: the twin of `optimize`, slice S6, whose helpers it reuses) and
`optimize_aspheres` (a simplex search on even asphere terms, by `pymacos.design.neldermead.fminsearch`, which follows
MATLAB's `fminsearch`).  `asph_to_zern_` (TEL 1461 to 1510) is not ported: nothing calls it.

Element numbers (`elt`, `elts`, `zern_elts`) are MATLAB's 1-based ones, in the arguments, the spec, the result and
the deck.  Every engine call is inside `session.quiet()`."""
import math

import numpy as np

from .. import session
from ..errors import DesignError
from ..mlmath import power as _pw, sin as ml_sin
from ..neldermead import fminsearch
from .core import _must_be_integer, _must_be_positive, _scalar
from .mlinalg import norm3
from .optimize import (_cols3, _deg2rad, _hold_arg, _row, _rows_of, _scalar_of, _set_beam_pos_fov, _text)

_NAN = float("nan")


def _int_positive_row(x, name):
    """`(1,:) double {mustBeInteger, mustBePositive}`: a (n,) float array.  The validators run in MATLAB's order,
    each over the whole array."""
    a = _row(x, name)
    for v in a:
        _must_be_integer(v, name)
    for v in a:
        _must_be_positive(v, name)
    return a


def _int_positive_scalar(x, name):
    """`(1,1) double {mustBeInteger, mustBePositive}`."""
    v = _scalar(x, name)
    _must_be_integer(v, name)
    _must_be_positive(v, name)
    return v


class TelescopeFreeform:
    """Slice S7.  `set_freeform`, `optimize_freeform`, `optimize_aspheres`."""

    # --------------------------------------------------------------------------------------------------------
    def set_freeform(self, elt, modes, coef=None, *, type="ANSI", lmon=_NAN):
        """TEL 1512 to 1564: layer a Zernike-departure figure onto the Reflector `elt` (MATLAB's number).  The conic
        base is held; the element then emits `Surface=Zernike`.  `modes` (n,) Zernike mode numbers, `coef` (n,) the
        coefficients in metres (None: zeros), `type` the Zernike convention ('ANSI', 'Fringe', 'BornWolf'), `lmon`
        the normalization radius in metres (NaN: the element's body radius).  Writes
        `spec['elt'][elt-1]['freeform'] = {'modes', 'coef', 'type', 'lmon'}`."""
        elt = _int_positive_scalar(elt, "elt")
        modes = _int_positive_row(modes, "modes")
        coef = _row(coef, "coef")
        type = _text(type, "type")
        lmon = _scalar(lmon, "lmon")
        if coef.size == 0:
            coef = np.zeros(modes.size)
        if coef.size != modes.size:
            raise DesignError("macos:design:Telescope:freeform:len",
                              "modes (%d) and coef (%d) must match in length." % (modes.size, coef.size))
        if self.is_nmirror_() and ("elt" not in self._spec or len(self._spec["elt"]) == 0):
            self.resolve_nmirror_()
        if "elt" not in self._spec or len(self._spec["elt"]) == 0:
            raise DesignError("macos:design:Telescope:freeform:noElts",
                              "no elements yet -- build the telescope before set_freeform.")
        n = len(self._spec["elt"])
        if elt > n:
            raise DesignError("macos:design:Telescope:freeform:range", "elt %d > nElt %d." % (elt, n))
        e = self._spec["elt"][int(elt) - 1]
        if e["kind"] != "Reflector":
            raise DesignError("macos:design:Telescope:freeform:kind",
                              "freeform applies to a Reflector; elt %d is %s." % (elt, e["kind"]))
        if abs(e["Kr"]) >= 1e21:
            raise DesignError("macos:design:Telescope:freeform:flat",
                              "elt %d (%s) is a flat surface, which the deck writer emits as Surface= Flat and "
                              "cannot carry a Zernike figure: give the freeform to a powered mirror."
                              % (elt, e["name"]))
        e["freeform"] = {"modes": modes.copy(), "coef": coef.copy(), "type": type, "lmon": float(lmon)}

    # --------------------------------------------------------------------------------------------------------
    def optimize_freeform(self, elts, *, modes=(5, 6, 7, 8), fields_arcmin=(2, 4), fields=None, max_iters=80,
                          target="WFE", type="ANSI", weights=None, lmon=_NAN, beam_pos_fov=None, beam_dir=None,
                          beam_wt=_NAN, hold_image=None):
        """TEL 1566 to 1749: optimize the Zernike coefficients `modes` of the mirrors `elts` (MATLAB's numbers) over
        the on-axis field and the off-axis ones (`fields_arcmin`: +y half-angles; `fields`: (N, 2) [thx thy] offsets
        in rad, which supersede them), by the engine's CALIB with the radii and conics held (OptZern with an
        all-zero VarElt mask).  `lmon` is the Zernike normalization radius: a scalar for all of `elts` or one per
        entry; NaN (not said) INHERITS the one stored on the element's earlier freeform, else the body radius.  The
        coefficients already on those modes seed the solve.  `weights`, `beam_pos_fov`, `beam_dir`, `beam_wt`,
        `hold_image`: as in `optimize` (slice S6).  `None` is MATLAB's `[]`.

        Returns a dict: `converged`, `stop`, `n_iter`, `n_fov`, `wfe_before`, `wfe_after` (per field, metres),
        `fields_arcmin`, `modes`, `elts`, `wavelength`, then the entries of `image_moved_` and `image_held`,
        `beam_wt`.  The solved coefficients are written to the elements' `freeform`; the path of the deck written
        for the solve is kept in `self._last_opt_rx`."""
        # ---- the arguments block (TEL 1587 to 1609) ----
        elts = _int_positive_row(elts, "elts")
        modes = _int_positive_row(modes, "modes")
        fields_arcmin = _row(fields_arcmin, "fields_arcmin")
        fields = _rows_of(fields, 2, "fields")
        max_iters = _scalar(max_iters, "max_iters")
        target = _text(target, "target")
        type = _text(type, "type")
        weights = _row(weights, "weights")
        lmon = _row(lmon, "lmon")
        beam_pos_fov = _cols3(beam_pos_fov, "beam_pos_fov")
        beam_dir = _cols3(beam_dir, "beam_dir")
        beam_wt = _scalar(beam_wt, "beam_wt")
        hold_image = _hold_arg(hold_image)

        if self.is_nmirror_() and ("elt" not in self._spec or len(self._spec["elt"]) == 0):
            self.resolve_nmirror_()
        tok = self.pupil_on_()                                    # the merit is read at the exit pupil
        if lmon.size == 1:
            lmon = np.full(elts.size, lmon[0])
        if lmon.size != elts.size:
            raise DesignError("macos:design:Telescope:optfree:lmon",
                              "lmon must be scalar or one per ELTS entry (%d)." % elts.size)
        first = []                                                # [elts, iu] = unique(elts, 'stable')
        for i in range(elts.size):
            if not any(elts[i] == elts[j] for j in first):
                first.append(i)
        elts = elts[first].copy()
        lmon = lmon[first].copy()
        for j in range(elts.size):
            k = int(elts[j])
            if k > len(self._spec["elt"]) or self._spec["elt"][k - 1]["kind"] != "Reflector":
                raise DesignError("macos:design:Telescope:optfree:kind",
                                  "optimize_freeform: elt %d is not a built Reflector." % k)
            # establish/keep a Zernike surface with the requested modes, seeding from any departure already there
            seed = np.zeros(modes.size)
            ff = self._spec["elt"][k - 1].get("freeform")
            if isinstance(ff, dict) and "modes" in ff:
                fm = np.asarray(ff["modes"], dtype=float).reshape(-1)
                fc = np.asarray(ff["coef"], dtype=float).reshape(-1)
                for i in range(modes.size):
                    for kk in range(fm.size):                     # find(ff.modes == modes(i), 1)
                        if fm[kk] == modes[i]:
                            seed[i] = fc[kk]
                            break
                # lmon continuity: an omitted lmon INHERITS the stored one
                if math.isnan(lmon[j]) and "lmon" in ff and ff["lmon"] is not None:
                    fl = np.asarray(ff["lmon"], dtype=float).reshape(-1)
                    if fl.size == 1 and not math.isnan(fl[0]):
                        lmon[j] = fl[0]
            self.set_freeform(k, modes, seed, type=type, lmon=float(lmon[j]))

        # off-axis eval directions about any +y bias; on-axis = field 1 (as `optimize`)
        by = 0.0
        if "field_bias" in self._spec:
            by = self._spec["field_bias"]
        if fields.shape[0] > 0:
            F = fields
            keep = np.any(np.abs(F) > 1e-12, axis=1)
            F = F[keep, :]
            ax = F[:, 0].copy()
            ay = by + F[:, 1]
        else:
            ax = np.zeros(fields_arcmin.size)
            ay = np.array([by + _deg2rad(float(a) / 60) for a in fields_arcmin], dtype=float)
        nax = ax.size
        dirs = np.zeros((nax, 3))
        for j in range(nax):
            sx = ml_sin(ax[j])
            sy = ml_sin(ay[j])
            dirs[j, 0] = sx
            dirs[j, 1] = sy
            dirs[j, 2] = math.sqrt(max(0.0, 1 - sx * sx - sy * sy))
        nfov = 1 + nax
        w = weights if weights.size > 0 else np.ones(nfov)
        if w.size != nfov:
            raise DesignError("macos:design:Telescope:optfree:weights",
                              "weights must have 1+numel(fields) = %d entries." % nfov)

        # CALIB opt block: OptZern DOF on elts, all-zero rigid/conic mask; the merit element is the ExitPupil with
        # OptFEX on; an afocal design is read at its terminal Reference
        use_ep = "pupil" in self._spec and self._spec["pupil"] is not None and len(self._spec["pupil"]) > 0
        wf_elt = len(self._spec["elt"])
        if use_ep:
            wf_elt = self._spec["pupil"]["ep_elt"]
            if wf_elt != len(self._spec["elt"]) - 1:
                raise DesignError("macos:design:Telescope:optfree:epNotPenultimate",
                                  "the exit-pupil merit needs the ExitPupil at nElt-1 (CALIB's FEX call is "
                                  "hard-wired there) -- it is at %d of %d." % (wf_elt, len(self._spec["elt"])))
        Fh = np.zeros((nfov, 2))
        for j in range(nax):
            Fh[1 + j, 0] = ax[j]
            Fh[1 + j, 1] = ay[j] - by
        beam_pos_fov, img_held, beam_wt, img_made = self.hold_image_(
            hold_image, beam_pos_fov, Fh, False, beam_wt, beam_dir is not None)
        if math.isnan(beam_wt):
            beam_wt = 1.0                                         # no beam rows, or the hold declined
        c0 = self.chief_at_detector_(True)                        # where the image is before the solve
        self._spec["opt"] = {
            "target": target, "wf_elt": float(wf_elt), "max_iters": max_iters, "fields": dirs,
            "weights": w.copy(), "var_elts": elts.copy(), "dof_mask": np.zeros((1, 8)), "zern_elts": elts.copy(),
            "fex": bool(use_ep)}
        self._spec["opt"]["zern_modes"] = [modes.copy() for _ in range(elts.size)]
        self._last_opt_rx = self.build()                          # emit Zernike surfaces + OptZern
        if use_ep:
            self.stop_at_apstop_()                                # CALIB's FEX needs the stop set

        m = session.engine()
        beam_elt = None
        for i, e in enumerate(self._spec["elt"]):
            if e["kind"] == "FocalPlane":
                beam_elt = i + 1                                  # MATLAB's find(..., 1, 'last')

        def need_fp():
            if beam_elt is None:
                raise DesignError("pydesign:telescope:optimize:noFocalPlane",
                                  "the beam rows are scored at a FocalPlane and the design has none.")
        if beam_pos_fov is not None:
            if beam_pos_fov.shape[1] != nfov:
                raise DesignError("macos:design:Telescope:optfree:beamPosFov",
                                  "beam_pos_fov must have one column per CALIB field (%d)." % nfov)
            need_fp()
            with session.quiet():
                m.calib_set_beam("pos", beam_elt, beam_pos_fov[:, 0])
                _set_beam_pos_fov(m, beam_pos_fov)
                m.calib_set_beam_wt(beam_wt)
        if beam_dir is not None:
            if beam_dir.shape[1] != 1 or norm3(beam_dir[:, 0]) == 0:
                raise DesignError("macos:design:Telescope:optfree:beamDir",
                                  "beam_dir must be one nonzero 3-vector (the chief travel direction at the FP).")
            need_fp()
            nb = norm3(beam_dir[:, 0])
            with session.quiet():
                m.calib_set_beam("dir", beam_elt, np.array([beam_dir[0, 0] / nb, beam_dir[1, 0] / nb,
                                                            beam_dir[2, 0] / nb]))
                m.calib_set_beam_wt(beam_wt)
        with session.quiet():
            r = m.calib()
        if beam_dir is not None:
            with session.quiet():
                m.calib_set_beam("dir", beam_elt, on=False)       # do not leak into the next solve
        if beam_pos_fov is not None:
            with session.quiet():
                m.calib_set_beam("pos", beam_elt, on=False)
                _set_beam_pos_fov(m, None)

        # read the optimized Zernike coefficients back into the spec (lmon rides along: the coefficients are tied
        # to the normalization radius they were solved on)
        for j in range(elts.size):
            k = int(elts[j])
            with session.quiet():
                c = np.array(m.elt_zrn_coef(k, modes.astype(np.int32)), dtype=float).reshape(-1)
            self._spec["elt"][k - 1]["freeform"] = {"modes": modes.copy(), "coef": c, "type": type,
                                                    "lmon": float(lmon[j])}
        del self._spec["opt"]
        self.pupil_off_(tok, False)                               # a pupil added for the solve goes with it
        self.build("", init=False)                                # clean re-emit from the updated spec

        res = {"converged": bool(r["converged"]), "stop": str(r["stop_reason"]), "n_iter": int(r["n_iter"]),
               "n_fov": int(r["n_fov"]), "wfe_before": np.array(r["old_wfe"][:, 0], dtype=float),
               "wfe_after": np.array(r["new_wfe"][:, 0], dtype=float),
               "fields_arcmin": np.array([(180 / math.pi) * float(v) * 60 for v in ay], dtype=float),
               "modes": modes.copy(), "elts": elts.copy(), "wavelength": float(self._spec["wavelength"])}
        res = self.image_moved_(res, c0, "optimize_freeform", beam_pos_fov, Fh, img_made)
        res["image_held"] = bool(img_held)
        res["beam_wt"] = float(beam_wt)
        return res

    # --------------------------------------------------------------------------------------------------------
    def optimize_aspheres(self, elts, *, nterms=3, max_evals=300, xmax=25):
        """TEL 1751 to 1792: refine the even-radial asphere terms (h^4, h^6, ...) `nterms` per mirror on `elts`
        (MATLAB's numbers) to minimize the on-axis rms wavefront error (the wavefront on the exit pupil's reference
        sphere, piston and tilt out), radii and conics held, by a Nelder-Mead search over scaled coefficients
        (`pymacos.design.neldermead.fminsearch`, MATLAB's `fminsearch` step for step: tolerances TolFun 1e-4, TolX 1e-3,
        `max_evals` evaluations and iterations).  `xmax` bounds the scaled coefficients (about waves of sag).
        Returns `{'wfe_before', 'wfe_after' (waves rms), 'elts', 'nterms'}`; the optimum is left set in the spec
        and loaded."""
        elts = _int_positive_row(elts, "elts")
        nterms = _scalar(nterms, "nterms")
        max_evals = _scalar(max_evals, "max_evals")
        xmax = _scalar(xmax, "xmax")
        D = self._spec["in"]["D"]
        lam = self._spec["wavelength"]
        h = D / 2
        if not (math.isfinite(nterms) and nterms == math.floor(nterms) and nterms >= 0):
            raise DesignError("pydesign:telescope:optimize_aspheres:nterms",
                              "nterms must be a whole number (MATLAB's zeros() refuses any other size).")
        nt = int(nterms)
        ne = int(elts.size)
        scale = np.array([lam / _pw(h, float(2 * (i + 1) + 2)) for i in range(nt)], dtype=float)   # lam ./ h.^(2*(1:nt)+2)
        tok = self.pupil_on_()                                    # a pupil for the search, if the design has none

        def ev(x):
            # bound the search -- extreme aspheres make rays miss/NaN and SIGSEGV the engine
            if bool(np.any(np.abs(x) > xmax)):
                return 1e3
            xi = np.reshape(x, (nt, ne), order="F")               # MATLAB's reshape: column-major
            for j in range(ne):
                self._spec["elt"][int(elts[j]) - 1]["asph"] = xi[:, j] * scale
            self.build("", init=False)                            # re-emit spec + reload
            Wp, Mp = self.pupil_opd_()
            ww = self.fit_rms_(Wp, Mp, "tilt") / lam
            if not math.isfinite(ww):
                ww = 1e3
            return ww

        w0 = ev(np.zeros(nt * ne))                                # baseline (asph = 0)
        xo, wf, _flag, _out = fminsearch(ev, np.zeros(nt * ne), max_fun_evals=max_evals, max_iter=max_evals,
                                         tol_fun=1e-4, tol_x=1e-3)
        ev(xo)                                                    # leave the optimum set ...
        self.pupil_off_(tok, True)                                # ... and loaded, as the design came
        return {"wfe_before": float(w0), "wfe_after": float(wf), "elts": elts.copy(), "nterms": float(nterms)}
