"""Slice S6 of step D5: the multi-field solve of a telescope by the engine's own optimizer (CALIB).  TEL is
app/mmacos/src/+macos/+design/Telescope.m of the MATLAB library.

`optimize` and the private helpers `enclosing_radius_`, `hold_image_`, `chief_at_detector_`, `image_moved_`.  The
optimizer runs INSIDE the engine; this code sets it up (the deck's optimizer block, the beam rows), calls it and
reads the result back, as the MATLAB does.  The engine wrappers MATLAB calls (`calib`, `calib_set_beam`,
`calib_set_beam_pos_fov`, `calib_set_beam_wt`, `get_elt_kc`, `get_elt_kr`, `get_elt_psi`, `get_elt_vpt`,
`get_elt_asph`) are the functions of the binding `pymacos.macos`, reached through `pymacos.design.session`; every engine
call is inside `session.quiet()`.  Element numbers (`elts`, `asph_elts`, `var_elts`) are MATLAB's 1-based ones, in
the arguments, in the spec, in the result and in the deck; lists are 0-based.

A MATLAB `warning('ID', ...)` is `warnings.warn(DesignWarning('ID', message))`."""
import math
import warnings

import numpy as np

from .. import session
from ..errors import DesignError, DesignWarning
from ..mlmath import acos as ml_acos, acosd as ml_acosd, sin as ml_sin, tan as ml_tan
from ..mltext import mat2str, sprintf
from .core import _scalar
from .mlinalg import dot3, norm3, rowtimes3


# --- the `arguments` block (TEL 1159 to 1177) ------------------------------------------------------------------
def _arr(x):
    """`double`: a float array (None is MATLAB's `[]`)."""
    if x is None:
        return np.zeros(0)
    try:
        return np.array(x, dtype=float)
    except (TypeError, ValueError):
        raise DesignError("MATLAB:validation:UnableToConvert", "cannot convert the value to double.")


def _row(x, name):
    """`(1,:) double`: a scalar, a flat sequence or a 1 x n array, or empty; returns a (n,) float array."""
    a = _arr(x)
    if a.size == 0:
        return np.zeros(0)
    if a.ndim == 0:
        return a.reshape(1)
    if a.ndim == 1 or (a.ndim == 2 and a.shape[0] == 1):
        return a.reshape(-1)
    raise DesignError("MATLAB:validation:IncompatibleSize", "%s must be 1 x n." % name)


def _rows_of(x, ncols, name):
    """`(:,ncols) double`: rows of `ncols` numbers (a flat sequence of `ncols` is one row), or empty (0 x ncols)."""
    a = _arr(x)
    if a.size == 0:
        return np.zeros((0, ncols))
    if a.ndim == 1 and a.size == ncols:
        return a.reshape(1, ncols).copy()
    if a.ndim == 2 and a.shape[1] == ncols:
        return a.copy()
    raise DesignError("MATLAB:validation:IncompatibleSize", "%s must be N x %d." % (name, ncols))


def _cols3(x, name):
    """`(3,:) double`: a 3 x n array (a flat 3 is one column), or None for empty."""
    a = _arr(x)
    if a.size == 0:
        return None
    if a.ndim == 1 and a.size == 3:
        return a.reshape(3, 1).copy()
    if a.ndim == 2 and a.shape[0] == 3:
        return a.copy()
    raise DesignError("MATLAB:validation:IncompatibleSize", "%s must be 3 x n." % name)


def _text(x, name):
    """`(1,:) char`."""
    if not isinstance(x, str):
        raise DesignError("MATLAB:validation:UnableToConvert", "%s must be text." % name)
    return x


def _max_iters(x):
    """`(1,1) double {mustBeInteger, mustBePositive}`."""
    v = _scalar(x, "max_iters")
    if not (math.isfinite(v) and v == math.floor(v)):
        raise DesignError("MATLAB:validators:mustBeInteger", "max_iters must be integer-valued.")
    if not (v > 0):
        raise DesignError("MATLAB:validators:mustBePositive", "max_iters must be positive.")
    return v


def _tol(x):
    """`double {mustBePositive}` = [] : None for empty, else the number."""
    a = _arr(x)
    if a.size == 0:
        return None
    if not bool(np.all(a > 0)):
        raise DesignError("MATLAB:validators:mustBePositive", "tol must be positive.")
    if a.size != 1:
        raise DesignError("MATLAB:validation:IncompatibleSize", "tol must be a scalar (1x1) in this port.")
    return float(a.reshape(-1)[0])


def _hold_arg(x):
    """`(1,:) logical {mustBeScalarOrEmpty}`: None for empty, else a bool."""
    if x is None:
        return None
    a = np.asarray(x)
    if a.size == 0:
        return None
    if a.size > 1:
        raise DesignError("MATLAB:validators:mustBeScalarOrEmpty", "hold_image must be a scalar or empty.")
    return bool(a.reshape(-1)[0])


def _mat2str_row(v):
    """MATLAB `mat2str` of a row of whole numbers: `99` or `[1 3]`."""
    return mat2str(np.asarray(v, dtype=float).reshape(-1))


def _setdiff(a, b):
    """MATLAB `setdiff(a, b)` of two number rows: sorted, unique."""
    bs = set(float(x) for x in b)
    return sorted(set(float(x) for x in a if float(x) not in bs))


def _warn(identifier, message):
    warnings.warn(DesignWarning(identifier, message), stacklevel=3)


def _deg2rad(x):
    return (math.pi / 180) * x


def _set_beam_pos_fov(m, P):
    """MATLAB `macos.calib_set_beam_pos_fov(P)` (`P` 3 x n, or None to clear).  The binding's function of this name
    passes `n` to a compiled wrapper that hides it (`TypeError`: takes at most 1 argument), so on that error the
    wrapper is called as it declares itself, `lib.api.calib_set_beam_pos_fov(P)` with `n` taken from the shape
    (a 3 x 0 array clears).  A workaround for a fault of the binding, which this file must not edit: on the day
    the binding is fixed the first call succeeds and the fall-back is never reached."""
    pos = [] if P is None else P
    try:
        m.calib_set_beam_pos_fov(pos)
    except TypeError:
        arr = np.zeros((3, 0), order="F") if P is None else np.asfortranarray(np.asarray(P, dtype=float))
        if not m.lib.api.calib_set_beam_pos_fov(arr):
            raise Exception("MACOS: calib_set_beam_pos_fov failed")


def _scalar_of(v):
    return float(np.asarray(v, dtype=float).reshape(-1)[0])


class TelescopeOptimize:
    """Slice S6.  `optimize` and its helpers."""

    # --------------------------------------------------------------------------------------------------------
    def enclosing_radius_(self, k, F=None):
        """TEL 1941 to 1959: the radius of the vertex-centred circle, in element `k`'s plane (MATLAB's 1-based
        number), that encloses its beam footprint over the fields `F` ((N,2) rad offsets about the bias; default
        the nominal field), times 1.05."""
        if F is None or np.size(F) == 0:
            F = [[0.0, 0.0]]
        B = self.ray_bundle(fields=F)
        e = self._spec["elt"][k - 1]
        psi = np.asarray(e["psi"], dtype=float).reshape(-1)
        n = psi / norm3(psi)
        v = np.asarray(e["Vpt"], dtype=float).reshape(-1)
        r = 0.0
        for f in range(len(B["pos"])):
            pk = B["pos"][f][:, :, k - 1]
            ok = B["ok"][f][:, k - 1]
            P = pk[:, ok] - v.reshape(3, 1)
            if P.shape[1] > 0:
                P = P - n.reshape(3, 1) * rowtimes3(n, P).reshape(1, -1)      # P - n*(n.'*P): a row times a matrix
                for j in range(P.shape[1]):
                    r = max(r, norm3(P[:, j]))
        return 1.05 * r

    # --------------------------------------------------------------------------------------------------------
    def hold_image_(self, ask, T, F, detector_free, wt, has_dir):
        """TEL 3235 to 3313: the image-position targets of a CALIB solve, and whether the image is held in it.
        `ask` the caller's `hold_image` (None = not said), `T` his `beam_pos_fov` (3 x n or None), `F` (N,2) the
        fields (rad offsets about the bias), `wt` his `beam_wt` (NaN = not said).  Returns `(T, held, wt, made)`.

        The image is held BY DEFAULT, except where the caller gave targets, the detector is solved for, the design
        is afocal or does not end on a FocalPlane, or a field's chief ray is lost (a warning).  The weight not
        said: 1 for the caller's own rows, and for the image held here `(lambda / (0.001 h))^2`, h the largest
        distance of a field's image point from the nominal one, and not less than the image of one arc minute.

        `hold_image` true together with `fpa_dofs` is an error (`holdImage`): the image targets would pin the
        detector that is being solved for.  Drop `hold_image`, or set it false."""
        made = False
        given = T is not None and np.size(T) > 0
        if math.isnan(wt) and (given or has_dir):
            wt = 1.0
        held = bool(given)
        said = ask is not None
        elt = self._spec["elt"]
        k = len(elt)
        can = (not self.is_afocal_()) and elt[k - 1]["kind"] == "FocalPlane"
        if not said:
            if given or detector_free or not can:
                return T, held, wt, made
            ask = True
        if not ask:
            return T, held, wt, made
        if detector_free:
            raise DesignError("macos:design:Telescope:holdImage",
                              "'hold_image' true cannot be combined with 'fpa_dofs': the image-position targets "
                              "would pin the detector that is being solved for. Drop 'hold_image', or set it "
                              "false.")
        if given:
            raise DesignError("macos:design:Telescope:holdImage",
                              "'hold_image' makes the image-position targets itself; do not pass 'beam_pos_fov' "
                              "with it.")
        if not can:
            raise DesignError("macos:design:Telescope:holdImage",
                              "'hold_image' needs a design that ends on a FocalPlane (the image-position rows are "
                              "scored there).")
        P = self.image_points(F)
        if not bool(np.all(np.isfinite(P))):
            if said:
                raise DesignError("macos:design:Telescope:holdImage",
                                  "'hold_image': a field's chief ray does not reach the detector in the design as "
                                  "it stands.")
            _warn("macos:design:Telescope:imageNotHeld",
                  "a field's chief ray does not reach the detector in the design as it stands: the image is NOT "
                  "held in this solve.")
            return T, held, wt, made
        T = P
        held = True
        made = True
        if math.isnan(wt):
            h = 0.0
            if P.shape[1] > 1:
                h = max(norm3(P[:, j] - P[:, 0]) for j in range(1, P.shape[1]))
            c = self.chief_at_detector_(False)
            if c is not None and math.isfinite(c["fnum"]):
                h = max(h, c["fnum"] * self._spec["in"]["D"] * ml_tan(math.pi / 180 / 60))
            if h > 0:
                q = self._spec["wavelength"] / (1e-3 * h)
                wt = q * q
            else:
                wt = 1e-4
        return T, held, wt, made

    # --------------------------------------------------------------------------------------------------------
    def chief_at_detector_(self, rebuild):
        """TEL 3315 to 3338: the chief ray of the design's field at its last element: `{'pos', 'dir', 'psi',
        'fnum'}` (3-vectors, global; `psi` the element's unit normal; `fnum` the cone's focal ratio or NaN), or
        None.  `rebuild` re-emits and reloads the design first.  It never fails a solve: None when the chief ray
        cannot be read, and EVERY error is swallowed (MATLAB's `try ... catch`)."""
        try:
            if rebuild:
                self.build("", init=False)
            nE = len(self._spec["elt"])
            n_rays, _ = self._trace_(nE)
            pos, dr, _opl, ok_trace, ok_pass = self._ray_info_(n_rays)
            if not (ok_trace[0] and ok_pass[0]):
                return None
            psi = np.asarray(self._spec["elt"][nE - 1]["psi"], dtype=float).reshape(-1)
            d1 = dr[:, 0]
            n1 = norm3(d1)
            u = np.array([d1[0] / n1, d1[1] / n1, d1[2] / n1])
            ok = ok_trace & ok_pass
            th = -math.inf
            cols = np.flatnonzero(ok)
            Ud = np.zeros((3, cols.size))                             # U = dir(:, ok) ./ vecnorm(dir(:, ok))
            for jj, j in enumerate(cols):
                dj = dr[:, j]
                nj = norm3(dj)
                Ud[:, jj] = [dj[0] / nj, dj[1] / nj, dj[2] / nj]
            xs = rowtimes3(u, Ud)                                     # u.' * U: a row times a matrix
            for x in xs:
                x = float(x)
                x = x if x < 1.0 else 1.0                             # min(1, x)
                a = ml_acos(x)
                if a > th:
                    th = a
            fn = float("nan")
            if th > 1e-9:
                fn = 1 / (2 * ml_tan(th))
            npsi = norm3(psi)
            return {"pos": pos[:, 0].copy(), "dir": u, "psi": psi / npsi, "fnum": fn}
        except Exception:
            return None

    # --------------------------------------------------------------------------------------------------------
    def image_moved_(self, res, c0, who, T, F, made):
        """TEL 3340 to 3415: what a solve did to the IMAGE, added to the result `res`: `chief_shift_m`,
        `chief_turn_deg`, `chief_off_normal_deg`, `fnum_before`, `fnum_after`, `plate_scale_change` (NaN where it
        cannot be read), and the warnings `plateScaleMoved`, `imageMoved` and `focalRatioMoved`."""
        nan = float("nan")
        res["chief_shift_m"] = nan
        res["chief_turn_deg"] = nan
        res["chief_off_normal_deg"] = nan
        res["fnum_before"] = nan
        res["fnum_after"] = nan
        res["plate_scale_change"] = nan
        if T is not None and np.size(T) > 0 and T.shape[1] > 1:
            P = self.image_points(F)                                  # the design is left loaded at its own field
            best = None
            for j in range(1, T.shape[1]):
                d0 = norm3(T[:, j] - T[:, 0])
                d1 = norm3(P[:, j] - P[:, 0])
                if d0 > 0 and math.isfinite(d1):
                    q = abs(d1 / d0 - 1)
                    best = q if best is None else max(best, q)
            if best is not None:
                res["plate_scale_change"] = best
        scale_held = bool(made) and math.isfinite(res["plate_scale_change"])
        if scale_held and res["plate_scale_change"] > 0.005:
            _warn("macos:design:Telescope:plateScaleMoved",
                  sprintf("%s: the held image points moved apart or together by %.2f %% (the plate scale).  Give "
                          "'beam_wt' a larger weight to hold them harder.", who, 100 * res["plate_scale_change"]))
        c1 = self.chief_at_detector_(False)
        if c0 is None or c1 is None:
            return res
        res["chief_shift_m"] = norm3(c1["pos"] - c0["pos"])
        res["chief_turn_deg"] = ml_acosd(max(-1.0, min(1.0, dot3(c0["dir"], c1["dir"]))))
        res["chief_off_normal_deg"] = ml_acosd(min(1.0, abs(dot3(c1["dir"], c1["psi"]))))
        if res["chief_turn_deg"] > 5:
            _warn("macos:design:Telescope:imageMoved",
                  sprintf("%s turned the chief ray %.1f deg at the detector (the image moved %.3g m; the chief ray "
                          "is now %.1f deg off the detector's normal).  The wavefront merit does not hold the image "
                          "in place; 'hold_image' (on unless set false) does.",
                          who, res["chief_turn_deg"], res["chief_shift_m"], res["chief_off_normal_deg"]))
        res["fnum_before"] = c0["fnum"]
        res["fnum_after"] = c1["fnum"]
        if (not scale_held and math.isfinite(c0["fnum"]) and math.isfinite(c1["fnum"])
                and abs(c1["fnum"] / c0["fnum"] - 1) > 0.05):
            _warn("macos:design:Telescope:focalRatioMoved",
                  sprintf("%s moved the focal ratio at the detector from f/%.2f to f/%.2f (%+.0f %%).  The "
                          "wavefront merit does not hold the plate scale; 'hold_image' (on unless set false) does, "
                          "given an off-axis field.", who, c0["fnum"], c1["fnum"],
                          100 * (c1["fnum"] / c0["fnum"] - 1)))
        return res

    # --------------------------------------------------------------------------------------------------------
    def optimize(self, *, engine="native", fields_arcmin=(1.2, 2.4), max_iters=60, tol=None, target="WFE",
                 weights=None, fields=None, dofs=(0, 0, 0, 0, 0, 0, 0, 1), elts=None, fpa_dofs=None,
                 beam_pos_fov=None, beam_dir=None, beam_wt=float("nan"), hold_image=None, asph_elts=None,
                 asph_terms=(1, 2)):
        """TEL 1016 to 1459: the multi-field solve of the conics (and, by `dofs`, radii, positions, tilts and
        asphere terms) by the engine's CALIB, FoV-weighted over the on-axis field and the off-axis ones
        (`fields_arcmin`: +y half-angles; `fields`: (N,2) [thx thy] offsets in rad, which supersede them).  The
        merit is the wavefront on the exit pupil's reference sphere (a design with no pupil gets one for the solve
        and is handed back as it came).  `hold_image` (on unless said, with its exceptions) holds each field's
        chief-ray landing where the design entering the solve puts it, by the beam rows, with weight `beam_wt`.
        See TEL 1017 to 1172 for each option.  `None` is MATLAB's `[]`.

        Returns a dict: `converged`, `stop`, `n_iter`, `n_fov`, `fields_xy_arcmin`, `fields_arcmin`,
        `wfe_before`, `wfe_after` (per field, metres), `conics`, `var_elts`, `wavelength`, then `chief_shift_m`,
        `chief_turn_deg`, `chief_off_normal_deg`, `fnum_before`, `fnum_after`, `plate_scale_change`
        (`image_moved_`), `image_held`, `beam_wt`.  The solved values are written back to the spec."""
        # ---- the arguments block ----
        engine = _text(engine, "engine")
        fields_arcmin = _row(fields_arcmin, "fields_arcmin")
        max_iters = _max_iters(max_iters)
        tol = _tol(tol)
        target = _text(target, "target")
        weights = _row(weights, "weights")
        fields = _rows_of(fields, 2, "fields")
        dofs = _rows_of(dofs, 8, "dofs")
        elts = _row(elts, "elts")
        fpa_dofs = _rows_of(fpa_dofs, 8, "fpa_dofs")
        beam_pos_fov = _cols3(beam_pos_fov, "beam_pos_fov")
        beam_dir = _cols3(beam_dir, "beam_dir")
        beam_wt = _scalar(beam_wt, "beam_wt")
        hold_image = _hold_arg(hold_image)
        asph_elts = _row(asph_elts, "asph_elts")
        asph_terms = _row(asph_terms, "asph_terms")

        if not bool(np.all((dofs == 0) | (dofs == 1))):
            raise DesignError("macos:design:Telescope:optimize:dofs",
                              "dofs must be a 0/1 mask over [TIP TILT CLOCK DX DY PIST ROC CONIC].")
        if engine != "native":
            raise DesignError("macos:design:Telescope:optimize:engine",
                              "only engine='native' is implemented (fmincon is a follow-on).")
        if self.is_nmirror_() and ("elt" not in self._spec or len(self._spec["elt"]) == 0):
            self.resolve_nmirror_()
        # The merit is the wavefront on the exit pupil's reference sphere: a design that carries no pupil gets one
        # for the solve and is handed back as it came.
        tok = self.pupil_on_()
        # powered Reflectors only: a flat fold (Kr sentinel -1e22) has no radius/conic to vary
        var_elts = [i + 1 for i, e in enumerate(self._spec["elt"]) if e["kind"] == "Reflector" and abs(e["Kr"]) < 1e21]
        if elts.size > 0:
            bad = _setdiff(elts, var_elts)
            if bad:
                raise DesignError("macos:design:Telescope:optimize:elts",
                                  "elts must be POWERED Reflector element indices (got %s)." % _mat2str_row(bad))
            want = set(float(x) for x in elts)
            var_elts = [v for v in var_elts if float(v) in want]
        if len(var_elts) == 0:
            raise DesignError("macos:design:Telescope:optimize:noMirror", "no Reflector elements to vary.")
        # --- asphere DOFs: declare the surfaces (and an enclosing circle) ---
        asph_ap_added = []
        if asph_elts.size > 0:
            bad = _setdiff(asph_elts, var_elts)
            if bad:
                raise DesignError("macos:design:Telescope:optimize:asphElts",
                                  "asph_elts must be among the varied powered Reflectors (got %s)." % _mat2str_row(bad))
            if (bool(np.any(asph_terms < 1)) or bool(np.any(asph_terms > 9))
                    or bool(np.any(asph_terms != np.round(asph_terms)))):
                raise DesignError("macos:design:Telescope:optimize:asphTerms", "asph_terms must be integers in 1..9.")
            nt = int(np.max(asph_terms)) if asph_terms.size > 0 else 0
            # the circle must enclose the footprint over EVERY field of the solve
            if fields.shape[0] > 0:
                Fap = np.vstack([np.zeros((1, 2)), fields])
            else:
                Fap = np.zeros((1 + fields_arcmin.size, 2))
                for j in range(fields_arcmin.size):
                    Fap[1 + j, 1] = _deg2rad(float(fields_arcmin[j]) / 60)
            for kf in asph_elts:
                k = int(kf)
                e = self._spec["elt"][k - 1]
                a = e.get("asph")
                a = np.zeros(0) if a is None else np.asarray(a, dtype=float).reshape(-1)
                if a.size < nt:
                    a = np.concatenate([a, np.zeros(nt - a.size)])
                e["asph"] = a.copy()
                if (e.get("ap") is None or np.size(e["ap"]) == 0) and (e.get("ap_rect") is None
                                                                       or np.size(e["ap_rect"]) == 0):
                    e["ap"] = np.array([self.enclosing_radius_(k, Fap), 0.0, 0.0])
                    asph_ap_added.append(k)
        # --- optionally enrol the detector as a varied element ---
        fpa_elt = None
        if fpa_dofs.shape[0] > 0:
            if fpa_dofs.shape[0] != 1:
                raise DesignError("macos:design:Telescope:optimize:fpaRows", "fpa_dofs must be a single (1,8) row.")
            if bool(np.any(fpa_dofs[0, 6:8] != 0)):
                raise DesignError("macos:design:Telescope:optimize:fpaSurfDofs",
                                  "fpa_dofs may set only the rigid-body DOFs 1..6; ROC/CONIC are meaningless on a "
                                  "flat detector.")
            for i, e in enumerate(self._spec["elt"]):
                if e["kind"] == "FocalPlane":
                    fpa_elt = i + 1                                   # MATLAB's find(..., 1, 'last')
            if fpa_elt is None:
                raise DesignError("macos:design:Telescope:optimize:noFPA",
                                  "fpa_dofs given but the design has no FocalPlane.")
            var_elts = var_elts + [fpa_elt]
        Nv = len(var_elts)
        # Expand the DOF mask to one row per varied element.
        Nopt = Nv - (0 if fpa_elt is None else 1)
        if dofs.shape[0] == 1:
            dof_rows = np.tile(dofs, (Nopt, 1))
        elif dofs.shape[0] == Nopt:
            dof_rows = dofs.copy()
        else:
            raise DesignError("macos:design:Telescope:optimize:dofsRows",
                              "dofs must be (1,8) [shared] or (%d,8) [per varied element] -- got %d rows for %d "
                              "varied elements." % (Nopt, dofs.shape[0], Nopt))
        if fpa_elt is not None:
            dof_rows = np.vstack([dof_rows, fpa_dofs])                # detector row last
        # WHERE THE MERIT IS EVALUATED: the ExitPupil, with OptFEX on (only an afocal design is read at its last
        # element)
        nE = len(self._spec["elt"])
        use_ep = "pupil" in self._spec and self._spec["pupil"] is not None and len(self._spec["pupil"]) > 0
        if use_ep:
            fp_elt = self._spec["pupil"]["ep_elt"]
            if fp_elt != nE - 1:
                raise DesignError("macos:design:Telescope:optimize:epNotPenultimate",
                                  "the exit-pupil merit needs the ExitPupil at nElt-1 (CALIB's FEX call is "
                                  "hard-wired there) -- it is at %d of %d." % (fp_elt, nE))
        else:
            fp_elt = nE                                               # afocal: the terminal Reference
        # Off-axis eval directions for the OptChfRayDir block (field 1 is the nominal one and is omitted).
        by = 0.0
        if "field_bias" in self._spec:
            by = self._spec["field_bias"]
        if fields.shape[0] > 0:
            F = fields
            keep = np.any(np.abs(F) > 1e-12, axis=1)                  # drop on-axis (= field 1)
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
        fxy = np.vstack([np.array([[0.0, by]]), np.column_stack([ax, ay])]) if nax > 0 else np.array([[0.0, by]])
        nfov = 1 + nax
        w = weights if weights.size > 0 else np.ones(nfov)
        if w.size != nfov:
            raise DesignError("macos:design:Telescope:optimize:weights",
                              "weights must have 1+numel(fields_arcmin) = %d entries." % nfov)

        Fh = np.zeros((nfov, 2))
        for j in range(nax):
            Fh[1 + j, 0] = ax[j]
            Fh[1 + j, 1] = ay[j] - by
        beam_pos_fov, img_held, beam_wt, img_made = self.hold_image_(
            hold_image, beam_pos_fov, Fh, fpa_dofs.shape[0] > 0, beam_wt, beam_dir is not None)
        if math.isnan(beam_wt):
            beam_wt = 1.0                                             # no beam rows, or the hold declined
        c0 = self.chief_at_detector_(True)                            # where the image is before the solve
        self._spec["opt"] = {
            "target": target, "wf_elt": float(fp_elt), "max_iters": max_iters, "tol": tol, "fields": dirs,
            "weights": w.copy(), "var_elts": np.array(var_elts, dtype=float), "dof_mask": dofs.copy(),
            "dof_rows": dof_rows, "fex": bool(use_ep), "asph_elts": asph_elts.copy(),
            "asph_terms": asph_terms.copy()}
        self._last_opt_rx = self.build()                              # emit opt block -> load
        if use_ep:
            # the solve aborts unless the system stop is set before CALIB is entered; at the DECK's ApStop
            self.stop_at_apstop_()
        m = session.engine()
        beam_elt = None
        for i, e in enumerate(self._spec["elt"]):
            if e["kind"] == "FocalPlane":
                beam_elt = i + 1                                      # the detector, not the EP merit element

        def need_fp():
            if beam_elt is None:
                raise DesignError("pydesign:telescope:optimize:noFocalPlane",
                                  "the beam rows are scored at a FocalPlane and the design has none.")
        if beam_pos_fov is not None:
            # per-field image-position rows on the WFE target, targets in CALIB field order
            if beam_pos_fov.shape[1] != nfov:
                raise DesignError("macos:design:Telescope:optimize:beamPosFov",
                                  "beam_pos_fov must have one column per CALIB field (%d)." % nfov)
            need_fp()
            with session.quiet():
                m.calib_set_beam("pos", beam_elt, beam_pos_fov[:, 0])
                _set_beam_pos_fov(m, beam_pos_fov)
                m.calib_set_beam_wt(beam_wt)
        if beam_dir is not None:
            # chief-direction rows at the detector on the WFE target (one target, scored per CALIB field)
            if beam_dir.shape[1] != 1 or norm3(beam_dir[:, 0]) == 0:
                raise DesignError("macos:design:Telescope:optimize:beamDir",
                                  "beam_dir must be one nonzero 3-vector (the chief's travel direction at the FP).")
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
                m.calib_set_beam("dir", beam_elt, on=False)           # session state: do not leak into the next solve
        if beam_pos_fov is not None:
            with session.quiet():
                m.calib_set_beam("pos", beam_elt, on=False)
                _set_beam_pos_fov(m, None)

        # read back per-element params CALIB may have moved, into the spec.  Kopt covers the OPTICS only.
        Kopt = np.zeros(Nopt)
        elt = self._spec["elt"]
        for j in range(1, Nv + 1):
            k = var_elts[j - 1]
            with session.quiet():
                if j <= Nopt:
                    Kopt[j - 1] = _scalar_of(m.elt_kc(k))
                elt[k - 1]["Kc"] = _scalar_of(m.elt_kc(k))
                elt[k - 1]["Kr"] = _scalar_of(m.elt_kr(k))            # ROC DOF
                if bool(np.any(asph_elts == k)):                      # asphere DOFs
                    elt[k - 1]["asph"] = np.array(m.get_elt_asph(k, int(np.size(elt[k - 1]["asph"]))),
                                                  dtype=float).reshape(-1)
                elt[k - 1]["psi"] = np.array(m.elt_psi(k), dtype=float).reshape(3)    # tilt
                elt[k - 1]["Vpt"] = np.array(m.elt_vpt(k), dtype=float).reshape(3)    # decenter
        if "K" in self._spec["derived"]:
            self._spec["derived"]["K"] = Kopt.copy()
        if self.is_nmirror_():
            # write the optimized conic (and radius) into the MIRROR LIST too
            for j in range(1, Nopt + 1):
                nm = elt[var_elts[j - 1] - 1]["name"]
                for mi in self._spec["mirrors"]:
                    if mi["name"] == nm:
                        mi["conic"] = float(Kopt[j - 1])
                        mi["R"] = abs(elt[var_elts[j - 1] - 1]["Kr"])
                        break
        del self._spec["opt"]
        for k in asph_ap_added:                                       # the enclosing circles were for the solve only
            self._spec["elt"][k - 1]["ap"] = None
        if tok["added"]:                                              # and so was the pupil
            self.pupil_off_(tok, False)
            var_elts = [v - 2 if v > tok["at"] else v for v in var_elts]
        # clean re-emit from the updated spec
        self.build("", init=False)

        fa = np.array([[(180 / math.pi) * fxy[i, 0] * 60, (180 / math.pi) * fxy[i, 1] * 60]
                       for i in range(fxy.shape[0])], dtype=float)
        res = {"converged": bool(r["converged"]), "stop": str(r["stop_reason"]), "n_iter": int(r["n_iter"]),
               "n_fov": int(r["n_fov"]), "fields_xy_arcmin": fa, "fields_arcmin": fa[:, 1].copy(),
               "wfe_before": np.array(r["old_wfe"][:, 0], dtype=float), "wfe_after": np.array(r["new_wfe"][:, 0], dtype=float),
               "conics": Kopt.copy(), "var_elts": np.array(var_elts, dtype=float),
               "wavelength": float(self._spec["wavelength"])}
        res = self.image_moved_(res, c0, "optimize", beam_pos_fov, Fh, img_made)
        res["image_held"] = bool(img_held)
        res["beam_wt"] = float(beam_wt)
        return res
