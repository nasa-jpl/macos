"""Step D7b: MATLAB's two sensitivity drivers, `macos.dw_dx` and `macos.dw_dz_zernike`, with the channel classes and
helpers they use (app/mmacos/src/+macos/: dw_dx.m, dw_dz_zernike.m, dwdx_for_current_source.m,
dwdz_for_current_source.m, m2v.m, +channels/*.m, private/apply_ngridpts.m, wf_elt_auto.m, apply_opd_convention.m).
One Python function or class per MATLAB one, the same names, MATLAB's arithmetic and ORDER of engine calls.

The first argument of a MATLAB driver is a `Session`; here it is an `EngineSession` (below), the methods of MATLAB's
Session the drivers call, over the binding of `pymacos.design.session`.  The drivers take `session=` (default: one made
from `model_size`, which initialises the engine as `macos.Session(model_size)` does).  Element numbers are 1-based
and so are the indices of `indx` (`i`, `j`), as MATLAB's.

Options that are off by default and not reached from `System.sensitivities` are accepted and raise
`pydesign:sens:notPorted` when given a non-default value; the source and group channels are not ported.

Where the binding differs from MATLAB's wrappers (the pairing of the engine calls):
  * `macos.opd_mask` asks `mmacos('opd')` for the size first, then `opd_mask_get`; the binding's `opd_mask` reads
    the sampling and calls `opd_mask_get` (no second OPD read; the engine state is the same).
  * `macos.perturb` DIVIDES the translation by the CBM factor; the conversion is done here MATLAB's way and the
    engine call is `lib.api.perturb_elt`, as in `System.apply_perturbations_`.
  * `macos.get_elt_info(k).elt_id` is the binding's `elt_info(k)['elt_id']`.
  * `macos.sxp()` and `macos.srs(a, b)` are the binding's `sxp()` and `srs(a, b)` (the binding reads the same
    centroid mode as `macos.modes` does; `link` defaults True in both).
One read-only `num_elt()` query fewer than MATLAB: `wf_elt_auto` asks once (MATLAB's drivers ask a second time
for a variable only the line-of-sight option uses).
Reductions done with MATLAB's own arithmetic (`pymacos.design.mlab`, `pymacos.design.telescope.mlinalg`): `cross` (`cross3`),
the 3 x 3 times 3 rotation (`mtimes3`), `sum(psi.^2)` (`msum`) of the detector channel's 'track' rotation, and the
`mean` of the verbose printout (`mmean`)."""
import math
import re
import sys
import warnings

import numpy as np

from . import session
from .errors import DesignError, DesignWarning
from .mlab import mmean, msum
from .mltext import sprintf
from .system import check_model_size, _load_rx, _must_be_integer, _must_be_positive
from .telescope.mlinalg import cross3, mtimes3

DOF_LABELS = ("Rx", "Ry", "Rz", "Tx", "Ty", "Tz")


def _err(identifier, fmt, *args):
    return DesignError(identifier, sprintf(fmt, *args))


def _not_ported(name, value, default):
    """A non-default value of an option that is not ported."""
    same = False
    try:
        a, b = np.asarray(value), np.asarray(default)
        same = a.shape == b.shape and bool(np.all(a == b))
    except Exception:
        same = False
    if not same:
        raise DesignError("pydesign:sens:notPorted",
                          "the option '%s' is not ported (only its default %r is)." % (name, default))


def _member(value, allowed, name):
    """MATLAB's mustBeMember (the text is not MATLAB's)."""
    if not isinstance(value, str) or value not in allowed:
        raise DesignError("MATLAB:validators:mustBeMember", "Invalid value for '%s' argument." % name)
    return value


def _scalar_or_empty(v, name):
    """`double {mustBeScalarOrEmpty}`: None for an empty value, else a float."""
    if v is None:
        return None
    a = np.asarray(v)
    if a.size == 0:
        return None
    if a.size != 1 or a.dtype.kind not in "biuf":
        raise DesignError("MATLAB:validators:mustBeScalarOrEmpty", "%s must be scalar or empty." % name)
    return float(a.reshape(-1)[0])


def _sscanf_int(text):
    """`sscanf(text, '%d', 1)`: the leading integer, or None."""
    m = re.match(r"\s*([+-]?\d+)", text)
    return int(m.group(1)) if m else None


_NUM = re.compile(r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?")


def _sscanf_g(text):
    """`sscanf(text, '%g', 1)`: the leading number, or None (a token that is not a number)."""
    m = _NUM.match(text.strip())
    return float(m.group(0)) if m else None


def _mround(v):
    """MATLAB `round`: halves away from zero."""
    return math.floor(v + 0.5) if v >= 0 else -math.floor(-v + 0.5)


_WS = " \t\n\v\f\r\0"


def _rx_lines(rx_path, who):
    try:
        with open(rx_path, "r", encoding="latin-1") as f:
            return f.read().split("\n")
    except OSError:
        raise _err(who, "cannot open Rx file: %s", rx_path)


# ---- MATLAB's Session, over the binding ---------------------------------------------------------------------------
class EngineSession:
    """The methods of MATLAB's `macos.Session` that the sensitivity drivers and channels call.  `model_size` given:
    `macos.Session(model_size)` = `macos.init(model_size)` (the engine started, or started again at that size);
    None: the engine as it is."""

    def __init__(self, model_size=None):
        self.rx_path = ""
        if model_size is not None:
            check_model_size(float(model_size))
            if session.size() is None:
                session.macos(int(model_size))
            else:
                session.restart(int(model_size))

    @staticmethod
    def _m():
        return session.engine()

    def load_rx(self, rx_path):
        _load_rx(rx_path)
        self.rx_path = rx_path

    def opd_ref(self, mode=None):
        with session.quiet():
            if mode is None:
                return self._m().opd_ref()
            self._m().opd_ref(mode)

    def modify(self):
        with session.quiet():
            self._m().modify()

    def num_elt(self):
        with session.quiet():
            return int(self._m().num_elt())

    def cbm(self):
        with session.quiet():
            ok, c = self._m().lib.api.base_unit_to_metres()
        if not ok:
            raise RuntimeError("base_unit_to_metres failed")
        return float(c)

    def sys_units(self):
        with session.quiet():
            ok, base_id, wave_id = self._m().lib.api.sys_units()
        if not ok:
            raise RuntimeError("MACOS: failed executing 'sys_units'")
        return {"base_unit_id": int(base_id), "wave_unit_id": int(wave_id)}

    def get_src_sampling(self):
        with session.quiet():
            return int(self._m().src_sampling())

    def set_src_sampling(self, n):
        n = float(n)
        _must_be_integer(n)
        _must_be_positive(n)
        with session.quiet():       # the compiled setter, as macos.set_src_sampling: the ENGINE clamps n
            if not self._m().lib.api.set_src_sampling(int(n)):
                raise Exception("MACOS: exception arose")

    def perturb(self, srf, rotation, translation):
        """`macos.perturb(srf, 'rotation', rot, 'translation', trans, 'frame', 'local')`: the translation (SI) is
        divided by the CBM factor (`translation / c`)."""
        with session.quiet():
            ok, c = self._m().lib.api.base_unit_to_metres()
            if not ok or c == 0.0:
                raise DesignError("macos:perturb:noCBM",
                                  "CBM unavailable (Rx not loaded?) -- cannot convert SI translation.")
            del_base = np.asarray(translation, dtype=np.float64).reshape(3) / float(c)
            if not self._m().lib.api.perturb_elt(int(srf), np.asarray(rotation, dtype=np.float64).reshape(3),
                                                 np.asarray(del_base, dtype=np.float64), True):
                raise Exception("MACOS: perturb failed at Elt %d" % int(srf))

    def trace(self, srf):
        with session.quiet():
            rms, n_rays, _n = self._m().trace_rays(int(srf))
        return {"nRays": int(n_rays), "rmsWFE": float(rms)}

    def opd(self):
        with session.quiet():
            return np.asarray(self._m().opd(), dtype=float)

    def opd_mask(self):
        with session.quiet():
            return np.asarray(self._m().opd_mask(), dtype=bool)

    def sxp(self):
        with session.quiet():
            return self._m().sxp()

    def srs(self, slave, master):
        with session.quiet():
            self._m().srs(int(slave), int(master))

    def get_elt_vpt(self, srf):
        with session.quiet():
            return np.asarray(self._m().elt_vpt(int(srf)), dtype=float).reshape(-1)

    def set_elt_vpt(self, srf, v):
        with session.quiet():
            self._m().elt_vpt(int(srf), np.asfortranarray(np.asarray(v, dtype=float).reshape(3, 1)))

    def get_elt_psi(self, srf):
        with session.quiet():
            return np.asarray(self._m().elt_psi(int(srf)), dtype=float).reshape(-1)

    def set_elt_psi(self, srf, v):
        with session.quiet():
            self._m().elt_psi(int(srf), np.asfortranarray(np.asarray(v, dtype=float).reshape(3, 1)))

    def get_elt_rpt(self, srf):
        with session.quiet():
            return np.asarray(self._m().elt_rpt(int(srf)), dtype=float).reshape(-1)

    def set_elt_rpt(self, srf, v):
        with session.quiet():
            self._m().elt_rpt(int(srf), np.asfortranarray(np.asarray(v, dtype=float).reshape(3, 1)))

    def get_elt_csys(self, srf):
        with session.quiet():
            csys, _lcs, _upd = self._m().elt_csys(int(srf))
        return {"csys": np.asarray(csys, dtype=float)}

    def get_elt_kr(self, srf):
        with session.quiet():
            return float(np.asarray(self._m().elt_kr(int(srf)), dtype=float).reshape(-1)[0])

    def get_elt_info(self, srf):
        """`macos.get_elt_info`: `elt_id` and `type` (the binding's `elt_info`)."""
        with session.quiet():
            return self._m().elt_info(int(srf))

    def find_freeform_elts(self):
        with session.quiet():
            return np.asarray(self._m().findFreeFormElts(), dtype=float).reshape(-1)

    def find_zern_elts(self, rx_path=None):
        return find_zern_elts(self.rx_path if rx_path is None else rx_path)

    _GET = {"MonZern": "getEltSrfMonZern", "FFZern": "getEltSrfFFZern", "Zern": "getEltSrfZernMode"}
    _SET = {"MonZern": "setEltSrfMonZern", "FFZern": "setEltSrfFFZern", "Zern": "setEltSrfZernCoef"}

    def get_elt_zrn_coef(self, kind, iElt, mode):
        with session.quiet():
            return np.asarray(getattr(self._m(), self._GET[kind])(int(iElt), int(mode)), dtype=float).reshape(-1)

    def set_elt_zrn_coef(self, kind, iElt, mode, val):
        with session.quiet():
            getattr(self._m(), self._SET[kind])(int(iElt), int(mode), float(val))


# ---- helpers -------------------------------------------------------------------------------------------------------
def m2v(mat, indx=None):
    """MATLAB `macos.m2v`.  `m2v(mat)` -> `(vec, indx)`: `find(mat)`, column-major, `indx` = `i`, `j` (1-based) and
    `size`.  `m2v(mat, indx)` -> the vector `mat(sub2ind(indx.size, indx.i, indx.j))`."""
    mat = np.asarray(mat, dtype=float)
    if indx is None:
        flat = np.flatnonzero(mat.reshape(-1, order="F"))
        n = mat.shape[0]
        i = (flat % n + 1).astype(float)
        j = (flat // n + 1).astype(float)
        return mat[i.astype(int) - 1, j.astype(int) - 1], {"i": i, "j": j, "size": np.array(mat.shape, dtype=float)}
    return mat[np.asarray(indx["i"]).astype(int) - 1, np.asarray(indx["j"]).astype(int) - 1]


def find_zern_elts(rx_path):
    """MATLAB `macos.find_zern_elts`: the elements whose `Surface=` is Zernike, ZrnGridData or ZrnGrData, from the
    prescription's text, sorted, as a 1-D float array."""
    ze = []
    cur = None
    for ln in _rx_lines(rx_path, "macos:find_zern_elts:open"):
        s = ln.strip(_WS)
        if s.startswith("iElt="):
            cur = _sscanf_int(s.split("=", 1)[1].strip(_WS))
        elif s.startswith("Surface=") and cur is not None:
            toks = re.split(r"\s+", s.split("=", 1)[1].strip(_WS))
            if toks and toks[0] in ("Zernike", "ZrnGridData", "ZrnGrData"):
                ze.append(cur)
    return np.array(sorted(set(ze)), dtype=float)


def apply_ngridpts(session_, n, who):
    """MATLAB `apply_ngridpts`: nothing for an empty n; else set the ray-grid sampling, warn if the engine clamped it
    (`macos:<who>:ngridpts`) and print the line."""
    if n is None:
        return
    session_.set_src_sampling(n)
    ng = session_.get_src_sampling()
    if ng != n:
        warnings.warn(DesignWarning("macos:%s:ngridpts" % who, sprintf(
            "ngridpts=%d clamped to %d by the engine (3..model-size limit)", float(n), float(ng))))
    sys.stdout.write(sprintf("[setup] ray-grid sampling override: nGridPts = %d\n", float(ng)))


def wf_elt_auto(session_, exit_pupil_elt):
    """MATLAB `wf_elt_auto`: the element the wavefront is read at: `exit_pupil_elt` if >= 0, else nElt-1, which must
    be a Return or Reference (`macos:dw_dx:noPupil`); a flat one warns (`macos:dw_dx:flatPupil`)."""
    n_elt = session_.num_elt()
    if exit_pupil_elt >= 0:
        return exit_pupil_elt
    ep = n_elt - 1
    info = session_.get_elt_info(ep)
    if info["elt_id"] not in (3, 8):
        raise _err("macos:dw_dx:noPupil",
                   "nElt-1 (elt %d) is a %s, not an exit-pupil element -- there is no valid wavefront reference.  "
                   "Reading the OPD here references it against a converging/focusing surface (a one-signed dome), "
                   "and the FocalPlane is BLIND to tilt so it is never a substitute.  Remedies: place an exit pupil "
                   "with Telescope.add_pupil (or the Return@image -> Return/Conic ExitPupil recipe), or pass "
                   "exit_pupil_elt pointing at a collimated-space pupil Reference (e.g. a SharedPupil).",
                   float(ep), info["type"])
    if abs(session_.get_elt_kr(ep)) >= 1e22:
        warnings.warn(DesignWarning("macos:dw_dx:flatPupil", sprintf(
            "nElt-1 (elt %d) is a FLAT %s -- a valid exit-pupil read ONLY in collimated space (a SharedPupil).  In "
            "converging space a flat reference's OPD is the path to a plane and is tilt-blind like the FocalPlane.  "
            "Pass exit_pupil_elt if that is not what you intend.", float(ep), info["type"])))
    return ep


def apply_opd_convention(out, orient, sgn):
    """MATLAB `apply_opd_convention`: 'xy' transposes `w_nom_2d` and swaps `indx` i/j and size (the mask is not
    touched, as MATLAB's); 'wavefront' negates `dwdx`, `dwdz`, `w_nom_2d`, `w_nom_vec`; stamps `opd_orient`,
    `opd_sign`."""
    if orient == "xy":
        if "indx" in out and isinstance(out["indx"], dict):
            ix = out["indx"]
            out["indx"] = {"i": ix["j"], "j": ix["i"], "size": ix["size"][::-1].copy()}
        if "w_nom_2d" in out:
            out["w_nom_2d"] = out["w_nom_2d"].T
    if sgn == "wavefront":
        for f in ("dwdx", "dwdz", "w_nom_2d", "w_nom_vec"):
            if f in out:
                out[f] = -out[f]
    out["opd_orient"] = orient
    out["opd_sign"] = sgn
    return out


def piston(out, mode):
    """MATLAB `macos.piston` for the default 'keep' (stamps `opd_piston` 'kept'); 'remove' is not ported."""
    _member(mode, ("remove", "keep"), "mode")
    if mode == "keep":
        if "opd_piston" not in out:
            out["opd_piston"] = "kept"
        return out
    raise DesignError("pydesign:sens:notPorted", "the option 'piston' is not ported (only its default 'keep' is).")


# ---- the Rx text scans of the channel builders -------------------------------------------------------------------
def parse_rx_actual_optic_elts_(rx_path, include_non_optics=False):
    """`{iElt: Element= kind}` of the Rx text for every element whose kind is not Reference / Return (unless
    `include_non_optics`)."""
    non_optic = ("Reference", "Return")
    out = {}
    cur_elt = None
    cur_kind = ""

    def flush(elt, kind):
        if elt is None or kind == "":
            return
        if not include_non_optics and kind in non_optic:
            return
        out[int(elt)] = kind
    for ln in _rx_lines(rx_path, "parse_rx_actual_optic_elts_:open"):
        s = ln.strip(_WS)
        if s.startswith("iElt="):
            flush(cur_elt, cur_kind)
            cur_elt = _sscanf_int(s.split("=", 1)[1].strip(_WS))
            cur_kind = ""
        elif s.startswith("Element=") and cur_elt is not None:
            toks = re.split(r"\s+", s.split("=", 1)[1].strip(_WS))
            if toks:
                cur_kind = toks[0]
    flush(cur_elt, cur_kind)
    return out


def parse_rx_modes_(rx_path, n_key, modes_key):
    """`{iElt: modes}` (1-D float arrays) from the Rx text: the `<n_key>=` count and the explicit `<modes_key>=`
    list (which may continue on the lines that follow), else modes 1..n."""
    out = {}
    lines = _rx_lines(rx_path, "parse_rx_modes_:open")
    cur_elt = None
    n_active = None
    explicit = []
    pending = 0

    def numbers(text):
        v = []
        for t in re.split(r"\s+", text.replace(",", " ")):
            if t == "":
                continue
            x = _sscanf_g(t)
            if x is None or x != x:
                break
            v.append(_mround(x))
        return v

    def flush(elt, n, modes):
        if elt is None or n is None:
            return
        if len(modes) > 0:
            out[int(elt)] = np.array(modes[:min(len(modes), n)], dtype=float)
        else:
            out[int(elt)] = np.arange(1, n + 1, dtype=float)
    for ln in lines:
        s = ln.strip(_WS)
        if pending > 0:
            ints = numbers(ln)
            if ints:
                take = min(len(ints), pending)
                explicit = explicit + ints[:take]
                pending -= take
            continue
        if s.startswith("iElt="):
            flush(cur_elt, n_active, explicit)
            cur_elt = _sscanf_int(s.split("=", 1)[1].strip(_WS))
            n_active = None
            explicit = []
        elif s.startswith(n_key + "="):
            n_active = _sscanf_int(s.split("=", 1)[1].strip(_WS))
            explicit = []
        elif s.startswith(modes_key + "="):
            if n_active is None:
                continue
            explicit = numbers(s.split("=", 1)[1])
            remaining = n_active - len(explicit)
            if remaining > 0:
                pending = remaining
    flush(cur_elt, n_active, explicit)
    return out


def require_elts(discovered, elts, family, reason_fn):
    """MATLAB `require_elts`: `elts` empty -> the discovered set; else the intersection, and an error
    `macos:channels:eltNotEligible` naming every requested id that is not in the discovered set."""
    discovered = np.asarray(discovered, dtype=float).reshape(-1)
    if elts is None or np.asarray(elts).size == 0:
        return discovered
    elts = np.asarray(elts, dtype=float).reshape(-1)
    sel = np.array(sorted(set(discovered.tolist()) & set(elts.tolist())), dtype=float)
    dropped = sorted(set(elts.tolist()) - set(discovered.tolist()))
    if not dropped:
        return sel
    msg = ["  elt %d: %s" % (int(d), reason_fn(d)) for d in dropped]
    raise _err("macos:channels:eltNotEligible",
               "%s channels: %d of the explicitly requested 'elts' cannot be served:\n%s", family,
               float(len(dropped)), "\n".join(msg))


# ---- channels ------------------------------------------------------------------------------------------------------
class RigidBodyChannel:
    """MATLAB `macos.channels.RigidBodyChannel`: one (element, DOF) pair, DOF 0..5 = Rx Ry Rz Tx Ty Tz (rotations in
    rad, translations in SI metres).  Incremental: `apply(value)` perturbs by `value - current` and skips a zero
    increment; `restore()` is `apply(0)`."""

    def __init__(self, session_, iElt, dof_idx):
        _must_be_integer(float(iElt))
        _must_be_positive(float(iElt))
        _must_be_integer(float(dof_idx))
        if not float(dof_idx) >= 0:
            raise DesignError("MATLAB:validators:mustBeGreaterThanOrEqual", "Value must be >= 0.")
        if not float(dof_idx) <= 5:
            raise DesignError("MATLAB:validators:mustBeLessThanOrEqual", "Value must be <= 5.")
        self.session = session_
        self.iElt = float(iElt)
        self.dof_idx = float(dof_idx)
        self.current = 0.0

    def apply(self, value):
        value = float(value)
        increment = value - self.current
        if increment != 0:
            self.do_perturb(increment)
        self.current = value

    def restore(self):
        self.apply(0)

    def name(self):
        return sprintf("Elt %d %s", self.iElt, DOF_LABELS[int(self.dof_idx)])

    def kind(self):
        return "RigidBody"

    def _rot_trans(self, increment):
        rot = np.zeros(3)
        trans = np.zeros(3)
        if self.dof_idx < 3:
            rot[int(self.dof_idx)] = increment
        else:
            trans[int(self.dof_idx) - 3] = increment
        return rot, trans

    def do_perturb(self, increment):
        rot, trans = self._rot_trans(increment)
        self.session.perturb(int(self.iElt), rot, trans)
        # MODIFY clears the engine's "trace state is current" cache (without it the sensitivities come back zero)
        self.session.modify()


class FocalPlaneChannel(RigidBodyChannel):
    """MATLAB `macos.channels.FocalPlaneChannel`: a rigid-body channel on the detector that also moves the exit
    pupil, by `mode`: 'track' (drag the exit pupil along, then trace, SXP, restore its pose), 'sxp', 'srs', 'none'."""

    def __init__(self, session_, iElt, dof_idx, mode="track", ep_elt=-1):
        super().__init__(session_, iElt, dof_idx)
        _member(mode, ("track", "srs", "sxp", "none"), "mode")
        _must_be_integer(float(ep_elt))
        self.mode = mode
        self.ep_elt = float(ep_elt)

    def resolve_ep(self):
        if self.ep_elt > 0:
            return int(self.ep_elt)
        return self.session.num_elt() - 1

    def do_perturb(self, increment):
        rot, trans = self._rot_trans(increment)
        s = self.session
        s.perturb(int(self.iElt), rot, trans)                       # always the detector
        d = int(self.dof_idx)
        if self.mode == "track":
            ep = self.resolve_ep()
            if d == 3 or d == 4:
                s.perturb(ep, rot, trans)                           # lateral: the pupil follows by the same vector
            elif d == 5:
                pass                                                # axial: SXP refines the radius below
            else:
                self.rotate_ep_about_fp_rpt(ep, increment)
        s.modify()
        if self.mode == "track":
            ep = self.resolve_ep()
            vpt_save = s.get_elt_vpt(ep)
            psi_save = s.get_elt_psi(ep)
            rpt_save = s.get_elt_rpt(ep)
            s.trace(int(self.iElt))
            s.sxp()
            s.set_elt_vpt(ep, vpt_save)
            s.set_elt_psi(ep, psi_save)
            s.set_elt_rpt(ep, rpt_save)
            s.modify()
        elif self.mode == "sxp":
            s.trace(int(self.iElt))
            s.sxp()
        elif self.mode == "srs":
            ep = self.resolve_ep()
            s.trace(int(self.iElt))
            s.srs(ep, int(self.iElt))
        # 'none': nothing

    def rotate_ep_about_fp_rpt(self, ep, increment):
        """Small-angle rigid rotation of the exit pupil about the detector's RptElt: `v + cross(theta, v - rpt)`;
        psi is normalised by `sqrt(sum(psi.^2))` (not `norm`), as MATLAB does."""
        s = self.session
        theta_local = np.zeros(3)
        theta_local[int(self.dof_idx)] = increment
        cs = np.asarray(s.get_elt_csys(int(self.iElt))["csys"], dtype=float)
        R = cs[:3, :3, 0] if cs.ndim == 3 else cs[:3, :3]
        theta_global = mtimes3(R, theta_local)
        fp_rpt = np.asarray(s.get_elt_rpt(int(self.iElt)), dtype=float).reshape(-1)
        ep_vpt = np.asarray(s.get_elt_vpt(ep), dtype=float).reshape(-1)
        ep_psi = np.asarray(s.get_elt_psi(ep), dtype=float).reshape(-1)
        ep_rpt = np.asarray(s.get_elt_rpt(ep), dtype=float).reshape(-1)
        new_vpt = ep_vpt + cross3(theta_global, ep_vpt - fp_rpt)
        new_rpt = ep_rpt + cross3(theta_global, ep_rpt - fp_rpt)
        new_psi = ep_psi + cross3(theta_global, ep_psi)
        n = math.sqrt(msum(new_psi * new_psi))
        if n > 0:
            new_psi = new_psi / n
        s.set_elt_vpt(ep, new_vpt)
        s.set_elt_psi(ep, new_psi)
        s.set_elt_rpt(ep, new_rpt)


class ZernikeCoefChannel:
    """MATLAB `macos.channels.ZernikeCoefChannel` (and its three kinds 'MonZern', 'FFZern', 'Zern'): one (element,
    mode) coefficient.  `apply(d)` writes the ABSOLUTE value `snapshot + d`, the snapshot taken at the first
    `apply`; `restore()` writes the snapshot back."""

    def __init__(self, session_, iElt, mode, kind):
        _must_be_integer(float(iElt))
        _must_be_positive(float(iElt))
        _must_be_integer(float(mode))
        _must_be_positive(float(mode))
        _member(kind, ("MonZern", "FFZern", "Zern"), "kind")
        self.session = session_
        self.iElt = float(iElt)
        self.mode = float(mode)
        self._kind = kind
        self.snapshot = 0.0
        self.snapshot_taken = False

    def apply(self, increment):
        if not self.snapshot_taken:
            self.snapshot = float(self.session.get_elt_zrn_coef(self._kind, int(self.iElt), int(self.mode))[0])
            self.snapshot_taken = True
        self.session.set_elt_zrn_coef(self._kind, int(self.iElt), int(self.mode), self.snapshot + float(increment))
        self.session.modify()

    def restore(self):
        if self.snapshot_taken:
            self.session.set_elt_zrn_coef(self._kind, int(self.iElt), int(self.mode), self.snapshot)
            self.session.modify()

    def name(self):
        return sprintf("Elt %d %s%d", self.iElt, self._kind, self.mode)

    def kind(self):
        return self._kind


def MonZernChannel(session_, iElt, mode):
    return ZernikeCoefChannel(session_, iElt, mode, "MonZern")


def ZernChannel(session_, iElt, mode):
    return ZernikeCoefChannel(session_, iElt, mode, "Zern")


def FFZernChannel(session_, iElt, mode):
    return ZernikeCoefChannel(session_, iElt, mode, "FFZern")


def rigid_body_channels(session_, rx_path, dofs=None, elts=None, fp_mode="track", ep_elt=-1,
                        include_non_optics=False):
    """MATLAB `macos.channels.rigid_body_channels`: one channel per (actual optic, DOF): the elements of the Rx text
    that are not Reference / Return, in element order; for each, the DOFs in the order given; a FocalPlane gets a
    `FocalPlaneChannel`."""
    dofs = np.arange(6, dtype=float) if dofs is None else np.asarray(dofs, dtype=float).reshape(-1)
    _member(fp_mode, ("track", "srs", "sxp", "none"), "fp_mode")
    elt_kinds = parse_rx_actual_optic_elts_(rx_path, include_non_optics)
    target = np.array(sorted(elt_kinds), dtype=float)

    def rb_reason(id_):
        n = session_.num_elt()
        if id_ < 1 or id_ != round(id_) or id_ > n:
            return sprintf("element id out of range (nElt = %d)", float(n))
        t = session_.get_elt_info(int(id_))["type"]
        if t in ("Reference", "Return"):
            return sprintf("Element= %s is excluded from rigid-body channels (pass 'include_non_optics', true to "
                           "include it)", t)
        return sprintf("Element= %s not in the discovered eligibility set -- report this", t)
    target = require_elts(target, elts, "rigid-body", rb_reason)
    chans = []
    for iElt in target:
        kind = elt_kinds[int(iElt)]
        for d in dofs:
            if kind == "FocalPlane":
                chans.append(FocalPlaneChannel(session_, iElt, d, mode=fp_mode, ep_elt=ep_elt))
            else:
                chans.append(RigidBodyChannel(session_, iElt, d))
    return chans


def build_channels_(session_, targets, rx_modes, modes_per_elt, factory):
    """MATLAB `build_channels_`: for each target element its modes (`modes_per_elt` first, then the Rx's, else [1]),
    one channel per mode."""
    chans = []
    for iElt in np.asarray(targets, dtype=float).reshape(-1):
        key = int(iElt)
        if modes_per_elt and key in modes_per_elt:
            modes = np.asarray(modes_per_elt[key], dtype=float).reshape(-1)
        elif key in rx_modes:
            modes = np.asarray(rx_modes[key], dtype=float).reshape(-1)
        else:
            modes = np.array([1.0])
        for m in modes:
            chans.append(factory(session_, iElt, m))
    return chans


def freeform_monzern_channels(session_, rx_path, modes_per_elt=None, elts=None):
    ff = session_.find_freeform_elts()
    targets = require_elts(ff, elts, "freeform-monzern",
                           lambda id_: "not a FreeForm-typed element per the Rx (find_freeform_elts)")
    rx_modes = parse_rx_modes_(rx_path, "nMonZernCoef", "MonZernModes")
    return build_channels_(session_, targets, rx_modes, modes_per_elt, MonZernChannel)


def freeform_ffzern_channels(session_, rx_path, modes_per_elt=None, elts=None):
    ff = session_.find_freeform_elts()
    targets = require_elts(ff, elts, "freeform-ffzern",
                           lambda id_: "not a FreeForm-typed element per the Rx (find_freeform_elts)")
    rx_modes = parse_rx_modes_(rx_path, "nFFZernCoef", "FFZernModes")
    return build_channels_(session_, targets, rx_modes, modes_per_elt, FFZernChannel)


def zernike_channels(session_, rx_path, modes_per_elt=None, elts=None):
    ze = session_.find_zern_elts(rx_path)
    targets = require_elts(ze, elts, "zernike",
                           lambda id_: "no Zernike surface/modes on this element per the Rx (find_zern_elts)")
    rx_modes = parse_rx_modes_(rx_path, "nZernCoef", "ZernModes")
    return build_channels_(session_, targets, rx_modes, modes_per_elt, ZernChannel)


# ---- the inner finite-difference loops -----------------------------------------------------------------------------
def _default_mask():
    return EngineSession().opd_mask()


def _pupil_index(wf_func, mask_func, who):
    """The nominal map, the engine's valid-ray mask of that trace, the column-major index of the mask and the map's
    values on it."""
    w_nom_2d = wf_func()
    mask_2d = mask_func()
    if np.shape(mask_2d) != np.shape(w_nom_2d):
        raise _err("macos:%s:maskSize" % who, "mask_func returned %dx%d for a %dx%d map",
                   float(np.shape(mask_2d)[0]), float(np.shape(mask_2d)[1]),
                   float(np.shape(w_nom_2d)[0]), float(np.shape(w_nom_2d)[1]))
    _v, indx = m2v(np.asarray(mask_2d, dtype=float))
    w_nom_vec = m2v(w_nom_2d, indx)
    return w_nom_2d, w_nom_vec, indx


def dwdx_for_current_source(channels, wf_func, delta, method="central", output_scale_fn=None, verbose=False,
                            mask_func=None):
    """MATLAB `macos.dwdx_for_current_source` (without the spot/LOS part): the finite-difference sweep at the source
    state currently loaded.  Returns `(dwdx, w_nom_2d, w_nom_vec, indx, names)`.  `delta` is a scalar or 6 numbers
    [Rx Ry Rz Tx Ty Tz] (rad, SI metres); the output scale multiplies each column AFTER the difference."""
    delta = np.asarray(delta, dtype=float)
    if delta.shape not in ((), (1,), (1, 1), (6,), (1, 6)):
        raise DesignError("macos:dwdx_for_current_source:deltaSize", "delta must be (1,1) or (1,6)")
    _member(method, ("central", "forward"), "method")
    if output_scale_fn is None:
        def output_scale_fn(_ch):
            return 1
    if mask_func is None:
        mask_func = _default_mask
    delta_vec = np.repeat(delta.reshape(-1), 6) if delta.size == 1 else delta.reshape(-1)

    w_nom_2d, w_nom_vec, indx = _pupil_index(wf_func, mask_func, "dwdx_for_current_source")
    Nw = w_nom_vec.size
    Nz = len(channels)
    dwdx = np.zeros((Nw, Nz))
    names = []
    for k in range(Nz):
        ch = channels[k]
        if hasattr(ch, "dof_idx"):
            ch_delta = float(delta_vec[int(ch.dof_idx)])
        else:
            ch_delta = float(delta_vec[0])
        if method == "central":
            ch.apply(+ch_delta)
            w_plus = m2v(wf_func(), indx)
            ch.apply(-ch_delta)
            w_minus = m2v(wf_func(), indx)
            ch.restore()
            dwdx[:, k] = (w_plus - w_minus) / (2 * ch_delta)
        else:
            ch.apply(+ch_delta)
            w_plus = m2v(wf_func(), indx)
            ch.restore()
            dwdx[:, k] = (w_plus - w_nom_vec) / ch_delta
        dwdx[:, k] = dwdx[:, k] * output_scale_fn(ch)
        names.append(ch.name())
        if verbose:
            col_rms = math.sqrt(mmean(dwdx[:, k] * dwdx[:, k]))
            sys.stdout.write(sprintf("[dwdx] %3d/%d  %-24s  delta=%.3e  RMS dw/dx = %.3e\n", float(k + 1),
                                     float(Nz), ch.name(), ch_delta, col_rms))
    return dwdx, w_nom_2d, w_nom_vec, indx, names


def dwdz_for_current_source(channels, wf_func, delta, method="central", verbose=False, mask_func=None):
    """MATLAB `macos.dwdz_for_current_source` (without the spot/LOS part): as `dwdx_for_current_source` with one
    scalar step and no output scale.  Returns `(dwdz, w_nom_2d, w_nom_vec, indx, names)`."""
    _member(method, ("central", "forward"), "method")
    delta = float(delta)
    if mask_func is None:
        mask_func = _default_mask
    w_nom_2d, w_nom_vec, indx = _pupil_index(wf_func, mask_func, "dwdz_for_current_source")
    Nw = w_nom_vec.size
    Nz = len(channels)
    dwdz = np.zeros((Nw, Nz))
    names = []
    for k in range(Nz):
        ch = channels[k]
        if method == "central":
            ch.apply(+delta)
            w_plus = m2v(wf_func(), indx)
            ch.apply(-delta)
            w_minus = m2v(wf_func(), indx)
            ch.restore()
            dwdz[:, k] = (w_plus - w_minus) / (2 * delta)
        else:
            ch.apply(+delta)
            w_plus = m2v(wf_func(), indx)
            ch.restore()
            dwdz[:, k] = (w_plus - w_nom_vec) / delta
        names.append(ch.name())
        if verbose:
            col_rms = math.sqrt(mmean(dwdz[:, k] * dwdz[:, k]))
            sys.stdout.write(sprintf("[dwdz] %3d/%d  %-24s  RMS dw/dz = %.3e\n", float(k + 1), float(Nz),
                                     ch.name(), col_rms))
    return dwdz, w_nom_2d, w_nom_vec, indx, names


def output_scale_fn(trans_scale):
    """dw_dx's `output_scale_fn`: `trans_scale` for a channel whose `dof_idx >= 3` (a translation), else 1 (a
    rotation, and a channel with no `dof_idx`)."""
    def fn(ch):
        s = 1
        if hasattr(ch, "dof_idx") and ch.dof_idx >= 3:
            s = trans_scale
        return s
    return fn


def _local_wf(session_, wf_elt):
    session_.trace(wf_elt)
    return session_.opd()


def _mask_from_index(indx):
    mask = np.zeros(tuple(int(q) for q in indx["size"]), dtype=bool)
    mask[np.asarray(indx["i"]).astype(int) - 1, np.asarray(indx["j"]).astype(int) - 1] = True
    return mask


_MOOT_NOT_PORTED = {"src_stop_mode": "obj", "src_stop_pos": (0, 0, 0), "src_stop_elt": 0, "group_coords": "global",
                    "group_fp_mode": "auto", "group_stop_mode": "obj", "group_stop_pos": (0, 0, 0),
                    "group_smart_stop": True, "spot_elt": None}


def _moot(more):
    for k, v in more.items():
        if k not in _MOOT_NOT_PORTED:
            raise TypeError("unexpected option '%s'" % k)
        d = _MOOT_NOT_PORTED[k]
        if d is None:
            if v is not None and np.asarray(v).size != 0:
                raise DesignError("pydesign:sens:notPorted", "the option '%s' is not ported." % k)
        else:
            _not_ported(k, v, d)


# ---- the two drivers -------------------------------------------------------------------------------------------------
def dw_dx(rx_path, model_size=None, session=None, dofs=None, elts=None, fp_mode="track", ep_elt=-1,
          include_source=False, include_non_optics=False, stop_elt=None, stop_obj_pos=None, groups=None,
          groups_auto=False, rot_output="natural", trans_output="base", delta=1e-8, delta_units="si",
          method="central", exit_pupil_elt=-1, verbose=False, reload_rx=True, ngridpts=None, src_samp=None,
          compute_los=False, orient="raw", sign="opl", opd_ref="", piston="keep", **more):
    """MATLAB `macos.dw_dx`: the finite-difference Jacobian of the OPD (at the exit pupil) over the valid rays with
    respect to the rigid-body motions of the elements, the detector included.  `dofs` (0..5 = Rx Ry Rz Tx Ty Tz,
    default all six); `delta` a scalar or six numbers (rad, SI metres; 'base' scales the translations by CBM);
    rotations per rad, translations per BaseUnit (`trans_output` 'base') or per metre ('si').  `session`: an
    `EngineSession` (default: `EngineSession(model_size)`).  Returns a dict with MATLAB's fields; `indx.i`, `.j` are
    1-based."""
    # ---- the `arguments` block
    _not_ported("elts", [] if elts is None else elts, [])
    _not_ported("include_source", include_source, False)
    _not_ported("include_non_optics", include_non_optics, False)
    _not_ported("stop_elt", [] if stop_elt is None else stop_elt, [])
    _not_ported("stop_obj_pos", [] if stop_obj_pos is None else stop_obj_pos, [])
    _not_ported("groups", [] if groups is None else groups, [])
    _not_ported("groups_auto", groups_auto, False)
    _not_ported("compute_los", compute_los, False)
    _not_ported("src_samp", [] if src_samp is None else src_samp, [])
    _not_ported("orient", orient, "raw")
    _not_ported("sign", sign, "opl")
    _not_ported("opd_ref", opd_ref, "")
    _not_ported("piston", piston, "keep")
    _moot(more)
    _member(fp_mode, ("track", "srs", "sxp", "none"), "fp_mode")
    _member(rot_output, ("natural", "base-per-rad"), "rot_output")
    _member(trans_output, ("base", "si"), "trans_output")
    _member(delta_units, ("si", "base"), "delta_units")
    _member(method, ("central", "forward"), "method")
    _must_be_integer(float(ep_elt))
    _must_be_integer(float(exit_pupil_elt))
    ngridpts = _scalar_or_empty(ngridpts, "ngridpts")
    dofs = np.arange(6, dtype=float) if dofs is None else np.asarray(dofs, dtype=float).reshape(-1)
    delta_in = np.asarray(delta, dtype=float)
    if delta_in.shape not in ((), (1,), (1, 1), (6,), (1, 6)):
        raise DesignError("macos:dw_dx:deltaSize", "delta must be (1,1) or (1,6)")
    if not isinstance(rx_path, str) or rx_path == "":
        raise DesignError("MATLAB:validators:mustBeNonempty", "rx_path must be non-empty text.")

    sess = session_arg(session, model_size)
    if reload_rx:
        sess.load_rx(rx_path)
    apply_ngridpts(sess, ngridpts, "dw_dx")
    wf_elt = wf_elt_auto(sess, exit_pupil_elt)

    cbm = sess.cbm()
    if cbm == 0:
        raise DesignError("macos:dw_dx:cbm", "CBM unavailable (Rx not loaded or BaseUnits not declared)")

    delta_si = delta_in.reshape(-1).copy()
    if delta_units == "base":
        if delta_si.size == 1:
            delta_si = np.repeat(delta_si, 6)
        delta_si[3:6] = delta_si[3:6] * cbm

    channels = rigid_body_channels(sess, rx_path, dofs=dofs, elts=None, fp_mode=fp_mode, ep_elt=ep_elt,
                                   include_non_optics=False)
    if len(channels) == 0:
        raise DesignError("macos:dw_dx:nochan", "no channels found")

    trans_scale = cbm if trans_output == "base" else 1
    wf_func = lambda: _local_wf(sess, wf_elt)       # noqa: E731
    dwdx, w_nom_2d, w_nom_vec, indx, names = dwdx_for_current_source(
        channels, wf_func, delta_si, method=method, output_scale_fn=output_scale_fn(trans_scale), verbose=verbose,
        mask_func=sess.opd_mask)

    out = {}
    out["dwdx"] = dwdx
    out["w_nom_2d"] = w_nom_2d
    out["w_nom_vec"] = w_nom_vec
    out["indx"] = indx
    out["mask_2d"] = _mask_from_index(indx)
    out["channel_names"] = names
    out["iElt"] = np.array([ch.iElt for ch in channels], dtype=float)
    out["dof_idx"] = np.array([ch.dof_idx for ch in channels], dtype=float)
    out["kind"] = [ch.kind() for ch in channels]
    out["rx_path"] = rx_path
    out["delta"] = float(delta_in.reshape(-1)[0]) if delta_in.size == 1 else delta_in.reshape(1, 6)
    out["delta_units"] = delta_units
    out["method"] = method
    out["wf_elt"] = wf_elt
    out["rot_output"] = rot_output
    out["trans_output"] = trans_output
    out["cbm"] = cbm
    out["base_units"] = sess.sys_units()
    out = apply_opd_convention(out, orient, sign)
    out = piston_(out, piston)
    return out


piston_ = piston


def session_arg(session_, model_size):
    return session_ if session_ is not None else EngineSession(model_size)


def build_zernike_channels(session_, rx_path, kinds, target_modes, ff_elts, ze_elts):
    """The channel blocks of `dw_dz_zernike`, in MATLAB's fixed order monzern, ffzern, zern whatever the order of
    `kinds`; within a block by element number, then mode."""
    mp_ff = {int(e): np.asarray(target_modes, dtype=float) for e in ff_elts}
    mp_ze = {int(e): np.asarray(target_modes, dtype=float) for e in ze_elts}
    kinds_l = [str(k).lower() for k in kinds]
    channels = []
    if "monzern" in kinds_l:
        channels = channels + freeform_monzern_channels(session_, rx_path, modes_per_elt=mp_ff)
    if "ffzern" in kinds_l:
        channels = channels + freeform_ffzern_channels(session_, rx_path, modes_per_elt=mp_ff)
    if "zern" in kinds_l:
        channels = channels + zernike_channels(session_, rx_path, modes_per_elt=mp_ze)
    return channels


def dw_dz_zernike(rx_path, model_size=None, session=None, kinds=("monzern", "zern"), elts=None, zmode_start=4,
                  n_zcoef=15, delta=1e-6, method="central", exit_pupil_elt=-1, verbose=False, reload_rx=True,
                  ngridpts=None, src_samp=None, compute_los=False, spot_elt=None, orient="raw", sign="opl",
                  opd_ref=""):
    """MATLAB `macos.dw_dz_zernike`: the finite-difference Jacobian of the OPD over the valid rays with respect to
    Zernike coefficients (`zmode_start` to `n_zcoef`) of the freeform (MonZern, FFZern) and Zernike (Zern) elements
    found in the prescription.  The blocks are in the fixed order monzern, ffzern, zern.  Returns a dict with
    MATLAB's fields.

    MATLAB fault, not ported (`elts` is not): with `elts` set the builders get no `elts`, so unselected freeform
    elements still get channels."""
    _not_ported("elts", [] if elts is None else elts, [])
    _not_ported("compute_los", compute_los, False)
    _not_ported("src_samp", [] if src_samp is None else src_samp, [])
    _not_ported("orient", orient, "raw")
    _not_ported("sign", sign, "opl")
    _not_ported("opd_ref", opd_ref, "")
    _not_ported("spot_elt", [] if spot_elt is None else spot_elt, [])
    _member(method, ("central", "forward"), "method")
    for v in (exit_pupil_elt, zmode_start, n_zcoef):
        _must_be_integer(float(v))
    _must_be_positive(float(zmode_start))
    _must_be_positive(float(n_zcoef))
    delta = float(delta)
    ngridpts = _scalar_or_empty(ngridpts, "ngridpts")
    if not isinstance(rx_path, str) or rx_path == "":
        raise DesignError("MATLAB:validators:mustBeNonempty", "rx_path must be non-empty text.")

    sess = session_arg(session, model_size)
    if reload_rx:
        sess.load_rx(rx_path)
    apply_ngridpts(sess, ngridpts, "dw_dz_zernike")
    wf_elt = wf_elt_auto(sess, exit_pupil_elt)

    if zmode_start > n_zcoef:
        raise _err("macos:dw_dz_zernike:modes", "zmode_start (%d) must be <= n_zcoef (%d)", float(zmode_start),
                   float(n_zcoef))
    target_modes = np.arange(zmode_start, n_zcoef + 1, dtype=float)

    ff_elts = sess.find_freeform_elts()
    ze_elts = sess.find_zern_elts(rx_path)
    channels = build_zernike_channels(sess, rx_path, kinds, target_modes, ff_elts, ze_elts)
    if len(channels) == 0:
        raise DesignError("macos:dw_dz_zernike:nochan", "no channels found")

    wf_func = lambda: _local_wf(sess, wf_elt)       # noqa: E731
    dwdz, w_nom_2d, w_nom_vec, indx, names = dwdz_for_current_source(
        channels, wf_func, delta, method=method, verbose=verbose, mask_func=sess.opd_mask)

    out = {}
    out["dwdz"] = dwdz
    out["w_nom_2d"] = w_nom_2d
    out["w_nom_vec"] = w_nom_vec
    out["indx"] = indx
    out["mask_2d"] = _mask_from_index(indx)
    out["channel_names"] = names
    out["iElt"] = np.array([ch.iElt for ch in channels], dtype=float)
    out["mode"] = np.array([ch.mode for ch in channels], dtype=float)
    out["kind"] = [ch.kind() for ch in channels]
    out["rx_path"] = rx_path
    out["wf_elt"] = wf_elt
    out["delta"] = delta
    out["method"] = method
    return apply_opd_convention(out, orient, sign)
