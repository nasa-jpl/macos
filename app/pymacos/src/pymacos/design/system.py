"""The class `System`: MATLAB's `macos.design.System` (app/mmacos/src/+macos/+design/System.m), step D7a of the port.

An imported optical system, the design layer's analysis front end: `from_rx` loads a prescription and reads its
element and source parameters back from the engine into a plain dict (`spec`); `vary`, `design_vars` and
`clear_vars` declare free degrees of freedom; `evaluate` applies them as local-frame rigid-body perturbations and
returns the rms wavefront error; `optimize` minimises it; `describe` prints the table.  One Python method per
MATLAB method, the same names, MATLAB's arithmetic in MATLAB's order, MATLAB's error identifiers and texts.
`sensitivities` (D7b) calls the drivers of `pymacos.design.sens`.

Element numbers are 1-based, as in MATLAB and in the binding's element calls.  One engine session per process: a
System owns the live engine state for its model size.

Where the binding and MATLAB's wrappers differ (paired in the docstrings below):
  * `macos.sys_units` returns unit IDS; the binding's `sys_units()` returns unit NAMES.  This class reads the ids
    from the binding's own library call (`lib.api.sys_units`), the call that `mmacos('sys_units')` is.
  * `macos.cbm` is `mmacos('base_unit_to_metres')`: `lib.api.base_unit_to_metres`.
  * `macos.perturb` DIVIDES the translation by the CBM factor (`translation / c`); the binding's `perturb`
    MULTIPLIES by `1 / cbm`, which can differ in the last bit.  The conversion is done once, MATLAB's way, and the
    engine call `lib.api.perturb_elt` (the one the binding's `perturb` ends in) is made here.
  * `macos.trace` returns `[nRays, rmsWFE]`; the binding's `trace_rays` returns `(rms_wfe, n_rays, n_pts)`.

Python-only errors (MATLAB has no such): `pydesign:System:algorithm`, `pydesign:System:parallel` (of `optimize`),
`pydesign:sens:notPorted` (an option of the sensitivity drivers that is not ported),
`pydesign:System:cellstr` (a bare string given for a list of names in `sensitivities`)."""
import math
import os
import sys
import warnings

import numpy as np

from . import session
from .errors import DesignError, DesignWarning
from .mltext import sprintf

_DOF_NAMES = ("Rx", "Ry", "Rz", "Tx", "Ty", "Tz")          # MATLAB's DOF_NAMES (dw_dx index 0..5)
_MODEL_SIZES = (128, 256, 512, 1024, 2048, 4096, 8192)      # macos.model_sizes


# ---- MATLAB's `arguments` validators (their message texts are not MATLAB's) -----------------------------------------
def _scalar_double(v, name):
    """`(1,1) double`: a real scalar, as a float."""
    if isinstance(v, (bool, np.bool_)):
        v = float(v)
    a = np.asarray(v)
    if a.size != 1 or a.dtype.kind not in "biuf":
        raise DesignError("MATLAB:validation:IncompatibleSize", "%s must be a real scalar." % name)
    return float(a.reshape(-1)[0])


def _must_be_integer(v):
    if not (v == v and abs(v) != math.inf and v == math.floor(v)):
        raise DesignError("MATLAB:validators:mustBeInteger", "Value must be integer.")   # text: not MATLAB's


def _must_be_positive(v):
    if not v > 0:
        raise DesignError("MATLAB:validators:mustBePositive", "Value must be positive.")  # text: not MATLAB's


def _row_char(v, name):
    """`(1,:) char`."""
    if not isinstance(v, str):
        raise DesignError("MATLAB:validation:UnableToConvert", "%s must be text." % name)
    return v


def check_model_size(model_size):
    """MATLAB macos.init(model_size) (init.m lines 18 to 23): refuses a size that is not one of macos.model_sizes."""
    if model_size not in _MODEL_SIZES:
        raise DesignError("macos:init:badModelSize", sprintf(
            "model_size must be one of [%s]; got %g.  The engine aborts the PROCESS on any other value.",
            " ".join("%d" % q for q in _MODEL_SIZES), float(model_size)))


def _load_rx(rx_path):
    """MATLAB's `macos.load_rx` (the binding's `load` adds the '.in' that MATLAB's wrapper takes off)."""
    if not os.path.exists(rx_path):                                   # MATLAB: exist(rx_path, 'file')
        raise DesignError("macos:load_rx:notFound", sprintf("Rx file not found: %s", rx_path))
    m = session.engine()
    with session.quiet():
        return m.load(rx_path)


class System:
    """MATLAB `macos.design.System`.  See the module text.  `spec` is a dict (a property with no setter)."""

    def __init__(self):
        self._spec = {}

    @property
    def spec(self):
        return self._spec

    # ---------------------------------------------------------------------------------------------------------------
    @staticmethod
    def from_rx(rx_path, model_size=128, init=True):
        """MATLAB `System.from_rx(rx, 'model_size', n, 'init', tf)`: initialise the engine (`init`), load the
        prescription, read it back.  `spec`: source, rx_path (as given), model_size, units (base_unit_id,
        wave_unit_id, cbm), src (zSrc, src_pos, src_dir, src_finite, wvl, sampling), n_elt, elt (a list of dicts
        vpt, rpt, psi, provenance); vectors are 1-D arrays of 3."""
        rx_path = _row_char(rx_path, "rx_path")
        model_size = _scalar_double(model_size, "model_size")
        _must_be_integer(model_size)
        _must_be_positive(model_size)
        model_size = int(model_size)
        init = bool(init)

        if init:
            check_model_size(model_size)
            if session.size() is None:
                session.macos(model_size)                      # starts the engine at that size
            else:
                session.restart(model_size)                    # macos.init(size) again, as Telescope.build does
        _load_rx(rx_path)
        m = session.engine()
        if not m.has_rx():
            raise DesignError("macos:design:System:loadFailed",
                              sprintf("from_rx: no prescription loaded after load_rx(%s).", rx_path))

        spec = {}
        spec["source"] = "import"
        spec["rx_path"] = rx_path
        spec["model_size"] = model_size

        with session.quiet():
            ok, base_id, wave_id = m.lib.api.sys_units()                 # macos.sys_units: the ids
            if not ok:
                raise RuntimeError("MACOS: failed executing 'sys_units'")
            ok, cbm = m.lib.api.base_unit_to_metres()                    # macos.cbm
            if not ok:
                raise RuntimeError("base_unit_to_metres failed")
            u = {"base_unit_id": int(base_id), "wave_unit_id": int(wave_id), "cbm": float(cbm)}
            spec["units"] = u

            # macos.get_src_fov: zSrc, SrcPos(:), SrcDir(:), logical(IsPtSrc)
            z_src, src_pos, src_dir, src_finite = m.src_fov()
            src = {"zSrc": float(z_src),
                   "src_pos": np.asarray(src_pos, dtype=float).reshape(-1),
                   "src_dir": np.asarray(src_dir, dtype=float).reshape(-1),
                   "src_finite": bool(src_finite)}
            src["wvl"] = float(m.src_wvl())
            src["sampling"] = int(m.src_sampling())
            spec["src"] = src

            n = int(m.num_elt())
            spec["n_elt"] = n
            elt = []
            for k in range(1, n + 1):
                elt.append({"vpt": np.asarray(m.elt_vpt(k), dtype=float).reshape(-1),
                            "rpt": np.asarray(m.elt_rpt(k), dtype=float).reshape(-1),
                            "psi": np.asarray(m.elt_psi(k), dtype=float).reshape(-1),
                            "provenance": "imported"})
            spec["elt"] = elt

        s = System()
        s._spec = spec
        return s

    # ---------------------------------------------------------------------------------------------------------------
    def n_elt(self):
        """Element count of the imported system."""
        return self._spec["n_elt"]

    def sensitivities(self, families=("rigid", "zern"), dofs=("Rx", "Ry", "Rz", "Tx", "Ty", "Tz"),
                      fp_mode="track", zern_kinds=("monzern", "zern"), zmode_start=4, n_zcoef=15,
                      delta_rigid=1e-8, delta_zern=1e-6, ngridpts=None, verbose=False):
        """MATLAB `sensitivities` (lines 108 to 202; the same keyword arguments and defaults): the result of
        `dw_dx` (rigid-body motions, `dofs` by NAME, the detector included, `fp_mode`) and of `dw_dz_zernike`
        (Zernike coefficients `zmode_start` to `n_zcoef` of the kinds `zern_kinds`), each a finite-difference
        Jacobian of the OPD over the valid rays, as `pymacos.design.sens` ports them.  A family not asked for is None
        (MATLAB `[]`).  Output: `rigid`, `zern`, `families`, `rx_path`, `model_size`.  The engine is initialised at
        the spec's model size once, as MATLAB's `macos.Session(sp.model_size)` does."""
        from . import sens
        for nm, v in (("families", families), ("dofs", dofs), ("zern_kinds", zern_kinds)):
            if isinstance(v, str):                 # MATLAB's (1,:) cell refuses a char
                raise DesignError("pydesign:System:cellstr", sprintf(
                    "sensitivities: '%s' must be a list of names, not a string (a Python-only guard; MATLAB's "
                    "(1,:) cell refuses a char): give a list such as ['rigid'].", nm))
        families = [_row_char(f, "families") for f in families]
        dofs = [_row_char(d, "dofs") for d in dofs]
        fp_mode = _row_char(fp_mode, "fp_mode")
        zern_kinds = list(zern_kinds)
        zmode_start = _scalar_double(zmode_start, "zmode_start")
        n_zcoef = _scalar_double(n_zcoef, "n_zcoef")
        delta_rigid = _scalar_double(delta_rigid, "delta_rigid")
        delta_zern = _scalar_double(delta_zern, "delta_zern")
        ngridpts = sens._scalar_or_empty(ngridpts, "ngridpts")
        verbose = bool(verbose)
        sp = self._spec
        m = sens.EngineSession(sp["model_size"])                 # macos.Session(model_size)

        out = {"rigid": None, "zern": None, "families": families, "rx_path": sp["rx_path"],
               "model_size": sp["model_size"]}
        if "rigid" in families:
            out["rigid"] = sens.dw_dx(sp["rx_path"], session=m, dofs=self.dofs_to_idx_(dofs), fp_mode=fp_mode,
                                      delta=delta_rigid, ngridpts=ngridpts, verbose=verbose)
        if "zern" in families:
            out["zern"] = sens.dw_dz_zernike(sp["rx_path"], session=m, kinds=zern_kinds,
                                             zmode_start=zmode_start, n_zcoef=n_zcoef, delta=delta_zern,
                                             ngridpts=ngridpts, verbose=verbose)
        return out

    def dofs_to_idx_(self, names):
        """Rigid DOF names -> dw_dx's 0-based indices (the one place the design layer touches that convention)."""
        idx = []
        low = [q.lower() for q in _DOF_NAMES]
        for nm in names:
            if nm.lower() not in low:
                raise DesignError("macos:design:System:dofName", sprintf(
                    "unknown rigid DOF name '%s' (expected one of Rx Ry Rz Tx Ty Tz).", nm))
            idx.append(float(low.index(nm.lower())))
        return np.array(idx, dtype=float)

    # ---------------------------------------------------------------------------------------------------------------
    def vary(self, elt, param, bounds=(math.nan, math.nan), unit="", role="design", mode=math.nan):
        """Declare a design variable: edits the spec only, no engine call.  MATLAB `vary(elt, param, 'bounds',
        [lo hi], 'unit', u, 'role', r, 'mode', N)`."""
        elt = _scalar_double(elt, "elt")
        _must_be_integer(elt)
        _must_be_positive(elt)
        elt = int(elt)
        param = _row_char(param, "param")
        b = np.asarray(bounds, dtype=float).reshape(-1)
        if b.size != 2:
            raise DesignError("MATLAB:validation:IncompatibleSize", "bounds must be 1-by-2.")
        unit = _row_char(unit, "unit")
        role = _row_char(role, "role")
        if role not in ("design", "compensator"):
            raise DesignError("MATLAB:validators:mustBeMember",
                              "Invalid value for 'role' argument.")        # text: not MATLAB's
        mode = _scalar_double(mode, "mode")
        opts = {"bounds": b, "unit": unit, "role": role, "mode": mode}

        if elt > self._spec["n_elt"]:
            raise DesignError("macos:design:System:eltRange", sprintf(
                "vary: element %d out of range (n_elt=%d).", float(elt), float(self._spec["n_elt"])))
        if not np.any(np.isnan(b)) and b[0] >= b[1]:
            raise DesignError("macos:design:System:bounds", sprintf(
                "vary: bounds must be [lo hi] with lo<hi; got [%g %g].", float(b[0]), float(b[1])))
        recs = self.resolve_param_(elt, param, opts)
        if "vars" not in self._spec or len(self._spec["vars"]) == 0:
            self._spec["vars"] = recs
        else:
            self._spec["vars"] = self._spec["vars"] + recs

    def design_vars(self):
        """A list of dicts of the declared design variables, or [] (MATLAB: a struct array, or [])."""
        if "vars" in self._spec:                     # copies: a MATLAB struct array is a value
            return [dict(v, bounds=v["bounds"].copy()) for v in self._spec["vars"]]
        return []

    def clear_vars(self):
        """Remove all declared design variables."""
        self._spec["vars"] = []

    # ---------------------------------------------------------------------------------------------------------------
    def evaluate(self, x):
        """Merit (rms WFE, WaveUnits as the engine returns it) at a design point: `{'merit', 'nRays', 'x'}`.
        MATLAB lines 274 to 317: the checks, a reload of the prescription (restores nominal), one local-frame
        perturbation per element (`apply_perturbations_`), `modify`, a trace to the last element."""
        x = np.asarray(x, dtype=float).reshape(-1)
        vars_ = self.design_vars()
        if len(vars_) == 0:
            raise DesignError("macos:design:System:noVars", "evaluate: no design variables; call vary() first.")
        if x.size != len(vars_):
            raise DesignError("macos:design:System:xLen", sprintf(
                "evaluate: X has %d values but %d design variables.", float(x.size), float(len(vars_))))
        for v in vars_:
            if v["family"] != "rigid":
                raise DesignError("macos:design:System:optimFamily", sprintf(
                    "evaluate/optimize MVP supports rigid-body vars only; got '%s' (elt %d).  "
                    "Zernike/surface optimization is future.", v["family"], float(v["elt"])))

        _load_rx(self._spec["rx_path"])                       # restore nominal
        self.apply_perturbations_(vars_, x)
        m = session.engine()
        with session.quiet():
            m.modify()                                        # macos.modify
            rms, n_rays, _n_pts = m.trace_rays(int(m.num_elt()))   # macos.trace(): [nRays, rmsWFE]
        return {"merit": float(rms), "nRays": int(n_rays), "x": x.copy()}

    # ---------------------------------------------------------------------------------------------------------------
    def optimize(self, algorithm="sqp", MaxIter=60, x0=None, UseParallel=False, verbose=False):
        """Outer minimisation of `evaluate()['merit']` over the declared variables, with bounds and the ray-loss
        guard.  The variables are normalised to [0, 1] from their bounds.

        DIFFERENCES FROM MATLAB: MATLAB calls `fmincon` ('sqp'); this calls `scipy.optimize.minimize(method=
        'SLSQP')`, another algorithm, so its path and last digits are not MATLAB's.  SLSQP's `ftol` is an ABSOLUTE
        change of the objective, MATLAB's tolerances are relative: the objective is divided by `scale` = the
        start's merit if that is positive and finite, else 1 (a ruling of this port), which makes the 1e-6 relative.
        `algorithm` other than 'sqp' raises `pydesign:System:algorithm`, `UseParallel=True` raises
        `pydesign:System:parallel` (both Python-only errors).
        Result: `x_opt` (physical), `merit_opt` (the UNSCALED penalised merit at the solution), `merit0`, `x0`,
        `exitflag` (1 scipy's success, 0 the iteration cap, -2 otherwise), `output` (`iterations`, `funcCount`,
        `algorithm` 'SLSQP', `message`), `vars`."""
        from scipy.optimize import minimize
        algorithm = _row_char(algorithm, "algorithm")
        MaxIter = _scalar_double(MaxIter, "MaxIter")
        UseParallel = bool(UseParallel)
        verbose = bool(verbose)
        if algorithm != "sqp":
            raise DesignError("pydesign:System:algorithm", sprintf(
                "optimize: only the algorithm 'sqp' is ported (scipy's SLSQP); got '%s'.", algorithm))
        if UseParallel:
            raise DesignError("pydesign:System:parallel", "optimize: UseParallel is not ported.")

        vars_ = self.design_vars()
        if len(vars_) == 0:
            raise DesignError("macos:design:System:noVars", "optimize: no design variables; call vary() first.")
        n = len(vars_)
        lo = np.array([v["bounds"][0] for v in vars_], dtype=float)
        hi = np.array([v["bounds"][1] for v in vars_], dtype=float)
        if np.any(np.isnan(lo) | np.isnan(hi)):
            raise DesignError("macos:design:System:bounds", "optimize: every design var needs finite bounds.")
        if x0 is None or np.asarray(x0).size == 0:
            x0 = np.zeros(n)
        else:
            x0 = np.asarray(x0, dtype=float).reshape(-1)

        def unnorm(xn):
            return lo + xn * (hi - lo)
        x0n = np.fmin(np.fmax((x0 - lo) / (hi - lo), 0), 1)      # MATLAB's max and min skip a NaN: fmax, fmin

        e0 = self.evaluate(x0)
        nRays0 = e0["nRays"]
        scale = e0["merit"] if (e0["merit"] > 0 and math.isfinite(e0["merit"])) else 1.0

        seen = {}

        def raw(xn):
            key = np.asarray(xn, dtype=float).tobytes()
            if key not in seen:
                seen[key] = self.ray_penalised_merit_(unnorm(np.asarray(xn, dtype=float)), nRays0)
            return seen[key]

        def fun(xn):
            return raw(xn) / scale

        r = minimize(fun, x0n, method="SLSQP", bounds=[(0, 1)] * n,
                     options={"maxiter": int(MaxIter), "ftol": 1e-6, "eps": 1.4901161193847656e-08,
                              "disp": verbose})
        xn = np.asarray(r.x, dtype=float).reshape(-1)
        fopt = raw(xn)
        if r.success:
            exitflag = 1
        elif r.status == 9:
            exitflag = 0
        else:
            exitflag = -2
        output = {"iterations": int(r.nit), "funcCount": int(r.nfev), "algorithm": "SLSQP",
                  "message": str(r.message)}
        return {"x_opt": unnorm(xn), "merit_opt": float(fopt), "merit0": e0["merit"], "x0": x0,
                "exitflag": exitflag, "output": output, "vars": vars_}

    # ---------------------------------------------------------------------------------------------------------------
    def describe(self):
        """Print the imported element table with provenance, and the design variables."""
        sys.stdout.write(self.describe_text_())

    def describe_text_(self):
        """The text `describe` prints (MATLAB lines 388 to 421), every line made with MATLAB's sprintf."""
        sp = self._spec
        o = []
        o.append(sprintf("macos.design.System  (source=%s)\n", sp["source"]))
        o.append(sprintf("  rx_path    : %s\n", sp["rx_path"]))
        o.append(sprintf("  model_size : %d\n", float(sp["model_size"])))
        o.append(sprintf("  wavelength : %g (WaveUnits)\n", sp["src"]["wvl"]))
        o.append(sprintf("  sampling   : %d\n", float(sp["src"]["sampling"])))
        o.append(sprintf("  cbm        : %g (BaseUnits->m)\n", sp["units"]["cbm"]))
        o.append(sprintf("  %d elements (Vpt, BaseUnits) [provenance]\n", float(sp["n_elt"])))
        for k in range(1, sp["n_elt"] + 1):
            v = sp["elt"][k - 1]["vpt"]
            o.append(sprintf("   %2d  [% .6g % .6g % .6g]  [%s]\n", float(k), float(v[0]), float(v[1]),
                             float(v[2]), sp["elt"][k - 1]["provenance"]))
        vars_ = self.design_vars()
        if len(vars_) != 0:
            o.append(sprintf("  %d design variable(s):\n", float(len(vars_))))
            for dv in vars_:
                if dv["family"] == "zern":
                    tag = sprintf("zern mode %d", float(dv["mode"]))
                else:
                    tag = dv["dof_name"]
                o.append(sprintf("   Elt %2d  %-12s [%s]  bounds=[%g %g] %s {%s}\n", float(dv["elt"]), tag,
                                 dv["family"], float(dv["bounds"][0]), float(dv["bounds"][1]), dv["unit"],
                                 dv["role"]))
        return "".join(o)

    # ---- the private methods of the MATLAB class ----------------------------------------------------------------------
    def apply_perturbations_(self, vars_, x):
        """Apply rigid design-var values as one local-frame perturbation per element, in increasing element order
        (CPERTURB is incremental).  The translation (metres) is converted to BaseUnits ONCE, MATLAB's way
        (`translation / c`), and `lib.api.perturb_elt` is called, as `macos.perturb(e, 'rotation', rot,
        'translation', trans, 'frame', 'local')` does."""
        m = session.engine()
        elts = sorted(set(int(v["elt"]) for v in vars_))               # unique([vars.elt])
        for e in elts:
            rot = np.zeros(3)
            trans = np.zeros(3)
            sel = [k for k in range(len(vars_)) if vars_[k]["elt"] == e]
            for k in sel:
                vk = vars_[k]
                ax = self.dof_axis_(vk["dof_name"])
                isr = self.is_rotation_(vk["dof_name"])
                f = self.unit_factor_(vk["unit"], isr)
                if isr:
                    rot[ax] = rot[ax] + x[k] * f
                else:
                    trans[ax] = trans[ax] + x[k] * f
            with session.quiet():
                ok, c = m.lib.api.base_unit_to_metres()
                if not ok or c == 0.0:
                    raise DesignError("macos:perturb:noCBM",
                                      "CBM unavailable (Rx not loaded?) -- cannot convert SI translation.")
                del_base = trans / float(c)
                if not m.lib.api.perturb_elt(int(e), np.asarray(rot, dtype=np.float64),
                                             np.asarray(del_base, dtype=np.float64), True):
                    raise Exception("MACOS: perturb failed at Elt %d" % e)

    def ray_penalised_merit_(self, x_phys, nRays0):
        """`evaluate().merit` with the ray-loss guard: vignetting that drops rays is penalised."""
        e = self.evaluate(x_phys)
        if e["nRays"] < nRays0:
            return e["merit"] + 1e6 * (nRays0 - e["nRays"])
        return e["merit"]

    def dof_axis_(self, dof_name):
        """x/y/z -> index 0/1/2 (MATLAB 1/2/3)."""
        c = dof_name[1].upper()
        if c == "X":
            return 0
        if c == "Y":
            return 1
        if c == "Z":
            return 2
        raise DesignError("MATLAB:unassignedOutputs", "Output argument \"ax\" (and maybe others) not assigned.")

    def is_rotation_(self, dof_name):
        return dof_name[0].upper() == "R"

    def unit_factor_(self, unit, is_rot):
        """Multiply a value in UNIT by f to get SI (radians for a rotation, metres for a translation).
        An empty UNIT (a variable declared with none) is the bare SI unit."""
        if len(unit) == 0:
            return 1
        u = unit.lower()
        if is_rot:
            if u == "rad":
                return 1
            if u == "mrad":
                return 1e-3
            if u == "urad":
                return 1e-6
            if u == "arcsec":
                return math.pi / 180 / 3600
            if u == "arcmin":
                return math.pi / 180 / 60
            if u == "deg":
                return math.pi / 180
            raise DesignError("macos:design:System:unit", sprintf("unknown rotation unit '%s'.", unit))
        if u == "m":
            return 1
        if u == "mm":
            return 1e-3
        if u in ("um", "micron", "micrometer"):
            return 1e-6
        if u == "nm":
            return 1e-9
        raise DesignError("macos:design:System:unit", sprintf("unknown translation unit '%s'.", unit))

    def resolve_param_(self, elt, param, opts):
        """Map a vary() (elt, param) to a list of design-var records (aliases tilt/decenter give two)."""
        base = {"elt": elt, "param": param, "family": "", "dof_name": "", "mode": math.nan,
                "bounds": np.array(opts["bounds"], dtype=float), "unit": opts["unit"], "role": opts["role"]}

        def rec(**kw):
            r = dict(base)
            r["bounds"] = base["bounds"].copy()
            r.update(kw)
            return r
        p = param.lower()
        if p in ("rx", "ry", "rz", "tx", "ty", "tz"):
            k = [q.lower() for q in _DOF_NAMES].index(p)
            return [rec(family="rigid", dof_name=_DOF_NAMES[k])]           # canonical case
        if p == "despace":
            return [rec(family="rigid", dof_name="Tz")]
        if p == "tilt":
            return [rec(family="rigid", dof_name="Rx"), rec(family="rigid", dof_name="Ry")]
        if p == "decenter":
            return [rec(family="rigid", dof_name="Tx"), rec(family="rigid", dof_name="Ty")]
        if p == "zern":
            if math.isnan(opts["mode"]):
                raise DesignError("macos:design:System:zernMode", "vary(...,'zern'): supply 'mode', N.")
            return [rec(family="zern", mode=opts["mode"])]
        if p in ("conic", "asphere"):
            r = rec(family="surface")
            warnings.warn(DesignWarning("macos:design:System:noChannel", sprintf(
                "vary(%d,'%s'): surface param has no Phase 7 sensitivity channel yet; sensitivities() skips "
                "it (FD-from-scratch pending).", float(elt), param)))
            return [r]
        raise DesignError("macos:design:System:param", sprintf(
            "vary: unrecognised param '%s' (expected Rx/Ry/Rz/Tx/Ty/Tz, despace/tilt/decenter, zern, "
            "conic/asphere).", param))
