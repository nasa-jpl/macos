"""Shared pieces of the D2c tests (no test in this file): the parameters of a stored run, the stage's entry state as the
MATLAB driver (offset_imager.m) gave it to oi_solve, the stored one-iteration answers (`REF.(run).one.(stage)`), and
the comparison of two designs."""
import copy
import os

import numpy as np

from pymacos.design.oi.params import params
from pymacos.design.oi.run import entry_state as run_entry_state
from pymacos.design.oi.run import normalize_over, wall_check_
from pymacos.design.oi.solve import footprints_, residual_, stage_name, varspec_
from pymacos.design.oi.state import _zern
from d5_cases import measure, measuring
from test_d2a_common import (OVER, RUNS, STAGES, bad_entries, below, maxabs, maxrel, passes, stored, tol)  # noqa: F401
from test_d2b_common import ref  # noqa: F401

SOLVER_STAGE = {"s1": "S1", "s2": "fpa", "s3": "S3", "s4": "S4", "s5": "S5"}
_C = {}


def P_of(run):
    """The parameters of a stored run (the overrides of ref/d2/README.md on the defaults; `outdir` left out)."""
    k = ("P", run)
    if k not in _C:
        _C[k] = params(normalize_over(OVER[run]))
    return copy.deepcopy(_C[k])


def one(run, stage):
    """REF.(run).one.(stage): Xe (entry), X1 (returned), hist, as plain Python, the designs with their `zern` list
    made as `load_out` makes it.  KeyError for a stage that has none (d2a s1, s4, s5)."""
    o = copy.deepcopy(ref()[run]["one"][stage])
    for k in ("Xe", "X1"):
        o[k]["zern"] = [_zern(z) for z in o[k]["zern"]]
        o[k]["R"] = np.atleast_1d(o[k]["R"])
    return o


def has_one(run, stage):
    return stage in ref()[run]["one"] and "Xe" in ref()[run]["one"][stage]


def solve_args(run, stage):
    """The keyword arguments offset_imager.m gives oi_solve at this stage (offset.m lines 83, 94, 140, 154, 168)."""
    P = P_of(run)
    if stage == "s1":
        return dict(offset=0, target=P["s1_target_nm"])
    if stage in ("s4", "s5"):
        return dict(walls=lambda Xc, Gc: wall_check_(Xc, Gc, P), clear=True)
    return {}


def entry_state(run, stage):
    """The design the driver gave oi_solve at this stage, built by `pymacos.design.oi.run.entry_state` from the STORED end
    state of the stage before (OUT.s(k-1).X; for s5 OUT.s4.X).  Needs the engine (s2, s3, s5)."""
    P = P_of(run)
    prev = None if stage == "s1" else stored(run, "s%d" % (int(stage[1]) - 1)).X
    return run_entry_state(stage, P, prev)


_REPLAY = {}


def replay(run, stage):
    """REF.(run).(stage) of d2_replay.mat (MATLAB's anchors, calls, hist, X1 of one iteration), as plain Python."""
    if "R" not in _REPLAY:
        import scipy.io as sio
        from pymacos.design.oi.state import _conv
        m = sio.loadmat(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref", "d2",
                                     "d2_replay.mat"), squeeze_me=True, struct_as_record=False)
        _REPLAY["R"] = _conv(m["REF"])
    R = copy.deepcopy(_REPLAY["R"][run][stage])
    R["anchors"] = np.asarray(R["anchors"], float).reshape(3, -1)
    R["calls"] = R["calls"] if isinstance(R["calls"], list) else [R["calls"]]
    R["X1"]["zern"] = [_zern(z) for z in R["X1"]["zern"]]
    return R


class Anchors:
    """Context manager: pymacos.design.oi.score.fex_cross_ returns MATLAB's logged anchors in call order (the real function
    is called too; `dmax` is the largest difference of its result from the logged one, m; `n` the anchors used).  Since
    2026-12-28 the real function agrees with the log to rounding, so this is a check that the solver is MATLAB's line for
    line, not a repair; until then the two anchors differed by up to 50 micrometers (the denominator `1 - b^2` kept five of
    sixteen digits) and the replay was the only way to compare the solver at all."""

    def __init__(self, anchors, first_only=False):
        self.a, self.first_only, self.n, self.dmax = anchors, first_only, 0, 0.0

    def __enter__(self):
        from pymacos.design.oi import score
        self.mod, self.base = score, score.fex_cross_

        def fex(p1, d1, p2, d2):
            own = self.base(p1, d1, p2, d2)
            k = 0 if self.first_only else self.n
            a = self.a[:, k]
            self.n += 1
            self.dmax = max(self.dmax, float(np.max(np.abs(own - a))))
            return a.copy()
        score.fex_cross_ = fex
        return self

    def __exit__(self, *e):
        self.mod.fex_cross_ = self.base


def offset_of(stage, P):
    return 0.0 if stage == "s1" else P["offset_deg"]


def first_residual(run, stage, X):
    """residual_ at u = 0 from X as oi_solve calls it (the footprints and the variable list of that stage from X,
    clearance rows in S4 and S5).  Returns (r, rq, V, F)."""
    from pymacos.design.oi.geometry import oi_fieldset
    P = P_of(run)
    off = offset_of(stage, P)
    sn = SOLVER_STAGE[stage]
    F = oi_fieldset(P, off, P["nsolve"])
    h = footprints_(X, P, off)
    V = varspec_(sn, X, P, h, P["lambda_m"])
    walls = (lambda Xc, Gc: wall_check_(Xc, Gc, P)) if stage in ("s4", "s5") else None
    r, _Xc, rq = residual_(np.zeros(len(V)), V, X, P, off, F, walls, 0, stage in ("s4", "s5"))
    return r, rq, V, F


def rel(a, b, label=None, bound=None):
    """|a - b| / |b|; recorded by `measure` when a `label` is given (a comparison with MATLAB's number)."""
    if label is not None:
        measure(label, a, b, "other", bound)
    return abs(a - b) / abs(b)


def arr_rel_max(a, b, label=None, bound=None):
    """Largest |a - b| over the largest |b| (absolute when b is all zero); inf if the shapes differ; recorded by `measure`
    when a `label` is given."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.shape != b.shape or not np.array_equal(np.isnan(a), np.isnan(b)):
        return np.inf
    k = ~np.isnan(b)
    a, b = a[k], b[k]
    if label is not None:
        measure(label, a, b, "other", bound)
    m = float(np.max(np.abs(b))) if b.size else 0.0
    d = float(np.max(np.abs(a - b))) if b.size else 0.0
    return d / m if m > 0 else d


def design_diffs(Xa, Xb, tol_rel, tol_abs_m=None, label=None, tols=None):
    """{field: (difference, tolerance)} between a built design Xa and the stored one Xb: every numeric field (R, K,
    asph, yde, ade, z_m1, spacings, fpa_refit, EPD_m, WL_m, sampling, the focal plane's Vpt and psi, the Zernike
    modes, coefficients and lMon) to tol_rel of the largest stored element (absolute where that is zero); stopC and
    the focal plane's Vpt to tol_abs_m in m when it is given; the strings and `stop_fixed` equal.  `tols` {field: bound}
    replaces tol_rel for those fields.  With a `label` ("what.") every compared array is recorded by `measure` (the
    comparison with MATLAB's design); a test that breaks a design on purpose gives none."""
    out = {}
    tols = tols or {}
    L = (lambda n: label + n) if label else (lambda n: None)
    for k in ("R", "K", "asph", "yde", "ade", "z_m1", "spacings", "stopC", "fpa_refit", "EPD_m", "WL_m", "sampling"):
        tol = tols.get(k, tol_rel)
        if tol_abs_m is not None and k == "stopC":
            if label:
                measure(L(k + "_m"), Xa[k], Xb[k], "m", tol_abs_m)
            d = maxabs(None, Xa[k], Xb[k], record=False)        # inf for a shape or NaN-place mismatch
            out[k] = (d, tol_abs_m)
            continue
        out[k] = (arr_rel_max(np.atleast_1d(Xa[k]), np.atleast_1d(Xb[k]), L(k), tol), tol)
    for k in ("Vpt", "psi"):
        a, b = np.asarray(Xa["fpa"][k], float), np.asarray(Xb["fpa"][k], float)
        if k == "Vpt" and tol_abs_m is not None:
            if label:
                measure(L("fpa.Vpt_m"), a, b, "m", tol_abs_m)
            out["fpa." + k] = (maxabs(None, a, b, record=False), tol_abs_m)   # inf for a shape or NaN-place mismatch
        else:
            out["fpa." + k] = (arr_rel_max(a, b, L("fpa." + k), tol_rel), tol_rel)
    for m in range(3):
        za, zb = Xa["zern"][m], Xb["zern"][m]
        if zb is None:
            out["zern%d" % m] = (0.0 if za is None else np.inf, 0.0)
            continue
        if za is None:
            out["zern%d" % m] = (np.inf, 0.0)
            continue
        out["zern%d.modes" % m] = (0.0 if np.array_equal(za["modes"], zb["modes"]) else np.inf, 0.0)
        out["zern%d.coef" % m] = (arr_rel_max(za["coef"], zb["coef"], L("zern%d.coef" % m), tol_rel), tol_rel)
        out["zern%d.lMon" % m] = (arr_rel_max(za["lMon"], zb["lMon"], L("zern%d.lMon" % m), tol_rel), tol_rel)
    out["eliminate"] = (0.0 if Xa.get("eliminate") == Xb.get("eliminate") else np.inf, 0.0)
    out["stop_fixed"] = (0.0 if bool(Xa.get("stop_fixed")) == bool(Xb.get("stop_fixed")) else np.inf, 0.0)
    out["name"] = (0.0 if Xa.get("name") == Xb.get("name") else np.inf, 0.0)
    return out


def bad_diffs(d):
    """The entries over their bound; in the measuring mode only a finite number over a bound above 0 is let through
    (structure: modes, names, flags, shapes and NaN places are not)."""
    return bad_entries(d)


def all_bad_diffs(d):
    """As `bad_diffs`, numbers too (the deliberate-break tests, which must see the failure whatever the mode)."""
    return {k: v for k, v in d.items() if not (v[0] <= v[1])}
