"""Shared pieces of the D2a tests (no test in this file): where the two stored MATLAB runs are, the overrides that
made them, the state the MATLAB driver gave `oi_close` at each stage, and the comparison of a closure with the
stored state."""
import copy
import os

import numpy as np

from pymacos.design.oi.firstorder import oi_close
from pymacos.design.oi.geometry import oi_apply_fpa
from pymacos.design.oi.state import load_out

REFDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref", "d2")
STAGES = ("s1", "s2", "s3", "s4", "s5")
RUNS = ("d2a", "d2c")

# The overrides of ref/d2/README.md (the `outdir` of both runs is left out: it is a scratch folder).
_COMMON = dict(name="t4smoke", EPD_m=0.200, Fno=2.5, box_deg=[10, 10], offset_deg=12, z_m1_m=1.0,
               spacings_m=[-0.10, 0, 1.10], seed_R1_m=15, nsolve=3, sampling=21, stages=np.arange(1, 6))
OVER = {"d2a": dict(_COMMON, tag="d2a", gn_iters=7, map_n=5),
        "d2c": dict(_COMMON, tag="d2c", gn_iters=5, map_n=3, exit_dir=[0, 0, -1])}

_CACHE = {}


def run_mat(run):
    return os.path.join(REFDIR, run, run + "_run.mat")


def deck_in(run, stage):
    return os.path.join(REFDIR, run, "%s_%s.in" % (run, stage))


def stored(run, stage):
    """The stage of a stored run (a `Stored`); read once per process.  Callers copy what they change."""
    k = (run, stage)
    if k not in _CACHE:
        _CACHE[k] = load_out(run_mat(run), stage)
    return _CACHE[k]


def driver_state(S, stage, nudge=1e-3):
    """The design and offset as the MATLAB driver gave them to oi_close at the end of a stage (close_refit_ of
    offset_imager.m: oi_close(X, P, 'offset_deg', offset) with the defaults repose_fpa and repose_stop true; offset 0
    for s1, P.offset_deg after).  X is the stored X (its `eliminate` and `stop_fixed` are the driver's at that call),
    with the eliminated radii moved by `nudge` relative so that the closure has work to do: R2 and R3 when
    eliminate = 'R2R3', R3 when 'R3'.  Returns (X, offset_deg)."""
    X = copy.deepcopy(S.X)
    X["R"] = np.array(X["R"], float)
    if X.get("eliminate") == "R2R3":
        X["R"][1:3] = X["R"][1:3] * (1 + nudge)
    else:
        X["R"][2] = X["R"][2] * (1 + nudge)
    off = 0.0 if stage == "s1" else S.P["offset_deg"]
    return X, off


def closure_diffs(S, X, offset, P=None):
    """Close X (oi_close at `offset`, then oi_apply_fpa as close_refit_ does) and compare with the stored stage S.
    Returns {quantity: (largest difference, tolerance, unit)}.  Tolerances (the spec's): radii relative 1e-9;
    positions (stopC, fpa Vpt) 1e-9 m; directions (fpa psi) 1e-9; stop_semi_m 1e-9 m; EFL_m, BFD_m and
    plate_um_per_amin relative 1e-9; petzval 1e-9 per metre (it is a sum near 0 in a Petzval-flat stage, so an
    absolute tolerance)."""
    P = S.P if P is None else P
    Xc, G, fo = oi_close(X, P, offset_deg=offset)
    fpa = oi_apply_fpa(Xc)
    G["fpa"] = fpa
    st = S.X
    rel = lambda a, b: float(np.max(np.abs(np.asarray(a, float) - np.asarray(b, float))
                                    / np.abs(np.asarray(b, float))))
    ab = lambda a, b: float(np.max(np.abs(np.asarray(a, float) - np.asarray(b, float))))
    d = {
        "X.R": (rel(Xc["R"], st["R"]), 1e-9, "relative"),
        "X.stopC": (ab(Xc["stopC"], st["stopC"]), 1e-9, "m"),
        "X.fpa.Vpt": (ab(fpa["Vpt"], st["fpa"]["Vpt"]), 1e-9, "m"),
        "X.fpa.psi": (ab(fpa["psi"], st["fpa"]["psi"]), 1e-9, "unit vector"),
        "G.stopC": (ab(G["stopC"], S.G["stopC"]), 1e-9, "m"),
        "G.z_m1": (ab(G["z_m1"], S.G["z_m1"]), 1e-9, "m"),
        "G.fpa.Vpt": (ab(G["fpa"]["Vpt"], S.G["fpa"]["Vpt"]), 1e-9, "m"),
        "G.fpa.psi": (ab(G["fpa"]["psi"], S.G["fpa"]["psi"]), 1e-9, "unit vector"),
        "G.EPD_m": (ab(G["EPD_m"], S.G["EPD_m"]), 1e-9, "m"),
        "fo.EFL_m": (rel(fo["EFL_m"], S.fo["EFL_m"]), 1e-9, "relative"),
        "fo.BFD_m": (rel(fo["BFD_m"], S.fo["BFD_m"]), 1e-9, "relative"),
        "fo.petzval": (ab(fo["petzval"], S.fo["petzval"]), 1e-9, "1/m"),
        "fo.R": (rel(fo["R"], S.fo["R"]), 1e-9, "relative"),
        "fo.stop_semi_m": (ab(fo["stop_semi_m"], S.fo["stop_semi_m"]), 1e-9, "m"),
        "fo.plate_um_per_amin": (rel(fo["plate_um_per_amin"], S.fo["plate_um_per_amin"]), 1e-9, "relative"),
    }
    return d


def failures(d):
    """The entries of a closure_diffs result that exceed their tolerance (or are NaN)."""
    return {k: v for k, v in d.items() if not (v[0] <= v[1])}
