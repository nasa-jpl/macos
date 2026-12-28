"""Shared pieces of the D2a tests (no test in this file): where the two stored MATLAB runs are, the overrides that
made them, the state the MATLAB driver gave `oi_close` at each stage, and the comparison of a closure with the
stored state."""
import copy
import os

import numpy as np

from d5_cases import measure, measuring, strict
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


# ---- the two machines (d5_cases.strict(), README.md "the two machines") -------------------------------------------------
# A comparison with a number MATLAB stored goes through `measure` (PYDESIGN_MEASURE=file.csv writes one line per
# compared array and the run does not stop at a number) and holds `tol(strict bound, other-machine bound)`.
def tol(strict_bound, other_bound=None):
    """The bound for this machine: `strict_bound` where the engine's rays are MATLAB's to the last bit
    (d5_cases.strict()), else `other_bound` (the strict bound where none is given: asks the machine nothing)."""
    if other_bound is None:
        return strict_bound
    return strict_bound if strict() else other_bound


# The rule of the measuring mode, in these helpers only: in EVERY mode a shape mismatch, a NaN-place mismatch (both come
# back as inf), a count, a name, a flag and any entry whose bound is 0 are asserted; only a FINITE numeric difference above
# a bound greater than 0 is let through when measuring (it is recorded by `measure` instead).
def _let_through(d, bound):
    return measuring() and bound > 0 and bool(np.isfinite(d))


def passes(d, bound):
    """A compared number is within its bound (<=); in the measuring mode also a finite number above a bound > 0."""
    return bool(d <= bound) or _let_through(d, bound)


def below(d, bound):
    """As `passes` with a strict comparison (<)."""
    return bool(d < bound) or _let_through(d, bound)


def bad_entries(d):
    """The entries (difference, bound, ...) of a dict of comparisons that do not pass (see `passes`)."""
    return {k: v for k, v in d.items() if not passes(v[0], v[1])}


def _pair(a, b):
    """(a, b) as flat float arrays without the places where both are NaN, or None when the shapes differ or the NaN
    places do (a structure mismatch)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.shape != b.shape or not np.array_equal(np.isnan(a), np.isnan(b)):
        return None
    k = ~np.isnan(b)
    return a[k], b[k]


def close_rel(label, a, b, rtol, atol_zero=0.0, bound=None):
    """Every |a - b| <= rtol * |b| (where b is 0: <= atol_zero); recorded by `measure`.  A shape or NaN-place mismatch
    is False in every mode; when measuring, an element with a bound above 0 is let through if finite."""
    p = _pair(a, b)
    if p is None:
        return False
    a, b = p
    measure(label, a, b, None, bound)
    tv = np.where(b == 0, atol_zero, rtol * np.abs(b))
    diff = np.abs(a - b)
    ok = diff <= tv
    if measuring():
        ok = ok | ((tv > 0) & np.isfinite(diff))
    return bool(np.all(ok))


def _num(t):
    try:
        return float(t)
    except ValueError:
        return None


def deck_numbers(txt, ref):
    """The numeric tokens of two deck texts that `design_checks.compare_decks` compares, in order, as two arrays (python,
    stored): line by line, comment lines left out, the text right of the first `=`, tokens that read as numbers in both."""
    a, b = [], []
    for x, y in zip(txt.splitlines(), ref.splitlines()):
        if y.lstrip().startswith("%"):
            continue
        vx, vy = (x.partition("=")[2], y.partition("=")[2]) if "=" in y else (x, y)
        tx, ty = vx.split(), vy.split()
        if len(tx) != len(ty):
            continue
        for p, q in zip(tx, ty):
            fp, fq = _num(p), _num(q)
            if fp is not None and fq is not None:
                a.append(fp)
                b.append(fq)
    return np.array(a), np.array(b)


def deck_diffs(txt, ref, label="deck", except_keys=(), record=True):
    """`compare_decks` of a deck text with a stored one at relative 1e-12 (the structure: line count, keywords, text
    tokens, token counts, always exactly).  `record` (the comparison with MATLAB's stored deck, not a deliberate break):
    every numeric token is recorded by `measure`, and in the measuring mode a number does not fail (the structure does)."""
    from design_checks import compare_decks
    if record and measuring():
        a, b = deck_numbers(txt, ref)
        measure(label, a, b, "other", None)
        return compare_decks(txt, ref, rtol=np.inf, atol_zero=np.inf, except_keys=except_keys)
    return compare_decks(txt, ref, rtol=tol(1e-12), except_keys=except_keys)


def maxabs(label, a, b, kind=None, bound=None, record=True):
    """Largest |a - b|; inf for a shape or NaN-place mismatch (before anything is recorded); recorded by `measure`
    (record=False for the deliberate-break tests, which compare on purpose with a wrong answer)."""
    p = _pair(a, b)
    if p is None:
        return float("inf")
    if record:
        measure(label, p[0], p[1], kind, bound)
    return float(np.max(np.abs(p[0] - p[1]))) if p[0].size else 0.0


def maxrel(label, a, b, kind=None, bound=None, record=True):
    """Largest |a - b| / |b| (elementwise); as `maxabs` for a mismatch and for recording."""
    p = _pair(a, b)
    if p is None:
        return float("inf")
    if record:
        measure(label, p[0], p[1], kind, bound)
    return float(np.max(np.abs(p[0] - p[1]) / np.abs(p[1]))) if p[0].size else 0.0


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


def closure_diffs(S, X, offset, P=None, record=True):
    """Close X (oi_close at `offset`, then oi_apply_fpa as close_refit_ does) and compare with the stored stage S.
    Returns {quantity: (largest difference, tolerance, unit)}.  Tolerances (the spec's): radii relative 1e-9;
    positions (stopC, fpa Vpt) 1e-9 m; directions (fpa psi) 1e-9; stop_semi_m 1e-9 m; EFL_m, BFD_m and
    plate_um_per_amin relative 1e-9; petzval 1e-9 per metre (it is a sum near 0 in a Petzval-flat stage, so an
    absolute tolerance).  `record` False for a test that compares with a wrong answer on purpose."""
    P = S.P if P is None else P
    Xc, G, fo = oi_close(X, P, offset_deg=offset)
    fpa = oi_apply_fpa(Xc)
    G["fpa"] = fpa
    st = S.X
    t = tol(1e-9)
    rel = lambda n, a, b, k=None: maxrel("closure." + n, a, b, k, t, record)
    ab = lambda n, a, b, k=None: maxabs("closure." + n, a, b, k, t, record)
    d = {
        "X.R": (rel("X.R", Xc["R"], st["R"]), t, "relative"),
        "X.stopC": (ab("X.stopC_m", Xc["stopC"], st["stopC"]), t, "m"),
        "X.fpa.Vpt": (ab("X.fpa.Vpt_m", fpa["Vpt"], st["fpa"]["Vpt"]), t, "m"),
        "X.fpa.psi": (ab("X.fpa.psi", fpa["psi"], st["fpa"]["psi"]), t, "unit vector"),
        "G.stopC": (ab("G.stopC_m", G["stopC"], S.G["stopC"]), t, "m"),
        "G.z_m1": (ab("G.z_m1", G["z_m1"], S.G["z_m1"]), t, "m"),
        "G.fpa.Vpt": (ab("G.fpa.Vpt_m", G["fpa"]["Vpt"], S.G["fpa"]["Vpt"]), t, "m"),
        "G.fpa.psi": (ab("G.fpa.psi", G["fpa"]["psi"], S.G["fpa"]["psi"]), t, "unit vector"),
        "G.EPD_m": (ab("G.EPD_m", G["EPD_m"], S.G["EPD_m"]), t, "m"),
        "fo.EFL_m": (rel("fo.EFL_m", fo["EFL_m"], S.fo["EFL_m"]), t, "relative"),
        "fo.BFD_m": (rel("fo.BFD_m", fo["BFD_m"], S.fo["BFD_m"]), t, "relative"),
        "fo.petzval": (ab("fo.petzval", fo["petzval"], S.fo["petzval"]), t, "1/m"),
        "fo.R": (rel("fo.R", fo["R"], S.fo["R"]), t, "relative"),
        "fo.stop_semi_m": (ab("fo.stop_semi_m", fo["stop_semi_m"], S.fo["stop_semi_m"]), t, "m"),
        "fo.plate_um_per_amin": (rel("fo.plate_um_per_amin", fo["plate_um_per_amin"], S.fo["plate_um_per_amin"]), t,
                                 "relative"),
    }
    return d


def failures(d):
    """The entries of a closure_diffs result that exceed their tolerance (or are NaN)."""
    return {k: v for k, v in d.items() if not (v[0] <= v[1])}


def within(d):
    """No entry exceeds its tolerance (see `passes` for the measuring mode)."""
    return not bad_entries(d)
