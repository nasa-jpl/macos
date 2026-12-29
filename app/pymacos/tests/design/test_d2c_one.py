"""D2c test 5, the replay: ONE iteration of oi_solve (P.gn_iters = 1) from the stored entry state of every stage,
with MATLAB's logged exit-pupil anchors given to the score in call order, against MATLAB's log of the same iteration
(`REF.(run).(stage)` of ref/d2/d2_replay.mat, see export_d2_replay.m).

Why a replay: it is the proof that the Python solver is MATLAB's line for line, whatever the anchors do.  The exit-pupil
anchor (`fex_cross_`) is the crossing of two chiefs 1e-5 rad apart.  Until 2026-12-28 its denominator `1 - b^2` was formed
from a dot product b within 1e-11 of 1 (five of sixteen digits kept), so its last place decided the anchor to tens of
micrometers, and the solver's finite-difference Jacobian turned that into differences after one iteration (up to 16 % in
d2a s3) that no port could remove; the replay of MATLAB's own anchors was then the only way to compare the iterations.
Since 2026-12-28 the denominator is |d1 x d2|^2 (`sin2_`), the anchors of the two codes agree to 1.6e-11 m at the worst
(measured on Linux, 2026-12-28) and a free-running iteration agrees with MATLAB's (`test_d2_anchor.py`).  The replay
stays: with MATLAB's anchors given in call order the first three assertions (the same calls, the same first residual
vector, the same Jacobian) are the proof of the port; the later ones follow the conditioning of the linear solve.
BEFORE the solve (the first residual, the Jacobian's calls, the merit at the start) the replay is an identity on a machine whose rays are MATLAB's (`strict()`; measured 0 and 3e-16): the bound there is
1e-13, and that is where a return to a less exact arithmetic is caught.  On another machine the bounds are 10 times the
Mac's worst (2026-12-28), rounded up to one digit (ray noise); the first residual is compared in two parts, its last row
(the exit-direction error, an arccosine near 1) and the others.  AFTER the solve the numbers differ by the solver's own
conditioning: it amplifies a last-bit difference by about 1e10 an iteration and its normal equations (`J.T @ J`,
`J.T @ r`, the solve) are numpy's, not reproduced.  On a strict machine the bounds are those the file had before the
Mac was measured; on another machine they are 10 times the Mac's worst, rounded up to one digit.  What holds the
solver's logic is the same on every machine: the calls and their counts, `lam` (1e-12 relative), the iteration and
accepted counts, the variable names.

Each is one Jacobian (a residual evaluation a variable) and a few tries: slow.  Run ONE AT A TIME:
  -k "replay and s3-d2c"."""
import numpy as np
import pytest

from pymacos.design import session
from pymacos.design.oi import solve
from d5_cases import measure
from test_d2c_common import (Anchors, RUNS, SOLVER_STAGE, STAGES, P_of, bad_diffs, below, design_diffs, has_one, one,
                             offset_of, rel, replay, solve_args, tol)

pytestmark = [pytest.mark.needs_macos, pytest.mark.slow]

CASES = [(r, s) for r in RUNS for s in STAGES if has_one(r, s)]

class _B:
    """The bounds of this machine, made inside the test (`strict()` starts a child engine: not at import).
    BEFORE the solve: an identity on a strict machine (measured 0, 0, 0, 3e-16 on Linux, 2026-12-28), 1e-13; on another
    machine 10 times the Apple-silicon Mac's worst of 2026-12-28, rounded up to one digit (ray noise): the first residual
    1e-9 for its rows but the last (the bound they had; the Mac passes at 1.5e-10) and 4e-6 for the last (the exit-direction error: Python 0, MATLAB 0.0171), Jacobian rq
    8e-10 and norm 5e-10, the merit at the start 1e-10 (its old bound); the Jacobian's u was 0 on the Mac and keeps 1e-12.
    AFTER the solve: the solve amplifies last-bit differences (about 1e10 an iteration) and its normal equations are
    numpy's.  Strict machine: the bounds this file had before the Mac was measured.  Another machine: 10 times the Mac's
    worst (tries u 1.4e-3 -> 2e-2; rq, norm, rms 2.6e-4 -> 3e-3; the design 3.8e-4 -> 4e-3; `fpa_refit` 3.2e-2 -> 0.4)."""

    def __init__(self):
        self.r0 = tol(1e-13, 1e-9)   # the bound these rows had before; the Mac's worst is 1.5e-10
        self.r0_exit = tol(1e-13, 4e-6)
        self.ju = tol(1e-13, 1e-12)
        self.jq = tol(1e-13, 8e-10)
        self.jn = tol(1e-13, 5e-10)
        self.p0 = tol(1e-13, 1e-10)
        self.tu = tol(1e-3, 2e-2)
        self.tq = tol(1e-4, 3e-3)
        self.design = tol(1e-2, 4e-3)
        self.fpa_refit = tol(1e-2, 0.4)


@pytest.fixture(scope="module", autouse=True)
def engine():
    return session.macos(256)


def mx(a, b):
    return float(np.max(np.abs(np.asarray(a, float) - np.asarray(b, float))))


@pytest.mark.parametrize("case", CASES, ids=lambda c: "%s-%s" % (c[1], c[0]))
def test_replay_one_iteration(case):
    run, stage = case
    o = one(run, stage)
    R = replay(run, stage)
    B = _B()
    P = P_of(run)
    P["gn_iters"] = 1
    rec = []
    base = solve.residual_
    A = Anchors(R["anchors"])

    def res(u, *a, **kw):
        r, Xc, rq = base(u, *a, **kw)
        rec.append(dict(u=np.array(u, float), rq=float(rq), nr=int(np.size(r)), norm=float(np.linalg.norm(r)),
                        n_anchor=A.n, r=np.array(r, float) if not rec else None))
        return r, Xc, rq

    solve.residual_ = res
    try:
        with A:
            X1, hist = solve.oi_solve(o["Xe"], P, SOLVER_STAGE[stage], quiet=True, **solve_args(run, stage))
    finally:
        solve.residual_ = base
    calls = R["calls"]
    nv = len(hist["vars"])
    H = R["hist"]
    n = min(len(rec), len(calls))
    # --- measured maxima
    jac = range(1, min(n, 1 + nv))
    tri = range(1 + nv, n)
    def worst(ks, key_p, key_m, relative):
        w = 0.0
        for k in ks:
            a, b = rec[k][key_p], float(calls[k][key_m])
            w = max(w, abs(a - b) / abs(b) if relative else abs(a - b))
        return w
    r0 = np.asarray(calls[0]["r"], float).ravel()
    # the first residual in two parts: oi_solve appends the exit-direction row LAST when the stage pins the exit direction
    # (P.exit_dir set and a non-zero offset: solve.py residual_), and an arccosine next to 1 is where another machine's
    # ray noise shows (Python 0, MATLAB 0.0171 on the Mac); the other rows are compared on their own
    has_exit = P.get("exit_dir") is not None and np.size(P["exit_dir"]) > 0 and abs(offset_of(stage, P)) > 1e-12
    r0p = np.asarray(rec[0]["r"], float).ravel()
    if r0p.size == r0.size:
        nb = r0.size - int(has_exit)
        d_r0 = mx(r0p[:nb], r0[:nb]) / float(np.max(np.abs(r0))) if nb else 0.0
        d_r0x = mx(r0p[nb:], r0[nb:]) / float(np.max(np.abs(r0))) if has_exit else 0.0
    else:
        d_r0 = d_r0x = np.inf
    d_ju = max([mx(rec[k]["u"], np.atleast_1d(calls[k]["u"])) for k in jac] + [0.0])
    d_jq, d_jn = worst(jac, "rq", "rq", True), worst(jac, "norm", "norm_r", True)
    d_tu = max([mx(rec[k]["u"], np.atleast_1d(calls[k]["u"])) / max(1.0, float(np.linalg.norm(
        np.atleast_1d(np.asarray(calls[k]["u"], float))))) for k in tri] + [0.0])
    d_tq, d_tn = worst(tri, "rq", "rq", True), worst(tri, "norm", "norm_r", True)
    path, hp = np.asarray(hist["rms_path"], float), np.asarray(H["rms_path"], float)
    d_p0, d_p1 = rel(path[0], hp[0]), rel(path[1], hp[1])
    d_rms = rel(hist["rms"], H["rms"])
    # the measuring mode: every compared array of the replay, as MATLAB's against Python's
    cat = lambda f, ks: np.concatenate([np.atleast_1d(np.asarray(f(k), float)).ravel() for k in ks] or [np.zeros(0)])
    nb = r0.size - int(has_exit)
    measure("replay.first_residual", r0p[:nb], r0[:nb], "other", B.r0)
    if has_exit:
        measure("replay.first_residual_exit_row", r0p[nb:], r0[nb:], "deg", B.r0_exit)
    measure("replay.jacobian.u", cat(lambda k: rec[k]["u"], jac), cat(lambda k: calls[k]["u"], jac), "other", B.ju)
    measure("replay.jacobian.rq", cat(lambda k: rec[k]["rq"], jac), cat(lambda k: calls[k]["rq"], jac), "other", B.jq)
    measure("replay.jacobian.norm", cat(lambda k: rec[k]["norm"], jac), cat(lambda k: calls[k]["norm_r"], jac), "other",
            B.jn)
    measure("replay.tries.u", cat(lambda k: rec[k]["u"], tri), cat(lambda k: calls[k]["u"], tri), "other", B.tu)
    measure("replay.tries.rq", cat(lambda k: rec[k]["rq"], tri), cat(lambda k: calls[k]["rq"], tri), "other", B.tq)
    measure("replay.tries.norm", cat(lambda k: rec[k]["norm"], tri), cat(lambda k: calls[k]["norm_r"], tri), "other",
            B.tq)
    measure("replay.rms_path[0]", path[0], hp[0], "other", B.p0)
    measure("replay.rms_path[1]", path[1], hp[1], "other", B.tq)
    measure("replay.rms", hist["rms"], H["rms"], "other", B.tq)
    d = design_diffs(X1, R["X1"], B.design, label="replay.design.", tols={"fpa_refit": B.fpa_refit})
    d = {k: v for k, v in d.items() if k not in ("name", "z_m1", "spacings", "EPD_m", "WL_m", "sampling")}
    print("\n%s %s: calls %d (MATLAB %d), anchors used %d of %d, own anchor differs from MATLAB's by up to %.2e m" % (
        run, stage, len(rec), len(calls), A.n, R["anchors"].shape[1], A.dmax))
    print("   first residual %.2e (of its largest element); Jacobian: u %.2e, rq %.2e, norm %.2e; tries: u %.2e, "
          "rq %.2e, norm %.2e" % (d_r0, d_ju, d_jq, d_jn, d_tu, d_tq, d_tn))
    print("   rms_path %s (MATLAB %s): [%.1e, %.1e], rms %.1e; lam %.6g (%.6g), accepted %d (%d)" % (
        path, hp, d_p0, d_p1, d_rms, hist["lam"], float(H["lam"]), hist["accepted"], int(H["accepted"])))
    print("   design (relative to the largest stored element): " + ", ".join(
        "%s %.1e" % (k, v[0]) for k, v in d.items() if v[0] > 0))
    for t in hist["tries"]:
        print("   try it %d k %d: lam %.3e step %.4g%s qmean %.6g rq %.6g %s" % (
            t["it"], t["k"], t["lam"], t["step"], " (clipped)" if t["clipped"] else "", t["qmean"], t["rq"],
            "accepted" if t["accepted"] else "rejected"))
    # --- the proof of the port
    assert len(rec) == len(calls)
    assert [c["nr"] for c in rec] == [int(c["nr"]) for c in calls]
    assert [c["n_anchor"] for c in rec] == [int(c["n_anchor"]) for c in calls]
    assert A.n == R["anchors"].shape[1]
    assert below(d_r0, B.r0) and below(d_r0x, B.r0_exit)
    assert below(d_ju, B.ju) and below(d_jq, B.jq) and below(d_jn, B.jn)
    # --- after the linear solve: one bound for every machine (see the top of the file)
    assert below(d_tu, B.tu) and below(d_tq, B.tq) and below(d_tn, B.tq)
    assert path.shape == hp.shape == (2,) and below(d_p0, B.p0)
    assert below(d_p1, B.tq) and below(d_rms, B.tq)
    assert int(hist["iters"]) == int(H["iters"]) and int(hist["accepted"]) == int(H["accepted"])
    assert rel(hist["lam"], float(H["lam"]), "replay.lam", 1e-12) < 1e-12
    assert list(hist["vars"]) == [str(v) for v in np.atleast_1d(H["vars"])]
    assert not bad_diffs(d), bad_diffs(d)
