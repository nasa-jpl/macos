"""D2c test 5, the replay: ONE iteration of oi_solve (P.gn_iters = 1) from the stored entry state of every stage,
with MATLAB's logged exit-pupil anchors given to the score in call order, against MATLAB's log of the same iteration
(`REF.(run).(stage)` of ref/d2/d2_replay.mat, see export_d2_replay.m).

Why a replay: the exit-pupil anchor (`fex_cross_`) is the crossing of two chiefs 1e-5 rad apart; its `1 - b^2` is
formed from a dot product b within 1e-11 of 1, so its last place decides the anchor to tens of micrometres, and the
solver's finite-difference Jacobian turns that into differences after one iteration (up to 16 % in d2a s3) that no
port can remove.  With MATLAB's anchors the Python iteration IS MATLAB's: the first three assertions (the same
calls, the same first residual vector, the same Jacobian) are the proof of the port; the later ones follow the
conditioning of the linear solve and are the lead's tolerances from the measurement of all seven cases.

Each is one Jacobian (a residual evaluation a variable) and a few tries: slow.  Run ONE AT A TIME:
  -k "replay and s3-d2c"."""
import numpy as np
import pytest

from pymacos.design import session
from pymacos.design.oi import solve
from test_d2c_common import (Anchors, RUNS, SOLVER_STAGE, STAGES, P_of, bad_diffs, design_diffs, has_one, one, rel,
                             replay, solve_args)

pytestmark = [pytest.mark.needs_macos, pytest.mark.slow]

CASES = [(r, s) for r in RUNS for s in STAGES if has_one(r, s)]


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
    d_r0 = mx(rec[0]["r"], r0) / float(np.max(np.abs(r0))) if rec[0]["r"].size == r0.size else np.inf
    d_ju = max([mx(rec[k]["u"], np.atleast_1d(calls[k]["u"])) for k in jac] + [0.0])
    d_jq, d_jn = worst(jac, "rq", "rq", True), worst(jac, "norm", "norm_r", True)
    d_tu = max([mx(rec[k]["u"], np.atleast_1d(calls[k]["u"])) / max(1.0, float(np.linalg.norm(
        np.atleast_1d(np.asarray(calls[k]["u"], float))))) for k in tri] + [0.0])
    d_tq, d_tn = worst(tri, "rq", "rq", True), worst(tri, "norm", "norm_r", True)
    path, hp = np.asarray(hist["rms_path"], float), np.asarray(H["rms_path"], float)
    d_p0, d_p1 = rel(path[0], hp[0]), rel(path[1], hp[1])
    d_rms = rel(hist["rms"], H["rms"])
    d = design_diffs(X1, R["X1"], 1e-2)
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
    assert d_r0 < 1e-9
    assert d_ju < 1e-12 and d_jq < 1e-8 and d_jn < 1e-8
    # --- after the linear solve: the conditioning of the problem (the lead's tolerances)
    assert d_tu < 1e-3 and d_tq < 1e-4 and d_tn < 1e-4
    assert path.shape == hp.shape == (2,) and d_p0 < 1e-10 and d_p1 < 1e-4 and d_rms < 1e-4
    assert int(hist["iters"]) == int(H["iters"]) and int(hist["accepted"]) == int(H["accepted"])
    assert rel(hist["lam"], float(H["lam"])) < 1e-12
    assert list(hist["vars"]) == [str(v) for v in np.atleast_1d(H["vars"])]
    assert not bad_diffs(d), bad_diffs(d)
