"""D1c test 1 and the lm half of test 8: the damped Gauss-Newton core on problems with a known answer (no engine).

MATLAB constants (the MATLAB solver it was ported from, not in this repository): damping start 1e-3 and FD step 1e-2 (line 107), tries 8 (136), accepted
lam = max(lam/3, 1e-7) (164), rejected lam = 8*lam (168), chord reuse 3 (166), trust radius 30 (142, 155),
fit raise 4 (148) at most 24 (147), stall 1e-3 from the 3rd iteration (191)."""
from dataclasses import replace

import numpy as np
import pytest

from pymacos.design.lm import Ev, LMOptions, lm_solve, qmean

X0 = np.array([-1.2, 1.0])


def rosen(u):
    x = X0 + u
    r = np.array([10 * (x[1] - x[0] ** 2), 1 - x[0]])
    return Ev(r, qmean(r), None)


def check_damping(hist):
    """MATLAB's damping law, with the constants written out (not read from the options under test): every rejected try
    multiplies lam by 8 (line 168), every accepted one divides by 3 with a floor of 1e-7 (line 164).  Returns the
    list of the tries that break it."""
    bad = []
    for t in hist["tries"]:
        want = t["lam_used"] * 8 if not t["accepted"] else max(t["lam_used"] / 3, 1e-7)
        if abs(t["lam_out"] - want) > 1e-15 * abs(want):
            bad.append(t)
    return bad


def test_linear_least_squares_one_step_is_exact():
    rng = np.random.default_rng(3)
    A = rng.normal(size=(12, 3))
    b = rng.normal(size=12)
    ustar = np.linalg.lstsq(A, b, rcond=None)[0]
    f = lambda u: Ev(A @ u - b, 0.0, None)
    o = replace(LMOptions(), lam0=1e-13, reuse=1)    # reuse=1: the iteration ends at its first accepted step
    u, best, h = lm_solve(f, 3, 1, o)
    t0 = h["tries"][0]
    assert len(h["tries"]) == 1 and t0["accepted"] and t0["k"] == 1       # the FIRST step, not the point after three
    assert t0["step"] == pytest.approx(np.linalg.norm(ustar), rel=1e-9)
    assert np.max(np.abs(u - ustar)) < 1e-9                                # u is the first step: the solution
    assert np.linalg.norm(A @ u - b) <= np.linalg.norm(A @ ustar - b) * (1 + 1e-12)
    assert np.max(np.abs(u)) > 0.1                  # it moved: the answer is not the start
    # with the MATLAB reuse (3) the later steps of the chord change nothing: the first step already was the answer
    u3, _, h3 = lm_solve(f, 3, 1, replace(LMOptions(), lam0=1e-13))
    assert h3["tries"][0]["step"] == pytest.approx(t0["step"], rel=1e-12) and h3["tries"][0]["k"] == 1


def test_rosenbrock_converges_and_damping_follows_matlab():
    o = replace(LMOptions(), stall_rel=0.0)          # the stall rule is tested on its own below
    u, best, h = lm_solve(rosen, 2, 300, o)
    assert np.max(np.abs(X0 + u - 1.0)) < 1e-6
    tr = h["tries"]
    rej = [i for i, t in enumerate(tr) if not t["accepted"]]
    acc = [i for i, t in enumerate(tr) if t["accepted"] and t["lam_used"] / 3 > 1e-7]
    assert rej and acc
    i = rej[0]
    assert tr[i]["lam_out"] == pytest.approx(8 * tr[i]["lam_used"], rel=1e-14)       # the MATLAB solver:168
    j = acc[0]
    assert tr[j]["lam_out"] == pytest.approx(tr[j]["lam_used"] / 3, rel=1e-14)       # the MATLAB solver:164
    # a rejection followed by an acceptance, in that order, at the start of the history
    assert not tr[0]["accepted"] and tr[1]["accepted"] and tr[1]["lam_in"] == tr[0]["lam_out"]
    assert check_damping(h) == []


def test_stop_cap():
    u, b, h = lm_solve(rosen, 2, 2, LMOptions())
    assert h["stop"] == "cap" and h["iters"] == 2


def test_stop_target():
    u, b, h = lm_solve(rosen, 2, 100, LMOptions(), target=1.0)
    assert h["stop"] == "target" and h["rms"] <= 1.0 and h["iters"] < 100
    assert h["rms_path"][-2] > 1.0


def test_stop_stall():
    # r = c + eps*u: every step is clipped to the radius and buys 30*eps of c: a relative gain far below 1e-3
    c, eps = 1e3, 1e-6
    f = lambda u: Ev(np.array([c + eps * u[0]]), c + eps * u[0], None)
    u, b, h = lm_solve(f, 1, 50, LMOptions())
    assert h["stop"] == "stall" and h["iters"] == 3          # the rule reads from the third iteration (line 191)
    assert h["rms_path"][-2] - h["rms_path"][-1] < 1e-3 * h["rms_path"][-1]


def test_stall_reads_the_whole_merit_when_asked():
    # the human merit rq stays flat while the residual falls: without merit_stall the rule fires, with it it does not
    def f(u):
        r = np.array([100.0 + u[0], 100.0 + u[1]])
        return Ev(r, 5.0, None)
    _, _, h0 = lm_solve(f, 2, 12, LMOptions())
    assert h0["stop"] == "stall" and h0["iters"] == 3
    _, _, h1 = lm_solve(f, 2, 12, LMOptions(), merit_stall=True)
    assert h1["iters"] > 3 and h1["stop"] != "stall" or h1["stop"] == "no_step"


def test_stop_no_step():
    f = lambda u: Ev(np.array([1.0 + u[0] ** 2]), 1.0 + u[0] ** 2, None)
    u, b, h = lm_solve(f, 1, 10, LMOptions())
    assert h["stop"] == "no_step" and h["accepted"] == 0 and h["iters"] == 1
    assert len(h["tries"]) == 8 and not any(t["accepted"] for t in h["tries"])      # the MATLAB solver:136
    assert h["lam"] == pytest.approx(1e-3 * 8 ** 8, rel=1e-12)
    assert np.all(u == 0)


def test_trust_clip_and_fit():
    f = lambda u: Ev(np.array([100.0 + u[0]]), 100.0 + u[0], None)         # J = 1: the Gauss-Newton step is -100/(1+lam)
    _, _, hc = lm_solve(f, 1, 1, LMOptions(), trust="clip")
    t = hc["tries"][0]
    assert t["step"] == pytest.approx(30.0, abs=1e-12) and t["lam_used"] == t["lam_in"] == 1e-3   # clipped, lam unchanged
    _, _, hf = lm_solve(f, 1, 1, LMOptions(), trust="fit")
    t = hf["tries"][0]
    assert t["lam_used"] == pytest.approx(1e-3 * 4 ** 6, rel=1e-12)          # raised by 4 until the step fits (line 148)
    assert t["step"] <= 30.0 and 100 / (1 + t["lam_used"] / 4) > 30.0        # the last raise before it fitted would not
    assert t["step"] == pytest.approx(100 / (1 + t["lam_used"]), rel=1e-12)  # a fitted step is not clipped


def test_jacobian_is_reused_for_three_accepted_steps():
    calls = []

    def f(u):
        calls.append(1)
        r = np.array([100.0 + u[0], 100.0 + u[1]])
        return Ev(r, qmean(r), None)
    _, _, h = lm_solve(f, 2, 1, LMOptions())
    assert h["accepted"] == 1
    assert [t["accepted"] for t in h["tries"]] == [True, True, True]
    assert len(calls) == 1 + 2 + 3                       # the start, one column per variable, three steps (line 166)
    calls.clear()
    _, _, h = lm_solve(f, 2, 2, LMOptions())
    assert len(calls) == 1 + 2 * (2 + 3)                 # a fresh Jacobian in the second iteration
    calls.clear()
    lm_solve(f, 2, 1, replace(LMOptions(), reuse=2))
    assert len(calls) == 1 + 2 + 2                       # the count bites: another reuse gives another number


def test_a_rejection_after_an_acceptance_ends_the_chord():
    # Rosenbrock's tries 1..: find an iteration with an acceptance followed by a rejection; no try follows it
    _, _, h = lm_solve(rosen, 2, 40, replace(LMOptions(), stall_rel=0.0))
    by_it = {}
    for t in h["tries"]:
        by_it.setdefault(t["it"], []).append(t["accepted"])
    seen = False
    for it, a in by_it.items():
        for i in range(1, len(a)):
            if a[i - 1] and not a[i]:
                assert i == len(a) - 1                   # the MATLAB solver:169: break after the first rejection once ok
                seen = True
    assert seen


# ---- test 8 (lm half): the deliberate breaks --------------------------------------------------------------------
@pytest.mark.parametrize("bad", [dict(lam_up=1 / 8, lam_down=1 / 3),          # the sign of the update reversed
                                 dict(lam_up=4.0),                               # a wrong factor
                                 dict(lam_down=2.0)])
def test_8_a_changed_damping_update_fails_the_damping_assertion(bad):
    o = replace(LMOptions(), stall_rel=0.0, **bad)
    _, _, h = lm_solve(rosen, 2, 60, o)
    assert check_damping(h) != []                         # the assertion of test_rosenbrock bites
    with pytest.raises(AssertionError):
        tr = h["tries"]
        i = [k for k, t in enumerate(tr) if not t["accepted"]][0]
        assert tr[i]["lam_out"] == pytest.approx(8 * tr[i]["lam_used"], rel=1e-14)
        j = [k for k, t in enumerate(tr) if t["accepted"] and t["lam_used"] / 3 > 1e-7][0]
        assert tr[j]["lam_out"] == pytest.approx(tr[j]["lam_used"] / 3, rel=1e-14)


# ---- the constants of the MATLAB solver, one by one -----------------------------------------------------------------------
def test_fit_cap_is_24_raises():
    """the MATLAB solver:147 `for kt = 1:24`: with a step that cannot fit the radius in 24 raises of lam by 4, lam is raised
    exactly 24 times (1e-3 * 4**24) and the step is then clipped to 30.  r = 5e13 + u: J = (1 ulp of 5e13)/1e-2, a
    gain so large that even 4**24 * 1e-3 = 2.8e11 of damping leaves the step at about 230."""
    f = lambda u: Ev(np.array([5e13 + u[0]]), 1.0, None)
    _, _, h = lm_solve(f, 1, 1, LMOptions(), trust="fit")
    t = h["tries"][0]
    assert t["lam_in"] == 1e-3 and t["lam_used"] == pytest.approx(1e-3 * 4.0 ** 24, rel=1e-12)
    assert t["step"] == pytest.approx(30.0, abs=1e-9)                       # what is left is clipped
    # not vacuous: another cap gives another lam
    _, _, h23 = lm_solve(f, 1, 1, replace(LMOptions(), fit_tries=23), trust="fit")
    assert h23["tries"][0]["lam_used"] == pytest.approx(1e-3 * 4.0 ** 23, rel=1e-12)


def _stall_run(gain_per_step, iters=6):
    """A residual r = 1e4 + u0 (clipped steps of 30, one accepted step an iteration with reuse=1) and a merit rq = 1000 -
    gain_per_step/30 * (-u0): the merit falls by `gain_per_step` an iteration."""
    g = gain_per_step / 30.0
    f = lambda u: Ev(np.array([1e4 + u[0]]), 1000.0 + g * u[0], None)
    return lm_solve(f, 1, iters, replace(LMOptions(), reuse=1))[2]


def test_stall_threshold_is_1e_minus_3_of_the_merit():
    """the MATLAB solver:191 (from the third iteration: a fall below 1e-3 of the new merit stops).  The merit falls by
    `gain` an iteration from 1000: at iteration 3 the new merit is 1000 - 3 gain, and the threshold gain < 1e-3 (1000 -
    3 gain) is gain < 0.99701; the two runs sit at 0.9960 (below) and 1.0020 (above)."""
    below = _stall_run(0.9960)
    assert below["stop"] == "stall" and below["iters"] == 3
    above = _stall_run(1.0020)
    assert above["stop"] == "cap" and above["iters"] == 6
    assert above["rms_path"][2] - above["rms_path"][3] == pytest.approx(1.0020, rel=1e-9)
    # the rule is not on before iteration 3 (line 191, it > 2): a tiny gain at iterations 1 and 2 does not stop
    assert _stall_run(0.5, iters=2)["stop"] == "cap"


def test_fd_step_is_1e_minus_2_in_the_scaled_space():
    """the MATLAB solver:107 du_fd = 1e-2: after the start, the next evaluations are at 0.01 along each axis in turn."""
    calls = []

    def f(u):
        calls.append(np.array(u, float))
        r = np.array([100.0 + u[0], 100.0 + 2 * u[1]])
        return Ev(r, qmean(r), None)
    lm_solve(f, 2, 1, LMOptions())
    assert np.array_equal(calls[0], [0.0, 0.0])
    assert np.array_equal(calls[1], [1e-2, 0.0]) and np.array_equal(calls[2], [0.0, 1e-2])
    calls.clear()
    lm_solve(f, 2, 1, replace(LMOptions(), du_fd=2e-2))
    assert np.array_equal(calls[1], [2e-2, 0.0])                       # the constant is the option, and it is read


def _first_step(a, b, rho, lam=1e-3):
    """The first step of the loop on r = rho + a*u0 (row 0) and rho1 + b*u1 (row 1) with J = diag(a, b) and the damping
    floor of the MATLAB solver:134 written out: dJ = max(diag(J'J), 1e-6 max(diag(J'J)) + 1e-12); du = -(J'J + lam diag(dJ)) \\
    J'r.  Returns the norm of du and what the loop's first try reports."""
    J = np.diag([a, b])
    r = np.array([rho[0], rho[1]])
    dJ = np.diag(J.T @ J).copy()
    dJ = np.maximum(dJ, 1e-6 * np.max(dJ) + 1e-12)
    du = -np.linalg.solve(J.T @ J + lam * np.diag(dJ), J.T @ r)
    f = lambda u: Ev(np.array([rho[0] + a * u[0], rho[1] + b * u[1]]), 1.0, None)
    h = lm_solve(f, 2, 1, replace(LMOptions(), reuse=1))[2]
    return float(np.linalg.norm(du)), h["tries"][0]["step"], du


def test_dJ_floor_relative_1e_minus_6_and_absolute_1e_minus_12():
    # relative part: columns of norm 1 and 1e-5: diag(J'J) = [1, 1e-10], floor 1e-6 + 1e-12 > 1e-10
    want, got, du = _first_step(1.0, 1e-5, [1e-3, 1e-6])
    assert got == pytest.approx(want, rel=1e-6) and abs(du[1]) > 1e-3
    no_floor = replace(LMOptions(), dj_rel=0.0, dj_abs=0.0)
    f = lambda u: Ev(np.array([1e-3 + u[0], 1e-6 + 1e-5 * u[1]]), 1.0, None)
    h = lm_solve(f, 2, 1, replace(no_floor, reuse=1))[2]
    assert abs(h["tries"][0]["step"] - want) > 0.05 * want                    # without the floor the step is another
    # absolute part: columns of norm 1e-8 and 1e-9: the floor is 1e-6 * 1e-16 + 1e-12, the absolute term
    want, got, du = _first_step(1e-8, 1e-9, [1e-7, 1e-8])
    assert got == pytest.approx(want, rel=1e-6)
    f = lambda u: Ev(np.array([1e-7 + 1e-8 * u[0], 1e-8 + 1e-9 * u[1]]), 1.0, None)
    h = lm_solve(f, 2, 1, replace(LMOptions(), dj_abs=0.0, reuse=1))[2]
    assert abs(h["tries"][0]["step"] - want) > 0.05 * want


# ---- item 9: the normal equations by Cholesky ---------------------------------------------------------------------------
def test_cholesky_option_solves_the_same_normal_equations():
    from pymacos.design.lm import _step
    rng = np.random.default_rng(5)
    J = rng.normal(size=(9, 4))
    r = rng.normal(size=9)
    JTJ = J.T @ J
    dJ = np.diag(JTJ).copy()
    a = _step(JTJ, dJ, J.T @ r, 1e-3, "solve")
    b = _step(JTJ, dJ, J.T @ r, 1e-3, "cholesky")
    assert np.max(np.abs(a - b)) < 1e-12 * np.max(np.abs(a)) * 1e3 and np.linalg.norm(a) > 0
    A = JTJ + 1e-3 * np.diag(dJ)
    assert np.max(np.abs(A @ -b - J.T @ r)) < 1e-10 * np.linalg.norm(J.T @ r)
    # an indefinite matrix is not positive definite: Cholesky fails and the LU answer is returned (MATLAB's fallback)
    M = np.array([[1.0, 2.0], [2.0, 1.0]])
    c = _step(M, np.zeros(2), np.array([1.0, 1.0]), 0.0, "cholesky")
    assert np.allclose(c, -np.linalg.solve(M, [1.0, 1.0]))
    with pytest.raises(ValueError, match="solver"):
        _step(JTJ, dJ, J.T @ r, 1e-3, "qr")


def test_cholesky_option_reaches_the_same_answer_on_rosenbrock():
    o = replace(LMOptions(), stall_rel=0.0)
    u, _, h = lm_solve(rosen, 2, 300, o)
    uc, _, hc = lm_solve(rosen, 2, 300, replace(o, solver="cholesky"))
    assert np.max(np.abs(X0 + uc - 1.0)) < 1e-6 and np.max(np.abs(uc - u)) < 1e-6
    assert LMOptions().solver == "solve"                                      # LU stays the default
