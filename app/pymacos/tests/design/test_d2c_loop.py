"""D2c test 6: the core's bookkeeping, with no engine: oi_solve's loop (`gn_loop`) on made-up residual functions."""
import numpy as np
import pytest

from pymacos.design.lm import Ev, qmean
from pymacos.design.oi import solve as S
from pymacos.design.oi.solve import gn_loop


class Counting:
    """A residual function wrapped to count its calls."""

    def __init__(self, f, rq=None):
        self.f, self.rq, self.n = f, rq, 0

    def __call__(self, u):
        self.n += 1
        r = np.asarray(self.f(u), float)
        return Ev(r, qmean(r) if self.rq is None else self.rq(u, r), None)


def linear(n=6):
    rng = np.random.RandomState(7)
    A = np.eye(n) * 3.0 + 0.3 * rng.randn(n, n)
    ustar = np.linspace(1.0, 2.0, n)
    b = A @ ustar
    return (lambda u: A @ u - b), ustar


def test_constants_are_the_matlabs():
    """Each constant of oi_solve.m, with its line (see the table in solve.py)."""
    o = S.LM_OPTIONS
    assert (o.lam0, o.du_fd, o.ntry, o.radius, o.lam_down, o.lam_min, o.lam_up, o.reuse) == (
        1e-3, 1e-2, 8, 30.0, 3.0, 1e-7, 8.0, 3)                       # lines 83, 111, 116, 125, 129, 127
    assert (o.stall_after, o.stall_rel, o.dj_rel, o.dj_abs, o.solver) == (2, 1e-3, 1e-6, 1e-12, "solve")   # 146, 109


def test_linear_problem_solved_in_one_accepted_iteration():
    f, ustar = linear()
    g = Counting(f)
    u, best, h = gn_loop(g, 6, 1)
    assert h["iters"] == 1 and h["accepted"] == 1
    assert np.max(np.abs(u - ustar)) < 1e-8 * np.max(np.abs(ustar))
    # three accepted steps on the one Jacobian: the damping went 1e-3 -> 1e-3/27 (a step that divides by 2 gives 1.25e-4)
    assert h["lam"] == pytest.approx(1e-3 / 27, rel=1e-12)
    assert len(h["tries"]) == 3 and all(t["accepted"] for t in h["tries"])
    # the calls: the start, a Jacobian (one a variable), the tries
    assert g.n == 1 + 6 + len(h["tries"])


def test_residual_calls_of_an_iteration():
    f, _ = linear(4)
    g = Counting(f)
    _, _, h = gn_loop(g, 4, 1)
    assert g.n == 1 + 4 + len(h["tries"])
    # a start given by the caller is not evaluated again
    g2 = Counting(f)
    st = g2(np.zeros(4))
    n0 = g2.n
    gn_loop(g2, 4, 1, start=st)
    assert g2.n - n0 == 4 + 3


def test_a_function_that_always_gets_worse():
    g = Counting(lambda u: 1.0 + 3.0 * np.sum(u ** 2) * np.ones(5))
    u, best, h = gn_loop(g, 3, 4)
    assert h["accepted"] == 0 and h["iters"] == 1 and h["stop"] == "no_step"
    assert len(h["tries"]) == 8
    assert h["lam"] == pytest.approx(1e-3 * 8 ** 8, rel=1e-12)
    assert np.array_equal(u, np.zeros(3))
    assert g.n == 1 + 3 + 8
    assert list(h["rms_path"]) == [h["rms0"], h["rms0"]]


def test_the_third_stopping_rule_fires_at_the_third_iteration():
    """oi_solve.m line 146: from iteration 3, stop when rq fell by less than 1e-3 of itself.  The cubic converges
    linearly (the whole residual keeps falling: every step accepted); its merit rq = 1000 + e^2 falls by less than
    1e-3 of itself at each iteration, so the rule alone ends the solve, and not before iteration 3 (it > 2)."""
    f = lambda u: (u[0] - 1.0) ** 3 * np.ones(2)
    g = Counting(f, rq=lambda u, r: 1000.0 + float(r[0]) ** 2)
    _, _, h = gn_loop(g, 1, 10)
    assert h["stop"] == "stall" and h["iters"] == 3 and h["accepted"] == 3
    # the control: the same function with the merit falling by whole percent runs to the cap
    g = Counting(f)
    _, _, h = gn_loop(g, 1, 4)
    assert h["stop"] == "cap" and h["iters"] == 4


def test_target_rule():
    f, _ = linear(3)
    g = Counting(f)
    _, best, h = gn_loop(g, 3, 5, target=1e9)           # reached at once: one iteration
    assert h["stop"] == "target" and h["iters"] == 1
    g = Counting(f)
    _, _, h = gn_loop(g, 3, 5, target=-1.0)
    assert h["stop"] != "target"


def test_trust_radius_clips_the_step():
    """line 116: a step longer than 30 in scaled units is clipped to 30."""
    g = Counting(lambda u: 1e6 * (u - 1000.0))
    u, _, h = gn_loop(g, 1, 1)
    assert h["tries"][0]["step"] == pytest.approx(30.0, rel=1e-12)
