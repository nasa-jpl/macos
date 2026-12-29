"""The exit-pupil anchor after its denominator was fixed (2026-12-28), three tests.

The anchor is the crossing of two chief rays 1e-5 rad apart (`fex_cross_`).  Its denominator was `1 - b^2` (b the dot
product of the two directions) until 2026-12-28 and is `sin2_(d1, d2)` = |d1 x d2|^2 since: for rays that close the
first keeps five of sixteen digits and the second about ten (each component of the cross product is a difference of two
products, good to one unit in the last place of a number of order 1, so the relative error is about 1e-16 over the
angle; the two directions as the engine gives them are no better known than that).

1. `sin2_` against the exact |d1 x d2|^2 of the same inputs, for pairs in a general orientation, and the reason it
   exists (no engine).
2. The anchor is stable: one unit in the last place of every field angle moves it by less than 1e-9 m (the old form: by
   more than 1e-7 m).
3. One iteration of the solver, free-running (no anchors replayed from MATLAB's log), reproduces MATLAB's merit, the
   count of residual calls and the accepted count in all seven stored cases.  The replay tests (`test_d2c_one.py`) stay
   the proof that the solver is MATLAB's line for line."""
import math
from fractions import Fraction

import numpy as np
import pytest

from d5_cases import measure, strict
from pymacos.design import session
from pymacos.design.oi import score as score_mod
from pymacos.design.oi import solve
from pymacos.design.oi.geometry import sin2_
from pymacos.design.telescope.mlinalg import dot3, norm3
from test_d2b_common import deck_txt, parts, stored
from test_d2c_common import SOLVER_STAGE, RUNS, STAGES, P_of, has_one, one, rel, replay, solve_args, tol


def _pair(t, k):
    """Two unit vectors the angle t apart (rad) in a general orientation (no zero component), pair number k: a direction
    u and the direction a rotation by t about an axis across it gives; each is normalized after it is built, as the
    callers of sin2_ normalize theirs."""
    rng = np.random.default_rng(1000 + k)
    u = rng.normal(size=3)
    u = u / np.linalg.norm(u)
    a = np.cross(u, rng.normal(size=3))
    a = a / np.linalg.norm(a)
    v = u * math.cos(t) + np.cross(a, u) * math.sin(t)
    return u, v / np.linalg.norm(v)


def _exact_sin2(d1, d2):
    """|d1 x d2|^2 of the two vectors AS STORED, in exact rational arithmetic (a Fraction)."""
    x, y = [Fraction(float(v)) for v in d1], [Fraction(float(v)) for v in d2]
    c = (x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0])
    return c[0] * c[0] + c[1] * c[1] + c[2] * c[2]


def test_sin2_is_the_squared_cross_product_and_one_minus_b_squared_is_not():
    """sin2_ against the exact value of |d1 x d2|^2 for the same stored inputs, five pairs in a general orientation at each
    of six angles: the relative error is below 8e-16 over the angle (each cross-product component is a difference of two
    products of size up to 1, each good to 1.1e-16).  A wrong index in any of the three components fails this (with one
    vector along an axis two components are zero and it would not).  Then the reason the function exists: at the angle
    the stored designs have at the exit (3.9e-6 rad) `1 - b*b` is wrong by more than 1e-7 relative in at least one
    pair, a thousand times the bound above.  Parallel vectors give exactly 0 when their products are exact."""
    worst_old = 0.0
    for t in (1e-7, 3.9e-6, 1e-5, 1e-3, 0.3, 1.2):
        for k in range(5):
            a, b = _pair(t, k)
            assert np.all(a != 0) and np.all(b != 0)
            want = _exact_sin2(a, b)
            got = sin2_(a, b)
            err = abs(Fraction(float(got)) - want) / want
            assert float(err) < 8e-16 / t + 4e-16, (t, k, float(got), float(want), float(err))
            assert abs(float(want) - math.sin(t) ** 2) / math.sin(t) ** 2 < 1e-15 / t + 1e-15      # the pair is t apart
            if t == 3.9e-6:
                old = 1.0 - dot3(a, b) * dot3(a, b)
                worst_old = max(worst_old, float(abs(Fraction(float(old)) - want) / want))
    assert worst_old > 1e-7, worst_old
    d = np.array([0.0, 0.5, 0.75])                      # products exact in binary: the cross product is exactly 0
    assert sin2_(d, d) == 0.0
    assert sin2_(d, 2.0 * d) == 0.0


def _fex_old(p1, d1, p2, d2):
    """score.fex_cross_ as it was until 2026-12-28: the denominator `1 - b*b`, the rest unchanged."""
    d1 = d1 / norm3(d1)
    d2 = d2 / norm3(d2)
    w0 = p1 - p2
    b = dot3(d1, d2)
    den = 1 - (b * b)
    if abs(den) < 1e-14:
        return p1 - 1e3 * d1
    s1 = (b * dot3(d2, w0) - dot3(d1, w0)) / den
    s2 = (dot3(d2, w0) - b * dot3(d1, w0)) / den
    return 0.5 * ((p1 + d1 * s1) + (p2 + d2 * s2))


def _shared_anchor(txt, G, fields, fex=None):
    """The shared anchor of oi_score(anchor='center'): the value fex_cross_ returns (the call is made once), computed by
    `fex` (a replacement for score.fex_cross_) when given."""
    got = []
    base = fex or score_mod.fex_cross_

    def cap(*a):
        got.append(np.array(base(*a), float))
        return got[-1]
    saved = score_mod.fex_cross_
    score_mod.fex_cross_ = cap
    try:
        score_mod.oi_score(txt, G, fields, anchor="center")
    finally:
        score_mod.fex_cross_ = saved
    assert len(got) == 1
    return got[0]


@pytest.mark.needs_macos
@pytest.mark.parametrize("stage,old_moves", [("s1", False), ("s2", True)])
def test_shared_anchor_moves_little_for_a_last_place_of_the_fields(stage, old_moves):
    """The shared anchor of d2c's stored stage, for the stored fields and for every field angle raised by 1, 2, 4 and 8
    units in its last place (math.nextafter).  The anchor moves by less than 1e-9 m each time (the largest is 1e-12 m or
    less: the move is the physical one of a field angle changing by 1e-15 degree).  With the OLD denominator (`1 - b*b`,
    `_fex_old`) it moves by more than 1e-7 m in at least one of the four at stage 2, because b changes by one unit in its
    last place and 1 - b*b keeps five of sixteen digits (measured 2e-5 m).  That is asserted only at stage 2 and only on
    a machine whose rays are MATLAB's: whether b crosses a rounding boundary for these four steps depends on the last
    bits of the rays (at stage 1 it does not: the old form also moves 1e-12 m or less there, so the stage-1 case shows
    that the new form is stable and does NOT tell the two forms apart)."""
    session.macos(256)
    S = stored("d2c", stage)
    txt = deck_txt("d2c", stage)
    F = np.array(parts("d2c", stage)["solve_fields"], float)
    nx = np.vectorize(lambda x: math.nextafter(x, math.inf))
    a0, o0 = _shared_anchor(txt, S.G, F), _shared_anchor(txt, S.G, F, _fex_old)
    new, old = [], []
    Fp = F
    for k in range(1, 9):
        Fp = nx(Fp)
        if k in (1, 2, 4, 8):
            assert np.all(Fp > F)
            new.append(np.linalg.norm(_shared_anchor(txt, S.G, Fp) - a0))
            old.append(np.linalg.norm(_shared_anchor(txt, S.G, Fp, _fex_old) - o0))
    print("\nd2c %s: anchor moved by 1, 2, 4, 8 last places of every field angle: sin2_ %s m, 1 - b*b %s m" % (
        stage, ["%.2e" % x for x in new], ["%.2e" % x for x in old]))
    assert max(new) < 1e-9, new
    if old_moves and strict():
        assert max(old) > 1e-7, old


CASES = [(r, s) for r in RUNS for s in STAGES if has_one(r, s)]


@pytest.mark.needs_macos
@pytest.mark.slow
@pytest.mark.parametrize("case", CASES, ids=lambda c: "%s-%s" % (c[1], c[0]))
def test_free_running_one_iteration_is_matlabs(case):
    """ONE iteration of oi_solve from the stored entry state, the anchors Python's own: the merit after the iteration equals
    one.hist.rms_path(2) (strict machine: 2e-9 relative, ten times the largest of the seven cases measured on 2026-12-28,
    1.7e-10, rounded up to one digit; another machine: 2e-3, ten times the worst of an Apple-silicon Mac on 2026-12-28,
    2.0e-4 at d2c stage 3, where the solve amplifies the rays' last-bit differences: a weak check there, as the replay's
    numbers after the solve are), the count of residual calls and the accepted count are MATLAB's.  Until 2026-12-28 this could not be asked: the anchor's `1 - b^2` made the iteration differ by up
    to 16 % between two codes whose rays were identical."""
    session.macos(256)
    run, stage = case
    o = one(run, stage)
    R = replay(run, stage)
    P = P_of(run)
    P["gn_iters"] = 1
    n = [0]
    base = solve.residual_

    def count(*a, **k):
        n[0] += 1
        return base(*a, **k)
    solve.residual_ = count
    try:
        X1, hist = solve.oi_solve(o["Xe"], P, SOLVER_STAGE[stage], quiet=True, **solve_args(run, stage))
    finally:
        solve.residual_ = base
    want = float(o["hist"]["rms_path"][1])
    got = float(hist["rms_path"][1])
    b = tol(2e-9, 2e-3)
    d = rel(got, want, "free_one.rms_path[1]", b)
    assert n[0] == len(R["calls"]), (n[0], len(R["calls"]))
    assert int(hist["accepted"]) == int(o["hist"]["accepted"]), (hist["accepted"], o["hist"]["accepted"])
    assert d <= b, (got, want, d)
