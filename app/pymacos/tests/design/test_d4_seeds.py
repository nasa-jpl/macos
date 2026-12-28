"""Step D4: seidel_seed, seidel_seed_nflip and tma_layout against MATLAB's stored answers (ref/d4/d4_ref.mat), and
against closed forms that do not come from MATLAB's numbers."""
import math
import os

import numpy as np
import pytest
import scipy.io

from pymacos.design.errors import DesignError
from pymacos.design.seeds import seidel_seed, seidel_seed_nflip, tma_layout

REFDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref", "d4")


def _ref():
    return scipy.io.loadmat(os.path.join(REFDIR, "d4_ref.mat"), squeeze_me=True, struct_as_record=False)["REF"]


REF = _ref()


def _rel(a, b):
    """Relative difference of the arrays a, b to the stored b (exact when b is 0)."""
    a = np.atleast_1d(np.asarray(a, float))
    b = np.atleast_1d(np.asarray(b, float))
    if a.shape != b.shape:
        return math.inf
    d = np.abs(a - b)
    return float(np.max(np.where(b == 0, d, d / np.where(b == 0, 1, np.abs(b))))) if d.size else 0.0


def _has_err(s):
    return np.size(s.err) > 0


def _call_seed(s, R=None):
    R = np.atleast_1d(s.R) if R is None else R
    t = np.atleast_1d(s.t)
    if s.t is not None and np.size(s.t) == 0:
        t = np.zeros(0)
    if not s.convex_given:
        return seidel_seed(R, t, s.D)
    return seidel_seed(R, t, s.D, np.atleast_1d(s.convex).astype(bool), stop=int(s.stop))


def compare_seed(s, R=None):
    """Differences (list of text) between seidel_seed on case s (optionally with radii R) and MATLAB's answer."""
    K, tf, EFL, S = _call_seed(s, R)
    return seed_diffs(s, K, tf, EFL, S)


def seed_diffs(s, K, tf, EFL, S):
    """The comparison of 5.1 for one case: a NaN is a difference (the test is `not (d <= tol)`)."""
    N = np.size(s.R)
    tol = 1e-10 if N <= 3 else 1e-8
    out = []
    for name, a, b in (("K", K, s.K), ("t_focus", tf, s.t_focus), ("EFL", EFL, s.EFL)):
        if not (_rel(a, b) <= tol):
            out.append(f"{name}: {a} vs {b}")
    for name in ("SI", "SII", "SIII", "SIV"):
        a, b = S[name], getattr(s, name)
        if not (abs(a - b) <= 1e-9 * abs(b) + 1e-13):
            out.append(f"{name}: {a} vs {b}")
    return out


SEED_OK = [s for s in REF.seed if not _has_err(s)]
SEED_ERR = [s for s in REF.seed if _has_err(s)]


@pytest.mark.parametrize("s", SEED_OK, ids=[s.name for s in SEED_OK])
def test_d4_seed_matches_matlab(s):
    assert compare_seed(s) == []


@pytest.mark.parametrize("s", SEED_ERR, ids=[s.name for s in SEED_ERR])
def test_d4_seed_errors_match_matlab(s):
    with pytest.raises(DesignError) as e:
        _call_seed(s)
    assert e.value.identifier == s.err


def _nflip_call(s):
    R, t = np.atleast_1d(s.R), np.atleast_1d(s.t)
    if not s.convex_given:
        return seidel_seed_nflip(R, t, s.D)
    return seidel_seed_nflip(R, t, s.D, np.atleast_1d(s.convex).astype(bool))


NF_OK = [s for s in REF.nflip if not _has_err(s)]
NF_ERR = [s for s in REF.nflip if _has_err(s)]


@pytest.mark.parametrize("s", NF_OK, ids=[s.name for s in NF_OK])
def test_d4_nflip_matches_matlab(s):
    K, tf, EFL = _nflip_call(s)
    tol = 1e-10 if np.size(s.R) <= 3 else 1e-8
    assert _rel(K, s.K) <= tol
    assert _rel(tf, s.t_focus) <= tol
    assert _rel(EFL, s.EFL) <= tol


@pytest.mark.parametrize("s", NF_ERR, ids=[s.name for s in NF_ERR])
def test_d4_nflip_errors_match_matlab(s):
    with pytest.raises(DesignError) as e:
        _nflip_call(s)
    assert e.value.identifier == s.err


# ---------------------------------------------------------------- tma_layout
def _tma_kwargs(s):
    names = np.atleast_1d(s.opt_names)
    vals = np.atleast_1d(s.opt_values)
    kw = {}
    for nm, v in zip(names, vals):
        kw[str(nm)] = v if isinstance(v, str) else (bool(v) if nm == "telecentric" else float(v))
    return kw


def _tma_call(s):
    return tma_layout(s.D, s.primary_fnum, s.system_fnum, **_tma_kwargs(s))


TMA_OK = [s for s in REF.tma if not _has_err(s)]
TMA_ERR = [s for s in REF.tma if _has_err(s)]


@pytest.mark.parametrize("s", TMA_OK, ids=[s.name for s in TMA_OK])
def test_d4_tma_matches_matlab(s):
    R, t, info = _tma_call(s)
    tele = bool(s.info.telecentric)
    tol = 1e-9 if tele else 1e-12
    assert _rel(R, s.R) <= tol
    assert _rel(t, s.t) <= tol
    assert info["stop"] == s.info.stop
    assert info["telecentric"] is tele
    for name in s.info._fieldnames:
        if name in ("stop", "telecentric"):
            continue
        a, b = info[name], getattr(s.info, name)
        if name == "chief_exit_slope" and tele:
            assert abs(a - b) <= 1e-8, (name, a, b)
        elif name == "exit_pupil_from_m3" and tele:
            assert (math.isinf(a) and math.isinf(b)) or (abs(a) > 1e6 and abs(b) > 1e6), (name, a, b)
        else:
            assert _rel(a, b) <= tol, (name, a, b)


@pytest.mark.parametrize("s", TMA_ERR, ids=[s.name for s in TMA_ERR])
def test_d4_tma_errors_match_matlab(s):
    with pytest.raises(DesignError) as e:
        _tma_call(s)
    assert e.value.identifier == s.err


# ------------------------------------------------- 5.2 checks from closed forms
def test_d4_single_concave_mirror_is_a_paraboloid():
    K, tf, EFL, _ = seidel_seed(3.0, np.zeros(0), 1.0, np.array([False]))
    assert abs(K[0] + 1) < 1e-12
    assert abs(tf - 1.5) < 1e-12 and abs(EFL - 1.5) < 1e-12


@pytest.mark.parametrize("f,m,beta", [(8.0, 4.0, 0.125), (57.6, 10.4, 0.271)])
def test_d4_ritchey_chretien_closed_forms(f, m, beta):
    f1 = f / m
    R1 = 2 * f1
    s2 = f1 * (1 + beta) / (m + 1)
    sep = f1 * (m - beta) / (m + 1)
    R2 = 2 * f * (1 + beta) / (m ** 2 - 1)
    K, tf, EFL, _ = seidel_seed([R1, R2], [sep], 1.0, np.array([False, True]))
    K1 = -1 - 2 * (1 + beta) / (m ** 2 * (m - beta))
    K2 = -((m + 1) / (m - 1)) ** 2 - 2 * m * (m + 1) / ((m - beta) * (m - 1) ** 3)
    assert np.max(np.abs(K - np.array([K1, K2]))) < 1e-9
    assert abs(tf - m * s2) < 1e-9
    assert abs(EFL - f) < 1e-9


def test_d4_three_mirror_first_order_and_the_old_form_fails():
    R = [0.700, 0.125, 0.152]
    t = [0.140, 0.076]
    D = 0.070
    fth = [R[0] / 2, -R[1] / 2, R[2] / 2]
    y, u = D / 2, 0.0
    for k in range(3):
        u = u - y / fth[k]
        if k < 2:
            y = y + t[k] * u
    tf_exact, efl_exact = -y / u, -(D / 2) / u
    K, tf, EFL, _ = seidel_seed(R, t, D)
    assert abs(tf - tf_exact) <= 1e-9 * abs(tf_exact)
    assert abs(EFL - efl_exact) <= 1e-9 * abs(efl_exact)
    assert np.all(np.isfinite(K)) and np.max(np.abs(K)) < 100
    _, tf_old, _ = seidel_seed_nflip(R, t, D)
    assert tf_old < 0


@pytest.mark.parametrize("m2", [2.5, 3.5, 5.0, 8.0])
def test_d4_telecentric_korsch_stop_at_m2(m2):
    D = 0.330 / 1.8
    R, t, i = tma_layout(D, 1.0, 1.8, secondary_mag=m2, int_focus_m=-0.125 * D, telecentric=True, stop='M2')
    assert abs(i["chief_exit_slope"]) < 1e-9
    assert abs(t[1] - R[2] / 2) < 1e-9
    assert i["m3_z"] < i["int_focus_z"]
    assert np.all(R > 0) and np.all(t > 0)


# ---------------------------------------------------------- 5.3 and 5.4
def test_d4_seed_comparison_sees_a_changed_radius():
    s = next(x for x in SEED_OK if x.name == "korsch_f8")
    assert compare_seed(s) == []
    R = np.atleast_1d(s.R).astype(float).copy()
    R[0] *= 1 + 1e-6
    assert compare_seed(s, R) != []


def test_d4_seed_comparison_sees_a_nan():
    s = next(x for x in SEED_OK if x.name == "korsch_f8")
    K, tf, EFL, S = _call_seed(s)
    assert seed_diffs(s, K, tf, EFL, S) == []
    assert seed_diffs(s, K, math.nan, EFL, S) != []
    Kn = K.copy()
    Kn[1] = math.nan
    assert seed_diffs(s, Kn, tf, EFL, S) != []
    assert seed_diffs(s, K, tf, EFL, dict(S, SII=math.nan)) != []


def test_d4_refusals():
    with pytest.raises(ValueError) as e:
        seidel_seed([8, 2, 4], [3, 4.5], 0.0)
    assert not isinstance(e.value, DesignError)
    with pytest.raises(ValueError) as e:
        tma_layout(1.0, 2.0, 8.0, stop='M3')
    assert not isinstance(e.value, DesignError)


# ---------------------------------------------- the chief ray of the stop mirror (item: stop is really used)
def _geometry(R, t, convex):
    """Fixed-frame geometry written out here: direction n of the light reaching mirror k, n' after it, signed
    curvature c, vertex step dz (the same model as the MATLAB comments describe)."""
    N = len(R)
    n = [(-1.0) ** k for k in range(N)]
    npr = [-v for v in n]
    c = [-n[k] / R[k] * (-1.0 if convex[k] else 1.0) for k in range(N)]
    dz = [-n[k] * t[k] for k in range(N - 1)] + [0.0]
    return n, npr, c, dz


def _heights(c, dz, n, npr, y, u, upto):
    """Paraxial heights at mirrors 1..upto of a ray (y, u) at mirror 1."""
    hs = []
    for k in range(upto):
        hs.append(y)
        up = (n[k] * u - y * c[k] * (npr[k] - n[k])) / npr[k]
        y = y + dz[k] * up
        u = up
    return hs


@pytest.mark.parametrize("name,stops", [("korsch_f8", (2, 3)), ("four", (2, 3, 4))])
def test_d4_chief_height_puts_the_chief_on_the_stop_mirror(name, stops):
    from pymacos.design.seeds import chief_height_
    s = next(x for x in SEED_OK if x.name == name)
    R, t = [float(v) for v in np.atleast_1d(s.R)], [float(v) for v in np.atleast_1d(s.t)]
    convex = [bool(k % 2) for k in range(len(R))]
    n, npr, c, dz = _geometry(R, t, convex)
    th = 0.05 * math.pi / 180
    for st in stops:
        yb1 = chief_height_(np.array(c), np.array(dz), np.array(n), np.array(npr), th, st)
        h = _heights(c, dz, n, npr, yb1, th, st)
        assert abs(h[st - 1]) <= 1e-12 * s.D, (name, st, h)
    h1 = _heights(c, dz, n, npr, chief_height_(np.array(c), np.array(dz), np.array(n), np.array(npr), th, 1), th, 2)
    assert abs(h1[1]) > 1e-6 * s.D            # the height for stop 1 does not put the chief on mirror 2
