"""`pymacos.design.runners.run_met` (`runners/met.py`, `runners/met_layout.py`) against MATLAB's small record of the
end-to-end example's stage 5 (`ref/chain/s5_ref.mat`, `s5_report.txt`; made by `ref/chain/make_chain_ref.sh`: model
size 128, a 32-point ray grid, the seven-segment deck `ref/chain/e2e_pie.in`).  `ref/chain/CONTENTS.txt` lists every
variable.  Every shape below is read FROM the record.

What is compared.  The stage's inputs are the record's own: the Jacobian `ref/chain/s4_ref.mat` (the `jac` that
`run_met.m` takes), the segment frames of `e2e_pie.in`, the edge-sensor model `e2e_pieHx.m`, and, because the polygon
offset of this port is not MATLAB's (test_polygon_offset_is_not_polybuffer), MATLAB's own truss: `e2e_pie_met.in`
(`layout="preset"`) and `e2e_pie_metopt.in` (`opt_in=`).  The run is then judged on its products alone: `dedx`,
`dldx`, `dldx_opt`, `dxde`, `dxdl`, `dwde`, `dwdl`, `K`, the prior, the merit table (full, tilt and non-tilt WEM, the
floor, the singular values) and `rfd`.

Bounds.  A number goes through `d5_cases.measure` and is held to `tol(strict, other)`: on the machine that made the
record (`d5_cases.strict()` true) the strict bound is ten times the largest difference measured there, one digit up,
relative to the array's largest element (the measured value is in the comment of `STRICT_REL`), and 0 where the numbers
are EQUAL; never looser than the limit the code's own earlier check held, unless said beside the bound.  Off a strict
machine the bound is `OTHER_REL`: ten times the worst difference of one Apple-silicon Mac, 2026-12-29, one digit up (the
Mac's rays differ from MATLAB's in the last bits, which the gain amplifies), and never tighter than the strict bound.  A
number that no engine run makes (the Hx sidecar, the prior) is equal everywhere.

Two known differences from MATLAB are held by their own tests, named so: the polygon offset (not `polybuffer`) and the
Monte Carlo draws (numpy's, not `rng(1)`).  Hand tests are marked "not compared with MATLAB".

Run `PYDESIGN_MEASURE=FILE.csv` to measure on another machine: no number then fails for its size (structure, names
and counts still do), and the file lists every difference with its label."""
import math
import os
import re

import numpy as np
import pytest
import scipy.io

from d5_cases import measure, strict
from test_d2a_common import passes, tol
from where import REF
from pymacos.design import session
from pymacos.design.runners import met, met_layout as ml, run_met

CHAIN = os.path.join(REF, "chain")
DECK = os.path.join(CHAIN, "e2e_pie.in")
HX = os.path.join(CHAIN, "e2e_pieHx.m")
JAC = os.path.join(CHAIN, "s4_ref.mat")
MET_IN = os.path.join(CHAIN, "e2e_pie_met.in")
METOPT_IN = os.path.join(CHAIN, "e2e_pie_metopt.in")
RECORD = os.path.join(CHAIN, "s5_ref.mat")
REPORT = os.path.join(CHAIN, "s5_report.txt")

# the example's parameters (`app/mmacos/templates/80_end_to_end/e2e/e2e_params.m`), metres, element numbers of the deck
PARAMS = dict(hub=8, aft=9, r_extra=0.232, hole_r=0.232, fid_inset=0.025, edge_off=0.005, min_sep=0.05, nf=6,
              sig_rot=1e-10, sig_trans=1e-10, sig_edge=1e-11, sig_met=1e-12, mc=200, piston="remove")

# --------------------------------------------------------------------------------------------------- the bounds
# Each strict bound is ten times the largest |python - MATLAB| measured on the Linux machine of the record, divided by
# the array's largest |MATLAB| (a scalar: by itself), rounded up to one digit.  Labels not listed are EQUAL there
# (measured 0): dedx (every axis), X, Re, Rl, dwdx, dldx, dldx_opt, hole.r_hole.  Measured / bound:
#   dxde, K, dxdl, dwde, dwdl   1.08e-11, 8.46e-12, 8.46e-12, 1.01e-11, 1.08e-11 -> 2e-10, 9e-11, 9e-11, 2e-10, 2e-10
#                  cause: the gain is solved in another order than MATLAB's `/` (numpy's LAPACK call, not MATLAB's)
#   merits.prior, edge, prior_tilt, prior_dt   1.2e-16, 1.4e-16, 1.2e-16, 1.4e-16 -> 2e-15   (sums in another order)
#   merits.met, edge_met   6.8e-14, 4.7e-15 -> 7e-13, 5e-14       (the same, on the posterior)
#   merits.wem, wem_tilt, wem_dt   7.9e-12, 1.2e-11, 2.4e-13 -> 8e-11, 2e-10, 3e-12
#   merits.floor_frac_dt, cmp1.floor_frac_nt, cmp2.floor_frac_nt   2.5e-9, 2.5e-9, 7.9e-9 -> 3e-8, 3e-8, 8e-8
#                  cause: the floor is the small remainder of two numbers 1e4 times larger (cancellation)
#   cmp1.wem_met, cmp1.wem_all, cmp2.wem_met, cmp2.wem_all   3.5e-11, 9.7e-12, 9.2e-13, 6.1e-13 -> 4e-10, 1e-10, 1e-11, 7e-12
#   rfd 1.3e-13 -> 2e-12;  gate 3.0e-9 -> 3e-8 (two numbers of 1e-7 that differ in the 16th digit)
#   hole.r_cross, hole.margin   2.5e-16, 4.9e-15 -> 3e-15, 5e-14
#   am.src_pts, am.tgt_pts (read back from the deck)   2.2e-16, 8.8e-18 -> 3e-15, 9e-17
#   merits.mc_analytic   6.1e-15 -> 7e-14;   merits.prior_dt (projection, no engine)   1.4e-16 -> 2e-15
#   polybuffer.fiducials   4.4e-18 -> 5e-17 (the hub's ring);  polybuffer.aft_ring EQUAL
# The singular values and the condition number are compared with the digits MATLAB printed: the bound is half a unit of
# the last printed digit (measured 4.9e-14 of 5e-14 for sv_max).  `cond` is sv_max / max(sv_min, eps), as MATLAB prints it.
STRICT_REL = {
    "dxde": 2e-10, "K": 9e-11, "dxdl": 9e-11, "dwde": 2e-10, "dwdl": 2e-10,
    "merits.prior": 2e-15, "merits.edge": 2e-15, "merits.prior_tilt": 2e-15, "merits.prior_dt": 2e-15,
    "merits.met": 7e-13, "merits.edge_met": 5e-14,
    "merits.wem": 8e-11, "merits.wem_tilt": 2e-10, "merits.wem_dt": 3e-12,
    "merits.floor_frac_dt": 3e-8, "merits.cmp1.floor_frac_nt": 3e-8, "merits.cmp2.floor_frac_nt": 8e-8,
    "merits.wem_met": 4e-10, "merits.cmp1.wem_met": 4e-10, "merits.cmp1.wem_all": 1e-10,
    "merits.cmp2.wem_met": 1e-11, "merits.cmp2.wem_all": 7e-12,
    "rfd": 2e-12, "gate": 3e-8, "hole.r_cross": 3e-15, "hole.margin": 5e-14,
    "am.src_pts (deck)": 3e-15, "am.tgt_pts (deck)": 9e-17,
    "merits.mc_analytic": 7e-14, "merits.prior_dt (projection, no engine)": 2e-15,
    "polybuffer.fiducials": 5e-17,
    # `run_met` on a Python harvest (the rigid-body channel of the nine bodies only, as `run_sensitivities` makes it): the
    # harvest's Jacobian is MATLAB's to 9.6e-7 of its largest element (a harvest of a subset of the channels pokes in
    # another order than MATLAB's whole one; README of this folder), the products built on it by their amplification.
    # Measured on the Linux machine / bound: dwdx 9.6e-7 / 1e-5; dxde 1.1e-11 / 2e-10; dxdl 8.5e-12 / 9e-11;
    # dwde 9.0e-6 / 9e-5; dwdl 2.1e-5 / 3e-4; merits.prior 6.1e-9 / 7e-8; edge 2.1e-9 / 3e-8; met 1.0e-8 / 2e-7;
    # edge_met 2.3e-10 / 3e-9; wem 7.4e-8 / 8e-7; wem_tilt 1.2e-7 / 2e-6; wem_dt 1.7e-8 / 2e-7; floor_frac_dt 1.3e-5 / 2e-4;
    # rfd 1.2e-8 / 2e-7.
    "pyharvest.dwdx": 1e-5, "pyharvest.dxde": 2e-10, "pyharvest.dxdl": 9e-11, "pyharvest.dwde": 9e-5,
    "pyharvest.dwdl": 3e-4, "pyharvest.merits.prior": 7e-8, "pyharvest.merits.edge": 3e-8, "pyharvest.merits.met": 2e-7,
    "pyharvest.merits.edge_met": 3e-9, "pyharvest.merits.wem": 8e-7, "pyharvest.merits.wem_tilt": 2e-6,
    "pyharvest.merits.wem_dt": 2e-7, "pyharvest.merits.floor_frac_dt": 2e-4, "pyharvest.rfd": 2e-7,
}
# Off a strict machine: ten times the worst difference of one Apple-silicon Mac, 2026-12-29, relative to the array's
# largest element, rounded up to one digit (measured value in the comment).  Cause, all of them: the Mac's engine rays
# differ from MATLAB's in the last bits (2e-13 m); the finite differences of the gauges divide that by the step 1e-6 (dldx),
# and the gain (a solve with a condition number of 3e6) and the merits built on it amplify it further.  A label not listed
# was EQUAL on the Mac (or is no engine run's): its off-strict bound is its strict one.
OTHER_REL = {
    "dldx": 2e-8, "dldx_opt": 2e-8,                                   # 1.78e-9
    "K": 5e-6, "dxde": 1e-5, "dxdl": 5e-6, "dwde": 9e-6, "dwdl": 2e-5,       # 4.0e-7, 9.4e-7, 4.0e-7, 8.2e-7, 1.3e-6
    "merits.prior": 6e-14, "merits.edge": 8e-14,                      # 6.0e-15, 7.4e-15
    "merits.met": 5e-8, "merits.edge_met": 4e-8,                      # 4.6e-9, 3.8e-9
    "merits.prior_tilt": 3e-15,                                       # 2.4e-16
    "merits.wem": 2e-6, "merits.wem_tilt": 2e-6, "merits.wem_dt": 9e-9,      # 1.3e-7, 1.9e-7, 8.1e-10
    "merits.floor_frac_dt": 2e-6,                                     # 1.6e-7
    "merits.wem_met": 4e-7, "merits.cmp1.wem_met": 4e-7, "merits.cmp1.wem_all": 2e-6,      # 3.5e-8, 3.5e-8, 1.6e-7
    "merits.cmp1.floor_frac_nt": 2e-6,                                # 1.6e-7
    "merits.cmp2.wem_met": 3e-7, "merits.cmp2.wem_all": 2e-6, "merits.cmp2.floor_frac_nt": 4e-6,   # 2.8e-8, 1.1e-7, 3.5e-7
    "rfd": 3e-9, "merits.mc_analytic": 3e-8,                          # 2.8e-10, 2.7e-9
    "polybuffer.aft_ring": 4e-16,                                     # 3.1e-17
}
# The smallest singular value of H*sqrt(X) is zero but for rounding (the product is rank deficient: 2.0e-19 against a
# largest of 7.2e-10; the Mac printed 1.5e-19).  It is held relative to the line's LARGEST singular value, both machines:
# the worst seen is |1.454e-19 - 2.016e-19| / 7.185e-10 = 7.8e-11 (Mac), ten times, one digit up: 8e-10.
SV_MIN_OF_MAX = 8e-10
# The Python-harvest labels off a strict machine: ten times the worst of one Apple-silicon Mac, 2026-12-29 (the
# measured value beside each), one digit up, and never below the strict bound.  The cause is the same as above: the
# rays differ in the last bits there, the harvest's finite difference divides that by its step, and the gains
# amplify it.
OTHER_REL.update({
    "pyharvest.dwdx": 2e-05,                      # 1.8e-06
    "pyharvest.dxde": 1e-05,                      # 9.4e-07
    "pyharvest.dxdl": 5e-06,                      # 4.0e-07
    "pyharvest.dwde": 2e-04,                      # 1.9e-05
    "pyharvest.dwdl": 3e-04,                      # 2.2e-05
    "pyharvest.merits.prior": 8e-08,              # 7.3e-09
    "pyharvest.merits.edge": 3e-08,               # 1.4e-09
    "pyharvest.merits.met": 6e-07,                # 5.5e-08
    "pyharvest.merits.edge_met": 8e-07,           # 7.5e-08
    "pyharvest.merits.wem": 3e-06,                # 2.1e-07
    "pyharvest.merits.wem_tilt": 4e-06,           # 3.0e-07
    "pyharvest.merits.wem_dt": 2e-07,             # 3.9e-09
    "pyharvest.merits.floor_frac_dt": 2e-04,      # 1.1e-05
    "pyharvest.rfd": 2e-07,                       # 1.2e-08
})
# The polygon offset (known difference 1), measured on the record's deck: |python - MATLAB| of the six launchers of each
# segment, in metres: segment 1 8.1e-9, 2 2.1e-7, 3 5.2e-8, 4 1.2e-7, 7 1.8e-7 (the NEAR group, largest 2.05e-7) and
# segments 5 and 6 7.23e-5 and 7.24e-5 (the FAR group: the start vertex of the buffered polygon is one arc-length shift
# away); ten times, one digit up: 3e-6 and 8e-4 (the same on every machine: the engine's part is 1e-13; the one Apple-
# silicon Mac of 2026-12-29 measured the same numbers).  The far group is held to 1e-4 m, the limit the check this code
# came with held ("segment launchers within 1e-4 m"): the measured 7.24e-5 is inside it, so the smaller of the two.
NEAR_SEGMENTS = (1, 2, 3, 4, 7)
NEAR_M = 3e-6
FAR_M = 1e-4


def _bound(label, strict_rel, mx, override):
    other = strict_rel if override else max(OTHER_REL.get(label, strict_rel), strict_rel)
    return tol(strict_rel * mx, other * mx)


def compare(label, py, ml_, rel=None, engine=False):
    """`py` against MATLAB's `ml_`: same shape and NaN places (always asserted), infinities equal, the largest
    difference within `rel` (strict, else STRICT_REL[label]) of the largest finite element of `ml_` (strict 0 = EQUAL;
    `engine` is kept for the readers of the calls: the off-strict bound is OTHER_REL[label]).  Through `measure`."""
    py, ml_ = np.asarray(py, float), np.asarray(ml_, float)
    assert py.shape == ml_.shape, (label, py.shape, ml_.shape)
    assert np.array_equal(np.isnan(py), np.isnan(ml_)), (label, "NaN places differ")
    inf = np.isinf(ml_)
    assert np.array_equal(py[inf], ml_[inf]), (label, "infinities differ")
    measure(label, py, ml_)
    k = np.isfinite(ml_)
    d = float(np.max(np.abs(py[k] - ml_[k]))) if k.any() else 0.0
    mx = float(np.max(np.abs(ml_[k]))) if k.any() else 0.0
    r = STRICT_REL.get(label, 0.0) if rel is None else rel
    b = _bound(label, r, mx, rel is not None)
    assert passes(d, b), (label, d, b, d / mx if mx else None)
    return d


_REC = {}


def R():
    """MATLAB's record, loaded once."""
    if "R" not in _REC:
        _REC["R"] = scipy.io.loadmat(RECORD, squeeze_me=True)
    return _REC["R"]


def text(x):
    return str(x).strip()


# ======================================================================================== the algebra (no engine)
# The first group are hand tests with known answers (not compared with MATLAB); the formulas are those of
# app/mmacos/design/runners/run_met.m (the posterior at :310, the gain at :392, the WEM pair at :686-695).
def test_posterior_and_gain_on_a_three_state_toy_problem():
    # one reading e = x1 + 2 x2, prior X = diag(1, 1, 4), noise variance 1.
    # H X H' + R = 1 + 4 + 1 = 6;  K = X H' / 6 = [1/6, 1/3, 0]';  P = X - K H X
    X = np.diag([1.0, 1.0, 4.0])
    H = np.array([[1.0, 2.0, 0.0]])
    R_ = np.array([[1.0]])
    K = ml.gain(X, H, R_)
    assert np.allclose(K, [[1 / 6], [1 / 3], [0.0]], atol=1e-15)
    P = ml.post(X, H, R_)
    expect = np.array([[5 / 6, -1 / 3, 0], [-1 / 3, 1 / 3, 0], [0, 0, 4.0]])
    assert np.allclose(P, expect, atol=1e-15)
    assert np.allclose(P, X - K @ H @ X)            # the two forms agree


def test_gain_splits_into_edge_and_gauge_columns():
    # rows: e = x1 (edge), l = x1 + x2 (gauge); X = I, R = I
    # H X H' + R = [[2,1],[1,3]], inverse = [[3,-1],[-1,2]]/5, X H' = [[1,1],[0,1],[0,0]]
    # K = [[2,1],[-1,2],[0,0]]/5  ->  dxde = [.4,-.2,0]', dxdl = [.2,.4,0]'
    X = np.eye(3)
    H = np.array([[1.0, 0, 0], [1.0, 1, 0]])
    K = ml.gain(X, H, np.eye(2))
    dxde, dxdl = K[:, :1], K[:, 1:]
    assert np.allclose(dxde.ravel(), [0.4, -0.2, 0.0], atol=1e-15)
    assert np.allclose(dxdl.ravel(), [0.2, 0.4, 0.0], atol=1e-15)


def test_wem_and_floor_from_the_two_point_decomposition():
    # state 1 read directly with noise variance s2 (X = I): posterior variance of x1 = s2/(1+s2);
    # wavefront = x1 alone (G = e1 e1', nw = 1).  r(R) and r(R/100) by hand, then wem / floor by the formulas of
    # app/mmacos/design/runners/run_met.m:686-695 with sig_ref = 1.
    s2 = 0.04
    X = np.eye(3)
    H = np.array([[1.0, 0, 0]])
    G = np.zeros((3, 3))
    G[0, 0] = 1.0
    r2 = s2 / (1 + s2)
    r10_2 = (s2 / 100) / (1 + s2 / 100)
    wem_x = math.sqrt((r2 - r10_2) * 100 / 99)
    flr_x = math.sqrt((100 * r10_2 - r2) / 99)
    wem, flr, r = ml.wem_pair(X, H, np.array([[s2]]), G, 1, 1.0)
    assert wem == pytest.approx(wem_x, rel=1e-13)
    assert flr == pytest.approx(flr_x, rel=1e-13)
    assert r == pytest.approx(math.sqrt(r2), rel=1e-13)
    assert wem > 0 and flr > 0                         # both parts present: neither switched off
    # a different reference noise scales wem by 1/sig_ref
    assert ml.wem_pair(X, H, np.array([[s2]]), G, 1, 2.0)[0] == pytest.approx(wem_x / 2, rel=1e-13)


def test_prior_covariance_layout():
    X = ml.prior_cov(2, 1e-7, 1e-9)
    assert np.allclose(np.diag(X), [1e-14] * 3 + [1e-18] * 3 + [1e-14] * 3 + [1e-18] * 3)
    assert np.count_nonzero(X - np.diag(np.diag(X))) == 0


def test_prior_covariance_against_the_record():
    """`X` of MATLAB (`diag(repmat([sig_rot^2*ones(1,3), sig_trans^2*ones(1,3)], 1, nb))`), nb read from the record:
    EQUAL on every machine (no engine run makes it; a square is the product of the operand with itself)."""
    r = R()
    nb = np.asarray(r["bodies"]).size
    compare("X", ml.prior_cov(nb, PARAMS["sig_rot"], PARAMS["sig_trans"]), r["X"])


def test_detilt_gram_removes_a_tilted_plane_and_is_orthogonal():
    ri, ci = np.meshgrid(np.arange(1, 8.0), np.arange(1, 6.0))
    ri, ci = ri.ravel(), ci.ravel()
    rng = np.random.default_rng(3)
    plane = 2.0 + 0.5 * (ri - ri.mean()) - 0.25 * (ci - ci.mean())
    curved = (ri - ri.mean()) ** 2 - (ci - ci.mean()) ** 2 + 0.1 * rng.standard_normal(ri.size)
    D = np.column_stack([plane, curved, plane + curved])
    rf = np.zeros(ri.size, int)
    Gdt, Gt, nw = ml.detilt_gram(D, rf, ri, ci)
    assert nw == ri.size
    assert Gdt[0, 0] < 1e-20 * Gt[0, 0]                # the plane column has no non-tilt part
    assert Gt[1, 1] < 0.5 * Gdt[1, 1]                  # the curved one is mostly non-tilt
    assert np.allclose(Gdt + Gt, D.T @ D, rtol=1e-12)  # G_full = Gdt + Gt


def test_piston_removed_per_group_and_nan_rows_ignored():
    D = np.array([[1.0, 5.0], [3.0, 7.0], [10.0, 0.0], [np.nan, 2.0], [14.0, 4.0]])
    g = np.array([0, 0, 1, 1, 1])
    P = ml.piston_removed(D, g)
    assert np.allclose(P[:2, 0], [-1, 1]) and np.allclose(P[:2, 1], [-1, 1])    # group 0: mean 2 / 6
    assert np.allclose(P[[2, 4], 0], [-2, 2])                                      # group 1: mean of finite rows 12
    assert np.isnan(P[3, 0])


def test_tilt_split_projection_removes_a_pure_tilt_column_exactly():
    ri, ci = np.meshgrid(np.arange(1, 9.0), np.arange(1, 7.0))
    ri, ci = ri.ravel(), ci.ravel()
    D = np.column_stack([1.0 + 3 * (ri - ri.mean()) - 2 * (ci - ci.mean()), (ri - ri.mean()) ** 2])
    info = {}
    Gdt, Gt, nw = ml.detilt_gram(D, np.zeros(ri.size, int), ri, ci, tilt_split="projection", info=info)
    assert info["tilt_split_ran"] == "projection"
    assert Gdt[0, 0] < 1e-20 * Gt[0, 0] and Gt[0, 0] > 0
    assert 0 < Gdt[1, 1] <= D[:, 1] @ D[:, 1]                    # the curved column keeps a non-tilt part


def test_tilt_split_matlab_fallback_when_counts_differ_is_piston_only():
    """Made-up inputs (not MATLAB's record) that meet MATLAB's condition: 64 pupil coordinates against 48 rows."""
    ri, ci = np.meshgrid(np.arange(1, 9.0), np.arange(1, 7.0))
    ri, ci = ri.ravel(), ci.ravel()
    D = np.column_stack([(ri - ri.mean()) * 2.0, (ci - ci.mean()) + 0.5 * (ri - ri.mean()) ** 2])
    D = D - D.mean(axis=0)                                       # piston already removed (run_met's 'remove')
    rf = np.zeros(ri.size, int)
    info = {}
    # 64 pupil coordinates against 48 rows of the field: MATLAB's condition (app/mmacos/design/runners/run_met.m:787-792)
    # for the piston-only removal
    Gdt, Gt, nw = ml.detilt_gram(D, rf, ri, ci, w2_count=[64], info=info)
    assert info["tilt_split_ran"] == "matlab_fallback" and info["w2_count"] == [64] and info["rows"] == [48]
    assert np.allclose(Gdt, D.T @ D, rtol=1e-12, atol=1e-9)      # "non-tilt" = full
    assert np.abs(Gt).max() < 1e-12 * np.abs(D.T @ D).max() + 1e-20      # tilt part zero to round-off
    # equal counts: the projection is used
    info2 = {}
    Gdt2, Gt2, _ = ml.detilt_gram(D, rf, ri, ci, w2_count=[48], info=info2)
    assert info2["tilt_split_ran"] == "projection" and np.abs(Gt2).max() > 1e-3 * np.abs(D.T @ D).max()
    # forced fallback on a Python harvest (no counts)
    Gdt3, Gt3, _ = ml.detilt_gram(D, rf, ri, ci, tilt_split="matlab_fallback")
    assert np.allclose(Gdt3, D.T @ D)
    with pytest.raises(ValueError):
        ml.detilt_gram(D, rf, ri, ci, tilt_split="bogus")


# ------------------------------------------------------------------------------------ dldx_analytic vs numpy
def _rodrigues(v):
    th = np.linalg.norm(v)
    if th == 0:
        return np.eye(3)
    k = v / th
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + math.sin(th) * K + (1 - math.cos(th)) * K @ K


def _rand_body(rng, scale):
    Q, _ = np.linalg.qr(rng.standard_normal((3, 3)))
    if np.linalg.det(Q) < 0:
        Q[:, 0] *= -1
    return dict(rpt=scale * rng.standard_normal(3), T=Q)


@pytest.mark.parametrize("unit_to_m", [1.0, 1e-3])
def test_dldx_analytic_matches_finite_differences_of_straight_line_distances(unit_to_m):
    rng = np.random.default_rng(11)
    sc = 1.0 / unit_to_m                                  # positions in BaseUnits (m or mm)
    bodies = [_rand_body(rng, 2.0 * sc) for _ in range(3)]
    nbeam = 5
    sb = np.array([1, 2, 2, 3, 0])                         # 0 = source fixed to ground
    tb = np.array([3, 1, 3, 2, 1])
    src = np.column_stack([bodies[b - 1]["rpt"] + 0.3 * sc * rng.standard_normal(3) if b else
                           3 * sc * rng.standard_normal(3) for b in sb])
    tgt = np.column_stack([bodies[b - 1]["rpt"] + 0.3 * sc * rng.standard_normal(3) for b in tb])
    J = ml.dldx_analytic(bodies, src, tgt, sb, tb, unit_to_m)
    assert J.shape == (nbeam, 18)
    assert np.all(J[4, 6:] == 0)                           # ground source: only body 1 (its target) appears
    h = 1e-7
    for ib in range(3):
        for d in range(6):
            x = np.zeros(6)
            x[d] = h

            def moved(p, b):
                if b != ib + 1:
                    return p
                B = bodies[ib]
                th_loc, dl_loc = x[:3], x[3:]
                th_g = B["T"] @ th_loc                       # local -> global
                dl_g = B["T"] @ dl_loc / unit_to_m           # metres -> BaseUnits
                return B["rpt"] + _rodrigues(th_g) @ (p - B["rpt"]) + dl_g
            fd = np.zeros(nbeam)
            for q in range(nbeam):
                l0 = np.linalg.norm(src[:, q] - tgt[:, q])
                l1 = np.linalg.norm(moved(src[:, q], sb[q]) - moved(tgt[:, q], tb[q]))
                fd[q] = (l1 - l0) * unit_to_m / h            # BaseUnits -> metres per rad / per metre
            assert np.allclose(J[:, ib * 6 + d], fd, rtol=0, atol=2e-6 * max(1.0, np.abs(fd).max())), (ib, d)
    # sign convention: the source carries +u, the target -u, so swapping them flips the sign
    Jswap = ml.dldx_analytic(bodies, tgt, src, tb, sb, unit_to_m)
    assert np.allclose(Jswap, J)                          # |s-t| = |t-s|: same length, same derivative


# ---------------------------------------------------------------------------------------------- edge sensors
def test_hx_parser_reads_fortran_numbers_growth_and_scalars(tmp_path):
    p = tmp_path / "t_Hx.m"
    p.write_text(
        " Hx(     1,     3:     4)=[  0.500000000D+00 -0.125000000D-01];\n"
        " Hx(     2,     1:     2)=[  0.100000000D+01  0.200000000D+01];\n"
        " nMeas=     3;\n nState=    12;\n"
        " MeasToSeg(1:2,     1)=[     1;     2];\n MeasToSeg(1:2,     2)=[     2;     2];\n"
        " MeasAxis(     1)= 1; MeasLoc(     1)= 2;\n"
        " SensorPos(1:3,     1)=[  0.100000000D+01  0.200000000D+01 -0.300000000D+00];\n")
    es = ml.edge_sensors(str(p))
    assert es["dedx"].shape == (3, 12)                      # row 3 never assigned: zero row, as MATLAB's zeros(nMeas,..)
    assert es["dedx"][0, 2] == 0.5 and es["dedx"][0, 3] == pytest.approx(-0.0125) and es["dedx"][1, 1] == 2.0
    assert np.all(es["dedx"][2] == 0)
    assert es["meas_to_seg"].shape == (2, 3) and es["meas_to_seg"][:, 0].tolist() == [1, 2]
    assert es["nseg"] == 2 and es["dof"] == 6
    assert es["axis"][0] == 1 and es["loc"][0] == 2
    assert np.allclose(es["sensor_pos"][:, 0], [1, 2, -0.3]) and np.isnan(es["sensor_pos"][0, 1])


def test_edge_sensors_against_the_record():
    """The model of `e2e_pieHx.m` against MATLAB's `dedx` (the first 6*nseg columns; the hub and aft columns are zero) and its
    shape, segment count and degrees of freedom.  The Hx.m parser is not an engine run: EQUAL on every machine, each
    axis (the rows' third reading axis included), so a flipped sign of one axis fails here."""
    r = R()
    nseg = int(r["seg_nseg"])
    es = ml.edge_sensors(HX)
    assert es["nmeas"] == r["dedx"].shape[0] and es["nseg"] == nseg and es["dof"] == 6
    assert es["dedx"].shape == (r["dedx"].shape[0], 6 * nseg)
    compare("dedx.segments", es["dedx"], r["dedx"][:, :6 * nseg])
    assert not np.any(r["dedx"][:, 6 * nseg:])              # the record's hub and aft columns are zero
    assert not es["has_anchor"]
    axes = sorted(set(es["axis"].astype(int)))
    assert axes == [1, 2, 3]                                # the sign test below is made on all three axes
    for ax in axes:
        rows = es["axis"].astype(int) == ax
        assert rows.any() and np.abs(es["dedx"][rows]).max() > 0
        compare("dedx.axis%d" % ax, es["dedx"][rows], r["dedx"][rows][:, :6 * nseg])
    # every row couples exactly two segments (a shared edge): the nonzero columns lie in two 6-column groups
    for q in range(es["nmeas"]):
        cols = np.nonzero(es["dedx"][q])[0]
        assert set(cols // 6) == set(int(s) - 1 for s in es["meas_to_seg"][:, q])


def _deck_triads_and_pivots():
    nseg = int(R()["seg_nseg"])
    tl = [x.strip() for x in open(DECK).read().split("\n")]
    starts = [i for i, t in enumerate(tl) if t.startswith("iElt=")]
    T, rpt = [], []
    for k in range(nseg):
        b = tl[starts[k]:starts[k + 1]]
        for i, t in enumerate(b):
            if t.startswith("TElt="):
                rows = [[float(x) for x in t.split("=")[1].split()]] + [[float(x) for x in b[i + q].split()]
                                                                         for q in range(1, 6)]
                T.append(np.array(rows)[:3, :3])
            if t.startswith("RptElt="):
                rpt.append(np.array([float(x) for x in t.split("=")[1].split()]))
    return T, rpt


def test_edge_sensors_read_zero_for_a_common_rigid_motion_of_all_segments():
    """Not compared with MATLAB: the differential property of the model, on the record's deck."""
    T, rpt = _deck_triads_and_pivots()
    nseg = len(T)
    H = ml.edge_sensors(HX)["dedx"]

    def common(th, dl):
        x = np.zeros(6 * nseg)
        for s in range(nseg):
            x[s * 6:s * 6 + 3] = T[s].T @ th                              # local rotation
            x[s * 6 + 3:s * 6 + 6] = T[s].T @ (dl + np.cross(th, rpt[s]))   # local translation of the pivot
        return x
    for th, dl in ((np.zeros(3), np.array([1e-6, -2e-6, 3e-6])), (np.array([1e-6, 2e-6, -1e-6]), np.zeros(3)),
                   (np.array([-3e-7, 1e-6, 2e-6]), np.array([1e-6, 0.0, -1e-6]))):
        e = H @ common(th, dl)
        assert np.abs(e).max() < 1e-13                                   # differential: ~1e-15 (round-off)
    # the test bites: ONE segment moved alone reads at the size of the motion, and the wrong triad breaks the zero
    x = np.zeros(6 * nseg)
    x[5] = 1e-6
    assert np.abs(H @ x).max() > 0.9e-6
    th = np.array([1e-6, 2e-6, -1e-6])
    wrong = np.zeros(6 * nseg)
    for s in range(nseg):
        wrong[s * 6:s * 6 + 3] = th                                       # global rotation put in as if local
    assert np.abs(H @ wrong).max() > 1e-8


# ---------------------------------------------------------------------------- boundary, launchers, add_met text
def test_offset_polygon_square_round_joins_clockwise_start_lowest():
    sq = np.array([[-1.0, 1, 1, -1], [-1.0, -1, 1, 1]])                  # counterclockwise, side 2
    off = 0.1
    Q = ml.offset_polygon(sq, off, arc_step_deg=1.0)
    x, y = Q
    area2 = np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)
    assert area2 < 0                                                     # clockwise
    assert y[0] == pytest.approx(-1 - off, abs=1e-12)                    # starts at the lowest point
    Qc = np.hstack([Q, Q[:, :1]])
    per = np.sum(np.hypot(*np.diff(Qc, axis=1)))
    assert per == pytest.approx(4 * 2 + 2 * math.pi * off, rel=1e-4)     # 4 sides + one full circle of corners
    # every vertex is at distance >= off - tiny from the square, and the corners' vertices at exactly off
    d = np.maximum(np.abs(Q) - 1, 0.0)
    dist = np.hypot(d[0], d[1])
    assert dist.max() == pytest.approx(off, abs=1e-12)
    assert dist.min() > off - 1e-12 or dist.min() == pytest.approx(off, abs=1e-12)


def test_arcsample_equal_arc_length_points_on_a_closed_polyline():
    P = np.array([[0.0, 4, 4, 0, 0], [0.0, 0, 2, 2, 0], [0.0] * 5])      # 4 x 2 rectangle, perimeter 12
    pts = ml.arcsample(P, 6, 0.0)                                         # every 2 units, from the start
    assert np.allclose(pts[:, 0], [0, 0, 0])
    assert np.allclose(pts[:, 1], [2, 0, 0]) and np.allclose(pts[:, 2], [4, 0, 0])
    assert np.allclose(pts[:, 3], [4, 2, 0]) and np.allclose(pts[:, 4], [2, 2, 0]) and np.allclose(pts[:, 5], [0, 2, 0])
    pts = ml.arcsample(P, 6, 1 / 12)                                      # phase 1/12 of 12 = 1 unit
    assert np.allclose(pts[:, 0], [1, 0, 0]) and np.allclose(pts[:, 3], [3, 2, 0])


_DECK = """% toy
    iElt=   1
 EltName=  SegA
 Element=  Segment
  VptElt=  0.0E+00  0.0E+00  0.0E+00
  psiElt=  0.0E+00  0.0E+00  -1.0E+00
        PolyApVec=  4
  -1.0 -1.0 0.0
  1.0 -1.0 0.0
  1.0 1.0 0.0
  -1.0 1.0 0.0
    iElt=   2
 EltName=  SegB
 Element=  Segment
  VptElt=  0.0E+00  0.0E+00  0.0E+00
  psiElt=  0.0E+00  0.0E+00  -1.0E+00
        PolyApVec=  4
  3.0 -1.0 0.0
  5.0 -1.0 0.0
  5.0 1.0 0.0
  3.0 1.0 0.0
    iElt=   3
 EltName=  Hub
 Element=  Reflector
  VptElt=  1.0  0.0  -10.0
  psiElt=  0.0E+00  0.0E+00  -1.0E+00
    lMon=2.0
    iElt=   4
 EltName=  Aft
 Element=  Reflector
  VptElt=  1.0  0.0  5.0
  psiElt=  0.0E+00  0.0E+00  1.0E+00
    lMon=0.5
"""


def _toy_seg(path):
    fr = [dict(name="A", rpt=np.zeros(3), xhat=np.array([1.0, 0, 0]), yhat=np.array([0, 1.0, 0]),
               zhat=np.array([0, 0, 1.0]), lmon=1.0),
          dict(name="B", rpt=np.array([4.0, 0, 0]), xhat=np.array([1.0, 0, 0]), yhat=np.array([0, 1.0, 0]),
               zhat=np.array([0, 0, 1.0]), lmon=1.0)]
    return dict(nseg=2, seg_elts=[1, 2], frames=fr, **{"in": str(path)})


def test_add_met_writes_launchers_on_the_offset_boundary_and_the_hub_fiducials(tmp_path):
    """Not compared with MATLAB: a toy deck with known geometry."""
    deck = tmp_path / "toy.in"
    deck.write_text(_DECK)
    seg = _toy_seg(deck)
    out = tmp_path / "toy_met.in"
    am = ml.add_met(str(deck), seg, hub=3, r_fid=1.5, nf=3, extra_sources=[4], r_extra=0.7, edge_off=0.1,
                    out_in=str(out))
    assert am["n_beams"] == 18 and am["src_pts"].shape == (3, 18) and am["tgt_pts"].shape == (3, 18)
    # launchers of segment A sit at distance edge_off from its square (corner vertices exactly, chords just under)
    L = am["src_pts"][:, :6]
    d = np.maximum(np.abs(L[:2]) - 1, 0.0)
    assert np.all(np.abs(L[:2]).max(axis=0) > 1 + 0.09)                  # all outside the square by about edge_off
    assert np.all(np.hypot(*d) <= 0.1 + 1e-9) and np.all(np.hypot(*d) > 0.0)
    assert np.allclose(L[2], 0.0)                                         # in the tiling plane
    # fiducials: ring of 3 on the hub plane at radius 1.5 about (1, 0, -10)
    fid = np.unique(np.round(am["tgt_pts"][:, :6].T, 12), axis=0)
    assert fid.shape[0] == 3
    assert np.allclose(np.hypot(fid[:, 0] - 1.0, fid[:, 1]), 1.5) and np.allclose(fid[:, 2], -10.0)
    # aft ring: 6 points at radius r_extra about the aft vertex, on the +z-normal plane
    aft = am["src_pts"][:, 12:]
    assert np.allclose(np.hypot(aft[0] - 1.0, aft[1]), 0.7) and np.allclose(aft[2], 5.0)
    # the text: the stock Stewart map [1 2 2 3 3 1] for nf = 3, one block per element, hub block holds nMetPos = nf
    t = out.read_text().split("\n")
    tl = [x.strip() for x in t]
    assert tl.count("nMetPos=  6") == 3 and tl.count("nMetPos=  3") == 1 and tl.count("tMetElt=  3  3") == 3
    i = tl.index("tMetElt=  3  3")
    flags = [tuple(int(v) for v in tl[i + 1 + q].split()) for q in range(6)]
    assert flags == [(1, 0, 0), (0, 1, 0), (0, 1, 0), (0, 0, 1), (0, 0, 1), (1, 0, 0)]
    assert t.index(" EltName=  SegA") + 1 == t.index("          nMetPos=  6")     # spliced right after EltName
    assert "          nMetPos=  3" in t                                           # the hub block
    # nothing else of the deck was touched
    a = _DECK.split("\n")
    kept = [x for x in t if x in set(a)]
    assert [x for x in a if x] == [x for x in kept if x]


def test_add_met_refuses_a_tiling_it_cannot_reconstruct(tmp_path):
    deck = tmp_path / "toy.in"
    deck.write_text(_DECK.replace("PolyApVec=  4", "PolyZZZ=  4", 1))        # one segment without PolyApVec
    with pytest.raises(NotImplementedError, match="not ported"):
        ml.add_met(str(deck), _toy_seg(deck), hub=3, r_fid=1.0, nf=3, edge_off=0.1, out_in=str(tmp_path / "o.in"))
    with pytest.raises(ValueError, match="pair_map"):
        deck.write_text(_DECK)
        ml.add_met(str(deck), _toy_seg(deck), hub=3, r_fid=1.0, nf=3, edge_off=0.1, pair_map=[1, 2, 3, 4, 1, 2],
                   out_in=str(tmp_path / "o.in"))


# ------------------------------------------------------------------------ the Jacobian input and the tilt split
def test_the_records_jacobian_is_read_with_its_rows_columns_and_fields():
    """`load_jac` of `s4_ref.mat`: the shapes, names and the field of every row come from the record itself."""
    M = scipy.io.loadmat(JAC, squeeze_me=True)
    jc = met.load_jac(JAC)
    assert jc["J"].shape == np.asarray(M["ox_dwdxall"]).shape
    assert jc["names"] == [str(x) for x in np.atleast_1d(M["ox_channel_names"])]
    nf = np.atleast_2d(M["ox_field_table"]).shape[0]
    assert sorted(set(jc["row_field"].tolist())) == list(range(nf))
    assert np.array_equal(jc["ri"], M["ox_indxall_i"]) and np.array_equal(jc["ci"], M["ox_indxall_j"])
    assert len(jc["w2_count"]) == nf
    rows = [int(np.sum(jc["row_field"] == f)) for f in range(nf)]
    # MATLAB's count of pupil coordinates (the field's valid-ray mask) equals the field's rows: its condition for the
    # piston-only fallback (run_met.m:787-792) is NOT met on the record
    assert list(jc["w2_count"]) == rows
    assert all(int(np.count_nonzero(M["ox_per_field_mask_2d_%d" % (f + 1)])) == rows[f] for f in range(nf))


def test_the_automatic_tilt_split_is_matlabs_condition_and_gives_the_records_split():
    """MATLAB's record has `merits.tilt_split = 'pupil'`.  MATLAB (run_met.m:774-792) falls back to piston-only removal
    for a field whose number of pupil coordinates (`numel(pix.i)`, from the valid-ray mask) differs from the rows of its
    Jacobian block; on the record the counts are equal, so the automatic choice (`tilt_split=None`) is the projection,
    equal to the explicit one.  The same inputs with ONE coordinate fewer in a field (made up) take the fallback."""
    r = R()
    assert text(r["merits_tilt_split"]) == "pupil"
    jc = met.load_jac(JAC)
    D, _, missing = met.dwdx_cols(jc, [int(b) for b in np.atleast_1d(r["bodies"])], 1.0)
    assert not missing
    D = ml.piston_removed(D, jc["row_field"])
    info_auto, info_proj = {}, {}
    Ga, _, _ = ml.detilt_gram(D, jc["row_field"], jc["ri"], jc["ci"], jc["w2_count"], None, info_auto)
    Gp, _, _ = ml.detilt_gram(D, jc["row_field"], jc["ri"], jc["ci"], jc["w2_count"], "projection", info_proj)
    assert info_auto["tilt_split_ran"] == "projection" and info_proj["tilt_split_ran"] == "projection"
    assert np.array_equal(Ga, Gp)
    keep = np.all(np.isfinite(D), axis=1)
    full = D[keep].T @ D[keep]
    assert np.abs(Gp - full).max() > 1e-2 * np.abs(full).max()       # the projection takes the tilt out of it
    short = list(jc["w2_count"])
    short[2] -= 1                                                      # made up: a field with one coordinate too few
    info_s = {}
    Gs, _, _ = ml.detilt_gram(D, jc["row_field"], jc["ri"], jc["ci"], short, None, info_s)
    assert info_s["tilt_split_ran"] == "mixed" and info_s["w2_count"] == short
    assert np.abs(Gs - Gp).max() > 1e-3 * np.abs(Gp).max()            # that field lost its tilt split
    # and the record's own prior_dt is the projection's: sqrt(trace(X Gdt)/nwdt)
    X = ml.prior_cov(np.atleast_1d(r["bodies"]).size, PARAMS["sig_rot"], PARAMS["sig_trans"])
    _, _, nwp = ml.detilt_gram(D, jc["row_field"], jc["ri"], jc["ci"], None, "projection", {})
    compare("merits.prior_dt (projection, no engine)", math.sqrt(np.trace(X @ Gp) / nwp), r["merits_prior_dt"])


# ================================================================================ the runner on the record (engine)
pytestmark_engine = pytest.mark.needs_macos


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    """`run_met` on the record's deck with the record's Jacobian and MATLAB's own truss: the as-built truss
    `e2e_pie_met.in` and the optimized one `e2e_pie_metopt.in`; no search."""
    session.macos(128)
    out = tmp_path_factory.mktemp("met")
    art = run_met(DECK, HX, JAC, str(out), "e2e_pie", layout="preset", preset=MET_IN, opt_in=METOPT_IN, model_size=128,
                  verbose=False, **PARAMS)         # no tilt_split: the automatic choice is MATLAB's
    return out, art


@pytest.mark.needs_macos
def test_bodies_names_and_structure_equal_the_record(run):
    d, a = run
    r = R()
    assert np.array_equal(a["bodies"], np.atleast_1d(r["bodies"]))
    assert a["seg"]["nseg"] == int(r["seg_nseg"]) and a["seg"]["seg_elts"] == list(np.atleast_1d(r["seg_seg_elts"]))
    assert a["seg"]["n_elt"] == int(r["seg_n_elt"])
    assert [f["name"] for f in a["seg"]["frames"]] == [text(r["seg_frames_%d_name" % (k + 1)]) for k in range(a["seg"]["nseg"])]
    assert [c["name"] for c in a["merits"]["cmp"]] == [text(r["merits_cmp_%d_name" % q]) for q in (1, 2)]
    assert {"projection": "pupil", "matlab_fallback": "piston-only"}[a["merits"]["tilt_split"]] == text(r["merits_tilt_split"])
    assert a["am"]["n_beams"] == int(r["am_n_beams"])
    assert np.array_equal(a["keep"], np.asarray(r["keep"], bool))
    for k, shape_key in (("dedx", "dedx"), ("dldx", "dldx"), ("dldx_opt", "dldx_opt"), ("dxde", "dxde"), ("dxdl", "dxdl"),
                         ("dwde", "dwde"), ("dwdl", "dwdl"), ("dwdx", "dwdx"), ("K", "K"), ("X", "X"), ("Re", "Re"),
                         ("Rl", "Rl")):
        assert np.asarray(a[k]).shape == np.asarray(r[shape_key]).shape, k


@pytest.mark.needs_macos
def test_sensing_jacobians_against_the_record(run):
    """`dedx` is the Hx model times `cbm`; `dldx` and `dldx_opt` are the engine's finite differences on MATLAB's own two
    trusses (equal to the last bit on the machine of the record)."""
    d, a = run
    r = R()
    compare("dedx", a["dedx"], r["dedx"])
    compare("dldx", a["dldx"], r["dldx"], engine=True)
    compare("dldx_opt", a["dldx_opt"], r["dldx_opt"], engine=True)
    assert a["gate"] < 5e-3
    compare("gate", a["gate"], r["gate"], engine=True)


@pytest.mark.needs_macos
def test_dwdx_columns_prior_and_gain_against_the_record(run):
    """The sensed columns (`dwdx`: the harvest's columns of the nine bodies, in metres of OPD, piston removed), the
    prior `X`, the noise matrices and the gain `K = X H' (H X H' + R)^-1`."""
    d, a = run
    r = R()
    compare("dwdx", a["dwdx"], r["dwdx"])
    compare("X", a["X"], r["X"])
    compare("Re", a["Re"], r["Re"])
    compare("Rl", a["Rl"], r["Rl"])
    compare("K", a["K"], r["K"], engine=True)


@pytest.mark.needs_macos
def test_estimator_products_against_the_record(run):
    """The named products of the stage: the gain split into the edge and gauge columns and carried to the wavefront."""
    d, a = run
    r = R()
    for k in ("dxde", "dxdl", "dwde", "dwdl"):
        compare(k, a[k], r[k], engine=True)
    ne = a["dedx"].shape[0]
    assert np.array_equal(a["dxde"], a["K"][:, :ne]) and np.array_equal(a["dxdl"], a["K"][:, ne:])     # the split
    assert np.array_equal(a["dwde"], a["dwdx"][a["keep"]] @ a["dxde"])
    assert np.array_equal(a["dwdl"], a["dwdx"][a["keep"]] @ a["dxdl"])


@pytest.mark.needs_macos
def test_merit_table_against_the_record(run):
    d, a = run
    r = R()
    m = a["merits"]
    for k in ("prior", "edge", "met", "edge_met", "prior_tilt", "prior_dt", "wem", "wem_tilt", "wem_dt", "floor_frac_dt"):
        compare("merits." + k, m[k], r["merits_" + k], engine=True)
    compare("merits.wem_met", m["wem_met"], r["merits_wem_met"], engine=True)
    for q in (1, 2):
        c = m["cmp"][q - 1]
        for k in ("wem_met", "wem_all", "floor_frac_nt"):
            compare("merits.cmp%d.%s" % (q, k), c[k], r["merits_cmp_%d_%s" % (q, k)], engine=True)
    # the optimized row's engine-FD merit
    compare("rfd", a["rfd"], r["rfd"], engine=True)


@pytest.mark.needs_macos
def test_singular_values_and_the_printed_report_against_the_records_report(run):
    """The observability line and every numeric line of [2], [3], the as-built and optimized rows of [4b] and the
    metric chart, against MATLAB's `s5_report.txt`.  On a strict machine the lines are EQUAL; elsewhere the words
    and the count of numbers are, and each number is within 50 units of its last printed digit (100 half units)."""
    d, a = run
    ref_lines = open(REPORT).read().split("\n")
    py_lines = open(a["report"]).read().split("\n")

    def pick(lines):
        out, on = [], False
        for ln in lines:
            if ln.startswith("[2]"):
                on = True
            if ln.startswith("[5]"):
                on = False
            if ln.startswith("metric chart"):
                on = True
            if ln.startswith("[6]") or ln.startswith("preset saved") or ln.startswith("artifacts"):
                on = False
            if on and not (ln.startswith("[4]") or ln.strip().startswith("engine-FD") or ln.strip().startswith("class ")
                           or ln.strip().startswith("tilt split") or ln.startswith("[3]")
                           or ln.strip().startswith("corner_pairs") or ln.strip().startswith("(") or not ln.strip()):
                out.append(ln.rstrip())
        return out
    A, B = pick(py_lines), pick(ref_lines)
    assert len(A) == len(B) and len(A) > 12, (len(A), len(B))
    num = re.compile(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?")
    svre = re.compile(r"sv\(H\*sqrt\(X\)\)\s+(\S+)\s+\.\.\s+(\S+)\s+\(cond\s+(\S+)\)")

    def unit_of(q):
        mant, _, ex = q.lower().partition("e")
        return 10.0 ** (-(len(mant.split(".")[-1]) if "." in mant else 0)) * (10.0 ** int(ex) if ex else 1.0)
    # every number of every line through `measure` and `passes`: equal on a strict machine, else within 50 units (100 half
    # units) of its last printed digit.  NOT measured on the Mac beyond the observability line (its run stopped there).
    for n, (x, y) in enumerate(zip(A, B)):
        assert num.sub("#", x) == num.sub("#", y), (x, y)                    # the words and the count of numbers
        nx, ny = num.findall(x), num.findall(y)
        for k, (p, q) in enumerate(zip(nx, ny)):
            measure("report line %d number %d" % (n + 1, k + 1), np.array(float(p)), np.array(float(q)))
            if "observability" in y and k == 3:
                continue                                                       # the smallest singular value: below
            assert passes(abs(float(p) - float(q)), tol(0.0, 50 * unit_of(q))), (x, y)
    # the singular values and the condition number by number: the printed digits are the record, so the bound is half a
    # unit of the last printed digit (both machines).  The smallest
    # singular value is rank-deficiency noise: held relative to the largest one (SV_MIN_OF_MAX), both machines.
    sv = [ln for ln in B if ln.strip().startswith("observability")][0]
    t = svre.search(sv)
    assert t, sv
    sv_max, sv_min = a["merits"]["sv_max"], a["merits"]["sv_min"]
    for name, tok, val in (("sv_max", t.group(1), sv_max),
                           ("cond", t.group(3), sv_max / max(sv_min, np.finfo(float).eps))):
        compare(name + " (printed %s)" % tok, np.array(val), np.array(float(tok)), rel=0.5 * unit_of(tok) / float(tok))
    measure("sv_min (printed %s)" % t.group(2), np.array(sv_min), np.array(float(t.group(2))))
    dmin = abs(sv_min - float(t.group(2)))
    assert passes(dmin, SV_MIN_OF_MAX * float(t.group(1))), (sv_min, t.group(2))
    assert sv_min < 1e-6 * sv_max                                              # and it IS zero but for rounding


@pytest.mark.needs_macos
def test_hole_clearance_against_the_record(run):
    d, a = run
    r = R()
    h = a["hole"]
    assert h["src"] == text(r["hole_src"]) or h["src"].strip() == text(r["hole_src"]).strip()
    compare("hole.r_hole", h["r_hole"], r["hole_r_hole"])
    compare("hole.r_cross", h["r_cross"], r["hole_r_cross"], engine=True)
    compare("hole.margin", h["margin"], r["hole_margin"], engine=True)


@pytest.mark.needs_macos
def test_the_truss_read_from_matlabs_deck_equals_the_records_points(run):
    """`am` for `layout="preset"` with a deck: the beams the engine reads back from `e2e_pie_met.in`, against the points
    MATLAB's `add_met` made (the deck prints 17 digits, so they are equal to the last bits)."""
    d, a = run
    r = R()
    compare("am.src_pts (deck)", a["am"]["src_pts"], r["am_src_pts"], engine=True)
    compare("am.tgt_pts (deck)", a["am"]["tgt_pts"], r["am_tgt_pts"], engine=True)


@pytest.mark.needs_macos
def test_the_run_writes_its_files_and_they_hold_the_products(run):
    d, a = run
    for ext in (".npz", ".mat"):
        assert os.path.isfile(os.path.join(d, "e2e_pie_met" + ext))
    assert os.path.isfile(a["report"]) and os.path.isfile(a["met_in"])
    M = scipy.io.loadmat(os.path.join(d, "e2e_pie_met.mat"), squeeze_me=True)
    z = np.load(os.path.join(d, "e2e_pie_met.npz"))
    for k in ("dedx", "dldx", "dldx_opt", "dxde", "dxdl", "dwde", "dwdl", "K"):
        assert np.array_equal(M[k], a[k]) and np.array_equal(z[k], a[k]), k
    assert float(M["merits_wem"]) == a["merits"]["wem"]
    assert text(M["merits_cmp_2_name"]) == "optimized"
    assert os.path.basename(text(M["metopt_in"])) == "e2e_pie_metopt.in"


# ================================================================== the Monte Carlo (known difference 2)
@pytest.mark.needs_macos
def test_monte_carlo_agrees_with_the_analytic_merit_to_sampling_noise_not_with_matlabs_draws(run):
    """KNOWN DIFFERENCE from MATLAB: the draws are numpy's (`seed` 1), MATLAB's are `rng(1)` and `randn`, so the Monte
    Carlo number is not MATLAB's.  The analytic merit under it, `sqrt(trace((X - K H X) Gm) / nw)` with the record's
    `X`, `K`, `H = [dedx; dldx_opt]` and `Gm = Dk' Dk`, is computed from the RECORD's matrices here and compared with the
    analytic number of this run; the Monte Carlo of each side is within three standard errors of it, the standard
    error of the rms of `mc` draws of a Gaussian quadratic form being 0.5 sqrt(2 tr((P Gm)^2) / mc) / tr(P Gm)."""
    d, a = run
    r = R()
    X, K = np.asarray(r["X"], float), np.asarray(r["K"], float)
    H = np.vstack([np.asarray(r["dedx"], float), np.asarray(r["dldx_opt"], float)])
    keep = np.asarray(r["keep"], bool)
    Dk = np.asarray(r["dwdx"], float)[keep]
    Gm = Dk.T @ Dk
    Pm = X - K @ H @ X
    nw = int(keep.sum())
    ana = math.sqrt(np.trace(Pm @ Gm) / nw)
    compare("merits.mc_analytic", a["merits"]["mc_analytic"], ana, engine=True)
    mc = PARAMS["mc"]
    PG = Pm @ Gm
    se = 0.5 * math.sqrt(2.0 * np.trace(PG @ PG) / mc) / np.trace(PG)         # relative standard error of the rms
    assert 0.01 < se < 0.2
    assert abs(a["mc"] / ana - 1) < 3 * se, (a["mc"], ana, se)
    assert abs(float(r["mc"]) / ana - 1) < 3 * se                               # MATLAB's draws obey the same law
    assert a["mc"] != float(r["mc"])                                            # and the streams are not the same


# ===================================================== the polygon offset is not polybuffer (known difference 1)
@pytest.mark.needs_macos
def test_polygon_offset_is_not_polybuffer_launchers_held_to_their_measured_distance(tmp_path):
    """KNOWN DIFFERENCE from MATLAB: the offset of each segment's polygon (edge_off, round joins) is built here
    from numpy, not by `polybuffer`, so the launchers `add_met` places on it are not MATLAB's.  Measured on the record's
    deck (`add_met` with the example's parameters against the beams of MATLAB's `e2e_pie_met.in`, source points of the
    segments' launchers): segments listed in NEAR_SEGMENTS within NEAR_M metres, the others (the start vertex of the
    buffered polygon is an arc-length shift away) within FAR_M.  The fiducials and the aft ring, which no polygon
    makes, are equal (to the engine's last bits); so is every line of the deck that holds no launcher."""
    r = R()
    m = session.macos(128)
    seg = met.seg_from_rx(m, DECK, hx=HX)
    out_in = str(tmp_path / "asbuilt.in")
    am = ml.add_met(DECK, seg, hub=PARAMS["hub"], r_fid=m.elt_info(PARAMS["hub"])["lmon"] - PARAMS["fid_inset"],
                    nf=PARAMS["nf"], extra_sources=[PARAMS["aft"]], r_extra=PARAMS["r_extra"],
                    edge_off=PARAMS["edge_off"], out_in=out_in)
    nseg = int(r["seg_nseg"])
    src_ml = np.asarray(r["am_src_pts"], float)
    per = [float(np.abs(am["src_pts"][:, 6 * s:6 * s + 6] - src_ml[:, 6 * s:6 * s + 6]).max()) for s in range(nseg)]
    for s, dv in enumerate(per):
        measure("polybuffer.launchers.seg%d" % (s + 1), am["src_pts"][:, 6 * s:6 * s + 6], src_ml[:, 6 * s:6 * s + 6])
    near = [s for s in range(nseg) if s + 1 in NEAR_SEGMENTS]
    far = [s for s in range(nseg) if s + 1 not in NEAR_SEGMENTS]
    assert len(near) == 5 and len(far) == 2
    for s in near:
        assert passes(per[s], NEAR_M), (s + 1, per[s], NEAR_M)
    for s in far:
        assert passes(per[s], FAR_M), (s + 1, per[s], FAR_M)
        assert per[s] > NEAR_M, (s + 1, per[s])                       # the other group: it does not hide in the first bound
    # what no polygon makes is equal (the aft ring is placed about its own vertex, the fiducials on the hub)
    compare("polybuffer.aft_ring", am["src_pts"][:, 6 * nseg:], src_ml[:, 6 * nseg:], engine=True)
    compare("polybuffer.fiducials", am["tgt_pts"], r["am_tgt_pts"], engine=True)
    assert am["n_beams"] == int(r["am_n_beams"])
    a_ = open(out_in).read().split("\n")
    b_ = open(MET_IN).read().split("\n")
    assert len(a_) == len(b_)
    differ = [i for i, (x, y) in enumerate(zip(a_, b_)) if x != y]
    launcher_lines = set()
    tl = [x.strip() for x in b_]
    starts = [i for i, t in enumerate(tl) if t.startswith("iElt=")]
    for s in range(nseg):
        i0 = [i for i in range(starts[s], starts[s] + 14) if tl[i].startswith("nMetPos=")][0]
        launcher_lines.update(range(i0 + 1, i0 + 7))
    assert differ and set(differ) <= launcher_lines, sorted(set(differ) - launcher_lines)[:5]



@pytest.mark.needs_macos
def test_the_session_is_at_the_asked_size_after_a_run(tmp_path):
    """Not compared with MATLAB: as `run_sensitivities`, `run_met` leaves the engine at exactly `model_size`, also when the
    session ran at a larger one (started at 256 here, asked 128)."""
    session.macos(256)
    assert session.size() >= 256
    run_met(DECK, HX, JAC, str(tmp_path), "e2e_pie", layout="preset", preset=MET_IN, model_size=128, verbose=False,
            **dict(PARAMS, mc=0))
    assert session.size() == 128


# ============================================================================== a Python harvest as the Jacobian
@pytest.fixture(scope="module")
def pyrun(tmp_path_factory):
    """`run_sensitivities` on the record's deck at the record's size (five fields, the rigid-body channel of the nine
    bodies of the example), then `run_met` on ITS file: the route the README shows (the `.npz` branch of `load_jac`, the
    division of the translation columns by the deck's unit, piston kept in the harvest and removed here)."""
    from pymacos.design.runners import run_sensitivities
    session.macos(128)
    out = tmp_path_factory.mktemp("pyharvest")
    M = scipy.io.loadmat(JAC, squeeze_me=True)
    nb = int(np.atleast_1d(R()["bodies"]).size)
    run_sensitivities(DECK, float(M["sens_cfg_fov_rad"]), str(out), "h", channels=("dwdx",), model_size=128,
                      elts=list(range(1, nb + 1)), verbose=False)
    art = run_met(DECK, HX, str(out / "h_sens.npz"), str(tmp_path_factory.mktemp("pymet")), "e2e_pie", layout="preset",
                  preset=MET_IN, opt_in=METOPT_IN, model_size=128, verbose=False, **PARAMS)
    return art


@pytest.mark.needs_macos
def test_run_met_on_a_python_harvest_against_the_record(pyrun):
    """The Python harvest has no pupil-coordinate counts, so the split is the projection (MATLAB's `'pupil'`); the
    products built on it are the record's to the bounds of PYH_REL (measured here)."""
    a, r = pyrun, R()
    assert a["merits"]["tilt_split"] == "projection" and text(r["merits_tilt_split"]) == "pupil"
    compare("pyharvest.dwdx", a["dwdx"], r["dwdx"])
    for k in ("dxde", "dxdl", "dwde", "dwdl"):
        compare("pyharvest." + k, a[k], r[k], engine=True)
    for k in ("prior", "edge", "met", "edge_met", "wem", "wem_tilt", "wem_dt", "floor_frac_dt"):
        compare("pyharvest.merits." + k, a["merits"][k], r["merits_" + k], engine=True)
    compare("pyharvest.rfd", a["rfd"], r["rfd"], engine=True)
