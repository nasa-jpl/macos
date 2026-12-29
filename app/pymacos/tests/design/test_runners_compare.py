"""`pymacos.design.runners.run_compare` (`runners/compare.py`) against MATLAB's small record of the end-to-end example's
stage 6 (`ref/chain/s6_ref.mat`, `s6_report.txt`; made by `ref/chain/make_chain_ref.sh`: model size 128, a 32-point ray grid,
the seven-segment deck `ref/chain/e2e_pie.in`).  `ref/chain/CONTENTS.txt` lists every variable.  Every shape below is
read FROM the record.

What is compared.  The stage's inputs are the record's own: the Jacobians `ref/chain/s4_ref.mat` (the `jac` that
`run_compare.m` takes), the metrology products `s5_ref.mat` (the `met`), the deck `e2e_pie.in`, its edge-sensor model
`e2e_pieHx.m`, the optimized truss `e2e_pie_metopt.in` (the deck that is poked) and the grid deck `s4_grid.in`.  All three
poke channels run (54 x pokes, 56 z pokes, 42 grid pokes).  The products are the per-poke table (the engine response, the
model response and `rel` of `w`, `l`, `e`), `dwdu` with `u_bodies` and `u_cols`, `dldz`, `dedz`, `dmdz`, `dldg`, `dedg`,
`dmdgrid`, the `worst` values and the count of pokes below the null floor.  The engine is put at the record's size by
`engine_at` (`runners/sensitivities.py`), as the other two runners put it; a test checks that.

Bounds.  A number goes through `d5_cases.measure` and is held to `tol(strict, other)`.  On the machine that made the record
(`d5_cases.strict()` true) the strict bound is ten times the largest difference measured there, one digit up, relative to the
array's largest element (the measured value is in the comment of `STRICT_REL`), and 0 where the numbers are EQUAL.  Never
looser than the limit the code's own earlier check held (1e-6 of the largest element), except two numbers of the README route
(`dwdu` and `w_rel`, said beside their bounds: the measurement requires it).  Off a strict machine the bound is ten times the
worst difference of one Apple-silicon Mac (2026-12-29), one digit up and never below the strict bound (`OTHER_REL`: the Mac's
value beside each); a number newer than that run has a stand-in, NOT measured: a hundred times the strict bound (1e-5 where
the strict bound is 0 for a number an engine run makes; the numbers no engine run makes stay equal).  A number that is zero but for rounding (the `e` rel of a
translation, which is exactly linear) is held relative to the largest number of its column.  `PYDESIGN_MEASURE=FILE.csv` on
another machine gives every bound: no number then fails for its size (structure, names, NaN places and counts still do).

The exit-pupil step.  MATLAB's `run_compare.m` re-places the exit pupil by the finder after each load, on the sphere the
harvest read on (`harvest_exit_pupil.m`, 2026-12-25); `runners/exit_pupil.py` is its port and `run_compare` takes the step in
both places MATLAB does.  Every comparison with the record goes through the module as it is.  The branches of the step the
record does not take are tested on made-up stamps (`test_exit_pupil_*`), and a harvest made here carries the stamps the step
reads (`test_a_python_harvest_stamps_...`).

Hand tests are marked "not compared with MATLAB".  Made-up inputs are called made up."""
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
from pymacos.design.runners import compare as C
from pymacos.design.runners import grid as G
from pymacos.design.runners import met as pmet
from pymacos.design.runners import run_compare, run_met, run_sensitivities
from pymacos.design.errors import DesignWarning
from pymacos.design.runners import exit_pupil as XP

CHAIN = os.path.join(REF, "chain")
DECK = os.path.join(CHAIN, "e2e_pie.in")
HX = os.path.join(CHAIN, "e2e_pieHx.m")
METOPT_IN = os.path.join(CHAIN, "e2e_pie_metopt.in")
MET_IN = os.path.join(CHAIN, "e2e_pie_met.in")
GRID_DECK = os.path.join(CHAIN, "s4_grid.in")
JAC = os.path.join(CHAIN, "s4_ref.mat")
MET = os.path.join(CHAIN, "s5_ref.mat")
RECORD = os.path.join(CHAIN, "s6_ref.mat")
REPORT = os.path.join(CHAIN, "s6_report.txt")
PARAMS = dict(hub=8, aft=9, r_extra=0.232, hole_r=0.232, fid_inset=0.025, edge_off=0.005, min_sep=0.05, nf=6,
              sig_rot=1e-10, sig_trans=1e-10, sig_edge=1e-11, sig_met=1e-12, mc=200, piston="remove")

# --------------------------------------------------------------------------------------------------- the bounds
# Each strict bound is ten times the largest |python - MATLAB| measured on the Linux machine of the record, divided by the
# array's largest |MATLAB| (a scalar: by itself), rounded up to one digit.  Measured / bound, the module with the exit-pupil
# the exit-pupil step of the module:
#   exports   dwdu 0 (EQUAL: the harvest's columns times cbm = 1); dmdz 8.68e-16 / 9e-15; dldz 8.68e-16 / 9e-15;
#             dedz 1.79e-15 / 2e-14; dmdgrid 3.74e-16 / 4e-15; dldg 3.74e-16 / 4e-15; dedg 1.35e-16 / 2e-15
#             (the mode value and the sums are numpy's, not MATLAB's, in the last bits)
#   table     poke 0; l_max_t 0; l_rel 0 (EQUAL); w_rms_t 3.76e-15 / 4e-14; w_rel 3.64e-15 / 4e-14;
#             e_max_t 2.65e-16 / 3e-15; l_max_m 7.79e-16 / 8e-15; e_max_m 2.81e-16 / 3e-15;
#             e_rel 3.46e-9 / 4e-8: the engine truth of e is exactly linear for a translation, so there both `rel` are
#             rounding (about 1e-16 on a response of 1e-7), and for a rotation `rel` is the second-order term, a
#             difference of two numbers 1e7 times larger; the column is held relative to ITS LARGEST (5.74e-8)
#   worst     x.w 1.46e-16 / 2e-15; x.l 0; x.e 1.73e-9 / 2e-8 (the same difference of two close numbers);
#             z.w 2.20e-15 / 3e-14; grid.w 2.35e-16 / 3e-15; worst.w (= grid.w) 3e-15; worst.l 0; worst.e 2e-8
# `x.e` and `worst.e` do not exceed 1e-6, the limit of the code's earlier check, for any number here.
STRICT_REL = {
    "dwdu": 0.0, "dmdz": 9e-15, "dldz": 9e-15, "dedz": 2e-14, "dmdgrid": 4e-15, "dldg": 4e-15, "dedg": 2e-15,
    "table.poke": 0.0, "table.l_max_t": 0.0, "table.l_rel": 0.0, "table.w_rms_t": 4e-14, "table.w_rel": 4e-14,
    "table.e_max_t": 3e-15, "table.l_max_m": 8e-15, "table.e_max_m": 3e-15, "table.e_rel": 4e-8,
    "worst.x.w": 2e-15, "worst.x.l": 0.0, "worst.x.e": 2e-8, "worst.z.w": 3e-14, "worst.grid.w": 3e-15,
    "worst.w": 3e-15, "worst.l": 0.0, "worst.e": 2e-8,
    "baseline_vs_harvest_nm": 0.0, "baseline_vs_harvest_grid_nm": 0.0,     # zero but for rounding: scale = the largest w_rms_t
    "report.exit_pupil_lines": 0.0, "subset.w_rms_t": 9e-9, "stopstamp.w_rms_t": 3e-14,
    "worst.z.l": 0.0, "worst.z.e": 0.0, "worst.grid.l": 0.0, "worst.grid.e": 0.0,      # NaN in both: only the places count
}
#   subset.w_rms_t 8.5e-10 / 9e-9 (a run on a subset of the pokes: the engine keeps the rounding of earlier pokes);
#   stopstamp.w_rms_t 2.4e-15 / 3e-14; report.exit_pupil_lines 0 (the printed baseline against the harvest's, relative to the
#   largest wavefront response, in nm)
# No engine run makes these: equal on every machine.
EQUAL_EVERYWHERE = {"dwdu", "table.poke"}
OFF_STRICT_ZERO = 1e-5      # NOT measured: where the strict bound is 0 and an engine run makes the number (the rays of
#                             another machine differ from MATLAB's in the last bits, 2e-13 m, on responses of 1e-7 m)
OFF_STRICT_FACTOR = 100     # NOT measured: a hundred times the strict bound, until a measuring run on another machine
#                             (PYDESIGN_MEASURE) gives the bound


# Off a strict machine: ten times the worst difference of one Apple-silicon Mac, 2026-12-29, one digit up, never below the
# strict bound, relative to the same scale (the Mac's measured value beside each; its rays differ from MATLAB's in the last
# bits, 2e-13 m).  A label not listed has no Mac measurement (the test is newer than its run): a stand-in, NOT measured.
OTHER_REL = {
    "dmdz": 7e-15, "dldz": 7e-15, "dedz": 2e-14, "dmdgrid": 4e-15, "dldg": 4e-15, "dedg": 2e-15,       # 6.5e-16, 6.5e-16, 1.7e-15, 3.7e-16, 3.7e-16, 1.35e-16
    "table.l_max_t": 9e-8, "table.l_rel": 2.0,                              # 8.9e-9, 0.112 (WEAK: the response of l is 1e-7 m of lengths of 1 m)
    "table.e_max_t": 2e-15, "table.e_rel": 3e-8, "table.l_max_m": 6e-15, "table.e_max_m": 3e-15,    # 1.3e-16, 2.3e-9, 5.6e-16, 2.8e-16
    "table.w_rms_t": 4e-7, "table.w_rel": 7e-2,                             # 3.1e-8, 6.4e-3
    "worst.x.w": 2e-1, "worst.x.l": 8e-1, "worst.x.e": 2e-8, "worst.z.w": 7e-6, "worst.grid.w": 2e-6,   # 1.9e-2, 7.3e-2, 0, 6.3e-7, 1.9e-7
    "worst.w": 2e-6, "worst.l": 8e-1, "worst.e": 2e-8,
    "report.exit_pupil_lines": 2e-5,                                          # 1.0e-6 (7.1e-5 nm of 70 nm)
    "baseline_vs_harvest_grid_nm": 8e-04,                     # 7.1e-05
    "baseline_vs_harvest_nm": 8e-04,                          # 7.1e-05
    "stopstamp.w_rms_t": 2e-07,                               # 1.7e-08
    "subset.w_rms_t": 6e-07,                                  # 5.1e-08
}
OTHER_UNITS = {"x": 500.0, "fig": 0.1, "sum": 90.0}      # the printed report, in units of the last printed digit: 50, 0.01, 9
OTHER_EACH = {"subset.w_rel": 3e-1}                       # each poke relative to its own value: 2.6e-3, 2.8e-2, 3.5e-4


def _bound(label, scale):
    s = STRICT_REL[label]
    if label in EQUAL_EVERYWHERE:
        o = s
    elif label in OTHER_REL:
        o = OTHER_REL[label]
    elif s == 0.0:
        o = OFF_STRICT_ZERO
    else:
        o = OFF_STRICT_FACTOR * s
    o = max(o, s)
    return tol(s * scale, o * scale)


def compare(label, py, ml_, scale=None):
    """`py` against MATLAB's `ml_`: same shape and NaN places (always asserted), the largest difference within the bound of
    `label` (STRICT_REL; strict 0 = EQUAL) of the largest finite element of `ml_`.  Through `measure`."""
    py, ml_ = np.asarray(py, float), np.asarray(ml_, float)
    assert py.shape == ml_.shape, (label, py.shape, ml_.shape)
    assert np.array_equal(np.isnan(py), np.isnan(ml_)), (label, "NaN places differ")
    measure(label, py, ml_)
    k = np.isfinite(ml_)
    d = float(np.max(np.abs(py[k] - ml_[k]))) if k.any() else 0.0
    mx = float(np.max(np.abs(ml_[k]))) if k.any() else 0.0
    mx = mx if scale is None else scale           # a number that is zero but for rounding: relative to the largest of its kind
    b = _bound(label, mx)
    assert passes(d, b), (label, d, b, d / mx if mx else None)
    return d


# `rel` of a poke compared poke by poke, each relative to its OWN value (as the check the code came with did): the largest
# |py - ml| / |ml| over the pokes with a nonzero MATLAB value.  Strict: ten times the measured value on the machine of the
# record, one digit up; off a strict machine a stand-in, NOT measured, until a measuring run sets it.
EACH_STRICT = {"subset.w_rel": 1e-2, "pyroute.table.w_rel": 6e-2}      # measured 7.8e-4, 5.1e-3
EACH_OTHER = OTHER_EACH


def compare_each(label, py, ml_):
    py, ml_ = np.asarray(py, float), np.asarray(ml_, float)
    assert py.shape == ml_.shape and np.array_equal(np.isnan(py), np.isnan(ml_)), label
    k = np.isfinite(ml_) & (ml_ != 0)
    ratio = py[k] / ml_[k]
    measure(label, ratio, np.ones_like(ratio))               # |py/ml - 1|: the relative difference of each poke
    d = float(np.abs(ratio - 1.0).max()) if k.any() else 0.0
    s = EACH_STRICT[label]
    assert passes(d, tol(s, max(EACH_OTHER.get(label, OFF_STRICT_FACTOR * s), s))), (label, d, s)
    return d


_REC = {}


def R():
    """MATLAB's record of stage 6, loaded once."""
    if "R" not in _REC:
        _REC["R"] = scipy.io.loadmat(RECORD, squeeze_me=True)
    return _REC["R"]


def text(x):
    return str(x).strip()


def n_pokes():
    n = 0
    while "table_%d_w_rel" % (n + 1) in R():
        n += 1
    return n


def rec_col(f):
    return np.array([float(R()["table_%d_%s" % (q + 1, f)]) for q in range(n_pokes())])


def rec_txt(f):
    return [text(R()["table_%d_%s" % (q + 1, f)]) for q in range(n_pokes())]


def art_col(a, f):
    return np.array([t[f] for t in a["table"]], float)


# ======================================================================================== hand tests (no engine)
# All of the first group are not compared with MATLAB; the formulas are those of app/mmacos/design/runners/run_compare.m
# (e_truth_ :736-755, rodrigues_ :757-763, the metrics :578-589) and app/mmacos/src/+macos/+design/dmet_dfig.m.
def _two_squares():
    """Made up: segment 1 at the origin (triad = world), segment 2 at (2, 0, 0) with its triad turned 90 degrees about z
    (xhat = world y, yhat = -world x, zhat = world z).  One sensor point at (1, 0.5, 0) between them, two rows:
    row 0 the PISTON reading (signed axis +z for segment 2, -z for segment 1), row 1 the GAP reading (axis +x of
    segment 1's triad with sign -1, +x of segment 2's triad with sign +1).  Columns per segment: rot (3), trans (3)."""
    f1 = dict(name="S1", rpt=np.zeros(3), xhat=np.array([1.0, 0, 0]), yhat=np.array([0, 1.0, 0]),
              zhat=np.array([0, 0, 1.0]), lmon=1.0)
    f2 = dict(name="S2", rpt=np.array([2.0, 0, 0]), xhat=np.array([0, 1.0, 0]), yhat=np.array([-1.0, 0, 0]),
              zhat=np.array([0, 0, 1.0]), lmon=1.0)
    dedx = np.zeros((2, 12))
    dedx[0, 3:6] = [0, 0, -1]
    dedx[0, 9:12] = [0, 0, 1]
    dedx[1, 3:6] = [-1, 0, 0]
    dedx[1, 9:12] = [1, 0, 0]
    es = dict(dedx=dedx, nmeas=2, dof=6, nseg=2, meas_to_seg=np.array([[1.0, 1.0], [2.0, 2.0]]),
              axis=np.array([1.0, 2.0]), sensor_pos=np.array([[1.0, 1.0], [0.5, 0.5], [0.0, 0.0]]))
    seg = dict(nseg=2, seg_elts=[5, 6], frames=[f1, f2])
    return es, seg


def test_finite_rotation_kinematics_hand_calculation():
    es, seg = _two_squares()
    cbm, t = 0.5, 0.3                       # a metre-deck stand-in: BaseUnit = 0.5 m, poke of 0.3 rad (large on purpose)
    c, s = math.cos(t), math.sin(t)
    # segment 1 turned by t about its y: rho = (1, .5, 0); R_y = [[c,0,s],[0,1,0],[-s,0,c]] so (R-I) rho = (c-1, 0, -s).
    # piston row: a = (0,0,-1) -> (+s); with a translation of 1e-3 m along z: dlw = 2e-3 BaseUnits, a.dlw = -2e-3.
    de = C.e_truth(es, seg, cbm, 1, [0, t, 0], [0, 0, 1e-3])
    assert de[0] == pytest.approx(cbm * (s - 2e-3), rel=1e-13)
    # gap row: a = (-1,0,0) -> -(c-1) = 1 - c: SECOND order in t, which the linear model (dedx) reads as zero.
    de0 = C.e_truth(es, seg, cbm, 1, [0, t, 0], [0, 0, 0])
    assert de0[1] == pytest.approx(cbm * (1 - c), rel=1e-13)
    assert de0[0] == pytest.approx(cbm * s, rel=1e-13)
    assert abs(de0[0] - cbm * t) > 1e-3                      # not the linear value cbm * t = 0.15: the sine is in
    # segment 2 (triad turned 90 deg): a rotation t about ITS y is a rotation of -t about world x.
    # rho = (1,.5,0) - (2,0,0) = (-1,.5,0); R_x(-t) = [[1,0,0],[0,c,s],[0,-s,c]]: (R-I) rho = (0, .5(c-1), -.5 s).
    # piston row a = +z -> -.5 s; gap row a = Ts (1,0,0) = world y -> .5 (c-1).
    de2 = C.e_truth(es, seg, cbm, 2, [0, t, 0], [0, 0, 0])
    assert de2[0] == pytest.approx(cbm * (-0.5 * s), rel=1e-13)
    assert de2[1] == pytest.approx(cbm * 0.5 * (c - 1), rel=1e-13)
    # a translation in segment 2's triad x = world y by 1e-3 m: gap row reads a.dlw = (world y)(2e-3) -> cbm * 2e-3
    de3 = C.e_truth(es, seg, cbm, 2, [0, 0, 0], [1e-3, 0, 0])
    assert de3[1] == pytest.approx(cbm * 2e-3, rel=1e-13)
    assert de3[0] == 0.0


def test_rodrigues_is_a_rotation_about_the_axis():
    R_ = C.rodrigues([0.0, 0.0, 0.5])
    assert R_ @ [1.0, 0, 0] == pytest.approx([math.cos(0.5), math.sin(0.5), 0.0], abs=1e-15)
    assert np.allclose(R_ @ R_.T, np.eye(3), atol=1e-15)
    assert np.array_equal(C.rodrigues([0, 0, 0]), np.eye(3))
    # the (1 - cos) term: a quarter turn about z maps (1, 1, 0) to (-1, 1, 0); without that term the second-order part of
    # the rotation is missing and the vector is not carried to the right place
    q = C.rodrigues([0.0, 0.0, math.pi / 2]) @ [1.0, 1.0, 0.0]
    assert q == pytest.approx([-1.0, 1.0, 0.0], abs=1e-15)


def test_rms_is_the_root_of_the_mean_square():
    assert C.rms_([3.0, 4.0]) == pytest.approx(math.sqrt(12.5), rel=1e-15)
    assert C.rms_(np.array([[1.0, -1.0], [2.0, -2.0]])) == pytest.approx(math.sqrt(2.5), rel=1e-15)


def test_rel_measure_and_null_floor():
    dW_t = np.full((4, 4), np.nan)
    dW_l = np.full((4, 4), np.nan)
    dW_t[:2, :] = np.arange(8).reshape(2, 4) * 1e-9
    dW_l[:2, :] = dW_t[:2, :] * 1.1                          # 10 % too big, no common mean
    dl_t = np.array([1e-9, -2e-9, 0.0])
    dl_l = np.array([1e-9, -2.2e-9, 0.0])
    de_t = np.array([4e-9, 0.0])
    de_l = np.array([3e-9, 0.0])
    r = C.poke_metrics(dW_t, dW_l, dl_t, dl_l, de_t, de_l, 1e-12, rm_piston=False)
    # w: rms(wt - wl) / rms(wt) = 0.1 exactly (wl = 1.1 wt)
    assert r["w_rel"] == pytest.approx(0.1, rel=1e-12)
    assert r["w_rms_t"] == pytest.approx(math.sqrt(np.mean((np.arange(8) * 1e-9) ** 2)), rel=1e-12)
    # l: max|dl_t - dl_l| / max|dl_t| = 0.2e-9 / 2e-9; e: 1e-9 / 4e-9
    assert r["l_rel"] == pytest.approx(0.1, rel=1e-12)
    assert r["e_rel"] == pytest.approx(0.25, rel=1e-12)
    assert r["l_max_m"] == pytest.approx(2.2e-9) and r["e_max_m"] == pytest.approx(3e-9)
    # the piston is removed from BOTH sides over the common pixels: a pure offset in the model is then no error
    dW_l2 = dW_t + 5e-9
    r2 = C.poke_metrics(dW_t, dW_l2, dl_t, dl_t, de_t, de_t, 1e-12, rm_piston=True)
    assert r2["w_rel"] == pytest.approx(0.0, abs=1e-12)
    r3 = C.poke_metrics(dW_t, dW_l2, dl_t, dl_t, de_t, de_t, 1e-12, rm_piston=False)
    assert r3["w_rel"] > 0.5
    # null floor: a response under the floor (w, l) or exactly zero (e) is NaN, not an FD-noise ratio
    r4 = C.poke_metrics(dW_t * 1e-4, dW_l * 1e-4, dl_t * 1e-4, dl_l * 1e-4, de_t * 0, de_l, 1e-12, rm_piston=False)
    assert np.isnan(r4["w_rel"]) and np.isnan(r4["l_rel"]) and np.isnan(r4["e_rel"])
    r5 = C.poke_metrics(dW_t, dW_l, dl_t, dl_l, de_t, de_l, 1e-12, rm_piston=False)
    assert not np.isnan(r5["w_rel"]) and not np.isnan(r5["l_rel"]) and not np.isnan(r5["e_rel"])
    assert C.rel_txt_(float("nan")) == "null" and C.rel_txt_(0.00123) == "1.23e-03"


def test_zern_seg_eval_known_values():
    fr = dict(rpt=np.array([1.0, 0, 0]), xhat=np.array([1.0, 0, 0]), yhat=np.array([0, 1.0, 0]), lmon=2.0)
    # a point at local (u, v) = (0.3, 0.4) -> world (1 + 0.6, 0.8, 7): rho = 0.5, sin(theta) = 0.8, cos(theta) = 0.6
    P = np.array([[1.6], [0.8], [7.0]])
    # mode 5 (jj = 4): n = 2, m = 0, defocus 2 rho^2 - 1 = -0.5;  mode 4 (jj = 3): n = 2, m = -2: rho^2 sin(2 th) = .25 * .96
    # mode 6 (jj = 5): n = 2, m = +2: rho^2 cos(2 th) = .25 * (.36 - .64)
    # mode 8 (jj = 7): n = 3, m = -1: (3 rho^3 - 2 rho) sin th;  mode 9 (jj = 8): n = 3, m = +1: (3 rho^3 - 2 rho) cos th
    assert C.zern_seg_eval(fr, 5, P)[0] == pytest.approx(-0.5, abs=1e-15)
    assert C.zern_seg_eval(fr, 4, P)[0] == pytest.approx(0.25 * 0.96, abs=1e-15)
    assert C.zern_seg_eval(fr, 6, P)[0] == pytest.approx(0.25 * (0.36 - 0.64), abs=1e-15)
    assert C.zern_seg_eval(fr, 8, P)[0] == pytest.approx((3 * 0.125 - 2 * 0.5) * 0.8, abs=1e-15)
    assert C.zern_seg_eval(fr, 9, P)[0] == pytest.approx((3 * 0.125 - 2 * 0.5) * 0.6, abs=1e-15)
    # mode 13 (jj = 12): n = 4, m = 0, 6 rho^4 - 6 rho^2 + 1 = 6/16 - 6/4 + 1 = -0.125 (the fourth power, the second and the
    # zeroth in one sum: the radial powers go through the package's power function)
    assert C.zern_seg_eval(fr, 13, P)[0] == pytest.approx(-0.125, abs=1e-15)
    assert C.zern_seg_eval(fr, 1, P)[0] == 1.0                                  # piston: R = 1


def test_dmet_dfig_value_at_known_mount_points():
    es, seg = _two_squares()
    seg["frames"][0]["lmon"] = 2.0
    seg["frames"][1]["lmon"] = 4.0
    # one beam launched at (0.5, 0, 0) on segment 1 (element 5), pointing along +z; one from the hub (element 99)
    gm = dict(n=2, src_pts=np.array([[0.5, 5.0], [0.0, 0.0], [0.0, 0.0]]), tgt_pts=np.array([[0.5, 5.0], [0.0, 0.0],
                                                                                              [10.0, 10.0]]),
              src_elt=np.array([5, 99]), tgt_elt=np.array([99, 99]))
    cbm = 0.5
    out = C.dmet_dfig(seg, es, gm, z_names=["Elt 5 MonZern5", "Elt 6 MonZern5", "Elt 9 MonZern5"], unit_to_m=cbm)
    # defocus 2 rho^2 - 1.  Sensor (1, .5, 0): segment 1: u = 1/2, v = .25 -> rho^2 = .3125 -> -0.375; segment 2: d = (-1, .5, 0)
    # in the turned triad u = .5/4, v = 1/4 -> rho^2 = (1/64 + 1/16) = .078125 -> -0.84375.
    # Piston row: a.n = -1 for segment 1, +1 for segment 2.  Gap row: a.n = 0 (the axis lies in the face).
    assert out["dedz"][0, 0] == pytest.approx(-1 * (-0.375) * cbm, rel=1e-13)
    assert out["dedz"][0, 1] == pytest.approx(+1 * (-0.84375) * cbm, rel=1e-13)
    assert np.all(out["dedz"][1, :] == 0.0) and np.all(out["dedz"][:, 2] == 0.0)
    # beam 0: launcher (0.5, 0, 0) on segment 1: u = .5/2 = .25 -> 2 (.0625) - 1 = -.875;  -u.n = -1 (the beam runs along +z,
    # the face normal): the sign of the beam's term is the minus
    assert out["dldz"][0, 0] == pytest.approx(-1 * (-0.875) * cbm, rel=1e-13)
    assert out["dldz"][0, 0] > 0
    assert np.all(out["dldz"][1, :] == 0.0) and np.all(out["dldz"][:, 1:] == 0.0)
    assert list(out["src_seg"]) == [1, 0]
    assert out["dmdz"].shape == (2 + 2, 3)
    assert np.array_equal(out["dmdz"], np.vstack([out["dldz"], out["dedz"]]))


def test_an_unknown_poke_channel_is_refused():
    with pytest.raises(ValueError, match="unknown channel"):
        run_compare("a.in", "a.m", "j", "m", "o", "n", channels=["x", "gridz"])
    with pytest.raises(ValueError, match="piston"):
        run_compare("a.in", "a.m", "j", "m", "o", "n", piston="maybe")
    with pytest.raises(FileNotFoundError, match="seg_in"):
        run_compare("/nonexistent/a.in", HX, "j", "m", "o", "n")


def test_center_block_takes_the_center_tile_and_removes_the_piston():
    # made up: two fields on a 3 x 3 canvas of 4 x 4 tiles: C at tile (1, 1), UL at tile (0, 0); rows listed in field order
    ii = np.array([5, 6, 7, 1, 2])
    jj = np.array([5, 6, 8, 1, 2])
    ch = dict(J=np.array([[1.0, 10], [3.0, 14], [5.0, 18], [100.0, 0], [200.0, 0]]), names=["a", "b"], i=ii, j=jj,
              row_field=np.array([0, 0, 0, 1, 1]), field_table=np.array([[0, 0, 1, 1], [1e-3, 1e-3, 0, 0]]),
              field_names=["C", "UL"], trans_output="base", piston="kept", opd_ref="chief")
    B, i2, j2 = C.center_block(ch, 4, True)
    assert list(i2) == [1, 2, 3] and list(j2) == [1, 2, 4]            # tile offset (1 * 4) removed
    assert np.allclose(B, [[-2.0, -4.0], [0.0, 0.0], [2.0, 4.0]])      # column means (3, 14) removed
    B0, _, _ = C.center_block(ch, 4, False)
    assert np.array_equal(B0, ch["J"][:3])
    with pytest.raises(ValueError):
        C.center_block(ch, 3, True)                                    # a 3 x 3 canvas cannot hold those indices


def test_dwdx_cols_marks_a_body_without_channels():
    ch = dict(names=["Elt 1 Rx", "Elt 1 Ry", "Elt 1 Rz", "Elt 1 Tx", "Elt 1 Ty", "Elt 1 Tz"])
    cm, nochan = C.dwdx_cols(ch, [1, 2], 1.0)
    assert list(cm[:6]) == [0, 1, 2, 3, 4, 5] and nochan == [2] and np.all(cm[6:] == -1)
    J = np.arange(12.0).reshape(2, 6) + 1
    ch.update(trans_output="base")
    D = C._cols(J, cm, ch, 0.5)                                         # translation columns per BaseUnit -> per metre
    assert np.allclose(D[:, 3], J[:, 3] / 0.5) and np.allclose(D[:, 0], J[:, 0]) and np.all(D[:, 6:] == 0)


def test_body_and_segment_names():
    assert [C.body_name(k, 7, [1, 2, 3, 4, 5, 6, 7, 8, 9]) for k in (1, 7, 8, 9)] == ["Seg 1", "Seg 7", "hub e8", "aft e9"]
    seg = dict(seg_elts=[5, 6, 7])
    assert C.seg_name(6, seg) == "Seg 2" and C.seg_name(9, seg) == "elt 9"


# ------------------------------------------------------------------------------------------------ dmet_dfig, grid branch
def _two_segments():
    f1 = dict(name="S1", rpt=np.zeros(3), xhat=np.array([1.0, 0, 0]), yhat=np.array([0, 1.0, 0]), zhat=np.array([0, 0, 1.0]),
              lmon=1.0)
    f2 = dict(name="S2", rpt=np.array([5.0, 0, 0]), xhat=np.array([1.0, 0, 0]), yhat=np.array([0, 1.0, 0]),
              zhat=np.array([0, 0, 1.0]), lmon=1.0)
    dedx = np.zeros((2, 12))
    dedx[0, 3:6] = [0, 0, -1]               # piston row, segment 1
    dedx[0, 9:12] = [0, 0, 1]
    dedx[1, 3:6] = [0, 0, 1]                # second row, segment 1 only (a . n = +1)
    es = dict(dedx=dedx, nmeas=2, dof=6, nseg=2, meas_to_seg=np.array([[1.0, 2.0], [1.0, 0.0]]),
              axis=np.array([1.0, 1.0]), sensor_pos=np.array([[0.2, 3.0], [0.0, 0.0], [0.0, 0.0]]))
    return es, dict(nseg=2, seg_elts=[5, 6], frames=[f1, f2])


def _sgb_ramp(N=5, gdx=1.0):
    """Made up: segment 5: map 1 = 10 * u + v (u the first grid axis), mask all but the corner pixels (1,1) and (N,N)."""
    c = (N + 1) / 2
    I, J = np.meshgrid(np.arange(1, N + 1), np.arange(1, N + 1), indexing="ij")
    B = np.stack([10.0 * (I - c) * gdx + (J - c) * gdx, np.ones((N, N))], axis=2)
    mask = np.ones((N, N), bool)
    mask[0, 0] = mask[-1, -1] = False
    return dict(N=N, gdx=gdx, seg=[dict(iElt=5, B=B, mask=mask, pMon=np.zeros(3), xData=np.array([1.0, 0, 0]),
                                         yData=np.array([0, 1.0, 0]))])


def test_grid_eval_bilinear_inside_nearest_inside_mask_outside():
    sample = C.grid_eval(_sgb_ramp())
    P = np.array([[0.25, -1.3, 2.0, 9.0], [0.5, 0.25, 2.0, 9.0], [0.0, 0.0, 0.0, 0.0]])
    z = sample(5, 1, P)
    assert z[0] == pytest.approx(10 * 0.25 + 0.5, rel=1e-13)            # exact on a linear map
    assert z[1] == pytest.approx(10 * -1.3 + 0.25, rel=1e-13)
    # (2, 2) is pixel (5, 5), masked out, and i0 = N: nearest in-mask pixels (5, 4) and (4, 5) tie; MATLAB's min over
    # find(mask) takes the first in column-major order, (5, 4) = 10 * 2 + 1 = 21 ((4, 5) would read 12)
    assert z[2] == pytest.approx(21.0, rel=1e-13)
    assert z[3] == pytest.approx(21.0, rel=1e-13)                       # far outside: the same tie, the same pixel
    assert np.all(sample(5, 2, P) == 1.0)                                # map 2 is 1 everywhere
    with pytest.raises(ValueError, match="no grid basis"):
        sample(6, 1, P)


def test_dmet_dfig_grid_columns_match_hand_calculation_and_ignore_other_elements():
    es, seg = _two_segments()
    sgb = _sgb_ramp()
    cbm = 0.5
    out = C.dmet_dfig(seg, es, None, g_names=["Elt 5 Grid1", "Elt 5 Grid2"], sgb=sgb, unit_to_m=cbm)
    assert out["dldg"].shape == (0, 2) and out["dedg"].shape == (2, 2)
    # sensor 0 at (0.2, 0, 0) on segment 5 (a . n = -1, the piston row): map 1 = 10 * 0.2 = 2, map 2 = 1
    assert out["dedg"][0, 0] == pytest.approx(-1 * 2.0 * cbm, rel=1e-13)
    assert out["dedg"][0, 1] == pytest.approx(-1 * 1.0 * cbm, rel=1e-13)
    assert out["dedg"][1, 0] == pytest.approx(+1 * 0.0 * cbm, abs=1e-15)   # row 1 sits at (3, 0, 0): outside, nearest pixel
    assert out["dmdgrid"].shape == (2, 2) and np.array_equal(out["dmdgrid"], out["dedg"])
    with pytest.raises(ValueError, match="no grid basis for elt 6"):       # a segment with sensors but no basis: refused
        C.dmet_dfig(seg, es, None, g_names=["Elt 6 Grid1"], sgb=sgb)
    es2 = dict(es, meas_to_seg=np.array([[1.0, 1.0], [1.0, 0.0]]))
    out2 = C.dmet_dfig(seg, es2, None, g_names=["Elt 9 Grid1", "Elt 5 Grid1"], sgb=sgb, unit_to_m=cbm)
    assert np.all(out2["dedg"][:, 0] == 0.0) and out2["dedg"][0, 1] != 0.0    # a non-segment element: a zero column, no error
    with pytest.raises(ValueError, match="Grid channel"):
        C.dmet_dfig(seg, es, None, g_names=["Elt 5 MonZern1"], sgb=sgb)
    with pytest.raises(ValueError, match="sgb"):
        C.dmet_dfig(seg, es, None, g_names=["Elt 5 Grid1"])


# ------------------------------------------------------------------------------------------------ loaders
def test_the_loader_reads_the_grid_leg_of_the_record():
    """The three legs of MATLAB's record `s4_ref.mat`: shapes, names, the field and the basis, all read from the record."""
    M = scipy.io.loadmat(JAC, squeeze_me=True)
    J = C.load_jac_compare(JAC)
    g, z, x = J["grid"], J["z"], J["x"]
    assert g["J"].shape == M["og_dwdgall"].shape and z["J"].shape == M["oz_dwdzall"].shape and x["J"].shape == M["ox_dwdxall"].shape
    names = [text(v) for v in np.atleast_1d(M["og_channel_names"])]
    assert g["names"] == names and g["names"][0] == "Elt 1 Grid1" and g["names"][-1] == "Elt 7 Grid6"
    assert g["field_names"] == [text(v) for v in np.atleast_1d(M["og_field_names"])]
    nseg = np.atleast_1d(M["og_sgb_seg_elts"]).size
    assert len(g["sgb"]["seg"]) == nseg == 7
    assert g["delta"] == float(M["og_delta"]) == 1e-6 and g["grid_rx"].endswith("s4_grid.in")
    N = M["og_per_field_w_nom_2d_1"].shape[0]
    B, ii, jj = C.center_block(g, N, False)
    assert B.shape == M["og_per_field_dwdg_1"].shape and ii.min() >= 1 and ii.max() <= N and jj.min() >= 1 and jj.max() <= N
    assert np.array_equal(B, M["og_per_field_dwdg_1"])                  # the center field's rows are the record's block
    assert x["trans_output"] == "base" and x["piston"] == "kept" and x["opd_ref"] == "chief"


def test_the_loader_reads_the_grid_leg_of_a_python_harvest_with_its_basis():
    """Made up: a tiny harvest dictionary (three rows, one field) carrying the record's basis."""
    sgb = G.sgb_from_ref(JAC)
    jac = dict(dwdx_J=np.zeros((3, 6)), dwdx_names=np.array(["Elt 1 Rx"] * 6, dtype=object), dwdx_i=np.array([1, 2, 3]),
               dwdx_j=np.array([1, 1, 1]), dwdx_row_field=np.zeros(3, int), dwdx_field_table=np.array([[0.0, 0, 0, 0]]),
               dwdx_field_names=np.array(["C"], dtype=object),
               dwdgrid_J=np.ones((3, 2)), dwdgrid_names=np.array(["Elt 1 Grid1", "Elt 1 Grid2"], dtype=object),
               dwdgrid_i=np.array([1, 2, 3]), dwdgrid_j=np.array([1, 1, 1]), dwdgrid_row_field=np.zeros(3, int),
               dwdgrid_field_table=np.array([[0.0, 0, 0, 0]]), dwdgrid_field_names=np.array(["C"], dtype=object),
               meta=dict(piston="keep", opd_ref="chief", grid_deck="y_grid.in", delta_g=1e-6))
    jac.update(G.sgb_to_arrays(sgb))
    g = C.load_jac_compare(jac)["grid"]
    assert g["names"] == ["Elt 1 Grid1", "Elt 1 Grid2"] and g["grid_rx"] == "y_grid.in" and g["delta"] == 1e-6
    assert np.array_equal(g["sgb"]["seg"][2]["B"], sgb["seg"][2]["B"])
    assert C.load_jac_compare({k: v for k, v in jac.items() if not k.startswith("dwdgrid")})["grid"] is None
    with pytest.raises(ValueError, match="dwdx_J"):
        C.load_jac_compare({"dwdz_J": np.zeros((1, 1))})


def test_the_met_loader_reads_the_record_and_a_dictionary():
    r = scipy.io.loadmat(MET, squeeze_me=True)
    M = C.load_met_compare(MET, metopt_in=METOPT_IN)
    assert np.array_equal(M["dedx"], r["dedx"]) and np.array_equal(M["dldx"], r["dldx"])
    assert np.array_equal(M["dldx_opt"], r["dldx_opt"]) and M["bodies"] == [int(b) for b in np.atleast_1d(r["bodies"])]
    assert M["metopt_in"] == METOPT_IN
    with pytest.raises(ValueError, match="lacks dedx"):
        C.load_met_compare({"dldx": 1, "bodies": [1], "met_in": "a"})


# ======================================================================================== the runner on the record (engine)
def _run_record(out, name, **kw):
    session.macos(128)
    return run_compare(DECK, HX, JAC, MET, str(out), name, metopt_in=METOPT_IN, grid_rx=GRID_DECK, model_size=128,
                       verbose=False, **kw)


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    """`run_compare` on the record's inputs, all three channels, about five seconds."""
    d = tmp_path_factory.mktemp("compare")
    return d, _run_record(d, "fx")


pytestmark_engine = pytest.mark.needs_macos


@pytest.mark.needs_macos
def test_structure_names_and_counts_equal_the_record(runs):
    d, a = runs
    r = R()
    n = n_pokes()
    assert len(a["table"]) == n == 152
    assert [t["chan"] for t in a["table"]] == rec_txt("chan")
    assert [t["label"] for t in a["table"]] == rec_txt("label")
    for f in ("body", "dof"):
        assert np.array_equal(art_col(a, f), rec_col(f)), f
    counts = {c: sum(1 for t in a["table"] if t["chan"] == c) for c in ("x", "z", "grid")}
    assert counts == {"x": 54, "z": 56, "grid": 42}
    assert a["channels"] == [text(c) for c in np.atleast_1d(r["channels"])] == ["x", "z", "grid"]
    for k in ("bodies", "dofs", "u_bodies", "u_cols"):
        assert np.array_equal(np.asarray(a[k]), np.atleast_1d(r[k])), k
    assert list(a["u_cols"]) == list(range(1, 49)) and list(a["u_bodies"]) == list(range(1, 9))    # 1-BASED, as MATLAB's
    for k in ("poke_rot", "poke_trans", "poke_fig"):
        assert a[k] == float(r[k]) == 1e-7
    assert np.asarray(a["dwdu"]).shape == np.asarray(r["dwdu"]).shape == (3326, 48)
    for k in ("dldz", "dedz", "dmdz", "dldg", "dedg", "dmdgrid"):
        assert np.asarray(a[k]).shape == np.asarray(r[k]).shape, k
    assert np.asarray(a["dmdz"]).shape == (48 + 72, 56) and np.asarray(a["dmdgrid"]).shape == (48 + 72, 42)
    assert np.array_equal(a["dmdz"], np.vstack([a["dldz"], a["dedz"]]))
    assert np.array_equal(a["dmdgrid"], np.vstack([a["dldg"], a["dedg"]]))
    assert a["cbm"] == 1.0


def _exports(a):
    r = R()
    for k in ("dwdu", "dldz", "dedz", "dmdz", "dldg", "dedg", "dmdgrid"):
        compare(k, a[k], r[k])


@pytest.mark.needs_macos
def test_exports_against_the_record(runs):
    """`dwdu` (the control bodies' columns of the record's Jacobian, in SI) and the figure-sensing blocks `dldz`, `dedz`,
    `dmdz`, `dldg`, `dedg`, `dmdgrid` (the mode and the influence maps at the mount points; the l and e rows of the model for
    the z and grid pokes).  No exit-pupil step enters them."""
    d, a = runs
    _exports(a)


def _table_but_w(a):
    for f, lab in (("poke", "table.poke"), ("l_max_t", "table.l_max_t"), ("l_rel", "table.l_rel"),
                   ("e_max_t", "table.e_max_t"), ("e_rel", "table.e_rel"), ("l_max_m", "table.l_max_m"),
                   ("e_max_m", "table.e_max_m")):
        compare(lab, art_col(a, f), rec_col(f))


@pytest.mark.needs_macos
def test_table_of_l_and_e_against_the_record(runs):
    """The engine's response of the laser lengths and the edge readings and the model's, and `rel` of both, for every poke
    (the pupil step does not enter them)."""
    d, a = runs
    _table_but_w(a)


@pytest.mark.needs_macos
def test_table_of_w_against_the_record(runs):
    """The engine's wavefront response (rms) and `rel` of every poke, with the null floor (NaN places equal), on the sphere the
    harvest read on (the module takes the exit-pupil step itself)."""
    d, a = runs
    compare("table.w_rms_t", art_col(a, "w_rms_t"), rec_col("w_rms_t"))
    compare("table.w_rel", art_col(a, "w_rel"), rec_col("w_rel"))


@pytest.mark.needs_macos
def test_worst_values_and_the_null_count_against_the_record(runs):
    d, a = runs
    r = R()
    for c in ("x", "z", "grid"):
        for f in ("w", "l", "e"):
            k = "worst_%s_%s" % (c, f)
            compare("worst.%s.%s" % (c, f), np.array([a["worst"][c][f]]), np.array([float(r[k])]))
    for f in ("w", "l", "e"):
        compare("worst." + f, np.array([a["worst"][f]]), np.array([float(r["worst_" + f])]))
    # the null floor: the pokes below it, and which ones (the NaN places of `w_rel`)
    nnull = int(np.isnan(art_col(a, "w_rel")).sum())
    assert nnull == int(np.isnan(rec_col("w_rel")).sum()) == 4
    assert np.array_equal(np.isnan(art_col(a, "w_rel")), np.isnan(rec_col("w_rel")))
    assert "(4 poke(s) below the 0.001 nm response floor" in open(a["report"]).read()
    # the z and grid pokes: the engine's l and e are rigid-zero, so `rel` of both is null for every one of them
    for c in ("z", "grid"):
        sel = [t for t in a["table"] if t["chan"] == c]
        assert all(np.isnan(t["l_rel"]) and np.isnan(t["e_rel"]) for t in sel)
        assert np.isnan(a["worst"][c]["l"]) and np.isnan(a["worst"][c]["e"])
    # a hub or an aft element has no edge sensors: the x pokes of body 8 and 9 have e_max_t == 0, `e_rel` null
    hub = [t for t in a["table"] if t["chan"] == "x" and t["label"].startswith("hub e8")]
    assert len(hub) == 6 and all(np.isnan(t["e_rel"]) and t["e_max_t"] == 0.0 for t in hub)


# ------------------------------------------------------------------------------------------------ the printed report
NUM = re.compile(r"null|[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?")


def _lines(path, kind):
    """The poke lines of a report ('x' or 'fig') and the summary lines, as (label, [numbers])."""
    out = []
    for ln in open(path).read().split("\n"):
        if kind == "x" and re.search(r"\| l\s+\S+ nm \(rel", ln):
            out.append(ln)
        elif kind == "fig" and re.search(r"\| l mdl", ln):
            out.append(ln)
        elif kind == "sum" and re.match(r"\s+(x|z|grid)\s+\(\s*\d+ pokes\)", ln):
            out.append(ln)
    return out


def _numbers(ln):
    head = re.match(r"\s+(.*?)\s+w\s", ln) if "pokes)" not in ln else None
    body = ln[head.end() - 1:] if head else ln.split(":", 1)[-1] if ":" in ln else ln
    body = re.sub(r"\((Seg|hub|aft|elt)[^)]*\)", "", body)
    return [float("nan") if t == "null" else float(t) for t in NUM.findall(body)], [t == "null" for t in NUM.findall(body)]


def _unit(v):
    """One unit of the third significant digit of a printed number (the report prints three)."""
    return 10.0 ** (math.floor(math.log10(abs(v))) - 2) if v != 0 and np.isfinite(v) else 1.0


REL_COLUMNS = {"x": (1, 3, 5), "fig": (1,), "sum": ()}     # the `rel` tokens of a line (the position among its numbers)


@pytest.mark.needs_macos
def test_printed_report_numbers_against_the_records_report(runs):
    """The numbers of the per-poke lines and the summary lines of `s6_report.txt` against this report's, each read from the text
    (three significant digits are printed): the same labels, the same `null` places, and every number within a bound in units of
    the last printed digit; the differences go through `measure` in those units.  A `rel` is held in the units of the largest
    `rel` of its column of the report, not of its own digits: the `rel` of `e` for a translation is exactly linear in the engine,
    so it is rounding noise (1e-16 against 5.7e-8) and its printed digits are not meaningful."""
    d, a = runs
    for kind in ("x", "fig", "sum"):
        mine, theirs = _lines(a["report"], kind), _lines(REPORT, kind)
        assert len(mine) == len(theirs) and len(mine) > 0, (kind, len(mine), len(theirs))
        rows = []
        for p, q in zip(mine, theirs):
            assert re.sub(r"\s+", " ", p.split(" w ")[0]) == re.sub(r"\s+", " ", q.split(" w ")[0]), (p, q)
            (pn, pnull), (qn, qnull) = _numbers(p), _numbers(q)
            assert len(pn) == len(qn) and pnull == qnull, (p, q)
            rows.append((pn, qn))
        py_u, ml_u = [], []
        for c in range(len(rows[0][1])):
            col = [qn[c] for pn, qn in rows if np.isfinite(qn[c])]
            big = max(col) if col else 0.0
            for pn, qn in rows:
                if np.isfinite(qn[c]):
                    u = _unit(big) if c in REL_COLUMNS[kind] else _unit(qn[c])
                    py_u.append(pn[c] / u)
                    ml_u.append(qn[c] / u)
        py_u, ml_u = np.array(py_u), np.array(ml_u)
        measure("report.%s lines (units of the last printed digit)" % kind, py_u, ml_u)
        dmax = float(np.abs(py_u - ml_u).max())
        assert passes(dmax, tol(REPORT_UNITS_STRICT[kind], max(REPORT_UNITS_OTHER[kind], REPORT_UNITS_STRICT[kind]))), (kind, dmax)


# Bounds in units of the last printed digit (three digits).  Strict: the measured value ten times, one digit up, 0 where the
# printed numbers are EQUAL.  Measured on the machine of the record: per-poke lines of the x pokes 1.33e-6 units (the one
# difference is the rounding noise of `rel` of `e`, held in the units of its column's largest) / 2e-5; figure-poke lines 0;
# summary lines 0.  Off a strict machine ten times the worst of one Apple-silicon Mac, 2026-12-29 (50, 0.01 and 9 units),
# one digit up.
REPORT_UNITS_STRICT = {"x": 2e-5, "fig": 0.0, "sum": 0.0}
REPORT_UNITS_OTHER = OTHER_UNITS


@pytest.mark.needs_macos
def test_the_open_question_of_the_grid_pokes_is_stated_and_held(runs):
    """The library lists an open engine question for the grid channel (`run_compare.m:509-522`): the engine's grid response is
    not proportional across sub-micron amplitudes, so the linear model (a central difference at 1e-6 BaseUnits) does not
    predict a forward poke of 100 nm well.  The runner's own line is `NOTE (grid w rel)` ... `flagged for engine review`; this
    report carries it word for word.  Measured on the record's deck (the record's `worst`): grid w 1.476e-2 against 3.0e-3
    for the rigid-body pokes and 9.4e-4 for the figure modes, 4.96 and 15.8 times worse."""
    d, a = runs
    mine = open(a["report"]).read()
    theirs = open(REPORT).read()
    note = re.search(r"    NOTE \(grid w rel\).*?do not show this\.\n", theirs, re.S)
    assert note, "the note is not in MATLAB's report"
    assert note.group(0) in mine, "this report does not carry the runner's own note"
    assert "engine's grid-surface response is NOT proportional" in mine
    w = {c: a["worst"][c]["w"] for c in ("x", "z", "grid")}
    assert w["grid"] > 4 * w["x"] and w["grid"] > 10 * w["z"], w
    r = R()
    assert float(r["worst_grid_w"]) > 4 * float(r["worst_x_w"]) and float(r["worst_grid_w"]) > 10 * float(r["worst_z_w"])


@pytest.mark.needs_macos
def test_the_jacobians_pupil_against_the_engines_mask(runs):
    """The report's "jac mask mismatch" count: the pixels where the Jacobian's pupil (the rows of its center field) and the
    engine's `opd_mask` differ.  The record's count is 0 and so is this one, in the report and in the result."""
    d, a = runs
    mm = re.search(r"jac mask mismatch (\d+) px", open(REPORT).read())
    mine = re.search(r"jac mask mismatch (\d+) px", open(a["report"]).read())
    assert mm and mine and int(mine.group(1)) == int(mm.group(1)) == a["nover"] == 0
    assert re.search(r"baseline: 666 OPD pixels", open(a["report"]).read())
    assert int(re.search(r"baseline: (\d+) OPD pixels", open(REPORT).read()).group(1)) == 666


@pytest.mark.needs_macos
def test_the_pupil_mismatch_count_counts_a_missing_row(tmp_path):
    """Made up: the record's Jacobian with the first row of its center field taken out (one pupil pixel the Jacobian does not
    hold): the count is 1, in the result and in the report, with its own line."""
    J = C.load_jac_compare(JAC)
    x = dict(J["x"])
    icf = x["field_names"].index("C")
    first = int(np.nonzero(x["row_field"] == icf)[0][0])
    keep = np.arange(x["J"].shape[0]) != first
    for k in ("J", "i", "j", "row_field"):
        x[k] = x[k][keep]
    session.macos(128)
    a = run_compare(DECK, HX, {"x": x, "z": None, "grid": None}, MET, str(tmp_path), "m", metopt_in=METOPT_IN, model_size=128,
                    bodies=[1], dofs=[1], control=[1], verbose=False)
    assert a["nover"] == 1
    rep = open(a["report"]).read()
    assert "jac mask mismatch 1 px" in rep and "differ at 1 pixels" in rep


@pytest.mark.needs_macos
def test_a_subset_of_pokes_and_the_saved_files(tmp_path):
    """A few pokes of each channel on the record (the 1-BASED `bodies` and `dofs`, `z_pokes`; the grid channel pokes every
    channel of the jac): the table, `dwdu` and the saved `.npz` and `.mat` equal what was returned."""
    session.macos(128)
    a = run_compare(DECK, HX, JAC, MET, str(tmp_path), "t", metopt_in=METOPT_IN, grid_rx=GRID_DECK, model_size=128,
                    bodies=[1, 8], dofs=[1, 4], z_pokes=["Elt 1 MonZern4"], verbose=False)
    T = {t["label"]: t for t in a["table"]}
    assert [t["label"] for t in a["table"]][:5] == ["Seg 1 Rx +100 nrad", "Seg 1 Tx +100 nm", "hub e8 Rx +100 nrad",
                                                     "hub e8 Tx +100 nm", "Seg 1 Z4 +100 nm"]
    assert len(a["table"]) == 4 + 1 + 42
    # the same numbers as the whole run's entries of the record
    labs3 = ("Seg 1 Rx +100 nrad", "Seg 1 Tx +100 nm", "Seg 1 Z4 +100 nm")
    q3 = [rec_txt("label").index(lab) for lab in labs3]
    compare("subset.w_rms_t", [T[lab]["w_rms_t"] for lab in labs3], rec_col("w_rms_t")[q3])
    # `rel` is a difference of two close numbers and the engine keeps the rounding of the pokes it did before: this subset
    # pokes in another order than the record's whole run; each poke held relative to its own value
    compare_each("subset.w_rel", [T[lab]["w_rel"] for lab in labs3], rec_col("w_rel")[q3])
    assert np.isnan(T["hub e8 Rx +100 nrad"]["e_rel"])                    # a hub has no edge sensors: null
    assert 20e-9 < T["Seg 1 Rx +100 nrad"]["w_rms_t"] < 28e-9             # the engine moves by about 24 nm rms for 100 nrad
    z = T["Seg 1 Z4 +100 nm"]
    assert 1e-5 < z["w_rel"] < 1e-2 and np.isnan(z["l_rel"]) and np.isnan(z["e_rel"])
    assert a["dwdu"].shape == np.asarray(R()["dwdu"]).shape and list(a["u_cols"]) == list(range(1, 49))
    assert a["dmdz"].shape == np.asarray(R()["dmdz"]).shape
    z_ = C.load_compare_npz(os.path.join(str(tmp_path), "t_compare.npz"))
    assert np.array_equal(z_["dwdu"], a["dwdu"]) and z_["table_w_rel"].shape == (len(a["table"]),)
    M = scipy.io.loadmat(os.path.join(str(tmp_path), "t_compare.mat"), squeeze_me=True)
    assert np.allclose(M["dmdz"], a["dmdz"]) and "worst_x_w" in M and "worst_grid_w" in M
    rep = open(os.path.join(str(tmp_path), "t_compare_report.txt")).read()
    assert "[3] worst engine-vs-linear agreement per channel:" in rep and re.search(r"x\s+\(\s*4 pokes\)", rep)


@pytest.mark.needs_macos
def test_the_engine_is_put_at_the_asked_size(tmp_path):
    """Not compared with MATLAB: as `run_sensitivities` and `run_met`, `run_compare` puts the engine at exactly `model_size`
    through `engine_at`, also when the session ran at a larger one (started at 256 here, asked 128)."""
    session.macos(256)
    assert session.size() >= 256
    run_compare(DECK, HX, JAC, MET, str(tmp_path), "s", channels=["x"], metopt_in=METOPT_IN, model_size=128, bodies=[1],
                dofs=[1], control=[1], verbose=False)
    assert session.size() == 128


@pytest.mark.needs_macos
def test_the_grid_deck_that_does_not_fit_the_engine_is_refused(tmp_path):
    """Not compared with MATLAB: a grid deck whose grids the engine's model is too small for stops with a message (the
    engine prints "grid NOT loaded"); asked for model size 128 the record's deck fits, so the refusal is made up here by
    a jac whose basis is missing: a jac without `sgb` raises, as the module's docstring says."""
    J = C.load_jac_compare(JAC)
    g = dict(J["grid"])
    g["sgb"] = None
    session.macos(128)
    with pytest.raises(ValueError, match="influence basis"):
        run_compare(DECK, HX, {"x": J["x"], "z": None, "grid": g}, MET, str(tmp_path), "g", channels=["grid"],
                    metopt_in=METOPT_IN, grid_rx=GRID_DECK, model_size=128, verbose=False)
    with pytest.raises(FileNotFoundError, match="grid-augmented Rx"):
        run_compare(DECK, HX, JAC, MET, str(tmp_path), "g", channels=["grid"], metopt_in=METOPT_IN,
                    grid_rx=os.path.join(str(tmp_path), "none.in"), model_size=128, verbose=False)


# ======================================================================================== the exit-pupil step
class FakeM:
    """Made up: the part of the binding the step uses.  Records every call; `fex` raises when `fail` is set."""

    def __init__(self, n_elt=10, ep_type="Return", fail=None):
        self.calls, self.n_elt, self.ep_type, self.fail = [], n_elt, ep_type, fail

    def stop(self, n):
        self.calls.append(("stop", n))

    def stop_obj(self, x, y, z):
        self.calls.append(("stop_obj", x, y, z))

    def modify(self):
        self.calls.append(("modify",))

    def fex(self, ax):
        self.calls.append(("fex", ax))
        if self.fail:
            raise Exception(self.fail)

    def num_elt(self):
        return self.n_elt

    def elt_info(self, k):
        assert k == self.n_elt - 1
        return {"type": self.ep_type}


def _deck(tmp_path, apstop):
    f = tmp_path / "d.in"
    f.write_text("nElt= 3\n" + ("" if apstop is None else "         ApStop=  %s\n" % apstop) + "EltName= m1\n")
    return str(f)


@pytest.mark.parametrize("stamp", [{}, {"reset_xp": None}, {"reset_xp": []}, {"reset_xp": np.zeros(0)}, {"reset_xp": False},
                                   {"reset_xp": np.bool_(False)}, {"reset_xp": "no-effect"}, {"reset_xp": "No-Effect"}])
def test_exit_pupil_without_a_finder_run_in_the_harvest_leaves_the_engine_alone(stamp):
    """Made up stamps (not MATLAB's record).  MATLAB's 'file' verdict: no stamp, an empty one, false, or 'no-effect' (the
    harvest's finder wrote nothing): the prescription's own sphere is used, and the engine is not touched."""
    m = FakeM()
    assert XP.harvest_exit_pupil(m, dict(stamp, stop_elt=3), "run_compare", "unused.in") == "file"
    assert m.calls == []


def test_exit_pupil_of_a_harvest_that_used_pupil_find_warns_and_reads_the_decks_sphere():
    """Made up: `reset_xp_method` 'pupil_find' is not repeated; the warning carries MATLAB's identifier."""
    m = FakeM()
    with pytest.warns(DesignWarning) as w:
        how = XP.harvest_exit_pupil(m, dict(reset_xp=True, reset_xp_method="pupil_find"), "run_compare", "unused.in")
    assert how == "file (the harvest used pupil_find)" and m.calls == []
    assert w[0].message.identifier == "run_compare:exitPupil" and "pupil_find" in str(w[0].message)
    assert XP.xp_text(how) == "the prescription's own (the harvest used pupil_find)"


def test_exit_pupil_stop_is_the_harvests_then_the_decks(tmp_path):
    """Made up stamps and decks.  The stamped element wins over the stamped object position, which wins over the deck's
    `ApStop=` (object form with three numbers, element form with one whole number); a deck with neither a usable
    `ApStop=` line leaves the stop as it is.  Every time the order is: stop, modify, finder, modify."""
    ok = dict(reset_xp=True)
    m = FakeM()
    assert XP.harvest_exit_pupil(m, dict(ok, stop_elt=3, stop_obj_pos=[1, 2, 3]), "w", "unused.in") == "finder"
    assert m.calls == [("stop", 3), ("modify",), ("fex", 1), ("modify",)]
    m = FakeM()
    XP.harvest_exit_pupil(m, dict(ok, stop_elt=[], stop_obj_pos=[0.5, 1.5, -2.0]), "w", "unused.in")
    assert m.calls == [("stop_obj", 0.5, 1.5, -2.0), ("modify",), ("fex", 1), ("modify",)]
    for ap, first in (("0.0E+00 0.0E+00 1.0E+00", ("stop_obj", 0.0, 0.0, 1.0)), ("4", ("stop", 4)),
                      ("0 0 0   % the primary", ("stop_obj", 0.0, 0.0, 0.0))):
        m = FakeM()
        XP.harvest_exit_pupil(m, dict(ok), "w", _deck(tmp_path, ap))
        assert m.calls == [first, ("modify",), ("fex", 1), ("modify",)], ap
    for ap in (None, "2.5", "0"):                      # no line, a fraction, zero: no stop is issued
        m = FakeM()
        assert XP.harvest_exit_pupil(m, dict(ok), "w", _deck(tmp_path, ap)) == "finder"
        assert m.calls == [("modify",), ("fex", 1), ("modify",)], ap


@pytest.mark.parametrize("axis, expect", [("centroid", 0), ("chief", 1), (None, 1)])
def test_exit_pupil_finder_axis_follows_the_stamp(axis, expect):
    """Made up: the finder runs on the chief-ray axis unless the harvest used the centroid.  A method that is not
    `pupil_find` (here the old `sxp`, and a string stamp) still runs the finder, as MATLAB's does."""
    m = FakeM()
    st = dict(reset_xp=True, stop_elt=2)
    if axis:
        st["fex_axis"] = axis
    assert XP.harvest_exit_pupil(m, st, "w", "unused.in") == "finder"
    assert ("fex", expect) in m.calls
    m = FakeM()
    assert XP.harvest_exit_pupil(m, dict(reset_xp="yes", reset_xp_method="sxp", stop_elt=2), "w", "x.in") == "finder"


@pytest.mark.parametrize("ep_type, kind", [("Return", "noStop"), ("Reference", "noStop"), ("Reflector", "noPupilElt")])
def test_exit_pupil_when_the_finder_cannot_run_warns_and_reads_the_decks_sphere(ep_type, kind):
    """Made up: the engine refuses.  Element nElt-1 a Return or Reference surface: no stop (`noStop`); anything else: no pupil
    element (`noPupilElt`); both give MATLAB's 'file (the finder could not run here)' and its warning."""
    m = FakeM(ep_type=ep_type, fail="'fex' threw an exception - stop set?")
    with pytest.warns(DesignWarning) as w:
        how = XP.harvest_exit_pupil(m, dict(reset_xp=True, stop_elt=2), "run_simulator", "unused.in")
    assert how == "file (the finder could not run here)"
    assert w[0].message.identifier == "run_simulator:exitPupil" and kind in str(w[0].message)
    assert XP.xp_text(how) == "the prescription's own (the finder could not run here)"
    assert m.calls[-1] == ("fex", 1)                     # the second modify was not reached


def test_exit_pupil_another_failure_of_the_finder_is_raised():
    """Made up: a deck of three elements cannot be read by the finder (a failure that is neither of MATLAB's two): re-raised."""
    with pytest.raises(Exception, match="not more than 3"):
        XP.harvest_exit_pupil(FakeM(n_elt=3, fail="'fex': not more than 3 surfaces defined"),
                              dict(reset_xp=True, stop_elt=1), "w", "unused.in")


def test_exit_pupil_words_of_the_report():
    assert XP.xp_text("finder") == "placed by the finder, as in the harvest"
    assert XP.xp_text("file") == "the prescription's own"


XP_X = re.compile(r"    exit pupil: (.*?); engine baseline less the harvest's nominal map:\n    (\S+) nm rms, (\S+) nm PV "
                  r"\(mean removed, (\d+) rays\)")
XP_G = re.compile(r"     exit pupil: (.*?); engine baseline less the grid harvest's nominal map:\n     (\S+) nm rms, (\S+) nm PV "
                  r"\(mean removed, (\d+) rays\)")


@pytest.mark.needs_macos
def test_exit_pupil_lines_and_fields_against_the_record(runs):
    """On the record's stamps (`ox_reset_xp` 1, method fex, axis chief, no explicit stop: the deck's `ApStop=`) the finder
    places the sphere in both places MATLAB does (the poked deck, the grid deck): the verdict, MATLAB's words, the ray count and
    the baseline against the harvest's nominal map (0 in the record: both read on the same sphere; here zero but for rounding,
    held relative to the largest wavefront response) equal the record's, in the report and in the fields."""
    d, a = runs
    r = R()
    big = float(np.nanmax(rec_col("w_rms_t"))) * 1e9
    assert a["exit_pupil"] == text(r["exit_pupil"]) == "finder" and a["exit_pupil_grid"] == text(r["exit_pupil_grid"]) == "finder"
    compare("baseline_vs_harvest_nm", a["baseline_vs_harvest_nm"], r["baseline_vs_harvest_nm"], scale=big)
    compare("baseline_vs_harvest_grid_nm", a["baseline_vs_harvest_grid_nm"], r["baseline_vs_harvest_grid_nm"], scale=big)
    mine, theirs = open(a["report"]).read(), open(REPORT).read()
    for rx, key in ((XP_X, "baseline_vs_harvest_nm"), (XP_G, "baseline_vs_harvest_grid_nm")):
        p, q = rx.search(mine), rx.search(theirs)
        assert p and q
        assert p.group(1) == q.group(1) == "placed by the finder, as in the harvest"
        assert p.group(4) == q.group(4)                                             # the rays both hold
        mine_nm = np.array([float(p.group(2)), float(p.group(3))])
        ml_nm = np.array([float(q.group(2)), float(q.group(3))])
        assert np.array_equal(ml_nm, [0.0, 0.0])
        compare("report.exit_pupil_lines", mine_nm, ml_nm, scale=big)                # zero but for rounding: relative to the largest
    assert int(XP_X.search(mine).group(4)) == 666


@pytest.mark.needs_macos
def test_a_stamped_stop_is_the_one_the_engine_is_given(tmp_path, runs):
    """Made up stamp on the record's Jacobian: the explicit stop object position equal to the deck's own `ApStop=` (0 0 0)
    drives the real engine through the stamped-stop branch, and the wavefront response of the same pokes is the one the deck's
    own stop gives."""
    d, a = runs
    J = C.load_jac_compare(JAC)
    x = dict(J["x"], stop_obj_pos=[0.0, 0.0, 0.0])
    session.macos(128)
    b = run_compare(DECK, HX, {"x": x, "z": None, "grid": None}, MET, str(tmp_path), "s", metopt_in=METOPT_IN, model_size=128,
                    bodies=[1], dofs=[1], control=[1], verbose=False)
    assert b["exit_pupil"] == "finder"
    q = rec_txt("label").index(b["table"][0]["label"])
    compare("stopstamp.w_rms_t", [b["table"][0]["w_rms_t"]], [rec_col("w_rms_t")[q]])


@pytest.mark.needs_macos
def test_without_the_finder_the_wavefront_truth_is_on_the_decks_own_sphere(tmp_path, runs):
    """Made up stamp: the record's Jacobian with `reset_xp` False (a harvest on a frozen pupil).  The engine is then read on the
    deck's own sphere: 'file', the report says so, and the wavefront response is no longer the record's (measured on the 54
    rigid-body pokes, the gap the step closes: `w_rms_t` 3.9e-6 and `w_rel` 1.6e-2 of its largest; over the figure and grid
    pokes too 4.5e-3 and 0.54); the laser lengths and the edge readings do not depend on it."""
    d, a = runs
    J = C.load_jac_compare(JAC)
    x = dict(J["x"], reset_xp=False)
    session.macos(128)
    b = run_compare(DECK, HX, {"x": x, "z": None, "grid": None}, MET, str(tmp_path), "f", metopt_in=METOPT_IN, model_size=128,
                    channels=["x"], verbose=False)
    assert b["exit_pupil"] == "file" and b["exit_pupil_grid"] == ""
    assert np.isnan(b["baseline_vs_harvest_grid_nm"]).all() and b["baseline_vs_harvest_nm"][0] > 1e-3      # nm: another sphere
    rep = open(b["report"]).read()
    assert re.search(r"    exit pupil: the prescription's own; engine baseline less the harvest's nominal map:", rep)
    assert "grid harvest" not in rep
    n = len(b["table"])
    py = art_col(b, "w_rms_t")
    ml_ = rec_col("w_rms_t")[:n]
    assert np.abs(py - ml_).max() > 1e-6 * np.abs(ml_).max()
    relp, relm = art_col(b, "w_rel"), rec_col("w_rel")[:n]
    k = np.isfinite(relp) & np.isfinite(relm)
    assert np.abs(relp[k] - relm[k]).max() > 1e-3 * np.abs(relm[k]).max()
    assert np.array_equal(art_col(b, "l_rel"), art_col(a, "l_rel")[:n], equal_nan=True)
    assert np.array_equal(art_col(b, "e_max_t"), art_col(a, "e_max_t")[:n])


# ======================================================================================== the stamps of a Python harvest
@pytest.mark.needs_macos
def test_a_python_harvest_stamps_what_the_record_stamps(tmp_path):
    """The stamps MATLAB's harvest of the record carries (`ox_reset_xp` 1, `ox_reset_xp_method` 'fex', `ox_fex_axis` 'chief',
    `ox_stop_elt` and `ox_stop_obj_pos` empty: the deck's own stop) are the stamps of a Python harvest of the same deck, in the
    result, in the `.npz` and in the `.mat`; and `load_jac_compare` hands them on, so that `run_compare` takes the finder."""
    from pymacos.design.runners.sensitivities import load_npz
    M = scipy.io.loadmat(JAC, squeeze_me=True)
    session.macos(128)
    o = run_sensitivities(DECK, float(M["sens_cfg_fov_rad"]), str(tmp_path), "st", channels=("dwdx",), model_size=128, elts=[1],
                          dofs=("Rx",), verbose=False)
    want = dict(reset_xp=bool(M["ox_reset_xp"]), reset_xp_method=text(M["ox_reset_xp_method"]), fex_axis=text(M["ox_fex_axis"]))
    assert want == dict(reset_xp=True, reset_xp_method="fex", fex_axis="chief")
    assert np.asarray(M["ox_stop_elt"]).size == 0 and np.asarray(M["ox_stop_obj_pos"]).size == 0
    for meta in (o["meta"], load_npz(str(tmp_path / "st_sens.npz"))["meta"]):
        assert {k: meta[k] for k in want} == want and meta["reset_xp"] is True
        assert meta["stop_elt"] == [] and meta["stop_obj_pos"] == []
    S = scipy.io.loadmat(str(tmp_path / "st_sens.mat"), squeeze_me=True, struct_as_record=False)["meta"]
    assert float(S.reset_xp) == 1.0 and text(S.reset_xp_method) == "fex" and text(S.fex_axis) == "chief"
    assert np.asarray(S.stop_elt).size == 0 and np.asarray(S.stop_obj_pos).size == 0
    x = C.load_jac_compare(str(tmp_path / "st_sens.npz"))["x"]
    assert (x["reset_xp"], x["reset_xp_method"], x["fex_axis"], x["stop_elt"], x["stop_obj_pos"]) == (True, "fex", "chief", None, None)
    r = C.load_jac_compare(JAC)["x"]
    assert (r["reset_xp"], r["reset_xp_method"], r["fex_axis"], r["stop_elt"], r["stop_obj_pos"]) == (True, "fex", "chief", None, None)


@pytest.mark.needs_macos
def test_a_python_harvest_stamps_a_frozen_pupil_and_an_explicit_stop(tmp_path):
    """Made up call (not the record's): `reset_xp="none"` and an explicit object stop equal to the deck's: the stamps say False
    and the stop given; the stop element stays empty."""
    from pymacos.design.runners.sensitivities import load_npz
    M = scipy.io.loadmat(JAC, squeeze_me=True)
    session.macos(128)
    o = run_sensitivities(DECK, float(M["sens_cfg_fov_rad"]), str(tmp_path), "fz", channels=("dwdx",), model_size=128, elts=[1],
                          dofs=("Rx",), reset_xp="none", stop=("obj", (0.0, 0.0, 0.0)), verbose=False)
    for meta in (o["meta"], load_npz(str(tmp_path / "fz_sens.npz"))["meta"]):
        assert meta["reset_xp"] is False and meta["stop_elt"] == [] and meta["stop_obj_pos"] == [0.0, 0.0, 0.0]


# ------------------------------------------------------------------------------------------------ reading the stamps
@pytest.mark.parametrize("kind, value, want", [
    ("flag", True, True), ("flag", False, False), ("flag", np.bool_(True), True), ("flag", 1, True), ("flag", 0, False),
    ("flag", np.uint8(1), True), ("flag", np.array([[1.0]]), True), ("flag", np.array([0], np.uint8), False),
    ("flag", "no-effect", "no-effect"), ("flag", np.str_("no-effect"), "no-effect"), ("flag", None, None),
    ("flag", [], None), ("flag", np.zeros((0, 0)), None),
    ("text", "fex", "fex"), ("text", np.str_("chief"), "chief"), ("text", np.array(["centroid"]), "centroid"), ("text", "", None),
    ("elt", 4, 4), ("elt", np.int64(4), 4), ("elt", 4.0, 4), ("elt", np.array([[4.0]]), 4), ("elt", np.array([4], np.uint8), 4),
    ("elt", [], None), ("elt", None, None), ("elt", np.zeros((0, 0)), None), ("elt", np.zeros(0, np.uint8), None),
    ("pos", [0.0, 0.0, 1.0], [0.0, 0.0, 1.0]), ("pos", np.array([[0.0], [2.0], [1.0]]), [0.0, 2.0, 1.0]),
    ("pos", (1, 2, 3), [1.0, 2.0, 3.0]), ("pos", [], None), ("pos", None, None), ("pos", np.zeros(0, np.uint8), None)])
def test_a_stamp_keeps_its_kind(kind, value, want):
    """Every kind of value a MATLAB file (a double or logical array, a char row, an empty array) and a Python harvest file (JSON:
    a bool, an int, a list, a string) can hold for each of the five stamps: a number stays a number (an element number is an
    int, not True), a flag is a bool, text is a string, an empty value is None."""
    got = C._stamp(value, kind)
    assert got == want and type(got) is type(want)


def test_a_stamped_stop_element_reaches_the_engine_as_that_element(tmp_path):
    """Made up (a minimal MATLAB-style file and a Python harvest file, both stamped with the stop element 4): `load_jac_compare`
    reads the stamp and `harvest_exit_pupil` issues the stop at element 4, not at element 1 (an element number is not a
    flag), through the fake engine, for each of the two kinds of file."""
    from pymacos.design.runners.sensitivities import save_npz
    names = np.array(["Elt 1 %s" % d for d in ("Rx", "Ry", "Rz", "Tx", "Ty", "Tz")], dtype=object)
    ft, fn = np.array([[0.0, 0, 0, 0]]), np.array(["C"], dtype=object)
    mat = {"ox_dwdxall": np.ones((3, 6)), "ox_channel_names": names, "ox_indxall_i": np.array([1.0, 2, 3]),
           "ox_indxall_j": np.array([1.0, 1, 1]), "ox_field_table": ft, "ox_field_names": fn,
           "ox_per_field_w_nom_2d_1": np.zeros((4, 4)), "ox_reset_xp": np.uint8(1), "ox_reset_xp_method": "fex",
           "ox_fex_axis": "chief", "ox_stop_elt": 4.0, "ox_stop_obj_pos": np.zeros((0, 0))}
    scipy.io.savemat(str(tmp_path / "m.mat"), mat)
    npz = dict(meta=dict(piston="keep", opd_ref="chief", reset_xp=True, reset_xp_method="fex", fex_axis="chief", stop_elt=4,
                         stop_obj_pos=[]),
               dwdx_J=np.ones((3, 6)), dwdx_w0=np.zeros(3), dwdx_names=names, dwdx_field_table=ft, dwdx_field_names=fn,
               dwdx_i=np.array([1, 2, 3]), dwdx_j=np.array([1, 1, 1]), dwdx_row_field=np.zeros(3, int))
    save_npz(str(tmp_path / "p_sens.npz"), npz)
    for jac in (str(tmp_path / "m.mat"), str(tmp_path / "p_sens.npz")):
        x = C.load_jac_compare(jac)["x"]
        assert x["stop_elt"] == 4 and type(x["stop_elt"]) is int and x["reset_xp"] is True and x["stop_obj_pos"] is None, jac
        m = FakeM()
        assert XP.harvest_exit_pupil(m, x, "run_compare", "unused.in") == "finder"
        assert m.calls == [("stop", 4), ("modify",), ("fex", 1), ("modify",)], jac


def test_the_control_check_holds_elements_against_elements():
    """Made up (the example of the fix): the bodies are elements 11 to 18 and 3, element 3 has no dwdx channels; the default
    control (indices 1 to 8, the elements 11 to 18) is accepted, as MATLAB's `ismember(bodies(control), nochan)` accepts it.
    A set of indices against the element numbers would refuse it (index 3 is in {3}).  Control index 9 is the element 3: refused."""
    bodies = [11, 12, 13, 14, 15, 16, 17, 18, 3]
    C.check_control(bodies, list(range(1, 9)), [3])
    with pytest.raises(ValueError, match="not actuatable"):
        C.check_control(bodies, [1, 9], [3])
    C.check_control(bodies, [9], [])                           # no body without channels: nothing to refuse


# ------------------------------------------------------------------------------------------------ the harvest's guard
class GuardM(FakeM):
    """Made up: the engine as the harvest's per-field hook sees it; `fex` moves the exit-pupil element by `shift` (or fails)."""

    def __init__(self, shift=0.0, powered=False, **kw):
        super().__init__(**kw)
        self.state = [np.array([0.0, 0.0, 10.0]), np.array([0.0, 0.0, 1.0]), np.array([5.0])]
        self.shift, self.powered = shift, powered
        self.restored = 0

    def xp(self, *a):
        if a:
            self.state = [np.array(v, float) for v in a]
            self.restored += 1
            return None
        return tuple(np.array(v, float) for v in self.state)

    def elt_kr(self, k):
        return np.array([2.0 if self.powered else 1e30])

    def elt_info(self, k):
        return {"type": "Reflector" if self.powered else self.ep_type}

    def fex(self, ax):
        FakeM.fex(self, ax)
        self.state[0] = self.state[0] + np.array([0.0, 0.0, self.shift])


def _field(m, **kw):
    from pymacos.design.runners.sensitivities import _Hooks
    h = _Hooks(m, ("elt", 2), "fex", "chief", None)
    hit = []
    h.wrap(lambda *a, **k: hit.append(1))("channels", None, 1e-6)
    return h, hit


def test_the_guard_compares_the_pupil_to_round_off_not_exactly():
    """Made up: MATLAB's `ep_states_equal_` (reset_xp_guard.m:213-215): the position within 1e-9 of max(1, |vpt|), the direction
    within 1e-12, the radius within 1e-9 of max(1, |rad|).  A write that changes the pupil by round-off is not a move."""
    from pymacos.design.runners.sensitivities import _ep_equal
    a = (np.array([0.0, 0.0, 10.0]), np.array([0.0, 0.0, 1.0]), np.array([5.0]))
    assert _ep_equal(a, (a[0] + [0, 0, 1e-12], a[1], a[2]))                    # equal to round-off
    assert not _ep_equal(a, (a[0] + [0, 0, 1e-6], a[1], a[2]))
    assert _ep_equal(a, (a[0], a[1] + [1e-13, 0, 0], a[2])) and not _ep_equal(a, (a[0], a[1] + [1e-11, 0, 0], a[2]))
    assert _ep_equal(a, (a[0], a[1], a[2] + 1e-10)) and not _ep_equal(a, (a[0], a[1], a[2] + 1e-7))
    assert not np.array_equal(a[0], a[0] + [0, 0, 1e-12])                      # exact equality would have called it a move


def test_the_guard_counts_a_round_off_write_as_no_effect_and_a_real_one_as_moved():
    h, _ = _field(GuardM(shift=1e-12))
    assert h.moved is False and h.leg_moved is False
    with pytest.warns(DesignWarning) as w:
        h.restore()
    assert w[0].message.identifier == "macos:dw_dx_multi:noPupil" and h.no_effect
    h, _ = _field(GuardM(shift=1e-3))
    assert h.moved and h.leg_moved
    h.restore()
    assert not h.no_effect


def test_the_guard_absorbs_a_deck_without_a_pupil_element_and_refuses_one_without_a_stop():
    """Made up engines: `fex` fails with nElt-1 a mirror (no pupil element): absorbed, the harvest runs on, `no-effect`; with
    nElt-1 a Return surface (no stop): the supervisor's own error."""
    from pymacos.design.errors import DesignError
    h, hit = _field(GuardM(ep_type="Reflector", fail="'fex' threw an exception - stop set?"))
    assert hit == [1] and not h.moved
    with pytest.warns(DesignWarning):
        h.restore()
    assert h.no_effect
    with pytest.raises(DesignError) as e:
        _field(GuardM(ep_type="Return", fail="'fex' threw an exception - stop set?"))
    assert e.value.identifier == "macos:dw_dx_multi:noStop"
    with pytest.raises(Exception, match="not more than 3"):
        _field(GuardM(n_elt=3, fail="'fex': not more than 3 surfaces defined"))


def test_the_guard_refuses_to_write_a_pupil_onto_a_powered_optic_and_puts_it_back():
    from pymacos.design.errors import DesignError
    m = GuardM(shift=1e-3, powered=True)
    with pytest.raises(DesignError) as e:
        _field(m)
    assert e.value.identifier == "macos:dw_dx_multi:resetClobbersOptic" and m.restored == 1
    assert np.array_equal(m.state[0], [0.0, 0.0, 10.0])


@pytest.mark.needs_macos
def test_a_deck_without_a_pupil_element_is_stamped_no_effect(tmp_path):
    """A small real input (`tests/Rx/opt_example.in`: element nElt-1 is a mirror, no exit-pupil element, no `ApStop=`): the
    harvest runs (the finder's refusal is absorbed), warns once and stamps `reset_xp` 'no-effect'; `run_compare` then reads the
    deck's own sphere for that Jacobian ('file')."""
    rx = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "Rx", "opt_example.in"))
    session.macos(128)
    here = os.getcwd()
    os.chdir(os.path.dirname(rx))
    try:
        with pytest.warns(DesignWarning) as w:
            o = run_sensitivities(rx, 1e-4, str(tmp_path), "ne", channels=("dwdx",), model_size=128, elts=[2], dofs=("Rx",),
                                  stop=("elt", 2), verbose=False)
    finally:
        os.chdir(here)
    assert [x.message.identifier for x in w if isinstance(x.message, DesignWarning)] == ["macos:dw_dx_multi:noPupil"]
    assert o["meta"]["reset_xp"] == "no-effect" and o["meta"]["reset_moved_pupil"] is False and o["meta"]["stop_elt"] == 2
    assert C.load_jac_compare(str(tmp_path / "ne_sens.npz"))["x"]["reset_xp"] == "no-effect"
    assert XP.harvest_exit_pupil(FakeM(), C.load_jac_compare(str(tmp_path / "ne_sens.npz"))["x"], "w", rx) == "file"


# ======================================================================================== the README's route
@pytest.fixture(scope="module")
def pyroute(tmp_path_factory):
    """The route the README shows, every input made by the Python stages: `run_sensitivities` on the record's deck at the
    record's size (the three channels of the nine bodies of the example, about half a minute), `run_met` on its file (seconds,
    on MATLAB's own truss), then `run_compare` on a few pokes (two bodies, two DOFs, one figure mode; the grid channel pokes its
    42 maps)."""
    out = tmp_path_factory.mktemp("pyroute")
    session.macos(128)
    M = scipy.io.loadmat(JAC, squeeze_me=True)
    run_sensitivities(DECK, float(M["sens_cfg_fov_rad"]), str(out), "h", channels=("dwdx", "dwdz", "dwdgrid"), model_size=128,
                      elts=list(range(1, int(np.atleast_1d(scipy.io.loadmat(MET, squeeze_me=True)["bodies"]).size) + 1)),
                      ng=int(M["sens_cfg_ng"]), verbose=False)
    met_art = run_met(DECK, HX, str(out / "h_sens.npz"), str(out / "met"), "e2e_pie", layout="preset", preset=MET_IN,
                      opt_in=METOPT_IN, model_size=128, verbose=False, **PARAMS)
    art = run_compare(DECK, HX, str(out / "h_sens.npz"), met_art, str(out / "cmp"), "e2e_pie", metopt_in=METOPT_IN,
                      model_size=128, bodies=[1, 8], dofs=[1, 4], control=[1, 8], z_pokes=["Elt 1 MonZern4"],
                      verbose=False)
    return out, art


PY_REL = {"l": 1e-3, "e": 1e-3}     # replaced below by the measured bounds


@pytest.mark.needs_macos
def test_the_readme_route_runs_all_three_channels_on_a_few_pokes(pyroute):
    """`run_compare` with the Jacobian of `run_sensitivities` and the metrology of `run_met` (the dictionary it returned):
    the same labels, in the same order, as the record's for the pokes asked, the grid deck and the basis the harvest made,
    every channel of the jac for the grid."""
    out, a = pyroute
    labs = rec_txt("label")
    got = [t["label"] for t in a["table"]]
    assert got[:5] == ["Seg 1 Rx +100 nrad", "Seg 1 Tx +100 nm", "hub e8 Rx +100 nrad", "hub e8 Tx +100 nm", "Seg 1 Z4 +100 nm"]
    assert got[5:] == labs[-42:] and a["channels"] == ["x", "z", "grid"]
    assert [t["chan"] for t in a["table"]] == ["x"] * 4 + ["z"] + ["grid"] * 42
    assert os.path.isfile(str(out / "h_grid.in"))                                 # the grid deck the harvest wrote
    assert list(a["u_cols"]) == list(range(1, 7)) + list(range(43, 49)) and list(a["u_bodies"]) == [1, 8]


@pytest.mark.needs_macos
def test_the_readme_route_against_the_record(pyroute):
    """The numbers of that run against the record's, where the record holds them: the l and e responses and `rel` of the pokes
    that were asked (no exit-pupil step enters them), the columns of `dwdu` of bodies 1 and 8 (the Python harvest's pokes in
    another order than MATLAB's whole run: about 1e-6 of the largest), the figure-sensing blocks of Elt 1 mode 4 and of every
    grid map (the basis built here is MATLAB's to 4e-15), and the wavefront: `w_rms_t` of the engine and `rel` of each poke
    (each relative to its OWN value, as the check the code came with held it), on the sphere the harvest's stamps place."""
    out, a = pyroute
    r = R()
    labs = rec_txt("label")
    idx = [labs.index(t["label"]) for t in a["table"]]
    for f in ("l_max_t", "l_rel", "e_max_t", "e_rel", "l_max_m", "e_max_m", "w_rms_t"):
        compare_py("pyroute.table." + f, [t[f] for t in a["table"]], rec_col(f)[idx])
    compare_each("pyroute.table.w_rel", [t["w_rel"] for t in a["table"]], rec_col("w_rel")[idx])      # each poke to its own value
    # the stamps of the Python harvest take the finder in both places, as MATLAB's do
    assert a["exit_pupil"] == a["exit_pupil_grid"] == "finder"
    big = float(np.nanmax(rec_col("w_rms_t"))) * 1e9
    compare_py("pyroute.baseline_vs_harvest_nm", a["baseline_vs_harvest_nm"], r["baseline_vs_harvest_nm"], scale=big)
    compare_py("pyroute.baseline_vs_harvest_grid_nm", a["baseline_vs_harvest_grid_nm"], r["baseline_vs_harvest_grid_nm"], scale=big)
    cols = [c for c in range(48) if (c // 6) in (0, 7)]
    compare_py("pyroute.dwdu", a["dwdu"], np.asarray(r["dwdu"])[:, cols])
    names = [text(v) for v in np.atleast_1d(scipy.io.loadmat(JAC, squeeze_me=True)["oz_channel_names"])]
    kz = names.index("Elt 1 MonZern4")
    compare_py("pyroute.dldz", a["dldz"][:, kz], np.asarray(r["dldz"])[:, kz])
    compare_py("pyroute.dedz", a["dedz"][:, kz], np.asarray(r["dedz"])[:, kz])
    compare_py("pyroute.dldg", a["dldg"], r["dldg"])
    compare_py("pyroute.dedg", a["dedg"], r["dedg"])
    compare_py("pyroute.dmdgrid", a["dmdgrid"], r["dmdgrid"])
    # the engine moved by about 24 nm rms for 100 nrad of one segment, and the model is right to a part in a few thousand
    T = {t["label"]: t for t in a["table"]}
    assert 20e-9 < T["Seg 1 Rx +100 nrad"]["w_rms_t"] < 28e-9
    assert 1e-6 < T["Seg 1 Rx +100 nrad"]["w_rel"] < 1e-2
    assert np.isnan(T["hub e8 Rx +100 nrad"]["e_rel"])


# The route of the README (a Python harvest, a Python metrology): strict bounds, ten times the largest difference measured on the
# machine of the record, relative to the largest element of the array, one digit up (measured / bound):
#   table (the 47 pokes asked): l_max_t 0, l_rel 0 (EQUAL); e_max_t 1.3e-16 / 2e-15; e_rel 3.04e-9 / 4e-8 (rounding noise against
#   the largest of the column); l_max_m 3.3e-16 / 4e-15; e_max_m 1.29e-15 / 2e-14
#   dwdu of bodies 1 and 8 9.1e-7 / 1e-5: the harvest pokes the channels of the nine bodies in another order than MATLAB's whole
#   run, and the engine keeps the rounding of earlier pokes (README of the runners).  The bound 1e-5 is LOOSER than the 1e-6
#   of the largest element that the code's earlier check held for `dwdu` (against MATLAB's own Jacobian, not a harvest made here):
#   the measurement requires it, ten times 9.1e-7 being 9.1e-6; the earlier limit is above the measured value itself
#   w_rms_t (the engine's response on the sphere the harvest read on) 4.9e-10 / 5e-9; w_rel 9.8e-7 / 1e-5 (the Python
#   harvest's Jacobian differs from MATLAB's by the same order; the source check's 1e-6 for `rel` was held against MATLAB's own
#   Jacobian, so the measurement requires the looser bound); baseline against the harvest's nominal map: EQUAL (0 nm, the
#   record's too; held relative to the largest response of the record, in nm)
#   dldz 3.8e-16 / 4e-15; dedz 2.6e-16 / 3e-15; dldg 7.5e-16 / 8e-15; dedg 1.48e-15 / 2e-14; dmdgrid 1.03e-15 / 2e-14
# Off a strict machine: a hundred times, NOT measured (1e-5 where the strict bound is 0).
PY_STRICT = {
    "pyroute.table.l_max_t": 0.0, "pyroute.table.l_rel": 0.0, "pyroute.table.e_max_t": 2e-15, "pyroute.table.e_rel": 4e-8,
    "pyroute.table.w_rms_t": 5e-9,
    "pyroute.baseline_vs_harvest_nm": 0.0, "pyroute.baseline_vs_harvest_grid_nm": 0.0,
    "pyroute.table.l_max_m": 4e-15, "pyroute.table.e_max_m": 2e-14, "pyroute.dwdu": 1e-5, "pyroute.dldz": 4e-15,
    "pyroute.dedz": 3e-15, "pyroute.dldg": 8e-15, "pyroute.dedg": 2e-14, "pyroute.dmdgrid": 2e-14,
}
PY_OTHER = {       # ten times the Mac's worst (2026-12-29), one digit up, never below the strict bound: measured beside each
    "pyroute.baseline_vs_harvest_nm": 0.0, "pyroute.baseline_vs_harvest_grid_nm": 0.0,                    # 0, 0
    "pyroute.dedg": 2e-14, "pyroute.dedz": 5e-15, "pyroute.dldg": 8e-15, "pyroute.dldz": 5e-15, "pyroute.dmdgrid": 2e-14,   # 1.6e-15, 4.8e-16, 7.5e-16, 4.5e-16, 1.1e-15
    "pyroute.dwdu": 2e-5,                                                                                  # 1.9e-6
    "pyroute.table.e_max_m": 2e-14, "pyroute.table.e_max_t": 2e-15, "pyroute.table.e_rel": 4e-8,           # 1.5e-15, 1.3e-16, 3.0e-9
    "pyroute.table.l_max_m": 2e-9, "pyroute.table.l_max_t": 2e-7, "pyroute.table.l_rel": 4e-1,             # 1.9e-10, 1.4e-8, 0.033
    "pyroute.table.w_rms_t": 3e-7,                                                                         # 2.5e-8
}


def compare_py(label, py, ml_, scale=None):
    """As `compare`, with the bounds of PY_STRICT / PY_OTHER (relative to the largest element)."""
    py, ml_ = np.asarray(py, float), np.asarray(ml_, float)
    assert py.shape == ml_.shape, (label, py.shape, ml_.shape)
    assert np.array_equal(np.isnan(py), np.isnan(ml_)), (label, "NaN places differ")
    measure(label, py, ml_)
    k = np.isfinite(ml_)
    d = float(np.max(np.abs(py[k] - ml_[k]))) if k.any() else 0.0
    mx = float(np.max(np.abs(ml_[k]))) if k.any() else 0.0
    mx = mx if scale is None else scale
    s = PY_STRICT[label]
    o = max(PY_OTHER.get(label, OFF_STRICT_FACTOR * s if s else OFF_STRICT_ZERO), s)
    assert passes(d, tol(s * mx, o * mx)), (label, d, s * mx, d / mx if mx else None)
    return d
