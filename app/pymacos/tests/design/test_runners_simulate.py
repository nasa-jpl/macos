"""`pymacos.design.runners.run_simulator` and `make_history` (`runners/simulate.py`) against MATLAB's small record of the
end-to-end example's stage 7 (`ref/chain/s7_ref.mat`, `s7_inputs_ref.mat`, `s7A_report.txt`, `s7B_report.txt`,
`s7B0_report.txt`; made by `ref/chain/make_chain_ref.sh`: model size 128, a 32-point ray grid, the seven-segment deck
`ref/chain/e2e_pie.in`).  `ref/chain/CONTENTS.txt` lists every variable.  Every shape below is read FROM the record.

What is run.  The three runs of the record, each driven by MATLAB's own history and options (`s7_inputs_ref.mat`: MATLAB's
random draws are IN the file, so a run here is driven by the same numbers): scenario A (a metrology-bias drift, rigid
states only), scenario B0 (B with the grid states zero) and scenario B (the real one: focus and astigmatism figure drift
and the static grid floor, played on the grid-augmented deck).  The Jacobian is `s4_ref.mat`, the metrology `s5_ref.mat`
(the optimized truss `e2e_pie_metopt.in`, its gauges `dldx_opt`), and `dmdz`, `dmdgrid` come from `s6_ref.mat`.  Each run is
50 frames played twice (uncorrected, then corrected), about 3 to 8 seconds here: no test is marked `slow`.

What is compared.  For each run: `rms_wfe_unc`, `rms_wfe_corr`, `pv_wfe_unc`, `pv_wfe_corr`, `strehl_unc`, `strehl_corr`
over the 51 frames (each frame to its OWN value, as the check the code came with held them), `u_hist` and `m_hist` (relative
to their largest element), the summary numbers (the corrected rms at the frame the wavefront control turns on, before and
after the reset, and the last), the per-frame table (`w_rel`, the largest gauge readings, `l_rel`), the structure (names,
counts, the exit-pupil verdict, the baseline against the harvest's nominal map), the printed report (the units block, the
words and the numbers of the lines, in units of the last printed digit) and, for B, the figure-sensing block `dmdgrid` made
in the run.  The engine is put at the record's size by `engine_at` (`runners/sensitivities.py`), as the other runners put it;
a test checks that.

Where the differences start.  Before the first correction the series are MATLAB's to rounding (the uncorrected pass is the
history played on the engine).  The first wavefront correction is a ridge solve through a singular-value decomposition, and
numpy's is not MATLAB's to the last bit: the corrected series differ more from frame 2 (t = 20 s, the first frame with the
correction applied) on than before it (`test_the_differences_start_at_the_first_correction`).  The strehl of a frame with 100
um of misalignment is a sum of phasors that nearly cancel, so its relative difference is large at frames 0 and 1 before any
correction in the corrected leg (the series there are MATLAB's to 1e-12 in the rms).

Bounds.  A number goes through `d5_cases.measure` and is held to `tol(strict, other)`.  On the machine that made the record
(`d5_cases.strict()` true) the strict bound is ten times the largest difference measured there over the three runs, one digit
up (the measured value is in the comment of `STRICT`), and 0 where the numbers are EQUAL.  Never looser than the limit the
code's own earlier check held for the same quantity (1e-12 for the uncorrected rms and strehl, 1e-6 for the corrected rms,
2e-5 for the corrected strehl, 1e-6 of the largest element for `u_hist` and `m_hist`); where ten times the measured value
would be looser, the earlier limit is the bound and the measured value is beside it.  A quantity new since the code was
written (the peak to valley) has no earlier limit.  Off a strict machine there is no measurement: a hundred times the strict
bound (1e-5 where the strict bound is 0), marked NOT measured, until a measuring run on another machine
(`PYDESIGN_MEASURE=FILE.csv`) gives every bound; no number then fails for its size (structure, names, NaN places and counts
still do).

Not compared with MATLAB: `make_history`'s draws (MATLAB's scenarios draw from `rng(7)` and numpy's draws are not MATLAB's:
the histories of the recorded runs come from the record, `make_history`'s structure and statistics are tested here), and the
histories of the hand tests (made up, so called).  The broadband Strehl is off by default; `test_the_broadband_strehl_...` and
the short history run it."""
import math
import os
import re

import numpy as np
import pytest
import scipy.io

from d5_cases import measure, measuring, strict
from test_d2a_common import passes, tol
from where import REF
from pymacos.design import session
from pymacos.design.runners import compare as C
from pymacos.design.errors import DesignWarning
from pymacos.design.runners import grid as G
from pymacos.design.runners import make_history, run_met, run_sensitivities, run_simulator
from pymacos.design.runners import simulate as S
from pymacos.design.runners.sensitivities import engine_at

CHAIN = os.path.join(REF, "chain")
DECK = os.path.join(CHAIN, "e2e_pie.in")
HX = os.path.join(CHAIN, "e2e_pieHx.m")
METOPT_IN = os.path.join(CHAIN, "e2e_pie_metopt.in")
MET_IN = os.path.join(CHAIN, "e2e_pie_met.in")
GRID_DECK = os.path.join(CHAIN, "s4_grid.in")
JAC = os.path.join(CHAIN, "s4_ref.mat")
MET = os.path.join(CHAIN, "s5_ref.mat")
S6 = os.path.join(CHAIN, "s6_ref.mat")
RECORD = os.path.join(CHAIN, "s7_ref.mat")
INPUTS = os.path.join(CHAIN, "s7_inputs_ref.mat")
REPORTS = {c: os.path.join(CHAIN, "s7%s_report.txt" % c) for c in ("A", "B0", "B")}
CASES = ("A", "B0", "B")
PARAMS = dict(hub=8, aft=9, r_extra=0.232, hole_r=0.232, fid_inset=0.025, edge_off=0.005, min_sep=0.05, nf=6,
              sig_rot=1e-10, sig_trans=1e-10, sig_edge=1e-11, sig_met=1e-12, mc=200, piston="remove")

# --------------------------------------------------------------------------------------------------- the bounds
# STRICT: ten times the largest difference measured on the Linux machine of the record over the three runs, one digit up,
# relative to the quantity's own value at each frame (OWN) or to the array's largest element (BIG); 0 where EQUAL.  The
# measured value beside each (`measured / bound`).  A bound that is the earlier limit instead of ten times the measurement
# says so.
STRICT = {
    "own.rms_wfe_unc": 4e-15,            # 3.33e-16 (the uncorrected pass: the history on the engine)
    "own.rms_wfe_corr": 1e-6,            # 4.95e-7 (A, at frame 40: the reset frame); ten times would be 5e-6, looser than the 1e-6 the earlier check held: the earlier limit
    "own.pv_wfe_unc": 0.0,               # 0 (EQUAL)
    "own.pv_wfe_corr": 5e-5,             # 4.39e-6 (A, frame 11); a peak is the extreme of one pixel: more than the rms
    "own.strehl_unc": 2e-13,             # 1.47e-14
    "own.strehl_corr": 4e-6,             # 3.56e-7 (A, frame 1: before the first correction, a Strehl of 3e-4 is a sum of phasors that nearly cancel)
    "big.u_hist": 9e-8,                  # 8.64e-9 of the largest element
    "big.m_hist": 2e-7,                  # 1.08e-8 of the largest element
    "own.summary_rms_wfe_corr": 1e-6,    # 4.95e-7 (the reset frame of A); the earlier limit again
    "own.table.w_rel": 8e-9,             # 7.18e-10
    "own.table.l_rel": 2e-5,             # 1.69e-6
    "own.table.rms_unc_nm": 4e-15,       # 3.33e-16
    "own.table.pv_corr_nm": 5e-5,        # 4.39e-6
    "big.table.l_max_nm": 2e-11,         # 1.22e-12 of the largest
    "big.table.e_max_nm": 2e-11,         # 1.44e-12 of the largest
    "own.strehl_bb": 5e-7,               # 4.66e-8 (the broadband Strehl, all 51 frames of the three runs)
    "big.dmdgrid": 4e-15,                # 3.74e-16 of the largest element (the record's own figure: the same as `run_compare`'s)
    "report.units": 0.0,                 # 0 units of the last printed digit: every printed number EQUAL
    "held.zero.rms": 0.0,                # 0: a zero history stays exactly at the nominal
    "held.linear": 4e-5,                 # 3.95e-6 (the code's earlier check held 1e-2)
    "held.zero.u": 0.0,                  # 0 (the command of a zero history; no Mac measurement: NOT measured off strict)
    "held.broadband_zero": 0.0,          # 0
    "big.wavelengths": 0.0, "own.pix_dx": 0.0,   # 0 (EQUAL)
    "big.dmdz": 2e-14,                   # 1.3e-15 of the largest element (the record of stage 6's against the one MATLAB made in the run)
    "baseline_vs_harvest_nm": 0.0,       # 0 nm (the record's too), held relative to the peak to valley of the harvest's nominal map
    "held.start.before": 2e-11,          # 1.17e-12 (the corrected rms before frame 2, largest of the three runs)
    "own.route.rms_wfe_unc": 0.0,        # 0: the Python harvest of the rigid-body and figure channels is the record's Jacobian to the
    "own.route.strehl_unc": 0.0,         #    last bit on this machine (measured: every series and `u_hist` of the README route equal)
    "own.route.rms_wfe_corr": 0.0, "own.route.pv_wfe_corr": 0.0, "big.route.u_hist": 0.0,
}
# Off a strict machine: ten times the worst difference of one Apple-silicon Mac (2026-12-29), one digit up, never below the strict
# bound; the Mac's value beside each.  A label not listed has no Mac measurement (this round's, or a form the Mac did not run):
# a hundred times the strict bound (1e-5 where the strict bound is 0), NOT measured.
OTHER = {
    "own.rms_wfe_unc": 2e-10,            # 1.57e-11
    "own.rms_wfe_corr": 9e-6,            # 8.1e-7
    "own.pv_wfe_unc": 2e-9,              # 1.0e-10 (the strict machine: equal)
    "own.pv_wfe_corr": 6e-5,             # 5.01e-6
    "own.strehl_unc": 2e-4,              # 1.6e-5
    "own.strehl_corr": 2e-4,             # 1.0e-5
    "big.u_hist": 3e-7,                  # 2.42e-8
    "big.m_hist": 3e-7,                  # 2.61e-8
    "own.summary_rms_wfe_corr": 9e-6,    # 8.1e-7
    "own.table.w_rel": 2e-8,             # 1.12e-9
    "own.table.l_rel": 4e-5,             # 3.53e-6
    "own.table.rms_unc_nm": 2e-10,       # 1.57e-11
    "own.table.pv_corr_nm": 6e-5,        # 5.01e-6
    "big.table.l_max_nm": 2e-11,         # 1.7e-12
    "big.table.e_max_nm": 2e-11,         # 1.97e-12
    "own.strehl_bb": 5e-7,               # 3.72e-8: below the strict bound's ten times, so the strict bound
    "big.dmdgrid": 4e-15,                # 3.74e-16
    "baseline_vs_harvest_nm": 1e-4,      # 7.11e-5 nm of a map of 7.6 nm peak to valley: 9.3e-6
    "held.zero.rms": 0.0,                # 0 on the Mac too
    "held.broadband_zero": 0.0,          # 0
    "held.linear": 4e-5,                 # 3.95e-6
    "big.route.u_hist": 8e-4,            # 7.09e-5 of the largest (the Mac's measurement of the same quantity, held.route.u): the
    #                                      two runs are NOT equal there, the rays differ
    "own.route.rms_wfe_unc": 0.0,        # 0 on the Mac too (the uncorrected pass does not use the Jacobian)
    "own.route.strehl_unc": 0.0,         # 0
    "own.route.rms_wfe_corr": 7e-3,      # 6.1e-4, each frame to its own value: the Mac's harvest is not MATLAB's Jacobian
    #                                      (2.5e-6 of its largest), and the corrected residual is nanometers of 100 micrometers
    "own.route.pv_wfe_corr": 3e-2,       # 2.4e-3
    "report.units": 1.0,                 # 0 (one Apple-silicon Mac, 2026-12-29); one unit allows a rounding flip of the last printed digit
}
OFF_STRICT_ZERO = 1e-5      # NOT measured: where the strict bound is 0 and an engine run makes the number
OFF_STRICT_FACTOR = 100     # NOT measured


def _bound(label, scale):
    s = STRICT[label]
    o = OTHER.get(label, OFF_STRICT_ZERO if s == 0.0 else OFF_STRICT_FACTOR * s)
    o = max(o, s)
    return tol(s * scale, o * scale)


def _own_d(label, py, ml_):
    """(d, bound) of `own`: the structure is asserted here (shape, NaN places, a zero of MATLAB's matched exactly); `d` is the
    largest |py/ml - 1|, each element relative to its OWN value."""
    py, ml_ = np.asarray(py, float), np.asarray(ml_, float)
    assert py.shape == ml_.shape, (label, py.shape, ml_.shape)
    assert np.array_equal(np.isnan(py), np.isnan(ml_)), (label, "NaN places differ")
    k = np.isfinite(ml_) & (ml_ != 0)
    z = np.isfinite(ml_) & (ml_ == 0)
    assert np.array_equal(py[z], ml_[z]), (label, "a zero of MATLAB's is not matched")
    ratio = py[k] / ml_[k]
    measure("own." + label, ratio, np.ones_like(ratio))
    return (float(np.abs(ratio - 1.0).max()) if k.any() else 0.0), _bound("own." + label, 1.0)


def _big_d(label, py, ml_):
    """(d, bound) of `big`: d relative to the largest finite element of MATLAB's array."""
    py, ml_ = np.asarray(py, float), np.asarray(ml_, float)
    assert py.shape == ml_.shape, (label, py.shape, ml_.shape)
    assert np.array_equal(np.isnan(py), np.isnan(ml_)), (label, "NaN places differ")
    measure("big." + label, py, ml_)
    k = np.isfinite(ml_)
    d = float(np.max(np.abs(py[k] - ml_[k]))) if k.any() else 0.0
    mx = float(np.max(np.abs(ml_[k]))) if k.any() else 0.0
    return d, _bound("big." + label, mx)


def own(label, py, ml_):
    """`py` against MATLAB's `ml_`, each element relative to its OWN value, within the bound of `own.<label>` (STRICT; 0 =
    EQUAL).  Through `measure` and `passes`."""
    d, b = _own_d(label, py, ml_)
    assert passes(d, b), (label, d, b)
    return d


def big(label, py, ml_):
    """As `own`, the difference relative to the largest finite element of MATLAB's array."""
    d, b = _big_d(label, py, ml_)
    assert passes(d, b), (label, d, b)
    return d


def held(label, d):
    """A number a check of the code holds that no record holds (a made-up history's, or one run against another): recorded by
    `measure` as a difference from 0 and held to the bound of `held.<label>`."""
    measure("held." + label, np.array([float(d)]), np.zeros(1))
    b = _bound("held." + label, 1.0)
    assert passes(d, b), (label, d, b)
    return d


def _text(x):
    return str(x).strip()


_REC = {}


def R():
    """MATLAB's record of stage 7, loaded once."""
    if "R" not in _REC:
        _REC["R"] = scipy.io.loadmat(RECORD, squeeze_me=True)
    return _REC["R"]


def IN():
    """The inputs of the three runs, loaded once."""
    if "I" not in _REC:
        _REC["I"] = scipy.io.loadmat(INPUTS, squeeze_me=True)
    return _REC["I"]


def DM():
    """`dmdz` and `dmdgrid` of the record of stage 6, loaded once."""
    if "D" not in _REC:
        _REC["D"] = scipy.io.loadmat(S6, squeeze_me=True, variable_names=["dmdz", "dmdgrid"])
    return _REC["D"]


def inputs(case, frames=None):
    """(ts, options) of one recorded run: the history and every option MATLAB's call of `run_simulator` passed
    (s7_simulate_ref.patch): `wfc_on_frame`, the ridges, the reset time, `loop_senses_figure`, the bias of A, `dmdz` of B and B0
    from the record of stage 6.  `frames` cuts the history to its first frames (the explicit state prior of the whole history
    then keeps the loop the same as MATLAB's for those frames)."""
    I = IN()
    dt = float(I["ref_dt"])
    if case == "A":
        ts = dict(dt=dt, x=I["tsA_x"], z=I["tsA_z"], g=I["tsA_g"])
        kw = dict(wfc_on_frame=int(I["ref_A_wfc_on_frame"]), wfc_tol=float(I["ref_A_wfc_tol"]),
                  wfc_reset_times=[float(I["ref_reset_times"])], wfc_reset_tol=float(I["ref_A_wfc_reset_tol"]),
                  meas_bias=np.asarray(I["biasA"], float))
    else:
        ts = dict(dt=dt, x=I["ts%s_x" % case], z=I["ts%s_z" % case], g=I["ts%s_g" % case])
        kw = dict(wfc_on_frame=int(I["ref_B_wfc_on_frame"]), wfc_tol=float(I["ref_B_wfc_tol"]),
                  wfc_reset_times=[float(I["ref_reset_times"])], wfc_reset_tol=float(I["ref_B_wfc_reset_tol"]),
                  loop_senses_figure=bool(I["ref_B_loop_senses_figure"]), dmdz=np.asarray(DM()["dmdz"], float))
        if case == "B":
            kw["dmdgrid"] = np.asarray(DM()["dmdgrid"], float)
    ts = {k: (np.asarray(v, float) if k != "dt" else v) for k, v in ts.items()}
    if frames is not None:
        kw["state_prior"] = S.auto_state_prior(ts["x"])         # of the whole history, as MATLAB's 'auto' read it
        ts = dict(dt=dt, **{k: ts[k][:, :frames] for k in ("x", "z", "g")})
        if "meas_bias" in kw:
            kw["meas_bias"] = kw["meas_bias"][:, :frames]
    return ts, kw


def run(case, out, name=None, frames=None, **extra):
    """`run_simulator` on the record's inputs for one case, with the record's options, deck and Jacobian (`extra` overrides)."""
    ts, kw = inputs(case, frames)
    kw.update(extra)
    return run_simulator(DECK, HX, JAC, MET, ts, str(out), name or "s7" + case, met_rx=METOPT_IN, use_opt=True,
                         model_size=int(IN()["ref_model_size"]), piston=_text(IN()["ref_piston"]), verbose=False,
                         grid_rx=GRID_DECK if case == "B" else None, **kw)


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    """The three runs of the record on its inputs, about 3 to 8 seconds each."""
    d = tmp_path_factory.mktemp("sim")
    return d, {c: run(c, d, broadband=True) for c in CASES}


def rec(case, key):
    return np.asarray(R()["%s_%s" % (case, key)], float)


def rec_table(case, f):
    n = 0
    while "%s_table_%d_t" % (case, n + 1) in R():
        n += 1
    return np.array([float(R()["%s_table_%d_%s" % (case, q + 1, f)]) for q in range(n)])


# ======================================================================================== hand tests (no engine)
# Not compared with MATLAB: each formula is checked against a hand calculation; the MATLAB lines are in the docstrings of
# simulate.py (app/mmacos/design/runners/run_simulator.m).
def test_ridge_on_a_3x2_toy_by_hand():
    # made up: Bu = diag(3, 1) (padded to 3 x 2) rotated by 30 degrees: B = S R, singular values 3 and 1, V = R'.
    th = math.radians(30.0)
    c, s = math.cos(th), math.sin(th)
    R_ = np.array([[c, -s], [s, c]])
    B = np.vstack([np.diag([3.0, 1.0]) @ R_, [0.0, 0.0]])
    w = np.array([1.0, 2.0, 5.0])
    tol_ = 0.5                                  # lam = 0.5 * 3 = 1.5
    ridge, sv, lam = S.ridge_factory(B, tol_)
    assert np.allclose(sorted(sv), [1.0, 3.0]) and lam == pytest.approx(1.5)
    a = 3.0 / (9.0 + 2.25)                      # sv/(sv^2+lam^2) for sv = 3
    b = 1.0 / (1.0 + 2.25)                      # for sv = 1
    # u = -V diag(a, b) U' w with U' w = [1, 2] (the third row of w is outside the range), V = R'
    u_hand = -(R_.T @ np.array([a * 1.0, b * 2.0]))
    assert np.allclose(ridge(w), u_hand, atol=1e-14)
    # the ridge lowers the residual but does not null it (tol 0.5 is heavy): |w + B u| < |w| in range, > 0
    r = w + B @ ridge(w)
    assert 0 < np.linalg.norm(r[:2]) < np.linalg.norm(w[:2]) and r[2] == 5.0


def test_ridge_with_tiny_tolerance_nulls_the_range():
    rng = np.random.default_rng(1)              # made up
    B = rng.standard_normal((6, 3))
    w = rng.standard_normal(6)
    ridge, _, _ = S.ridge_factory(B, 1e-9)
    u = ridge(w)
    Pw = B @ np.linalg.lstsq(B, w, rcond=None)[0]       # projection of w on the range of B
    assert np.allclose(B @ u, -Pw, atol=1e-6)


def test_estimator_gain_on_a_toy_by_hand():
    H = np.array([[1.0, 0.0], [0.0, 1.0], [1.0, 1.0]])
    sig_m = np.array([1.0, 1.0, 2.0])           # N^-1 = diag(1, 1, 0.25)
    sig_x = np.array([10.0, 10.0])              # Rx^-1 = 0.01 I
    HtNi = np.array([[1.0, 0.0, 0.25], [0.0, 1.0, 0.25]])
    det = 1.26 * 1.26 - 0.25 * 0.25             # H'N^-1 H + Rx^-1 = [[1.26, .25], [.25, 1.26]]
    Ainv = np.array([[1.26, -0.25], [-0.25, 1.26]]) / det
    expect = Ainv @ HtNi
    Rm = S.estimator_gain(H, sig_m, sig_x)
    assert Rm.shape == (2, 3)
    assert np.allclose(Rm, expect, atol=1e-14)
    # the prior pulls: with a loose noise the estimate of a unit state is below 1; with a tight noise it is ~1
    x = np.array([1.0, -2.0])
    assert np.all(np.abs(Rm @ (H @ x)) < np.abs(x))
    tight = S.estimator_gain(H, np.full(3, 1e-6), sig_x)
    assert np.allclose(tight @ (H @ x), x, atol=1e-6)


def test_sigma_m_blocks_and_auto_prior():
    s = S.sigma_m_from([1e-12, 1e-9], 5, 2)
    assert np.array_equal(s, [1e-12, 1e-12, 1e-9, 1e-9, 1e-9])
    assert np.array_equal(S.sigma_m_from(3e-9, 4, 1), np.full(4, 3e-9))
    with pytest.raises(ValueError, match="scalar or"):
        S.sigma_m_from([1.0, 2.0, 3.0], 4, 1)
    # std(X - X(:,1), 0, 2): row 0 deviations [0, 1, 3] -> N-1 normalisation; row 1 never moves -> the floor
    X = np.array([[2.0, 3.0, 5.0], [7.0, 7.0, 7.0]])
    sx = S.auto_state_prior(X)
    d = np.array([0.0, 1.0, 3.0])
    want0 = math.sqrt(np.sum((d - d.mean()) * (d - d.mean())) / 2.0)
    assert sx[0] == pytest.approx(want0, rel=1e-14)
    assert sx[1] == pytest.approx(want0 * 1e-3 + 1e-15, rel=1e-12)


def test_control_step_recursion():
    U0 = np.array([1.0, 2.0, 3.0, 4.0])
    dx = np.array([10.0, 20.0, 30.0, 40.0])
    U1 = S.control_step(U0, dx, np.array([1, 3]), kp=0.5, rho=1.0)         # kp/(1+rho) = 0.25
    assert np.allclose(U1, [1.0, 2.0 - 5.0, 3.0, 4.0 - 10.0])
    assert np.array_equal(U0, [1.0, 2.0, 3.0, 4.0])                          # input untouched


def test_reset_frames_round_half_away_from_zero():
    r = S.reset_frames([25.0, 400.0, 600.0, 5.0], 10.0, wof=1, T=50)       # 2.5 -> 3 (MATLAB round), 40, >T, 0.5 -> 1 (not > wof)
    assert list(r) == [3, 40]


def _toy_loop(kp, resets=(), T=5):
    H = np.eye(2)
    X = np.array([[0.0, 1.0, 3.0, 6.0, 10.0], [0.0, -1.0, -1.0, -2.0, -2.0]])[:, :T]     # made up
    U = np.zeros(2)
    Uh = np.tile(U[:, None], (1, T))
    Rm = np.eye(2)                                                           # a perfect estimator

    def msense(t, Uc):
        return H @ (X[:, t - 1] + Uc)
    seen = []

    def wlin(t, Uh_):
        seen.append(Uh_[:, t - 1].copy())
        return np.zeros(2)

    def ridge_reset(w):
        return np.array([5.0, 5.0])
    Uh, Ms = S.metrology_loop(X, U, Uh, 1, np.array([0, 1]), Rm, msense, wlin, ridge_reset, kp, 0.0, np.array(resets, int))
    return X, Uh, Ms, seen


def test_metrology_loop_nulls_the_drift_with_unit_gain():
    X, Uh, Ms, _ = _toy_loop(1.0)
    # Uh(t) = -(X(t) - X(1)) for kp = 1 and a perfect estimator (the recursion by hand)
    assert np.allclose(Uh, -(X - X[:, :1]), atol=1e-15)
    # half gain: Uh(t) = Uh(t-1) - 0.5*(X(t) + Uh(t-1) - X(1))
    X, Uh, Ms, _ = _toy_loop(0.5)
    want = np.zeros_like(X)
    for t in range(1, X.shape[1]):
        want[:, t] = want[:, t - 1] - 0.5 * (X[:, t] + want[:, t - 1] - X[:, 0])
    assert np.allclose(Uh, want, atol=1e-15)
    assert np.abs(Uh[:, 1:]).max() > 0.1


def test_metrology_loop_reset_rereferences_the_target():
    # reset at frame 3: Uh(:,3) += ridge_reset(...) = +5, and m_ref = msense_(3, Uh(:,3)) -> the next step sees only X(4)-X(3)
    X, Uh, Ms, seen = _toy_loop(1.0, resets=(3,))
    u3 = -(X[:, 2] - X[:, 0]) + 5.0
    assert np.allclose(Uh[:, 2], u3, atol=1e-15)
    assert np.allclose(Uh[:, 3], u3 - (X[:, 3] - X[:, 2]), atol=1e-15)       # re-referenced to frame 3
    assert np.allclose(seen[0], u3 - 5.0)                                    # wlin_ reads Uh(:,3) after the control update, before the reset is added
    # frames before wof stay zero
    Uh2 = np.ones((2, 4))
    Uh2, _ = S.metrology_loop(np.zeros((2, 4)), np.zeros(2), Uh2, 3, np.array([0, 1]), np.eye(2), lambda t, u: u,
                              lambda t, u: np.zeros(2), lambda w: w, 1.0, 0.0, np.array([], int))
    assert np.all(Uh2[:, :2] == 0)


def test_strehl_pure_piston_is_one_and_two_level_closed_form():
    cbm, wvl = 1e-3, 5e-4                       # made up: a mm deck, dW in metres = raw * cbm; lambda in WaveUnits (mm)
    W = np.full((8, 8), 0.37 * wvl * cbm)       # a constant OPD (piston) of 0.37 waves
    assert S.strehl_opd(W, cbm, wvl) == pytest.approx(1.0, abs=1e-14)
    # a quarter of the pixels a quarter wave high: S = |0.75 + 0.25 i|^2 = 0.625
    W = np.zeros((8, 8))
    W[:2, :] = 0.25 * wvl * cbm
    assert S.strehl_opd(W, cbm, wvl) == pytest.approx(0.625, abs=1e-14)
    # half the pixels half a wave high: the mean field vanishes
    W = np.zeros((8, 8))
    W[:4, :] = 0.5 * wvl * cbm
    assert S.strehl_opd(W, cbm, wvl) == pytest.approx(0.0, abs=1e-14)
    # NaN pixels are outside the pupil; an empty pupil gives 1
    W[4:, :] = np.nan
    assert S.strehl_opd(W, cbm, wvl) == pytest.approx(1.0, abs=1e-14)
    assert S.strehl_opd(np.full((3, 3), np.nan), cbm, wvl) == 1.0
    # BaseUnits mm with WaveUnits m (cwm = 1): the wavelength 5e-7 is in metres whatever the base unit
    W = np.zeros((8, 8))
    W[:2, :] = 0.25 * 5e-7
    assert S.strehl_opd(W, 1.0, 5e-7) == pytest.approx(0.625, abs=1e-14)
    assert S.wave_unit_to_metres(type("M", (), {"sys_units": staticmethod(lambda: ("mm", "m"))})) == 1.0
    assert S.wave_unit_to_metres(type("M", (), {"sys_units": staticmethod(lambda: ("m", "um"))})) == 1e-6
    assert S.rms_([]) == 0.0 and S.rms_([3.0, 4.0]) == pytest.approx(math.sqrt(12.5))


def test_the_peak_to_valley_is_taken_over_the_same_values_as_the_rms():
    assert S.pv_([]) == 0.0
    assert S.pv_(np.array([[1.0, -2.0], [4.0, 0.5]])) == 6.0
    assert S.pv_([3.0]) == 0.0


def _fake_sens():
    # made up: two fields stacked on 2 x 1 tiles of a 4 x 4 canvas: field 0 'C' in tile (1, 0), field 1 in tile (0, 0)
    ri = np.array([5, 6, 7, 1, 2], np.int64)            # 1-based global rows
    ci = np.array([1, 2, 3, 1, 2], np.int64)
    rf = np.array([0, 0, 0, 1, 1])
    J = np.array([[1.0, 10.0], [2.0, 20.0], [6.0, 30.0], [9.0, 9.0], [9.0, 9.0]])
    return {"dwdx_J": J, "dwdx_names": np.array(["Elt 3 Rx", "Elt 3 Tz"], object), "dwdx_i": ri, "dwdx_j": ci,
            "dwdx_row_field": rf, "dwdx_w0": np.ones(5), "dwdx_field_names": np.array(["C", "UL"], object),
            "dwdx_field_table": np.array([[0.0, 0.0, 1.0, 0.0], [1.0, 1.0, 0.0, 0.0]]),
            "meta": {"piston": "keep", "opd_ref": "chief"}}


def test_center_block_tile_offset_piston_and_translation_scale():
    Sx = _fake_sens()
    blk = S.center_block(Sx, "dwdx", "remove", cbm=1e-3)
    assert blk["tile"] == (1, 0) and blk["B"].shape == (3, 2)
    # translation column per BaseUnit -> per metre: / cbm; then the column mean is removed (macos.piston)
    tz = np.array([10.0, 20.0, 30.0]) / 1e-3
    assert np.allclose(blk["B"][:, 1], tz - tz.mean())
    assert np.allclose(blk["B"][:, 0], np.array([1.0, 2.0, 6.0]) - 3.0)
    keep = S.center_block(Sx, "dwdx", "keep", cbm=1.0)
    assert np.allclose(keep["B"][:, 0], [1.0, 2.0, 6.0])
    ri, ci = S._local_pixels(blk, 4)                  # tile (1, 0) of a 4 x 4 canvas: rows 4..7 -> 0..3
    assert list(ri) == [0, 1, 2] and list(ci) == [0, 1, 2]
    with pytest.raises(ValueError):
        S._local_pixels(blk, 2)                       # the engine canvas is not the harvest's
    D = S.zmap(np.array([1.0, 2.0, 3.0]), ri, ci, 4)
    assert D[0, 0] == 1 and D[2, 2] == 3 and D.sum() == 6


def test_dwdx_cols_order_and_missing_body():
    names = [f"Elt {e} {d}" for e in (4, 7) for d in S.DOFN]
    B = np.arange(2 * 12, dtype=float).reshape(2, 12)
    out, no = S.dwdx_cols(B, names, [7, 4, 9])
    assert np.array_equal(out[:, :6], B[:, 6:12]) and np.array_equal(out[:, 6:12], B[:, :6])
    assert no == [9] and np.all(out[:, 12:] == 0)


def test_center_block_from_a_reference_style_mat(tmp_path):
    # made up: a minimal MATLAB-style file (the per-field cells of s4_ref.mat in the same names)
    w = np.zeros((4, 3))
    w[1, 0], w[3, 0], w[0, 2] = 2.0, -1.0, 5.0              # nonzeros; find() is column-major: (1,0), (3,0), (0,2)
    B = np.array([[1.0, 100.0], [3.0, 200.0], [8.0, 600.0]])
    M = {"ox_field_names": np.array(["UL", "C"], dtype=object), "ox_channel_names": np.array(["Elt 2 Rx", "Elt 2 Tx"], dtype=object),
         "ox_trans_output": "base", "ox_opd_piston": "kept",
         "ox_per_field_dwdx_1": np.full((3, 2), 7.0), "ox_per_field_w_nom_2d_1": w,
         "ox_per_field_dwdx_2": B, "ox_per_field_w_nom_2d_2": w}
    p = str(tmp_path / "s4_ref.mat")
    scipy.io.savemat(p, M)
    blk = S.center_block(p, "dwdx", "remove", cbm=1e-3)
    assert list(blk["ri"]) == [1, 3, 0] and list(blk["ci"]) == [0, 0, 2] and blk["size"] == (4, 3)
    assert np.allclose(blk["B"][:, 0], B[:, 0] - B[:, 0].mean())
    tx = B[:, 1] / 1e-3
    assert np.allclose(blk["B"][:, 1], tx - tx.mean())
    with pytest.raises(ValueError):
        S._local_pixels(blk, 4)                            # the canvas is 4 x 3, not 4 x 4


def test_the_record_s_centre_blocks_are_read_from_the_record():
    """The centre field's blocks of the record `s4_ref.mat` (shapes from the record): the rows are the 666 rays of the pupil,
    the columns the channels, and the pixel map is the record's nominal map's nonzeros (column-major)."""
    M = scipy.io.loadmat(JAC, squeeze_me=True, variable_names=["ox_per_field_dwdx_1", "ox_channel_names", "oz_per_field_dwdz_1",
                                                               "og_per_field_dwdg_1", "ox_per_field_w_nom_2d_1"])
    for leg, var, col in (("dwdx", "ox_per_field_dwdx_1", "ox_channel_names"), ("dwdz", "oz_per_field_dwdz_1", None),
                          ("dwdgrid", "og_per_field_dwdg_1", None)):
        blk = S.center_block(JAC, leg, "keep", 1.0)
        assert blk["B"].shape == M[var].shape and blk["size"] == M["ox_per_field_w_nom_2d_1"].shape
        assert blk["ri"].size == blk["B"].shape[0] == 666
    assert blk["B"].shape == (666, 42)
    assert S.center_block(JAC, "dwdx", "keep", 1.0)["names"][0] == _text(np.atleast_1d(M["ox_channel_names"])[0])
    sgb, rx = S.grid_info(JAC)
    assert len(sgb["seg"]) == 7 and rx.endswith("s4_grid.in")
    sgb2, rx2 = S.grid_info(dict(meta=dict(grid_deck="y/b.in")))
    assert sgb2 is None and rx2 == "y/b.in"


def _base_jac():
    return dict(dwdx_J=np.zeros((3, 54)), dwdx_names=np.array([f"Elt {e} {d}" for e in range(1, 10) for d in S.DOFN], dtype=object),
                dwdx_i=np.array([1, 2, 3]), dwdx_j=np.array([1, 1, 1]), dwdx_row_field=np.zeros(3, int),
                dwdx_field_table=np.array([[0.0, 0, 0, 0]]), dwdx_field_names=np.array(["C"], dtype=object),
                dwdx_w0=np.ones(3), meta=dict(piston="keep", opd_ref="chief"))


def test_a_grid_state_without_a_grid_leg_is_refused_before_any_engine_call(tmp_path):
    """Made up: an empty jac (no dwdx) is refused (`ValueError`) before the engine is touched."""
    met = dict(bodies=np.arange(1, 10), dldx=np.zeros((4, 54)), seg_nseg=7)
    ts = dict(dt=1.0, x=np.zeros((54, 3)), g=np.ones((2, 3)))
    with pytest.raises(ValueError):
        run_simulator(DECK, HX, {}, met, ts, str(tmp_path), "x", met_rx=DECK, verbose=False)
    with pytest.raises(FileNotFoundError, match="seg_in"):
        run_simulator("/nonexistent/a.in", HX, {}, met, ts, str(tmp_path), "x", met_rx=DECK, verbose=False)
    with pytest.raises(ValueError, match="piston"):
        run_simulator(DECK, HX, {}, met, ts, str(tmp_path), "x", met_rx=DECK, piston="maybe", verbose=False)


def test_grid_states_need_a_grid_leg_and_a_basis(tmp_path):
    """Made up: a harvest with no grid leg is refused ("no og"); one with a grid leg but no influence basis is refused
    ("no sgb"; MATLAB's refusal, run_simulator.m:415-419).  Neither reaches the engine."""
    met = dict(bodies=np.arange(1, 10), dldx=np.zeros((4, 54)), seg_nseg=7)
    ts = dict(dt=1.0, x=np.zeros((54, 3)), g=np.ones((2, 3)))
    base = _base_jac()
    with pytest.raises(ValueError, match="no og"):
        run_simulator(DECK, HX, base, met, ts, str(tmp_path), "x", met_rx=DECK, verbose=False)
    withg = dict(base, dwdgrid_J=np.ones((3, 2)), dwdgrid_names=np.array(["Elt 1 Grid1", "Elt 1 Grid2"], dtype=object),
                 dwdgrid_i=np.array([1, 2, 3]), dwdgrid_j=np.array([1, 1, 1]), dwdgrid_row_field=np.zeros(3, int),
                 dwdgrid_field_table=np.array([[0.0, 0, 0, 0]]), dwdgrid_field_names=np.array(["C"], dtype=object),
                 dwdgrid_w0=np.ones(3))
    with pytest.raises(ValueError, match="no sgb"):
        run_simulator(DECK, HX, withg, met, ts, str(tmp_path), "x", met_rx=DECK, verbose=False)


class FakeM:
    """Made up: the part of the binding the grid channel uses (a grid-element list, grid sizes, elt_grid_add and modify)."""

    def __init__(self, grid_elts=(1, 2, 5, 8), n=4):
        self.grid_elts, self.n = list(grid_elts), n
        self.adds, self.modifies = [], 0

    def elt_grid_fnd(self):
        return np.array(self.grid_elts)

    def elt_grid_npts(self, ie):
        return np.array([self.n])

    def elt_grid_add(self, srf, g):
        self.adds.append((srf, np.array(g, float, copy=True)))

    def modify(self):
        self.modifies += 1


def _map(n=4):
    return np.arange(1.0, n * n + 1).reshape(n, n)             # asymmetric: M != M.T


def test_grid_state_channels_are_matched_by_name():
    m = FakeM(grid_elts=(1, 2), n=4)
    sgb = dict(seg=[dict(iElt=1, B=np.stack([_map(), 2 * _map()], axis=2)), dict(iElt=2, B=np.stack([_map(), 3 * _map()], axis=2))])
    names = ["Elt 2 Grid2", "Elt 1 Grid1", "Elt 1 Grid2"]          # a state-vector order that is NOT the basis order
    Gs = np.array([[0.0, 1.0], [0.0, 0.0], [5.0, 0.0]])
    out = S._grid_state_channels(m, Gs, names, sgb)
    assert [(r, c.name) for r, c in out] == [(0, "Elt 2 Grid2"), (2, "Elt 1 Grid2")]      # rows that ever move, matched by name
    assert np.array_equal(out[0][1].map, 3 * _map())
    with pytest.raises(ValueError, match="sgb lacks"):
        S._grid_state_channels(m, np.ones((1, 2)), ["Elt 9 Grid1"], sgb)


def test_the_units_block_names_what_the_deck_says(tmp_path):
    """`runner_units` (MATLAB's `runner_units.m`, convention 'si'): the unit names come from the deck's text where it can be
    read, else from the engine, and a name is never given that the factor does not stand behind.  Made up decks and engines."""
    class Eng:
        def __init__(self, b, w):
            self.b, self.w = b, w

        def sys_units(self):
            return self.b, self.w

    def deck(txt):
        p = tmp_path / "d.in"
        p.write_text(txt)
        return str(p)
    extra = [("inputs", "ts in <BaseUnits>")]
    u, L = S.runner_units(Eng("mm", "um"), 1e-3, extra, deck("BaseUnits= mm\nWaveUnits= nm\nWaveUnits= UM\n"))
    assert u["base_unit"] == "mm" and u["wave_unit"] == "um" and u["wave_unit_m"] == 1e-6        # the LAST line, any case
    assert L[1] == "    deck                 BaseUnits = mm (0.001 m), WaveUnits = um (1e-06 m)"
    assert L[-3] == "    inputs               ts in mm" and L[0] == "  UNITS " + "-" * 63 and L[-1] == "  " + "-" * 69
    u, L = S.runner_units(Eng("mm", "m"), 2e-3, [], deck("WaveUnits= parsec\n"))            # BaseUnits factor is not mm's
    assert u["base_unit"] == "unknown" and u["wave_unit"] == "unknown" and np.isnan(u["wave_unit_m"])
    assert "WaveUnits = unknown (the deck spells it 'parsec')" in L[1]
    u, L = S.runner_units(Eng("none", "none"), 1.0, [], deck("WaveUnits= none\n"))
    assert u["base_unit"] == "none" and u["wave_unit"] == "none" and u["wave_unit_m"] == 1.0
    u, L = S.runner_units(Eng("m", "nm"), 1.0, [], deck("nothing here\n"))                  # no WaveUnits line: the engine's id
    assert u["wave_unit"] == "nm" and "(from the engine; the deck was not read)" in L[1]
    u, L = S.runner_units(Eng("m", "m"), 1.0, [], "/nonexistent/d.in")                       # id 1 is m OR an unknown spelling
    assert u["wave_unit"] == "unknown" and "the engine reports m; the deck was not read" in L[1]


# ------------------------------------------------------------------------------------------------ make_history
def _toy_deck(nb=3, nseg=2, rows=40):
    rng = np.random.default_rng(5)                      # made up
    Bc = rng.standard_normal((rows, 6 * nb)) * 1e-3
    dmdx = rng.standard_normal((10, 6 * nb))
    return nb, nseg, Bc, dmdx


def test_make_history_A_scales_and_bias_ramp():
    """Made up deck: the structure and scales of scenario A (the draws are numpy's, not MATLAB's `rng(7)`)."""
    nb, nseg, Bc, dmdx = _toy_deck()
    h = make_history("A", Bc, dmdx, nb, nseg, T=50, dt=10.0, wfe_init=100e-6, seed=11)
    x = h["ts"]["x"]
    assert x.shape == (6 * nb, 50) and h["ts"]["dt"] == 10.0 and "z" not in h["ts"]
    # the initial pose is scaled to 100 um rms (about the mean); the 50 steps move it by nm only
    w0 = Bc @ x[:, 0]
    assert np.sqrt(np.mean((w0 - w0.mean()) ** 2)) == pytest.approx(100e-6, rel=1e-3)
    # the bias is -dmdx*pdir*(t/T): a linear ramp
    b = h["meas_bias"]
    assert b.shape == (10, 50)
    assert np.allclose(b[:, 24] / b[:, 49], 25.0 / 50.0, atol=1e-12)
    assert h["run_kw"]["wfc_reset_times"] == [400.0] and h["run_kw"]["wfc_on_frame"] == 2


def test_make_history_B_modes_and_scales():
    nb, nseg, Bc, dmdx = _toy_deck()
    names = [f"Elt {e} MonZern{k}" for e in (1, 2) for k in range(4, 12)]
    rng = np.random.default_rng(6)                      # made up
    Bz = rng.standard_normal((40, len(names))) * 1e-3
    h = make_history("B", Bc, dmdx, nb, nseg, z_names=names, Bz=Bz, T=50, seed=2)
    Z = h["ts"]["z"]
    assert Z.shape == (len(names), 50) and "g" not in h["ts"] and h["meas_bias"] is None
    nonzero = np.flatnonzero(np.any(Z != 0, axis=1))
    assert all(int(names[k].split("MonZern")[1]) in (4, 5, 6) for k in nonzero) and len(nonzero) > 0
    zlast = Z[:, -1]
    # z(T) - z(1) = 49/50 of the 60 nm focus/astig trend (rms of the wavefront), z0 = 10 nm

    def rc(v):
        return np.sqrt(np.mean((v - v.mean()) ** 2))
    z1 = Z[:, 0]
    dz = zlast - z1
    assert rc(Bz @ dz) == pytest.approx(60e-9 * 49 / 50, rel=1e-9)
    assert h["run_kw"]["loop_senses_figure"] is False and h["run_kw"]["wfc_reset_tol"] == 1e-5
    with pytest.raises(ValueError, match="needs Bz"):
        make_history("B", Bc, dmdx, nb, nseg)
    with pytest.raises(ValueError, match="scenario"):
        make_history("C", Bc, dmdx, nb, nseg)


def test_make_history_statistics_are_the_records_not_its_draws():
    """MATLAB's scenarios draw from `rng(7)` and numpy's draws are not MATLAB's: the histories of the recorded runs come from
    the record (`inputs`).  What `make_history` shares with them is the structure and the statistics, compared here on the
    record's own deck (`Bc`, `dmdx`, `qx` of `s7_inputs_ref.mat`): the first pose is scaled to the record's rms (`WFE_INIT`
    = 100 um, about the mean), the random walk's steps have the record's per-DOF standard deviation `qx` (to the sampling
    error of 50 draws of 54 DOFs), and the bias is `-dmdx * ramp`."""
    I = IN()
    Bc, dmdx, qx = np.asarray(I["Bc"], float), np.asarray(I["dmdx"], float), np.asarray(I["qx"], float)
    nb, nseg, T = int(I["nb"]), int(I["nseg"]), int(I["T"])
    h = make_history("A", Bc, dmdx, nb, nseg, T=T, dt=float(I["DT"]), wfe_init=float(I["WFE_INIT"]), seed=3)
    x = h["ts"]["x"]
    w0 = Bc @ x[:, 0]
    # the first frame is x0 plus one step: the scale of x0 is the record's to the size of a step (nm against 100 um)
    assert np.sqrt(np.mean((w0 - w0.mean()) ** 2)) == pytest.approx(float(I["WFE_INIT"]), rel=1e-3)
    inc = np.diff(x, axis=1)
    moving = qx > 0
    assert np.count_nonzero(moving) == 8 * 6 and np.all(inc[~moving] == 0)
    ratio = np.sqrt(np.mean(inc[moving] ** 2, axis=1)) / qx[moving]
    assert 0.6 < ratio.min() and ratio.max() < 1.5 and 0.9 < ratio.mean() < 1.1     # a sample of 49 steps: 1 to a few tens of percent
    b = h["meas_bias"]
    assert b.shape == dmdx.shape[0:1] + (T,)
    ramp = np.arange(1, T + 1) / T
    assert np.allclose(b[:, 9] / b[:, -1], ramp[9], rtol=1e-12)                # linear ramp, as MATLAB's pdrift
    assert h["run_kw"] == dict(wfc_on_frame=int(I["WOF"]), wfc_tol=float(I["ref_A_wfc_tol"]),
                               wfc_reset_times=[float(I["RESET_T"])], wfc_reset_tol=float(I["ref_A_wfc_reset_tol"]))


def test_scenario_B_grid_floor_is_the_reference_formula_and_make_history_uses_it():
    """`gdir` and `g0` of the record: the floor is 20 nm times a direction of unit rms of `Bg gdir`, repeated over the frames;
    `make_history` makes the same floor from its own draw (made up `Bg`), and leaves `g` out without `Bg`."""
    I = IN()
    Bg, gdir, g0 = np.asarray(I["Bg"], float), np.asarray(I["gdir"], float), np.asarray(I["g0"], float)

    def rmsx(v):
        v = np.asarray(v, float).ravel()
        return float(np.sqrt(np.mean((v - v.mean()) ** 2)))                 # piston removed (s7_simulate.m:58-59)
    # the same floor from `make_history` on the record's own `Bg`: 20 nm rms of the OPD, as the record's `g0` makes (made up draw)
    hr = make_history("B", np.asarray(I["Bc"], float), np.asarray(I["dmdx"], float), int(I["nb"]), int(I["nseg"]),
                      z_names=[f"Elt 1 MonZern{k}" for k in (4, 5, 6, 7)], Bz=np.random.default_rng(0).standard_normal((Bg.shape[0], 4)) * 1e-3, T=int(I["T"]), seed=2, Bg=Bg)
    gm = hr["ts"]["g"]
    assert gm.shape == np.asarray(I["tsB_g"]).shape and np.all(gm == gm[:, :1])
    assert rmsx(Bg @ gm[:, 0]) == pytest.approx(rmsx(Bg @ g0), rel=1e-9) and rmsx(Bg @ g0) == pytest.approx(20e-9, rel=1e-9)
    nb, nseg, nz, rows = 3, 2, 4, 30
    rng = np.random.default_rng(1)                                          # made up
    Bc = rng.standard_normal((rows, 6 * nb)) * 1e-3
    zn = [f"Elt 1 MonZern{k}" for k in (4, 5, 6, 7)]
    Bz = rng.standard_normal((rows, nz)) * 1e-3
    Bg2 = np.random.default_rng(9).standard_normal((rows, 6)) * 1e-3
    h = make_history("B", Bc, rng.standard_normal((5, 6 * nb)), nb, nseg, z_names=zn, Bz=Bz, T=7, seed=3, Bg=Bg2)
    g = h["ts"]["g"]
    assert g.shape == (6, 7) and np.all(g == g[:, :1]) and np.abs(g).max() > 0       # static over the frames
    assert rmsx(Bg2 @ g[:, 0]) == pytest.approx(20e-9, rel=1e-9)                     # the floor is 20 nm rms of the OPD
    assert "g" not in make_history("B", Bc, rng.standard_normal((5, 6 * nb)), nb, nseg, z_names=zn, Bz=Bz, T=7, seed=3)["ts"]


def test_scenario_options_are_the_ones_s7_passes():
    """The options of the two calls of `s7_simulate.m` (lines 95-101 and 124-130), against the record's own
    (`ref_A_*`, `ref_B_*` of `s7_inputs_ref.mat`)."""
    I = IN()
    a, b = S.scenario_options("A"), S.scenario_options("B")
    assert a == dict(wfc_on_frame=int(I["ref_A_wfc_on_frame"]), wfc_tol=float(I["ref_A_wfc_tol"]),
                     wfc_reset_times=[float(I["ref_reset_times"])], wfc_reset_tol=float(I["ref_A_wfc_reset_tol"]))
    assert b == dict(wfc_on_frame=int(I["ref_B_wfc_on_frame"]), wfc_tol=float(I["ref_B_wfc_tol"]),
                     loop_senses_figure=bool(I["ref_B_loop_senses_figure"]), wfc_reset_times=[float(I["ref_reset_times"])],
                     wfc_reset_tol=float(I["ref_B_wfc_reset_tol"]))
    assert type(b["wfc_on_frame"]) is int and type(b["loop_senses_figure"]) is bool
    with pytest.raises(ValueError):
        S.scenario_options("C")


# ======================================================================================== the three recorded runs (engine)
pytestmark_engine = pytest.mark.needs_macos


@pytest.mark.needs_macos
@pytest.mark.parametrize("case", CASES)
def test_structure_names_and_counts_equal_the_record(runs, case):
    d, runs_ = runs
    a, r = runs_[case], R()
    T = int(IN()["T"])
    assert a["t"].shape == rec(case, "t").shape == (T + 1,) and np.array_equal(a["t"], rec(case, "t"))
    for k in ("rms_wfe_unc", "rms_wfe_corr", "pv_wfe_unc", "pv_wfe_corr", "strehl_unc", "strehl_corr", "strehl_bb"):
        assert a[k].shape == rec(case, k).shape, k
    assert a["u_hist"].shape == rec(case, "u_hist").shape == (48, T) and a["m_hist"].shape == rec(case, "m_hist").shape == (120, T)
    assert np.array_equal(a["u_bodies"], rec(case, "u_bodies")) and np.array_equal(a["bodies"], rec(case, "bodies"))
    assert a["u"].shape == rec(case, "u").shape and a["u_full"].shape == rec(case, "u_full").shape
    assert a["psf_elt"] == int(r["%s_psf_elt" % case]) == 17 and a["dt"] == float(r["%s_dt" % case])
    assert a["engine_l"] is bool(r["%s_engine_l" % case]) and a["met_loop"] is bool(r["%s_met_loop" % case]) is True
    assert a["engine_l"] is (case != "B")                       # the grid deck declares no metrology
    assert a["exit_pupil"] == _text(r["%s_exit_pupil" % case]) == "finder"
    assert a["baseline_vs_harvest_nm"].shape == rec(case, "baseline_vs_harvest_nm").shape == (2,)
    for k in ("rms_unc_nm", "pv_unc_nm", "rms_corr_nm", "pv_corr_nm", "w_rel", "strehl_unc", "strehl_corr", "strehl_bb", "l_max_nm",
              "e_max_nm", "l_rel"):
        assert rec_table(case, k).shape == (T + 1,)
    assert len(a["table"]) == T + 1 and np.array_equal(np.array([q["t"] for q in a["table"]]), rec_table(case, "t"))
    assert a["wfc_on_frame"] == int(IN()["ref_A_wfc_on_frame"]) == 2 and list(a["reset_frames"]) == [40]
    assert os.path.isfile(a["report"]) and os.path.isfile(a["npz"]) and os.path.isfile(a["mat"])
    if case == "B":
        assert a["dmdgrid"].shape == rec(case, "dmdgrid").shape == (120, 42)
    assert a["units"]["base_unit"] == _text(r["%s_units_base_unit" % case]) == "m"
    assert (a["units"]["convention"], a["units"]["opd"], a["units"]["printed_wavefront"], a["units"]["rotation"],
            a["units"]["translation"], a["units"]["note"]) == tuple(_text(r["%s_units_%s" % (case, k)]) for k in (
                "convention", "opd", "printed_wavefront", "rotation", "translation", "note"))
    assert a["units"]["base_unit_m"] == float(r["%s_units_base_unit_m" % case]) and a["units"]["wave_unit"] == _text(
        r["%s_units_wave_unit" % case])


@pytest.mark.needs_macos
@pytest.mark.parametrize("case", CASES)
def test_series_against_the_record(runs, case):
    """`rms_wfe_unc`, `rms_wfe_corr`, `pv_wfe_unc`, `pv_wfe_corr`, `strehl_unc`, `strehl_corr` over the 51 frames, each frame
    to its own value; `u_hist` and `m_hist` to their largest element."""
    d, runs_ = runs
    a = runs_[case]
    for k in ("rms_wfe_unc", "rms_wfe_corr", "pv_wfe_unc", "pv_wfe_corr", "strehl_unc", "strehl_corr"):
        own(k, a[k], rec(case, k))
    for k in ("u_hist", "m_hist"):
        big(k, a[k], rec(case, k))
    own("strehl_bb", a["strehl_bb"], rec(case, "strehl_bb"))          # MATLAB always computes it; here `broadband=True`


@pytest.mark.needs_macos
@pytest.mark.parametrize("case", CASES)
def test_the_differences_start_at_the_first_correction(runs, case):
    """The uncorrected pass (the history on the engine) is MATLAB's to rounding; the corrected leg differs more once the first
    wavefront correction (a singular-value decomposition: numpy's, not MATLAB's, to the last bit) is applied, from frame 2
    (t = 20 s) on.  Said as numbers: the largest relative difference of `rms_wfe_corr` before frame 2 is far below the one from
    frame 2 on, and the correction's first frame already differs more than any frame before it.  (The size before frame 2 goes
    through `held`; the inequalities are the finding.)"""
    d, runs_ = runs
    a = runs_[case]
    ml = rec(case, "rms_wfe_corr")
    rel = np.abs(a["rms_wfe_corr"] - ml) / np.abs(ml)
    wof = a["wfc_on_frame"]
    held("start.before", rel[:wof].max())                    # the size before the correction: rounding
    assert rel[wof:].max() > rel[:wof].max() and rel[wof] > rel[:wof].max()     # more after it, and it starts at the first frame with it


@pytest.mark.needs_macos
@pytest.mark.parametrize("case", CASES)
def test_summary_numbers_against_the_record(runs, case):
    """The corrected rms where the wavefront control turns on, the frame before the 400 s reset, the reset frame and the
    last (`s7_simulate.m`'s summary lines): the reset takes the corrected rms down, in MATLAB's record and here."""
    d, runs_ = runs
    a = runs_[case]
    t = a["t"]
    ib, ia = int(np.flatnonzero(t < 400)[-1]), int(np.flatnonzero(t >= 400)[0])
    idx = [a["wfc_on_frame"], ib, ia, len(t) - 1]
    ml = rec(case, "rms_wfe_corr")
    own("summary_rms_wfe_corr", a["rms_wfe_corr"][idx], ml[idx])
    assert a["rms_wfe_corr"][ia] < a["rms_wfe_corr"][ib] and ml[ia] < ml[ib]
    assert idx == [2, 39, 40, 50]


@pytest.mark.needs_macos
@pytest.mark.parametrize("case", CASES)
def test_table_against_the_record(runs, case):
    """The per-frame table: the engine-vs-linear increment `w_rel`, the largest gauge readings and the beam-length
    cross-check `l_rel`, with the NaN ("null") places of the record."""
    d, runs_ = runs
    a = runs_[case]
    for f, lab in (("w_rel", "table.w_rel"), ("l_max_nm", "table.l_max_nm"), ("e_max_nm", "table.e_max_nm"),
                   ("l_rel", "table.l_rel"), ("rms_unc_nm", "table.rms_unc_nm"), ("pv_corr_nm", "table.pv_corr_nm")):
        mine = np.array([q[f] for q in a["table"]], float)
        theirs = rec_table(case, f)
        if f in ("l_max_nm", "e_max_nm"):
            big(lab, mine, theirs)
        else:
            own(lab, mine, theirs)


# ------------------------------------------------------------------------------------------------ the printed report
NUM = re.compile(r"null|[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?")


def _unit_sig(v, digits):
    """One unit of the last of `digits` significant digits of a printed number."""
    return 10.0 ** (math.floor(math.log10(abs(v))) - (digits - 1)) if v != 0 and np.isfinite(v) else 1.0


def _num(tok):
    return float("nan") if tok == "null" else float(tok)


ROW = re.compile(r"^\s+(\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)$")
# the table's columns in the report: t, rms_unc, pv_unc, rms_corr, pv_corr, w_rel, S_unc, S_corr, S_bb, |l|max, |e|max, l_rel
# and the digits each is printed with (None: exact; "dec3": three decimals; the broadband strehl is not computed by default)
ROW_DIGITS = [None, 4, 4, 4, 4, 3, "dec3", "dec3", "dec3", 3, 3, 3]
LINE_SPECS = [
    # (regex, one entry per group: None = the text must be equal, "int" = a whole number equal, n = n significant digits)
    (r"initial wavefront control @ frame (\d+) \(t=(\S+) s\): uncorrected w rms (\S+) um \(PV (\S+)\) -> predicted residual (\S+) "
     r"nm \(PV (\S+)\)", ["int", "int", 4, 4, 4, 4]),
    (r"\(u on (\d+) bodies, ridge (\S+), (\d+)/(\d+) directions with sv > lam, \|u\| max (\S+)\)", ["int", None, "int", "int", 4]),
    (r"wfc iteration (\d+): engine residual (\S+) nm rms \(PV (\S+)\) -> update \|du\| max (\S+)", ["int", 4, 4, 4]),
    (r"state prior sigma (\S+)\.\.(\S+) m \((.*)\); loop senses figure: (\d); meas bias: (\d)", [2, 2, None, "int", "int"]),
    (r"R_meas = .*, kp (\S+), rho (\S+); sensor sigma \[(\S+) (\S+)\] m;", [None, None, None, None]),
    (r"WF-maintenance recontrol at t = (\S+) s \(reset ridge (\S+)\)", ["int", None]),
    (r"\[5\] final: rms WFE (\S+) nm \(PV (\S+)\) uncorrected vs (\S+) nm \(PV (\S+)\) corrected;", [4, 4, 4, 4]),
    (r"Strehl (\S+) uncorrected vs (\S+) corrected \((\S+) broadband\); worst w_rel (\S+)", ["dec4", "dec4", "dec4", 3]),
    (r"\[1\] baseline on (\S+): (\d+) rays in pupil; psf @ elt (\d+), peak (\S+);", [None, "int", "int", 3]),
    (r"COMPOSE band \[(.*)\] WaveUnits, (\d+) px @ (\S+) um;(.*)engine l (.*)", [None, "int", 3, None, None]),
    (r"states: x (\d+)x(\d+)(.*);  sim Rx (\S+)", ["int", "int", None, None]),
    (r"engine-l cross-check \(corrected leg\): worst l_rel (\S+)", [3]),
]


EXIT_NUMBERS = re.compile(r"^\s+\S+ nm rms, \S+ nm PV \(mean removed\)$")


def _collect(path):
    """The lines of a report that carry numbers: ('row', tokens) for a table row, ('spec', k, groups) for the lines of
    LINE_SPECS, ('text', line) for every other line (the words must be equal; the folder of the record is `<HERE>`).  Not
    collected: blank lines, the `times:` and `artifacts:` lines (other words: the Python writes no frames or GIF), and the
    two numbers of the exit-pupil lines (compared in `test_units_block_and_exit_pupil_lines_equal_the_records`)."""
    out = []
    for ln in open(path).read().split("\n"):
        ln = ln.replace(CHAIN, "<HERE>")
        m = ROW.match(ln)
        if m:
            out.append(("row", list(m.groups())))
            continue
        for k, (rx, _) in enumerate(LINE_SPECS):
            g = re.search(rx, ln)
            if g:
                out.append(("spec", k, list(g.groups())))
                break
        else:
            if not ln.strip() or ln.startswith("times:") or "artifacts:" in ln or EXIT_NUMBERS.match(ln):
                continue
            out.append(("text", ln))
    return out


def _units(py_tok, ml_tok, digits):
    """(python number, MATLAB number) in units of the last printed digit; whole numbers and words must be equal."""
    if digits is None:
        assert py_tok == ml_tok, (py_tok, ml_tok)
        return None
    if digits == "int":
        assert float(py_tok) == float(ml_tok), (py_tok, ml_tok)
        return None
    pv, mv = _num(py_tok), _num(ml_tok)
    assert (py_tok == "null") == (ml_tok == "null"), (py_tok, ml_tok)           # the null places
    if ml_tok == "null":
        return None
    u = 1e-3 if digits == "dec3" else 1e-4 if digits == "dec4" else _unit_sig(mv, digits)
    return pv / u, mv / u


def _compare_reports(mine_path, theirs_path):
    """Words equal, null places equal, and the numbers in units of the last printed digit: (py, ml) arrays."""
    mine, theirs = _collect(mine_path), _collect(theirs_path)
    assert len(mine) == len(theirs), (len(mine), len(theirs))
    py_u, ml_u = [], []
    for p, q in zip(mine, theirs):
        assert p[0] == q[0], (p, q)
        if p[0] == "text":
            assert re.sub(r"\s+", " ", p[1]) == re.sub(r"\s+", " ", q[1]), (p, q)
        elif p[0] == "row":
            for c, (pt, qt) in enumerate(zip(p[1], q[1])):
                if ROW_DIGITS[c] == "skip":
                    continue
                v = _units(pt, qt, "int" if ROW_DIGITS[c] is None else ROW_DIGITS[c])
                if v is not None:
                    py_u.append(v[0])
                    ml_u.append(v[1])
        else:
            assert p[1] == q[1]
            for pt, qt, dg in zip(p[2], q[2], LINE_SPECS[p[1]][1]):
                v = _units(pt, qt, dg)
                if v is not None:
                    py_u.append(v[0])
                    ml_u.append(v[1])
    return np.array(py_u), np.array(ml_u)


@pytest.mark.needs_macos
@pytest.mark.parametrize("case", CASES)
def test_printed_report_against_the_records_report(runs, case):
    """The report against MATLAB's (`s7<case>_report.txt`): the same lines in the same order, the same words, the `null` places
    and the whole numbers equal, and every other number within a bound in units of its last printed digit (the table's rms and
    pv to 4 significant digits, the ratios to 3, the strehl to 3 decimals; the broadband column is not computed by default and
    is not compared); the differences go through `measure` in those units."""
    d, runs_ = runs
    py_u, ml_u = _compare_reports(runs_[case]["report"], REPORTS[case])
    assert py_u.size > 400
    measure("report.units", py_u, ml_u)
    dmax = float(np.abs(py_u - ml_u).max())
    assert passes(dmax, _bound("report.units", 1.0)), dmax
    assert ("m bars are the LINEAR measurement model" in open(runs_[case]["report"]).read()) is (case == "B")


@pytest.mark.needs_macos
@pytest.mark.parametrize("case", CASES)
def test_units_block_and_exit_pupil_lines_equal_the_records(runs, case):
    """The UNITS block (every line, word for word) and the exit-pupil lines of the report: MATLAB's words, the finder's verdict,
    and the baseline against the harvest's nominal map (0 nm in the record: both read on the same sphere; here zero but for
    rounding, held relative to the peak to valley of the harvest's nominal map, in nm)."""
    d, runs_ = runs
    a = runs_[case]
    mine, theirs = open(a["report"]).read(), open(REPORTS[case]).read()
    blk = re.compile(r"  UNITS -+\n(?:    .*\n)+  -{69}\n")
    p, q = blk.search(mine), blk.search(theirs)
    assert p and q and p.group(0) == q.group(0)
    xp = re.compile(r"    exit pupil: (.*?); engine baseline less the harvest's nominal map:\n    (\S+) nm rms, (\S+) nm PV \(mean removed\)\n")
    p, q = xp.search(mine), xp.search(theirs)
    assert p and q and p.group(1) == q.group(1) == "placed by the finder, as in the harvest"
    J = C.load_jac_compare(JAC)["x"]
    N = int(np.asarray(scipy.io.loadmat(JAC, squeeze_me=True, variable_names=["ox_per_field_w_nom_2d_1"])["ox_per_field_w_nom_2d_1"]).shape[0])
    _, ii, jj = C.center_block(J, N, False)
    w = C._center_map_of(J, ii, jj, (N, N))[C._center_mask(J, None, ii, jj, (N, N))]
    scale = float(np.ptp(w)) * 1e9                                  # nm: the size of the map it is a difference of
    mine_nm = np.array([float(p.group(2)), float(p.group(3))])
    ml_nm = np.array([float(q.group(2)), float(q.group(3))])
    assert np.array_equal(ml_nm, [0.0, 0.0])
    measure("baseline_vs_harvest_nm", mine_nm, ml_nm)
    b = _bound("baseline_vs_harvest_nm", scale)
    assert passes(float(np.abs(mine_nm - ml_nm).max()), b) and passes(float(np.abs(a["baseline_vs_harvest_nm"] - rec(case, "baseline_vs_harvest_nm")).max()), b)


# ------------------------------------------------------------------------------------------------ a short history (unmarked)
@pytest.mark.needs_macos
def test_a_short_history_plays_both_passes_the_correction_the_loop_and_a_reset(tmp_path):
    """The first 6 frames of scenario A's own inputs with a reset at frame 4 (t = 40 s; the record's is at 400 s), the explicit
    state prior of the whole history so that the loop is the record's, the broadband Strehl ON.  Frames 0 to 3 are MATLAB's
    (series, `u_hist`, `m_hist`, and the broadband Strehl `strehl_bb` of the record, which MATLAB always computes); the reset at
    frame 4 is the record's reset at a different time: it takes the corrected rms down to under half of the frame before.  The
    whole of the run takes about 2 seconds."""
    a = run("A", tmp_path, "short", frames=6, wfc_reset_times=[40.0], broadband=True, npix=128)
    assert list(a["reset_frames"]) == [4] and a["t"].shape == (7,) and a["u_hist"].shape == (48, 6) and a["m_hist"].shape == (120, 6)
    for k in ("rms_wfe_corr", "pv_wfe_corr", "strehl_corr"):
        own(k, a[k][:4], rec("A", k)[:4])
    own("rms_wfe_unc", a["rms_wfe_unc"][:7], rec("A", "rms_wfe_unc")[:7])        # pass 1 does not depend on the length
    big("u_hist", a["u_hist"][:, :3], rec("A", "u_hist")[:, :3])
    big("m_hist", a["m_hist"][:, :3], rec("A", "m_hist")[:, :3])
    own("strehl_bb", a["strehl_bb"][:4], rec("A", "strehl_bb")[:4])
    assert np.all(np.isfinite(a["strehl_bb"]))
    r = a["rms_wfe_corr"]
    assert r[4] < 0.5 * r[3] and r[5] > r[4]                                    # the reset takes it down; the drift builds again
    assert np.all(a["rms_wfe_corr"][2:] < 0.01 * a["rms_wfe_unc"][2:])         # the correction removes the 100 um
    assert a["table"][4]["w_rel"] > 0 and not np.isnan(a["table"][4]["w_rel"])
    rep = open(a["report"]).read()
    assert "WF-maintenance recontrol at t = 40 s (reset ridge 0.0003)" in rep and "(PV " in rep
    assert "state prior sigma" in rep and "(user); loop senses figure: 1; meas bias: 1" in rep


@pytest.mark.needs_macos
def test_scenario_B_short_makes_its_figure_sensing_block_in_the_run(tmp_path):
    """The first 4 frames of scenario B on the grid-augmented deck with `dmdgrid` NOT given: the run makes it (`dmet_dfig` from
    the harvest's own influence basis) and it is MATLAB's `B_dmdgrid` (made in MATLAB's run the same way), and frames 0 to 3 are
    MATLAB's."""
    a = run("B", tmp_path, "bshort", frames=4, dmdgrid=None)
    big("dmdgrid", a["dmdgrid"], rec("B", "dmdgrid"))
    big("dmdgrid", a["dmdgrid"], np.asarray(DM()["dmdgrid"], float))
    own("rms_wfe_corr", a["rms_wfe_corr"][:4], rec("B", "rms_wfe_corr")[:4])
    own("strehl_corr", a["strehl_corr"][:4], rec("B", "strehl_corr")[:4])
    big("m_hist", a["m_hist"][:, :3], rec("B", "m_hist")[:, :3])
    assert a["engine_l"] is False and np.isnan(a["table"][1]["l_rel"])


# ------------------------------------------------------------------------------------------------ the checks that need no record
def _ptt_direction(nb, nseg, rng):
    p = np.zeros(6 * nb)
    for b in range(nseg + 1):
        r = b * 6
        p[r:r + 2] = rng.standard_normal(2)
        p[r + 5] = rng.standard_normal()
    return p


def _rmsc(v):
    v = np.asarray(v, float).ravel()
    d = v - v.mean()
    return float(np.sqrt(np.mean(d * d)))


def _deck_numbers():
    """nb, nseg, the centre block Bc of the record (metres, piston removed) and dmdx: from the record's Jacobian and metrology."""
    from pymacos.design.runners import met as pmet
    from pymacos.design.runners.met_layout import edge_sensors
    M = S._load_met(MET)
    cbm = pmet._cbm_from_deck(METOPT_IN)
    Jx = S.center_block(JAC, "dwdx", "remove", cbm)
    Bc, _ = S.dwdx_cols(Jx["B"], Jx["names"], M["bodies"])
    nb, nseg = len(M["bodies"]), M["nseg"]
    es = edge_sensors(HX)
    dedx = np.zeros((es["nmeas"], 6 * nb))
    dedx[:, :6 * nseg] = es["dedx"]
    return nb, nseg, Bc * cbm, np.vstack([M["dldx_opt"], dedx])


def _short(tmp_path, ts, name, **kw):
    return run_simulator(DECK, HX, JAC, MET, ts, str(tmp_path), name, met_rx=METOPT_IN, use_opt=True, model_size=128,
                         verbose=False, **kw)


@pytest.mark.needs_macos
def test_a_zero_history_stays_at_the_nominal(tmp_path):
    """Made up (no record): no disturbance, so the uncorrected and the corrected wavefronts stay at the nominal and the
    strehl at 1.  Measured here: the largest rms is ZERO_RMS m (0 = equal to the nominal) and the largest 1 - Strehl 0."""
    nb = 9
    a = _short(tmp_path, dict(dt=10.0, x=np.zeros((6 * nb, 3))), "zero", wfc_on_frame=2, wfc_tol=3e-4)
    mx = max(a["rms_wfe_unc"].max(), a["rms_wfe_corr"].max(), a["pv_wfe_unc"].max(), a["pv_wfe_corr"].max()) * 1e-9
    sx = max(abs(1 - a["strehl_unc"].min()), abs(1 - a["strehl_corr"].min()))
    held("zero.rms", max(mx, sx))
    held("zero.u", np.abs(a["u"]).max())                      # the correction of a state that is the nominal


@pytest.mark.needs_macos
def test_a_small_drift_follows_the_linear_model_and_the_loop_and_the_reset_lower_it(tmp_path):
    """Made up history (no record), about 50 nm rms of rigid drift: (ii) the engine's uncorrected rms follows the linear model
    `dwdx x` at every frame; (iii) the corrected rms is below the uncorrected one from the first correction on, and the reset
    (t = 60 s) lowers it again to under half; the metrology loop (with a bias) keeps the corrected rms below the
    uncorrected."""
    nb, nseg, Bc, dmdx = _deck_numbers()
    T, dt, wof, rf = 9, 10.0, 2, 6
    rng = np.random.default_rng(3)
    ramp = 0.4 + 0.6 * np.arange(1, T + 1) / T
    dx = _ptt_direction(nb, nseg, rng)
    dx = dx * (50e-9 / _rmsc(Bc @ dx))
    X = dx[:, None] * ramp[None, :]
    pd = _ptt_direction(nb, nseg, rng)
    pd = pd * (30e-9 / _rmsc(Bc @ pd))
    bias = -dmdx @ (pd[:, None] * (np.arange(1, T + 1) / T)[None, :])
    a = _short(tmp_path, dict(dt=dt, x=X), "drift", wfc_on_frame=wof, wfc_tol=3e-4, wfc_reset_times=[rf * dt],
               wfc_reset_tol=3e-4, meas_bias=bias)
    lin = np.array([_rmsc(Bc @ X[:, t]) * 1e9 for t in range(T)])
    ratio = a["rms_wfe_unc"][1:] / lin
    held("linear", np.abs(ratio - 1).max())
    uc, co = a["rms_wfe_unc"], a["rms_wfe_corr"]
    assert np.all(co[wof:] < uc[wof:])
    assert co[rf] < 0.5 * co[rf - 1] and co[wof] < 1e-3 * uc[wof]
    assert a["met_loop"] is True and list(a["reset_frames"]) == [rf]



@pytest.mark.needs_macos
def test_the_broadband_strehl_is_off_by_default_and_one_with_no_disturbance(tmp_path):
    """The broadband Strehl (`compose`) is NaN unless asked for.  Made up histories: with no disturbance it is 1; with a drift
    it is finite and within 0.2 of the exact aperture Strehl of the same frame (the peak ratio can exceed 1: the sub-pixel
    position of the peak, run_simulator.m:1064)."""
    nb, nseg, Bc, dmdx = _deck_numbers()
    a0 = _short(tmp_path, dict(dt=10.0, x=np.zeros((6 * nb, 3))), "bb_off", wfc=False)
    assert np.all(np.isnan(a0["strehl_bb"]))
    b0 = _short(tmp_path, dict(dt=10.0, x=np.zeros((6 * nb, 3))), "bb0", wfc=False, broadband=True, npix=64)
    held("broadband_zero", np.abs(b0["strehl_bb"] - 1).max())
    rng = np.random.default_rng(3)
    dx = _ptt_direction(nb, nseg, rng)
    dx = dx * (21e-9 / _rmsc(Bc @ dx))
    X = dx[:, None] * np.array([0.4, 0.7, 1.0])[None, :]
    b1 = _short(tmp_path, dict(dt=10.0, x=X), "bb1", wfc=False, broadband=True, npix=64)
    gap = np.abs(b1["strehl_bb"] - b1["strehl_corr"]).max()
    assert np.all(np.isfinite(b1["strehl_bb"])) and gap < 0.2
    assert np.abs(b1["strehl_corr"] - 1).max() > 1e-3                         # the drift is not nothing



# ------------------------------------------------------------------------------------------------ the engine and the files
@pytest.mark.needs_macos
def test_the_engine_is_put_at_the_asked_size(tmp_path):
    """Not compared with MATLAB: `run_simulator` puts the engine at exactly `model_size` through `engine_at`, also when the
    session ran at a larger one (started at 256 here, asked 128)."""
    session.macos(256)
    assert session.size() >= 256
    nb = 9
    _short(tmp_path, dict(dt=10.0, x=np.zeros((6 * nb, 2))), "sz", wfc=False)
    assert session.size() == 128
    assert engine_at(128) is session.macos(128)


@pytest.mark.needs_macos
def test_the_saved_files_hold_what_was_returned(runs):
    d, runs_ = runs
    a = runs_["B"]
    z = np.load(a["npz"], allow_pickle=False)
    for k in ("t", "rms_wfe_corr", "pv_wfe_corr", "strehl_corr", "u_hist", "m_hist", "dmdgrid", "baseline_vs_harvest_nm"):
        assert np.array_equal(z[k], a[k]), k
    assert str(z["exit_pupil"]) == "finder" and str(z["units_base_unit"]) == "m" and float(z["units_base_unit_m"]) == 1.0
    assert z["table_w_rel"].shape == (51,) and z["table_pv_corr_nm"].shape == (51,)
    M = scipy.io.loadmat(a["mat"], squeeze_me=True)
    assert np.allclose(M["u_hist"], a["u_hist"]) and np.allclose(M["pv_wfe_unc"], a["pv_wfe_unc"])
    assert _text(M["exit_pupil"]) == "finder"
    rep = open(a["report"]).read()
    assert rep.startswith("==== run_simulator:") and "artifacts: s7B_sim.npz, s7B_sim.mat, s7B_sim_report.txt" in rep


# ======================================================================================== the README's route
README = os.path.join(os.path.dirname(__file__), os.pardir, os.pardir, "src", "pymacos", "design", "runners", "README.md")


def readme_example():
    """The first code block under "# The simulator" in the runners' README: the example, as written."""
    txt = open(README).read()
    sec = txt[txt.index("# The simulator: `run_simulator` and `make_history`"):]
    return re.search(r"```python\n(.*?)```", sec, re.S).group(1)


@pytest.fixture(scope="module")
def pyroute(tmp_path_factory):
    """The route the README shows: the README's example itself (read from the README and executed, the same calls in the same
    order) in a folder that holds the record's decks.  Every input is made by the Python stages: `run_sensitivities` on the
    record's deck at the record's size (the rigid-body and figure channels of the nine bodies), `run_met` on MATLAB's own truss,
    a history from `make_history` (5 frames, a reset at frame 4), then `run_simulator`.  Then, on the namespace of the example:
    scenario B from the same stages, and the same history of A on the record's Jacobian."""
    import shutil
    work = tmp_path_factory.mktemp("pyroute") / "ex"
    shutil.copytree(CHAIN, str(work))
    session.macos(128)
    here = os.getcwd()
    os.chdir(str(work))
    try:
        ns = {}
        exec(compile(readme_example(), "README.md", "exec"), ns)
        from pymacos.design.runners.simulate import center_block
        hB = make_history("B", ns["Bc"] * ns["cbm"], ns["dmdx"], ns["nb"], ns["nseg"],
                          z_names=center_block(ns["jac"], "dwdz", "remove", ns["cbm"])["names"],
                          Bz=center_block(ns["jac"], "dwdz", "remove", ns["cbm"])["B"] * ns["cbm"], T=5, dt=10.0)
        aB = run_simulator(ns["deck"], ns["hx"], ns["jac"], ns["met"], hB["ts"], os.path.join(ns["out"], "simB"), "s7B",
                           met_rx=ns["metopt_in"],
                           use_opt=True, model_size=128, verbose=False, **dict(hB["run_kw"], wfc_reset_times=[40.0]))
        h = ns["h"]
        aR = run_simulator(ns["deck"], ns["hx"], JAC, MET, h["ts"], os.path.join(ns["out"], "simR"), "s7A", met_rx=ns["metopt_in"], use_opt=True,
                           model_size=128, verbose=False, meas_bias=h["meas_bias"], **dict(h["run_kw"], wfc_reset_times=[40.0]))
        ns["aB"], ns["hB"], ns["aR"] = aB, hB, aR
        ns["work"] = str(work)
    finally:
        os.chdir(here)
    return ns


@pytest.mark.needs_macos
def test_the_readme_route_runs_a_history_through_the_python_stages(pyroute):
    """The README's example (`run_simulator` with the Jacobian of `run_sensitivities`, the metrology of `run_met` and a history
    from `make_history`, made up numpy draws): both passes, the correction, the loop and a reset, on both scenarios; the
    harvest's stamps take the finder; the corrected rms follows the correction (far below the 100 um deployed error)."""
    ns = pyroute
    aA, aB, hA, hB = ns["art"], ns["aB"], ns["h"], ns["hB"]
    for a, h in ((aA, hA), (aB, hB)):
        assert a["exit_pupil"] == "finder" and a["t"].shape == (6,) and list(a["reset_frames"]) == [4]
        assert a["engine_l"] is True and a["met_loop"] is True and a["rms_wfe_unc"][1] > 1e4 and a["strehl_unc"][1] < 1e-2
        assert a["rms_wfe_corr"][2] < 1e-3 * a["rms_wfe_unc"][2]
        assert a["baseline_vs_harvest_nm"].shape == (2,) and np.all(np.isfinite(a["baseline_vs_harvest_nm"]))
        assert a["u_hist"].shape == (48, 5) and a["m_hist"].shape == (120, 5)
        assert np.array_equal(a["ts"]["x"], h["ts"]["x"])
    assert aA["rms_wfe_corr"][4] < 0.5 * aA["rms_wfe_corr"][3]              # the reset of scenario A (the metrology bias) takes it down
    assert aB["ts"]["z"].shape == (56, 5) and "NOTE: m_hist lacks the figure term" in open(aB["report"]).read()
    w = ns["work"]
    assert os.path.isfile(os.path.join(ns["out"], "sim", "s7A_sim.npz")) and os.path.isfile(os.path.join(ns["out"], "simB", "s7B_sim.mat"))
    # `met` of the example is the dictionary `run_met` returned; its file gives the same result (MATLAB's `met_struct_` takes either)
    here = os.getcwd()
    os.chdir(w)
    try:
        f = run_simulator(ns["deck"], ns["hx"], ns["jac"], os.path.join(ns["out"], "met", "e2e_pie_met.npz"), hA["ts"],
                          os.path.join(ns["out"], "simF"), "s7A", met_rx=ns["metopt_in"],
                          use_opt=True, model_size=128, verbose=False, meas_bias=hA["meas_bias"],
                          **dict(hA["run_kw"], wfc_reset_times=[40.0]))
    finally:
        os.chdir(here)
    for k in ("rms_wfe_unc", "rms_wfe_corr", "pv_wfe_corr", "strehl_corr", "u_hist", "m_hist"):
        assert np.array_equal(f[k], aA[k]), k


@pytest.mark.needs_macos
def test_the_readme_route_against_the_run_on_the_records_jacobian(pyroute):
    """The same made-up history played with the Python harvest and with MATLAB's record of the Jacobian (`s4_ref.mat`).  The
    measurement: the two runs are EQUAL to the last bit on the machine that made the record (the harvest pokes the rigid-body
    channel first, and its Jacobian is MATLAB's bit for bit; a harvest of other channels in another order differs by about 1e-6).
    Not a comparison with MATLAB: the history is made up, the second run is the record's Jacobian.  Each frame to its own value."""
    ns = pyroute
    aA, aR = ns["art"], ns["aR"]
    for k in ("rms_wfe_unc", "strehl_unc", "rms_wfe_corr", "pv_wfe_corr"):
        own("route." + k, aA[k], aR[k])
    big("route.u_hist", aA["u_hist"], aR["u_hist"])


@pytest.mark.needs_macos
def test_a_met_dictionary_and_its_file_give_the_same_result(tmp_path):
    """`met` is a struct or a file, as MATLAB's `met_struct_` (run_simulator.m:1128-1138): the dictionary `run_met` returns keeps
    `nseg` nested in `seg`, the file has it flat as `seg_nseg`; both run, and give the same result.  The record's metrology
    stands in for the dictionary (made up: `seg` nested, no flat name)."""
    M = scipy.io.loadmat(MET, squeeze_me=True)
    d = dict(dldx=M["dldx"], dldx_opt=M["dldx_opt"], bodies=M["bodies"], met_in=MET_IN, metopt_in=METOPT_IN, seg=dict(nseg=7))
    assert "seg_nseg" not in d and S._load_met(d)["nseg"] == S._load_met(MET)["nseg"] == 7
    ts, kw = inputs("A", frames=3)
    a = run_simulator(DECK, HX, JAC, d, ts, str(tmp_path), "dict", met_rx=METOPT_IN, use_opt=True, model_size=128, verbose=False, **kw)
    b = run_simulator(DECK, HX, JAC, MET, ts, str(tmp_path), "file", met_rx=METOPT_IN, use_opt=True, model_size=128,
                      verbose=False, **kw)
    for k in ("rms_wfe_corr", "u_hist", "m_hist"):
        assert np.array_equal(a[k], b[k]), k
    with pytest.raises(ValueError, match="lacks seg_nseg"):
        S._load_met(dict(d, seg={}))


def test_run_compare_takes_the_dictionary_run_met_returns(tmp_path):
    """`run_compare` reads the metrology through `load_met_compare`, which needs no `nseg` (it rebuilds the segments from the
    deck): the dictionary `run_met` returns (made up here with the nested `seg`) is accepted."""
    M = scipy.io.loadmat(MET, squeeze_me=True)
    d = dict(dedx=M["dedx"], dldx=M["dldx"], dldx_opt=M["dldx_opt"], bodies=M["bodies"], met_in=MET_IN, metopt_in=METOPT_IN,
             seg=dict(nseg=7))
    got = C.load_met_compare(d)
    assert got["bodies"] == [int(b) for b in np.atleast_1d(M["bodies"])] and got["metopt_in"] == METOPT_IN


def _jac_file(tmp_path, name, **meta):
    """Made up harvest file (npz, the form `run_sensitivities` writes) of three rows, no reference stamp unless in `meta`."""
    from pymacos.design.runners.sensitivities import save_npz
    names = np.array(["Elt 1 %s" % d for d in S.DOFN], dtype=object)
    npz = dict(meta=dict(piston="keep", **meta), dwdx_J=np.ones((3, 6)), dwdx_w0=np.zeros(3), dwdx_names=names,
               dwdx_field_table=np.array([[0.0, 0, 0, 0]]), dwdx_field_names=np.array(["C"], dtype=object),
               dwdx_i=np.array([1, 2, 3]), dwdx_j=np.array([1, 1, 1]), dwdx_row_field=np.zeros(3, int))
    save_npz(str(tmp_path / name), npz)
    return str(tmp_path / name)


def test_the_opd_reference_warnings_follow_matlab(tmp_path):
    """MATLAB's `harvest_opd_ref_` (run_simulator.m:1153-1176): a harvest that records no OPD reference warns
    `run_simulator:opd_ref_unrecorded` and is read at the engine's default, 'chief' (line 1162-1166); a dwdz or dwdgrid leg at
    another reference than the rigid-body leg warns `run_simulator:opd_ref_mismatch` (1170-1173), and the rigid-body leg's
    reference is used.  Made up harvest files: an npz without the field, one with it, and a MATLAB-style file whose figure leg
    was harvested at 'mean'.  A harvest of this package records its reference (`meta["opd_ref"]`)."""
    j0 = _jac_file(tmp_path, "none_sens.npz")
    with pytest.warns(DesignWarning) as w:
        assert S.harvest_opd_ref(C.load_jac_compare(j0)) == "chief"
    assert [x.message.identifier for x in w] == ["run_simulator:opd_ref_unrecorded"] and "records no OPD reference" in str(w[0].message)
    import warnings
    j1 = _jac_file(tmp_path, "mean_sens.npz", opd_ref="mean")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert S.harvest_opd_ref(C.load_jac_compare(j1)) == "mean"
    names = np.array(["Elt 1 %s" % d for d in S.DOFN], dtype=object)
    leg = lambda p, ref: {f"{p}_{k}": v for k, v in dict(  # noqa: E731
        channel_names=names, indxall_i=np.array([1.0, 2, 3]), indxall_j=np.array([1.0, 1, 1]), field_table=np.array([[0.0, 0, 0, 0]]),
        field_names=np.array(["C"], dtype=object), per_field_w_nom_2d_1=np.zeros((4, 4)), opd_ref=ref, opd_piston="kept",
        trans_output="base").items()}
    mat = dict(leg("ox", "chief"), ox_dwdxall=np.ones((3, 6)), **leg("oz", "mean"), oz_dwdzall=np.ones((3, 6)))
    scipy.io.savemat(str(tmp_path / "s4.mat"), mat)
    with pytest.warns(DesignWarning) as w:
        assert S.harvest_opd_ref(C.load_jac_compare(str(tmp_path / "s4.mat"))) == "chief"
    assert [x.message.identifier for x in w] == ["run_simulator:opd_ref_mismatch"]
    assert "dwdx harvested at 'chief' but a dwdz/dwdgrid leg at 'mean'" in str(w[0].message)


@pytest.mark.needs_macos
@pytest.mark.parametrize("case", CASES)
def test_what_matlab_saves_is_in_the_result_and_the_files(runs, case):
    """`wavelengths`, `npix`, `pix_dx`, `ts` and (when figure states and `dmdz` are given) `dmdz`, as MATLAB's result holds them
    (run_simulator.m:822-829), against the record's, in the result and in the `.npz` and `.mat` files."""
    d, runs_ = runs
    a = runs_[case]
    big("wavelengths", a["wavelengths"], rec(case, "wavelengths"))
    assert a["npix"] == int(R()["%s_npix" % case]) == 128
    own("pix_dx", [a["pix_dx"]], [float(R()["%s_pix_dx" % case])])
    for k in ("x", "z", "g"):
        assert np.array_equal(a["ts"][k], rec(case, "ts_" + k)), k
    assert a["ts"]["dt"] == float(R()["%s_ts_dt" % case])
    if case != "A":
        big("dmdz", a["dmdz"], rec(case, "dmdz"))              # the record of stage 6's, against the one MATLAB made in this run
    else:
        assert "dmdz" not in a
    z = np.load(a["npz"], allow_pickle=False)
    M = scipy.io.loadmat(a["mat"], squeeze_me=True)
    for k in ("wavelengths", "npix", "pix_dx", "ts_x", "ts_z", "ts_g", "ts_dt"):
        assert k in z.files and k in M, k
    assert np.array_equal(z["wavelengths"], a["wavelengths"]) and int(M["npix"]) == 128


# ======================================================================================== deliberate breaks (engine)
def _caught(a, case="A"):
    """The comparisons of the recorded run that a break must fail: (difference, bound) of the corrected rms (each frame to its
    own value) and of `u_hist` (to its largest element), by the same functions the tests of the record use."""
    return (_own_d("rms_wfe_corr", a["rms_wfe_corr"], rec(case, "rms_wfe_corr")),
            _big_d("u_hist", a["u_hist"], rec(case, "u_hist")))


@pytest.mark.needs_macos
@pytest.mark.filterwarnings("ignore::RuntimeWarning")           # the diverged loop leaves pixels with no ray
def test_break_the_sign_of_the_controllers_step_is_caught(tmp_path, monkeypatch):
    """Deliberate break (restored by `monkeypatch`): the controller's step of the metrology loop with the wrong sign.  The
    loop then drives the pose away from its target instead of toward it: `rms_wfe_corr` and `u_hist` of scenario A leave the
    record's by far more than their bounds (both comparisons FAIL); the uncorrected pass does not use the controller and stays
    the record's."""
    real = S.control_step

    def flipped(Uprev, dx_est, ucols, kp, rho):
        return real(Uprev, dx_est, ucols, -kp, rho)
    monkeypatch.setattr(S, "control_step", flipped)
    a = run("A", tmp_path, "brk1")
    monkeypatch.undo()
    assert S.control_step is real
    (dr, br), (du, bu) = _caught(a)
    assert dr > br and du > bu, (dr, br, du, bu)
    d0, b0 = _own_d("rms_wfe_unc", a["rms_wfe_unc"], rec("A", "rms_wfe_unc"))
    assert d0 <= b0 or measuring()


@pytest.mark.needs_macos
def test_break_the_reset_left_out_is_caught(tmp_path, monkeypatch):
    """Deliberate break: the reset not made (the ridge solve of the reset returns zero; the first ridge, the correction, is
    real).  The corrected rms after the 400 s reset stays where the drift left it: `rms_wfe_corr` and `u_hist` fail, and the
    reset frame's rms is not the record's drop."""
    orig = S.ridge_factory
    calls = []

    def factory(Bu, tol_):
        r, sv, lam = orig(Bu, tol_)
        calls.append(1)
        if len(calls) == 2:                                       # the reset's ridge
            return (lambda w: np.zeros(Bu.shape[1])), sv, lam
        return r, sv, lam
    monkeypatch.setattr(S, "ridge_factory", factory)
    a = run("A", tmp_path, "brk2")
    monkeypatch.undo()
    assert S.ridge_factory is orig and len(calls) == 2
    (dr, br), (du, bu) = _caught(a)
    assert dr > br and du > bu, (dr, br, du, bu)
    ml = rec("A", "rms_wfe_corr")
    assert a["rms_wfe_corr"][40] > 10 * ml[40] and ml[40] < ml[39]        # no drop at the reset


@pytest.mark.needs_macos
def test_break_no_reload_between_the_passes_is_caught(tmp_path, monkeypatch):
    """Deliberate break: no reload between the passes (the second pass plays the corrected history on the state the
    uncorrected pass left; the channels are not restored either).  The corrected leg then carries the last frame of the
    uncorrected history: `rms_wfe_corr` and `u_hist` fail, and the corrected rms at frame 10 is far above the record's."""
    orig_load, orig_restore = S._load_sim_rx, S._restore
    n = []

    def load(*args, **kw):
        n.append(1)
        if len(n) == 2:                                           # the pass-2 reload: skipped
            return "finder"
        return orig_load(*args, **kw)
    monkeypatch.setattr(S, "_load_sim_rx", load)
    monkeypatch.setattr(S, "_restore", lambda chs: None)
    a = run("A", tmp_path, "brk3")
    monkeypatch.undo()
    assert S._load_sim_rx is orig_load and S._restore is orig_restore and len(n) == 2
    (dr, br), (du, bu) = _caught(a)
    assert dr > br and du > bu, (dr, br, du, bu)


# ======================================================================================== the measuring mode
@pytest.mark.parametrize("measuring_mode", [False, True], ids=["normal", "measuring"])
def test_the_measuring_mode_lets_a_size_through_and_nothing_else(measuring_mode, monkeypatch, tmp_path):
    """Made up arrays: in both modes a shape mismatch, a NaN-place mismatch and a zero of MATLAB's that is not matched fail;
    a number above its bound fails in the normal mode and passes (is written) in the measuring mode."""
    if measuring_mode:
        monkeypatch.setenv("PYDESIGN_MEASURE", str(tmp_path / "m.csv"))
    else:
        monkeypatch.delenv("PYDESIGN_MEASURE", raising=False)
    ml_ = np.array([1.0, 2.0, 3.0])
    with pytest.raises(AssertionError):
        own("rms_wfe_corr", ml_[:2], ml_)                                            # a shape
    with pytest.raises(AssertionError):
        own("rms_wfe_corr", np.array([1.0, np.nan, 3.0]), ml_)                       # a NaN place
    with pytest.raises(AssertionError):
        own("rms_wfe_corr", np.array([1.0, 2.0, 1e-9]), np.array([1.0, 2.0, 0.0]))   # a zero of MATLAB's not matched
    if strict():
        with pytest.raises(AssertionError):
            own("pv_wfe_unc", ml_ * (1 + 1e-12), ml_)               # a bound of 0 (strict machine): equal or fail
    far = ml_ * 2.0                                                  # a size: 1.0 relative, over any bound
    if measuring_mode:
        own("rms_wfe_corr", far, ml_)                               # let through (and written)
    else:
        with pytest.raises(AssertionError):
            own("rms_wfe_corr", far, ml_)
    assert measuring() is measuring_mode
