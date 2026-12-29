"""The layout search of the metrology stage (`pymacos.design.runners.met_layout_opt`, and `run_met(optimize=True)`)
against MATLAB's small record of the end-to-end example's stage 5 (`ref/chain/s5_ref.mat`: model size 128, a 32-point ray
grid, the seven-segment deck `ref/chain/e2e_pie.in`; `ref/chain/CONTENTS.txt` lists every variable).  MATLAB's search is
`app/mmacos/src/+macos/+design/met_layout_opt.m`; the record holds its winner (`opt_*`), its baseline and benchmark layouts,
the saved preset (`e2e_pie_met_preset.mat`) and the optimized deck (`e2e_pie_metopt.in`).

The inputs are the record's own: the bodies' frames (`opt_bodies_*`), the Gram of the non-tilt wavefront from the record's
Jacobian `s4_ref.mat` (piston removed, tilt split chosen automatically: MATLAB's `merits.tilt_split = 'pupil'`), and the deck.
Every shape is read FROM the record.

What is equal to MATLAB's and what is not.  EQUAL (bit for bit): the shape classes, the fiducial radii, the hub frame, the
number of candidate layouts (64248) and of evaluations (1,029,696), the fraction of feasible ones, the winner's family,
fiducial map, count, aft map AND its angles, fiducial radius and clocking.  Within a few last bits (held at 3e-15): the
member clocking `dang`.  NOT equal, held by a bound that has its measured value beside it: the launcher points (the
polygon offset is not `polybuffer`: see test_runners_met.py,
test_polygon_offset_is_not_polybuffer_launchers_held_to_their_measured_distance) and through them the winner's merit
(relative 1e-9), the benchmark layout and the searched rows of the table.  The baseline fails the separation gate in both
(`r0 = w0m = inf`).

Bounds.  A number goes through `d5_cases.measure`.  On the machine that made the record (`d5_cases.strict()` true) the
strict bound is ten times the largest difference measured there, one digit up, relative to the array's largest element
(the measured values are in the comment of `STRICT_REL`), and 0 where the numbers are EQUAL; it is never looser than the
limit the check this code came with held (launcher points 9.8e-8 m, merits 1e-9, estimator products 1e-5), unless said
beside the bound.  Off a strict machine the bound is `OTHER_REL` (or `ABS_M`): ten times the worst difference of one
Apple-silicon Mac, 2026-12-29, one digit up, never tighter than the strict bound.  Where the numbers are discrete
(classes, counts, maps, names) they are always equal.

Time.  The whole search is 64248 layouts and 1,029,696 evaluations of the merit: it takes about three minutes here, so the
tests that run it are marked `slow`; a search on a smaller grid of the same machinery runs in seconds
(test_small_search_counts_gate_and_determinism) and stays in the fast suite.

Run `PYDESIGN_MEASURE=FILE.csv` to measure on another machine: no number then fails for its size (structure, names and
counts still do)."""
import math
import os
import re
import time

import numpy as np
import pytest
import scipy.io

from d5_cases import measure
from test_d2a_common import passes, tol
from where import REF
from pymacos.design import session
from pymacos.design.runners import met, met_layout as ml, met_layout_opt as mo, run_met

CHAIN = os.path.join(REF, "chain")
DECK = os.path.join(CHAIN, "e2e_pie.in")
HX = os.path.join(CHAIN, "e2e_pieHx.m")
JAC = os.path.join(CHAIN, "s4_ref.mat")
MET_IN = os.path.join(CHAIN, "e2e_pie_met.in")
METOPT_IN = os.path.join(CHAIN, "e2e_pie_metopt.in")
PRESET = os.path.join(CHAIN, "e2e_pie_met_preset.mat")
RECORD = os.path.join(CHAIN, "s5_ref.mat")

# the example's parameters (`app/mmacos/templates/80_end_to_end/e2e/e2e_params.m`), metres, element numbers of the deck
P = dict(hub=8, aft=9, r_extra=0.232, sig_rot=1e-10, sig_trans=1e-10, sig_edge=1e-11, sig_met=1e-12, edge_off=0.005,
         min_sep=0.05, fid_inset=0.025)
RUN = dict(P, hole_r=0.232, nf=6, mc=0, piston="remove")

# Each strict bound is ten times the largest |python - MATLAB| measured on the Linux machine of the record, divided by
# the array's largest |MATLAB| (a scalar: by itself), rounded up to one digit.  A label that ends in a segment or row
# number is looked up without it (the largest of the group is the measured value).  Labels not listed are EQUAL there
# (measured 0): rfid_grid, hub_frame.*, opt.feasible_frac, opt.best.angs/rfid/fclock/aft_clock, opt.best.rfid (preset),
# opt.preset.rfid_inset.  Measured / bound, relative:
#   dang                                  2.8e-16 -> 3e-15          (the clocking: arithmetic on angles in another order)
#   opt.rb, opt.wb (placed MATLAB winner) 9.8e-10, 1.4e-10 -> 1e-9, 1e-9 (the limit of the source's check; measured
#                                         inside it)  cause: the polygon offset, through launcher points up to 1.6e-8 m
#   launcher points (ABS_M)               4.3e-8 m baseline, 1.6e-8 m the others -> 9.8e-8 m, the source's limit
#      cause: the polygon offset (the search discretizes round joins with ARC_STEP_DEG = 0.5 degree arcs; MATLAB's
#      `polybuffer` is not reproduced).
#   opt.src_aft                           6.0e-17 -> 6e-16  (the aft ring: no polygon)
#   opt.extras.angs, rms, worst, minsep   8.3e-10, 1.2e-9, 7.1e-11, 1.7e-7 -> 9e-9, 2e-8, 8e-10, 2e-6
#   merits.cmp1.* (search)                the as-built row (MATLAB's own truss): 3.5e-11, 9.7e-12, 2.5e-9 -> 4e-10, 1e-10, 3e-8
#   merits.cmp2.*, cmp3.* (search, preset) the searched rows (the polygon again): wem_met 2.3e-9, 1.1e-9; wem_all 7.8e-9,
#                                         1.5e-9; floor_frac_nt 8.8e-7, 1.3e-8; minsep 1.7e-7
#   rfd, dldx_opt, dxde, dxdl, dwde, dwdl (search)   2.2e-10, 1.4e-8, 6.6e-7, 4.7e-7, 1.4e-6, 1.7e-6 -> 3e-9, 2e-7, 7e-6, 5e-6,
#                                         1e-5, 1e-5   (dwde, dwdl at the source's limit 1e-5; the optimized deck is Python's, its launchers up to 1.6e-8 m from
#                                         MATLAB's; the gain is a solve with a condition number of 3e6)
STRICT_REL = {
    "dang": 3e-15,
    # the merits: the source's own check held 1e-9 relative; measured 9.8e-10 and 1.4e-10, so the limit is the bound
    "opt.rb (reference best layout)": 1e-9, "opt.wb (reference best layout)": 1e-9, "opt.rb": 1e-9, "opt.wb": 1e-9,
    "opt.src_aft": 6e-16, "opt.src_aft (preset)": 6e-16,
    # the benchmark layout: measured 1.2e-9 relative for the rms, ABOVE the source's limit of 1e-9 (the record's polygon
    # differs by up to 1.7e-8 m there), so ten times the measured value, 2e-8, is needed
    "opt.extras.angs": 9e-9, "opt.extras.rms": 2e-8, "opt.extras.minsep": 2e-6,
    "opt.extras.rms (search)": 2e-8, "opt.extras.worst (search)": 8e-10, "opt.extras.minsep (search)": 2e-6,
    "merits.cmp1.wem_met (search)": 4e-10, "merits.cmp1.wem_all (search)": 1e-10, "merits.cmp1.floor_frac_nt (search)": 3e-8,
    "merits.cmp2.wem_met (search)": 3e-8, "merits.cmp2.wem_all (search)": 8e-8, "merits.cmp2.floor_frac_nt (search)": 9e-6,
    "merits.cmp3.wem_met (search)": 2e-8, "merits.cmp3.wem_all (search)": 2e-8, "merits.cmp3.floor_frac_nt (search)": 2e-7,
    "merits.cmp3.minsep (search)": 2e-6,
    "merits.cmp2.wem_met (preset)": 3e-8, "merits.cmp2.wem_all (preset)": 8e-8, "merits.cmp2.floor_frac_nt (preset)": 9e-6,
    # the products of the search: ten times the measured value (7e-6, 5e-6 for dxde, dxdl); the source's limit for the
    # estimator products was 1e-5, so dwde and dwdl (measured 1.4e-6, 1.7e-6; ten times would be 2e-5) are held to it
    "rfd (search)": 3e-9, "dldx_opt (search)": 2e-7, "dxde (search)": 7e-6, "dxdl (search)": 5e-6, "dwde (search)": 1e-5,
    "dwdl (search)": 1e-5,
}
# The launcher points are held in ABSOLUTE metres (strict, off strict).  Strict: the limit of the source's own check,
# 9.8e-8 m = edge_off (1 - cos(0.25 degree)) + 1e-5 edge_off at edge_off 5 mm (the sagitta of one arc chord of the search's
# boundary plus the part that is MATLAB's `polybuffer`); every measured value is inside it (largest 4.3e-8 m for the baseline,
# 1.6e-8 m for the winner, the preset and the benchmark layout).  Off strict: ten times the Mac's worst (one Apple-silicon
# Mac, 2026-12-29), one digit up, never below the strict bound: baseline 4.3e-8 -> 5e-7; winner, preset 1.6e-8 -> 2e-7;
# benchmark 1.7e-8 -> 2e-7.
ABS_M = {
    "polybuffer.search.launch_pts": (9.8e-8, 2e-7), "polybuffer.search.winner_launch_pts": (9.8e-8, 2e-7),
    "polybuffer.search.preset_launch_pts": (9.8e-8, 2e-7), "polybuffer.search.base_launch_pts": (9.8e-8, 5e-7),
    "polybuffer.search.extras_launch_pts": (9.8e-8, 2e-7),
}
# Off a strict machine: ten times the worst difference of one Apple-silicon Mac, 2026-12-29, relative to the array's
# largest element, rounded up to one digit (the measured value after the number).  Cause, all of them: the Mac's engine
# rays differ from MATLAB's in the last bits and the gain (a solve with a condition number of 3e6) amplifies that, or the
# polygon (the same on both machines) does.  A label not listed was EQUAL on the Mac (or is no engine run's): its bound
# off strict is the strict one.
OTHER_REL = {
    "dang": 3e-15,                                                      # 2.8e-16
    "opt.rb (reference best layout)": 1e-8, "opt.wb (reference best layout)": 2e-9, "opt.rb": 1e-8, "opt.wb": 2e-9,
    "opt.src_aft": 6e-16, "opt.src_aft (preset)": 6e-16,               # 6.0e-17
    "opt.extras.angs": 9e-9, "opt.extras.rms": 2e-8, "opt.extras.minsep": 2e-6,      # 8.3e-10, 1.2e-9, 1.7e-7
    "opt.extras.rms (search)": 2e-8, "opt.extras.worst (search)": 8e-10, "opt.extras.minsep (search)": 2e-6,
    "merits.cmp1.wem_met (search)": 4e-7, "merits.cmp1.wem_all (search)": 2e-6,         # 3.5e-8, 1.6e-7
    "merits.cmp1.floor_frac_nt (search)": 2e-6,                          # 1.6e-7
    "merits.cmp2.wem_met (search)": 4e-7, "merits.cmp2.wem_all (search)": 1e-6,         # 3.8e-8, 9.7e-8
    "merits.cmp2.floor_frac_nt (search)": 3e-5,                          # 3.0e-6
    "merits.cmp3.wem_met (search)": 2e-8, "merits.cmp3.wem_all (search)": 2e-8,         # 1.1e-9, 1.5e-9
    "merits.cmp3.floor_frac_nt (search)": 6e-7, "merits.cmp3.minsep (search)": 2e-6,    # 5.6e-8, 1.7e-7
    "merits.cmp2.wem_met (preset)": 4e-7, "merits.cmp2.wem_all (preset)": 1e-6,
    "merits.cmp2.floor_frac_nt (preset)": 3e-5,
    "rfd (search)": 9e-9, "dldx_opt (search)": 2e-7,                     # 8.5e-10, 1.4e-8
    "dxde (search)": 2e-5, "dxdl (search)": 5e-6, "dwde (search)": 2e-5, "dwdl (search)": 2e-5,   # 1.1e-6, 4.4e-7, 1.5e-6, 1.6e-6
}
# The numbers of a deck the search wrote against MATLAB's `e2e_pie_metopt.in`, absolute in metres (the numbers are
# coordinates of about 2 m): the largest difference measured 1.58e-8 (the search's winner) and 1.58e-8 (MATLAB's preset
# applied), on the Linux machine and on one Apple-silicon Mac, 2026-12-29.  Strict: the source's limit 9.8e-8 m (ten times
# the measured value would be 2e-7, looser); off strict: ten times the Mac's worst, 2e-7.  The polygon offset again.
DECK_M = (9.8e-8, 2e-7)


def _bound(label, strict_rel, mx, override):
    key = _key(label)
    if key in ABS_M:
        return tol(ABS_M[key][0], max(ABS_M[key][1], ABS_M[key][0]))
    other = strict_rel if override else max(OTHER_REL.get(label, strict_rel), strict_rel)
    return tol(strict_rel * mx, other * mx)


def _key(label):
    return re.sub(r"\d+(?=( \(.*\))?$)", "", label)


def _rel_of(label):
    """STRICT_REL of `label`, else of `label` without a trailing segment number or the number before ` (`, else 0."""
    if label in STRICT_REL:
        return STRICT_REL[label]
    base = re.sub(r"\d+(?=( \(.*\))?$)", "", label)
    return STRICT_REL.get(base, 0.0)


def compare(label, py, ml_, rel=None, engine=False):
    """`py` against MATLAB's `ml_`: same shape and NaN places (always asserted), infinities equal, the largest
    difference within `rel` (strict, else STRICT_REL[label]) of the largest finite element of `ml_` (strict 0 = EQUAL;
    `engine` is kept for the readers of the calls: the off-strict bound is OTHER_REL or ABS_M).  Through `measure`."""
    py, ml_ = np.asarray(py, float), np.asarray(ml_, float)
    assert py.shape == ml_.shape, (label, py.shape, ml_.shape)
    assert np.array_equal(np.isnan(py), np.isnan(ml_)), (label, "NaN places differ")
    inf = np.isinf(ml_)
    assert np.array_equal(py[inf], ml_[inf]), (label, "infinities differ")
    measure(label, py, ml_)
    k = np.isfinite(ml_)
    d = float(np.max(np.abs(py[k] - ml_[k]))) if k.any() else 0.0
    mx = float(np.max(np.abs(ml_[k]))) if k.any() else 0.0
    r = _rel_of(label) if rel is None else rel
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


def ref_inputs():
    """The record's bodies and segment frames, and the Gram + row count of the NON-TILT merit as `run_met` builds them
    from the record's Jacobian (piston removed, tilt split chosen automatically)."""
    r = R()
    nb = int(np.atleast_1d(r["bodies"]).size)
    nseg = int(r["seg_nseg"])
    bodies = [dict(rpt=np.asarray(r[f"opt_bodies_{k}_rpt"], float).ravel(), T=np.asarray(r[f"opt_bodies_{k}_T"], float))
              for k in range(1, nb + 1)]
    frames = [dict(rpt=b["rpt"], xhat=b["T"][:, 0].copy(), yhat=b["T"][:, 1].copy(), zhat=b["T"][:, 2].copy())
              for b in bodies[:nseg]]
    seg = dict(nseg=nseg, seg_elts=list(range(1, nseg + 1)), frames=frames, grid=text(r["preset_grid"]), **{"in": DECK})
    jc = met.load_jac(JAC)
    D, _, missing = met.dwdx_cols(jc, list(range(1, nb + 1)), 1.0)
    assert not missing
    D = ml.piston_removed(D, jc["row_field"])
    G, _, nw = ml.detilt_gram(D, jc["row_field"], jc["ri"], jc["ci"], jc.get("w2_count"), None, {})
    X = ml.prior_cov(nb, P["sig_rot"], P["sig_trans"])
    return dict(seg=seg, bodies=bodies, G=G, nw=int(nw), X=X, E0=np.zeros((0, 6 * nb)), nb=nb, nseg=nseg)


def ref_layout(prefix="opt_best"):
    r = R()
    g = lambda k: r[f"{prefix}_{k}"]                                           # noqa: E731
    return dict(angs=[np.asarray(g("angs_1"), float), np.asarray(g("angs_2"), float)], family=[text(x) for x in g("family")],
                pmap=np.asarray(g("pmap"), int), nf=int(g("nf")), rfid=float(g("rfid")), fclock=float(g("fclock")),
                aft_clock=float(g("aft_clock")), aft_pmap=np.asarray(g("aft_pmap"), int))


_CTX = {}


def _ctx(**over):
    """`mo._prepare` on the record's inputs (no engine); `over` replaces entries of P."""
    I = _CTX.setdefault("I", ref_inputs())
    a = dict(P, **over)
    return mo._prepare(I["seg"], a["hub"], a["aft"], I["E0"], I["X"], I["G"], float(I["nw"]), I["bodies"], a["sig_edge"],
                       a["sig_met"], a["edge_off"], a["min_sep"], a["fid_inset"], None, "segment", 1.0, True, a["r_extra"],
                       lambda s: None)


# ---------------------------------------------------------------------------------------------- pure geometry
def test_polar_r_on_a_square_and_a_miss():
    V = np.array([[1.0, 1.0, -1.0, -1.0], [-1.0, 1.0, 1.0, -1.0]])          # half-side 1, open polygon
    phi = np.array([0.0, math.pi / 4, math.pi / 2, math.pi, -3 * math.pi / 4])
    r = mo.polar_r(V, phi)
    assert np.allclose(r, [1.0, math.sqrt(2), 1.0, 1.0, math.sqrt(2)], atol=1e-12)
    # a polygon that does not enclose the origin leaves rays that never hit as inf (the MATLAB initial value)
    W = V + np.array([[5.0], [0.0]])
    assert np.isinf(mo.polar_r(W, np.array([math.pi]))[0])


def test_minsep_is_the_smallest_pair_distance_not_zero():
    src = np.array([[0.0, 3.0, 3.0], [0.0, 0.0, 4.0], [0.0, 0.0, 0.0]])
    assert mo.minsep(src) == pytest.approx(3.0, abs=1e-14)            # 3, 4 and 5 apart: the diagonal (0) must not count


def test_dldx_fast_equals_the_per_beam_port():
    """Not compared with MATLAB: the all-beams form of the analytic gauge Jacobian against the per-beam one."""
    rng = np.random.default_rng(3)
    bodies = []
    for _ in range(3):
        T = np.linalg.qr(rng.standard_normal((3, 3)))[0]
        bodies.append(dict(rpt=rng.standard_normal(3), T=T))
    src = rng.standard_normal((3, 12)) + 2.0
    tgt = rng.standard_normal((3, 12)) - 2.0
    sb = np.repeat([1, 2, 0, 3], 3)                                    # includes the ground body 0
    tb = np.full(12, 2)
    a = ml.dldx_analytic(bodies, src, tgt, sb, tb, 1e-3)
    b = mo.dldx_fast(bodies, src, tgt, sb, tb, 1e-3)
    assert np.abs(a - b).max() < 1e-13 * np.abs(a).max()
    assert np.abs(a).max() > 0 and np.count_nonzero(a[6:9, 6:12]) > 0     # ground-sourced beams still load the target body: not an all-zero test


def test_enumeration_count_and_order():
    """The library defaults (nf grid [3 6]) by hand, and the count with the example's nf grid [6] against MATLAB's."""
    c = mo.enumerate_cands()
    assert len(c) == 680 * 6 + 48 * (54 + 1296)                         # C(17,3) spreads x 6 maps + clusters
    assert c[0]["family"] == "spread" and c[0]["nf"] == 3 and list(c[0]["pmap"]) == [1, 2, 2, 3, 3, 1]
    assert c[3]["nf"] == 6 and list(c[5]["pmap"]) == [2, 1, 4, 3, 6, 5]
    assert c[4080]["family"] == "cluster"
    assert np.allclose(c[0]["angs"], mo.deg2rad([10, 20, 30, -10, -20, -30]))
    assert len(mo.enumerate_cands(nf_grid=(6,))) == int(R()["opt_n_layouts"])      # MATLAB's n_layouts of the example


def test_matlab_max_skips_nan_and_all_nan_is_nan():
    assert mo._matlab_max(np.array([1.0, np.nan, 3.0])) == 3.0           # np.max would return nan
    assert math.isnan(mo._matlab_max(np.array([np.nan, np.nan])))
    assert math.isnan(mo._matlab_max(np.array([])))


def test_classify_survives_a_miss_where_inf_minus_inf_is_nan():
    sq = np.array([[1.0, 1.0, -1.0, -1.0], [-1.0, 1.0, 1.0, -1.0]])
    off = sq + np.array([[5.0], [0.0]])                                    # origin outside: rays toward -x miss (inf)
    classes, class_of = mo.classify([off, off.copy()], np.zeros(2))
    assert classes == [[0, 1]] and list(class_of) == [0, 0]               # r - sig has inf - inf = nan entries


def test_preset_file_round_trip(tmp_path):
    pre = dict(grid="Pie", pattern_frame="segment", class_nmember=np.array([1, 6]),
               angs=[np.arange(6.0), np.arange(6.0) + 10], family=["cluster", "spread"], pmap=np.array([4, 1, 5, 2, 2, 5]),
               nf=6, fclock=1.5, rfid_inset=0.0125, aft_clock=0.25, aft_pmap=np.array([2, 1, 4, 3, 6, 5]))
    f = tmp_path / "p_met_preset.mat"
    mo.save_preset(pre, f)
    q = mo.load_preset(f)
    assert q["grid"] == "Pie" and q["family"] == ["cluster", "spread"] and q["nf"] == 6
    assert list(q["class_nmember"]) == [1, 6] and list(q["aft_pmap"]) == [2, 1, 4, 3, 6, 5]
    assert np.allclose(q["angs"][1], np.arange(6.0) + 10) and q["rfid_inset"] == 0.0125 and q["fclock"] == 1.5


def test_flat_carries_the_deck_names_for_the_later_stages():
    """Not compared with MATLAB: the saved arrays name the two decks (a later stage finds them there)."""
    res = dict(met_in="/x/a_met.in", metopt_in="/x/a_metopt.in", dedx=np.zeros((1, 6)), dldx=np.zeros((1, 6)), mc=0.0,
               rfd=0.0, gate=0.0, merits={}, hole=None, seg=dict(nseg=1, seg_elts=[1]),
               am=dict(src_pts=np.zeros((3, 1)), tgt_pts=np.zeros((3, 1))), bodies=np.array([1]))
    flat = met._flat(res)
    assert str(flat["metopt_in"]) == "/x/a_metopt.in" and str(flat["met_in"]) == "/x/a_met.in"


# ---------------------------------------------------------------------------------------------- against MATLAB
def test_record_inputs_are_the_ones_matlab_searched():
    """The Gram and the bodies the search is given reproduce MATLAB's own search outputs below, so first the record's
    structure: nine bodies, seven segments, the hub and aft elements of the example."""
    I = ref_inputs()
    assert I["nseg"] == 7 and I["nb"] == 9 and len(I["bodies"]) == 9
    assert I["G"].shape == (6 * I["nb"], 6 * I["nb"]) and I["nw"] > 0


def test_classes_clocking_and_hub_frame_against_matlab():
    r = R()
    c, classes, class_of, dang, rg, r_ap = _ctx()
    ref_cl = [np.atleast_1d(r["opt_classes_1"]).astype(int) - 1, np.atleast_1d(r["opt_classes_2"]).astype(int) - 1]
    assert len(classes) == len(ref_cl) == 2
    assert all(list(a) == list(b) for a, b in zip(classes, ref_cl))        # centre hexagon + six wedges
    assert list(class_of + 1) == list(np.asarray(r["opt_class_of"], int))
    compare("dang", dang, r["opt_dang"])
    compare("rfid_grid", rg, r["opt_rfid_grid"])
    compare("hub_frame.pv", c["pv"], r["opt_hub_frame_pv"])
    compare("hub_frame.xh", c["xh"], r["opt_hub_frame_xh"])
    compare("hub_frame.yh", c["yh"], r["opt_hub_frame_yh"])


def test_best_layout_merit_and_placement_against_matlab():
    """MATLAB's winner, placed and scored by this port: its merit and worst mode, its launcher points (the polygon offset
    makes them differ: bound at `polybuffer.search`), the fiducial map of every segment and the aft ring."""
    r = R()
    c, classes, class_of, dang, rg, r_ap = _ctx()
    lay = ref_layout()
    rb, Pm = mo.metric(lay, c)
    compare("opt.rb (reference best layout)", rb, r["opt_rb"])
    compare("opt.wb (reference best layout)", mo.worst_mode(Pm, c), r["opt_wb"])
    ok, LP, src = mo.place(lay, c)
    assert ok
    for s in range(len(LP)):
        compare("polybuffer.search.launch_pts%d" % (s + 1), LP[s], r[f"opt_launch_pts_{s + 1}"])
    pm = np.array([mo.seg_pmap(lay, c, s) for s in range(len(LP))])
    assert np.array_equal(pm, np.asarray(r["opt_pmap_per_seg"], int))
    compare("opt.src_aft", mo.place_aft(lay, c), r["opt_src_aft"])
    # the break that must be seen: R left out of the merit moves it by more than 5e-3, so the number is not a coincidence
    c0 = _ctx(sig_met=0.0)[0]
    assert abs(mo.metric(lay, c0)[0] / float(r["opt_rb"]) - 1) > 5e-3


def test_baseline_fails_the_separation_gate_and_gate_off_does_not():
    r = R()
    c = _ctx()[0]
    rg0 = float(np.atleast_1d(r["opt_rfid_grid"])[0])
    base = dict(angs=[np.asarray(r[f"opt_base_angs_{k}"], float) for k in (1, 2)], family=[text(x) for x in r["opt_base_family"]],
                pmap=np.asarray(r["opt_base_pmap"], int), nf=int(r["opt_base_nf"]), rfid=float(r["opt_base_rfid"]),
                fclock=float(r["opt_base_fclock"]), aft_clock=float(r["opt_base_aft_clock"]),
                aft_pmap=np.asarray(r["opt_base_aft_pmap"], int))
    assert base["rfid"] == rg0
    assert math.isinf(float(r["opt_r0"])) and math.isinf(float(r["opt_w0m"]))      # MATLAB's baseline fails the gate
    r0, P0 = mo.metric(base, c)
    assert math.isinf(r0) and P0 is None                                            # and so does this port's
    ok, LP, src = mo.place(base, c)
    assert not ok and mo.minsep(src) < P["min_sep"]
    for s in range(len(LP)):
        compare("polybuffer.search.base_launch_pts%d" % (s + 1), LP[s], r[f"opt_base_launch_pts_{s + 1}"])
    c_off = _ctx(min_sep=0.0)[0]                                                    # the break: gate ignored
    assert math.isfinite(mo.metric(base, c_off)[0])


def test_corner_pairs_benchmark_against_matlab():
    r = R()
    c, classes, *_ = _ctx()
    ex = mo.corner_layout(c["P2"], c["ref_ang"], classes, P["min_sep"])
    assert ex["name"] == text(r["opt_extras_name"])
    for i in range(2):
        compare("opt.extras.angs%d" % (i + 1), ex["angs"][i], r[f"opt_extras_lay_angs_{i + 1}"])
    lay = ref_layout("opt_extras_lay")
    rms, _ = mo.metric(lay, c, True)
    compare("opt.extras.rms", rms, r["opt_extras_rms"])
    ok, LP, src = mo.place(lay, c)
    compare("opt.extras.minsep", mo.minsep(src), r["opt_extras_minsep"])
    assert bool(ok) == bool(r["opt_extras_feasible"])
    for s in range(len(LP)):
        compare("polybuffer.search.extras_launch_pts%d" % (s + 1), LP[s], r[f"opt_extras_launch_pts_{s + 1}"])


def test_apply_matlabs_preset_reproduces_its_launch_points():
    """MATLAB's saved preset, realized on this port's boundaries (no search): the layout of MATLAB's winner."""
    r = R()
    I = _CTX.setdefault("I", ref_inputs())
    pre = mo.load_preset(PRESET)
    assert [int(x) for x in pre["class_nmember"]] == [1, 6] and pre["grid"] == text(r["preset_grid"])
    ap = mo.apply_preset(I["seg"], pre, P["hub"], P["aft"], P["r_extra"], P["edge_off"], P["min_sep"])
    assert ap["feasible"] and ap["classes"] == [[0], [1, 2, 3, 4, 5, 6]]
    for s in range(I["nseg"]):
        compare("polybuffer.search.preset_launch_pts%d" % (s + 1), ap["launch_pts"][s], r[f"opt_launch_pts_{s + 1}"])
    assert np.array_equal(ap["pmap_per_seg"], np.asarray(r["opt_pmap_per_seg"], int))
    compare("opt.src_aft (preset)", ap["src_aft"], r["opt_src_aft"])
    compare("opt.best.rfid (preset)", np.array(ap["best"]["rfid"]), np.array(r["opt_best_rfid"]))


# ---------------------------------------------------------------------------------------------- a small search
def _small(ms, **kw):
    I = _CTX.setdefault("I", ref_inputs())
    return mo.met_layout_opt(I["seg"], I["E0"], I["X"], I["G"], I["nw"], I["bodies"], P["hub"], P["aft"],
                             r_extra=P["r_extra"], sig_edge=P["sig_edge"], sig_met=P["sig_met"], edge_off=P["edge_off"],
                             min_sep=ms, fid_inset=P["fid_inset"], nf_grid=(6,), families=("spread",),
                             phi_grid=mo.deg2rad([20, 50, 80, 110, 140, 170]), unit_to_m=1.0, **kw)


def test_small_search_counts_gate_and_determinism():
    """Not compared with MATLAB: a search on six angles of one family.  6 values give C(6,3) x 3 maps = 60 spread
    candidates per class; the evaluation count follows from the loops: aft blocks 2 x 144, sweeps 2 x 2 x 60 x 4,
    refinement 2 x 12 x 24, joint cross 36 x 24."""
    a, b = _small(P["min_sep"]), _small(P["min_sep"])
    assert a["n_layouts"] == 60 and a["n_eval"] == 2 * 144 + 960 + 576 + 864
    assert a["rb"] == b["rb"] and a["best"]["pmap"].tolist() == b["best"]["pmap"].tolist()        # deterministic
    assert a["feasible_frac"] == pytest.approx(48 / 2688, rel=1e-12)                                # 48 evaluations pass the gate
    assert a["rb"] == pytest.approx(4.2211137182815495e-12, rel=1e-8)    # Python's own value (a regression pin, not MATLAB's)
    c = a["ctx"]
    assert mo.metric(a["best"], c)[0] == a["rb"]                                                   # rb is its layout's merit
    assert mo.minsep(mo.place(a["best"], c)[2]) >= P["min_sep"]                                    # the winner passes the gate
    assert math.isfinite(a["rb"])
    off = _small(0.0)                                                                              # the break: gate ignored
    assert off["feasible_frac"] > 10 * a["feasible_frac"] and off["rb"] < a["rb"]


# ====================================================================== run_met with a small search (engine, fast)
@pytest.mark.needs_macos
def test_run_met_optimize_saves_the_optimized_deck_and_reports_honestly(tmp_path):
    """`run_met(optimize=True)` with the small search of `_small`: the optimized deck is written and named in the saved files,
    the report says a search ran, and the table has the three rows (the numbers are the small search's, not MATLAB's)."""
    session.macos(128)
    art = run_met(DECK, HX, JAC, str(tmp_path), "t", layout="preset", preset=MET_IN, optimize=True,
                  opt=dict(nf_grid=(6,), families=("spread",), phi_grid=mo.deg2rad([20, 50, 80, 110, 140, 170])),
                  model_size=128, verbose=False, **RUN)
    assert os.path.isfile(art["metopt_in"]) and art["metopt_in"].endswith("t_metopt.in")
    for ext in (".npz", ".mat"):
        M = np.load(str(tmp_path / ("t_met.npz")), allow_pickle=True) if ext == ".npz" else \
            scipy.io.loadmat(str(tmp_path / "t_met.mat"), squeeze_me=True)
        assert text(M["metopt_in"]).endswith("t_metopt.in") and text(M["met_in"]).endswith("t_met.in")
    rep = (tmp_path / "t_met_report.txt").read_text()
    assert "met_layout_opt (one pattern per shape class" in rep and "no search" not in rep
    assert [c["name"] for c in art["merits"]["cmp"]] == ["as-built", "optimized", "corner_pairs"]
    assert art["opt"]["n_eval"] == 2 * 144 + 960 + 576 + 864
    assert os.path.isfile(art["preset_file"])


# ============================================================================== the whole search (engine, slow)
@pytest.fixture(scope="module")
def full(tmp_path_factory):
    """`run_met(optimize=True)` on the record's deck, jacobian and MATLAB's as-built truss: the whole search (every
    candidate of the example's nf grid), the engine validation of its winner, the table with the benchmark row.
    Returns (out_dir, art, seconds of the whole call)."""
    session.macos(128)
    out = tmp_path_factory.mktemp("metopt")
    t0 = time.time()
    art = run_met(DECK, HX, JAC, str(out), "e2e_pie", layout="preset", preset=MET_IN, optimize=True,
                  opt=dict(nf_grid=(RUN["nf"],)), model_size=128, verbose=False, **RUN)
    return out, art, time.time() - t0


@pytest.mark.slow
@pytest.mark.needs_macos
def test_search_counts_and_winner_against_matlab(full):
    """Equal: the number of candidates, evaluations, the feasible fraction, the winner's family, fiducial map, count and
    aft map.  Held: the winner's angles, fiducial radius and clocking, merit and worst mode, the launcher points, the
    benchmark layout, the preset."""
    d, a, secs = full
    r = R()
    o = a["opt"]
    print("run_met(optimize=True), whole call: %.0f s" % secs)
    assert o["n_layouts"] == int(r["opt_n_layouts"]) == 64248
    assert o["n_eval"] == int(r["opt_n_eval"]) == 1029696
    compare("opt.feasible_frac", np.array(o["feasible_frac"]), np.array(r["opt_feasible_frac"]))
    assert np.isinf(o["r0"]) and np.isinf(o["w0m"]) and np.isinf(float(r["opt_r0"]))
    ref = ref_layout()
    b = o["best"]
    assert list(b["family"]) == ref["family"]
    assert [int(x) for x in b["pmap"]] == [int(x) for x in ref["pmap"]] and b["nf"] == ref["nf"]
    assert [int(x) for x in b["aft_pmap"]] == [int(x) for x in ref["aft_pmap"]]
    for i in range(2):
        compare("opt.best.angs%d" % (i + 1), b["angs"][i], ref["angs"][i])
    compare("opt.best.rfid", np.array(b["rfid"]), np.array(ref["rfid"]))
    compare("opt.best.fclock", np.array(b["fclock"]), np.array(ref["fclock"]))
    compare("opt.best.aft_clock", np.array(b["aft_clock"]), np.array(ref["aft_clock"]))
    assert np.array_equal(o["pmap_per_seg"], np.asarray(r["opt_pmap_per_seg"], int))
    compare("opt.rb", np.array(o["rb"]), np.array(r["opt_rb"]))
    compare("opt.wb", np.array(o["wb"]), np.array(r["opt_wb"]))
    for s in range(len(o["launch_pts"])):
        compare("polybuffer.search.winner_launch_pts%d" % (s + 1), o["launch_pts"][s], r[f"opt_launch_pts_{s + 1}"])
    compare("opt.src_aft", o["src_aft"], r["opt_src_aft"])
    x = o["extras"][0]
    assert x["name"] == text(r["opt_extras_name"]) and bool(x["feasible"]) == bool(r["opt_extras_feasible"])
    compare("opt.extras.rms (search)", np.array(x["rms"]), np.array(r["opt_extras_rms"]))
    compare("opt.extras.worst (search)", np.array(x["worst"]), np.array(r["opt_extras_worst"]))
    compare("opt.extras.minsep (search)", np.array(x["minsep"]), np.array(r["opt_extras_minsep"]))
    pr = o["preset"]
    assert [int(x_) for x_ in pr["class_nmember"]] == [int(x_) for x_ in np.atleast_1d(r["opt_preset_class_nmember"])]
    assert pr["grid"] == text(r["opt_preset_grid"])
    compare("opt.preset.rfid_inset", np.array(pr["rfid_inset"]), np.array(r["opt_preset_rfid_inset"]))
    assert secs > 0


@pytest.mark.slow
@pytest.mark.needs_macos
def test_optimized_deck_table_and_products_against_matlab(full):
    """The deck the search wrote against MATLAB's `e2e_pie_metopt.in` (same text, the launcher numbers within the polygon
    bound), the three-row comparison table, the engine validation of the winner and the estimator products built on it."""
    d, a, secs = full
    r = R()
    deck = os.path.join(d, "e2e_pie_metopt.in")
    assert os.path.isfile(deck) and a["metopt_in"].endswith("e2e_pie_metopt.in")
    x_, y_ = open(deck).read().split("\n"), open(METOPT_IN).read().split("\n")
    assert len(x_) == len(y_)
    mx = 0.0
    for p, q in zip(x_, y_):
        if p == q:
            continue
        fp, fq = [float(t) for t in p.split()], [float(t) for t in q.split()]          # a text line that differs fails here
        assert len(fp) == len(fq), (p, q)
        mx = max(mx, max(abs(u - v) for u, v in zip(fp, fq)))
    measure("polybuffer.search.deck_numbers", np.array([mx]), np.array([0.0]))
    assert passes(mx, tol(*DECK_M)), (mx, DECK_M)
    cmp_ = a["merits"]["cmp"]
    assert [c["name"] for c in cmp_] == [text(r[f"merits_cmp_{q}_name"]) for q in (1, 2, 3)]
    for q, row in enumerate(cmp_, 1):
        for k in ("wem_met", "wem_all", "floor_frac_nt"):
            compare("merits.cmp%d.%s (search)" % (q, k), row[k], r[f"merits_cmp_{q}_{k}"], engine=True)
    compare("merits.cmp3.minsep (search)", np.array(cmp_[2]["minsep"]), np.array(r["merits_cmp_3_minsep"]), engine=True)
    compare("rfd (search)", np.array(a["rfd"]), np.array(r["rfd"]), engine=True)
    compare("dldx_opt (search)", a["dldx_opt"], r["dldx_opt"], engine=True)
    for k in ("dxde", "dxdl", "dwde", "dwdl"):
        compare(k + " (search)", a[k], r[k], engine=True)
    assert os.path.isfile(a["preset_file"]) and os.path.basename(a["preset_file"]) == "e2e_pie_met_preset.mat"
    q = mo.load_preset(a["preset_file"])
    assert [int(v) for v in q["class_nmember"]] == [1, 6] and q["grid"] == text(r["preset_grid"])


# ================================================================ MATLAB's preset applied as the as-built (engine)
@pytest.mark.needs_macos
def test_matlabs_preset_applied_as_the_as_built_truss(tmp_path):
    """`layout="preset"` with MATLAB's saved preset `.mat`: the optimized layout realized on this port's boundaries
    (no search), against MATLAB's `e2e_pie_metopt.in` (same text, launcher numbers within the polygon bound) and the
    optimized row of MATLAB's table."""
    r = R()
    session.macos(128)
    art = run_met(DECK, HX, JAC, str(tmp_path), "e2e_pie", layout="preset", preset=PRESET, model_size=128, verbose=False, **RUN)
    x_, y_ = open(art["met_in"]).read().split("\n"), open(METOPT_IN).read().split("\n")
    assert len(x_) == len(y_)
    mx = 0.0
    for p, q in zip(x_, y_):
        if p == q:
            continue
        fp, fq = [float(t) for t in p.split()], [float(t) for t in q.split()]
        assert len(fp) == len(fq), (p, q)
        mx = max(mx, max(abs(u - v) for u, v in zip(fp, fq)))
    measure("polybuffer.search.preset_deck_numbers", np.array([mx]), np.array([0.0]))
    assert passes(mx, tol(*DECK_M)), (mx, DECK_M)
    row = art["merits"]["cmp"][0]
    for k in ("wem_met", "wem_all", "floor_frac_nt"):
        compare("merits.cmp2.%s (preset)" % k, row[k], r[f"merits_cmp_2_{k}"], engine=True)
