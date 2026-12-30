"""Driver of SECTION 5 (src/05_metrology.md): edge sensors and laser metrology on the segmented telescope, in Python.

The driver copies the library's seven-segment deck and its frames file (app/pymacos/tests/design/ref/chain/e2e_pie.in,
e2e_pieHx.m: the deck with a 32-point ray grid) into the scratch directory, makes the Section 4 harvest again (the same call:
a chapter regenerates alone), and runs pymacos.design.runners.run_met on it at engine model size 128 with the stage-5
settings of the end-to-end example (the layout search on).  It shows the call, the runner's report, three figures drawn
from the deck the runner wrote and from the arrays it returned, and the comparison with MATLAB's record of the same stage
at the same size (ref/chain/s5_ref.mat, s5_report.txt).  The layout search is the slow part (minutes).
Run by tools/regen_pymacos_transcripts.py in a scratch directory; never by hand.
"""
import math
import os
import re
import shutil
import sys

import numpy as np
import scipy.io
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from pmlib import pm_figure, pm_pin, pm_repo, pm_session, pm_transcript, pm_work, pm_zero

sys.path.insert(0, os.environ["PYMACOS_SRC"])

CHAIN = pm_repo() / "app" / "pymacos" / "tests" / "design" / "ref" / "chain"
for _f in ("e2e_pie.in", "e2e_pieHx.m"):                       # COPIES: nothing is written in ref/chain/
    shutil.copyfile(CHAIN / _f, os.path.join(pm_work(), _f))
_before = {p.name: p.stat().st_mtime_ns for p in CHAIN.iterdir()}


def png_of(fig, name):
    p = os.path.join(pm_work(), name + ".png")
    FigureCanvasAgg(fig)
    fig.savefig(p)
    return p


def grab(text, pat, name, group=1):
    """Pin the number the run printed, as printed."""
    m = re.search(pat, text, re.M)
    assert m, (name, pat)
    tok = m.group(group)
    pm_pin(name, float(tok), "printed", tok)
    return tok


# ---------------------------------------------------------------------------------------------------
# (a) the Jacobian: Section 4's call, made again
# ---------------------------------------------------------------------------------------------------
HARVEST = '''\
import contextlib
import io
import math
import os
from pymacos.design.runners import run_sensitivities

with contextlib.redirect_stdout(io.StringIO()):                  # the drivers' own log
    sens = run_sensitivities("e2e_pie.in", 2 * math.pi / 180 / 60, "s4", "s4", channels=("dwdx", "dwdz", "dwdgrid"),
                             model_size=128, ng=64, verbose=False)
print("dwdx", sens["dwdx_J"].shape, "->", sorted(f for f in os.listdir("s4") if f.endswith(".npz")))
'''
ns = pm_session("ch05_harvest", HARVEST)

# ---------------------------------------------------------------------------------------------------
# (b) the call: the P.met block of e2e_params.m, in the deck's meters
# ---------------------------------------------------------------------------------------------------
CALL = '''\
from pymacos.design.runners import run_met

deck, hx, jac, out = (os.path.abspath(p) for p in ("e2e_pie.in", "e2e_pieHx.m", "s4/s4_sens.npz", "s5"))
art = run_met(deck, hx, jac, out, "e2e_pie", hub=8, aft=9,       # hub: the secondary, aft: the fold
              nf=6,                                              # fiducials on the secondary's rim
              fid_inset=0.025,                                   # fiducial ring inset inside the rim, m
              edge_off=0.005,                                    # launcher clearance outside a segment's edge, m
              min_sep=0.05,                                      # separation of any two launchers, m
              r_extra=0.232, hole_r=0.232,                       # aft ring radius, and the hole it must clear, m
              sig_rot=1e-10, sig_trans=1e-10,                    # prior drift sigma: rad, m
              sig_edge=1e-11, sig_met=1e-12,                     # edge-sensor and gauge noise, m
              mc=200, model_size=128, piston="remove",
              optimize=True, opt={"nf_grid": (6,)}, verbose=False)   # the layout search, six fiducials
print(sorted(f for f in os.listdir(out) if f.startswith("e2e_pie")))
print("dedx", art["dedx"].shape, "dldx", art["dldx"].shape, "dwdx", art["dwdx"].shape, "gain dxdl", art["dxdl"].shape)
'''
ns = pm_session("ch05_call", CALL, ns)
art = ns["art"]
OUT = os.path.join(pm_work(), "s5")
REPORT = open(os.path.join(OUT, "e2e_pie_met_report.txt")).read()
assert "preset saved:" in REPORT

# the report: the smallest singular value of the observability line is a numerical zero
_rep = pm_zero("ch05_obs_zero", REPORT, r"sv\(H\*sqrt\(X\)\) \S+ \.\. (\S+) \(cond", 1e-15)
pm_transcript("ch05_report", _rep.strip("\n"))

# ---------------------------------------------------------------------------------------------------
# (c) the numbers the text quotes, as the report printed them
# ---------------------------------------------------------------------------------------------------
grab(REPORT, r"\[1\] as-built truss: (\d+) beams", "ch05_beams")
grab(REPORT, r"min margin ([\d.]+) \(CLEAR\)", "ch05_hole_margin")
grab(REPORT, r"\[2\] dedx (\d+)x\d+ \(SI\)", "ch05_edge_rows")
grab(REPORT, r"\[2\] dedx \d+x(\d+) \(SI\)", "ch05_dofs")
grab(REPORT, r"dldx \d+x\d+ engine-FD vs analytic: ([\d.e+-]+) max rel", "ch05_dldx_fd")
grab(REPORT, r"\[3\] dwdx: (\d+) columns", "ch05_dwdx_cols")
grab(REPORT, r"prior \(no sensing\)\s+[\d.]+\s+\(([\d.]+) nm\)", "ch05_prior_nm")
grab(REPORT, r"edge sensors only\s+([\d.]+)", "ch05_frac_edge")
grab(REPORT, r"MET only\s+([\d.]+)\s+\([\d.]+ nm\)", "ch05_frac_met")
grab(REPORT, r"edge \+ MET\s+([\d.]+)\s+\(", "ch05_frac_edgemet")
grab(REPORT, r"edge sensors only\s+[\d.]+\s+\(([\d.]+) nm\)", "ch05_nm_edge")
grab(REPORT, r"MET only\s+[\d.]+\s+\(([\d.]+) nm\)", "ch05_nm_met")
grab(REPORT, r"edge \+ MET\s+[\d.]+\s+\(([\d.]+) nm\)", "ch05_nm_edgemet")
grab(REPORT, r"prior split: ([\d.]+) nm tilt", "ch05_prior_tilt_nm")
grab(REPORT, r"nm tilt / ([\d.]+) nm non-tilt", "ch05_prior_ntilt_nm")
grab(REPORT, r"MET only\s+[\d.]+\s+[\d.]+\s+[\d.]+\s+([\d.]+)\s*$", "ch05_floor_met")
grab(REPORT, r"edge\+MET\s+[\d.]+\s+[\d.]+\s+[\d.]+\s+([\d.]+)\s*$", "ch05_floor_edgemet")
grab(REPORT, r"edge\+MET\s+[\d.]+\s+([\d.]+)\s+[\d.]+\s+[\d.]+\s*$", "ch05_wem_tilt_edgemet")
grab(REPORT, r"MET only\s+[\d.]+\s+([\d.]+)\s+[\d.]+\s+[\d.]+\s*$", "ch05_wem_tilt_met")
grab(REPORT, r"^\s+as-built\s+\|\s+([\d.]+)\s+[\d.]+\s+[\d.]+\s+\|", "ch05_asbuilt_met")
grab(REPORT, r"^\s+as-built\s+\|\s+[\d.]+\s+[\d.]+\s+([\d.]+)\s+\|", "ch05_asbuilt_met_nt")
grab(REPORT, r"^\s+as-built\s+\|[^|]*\|\s+([\d.]+)\s+[\d.]+\s+[\d.]+\s+\|", "ch05_asbuilt_emet")
grab(REPORT, r"^\s+as-built\s+\|[^|]*\|\s+[\d.]+\s+[\d.]+\s+([\d.]+)\s+\|", "ch05_asbuilt_emet_nt")
grab(REPORT, r"^\s+optimized\s+\|\s+([\d.]+)\s+[\d.]+\s+[\d.]+\s+\|", "ch05_optimized_met")
grab(REPORT, r"^\s+optimized\s+\|\s+[\d.]+\s+[\d.]+\s+([\d.]+)\s+\|", "ch05_optimized_met_nt")
grab(REPORT, r"^\s+optimized\s+\|[^|]*\|\s+([\d.]+)\s+[\d.]+\s+[\d.]+\s+\|", "ch05_optimized_emet")
grab(REPORT, r"^\s+optimized\s+\|[^|]*\|\s+[\d.]+\s+[\d.]+\s+([\d.]+)\s+\|", "ch05_optimized_emet_nt")
grab(REPORT, r"^\s+corner_pairs\s+\|\s+[\d.]+\s+[\d.]+\s+([\d.]+)\s+\|", "ch05_corner_met_nt")
grab(REPORT, r"\[5\] Monte-Carlo \((\d+) draws\)", "ch05_mc_draws")
grab(REPORT, r"draws\): ([\d.]+) nm rms", "ch05_mc_nm")
grab(REPORT, r"\(analytic ([\d.]+)\) \[", "ch05_mc_analytic_nm")
grab(REPORT, r"edge\+MET opt\s+([\d.]+)", "ch05_frac_opt")
_o = art["opt"]
pm_pin("ch05_n_layouts", int(_o["n_layouts"]), "sig5", f"{int(_o['n_layouts']):d}")
pm_pin("ch05_n_eval", int(_o["n_eval"]), "sig5", f"{int(_o['n_eval']):d}")
pm_pin("ch05_feasible_pct", 100 * float(_o["feasible_frac"]), "sig5", "%.0f" % (100 * float(_o["feasible_frac"])))
_cls = re.findall(r"class (\d) \((\d) members?, (\w+)\): angs \[([-\d ]+)\] deg", REPORT)
assert len(_cls) == 2
pm_pin("ch05_nclass", len(_cls), "sig5", f"{len(_cls):d}")
pm_pin("ch05_class1_members", int(_cls[0][1]), "sig5", _cls[0][1])
pm_pin("ch05_class2_members", int(_cls[1][1]), "sig5", _cls[1][1])
pm_pin("ch05_n_fid", 6, "sig5", "6")
pm_pin("ch05_minsep_rule_mm", 50.0, "sig5", "50")
pm_pin("ch05_min_sep_m", 0.05, "sig5", "0.05")
_ms = float(re.search(r"^\s+corner_pairs\s+\|.*\|\s+[\d.]+\s+([\d.]+)\s*$", REPORT, re.M).group(1))
pm_pin("ch05_corner_minsep_mm", _ms * 1e3, "sig5", "%.0f" % (_ms * 1e3))
_sp = re.search(r"tilt split: (\w+)", REPORT).group(1)
assert _sp == "projection"

# ---------------------------------------------------------------------------------------------------
# (d) the figures: the truss in plan view from the decks the runner wrote, and two bar charts
# ---------------------------------------------------------------------------------------------------


def read_met_points(deck):
    """The launcher positions of a deck: {element: (n, 3) array} from the `nMetPos=` blocks (the deck's meters)."""
    lines = open(deck).read().split("\n")
    out, cur, i = {}, None, 0
    while i < len(lines):
        m = re.match(r"\s*iElt=\s*(\d+)", lines[i])
        if m:
            cur = int(m.group(1))
        m = re.match(r"\s*nMetPos=\s*(\d+)", lines[i])
        if m:
            n = int(m.group(1))
            out[cur] = np.array([[float(x) for x in lines[i + 1 + k].split()[:3]] for k in range(n)])
            i += n
        i += 1
    return out


_pa = read_met_points(os.path.join(OUT, "e2e_pie_met.in"))
_po = read_met_points(os.path.join(OUT, "e2e_pie_metopt.in"))
assert sorted(_pa) == sorted(_po) == list(range(1, 10)) and all(len(v) == 6 for v in _pa.values())
_tgt = np.asarray(np.load(os.path.join(OUT, "e2e_pie_met.npz"), allow_pickle=True)["am_tgt_pts"], float)   # 3 x 48
_src = np.asarray(np.load(os.path.join(OUT, "e2e_pie_met.npz"), allow_pickle=True)["am_src_pts"], float)
assert _src.shape == (3, 48) and np.allclose(_src[:, :6].T, _pa[1])      # the file and the returned array agree
_col = ["C%d" % k for k in range(7)]

fig = Figure(figsize=(9.0, 4.6), dpi=150)
for k, (title, pts) in enumerate((("as built", _pa), ("optimized", _po))):
    ax = fig.add_subplot(1, 2, k + 1)
    for b in range(48):                                   # a beam from each launcher to its fiducial
        ax.plot([_src[0, b], _tgt[0, b]], [_src[1, b], _tgt[1, b]], "-", color="0.8", lw=0.5, zorder=1)
    for s in range(1, 8):
        P = pts[s]
        if k == 1:
            ax.plot(_pa[s][:, 0], _pa[s][:, 1], "o", mfc="none", mec=_col[s - 1], ms=5, zorder=2)
        ax.plot(P[:, 0], P[:, 1], "o", color=_col[s - 1], ms=4, zorder=3)
        ax.text(P[:, 0].mean(), P[:, 1].mean(), str(s), ha="center", va="center", fontsize=9, zorder=4)
    ax.plot(pts[9][:, 0], pts[9][:, 1], "k^", ms=5, zorder=3)          # the aft ring, on the fold
    ax.plot(_tgt[0], _tgt[1], "kx", ms=4, zorder=3)                    # the fiducials, on the secondary's rim
    ax.set_aspect("equal")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_title(title, fontsize=10)
    ax.grid(True, alpha=0.3)
fig.tight_layout()
pm_figure("ch05_met_layout", png_of(fig, "ch05_met_layout"))

_m = art["merits"]
_vals = [1.0, _m["edge"] / _m["prior"], _m["met"] / _m["prior"], _m["edge_met"] / _m["prior"],
         float(re.search(r"edge\+MET opt\s+([\d.]+)", REPORT).group(1))]
_labs = ["prior\n(no sensing)", "edge\nsensors", "MET\nonly", "edge +\nMET", "edge + MET,\noptimized"]
fig = Figure(figsize=(6.4, 3.8), dpi=150)
ax = fig.add_subplot(111)
bars = ax.bar(range(5), _vals, color=["0.6", "C0", "C1", "C2", "C3"])
for i, v in enumerate(_vals):
    ax.text(i, v + 0.02, "%.3f" % v, ha="center", fontsize=8)
ax.set_xticks(range(5))
ax.set_xticklabels(_labs, fontsize=8)
ax.set_ylabel("wavefront left after control,\nfraction of the prior drift (unitless)")
ax.set_ylim(0, 1.12)
fig.tight_layout()
pm_figure("ch05_met_metric", png_of(fig, "ch05_met_metric"))

_cmpn = [(nm, _m["cmp"][i]["wem_met"], _m["cmp"][i]["wem_all"])
         for i, nm in enumerate(("as built", "optimized", "corner pairs"))]
assert [c["name"] for c in _m["cmp"]] == ["as-built", "optimized", "corner_pairs"]
fig = Figure(figsize=(6.4, 3.8), dpi=150)
ax = fig.add_subplot(111)
w = 0.38
for i, (nm, met, allv) in enumerate(_cmpn):
    ax.bar(i - w / 2, met[2], w, color="C1", label="MET only" if i == 0 else None)
    ax.bar(i + w / 2, allv[2], w, color="C2", label="edge sensors + MET" if i == 0 else None)
    ax.text(i - w / 2, met[2] + 0.2, "%.2f" % met[2], ha="center", fontsize=8)
    ax.text(i + w / 2, allv[2] + 0.2, "%.2f" % allv[2], ha="center", fontsize=8)
ax.set_xticks(range(3))
ax.set_xticklabels([c[0] for c in _cmpn])
ax.set_ylabel("non-tilt WEM (per unit gauge noise, unitless)")
ax.legend(fontsize=8)
fig.tight_layout()
pm_figure("ch05_met_wem", png_of(fig, "ch05_met_wem"))

# ---------------------------------------------------------------------------------------------------
# (e) how the run compares with MATLAB's record of the same stage at the same size
# ---------------------------------------------------------------------------------------------------
M = scipy.io.loadmat(str(CHAIN / "s5_ref.mat"), squeeze_me=True)
RECREP = (CHAIN / "s5_report.txt").read_text()


def rel(a, b):
    a, b = np.atleast_1d(np.asarray(a, float)), np.atleast_1d(np.asarray(b, float))
    assert a.shape == b.shape, (a.shape, b.shape)
    return float(np.max(np.abs(a - b)) / np.max(np.abs(b)))


_arrs = [("dedx", "edge-sensor matrix, 72 x 54", art["dedx"], M["dedx"]),
         ("dldx", "gauge matrix, as-built truss, 48 x 54", art["dldx"], M["dldx"]),
         ("dldx_opt", "gauge matrix, optimized truss, 48 x 54", art["dldx_opt"], M["dldx_opt"]),
         ("dxde", "gain, edge sensors, 54 x 72", art["dxde"], M["dxde"]),
         ("dxdl", "gain, gauges, 54 x 48", art["dxdl"], M["dxdl"]),
         ("dwde", "wavefront per edge reading, 3326 x 72", art["dwde"], M["dwde"]),
         ("dwdl", "wavefront per gauge reading, 3326 x 48", art["dwdl"], M["dwdl"])]
_mm = art["merits"]
_wem = np.concatenate([_mm["cmp"][0]["wem_met"], _mm["cmp"][0]["wem_all"]])
_wem_r = np.concatenate([M["merits_cmp_%d_wem_%s" % (k, w)] for k in (1,) for w in ("met", "all")])
_wem_o = np.concatenate([_mm["cmp"][1]["wem_met"], _mm["cmp"][1]["wem_all"]])
_wem_or = np.concatenate([M["merits_cmp_%d_wem_%s" % (k, w)] for k in (2,) for w in ("met", "all")])
_wem_c = np.concatenate([_mm["cmp"][2]["wem_met"], _mm["cmp"][2]["wem_all"]])
_wem_cr = np.concatenate([M["merits_cmp_%d_wem_%s" % (k, w)] for k in (3,) for w in ("met", "all")])
_pri = [_mm["prior"], _mm["edge"], _mm["met"], _mm["edge_met"]]
_pri_r = [M["merits_prior"], M["merits_edge"], M["merits_met"], M["merits_edge_met"]]
_arrs += [("wem_as_built", "WEM table, as-built row, 6 numbers", _wem, _wem_r),
          ("wem_optimized", "WEM table, optimized row, 6 numbers", _wem_o, _wem_or),
          ("wem_corner", "WEM table, corner-pairs row, 6 numbers", _wem_c, _wem_cr),
          ("residual", "residuals of the four sensor sets, 4 numbers", _pri, _pri_r)]
# the bounds: ten times the worst relative difference measured in the run that wrote the page, one digit up
BOUND = {"dedx": 1e-12, "dldx": 8e-4, "dldx_opt": 2e-7, "dxde": 7e-6, "dxdl": 5e-6, "dwde": 2e-5, "dwdl": 2e-5,
         "wem_as_built": 3e-4, "wem_optimized": 4e-8, "wem_corner": 2e-8, "residual": 1e-5}
_rows = [f"{'quantity':45s} {'largest difference / largest element':>38s}"]
_rel = {}
for key, what, a, b in _arrs:
    _rel[key] = rel(a, b)
    _rows.append(f"{key + ': ' + what:45s} {_rel[key]:38.2e}")
_txt = "\n".join(_rows)
for key, what, a, b in _arrs:
    _txt = pm_zero(f"ch05_cmp_{key}", _txt, r"(?m)^%s: .*?\s(\S+)$" % re.escape(key), BOUND[key])
    pm_pin(f"ch05_cmp_{key}_bound", BOUND[key], "sig5", "%g" % BOUND[key])
pm_transcript("ch05_cmp", _txt)

# the layout search: the winner's patterns are MATLAB's, line for line
_ml_cls = re.findall(r"class (\d) \((\d) members?, (\w+)\): angs \[([-\d ]+)\] deg", RECREP)
assert _ml_cls == _cls, (_ml_cls, _cls)
_ml_n = int(M["opt_n_layouts"])
_ml_e = int(M["opt_n_eval"])
assert _ml_n == int(_o["n_layouts"]) and _ml_e == int(_o["n_eval"])
assert abs(float(M["opt_feasible_frac"]) - float(_o["feasible_frac"])) < 1e-12
pm_pin("ch05_cmp_n_layouts", _ml_n, "sig5", f"{_ml_n:d}")
pm_pin("ch05_cmp_n_eval", _ml_e, "sig5", f"{_ml_e:d}")
# the Monte Carlo: numpy's draws, not MATLAB's; the analytic value is the covariance's, independent of the draws
_mc_ml = float(np.asarray(M["mc"])) * 1e9
pm_pin("ch05_mc_record_nm", _mc_ml, "sig5", "%.3f" % _mc_ml)
_a_ml = float(re.search(r"\(analytic ([\d.]+)\) \[", RECREP).group(1))
pm_pin("ch05_mc_record_analytic", _a_ml, "sig5", "%.3f" % _a_ml)
_after = {p.name: p.stat().st_mtime_ns for p in CHAIN.iterdir()}
assert _after == _before, "a run changed the record's folder"
