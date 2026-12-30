"""Driver of SECTION 6 (src/06_closing_the_loop.md): the linear model against the engine, then the loop, in Python.

The driver copies the library's seven-segment deck and its frames file (app/pymacos/tests/design/ref/chain/e2e_pie.in,
e2e_pieHx.m: the deck with a 32-point ray grid) into the scratch directory, makes what the two stages need (the Section 4
harvest and the Section 5 metrology, with its layout search, once), and runs pymacos.design.runners.run_compare (every
degree of freedom poked in the engine against the linear model) and then run_simulator on two histories from
make_history (scenario A, a metrology bias the loop cannot see; scenario B, a figure drift it cannot sense), all at
engine model size 128 with the stage settings of the end-to-end example.  Three figures are drawn from the arrays the
runners return.  The comparison with MATLAB's record (ref/chain/s6_ref.mat, s6_report.txt, s7A_report.txt) is of the
poke table's worst figures and of the simulator's numbers that do not depend on the random draws.
The layout search of the metrology is the slow part (minutes).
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
# (a) what the stages need: Section 4's harvest and Section 5's metrology, made again
# ---------------------------------------------------------------------------------------------------
PREP = '''\
import contextlib
import io
import math
import os
from pymacos.design.runners import run_met, run_sensitivities

with contextlib.redirect_stdout(io.StringIO()):                  # the drivers' own log
    sens = run_sensitivities("e2e_pie.in", 2 * math.pi / 180 / 60, "s4", "s4", channels=("dwdx", "dwdz", "dwdgrid"),
                             model_size=128, ng=64, verbose=False)
deck, hx, jac, out = (os.path.abspath(p) for p in ("e2e_pie.in", "e2e_pieHx.m", "s4/s4_sens.npz", "s6"))
met = run_met(deck, hx, jac, os.path.join(out, "met"), "e2e_pie", hub=8, aft=9, nf=6, fid_inset=0.025, edge_off=0.005,
              min_sep=0.05, r_extra=0.232, hole_r=0.232, sig_rot=1e-10, sig_trans=1e-10, sig_edge=1e-11, sig_met=1e-12,
              mc=0, model_size=128, piston="remove", optimize=True, opt={"nf_grid": (6,)}, verbose=False)
print("harvest", sens["dwdx_J"].shape, sens["dwdz_J"].shape, sens["dwdgrid_J"].shape)
print("truss: dldx", met["dldx"].shape, "dldx_opt", met["dldx_opt"].shape, "bodies", [int(b) for b in met["bodies"]])
'''
ns = pm_session("ch06_prep", PREP)

# ---------------------------------------------------------------------------------------------------
# (b) the linear model against the engine
# ---------------------------------------------------------------------------------------------------
COMPARE = '''\
from pymacos.design.runners import run_compare

cmp = run_compare(deck, hx, jac, met, os.path.join(out, "cmp"), "e2e_pie", metopt_in=met["metopt_in"],
                  model_size=128, piston="remove", verbose=False)     # 100 nrad / 100 nm pokes, every channel the jac has
print(cmp["channels"], len(cmp["table"]), "pokes;", "exit pupil:", cmp["exit_pupil"])
for c in cmp["channels"]:
    n = sum(1 for t in cmp["table"] if t["chan"] == c)
    w = cmp["worst"][c]
    print(f"{c:5s} {n:3d} pokes: worst w {w['w']:.2e}, l {w['l']:.2e}, e {w['e']:.2e}")
'''
ns = pm_session("ch06_compare_call", COMPARE, ns)
cmp = ns["cmp"]
REP = open(os.path.join(pm_work(), "s6", "cmp", "e2e_pie_compare_report.txt")).read()
_lines = REP.split("\n")
_i2 = next(i for i, l in enumerate(_lines) if l.startswith("[2] x:"))
_i3 = next(i for i, l in enumerate(_lines) if l.startswith("[3] worst"))
_iend = next(i for i, l in enumerate(_lines) if l.startswith("artifacts:"))
_ex = _lines[:_i2] + ["   (the table of every poke: e2e_pie_compare_report.txt)", ""] + _lines[_i3:_iend]
pm_transcript("ch06_compare_report", "\n".join(_ex).strip("\n"))

# the numbers of the report
grab(REP, r"baseline: (\d+) OPD pixels", "ch06_base_pixels")
grab(REP, r"jac mask mismatch (\d+) px", "ch06_mask_mismatch")
grab(REP, r"\[0\] (\d+) bodies", "ch06_nbodies")
grab(REP, r"^\s+x\s+\(\s*(\d+) pokes\)", "ch06_x_pokes")
grab(REP, r"^\s+z\s+\(\s*(\d+) pokes\)", "ch06_z_pokes")
grab(REP, r"^\s+grid\s+\(\s*(\d+) pokes\)", "ch06_g_pokes")
grab(REP, r"^\s+x\s+\(.*?\): w ([\d.e+-]+) \(", "ch06_x_w")
grab(REP, r"^\s+x\s+\(.*?\): w \S+ \(.*?\), l ([\d.e+-]+),", "ch06_x_l")
grab(REP, r"^\s+x\s+\(.*?\): w \S+ \(.*?\), l \S+, e ([\d.e+-]+)", "ch06_x_e")
grab(REP, r"^\s+z\s+\(.*?\): w ([\d.e+-]+) \(", "ch06_z_w")
grab(REP, r"^\s+grid\s+\(.*?\): w ([\d.e+-]+) \(", "ch06_g_w")
_lab = {c: re.search(r"^\s+%s\s+\(.*?\): w \S+ \((.*?)\)" % c, REP, re.M).group(1) for c in ("x", "z", "grid")}
_nnull = re.search(r"\((\d+) poke\(s\) below the", REP)
pm_pin("ch06_nnull", int(_nnull.group(1)), "sig5", _nnull.group(1))
_zero = re.search(r"engine baseline less the harvest's nominal map:\s*\n?\s*([\d.e+-]+) nm rms, ([\d.e+-]+) nm PV", REP)
assert _zero, "the exit-pupil line"
grab(REP, r"engine baseline less the harvest's nominal map:\s*\n\s*([\d.e+-]+) nm rms", "ch06_base_rms")
grab(REP, r"engine baseline less the harvest's nominal map:\s*\n\s*[\d.e+-]+ nm rms, ([\d.e+-]+) nm PV", "ch06_base_pv")
pm_pin("ch06_poke_nm", 100.0, "sig5", "100")
# the pokes' wavefront responses
_T = cmp["table"]
_nx = sum(1 for t in _T if t["chan"] == "x")
assert _nx == int(re.search(r"x\s+\(\s*(\d+) pokes", REP).group(1))

# ---------------------------------------------------------------------------------------------------
# (c) the loop: two histories from make_history, each played through the engine
# ---------------------------------------------------------------------------------------------------
SIM_A = '''\
import numpy as np
from pymacos.design.runners import make_history, run_simulator
from pymacos.design.runners.met_layout import edge_sensors
from pymacos.design.runners.simulate import center_block, dwdx_cols

cbm = 1.0                                       # meters per base unit of the deck
bodies, nseg = met["bodies"], met["seg"]["nseg"]
nb = len(bodies)
Jx = center_block(jac, "dwdx", "remove", cbm)
Bc, _ = dwdx_cols(Jx["B"], Jx["names"], bodies)             # center-field OPD per rad and per m, the bodies' columns
es = edge_sensors(hx)
dedx = np.zeros((es["nmeas"], 6 * nb))
dedx[:, :6 * nseg] = es["dedx"]
for s in range(nseg):
    dedx[:, 6 * s:6 * s + 3] *= cbm
dmdx = np.vstack([met["dldx_opt"], dedx])                   # the measurement matrix [dldx; dedx]

hA = make_history("A", Bc * cbm, dmdx, nb, nseg, T=50, dt=10.0)       # 50 frames of 10 s
artA = run_simulator(deck, hx, jac, met, hA["ts"], os.path.join(out, "simA"), "s7A", met_rx=met["metopt_in"],
                     use_opt=True, model_size=128, meas_bias=hA["meas_bias"], verbose=False, **hA["run_kw"])
print("A:", artA["exit_pupil"], "| frames", len(artA["t"]), "| reset frames", [int(f) for f in artA["reset_frames"]])
'''
ns = pm_session("ch06_sim_a", SIM_A, ns)
artA = ns["artA"]
SIM_B = '''\
Jz = center_block(jac, "dwdz", "remove", cbm)
Jg = center_block(jac, "dwdgrid", "remove", cbm)
hB = make_history("B", Bc * cbm, dmdx, nb, nseg, z_names=list(Jz["names"]), Bz=Jz["B"] * cbm, Bg=Jg["B"] * cbm,
                  T=50, dt=10.0)
artB = run_simulator(deck, hx, jac, met, hB["ts"], os.path.join(out, "simB"), "s7B", met_rx=met["metopt_in"],
                     use_opt=True, model_size=128, dmdz=cmp["dmdz"], verbose=False, **hB["run_kw"])
print("B:", artB["exit_pupil"], "| states: x", hB["ts"]["x"].shape, "z", hB["ts"]["z"].shape, "g", hB["ts"]["g"].shape)
'''
ns = pm_session("ch06_sim_b", SIM_B, ns)
artB = ns["artB"]
REPA = open(os.path.join(pm_work(), "s6", "simA", "s7A_sim_report.txt")).read()
REPB = open(os.path.join(pm_work(), "s6", "simB", "s7B_sim_report.txt")).read()


def sim_excerpt(rep, times):
    """The report from its head through the line before the series table, the table's header, and the rows of TIMES."""
    ls = rep.split("\n")
    i4 = next(i for i, l in enumerate(ls) if l.startswith("[4]"))
    rows = []
    for l in ls[i4 + 1:]:
        tk = l.split()
        if tk and re.fullmatch(r"\d+", tk[0]) and int(tk[0]) in times:
            rows.append(l)
    return "\n".join(ls[:i4 + 1] + rows).strip("\n")


TIMES = (0, 20, 390, 400, 500)
pm_transcript("ch06_sim_a_report", sim_excerpt(REPA, TIMES))
pm_transcript("ch06_sim_b_report", sim_excerpt(REPB, TIMES))

# the numbers the text quotes, from the arrays the runner returned
for tag, a in (("a", artA), ("b", artB)):
    t = np.asarray(a["t"], float)
    assert np.allclose(t, np.arange(0, 501, 10.0)), t[:3]

    def ix(tt):
        return int(np.where(np.isclose(t, tt))[0][0])
    for tt in (390, 400, 500):
        pm_pin(f"ch06_{tag}_corr_{tt}", float(a["rms_wfe_corr"][ix(tt)]), "sig5", "%.3g" % a["rms_wfe_corr"][ix(tt)])
        pm_pin(f"ch06_{tag}_corr_pv_{tt}", float(a["pv_wfe_corr"][ix(tt)]), "sig5", "%.3g" % a["pv_wfe_corr"][ix(tt)])
        pm_pin(f"ch06_{tag}_strehl_{tt}", float(a["strehl_corr"][ix(tt)]), "sig5", "%.3f" % a["strehl_corr"][ix(tt)])
    pm_pin(f"ch06_{tag}_unc0", float(a["rms_wfe_unc"][0]) * 1e-3, "sig5", "%.1f" % (a["rms_wfe_unc"][0] * 1e-3))
    pm_pin(f"ch06_{tag}_unc0_pv", float(a["pv_wfe_unc"][0]) * 1e-3, "sig5", "%.0f" % (a["pv_wfe_unc"][0] * 1e-3))
    pm_pin(f"ch06_{tag}_corr_20", float(a["rms_wfe_corr"][ix(20)]), "sig5", "%.3g" % a["rms_wfe_corr"][ix(20)])
    pm_pin(f"ch06_{tag}_corr_pv_20", float(a["pv_wfe_corr"][ix(20)]), "sig5", "%.3g" % a["pv_wfe_corr"][ix(20)])
    pm_pin(f"ch06_{tag}_unc_500", float(a["rms_wfe_unc"][ix(500)]) * 1e-3, "sig5", "%.1f" % (a["rms_wfe_unc"][ix(500)] * 1e-3))
    pm_pin(f"ch06_{tag}_frames", len(t), "sig5", f"{len(t):d}")
grab(REPA, r"initial wavefront control @ frame (\d+) \(t=(\d+) s\)", "ch06_wfc_frame")
grab(REPA, r"initial wavefront control @ frame \d+ \(t=(\d+) s\)", "ch06_wfc_time")
grab(REPA, r"WF-maintenance recontrol at t = (\d+) s", "ch06_reset_time")
grab(REPA, r"\(reset ridge ([\d.e+-]+)\)", "ch06_reset_ridge_a")
grab(REPB, r"\(reset ridge ([\d.e+-]+)\)", "ch06_reset_ridge_b")
grab(REPA, r"ridge ([\d.e+-]+), (\d+)/(\d+) directions", "ch06_ridge")
grab(REPA, r"ridge [\d.e+-]+, (\d+)/\d+ directions", "ch06_dirs")
grab(REPA, r"ridge [\d.e+-]+, \d+/(\d+) directions", "ch06_dirs_of")
grab(REPA, r"(\d+) rays in pupil", "ch06_rays")
grab(REPA, r"COMPOSE band \[\S+ (\S+) \S+\]", "ch06_lambda_m")
grab(REPA, r"T = (\d+) frames, dt = ([\d.]+) s", "ch06_T")
grab(REPA, r"T = \d+ frames, dt = ([\d.]+) s", "ch06_dt")

# ---------------------------------------------------------------------------------------------------
# (d) three figures
# ---------------------------------------------------------------------------------------------------
_x = [t for t in _T if t["chan"] == "x"]
fig = Figure(figsize=(8.4, 3.9), dpi=150)
for k, (nm, tk, mk, ttl) in enumerate((("laser length", "l_max_t", "l_max_m", "metrology beam lengths"),
                                       ("edge reading", "e_max_t", "e_max_m", "edge sensors"))):
    ax = fig.add_subplot(1, 2, k + 1)
    ex = np.array([t[tk] for t in _x]) * 1e9
    mo = np.array([t[mk] for t in _x]) * 1e9
    ax.plot(mo, ex, "o", ms=4, mfc="none")
    top = max(ex.max(), mo.max()) * 1.05
    ax.plot([0, top], [0, top], "k-", lw=0.6)
    ax.set_xlim(0, top)
    ax.set_ylim(0, top)
    ax.set_aspect("equal")
    ax.set_xlabel("linear model, largest change (nm)")
    ax.set_ylabel("engine, largest change (nm)")
    ax.set_title(ttl, fontsize=9)
    ax.grid(True, alpha=0.3)
fig.tight_layout()
pm_figure("ch06_poke_scatter", png_of(fig, "ch06_poke_scatter"))

fig = Figure(figsize=(7.0, 3.8), dpi=150)
ax = fig.add_subplot(111)
_off = 0
for c, col in (("x", "C0"), ("z", "C1"), ("grid", "C2")):
    tc = [t for t in _T if t["chan"] == c]
    y = np.array([t["w_rel"] for t in tc], float)
    xs = np.arange(len(tc)) + _off
    ok = np.isfinite(y)
    ax.semilogy(xs[ok], y[ok], "o", ms=3.5, color=col, label={"x": "rigid body", "z": "figure modes", "grid": "grid influence"}[c])
    _off += len(tc)
ax.set_xlabel("poke number")
ax.set_ylabel("engine-minus-model residual / engine response\n(wavefront, unitless)")
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8)
fig.tight_layout()
pm_figure("ch06_poke_wrel", png_of(fig, "ch06_poke_wrel"))

fig = Figure(figsize=(8.4, 3.9), dpi=150)
for k, (a, ttl) in enumerate(((artA, "scenario A: metrology bias"), (artB, "scenario B: figure drift"))):
    ax = fig.add_subplot(1, 2, k + 1)
    t = np.asarray(a["t"], float)
    ax.semilogy(t, a["rms_wfe_unc"], "-", color="0.5", label="uncorrected")
    ax.semilogy(t, a["rms_wfe_corr"], "-o", ms=3, color="C3", label="corrected")
    ax.axvline(400.0, color="k", ls="--", lw=0.7)
    ax.set_xlabel("time (s)")
    ax.set_ylabel("rms wavefront change from the design (nm)")
    ax.set_title(ttl, fontsize=9)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="center right")
fig.tight_layout()
pm_figure("ch06_sim_series", png_of(fig, "ch06_sim_series"))

# ---------------------------------------------------------------------------------------------------
# (e) how the run compares with MATLAB's record
# ---------------------------------------------------------------------------------------------------
M6 = scipy.io.loadmat(str(CHAIN / "s6_ref.mat"), squeeze_me=True)
RECREP = (CHAIN / "s7A_report.txt").read_text()
_rows = [f"{'poke channel':14s} {'quantity':9s} {'MATLAB record':>14s} {'this run':>10s} {'difference / record':>20s}"]
_BOUND = {}
_diff = []
for c, key in (("x", "x"), ("z", "z"), ("grid", "grid")):
    for q in ("w", "l", "e"):
        a = float(cmp["worst"][c][q])
        b = float(M6[f"worst_{key}_{q}"])
        if not (np.isfinite(a) and np.isfinite(b)):
            assert np.isnan(a) == np.isnan(b), (c, q)          # a null channel (the figure pokes' l and e) is null in both
            continue
        _rows.append(f"{c:14s} {q:9s} {b:14.4e} {a:10.4e} {abs(a - b) / b:20.2e}")
        _diff.append((c, q, abs(a - b) / b))
_txt = "\n".join(_rows)
# the bounds: ten times the worst difference measured in the run that wrote the page, one digit up (looked up below)
_B = {"x_w": 2e-15, "x_l": 1e-15, "x_e": 2e-8, "z_w": 3e-14, "grid_w": 3e-15}
for c, q, d in _diff:
    _txt = pm_zero(f"ch06_cmp_{c}_{q}", _txt, r"(?m)^%-14s %-9s .*?(\S+)$" % (c, q), _B[f"{c}_{q}"])
    pm_pin(f"ch06_cmp_{c}_{q}_bound", _B[f"{c}_{q}"], "sig5", "%g" % _B[f"{c}_{q}"])
pm_transcript("ch06_cmp_poke", _txt)

# the simulator: what does not depend on the random draws
def first(rep, pat, grp=1):
    m = re.search(pat, rep, re.M)
    assert m, pat
    return m.group(grp)


_rows = [f"{'simulator, scenario A':44s} {'MATLAB record':>14s} {'this run':>12s}"]
for what, pat, fmt in (("rays in the pupil", r"(\d+) rays in pupil", "%s"),
                       ("point-spread function peak, nominal", r"peak ([\d.e+]+);", "%s"),
                       ("directions with sv > ridge (of 48)", r"ridge [\d.e+-]+, (\d+)/\d+ directions", "%s"),
                       ("nominal map less the harvest's, rms (nm)", r"engine baseline less the harvest's nominal map:\s*\n\s*([\d.e+-]+) nm rms", "%s"),
                       ("frames, interval (s)", r"T = (\d+) frames, dt = ([\d.]+) s", None)):
    if fmt is None:
        a = "%s, %s" % re.search(pat, RECREP).groups()
        b = "%s, %s" % re.search(pat, REPA).groups()
    else:
        a, b = first(RECREP, pat), first(REPA, pat)
    assert a == b, (what, a, b)
    _rows.append(f"{what:44s} {a:>14s} {b:>12s}")
_u_rec = float(first(RECREP, r"uncorrected w rms ([\d.]+) um"))
_u_me = float(first(REPA, r"uncorrected w rms ([\d.]+) um"))
_rows.append(f"{'rms before correction (um), set to 100 by scale':44s} {_u_rec:14.1f} {_u_me:12.1f}")
pm_transcript("ch06_cmp_sim", "\n".join(_rows))
pm_pin("ch06_unc_record", _u_rec, "sig5", "%.1f" % _u_rec)
pm_pin("ch06_unc_run", _u_me, "sig5", "%.1f" % _u_me)
assert abs(_u_me - _u_rec) / _u_rec < 0.02
pm_pin("ch06_unc_bound_pct", 2.0, "sig5", "2")
_after = {p.name: p.stat().st_mtime_ns for p in CHAIN.iterdir()}
assert _after == _before, "a run changed the record's folder"
