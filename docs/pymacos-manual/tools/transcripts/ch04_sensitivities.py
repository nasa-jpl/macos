"""Driver of SECTION 4 (src/04_sensitivities.md): the sensitivity Jacobians of the segmented telescope, in Python.

The driver copies the library's seven-segment deck and its frames file (app/pymacos/tests/design/ref/chain/e2e_pie.in,
e2e_pieHx.m: the deck with a 32-point ray grid) into the scratch directory and runs pymacos.design.runners.run_sensitivities
on the copy at engine model size 128: the three channels (rigid body, figure modes, grid influence) over the center
field and four corners at +-2 arcminutes.  It shows the call, the conditioning table the MATLAB report prints (made
here from the returned Jacobians: the runner writes no report), two figures drawn from the returned arrays, and the
comparison with MATLAB's record of the same stage at the same size (ref/chain/s4_ref.mat).
Run by tools/regen_pymacos_transcripts.py in a scratch directory; never by hand.
"""
import math
import os
import re
import shutil
import sys

import numpy as np
import scipy.io
import matplotlib
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from pmlib import pm_figure, pm_floor, pm_pin, pm_repo, pm_session, pm_transcript, pm_work, pm_zero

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


# ---------------------------------------------------------------------------------------------------
# (a) the call
# ---------------------------------------------------------------------------------------------------
CALL = '''\
import contextlib
import io
import math
import os
import numpy as np
from pymacos.design.runners import run_sensitivities

fov = 2 * math.pi / 180 / 60                    # the half-field, +-2 arcmin, in radians
with contextlib.redirect_stdout(io.StringIO()) as log:      # the drivers' own log, one line per field and step
    out = run_sensitivities("e2e_pie.in", fov, "s4", "s4", channels=("dwdx", "dwdz", "dwdgrid"),
                            model_size=128, ng=64, verbose=False)
print(len(log.getvalue().splitlines()), "lines of log")
for ch in ("dwdx", "dwdz", "dwdgrid"):
    print(f"{ch:8s} J {out[ch + '_J'].shape}, {len(out[ch + '_names'])} columns, first {out[ch + '_names'][0]}")
print("fields:", list(out["dwdx_field_names"]), "rays per field:", [int(n) for n in np.bincount(out["dwdx_row_field"])])
print("written:", sorted(f for f in os.listdir("s4") if f.startswith("s4_")))
'''
ns = pm_session("ch04_call", CALL)
out = ns["out"]
FOV = float(ns["fov"])
ARC = math.pi / 180 / 60
assert abs(FOV / ARC - 2.0) < 1e-12

CH = ("dwdx", "dwdz", "dwdgrid")
NCOL = {c: out[c + "_J"].shape[1] for c in CH}
NROW = out["dwdx_J"].shape[0]
assert all(out[c + "_J"].shape[0] == NROW for c in CH)
pm_pin("ch04_rows", NROW, "sig5", f"{NROW:d}")
pm_pin("ch04_dwdx_cols", NCOL["dwdx"], "sig5", f"{NCOL['dwdx']:d}")
pm_pin("ch04_dwdz_cols", NCOL["dwdz"], "sig5", f"{NCOL['dwdz']:d}")
pm_pin("ch04_dwdgrid_cols", NCOL["dwdgrid"], "sig5", f"{NCOL['dwdgrid']:d}")
_nf = len(out["dwdx_field_names"])
pm_pin("ch04_nfields", _nf, "sig5", f"{_nf:d}")
_rays = np.bincount(out["dwdx_row_field"])
pm_pin("ch04_rays_center", int(_rays[0]), "sig5", f"{int(_rays[0]):d}")
pm_pin("ch04_rays_corner", int(_rays[1]), "sig5", f"{int(_rays[1]):d}")
pm_pin("ch04_fov_arcmin", FOV / ARC, "sig5", "%g" % (FOV / ARC))
pm_pin("ch04_fov_rad", FOV, "printed", "%.4g" % FOV)
_gp = os.path.join(pm_work(), "s4", "s4_grid.in")
assert os.path.isfile(_gp)

# the elements of the deck, by number: the names the manual quotes come from the deck's own text
_names = {}
_k = 0
for _ln in open(os.path.join(pm_work(), "e2e_pie.in")):
    _m = re.match(r"\s*EltName=\s*(\S+)", _ln)
    if _m:
        _k += 1
        _names[_k] = _m.group(1)
_xn = [str(x) for x in out["dwdx_names"]]
_bodies = []
for _n in _xn:
    _e = int(_n.split()[1])
    if _e not in _bodies:
        _bodies.append(_e)
assert len(_bodies) * 6 == NCOL["dwdx"] and _bodies[:9] == list(range(1, 10))
pm_pin("ch04_nbodies", len(_bodies), "sig5", f"{len(_bodies):d}")
pm_pin("ch04_last_body", _bodies[-1], "sig5", f"{_bodies[-1]:d}")
assert _names[_bodies[-1]] == "FP"
pm_pin("ch04_seg_modes", 8, "sig5", "8")

# ---------------------------------------------------------------------------------------------------
# (b) the conditioning: piston removed from each field's rows, as the MATLAB report's analyses do
# ---------------------------------------------------------------------------------------------------


def piston_free(ch):
    J = np.array(out[ch + "_J"], float)
    rf = out[ch + "_row_field"]
    for f in np.unique(rf):
        m = rf == f
        J[m] -= J[m].mean(axis=0)
    return J


SV, RANK, COND, SVMAX, SVMIN = {}, {}, {}, {}, {}
for ch in CH:
    A = piston_free(ch)
    s = np.linalg.svd(A, compute_uv=False)
    tol = max(A.shape) * np.finfo(float).eps * s[0]
    r = int((s > tol).sum())
    SV[ch], RANK[ch], SVMAX[ch], SVMIN[ch], COND[ch] = s, r, s[0], s[r - 1], s[0] / s[r - 1]
_rows = [f"{'channel':9s} {'size':>9s} {'rank':>5s} {'sv_max':>10s} {'sv_min+':>10s} {'cond+':>10s}"]
for ch in CH:
    _rows.append(f"{ch:9s} {'%dx%d' % (NROW, NCOL[ch]):>9s} {RANK[ch]:5d} {SVMAX[ch]:10.3e} {SVMIN[ch]:10.3e} "
                 f"{COND[ch]:10.3e}")
_cond = "\n".join(_rows)
# the rigid-body rows' last two numbers are set by the noise of a finite difference: printed as the bounds they sit under / over
_cond = pm_floor("ch04_dwdx_cond", _cond, r"(?m)^dwdx\s+\S+\s+\d+\s+\S+\s+\S+\s+(\S+)$", 1e6)
_cond = pm_zero("ch04_dwdx_svmin", _cond, r"(?m)^dwdx\s+\S+\s+\d+\s+\S+\s+(\S+)\s", 1e-5)
pm_pin("ch04_dwdx_rank", RANK["dwdx"], "sig5", f"{RANK['dwdx']:d}")
pm_pin("ch04_dwdz_rank", RANK["dwdz"], "sig5", f"{RANK['dwdz']:d}")
pm_pin("ch04_dwdgrid_rank", RANK["dwdgrid"], "sig5", f"{RANK['dwdgrid']:d}")
for ch in ("dwdz", "dwdgrid"):
    pm_pin(f"ch04_{ch}_cond", COND[ch], "sig5", "%.4g" % COND[ch])
    pm_pin(f"ch04_{ch}_svmax", SVMAX[ch], "sig5", "%.4g" % SVMAX[ch])
pm_pin("ch04_dwdx_svmax", SVMAX["dwdx"], "sig5", "%.4g" % SVMAX["dwdx"])
# the segment-only figure of the rigid-body channel: the columns of the seven segments (clocking included)
_seg = [i for i, n in enumerate(_xn) if int(n.split()[1]) <= 7]
_ss = np.linalg.svd(piston_free("dwdx")[:, _seg], compute_uv=False)
_ssr = int((_ss > max(NROW, len(_seg)) * np.finfo(float).eps * _ss[0]).sum())
_segline = f"dwdx segment-only: {NROW}x{len(_seg)}  cond+ {_ss[0] / _ss[_ssr - 1]:.3e}"
_segline = pm_floor("ch04_dwdx_segcond", _segline, r"cond\+ (\S+)$", 1e6)
pm_pin("ch04_seg_cols", len(_seg), "sig5", f"{len(_seg):d}")

# the singular values of the rigid-body channel: the strong ones, the cliff
_s = SV["dwdx"] / SV["dwdx"][0]
_nstrong = int((_s > 0.1).sum())
_cliff = float(_s[_nstrong - 1] / _s[_nstrong])
pm_pin("ch04_n_strong", _nstrong, "sig5", f"{_nstrong:d}")
pm_pin("ch04_cliff", _cliff, "sig5", "%.3g" % _cliff)
pm_pin("ch04_strong_last", float(_s[_nstrong - 1]), "sig5", "%.3g" % _s[_nstrong - 1])
pm_pin("ch04_weak_first", float(_s[_nstrong]), "sig5", "%.3g" % _s[_nstrong])
pm_pin("ch04_zero_cols", int((_s < 1e-15).sum()), "sig5", f"{int((_s < 1e-15).sum()):d}")
assert int((_s < 1e-15).sum()) == NCOL["dwdx"] - RANK["dwdx"]

# per-segment column norms: the rms of each column over the rows of all five fields, each field's mean removed
_A = piston_free("dwdx")
_cn = np.sqrt((_A ** 2).mean(axis=0))
_cn6 = _cn.reshape(-1, 6)
_nrow = [f"{'body':>13s}   {'Rx':>9s} {'Ry':>9s} {'Rz':>9s} {'Tx':>9s} {'Ty':>9s} {'Tz':>9s}"]
for _b, _e in enumerate(_bodies):
    _nrow.append(f"{_e:2d} {_names[_e]:>10s}   " + " ".join(("%9s" % "< 1e-12") if v < 1e-12 else f"{v:9.2e}"
                                                         for v in _cn6[_b]))
_ntxt = "\n".join(_nrow)
_ib9 = _bodies.index(9)
_fold = _cn6[_ib9]
assert _names[9] == "FM"
# the fold's Rx and Ty are exact zeros: the table prints them as the bound they sit under
pm_pin("ch04_fold_rx", float(_fold[0]), "abs:1e-12", "< 1e-12")
pm_pin("ch04_fold_ty", float(_fold[4]), "abs:1e-12", "< 1e-12")
pm_transcript("ch04_cond", _cond + "\n" + _segline + "\n\ndwdx column norms (rms over all rows, each field's mean removed; per rad for R, per m for T):\n" + _ntxt)
assert _cn6[0][2] < 1e-6                            # the center segment's clocking is at the floor: printed as its bound
pm_pin("ch04_seg1_rz", float(_cn6[0][2]), "abs:1e-6", "< 1e-6")
for _nm, _v in (("seg2_tz", _cn6[1][5]), ("seg1_tz", _cn6[0][5]), ("seg2_rx", _cn6[1][0]), ("seg2_rz", _cn6[1][2]),
                ("seg2_tx", _cn6[1][3])):
    pm_pin("ch04_" + _nm, float(_v), "sig5", "%.3g" % _v)
# the hand check of a segment's piston: twice the motion, on one seventh of the rays
_hand = 2.0 * math.sqrt(1.0 / 7.0 * 6.0 / 7.0)
pm_pin("ch04_hand_tz", _hand, "sig5", "%.2f" % _hand)

# ---------------------------------------------------------------------------------------------------
# (c) two figures drawn from the returned arrays
# ---------------------------------------------------------------------------------------------------
fig = Figure(figsize=(6.4, 4.0), dpi=150)
ax = fig.add_subplot(111)
for ch, lab, col in (("dwdx", "dwdx (rigid body)", "C0"), ("dwdz", "dwdz (figure modes)", "C1"),
                     ("dwdgrid", "dwdgrid (grid influence)", "C2")):
    s = SV[ch] / SV[ch][0]
    s = np.where(s > 1e-18, s, np.nan)           # the two numerical zeros of dwdx are off the chart
    ax.semilogy(np.arange(1, len(s) + 1), s, "o-", ms=3, lw=0.8, label=lab, color=col)
ax.set_xlabel("singular value number")
ax.set_ylabel("singular value / largest (unitless)")
ax.set_ylim(1e-8, 2)
ax.grid(True, alpha=0.3)
ax.legend(loc="lower left", fontsize=8)
fig.tight_layout()
pm_figure("ch04_svspec", png_of(fig, "ch04_svspec"))

fig = Figure(figsize=(6.4, 5.4), dpi=150)
ax = fig.add_subplot(111)
Z = np.where(_cn6 > 1e-12, np.log10(np.where(_cn6 > 1e-12, _cn6, 1.0)), np.nan)
cmap = matplotlib.colormaps["viridis"].copy()
cmap.set_bad("white")
im = ax.imshow(Z, aspect="auto", cmap=cmap, origin="upper")
ax.set_xticks(range(6))
ax.set_xticklabels(["Rx", "Ry", "Rz", "Tx", "Ty", "Tz"])
ax.set_yticks(range(len(_bodies)))
ax.set_yticklabels([f"{_e} {_names[_e]}" for _e in _bodies], fontsize=8)
ax.set_xlabel("degree of freedom (R: rotation, T: translation)")
ax.set_ylabel("element")
cb = fig.colorbar(im, ax=ax)
cb.set_label("log10 of the column norm (m of wavefront per rad or per m)")
fig.tight_layout()
pm_figure("ch04_dwdx_norms", png_of(fig, "ch04_dwdx_norms"))

# ---------------------------------------------------------------------------------------------------
# (d) how the run compares with MATLAB's record of the same stage at the same size
# ---------------------------------------------------------------------------------------------------
M = scipy.io.loadmat(str(CHAIN / "s4_ref.mat"), squeeze_me=True)
_cmp_rows = [f"{'Jacobian':9s} {'rows x cols':>12s} {'largest element':>16s} {'largest difference / largest element':>37s}"]
_rel = {}
for ch, key, jn in (("dwdx", "ox", "dwdxall"), ("dwdz", "oz", "dwdzall"), ("dwdgrid", "og", "dwdgall")):
    R = np.asarray(M[f"{key}_{jn}"], float)
    P = np.asarray(out[ch + "_J"], float)
    assert P.shape == R.shape
    assert np.array_equal(out[ch + "_i"], M[f"{key}_indxall_i"]) and np.array_equal(out[ch + "_j"], M[f"{key}_indxall_j"])
    assert [str(x) for x in out[ch + "_names"]] == [str(x) for x in np.atleast_1d(M[f"{key}_channel_names"])]
    mx = float(np.abs(R).max())
    d = float(np.abs(P - R).max())
    _rel[ch] = d / mx
    _cmp_rows.append(f"{ch:9s} {'%dx%d' % P.shape:>12s} {mx:16.4f} {d / mx:37.2e}")
_bounds = {"dwdx": 3e-5, "dwdz": 6e-8, "dwdgrid": 7e-8}     # the package's tests' bounds off the machine that made the record
_cmp = "\n".join(_cmp_rows)
for _i, ch in enumerate(CH):
    _cmp = pm_zero(f"ch04_cmp_{ch}", _cmp, r"(?m)^%s\s+\S+\s+\S+\s+(\S+)$" % ch, _bounds[ch])
pm_transcript("ch04_cmp", _cmp)
for ch in CH:
    pm_pin(f"ch04_cmp_{ch}_bound", _bounds[ch], "sig5", "%g" % _bounds[ch])
for ch, key, jn in (("dwdx", "ox", "dwdxall"), ("dwdz", "oz", "dwdzall"), ("dwdgrid", "og", "dwdgall")):
    _mx = float(np.abs(np.asarray(M[f"{key}_{jn}"], float)).max())
    pm_pin(f"ch04_cmp_{ch}_max", _mx, "sig5", "%.4g" % _mx)
_after = {p.name: p.stat().st_mtime_ns for p in CHAIN.iterdir()}
assert _after == _before, "a run changed the record's folder"
