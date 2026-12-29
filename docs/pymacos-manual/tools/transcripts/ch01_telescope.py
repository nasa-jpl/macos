"""Driver of SECTION 1 (src/01_telescope.md): the design of the e2e telescope, then its analysis, in Python.

The design half runs the Python stage app/pymacos/templates/80_end_to_end/e2e/s1_telescope.py ONCE, in a child
process with its output in the scratch directory, and shows its knobs, its printout, its design report, its three
figures and two comparisons of the deck it wrote (with MATLAB's record of the same stage, and with the deck the
analysis half reads).  The analysis half loads docs/mmacos-manual/examples/s1_telescope.in (the MATLAB manual's
published product, a folded three-mirror telescope) at model size 256 and shows what the interface reads from it: the
layout, the wavefront at the exit pupil, the spot, the image, the wavefront over +-1 arcminute of field, and four
checks (the MATLAB manual's own numbers for the same file, its design report's field rings, the focal
length measured by moving the field, the lost rays).  Run by tools/regen_pymacos_transcripts.py in a scratch directory; never by hand.
"""
import os
import re
import sys
from pathlib import Path

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
import matplotlib

import subprocess

from pmlib import (_block, _tree, pm_design_root, pm_figure, pm_listing, pm_pin, pm_repo, pm_scrub, pm_session,
                   pm_transcript, pm_work, pm_zero)

sys.path.insert(0, os.environ["PYMACOS_SRC"])

# the sessions read the prescription by a path from the repository root: link that root's docs/ into the
# scratch directory (read only)
os.symlink(pm_repo() / "docs", os.path.join(pm_work(), "docs"))

RX = "docs/mmacos-manual/examples/s1_telescope.in"
ARCMIN = np.pi / 180.0 / 60.0


def png_of(fig, name):
    p = os.path.join(pm_work(), name + ".png")
    FigureCanvasAgg(fig)
    fig.savefig(p)
    return p


# ---------------------------------------------------------------------------------------------------
# (0) the design half: the Python stage, run once in a child process
# ---------------------------------------------------------------------------------------------------
STAGE = Path(pm_design_root()) / "templates" / "80_end_to_end" / "e2e"
if not (STAGE / "s1_telescope.py").is_file():
    raise FileNotFoundError("the stage templates/80_end_to_end/e2e/s1_telescope.py is not in the design root")
OUT = Path(pm_work()) / "s1_design"
_before = _tree(STAGE)
_env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONUNBUFFERED="1")
_p = subprocess.run([sys.executable, "-B", str(STAGE / "s1_telescope.py"), "--out", str(OUT)],
                    cwd=pm_work(), env=_env, capture_output=True, text=True)
if _p.returncode != 0:
    raise RuntimeError("the design stage failed (rc %d):\n%s" % (_p.returncode, "\n".join(
        pm_scrub(_p.stdout + _p.stderr, OUT, pm_design_root()).splitlines()[-25:])))
assert _tree(STAGE) == _before, "the run changed the stage's folder"
RAW = pm_scrub(_p.stdout, OUT, pm_design_root())
print(RAW, flush=True)                                  # the whole run, in the driver's log
# the engine prints its own trace summaries to the same stream; the page shows the stage's lines
_ENGINE = re.compile(r"^(\s*OPD:|\s*OPD reference|\s*Compute time|\s*RMS OPD|\s*P-V OPD|\s*Average OPD|\s*A total of|\s*Obscured:|"
                     r"\s*at element|\s*Ignoring fixed)")
LOG = "\n".join(ln for ln in RAW.splitlines() if not _ENGINE.match(ln)) + "\n"
REPORT_D = (OUT / "s1_report.txt").read_text()


def grab(text, pat, name, group=1):
    """Pin the number the run printed, as printed: the rule 'printed' compares it at its printed digits."""
    m = re.search(pat, text)
    assert m, (name, pat)
    tok = m.group(group)
    pm_pin(name, float(tok), "printed", tok)
    return tok


# the knobs: the telescope block of the parameter file, as a listing
_lines = (STAGE / "e2e_params.py").read_text().split("\n")
_blk = [ln.rstrip() for ln in _block(_lines, r"telescope basics \(stage 1\)", r"P\['grid_npts'\]", "e2e_params.py")]
_blk = [ln for ln in _blk if ln.strip()]                  # no blank line
pm_transcript("ch01_d_params", "\n".join(_blk))
_params = "\n".join(_blk)
grab(_params, r"P\['D_m'\] = ([\d.]+)", "ch01_d_D_m")
grab(_params, r"P\['lambda_m'\] = ([\d.]+e-?\d+)", "ch01_d_lambda_m")
grab(_params, r"P\['fov_arcmin'\] = ([\d.]+)", "ch01_d_fov")
grab(_params, r"P\['primary_fnum'\] = ([\d.]+)", "ch01_d_fno1")
grab(_params, r"P\['system_fnum'\] = ([\d.]+)", "ch01_d_fnosys")
grab(_params, r"P\['dl_waves'\] = ([\d.]+)", "ch01_d_dl")

# the printout of steps 1 to 7 (what the stage prints before its design report)
_head = LOG[:LOG.index("[8] design report:")].strip("\n")
pm_transcript("ch01_d_log", _head)
grab(_head, r"EFL=([\d.]+) m", "ch01_d_efl")
grab(_head, r"EFL=[\d.]+ m \(f/([\d.]+)\)", "ch01_d_fno")
_m = re.search(r"R=\[(\S+) (\S+) (\S+)\] m", _head)
assert _m
for _k, _t in zip(("m1", "m2", "m3"), _m.groups()):
    pm_pin(f"ch01_d_R_{_k}", float(_t), "printed", _t)
grab(_head, r"M3 z=\+([\d.]+) m", "ch01_d_m3_z")
grab(_head, r"fold FM at z=\+([\d.]+) m", "ch01_d_fold_z")
assert "no bias fully cleared" in _head                # the prose says the sweep found no candidate that cleared
grab(_head, r"RECOMMENDED bias = ([\d.]+)'", "ch01_d_bias")
_sweep = re.findall(r"^\s+(\d\.\d)\s+(\d\.\d+)\s+no\b", _head, re.M)
assert len(_sweep) == 5, _sweep                         # five biases, none clears
grab(_head, r"@ bias \d+' \(bias point, FP aligned\): 0 -> ([\d.]+) waves", "ch01_d_conic_waves")
_m = re.search(r"K=\[(\S+) (\S+) (\S+)\]\)", _head)
assert _m
for _k, _t in zip(("m1", "m2", "m3"), _m.groups()):
    pm_pin(f"ch01_d_K_{_k}", float(_t), "printed", _t)
grab(_head, r"\[4a\] joint field solve: worst ([\d.]+) ->", "ch01_d_ff_before")
grab(_head, r"\[4a\] joint field solve: worst [\d.]+ -> ([\d.]+) waves", "ch01_d_ff_after")
assert "[4b] M1 null REVERTED" in _head
grab(_head, r"\[4b\] M1 common-mode null: bias point [\d.]+ -> [\d.]+ waves; worst-field ([\d.]+) raw", "ch01_d_worst_raw")
grab(_head, r"M1 central hole: r = ([\d.]+) m", "ch01_d_hole_r")
grab(_head, r"true FP from 5x5 field foci: tilt ([\d.]+) deg", "ch01_d_fp_tilt")
grab(_head, r"defocus removed \+?([\d.]+) mm", "ch01_d_defocus")
grab(_head, r"clearance: (\d)/\d bodies clear", "ch01_d_clear_n")
grab(_head, r"clearance: \d/(\d) bodies clear", "ch01_d_clear_of")
grab(_head, r"standalone reload: (\d+) elts", "ch01_d_reload_elts")
grab(_head, r"standalone reload: \d+ elts, (\d+)/\d+ rays pass", "ch01_d_reload_pass")
grab(_head, r"standalone reload: \d+ elts, \d+/(\d+) rays pass", "ch01_d_reload_of")

# the design report
pm_transcript("ch01_d_report", REPORT_D.strip("\n"))
grab(REPORT_D, r"1\.00' ring\s+([\d.]+)", "ch01_d_ring1_raw")
grab(REPORT_D, r"1\.00' ring\s+[\d.]+\s+([\d.]+)", "ch01_d_ring1_pv")
grab(REPORT_D, r"1\.00' ring\s+[\d.]+\s+[\d.]+\s+[\d.]+\s+[\d.]+\s+([\d.]+)", "ch01_d_ring1_strehl")
grab(REPORT_D, r"2\.00' ring\s+([\d.]+)", "ch01_d_ring2_raw")
grab(REPORT_D, r"live EFL ([\d.]+) m", "ch01_d_live_efl")
grab(REPORT_D, r"train length ([\d.]+) m", "ch01_d_train")

for _png, _name in (("s1_views.png", "ch01_d_views"), ("s1_wfe_field.png", "ch01_d_wfe_field"),
                    ("s1_fpmap.png", "ch01_d_fpmap")):
    pm_figure(_name, OUT / _png)

# how the Python design compares: the deck the stage wrote, against MATLAB's record of the stage and against the
# deck the analysis half reads
RECORD = pm_repo() / "app/pymacos/tests/design/ref/e2e/templates/s1_telescope/s1_telescope.in"
PUBLISHED = pm_repo() / "docs/mmacos-manual/examples/s1_telescope.in"


def mirrors(path):
    """{name: (KrElt, KcElt)} of the three powered mirrors of a deck."""
    out = {}
    for blk in Path(path).read_text().split("iElt=")[1:]:
        mn = re.search(r"EltName=\s*(\S+)", blk)
        nm = mn.group(1) if mn else None
        if nm in ("M1", "M2", "M3"):
            out[nm] = (float(re.search(r"KrElt=\s*(\S+)", blk).group(1)),
                       float(re.search(r"KcElt=\s*(\S+)", blk).group(1)))
    assert sorted(out) == ["M1", "M2", "M3"], path
    return out


assert RECORD.read_bytes() == PUBLISHED.read_bytes()    # the page says the published file is MATLAB's record deck
mine, rec, pub = mirrors(OUT / "s1_telescope.in"), mirrors(RECORD), mirrors(PUBLISHED)
rows = [f"{'mirror':8s} {'this run':>12s} {'MATLAB record':>14s}   difference"]
for nm in ("M1", "M2", "M3"):
    rows.append(f"{nm:8s} {mine[nm][1]:12.6f} {rec[nm][1]:14.6f}   diff {abs(mine[nm][1] - rec[nm][1]):.2e}")
rows.append("K is the conic constant of the mirror; the last column is the absolute difference")
pm_transcript("ch01_d_cmp_record", pm_zero("ch01_d_dK_record", "\n".join(rows), r"diff (\S+)", 1e-5))

rows = [f"{'mirror':8s} {'quantity':16s} {'this run':>12s} {'published':>12s}   relative difference"]
for nm in ("M1", "M2", "M3"):
    for lab, k in (("radius R (m)", 0), ("conic constant K", 1)):
        a, b = mine[nm][k], pub[nm][k]
        rows.append(f"{nm:8s} {lab:16s} {a:12.6f} {b:12.6f}   reldiff {abs(a - b) / abs(b):.2e}")
pm_transcript("ch01_d_cmp_pub", pm_zero("ch01_d_rel_pub", "\n".join(rows), r"reldiff (\S+)", 1e-5))

# ---------------------------------------------------------------------------------------------------
# (a) what the file is
# ---------------------------------------------------------------------------------------------------
LOAD = '''\
import numpy as np
import pymacos.macos as macos
macos.init(256)
rx = "docs/mmacos-manual/examples/s1_telescope.in"
n = macos.load(rx)
print(n, "elements; units (base, wave):", macos.sys_units())
names = [line.split("=")[1].strip() for line in open(rx) if line.strip().startswith("EltName")]
for k in range(1, n + 1):                            # the type from the engine, the name from the file
    print(f"  {k}  {macos.elt_info(k)['type']:11s} {names[k - 1]}")
dist, pos, direc, finite, wvl, ape, _, _, _ = macos.src_info()
tilt = np.degrees(np.arctan2(direc[0, 1], direc[0, 2])) * 60
print(f"source distance {dist:g} m, finite source: {finite}")
print(f"wavelength {wvl * 1e9:.1f} nm, aperture {ape:.3f} m, chief ray tilted {tilt:.4f} arcmin")
fo = macos.first_order_properties()
print(f"effective focal length {fo['efl_baseunits']:.4f} m, f/{fo['fno']:.4f}")
print(f"entrance pupil {fo['dpup_m']:.3f} m, lambda/D {fo['lamD_arcsec'] * 1e3:.4f} mas")
'''
ns = pm_session("ch01_load", LOAD)
n = ns["n"]
fo0 = dict(ns["fo"])                      # the first-order properties of the file as loaded
wvl, ape = float(ns["wvl"]), float(ns["ape"])
assert not ns["finite"]                    # the prose calls the source collimated, from src_info
pm_pin("ch01_src_dist", float(ns["dist"]), "sig5", f"{float(ns['dist']):.5g} m")
pm_pin("ch01_nelt", n, "sig5", f"{n:d}")
pm_pin("ch01_wvl_nm", wvl * 1e9, "sig5", f"{wvl * 1e9:.5g} nm")
pm_pin("ch01_ape_m", ape, "sig5", f"{ape:.5g} m")
pm_pin("ch01_tilt_arcmin", ns["tilt"], "sig5", f"{ns['tilt']:.5g} arcminutes")
pm_pin("ch01_efl_m", fo0["efl_baseunits"], "sig5", f"{fo0['efl_baseunits']:.5g} m")
pm_pin("ch01_fno", fo0["fno"], "sig5", f"f/{fo0['fno']:.5g}")
lamD_mas = fo0["lamD_arcsec"] * 1e3
pm_pin("ch01_lamD_mas", lamD_mas, "sig5", f"{lamD_mas:.5g} mas")

# ---------------------------------------------------------------------------------------------------
# (b) layout: the standard views, and a close-up of the optics behind the primary
# ---------------------------------------------------------------------------------------------------
VIEWS = '''\
from pymacos.view import view_std
fig = view_std()
fig.savefig("s1_views.png", dpi=150)
'''
ns = pm_session("ch01_views", VIEWS, ns)
pm_figure("ch01_views", os.path.join(pm_work(), "s1_views.png"))

CLOSE = '''\
from matplotlib.figure import Figure
from pymacos.view import view_rx
fig = Figure(figsize=(7.0, 3.6))
ax = fig.add_subplot(111)
_ = view_rx(elts=(2, 4), view=(0, 0), ax=ax)         # elements 2 to 4, seen along global Y
_ = ax.set(xlim=(-0.7, 2.5), ylim=(-0.5, 0.7),       # then the limits and the ticks, in meters
           xticks=[-0.5, 0.0, 0.5, 1.0, 1.5, 2.0], yticks=[-0.4, -0.2, 0.0, 0.2, 0.4, 0.6],
           xlabel="global X (m)", ylabel="global Z (m)", title="")
ax.tick_params(bottom=True, left=True, labelbottom=True, labelleft=True)
fig.tight_layout()
fig.savefig("s1_closeup.png", dpi=150)
'''
ns = pm_session("ch01_closeup", CLOSE, ns)
pm_figure("ch01_closeup", os.path.join(pm_work(), "s1_closeup.png"))

# ---------------------------------------------------------------------------------------------------
# (c) wavefront at the exit pupil: the house sequence
# ---------------------------------------------------------------------------------------------------
WAVE = '''\
print("OPD reference in force:", macos.opd_ref())
macos.modify()
rms_all, n_rays, n_pts = macos.trace_rays(n)         # to the focal plane
xp = macos.fex()                                     # find the exit pupil
macos.modify()
rms_xp, n_rays, n_pts = macos.trace_rays(n - 1)      # to the exit pupil's element
w = macos.opd()                                      # meters, base units are m
ok = macos.opd_mask()
print(f"trace_rays returned a {n_pts} point grid; the OPD map has shape {w.shape}")
w_nm = w[ok] * 1e9
rms = w_nm.std(ddof=1)                               # N - 1 in the divisor
pv = np.ptp(w_nm)
print(f"{ok.sum()} of {n_rays} rays in the mask")
print(f"rms {rms:.4f} nm = {rms / (wvl * 1e9):.5f} waves at {wvl * 1e9:.0f} nm")
print(f"peak to valley {pv:.4f} nm = {pv / (wvl * 1e9):.5f} waves")
print(f"the engine's own rms for the same trace: {rms_xp * 1e9:.4f} nm")
efl_after = macos.first_order_properties()["efl_baseunits"]
print(f"effective focal length now, after fex: {efl_after:.4f} m (it was {fo['efl_baseunits']:.4f} m)")
'''
ns = pm_session("ch01_wave", WAVE, ns)
macos = ns["macos"]
w_nm, ok = ns["w_nm"], ns["ok"]
rms, pv = float(ns["rms"]), float(ns["pv"])
w_waves = wvl * 1e9
pm_pin("ch01_wf_rms_nm", rms, "sig5", f"{rms:.5g} nm")
pm_pin("ch01_wf_pv_nm", pv, "sig5", f"{pv:.5g} nm")
pm_pin("ch01_wf_rms_waves", rms / w_waves, "sig5", f"{rms / w_waves:.5g} waves")
pm_pin("ch01_wf_pv_waves", pv / w_waves, "sig5", f"{pv / w_waves:.5g} waves")
pm_pin("ch01_wf_nrays", int(ok.sum()), "sig5", f"{int(ok.sum()):d}")
assert float(ns["efl_after"]) == fo0["efl_baseunits"]   # the prose says fex leaves it unchanged
pm_pin("ch01_launched", int(ns["n_rays"]), "sig5", f"{int(ns['n_rays']):d}")
pm_pin("ch01_npts", int(ns["n_pts"]), "sig5", f"{int(ns['n_pts']):d}")
pm_pin("ch01_map_n0", int(ns["w"].shape[0]), "sig5", f"{int(ns['w'].shape[0]):d}")
pm_pin("ch01_map_n1", int(ns["w"].shape[1]), "sig5", f"{int(ns['w'].shape[1]):d}")

wxy = np.ma.masked_array(macos.opd(orient="xy") * 1e9, mask=~macos.opd_mask(orient="xy"))
cmap = matplotlib.colormaps["viridis"].copy()
cmap.set_bad("white")
fig = Figure(figsize=(5.4, 4.6), dpi=150)
ax = fig.add_subplot(111)
im = ax.imshow(wxy, origin="lower", cmap=cmap)
ax.set_xlabel("pupil x (grid index)")
ax.set_ylabel("pupil y (grid index)")
fig.colorbar(im, ax=ax).set_label("OPD (nm)")
fig.tight_layout()
pm_figure("ch01_wfe", png_of(fig, "ch01_wfe"))

# ---------------------------------------------------------------------------------------------------
# (d) spot diagram and (e) image: start again from the file (fex moved the exit pupil's element)
# ---------------------------------------------------------------------------------------------------
SPOT = '''\
n = macos.load(rx)                                   # the file as shipped again
pts, center, shift, csys = macos.spot(n)             # crossings at the focal plane, meters
r_um = np.hypot(*(pts - pts.mean(axis=0)).T) * 1e6   # distance from their centroid, um
spot_rms = np.sqrt(np.mean(r_um ** 2))
airy = 1.22 * wvl * 1e6 * fo["fno"]                  # 1.22 lambda F, um
print(f"{len(pts)} rays; rms spot radius {spot_rms:.4f} um about the centroid")
print(f"Airy radius 1.22 lambda F = {airy:.4f} um (F = {fo['fno']:.4f}, lambda = {wvl * 1e9:.0f} nm)")
'''
ns = pm_session("ch01_spot", SPOT, ns)
spot_rms, airy = float(ns["spot_rms"]), float(ns["airy"])
pm_pin("ch01_spot_rms_um", spot_rms, "sig5", f"{spot_rms:.5g} um")
pm_pin("ch01_airy_um", airy, "sig5", f"{airy:.5g} um")
pts = ns["pts"]
q = (pts - pts.mean(axis=0)) * 1e6
th = np.linspace(0, 2 * np.pi, 361)
fig = Figure(figsize=(8.0, 4.0), dpi=150)
for j, (lim, ttl) in enumerate(((1.25 * airy, "to the scale of the Airy radius"),
                                (1.25 * np.abs(q).max(), "the same rays, enlarged"))):
    ax = fig.add_subplot(1, 2, j + 1)
    ax.plot(q[:, 0], q[:, 1], ".", ms=1.5 if j == 0 else 3.0, color="tab:blue")
    ax.plot(airy * np.cos(th), airy * np.sin(th), "-", color="tab:red", lw=1.0,
            label="Airy radius, 1.22 λF" if j == 0 else None)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    ax.set_xlabel("x about centroid (µm)")
    ax.set_ylabel("y about centroid (µm)")
    ax.set_title(ttl, fontsize=9)
    if j == 0:
        ax.legend(loc="upper right", fontsize=7)
fig.tight_layout()
pm_figure("ch01_spot", png_of(fig, "ch01_spot"))

IMAGE = '''\
psf = macos.intensity(n)                             # the engine's image at the focal plane
dx = macos.dx_at(n) * 1e6                             # its pixel pitch, m to um
peak = [int(i) for i in np.unravel_index(psf.argmax(), psf.shape)]
print(f"{psf.shape[0]} x {psf.shape[1]} pixels, pitch {dx:.4f} um, peak at pixel {peak}")
'''
ns = pm_session("ch01_image", IMAGE, ns)
psf, dx = ns["psf"], float(ns["dx"])
pm_pin("ch01_dx_um", dx, "sig5", f"{dx:.5g} um")
ip = np.unravel_index(psf.argmax(), psf.shape)
half = 64                                           # pixels each side of the peak
sub = psf[ip[0] - half:ip[0] + half + 1, ip[1] - half:ip[1] + half + 1] / psf.max()
ext = half * dx
fig = Figure(figsize=(5.4, 4.6), dpi=150)
ax = fig.add_subplot(111)
im = ax.imshow(np.log10(np.maximum(sub, 1e-4)).T, origin="lower", cmap="inferno", vmin=-4.0, vmax=0.0,
               extent=(-ext - dx / 2, ext + dx / 2, -ext - dx / 2, ext + dx / 2))
ax.set_xlabel("grid axis 1, from the peak (µm)")
ax.set_ylabel("grid axis 2, from the peak (µm)")
fig.colorbar(im, ax=ax).set_label("log10 intensity / peak")
fig.tight_layout()
pm_figure("ch01_image", png_of(fig, "ch01_image"))

# ---------------------------------------------------------------------------------------------------
# (f) the wavefront over +-1 arcminute of field
# ---------------------------------------------------------------------------------------------------
FIELD = """\
def rotate(v, axis, angle):
    axis = np.asarray(axis, float)
    return (v * np.cos(angle) + np.cross(axis, v) * np.sin(angle)
            + axis * (axis @ v) * (1 - np.cos(angle)))

dist, pos0, dir0, _ = macos.src_fov()                # the file's own field point
macos.ray_hist("on")
n_r = macos.trace_rays(n)[1]
on_m1 = macos.ray_pos_hist(n_r)["P"][:, 0, 1]        # where the chief ray meets element 1
macos.ray_hist("off")
lever = np.linalg.norm(on_m1 - pos0)

def set_field(fx, fy):
    \"\"\"Turn the chief ray by fx about y and -fy about x (radians); it still meets element 1 where it did.\"\"\"
    d = rotate(rotate(dir0, [0, 1, 0], fx), [1, 0, 0], -fy)
    macos.src_fov(src_pos=on_m1 - lever * d, src_dir=d, src_dist=dist)

def wfe_nm(fx, fy):
    set_field(fx, fy)
    macos.modify(); macos.trace_rays(n); macos.fex()
    macos.modify(); macos.trace_rays(n - 1)
    w = macos.opd()[macos.opd_mask()] * 1e9
    return w.std(ddof=1), np.ptp(w)                  # rms and peak to valley, the same rays

arcmin = np.pi / 180 / 60
grid = np.linspace(-1.0, 1.0, 5)                     # arcmin, in each field direction
res = np.array([[wfe_nm(fx * arcmin, fy * arcmin) for fx in grid] for fy in grid])
rms_map, pv_map = res[:, :, 0], res[:, :, 1]
for name, m_ in (("rms", rms_map), ("peak to valley", pv_map)):
    print(f"{name} wavefront (nm), rows fy = +1 ... -1 arcmin, columns fx = -1 ... +1 arcmin")
    for row in m_[::-1]:
        print("  " + "  ".join(f"{v:7.3f}" for v in row))
n = macos.load(rx)                                   # back to the file's own field
dist1, pos1, dir1, _ = macos.src_fov()
print("field restored, largest differences:", np.abs(dir1 - dir0).max(), np.abs(pos1 - pos0).max())
"""
ns = pm_session("ch01_field", FIELD, ns)
assert np.abs(ns["dir1"] - ns["dir0"]).max() == 0.0 and np.abs(ns["pos1"] - ns["pos0"]).max() == 0.0
rms_map, pv_map, grid = ns["rms_map"], ns["pv_map"], ns["grid"]
ii = np.unravel_index(rms_map.argmin(), rms_map.shape)
jj = np.unravel_index(rms_map.argmax(), rms_map.shape)
assert ii == (2, 2)                                   # the smallest rms is at the file's own field point
assert jj[0] in (0, 4) and jj[1] in (0, 4)            # the largest is at a corner of the map
pm_pin("ch01_fld_min_nm", float(rms_map[ii]), "sig5", f"{rms_map[ii]:.5g} nm")
pm_pin("ch01_fld_min_pv_nm", float(pv_map[ii]), "sig5", f"{pv_map[ii]:.5g} nm")
pm_pin("ch01_fld_max_nm", float(rms_map[jj]), "sig5", f"{rms_map[jj]:.5g} nm")
pm_pin("ch01_fld_max_pv_nm", float(pv_map[jj]), "sig5", f"{pv_map[jj]:.5g} nm")
pm_pin("ch01_fld_extent", float(grid[-1]), "sig5", f"{grid[-1]:.2g}")
pm_pin("ch01_fld_npts", int(rms_map.size), "sig5", f"{rms_map.size:d}")

step = grid[1] - grid[0]
fig = Figure(figsize=(10.4, 4.6), dpi=150)
for q, (m_, ttl, lab) in enumerate(((rms_map, "rms", "rms wavefront (nm)"),
                                    (pv_map, "peak to valley", "peak-to-valley wavefront (nm)"))):
    ax = fig.add_subplot(1, 2, q + 1)
    im = ax.imshow(m_, origin="lower", cmap="viridis",
                   extent=(grid[0] - step / 2, grid[-1] + step / 2, grid[0] - step / 2, grid[-1] + step / 2))
    vmid = 0.5 * (m_.min() + m_.max())
    for a, fy in enumerate(grid):
        for b, fx in enumerate(grid):
            v = m_[a, b]
            ax.text(fx, fy, f"{v:.1f}", ha="center", va="center", fontsize=8,
                    color="white" if v < vmid else "black")
    ax.set_xticks(grid)
    ax.set_yticks(grid)
    ax.set_title(ttl, fontsize=9)
    ax.set_xlabel("field fx about the file's field point (arcmin)")
    ax.set_ylabel("field fy about the file's field point (arcmin)")
    fig.colorbar(im, ax=ax).set_label(lab)
fig.tight_layout()
pm_figure("ch01_wfe_field", png_of(fig, "ch01_wfe_field"))

# ---------------------------------------------------------------------------------------------------
# (g) checks
# ---------------------------------------------------------------------------------------------------
REPORT = pm_repo() / "docs/mmacos-manual/src/transcripts/ch01_report.md"
report = REPORT.read_text()

# 1. the MATLAB manual's numbers for this file (its reload check, and its design value of the hole radius)
mm = {}
for line in (pm_repo() / "docs/mmacos-manual/tools/pins/ch01_telescope.tsv").read_text().splitlines():
    if line and not line.startswith("#"):
        f = line.split("\t")
        mm[f[0]] = float(f[1])

LOST = """\
macos.modify()
_, n_rays, _ = macos.trace_rays(n)                   # the full trace
rs = macos.ray_status(n_rays)
print(f"{n_rays} rays launched, {rs['n_ok']} reach the focal plane, {rs['n_lost']} are lost")
print(f"  obscured {rs['n_obscured']}, missed {rs['n_miss']}, bracket {rs['n_bracket']}, "
      f"max iterations {rs['n_max_iter']}, undefined {rs['n_undef']}")
elts, counts = np.unique(rs["fail_elt"][rs["status"] != 0], return_counts=True)
for e, c in zip(elts, counts):
    print(f"  lost at element {e} ({macos.elt_info(int(e))['type']}): {c} rays")
ob = macos.elt_obs(1)
hole = ob["vec"][0, 0]
print(f"element 1 declares {ob['n']} obscuration, type code {int(ob['type'][0])}, first ObsVec entry {hole:.4f} m")
"""
ns = pm_session("ch01_lost", LOST, ns)
rs = ns["rs"]
n_ok, n_lost, n_launched = int(rs["n_ok"]), int(rs["n_lost"]), int(ns["n_rays"])
lost_el = ns["elts"]
lost_ct = ns["counts"]
# the prose says all lost rays stop at one element: the driver refuses to build otherwise
assert len(lost_el) == 1 and int(lost_ct[0]) == n_lost and rs["n_obscured"] == n_lost, (lost_el, lost_ct)
assert int(ns["ob"]["n"]) == 1
hole = float(ns["hole"])
pm_pin("ch01_ok", n_ok, "sig5", f"{n_ok:d}")
pm_pin("ch01_lost", n_lost, "sig5", f"{n_lost:d}")
pm_pin("ch01_lost_elt", int(lost_el[0]), "sig5", f"{int(lost_el[0]):d}")
pm_pin("ch01_obs_type", int(ns["ob"]["type"][0]), "sig5", f"{int(ns['ob']['type'][0]):d}")
pm_pin("ch01_hole_r_m", hole, "sig5", f"{hole:.5g} m")

pairs = [("effective focal length (m)", "ch01_efl_m", fo0["efl_baseunits"]),
         ("f-number", "ch01_fno", fo0["fno"]),
         ("lambda/D (mas)", "ch01_lamD_mas", lamD_mas),          # the engine's own lamD_arcsec, as MATLAB reads it
         ("rays launched (count trace_rays returns)", "ch01_rays", float(n_launched)),
         ("rays reaching the focal plane (n_ok)", "ch01_rays_pass", float(n_ok)),
         ("hole radius (m): MATLAB design value, here first ObsVec entry", "ch01_hole_r_m", hole)]
rels = []
rows = [f"{'quantity':62s} {'MATLAB manual':>14s} {'pymacos':>14s}"]
for label, key, py in pairs:
    rels.append(abs(py - mm[key]) / abs(mm[key]))
    rows.append(f"{label:62s} {mm[key]:14.6f} {py:14.6f}")
assert np.isfinite(rels).all()
rows.append(f"largest relative difference, six rows: {np.max(rels):.3e}")
# the bound is 1e-9; pm_zero raises, and the driver writes nothing, if a row exceeds it
pm_transcript("ch01_matlab", pm_zero("ch01_agree_rel", "\n".join(rows), r"six rows: (\S+)", 1e-9))

# 1a. the MATLAB manual's wavefront at the exit pupil (its Section 1 pins, printed to 0.001 nm)
mm_shown = {}
for line in (pm_repo() / "docs/mmacos-manual/tools/pins/ch01_telescope.tsv").read_text().splitlines():
    if line and not line.startswith("#"):
        f = line.split("\t")
        mm_shown[f[0]] = f[3]
rows = [f"{'wavefront at the exit pupil':30s} {'MATLAB manual':>14s} {'pymacos':>10s} {'difference':>11s}"]
for label, key, mine in (("rms (nm)", "ch01_wavefront_rms_nm", float(w_nm.std(ddof=1))),
                         ("peak to valley (nm)", "ch01_wavefront_pv_nm", float(np.ptp(w_nm)))):
    printed = mm_shown[key]
    unit_nm = 10.0 ** -len(printed.split(".")[1])
    d = mine - float(printed)
    rows.append(f"{label:30s} {printed:>14s} {mine:10.4f} {d:11.4f}")
    # within one unit of the MATLAB manual's last printed digit
    assert abs(d) <= unit_nm * (1 + 1e-9), (label, printed, mine)
n_mm = int(mm_shown["ch01_wavefront_nrays"])
rows.append(f"{'rays in the mask':30s} {n_mm:14d} {int(w_nm.size):10d} {int(w_nm.size) - n_mm:11d}")
assert int(w_nm.size) == n_mm, (w_nm.size, n_mm)
pm_transcript("ch01_wave_ml", "\n".join(rows))
pm_pin("ch01_wave_ml_unit_nm", unit_nm, "sig5", f"{unit_nm:g} nm")

# 1b. the MATLAB design report's field rings (raw column, waves) against this run's map
ring_src = (pm_repo() / "app/mmacos/src/+macos/+design/field_ring.m").read_text()


def ring_default(name):
    m = re.search(rf"opts\.{name}\s+\(1,1\) double \{{[^}}]*\}}\s*=\s*([0-9.]+)", ring_src)
    assert m, name
    return float(m.group(1))


ml_n, ml_inner_n, ml_inner = ring_default("n"), ring_default("n_inner"), ring_default("inner")
pm_pin("ch01_ml_ring_n", ml_n, "sig5", f"{int(ml_n):d}")
pm_pin("ch01_ml_inner_n", ml_inner_n, "sig5", f"{int(ml_inner_n):d}")
pm_pin("ch01_ml_inner_frac", ml_inner, "sig5", f"{ml_inner:g}")

fxx, fyy = np.meshgrid(grid, grid)
radius = np.hypot(fxx, fyy)
w_nm_ = wvl * 1e9
# the report's field table: a row's first two numbers are the columns headed 'raw' and 'PV'
assert re.search(r"\|\s+field\s+raw\s+PV\s", report), "the MATLAB report's field table no longer begins: raw, PV"
rows = [f"{'field radius':>12s} {'points':>7s} {'MATLAB raw':>11s} {'pymacos':>9s} {'difference':>11s} "
        f"{'MATLAB PV':>10s} {'pymacos':>9s} {'difference':>11s}",
        f"{'(arcmin)':>12s} {'here':>7s} {'(waves)':>11s} {'':>9s} {'':>11s} {'(waves)':>10s}"]
unit = None
npts_ring = []
for label, r in (("center", 0.0), ("0.50' ring", 0.5), ("1.00' ring", 1.0)):
    # raw rms, then its peak to valley at the same point; further columns follow (-tilt, PV, Strehl)
    m = re.search(rf"^\s*{re.escape(label)}\s+(\d+\.(\d+))\s+(\d+\.\d+)(?:\s+\S+)+\s*$", report, re.M)
    assert m, label
    printed, dec, printed_pv = float(m.group(1)), len(m.group(2)), float(m.group(3))
    unit = 10.0 ** -dec
    sel = np.isclose(radius, r, atol=1e-9)
    worst = np.argmax(np.where(sel, rms_map, -np.inf))           # this run's worst point on the ring, by rms
    mine = float(rms_map.flat[worst]) / w_nm_
    mine_pv = float(pv_map.flat[worst]) / w_nm_                  # the peak to valley at that same point
    npts_ring.append(int(sel.sum()))
    d, d_pv = mine - printed, mine_pv - printed_pv
    rows.append(f"{r:12.2f} {int(sel.sum()):7d} {printed:11.3f} {mine:9.4f} {d:11.4f} "
                f"{printed_pv:10.3f} {mine_pv:9.4f} {d_pv:11.4f}")
    # each within one unit of the report's last printed digit
    assert abs(d) <= unit * (1 + 1e-9), (label, printed, mine)
    assert abs(d_pv) <= unit * (1 + 1e-9), (label, printed_pv, mine_pv)
pm_transcript("ch01_rings", "\n".join(rows))
pm_pin("ch01_ml_unit_waves", unit, "sig5", f"{unit:g} waves")
pm_pin("ch01_ring_pts", npts_ring[1], "sig5", f"{npts_ring[1]:d}")
assert npts_ring[1] == npts_ring[2]

# 2. the focal length, measured by moving the field
PLATE = """\
def chief_at_focal_plane(fx, fy):
    set_field(fx, fy)                                 # the function of the field listing
    macos.ray_hist("on")
    macos.modify()
    macos.trace_rays(n)
    hist = macos.ray_pos_hist(n_r)
    macos.ray_hist("off")
    assert hist["ok"][0, n]                           # ray 1 reaches the focal plane
    return hist["P"][:, 0, n]

delta = 0.1 * arcmin
efl_x = np.linalg.norm(chief_at_focal_plane(delta, 0) - chief_at_focal_plane(-delta, 0)) / (2 * delta)
efl_y = np.linalg.norm(chief_at_focal_plane(0, delta) - chief_at_focal_plane(0, -delta)) / (2 * delta)
n = macos.load(rx)                                   # back to the file's own field
print("image displacement per radian of field, +-0.1 arcmin about the field point:")
print(f"  fx direction {efl_x:.4f} m, fy direction {efl_y:.4f} m")
print(f"  engine first-order EFL {fo['efl_baseunits']:.4f} m")
print(f"  ratios {efl_x / fo['efl_baseunits']:.5f}, {efl_y / fo['efl_baseunits']:.5f}")
"""
ns = pm_session("ch01_plate", PLATE, ns)
ex, ey = float(ns["efl_x"]), float(ns["efl_y"])
pm_pin("ch01_plate_x_m", ex, "sig5", f"{ex:.5g} m")
pm_pin("ch01_plate_y_m", ey, "sig5", f"{ey:.5g} m")
pm_pin("ch01_plate_x_ratio", ex / fo0["efl_baseunits"], "sig5", f"{ex / fo0['efl_baseunits']:.5g}")
pm_pin("ch01_plate_y_ratio", ey / fo0["efl_baseunits"], "sig5", f"{ey / fo0['efl_baseunits']:.5g}")
pm_pin("ch01_plate_delta_arcmin", float(ns["delta"]) / float(ns["arcmin"]), "sig5",
       f"{float(ns['delta']) / float(ns['arcmin']):.5g}")
mp = re.search(r"plate-scale EFL at the field point (\d+\.\d+) m \(system EFL (\d+\.\d+) m\)", report)
assert mp
ml_plate, ml_sys = float(mp.group(1)), float(mp.group(2))
pm_pin("ch01_ml_plate_m", ml_plate, "sig5", f"{ml_plate:.5g} m")
pm_pin("ch01_ml_sys_m", ml_sys, "sig5", f"{ml_sys:.5g} m")
order = lambda a, b: "shorter" if a < b else "longer"
pm_transcript("ch01_plate_ml", "\n".join([
    f"MATLAB design report: plate-scale EFL at the field point {ml_plate:.2f} m, system EFL {ml_sys:.2f} m",
    f"  the plate-scale length is {order(ml_plate, ml_sys)} than the system length",
    f"this run: fx direction {ex:.4f} m, fy direction {ey:.4f} m, first-order {fo0['efl_baseunits']:.4f} m",
    f"  fx is {order(ex, fo0['efl_baseunits'])}, fy is {order(ey, fo0['efl_baseunits'])} than the first-order length"]))
PLATE_ORDER = (order(ml_plate, ml_sys), order(ex, fo0["efl_baseunits"]), order(ey, fo0["efl_baseunits"]))
assert PLATE_ORDER == ("shorter",) * 3        # the prose says all three plate-scale lengths are the shorter
