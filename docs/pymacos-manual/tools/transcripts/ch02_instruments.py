"""Driver of SECTION 2 (src/02_instruments.md): the imaging relay behind the Section 1 telescope, in Python.

The driver runs the Python stage 1 (templates/80_end_to_end/e2e/s1_telescope.py) and then stage 2
(s2_instrument.py, started from the JSON file stage 1 wrote), each ONCE, in a child process with its output in the
scratch directory.  It shows the instrument block of the parameter file, the printout of stage 2 up to its design
report, the report, the stage's three figures, how the run compares with MATLAB's record of the same stage, and one
independent check: the deck the stage saved, loaded alone through pymacos.macos, traced, with the wavefront read at
the exit pupil and compared with the report's centre row.  The part of the section on the bench on its own has no
code here: it reuses the transcripts and pins of page 222 (p2_bench_layout).
Run by tools/regen_pymacos_transcripts.py in a scratch directory; never by hand.
"""
import math
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

from pmlib import (_block, _tree, pm_design_root, pm_figure, pm_pin, pm_repo, pm_scrub, pm_session, pm_transcript,
                   pm_work, pm_zero)

sys.path.insert(0, os.environ["PYMACOS_SRC"])

# ---------------------------------------------------------------------------------------------------
# (0) the two stages, run once each in child processes (this is the only part that needs the engine and time)
# ---------------------------------------------------------------------------------------------------
STAGE = Path(pm_design_root()) / "templates" / "80_end_to_end" / "e2e"
for _s in ("s1_telescope.py", "s2_instrument.py", "e2e_params.py"):
    if not (STAGE / _s).is_file():
        raise FileNotFoundError(f"the stage templates/80_end_to_end/e2e/{_s} is not in the design root")
OUT1 = Path(pm_work()) / "DIR1"                         # the folders read DIR1 and DIR2, as the run lines name them
OUT2 = Path(pm_work()) / "DIR2"
_before = _tree(STAGE)
_env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONUNBUFFERED="1")


def run_stage(args, out, what):
    p = subprocess.run([sys.executable, "-B"] + args, cwd=pm_work(), env=_env, capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError("%s failed (rc %d):\n%s" % (what, p.returncode, "\n".join(
            pm_scrub(p.stdout + p.stderr, out, pm_design_root()).splitlines()[-25:])))
    return pm_scrub(p.stdout, out, pm_design_root())


RAW1 = run_stage([str(STAGE / "s1_telescope.py"), "--out", str(OUT1)], OUT1, "stage 1")
RAW2 = run_stage([str(STAGE / "s2_instrument.py"), "--s1", str(OUT1 / "s1_telescope.json"), "--out", str(OUT2)],
                 OUT2, "stage 2")
assert _tree(STAGE) == _before, "a run changed the stages' folder"
# ---------------------------------------------------------------------------------------------------
# (end of the part that runs the stages: below, OUT2, RAW2 and the files of OUT2 are all it uses)
# ---------------------------------------------------------------------------------------------------
print(RAW1, flush=True)                                 # both runs, in the driver's log
print(RAW2, flush=True)

# the engine prints its own trace summaries to the same stream; the page shows the stage's lines
_ENGINE = re.compile(r"^(\s*OPD:|\s*OPD reference|\s*Compute time|\s*RMS OPD|\s*P-V OPD|\s*Average OPD|\s*A total of|"
                     r"\s*Obscured:|\s*at element|\s*Ignoring fixed|\s*Old Vpt|\s*New Vpt)|\dD[+-]\d\d")
STAGE_LINES = [ln.rstrip() for ln in RAW2.splitlines() if not _ENGINE.search(ln)]
LOG = "\n".join(STAGE_LINES) + "\n"
REPORT = (OUT2 / "s2_report.txt").read_text()
PARAMS_FILE = STAGE / "e2e_params.py"


def grab(text, pat, name, group=1):
    """Pin the number the run printed, as printed: the rule 'printed' compares it at its printed digits."""
    m = re.search(pat, text, re.M)
    assert m, (name, pat)
    tok = m.group(group)
    pm_pin(name, float(tok), "printed", tok)
    return tok


def grab_all(text, pat, name, groups=(1,)):
    """Pin each match of PAT (a pass of the field-center search, a ring) under NAME_<k>; returns the matches."""
    ms = list(re.finditer(pat, text, re.M))
    for k, m in enumerate(ms, 1):
        for g in groups:
            tok = m.group(g)
            pm_pin(f"{name}_{k}" if len(groups) == 1 else f"{name}{g}_{k}", float(tok), "printed", tok)
    return ms


# ---------------------------------------------------------------------------------------------------
# (a) the knobs: the instrument block of the parameter file
# ---------------------------------------------------------------------------------------------------
_lines = PARAMS_FILE.read_text().split("\n")
_blk = [ln.rstrip() for ln in _block(_lines, r"P\['inst'\] = \{", r"^    \}\s*$", "e2e_params.py")]
_blk = [ln for ln in _blk if ln.strip()]                  # no blank line
_params = "\n".join(_blk)
pm_transcript("ch02_i_params", _params)
assert "'type': 'offner'" in _params and "'field_center': 'auto'" in _params
grab(_params, r"'offner_R': ([\d.]+)", "ch02_i_offner_R")
grab(_params, r"'offner_h': ([\d.]+)", "ch02_i_offner_h")
grab(_params, r"'fov_arcmin': ([\d.]+)", "ch02_i_fov")
grab(_params, r"'field_center_thresh': ([\d.]+)", "ch02_i_thresh")
grab(_params, r"'map_fov_arcmin': ([\d.]+)", "ch02_i_map_fov")
grab(_params, r"'map_n': ([\d.]+)", "ch02_i_map_n")
grab(_params, r"'field_dy_arcmin': ([-\d.]+)", "ch02_i_dy0")
grab(_params, r"'dpast_m': ([\d.]+)", "ch02_i_dpast")
_all_params = PARAMS_FILE.read_text()
grab(_all_params, r"P\['dl_waves'\] = ([\d.]+)", "ch02_i_dl")
grab(_all_params, r"P\['lambda_m'\] = ([\d.]+e-?\d+|[\d.]+)", "ch02_i_lambda_m")

# ---------------------------------------------------------------------------------------------------
# (b) the printout of the steps before the design report
# ---------------------------------------------------------------------------------------------------
_cut = LOG.index("[8] design report:")
_head = "\n".join(ln for ln in LOG[:_cut].strip("\n").splitlines() if "<out>" not in ln)
# the chain line "[7] saved:" names files in the run's folder; the page drops the two path lines and keeps the rest
pm_transcript("ch02_i_log", _head)

grab(_head, r"field \+-([\d.]+)' -> \+-[\d.]+'", "ch02_i_fov1")
grab(_head, r"field \+-[\d.]+' -> \+-([\d.]+)'", "ch02_i_fov2")
grab(_head, r"field center: s1 bias ([\d.]+)'", "ch02_i_s1bias")
grab(_head, r"field center: s1 bias [\d.]+' ([+-][\d.]+)' shift", "ch02_i_shift")
grab(_head, r"shift -> ([\d.]+)'", "ch02_i_bias_start")
grab(_head, r"M3->M4 = ([\d.]+) m", "ch02_i_m3m4")
_npass = 1 + len(re.findall(r"^==== field-center pass", _head, re.M))
pm_pin("ch02_i_npass", _npass, "sig5", f"{_npass:d}")
_chain = re.findall(r"^\s+(\S+)\s+(Reflector|FocalPlane)\s+Vpt=", _head, re.M)
pm_pin("ch02_i_nchain", len(_chain), "sig5", f"{len(_chain):d}")
# per pass: the baseline over the field, the joint solve, the final of the polish, the map of the good region
grab_all(_head, r"\[2\] baseline over \+-[\d.]+': worst ([\d.]+) raw / [\d.]+ -tilt waves", "ch02_i_base_raw")
grab_all(_head, r"\[3\] Offner relay held \(concentric spheres by design\): bias point ([\d.]+) waves", "ch02_i_bias_pt")
grab_all(_head, r"\[4a\] joint field solve \(elts \[[\d ]+\]\): worst ([\d.]+) ->", "ch02_i_ff_before")
grab_all(_head, r"\[4a\] joint field solve \(elts \[[\d ]+\]\): worst [\d.]+ -> ([\d.]+) waves", "ch02_i_ff_after")
grab_all(_head, r"\[4d\] M1 common mode .* final \+-[\d.]+'': ([\d.]+) raw / [\d.]+ -tilt", "ch02_i_fin_raw")
grab_all(_head, r"\[4d\] M1 common mode .* final \+-[\d.]+'': [\d.]+ raw / ([\d.]+) -tilt", "ch02_i_fin_tilt")
_g = re.findall(r"^\s+raw:\s+(\d+)/(\d+) pts, centroid \[([+-][\d.]+) ([+-][\d.]+)\]'", _head, re.M)
for _k, _t in enumerate(_g, 1):
    pm_pin(f"ch02_i_g_raw_pts_{_k}", float(_t[0]), "printed", _t[0])
    pm_pin(f"ch02_i_g_raw_dy_{_k}", float(_t[3]), "printed", _t[3])
if _g:
    pm_pin("ch02_i_g_total", float(_g[0][1]), "printed", _g[0][1])
_gt = re.findall(r"^\s+-tilt:\s+(\d+)/\d+ pts, centroid \[([+-][\d.]+) ([+-][\d.]+)\]'", _head, re.M)
for _k, _t in enumerate(_gt, 1):
    pm_pin(f"ch02_i_g_tilt_pts_{_k}", float(_t[0]), "printed", _t[0])
    pm_pin(f"ch02_i_g_tilt_dy_{_k}", float(_t[2]), "printed", _t[2])
grab_all(_head, r"centroid ([+-][\d.]+)' off the chief", "ch02_i_off")
grab_all(_head, r"chief re-pointed ([+-][\d.]+)' -> bias [\d.]+'", "ch02_i_repoint")
grab_all(_head, r"chief re-pointed [+-][\d.]+' -> bias ([\d.]+)'", "ch02_i_rebias")
grab_all(_head, r"chief within ([\d.]+)' of the sweet-spot centroid", "ch02_i_within")
# the distortion step of each pass
_dist = re.findall(r"\[4e\] distortion ([\d.]+) um already below the (\d+) um bar -- M4 corrector stands down", _head)
for _k, _t in enumerate(_dist, 1):
    pm_pin(f"ch02_i_dist_{_k}", float(_t[0]), "printed", _t[0])
if _dist:
    pm_pin("ch02_i_dist_bar", float(_dist[0][1]), "printed", _dist[0][1])
pm_pin("ch02_i_dist_stand", len(_dist), "sig5", f"{len(_dist):d}")
_n_dsolve = len(re.findall(r"\[4e\] M4 distortion solve", _head))
pm_pin("ch02_i_dist_solve", _n_dsolve, "sig5", f"{_n_dsolve:d}")
# the detector placement and the closing polish
_m = re.search(r"\[4h\] detector placed, closing polish on it \(M4, then elts \[([\d ]+)\]\): worst ([\d.]+) -> ([\d.]+) "
               r"-tilt waves \(([\d.]+) raw\) -> (\S+)", _head)
assert _m, "the [4h] line"
for _k, _v in (("before", _m.group(2)), ("tilt", _m.group(3)), ("raw", _m.group(4))):
    pm_pin(f"ch02_i_det_{_k}", float(_v), "printed", _v)
_scan = re.findall(r"^\s+([+-]\d\.\d\d)\s+(\d\.\d+)\s+(\d\.\d+)(\s+<-- best)?\s*$", _head, re.M)
pm_pin("ch02_i_scan_n", len(_scan), "sig5", f"{len(_scan):d}")
for _t in _scan:
    if _t[3]:
        pm_pin("ch02_i_scan_best", float(_t[0]), "printed", _t[0])
        pm_pin("ch02_i_scan_best_tilt", float(_t[2]), "printed", _t[2])
if _scan:
    pm_pin("ch02_i_scan_step", round(abs(float(_scan[0][0]) - float(_scan[1][0])), 6), "sig5",
           f"{abs(float(_scan[0][0]) - float(_scan[1][0])):.2f}")
grab(_head, r"\[5\] M1 hole r = ([\d.]+) m", "ch02_i_hole_r")
grab(_head, r"true FP: tilt ([\d.]+) deg", "ch02_i_fp_tilt")
grab(_head, r"sag ([+-][\d.]+)\.\.[+-][\d.]+ um", "ch02_i_sag_lo")
grab(_head, r"sag [+-][\d.]+\.\.([+-][\d.]+) um", "ch02_i_sag_hi")
grab(_head, r"clearance: (\d+)/\d+ bodies clear", "ch02_i_clear_n")
grab(_head, r"clearance: \d+/(\d+) bodies clear", "ch02_i_clear_of")
grab(_head, r"standalone reload: (\d+) elts", "ch02_i_reload_elts")
grab(_head, r"standalone reload: \d+ elts, (\d+)/\d+ rays pass", "ch02_i_reload_pass")
grab(_head, r"standalone reload: \d+ elts, \d+/(\d+) rays pass", "ch02_i_reload_of")
# the jacobian lines: the ranks and the numbers of rows of the solves, counted for the comparison below
_n_solve = len(re.findall(r"^\[jacobian\] pass 1:", _head, re.M))
pm_pin("ch02_i_nsolve", _n_solve, "sig5", f"{_n_solve:d}")
_jrows = re.findall(r"(\d+) rows x \d+ dofs", _head)
pm_pin("ch02_i_jac_rows", float(_jrows[0]), "printed", _jrows[0])

# ---------------------------------------------------------------------------------------------------
# (c) the design report
# ---------------------------------------------------------------------------------------------------
pm_transcript("ch02_i_report", REPORT.strip("\n"))
_rings = re.findall(r"^\s+(center|\d\.\d\d' ring)\s+(\d\.\d+)\s+(\d\.\d+)\s+(\d\.\d+)\s+(\d\.\d+)\s+(\d\.\d+)\s*$", REPORT,
                    re.M)
assert len(_rings) == 5, _rings                      # the centre and four rings
for _k, _t in enumerate(_rings):
    for _col, _nm in zip(_t[1:], ("raw", "rawpv", "tilt", "tiltpv", "strehl")):
        pm_pin(f"ch02_i_ring{_k}_{_nm}", float(_col), "printed", _col)
grab(REPORT, r"bias ([+-][\d.]+)' \|\s+field", "ch02_i_rep_bias")
grab(REPORT, r"plate-scale EFL at the field point ([\d.]+) m", "ch02_i_plate_m")
grab(REPORT, r"\(system EFL ([\d.]+) m\)", "ch02_i_sys_m")
grab(REPORT, r"f/# at M1 ([\d.]+)", "ch02_i_fno_m1")
grab(REPORT, r"f/# at FP ([\d.]+)", "ch02_i_fno_fp")
grab(REPORT, r"plate scale ([\d.]+) um/arcsec", "ch02_i_scale")
grab(REPORT, r"lambda/D ([\d.]+) mas", "ch02_i_lamd")
grab(REPORT, r"FP tilt ([\d.]+) deg wrt", "ch02_i_rep_fp_tilt")
grab(REPORT, r"defocus removed ([+-]?[\d.]+) mm", "ch02_i_defocus")
grab(REPORT, r"field-curvature\s+sag ([+-]?[\d.]+) to", "ch02_i_rep_sag_lo")
grab(REPORT, r"sag [+-]?[\d.]+ to ([+-]?[\d.]+) um", "ch02_i_rep_sag_hi")
grab(REPORT, r"\(rms ([\d.]+) um\)", "ch02_i_sag_rms")
grab(REPORT, r"([\d.]+) m from the image", "ch02_i_xp_dist")
grab(REPORT, r"train length ([\d.]+) m", "ch02_i_train")
grab(REPORT, r"shroud ([\d.]+) x D", "ch02_i_shroud")
grab(REPORT, r"distortion at the detector, um rms: ([\d.]+) after the joint solve", "ch02_i_rep_dist1")
grab(REPORT, r"-> ([\d.]+) after the M4 field-corrector solve", "ch02_i_rep_dist2")
grab(REPORT, r"-> ([\d.]+) after the closing polish", "ch02_i_rep_dist3")
grab(REPORT, r"then the detector placed and a closing polish on it: ([\d.]+) ->", "ch02_i_rep_pol0")
grab(REPORT, r"then the detector placed and a closing polish on it: [\d.]+ -> ([\d.]+) -tilt", "ch02_i_rep_pol1")

# ---------------------------------------------------------------------------------------------------
# (d) the three figures of the stage
# ---------------------------------------------------------------------------------------------------
for _png, _name in (("s2_views.png", "ch02_i_views"), ("s2_wfe_field.png", "ch02_i_wfe_field"),
                    ("s2_fpmap.png", "ch02_i_fpmap")):
    pm_figure(_name, OUT2 / _png)

# ---------------------------------------------------------------------------------------------------
# (e) how the Python stage compares with MATLAB's record of the same stage
# ---------------------------------------------------------------------------------------------------
RECDIR = pm_repo() / "app/pymacos/tests/design/ref/e2e/templates/s2_instrument"
_FLOAT = re.compile(r"(?<!\w)(?<![^.]\.)(?:[-+]?(?:\d+\.\d*|\.\d+)(?:[Ee][-+]?\d+)?|[-+]?\d+[Ee][-+]?\d+)")


def drop_warnings(lines):
    """MATLAB's warning blocks: from a line starting `[Warning:` to the line that ends the message (it ends in `]`),
    and, if the next line starts `[> In`, through the line ending `]` that closes the stack block."""
    out, i, n = [], 0, len(lines)
    while i < n:
        if not lines[i].startswith("[Warning:"):
            out.append(lines[i])
            i += 1
            continue
        while i < n and not lines[i].rstrip().endswith("]"):
            i += 1
        i += 1
        if i < n and lines[i].startswith("[> In"):
            while i < n and not lines[i].rstrip().endswith("]"):
                i += 1
            i += 1
    return out


def mask(line):
    """The decimals masked; integers (a rank, a count of points, a pass number) and the step scale `alpha` stay."""
    return _FLOAT.sub(lambda m: m.group(0) if line[:m.start()].endswith("alpha ") else "#", line)


def comparable(lines):
    return [x.rstrip() for x in lines if "<out>" not in x and "<HERE>" not in x and "skipped (" not in x]


_rec_text = (RECDIR / "s2_instrument.txt").read_text(encoding="utf-8").replace("\x08", "")
assert _rec_text.count("s3_segmentation.m") == 1
_ref = comparable(drop_warnings(_rec_text.replace("s3_segmentation.m", "s3_segmentation.py").split("\n")))
while _ref and not _ref[-1]:
    _ref.pop()                                          # the record's text ends in a newline
_py = comparable(STAGE_LINES)
# the report block that follows `[8] design report:` is printed by the stage too: compare the whole text
_ndiff = sum(1 for a, b in zip(_py, _ref) if mask(a) != mask(b)) + abs(len(_py) - len(_ref))
pm_pin("ch02_cmp_lines", len(_ref), "sig5", f"{len(_ref):d}")
pm_pin("ch02_cmp_lines_py", len(_py), "sig5", f"{len(_py):d}")
pm_pin("ch02_cmp_ndiff", _ndiff, "sig5", f"{_ndiff:d}")
_first = next(((a, b) for a, b in zip(_py, _ref) if mask(a) != mask(b)), None)
_rows = [f"printed lines compared (warnings and path lines left out): this run {len(_py)}, MATLAB's record {len(_ref)}",
         f"lines that differ in their words or in a printed integer (decimals masked): {_ndiff}"]
if _first:
    _rows += ["first such line, this run:   " + _first[0], "first such line, the record:   " + _first[1]]


def table(text):
    """The field table of a report: the rows center and the rings, as lists of the five numbers."""
    rows = re.findall(r"^\s+(center|\d\.\d\d' ring)\s+(\d\.\d+)\s+(\d\.\d+)\s+(\d\.\d+)\s+(\d\.\d+)\s+(\d\.\d+)\s*$", text,
                      re.M)
    return [(t[0], [float(x) for x in t[1:]]) for t in rows]


_rec_rep = table((RECDIR / "s2_report.txt").read_text())
_mine = table(REPORT)
assert len(_rec_rep) == len(_mine) == 5
_cols = ("raw", "PV", "-tilt", "PV", "Strehl")
_rows += ["", f"{'field':12s} {'quantity':8s} {'MATLAB record':>14s} {'this run':>9s} {'difference':>11s}"]
_dmax = 0.0
for (lab, rv), (lab2, mv) in zip(_rec_rep, _mine):
    assert lab == lab2
    for c, a, b in zip(_cols, rv, mv):
        _rows.append(f"{lab:12s} {c:8s} {a:14.3f} {b:9.3f} {b - a:11.3f}")
        _dmax = max(_dmax, abs(b - a))
# the largest difference of the table (waves, Strehl ratio is unitless): one unit of the report's last digit is 0.001
_bound = max(0.001, float("%.1g" % (2.0 * _dmax)) if _dmax > 0 else 0.001)
_rows.append(f"largest difference over the {5 * len(_mine)} numbers of the field table: {_dmax:.3f} (rms and peak to "
             f"valley in waves, Strehl ratio unitless)")
_txt = "\n".join(_rows)
_txt = pm_zero("ch02_cmp_dmax", _txt, r"field table: (\S+) \(", _bound)
pm_transcript("ch02_i_cmp", _txt)
pm_pin("ch02_cmp_unit", 0.001, "sig5", "0.001")

# ---------------------------------------------------------------------------------------------------
# (f) the independent check: the saved deck, loaded alone through pymacos.macos
# ---------------------------------------------------------------------------------------------------
CHECK = '''\
import numpy as np
import pymacos.macos as macos
macos.init(256)
rx = "DIR2/s2_instrument.in"
n = macos.load(rx)
print(n, "elements; units (base, wave):", macos.sys_units())
names = [line.split("=")[1].strip() for line in open(rx) if line.strip().startswith("EltName")]
for k in range(1, n + 1):                            # the type from the engine, the name from the file
    print(f"  {k:2d}  {macos.elt_info(k)['type']:11s} {names[k - 1]}")
dist, pos, direc, finite, wvl, ape, _, _, _ = macos.src_info()
print(f"wavelength {wvl * 1e9:.1f} nm, source finite: {finite}")
macos.modify()
rms_all, n_rays, n_pts = macos.trace_rays(n)         # to the focal plane
xp = macos.fex()                                     # find the exit pupil
macos.modify()
rms_xp, n_rays, n_pts = macos.trace_rays(n - 1)      # to the exit pupil's element
print("OPD reference in force:", macos.opd_ref())
w = macos.opd()                                      # meters, base units are m
ok = macos.opd_mask()
w_nm = w[ok] * 1e9
rms = w_nm.std(ddof=1)                               # N - 1 in the divisor
pv = np.ptp(w_nm)
print(f"{ok.sum()} of {n_rays} rays in the mask")
print(f"rms {rms:.4f} nm = {rms / (wvl * 1e9):.5f} waves at {wvl * 1e9:.0f} nm")
print(f"peak to valley {pv:.4f} nm = {pv / (wvl * 1e9):.5f} waves")
'''
ns = pm_session("ch02_i_check", CHECK)
_wn = float(ns["wvl"]) * 1e9
_rms, _pv = float(ns["rms"]), float(ns["pv"])
assert abs(_wn - 500.0) < 1e-6
pm_pin("ch02_chk_nelt", int(ns["n"]), "sig5", f"{int(ns['n']):d}")
pm_pin("ch02_chk_wvl_nm", _wn, "sig5", f"{_wn:.5g} nm")
pm_pin("ch02_chk_rms_nm", _rms, "sig5", f"{_rms:.5g} nm")
pm_pin("ch02_chk_pv_nm", _pv, "sig5", f"{_pv:.5g} nm")
pm_pin("ch02_chk_rms_waves", _rms / _wn, "sig5", f"{_rms / _wn:.5g} waves")
pm_pin("ch02_chk_pv_waves", _pv / _wn, "sig5", f"{_pv / _wn:.5g} waves")
pm_pin("ch02_chk_nmask", int(ns["ok"].sum()), "sig5", f"{int(ns['ok'].sum()):d}")
pm_pin("ch02_chk_nrays", int(ns["n_rays"]), "sig5", f"{int(ns['n_rays']):d}")
assert int(ns["n"]) == int(re.search(r"standalone reload: (\d+) elts", _head).group(1))

# the report's centre row, raw and peak to valley, in waves at 500 nm, against this independent read
_ctr = _mine[0][1]
_rows = [f"{'wavefront at the exit pupil, field center':44s} {'report':>8s} {'this check':>11s} {'difference':>11s}"]
for _lab, _rep, _chk in (("rms, mean removed (waves at 500 nm)", _ctr[0], _rms / _wn),
                         ("peak to valley (waves at 500 nm)", _ctr[1], _pv / _wn)):
    _rows.append(f"{_lab:44s} {_rep:8.3f} {_chk:11.4f} {_chk - _rep:11.4f}")
_rows.append(f"largest difference: {max(abs(_ctr[0] - _rms / _wn), abs(_ctr[1] - _pv / _wn)):.4f} waves")
_txt = pm_zero("ch02_chk_diff", "\n".join(_rows), r"largest difference: (\S+) waves", 0.001)   # one unit of the report's digit
pm_transcript("ch02_i_chk_rep", _txt)
pm_pin("ch02_chk_rep_rms", _ctr[0], "printed", f"{_ctr[0]:.3f}")
pm_pin("ch02_chk_rep_pv", _ctr[1], "printed", f"{_ctr[1]:.3f}")
pm_pin("ch02_chk_rep_unit", 0.001, "sig5", "0.001")

