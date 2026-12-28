"""pmlib -- what a pymacos manual driver calls (a Python port of the mmacos manual's mmlib/*.m).

Each helper writes tagged lines to the real standard output; the regenerator
(tools/regen_pymacos_transcripts.py) collects them and writes nothing unless the whole driver ran and
every pin held.  The tags:

  @@PM|T|NAME|text         one line of transcript NAME      @@PM|E|NAME        transcript NAME is closed
  @@PM|F|NAME|path         figure NAME is the PNG at path   @@PM|P|NAME|value|rule|shown   a pinned number

pm_page(name) is the helper of the Part 2 example pages (the port of mm_page.m): it runs one design template
of this repository (app/pymacos/templates; the environment variable PYDESIGN_ROOT names another copy) in a child
process and emits the page's material.
"""
import ast
import contextlib
import io
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path


_nfig = 0
NO_FIGURE_OK = ("design_layer_api",)         # the extra pages (gen_part2.EXTRA): a template that draws nothing


def _emit(line):
    """Write a tagged line to the REAL standard output (so a call made inside a pm_session, whose
    sys.stdout is captured, still reaches the regenerator)."""
    sys.__stdout__.write(line + "\n")
    sys.__stdout__.flush()


def pm_work():
    """The scratch directory the regenerator made for this driver (PMMAN_WORK)."""
    return os.environ["PMMAN_WORK"]


def pm_repo():
    """The repository root, from this file's place (docs/pymacos-manual/tools/transcripts/)."""
    return Path(__file__).resolve().parents[4]


def pm_design_root():
    """The folder that holds `templates/`: the environment variable PYDESIGN_ROOT when it is set (a run against another
    copy), else this repository's `app/pymacos`."""
    return os.environ.get("PYDESIGN_ROOT") or str(pm_repo() / "app" / "pymacos")


def pm_root_word(root=None):
    """How a printout names the design root: its path from the repository root (`app/pymacos`) when it lies in this
    repository, else `<pydesign>` (another copy, named by PYDESIGN_ROOT); never a machine path."""
    root = root or pm_design_root()
    try:
        rel = Path(os.path.realpath(str(root))).relative_to(os.path.realpath(str(pm_repo())))
    except ValueError:
        return "<pydesign>"
    return rel.as_posix() if str(rel) != "." else "."


def pm_transcript(name, text):
    """Port of mm_transcript: emit TEXT (lines split on newline) as the generated listing NAME."""
    lines = str(text).split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    for ln in lines:
        _emit(f"@@PM|T|{name}|{ln}")
    _emit(f"@@PM|E|{name}")


def pm_listing(name, file, rows=None):
    """Port of mm_listing: emit a file verbatim (ROWS = (first, last), 1-based inclusive, or all) as NAME."""
    t = Path(file).read_text().split("\n")
    if t and t[-1] == "":
        t.pop()
    if rows:
        t = t[rows[0] - 1:min(rows[1], len(t))]
    pm_transcript(name, "\n".join(t))


def pm_figure(name, png):
    """Port of mm_figure: hand the PNG to the regenerator as src/media/NAME.png (copied there only on success).
    The file is copied NOW to one of its own in the scratch directory, so two calls on one reused file name
    keep two pictures; the path of the copy is what is emitted."""
    global _nfig
    p = Path(png)
    if not p.is_file():
        raise FileNotFoundError(f"figure {name}: {png} was not written")
    _nfig += 1
    mine = Path(pm_work()) / f"_pmfig_{_nfig}_{name}.png"
    shutil.copyfile(p, mine)
    _emit(f"@@PM|F|{name}|{mine}")


def pm_pin(name, value, rule, shown=None):
    """Port of mm_pin: a number the prose quotes, checked against tools/pins/<driver>.tsv on every run.
    RULE 'sig5', 'abs:<bound>', 'min:<bound>' or 'printed'; SHOWN is what %pin:NAME% becomes
    (default: VALUE at five significant figures)."""
    if shown is None or shown == "":
        shown = "%.5g" % value
    _emit(f"@@PM|P|{name}|{float(value):.17g}|{rule}|{shown}")


def _bounded(fn, name, text, pattern, bound, below):
    text = str(text)
    ms = list(re.finditer(pattern, text))
    if not ms:
        raise ValueError(f"{fn}: {name}: no match for {pattern}")
    vals = [(float(m.group(1).replace("D", "e").replace("d", "e")), m.group(1)) for m in ms]
    for v, tok in vals:                          # EVERY match must hold, not only the first
        if below and not abs(v) < bound:
            raise ValueError(f"{fn}: {name}: {tok} is not below the bound {bound:g}")
        if not below and not v > bound:
            raise ValueError(f"{fn}: {name}: {tok} is not above the bound {bound:g}")
    worst = max(vals, key=lambda t: abs(t[0])) if below else min(vals, key=lambda t: t[0])
    shown = ("< %g" if below else "> %g") % bound
    pm_pin(name, worst[0], ("abs:%g" if below else "min:%g") % bound, shown)
    for m in reversed(ms):                       # last first, so earlier spans stay valid
        s_, e_ = m.span(1)
        text = text[:s_] + shown + text[e_:]
    return text


def pm_zero(name, text, pattern, bound):
    """Port of mm_zero: a numerical zero prints as '< bound' and is pinned by it (rule abs:<bound>).
    PATTERN has one group, the number; EVERY match must be below BOUND in magnitude (the pin is the largest)."""
    return _bounded("pm_zero", name, text, pattern, bound, True)


def pm_floor(name, text, pattern, bound):
    """Port of mm_floor: a number a numerical zero sets prints as '> bound' (rule min:<bound>).
    EVERY match must exceed BOUND (the pin is the smallest)."""
    return _bounded("pm_floor", name, text, pattern, bound, False)


def pm_session(name, source, ns=None):
    """Run the statements of SOURCE one top-level statement at a time (compiled in mode 'single', so a bare
    expression prints its value as at the Python prompt) in namespace NS, and emit ONE transcript NAME that
    reads as a session: '>>> ' before a statement's first line, '... ' before its others, then what the
    statement printed through sys.stdout.  Returns the namespace.  A statement that raises ends the driver
    (nothing is written).  Output the engine itself prints (Fortran) is not captured: it stays in the log.
    Comment and blank lines between statements are kept as typed; statements sharing a line are shown once."""
    if ns is None:
        ns = {"__name__": "pm_session"}
    src_lines = source.split("\n")
    out = []
    shown = 0                     # the last source line shown
    for node in ast.parse(source).body:
        first = min([node.lineno] + [d.lineno for d in getattr(node, "decorator_list", [])])
        if first > shown:         # comment and blank lines before this statement, as typed
            for ln in src_lines[shown:first - 1]:
                out.append(">>> " + ln.rstrip() if ln.strip() else "")
            seg = src_lines[first - 1:node.end_lineno]
            for i, ln in enumerate(seg):
                out.append(((">>> " if i == 0 else "... ") + ln.rstrip()) if ln.strip() or i == 0 else "...")
            shown = node.end_lineno
        elif node.end_lineno > shown:
            shown = node.end_lineno       # shares its first line with the statement before: shown once
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            exec(compile(ast.Interactive(body=[node]), "<session>", "single"), ns)
        printed = buf.getvalue()
        if printed:
            out += printed.rstrip("\n").split("\n")
    for ln in src_lines[shown:]:                # comments after the last statement
        out.append(">>> " + ln.rstrip() if ln.strip() else "")
    while out and out[-1] == "":
        out.pop()
    while out and out[0] == "":
        out.pop(0)
    pm_transcript(name, "\n".join(out))
    return ns


# ---------------------------------------------------------------------------------------------------------------
# Part 2: one example page per design template (the port of mm_page.m)
# ---------------------------------------------------------------------------------------------------------------
def _man_root():
    """The manual's root: PMMAN_ROOT when the regenerator was given one, else the folder above tools/."""
    return Path(os.environ.get("PMMAN_ROOT") or Path(__file__).resolve().parents[2])


def pm_scrub(text, out=None, root=None):
    """What a page may print of where a run was: the run's folder OUT reads `<out>`, the design package's root
    ROOT reads as pm_root_word gives (`app/pymacos` in this repository; the resolved form and the form as given,
    each)."""
    for path, word in ((out, "<out>"), (root, pm_root_word(root) if root else "")):
        if not path:
            continue
        for form in sorted({str(path), os.path.realpath(str(path))}, key=len, reverse=True):
            if form and form != "/":
                text = text.replace(form, word)
    return text


def _excerpt(txt, frm, to):
    """TXT from the first match of FRM through the first match of TO after it ('' = the end), stripped."""
    m0 = re.search(frm, txt)
    if not m0:
        raise ValueError(f"the run excerpt was not found: {frm}")
    seg = txt[m0.start():]
    if to:
        m1 = re.search(to, seg)
        if not m1:
            raise ValueError(f"the end of the run excerpt was not found: {to}")
        seg = seg[:m1.end()]
    return seg.strip()


def _block(lines, frm, to, what):
    """The lines from the first that matches FRM through the first, from there on, that matches TO."""
    k0 = next((i for i, ln in enumerate(lines) if re.search(frm, ln)), None)
    if k0 is None:
        raise ValueError(f"{what}: the knobs block was not found ({frm})")
    k1 = next((i for i in range(k0, len(lines)) if re.search(to, lines[i])), None)
    if k1 is None:
        raise ValueError(f"{what}: the end of the knobs block was not found ({to})")
    return lines[k0:k1 + 1]


def _tree(folder):
    """What is in a folder tree: relative path, size, modification time (to see that a run wrote nothing there)."""
    return sorted((str(p.relative_to(folder)), p.stat().st_size, p.stat().st_mtime_ns)
                  for p in Path(folder).rglob("*") if p.is_file())


def pm_template_dir(spec, name, root=None):
    """The template's folder (this repository's app/pymacos/templates, or under PYDESIGN_ROOT); a failure (not a
    trace) when the template is not there."""
    root = root or pm_design_root()
    d = Path(root) / "templates" / spec["section"] / name
    for sc in (spec.get("script", f"{name}.py"),) + ((spec["pre"]["script"],) if "pre" in spec else ()):
        if not (d / sc).is_file():
            raise FileNotFoundError(f"the template {spec['section']}/{name}/{sc} is not in {pm_root_word(root)}")
    return d


def template_script(spec, name, root=None):
    """The template's main script in the design package: spec `script` (default NAME.py)."""
    return pm_template_dir(spec, name, root) / spec.get("script", f"{name}.py")


def run_template(spec, name, work, root=None):
    """Run the template as a child process, `--out` a new folder in WORK (nothing is written beside the
    template: its folder is compared before and after).  The script is spec `script` (default NAME.py); a spec
    with `pre` (`script`, `geometry`) runs that script first, in a folder of its own, and passes its geometry file
    to the main script as `--geometry`.  Returns (the main out folder, the printed text of all the steps in order,
    the main script's text, the pre script's text ('' without `pre`)), each with every run's folder as `<out>` and the
    package's root as its path in the repository (`app/pymacos`).  A failing run raises, with the tail of what it
    printed."""
    root = root or pm_design_root()
    tdir = pm_template_dir(spec, name, root)
    before = _tree(tdir)
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PYTHONUNBUFFERED"] = "1"            # a run stopped by timeout_s still leaves what it printed
    steps = []
    if "pre" in spec:
        pout = Path(work) / f"tpl_{name}_pre"
        steps.append((spec["pre"]["script"], pout, []))
    out = Path(work) / f"tpl_{name}"
    steps.append((spec.get("script", f"{name}.py"), out,
                  ["--geometry", str(pout / spec["pre"]["geometry"])] if "pre" in spec else []))
    txt, main_txt, pre_txt = "", "", ""
    for script, o, extra in steps:
        cmd = [sys.executable, "-B", str(tdir / script), "--out", str(o)] + extra
        try:                                   # spec `timeout_s` (default: none) bounds each script of the run
            p = subprocess.run(cmd, cwd=work, env=env, capture_output=True, text=True, timeout=spec.get("timeout_s"))
        except subprocess.TimeoutExpired as e:
            got = [x if isinstance(x, str) else x.decode(errors="replace") for x in (e.stdout, e.stderr) if x]
            tail = "\n".join("\n".join(got).splitlines()[-25:])
            raise RuntimeError(f"{name}: {script} did not finish in {spec.get('timeout_s')} s; the page is refused. "
                               "The last lines it printed:\n"
                               + pm_scrub(pm_scrub(tail, pout if "pre" in spec else None, None), o, root))
        if p.returncode != 0:
            tail = "\n".join((p.stdout + p.stderr).splitlines()[-25:])
            raise RuntimeError(f"{name}: {script} failed (rc {p.returncode}); the page is refused:\n"
                               + pm_scrub(pm_scrub(tail, pout if "pre" in spec else None, None), o, root))
        # the search's folder first: its name begins with the main folder's
        part = pm_scrub(pm_scrub(p.stdout, pout if "pre" in spec else None, None), o, root)
        txt += part
        if o == out:
            main_txt = part
        else:
            pre_txt = part
    if _tree(tdir) != before:
        raise RuntimeError(f"{name}: the run changed the template's folder; the page is refused")
    return out, txt, main_txt, pre_txt


def _template_defaults(script, function):
    """The defaults of the template's function, from its signature (nothing typed twice)."""
    import importlib.util
    import inspect
    sp = importlib.util.spec_from_file_location("p2_tpl_" + function, str(script))
    mod = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(mod)
    return {k: v.default for k, v in inspect.signature(getattr(mod, function)).parameters.items()
            if v.default is not inspect.Parameter.empty}


_UNIT_M = {"m": 1.0, "mm": 1e-3, "um": 1e-6, "nm": 1e-9}
_XP = re.compile(r"exit.?pupil", re.I)


def check_chief(ray_info, ray_status, n_rays, what):
    """Fail unless the chief ray of the last trace is geometrically OK, which is the engine's own gate for using it
    as the OPD reference (`LRayOK(1)`, not the obscuration: an obscured chief ray still serves).  RAY_INFO is the
    binding's `getRayInfo` (a function of the trace's ray count) whose fourth value, rayOK, holds one flag per ray,
    the chief ray first.  The engine keeps only a ray's first failure, so the status alone cannot decide this (a
    ray obscured and then missing a later surface reads obscured); RAY_STATUS (the binding's `ray_status`) is read
    for the error text only."""
    ok = ray_info(int(n_rays))[3]
    if len(ok) == 0 or not bool(ok[0]):
        st = ray_status(int(n_rays))["status"]
        raise RuntimeError(f"{what}: the chief ray failed geometrically (status {int(st[0]) if len(st) else 'none'}), "
                           "so the OPD is not referenced to it")


def pupil_map(W, ok, factor):
    """What the map draws, a pure function: W the engine's OPD grid ([i, j] = (global X, global Y)), OK its valid
    pixels, FACTOR the unit factor.  Returns (the masked array to give imshow with origin='lower': rows run along
    Y, columns along X, cropped to the mask's bounding box; the extent (x0, x1, y0, y1) in pupil radii about the
    mask's center, the radius being half the larger side of the box)."""
    import numpy as np
    W, ok = np.asarray(W, dtype=float), np.asarray(ok, dtype=bool)
    ii, jj = np.nonzero(ok)
    cx, cy = (ii.min() + ii.max()) / 2.0, (jj.min() + jj.max()) / 2.0
    R = max(ii.max() - ii.min(), jj.max() - jj.min()) / 2.0
    ext = ((ii.min() - 0.5 - cx) / R, (ii.max() + 0.5 - cx) / R, (jj.min() - 0.5 - cy) / R, (jj.max() + 0.5 - cy) / R)
    wxy = np.ma.masked_array((W * factor).T, mask=~ok.T)
    return wxy[jj.min():jj.max() + 1, ii.min():ii.max() + 1], ext


def wfe_stats(W, M, base, unit, lam_m):
    """The map's figures, a pure function: W the OPD grid in the deck's base units (BASE meters each), M the
    mask of the grid's valid pixels.  Returns (v, rms, pv): v the valid pixels in UNIT ('nm' or 'waves' of LAM_M),
    their standard deviation with N - 1 in the divisor (only the mean taken out) and their peak to valley, both
    over the same pixels."""
    import numpy as np
    W = np.asarray(W, dtype=float)
    ok = np.asarray(M, dtype=bool) & np.isfinite(W) & (np.abs(W) < 1e30)
    if unit == "nm":
        conv = 1e9
    elif unit == "waves":
        conv = 1.0 / lam_m
    else:
        raise ValueError(f"wfe.unit must be nm or waves, not {unit}")
    v = (W * base * conv)[ok]
    return v, float(v.std(ddof=1)), float(np.ptp(v))


def strip_comments(text):
    """The deck without its comments, as the parser reads it (src/notes/rx_io.md, "Rx comments"): a block opened by
    a first token `/*` or `CommentBegin` runs to a line whose first token is `*/` or `CommentEnd`; a `%` starts a
    comment to the end of the line (a whole line or the tail of `Key= value  % note`)."""
    out, block = [], False
    for ln in text.splitlines():
        tok = ln.split(None, 1)[0] if ln.strip() else ""
        if block:
            block = not (tok.startswith("*/") or tok.lower() == "commentend")
            continue
        if tok.startswith("/*") or tok.lower() == "commentbegin":
            block = True
            continue
        out.append(ln.split("%", 1)[0])
    return "\n".join(out) + "\n"


def deck_field(text):
    """The field the deck holds, from its chief-ray direction: (angle in arcmin between the chief ray and the
    first element's axis line, the unit chief-ray direction).  The axis is the first element's psiElt, taken with
    the sign that lies on the beam's side; the angle is given only when that axis is along +z or -z.  For any
    other axis the angle is None (it is not guessed) and the direction cosines stand for the field."""
    import math
    d = [float(v) for v in re.search(r"ChfRayDir=\s*(\S+)\s+(\S+)\s+(\S+)", text).groups()]
    n = math.sqrt(sum(x * x for x in d))
    d = [x / n for x in d]
    psi = [float(v) for v in re.search(r"psiElt=\s*(\S+)\s+(\S+)\s+(\S+)", text).groups()]
    if abs(abs(psi[2]) - 1.0) > 1e-9:
        return None, d
    a = [x * (1.0 if sum(u * v for u, v in zip(d, psi)) >= 0 else -1.0) for x in psi]
    cross = math.sqrt(sum(c * c for c in (d[1] * a[2] - d[2] * a[1], d[2] * a[0] - d[0] * a[2],
                                          d[0] * a[1] - d[1] * a[0])))
    ang = math.degrees(math.atan2(cross, sum(u * v for u, v in zip(d, a)))) * 60.0
    return (0.0 if ang < 1e-9 else ang), [0.0 if abs(x) < 1e-12 else x for x in d]


def check_deck(spec, name, text, n):
    """The exit-pupil element the map is read at (default: the element before the last, N the engine's element
    count), or a FAILURE: the deck's count of EltName lines must equal N, and a deck with no exit-pupil element
    fails the page unless the spec says wfe.kind = none."""
    text = strip_comments(text)
    if re.search(r"^\s*OPDRefRayLen\s*=", text, re.M):
        raise RuntimeError(f"{name}: the deck sets its own OPD reference length (OPDRefRayLen=), which outranks the "
                           "chief ray, so the map would not be against the chief ray's path")
    names = re.findall(r"EltName=\s*(\S+)", text)
    if len(names) != int(n):
        raise RuntimeError(f"{name}: the deck has {len(names)} EltName lines but the engine loaded {int(n)} elements")
    xp = [i + 1 for i, s in enumerate(names) if _XP.search(s)]
    if not xp:
        raise RuntimeError(f"{name}: the final deck has no exit-pupil element; set wfe.kind to none with a reason "
                           "in the spec if that is meant")
    k = int(spec["wfe"].get("xp", int(n) - 1))
    if k not in xp:
        raise ValueError(f"{name}: element {k} of the deck is {names[k - 1]}, not the exit pupil; set wfe.xp")
    return k, names


def check_wfe_spec(spec, where):
    """A spec of kind none says why; the message names the spec file WHERE."""
    w = spec.get("wfe", {})
    if w.get("kind") == "none" and not (isinstance(w.get("why"), str) and w["why"].strip()):
        raise ValueError(f"{where}: wfe.kind is none but wfe.why is missing or empty")


def engine_figures(spec, name, out_dir, work, root):
    """The two figures every design page has, made from the template's final deck with the engine at the
    spec's model size: the standard layout views, and the map of the optical path difference at the exit
    pupil (the chief ray is the reference; only the mean is taken out of the rms), at the field the deck holds.
    Returns a dict: `layout` (a PNG path); `wfe` (a PNG path, None for a spec with wfe.kind none); `rms`, `pv`,
    `unit`, `nrays`, `wvl_nm`, `field_arcmin` (None when the deck's axis is not z) and `dir`."""
    import numpy as np
    import matplotlib
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    w = spec["wfe"]
    deck = Path(out_dir) / spec["deck"]
    if not deck.is_file():
        raise FileNotFoundError(f"the template wrote no deck {spec['deck']}")
    text = strip_comments(deck.read_text())
    # the package is the binding's own (pymacos.design): PYMACOS_SRC chooses the binding (another build is allowed),
    # else this repository's; PYDESIGN_ROOT moves only the templates and MACOS_REPO only the data files' folder
    src = os.environ.get("PYMACOS_SRC") or str(pm_repo() / "app" / "pymacos" / "src")
    sys.path.insert(0, src)
    from pymacos.design import session
    m = session.macos(int(w["model"]))
    # --- the layout
    with session.quiet():
        n = int(m.load(str(deck)))
        from pymacos.view import view_std
        fig = view_std()
    lay = Path(work) / f"{name}_layout.png"
    fig.savefig(str(lay), dpi=150)
    res = {"layout": str(lay), "wfe": None, "unit": w.get("unit")}
    if w["kind"] == "none":
        return res
    xp, names = check_deck(spec, name, text, n)          # the deck's element count must be the engine's
    base = _UNIT_M[re.search(r"BaseUnits=\s*(\S+)", text).group(1)]
    lam_m = float(re.search(r"Wavelen=\s*(\S+)", text).group(1)) * _UNIT_M[re.search(r"WaveUnits=\s*(\S+)",
                                                                                      text).group(1)]
    if w["kind"] == "telescope":
        with session.quiet():
            m.load(str(deck))
            if w["stop"] == "apstop":                      # the deck's own stop point, as the template sets it
                m.stop_obj(*[float(v) for v in re.search(r"ApStop=\s*(\S+)\s+(\S+)\s+(\S+)", text).groups()])
            else:
                m.stop(int(w["stop"]))
            m.opd_ref("chief")
            m.modify()
            m.trace_rays(n)
            m.fex()
            m.modify()
            _rms, n_rays, _np = m.trace_rays(xp)
            W = np.array(m.opd(), dtype=float)
            M = np.array(m.opd_mask(), dtype=bool)
            check_chief(m.getRayInfo, m.ray_status, n_rays, name)
    else:                                                  # a lens or a camera: the package's own evaluation
        import math as _m
        from pymacos.design.lens import Lens
        from pymacos.design.system import _load_rx
        data = json.loads((Path(out_dir) / w["json"]).read_text())
        dflt = _template_defaults(template_script(spec, name, root), w["function"])
        ns = dict(dflt, nan=_m.nan, inf=_m.inf, out=data)         # `out`: the template's own saved output
        a = {k: eval(v, {"__builtins__": {}}, ns) for k, v in w["args"].items()}
        again = Path(work) / f"{name}_again.in"
        with session.quiet():
            if w["kind"] == "lens":
                from pymacos.design.lens import lens_emit, lens_eval, lens_pupils
                L = Lens(**data[w["lens"]])
                kw = {k: a[k] for k in ("object", "image") if k in a}
                P = lens_pupils(L, a["lambda_nm"], stop=a["stop"], epd=a["epd"], **kw)
                E = lens_emit(L, P, str(again), nGridpts=int(a["ngrid"]))
            else:
                from pymacos.design.camera import camera_emit
                from pymacos.design.lens import lens_eval
                C = data[w["camera"]]
                C["relay"] = [[Lens(**lens), z] for lens, z in C["relay"]]
                E = camera_emit(C, str(again), nGridpts=int(a["ngrid"]))
                P = E["P"]
            # E and P give the element numbers and the source; the template's own deck (its image plane may be
            # at best focus) is what is loaded and read, so the two decks must hold the same elements
            if re.findall(r"EltName=\s*(\S+)", strip_comments(again.read_text())) != names:
                raise RuntimeError(f"{name}: the deck made again from the template's output has other elements")
            _load_rx(str(deck))
            F = lens_eval(E, P, 0)
        with session.quiet():                                # the exit-pupil trace again, to read its chief ray
            _rms, n_rays, _np = m.trace_rays(int(E["iXP"]))
            check_chief(m.getRayInfo, m.ray_status, n_rays, name)
        W, M = np.asarray(F["W"], dtype=float), np.asarray(F["M"], dtype=bool)
        lam_m = float(E["lambda_mm"]) * 1e-3
    ang, dvec = deck_field(text) if w["kind"] == "telescope" else (0.0, [0.0, 0.0, 1.0])
    ok = M & np.isfinite(W) & (np.abs(W) < 1e30)
    v, rms, pv = wfe_stats(W, M, base, w["unit"], lam_m)
    conv = 1e9 if w["unit"] == "nm" else 1.0 / lam_m
    _v, rms_w, pv_w = wfe_stats(W, M, base, "waves", lam_m)
    res.update(rms=rms, pv=pv, rms_waves=rms_w, pv_waves=pv_w, nrays=int(ok.sum()), wvl_nm=lam_m * 1e9,
               field_arcmin=ang, dir=dvec)
    # axes: global X and global Y over the pupil radius (the engine's grid is [i, j] = (X, Y); pupil_map puts X on
    # the screen's horizontal axis and Y on the vertical, and the mask's extent gives the radius)
    wxy, ext = pupil_map(W, ok, base * conv)
    cmap = matplotlib.colormaps["viridis"].copy()
    cmap.set_bad("white")
    f2 = Figure(figsize=(5.4, 4.6), dpi=150)
    ax = f2.add_subplot(111)
    im = ax.imshow(wxy, origin="lower", cmap=cmap, extent=ext)
    ax.set_xlabel("global X / pupil radius")
    ax.set_ylabel("global Y / pupil radius")
    f2.colorbar(im, ax=ax).set_label(f"OPD ({w['unit']})")
    f2.tight_layout()
    FigureCanvasAgg(f2)
    png = Path(work) / f"{name}_wfe.png"
    f2.savefig(str(png))
    res["wfe"] = str(png)
    return res


def pm_page(name, figures=None):
    """Port of mm_page: one Part 2 page's material from tools/part2/specs/NAME.json.  Runs the design template
    (a child process, `--out` in the scratch directory), refuses the page when it fails, and emits the knobs
    listing (p2_NAME_knobs), the run's printout (p2_NAME_run), the template's own figure (p2_NAME_fig; none for a spec without `figure`), the pins
    of the spec, the layout (p2_NAME_layout) and the map of the wavefront at the exit pupil (p2_NAME_wfe) with
    its field, rms and peak to valley.  A spec with wfe.kind none has no map and says why (p2_NAME_wfe_none); any
    other page without a map fails.  FIGURES replaces `engine_figures` (a function of spec, name, out folder,
    scratch folder, package root that returns the same dict): a test needs no engine."""
    spec = json.loads((_man_root() / "tools" / "part2" / "specs" / f"{name}.json").read_text())
    check_wfe_spec(spec, f"tools/part2/specs/{name}.json")
    root = pm_design_root()
    work = pm_work()
    out, txt, main_txt, pre_txt = run_template(spec, name, work, root)
    print(txt, flush=True)                                    # the whole run, in the log
    tdir = pm_template_dir(spec, name, root)
    if "knobs" in spec:
        k = spec["knobs"]
        lines = (tdir / k["file"]).read_text().split("\n")
        pm_transcript(f"p2_{name}_knobs", "\n".join(s.rstrip() for s in _block(lines, k["from"], k["to"], name)))
    shown = main_txt                                          # the text the page shows (the run's excerpt, below)
    if "run" in spec:
        ex = _excerpt(txt, spec["run"]["from"], spec["run"]["to"])
        for z in spec.get("zeros", []):            # a numerical zero prints as its bound and is pinned by it
            ex = pm_zero(f"p2_{name}_{z['name']}", ex, z["pattern"], z["bound"])
        pm_transcript(f"p2_{name}_run", ex)
        shown = ex
    if "figure" not in spec and name not in NO_FIGURE_OK:
        raise ValueError(f"tools/part2/specs/{name}.json: the key 'figure' is missing (only {sorted(NO_FIGURE_OK)} may "
                         "have none)")
    if "figure" in spec:                       # a template that draws nothing has no figure of its own
        pm_figure(f"p2_{name}_fig", out / spec["figure"])
    for q in spec["pins"]:
        # a pin's pattern must match in the text the page SHOWS (the run's excerpt, after the zeros step).  A pin
        # that says "from": "pre" is searched in the search script's text, and the excerpt must show that line.
        if q.get("from") == "pre":
            m = re.search(q["pattern"], pre_txt)
            if m and m.group(0) not in shown:
                raise ValueError(f"{name}: pin {q['name']} comes from the pre script's text, which the excerpt does "
                                 "not show; start the excerpt earlier")
        else:
            m = re.search(q["pattern"], shown)
        if not m:
            raise ValueError(f"{name}: no match for pin {q['name']} in the text the page shows")
        v = float(m.group(1))
        pm_pin(f"p2_{name}_{q['name']}", v, q["rule"], q["format"] % v)
    r = (figures or engine_figures)(spec, name, out, work, root)
    pm_figure(f"p2_{name}_layout", r["layout"])
    if spec["wfe"]["kind"] == "none":
        pm_transcript(f"p2_{name}_wfe_none", spec["wfe"]["why"])
        return
    if not r.get("wfe"):
        raise RuntimeError(f"{name}: no wavefront map was made")
    pm_figure(f"p2_{name}_wfe", r["wfe"])
    u = r["unit"]
    pm_pin(f"p2_{name}_wfe_rms", r["rms"], "sig5", f"{r['rms']:.5g} {u}")
    pm_pin(f"p2_{name}_wfe_pv", r["pv"], "sig5", f"{r['pv']:.5g} {u}")
    if u == "nm":                              # a map in nm also says what it is in waves at the pinned wavelength
        pm_pin(f"p2_{name}_wfe_rms_waves", r["rms_waves"], "sig5", f"{r['rms_waves']:.5g} waves")
        pm_pin(f"p2_{name}_wfe_pv_waves", r["pv_waves"], "sig5", f"{r['pv_waves']:.5g} waves")
    pm_pin(f"p2_{name}_wfe_nrays", r["nrays"], "sig5", f"{r['nrays']:d}")
    pm_pin(f"p2_{name}_wfe_wvl", r["wvl_nm"], "sig5", f"{r['wvl_nm']:.5g} nm")
    if r.get("field_arcmin") is not None:
        pm_pin(f"p2_{name}_wfe_field", r["field_arcmin"], "sig5", f"{r['field_arcmin']:.5g} arcmin")
    else:                                                     # an axis that is not z: the direction cosines
        for k, v in zip("xyz", r["dir"]):
            pm_pin(f"p2_{name}_wfe_dir{k}", v, "sig5", "%.5f" % v)
