"""pmlib -- what a pymacos manual driver calls (a Python port of the mmacos manual's mmlib/*.m).

Each helper writes tagged lines to the real standard output; the regenerator
(tools/regen_pymacos_transcripts.py) collects them and writes nothing unless the whole driver ran and
every pin held.  The tags:

  @@PM|T|NAME|text         one line of transcript NAME      @@PM|E|NAME        transcript NAME is closed
  @@PM|F|NAME|path         figure NAME is the PNG at path   @@PM|P|NAME|value|rule|shown   a pinned number
"""
import ast
import contextlib
import io
import os
import re
import shutil
import sys
from pathlib import Path


_nfig = 0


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
    tok = ms[0].group(1)
    v = float(tok.replace("D", "e").replace("d", "e"))
    if below and not abs(v) < bound:
        raise ValueError(f"{fn}: {name}: {tok} is not below the bound {bound:g}")
    if not below and not v > bound:
        raise ValueError(f"{fn}: {name}: {tok} is not above the bound {bound:g}")
    shown = ("< %g" if below else "> %g") % bound
    pm_pin(name, v, ("abs:%g" if below else "min:%g") % bound, shown)
    for m in reversed(ms):                       # last first, so earlier spans stay valid
        s, e = m.span(1)
        text = text[:s] + shown + text[e:]
    return text


def pm_zero(name, text, pattern, bound):
    """Port of mm_zero: a numerical zero prints as '< bound' and is pinned by it (rule abs:<bound>).
    PATTERN has one group, the number; its first match must be below BOUND in magnitude."""
    return _bounded("pm_zero", name, text, pattern, bound, True)


def pm_floor(name, text, pattern, bound):
    """Port of mm_floor: a number a numerical zero sets prints as '> bound' (rule min:<bound>).
    The first match must exceed BOUND."""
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
