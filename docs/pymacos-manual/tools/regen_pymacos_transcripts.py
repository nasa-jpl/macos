#!/usr/bin/env python3
"""Regenerate the pymacos manual's listings, figures and quoted numbers from the chapter drivers
(generated, never typed -- the MACOS manual's rule, and the mmacos manual's tool is the model).

Each chapter has a driver tools/transcripts/<name>.py: a Python script run in a fresh scratch directory
as `[PMMAN_PY, -B, driver]`.  It speaks through the helpers of tools/transcripts/pmlib.py, each a tagged
stdout line:

  pm_transcript(NAME, text) / pm_listing(NAME, file, rows) / pm_session(NAME, source)
        -> src/transcripts/NAME.md, an indented code block; a chapter pulls it in with the marker line
           <!-- transcript: NAME -->
  pm_figure(NAME, png)   -> src/media/NAME.png
  pm_zero / pm_floor(NAME, text, pattern, bound)
        -> the text with a numerical zero printed as '< bound' (a number it sets as '> bound'), pinned
           as 'abs:<bound>' / 'min:<bound>'
  pm_pin(NAME, value, rule, shown)
        -> a number the prose quotes, checked against tools/pins/<driver>.tsv (rules 'sig5', 'abs:',
           'min:', 'printed') and written to src/transcripts/pins.tsv, where the mmacos manual's pins.lua
           puts SHOWN in place of %pin:NAME% at build time

The rules are the mmacos tool's, imported from it (sig5_equal, holds, numbers_agree, transcript_drift,
read_pins, NUM): one rule for both manuals.  A listing may differ from the committed one only in numbers
that agree by that rule; text must match exactly; a listing within the rule keeps its committed text.
A driver that errors, a pin that does not hold, a broken bound or a listing that moved writes NOTHING; the
run's full output is kept in build/logs/<name>.log.  A driver with no pin file yet records its pins (first
run); --repin rewrites them (a deliberate re-pin, to be reviewed in the diff).

Removed from what is printed (and only this), the resolved form of a path and then the unresolved one
(a symbolic link, a TMPDIR), in this order: the scratch directory prints as `<work>`, the repository root as
`<macos>` (so a repository under the home directory prints so), the home directory as `~`.  The same is done
to the `shown` text of a pin.

The design templates (the Part 2 example pages) are in this repository: app/pymacos/templates, and the package they
use is pymacos.design (app/pymacos/src/pymacos/design).  The optional environment variable PYDESIGN_ROOT names
another folder that holds `templates/` (a run against another copy).  The root prints as its path from the
repository root (`app/pymacos`) wherever it would appear (in a listing, in a pin's text, in the tool's own output;
the resolved form first, then the one as given); a root outside this repository prints as `<pydesign>`.  A driver
named p2_NAME is a Part 2 page: with the root not a folder, or without the template that
tools/part2/specs/NAME.json names, it FAILS before it runs and writes nothing.  MACOS_REPO, which the design
package reads for its data files, is set to this repository unless the caller gave one.

A run with no driver names runs the p2_ drivers when the templates folder of the root exists (it does in this
repository); it skips them, with one notice line that says how many and why, only when it does not.  A p2_ driver that passes its gates removes the earlier
outputs it does not produce this time (src/transcripts/p2_NAME_{knobs,run,fig,layout,wfe,wfe_none,refusal}.md and
the PNGs of that list), so a stale file cannot stand in for one the run no longer makes; the outputs it does produce
are written only when they differ (a figure by its bytes, a listing by the rule above), so a second run touches
nothing; a pin the run no longer makes is a failure
(pinned but not produced), as for every driver, unless --repin.

Which engine ran: the tool prints, and writes at the head of build/logs/<name>.log, the PYMACOS_SRC it gave
the driver (the caller's value, else this repository's app/pymacos/src; shown as a path from the repository root
when inside it, else as `<another build>`) and the MACOS_HOME.  MACOS_HOME for
the driver is set to this repository's `data` folder when that folder holds macos_param.txt (the caller's
inherited value is replaced; with PMMAN_ROOT given, the manual root's `data` folder is the one looked at);
the environment variable PMMAN_MACOS_HOME, when set, is used instead; when there is no such folder the
caller's value is left as it was.

A figure source that is not a file is a failure that writes nothing (checked before any pin or listing is
written).  A run that finds no driver, or is given a driver name that does not exist, exits nonzero.

Usage (from docs/pymacos-manual):
  python3 tools/regen_pymacos_transcripts.py [--repin] [driver names...]
Environment: PYDESIGN_ROOT (optional: another folder that holds templates/), PMMAN_PY (the Python that runs the drivers; default: this one), PYMACOS_SRC (default: this
repository's app/pymacos/src), PMMAN_MACOS_HOME (the MACOS_HOME for the drivers), PMMAN_KEEP (a directory: a passing run's scratch directory is moved there
as <dir>/<driver>), PMMAN_ROOT (the manual's root, default the folder above tools/; every path derives
from it).
"""
import importlib.util
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
REPO_RAW = Path(os.path.abspath(__file__)).parents[2]      # the unresolved form (a link in the path)

# one rule for both manuals: the mmacos tool's functions, by file path (importing it runs nothing)
_spec = importlib.util.spec_from_file_location(
    "regen_mmacos_transcripts", HERE.parent.parent / "mmacos-manual" / "tools" / "regen_mmacos_transcripts.py")
_mm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_mm)
sig5_equal, holds, numbers_agree = _mm.sig5_equal, _mm.holds, _mm.numbers_agree
transcript_drift, read_pins, NUM = _mm.transcript_drift, _mm.read_pins, _mm.NUM

MAN = Path(os.environ.get("PMMAN_ROOT") or HERE.parent).resolve()
OUT = MAN / "src" / "transcripts"
MEDIA = MAN / "src" / "media"
DRIVERS = MAN / "tools" / "transcripts"
PINS = MAN / "tools" / "pins"
LOGS = MAN / "build" / "logs"
HOME_RAW = str(Path.home())
HOME = os.path.realpath(HOME_RAW)
# the folder whose `data` holds macos_param.txt: the manual root when PMMAN_ROOT is given, else this repository
DATA = (MAN if os.environ.get("PMMAN_ROOT") else REPO) / "data"
TAG = re.compile(r"^@@PM\|([TEFP])\|([\w.-]+)\|?(.*)$")


def write_pins(path, pins):
    rows = ["# name\tvalue\trule\tshown  (generated by regen_pymacos_transcripts.py; a change is a re-pin)"]
    rows += [f"{n}\t{v}\t{r}\t{s}" for n, (v, r, s) in pins.items()]
    path.write_text("\n".join(rows) + "\n")


def design_root():
    """The folder that holds `templates/`: PYDESIGN_ROOT when set, else this repository's app/pymacos."""
    return os.environ.get("PYDESIGN_ROOT") or str(REPO / "app" / "pymacos")


def root_word():
    """What a printout calls the root: its path from the repository root when it lies in this repository (computed,
    never typed), else `<pydesign>`."""
    try:
        rel = Path(os.path.realpath(design_root())).relative_to(os.path.realpath(str(REPO)))
    except ValueError:
        return "<pydesign>"
    return rel.as_posix()


def src_word(path):
    """The pymacos source folder a run used, as a path from the repository root when it is inside it, else
    `<another build>`."""
    try:
        return Path(os.path.realpath(path)).relative_to(os.path.realpath(str(REPO))).as_posix()
    except ValueError:
        return "<another build>"


def pyd_forms():
    """The design root, resolved and as given."""
    raw = design_root()
    return [os.path.realpath(raw), raw]


def clean(line, works):
    """Scratch directory, design package, repository root, home directory, in this order; resolved form first,
    then raw."""
    for old, new in ([(w, "<work>") for w in works] + [(f, root_word()) for f in pyd_forms()]
                     + [(str(REPO), "<macos>"), (str(REPO_RAW), "<macos>"), (HOME, "~"), (HOME_RAW, "~")]):
        if old and old != "/":
            line = line.replace(old, new)
    return line


def p2_problem(name):
    """Why a Part 2 driver (p2_NAME) cannot run, or None: the variable, the spec, the template."""
    root = design_root()
    if not (Path(root) / "templates").is_dir():
        return f"{root_word()}/templates is not a folder"
    spec = MAN / "tools" / "part2" / "specs" / f"{name[3:]}.json"
    if not spec.is_file():
        return f"no spec tools/part2/specs/{name[3:]}.json"
    import json
    sp = json.loads(spec.read_text())
    sec = sp["section"]
    w = sp.get("wfe", {})
    if w.get("kind") == "none" and not (isinstance(w.get("why"), str) and w["why"].strip()):
        return f"tools/part2/specs/{name[3:]}.json: wfe.kind is none but wfe.why is missing or empty"
    for sc in (sp.get("script", f"{name[3:]}.py"),) + ((sp["pre"]["script"],) if "pre" in sp else ()):
        if not (Path(root) / "templates" / sec / name[3:] / sc).is_file():
            return f"the template {sec}/{name[3:]}/{sc} is not in {root_word()}"
    return None


def run_driver(name, repin):
    drv = DRIVERS / f"{name}.py"
    if not drv.is_file():
        print(f"== {name}: FAILED: no driver {drv.name} in tools/transcripts; nothing written", flush=True)
        return False
    if name.startswith("p2_"):
        why = p2_problem(name)
        if why:
            print(f"== {name}: FAILED: {why}; nothing written", flush=True)
            return False
    raw = tempfile.mkdtemp(prefix=f"pmman_{name}_")
    # the RESOLVED path goes to the driver, so a listing reads <work> on every machine
    work = os.path.realpath(raw)
    works = [work] + ([raw] if raw != work else [])
    env = dict(os.environ)
    env.setdefault("PYMACOS_SRC", str(REPO / "app" / "pymacos" / "src"))
    env.setdefault("MACOS_REPO", str(REPO))        # only where the package reads its data files (not the engine)
    if env.get("PMMAN_MACOS_HOME"):
        env["MACOS_HOME"] = env["PMMAN_MACOS_HOME"]
    elif (DATA / "macos_param.txt").is_file():
        env["MACOS_HOME"] = str(DATA)
    env["PMMAN_WORK"] = work
    env["MPLBACKEND"] = "Agg"
    paths = [str(DRIVERS), str(HERE / "transcripts")] + ([env["PYTHONPATH"]] if env.get("PYTHONPATH") else [])
    env["PYTHONPATH"] = os.pathsep.join(paths)
    cmd = [env.get("PMMAN_PY") or sys.executable, "-B", str(drv)]
    engine = f"PYMACOS_SRC={src_word(env['PYMACOS_SRC'])}\nMACOS_HOME={env.get('MACOS_HOME', '(not set)')}\n"
    if env.get("PYDESIGN_ROOT"):
        engine += f"PYDESIGN_ROOT={root_word()}\n"
    print(f"== {name}: running in {work}", flush=True)
    print("   " + engine.strip().replace("\n", "\n   "), flush=True)
    p = subprocess.run(cmd, cwd=work, env=env, capture_output=True, text=True)
    LOGS.mkdir(parents=True, exist_ok=True)
    log = engine + p.stdout + "\n--- stderr ---\n" + p.stderr
    for f in pyd_forms():                            # the log too reads <pydesign>
        log = log.replace(f, root_word())
    (LOGS / f"{name}.log").write_text(log)
    if p.returncode != 0:
        print(f"   FAILED (rc {p.returncode}); nothing written; build/logs/{name}.log", flush=True)
        return False

    texts, closed, figs, got = {}, set(), {}, {}
    for raw in p.stdout.splitlines():
        m = TAG.match(raw)
        if not m:
            continue
        kind, key, rest = m.groups()
        if kind == "T":
            texts.setdefault(key, []).append(clean(rest, works))
        elif kind == "E":
            texts.setdefault(key, [])
            closed.add(key)
        elif kind == "F":
            figs[key] = rest
        elif kind == "P":
            value, rule, shown = rest.split("|", 2)
            got[key] = (value, rule, clean(shown, works))
    bad = [k for k in texts if k not in closed]
    if bad:
        print(f"   FAILED: transcript(s) not closed: {bad}; nothing written", flush=True)
        return False

    missing = [f"{k}: {src}" for k, src in figs.items() if not Path(src).is_file()]
    if missing:
        print("   FAILED: a figure source is not a file; nothing written:\n     "
              + "\n     ".join(clean(m, works) for m in missing), flush=True)
        return False

    pinfile = PINS / f"{name}.tsv"
    pinned = read_pins(pinfile)
    if pinned and not repin:
        fails = []
        for k, (v, r, s) in got.items():
            if k not in pinned:
                fails.append(f"{k}: new pin (run with --repin to record it)")
            elif r == "printed":
                if not numbers_agree(pinned[k][2], s):
                    fails.append(f"{k}: printed {s} vs pinned {pinned[k][2]}")
            elif not holds(r, v, pinned[k][0]):
                fails.append(f"{k}: {v} vs pinned {pinned[k][0]} ({r})")
        fails += [f"{k}: pinned but not produced" for k in pinned if k not in got]
        if fails:
            print("   FAILED pins; nothing written:\n     " + "\n     ".join(fails), flush=True)
            return False
    # a bound is checked on EVERY run, the recording one too
    broken = [f"{k}: {v} breaks its own rule {r}" for k, (v, r, s) in got.items()
              if (r.startswith("abs:") or r.startswith("min:")) and not holds(r, v, None)]
    if broken:
        print("   FAILED: a bound does not hold; nothing written:\n     " + "\n     ".join(broken), flush=True)
        return False
    bodies = {k: "\n".join("    " + l if l.strip() else "" for l in lines).rstrip() + "\n"
              for k, lines in texts.items()}
    if not repin:
        drift = []
        for k, body in bodies.items():
            f = OUT / f"{k}.md"
            if f.is_file():
                drift += [f"{k}.md {d}" for d in transcript_drift(f.read_text(), body)]
        if drift:
            print("   FAILED: a listing moved beyond the cross-architecture rule; nothing written:\n     "
                  + "\n     ".join(drift[:40]), flush=True)
            return False
    # every gate has passed: from here on files are written
    if name.startswith("p2_"):
        for k in ("knobs", "run", "fig", "layout", "wfe", "wfe_none", "refusal"):
            for ext, folder, made in (("md", OUT, bodies), ("png", MEDIA, figs)):
                if f"{name}_{k}" not in made:
                    (folder / f"{name}_{k}.{ext}").unlink(missing_ok=True)
    if not pinned or repin:
        PINS.mkdir(parents=True, exist_ok=True)
        write_pins(pinfile, got)
        print(f"   pins recorded: tools/pins/{name}.tsv ({len(got)})", flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    MEDIA.mkdir(parents=True, exist_ok=True)
    for k, body in bodies.items():
        f = OUT / f"{k}.md"
        # a listing within the rule keeps its committed text (no churn between machines)
        if repin or not f.is_file() or transcript_drift(f.read_text(), body):
            f.write_text(body)
    for k, src in figs.items():
        dst = MEDIA / f"{k}.png"
        if not dst.is_file() or dst.read_bytes() != Path(src).read_bytes():
            shutil.copyfile(src, dst)
    print(f"   wrote {len(texts)} transcripts, {len(figs)} figures, {len(got)} pins", flush=True)
    keep = os.environ.get("PMMAN_KEEP")       # keep the scratch run for a products audit
    if keep:
        Path(keep).mkdir(parents=True, exist_ok=True)
        shutil.move(work, str(Path(keep) / name))
    else:
        shutil.rmtree(work, ignore_errors=True)
    return True


def merge_pins():
    files = sorted(PINS.glob("*.tsv"))
    if not files:
        return
    rows = []
    for f in files:
        for n, (v, r, s) in read_pins(f).items():
            rows.append(f"{n}\t{s}")
    text = "\n".join(rows) + "\n"
    target = OUT / "pins.tsv"
    if target.is_file() and target.read_text() == text:
        return
    OUT.mkdir(parents=True, exist_ok=True)
    target.write_text(text)


def main(argv):
    repin = "--repin" in argv
    if os.environ.get("PYDESIGN_ROOT"):                 # a relative override is made absolute here, once
        os.environ["PYDESIGN_ROOT"] = os.path.abspath(os.environ["PYDESIGN_ROOT"])
    names = [a for a in argv if not a.startswith("--")]
    if not names:
        names = sorted(p.stem for p in DRIVERS.glob("*.py") if p.stem != "pmlib" and not p.stem.startswith("_"))
        p2 = [n for n in names if n.startswith("p2_")]
        if p2 and not (Path(design_root()) / "templates").is_dir():
            names = [n for n in names if n not in p2]
            print(f"skipped {len(p2)} example page driver(s) (p2_*): {root_word()}/templates is not a folder", flush=True)
            if not names:
                return 0
    if not names:
        print(f"FAILED: no driver found in {DRIVERS.relative_to(MAN)}", flush=True)
        return 1
    ok = all([run_driver(n, repin) for n in names])
    merge_pins()
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
