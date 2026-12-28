"""Copy MATLAB's record of the telescope templates into ref/d5/templates/.

    python3 pack_d5_templates.py REC [SCRIPT ...]

REC is the `rec` folder that `run_d5_templates.sh` filled: one folder a template script, written by
`export_d5_template.m` (what the template printed, the variables it left, and the files it wrote
beside itself).  Each folder is copied to `templates/SCRIPT/` beside this file, without MATLAB's
session log.  A record is refused when the template stopped on an error, when a file is missing, or
when a text holds a machine path.  The links MATLAB prints in a warning's stack hold the paths of
the library's files: they are taken out of the printed text, the words kept.
"""
import pathlib
import re
import shutil
import sys

HERE = pathlib.Path(__file__).resolve().parent
# the roots a machine path starts with, written in two pieces so that this file holds none itself
BAD = tuple("/" + r + "/" for r in ("home", "tmp", "Users"))
LINK = re.compile(r'<a href="[^"]*"[^>]*>|</a>')
TMPF = re.compile(BAD[1] + r'tp[0-9a-f_]+')


def pack(rec, script):
    src = pathlib.Path(rec) / script
    if (src / (script + "_ERROR.txt")).exists():
        raise SystemExit("%s: the template stopped on an error; not packed" % script)
    txt = src / (script + ".txt")
    ws = src / (script + "_ws.mat")
    for f in (txt, ws):
        if not f.exists():
            raise SystemExit("%s: missing %s" % (script, f.name))
    dst = HERE / "templates" / script
    dst.mkdir(parents=True, exist_ok=True)
    names = []
    for f in sorted(src.iterdir()):
        if f.name == "matlab.log":
            continue
        if f.suffix in (".txt", ".in"):
            body = f.read_text(errors="replace")
            # MATLAB prints a warning's stack with links that hold the files' paths: keep the words
            body2 = LINK.sub("", body)
            # a deck MATLAB wrote under a temporary name (tempname): the name is no result
            body2 = TMPF.sub("<TMP>", body2)
            for b in BAD:
                if b in body2:
                    raise SystemExit("%s: %s holds a machine path (%s)" % (script, f.name, b))
            if body2 != body:
                (dst / f.name).write_text(body2)
                names.append(f.name + "(links removed)")
                continue
        shutil.copyfile(f, dst / f.name)
        names.append(f.name)
    print("%-28s %s" % (script, " ".join(names)))


if __name__ == "__main__":
    rec = sys.argv[1]
    scripts = sys.argv[2:] or sorted(p.name for p in pathlib.Path(rec).iterdir() if p.is_dir())
    for s in scripts:
        pack(rec, s)
