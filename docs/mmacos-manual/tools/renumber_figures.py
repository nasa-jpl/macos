#!/usr/bin/env python3
"""Number the mmacos manual's figures in order, and check the numbering.

Figure numbers are typed: Part I's captions in src/0*.md ("**FIGURE n** ..."), Part II's by
tools/gen_part2.py counting on from FIRST_FIGURE.  A figure added to Part I moves every later
number.  This tool does that move:

  python3 tools/renumber_figures.py           (from docs/mmacos-manual)
      Write a new caption as "**FIGURE NEW** ..." where it belongs, then run this.  Part I's
      captions are numbered 1..N in the order of the files and of the lines; every reference
      "FIGURE k" in Part I's prose, in tools/part2/specs/*.json and in part2/*.md follows its
      figure; FIRST_FIGURE in tools/gen_part2.py becomes N + 1.  Then run tools/gen_part2.py, which
      writes Part II's pages with their new numbers.  With nothing to move it changes nothing.

  python3 tools/renumber_figures.py --check
      Change nothing.  Exit 1 unless the captions of src/*.md, in file order, are 1, 2, 3, ... with
      none marked NEW, and every reference names a figure that exists.  (tools/tests runs this.)
"""
import re
import sys
from pathlib import Path

MAN = Path(__file__).resolve().parent.parent
CAPTION = re.compile(r"^\*\*FIGURE (\d+|NEW)\*\*", re.M)
REF = re.compile(r"(?<!\*\*)FIGURE (\d+)\b(?!\*\*)")
FIRST = re.compile(r"^(FIRST_FIGURE = )(\d+)", re.M)


def part1_files(man):
    return sorted(p for p in (man / "src").glob("[0-9]*.md") if p.name[:3] < "200")


def check(man):
    bad, n = [], 0
    files = sorted((man / "src").glob("[0-9]*.md"))
    for p in files:
        for m in CAPTION.finditer(p.read_text()):
            n += 1
            if m.group(1) != str(n):
                bad.append(f"{p.name}: caption FIGURE {m.group(1)} where FIGURE {n} belongs")
    for p in files:
        for m in REF.finditer(p.read_text()):
            if not 1 <= int(m.group(1)) <= n:
                bad.append(f"{p.name}: a reference to FIGURE {m.group(1)}; the manual has {n} figures")
    return bad, n


def renumber(man):
    gen = man / "tools" / "gen_part2.py"
    first_old = int(FIRST.search(gen.read_text()).group(2))
    files = part1_files(man)
    old_to_new, n = {}, 0
    for p in files:                                   # the map, from the captions in order
        for m in CAPTION.finditer(p.read_text()):
            n += 1
            if m.group(1) != "NEW":
                if int(m.group(1)) in old_to_new:
                    raise SystemExit(f"{p.name}: FIGURE {m.group(1)} captions two figures; nothing written")
                old_to_new[int(m.group(1))] = n
    first_new = n + 1

    def moved(k):                                     # where a reference to old figure k now points
        if k in old_to_new:
            return old_to_new[k]
        if k >= first_old:
            return k + first_new - first_old          # a Part II figure
        raise SystemExit(f"a reference to FIGURE {k}, which captions no figure; nothing written")

    out = {}
    count = iter(range(1, n + 1))
    for p in files:
        s = REF.sub(lambda m: f"FIGURE {moved(int(m.group(1)))}", p.read_text())
        out[p] = CAPTION.sub(lambda m: f"**FIGURE {next(count)}**", s)
    kept = sorted((man / "tools" / "part2" / "specs").glob("*.json")) + sorted((man / "part2").glob("*.md"))
    for p in kept:
        out[p] = REF.sub(lambda m: f"FIGURE {moved(int(m.group(1)))}", p.read_text())
    out[gen] = FIRST.sub(lambda m: f"{m.group(1)}{first_new}", gen.read_text(), count=1)
    changed = [p for p, s in out.items() if s != p.read_text()]
    for p in changed:                                 # every file was read and mapped before any is written
        p.write_text(out[p])
    return changed, n


def main(argv):
    if "--check" in argv:
        bad, n = check(MAN)
        for b in bad:
            print(b)
        print(f"{n} figures; " + ("numbering is in order" if not bad else f"{len(bad)} faults"))
        return 1 if bad else 0
    changed, n = renumber(MAN)
    for p in changed:
        print(f"changed {p.relative_to(MAN)}")
    print(f"Part I has {n} figures; {len(changed)} files changed"
          + ("; now run tools/gen_part2.py" if changed else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
