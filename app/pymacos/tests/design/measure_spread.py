"""Summarize a measurement file of the tests: `python measure_spread.py FILE.csv` (numpy and the standard library only).

The file is made by running tests with `PYDESIGN_MEASURE=FILE.csv` in the environment (see `d5_cases.measure`): one line
per compared array, with the columns group, test, label, kind, n, maxabs, scale, py, ml, bound; a printed line that
differs has kind `text`.  This script prints, for each group (a template's name, `helpers`, `figures`):

* the number of arrays compared, how many of them differ at all, and the number of printed lines that differ;
* the ten largest `maxabs / max(scale, 1e-3)` with their labels (the relative difference the way machine_spread.py's
  rule 2 measures it) and, beside it, the largest `maxabs` by kind (m, wfe, pv, tilt, deg, count, strehl, other), the
  numbers the bounds of align_bounds.py are set from;

and, for the templates, the table template -> the largest `maxabs / max(scale, 1e-3)` over every numeric leaf that is not
a path record (a leaf named `n_iter` or `stop`, or under a `hist`), with 3 x that value: the entry of
`MACHINE_SPREAD` in machine_spread.py (rule 2: three times the largest seen on one machine)."""
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import machine_spread  # noqa: E402

FLOOR = machine_spread.FLOOR
NOT_TEMPLATES = ("helpers", "figures", "other")


def is_path_record(label):
    parts = label.replace("[", ".").replace("]", "").split(".")
    return parts[-1] in machine_spread.PATH_LEAVES or any(p in machine_spread.PATH_VARIABLES for p in parts)


def read(path):
    rows = []
    with open(path, newline="", encoding="utf-8") as fh:
        for r in csv.reader(fh):
            if not r or r[0] == "group":              # a header (one for each process that began the file)
                continue
            rows.append(r)
    return rows


def num(x):
    try:
        return float(x)
    except ValueError:
        return float("nan")


def ratio(r):
    return num(r[5]) / max(num(r[6]), FLOOR)


def main(path):
    rows = read(path)
    groups = {}
    for r in rows:
        groups.setdefault(r[0], []).append(r)
    table = {}
    for g in sorted(groups):
        rs = groups[g]
        nums = [r for r in rs if r[3] != "text"]
        text = [r for r in rs if r[3] == "text"]
        differ = [r for r in nums if num(r[5]) > 0]
        print("== %s: %d arrays compared, %d differ at all, %d printed lines differ" % (g, len(nums), len(differ), len(text)))
        for r in sorted(differ, key=ratio, reverse=True)[:10]:
            print("   %.3g  (maxabs %.3g, scale %.3g, kind %s)  %s  [%s]" % (ratio(r), num(r[5]), num(r[6]), r[3], r[2], r[1]))
        kinds = {}
        for r in nums:
            kinds[r[3]] = max(kinds.get(r[3], 0.0), num(r[5]))
        print("   largest maxabs by kind: " + ", ".join("%s %.3g" % (k, v) for k, v in sorted(kinds.items())))
        if g not in NOT_TEMPLATES:
            keep = [r for r in nums if not is_path_record(r[2])]
            table[g] = max([ratio(r) for r in keep] + [0.0])
    if table:
        print("\ntemplate -> largest maxabs / max(scale, %g) over the numeric leaves that are not path records "
              "(3 x that: MACHINE_SPREAD)" % FLOOR)
        for g in sorted(table, key=table.get, reverse=True):
            print("   %-32s %.3g   3x: %.3g" % (g, table[g], 3 * table[g]))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: python measure_spread.py FILE.csv")
    main(sys.argv[1])
