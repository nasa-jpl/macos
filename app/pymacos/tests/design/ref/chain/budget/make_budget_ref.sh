#!/bin/bash
# Make the SMALL MATLAB record of the error-budget stage: the library's seven-hexagon example
# (app/mmacos/templates/50_sensitivities/e5hex1_budget/run_budget_e5hex1.m, at engine model size 128) run in a
# scratch copy of the library's layout on a 32-point ray grid, and saved stage by stage for the Python tests of
# pymacos.design.runners.run_budget.
#
#   make_budget_ref.sh LIB OUT STEP
# LIB  = the mmacos library (holds src, design, sensitivities, templates); its mex must be built
# OUT  = a scratch folder (made if absent): OUT/root is the copy, OUT/ref the record
# STEP = setup | run        (in this order)
#
# What differs from the library's own files (`setup` writes the edits to OUT/ref/EDITS.diff):
#   e5hex1.in             nGridpts 256 -> 32      (the rows of the Jacobian: five fields times the rays of the grid)
#   run_budget_e5hex1.m   one line added at its end: budget_ref_save_all(ox, T, act, wfs, art, '<OUT>/ref')
# Everything else is the library's file, unchanged; the example's own outputs (csv, report, workbook, figure) land
# beside the copy of the script, never in the library.  Set TMPDIR to a short, empty folder first (MATLAB's figures
# hang with a long one) and run under a memory cap: the run needs about 5 GB.
set -u
LIB="${1:?LIB}"; OUT="${2:?OUT}"; STEP="${3:?STEP}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$OUT/root"; T="$ROOT/templates/50_sensitivities"; W="$T/e5hex1_budget"; SRC="$LIB/templates/50_sensitivities"

case "$STEP" in
setup)
  [ -e "$ROOT" ] && { echo "exists: $ROOT"; exit 2; }
  mkdir -p "$W" "$T/e5hex1" "$OUT/ref" "$OUT/logs" || exit 2
  cp "$SRC/e5hex1_budget/"*.m "$W/" && cp "$SRC/e5hex1/e5hex1.in" "$T/e5hex1/" || exit 2
  for d in src design sensitivities; do ln -s "$LIB/$d" "$ROOT/$d" || exit 2; done
  python3 - "$T" "$OUT/ref" <<'EOF' || exit 2
import sys, os
t, ref = sys.argv[1], sys.argv[2]
p = os.path.join(t, "e5hex1", "e5hex1.in"); s = open(p).read()
old = "nGridpts=  256"
assert s.count(old) == 1, s.count(old)
open(p, "w").write(s.replace(old, "nGridpts=  32"))
p = os.path.join(t, "e5hex1_budget", "run_budget_e5hex1.m"); s = open(p).read()
assert "budget_ref_save_all" not in s
open(p, "w").write(s.rstrip("\n") + "\n\n% the record: what the Python tests need, stage by stage (budget_ref_save_all.m)\n"
                   + "budget_ref_save_all(ox, T, act, wfs, art, '" + ref + "');\n")
EOF
  ( cd "$T" && diff -u --label e5hex1/e5hex1.in --label "e5hex1/e5hex1.in (record)" "$SRC/e5hex1/e5hex1.in" e5hex1/e5hex1.in
    diff -u --label e5hex1_budget/run_budget_e5hex1.m --label "e5hex1_budget/run_budget_e5hex1.m (record)" \
         "$SRC/e5hex1_budget/run_budget_e5hex1.m" e5hex1_budget/run_budget_e5hex1.m ) | sed "s#$OUT/ref#<OUT>/ref#g" > "$OUT/ref/EDITS.diff"
  cp "$T/e5hex1/e5hex1.in" "$OUT/ref/"
  echo "setup done: $W"; grep -c '^[-+][^-+]' "$OUT/ref/EDITS.diff"
  ;;
run)
  [ -f "$W/run_budget_e5hex1.m" ] || { echo "run setup first"; exit 2; }
  echo "=== budget START $(date +%T)"
  ( cd "$W" && matlab -batch "addpath('$HERE'); t0 = tic; run('$W/run_budget_e5hex1.m'); fprintf('budget ref: finished in %.1f min\n', toc(t0)/60); exit(0)" ) > "$OUT/logs/budget.log" 2>&1
  echo "=== budget END exit=$? $(date +%T)"; tail -3 "$OUT/logs/budget.log"
  for f in e5hex1_budget.csv e5hex1_budget_report.txt; do
    [ -f "$W/$f" ] && sed "s#$W#<HERE>#g; s#$T#<HERE>/..#g" "$W/$f" > "$OUT/ref/$f"      # texts: the work folder written as <HERE>
  done
  ls -la "$OUT/ref"
  ;;
*) echo "STEP = setup | run"; exit 2 ;;
esac
