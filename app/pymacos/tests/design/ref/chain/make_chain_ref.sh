#!/bin/bash
# Make the SMALL MATLAB record of the analysis chain: stages 4 to 7 of the end-to-end example
# (app/mmacos/templates/80_end_to_end/e2e: sensitivities, laser metrology, comparison, simulator), run in a scratch
# copy of the library's layout at engine model size 128 on a 32-point ray grid, so that the record is a few MB and
# the Python tests of pymacos.design.runners run from a fresh checkout.
#
#   make_chain_ref.sh LIB OUT STEP
# LIB  = the mmacos library (holds src, design, sensitivities, templates); its mex must be built
# OUT  = a scratch folder (made if absent): OUT/root is the copy, OUT/ref the record
# STEP = setup | 4 | 5 | 6 | 7 | export     (in this order, one at a time; each MATLAB run in its own session)
#
# What differs from the library's own stage scripts (the record's edits; `setup` writes them to OUT/ref/EDITS.diff):
#   e2e_pie.in        nGridpts 128 -> 32                       (rows of a Jacobian: 5 fields x the rays of the grid)
#   e2e_params.m      P.seg.model_size 512 -> 128, P.seg.grid_npts 128 -> 32
#   s4_jacobians.m    'ng', 256 -> 64                          (the grid-influence basis)
#   s5_met.m          the promoted preset is written beside the script, not into the library's design/runners
#   s7_simulate_ref.m s7_simulate.m with s7_simulate_ref.patch: it also saves the simulator's inputs (plain -v7) and
#                     runs scenario B0 (B with the grid states zero)
# Everything else is the library's file, unchanged.  Set TMPDIR to a short, empty folder first (MATLAB's figures hang
# with a long one), and run each step under a memory cap: a step needs about 5 GB.
set -u
LIB="${1:?LIB}"; OUT="${2:?OUT}"; STEP="${3:?STEP}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$OUT/root"; W="$ROOT/templates/80_end_to_end/e2e"; SRC="$LIB/templates/80_end_to_end/e2e"

case "$STEP" in
setup)
  [ -e "$ROOT" ] && { echo "exists: $ROOT"; exit 2; }
  mkdir -p "$W" "$OUT/ref" "$OUT/logs" || exit 2
  cp "$SRC"/*.m "$SRC/e2e_pie.in" "$SRC/e2e_pieHx.m" "$W/" || exit 2
  [ -f "$SRC/flat256.txt" ] && cp "$SRC/flat256.txt" "$W/"
  for d in src design sensitivities; do ln -s "$LIB/$d" "$ROOT/$d" || exit 2; done
  python3 - "$W" <<'EOF' || exit 2
import sys, os
w = sys.argv[1]
def rep(name, pairs):
    p = os.path.join(w, name); s = open(p).read()
    for old, new in pairs:
        assert s.count(old) == 1, (name, old, s.count(old))
        s = s.replace(old, new)
    open(p, "w").write(s)
rep("e2e_pie.in", [("nGridpts=  128", "nGridpts=  32")])
rep("e2e_params.m", [("    'model_size',     512);     % segmented stages need the big model",
                      "    'model_size',     128);     % segmented stages need the big model"),
                     ("    'grid_npts',      128, ...  % segmented-source sampling (e5-corpus",
                      "    'grid_npts',      32, ...  % segmented-source sampling (e5-corpus")])
rep("s4_jacobians.m", [("'ng', 256, ...", "'ng', 64, ...")])
rep("s5_met.m", [("pdir = fullfile(fileparts(which('run_met')), 'presets');", "pdir = fullfile(here, 'presets');")])
EOF
  ( cd "$W" && cp s7_simulate.m s7_simulate_ref.m && patch -s s7_simulate_ref.m "$HERE/s7_simulate_ref.patch" ) || exit 2
  ( cd "$W" && for f in e2e_pie.in e2e_params.m s4_jacobians.m s5_met.m; do diff -u --label "$f" --label "$f (record)" "$SRC/$f" "$f"; done ) > "$OUT/ref/EDITS.diff"
  cp "$W/e2e_pie.in" "$W/e2e_pieHx.m" "$OUT/ref/"
  echo "setup done: $W"; grep -c '^[-+][^-+]' "$OUT/ref/EDITS.diff"
  ;;
4|5|6|7)
  case "$STEP" in 4) s=s4_jacobians ;; 5) s=s5_met ;; 6) s=s6_compare ;; 7) s=s7_simulate_ref ;; esac
  [ -f "$W/$s.m" ] || { echo "run setup first"; exit 2; }
  echo "=== $s START $(date +%T)"
  ( cd "$W" && matlab -batch "t0 = tic; run('$W/$s.m'); fprintf('chain ref: %s finished in %.1f min\n', '$s', toc(t0)/60); exit(0)" ) > "$OUT/logs/$s.log" 2>&1
  echo "=== $s END exit=$? $(date +%T)"; tail -4 "$OUT/logs/$s.log"
  ;;
export)
  ( cd "$W" && matlab -batch "addpath('$HERE'); addpath('$LIB/src'); chain_ref_export('$W', '$OUT/ref'); exit(0)" ) > "$OUT/logs/export.log" 2>&1
  echo "=== export exit=$?"; tail -2 "$OUT/logs/export.log"
  for f in s4_grid.in e2e_pie_met.in e2e_pie_metopt.in s4_jacobians.fp.json e2e_pie_met.fp.json \
           s4_report.txt s5_report.txt s6_report.txt s7A_report.txt s7B_report.txt s7B0_report.txt; do
    [ -f "$W/$f" ] && sed "s#$W#<HERE>#g" "$W/$f" > "$OUT/ref/$f"      # a text: the work folder written as <HERE>
  done
  [ -f "$W/e2e_pie_met_preset.mat" ] && cp "$W/e2e_pie_met_preset.mat" "$OUT/ref/"       # binary: copied as it is
  ls -la "$OUT/ref"
  ;;
*) echo "STEP = setup | 4 | 5 | 6 | 7 | export"; exit 2 ;;
esac
