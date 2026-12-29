#!/bin/bash
# Run one stage script of the MATLAB end-to-end example in its own MATLAB session, in a scratch copy of the
# library's layout, and keep what it printed, the variables it left and the files it wrote.
#   run_e2e_stage.sh LIB OUT REFD5 SCRIPT [FILE ...]
# LIB    = the mmacos library (holds src, design, templates)
# OUT    = a scratch folder (made if absent); the record lands in OUT/rec/SCRIPT
# REFD5  = the folder that holds export_d5_template.m (tests/design/ref/d5): the same recorder as the telescope
#          templates', so the record has the same form
# SCRIPT = s1_telescope, s2_instrument, ...
# FILE   = products of earlier stages the script reads (copied beside it before the run)
# Then: python3 ../d5/pack_d5_templates.py is NOT used as it is (it writes under ref/d5); copy OUT/rec/SCRIPT
# without matlab.log into templates/SCRIPT/ here, and check every text and every string inside the .mat files for
# a machine path (a spec saved by Telescope.save_spec holds the deck's full path in spec.rx_path: reduce it to the
# file name with ../d5/strip_paths_in_mat.m, which changes nothing else).
# Set TMPDIR to a short, empty folder first: MATLAB's figures hang with a long one.
LIB="$1"; OUT="$2"; REFD5="$3"; script="$4"; shift 4
ROOT="$OUT/root_$script"
[ -e "$ROOT" ] && { echo "exists: $ROOT"; exit 2; }
W="$ROOT/templates/80_end_to_end/e2e"
mkdir -p "$W" "$OUT/rec/$script" && cp "$LIB/templates/80_end_to_end/e2e/"*.m "$W/" || exit 2
for f in "$@"; do cp "$f" "$W/" || exit 2; done
ln -s "$LIB/src" "$ROOT/src"; ln -s "$LIB/design" "$ROOT/design"
echo "=== $script START $(date +%T)"
timeout 5400 matlab -batch "addpath('$REFD5'); export_d5_template('$W/$script.m', '$OUT/rec/$script'); exit(0)" > "$OUT/rec/$script/matlab.log" 2>&1
echo "=== $script END exit=$? $(date +%T)"
for f in "$W"/*; do case "$f" in *.m) ;; *) cp "$f" "$OUT/rec/$script/" ;; esac; done
ls "$OUT/rec/$script" | tr '\n' ' '; echo
