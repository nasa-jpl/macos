#!/bin/bash
# Run each telescope template in its own MATLAB session, in a scratch copy of the library's layout.
#   run_d5_templates.sh LIB OUT REFDIR [NAME/SCRIPT ...]
# LIB = the mmacos library (holds src, design, templates); OUT = a new scratch folder;
# REFDIR = folder holding export_d5_template.m
# An item NAME/SCRIPT+OTHER is a script that reads the geometry file another script (OTHER, a search)
# wrote beside itself: that file is copied in from OTHER's record first.  The record of OTHER is looked
# for in $DEPREC (default: OUT/rec), so OTHER comes earlier in the list or was run before.
LIB="$1"; OUT="$2"; REFDIR="$3"; shift 3
LIST=("$@")
if [ ${#LIST[@]} -eq 0 ]; then
LIST=(rc_onaxis/rc_onaxis rc_unobscured/rc_unobscured tma_offaxis/tma_offaxis tma_onaxis/tma_onaxis
 tma_widefield/example_tma_widefield tma_freeform/tma_freeform wf2_freeform/wf2_freeform
 design_layer_api/example_telescope_design design_layer_api/example_telescope_align
 tma_3plus1/tma_3plus1 tma_3plus1/tma_3plus1_aoi_search tma_3plus1/tma_3plus1_optimize+tma_3plus1_aoi_search
 tma_centered/tma_centered tma_centered/tma_centered_fold_search tma_centered/tma_centered_foldfp+tma_centered_fold_search
 tma_unobscured/tma_unobscured_search tma_unobscured/tma_unobscured+tma_unobscured_search
 sz_tma/sz_tma freeform_unobscured/freeform_unobscured)
fi
mkdir -p "$OUT/rec" || exit 2
for item in "${LIST[@]}"; do
  name="${item%%/*}"; script="${item##*/}"; dep=""
  case "$script" in *+*) dep="${script##*+}"; script="${script%%+*}" ;; esac
  # one scratch root for each script, so that each run's files stay apart
  ROOT="$OUT/root_$script"
  [ -e "$ROOT" ] && { echo "exists: $ROOT"; exit 2; }
  W="$ROOT/templates/10_telescopes/$name"
  mkdir -p "$W" && cp "$LIB/templates/10_telescopes/$name/"*.m "$W/" || exit 2
  ln -s "$LIB/src" "$ROOT/src"; ln -s "$LIB/design" "$ROOT/design"
  if [ -n "$dep" ]; then cp "${DEPREC:-$OUT/rec}/$dep/"*_geometry.mat "$W/" || { echo "no geometry file from $dep"; exit 2; }; fi
  mkdir -p "$OUT/rec/$script"
  echo "=== $item START $(date +%T)"
  timeout 5400 matlab -batch "addpath('$REFDIR'); export_d5_template('$W/$script.m', '$OUT/rec/$script'); exit(0)" > "$OUT/rec/$script/matlab.log" 2>&1
  echo "=== $item END exit=$? $(date +%T)"
  # keep what the template wrote beside itself
  for f in "$W"/*; do case "$f" in *.m) ;; *) cp "$f" "$OUT/rec/$script/" ;; esac; done
  ls "$OUT/rec/$script" | tr '\n' ' '; echo
done
echo ALL DONE
