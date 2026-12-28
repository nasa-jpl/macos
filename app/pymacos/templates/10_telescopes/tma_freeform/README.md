# tma_freeform (Python) -- Off-axis unobscured three-mirror freeform designer

The Python port of the library's template of the same name. It seeds a coaxial Korsch TMA, takes an unobscured
off-axis section (eccentric pupil), refigures the three conics and the rigid bodies to the best a three-mirror can
do over the field, then layers freeform Zernike departures on M2 and M3 (radii and conics held), re-optimizes,
verifies that the design is unobscured and saves the deliverable.

## Running it

From the root of the repository:

    python app/pymacos/templates/10_telescopes/tma_freeform/tma_freeform.py --out DIR [--no-figures]

`DIR` is required; it is created, and a `DIR` that exists and is not empty is refused (exit 2). The deck
`tma_freeform.in`, the spec `tma_freeform.json` (Python writes JSON where MATLAB writes `.mat`) and the figures are
written there. From Python: `main(out_dir, figures=True, **overrides)`; the overrides replace values of the dict
`PARAMS` by name (an unknown name is a `TypeError`); `main` returns the dict `ws` of the variables MATLAB's script
leaves.

## What a run gives

The same text as MATLAB's up to stage [3] (files and figures aside). The field map and the orthographic layout
need `view_field_map` and `view_orthoviews`, which the figures slice adds: those blocks print `skipped (...)`.
The before/after field bars are drawn (`tma_freeform_fields.png`).

**Known disagreement with MATLAB's record** (reported, not tuned): stage [3]'s capped 150-iteration solve
(`hold_image` on) ends at another point than MATLAB's (worst field 0.0203 against 0.0200 waves), and everything
after it follows. `app/pymacos/tests/design/test_d5t_tma_freeform.py` marks those four tests `xfail(strict=True)` with the first
differing variable.

## Test

`app/pymacos/tests/design/test_d5t_tma_freeform.py` (record in `app/pymacos/tests/design/ref/d5/templates/tma_freeform/`).
