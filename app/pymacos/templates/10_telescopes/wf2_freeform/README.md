# wf2_freeform (Python) -- Wide-field two-mirror freeform designer

The Python port of the library's template of the same name. It builds an aplanatic Ritchey-Chretien and shows what a
freeform Zernike departure on the secondary buys, holding every radius and conic: (A) at a single off-axis field the
freeform nulls the astigmatism the conics leave behind; (B) over a wide symmetric field it extends the
diffraction-limited field only modestly (a third mirror is needed for more).

## Running it

From the root of the repository:

    python app/pymacos/templates/10_telescopes/wf2_freeform/wf2_freeform.py --out DIR [--no-figures]

`DIR` is required; it is created, and a `DIR` that exists and is not empty is refused (exit 2). The deck
`wf2_freeform.in`, the spec `wf2_freeform.json` (Python writes JSON where MATLAB writes `.mat`) and the figures are
written there. From Python: `main(out_dir, figures=True, **overrides)`; the overrides replace values of the dict
`PARAMS` by name (an unknown name is a `TypeError`); `main` returns the dict `ws` of the variables MATLAB's script
leaves (MATLAB's function handle `mk` is the local function `mk` of `main`, not in `ws`).

## What a run gives

The same text as MATLAB's (files and figures aside). The field map and the orthographic layout need
`view_field_map` and `view_orthoviews`, which the figures slice adds: those blocks print `skipped (...)`. The
before/after field curve is drawn (`wf2_freeform_fieldcurve.png`).

## Test

`app/pymacos/tests/design/test_d5t_wf2_freeform.py` (record in `app/pymacos/tests/design/ref/d5/templates/wf2_freeform/`).
