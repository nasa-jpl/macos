# freeform_unobscured (Python) -- Sphere + Zernike (freeform) unobscured telescope, visible band

The Python port of the library's template of the same name: the 3-mirror front end of a 3+n visible telescope
(8 m, 500 nm). A tilted-sphere layout whose M2 fold is found for no linear astigmatism (`confocal_fold`), each mirror
figured alone (`confocal_start`), then one freeform polish over the field (`optimize_freeform`). The true focal plane
is fitted to a grid of field foci, the field map and the clearance are read, the deliverable is saved and read back
in a fresh engine session, and `design_report` writes the report.

## Running it

From the root of the repository:

    python app/pymacos/templates/10_telescopes/freeform_unobscured/freeform_unobscured.py --out DIR [--no-figures]

`DIR` is required; it is created, and a `DIR` that exists and is not empty is refused (exit 2). The deck
`freeform_unobscured.in`, the spec `freeform_unobscured.json` (Python writes JSON where MATLAB writes `.mat`), the
report `freeform_unobscured_report.txt` and the figures are written there. From Python:
`main(out_dir, figures=True, **overrides)`; the overrides replace values of the dict `PARAMS` by name (an unknown
name is a `TypeError`); `main` returns the dict `ws` of the variables MATLAB's script leaves.

It takes a few minutes (MATLAB: about nine).

## Test

`app/pymacos/tests/design/test_d5t_freeform_unobscured.py` (record in `app/pymacos/tests/design/ref/d5/templates/freeform_unobscured/`). See the test file for
what is held to rounding and for any disagreement with MATLAB's record.
