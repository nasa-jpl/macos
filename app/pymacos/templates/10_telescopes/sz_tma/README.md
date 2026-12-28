# sz_tma (Python) -- Sphere + Zernike unobscured three-mirror telescope (e5mono-derived)

The Python port of the library's template of the same name. Three tilted base spheres (Kc = 0) set the layout of an
8 m, f/21 telescope at 1 um; M2's fold is found (`confocal_fold`) so that the layout carries no astigmatism linear in
field, each mirror is figured alone for a sharp axial image (`confocal_start`), and one polish over the field
(`optimize_freeform`, the three mirrors together) corrects the rest. The detector is fitted to the field's foci, the
wavefront is read by field, the clearance is checked, the deliverable is saved and read back in a fresh engine
session, and `design_report` writes the report.

## Running it

From the root of the repository:

    python app/pymacos/templates/10_telescopes/sz_tma/sz_tma.py --out DIR [--no-figures]

`DIR` is required; it is created, and a `DIR` that exists and is not empty is refused (exit 2). The deck `sz_tma.in`,
the spec `sz_tma.json` (Python writes JSON where MATLAB writes `.mat`), the report `sz_tma_report.txt` and the
figures are written there. From Python: `main(out_dir, figures=True, **overrides)`; the overrides replace values of
the dict `PARAMS` by name (an unknown name is a `TypeError`); `main` returns the dict `ws` of the variables MATLAB's
script leaves. In `PARAMS`, `R` holds the radii of M1 and M2 and `TBET` the 22.0 and the 25.0 (MATLAB's `R` and
`TBET` end in `R3`, and `R3` is added in `main`; `ws` holds MATLAB's full `R` and `TBET`).

It takes a few minutes (MATLAB: about fourteen).

## Test

`app/pymacos/tests/design/test_d5t_sz_tma.py` (record in `app/pymacos/tests/design/ref/d5/templates/sz_tma/`). See the test file for what is held to rounding
and for any disagreement with MATLAB's record.
