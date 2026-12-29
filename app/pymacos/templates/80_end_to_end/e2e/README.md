# 80_end_to_end/e2e (Python) -- the end-to-end example, stage 1: the telescope

The Python port of the first stage of the MATLAB library's end-to-end worked example
(`templates/80_end_to_end/e2e/s1_telescope.m`, with its parameter file `e2e_params.m`). The later stages follow
in this folder as they are ported.

Stage 1 designs the telescope from basic parameters (aperture, both f/numbers, the Cassegrain feed's
magnification, packaging fractions): the first-order Korsch layout, the 90-degree fold behind the primary, a sweep of
the off-axis field bias, the conic solve at the picked bias, a freeform (Zernike) refinement of the three powered
mirrors with field-zone normalization radii, the M1 hole and the true focal plane, three figures, the saved deck, and
the design report with a stage-1 addendum.

## Files

| File | Holds |
|---|---|
| `e2e_params.py` | `e2e_params()`: the dict `P` of every knob of ALL the stages, MATLAB's field names, nesting, values, order and comments |
| `s1_telescope.py` | the stage: `main(out_dir, *, figures=True, **overrides)` and a command line |

## Running it

From the root of the repository:

    python app/pymacos/templates/80_end_to_end/e2e/s1_telescope.py --out DIR [--no-figures]

`DIR` is required; it is created, and a `DIR` that exists and is not empty is refused (exit 2, one line on stderr).
Nothing is written beside the script. From Python, `main(out_dir, figures=True, **overrides)` returns the dict `ws` of
the variables MATLAB's script leaves; `overrides` replace TOP-LEVEL fields of `P` by name (`D_m=...`, `bias_sweep_arcmin=...`;
an unknown name is a `TypeError`).

## What a run writes (in `DIR`)

- `s1_telescope.in`: the deck;
- `s1_telescope.json`: the telescope's spec (the key `spec`, as `Telescope.save_spec` writes it) and, beside it,
  the variables MATLAB saved in `s1_telescope.mat` for stage 2: `P R tsp lay bias r3 r4 lz fa rpt pm r_hole`;
- `s1_report.txt`: the design report and the stage-1 addendum;
- with figures: `s1_views.png`, `s1_wfe_field.png`, `s1_fpmap.png`.

The decks stored in the MATLAB folder (`app/mmacos/templates/80_end_to_end/e2e/`) are older inputs and not what the
stage writes today.

## Reproducibility

Measured between this library and MATLAB on one machine: the conics of stage [3] agree to 7e-7, because the solve
amplifies the last bit of the fitted focal-plane normal (the last singular vector of the foci); the wavefront they give is
not affected at that level.  On another machine the difference has not been measured.

## Time

MATLAB: 405 s (`REF.seconds` of the record). Python: 430 s for one run without figures on 2026-12-28, on a machine
loaded with other jobs (not a performance figure).

## Test and record

`app/pymacos/tests/design/test_e2e_s1_telescope.py` runs the stage in new processes and compares the text, every
variable, the deck, the report and the saved file with MATLAB's record
(`app/pymacos/tests/design/ref/e2e/templates/s1_telescope/`): once with MATLAB's focal-plane normal put in (exact, but
for the wavefront-fit numbers held to rounding), once as a user runs it (every number at a bound measured on this machine;
three numbers differing by more than 1e-3 of their scale are findings, marked `xfail`).
