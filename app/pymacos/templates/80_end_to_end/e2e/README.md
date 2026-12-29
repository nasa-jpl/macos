# 80_end_to_end/e2e (Python) -- the end-to-end example, stages 1 and 2: the telescope and the imaging instrument

The Python port of the first two stages of the MATLAB library's end-to-end worked example
(`templates/80_end_to_end/e2e/s1_telescope.m` and `s2_instrument.m`, with their parameter file `e2e_params.m`). The later
stages follow in this folder as they are ported.

Stage 1 designs the telescope from basic parameters (aperture, both f/numbers, the Cassegrain feed's
magnification, packaging fractions): the first-order Korsch layout, the 90-degree fold behind the primary, a sweep of
the off-axis field bias, the conic solve at the picked bias, a freeform (Zernike) refinement of the three powered
mirrors with field-zone normalization radii, the M1 hole and the true focal plane, three figures, the saved deck, and
the design report with a stage-1 addendum.

## Files

| File | Holds |
|---|---|
| `e2e_params.py` | `e2e_params()`: the dict `P` of every knob of ALL the stages, MATLAB's field names, nesting, values, order and comments |
| `s1_telescope.py` | stage 1: `main(out_dir, *, figures=True, **overrides)` and a command line |
| `s2_instrument.py` | stage 2: `main(out_dir, s1_json, *, figures=True, **overrides)` and a command line |

## Running it

From the root of the repository:

    python app/pymacos/templates/80_end_to_end/e2e/s1_telescope.py --out DIR [--no-figures]

`DIR` is required; it is created, and a `DIR` that exists and is not empty is refused (exit 2, one line on stderr).
Nothing is written beside the script. From Python, `main(out_dir, figures=True, **overrides)` returns the dict `ws` of
the variables MATLAB's script leaves; `overrides` replace TOP-LEVEL fields of `P` by name (`D_m=...`, `bias_sweep_arcmin=...`;
an unknown name is a `TypeError`).

## Stage 2: the imaging instrument

Stage 2 reads stage 1's `s1_telescope.json`, rebuilds the telescope with its solved conics and freeform figures, and appends
the relay that widens the corrected field to the half-field `P['inst']['fov_arcmin']`: for `P['inst']['type'] == 'offner'` a
concentric ring-field 1:1 Offner relay behind a flat routing fold, for `'zigzag'` the three-mirror bench relay (both branches
are ported; the example's parameters run the Offner one). It solves the field-zone normalization radii, a joint freeform
field solve, singular-value-decomposition solves on the weak corrector and the polish set, a two-pass field-center search
(the chief ray is moved to the centroid of the region under 0.02 waves on a +-3' map), places the detector, and writes the
deck, the design report with a stage-2 addendum and three figures.

Run it after stage 1:

    python app/pymacos/templates/80_end_to_end/e2e/s2_instrument.py --s1 DIR1/s1_telescope.json --out DIR2 [--no-figures]

`DIR2` is new or empty (exit 2 and one line on stderr otherwise, as for stage 1) and a missing `--s1` file is refused the
same way. A run writes in `DIR2`: `s2_instrument.in` (the deck); `s2_instrument.json` (the telescope's spec under the key
`spec` and, beside it, the variables MATLAB saved in `s2_instrument.mat`: `P r3 r4 r4b lz fa rpt pm relay r4w r4c r_hole d0
d4 d4e dx0 dx1 dx2 r5w r5c d5a`); `s2_report.txt`; and with figures `s2_views.png`, `s2_wfe_field.png`, `s2_fpmap.png`. From
Python, `main(out_dir, s1_json, figures=True, **overrides)` returns the dict `ws` of the variables MATLAB's script leaves.

The M4 distortion solve of section [4e] (a damped least-squares step on the chief-ray Jacobian, taken only when the
distortion is at or over 100 um) uses numpy's `linalg.solve` and 2-norm: no function of the package reproduces MATLAB's last bit
for a 15 x 15 solve or the 2-norm of a matrix, and the recorded run does not take that branch (it prints `M4 corrector stands
down` in both passes).

## What a stage-1 run writes (in `DIR`)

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

## Reproducibility of stage 2

Stage 2 makes about twenty solves through a singular value decomposition (`zern_jacobian_solve`), and numpy's is not
MATLAB's to the last bit, so its numbers are not equal to MATLAB's. The test holds, started from MATLAB's own stage-1 numbers:
every printed decision (a rank, a step scale, a pass count, the count of map points under 0.02 waves, a branch) equal to
MATLAB's, the lines before section [3] equal on the machine of the record, and every number at a bound measured there. One run
on the machine of the record (2026-12-29) took MATLAB's path and its numbers differed from MATLAB's by at most 5e-5 of their
scale (4.8e-5); one run on an Apple-silicon Mac (2026-12-29) took it too, at most 9.1e-5 of max(scale, 1e-3). Off the machine of the record the bounds are 100 times those measured there, and the machine spread
of `machine_spread.py` (2.73e-4) also accepts a number.

## Time

Stage 1: MATLAB 405 s (`REF.seconds` of the record). Python: 430 s for one run without figures on 2026-12-28. Both on
machines loaded with other jobs (not performance figures).
Stage 2: MATLAB 4192 s (`REF.seconds` of the record; the machine was loaded with other jobs, so this is no performance figure
either). Python: 2514 s for one run with figures on 2026-12-29, started from MATLAB's stage-1 numbers, on a machine loaded with
other jobs (four MATLAB sessions were running; not a performance figure).

## Test and record

`app/pymacos/tests/design/test_e2e_s1_telescope.py` runs the stage in new processes and compares the text, every
variable, the deck, the report and the saved file with MATLAB's record
(`app/pymacos/tests/design/ref/e2e/templates/s1_telescope/`): once with MATLAB's focal-plane normal put in (exact, but
for the wavefront-fit numbers held to rounding), once as a user runs it (every number at a bound measured on this machine;
three numbers differing by more than 1e-3 of their scale are findings, marked `xfail`).

`app/pymacos/tests/design/test_e2e_s2_instrument.py` runs stage 2 once, in a new process, started from MATLAB's `s1_telescope.mat`
written as the JSON of stage 1 (`e2e_common.write_s1_record_json`), and compares the printed text (every decision exactly,
every number at a bound), every variable of `REF.ws`, the deck, the report and the saved file with MATLAB's record
(`app/pymacos/tests/design/ref/e2e/templates/s2_instrument/`).
