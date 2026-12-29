# offset_imager (Python) -- wide-field imager with an offset field

The Python side of the library's offset imager: a five-stage design flow for a wide field box that must sit far off
the optical axis (packaging, stray light or scan geometry demand it), and what each class of design freedom buys back.
Stage 1 solves a coaxial three-mirror imager at the on-axis box; stage 2 puts the same mirrors at the offset box (the
focal plane refit only); stage 3 re-solves the symmetric surfaces at the offset; stage 4 opens mirror tilts and
decenters under the constraint set; stage 5 replaces the aspheres by Zernike departures. The code is in the package,
`pymacos.design.oi` (`app/pymacos/src/pymacos/design/oi/`); `offset_imager.py` here is a thin script that calls it,
and `t4smoke.json` holds the overrides of the small instance the tests use.

## Run it yourself

From the root of the repository:

    python app/pymacos/templates/10_telescopes/offset_imager/offset_imager.py --out DIR [--over FILE.json] [--stages N ...] [--iters N] [--dry-run]

The script passes the command line on unchanged to `python -m pymacos.design.oi`, which takes the same options; the
exit codes and the messages are the package's.

| Option | Meaning |
|---|---|
| `--out DIR` | the folder the run writes into. There is no default folder: without `--out` (and without `outdir` in the overrides) the run exits 2 with one line on stderr. A folder that already holds a result (a file ending `_run.mat`, `_run.npz` or `_REPORT.md`) is refused. |
| `--over FILE.json` | one JSON object of parameter names and values that replace the defaults (a list is a row vector, `null` is MATLAB's `[]`). An unknown name is an error. Without it the defaults run: the challenge instance. |
| `--stages N ...` | the stages to run (1 to 5), replacing the file's `stages`. |
| `--iters N` | sets `gn_iters`, the cap of every stage's solve. |
| `--dry-run` | prints the parameters and the variable names of each stage, and runs nothing: no engine, no file written (the output folder is still checked). |

A run writes into DIR, with `TAG` the parameter `tag`:

| File | What it is |
|---|---|
| `TAG_s1.in` to `TAG_s5.in` | the prescription of each stage that ran |
| `TAG_REPORT.md` | the report: one section a stage, the gates, and the ladder table |
| `TAG_run.npz` and `TAG_run.json` | the state of the run (the parameters, each stage's design, map, gates and history), written after every stage |
| `TAG_run.log` | what the run printed |

A run whose first stage is not 1 is refused: stage 2 and the later stages raise an error that says the stage needs the design of the stage before it and that the stages must run from 1 (`run.py`, `need`). When a middle stage is left out (for example `--stages 1 3`), the next stage starts from the last design that was made.

## The parameters

Every field of `pymacos.design.oi.params.defaults()`, which are the defaults of `offset_imager_params.m`. Lengths in
meters, angles in degrees.

| Name | Default | Unit | Meaning |
|---|---|---|---|
| `name` | `'rodgers3'` | | name of the instance; it heads the report |
| `tag` | `'oi'` | | prefix of the files the run writes |
| `EPD_m` | 0.075 | m | entrance pupil (input beam) diameter |
| `Fno` | 4.0 | | working focal ratio; the focal length `EFL_m = EPD_m * Fno` is held exactly at every solve iterate (derived, not set) |
| `lambda_m` | 1.0e-6 | m | scoring wavelength |
| `box_deg` | [20, 20] | deg | the field box, full widths in X and Y |
| `offset_deg` | 22 | deg | Y angle of the box center (0 is an on-axis box) |
| `nsolve` | 3 | count | the solve set is an `nsolve` by `nsolve` grid over the box; it should be odd (the exit-direction condition is imposed on the field nearest the center) |
| `map_n` | 11 | count | the dense scoring and report map is `map_n` by `map_n` |
| `z_m1_m` | 0.6649568 | m | global z of the M1 vertex (the beam enters along +z) |
| `spacings_m` | [-0.7228968, 0, 0.7408280] | m | signed thicknesses M1 to stop, stop to M2, M2 to M3 (negative: the beam travels along -z); the defaults put the stop on the M2 plane |
| `bfd_m` | `None` | m | `None`: back focus free (the focal plane is posed at the traced focus); a value pins the thickness |
| `exit_dir` | `None` | | `None`: the exit chief direction is only reported; a unit vector pins it (a three-mirror train exits reversed, so "exit beam horizontal" with the beam entering along +z is `[0, 0, -1]`) |
| `exit_tol_deg` | 1.0 | deg | tolerance of the exit-direction gate |
| `exit_wt` | 1e4 | nm per deg | weight of the exit-direction residual (an equality solved in the least-squares sense from stage 3 on) |
| `clear_m` | [0.050, 0.035] | m | clearance requirements between each beam leg and every mirror edge not on that leg; the order is free (the smallest is the hard limit, the largest the warning level) |
| `clear_footprint` | `'disk'` | | the clearance glass model: `'disk'` (footprint center and 1.15 times its radius, the model of record) or `'hull'` (the 1.15-scaled convex hull); the solve and the report gates share it |
| `s1_target_nm` | `None` | nm | caps the stage 1 on-axis depth; `None` solves to the iteration cap. At a large offset an uncapped stage 1 can leave the offset box with no traceable ray |
| `nsolve_s5` | `None` | count | stage 5 only: the solve grid size; `None` uses `nsolve` |
| `stages` | [1, 2, 3, 4, 5] | | the stages to run; the first must be 1 (the run is refused otherwise), and a stage left out in the middle is skipped: the next one starts from the last design made |
| `zern_modes` | [1, 4, 9, 10, 11, 12, 13, 19, 20, 21, 22, 23, 24, 25, 33 to 41] | | the stage 5 Zernike set (BornWolf engine mode numbers): the x-symmetric terms to the eighth radial order with piston carried; power (5) and tilts (2, 3) are held out |
| `model` | 256 | count | the engine's model size |
| `sampling` | 41 | count | grid points across the pupil for every reported map (41 gives about 1184 rays) |
| `solve_sampling` | 21 | count | grid points inside the solve loop only |
| `seed_R1_m` | 8.8 | m | M1 radius for the first-order seed (the third first-order condition beside the focal length and zero Petzval sum) |
| `seed_R_m` | `None` | m | `None`, or all three seed radii (signed): R1 replaces `seed_R1_m`, and R2 and R3 pick the branch of the two roots |
| `hold_R1` | `False` | | `True` freezes R1 in stages 1 and 3 |
| `gn_iters` | 12 | count | cap on the damped Gauss-Newton iterations of every stage |
| `outdir` | `''` | | the output folder; `--out` sets it |

## What is not in Python

Found by reading the MATLAB folder (`app/mmacos/templates/10_telescopes/offset_imager/`) and the package; nothing below
has a Python name in `app/pymacos/src` or `app/pymacos/templates`.

| MATLAB file | What it does there | In Python |
|---|---|---|
| `oi_story.m` | the whole story in one call: the ladder, two counter-designs (sphere plus Zernike from the start; stage 5 with power and y-tilt released) and the `TAG_STORY.md` manifest | not ported. This template runs the ladder, `offset_imager.m`'s part, only |
| `oi_walk.m` | solves a hard instance by walking `box_deg` open from a narrow box, each step warm-started from the one before | not ported |
| `oi_demo_step.m` | one warm-started step off a finished walk, with a predicted outcome stated first; it reads the committed `t5_walk` record | not ported |
| `oi_demo_show.m` | renders an `oi_demo_step` result on screen | not ported |
| `oi_layout_fig.m`, `oi_map_fig.m` | the per-stage figures (`TAG_sN_layout.png`, `TAG_sN_fields.png`, `TAG_sN_map.png`) | not drawn. The run prints "figures are not made by this port; the report names the files they will have". The numbers of the map (`oi_map_fig.m` without the drawing) are `oi_map` in `oi/map.py` |
| `run_t4.m`, `run_t5_endgame.m`, `run_t5r.m`, `run_t5_walk.m`, `run_oi_demo.m` | the drivers of the second instrument (t4), of the t5 clearance end game, of the t5 redemption run, of the t5 walk, and the batch launcher of the demo | not ported. The small instance of the tests, `t4smoke.json`, is not `run_t4.m`'s |
| `demo_adjacent/`, `t4_wide/`, `t5_*/` | the committed run records of those drivers | not copied |

The other `oi_*.m` files are the package's modules: `oi_paraxial`, `oi_seed` and `oi_close` are in `oi/firstorder.py`,
`oi_apply_fpa` and `oi_fieldset` in `oi/geometry.py`, `oi_deck` in `oi/deck.py`, `oi_gates` in `oi/gates.py`,
`oi_solve` in `oi/solve.py` and `oi_zern_seed` in `oi/zern.py`.

## Run time

Measured on 2026-12-28, the whole ladder (five stages), one run each, both machines busy with other jobs:

| Instance | Apple-silicon Mac (M4 Pro) | Linux x86-64 (Core Ultra 7 255H), engine of that morning |
|---|---|---|
| the small instance (`t4smoke.json`: 7 iterations a stage, a 5 x 5 map) | 4 minutes | 1 hour 49 minutes |
| the default, the challenge instance (12 iterations a stage, an 11 x 11 map) | 12 minutes | 3 hours 15 minutes |

Most of that Linux time was not the solve. The engine freed and allocated its ray arrays again at every
prescription load, and this flow loads a prescription for every aimed trace, about 320 times in one stage-1
iteration of the small instance. With the binding as it is built on Linux a load cost 0.3 to 0.5 s; on the Mac it
costs 0.004 s. The engine was changed the same day to keep those arrays across a load: 40 loads of one deck went
from 15.3 s to 2.0 s on Linux (0.15 s on the Mac), and one stage-1 iteration from 175 s to 44 s (5.7 s on the Mac),
with the same result. The whole ladder has not been timed again on Linux since the change. The fix list has what
is left (`devnotes/FIXLIST_PYTHON_DESIGN_LAYER.md`, item C12).

## What a result means on a hard instance

On the small instance the solve path depends far less on the last place of one input than it did. Until 2026-12-28 the
exit-pupil anchor was the crossing of two chief rays 1e-5 rad apart, formed with a denominator `1 - b^2` that kept five
of sixteen digits, and a change of one unit in the last place of one input changed the result at the iteration cap.
Stage 1's merit after its seven iterations, with nothing changed but one such bit or the machine, was 878, 19.6, 228
and 52.9 nm on Linux and 38.6 nm in the MATLAB library's own record. The denominator is now `|d1 x d2|^2` (`sin2_`, in
the MATLAB library and in `pymacos.design.oi`): the same four runs give 22.27, 22.10, 22.32 and 22.36 nm on Linux (a spread of 1.2 %: the last iteration there is in
mid-descent, 2,000 nm to 22 nm in one step), and
the MATLAB library's record, remade on the fixed library, 22.296 nm. Run to the solver's own stall rule (9
iterations) the four give 18.128807, 18.128764, 18.128809 and 18.128799 nm, equal to 2.5 parts in a million. After ONE iteration Python and MATLAB
agree to 2e-10 relative in all seven stored cases. Not repeated on the Mac since the fix; the Mac values of 49.1, 60.1 and
42.2 nm belong to the old denominator. A stage that stops at its iteration cap is still one sample of a search, not the
design's value: give the solve more iterations (`--iters`) before a number is quoted. The statement that on the default
instance stages 1 and 2 reproduce to the printed digit on both machines and the later stages do not was measured with
the old denominator and has not been repeated. The fix list has it (item A69).

## Tests

`app/pymacos/tests/design/test_d2a_*.py` (first order, closure, deck, state and parameters), `test_d2b_*.py` (score,
clearance, gates, map, Zernike seed) and `test_d2c_*.py` (solver, driver, report, command line), against the records of
two MATLAB runs of the small instance in `app/pymacos/tests/design/ref/d2/` (its `README.md` lists them). The
command line of this template is tested without the engine in `app/pymacos/tests/design/test_oi_template.py`:
`--dry-run` through the script prints what `python -m pymacos.design.oi` prints, the `t4smoke.json` values are the
parameters printed, and a missing `--out` gives the package's exit code and message.
