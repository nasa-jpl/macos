# ref/chain -- MATLAB's small record of the analysis chain

What MATLAB made of stages 4 to 7 of the end-to-end example (`app/mmacos/templates/80_end_to_end/e2e/`: the
sensitivities, laser metrology, the comparison of the linear model with the engine, and the simulator), kept for the
tests of the Python runners (`pymacos.design.runners`, `tests/design/test_runners_*.py`).

It is a SMALL record on purpose: the library's example runs these stages at engine model size 512 on a 128-point ray
grid, where one Jacobian is 59,750 rows and the files are 170 MB. This record was made at model size 128 on a
32-point ray grid: a Jacobian is 3,326 rows (five fields of 665 or 666 rays) and the whole folder is 12 MB, so every
test runs from a fresh checkout.

## How it was made (2026-12-29, MATLAB R2026a on Linux, the gfortran engine)

`make_chain_ref.sh LIB OUT STEP`, steps `setup`, `4`, `5`, `6`, `7`, `export`, in that order (its header says what
each argument is). It copies the stage scripts and the committed seven-segment deck into a scratch copy of the
library's layout, makes the edits below, runs each stage in its own MATLAB session, and exports the products with
`chain_ref_export.m`. MATLAB took 9.2, 69.9, 4.1 and 14.6 minutes for stages 4 to 7; stage 5's time is its layout
search, which the smaller model does not shorten.

The edits, all of them (`EDITS.diff` holds the first four as a diff against the library's files):

| File | Edit | Why |
|---|---|---|
| `e2e_pie.in` | `nGridpts` 128 to 32 | the rows of a Jacobian are five fields times the rays of this grid |
| `e2e_params.m` | `P.seg.model_size` 512 to 128, `P.seg.grid_npts` 128 to 32 | the small engine model |
| `s4_jacobians.m` | `'ng'` 256 to 64 | the grid-influence basis, in step with the model |
| `s5_met.m` | the promoted preset is written beside the script | the library's line writes into the library's own `design/runners/presets` |
| `s7_simulate_ref.m` | `s7_simulate.m` with `s7_simulate_ref.patch` | it also saves the simulator's inputs (`s7_inputs.mat`, plain -v7) and runs a third scenario, B0 (B with the grid states zero), so that a port can be driven with MATLAB's own random draws |

Everything else is the library's file, unchanged.

## What is here

| File | Holds |
|---|---|
| `e2e_pie.in`, `e2e_pieHx.m` | the deck the stages ran (the library's committed seven-segment deck with the 32-point ray grid) and its segment frames |
| `s4_ref.mat` | stage 4: the rigid-body, figure-mode and grid-influence Jacobians (`ox_`, `oz_`, `og_` and the same from the runner's own file as `sens_`), 3,326 rows by 90, 56 and 42 columns, with their row tables and names |
| `s4_grid.in`, `s4_jacobians.fp.json`, `s4_report.txt` | the grid-augmented deck stage 4 wrote, its fingerprint, its report |
| `s5_ref.mat` | stage 5: the metrology products (`dedx`, `dldx`, the optimized layout, the gains, the merits, the Monte Carlo) |
| `e2e_pie_met.in`, `e2e_pie_metopt.in`, `e2e_pie_met_preset.mat`, `e2e_pie_met.fp.json`, `s5_report.txt` | the decks with the as-built and the optimized metrology, the layout preset, the fingerprint, the report |
| `s6_ref.mat`, `s6_report.txt` | stage 6: the poke table and the linear model's products |
| `s7_ref.mat`, `s7_inputs_ref.mat`, `s7A_report.txt`, `s7B_report.txt`, `s7B0_report.txt` | stage 7: the three simulator runs (`A_`, `B_`, `B0_`) and the inputs that drive them |
| `CONTENTS.txt` | every variable of the five `.mat` files: size, class, and the MATLAB file and field it came from |

In the `.mat` files a nested struct `S.a.b` is the variable `S_a_b`, a numeric cell `C{k}` is `C_k` (the header of
`chain_ref_export.m` has the rules). In every text and every string of the `.mat` files the scratch folder is
written `<HERE>`.

## What the record does not hold

The figures, the movies and the per-element pages the stages draw; stage 3 (the segmentation); the error budget
(`run_budget`), which has a record of its own. A comparison at the library's own size (model 512) is not kept here:
its files are too large for the repository.
