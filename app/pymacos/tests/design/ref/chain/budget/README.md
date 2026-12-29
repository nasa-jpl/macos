# ref/chain/budget -- MATLAB's small record of the error-budget stage

What MATLAB made of the library's seven-hexagon error-budget example
(`app/mmacos/templates/50_sensitivities/e5hex1_budget/run_budget_e5hex1.m`: a rigid-body harvest of eleven bodies
at engine model size 128, then `run_budget` with wavefront control of the primary segments and the secondary),
saved stage by stage for the tests of the Python `run_budget` (`pymacos.design.runners`).

It is small on purpose: the example's deck asks for a 256-point ray grid; this record was made on a 32-point
grid, so the Jacobian is 2,785 rows by 66 columns (five fields) and the folder is under 1 MB.

## How it was made (2026-12-29, MATLAB R2026a on Linux, the gfortran engine; 4 minutes)

`make_budget_ref.sh LIB OUT STEP`, steps `setup` and `run` (its header says what each argument is). Two edits,
kept in `EDITS.diff`: the deck's `nGridpts` 256 to 32, and one line added at the end of the example script that
calls `budget_ref_save_all.m`. Everything else is the library's file, unchanged.

The run's own summary: total 2.585 nm after control by the covariance and 2.591 nm by 1,000 Monte Carlo draws
with the controller in the loop; 235.6 nm before control. (The example at its own grid gives 2.567 nm and
236.2 nm.)

## What is here

| File | Holds |
|---|---|
| `e5hex1.in` | the deck the example ran (the library's, with the 32-point ray grid) |
| `ref_harvest.mat` | the harvest as `run_budget` received it: `dwdxall`, the channel names, the row tables, the nominal wavefront, the units |
| `ref_spec.mat` | the group table as columns, the actuator and sensor specs, the resolved spec |
| `ref_model.mat` | the assembled model (the Jacobian after the unit and piston steps, the groups, what is kept) |
| `ref_cov.mat` | the covariance budget: per group and per noise row, with the control mask |
| `ref_control.mat` | the control projection's pieces |
| `ref_mc.mat` | the Monte Carlo budget (1,000 draws, MATLAB's seed 1: the draws are MATLAB's own) |
| `ref_outputs.mat` | the roll-up table, the coefficients, the csv and report texts |
| `ref_met.mat` | a metrology leg that is NOT in the library's example: `budget_ref_save_all.m` adds it (the function `met_leg_` there says with which inputs), so that the budget's metrology path has a known answer |
| `e5hex1_budget.csv`, `e5hex1_budget_report.txt` | the example's own text outputs |

In every text and every string of the `.mat` files the scratch folder is written `<OUT>` or `<HERE>`. The
example's spreadsheet and figure are not kept.
