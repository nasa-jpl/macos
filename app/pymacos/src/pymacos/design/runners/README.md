# `pymacos.design.runners`: the analysis runners in Python

The twin of MATLAB's `design/runners` (`app/mmacos/design/runners`). It moves in one stage at a time: first
`run_sensitivities`, with its grid-influence channel and the multi-field drivers it calls (below), then `run_met`, the
laser-metrology stage with its layout search, then `run_compare`, the comparison of the linear model with the engine, and
`run_simulator`, a time history played through the engine, and `run_budget`, the covariance and Monte Carlo wavefront error
budget of a harvest (the last section).

```python
from pymacos.design.runners import run_sensitivities

out = run_sensitivities("deck.in", fov_rad, "out_dir", "name",
                        channels=("dwdx", "dwdz", "dwdgrid"), model_size=128)
J = out["dwdx_J"]                       # rows: the valid rays of the five fields, stacked; columns: the channels
```

## What `run_sensitivities` does

It harvests the Jacobians of the wavefront (OPD, in the deck's base units) on the deck's centre field and four corner
fields (`C, UL, UR, LL, LR` at plus or minus `fov_rad` on both axes), in the state-vector form `w = J x + w0`:

| Channel | Columns | MATLAB |
|---|---|---|
| `dwdx` | six rigid-body motions per element (`Rx Ry Rz Tx Ty Tz`; rotations per rad, translations per base unit), element-major | `macos.dw_dx_multi` |
| `dwdz` | the segment-local MonZernike figure modes of each segment (default modes 4 to 11) | `macos.dw_dz_zernike_multi` |
| `dwdgrid` | one influence map per mode on each segment's grid (default modes 4 to 9), from a per-segment basis | `macos.segment_grid_basis`, `macos.dw_dgrid_multi` |

It writes `<out_dir>/<name>_sens.npz` and `<name>_sens.mat` and returns the same arrays in a dictionary: per channel `c`
the keys `c_J`, `c_w0` (the stacked nominal wavefront), `c_names`, `c_field_table`, `c_field_names`, `c_i`, `c_j` (the
pixel of every row) and `c_row_field`, and `meta` (the settings used). The grid channel also stores its influence basis
(`dwdgrid_sgb_*`), as MATLAB keeps `og.sgb`. The table of defaults, each with the MATLAB line it comes from, is the
docstring of `sensitivities.py`.

It does not rewrite the drivers. `drivers/` holds them (`dw_dx_multi.main`, `dw_dz_zernike_multi.main`, the channels
and the finite-difference engine; the files of the same names in `app/pymacos/tests/sensitivities/` import them), and
`sensitivities.py` calls their `main(argv)` with MATLAB's defaults and, for the length of the call, adds what MATLAB's
supervisor does and the drivers do not: the stop re-aimed on every field, the exit pupil re-found once per field on the
chief axis and restored afterwards, and the OPD reference set to the chief ray. The engine session is the package's:
the engine is put at exactly `model_size`, as MATLAB's `macos.Session(model_size)` always initializes it, because a model
size fixes what the engine does with a deck (the largest ray grid, the rays of a drawn fan). If the session runs at another
size it is restarted, and it stays at `model_size` afterwards with the caller's deck gone.

`grid.py` is the grid channel: `GridChannel` (one influence map on one grid element), the channel list, the influence
basis (`segment_grid_basis`, MATLAB's function of the same name) and the deck writer (`augment_rx`, MATLAB's
`grid_augment_rx`, which puts a flat grid on each segment in the segment's own frame).

## What it does not do

- the surface channel (`dwdsurf`): refused with a `ValueError`;
- the pupil-finder reset (`pupil_find`, MATLAB's `reset_xp_method`): only the FEX reset is done, once per field;
- element groups and the source channel (the MATLAB runner's `groups`, `groups_auto`);
- the configuration axis (`configs`), per-element pages and figures, checkpoints and resume;
- the grid channel's refusals: `grid_basis_kind="single"` (MATLAB's one-segment basis shared by all segments) raises
  `NotImplementedError`; the basis builder handles a Segment as `pm_ref_elt` (a Reference as the target raises
  `NotImplementedError`) and the `ansi` modes only.

Two differences from MATLAB's runner. The grid basis built in Python is MATLAB's to 4e-15 and not to the last bit, and
the grid Jacobian inherits that: it is within about 1e-9 of its largest element of MATLAB's, and equal to it only when
MATLAB's own basis is given. A harvest of a subset of channels differs from the same columns of a whole harvest by about
1e-6 relative, because each poke and its restore leave rounding in the engine's state, so only a harvest that makes the
same pokes in the same order is equal to MATLAB's.

## How it was held to MATLAB

`app/pymacos/tests/design/ref/chain/` holds MATLAB's small record of the end-to-end example's stage 4 (model size 128,
a 32-point ray grid, 3,326 rows), and `test_runners_sensitivities.py`, `test_runners_grid.py` compare with it.

On the Linux machine that made the record the rigid-body Jacobian (3,326 x 90) and the figure-mode Jacobian
(3,326 x 56) are equal to MATLAB's to the last bit, with the row index and the names. The grid Jacobian (3,326 x 42)
built with this package's own influence basis differs from MATLAB's by at most 7.1e-09 (1.15e-09 of its largest element),
because the basis differs from MATLAB's in the last bits (4.4e-15, with equal masks) and the finite difference divides
that by the 1e-6 step; with MATLAB's own basis given, it is equal to the last bit. The test of that Jacobian holds it to 2e-8 of its largest element. A run on a subset of the channels is equal for its first columns and within
2e-5 of the largest element elsewhere (the engine keeps the rounding of earlier pokes in its state). On another machine
the tests hold bounds measured on one Apple-silicon Mac on 2026-12-29 (ten times its worst difference, rounded up; the
rows are in `tests/design/README.md`). The check of the grid Jacobian here is looser than the one the code came from (1e-9):
its strict bound is 2e-8 of the largest element, because 1.15e-9 was measured at the record's size.

# The metrology stage: `run_met`

```python
from pymacos.design.runners import run_met

art = run_met("e2e_pie.in", "e2e_pieHx.m", "e2e_pie_sens.npz", "out_dir", "e2e_pie", hub=8, aft=9,
              r_extra=0.232, hole_r=0.232, fid_inset=0.025, edge_off=0.005, nf=6,
              sig_rot=1e-10, sig_trans=1e-10, sig_edge=1e-11, sig_met=1e-12)
art["merits"]["wem"], art["dxdl"]        # the merit of the truss, and the gain of the gauges
```

The twin of `app/mmacos/design/runners/run_met.m`, with `app/mmacos/src/+macos/+design/edge_sensors.m`, `add_met.m`,
`seg_boundary.m`, `seg_from_rx.m`, `met_bodies.m`, `dmet_dx.m`, `dldx_analytic.m` and `met_layout_opt.m` in `met.py`,
`met_layout.py` and `met_layout_opt.py`. Every function names its MATLAB file and lines in its docstring.

## What `run_met` does, returns and writes

For a segmented deck it models the sensing of the segments' rigid-body motions (`x`, six numbers per body in the body's own
frame: the segments, the hub, and an optional aft element) by two sensor kinds: the edge sensors (`dedx`, from the Hx.m
sidecar, 72 rows on the example) and the laser gauges (`dldx`, one per launcher: the engine's finite differences, checked
against the closed-form `dldx_analytic`; MATLAB's gate is 5e-3). With the wavefront's Jacobian `dwdx` (the `jac` argument,
a `run_sensitivities` file or MATLAB's record) and the prior `X` and noise `Re`, `Rl` it forms the posterior and the
estimator `K = X H' (H X H' + R)^-1`, split into `dxde`, `dxdl` and carried to the wavefront as `dwde`, `dwdl`; the merit
is the post-control wavefront residual `sqrt(trace(P G) / nw)` with `G = D'D` (a rays-by-rays matrix is never formed),
reported full, tilt and non-tilt (WEM per unit gauge noise, the floor, the singular values), for the as-built truss and, when
there is one, the optimized truss (`opt_in=`, a deck; or `optimize=True`, the search; or `opt_preset=`, a saved layout), with
the benchmark layout (corner pairs) whenever a search ran, and a Monte Carlo acceptance.

It returns the products in a dictionary (the keys of MATLAB's `art`) and writes `<name>_met.in` (the as-built deck),
`<name>_met.npz`, `<name>_met.mat` (v5, readable by MATLAB's `load`) and `<name>_met_report.txt`; a search also writes
`<name>_metopt.in` and `<name>_met_preset.mat`. The layout search (`met_layout_opt.py`, 64,248 layouts and 1,029,696
evaluations on the example) takes about three minutes here; a held layout, a deck or a saved preset takes seconds.

## What it does not do

- the hex and pie tiling reconstruction of `seg_boundary`, and the subtraction of an obscuration (`PolyObsVec`): the decks
  must declare `PolyApVec` for every segment, the route taken (`NotImplementedError` otherwise);
- the figures, the trace-parity lines of MATLAB's steps [0] and [1] (the truss Jacobians are geometric), `hole` beyond the
  crossing radii, the `visible` and `verbose` options of MATLAB;
- the defaults of MATLAB's run: `optimize` is False here (MATLAB turns it on whenever a Jacobian is given), so a port of a
  MATLAB call passes `optimize=True`.

The tilt split. `tilt_split=None` (automatic) is MATLAB's own condition (`run_met.m:774-792`): for each field, the number
of pupil coordinates of the harvest (the nonzero pixels of its valid-ray mask) is compared with the rows of the field's
Jacobian block; where they differ MATLAB removes piston only (`'piston-only'`), otherwise it projects piston, tip and tilt
out (`'pupil'`, `tilt_split="projection"` here). On MATLAB's record the counts are equal, so the default call gives the
record's split. A harvest made by `run_sensitivities` has no counts and gets the projection. `"projection"` and
`"matlab_fallback"` force one of the two.

The engine. `run_met` puts the engine at exactly `model_size` (restarting the session when it runs at another size, the
loaded deck then gone), as `run_sensitivities` does.

## Two differences from MATLAB

1. The polygon offset is not `polybuffer`. The boundary of each segment grown by `edge_off` is built from numpy (round joins
   in arcs; 2 degrees for `add_met`, 0.5 for the search), so the launchers are not MATLAB's. Measured on the record's deck
   (`e2e_pie.in`, `edge_off` 5 mm): the as-built launchers differ from MATLAB's by at most 2.05e-7 m on five segments and
   7.24e-5 m on two (the start vertex of the buffered polygon is an arc-length shift away); the search's placed launchers,
   including the winner's, by at most 4.3e-8 m (1.6e-8 m for the winner). The fiducials and the aft ring are equal.
   The winner's merit then differs from MATLAB's by 1e-9 relative, and the products built on the optimized deck by up to
   1.7e-6 relative (the gain is a solve with a condition number of 3e6). Run `run_met` on MATLAB's own truss
   (`layout="preset", preset=<deck.in>`, `opt_in=<deck.in>`) to judge the rest alone.
2. The Monte Carlo draws are numpy's (`seed`), not `rng(1)` and `randn`, so the Monte Carlo column is not MATLAB's. It agrees
   with the analytic merit to the sampling noise of its draws, and the analytic merit is MATLAB's to 6e-15.

## How it was held to MATLAB

`app/pymacos/tests/design/ref/chain/` holds MATLAB's small record of the example's stage 5 (model size 128; the
Jacobian is `s4_ref.mat`); `test_runners_met.py` and `test_runners_met_layout_opt.py` compare with it, every number
through `d5_cases.measure`.

On the Linux machine that made the record, on MATLAB's own truss: `dedx`, `dldx`, `dldx_opt`, `dwdx`, `X` and the noise
matrices are equal to the last bit; the gain and the products built on it (`dxde`, `dxdl`, `dwde`, `dwdl`, `K`) are within
1.1e-11 of their largest element (the solve is numpy's, in another order); the merits within 1.2e-16 to 7.9e-9 relative (the
largest are the floors, small remainders of two larger numbers: 2.5e-9 for the as-built rows, 7.9e-9 for the optimized
row); the report's numeric lines are equal. The layout search is equal to MATLAB's, bit for bit, in the classes, the
number of candidates and evaluations, the fraction of feasible layouts, and the winner's family, fiducial map, count, aft
map, angles, fiducial radius and clocking; the member clocking is equal to 3e-15 and the fiducial ring's points to 5e-17
relative; the baseline fails the separation gate in both; the corner-pairs benchmark and MATLAB's saved preset reproduce its
launchers to the polygon difference above. On one Apple-silicon Mac (2026-12-29) the Jacobians of the gauges are within
1.8e-9 and the gain and its products within 1.3e-6 of their largest element; the bounds off a strict machine are ten times
the Mac's worst (the rows are in `tests/design/README.md`).

# The comparison stage: `run_compare`

```python
from pymacos.design.runners import run_compare

art = run_compare("e2e_pie.in", "e2e_pieHx.m", "h_sens.npz", met_art, "out_dir", "e2e_pie",
                  metopt_in="e2e_pie_metopt.in", model_size=128,
                  bodies=[1, 8], dofs=[1, 4], z_pokes=["Elt 1 MonZern4"])      # a few pokes
art["worst"]["x"]["w"], art["table"][0]["w_rel"]
```

The twin of `app/mmacos/design/runners/run_compare.m`, with `app/mmacos/src/+macos/+design/dmet_dfig.m` and `zern_seg_eval.m`, in
`compare.py`. Every function names its MATLAB file and lines in its docstring.

## What `run_compare` does, returns and writes

The linear model is `w = dwdx x + dwdz z + dwdgrid g + dwdu u + w0` for the wavefront and `m = [l; e] = dmdx x + dmdz z + dmdgrid g + m0`
for the laser lengths and the edge readings. `run_compare` pokes every degree of freedom of it in the engine, one at a time, and
compares the engine's response with the model's: the rigid-body motions of the sensed bodies (100 nrad, 100 nm), the figure modes of
the segments (100 nm) and the grid-influence maps (100 nm), in that order (`channels="auto"` takes the channels the Jacobian has).
For each poke the table holds the engine's response (`w_rms_t`, `l_max_t`, `e_max_t`), the model's (`l_max_m`, `e_max_m`) and `rel`
for `w`, `l`, `e`: the residual over the engine's response (rms for the wavefront, largest for the others), and NaN, "null", where
the response is below the null floor (`w_floor`, 1e-12 m, for `w` and `l`; exactly zero for `e`). The wavefront piston is taken off
both sides. The edge readings of the engine side are the finite-rotation kinematics at the sensor points of the Hx file (the full
rotation matrix), so `rel` of `e` for a rotation is the second-order term, and for a translation it is rounding.

It returns `table` (one dictionary per poke), `worst` (the largest `rel` by channel and overall), `dwdu` (the columns of the control
bodies, in metres of OPD per rad or per metre), `u_bodies`, `u_cols`, the figure-sensing blocks `dldz`, `dedz`, `dmdz` and, with the grid
channel, `dldg`, `dedg`, `dmdgrid` (made by `dmet_dfig` from the mode, or the influence map, at each mount point), `nover` (the
pupil mismatch below) and the paths. It writes `<name>_compare.npz`, `<name>_compare.mat` (v5, readable by MATLAB's `load`) and
`<name>_compare_report.txt`. It takes the Jacobian from a `run_sensitivities` file or from MATLAB's record, and the metrology from
`run_met`'s dictionary or file or from MATLAB's record (`metopt_in=` names the optimized truss when the file does not).

The engine is put at exactly `model_size` through `engine_at` of `sensitivities.py`, as in the other two runners: started at that
size, or restarted at it when the session runs at another (the caller's deck is then gone). The whole comparison of the record's
deck, 152 pokes, takes about five seconds at size 128.

## What it does not do

- the movie, the frames, the graphics and the options `visible`, `dwell`, `gif`;
- the rebuild of a missing influence basis (a jac without `sgb` raises) and `pm_ref_elt`;
- MATLAB's check that the `reset_xp` stamps of the legs agree.

Not tested: the stage has been run in this repository only on a deck in meters (a unit factor of 1 everywhere), so the steps that
multiply or divide by the deck's unit have never run at another value. The labels and headers of the figure and grid pokes print
the poke in the deck's own unit as `poke_fig*1e9` nm, as MATLAB's do.

What is 1-BASED, as in MATLAB: the `bodies` and `dofs` arguments (`bodies=[1, 8]` are the first and the eighth sensed body,
`dofs=[1, 4]` are `Rx` and `Tx`), `control`, and the exported `u_cols`. The element numbers in `u_bodies` and in the labels are the
deck's. `z_pokes` (names of figure channels) is an addition for tests. The grid channel pokes EVERY map of the Jacobian and cannot be
subset: `bodies`, `dofs` and `z_pokes` do not apply to it (a few grid pokes need a Jacobian harvested with few grid channels).

## The grid pokes: an open question

The library lists an open engine question for the grid channel (`run_compare.m:509-522`), and the runner prints it in its report: "the
engine's grid-surface response is NOT proportional across sub-um amplitudes ... flagged for engine review". The truth is a forward poke
of 100 nm and the Jacobian is a central difference at 1e-6; the two disagree by far more than for the other channels. On the record's
deck (model size 128) the worst `rel` of the wavefront is 1.476e-2 for the 42 grid pokes,
against 2.977e-3 for the 54 rigid-body pokes and 9.362e-4 for the 56 figure modes (MATLAB's record has the same numbers to 3e-15).
It is not a difference between the two codes.

## The exit-pupil step

A harvest made with `reset_xp` reads each field's wavefront on the exit-pupil sphere the finder placed for that field's chief
ray. The engine side has to read on the same sphere, so `run_compare` takes MATLAB's step (`exit_pupil.py`, the twin of
`harvest_exit_pupil.m`) after the load of the poked deck and again after the load of the grid deck: it re-issues the stop (the
harvest's stamped `stop_elt` or `stop_obj_pos`, else the deck's own `ApStop=`), calls the finder once on the harvest's axis, and
says what it did: `'finder'`, `'file'` (the deck's own sphere: the harvest did not move it) or `'file (...)'` with a `DesignWarning`
`run_compare:exitPupil` (the harvest used `pupil_find`, or the finder cannot run here). The report has MATLAB's "exit pupil" lines
with the engine's baseline against the harvest's nominal map, and the result has `exit_pupil`, `baseline_vs_harvest_nm`,
`exit_pupil_grid` and `baseline_vs_harvest_grid_nm`. Without the step the wavefront truth is read on another sphere: on the
record's deck `w_rms_t` of the 54 rigid-body pokes differs by 3.9e-6 of its largest and `rel` by 1.6e-2, over all pokes 4.5e-3 and
0.54. A test with a made-up stamp `reset_xp=False` on the 54 rigid-body pokes measures 3.9e-6 and 1.6e-2 and asserts the
gaps are above 1e-6 and 1e-3 of the largest.

The stamps come from the harvest, as MATLAB's supervisor writes them (`dw_multi_core.m:577-581`): `reset_xp` (True, False, or
'no-effect' when the finder moved no pupil), `reset_xp_method`, `fex_axis`, `stop_elt`, `stop_obj_pos` (both empty when the
deck's own stop was used). `run_sensitivities` writes the same stamps into the `meta` of its `.npz` and `.mat`, so a Python
harvest takes the `'finder'` branch as MATLAB's does; a file made before has no stamp and is read on the deck's own sphere. One
difference in the stop: MATLAB's runner writes its stop into a new deck and passes the supervisor only `stop_elt`, so its
`stop_obj_pos` is always empty; `run_sensitivities` here, given `stop=('obj', (x, y, z))`, stamps that position (and `stop_elt`
stays empty), and `harvest_exit_pupil` handles both. The harvest's guard is MATLAB's `reset_xp_guard`: the finder's refusal for a
deck without a pupil element is absorbed and the harvest is stamped 'no-effect' with a warning (`macos:dw_dx_multi:noPupil`), a
missing stop is an error (`...:noStop`), a pupil written onto a powered optic is undone and an error (`...:resetClobbersOptic`),
and the pupil counts as moved when it differs beyond round-off (1e-9 of the position and radius, 1e-12 of the direction). The
stamp is one for all the channels of a call: 'no-effect' if the finder moved no pupil in some channel's harvest.

The pupil of the Jacobian against the engine's mask: the report's "jac mask mismatch N px" counts the pixels where the Jacobian's
center-field rows and the engine's `opd_mask` differ (0 on the record's deck; `nover` in the result).

## How it was held to MATLAB

`app/pymacos/tests/design/ref/chain/` holds MATLAB's record of the stage (`s6_ref.mat`, `s6_report.txt`) and its inputs;
`test_runners_compare.py` runs `run_compare` on them (the Jacobian `s4_ref.mat`, the metrology `s5_ref.mat`, the deck, the Hx file,
the optimized truss and the grid deck), all three channels, and compares through `d5_cases.measure` the whole table, `dwdu`, the
figure-sensing blocks, the `worst` values and the count of null pokes, and the numbers of the printed report to the digit printed.

On the Linux machine that made the record: `dwdu` is equal to the last bit (it is the record's columns
times the deck's unit); `dmdz`, `dldz`, `dedz`, `dmdgrid`, `dldg`, `dedg` are within 1.8e-15 of their largest element; the table's
columns within 4e-15 of their largest (the laser lengths' response and `rel` are equal to the last bit; `rel` of `e` is rounding
noise for the translations, 3.5e-9 of its largest); the `worst` values within 2.2e-15 of themselves (1.7e-9 for the one of `e`, a
difference of two close numbers); the four null pokes and the NaN places of every column equal. The baseline against the harvest's nominal map is 0 nm, as in the record. A second route is tested as the
example above shows it, every input made by the Python stages (`run_sensitivities` on the three channels of the nine bodies,
`run_met` on MATLAB's truss, then `run_compare` on a few pokes and the 42 grid maps; the finder is taken from the harvest's
stamps): its l and e columns are the record's (`rel` of `e` to 3e-9 of its largest), `w_rms_t` to 4.9e-10 and `w_rel` to 9.8e-7 of
their largest, the figure-sensing blocks within 1.5e-15, and the columns of `dwdu` within 9.1e-7 of their largest
(the harvest pokes in another order than MATLAB's). On another machine the bounds are a hundred times these, NOT measured; the
rows are in `tests/design/README.md`, and `PYDESIGN_MEASURE=FILE.csv` measures them.

# The simulator: `run_simulator` and `make_history`

```python
import math
import os
import numpy as np
from pymacos.design.runners import make_history, run_met, run_sensitivities, run_simulator
from pymacos.design.runners.met_layout import edge_sensors
from pymacos.design.runners.simulate import center_block, dwdx_cols

# absolute paths: the stages work in their output folders
deck, hx, out = (os.path.abspath(p) for p in ("e2e_pie.in", "e2e_pieHx.m", "out"))
met_in, metopt_in = os.path.abspath("e2e_pie_met.in"), os.path.abspath("e2e_pie_metopt.in")
jac = os.path.join(out, "h_sens.npz")

run_sensitivities(deck, 2 * math.pi / 180 / 60, out, "h", channels=("dwdx", "dwdz"), model_size=128, elts=list(range(1, 10)))
met = run_met(deck, hx, jac, os.path.join(out, "met"), "e2e_pie", layout="preset", preset=met_in, opt_in=metopt_in,
              model_size=128, hub=8, aft=9, r_extra=0.232, hole_r=0.232, fid_inset=0.025, edge_off=0.005, min_sep=0.05, nf=6,
              sig_rot=1e-10, sig_trans=1e-10, sig_edge=1e-11, sig_met=1e-12)

cbm = 1.0                                   # metres per BaseUnit of the deck (a deck in meters)
bodies, nseg = met["bodies"], met["seg"]["nseg"]
nb = len(bodies)
Jx = center_block(jac, "dwdx", "remove", cbm)
Bc, _ = dwdx_cols(Jx["B"], Jx["names"], bodies)          # OPD per rad and per unit of translation, the bodies' columns
es = edge_sensors(hx)
dedx = np.zeros((es["nmeas"], 6 * nb))
dedx[:, :6 * nseg] = es["dedx"]
for s in range(nseg):
    dedx[:, 6 * s:6 * s + 3] *= cbm                      # the rotation columns of the edge sensors, as the runner does
dmdx = np.vstack([met["dldx_opt"], dedx])                # the measurement matrix [dldx; dedx]

h = make_history("A", Bc * cbm, dmdx, nb, nseg, T=5, dt=10.0)           # 5 frames; the example's stage 7 uses T=50
art = run_simulator(deck, hx, jac, met, h["ts"], os.path.join(out, "sim"), "s7A", met_rx=metopt_in, use_opt=True,
                    model_size=128, meas_bias=h["meas_bias"], **dict(h["run_kw"], wfc_reset_times=[40.0]))
art["rms_wfe_unc"], art["rms_wfe_corr"], art["strehl_corr"]
```

This example is run by `test_runners_simulate.py` (the block is read from this file), so it cannot go stale.  `met` is the
dictionary `run_met` returns; the file it writes (`out/met/e2e_pie_met.npz`) gives the same result, as MATLAB's `met_struct_`
takes a struct or a file.

The twin of `app/mmacos/design/runners/run_simulator.m`, with `app/mmacos/templates/80_end_to_end/e2e/s7_simulate.m` (the two
scenarios) in `simulate.py`.  Every function names its MATLAB file and lines in its docstring.

## What `run_simulator` does, returns and writes

It plays a history of states, `ts.x` (the rigid-body motions of the metrology bodies, rad and m), `ts.z` (the segment figure
modes) and `ts.g` (the grid-influence maps), through the engine and reports the wavefront at the centre field.  It is played
TWICE: pass 1 is the whole history UNCORRECTED, then the deck is loaded again for a clean state, and pass 2 plays it CORRECTED.
The two passes are not a convenience: the engine's perturbation is incremental, and single-axis rotation increments applied in
a fixed loop order do not commute, so toggling the correction on and off every frame would leave a systematic residue of the order
of the square of the rotation per cycle, growing into a phantom rotation of the control bodies.  Within a pass the large state
is applied once and the per-frame increments are nanometers, where the residue is negligible.

The correction is MATLAB's: at frame `wfc_on_frame` an image-based wavefront control, a ridge solve for the control bodies'
rigid motions from the engine's wavefront of pass 1 (`u = -V diag(s/(s^2 + lam^2)) U' w`, `lam = wfc_tol * max(s)`), refined
by `wfc_iters - 1` Gauss-Newton steps on the engine; then a metrology loop (a weighted least-squares estimator of the pose from
the gauges and edge sensors, and an integrating controller, `met_loop`), and at the times `wfc_reset_times` a repeat of the
image-based control with its own ridge `wfc_reset_tol` (the WF maintenance), which also re-references the loop.  The engine is
put at the harvest's exit-pupil sphere after each load of the deck (`exit_pupil.py`, as `run_compare`): the result's
`exit_pupil` says how, `baseline_vs_harvest_nm` is the engine's nominal map less the harvest's.

It returns `t`, `rms_wfe_unc`, `rms_wfe_corr`, `pv_wfe_unc`, `pv_wfe_corr` (nm, the centre field's change from the baseline over
the rays both traces pass, the mean removed under `piston="remove"`), `strehl_unc`, `strehl_corr` (the exact aperture Strehl at
the centre wavelength), `strehl_bb`, `u`, `u_full`, `u_hist` (the control at every frame), `m_hist` (the metrology readings),
`table` (one row a frame: the rms and peak to valley of both legs, `w_rel`, the Strehl, the largest gauge readings, `l_rel`),
`units`, `exit_pupil`, `baseline_vs_harvest_nm`, and as MATLAB's result holds them `ts` (the history as given), `wavelengths`,
`npix`, `pix_dx`, `dmdz` (when figure states and `dmdz` are given) and `dmdgrid` (when grid states are), and the paths.  It
writes `<name>_sim_report.txt` (with MATLAB's UNITS block), `<name>_sim.npz` and `<name>_sim.mat` (v5, readable by MATLAB's
`load`; `ts` and `units` are flattened to `ts_x`, `units_base_unit` and so on).  MATLAB's `frames_dir`, `gif` and `mat` belong
to the movie and are not here.  The engine is put at exactly `model_size` through `engine_at` of `sensitivities.py`, as in the
other runners (restarted when the session runs at another size; the caller's deck is then gone).

`make_history("A" | "B", Bc, dmdx, nb, nseg, ...)` builds the two scenarios of `s7_simulate.m`: A, a metrology-bias drift (rigid
states and a `meas_bias` that hides a slow true drift from the loop), and B, a focus and astigmatism figure drift (figure
states, the loop senses the rigid pose only), with `Bg` also the static grid-figure floor.  It returns `ts`, `meas_bias` and
`run_kw`, the options `s7_simulate.m` passes for the scenario.

## What it does not do, and the differences

- the movie (the frames and the GIF) and the point-spread panels; the options `visible`, `dwell`, `gif`, `psf_crop`, `psf_floor`;
- the broadband Strehl (`strehl_bb`, the peak of the `compose` image over the nominal peak, three propagations a frame) is OFF
  by default: `strehl_bb` is NaN unless `broadband=True` (MATLAB always computes it);
- `dmdz`, the metrology's response to the figure modes, is an INPUT (`dmdz=`, from the compare stage; MATLAB makes it in the
  run); `dmdgrid` is made in the run from the harvest's influence basis unless given;
- the random draws: `make_history` uses numpy's generator.  MATLAB's scenarios draw from `rng(7)` and that stream is not
  reproducible here, so the histories of the recorded runs come from the record (`s7_inputs_ref.mat`), and only the structure
  and the statistics of `make_history` are compared.

What the Python has that MATLAB's runner has not:
- `use_opt`: take the optimized truss's `dldx_opt` also when `met_rx` is given (MATLAB takes it only when it picks the deck);
- the metrology deck falls back to the `<base>.in` beside a metrology file that records none;
- a second load of the segmented deck (`seg_from_rx`) to make `dmdgrid` when it is not given;
- a refusal (`ValueError`) when the history has figure states, the loop senses the figure and no `dmdz` is given (MATLAB
  makes `dmdz` itself);

## How it was held to MATLAB

`app/pymacos/tests/design/ref/chain/` holds MATLAB's record of the example's stage 7 (model size 128, 50 frames of 10 s: scenario
A, scenario B and B0, B with the grid states zero; `s7_ref.mat`, `s7_inputs_ref.mat` with the histories and every option, and
MATLAB's random draws in them; the three printed reports); `test_runners_simulate.py` runs `run_simulator` on those inputs
(the Jacobian `s4_ref.mat`, the metrology `s5_ref.mat`, `dmdz` and `dmdgrid` of `s6_ref.mat`, the optimized truss, the grid deck
for B, the broadband Strehl on, as MATLAB's run had it) and compares through `d5_cases.measure`.  A run takes 10 to 20 seconds here.

On the Linux machine that made the record, relative to each frame's own value, the largest differences over the 51 frames are:
`rms_wfe_unc` 3.3e-16, `pv_wfe_unc` 0 (equal), `strehl_unc` 1.5e-14; `rms_wfe_corr` 4.9e-7, `pv_wfe_corr` 4.4e-6, `strehl_corr`
3.6e-7, `strehl_bb` 3.7e-8; `u_hist` and `m_hist` 8.6e-9 and 1.1e-8 of their largest elements; the figure-sensing block `dmdgrid`
made in the run 3.7e-16 of its largest; the baseline against the harvest's map 0 nm.  The printed reports are compared line by
line (the words, the `null` places, the ray count, the state sizes, the band, the whole numbers) and every number in units of its
last printed digit: all 0 units, on every line but two, which are not compared: the `times:` line and the `artifacts:` line
(different words: the Python writes no frames or GIF).  The corrected series differ more than the uncorrected from frame 2
(t = 20 s) on: the first wavefront correction is a ridge solve through a singular-value decomposition, and numpy's is not
MATLAB's to the last bit (before frame 2 the corrected rms is MATLAB's to 1.2e-12, at frame 2 it differs by 3.4e-7, 5.9e-8 and
2.6e-8 in A, B0 and B).

The bound on `rms_wfe_corr` is 1e-6, the limit the code this was ported from held for that series; the same code measured 8.7e-8
for that series at the larger size and 7.7e-7 as the worst of all its series.  Here 4.9e-7 was measured for `rms_wfe_corr`, so
the margin is a factor of two.  On another machine the bounds are ten times the worst of one Apple-silicon Mac (2026-12-29) or,
for a number it did not measure, a hundred times the strict bound, NOT measured; the rows are in `tests/design/README.md`, and
`PYDESIGN_MEASURE=FILE.csv` measures them.  Three deliberate breaks (the sign of the controller's step, no reset, no reload
between the passes) each fail the comparison of the corrected rms and `u_hist`.

Not tested: the stage has been run in this repository only on a deck in meters (a unit factor of 1 everywhere), as `run_compare`
(see above).

# The error budget: `run_budget`

```python
import math
import os
from pymacos.design.runners import run_budget, run_sensitivities

nan = float("nan")
deck, out = os.path.abspath("e5hex1.in"), os.path.abspath("out")
# the rigid-body Jacobian of the example's eleven bodies on its five fields (the library's `e5hex1_budget` example)
run_sensitivities(deck, 1e-4, out, "e5hex1", channels=("dwdx",), model_size=128, elts=list(range(1, 11)) + [13])

# the example's group table (`budget_spec_e5hex1.m`): the primary segments and the secondary are the controlled bodies
kinds = [("Tilt", "tilt", "normal", 50, "nrad", nan, nan), ("Clocking", "clock", "normal", 100, "nrad", nan, nan),
         ("Decenter", "decenter", "normal", 100, "nm", nan, nan), ("Despace", "despace", "uniform", nan, "nm", -200, 200)]
bodies = [("PM Seg", "1 2 3 4 5 6 7", "Piston", "WFC", "Primary Mirror"), ("SM", "8", "Despace", "WFC", "Secondary Mirror"),
          ("Lens", "9 10", "Despace", "", "Lens"), ("FPA", "13", "Despace", "", "Detector")]
table = [dict(Name="%s %s" % (b, k if k != "Despace" else despace), Elements=els, DOFs=d, Channel="dwdx", Dist=dist, Sigma=s,
              Units=u, Min=lo, Max=hi, Control=ctl, Section=sec)
         for (b, els, despace, ctl, sec) in bodies for (k, d, dist, s, u, lo, hi) in kinds]
r_seg, r_sm, e = (2666.666666666667 - 50) / math.sqrt(3) * 1e-3, 615e-3, 1e-9        # edge radii (m); 1 nm of edge motion
act = [("%s %s" % (b, k if k != "Despace" else despace), e / r * 1e9 if d in ("tilt", "clock") else 1,
        "nrad" if d in ("tilt", "clock") else "nm")
       for (b, els, despace, ctl, sec), r in zip(bodies[:2], (r_seg, r_sm)) for (k, d, dist, s, u, lo, hi) in kinds]

art = run_budget(os.path.join(out, "e5hex1_sens.mat"), table, name="e5hex1", out_dir=out, control=True,
                 wfs_sigma=(3, "nm"), act_sigma=act, ndraw=1000)
tonm = art.M.cbm * 1e9
art.cov.total_pre * tonm, art.cov.total * tonm, art.mc.total * tonm      # nm: before control, after it (covariance), after it (Monte Carlo)
```

This example is run by `test_runners_budget.py` (the block is read from this file), so it cannot go stale.  The deck is a
millimeter deck (`BaseUnits=mm`): the unit steps of the budget are exercised, which the other runners' records (decks in meters)
do not.

The twin of `app/mmacos/design/runners/run_budget.m` with the package `app/mmacos/src/+macos/+budget/` (`read_spec.m`,
`spec_from_table.m`, `select_columns.m`, `suggest_groups.m`, `assemble.m`, `covariance_model.m`, `cov_budget.m`, `mc_budget.m`,
`project_control.m`, `project_met.m`, `mc_met.m`, `to_coef.m`, `rollup.m`, `write_csv.m`) and `app/mmacos/src/+macos/piston.m`, in
`budget.py`.  Every function names its MATLAB file and lines in its docstring.

## What `run_budget` does, returns and writes

It makes the covariance and the Monte Carlo budget of Redding 2014 (SPIE) from a harvest of Jacobians: a properly formed RSS budget
is a covariance analysis, `var_g = trace(Sigma_g (Pu D_g)'(Pu D_g)) / nw`, and the Monte Carlo is the same answer when the
assumptions match.  The kernel works on the Gram `G = Jk'Jk` (66 by 66 here) and never forms a rays-by-rays matrix.  Its steps are
MATLAB's, with MATLAB's words printed:

1. `assemble`: the harvest's channels in one Jacobian, the wavefront piston removed per field (the rows assigned to the fields by
   the harvest's `indxall` and field table; `piston="keep"` leaves it), the translation columns put per SI metre
   (`trans_output='base'`: divided by `cbm`), the rows with a NaN out, the Gram;
2. the group table (`read_spec`, `spec_from_table`): each row selects columns by element, degree of freedom, mode, parameter or
   channel and carries a distribution (normal, uniform, worst case), a sigma or a range in engineering units, and `Control`; with no
   table `suggest_groups` proposes one with placeholder sigmas of 1;
3. the control mask (`control=True`: the groups tagged `Control`; or a logical array) and the controller `pinv(Ju)`;
4. `cov_budget` (the groups before and after control, the sensing-noise row `trace(Gu pinv(Gu))/nw`, one actuator row per control
   group) and `mc_budget` (the controller in the loop); with `met=` the metrology stage (`project_met`, `mc_met`);
5. `to_coef` (one line per budget line, both stages), `rollup` (the table, the section subtotals, the payload and the margin),
   and the files.

`sens` is what MATLAB's takes: a `<name>_sens.mat` path (MATLAB's, with `ox`, `oz`, `os`, `og`; or this package's, written by
`run_sensitivities`), a struct with those fields, a single `dw_dx_multi` struct, also this package's `.npz` and the dictionary
`run_sensitivities` returns.  `spec` is a table: a list of row dicts, a dict of columns, a `.csv` path.  `act_sigma` is a table
(`Name`, `Sigma`, `Units`) or rows; `wfs_sigma` is `(sigma, units)` or a number of nm; `met` is a dict `drift`, `H`, `R`, with
`hcols`, `gauge_units`, `gauge_per_eng` as options.  It returns what MATLAB's `art` holds: `M`, `spec`, `cov`, `mc`, `mc_met`,
`table`, `coef`, `total_nm`, `control`, `met`, and the paths `csv`, `mat`, `report`, plus `npz` and `wbjson`.  It writes
`<name>_budget.csv` (MATLAB's `writetable` layout, 15 digits), `<name>_budget_report.txt` (MATLAB's lines), `<name>_budget.mat`
(`coef`, readable by MATLAB's `load`), and besides MATLAB's files `<name>_budget.npz` (the model, the budget and the table as
arrays) and `<name>_budget_wb.json` (the lines and totals a spreadsheet could be built from).  No spreadsheet is written:
MATLAB's `write_xlsx.m` (the two-sheet export) and `write_workbook.m` (the calculator with live formulas) have no twin here.

## What it does not do

- the spot metric (`metric="spot"`, `dcdx`): `NotImplementedError` (the Python harvest has no centroid channel);
- the surface and grid channels (`dwdsurf`, `dwdgrid`): `assemble` takes them from a struct that carries them, and a channel list
  built by hand, but the harvest of `run_sensitivities` is read for `dwdx` and `dwdz` only, and nothing here was checked against
  MATLAB for those two channels;
- spreadsheet and `.m` group tables (`read_spec` reads rows, columns and `.csv`), a flat `save_dw_flat` file as input;
- the Zernike decomposition (`zernike_decomp.m`, which needs `macos.noll_mode`);
- the bar figure (`run_budget.m:174-188`; the options `visible` and `figures`), and the spreadsheets (above);
- a warning of `macos.piston` (`macos:piston:rows`, when the rows of a multi-field harvest cannot be assigned to their fields):
  such a harvest is treated as one field, silently.

What the Python has that MATLAB's budget has not:
- `image_motion=` (off by default): the per-field image-motion basis taken out of every column with the piston, for an imager whose
  pointing loop holds the image (MATLAB's budget counts a wavefront tilt as error);
- `cov_data=`, a covariance matrix per group for `Cov = full` or `psd` in a table: MATLAB's table path cannot carry one;
- a singular `psd` matrix is sampled through an eigen-factor; MATLAB's `chol` errors;
- `seed=` of the Monte Carlo (numpy's `default_rng`; MATLAB's `rng(1)` stream is not reproducible here);
- the files `<name>_budget.npz` and `<name>_budget_wb.json`.

What was brought up to MATLAB after the first port (all matching MATLAB's code, none of them a departure): the inputs `sens`
takes (`channels_from_sens`: a `_sens.mat` path with `ox`, `oz`, `os`, `og`, a single `dw_dx_multi` struct, `row_field` rebuilt from
`indxall` and the field table as `piston.m:93-109` does); `act_sigma` as a table; `name` and `out_dir` from the `_sens.mat` path
(`run_budget.m:194-205`) and the numeric scalar of `control` as none (`:207-220`); the `wrote` lines and the `artifacts:` line of
the run; `Inf` and `NaN` in the report as `%12.4g` prints them; the unit words `metre` and `meter` (`covariance_model.m:145`); the
actuator rows of the metrology Monte Carlo from the spec, not the stage (`run_budget.m:134-137`); MATLAB's tolerance of `pinv` and
`rank`, `max(size) * eps(norm)` (here `_pinv`, `_rank`; numpy's defaults are 1e-15 of the largest singular value and machine
epsilon times it; on the record's `Gu` no singular value lies between them); and the line total of `to_coef` as `sqrt(a^2 + b^2)`.

What MATLAB has gained since the code was first written, and is here: a table row with `Cov = full` or `psd` and no matrix warns
(`budget:spec:covNoData`, `spec_from_table.m:97-101`; it is still treated as iid).  The line total of `to_coef` is written as
MATLAB writes it, `sqrt(wfe^2 + wfe_met_post^2)` (`to_coef.m:127`), not through `hypot`.

MATLAB behavior that looks like a surprise, kept as it is:
- a table cannot carry a covariance matrix: `spec_from_table.m:233` sets `g.cov_data = []`, so `Cov = full` or `psd` in a table is
  an iid group (now with the warning above), whatever the table says;
- a group that selects no columns warns (`spec_from_table.m:79-81`) and then errors in `covariance_model.m:108-110`: `unique` of an
  empty cell is not a scalar, and the message reads "a group mixes unit classes () -- split it" (read from the code, not run);
- a `psd` covariance is accepted (`covariance_model.m:40-41`) but `chol(Sig + 0*eye(nc), 'lower')` at `:51` fails on a singular one;
- `app/mmacos/templates/50_sensitivities/e5hex1_budget/README.md:98-99` quotes the workbook's payload as MATLAB's `coef.total`,
  3.15580786565109 nm, which is the total of the run with the piston kept (`'piston', 'keep'`: 3.156 nm in the same README, lines
  73-76), not of the default, piston removed (2.567 nm on the example's grid, `:67-72`).

## How it was held to MATLAB

`app/pymacos/tests/design/ref/chain/budget/` holds MATLAB's record of the example (engine model size 128, a 32-point ray grid, 2,785
rows by 66 columns, a deck in millimeters; its README says how it was made), saved stage by stage: the harvest, the resolved spec, the
assembled model, the covariance budget, the control stage, the Monte Carlo, the table, the coefficients, the csv and the report,
and a metrology leg the example does not run.  `test_runners_budget.py` compares each stage on MATLAB's own harvest, through
`d5_cases.measure`, and then the route of the example above (the Python harvest) against the record's totals.

On the Linux machine that made the record, with MATLAB's own harvest as the input and each number relative to its own value unless
said (the rows are in `tests/design/README.md`):

- equal to the last bit: the group table's numbers, the columns each group selects, the resolved covariance models (`sigma_native`,
  `var`, `per_eng`, `sigma_eng` of the groups, the actuator records and the sensing noise), the Jacobian after the unit and piston
  steps (every column), the nominal wavefront, the drift groups' models, the metrology matrices `X`, `H`, `R`;
- the Gram `G = Jk'Jk`: 3.1e-15 of `sqrt(G_ii G_jj)` per entry (the products are in another order than MATLAB's);
- the budget per group: 3.4e-12 after control (alpha, wfe) and 1.6e-15 before, the actuator rows 8.9e-16, the totals 2.2e-16 before
  control and 1.4e-7 after it; the controller (`Gp`, `T`, `Gu`) 1.2e-12, 8.9e-11 and 2.5e-15 of their largest elements; the 25 lines
  of the coefficient struct 3.4e-12; the table and the csv (written to 15 digits) the same numbers, with the sensing row's own cells
  at the 5.9e-6 below and the subtotals and totals made with it at 1.4e-7; the report in units of its last printed digit: 0;
- the sensing-noise row 5.9e-6 (alpha) and 1.2e-5 (variance), and the trace it is made of: the row is `trace(Gu pinv(Gu))/nw`, the
  trace of a nearly singular product, which scatters around the rank (48) by its rounding, and MATLAB's and numpy's differ by 1.2e-5
  of it.  The sensing row is 2.3 % of the total variance here (1.3e-3 in the 51,225-row run the first check of this code was made
  on), so the totals after control differ by 1.4e-7: before control 235.560937671 nm in both, after control 2.58534661669 nm here and
  2.58534626125 nm in MATLAB;
- the eight groups the controller actuates are zero after control but for rounding (their residual after `pinv` is 1e-9 of the
  pre-control value or less, and MATLAB's and numpy's differ by whole factors): held by role, relative to the largest number of
  their kind, 7.4e-8 (alpha), 4.6e-8 (wfe);
- the metrology leg: the five drift groups 4.3e-12, the gauge and actuator rows 2.1e-12, `K`, `post`, `Q` 2.9e-16, 2.4e-16 and
  1.6e-10 of their largest elements, the totals before and after metrology 2.2e-16 and with the first stage 4.4e-10.

The Monte Carlo is not MATLAB's (`rng(1)` and numpy's generator): it is held to the covariance budget within five standard errors
(the standard error of each number measured from eight runs with other seeds) and by the library's own limits (8 % for the total,
15 % for each non-null group and noise row), and to MATLAB's Monte Carlo within five standard errors of a difference of two samples
(sqrt(2) times the standard error).  The largest Z measured: 1.4 (a group), 2.3 (a noise row) and 1.0 (the total) against the
covariance, 1.4 and 0.4 against MATLAB's sample; the standard error of the total of 1,000 draws is 0.43 % of it.  Measured: the total 2.5969 nm against the covariance's 2.5853 nm (0.45 %) and MATLAB's 2.5909 nm (0.23 %), a
non-null group at most 3.0 % from the covariance and 4.9 % from MATLAB's, a noise row 1.9 % and 2.8 %; the metrology Monte Carlo
(400 draws) 0.44 % in total.

The route of the example above (the engine's harvest) has the record's 2,785 rows and its Jacobian is MATLAB's to the last bit on
the Linux machine (0 of the largest in every column; `w0` 0).  It did not at first: the harvest took the pixels of the map that are
nonzero as rows, where MATLAB takes the engine's valid-ray mask (`app/mmacos/src/+macos/private/dw_multi_core.m:435-439`: under the
chief-ray reference a valid ray at the chief's path reads exactly 0), and so lost the one such ray of each corner field (2,781 rows).
The drivers (`runners/drivers/`) now take `opd_mask` for the rows, as MATLAB does, and nowhere else changed.  The totals of the
route are the stage numbers: before control 2.2e-16, after control 1.4e-7 (the sensing row, below), a group's value 3.4e-12.
On an Apple-silicon Mac (2026-12-29) every stage number above is within the second bounds in `tests/design/README.md` (ten times
the Mac's worst).  The route there has the same 2,785 rows; its totals are the record's to 2.2e-10 before control and 8.2e-7 after,
one post-control line differs by 5 % and the Jacobian's worst column by 7.8 % of its own norm (a weak column; the test's bound
on the columns, 0.8, is weak, `devnotes/FIXLIST_PYTHON_DESIGN_LAYER.md` B67), and `w0` by 1.3e-6 of its largest value.  The sensing row's 6e-6 is the same arithmetic as MATLAB's on a matrix of condition 4e12: the scatter of
`trace(Gu pinv(Gu))` is eps times that condition, 9e-4 on 48.  `PYDESIGN_MEASURE=FILE.csv` measures the bounds on another machine.

A hand test of every kernel (the answers are derived in the comments), the library's own tolerances for the Monte Carlo
(`app/mmacos/tests/tRunBudget.m:132-146`), and three deliberate breaks (the piston removal skipped in `assemble`; the control
projection left out of `cov_budget`; a group's units conversion dropped) each fail the comparison with the record.
