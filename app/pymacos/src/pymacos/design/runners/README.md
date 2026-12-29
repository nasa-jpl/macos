# `pymacos.design.runners`: the analysis runners in Python

The twin of MATLAB's `design/runners` (`app/mmacos/design/runners`). It moves in one stage at a time: first
`run_sensitivities`, with its grid-influence channel and the multi-field drivers it calls (below), then `run_met`, the
laser-metrology stage with its layout search (the last section).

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
