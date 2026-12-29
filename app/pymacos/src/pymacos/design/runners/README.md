# `pymacos.design.runners`: the analysis runners in Python

The twin of MATLAB's `design/runners` (`app/mmacos/design/runners`). It moves in one stage at a time; this is the
first: `run_sensitivities`, with its grid-influence channel and the multi-field drivers it calls.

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
