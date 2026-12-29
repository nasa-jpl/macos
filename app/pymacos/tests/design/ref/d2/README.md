# Known answers for step D2: the library's offset imager

Two runs of the MATLAB library's offset imager (`app/mmacos/templates/10_telescopes/offset_imager/`,
`offset_imager.m`), all five stages each, made on 2026-12-28 with MATLAB R2026a on Linux and the library as of the
commit that introduced the fixed exit-pupil anchor (`sin2_`, see observation 1); the engine sources are that
commit's. The records made on 2026-12-25 with the earlier library (denominator `1 - b^2`) are
replaced. The Python tests read these files and never start MATLAB.

## The two runs

Both are the small instance of the MATLAB test `tests/tOffsetImager.m`. The overrides given to `offset_imager`:

| field | `d2a` | `d2c` |
|---|---|---|
| `name` | `'t4smoke'` | the same |
| `EPD_m` | 0.200 | the same |
| `Fno` | 2.5 | the same |
| `box_deg` | [10 10] | the same |
| `offset_deg` | 12 | the same |
| `z_m1_m` | 1.0 | the same |
| `spacings_m` | [-0.10 0 1.10] | the same |
| `seed_R1_m` | 15 | the same |
| `nsolve` | 3 | the same |
| `sampling` | 21 | the same |
| `tag` | `'d2a'` | `'d2c'` |
| `stages` | 1:5 | 1:5 |
| `gn_iters` | 7 | 5 |
| `map_n` | 5 | 3 |
| `exit_dir` | not given (no pinned exit direction) | [0 0 -1] |
| `outdir` | a scratch folder | a scratch folder |

Every other field is the default of `offset_imager_params.m`. The engine's model size was 256 (`P.model`).

## The files

| file | what it is |
|---|---|
| `d2a/d2a_run.mat`, `d2c/d2c_run.mat` | one variable `OUT`: `P` (the parameters), `when`, `s1` to `s5`, `ladder`. Each stage holds `X` (the design), `G` (the geometry given to the score), `fo` (first order), `map` (the wavefront map over the box), `gates`, `hist` (the solver's history), and the names of its deck and figures |
| `d2a/d2a_s1.in` to `_s5.in`, the same for `d2c` | the deck of each stage as MATLAB wrote it |
| `d2a/d2a_REPORT.md`, `d2c/d2c_REPORT.md` | MATLAB's report of the run |
| `export_d2.m` | the function that makes them: `export_d2(OUTDIR, MMROOT)` |
| `d2_parts.mat` | one variable `REF`: more MATLAB answers computed from the stored states (see below) |
| `export_d2_parts.m` | the function that makes it: `export_d2_parts(REFDIR, MMROOT)`; its header lists every field |
| `d2_replay.mat` | one variable `REF`: MATLAB's record of ONE solver iteration a stage, call by call (see below) |
| `export_d2_replay.m`, `oi_score_log.diff`, `oi_solve_log.diff` | the function that makes it, and the two changes that make the instrumented copies of `oi_score.m` and `oi_solve.m` it needs |

The figures of the runs (three PNG files a stage) are not kept here.

`OUT` was rewritten after the run so that it holds no machine path: every text value with a folder separator was
reduced to its file name (`export_d2(OUTDIR, MMROOT, false)`), saved in format v7. `P.outdir` is therefore not the
folder the run used.

## What MATLAB printed (strict RMS wavefront error over the map, nm: maximum / average / standard deviation)

Read from `d2a/d2a_REPORT.md` and `d2c/d2c_REPORT.md` (the "ladder" table of each).

| stage | `d2a` (5 x 5 map) | `d2c` (3 x 3 map) |
|---|---|---|
| s1 | 31.1 / 14.9 / 7.5 | 10466.7 / 7979.3 / 2688.5 |
| s2 | 895.4 / 298.8 / 293.7 | 20390.0 / 11678.3 / 6541.4 |
| s3 | 165.8 / 116.8 / 28.5 | 8908.4 / 6585.3 / 1561.1 |
| s4 | 253.3 / 129.6 / 46.8 | 8856.8 / 6553.6 / 1548.6 |
| s5 | 13141.8 / 11915.5 / 932.7 | 37289.1 / 34036.8 / 2398.8 |

In every stage of both runs the clearance gate printed FAIL (the driver's own advisory says this small instance
blocks its beam); in `d2c`, which pins the exit direction, the exit gate printed PASS in every stage (`d2a` pins none and
reports the exit chief only). These are test instances, not designs.

Facts about the stored states that the tests use:

- `s1.X` has no field `stop_fixed`; `s2.X` to `s5.X` have `stop_fixed = 1`.
- At stage 3 both runs started from the carried design, not the fresh seed (`s3_start`: `q_carry` 61153.8 against
  `q_fresh` 64670.5 nm in `d2a`, 16612.0 against 50234.8 nm in `d2c`).
- `fo` holds `EFL_m`, `BFD_m`, `petzval`, `R`, `stop_semi_m`, `plate_um_per_amin`.
- `d2a` took 2165 s and `d2c` 1542 s, on a machine that was running other jobs.

## `d2_parts.mat`

Made on 2026-12-28 by `export_d2_parts.m` from the stored runs above, with the same library and MATLAB (584 s).
`REF.d2a` and `REF.d2c` each hold:

| field | what it is |
|---|---|
| `s1` to `s5` | from the stage's stored deck and `G`: `solve_fields`; `sc_center`, the score as the solver calls it (shared exit-pupil anchor, per-ray residuals); `sc_rays`, the ray states of the box's center at every element; `clear_hull`, the clearances with the convex-hull footprint. `s3.sc_newton`: the score with Newton aiming |
| `zseed`, `zseed_modes` | the Zernike seed of stage 5 from the stored stage 4, with the default modes and with modes [4 13 25] |
| `s3_start` | the two start candidates of stage 3 (`q_carry`, `q_fresh`, nm) |
| `one` | ONE iteration of the solver (`P.gn_iters = 1`) from the state the driver gave each stage: `Xe` (entry), `X1` (returned), `hist`. `d2c`: stages 1 to 5. `d2a`: stages 2 and 3 |

In every one-iteration case MATLAB's first residual and its value after the iteration equal those of the full
stored run (`rms0_run`, `rms1_run`) in every digit stored: the entry states are the driver's.
`q_carry` of the start candidates of stage 3 equals the start the stage-3 solve printed (61153.8 and 16612.0 nm).

## `d2_replay.mat`

Made on 2026-12-28 by `export_d2_replay.m` (375 s): the seven one-iteration solves of `d2_parts.mat` run again
with instrumented copies of two library files that only add records. Each solve returned the same `rms_path` and
damping, to the last bit, as without the records (the exporter checks it and stores the answer: `same_as_parts`). For `d2c` s1 to s5 and `d2a` s2, s3, `REF.(run).(stage)` holds:
`anchors` (3 x N: the shared exit-pupil anchor of every score call, in order), `calls` (one entry a residual call:
the trial point `u` in scaled units, the wavefront quadratic mean `rq`, the length and the norm of the residual
vector, the count of anchors so far; the first call also holds the whole vector), `hist`, `X1`.

To make the instrumented copies: apply `oi_score_log.diff` to `design/src/oi_score.m` and `oi_solve_log.diff` to
`templates/10_telescopes/offset_imager/oi_solve.m` of the library, into a folder of their own, and give that
folder as the third argument. The library itself is not changed.

**What the replay shows.** Given MATLAB's anchors in call order, the Python solver's iteration is MATLAB's: the
same count of calls and of anchors, every call of the Jacobian equal in `rq` and norm to 8.6e-15 or better in all
seven cases, and the merit after the iteration equal to between 0 and 6.0e-11 (measured on Linux, 2026-12-28). Left to
compute its own anchors, which now differ from MATLAB's by 1.6e-11 m at the worst (replay), Python's merit after ONE
iteration differs from MATLAB's by between 0 and 1.7e-10 relative (`tests/design/test_d2_anchor.py`, free-running, seven
cases). Until 2026-12-28 it differed by up to 16 % (`d2a` s3), because the anchors differed by up to 50 micrometers.
See observation 1.

## Observations about the MATLAB library made during the port (the first was acted on, on 2026-12-28; the others were not)

1. **The exit-pupil anchor was formed from two chief rays (1e-5 rad apart at the entrance) with a denominator that kept five of
   sixteen digits. Fixed on 2026-12-28.** The anchor (`fex_cross_`, in `design/src/oi_score.m` and the other
   files that hold the same crossing, used for the per-field anchor and for the solver's shared anchor alike) is the
   crossing of two chief rays 1e-5 rad apart. Its denominator was `1 - b^2`, with `b` the dot product of the two
   directions: about 1.5e-11, taken from a `b` within 1.5e-11 of 1, so the anchor carried rounding noise of tens of
   micrometers along the chief ray. The solver takes its Jacobian by finite differences of residuals that each have
   their own anchor, so the noise entered every column, and the same solve from inputs that differed by one unit in
   the last place gave different results (below). The fix is the denominator `sin2_(d1, d2)` = `|d1 x d2|^2`, the same
   quantity, which keeps about ten digits (what is left is the rounding of the two directions themselves): a local function at the end of `oi_score.m`, `strict_wfe_deck.m`,
   `strict_ladder_deck.m`, `ctb_stop_image.m` and `templates/10_telescopes/offset_imager/oi_close.m`, and in Python
   `sin2_` in `pymacos/design/oi/geometry.py`. The records of this folder were remade on the fixed library. Measured on
   2026-12-28 (Linux; Python):

   | What | Before (`1 - b^2`) | After (`sin2_`) |
   |---|---|---|
   | Stage 1 of the small instance, cap 7, four runs whose inputs differ by one unit in the last place | 878.5, 19.6, 227.9, 52.9 nm | 22.27, 22.10, 22.32, 22.36 nm |
   | The same four run to the solver's stall rule (9 iterations) | not run | 18.128807, 18.128764, 18.128809, 18.128799 nm |
   | MATLAB against free-running Python, `d2a` stage 1 at the cap | 38.6 against 878 nm | 22.296 against 22.268 nm |
   | MATLAB against free-running Python after ONE iteration, `d2c` stage 1 | 20949.8 (Python) | 20998.6273527 (MATLAB) and 20998.627353 (Python) |

   In the reported (per-field) numbers the effect was small: one unit in the last place of `b` moved the reported
   wavefront error by 1 to 2 parts in 1e8 at the two stages with the largest errors (`d2c` s1 and s2). After the fix the
   per-field numbers of Python equal the records to 3.9e-11 relative at the worst (measured on Linux, all ten cases and
   the map statistics, 2026-12-28), and the free-running first residual of every one-iteration case equals MATLAB's
   exactly.
2. **`per_elt_states_` under `'newton'` aiming does not aim** (`oi_score.m`, `per_elt_states_`: it launches from
   the seed position and calls `macos.stop` only for `'native'`). The ray states it returns are then up to 1.6 cm
   from the aimed ones (measured at `d2c` s5, 2026-12-28; the one case the test compares). `oi_gates` and `oi_clear` use the default (`'native'`), so no stored
   number is affected. The port does the same as MATLAB.
3. **`stop_for_exit_` returns NaN if the exit angle is NaN** (`oi_close.m`, its last `if`: `abs(NaN) > 1e-2` is
   false, so the seed is not restored). Its comment says the seed is returned for a bad candidate. Not seen in
   the stored runs. The port does the same as MATLAB. **Fixed in the library on 2026-12-27** (the test is now
   `~(abs(f1) <= 1e-2)`, true for a NaN, so the seed is returned); the port follows.
4. **The hull footprint of `oi_clear` depends on how many grid points lie on the footprint's edge.** MATLAB's
   `convhull` keeps the points that lie on an edge, and the hull is scaled by 1.15 about the mean of its listed
   points, so that mean moves with the ray grid. With the edge points dropped (as scipy's hull does) the M3-to-FP
   against M1 clearance changes (by 1.4 mm in the records of 2026-12-25; not re-measured on the new ones). The port keeps the edge points and agrees with
   MATLAB to 3e-17 m (measured 2026-12-28). The disk footprint (the model of record) has no such dependence.
   A port that uses scipy's hull as it is would differ from MATLAB by that amount with `clear_footprint = 'hull'`; the
   runs here use the disk.
5. **Stage 5 can end far worse than stage 4.** `oi_zern_seed` replaces each mirror's asphere by Zernike terms and
   drops the fit's `rho^2` part on purpose (its comment: power belongs to the radii and the focal plane's refit).
   How much that costs depends on the stage-4 design. In MATLAB's `d2c` run stage 4 ended with a map maximum of
   8856.8 nm; stage 5 started at 48060.6 nm (qmean over the solve set) and ended with a map maximum of 37289.1 nm.
   In `d2a` the same happens: stage 4 ended at 253.3 nm and stage 5 at 13141.8 nm. The driver keeps the stage-5 result
   whatever stage 4 had reached. The library's default is 12 iterations a stage; these test runs use 5 and 7.
6. **A test instance, not a library fault:** with 5 iterations a stage (`d2c`) stage 1 stops at a map maximum of
   10466.7 nm; with 7 (`d2a`) it reaches 31.1 nm.
