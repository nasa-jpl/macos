# Known answers for step D2: the library's offset imager

Two runs of the MATLAB library's offset imager (`app/mmacos/templates/10_telescopes/offset_imager/`,
`offset_imager.m`), all five stages each, made on 2026-12-25 with MATLAB R2026a on Linux and the library at
commit 44c35e0d (its offset-imager files and engine sources are the same as the public `dev` branch at 161dfd0b).
The Python tests read these files and never start MATLAB.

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

| stage | `d2a` (5 x 5 map) | `d2c` (3 x 3 map) |
|---|---|---|
| s1 | 57.5 / 41.4 / 8.5 | 9079.6 / 6538.1 / 2869.0 |
| s2 | 939.0 / 323.0 / 304.7 | 22950.5 / 14620.4 / 6292.5 |
| s3 | 164.9 / 115.4 / 28.4 | 2163.5 / 1856.3 / 200.6 |
| s4 | 203.9 / 124.3 / 33.8 | 278.5 / 177.4 / 62.8 |
| s5 | 240.5 / 166.8 / 51.3 | 174.6 / 101.8 / 39.3 |

In every stage of both runs the exit gate printed PASS and the clearance gate FAIL (the driver's own advisory
says this small instance blocks its beam). These are test instances, not designs.

Facts about the stored states that the tests use:

- `s1.X` has no field `stop_fixed`; `s2.X` to `s5.X` have `stop_fixed = 1`.
- In neither run did `pose_stop_once_` print that it kept the carried pose, and at stage 3 both runs started from
  the carried design, not the fresh seed.
- `fo` holds `EFL_m`, `BFD_m`, `petzval`, `R`, `stop_semi_m`, `plate_um_per_amin`.
- `d2a` took 5644 s and `d2c` 4430 s, on a machine that was running other jobs.

## `d2_parts.mat`

Made on 2026-12-26 by `export_d2_parts.m` from the stored runs above, with the same library and MATLAB (1810 s).
`REF.d2a` and `REF.d2c` each hold:

| field | what it is |
|---|---|
| `s1` to `s5` | from the stage's stored deck and `G`: `solve_fields`; `sc_center`, the score as the solver calls it (shared exit-pupil anchor, per-ray residuals); `sc_rays`, the ray states of the box's center at every element; `clear_hull`, the clearances with the convex-hull footprint. `s3.sc_newton`: the score with Newton aiming |
| `zseed`, `zseed_modes` | the Zernike seed of stage 5 from the stored stage 4, with the default modes and with modes [4 13 25] |
| `s3_start` | the two start candidates of stage 3 (`q_carry`, `q_fresh`, nm) |
| `one` | ONE iteration of the solver (`P.gn_iters = 1`) from the state the driver gave each stage: `Xe` (entry), `X1` (returned), `hist`. `d2c`: stages 1 to 5. `d2a`: stages 2 and 3 |

In every one-iteration case MATLAB's first residual and its value after the iteration equal those of the full
stored run (`rms0_run`, `rms1_run`) to the digits printed (nine): the entry states are the driver's.
The start candidates of stage 3 equal the values the runs printed (to 0.1 nm).

## `d2_replay.mat`

Made on 2026-12-26 by `export_d2_replay.m` (781 s): the seven one-iteration solves of `d2_parts.mat` run again
with instrumented copies of two library files that only add records. Each solve returned the same `rms_path` and
damping, to the last bit, as without the records. For `d2c` s1 to s5 and `d2a` s2, s3, `REF.(run).(stage)` holds:
`anchors` (3 x N: the shared exit-pupil anchor of every score call, in order), `calls` (one entry a residual call:
the trial point `u` in scaled units, the wavefront quadratic mean `rq`, the length and the norm of the residual
vector, the count of anchors so far; the first call also holds the whole vector), `hist`, `X1`.

To make the instrumented copies: apply `oi_score_log.diff` to `design/src/oi_score.m` and `oi_solve_log.diff` to
`templates/10_telescopes/offset_imager/oi_solve.m` of the library, into a folder of their own, and give that
folder as the third argument. The library itself is not changed.

**What the replay shows.** Given MATLAB's anchors in call order, the Python solver's iteration is MATLAB's: the
same count of calls and of anchors, every call of the Jacobian equal in `rq` and norm to better than 1e-9 in all
seven cases, and the merit after the iteration equal to between 5e-15 and 2.2e-5. Left to compute its own
anchors, Python differs from MATLAB after ONE iteration by up to 16 % (`d2a` s3: 5344.7 against 6394.5 nm),
because its anchors differ from MATLAB's by up to 50 micrometres. See observation 1.

## Observations about the MATLAB library made during the port (not acted on)

1. **The exit-pupil anchor is formed from two chief rays 1e-5 rad apart, and one iteration of the solver is
   reproducible only to that construction's rounding** (`design/src/oi_score.m`, `fex_cross_`, used for the
   per-field anchor and for the solver's shared anchor alike): `1 - b^2` is about 1.5e-11, taken from a `b`
   that close to 1, so the anchor carries rounding noise: tens of micrometres along the chief ray. The solver
   takes its Jacobian by finite differences of residuals that each have their own anchor, so the noise enters
   every column; after one iteration the merit differs by up to 0.16 (by 1e-4 or more in four of the five
   cases that vary the mirrors) between two codes whose traced rays are bit-identical (the replay above). This is the same construction as the exit-pupil row of the study's solver
   (a study's own note, not in this repository).
   In the reported (per-field) numbers the effect is small: one unit in the last place of `b` moves the
   reported wavefront error by 1 to 2 parts in 1e8 at the two
   stages with the largest errors (`d2c` s1 and s2; 1 part in 1e9 elsewhere). The size is harmless (0.001 nm in
   23000 nm); it is the reason two tests compare at 2e-7 and not 1e-8. a study's own script (not in this repository)
   repeats the measurement. The rays themselves are bit-identical between the Python and the MATLAB engine.
   **A remedy, measured in the Python port only and applied nowhere:** forming the denominator as the squared
   cross product of the two directions, `|d1 x d2|^2`, in place of `1 - b^2` (the same quantity without the
   cancellation). One iteration of `d2a` s3, with `b` moved at random by up to one unit in its last place at
   every score call:

   | denominator | merit after one iteration, three runs (nm) |
   |---|---|
   | `1 - b^2` (the library's) | 5344.7 (no jitter), 4774.0, 6144.8; MATLAB's own: 6394.5 |
   | `|d1 x d2|^2` | 5165.301 (no jitter), 5165.312, 5165.287 |

   The spread falls from 25 % to 5e-6. The change would move every stored number that passes through the anchor
   by parts in 1e8 (reported values) and would change every solve's path, so it is a decision, not a correction.
2. **`per_elt_states_` under `'newton'` aiming does not aim** (`oi_score.m`, `per_elt_states_`: it launches from
   the seed position and calls `macos.stop` only for `'native'`). The ray states it returns are then up to 6.7 mm
   from the aimed ones in the stored cases. `oi_gates` and `oi_clear` use the default (`'native'`), so no stored
   number is affected. The port does the same as MATLAB.
3. **`stop_for_exit_` returns NaN if the exit angle is NaN** (`oi_close.m`, its last `if`: `abs(NaN) > 1e-2` is
   false, so the seed is not restored). Its comment says the seed is returned for a bad candidate. Not seen in
   the stored runs. The port does the same as MATLAB. **Fixed in the library on 2026-12-27** (the test is now
   `~(abs(f1) <= 1e-2)`, true for a NaN, so the seed is returned); the port follows.
4. **The hull footprint of `oi_clear` depends on how many grid points lie on the footprint's edge.** MATLAB's
   `convhull` keeps the points that lie on an edge, and the hull is scaled by 1.15 about the mean of its listed
   points, so that mean moves with the ray grid. With the edge points dropped (as scipy's hull does) the M3-to-FP
   against M1 clearance changes by 1.4 mm in the stored cases. The port keeps the edge points and agrees with
   MATLAB to 6e-17 m. The disk footprint (the model of record) has no such dependence.
   A study's own port of step D1 uses scipy's hull as it is: with
   `clear_footprint = 'hull'` it would differ from MATLAB by that amount. The study's runs use the disk.
5. **Stage 5 can end far worse than stage 4.** `oi_zern_seed` replaces each mirror's asphere by Zernike terms and
   drops the fit's `rho^2` part on purpose (its comment: power belongs to the radii and the focal plane's refit).
   How much that costs depends on the stage-4 design. In MATLAB's `d2c` run stage 5 started at 1255 nm and ended
   with a map maximum of 175 nm. The Python run of the same case (a study's own script, not in this repository, run on `d2c` as a chain, whose
   path differs from MATLAB's as observation 1 says) reached a BETTER stage 4 (map maximum 203 nm against 278),
   then started stage 5 at 22413 nm and after its five iterations ended at 10173 nm. MATLAB, given the Python
   run's stage-4 design, computes the same start (22412.558 nm against Python's 22412.557) and its own first
   iteration from there reaches 12069.0 nm; Python's, with MATLAB's anchors of that iteration replayed, 12069.4
   (the whole Jacobian equal to better than 1e-9; checked once by the lead, the record is not stored here). The driver keeps the
   stage-5 result whatever stage 4 had reached. The library's default is 12 iterations a stage; these test
   runs use 5.
6. **A test instance, not a library fault:** with 5 iterations a stage (`d2c`) stage 1 stops at 9080 nm; with 7
   (`d2a`) it reaches 57 nm.
