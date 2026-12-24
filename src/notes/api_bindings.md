# MACOS engine notes — macos_api_mod and the bindings' tests: the wrapper layer, pymacos/PROPER regression, the Obscuring-mask rule

> **Read this file before touching:** `macos_api_mod.F90`, pymacos/mmacos veneers, coronagraph fixtures.  These notes are the engine record
> (what moved, the measurements, the gates); they are NOT auto-injected — the index is
> `src/CLAUDE.md`, the root rules `../../CLAUDE.md`.  Text is moved verbatim from the
> former monolithic cheatsheet (2026-10-15 split); add new entries here, not to the index.

## Regression tests via pymacos (~/dev/macos/app/pymacos/)
- CodeV-comparison tests in `tests/test_api_rx_grating.py` and `tests/test_masks.py`
  cover the geometric / ray-trace paths (6601 tests, all passing).
- PROPER-comparison tests in `tests/proper_compare/` cover the physical-optics paths
  (INT/PIX/DFT-propagation) that CodeV can't validate. Organised by phase:
  - **Phase 1** (`test_cass_ff*.py`, results in `results_phase1/`): far-field
    image-plane PSF comparison on `Rx_Cass_FarField.in`. Nominal + SM Tx/Ty/Tz
    perturbations.  Peak-normalised agreement at 1e-11 with OPD pass-through.
  - **Phase 2** (`test_coro_nfprop.py`, results in `results_phase2/`):
    near-field plane-to-plane propagation between Elt 2 and Elt 3 of
    `Rx_Coro.in` (HCIT-style coronagraph, simplified-conic version).
    Sum-normalised agreement at 2.4e-14 RMS, 4.8e-13 max -- at
    double-precision FFT round-off (needs the runtime `dx_at()` query
    described below + odd `nGridpts=511`).
  - **Phase 3 + 4 + 5** (`test_coro_nfprop_phase3.py`, results in
    `results_phase3/`): six additional Coro steps:
      - 3a NFPlane 5→6 (sampling-limited 3.7e-8)
      - 3b sphere→plane 8→9 (4.2e-11)
      - 4a pupil→pupil 8→10 through focus (5.9e-13)
      - 4b NFPlane 13→14 (7.4e-5; localized post-focus diffraction ring)
      - 5.1 ExitPupil 20→FocalPlane 21, no mask (2.3e-9)
      - 5.2 same with FPM=400 um + Lyot=14 mm coronagraph
        (2.6e-6 Strehl-norm against a peak suppressed by 3.2 million
        relative to the un-coronagraphed baseline).
  - **Phase 6a** (`test_coro_apodizer.py` + `apodizer.py` + new
    `pymacos.apodize` wrapper): pupil apodisation via a user-supplied
    NxN amplitude mask, multiplied into macos's WFElt and PROPER's
    wavefront via the same numpy array.  Apodiser construction uses
    KxK super-sampling for sub-pixel area-weighted aperture edges so
    low-N results converge to high-N as the same physical shape.
    First test (Gaussian-edge pupil at Elt 5, NFPlane to Elt 6):
    4.0e-8 max, 1.1e-9 RMS (same sampling-limited regime as 3a,
    confirms the wrapper integrates correctly with downstream
    propagation).
  - **Contrast scoring** (`test_coro_contrast_curve.py` +
    `contrast.py`): radial dark-zone contrast vs lambda/D at the
    science focal plane.  lambda/D derived empirically from the
    no-mask PSF's first Airy null (1.22 lambda/D with a fractional-
    depth guard).  Phase 5.2 dark-zone contrast hits ~3e-10 in the
    7-10 lambda/D range; bright outer-ring artefact at ~15 lambda/D
    (Lyot edge diffraction).  Baseline for Phase 6b/c apodised
    designs to score against.
- Run via `./run_proper_tests.sh` at the pymacos root.  It rebuilds pymacosf90
  (if needed) and invokes each phase in its own pytest process to dodge a
  pymacos state-leak across model_size transitions (512 ↔ 1024).  Artefacts
  go into per-phase `results_phaseN/` directories.
- The pymacos<->PROPER coupling needs three reconciliations to reach the
  observed agreement:
  - **Aperture match.** PROPER takes amplitude DIRECTLY from macos's mask
    via `prop_multiply`, NOT from an analytical circular_aperture +
    obscurations model.  Mismatched apertures put light where macos has
    zeroed it out, breaking the wavefront tilt and halving the apparent
    PSF shift under perturbation.
  - **Sign flip.** macos OPD sign convention is opposite to PROPER's
    `prop_add_phase` input.  Default `opd_sign_flip=True` reconciles them.
  - **Normalisation choice.** `compare_and_record` takes `norm_kind=`
    `'peak'` (Strehl-norm, default; right for image-plane PSFs) or `'sum'`
    (flux-norm; right for pupil-plane / near-field intensities).  Peak-norm
    inflates the residual on flat-top NF PSFs (where peak position inside
    a uniform region is noise-dominated); sum-norm gives the physically-
    meaningful flux-conservation precision.
- Centroid-based (not peak-based) alignment in `compare_and_record`:
  intensity-weighted center of mass is robust for both sharp Airy peaks
  (Phase 1) and flat-top NF pillars (Phase 2).

## macos_api_mod: language-neutral wrapper layer for pymacos + mmacos
*(The routine catalog is cmdref Part II (generated from the api source); the bindings program is PLAN_CONSOLIDATION §1.4a/b, BRIEF_to_bindings.md.  Below: the layer's shape and its porting record.)*

`src/macos_api_mod.F90` (compiled into `libsmacos.a`) is the
shared SMACOS-call wrapper that both `pymacos` (Python) and `mmacos`
(MATLAB) bind into.  Lives in `MODULE macos_api_mod`; holds the SMACOS
call-line buffer (`command`, `CARG/DARG/IARG/LARG/RARG`), the shared
output arrays (`PixArray`, `OPDMat`, `RaySpot`, `OPD`, `SPOT`, `PIX`,
`USER`), the package-level state flags (`firstEntry`, `rxLoaded`), and
~96 wrapper subroutines covering init, load_rx, save_rx, modified_rx,
n_elt, trace_rays, opd_val, spot_cmd/get, int_cmd/get, cfield_cmd/get,
cfield_apodize, elt_dx_get, base_unit_to_metres, perturb_elt,
prb_elt(_grp), the elt_* Rx-inspection/modification family, the
source-side set_src_*/get_src_*, the elt_grp_* family, stop_info_*,
xp_get/set/fnd, sxp_fnd, ors_run, srs_run, plus internal helpers
(`SystemCheck`, `EltRangeChk`, `StatusChk1`, `translateSurfaceID`,
`translateEltID`, `checkSurfaceID`, `checkEltID`).

`ray_status_get(OK, RayStatus_, RayFailElt_, nRays)` (added 2026-06-12,
Q2) exposes `elt_mod`'s per-ray `RayStatus(:)` / `RayFailElt(:)`
(`RayStat_OK/Obscured/Miss/Bracket/MaxIter/Undef`) verbatim from the
last trace — the per-category complement to `ray_info_get`'s binary
LRayOK/LRayPass.  mmacos veneer: `get_ray_status(N)`.  Backs the design
layer's ray-loss guard (`PLAN_DESIGN_LAYER.md` §1.3.4).

`srt_trace(OK, xoff, yoff, iEndElt, Pos_, Dir_, IndPrev_, IndCur_, RayOK_, Status_,
FailElt_, nElt_)` (2026-10-17, BRIEF_to_bindings B.2, the first single-ray routine) is the CLI's
SRT made SMACOS-dispatched (LoadStack already had its entry; only `#ifdef MACOS_CMD` kept it out):
one ray from a normalized source-aperture point, its crossing and outgoing direction at each
element from traceutil_mod's `thisRay`.  SRTrace's CSMACOS dump (a `status="replace"` write to
`filnam` = the deck's path without `.in`) was removed with it.  The surface normal SRTrace saves
is NOT returned: CTRACE updates `Nsrfm` only where it reflects or refracts, so other columns
hold the last ray's.  An OBSCURED ray keeps `LRayOK` (it is traced on; `Status_` = Obscured).
The veneers (`macos.srt`, pymacos `srt`) mark the trace modified: SRTrace re-seeds the source
ray set.  Gates tSrt / test_srt.py (the CLI's printed numbers + the paraboloid sag + the axial
focus + a full trace unchanged after it).

`ray_trace(OK, iRay, ...)` (the CLI's RAY) and `segray_trace(OK, iSeg, ...)` (SEGRAYTRACE; the
ray through Segment element iSeg's `RptElt`, forced onto that segment) return the same buffers
from `thisRay`: under SMACOS each handler calls `ThisRayAlloc(nElt)` and sets `ifSRT` around its
one CTRACE; the CLI path prints as before.  **A SMACOS handler must not loop back to its prompt**:
the prompt re-reads an EMPTY stack and keeps the old value, so RAY's out-of-range re-prompt and
every `GO TO 11` in SEGRAYTRACE hung the host -- both now re-prompt under `MACOS_CMD` only.
segray_trace refuses a non-Segment element before the call and clears `thisRay`, so a refusal
inside the handler cannot return the previous call's ray.  For the Segment elements the ray does
not meet, a column repeats the previous state (the source point before the hit segment, the hit
segment's after).  Found on the way: CTRACE clears `ifRayPrint` on return, and SEGRAYTRACE set it
once before its loop -- a second segment in one command traced silently (journal leg added).
Gates tSegRay / test_segray.py (the CLI's numbers for segments 3 and 7; every segment's crossing
on the chief-parallel line through its `RptElt`, from the deck's lines).

**`trace_rays` refuses a Segment, NSRefractor or NSReflector element (2026-12-24, Dave's word).**
The OPD command declines those types ("OPD: cannot evaluate at a ... element (elt N); command
aborted") and leaves the ray buffers alone; `trace_rays` told failure from `nRay == 0` only.  So a
trace to such an element FAILED when nothing had been traced since the load, and after any trace
RETURNED `OK = PASS` WITH THE EARLIER TRACE'S RAYS.  A loop `for k = 1:nElt, trace(k)` therefore
read stale rays at every such element.  On a deck that BEGINS with segments `macos.view_rx`
stopped when nothing had been traced and, after a trace, took every stopped ray as stopped at
element 1; `macos.view_decks`, which loads its decks itself, stopped.  (Where a traceable element
comes first, the stale rays are those of element k-1 and no harm showed.)  Now the wrapper
returns FAIL before the call (as `spot_cmd`, `int_cmd`, `compose_start`, `cfield_cmd` already
did) and names it with `emsg`; the veneers (`macos.trace`: `macos:trace:noEvaluation`; pymacos
`trace_rays`) name the element and its type, looked up on the failure path only.

**Do not find a ray's stopping element by stepping a trace over the elements.**  One full trace
gives the crossings of every element type (`ray_hist('on')` before it, then `ray_hist` /
`ray_pos_hist`) and, in `ray_status_get`, the element whose aperture stopped each ray (`fail_elt`
of an Obscured ray).  That stamp is the clipping element for a sequential element and for a
Segment (since 2026-10-12); a ray stopped inside a NON-SEQUENTIAL group is stamped at the group's
last element (`tracesub.F`, `iElt = iLastNonSeq` before the stamp), and `nElt+1` is the
end-of-trace fallback (no case known; the viewers warn).  `view_rx`, `view_decks` and, from pull
request 129, pymacos `view` read the stop from it.  `view_rx` still steps to the elements it can,
for the medium between lens faces only; `beam_focus` passes over the three types in its
look-ahead.

Callers that still trace to a single element and were not changed: `+design/Telescope.m` (the
footprint loop), the tma_longslit, bench_ctb and bench_layout templates, `challenges/dyson5/
dyson5_run.m`, tBench, tTmaLongslit (loops over all elements, on decks that hold none of the three
types), and `pupil_quality.m`, which traces to element 1: on a deck that begins with a segment it
used to read the earlier trace's rays in silence and now gets the named error.  `ffp`, `pfp`,
`srt_trace`, `xps_cmd` and `ors_run` have no such type check and were not examined.  Gates:
tSegRay / test_segray.py (refused in both states, the earlier trace's rays untouched, the line in
the buffer), tViewRx, tViewDecks (a segmented deck measured).  Only the Segment refusal is
tested; no fixture here has a non-sequential element as a trace target.

`ref_rays(OK, iKind, RefRay_, Off_, nRef_)` (RRAY iKind=1, PRAY iKind=2; nRef_ = mPupRay = 9)
returns `refRay` and the new `refRayOff(2,mPupRay)` (elt_mod; each found ray's XY offset from the
chief ray in the source grid frame -- FSR returns it in `srp`, which the handlers overwrote).
`-1` = no ray found, `0` = a slot the kind does not fill.  Engine defects fixed with it: PRAY's
first ring point read `srp(1)=9.0` (ray 2 was RRAY's +x edge ray); RRAY left slots 6..9 holding a
previous PRAY's rays and TPR traced them; FSR left `ifRayPrint=.TRUE.`, so the next OPD printed
every ray's segments (CLI and bindings alike) -- FSR now restores the caller's value.  **The
single-ray api routines restore `nGridPts`**: ColSource sets the global `nGridPts = npts` (one
short) and only `SUBROUTINE OPD` puts it back, so after RAY / SEGRAYTRACE / RRAY / PRAY the
`get_src_sampling` / `opd_val` / `opd_mask_get` callers saw nGridPts-1 and pymacos `opd()` /
mmacos `macos.opd` returned a crop of the last map (SRT does not leak it).  ray_trace,
segray_trace and ref_rays save it before the SMACOS call and restore it after.  Gates tRefRays /
test_ref_rays.py (the CLI's ids and offsets on Rx_Cass_FarField; each ray within two grid
spacings of its edge / 0.9-ring point from the deck's Aperture=; the ring's mirror symmetry;
each offset tied to its index through `ray()`; RRAY's cleared slots; the map read WITHOUT a
re-trace; no ray printing after) and the `*_leaves_the_session_grid` legs in tSrt / tSegRay /
test_srt.py / test_segray.py.

The MATLAB **design layer** (`macos.design.System`,
`app/mmacos/src/+macos/+design/`) is the first heavy consumer of
this wrapper surface — import (`from_rx`) → `sensitivities` (harvests the
Phase 7 `dw_dx` channels) → `vary`/`evaluate`/`optimize`.  It adds no
Fortran; it's a pure MATLAB layer over these routines.  Note: SLSQP
objects live in `libslsqplib.a`, a separate archive from `libsmacos.a`
— any binding that links libsmacos must also link slsqplib (the SLSQP
back end references `slsqp_`).

Promotion history: until §5.2 the file lived in
`pymacos/src/cmake/source/macos_api_mod.F90` and was
compiled separately by each binding's own CMake/Make build.  Now it
lives in `src/` and the binding builds just link `libsmacos.a`
+ pull the `.mod` from `mod_smacos/`.  pymacos's `CMakeLists.txt`
takes `MACOS_BUILD_DIR` as a cache var (default
`~/dev/macos/build_release`); mmacos's Makefile takes the same.

gfortran cleanliness: the file is portable across ifx and gfortran
as of §5.2.  Notable porting fixes — replaced `(/'m','cm',...'/)`
implicit-length char arrays with explicit `character(len=4)` forms;
converted all `do concurrent` to plain `DO` loops (some inside
`BLOCK` for index-decl scoping); 50× `LOGICAL == PASS/FAIL` sites
swapped to `.eqv.`; 16× INTEGER-comparison sites switched to integer
equality (`var == 0` / `var /= 0`) where the variable was INTEGER;
LOGICAL-array `ifGlobal` tests rewritten in `prb_elt_grp`; bare
LOGICAL `filter` test in `set_src_csys`.  pymacos pytest 6601/6601
+ PROPER-compare green under both compilers; mmacos 11/11 under
both.


## pymacos intensity() / complex_field() / dx_at() / apodize() wrappers
> These span `macos_api_mod.F90` + `pymacos_f2py.f90` + `macos.py`.
> The Python-facing detail already lives in
> `app/pymacos/CLAUDE.md` — keep it there (single source
> of truth) and reference it; do not duplicate. The buffer-wrapper
> *template* (spot_cmd/spot_get pattern) belongs with macos_api_mod above.

## Coronagraph mask element type (silent failure mode)
*(Documented: Manual §6 "Setting up Diffraction Propagations" (masks) and §4 Reference Surfaces.  Below: how it was found.)*
Circular obscurations declared in a prescription (`nObs`, `ObsType=Circle`,
`ObsVec=...`) are **only applied to the diffraction-grid wavefront when the
element is `Element= Obscuring`**.  If the element is `Element= Reference`
(or any non-Obscuring type), macos still parses the obscuration metadata
and applies it to geometric rays during ray tracing, but the
diffraction-grid `WFElt` array sails through untouched -- a hard-edge
"mask" that's invisible to the diffraction propagation.

Caught while building the Phase 5 coronagraph test
(`tests/proper_compare/test_coro_nfprop_phase3.py`).  Original
`Rx_Coro_FPM.in` had Elt 9 (the FPM) as `Element= Reference` with a
132 um circular obscuration -- it looked like a working coronagraph
in the prescription, but `complex_field(9)` and `intensity(9)` were
byte-identical with and without the mask.  Suppression at the science
focal plane was ~17%, all of which came from flux trimming at the
Lyot stop (Elt 14) -- not the FPM.  After changing to
`Element= Obscuring`, the FPM finally bites: on-axis suppression at
Elt 21 became factor ~1e5 from FPM alone, factor ~3e6 with the Lyot.

The right model to follow is `docs/macos-manual/examples/CoroExample.in`
Elt 6 (the working CoroMask).  Any new coronagraph test prescription
should use `Element= Obscuring` for the mask element.

## One default per option: a veneer never carries a default an api getter can supply (2026-10-16)

Dave's rule (2026-10-10, PLAN_CONSOLIDATION 1.4a; landed by BRIEF_to_bindings A.6):
every session/user option the bindings expose has ONE default, held by the
ENGINE (set at allocation where it is engine state); the CLI, mmacos and pymacos
inherit it.  A veneer that needs the value reads the api getter (`modes_get`,
`opd_ref_get`, `ffcut_get`, ...); an omitted argument means "the engine's", never
a literal restated in the veneer.  Where the api has NO getter (spot centre
`spcOption`, the OBS option `iObsOpt`, model size) the veneer's literal is a
restatement that can drift: the table marks it **agrees** and the fix is an api
getter (a new routine -- Dave's call), not a second literal.

The table is cmdref `25_defaults.md`, GENERATED by
`app/mmacos/src/gen_mex_wrappers.py --targets defaults` from
`binding_overrides.OPTIONS`: every quoted default is READ from its source (engine
allocation site, mmacos `.m` arguments block, pymacos signature) at generation
time, and a pattern that stops matching stops the generator -- the table cannot
keep describing a default the code no longer has.  Gates: mmacos `tDefaults` +
pymacos `test_defaults.py`, the same decks and the SAME numbers in both.

Drift found and fixed 2026-10-16 (each by REMOVING the restatement):
- the eight mmacos dw_* harvests defaulted `opd_ref='chief'` and re-applied it
  after their reload: on `tst_opdref_mean.in` (`UseChfRay4OPD= N`) the harvest's
  `w_nom` was the CHIEF map (|w_nom - opd()| up to 2.518e-12 against the deck's
  mean) and the session was left on chief.  Default now '' = the deck's own.
- `fex` / `sxp` (both bindings) defaulted `mode=1`; the CLI's FEX reads the
  session's CENTROID/CHIEFRAY mode.  Default now = `modes_get().centroid`.
  (mmacos `sxp` also refused `mode=0`: `mustBePositive`.)
Dave's rulings (2026-10-16) on the three routed items: (1) model size defaults to
256 everywhere -- the CLI's start-up prompt already took 256 on Return
(`default_problem_size`, macos_mod.F; the first table said "no default", a misread
of the commented-out lines), mmacos `init` gains `= 256`, pymacos `init` was 512;
(2) api getters `spc_option_get` and `obs_opt_get` added, the spot centre and the
OBS option now inherit, and `spot_cmd` restores `spcOption` after its SPOT (the
`xp_fnd` / `ifCentroid` pattern: a per-call centre never changes the session); (3)
pymacos `spot()` returns the api's 4-vector shift [chief xy, vertex xy], the
mmacos convention.


## save_rx answers Replace? only when CSAVE asks (PLAN_CONSOLIDATION 1.2 (v), 2026-10-22)
The wrapper passed `CARG(2) = 'YES'` on every call; CSAVE (iosub.inc) asks "Replace?" only when
`<first word of the name>.in` exists, so for a new file the token fell through to the SMACOS loop
and printed `** Unknown command = YES`.  Now `save_rx` INQUIREs that name and passes 'YES' only if
it exists, and `LoadStack` (smacosutil.F) does not push a blank second token for SAVE / JOURNAL
(`C2CW` on a blank argument scans past its buffer).  General rule: a wrapper that pre-answers a
prompt must answer only the prompts the handler will actually ask.  Gates: pymacos
test_save_new_file_quiet.py, mmacos tSaveNewFileQuiet (a matlab -batch subprocess -- the Fortran
stdout is not visible to evalc).

## Future items from the ToDo census (2026-10-22, BRIEF_to_cleanup_round1)
- The api's SMACOS call-line buffers (`command`, `CARG`) are `len=256`, not `max_cmd_len`, and
  `save_rx` bounds the name by that 256.  Change them together.
- The Zernike set / get family (`elt_srf_zrn_set` / `_get` / `_mode_set` beside `elt_srf_zrn_coef`)
  could be one set / get pair.

## MACOS_CONSOLE: the engine's console output inside a host (emsg_mod, 2026-11-20)
Every `WRITE(*,...)` in the engine writes to the process's console handle.  A host that closes
or redirects that handle while the engine is loaded leaves the Fortran runtime with a write that
fails, and the runtime ENDS THE PROCESS: `forrtl: severe (38): error during write, unit -1`.
Seen at random under pytest's output capture on Windows (L. Marchen 2026-11-20, exit code 28
after the CLOSE of unit 77 also failed); reproduced on Linux by `os.close(1)` under pymacos
(exit code 38), and by writing to `/dev/full`.
- `emsg_console_from_env` (emsg_mod.F90), called first thing in the api's `init`, reads
  `MACOS_CONSOLE` ONCE per process: unset or `on` = the console; `off` = the null device
  (`/dev/null`, else `NUL`); anything else = a file of that name, appended to.  It is an
  environment setting, not an api routine, so no binding changed; set it before the first init.
- It works by `OPEN(UNIT=6, ...)`, and **ifx sends `WRITE(*)` and `PRINT` to the console
  whatever unit 6 is connected to unless compiled with `-assume noold_unit_star`** (measured,
  ifx 2025.3.2: the default and `old_unit_star` both keep `*` on the console; `noold_unit_star`
  makes `*` follow unit 6, and a CLOSE(6) returns it to the console).  The option is on the
  engine's three ifx flag sets in the top-level CMakeLists.txt.  gfortran needs no option.  The
  binding stubs (mmacos_mex.F, mmacos_gen.F, pymacos_f2py.f90) have no console writes; GMI.F has
  three and is not covered.
- The message buffer is unaffected: `emsg_put` keeps each line whether or not it is printed.
- **gfortran differs in three ways** (gfortran 13.3 on Linux, and the same on gfortran 16.1 on
  arm64 macOS, CCMac's gate, ten legs of ten; measured 2026-11-20 with this routine linked
  into a small driver, `tests/cli/tools/console_gate.sh`; the gate fails four legs on the
  routine as first written):
  - its runtime does NOT end the process on a failed console write, so in a gfortran host
    (the Mac, the mmacos mex) the setting quiets or logs the engine and protects nothing;
  - `OPEN(UNIT=6, ...)` while the host has already closed descriptor 1 fails "Error closing file
    in OPEN statement" and then faults (SIGSEGV).  Hence the `CLOSE(UNIT=6, IOSTAT=)` ahead of
    the OPEN; ifx does not need it and does not mind it;
  - an `OPEN(UNIT=6, FILE=<a file that cannot be opened>)` fails AFTER closing unit 6, and
    `WRITE(*)` then goes to a new file `fort.6`.  Hence the target is opened first on a unit of
    its own (`NEWUNIT`), and unit 6 is touched only if that worked.
- Gates: `tests/cli/tools/console_gate.sh [gfortran|ifx]` (the routine alone, ten legs per
  compiler) and `app/pymacos/tests/test_console.py` (through the api, fresh process per leg).  The negative control closes
  descriptor 1 with the console on: an ifx engine must die, a gfortran engine must survive (the
  test reads which runtime the library is linked to).  The off leg runs with the descriptor
  closed after init and before it.
- **On Windows the setting is the cure and the compiler option alone is not** (L. Marchen, reported
  2026-11-30; ifx 2025.3.2, Python 3.14, branch at 4e23d93b).  Batch A (398 tests) under pytest's
  default capture: with the console on, 3 runs of 3 crashed, each at the same test after 170
  results, `error during write, unit 6, file CONOUT$` (before the option: 4 of 6, at varying
  places, "unit -1"); with `MACOS_CONSOLE=off`, 0 of 3.  So `app/pymacos/tests/conftest.py` sets
  `MACOS_CONSOLE=off` on win32 (a caller's own value is kept), tests that start a child to read
  the engine's printed text give it `context.child_env()` (the environment without the setting;
  the child writes to a pipe), and `test_messages`' capfd leg is skipped wherever the console is
  not on.  The negative control is NOT repeatable on Windows (the child died in 6 runs of 12), so
  on win32 it accepts either outcome.  The pymacos README's Windows notes tell a notebook user
  the same.

## The engine's message buffer: emsg_mod + messages_count / _get / _clear (PLAN_CONSOLIDATION 1.2 (ee), 2026-10-22)
The engine's notes, warnings and refusals are Fortran unit-6 text, and unit 6 does not reach file
descriptor 1 across the FFI on macOS (CCMac's gates 4 and 6): a nested `matlab -batch` and pytest's
capfd read nothing there, so six binding tests were guarded on the Mac.  Now `emsg_mod`
(`emsg_mod.F90`, USEd by elt_mod, so every elt_mod user sees it) keeps each line as well as printing it:
- **Converted sites (228):** every stdout write of msmacosio.inc (113), elt_mod.F's parse helpers (7),
  iosub.inc ChkDf2 (71), surfsub.F GridInit (10), smacosio.F MBFile6 + PARSE_LOH (14), design_optim.F
  nls_optim_dvr's ` ** ` lines (12, CALIB's cause and abort lines) and the SMACOS loop's
  `** Unknown command` (macos_cmd_loop.inc).  Each `WRITE(*,ctl) list` is `WRITE(emsgRec,ctl) list`
  plus `CALL emsg_put` after the statement: the internal write fills one or more of emsgRec's 16
  records (1024 wide; a `/` format gives several), emsg_put prints each written record with `(A)` and
  keeps it.  The records start as CHAR(0), so the CALL after a one-line `IF (...) WRITE` that did not
  run does nothing.  New code calls `emsg(text)`.  The conversion was scripted with checks (the whole
  statement found, no comment inside it, not a DO terminator, no ADVANCE=, nothing after a `;`,
  <= 132 columns): `tools/emsg_convert.py`, idempotent -- re-use it for more sites rather than hand-editing.
- **Unit 6 is unchanged** except that ifx no longer wraps a list-directed line at 80 columns (an
  internal record is as wide as emsgRec); trailing blanks are trimmed.
- **2026-11-18, the path lines that still wrapped.**  From a clone whose path is long, the ifx CLI
  split `Input file <path> being loaded.` over three lines, and 9 of the 122 command journals could
  not find it (11 with the start-up line below); the journals and `make transcripts` had to be run
  through a short link.  Two fixes, by kind:
  - the CLI's own deck-load line (`macosio.F`, the twin of MBFile6's) is converted by the tool, from
    its table (`' being loaded.'`, site 229);
  - `param_mod.F`'s start-up lines -- `Using parameter file "..."`, the two lines of the stale
    `$MACOS_HOME` warning, the build's data directory -- use explicit formats (`'(1X,3A)'` and the
    like), NOT emsg: they print before any deck is loaded, in every binding session, and would put
    a line in each session's message buffer.  The `1X` keeps the blank list-directed output wrote,
    so the text is unchanged for a path that fitted.
  With both, the command journals pass from a long path on both compilers and the manual's
  dialogs regenerate there with no change.  `STARTUP_size.jou` reads its binary's path with
  `ps -ww`; plain `ps` cuts the line at the terminal width (80 under the gate).
- **The buffer** keeps the last 500 lines (256 characters each) since the last clear and counts the
  older ones as dropped.  api: `messages_count(OK, nLines_, nChars_, nDropped_)`,
  `messages_get(OK, Codes_, nChars)` (the kept lines joined by LF as character codes -- the generator
  has no string output; nChars must equal messages_count's), `messages_clear(OK)`; all PASS with no
  Rx loaded.  Veneers: pymacos `messages(clear=True)`, mmacos `macos.messages(clear)` -- each returns
  the lines and empties the buffer, a first entry `(<n> earlier messages dropped)` when it overflowed.
  pymacos `load()` and mmacos `macos.load_rx` put the last ` ** ` lines in their load-failure error.
- **Tests:** a nested-MATLAB child echoes the buffer through MATLAB's fprintf, tagged `MSG|`
  (tests/private `msg_echo_` / `msg_text_`), so the count is the same on Linux (where the untagged
  unit-6 copy also arrives) and the Mac.  tRxRefuse, tRxShortCoef, tRxLineEndings, tSaveNewFileQuiet
  lost their `assumeTrue(~ismac)`, tCalibMatrix its `if ~ismac`; pymacos test_rx_parse_warnings and
  test_save_new_file_quiet read `messages()` instead of capfd and lost their darwin skips.  New gates
  tMessages / test_messages.py (a refused load named in the buffer and the error, keep vs empty, the
  dropped count; pymacos also checks on Linux that every kept line was printed, in order).
- **Not converted (a census for later):** the rest of the command loop's ` ** ` lines (~45), macos_ops.F,
  and the CLI-only loader in macosio.F.  A binding that needs one of them: convert it with the script.

## SINT through the api: sint_cmd, and a SMACOS prompt must never loop back (BRIEF_to_bindings B.2, 2026-10-23)

`sint_cmd(OK, nSet_, Set_, nElt_)` issues SINT through SMACOS (it was already in the shared
`macos_cmd_loop.inc`; LoadStack loads the bare command) and returns, per element, 1 = data set,
-1 = an Interpolated surface not set (it traces as its base conic), 0 = not one.  Veneers
`macos.sint` / pymacos `sint()`; gates tSint / test_sint.py (the CLI's numbers from
`tests/cli/cmd/SINT_short_file.jou`).  Three findings in `SetIntSrf` (iosub.inc), all fixed:

- **A SMACOS prompt that loops back hangs the host.**  An empty SMACOS stack does not return
  blank: `READ_LOH` calls `PARSE_LOH`, which re-parses the one-line command STACK, so the
  missing-file prompt (`CACCEPT(...,'QUIT',...)` then GO TO 1) read back 'SINT' forever (pytest
  at 100% CPU) -- the default 'QUIT' is never seen.  `smacosio.F` now `#define SMACOS_IO` before
  `#include "iosub.inc"`, and a prompting iosub routine takes an `#ifdef SMACOS_IO` no-prompt
  branch (SetIntSrf: the element is not set, the reason in the buffer).  Any other iosub.inc
  prompt reachable from an api routine needs the same branch; none is audited yet.
- **The data-file name differed by front end.**  `filnam` keeps the deck's '.in' in the CLI and
  drops it under SMACOS, so the CLI read `<deck>.in.srfN.txt` and the bindings `<deck>.srfN.txt`.
  Each now tries its own spelling, then the other (each miss named in the buffer).
- **A file shorter than its header kept one unread row.**  `jDP=jDP+1` ran before the READ, so
  END=4 left jDP one past the rows read and the unread `SURFACE` row (whatever the stack held) was
  a data point: on tst_trace_rewrites.in, P-V 1.906e-6 -> 4.128e-6 (gfortran) / 3.837e-6 (ifx),
  silently.  The rows read are used, with `** Interpolated surface data, element N: <file>
  declares M points, K read; the points read are used`; fewer than 3 read is "Too few".  The
  short file stays tolerated (guards warn).  SetIntSrf's writes go through the message buffer
  (tools/emsg_convert.py's iosub.inc scope is ChkDf2 + SetIntSrf).

## modes_set, and OBS is not a session mode (2026-10-28, Dave's rulings in PLAN_CONSOLIDATION 3a / 1.2 (cccc))

- **`modes_set(OK, centroid, lneg)`** sets the two session modes that had no setter
  (CENTROID/CHIEFRAY -> `ifCentroid`, LNEG/NOLNEG -> `ifLNegOK`); 1 on, 0 off, -1 leave.  It
  issues the CLI's own commands through SMACOS (one semantics; `modes_get` reads the result),
  needs `init` but NOT a loaded Rx (a session mode is set before or after a load and survives
  it), and dirties the trace (MODIFY) only when LNEG changed with an Rx loaded.  Polarization
  and vector diffraction keep `pol_set` / `vecdif_set`; CIR is not in the bindings' engine.
  Veneers: `macos.modes('centroid', tf, 'lneg', tf)` (name-value on the getter),
  `pymacos.modes_set(centroid=, lneg=)`.  Gates: tSessionModes (6), pymacos
  test_session_modes (5), `MODE_obs_notice.jou`.
- **LoadStack captured CENTROID as CENTER.**  `smacosutil.F LoadStack` matched
  `LCMP(command,'CEN',3)` -- the command loop needs five letters for CENTER -- so an api
  `command = 'CENTROID'` pushed CENTER's arguments (IARG(1), DARG(1:2), CARG(1)) and the loop read
  them back as commands (`** Unknown command = 0` ...; with CARG blank, C2CW overran into the
  stack itself: `= ENTROID`).  Now `LCMP(command,'CENTER',5)`.  The lesson is the rx_io one
  again: **a shorter LCMP captures look-alikes**.  Gate: the stray-command assertion in
  tSessionModes / test_session_modes through the message buffer (`messages()` after the set).
- **LoadStack keyword audit (2026-10-29, PLAN 1.2 (dddd)).**  Every `LCMP(command,...)` in
  `smacosutil.F LoadStack` was compared with the command loop's lengths and with the api's
  command strings (`command = '...'` in `macos_api_mod.F90`): no api command is captured by a
  branch for another command (the five prefix overlaps -- SPC/SPCENTER, INT/INTENSITY,
  FEX/FEXIT, PIXEL/PIXILATE, LPI/LPIXILATE -- are the same command spelled short).  The (dddd)
  noise had a different cause: LoadStack's DRAW branch pushed IARG(1:3) and CARG(1) for the
  api's DATA-ONLY DRAW (`draw_rays_cmd`, `DrawDataOnly`), whose handler reads the DrawData*
  module variables and never the stack, so the loop read the STALE values back as commands
  (`** Unknown command = 13`, `= 0`, `= 0`, `= <rx path>`) after every draw_rays.  Now
  `IF (LCMP(command,'DRAW',3) .AND. DrawDataOnly) GO TO 110` (LoadStack `USE src_mod, ONLY:
  DrawDataOnly`).  The rule for a new api command: **either the dialog consumes every token
  LoadStack pushes, or LoadStack pushes nothing for it** -- check with `messages()` after the
  call.  Gates: tDrawFrameGuard/test_draw_rays_leaves_no_stray_commands and
  test_bindings_a3/test_draw_rays_leaves_no_stray_commands (both red on the 10-28 builds).
- **OBS is NOT a session mode: a LOAD resets it to POSITIVE** (Dave's ruling 2026-10-28; CC
  had shipped the opposite for a day, 7e9ed0a4).  `macos_cmd_loop.inc`'s LOAD always reset
  `iObsOpt=1`, silently and AFTER the modes notice, so the veneers' "persists across loads"
  (macos.obs, pymacos obs_set, 2026-10-16) was false; now the reset says so when the option was
  not POSITIVE (`LOAD: OBS ALL reset to POSITIVE` / `OBS NEGATIVE`), RESET and allocation set
  POSITIVE as before, STATUS shows the option, `modes().obs` reads it, and `in_force` names
  the five modes only.  Consumers audited: coro_planet_demo sets ALL and restores POSITIVE in
  place; tDefaults restores in a cleanup; nothing relied on OBS surviving a load.
  `ModesInForceNote()` takes no argument; `ModesGet` keeps its five.

