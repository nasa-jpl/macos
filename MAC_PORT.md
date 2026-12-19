# MACOS on macOS (Apple Silicon) — build guide + release-gate record

This file is in two parts:
1. **How to build and test on a Mac** — matches the build files as committed
   (gfortran-only; the CMake / Makefile / `makems.sh` Darwin arms are all in
   the tree).
2. **Validation record** — the last clean-clone release-gate run on real
   hardware, its counts, and the Mac-only deltas from Linux.

---

## Part 1 — How to build and test on a Mac

### The one big fact: gfortran end-to-end
`ifx` has no Apple-Silicon (arm64) target, so **gfortran is the compiler** on
macOS (`gfortran-16` from Homebrew GCC; it is also the MathWorks-supported
Linux Fortran compiler, and the project's gfortran build is clean). The C
compiler is **Apple clang** (the CMake `if(APPLE)` arm downgrades the legacy
C's implicit-declaration errors). The mmacos mex is a **direct gfortran link**
against `libmx/libmex/libmat` (not MATLAB's `mex` driver), so there is no
`mex -setup FORTRAN` gate to satisfy — the Mac mex is a link-recipe port.

### Toolchain (Homebrew + a venv)
```
brew install gcc cmake ninja cairo readline      # GCC 16 → gfortran-16, bare `gfortran` symlink
brew install python@3.13                          # pymacos needs ≥3.13
python3.13 -m venv ~/.venv/pymacos && ~/.venv/pymacos/bin/pip install numpy pytest
```
- MATLAB must be the **native arm64** build (R2023b+); the mex arch is `maca64`.
- **XQuartz** must be installed for the interactive `macos` CLI (`/xw`); the
  headless library + bindings do not need it.
- Debugger is **lldb** (gdb is painful on Apple Silicon).
- A **case-sensitive** clone volume is safest (this tree keeps `.f`/`.F`
  distinct); the default case-insensitive APFS happens to work today because no
  such pair currently collides.

### Build files — all Darwin-guarded, Linux/Windows unchanged
These arms are **already committed**; nothing needs editing on a fresh clone:
- **`CMakeLists.txt`** — `if(APPLE)` adds `-Wno-implicit-function-declaration
  -Wno-implicit-int` to the C flags; the GNU-ld-only `-Wl,--disable-new-dtags`
  is wrapped in `if(NOT APPLE)`; the readline block uses **Homebrew's**
  `libreadline.a` on macOS (`brew --prefix readline`), warning-but-continuing
  if absent; MATLAB auto-detected; vendored **pixman** arch-gated (x86 SSE off
  on arm64, generic C paths).
- **`makems.sh`** — Darwin-guarded: a portable job count (`sysctl
  hw.logicalcpu`, since `nproc` is Linux-only) and the Linux-only bundled-
  readline bootstrap is **skipped on Darwin** (CMake links Homebrew readline).
- **`app/mmacos/Makefile` + `app/mmacos/CMakeLists.txt`** — Darwin arm: `maca64` /
  `.mexmaca64`, bundle + `-Wl,-undefined,dynamic_lookup`, plain `-lmx -lmex
  -lmat`, `-mcpu=native`, `-lc++`, libgfortran on rpath; `FC` default via
  `ifeq ($(origin FC),default)`.
- **`app/pymacos/src/cmake/CMakeLists.txt`** — `elseif(APPLE)` → MACOS64, gfortran
  flags, `-E -cpp -P` preprocess.

### Build commands (verified 2026-10-19)
```sh
# 1. engine + CLI (gfortran) — libsmacos.a + bin/macos
cd <clone>/macos && source ./makems.sh release gfortran
#    outputs: build_release_gfortran/{lib/libsmacos.a, bin/macos}

# 2. mmacos mex (shell FC may be gfortran-16; pass FC=gfortran explicitly)
cd <clone>/macos/app/mmacos
rm -f src/mmacos.mexmaca64
MACOS_BUILD_DIR=<clone>/macos/build_release_gfortran FC=gfortran make
MACOS_BUILD_DIR=<clone>/macos/build_release_gfortran ./run_mmacos_tests.sh fast

# 3. pymacos (f2py; venv python 3.13)
cd <clone>/macos/app/pymacos/src/cmake
PATH="$HOME/.venv/pymacos/bin:$PATH" cmake -B build_mac -S . \
  -DCMAKE_Fortran_COMPILER=gfortran-16 \
  -DMACOS_BUILD_DIR=<clone>/macos/build_release_gfortran \
  -DPython_EXECUTABLE=$HOME/.venv/pymacos/bin/python
PATH="$HOME/.venv/pymacos/bin:$PATH" cmake --build build_mac
cd <clone>/macos/app/pymacos/tests
PYTHONPATH=<clone>/macos/app/pymacos/src \
~/.venv/pymacos/bin/python -m pytest --ignore=proper_compare -q
```

### GMI (ported 2026-11-18, awaiting its first Mac build)

`app/GMI/Makefile` gained a Darwin branch that follows the mmacos Makefile; `makegmi.sh`
forwards `MATLAB_DIR`; `app/GMI/regression/run_regression.sh` finds MATLAB under
`/Applications`. Until then GMI had never been built on a Mac: the Makefile called
`uname -i`, looked for MATLAB only under `/usr/local/MATLAB`, and linked with GNU-ld
options.

```bash
source ./makems.sh release gfortran      # the engine, as above
source ./makegmi.sh                      # -> app/GMI/GMI.mexmaca64
app/GMI/regression/run_regression.sh     # against references made on Linux x86-64
```

The port was written on Linux, where the build and the regression are unchanged.
First Mac build, 2026-11-18 (CCMac, R2024a, arm64): builds with `MATLAB_DIR` set and with
MATLAB auto-detected, loads, runs and exits MATLAB cleanly. Against the Linux references the
maps differ by 6 to 12 units of round-off of the chief-ray path, eps x L (e2e_pie
5.7e-14 and 8.5e-14 m; e5hex1 1.2e-10 and 8.7e-11 mm). The regression's tolerance was a fixed
1e-12, which the e5hex1 pair missed; it is now 32 of those units for each prescription
(`app/GMI/regression/lib/ref_tolerance.m`), the same rule in both decks' units.

### The load-bearing gotchas (still bite)
- **MATLAB crashing at exit after a prescription load — closed by
  `app/mex_common/mac_pin_libgfortran.c`.** With Homebrew GCC 16.2, MATLAB R2026b and
  macOS 27.3, any `matlab -batch` that loaded a prescription through mmacos or GMI ended
  with a segmentation violation in `_pthread_tsd_cleanup` and status 137, after the work
  was done. The first Fortran file read makes libgfortran register a
  thread-specific-data destructor on MATLAB's interpreter thread; at exit MATLAB unloads
  the MEX and libgfortran with it, and the thread then calls the destructor in unmapped
  memory. The file's load-time constructor re-opens libgfortran `RTLD_NODELETE`, so it
  stays mapped until the process ends. It is linked on macOS only: by both Makefiles, and
  by the mmacos CMake build as an OBJECT library of its own (the mex target's compile
  options are gfortran's, which a C compiler rejects; and a static library would drop a
  file that nothing calls). GCC 16.1 with R2024a on macOS 26.7 does not crash, and the
  pin changes nothing there.
- **`macos_param.txt` + MEX = SIGSEGV — closed for a build run in its own
  tree.** `init` loads `macos_param.txt` from cwd, exe dir, `$MACOS_HOME`, then
  the data directory the build recorded at configure time (`BUILD.md`, "Where
  the engine finds its data files"), so `MACOS_HOME` need not be set.  The
  fourth place used to be a dead `BUILD_LOC`; then `matlab -batch`, which runs
  where there is no param file, hit the engine's abort, and inside the MEX
  that abort is a hard SIGSEGV on the MCR thread (empty fault stack — looks
  like codegen, is not).  It can still happen to a MEX copied away from its
  build tree: set `MACOS_HOME` to a directory that holds the file.
- **`run_mmacos_tests.sh` defaults `MACOS_BUILD_DIR` to
  `build_release_gfortran`** under `$HOME/dev/macos`. A clone elsewhere must
  set it.  (It no longer sets `MACOS_HOME`.)
- **CLI deck lists are written on every run.** `tests/cli/corpus_core.txt` /
  `corpus_committed.txt` hold absolute paths and are no longer tracked:
  `tests/cli/run_cli_tests.sh` calls `make_corpus.sh` at the start of every
  `load`, `corpus` and `extended` run, so there is nothing to regenerate by
  hand (until 2026-11 the lists were committed and had to be rebuilt on every
  other machine).
  - It runs to its last line and prints `core: 165` on macOS since `3df6b4c9`
    (2026-11-02). Before that its `is_rx()` helper returned the status of whatever
    file sorted last under `set -o pipefail`, and on a Mac the script aborted
    after `corpus_committed.txt` and before `corpus_core.txt` (gate 14's finding,
    the re-check's confirmation in Part 2). If an older checkout shows that abort,
    update it; do not hand-build the core list.
- **BSD vs GNU in test journals.** A `tests/cli/cmd/*.jou` that shells out with
  `sed -i -e` (GNU form) fails on BSD/macOS sed (`sed -i '' -e` is the Mac
  form). One journal (`OBS_POLYGON.jou`) hits this.
- **macOS `$TMPDIR` is long** (`/var/folders/…/T/…`); the cmd-gate pty is 80
  columns and sets no winsize, so echoed long paths wrap and break `# EXPECT`
  regexes. Run the cmd gate with a short `TMPDIR` (e.g. `/tmp/cg`) on Mac.
- **`timeout` is not a macOS command** (use `gtimeout` from coreutils, or a
  per-process cap).
- The `-reentrancy=none` ifx thread-at-exit fix is irrelevant here (no Intel
  runtime). Bundled `libreadline.a` arrow-key history is replaced by Homebrew
  readline (above).

---

## Part 2 — Validation record

### 2026-12-19 — the exit-crash pin (`app/mex_common/mac_pin_libgfortran.c`), on two Macs
The reproduction, from `app/mmacos`:
`matlab -batch "run('mmacos_setup.m'); macos.init(128); macos.load_rx('<clone>/macos/docs/macos-manual/examples/Cassegrain.in'); disp('LOAD_OK')"; echo "exit status $?"`.

| Machine | Build of the mex | Without the pin | With the pin |
|---|---|---|---|
| M1 Max, macOS 26.7.3, gfortran 16.1.0, MATLAB R2024a | Makefile | `LOAD_OK`, status 0 | `LOAD_OK`, status 0 |
| Mac mini (Apple silicon), macOS 27.3, gfortran 16.2.0, MATLAB R2026b | Makefile | `LOAD_OK`, then status 137, twice | `LOAD_OK`, status 0, twice |
| the same Mac mini | CMake, `app/mmacos` alone, Ninja | `LOAD_OK`, then status 137, twice | `LOAD_OK`, status 0, twice |

On the M1 Max, with the pin linked into the mmacos mex and GMI: mmacos fast **863 pass, 0 fail,
2 incomplete** and GMI **7 of 7**, test by test the same as the 4.0.0 gate on `161dfd0b` (the 2
incomplete are the workbook pair, which needs LibreOffice). `nm` shows `_mac_pin_libgfortran` in
both bundles. **Not run with the pin:** the non-fast mmacos groups; pymacos, which does not link the
file; an Intel Mac. One trap when taking the pin out again: `makegmi.sh` does not relink a GMI
bundle that is newer than its objects, so remove `app/GMI/GMI.mexmaca64` first.

### 2026-11-18 — full gate on the merged `mr_merge` (`b5b37c34`, fresh clone, gfortran 16.1.0, MATLAB R2024a arm64)
The whole reorganization (#75–#82, #87), the GMI Mac port, the rebuilt manuals and the print fix,
tested together for the first time. Fresh clone, `MACOS_HOME` unset, everything built from nothing
(engine, `smacos_dvr`, mmacos mex, pymacos, GMI, SegMirMaker). **Every expected count met:** start-up
probe finds `data/` with `MACOS_HOME` unset and warns-then-falls-through when it is stale; CLI load
**166/166** (0 compared — a fresh clone path has no prior record, the gate says so); CLI cmd
**122/122** + 3 must-fail; pymacos **6987/0/1 skip** (incl. `test_data_dir.py` 2/2); mmacos fast
**813/0/3** (the three by-design arm64 incompletes `tCalibStop`-OptTol + two `tBudgetKernel`); GMI
regression **7/7** under `32×eps×L`. After the runs `git status` was clean (the ctb suite rewrote the
tracked fixture `app/mmacos/templates/30_instruments/bench_ctb/ctb_dm.in` in place — the engine adds an
explicit `GridSrfOrder=1` on save-roundtrip — restored).

**The known spot_centroid NaN** (`spot_get`/uninitialized `RaySpot`, fix on `mr_merge_spot_centroid`)
did not surface this run; it is memory-recycling dependent.

**The non-fast mmacos groups, run on the Mac for the first time** (the Mac gate had been size-128
`fast` only). masks (128) **62/0/0** clean. The size-256+ groups fail only on the known Apple-Silicon
floating-point-print/tolerance class against x86_64-minted references, plus two pre-existing
non-arm64 items — no engine regression in the merged content:
- freeform (256) **201/12**: 4 byte-for-byte `.in` reproduction mismatches (last-digit), 3
  numeric-tolerance, one `tRodgers3` setup assertion (byte-repro, cascading to its 6 tests), one
  `tPolContrast` overcoat-trade (sign flip across the quarter-wave boundary).
- ctb (512) **43/1/2**: `tCtbProp/test_generator_reproduces_hand_decks` misses at ~1e-7 relative; two
  `tE2eSensing` incomplete.
- polfloor (256/512) **20/1**: the same `tPolContrast/test_overcoat_trade_reverses...` test.
- proper (512/1024) **1/22**: every `tProperCompare*` loads a deck from the pre-merge path
  `~/dev/MACOS_resources/pymacos/tests/Rx/...` (the `MACOS_resources` stale-default class CC's #79
  note lists as a separate fix), not an arm64 or engine issue.
- bench1024 (1024) **0/9**: all `tCophiBench` need the pre-generated fixture `redo96_lens_tail.mat`,
  which is not in the repository.

If the size-256+ groups are to join the Mac gate, their references/fixtures need the same
numeric-comparison treatment already applied to `tSegMirMaker` (#77) and the GMI regression.

### 2026-11-18 — GMI's first Mac build (branch `mr_merge_gmi_mac`, gfortran 16.1.0, MATLAB R2024a arm64)

First time GMI has been built on Apple Silicon. `source ./makegmi.sh` builds `app/GMI/GMI.mexmaca64`
both with `MATLAB_DIR` set and with MATLAB auto-detected under `/Applications`; the two CCMac-reported
blockers (`uname -i`, `MATLAB_DIR` not forwarded) and the Linux-only `/usr/local/MATLAB` path and GNU-ld
options are all resolved. Compile flags are the mmacos Mac set; link is `-bundle -undefined dynamic_lookup`
with `-lmx -lmex -lmat` and maca64 + libgfortran rpaths. Only diagnostic is the benign `GMIG.F:491`
rank-mismatch warning (absorbed by `-fallow-argument-mismatch`, as on Linux). The mex loads in MATLAB
with no missing symbol and `matlab -batch` exits cleanly. **Regression 7/7** against the Linux x86-64
references under the new path-scaled tolerance `32 x eps x L` (`ref_tolerance.m`): e2e_pie tests 02/03 at
5.684e-14 / 8.527e-14 (tol 2.271e-13 m); e5hex1 tests 05/06 at 1.164e-10 / 8.731e-11 (tol 4.911e-10 mm) —
the e5hex1 differences that overran the old fixed 1e-12 are last-ULP cross-architecture round-off on a
69,121 mm path, and sit at 7.6 and 5.7 in units of eps x L; test07 refuses half-tolerance-pass / twice-fail
for both decks. No reference re-made, no tolerance hand-edited.

### 2026-11-02 (14) — release gate part A, clean clone (pair macos `0984cd34` + resources `ef2d7f9a`)
Full record: `tests/cli/records/mac_gate_gfortran_0984cd34.md`. The full clean-clone gate on the pair the
release is cut from, before Andy's repo consolidation (part B — re-clone the rewritten repo, gate from
`main`+`dev` — is the Mac's release sign-off). **Gate (14), not (12):** the queued pairs 12 (`08b92085`)
and 13 (`c6c83d55`) were never gated on this Mac (no clone/log/record/commit for either); per Dave they
consume their numbers. On Mac: build OK (**194 api syms**, 192→194); self-contained (`~/matlab` off the
path → tDesignTelescope 73/0; no external addpath; pymacos clone-path only); /png renders clean (white-bg +
ink, not giza-inverted); pymacos **6985/0/1 skip** (the capfd parity leg); load **165/165, 0 movers**; cmd
**122 pass + 3 must-fail red, 0 genuine fail**; mmacos fast **757/1/46 incomplete**. **The one mmacos fail**
is `tSessionModes/test_fex_follows_the_session_axis` — a cross-architecture near-zero (FEX index 2
`1.891e-24` vs `9.507e-25` against ~1e3-scale, `AbsTol 0`), a magnitude bound (`< 1e-23`) not a re-pin; the
46 incomplete are the arm64-filtered classes (tRunCompare/segmentation/MET + SegMirMaker not built). The
pair's new work lands clean on arm64 (GridSrfOrder=3, exact glass match, modes_set, the `(?m)^` header-key
anchor fix, real lenses, the camera family, e2e 9–11). **Two gate-tooling findings for CCL** (neither an
engine defect): `make_corpus.sh` aborts under `set -euo pipefail` before writing `corpus_core.txt` on macOS
(worked around; Part 1 note added); the sharded `-j N` MemAvailable probe reads 0 GB on Darwin and clamps
to one shard (correct results, serial wall). `OBS_POLYGON.jou`'s sed portability was already fixed at gate 5.
No engine-source defect.

**2026-11-02 freeze re-check (pair macos `3c5018de` + resources `e66e2c8`, six docs/tooling commits above
gate 14; no engine Fortran change).** A short re-check, not the full gate (that reruns as release part B on
the rewritten repo). All three gate-14 findings confirmed fixed: (1) `tests/cli/make_corpus.sh` now runs to
its final line and prints `core: 165`, the list fully resolved to the clone (0 stale paths) — resources/macos
freeze fix `3df6b4c9`; (2) `./run_mmacos_tests.sh -j 2 tSessionModes` reads **"31 GB available, 10 cores"**
(not 0) and runs **2 of 2 shards at once**, tSessionModes **6/0/0** — the near-zero `test_fex_follows_the_session_axis`
bounded at 1e-18 (resources `e66e2c8`), and the Mac-way memory/core probe (resources `bfcc8b29`); the empty
second shard's "NO RESULTS" exit-1 is the known runner quirk. (3) the camera/view_rx drawing change:
**tViewRx 7/0, tSmallCamera 8/0, tCassCamera 6/0**. Engine binary unchanged from gate 14 (0 Fortran diffs
`0984cd34..3c5018de`); re-check done on a rebuilt engine+mex at the freeze SHAs.

### 2026-10-23 (11) — re-gate (pair macos `0c0c98c7` + resources `0b39b0a`) — the (ee) message buffer
Full record: `tests/cli/records/mac_gate_gfortran_0c0c98c7.md`. Engine changed: TO's round 2, the api
message buffer (`emsg_mod`, `messages_count/get/clear`) that resolves 1.2 (ee) — the root cause found at
gate 4 (Fortran unit 6 does not cross the FFI on macOS). On Mac: load **165/165** (0 movers); cmd
**118/118** + 2 must-fail (COAT_legacy bounded now, zero genuine fails); mmacos fast **659/0** (up from
656 — the 3 ex-guarded Rx classes now run); pymacos **6971/0/1 skip**; /png clean; self-contained.
**Headline: all 6 MATLAB + 2 pytest formerly-Darwin-guarded tests now PASS on arm64** — tRxRefuse,
tRxShortCoef, tRxLineEndings, tSaveNewFileQuiet, tMessages, tCalibMatrix/trial-loses-chief; and
test_rx_parse_warnings, test_save_new_file_quiet. Only one darwin skip remains, by design (test_messages'
capfd parity leg), and tCalibStop's OptTol leg stays assumeTrue (the arm64 trajectory from gate 6, not a
buffer). **With (ff) closed at gate 9 and (ee) closed here, the Mac line has no engine miss and no
Darwin-guarded test left but the one by-design parity skip.** The root cause reported at gate 4 is fixed at source.

### 2026-10-22 (10) — re-gate (pair macos `b7556b81` + resources `d436b9c`) — TO's cleanup round 1
Full record: `tests/cli/records/mac_gate_gfortran_b7556b81.md`. Engine changed (31 commits: TO's cleanup +
Dave's 10-22 rulings); tests that the gate-9 "no engine defect" state holds. On Mac: load **165/165** with
the **15 GridFile movers present and reading Linux's numbers** (the (f) ruling — grid looked up beside the
deck; SegDemo3 49286/6.66 mm/lost 32, etc., all == Linux; the one near-zero SegDemo.in 6.179D-12 shares 6
figures); cmd **117/117** + 2 must-fail, the new LOH_tokens/GRIDFILE_beside/PROPTYPE_numeric/DOPD journals
green (the (aaa) 142-token refusal reads correctly on macOS); mmacos **656/0**; pymacos **6962/0/3 skip**
(the new side-tree guard passes, save-quiet skips (ee)); /png clean; self-contained. **One cmd red**, a
round-off re-pin not an engine miss: `COAT_legacy.jou` pins the Cassegrain near-zero RMS `1.2937…D-12`;
arm64 reads `1.293491396D-12` (the recurring 1e-12 class) — widen to `1\.293\d*D-12` as for
PGD_reopen_units/WLENS_SWL/ZABERR. No (ff)-class miss remains; the Mac line stays engine-defect-free.

### 2026-10-21 (9) — re-gate (pair macos `ad4161fa` + resources `00697be`) — NO ENGINE MISS LEFT
Full record: `tests/cli/records/mac_gate_gfortran_ad4161fa.md`. Engine changed by **one line** since
gate 8 — the (ff) `LocalCoord` fix (`0efc2dec`), from the source-level bisection in
`tests/cli/records/mac_ff_localcoord.md`. On Mac: load **164/164** (0 movers); cmd **115/115**
(113 journals + 2 must-fail red; **zero genuine failures**); mmacos fast **656/0**; pymacos **6961/0**
(+2 skip); /png clean; self-contained. **COORD_ACOOR passes on Apple Silicon for the first time**
(coaxial frame now `(0,0,1)` not the 76.5° rotation), and the new `COORD_offaxis_frame.jou` reads the
element normal to ≥5 figures on both opt_example and e5hex1 — matching Linux. The bisection also fixed a
**latent cross-platform bug**: pre-fix x86_64 read off-axis frames 1.4°/12° off their normals (the coaxial
test deck hid it with a zero residual).

**With (ff) fixed, the Mac line has NO engine defect remaining.** Every Mac-only delta from Linux is now
harness/environment (the Darwin-guarded subprocess/capfd tests per 1.2 (ee); ifx absent on arm64) or arm64
round-off kept within the shared-digit pin policy; every real optical signal agrees with Linux to 8–9
figures and every engine-command frame — COORD included — now matches.

### 2026-10-20 (8) — re-gate (pair macos `3ead7473` + resources `00697be`)
Full record: `tests/cli/records/mac_gate_gfortran_3ead7473.md`. **Engine changed**
since gate 7 — the Zernike-repair line and the CLI startup model-size prompt
(Dave's rulings 1.2 (tt)–(yy)). On Mac: load **164/164** (0 movers vs fcc648c5);
cmd **111/112** (only COORD_ACOOR = (ff); 2 must-fail red; the four new journals
ZERN_refused / ZERN_normhex / ZERN_mode_count / STARTUP_size all pass); mmacos fast
**656/0**; pymacos **6961/0** (+2 skip; the two Zernike test files 20/20);
/png renders clean; self-contained. **The two Mac asks both agree:** NormHex mode-10
SRT sag `5.00004121928100D+00` matches Mahajan & Dai to every printed digit (no
re-pin), and STARTUP_size's shell leg exits with status **1** on macOS (`five-bad
rc=1`, `eof rc=1`, no forrtl). The (tt)–(yy) engine changes land clean on Apple
Silicon; no cross-architecture `ZerntoMon*`/hzdef difference. (ff) persists unchanged (TO).

### 2026-10-20 (7) — re-gate (pair macos `9a971d25` + resources `bcf351c`)
Full record: `tests/cli/records/mac_gate_gfortran_9a971d25.md`. **Engine
byte-identical to gate 6** (`src/` + CMakeLists untouched since `814082d4`),
so this gate confirms the manual/Zernike/binding-veneer additions land clean on
Apple Silicon. On Mac: load **163/163** (0 movers vs fcc648c5); cmd **107/108**
(only COORD_ACOOR = (ff); 2 must-fail red); mmacos fast **656/0**; pymacos
**6955/0** (+2 skip) — up 6941→6955 as TO's **14 new Zernike-ordering tests all
pass on arm64** (`test_zernike_orderings.py`: the `ZerntoMon*` sag/sign/norm fits
reproduce Linux — no cross-architecture surfsub difference); /png renders clean;
self-contained. The four Zernike findings (tt)–(ww) in front of Dave show the same
on arm64 as Linux (nothing to add from the Mac). (ff) persists unchanged (TO).

### 2026-10-20 (6) — re-gate (pair macos `814082d4` + resources `2ccaeff`)
Full record: `tests/cli/records/mac_gate_gfortran_814082d4.md`. Engine unchanged
in LocalCoord from gate 5; carries the day's dialog fixes and the folded gate 3–5
re-pins + **tOpdRef bound 1e-13**. On Mac: load **163/163** (0 movers vs
fcc648c5); cmd **105/108** (2 must-fail red; 3 fail = COORD_ACOOR (ff), plus two
NEW non-engine pins — BINARY_CENTER a BSD-`stat -c` portability item (the (jj)/(kk)
engine fixes themselves work: file written, no RECL crash, CENTER 4 iters) and
PGD_reopen_units a near-zero `1.293491396D-12` arm64 pin); mmacos **652/5**,
pymacos **6940/1** (+2 skip). **tCalibStop cap/floor marshalling RESOLVED** — the
raw `why` is in-range on arm64 (T=4→3/cap/4, T=10→3/cap/10, T=20→2/floor/14,
`class double`), matching Linux; the gate-5 empty string does not reproduce (the
engine advance shifted the arm64 LM trajectory to track Linux). **tOpdRef green.**
Residual (all arm64 pins or the (ee) FFI mechanism, no engine defect): tCalibStop's
'converged' sub-test (arm64 reaches 'floor' at 29, not 'converged'), trial-loses-chief's
cause string (arm64 now fails at 5 mrad like Linux + restores the tilt, but the
descriptive cause is Fortran unit-6 lost across the mex — (ee); the generic
"calib_run failed" survives), tDwDx array-reproduction (near-zero translation at
AbsTol 1e-6), tPolElement material-flip (isequaln 1-ulp), spot_centre leftover
exact-pins (sign-unstable 2nd component). (ff) persists unchanged (TO).

### 2026-10-19 (5) — re-gate (pair macos `5aff70d` + resources `629a2d2`)
Full record: `tests/cli/records/mac_gate_gfortran_5aff70d.md`. Adds the SAVE DM
fix (AOExample frame restored, UDSINIT re-pinned) + CC's two gate-4 journal
widenings. On Mac: **EXPORT and UDSINIT now pass** (BSD-`wc` fix + the DM fix
work on arm64); cmd 96→**97/103**; load clean 161/161; mmacos 650/7 and pymacos
6939/2(+2 skip) unchanged (resources 629a2d2 identical). CALIB_SPOT_mixed is the
one short of CC's expected 98 — its psiElt **3rd** component (normal ≈ −1) prints
`-9.99…E-01` on arm64 (near-singular tilt), not `E+00`; the pattern's 3rd group
needs that form. The (ff) COORD −O2 bug was bounded by elimination (snan,
int/logical/derived init, -fno-automatic, -fno-tree-vectorize, -ffp-contract=off
all still rotated; correct only at −O0) → a deterministic gfortran-16 arm64 −O1+
codegen miscompile in `LocalCoord`, TO's lane.

### 2026-10-19 (4) — re-gate (pair macos `36699d3` + resources `629a2d2`)
Full record: `tests/cli/records/mac_gate_gfortran_36699d3.md`. The macos tip
advanced past pair 3 (SRS gg, ORS+RSTRACE ii, manual rebuild); resources
`629a2d2` is unchanged, so the binding residual is identical to pair 3 by
construction. Verified: the **gg/ii engine fixes work on arm64** — the new
ORS/RSTRACE/SRS + BEAM journals (cmd 102→103) all pass, load clean 161/161
(ImageDemo now matches Linux). COORD (ff) persists (`LocalCoord` untouched —
still the −O2 rotation, correct at −O0); the (ee) subprocess/capfd Darwin
guards hold (filtered/skipped with reason). Counts: load 161/161, cmd 96/103,
mmacos 650/7, pymacos 6939/2 (+2 skipped). Residual = the round-3 re-pins/
sub-asserts + the two engine items (−O2 LocalCoord, unit-6-across-FFI).

### 2026-10-19 (3) — re-gate (pair macos `d3f2777`/`725e0389` + resources `629a2d2`)
Full record: `tests/cli/records/mac_gate_gfortran_d3f2777.md`. Deltas: cmd **87→96**
pass, mmacos fail **10→7**, pymacos fail **4→2**; glyph still `1x10-10`; ImageDemo
repaired (Mac 578/163 == Linux). The (ee) subprocess/capfd Darwin guards work
(filtered/skipped with reason). Two investigations landed: **(ff) COORD** is an
**`-O2`-only arm64 miscompile in `LocalCoord`** — the frame is correct under the
`-O0` debug build and shows no bounds violation, so an uninitialized local or
`-O2` codegen (TO's lane); **(ee)** the subprocess/capfd empties are **one root
cause** — the gfortran engine's unit-6 (stdout) reaches the process from the
standalone executable but not from a loaded `.so`/mex on macOS, so warning text
should go through the api, not Fortran stdout across the FFI. Residual is round-3
re-pins/sub-asserts and one coreutils item (BSD `wc` leading space in EXPORT.jou).

### 2026-10-19 (2) — re-gate after the fixes (pair macos `3ff1d55` + resources `cd006b2e`)
Second clean-clone gate, on the pair carrying the glyph fix, harness fixes,
cross-architecture re-pins and the lifted 128-char path limit. Full record:
`tests/cli/records/mac_gate_gfortran_3ff1d55.md`. Headline deltas from pair 1:
cmd **70→87** pass, mmacos fail **15→10**, pymacos fail **8→4**; finding 1.2(t)
**fixed** (`spot 5` on /png reads `1x10-10`, was the box); psiElt dead band
dropped the Mac load ulp-settle **8→1**. Residual, for round 2: 14 cmd journals
still use bare `sed -i` (BSD-incompatible — the deck edit silently no-ops);
five bindings subprocess tests still capture empty (the `macos_home_.m`
MACOS_HOME fix did not resolve the nested-`matlab -batch` / Python-subprocess
launch on macOS); a few re-pins applied to the wrong comparison or too tight
(tDwDx, tPolElement, tOpdRef, COORD_ACOOR, CALIB_fov_weight); and two Dave
case-items (mixed_SPOT near-singular margin, spot_centre unstable quantity).

### 2026-10-19 — pre-release gate, clean clone, Apple Silicon
- **Hardware / OS:** Apple M-series, macOS 26.6 (Darwin 25.6).
- **Pair gated:** macos `22750d4b` + MACOS_resources `e211fe4b`
  (`dev-candidate`, nasa-jpl remotes; the gate-green pair CC named — macos's
  `22750d4` is "load 160/160, cmd 102/102" on Linux ifx+gfortran).
- **Toolchain:** gfortran 16.1.0 (Homebrew GCC 16), Apple clang 21.0.0,
  cmake 4.4.0, ninja 1.13.2, Python 3.13.14 (venv + numpy), MATLAB R2024a
  (arm64), XQuartz on `/opt/X11`.
- **Clean clone:** both repos cloned fresh from nasa-jpl into a scratch dir
  (not `~/dev`, not the sandbox); each `git checkout <sha>`.

| # | Check | Mac (gfortran) | Linux (gfortran) | Mac-only delta |
|---|---|---|---|---|
| 1 | Clean clone, both repos | both at SHA, clean | — | none |
| 2 | Engine + CLI build | OK, `bin/macos` arm64, `libsmacos.a` 189 `__macos_api_mod_MOD_` | OK (ifx+gfortran) | one build-file guard (`makems.sh`); no ifx on arm64 |
| 3a | CLI load (160 core decks) | **160/160 ok**, rt 153 same / 7 n/a, 8 ulp | 160/160, 153/7 | 2 edge-ray decks (below) |
| 3b | CLI cmd journals | **70/102 pass**, 2 must-fail red | 102/102, 2 red | 32 fails, all explained (below) |
| 4 | mmacos fast | **645 pass / 15 fail** | all pass (tRunCompare excl.) | 15 arm64 tolerance pins |
| 5 | pymacos (PROPER excl.) | **6935 pass / 8 fail** | 6924 pass | 8 arm64 tolerance pins (binding twins of #4) |
| 6 | Graphics `/png` + `/xw` | both render; PNG white-bg + labels | pass | finding 1.2(t) not reproduced on these plots |
| 7 | Self-containment | engine + pymacos run with `~/dev` renamed away | — | 4 hidden-dep notes (below) |

**No engine-source defect was found.** Every Mac-only difference is either
arm64-vs-x86_64 floating-point round-off surfacing through a Linux-minted tight
tolerance / exact-string pin, or a test-harness / environment portability
point. The engine's optical output matches Linux gfortran to ~8–9 significant
digits on every real-signal deck; large relative diffs are confined to columns
whose value is numerical zero (collimated-system RMS ~1e-12, OPD averages
~1e-15).

**#3a — the 2 edge-ray decks:** `tst_FF_refr.in` (npass 51 vs 60) and
`tst_cmds_refr.in` (npass 56 vs 60) are FreeForm-refractive decks whose rays on
an aperture/TIR edge flip pass/fail on arm64 vs x86_64 — the same class as the
known compiler-sensitive `Grating_example_001`. Not a miscompute (the RMS shift
tracks the lost rays).

**#3b — the 32 cmd fails:** 6 are pty line-wrap artifacts of the long macOS
`$TMPDIR` (they pass with `TMPDIR=/tmp/cg`); 21 are over-pinned `# EXPECT`
regexes on near-zero / precision-sensitive numeric prints differing in the
trailing digits (e.g. the recurring Cassegrain `1.293791606D-12`); 2 are
harness portability — `GPERTURB.jou` references an **untracked** fixture
`app/pymacos/tests/Rx/Rx_e5hex1.in` (the committed tree has `e5hex1.in`;
`Rx_e5hex1.in` lives only under `app/GMI/regression/`), and `OBS_POLYGON.jou` uses
GNU `sed -i -e` in a `!`-escape.

**#4 / #5 — the pin fails** are tight-tolerance / `isequaln` / exact-string
assertions minted on Linux (RelErr ~1e-5…1e-8 vs tolerances 1e-9…1e-15, mostly
on near-zero or precision-sensitive quantities): `tDefaults`, `tSrt`,
`tSaveFixedPoint`, `tCalibMatrix[mixed_SPOT]`, `tCalibStop`, `tDwDx`, `tOpdRef`,
`tTmaLongslit`, `tRxLineEndings`, `tRxRefuse`, `tRxShortCoef`, `tzrngr_roundtrip`
and the pre-existing `tPolElement` material-flip 1-ULP pin. The pymacos 8 are
the binding twins of the same tests. `tRunCompare` and several
sensitivity/segmentation tests are filtered out of the fast suite (as on
Linux); `tRunCompare` also cannot run on arm64 (it needs `SegMirMaker` under
`build_release_ifx/`).

**#6 — graphics:** `/png` renders a white-background figure with legible axis
labels, title, and wedge (ray layout + GRAY OPD map inspected; the giza
inverted-black-background bug is absent). `/xw` opens under XQuartz, draws, and
quits with no X11 error. Finding 1.2(t) (multiplication sign on PNG labels) was
**not reproduced** on the layout or OPD plots — they use plain / `E-02`
notation, not a `×10ⁿ` axis multiplier, so they do not exercise it; the
specific Linux plot that shows 1.2(t) is needed to compare.

**#7 — self-containment:** with both `~/dev` trees renamed away, the engine CLI
loaded + traced a deck from the clone (using the clone's `macos_param.txt`) and
pymacos imported — the clone + explicit clone env is self-contained. The hidden
dependencies to fix for a non-JPL clone are the four notes in Part 1's gotchas
(corpus-list absolute paths; `MACOS_HOME`/`MACOS_BUILD_DIR` defaults pointing at
`~/dev`; the `GPERTURB` untracked fixture; the `OBS_POLYGON` GNU-sed).

### 2026-07-22 — first hardware pass (superseded, kept for the deltas)
GCC 16 / gfortran-16, MATLAB R2024a arm64. libsmacos.a built (then 155
`macos_api_mod` symbols; now 189), mmacos **226 pass / 0 fail / 3 skipped**
(suite has since grown to ~660 selected), pymacos import+trace only (no full
suite then), the full `macos` CLI built after the pixman arch-gate fix and
reached the `/xw` prompt. The 2026-07-22 pass established the Darwin build arms;
the 2026-10-19 run is the first full three-suite + graphics + self-containment
gate.
