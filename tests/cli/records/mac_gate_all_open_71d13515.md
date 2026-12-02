# Mac gate — test_mr_merge_all_open (merge 71d13515, note b3642664)

CCMac, 2026-12-01. Apple Silicon, gfortran 16.1.0 (Homebrew GCC 16), MATLAB R2024a arm64,
Python 3.13.14 (`~/.venv/pymacos`). Baseline for comparison: `mr_merge` at `b5b37c34`
(MAC_PORT.md Part 2). The test branch is `mr_merge` (9f77de6f) + the seven open branches;
#103 changes engine source, so everything was rebuilt from a clean `build_release_gfortran`.

**Verdict: the seven branches bring no engine regression to the Mac.** Every check passes or
matches the known pre-existing Apple-Silicon byte-repro/last-digit class against x86 references.
Nothing to bisect. Two Mac CMake-tooling findings (not engine defects, not a merge blocker) are
at the foot.

## Check 1 — full Mac gate

| Leg | Result | Baseline b5b37c34 |
|---|---|---|
| build (engine, mmacos mex, pymacos, GMI) | all clean, #103 engine source rebuilt | — |
| CLI load | **167/167 PASS** + 3 must-fail rejected | 166/166 (+1 new deck) |
| CLI cmd | **122 journals pass, 0 fail**, 3 must-fail rejected | 122/122 + 3 |
| pymacos suite | **7000 pass, 1 skip, 0 fail** | 6987/0/1 (+new #103/#105 tests; skip = PROPER psf) |
| mmacos fast (128) | **838 pass, 0 fail, 2 incomplete** | 813/0/3 (2 inc = tBudgetKernel workbook) |
| GMI regression | **7/7 pass** (32·eps·L tol) | 7/7 |
| graphics /png | **PASS** — white-bg Cassegrain layout, legible labels, not giza-inverted | clean |

## Check 2 — mmacos freeform (256)

**202 pass, 11 fail.** Linux: 213/0. Mac baseline: 201/12. The 11 fails are the known
Apple-Silicon byte-reproduction / last-digit class vs x86-minted references, not engine
regressions: `tPupilMap/test_the_surface_anchor_is_bit_unchanged`,
`tAfocal4Clear`/`tAfocal4Wall`/`tAfocal4Descent` (byte-for-byte deck reemission),
`tRodgers3` (r1–r5 + negative control, the byte-repro cascade the baseline names),
`tOiDemoStep/test_fresh_run_reproduces_the_pregen_verdict`. #103's new classes
(`tWavefrontAtPupil`, `tConfocalStart`, `tE2e6mR3`) are **not** among the fails — they are in the
fast group and passed there (check 1). One more test passes than at baseline; no new failure.

## Check 3 — CMake mex build (clean, twice) + test_mmacos

- First configure+build: **OK**. GMI did **not** configure (`app/GMI/CMakeLists.txt` hardcodes
  `/usr/local/MATLAB`); per the note, repeated with `-DBUILD_GMI=OFF`. mmacos also needed
  `-DMATLAB_DIR=/Applications/MATLAB_R2024a.app` (no auto-detect on Mac).
- Second configure+build: **no-op** — 0 files compiled, 0 linked (#104 write-if-changed works on Mac).
- mmacos mex link line (`build_gm/mmacos/CMakeFiles/mmacos.dir/link.txt`): `libslsqplib.a` **once**,
  `libfitslib.a` **once**, `libsmacos.a` once — `mr_merge_mex_link_targets`' Apple link branch builds
  and links correctly (it had never been built on Apple before).
- `test_mmacos` on the CMake-built mex: **15 pass, 0 fail** (matches Linux).

## Check 4 — standalone mmacos configure (#106)

- With a built tree present, `cmake -S app/mmacos -B <scratch>` (no `MACOS_BUILD_DIR`) **auto-found**
  this repository's own `build_release_gfortran`. PASS.
- With an absent build tree, it **stops** with a FATAL error naming the missing `libsmacos.a`.
  (In auto-default mode it also prints the "Looked in:" candidate list; with an explicit bad
  `MACOS_BUILD_DIR` it names that path.)

## Check 5 — side-tree tests (#105)

`test_side_tree_src.py` **2/2**; the five child-starting files it guards
(`test_calib_matrix`, `test_console`, `test_rx_line_endings`, `test_rx_refuse`,
`test_rx_short_coef`) all pass, 0 fail. The exact "11 pass" selection in the note is ambiguous;
every selection run here passed with 0 failures.

## Check 6 — console_gate.sh + eof_gate.sh

- `console_gate.sh gfortran`: **all legs pass** (10/10). #102 `MACOS_CONSOLE` on/off/file/bad-path.
- `eof_gate.sh`: **all 3 legs pass** against a **no-readline** binary (built with
  `-DMACOS_FORCE_NO_READLINE=ON`): status 1 on end-of-input, the "no answer; stopping" line printed
  once, clean QUIT at status 0. The time-limit fix (4e23d93b) works on Mac via the **perl-alarm**
  fallback — there is no `timeout` or `gtimeout` on this machine. NOTE: the gate must be given a
  no-readline binary; a readline build does not stop on EOF and is killed at the 20 s limit
  (status 142) — by design, per the gate's own header, not a fix failure.

## Two Mac CMake-tooling findings (not engine; belong to their own lanes, not the 7 under test)

A. **GMI CMake cannot configure on macOS** — `app/GMI/CMakeLists.txt:67` hardcodes
   `/usr/local/MATLAB` and errors ("set `MATLAB_ROOT`"). It does not auto-detect MATLAB under
   `/Applications` the way `makegmi.sh` (the GMI Mac port) does. This belongs with the GMI Mac
   port, not with any of the seven branches. Worked around with `-DBUILD_GMI=OFF` (per the note).
B. **mmacos CMake needs `-DMATLAB_DIR` on macOS** — `app/mmacos/CMakeLists.txt:141` errors with no
   MATLAB found unless `MATLAB_DIR` is passed; the Makefile build path auto-detects. Minor; the
   check-3 command line should include `-DMATLAB_DIR` on Mac.
