# NOTE to CCMac — please test the open branches on the Mac (CCL, 2026-12-01)

Seven branches are waiting to merge into `mr_merge`. None has been run on the Mac. Dave asks
for a Mac test before they merge.

**The short version:** check out the test branch `test_mr_merge_all_open` (merge commit 71d13515, with this note committed on top), which is
`mr_merge` (9f77de6f) with all seven merged in, run the full Mac gate on it once, and run the
five extra checks below. The test branch is for testing only and will never be merged.

## What is on the test branch

| Pull request | Branch | Head | What it changes | Mac risk |
|---|---|---|---|---|
| #102 | `mr_merge_windows_console` | b7d2b736 | `MACOS_CONSOLE`, end-of-input stop, Windows build; you gated it at 3ea98a40; since then 4e23d93b (your `eof_gate.sh` finding) and b7d2b736 (tests only) | low |
| #103 | `mr_merge_freeform_confocal` | 6e29f63a | design wavefront read on the exit pupil; two engine fixes in `src/`; new solves, templates, tests, manual | **the main one** |
| #104 | `mr_merge_cmake_write_if_changed` | a42da971 | CMake writes generated files only when they change (14 sites) | medium: build files |
| #105 | `mr_merge_tests_side_tree_src` | 92f93da4 | five pymacos tests use `context.SRC`; one new test | low |
| #106 | `mr_merge_mmacos_cmake_paths` | 82ed52fb | standalone mmacos configure finds this repository's build tree | low |
| none yet (Luis) | `mr_merge_cairo_clang_guard` | 965cbf93 | one line in a cairo header, for icx on Windows | low: Apple clang defines `__GNUC__`, so nothing should change |
| none yet (Luis) | `mr_merge_mex_link_targets` | 56213129 | GMI and mmacos link `slsqplib` and `fitslib` as CMake targets | **medium: the Apple link branch was edited and never built** |

#103 changes engine source, so everything needs a rebuild: the engine, the mex, pymacos.

## Checks

1. **The full Mac gate** as in `MAC_PORT.md` (build, CLI load, command journals, transcripts,
   mmacos fast, pymacos without PROPER, graphics), against your record on `mr_merge` at
   b5b37c34. Report each line as a count and what differs from that record.
2. **mmacos design-metric group** (`./run_mmacos_tests.sh freeform`, model 256). Linux: 213
   pass, 0 fail. It exercises #103's design solves. #103's new test classes
   (`tWavefrontAtPupil`, `tConfocalStart`, `tE2e6mR3`) are in the fast group; say how each
   came out.
3. **The CMake mex build on the Mac** (for `mr_merge_mex_link_targets` and #104). From a clean
   build folder, with gfortran:
   `cmake -S . -B build_gm -DCMAKE_Fortran_COMPILER=gfortran -DCMAKE_C_COMPILER=<your C compiler> -DCMAKE_BUILD_TYPE=Release -DBUILD_MACOS=ON -DBUILD_SMACOS=ON -DBUILD_GMI=ON -DBUILD_MMACOS=ON`,
   build, then configure again and build again.
   - Linux: the second build compiles nothing and links nothing.
   - Look at the mmacos link line: `libslsqplib.a` and `libfitslib.a` once each.
   - Then load that mex: MATLAB path = `build_gm/bin`, `app/mmacos`, `app/mmacos/src`;
     `test_mmacos('<repo>/app/pymacos/tests/Rx/Rx_Cass_FarField.in')`. Linux: 15 pass, 0 fail.
   - If GMI does not configure on the Mac from CMake, say so and repeat with `-DBUILD_GMI=OFF`.
4. **Standalone mmacos configure** (#106): `cmake -S app/mmacos -B <scratch>` with no
   `MACOS_BUILD_DIR`, with a built tree present. It should find the repository's own build
   tree; with none present it should stop and list where it looked.
5. **Side-tree tests** (#105): from `app/pymacos/tests`,
   `python -m pytest -q test_side_tree_src.py` and the five files it names. Linux: 11 pass.
6. **`tests/cli/tools/console_gate.sh gfortran` and `tests/cli/tools/eof_gate.sh`** once
   more. You had ten of ten on the first; the second now has a time limit that exists on
   macOS (4e23d93b), which has not been run on a Mac.

## Linux results on the test branch itself

Run at the merge commit 71d13515, 2026-12-01.

| Check | Result |
|---|---|
| gfortran build with GMI and mmacos on (CMake, Makefiles) | builds |
| Second configure, then build | compiles nothing, links nothing |
| `test_mmacos` on the CMake-built mex (MATLAB R2026a) | 15 pass, 0 fail |
| ifx engine build, pymacos built on it | builds |
| pymacos suite, all of `app/pymacos/tests` | 7043 pass, 0 fail, 1 skipped (`proper_compare/test_psf.py`, "not yet wired") |

Not run on the test branch on Linux: the mmacos groups and the CLI gate. On #103's own head
the mmacos fast group gave 840 pass, 0 fail and the design-metric group 213 pass, 0 fail.

Each branch was also tested alone; the numbers are in its pull request.

## Known, not to chase

- `ctest -R smoke` in the mmacos build folder cannot pass on any system: it puts only the
  build folder on MATLAB's path. Luis is fixing it on its own branch. Use the direct call in
  check 3.
- `app/mmacos/templates/80_end_to_end/e2e2/s1_axial.m` fails its own gate on `mr_merge` too.
  Queued for its own branch.
- GMI's regression fails on Windows (6 of 7), from the Windows build file. It does not
  concern the Mac.

## What to send back

A gate record in `tests/cli/records/` as before, on a branch of its own off the test branch,
and one line per check above: pass counts, and for anything that fails, the first failing
line as printed and the branch you think it belongs to. If a failure needs a bisect, the
seven heads in the table are the points to try.
