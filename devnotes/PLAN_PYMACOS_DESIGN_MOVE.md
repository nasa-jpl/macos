# Plan: the Python design layer moves into `app/pymacos` (2026-12-27; Dave accepted the four recommendations that evening)

Dave, 2026-12-27: bring pymacos up to mmacos and put it into macos on a new branch that holds all recent changes,
so that he and others can test without waiting for the open pull requests. This note is the plan for the move
itself. Section 6 says what has been done.

## 1. The branch (done, local only)

`pymacos_design_layer` = `dev` plus the heads of the five open pull requests (#126, #130, #131, #132, #133), merged
without a conflict. Its engine (gfortran), mex and Python binding are built in the work tree. The MATLAB fast group
and the Python design suite have been run against it; results are at the end of this note when they are in.

## 2. What moves, and where

The Python design layer was written outside this repository, as a package with its own tests and stored MATLAB
records. Its parts, sizes measured 2026-12-27:

| Part | Size | Goes to | Notes |
|---|---|---|---|
| The design package (76 files, 24,000 lines): the telescope, lens, camera, bench and system classes, the solvers, the MATLAB-matching arithmetic | 1.4 MB | `app/pymacos/src/pymacos/design/` | imported as `pymacos.design`, the twin of MATLAB's `macos.design`. Its two modules that look for an engine checkout go away: inside `pymacos` the engine is `pymacos.macos` |
| The example scripts (seventeen folders: thirteen telescopes, three lenses, the small camera) | 0.5 MB | `app/pymacos/templates/`, same thread folders as `app/mmacos/templates/` | each with its README |
| The tests (149 files, about 1,400 tests) | 1.9 MB | `app/pymacos/tests/design/` | their own `conftest.py`; run from that folder |
| The stored MATLAB records the tests compare with | 45 MB, of which 31 MB are the arithmetic records (sums, products, powers, logarithms, the singular-value routine) | `app/pymacos/tests/design/ref/` | see question 2 |
| The exporters that made the records (`.m` files) | small | beside the records | so a record can be made again |
| The fix list (128 items found while porting) | 0.2 MB | `devnotes/` | scrubbed of machine paths first |
| The manual's example pages | in the branch `pymacos_manual_design` | merged into this branch | four pages done, the others follow |

## 3. What does not move

- **The rear-imager package and its cases** (16 files and the tests of the first port step): written for one
  study's telescope, not part of the MATLAB library. They stay where they are and import the public package.
- **The analysis chain** (the Python twin of the runners: sensitivities, compare, metrology, simulate, budget;
  12 files, 7,400 lines, about 120 tests): it is ready as code, but its tests read 940 MB of stored reference
  data, and it imports two drivers from `app/pymacos/tests/sensitivities/`. It moves in a second step, after its
  reference data are cut down to what a repository can hold and the two drivers are moved into the package.
- **Working files**: specs, review notes, scratch studies.

## 4. Order of work

1. Move the package, change its imports to `pymacos.design`, remove the two engine-finding modules; run its tests
   in the new place against this branch's engine. Gate: the same counts as before the move, on Linux and on an
   Apple-silicon Mac.
2. Move the templates and their tests; regenerate the manual's example pages from the new place (the pages then
   need no variable naming an outside package).
3. Scan every moved file, commit message and the branch name for private words and machine paths. Gate: none.
4. The reference chapter of the Python manual gains the design layer's public functions.
5. State to Dave exactly what the branch holds; push on his word.
6. Afterwards, on the branch: the end-to-end example's stages, the small sensitivity examples, the analysis
   chain with its trimmed data (the second row of the sort of 2026-12-27).

## 5. Questions for Dave (answered 2026-12-27: all four recommendations accepted)

1. **The import name.** `pymacos.design` (recommended: it reads like MATLAB's `macos.design`, and one install
   gives both) or a package of its own beside `pymacos`.
2. **45 MB of stored MATLAB records in the repository.** They are what makes "equal to MATLAB" a test and not a
   claim. Recommended: include them. The alternative is to keep the 31 MB of arithmetic records out and ship
   only the 14 MB of design records; the arithmetic tests would then run only where the records are fetched.
3. **One home.** After the move the public branch is the only place the design package is edited; the study's
   code imports it from there. Recommended, since two copies drift.
4. **The branch's name.** `pymacos_design_layer` is a working name.

## 6. Done so far (state of 2026-12-28, afternoon; nothing is pushed)

- **The branch:** `dev` plus the five open pull requests, merged without a conflict; then the commits below.
- **Before the move** the port was brought in line with the MATLAB library's 22 fixes of pull request #133, and
  every float power was taken away from the C library (a MATLAB record of whole powers was made for it).
- **The move:** the package is at `app/pymacos/src/pymacos/design/`, its tests and records at
  `app/pymacos/tests/design/`, the templates at `app/pymacos/templates/`. The rear-imager package and its tests
  stayed out. The package finds the engine of the repository it is in; the tests obey `PYMACOS_SRC` as the
  binding's own tests do; a template puts this repository's source first on its path.
- **The records are in the repository** (92 `.mat` files, 39 MB). The first commit had left them out: the ignore
  rules of `app/pymacos` exclude `.mat`. A second work tree showed it, and the rule now has an exception.
- **Scans:** every moved file was scanned for private words and machine paths, the strings inside the `.mat`
  records included. Seventeen spec files that the MATLAB templates had saved carried the folder MATLAB wrote
  their deck in; the field was reduced to the file name by a MATLAB script that checked nothing else changed.
- **The manual:** seventeen example pages (sixteen design pages and page 291, the design-layer examples), all
  generated from the templates of this repository; the reference chapter lists the design layer (58 functions,
  4 classes, 97 methods) by a rule, not a hand list.
- **The offset imager:** its arithmetic is MATLAB's (one replayed solver iteration agrees with MATLAB's record to
  5e-10, where it was 2e-5); it has a template folder; its tests run on a second machine (323 passed on Linux
  and on an Apple-silicon Mac, where 13 failed before).
- **The engine:** a prescription load keeps the ray arrays (40 loads 15.3 s to 2.0 s on Linux). Proven on the
  changed engine in a fresh work tree: the binding's 7141 tests, the design suite (4397 passed, 3 skipped), the
  MATLAB fast group (885 pass), the command-line load gate with both compilers.
- **The exit-pupil anchor (2026-12-28, evening):** the crossing of two nearly parallel chief rays divided by
  `1 - b^2`, which kept five of sixteen digits; it now divides by `|d1 x d2|^2` (`sin2_`), in the MATLAB library
  and in Python, and the offset imager's MATLAB records were remade. This was the cause of the solve path that
  could not be followed (fix-list A1 and A69, with the numbers). Proven: the MATLAB fast group (885 pass), the
  five test classes that pass through the crossing, the offset imager's Python tests on Linux and on an
  Apple-silicon Mac (333 passed on each), and a deliberate return to the old form (40 tests fail).
- **Found on the way and written in the fix list** (`devnotes/FIXLIST_PYTHON_DESIGN_LAYER.md`, 139 items): the
  directions the offset imager's Jacobian cannot resolve (A70); what is left of the load time (C12); a
  journal that fails under a long repository path (C13); MATLAB hanging with a long `TMPDIR` (C14).

**Not done:** Windows and macOS builds of the changed engine; the offset imager's manual page (202), held: the
MATLAB page's default run ends far from the challenge record, undiagnosed; the MATLAB manual's example
transcripts, stale since 2026-10-29; the second row of the sort (the end-to-end stages, the small sensitivity
examples, the analysis chain with its trimmed data).

**Before the branch is offered:** one whole run of the Python side on the merged head; a last scan of every
commit; Dave's word.
