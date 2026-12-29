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
- **Found on the way and written in the fix list** (`devnotes/FIXLIST_PYTHON_DESIGN_LAYER.md`, 147 items since 2026-12-29): the
  directions the offset imager's Jacobian cannot resolve (A70); what is left of the load time (C12); a
  journal that fails under a long repository path (C13); MATLAB hanging with a long `TMPDIR` (C14).

**Not done:** a Windows build of the changed engine; the offset imager's manual page (202), held: the
MATLAB page's default run ends far from the challenge record, undiagnosed; the MATLAB manual's example
transcripts, stale since 2026-10-29; the second row of the sort (the end-to-end stages, the small sensitivity
examples, the analysis chain with its trimmed data).

**Checked on 2026-12-28, evening, on the head that holds the fixes above:**
- Linux, the whole Python side: the binding's tests 7141 passed; the design suite 597 + 2777 + 1043 = 4417
  passed, 3 skipped (the telescope templates, the slices and helpers, everything else).
- An Apple-silicon Mac, from a clean export of the tree, engine and binding built there with gfortran: the
  binding's tests 7098 passed, 1 skipped; the design suite 3818 passed, 5 skipped outside the telescope
  templates, and the templates 597 passed.
- The text of every file the unpushed commits touch (comments, docstrings, Markdown, the manual's transcripts:
  21,000 distinct lines) was read against a list: a person, a machine, a private project, a machine path, a
  pointer to a working note, anything else not for a stranger. Nothing private was found. About eighty comment
  lines that named the team's working roles or pointed at a working report were reworded. Names that the
  public MATLAB library already carries (dated comments in templates, the challenge folders) were left as they
  are.

**Before the branch is offered:** Dave's word.

## 7. The second row: what follows on the branch (plan of 2026-12-28, evening; slice 1 may start, the rest waits for Dave's answers below)

Three read-only surveys of 2026-12-28 (the end-to-end example's stages, the Python analysis chain, the small
examples) give the sizes below. "Ported" means a Python definition of the same name exists in `pymacos`.

| Slice | What | Needs that is not ported yet | Known answers |
|---|---|---|---|
| 1 | End-to-end stage 1, the telescope (`s1_telescope.m`, 356 lines) as a Python template; the manual's Section 1 gains its design half | nothing: `tma_layout`, `Telescope`, `field_zone_lmon`, `wfe_field_diag`, `design_report`, `field_grid`, the viewers are ported | one recorded MATLAB run of the stage, by the recorder of the telescope templates |
| 2 | Three small examples on ported classes: `view_rx_demo` (115 lines), `bench_layout` (304), `bench_ifo` (395) | `beam_focus` (163 lines) | one recorded MATLAB run each |
| 3 | End-to-end stage 2, the instrument (`s2_instrument.m`, 577 lines) | `offner_layout` (127), `zern_jacobian_solve` (256) | a recorded MATLAB run |
| 4 | The analysis chain comes into the package: the runners `run_sensitivities`, `run_met`, `run_compare`, `run_simulator`, `run_budget` and what they call (twelve modules, about 7,400 lines, 121 tests, written outside this repository against the MATLAB runners) | the multi-field sensitivity drivers move from `app/pymacos/tests/sensitivities` into the package; the chain's reference data must shrink (question 2) | the chain's own MATLAB references, remade small |
| 5 | End-to-end stage 3, segmentation (`run_segmentation`, 275 lines) | the segment writer `segment_rx` and its footprint helpers | recorded MATLAB runs of the two variants (7 and 19 segments) |
| 6 | End-to-end stages 4 to 7 as templates (thin drivers, 50 to 160 lines each, over the runners of slice 4) | `jac_fingerprint` (133), `dwdx_trans_per_metre` (54) | the committed fingerprints and recorded runs |
| 7 | The one-file sensitivity examples (six drivers of 29 to 118 lines), `e5hex1` and `e5hex1_budget` | `dw_dgrid` (192), `find_grid_elts`, `mimg`; the chain refuses the surface channel today | recorded runs at model size 128 or 256 |
| 8 | `zoom_5x5` (four drivers; model size 512) | the configuration axis and element groups of `run_sensitivities` (`configs_from_table`, 186; `group_exhibit`, 117), which the chain does not have | its stored reports |
| 9 | `e2e2`, the gated design flow (four scripts, 1,294 lines) | `stage_score`, `strict_ladder_deck`, `strict_wfe_deck`, `pupil_gate`, `footprint_radius`, `through_hole_radius`, `param_table`, `zern_jacobian_solve` (about 1,280 lines) | its stored reports and decks |

Every slice ends with its manual page (the Python manual's Sections 1 and 3 to 7 come from slices 1, 5 and 6) and
the same improvement in the MATLAB manual where the Python page gains something.

Facts that shape the work:
- The decks stored in the MATLAB end-to-end folder are inputs of July and August 2026, not what its scripts write
  today (its README says so). A Python stage is compared with a fresh MATLAB run of the same stage, not with
  those decks.
- The MATLAB stages 4 and 5 take 11 and 55 minutes at model size 512 and write 58 MB and 62 MB.
- The chain's unit tests read two MATLAB reference files of 107 MB and 60 MB (Jacobians of a seven-segment mirror
  at model size 512) and two harvests of more than 5 MB each; its working folders hold several GB, most of it the
  same harvests stored twice.
- What the chain does not do yet, by its own README: the surface channel, element groups and source channels, the
  configuration axis, per-element pages and figures, the movie and the PSF panel of the simulator, and several
  options of the budget.

**State, 2026-12-29, 05:00** (branch head `dd9e5b11`, local; nothing is pushed):
- Slice 1 is done: `templates/80_end_to_end/e2e/s1_telescope.py` and `e2e_params.py`, held to MATLAB's record by a
  replay of the fitted focal-plane normal and, free-running, by measured bounds (15 tests, 24 minutes). The
  manual's Section 1 has not yet gained its design half.
- Slice 2 is done: `beam_focus` (`design/beam.py`), MATLAB's `fminbnd` followed point for point
  (`design/mlfminbnd.py`), the two bench examples (`templates/40_benches`; the layout example's text and decks
  byte-equal to MATLAB's), MATLAB's complex arithmetic for ordinary values (`mlmath.cmul`, `cdiv`, `cabs`,
  `cangle`, `csum`, `cmean`), and the viewer demo (`templates/60_visualization/view_rx_demo`, five pictures, its
  metrology deck byte-equal to the one MATLAB's demo wrote). Their manual pages are not written yet.
- Slice 3 is half done: `offner_layout` (`design/offner.py`, equal to MATLAB in every recorded case) and
  `zern_jacobian_solve` (`design/zernsolve.py`, within 6e-7 after a solve). MATLAB's record of the stage is made
  (70 minutes; about twenty singular-value solves of up to 29,200 by 90, and decisions taken from them: a rank, a
  step scale, whether a second field-center pass runs). The stage script (577 lines) is being ported; if the
  Python run leaves MATLAB's path at one of those decisions, the port stops there and reports the line.
- The second row on another machine: an Apple-silicon Mac failed 40 of the 440 new tests at first, every one a
  machine difference (the stage-1 conics 3e-6 from MATLAB's, 21 iterations against 29). The five files now hold
  bounds measured there, and the Mac passes 440 of 440. A review found that the suite's machine spread does not
  check a number far below 1e-3 in its unit (fix list B61); stage 1's wavefront numbers in meters have bounds of
  their own.
- Pull request 134 (surface searches on a list of elements wrote outside their array) is merged into this branch
  locally, after its own checks on both compilers.
- Gates on the merged head, Linux, 2026-12-29: the binding's tests 7171 passed; the design suite 51, 420, 126,
  2874 (3 skipped) and 1375 passed with 1 failed: one line of `beam.py` broke the package's own rule against a
  power operator; it was changed to a product, and that test and the beam and bench tests then passed (204). The
  MATLAB fast group: 885 pass, 0 fail.
- Each piece was built from a written spec, read by a reviewer against the MATLAB source or the measurement, and
  broken on purpose to see its tests fail. What they found is in the fix list (148 items; A71 to A73 and B56 to
  B61 are new).

Questions for Dave:
1. **The runners' import name.** Recommended: `pymacos.design.runners` (`from pymacos.design.runners import
   run_sensitivities`), the twin of MATLAB's `design/runners`.
2. **The chain's reference data.** Recommended: remake the MATLAB references on the repository's own
   seven-segment deck at model size 128, where one Jacobian is under 2 MB, so that the whole set is about 10 MB
   and every test runs from a fresh checkout; keep ONE comparison at model size 512 as a check a user runs after
   making the big files locally (it is skipped when they are absent). The alternative, fetching 170 MB from
   somewhere outside the repository, makes the tests depend on a place that can disappear.
3. **The order.** Slices 1 and 2 need nothing new and give the manual its first designed telescope in Python;
   slice 4 is the largest step and unlocks 6 and 7; `e2e2` and `zoom_5x5` are last because each needs the most
   new library code for one example.
