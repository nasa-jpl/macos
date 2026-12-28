# Plan: a manual for pymacos (`pymacosMan`)

Lead, 2026-12-23. Nothing is built yet. Asked for by Dave on 2026-12-23 ("pymacos also needs a
pymacosMan manual").

## 1. What exists (survey of 2026-12-23)

| | mmacos | pymacos |
|---|---|---|
| Manual | `docs/mmacos-manual/` to `docs/mmacosMan.pdf`, 116 pages by its own report | none |
| Source | Markdown, pandoc, the filters of `docs/macos-manual/tools`; every listing, figure and quoted number is made by a run (`tools/regen_mmacos_transcripts.py`, one `matlab -batch` per chapter driver) | `README.md` (492 lines), `CLAUDE.md`, docstrings |
| Functions a user calls | the `+macos` package and the `+macos/+design` layer (about 50 files) | about 150 in `src/pymacos/macos.py`; no design layer |
| Worked examples | 38 templates, each a page of Part II | none; 43 test files, about 8 of which read like examples |

The mmacos manual's chapters, against what pymacos can do today:

| Chapter | In Python today |
|---|---|
| Introduction, S1 A Telescope, S6 Closing the Loop | **partly** (corrected 2026-12-24; this row first said "yes"). The MATLAB chapters are built on the design layer and the runners: S1 runs `macos.design.Telescope` through the e2e template, S6 runs `run_compare` and `run_simulator`. In Python only their checks have equivalents: load, trace, first-order properties, the layout views, and S6's OPD-reference check |
| S2 Instruments, S3 Segmentation, S4 Sensitivities, S5 Laser Metrology, S8 Coronagraph, S11 Reference | partly: the engine calls exist, the design-layer helpers do not |
| S7 An Error Budget, S9 Template Catalog, S10 Tool Templates | no: built on the design layer |

## 2. Form

- Same make-up as `mmacosMan`: `docs/pymacos-manual/` with `src/NN_*.md`, the same pandoc filters and reference
  document, the same edit-copy handling, output `docs/pymacosMan.pdf`.
- The same rule: generated, never typed. A chapter's listings, figures and numbers come from a Python driver
  (`tools/transcripts/<chapter>.py`) run by one regeneration script; a failed driver or a changed pinned number
  writes nothing. No MATLAB is needed to build it.
- **Figures (Dave, 2026-12-23):** every design example carries at least two: a layout rendering (more where one
  view does not show the system) and a map of wavefront error. Others are encouraged: spot diagrams, close-ups of
  the layout, point-spread functions. The layout rendering needs the Python viewers (the port of `view_std` and
  `view_rx`), so that port step comes before the first design chapter.
- Three parts:
  1. **Worked chapters** on the bindings, in the order of the mmacos manual and with its section numbers
     (Dave, 2026-12-24: "Keep the mmacos chapter numbers"), so a reader of one finds the other. A section the
     Python manual does not have yet leaves its number unused.
  2. **The design layer**, one chapter per ported piece.
  3. **Reference**: every public function, generated from its docstring, grouped as `macos.py` groups them.

## 3. Order of work

| Step | What | Depends on |
|---|---|---|
| M0 | the folder, the Makefile, the regeneration script and its helpers (listing, figure, pinned number) in Python; one page built end to end | nothing. **Done 2026-12-23**: `docs/pymacos-manual/`, 20 tool tests, a four-page build whose one content page is generated |
| M1 | Part 3, the reference, generated from the docstrings. It will show which of the functions have a weak docstring or none; those are fixed in `macos.py` | M0. **Reference done 2026-12-24**: SECTION 11, `tools/gen_reference.py`, 146 functions and 3 classes in 25 groups, 82 tool tests, 51 pages. `tools/reference_audit.md` lists 39 functions with a weak docstring (8 with none); ****all 39 fixed the same day** (docstrings only; the audit lists none) |
| M2 | Part 1: Introduction, a telescope, closing the loop (the three chapters Python covers fully today) | M0, and the Python viewers for the layout renderings |
| M3 | Part 1: the chapters Python covers partly, each as far as the bindings go, saying what is not there yet | M2 |
| M4 | Part 2: a chapter per port step, written when the step's code is in `app/pymacos` | the port |

M0 to M3 do not wait for the port. M4 is written as the port goes: each step's chapter is drafted beside its
code when the step passes review, and enters this manual when the code enters `app/pymacos`.

## 3a. Found on the way (2026-12-23)

- The Python layout viewers exist: `app/pymacos/src/pymacos/view.py` (`view_rx`, `view_std`), checked against
  MATLAB's own drawn objects. The layout renderings of the design chapters come from it.
- The mmacos manual's regeneration tool writes a driver's pin file before its listing-drift gate, so a first run
  whose committed listing has drifted leaves a pin file behind. The Python tool writes pins after the gate. The
  mmacos tool wants the same change, separately.
- A wavefront quoted in the manual is read at the exit pupil after `fex()` has centred the reference sphere, and
  the sentence says which reference was used.

## 4. For Dave to decide

1. ~~As we go, or after the full port.~~ **Dave, 2026-12-23: "do the manual as you go".**
2. ~~Whether the Python chapters keep the mmacos manual's chapter numbers (S1 to S11) or take their own.~~
   **Dave, 2026-12-24: "Keep the mmacos chapter numbers."**
3. When the ported design code moves into `app/pymacos`: step by step, or once at the end. Part 2 follows it.

## 5. The two manuals move together (Dave, 2026-12-24)

"Improvements to the pymacosMan should also be added to the mmacosMan." Owed to the mmacos manual, with the
state found on 2026-12-24 (figures judged by file name and caption, not opened):

| Improvement | mmacos manual on 2026-12-24 | State |
|---|---|---|
| The regeneration tool writes nothing, pins included, until every gate has passed; a figure the driver names but did not make is a gate | pins were recorded before the listing gate; a missing figure raised after pins and listings were written | **done** with M1 (three tests, a stub in place of MATLAB) |
| `make publish` refreshes the PDF carried in `docs/` | no such target | **done** with M1 |
| Each design example has at least a layout rendering and a map of wavefront error over the pupil | Part I: 7 of 10 examples have a layout, none a pupil map (two plot rms wavefront over the field). Part II: 11 of 38 template pages have a layout, none a pupil map; the generator takes one figure a page | open: Part I first, then the generator and the template pages |
| A quoted wavefront says what it was measured against | 4 of 22 sentences looked at do | open: with each chapter's figures |

Order agreed with Dave on 2026-12-24: the two tool items; then the Python manual's reference (M1) and its first
chapters, built to the figure rule from the start; then the mmacos manual's figures, section by section; then its
wavefront sentences, chapter by chapter.

## 6. What the first Python chapters can hold (found 2026-12-24)

A survey of the mmacos manual's drivers against `macos.py`:

| Section | What the MATLAB chapter runs | What Python has today |
|---|---|---|
| Introduction | prose only, no driver; it describes MATLAB, the design layer and the templates | its own wording is needed |
| 1 A Telescope | `e2e_params.m` and `s1_telescope.m`: `macos.design.tma_layout`, `macos.design.Telescope` (4710 lines), `design_report`, `wfe_field_diag`; then a reader's check on the saved prescription | the reader's check only: `init`, `load`, `trace_rays`, `getRayInfo`, `first_order_properties`, the layout views. No Zernike fit of the OPD, no field scan, no point-spread function from the OPD (`intensity` and `compose` give the engine's propagated image; `spot` gives the ray crossings) |
| 6 Closing the Loop | `run_compare` (833 lines), `run_simulator` (1157 lines), on the products of Sections 3 to 5 | the OPD-reference check only (`opd_ref`, `opd`, `opd_mask`, `perturb`, `modify`). The sensitivity code exists as test scripts (`app/pymacos/tests/sensitivities`), not in the package |

So a Python Section 1 written today can analyze a telescope prescription that ships in the repository
(layout, first-order properties, wavefront map at the exit pupil, spot diagram, image, a scan over the field)
but cannot design one; the design half waits for the design layer in `app/pymacos` (open decision 3).
**For Dave:** write Section 1 now as the analysis of a shipped telescope and add the design half with the port,
or hold Section 1 until the port.


## 7. The chapters that the design layer's port makes possible (2026-12-27)

Dave, 2026-12-27, when the port had reached the benches: "Go ahead with D9, then the manual chapters."

The design layer now exists in Python outside this repository (the telescope class and its helpers, `System`
and the sensitivities, lenses and cameras, the bench class and the interferometer builders, twenty-three
templates), and so does the analysis chain (the runners of Sections 3 to 7). **Since 2026-12-28 the design layer is in this repository** (`app/pymacos/src/pymacos/design/`, the templates in
`app/pymacos/templates/`), on the branch that gathers the open work; the example pages run those templates, and the
variable `PYDESIGN_ROOT` is only an override for the templates folder. The analysis chain follows in a second step.

| Piece | What it needs | State |
|---|---|---|
| Part 2, one page per worked example, under the MATLAB manual's page numbers: a generator (`tools/gen_part2.py`), a driver helper (`pm_page`), a spec per page. Every page has a layout rendering and a wavefront map beside the example's own figure | nothing more | in work: the generator and four pilot pages (203, 211, 235, 238), then the other ported examples and page 291 |
| Section 1, the design half (a telescope designed, not only analyzed) | the end-to-end example's first stage in Python | not started |
| Sections 3 to 7 (segmentation, sensitivities, metrology, closing the loop, a budget) | the end-to-end example's stages 3 to 7 in Python; the runners they call are ported | not started |
| Section 2 (instruments) | the Offner layout and the coronagraph-bench functions are not ported; the bench class is | later, in part |
| Section 8 (a coronagraph) | not ported | its number stays unused |
| The reference (Section 11) | the design layer's public functions join it when the code is in `app/pymacos` | with the move |

The MATLAB manual moves with it (Section 5): what a Python page gains that the MATLAB page lacks (the layout
rendering and the wavefront map on every example page) is owed to the MATLAB generator too.

**Found by the pilot (2026-12-27): the MATLAB manual's example transcripts are older than the library.** Two
pinned numbers of the MATLAB pages differ from what the current library prints: the on-axis Ritchey-Chretien's
diffraction-limited field (2.7 arcmin on the MATLAB page; 3.3 from the current library, and on the Python page)
and the on-axis three-mirror design's wavefront (0.0059 waves against 0.0056). The MATLAB transcripts for those
pages date from 2026-11-18. The MATLAB example pages are to be regenerated on the current library before the two
manuals are compared page by page (a MATLAB job; `regen_mmacos_transcripts.py` for the `p2_` chapters).

**Review of the pilot (same day).** Rulings: a run with no names skips the example pages when the design package
is absent; a map's caption states the field the deck holds (the three-mirror template saves its deck 1 arcmin off
axis); a page with no map fails unless its spec says why it has none; a template's own rms is quoted with what it
removes; map axes are the pupil coordinate over the pupil radius.
