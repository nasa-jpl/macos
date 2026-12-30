## INTRODUCTION

*pymacos* is the Python interface to MACOS. This manual is written for an optical engineer who works
with an AI assistant. The assistant types; you decide. Every example is a request you could give the
assistant today, followed by what a competent assistant does with it and what came out when it did.
Nothing here is a mock-up: the listings, figures and numbers were produced by running the interface,
and the build stops if a number moves (*How this manual is made*, below).

The manual is a companion to the *mmacos Manual*, which does the same for MATLAB, and it keeps that
manual's section numbers, so that a section here and the section of the same number there treat the
same subject. Sections appear here as Python comes to cover them. This draft holds SECTION 1, SECTION 2
(part of it), SECTION 4 (sensitivities), SECTION 5 (laser metrology), SECTION 6 (closing the loop), the example pages
of SECTION 9, the tool templates of SECTION 10 and the reference, SECTION 11.

### The three voices

Each worked example is told in three voices, always in the same order.

- ***You ask*** is the request, in the words a user would type. It carries what matters to you (a
  prescription, a field, a wavelength, what you want to know) and nothing about how to get there.
  Treat it as a template for your own request.
- ***The assistant reads*** is the list of files the assistant opens before it acts. They are paths
  in the `macos` repository, so the list is portable: hand it to any assistant and it starts from
  the same ground.
- ***It runs*** is what the assistant ran, unchanged, and what it printed and drew. The gray
  listings are Python sessions, each line as it was typed and what it printed; the figures are the
  files the session wrote; a number in the prose is pinned to the run that produced it.

### What the interface holds

`pymacos.macos` is a set of functions over one engine session: start the engine, load a
prescription, change it, trace it, and read what the trace found. SECTION 11 lists every function
with its documentation, in these groups:

- **The session and the prescription**: start the engine at a model size, load and save a
  prescription file, read the system's units.
- **The source**: wavelength, field, aperture, sampling.
- **The elements**: position and orientation; conic, Zernike, grid, freeform and grating surface
  data; obscurations; groups of elements.
- **Tracing and the wavefront**: the ray trace, the optical path difference map and its mask, the
  exit pupil and the reference sphere, single rays, spot diagrams, each ray's status.
- **Diffraction**: the propagated intensity and complex field at an element, and the pixel pitch
  there.
- **Perturbation and calibration**: rigid-body motions of an element or a group, and the
  calibration calls built on them.
- **Polarization, metrology and messages.**

`pymacos.view` draws the loaded prescription with the engine's own rays: `view_rx` for one view,
`view_std` for the four standard views.

Python holds the design layer of the *mmacos Manual* (`pymacos.design`: the telescope, lens and bench
builders, their solves and their reports) and part of its template library: the telescope, lens and
camera designers, two bench examples and the first two stages of the end-to-end example (SECTIONS 1, 2
and 9), and the analysis runners of the end-to-end example: the sensitivity harvest, laser metrology, the comparison of
the linear model with the engine and the control loop (SECTIONS 4, 5 and 6, run on a smaller sampling than the MATLAB
manual's, as each section says). The error budget's runner is in the package too (`run_budget`, described in the
runners' README), without a section here yet; segmentation is not ported. Until a section of this manual covers a
subject, the section of the same number in the
*mmacos Manual* is the reference for it, and a prescription made there can be analyzed here, as the
second half of SECTION 1 does.

### Three things to know before the first session

- **Lengths are in the prescription's own units.** `sys_units` names them. A wavefront in nm is the
  `opd` map times the factor from those units, as in the session at the end of this introduction
  and in SECTION 1.
- **The wavefront is read at the exit pupil, not at the focal plane.** The sequence is `modify`, a
  trace to the last element, `fex`, `modify`, and a trace to the element before the last. `fex`
  finds the exit pupil and centers the reference sphere on the chief ray; the second trace stops at
  the exit pupil's element, where `opd` holds the wavefront against that sphere.
- **`modify` comes after a change and before the trace that should see it.** It resets the engine's
  ray-trace state, so that the next trace starts again from the source with the change in it.

### How to use the manual

- **To learn the interface, read SECTION 1.** It designs one telescope with the design layer, then
  takes a prescription of it through the calls an analysis needs: what the file is, the layout, the wavefront, the spot, the image, the field,
  and the checks.
- **To find a function, go to SECTION 11.** It is generated from the docstrings in
  `app/pymacos/src/pymacos/`, so it says what the code says.
- **To check what the assistant did, use the pinned numbers.** A number printed in this manual is
  what the engine measured when the page was built. If your run prints a different one on the same
  inputs, something changed, and the assistant should be able to say what.

### Getting started, step by step

1. **Get the code.** Clone the `macos` repository; it holds the engine, the interface and this
   manual's sources.
2. **Build the engine, then the interface.** Follow *Build* in `app/pymacos/README.md`: the engine
   library first, then the Python module, which the build places beside `macos.py`.
3. **Run the tests once**, from `app/pymacos/tests` (the README's *Tests*). A passing suite is your
   proof that the installation works before the assistant touches anything.
4. **Start Python where the package is on the path** and run the first lines of the session at the
   end of this introduction. If `init` and `load` answer, Python sees the engine.
5. **Open a terminal in the `macos` directory** and start your assistant there. The directory
   matters: the assistant reads the `CLAUDE.md` files it finds (`CLAUDE.md`, `src/CLAUDE.md`,
   `app/pymacos/CLAUDE.md`), and those files carry the working rules this manual's examples relied
   on.
6. **Point the assistant at this manual.** Its sources are `docs/pymacos-manual/src/*.md`, one file
   per section, and the built copy is `docs/pymacosMan.pdf`. A first request can be as plain as:
   *Read docs/pymacos-manual/src/00b_introduction.md and src/01_telescope.md, then tell me what you
   would do with the request in Section 1.*
7. **Make your first request from a page in this book**, with your own prescription in it, and ask
   the assistant to list the files it will read before it acts.
8. **Check the result against the page.** The same calls on the same file print the same pinned
   numbers; a difference is something to ask about, not something to accept.

### How this manual is made

Each section has a driver, a Python script in `docs/pymacos-manual/tools/transcripts/`. `make
transcripts` runs the drivers and writes the listings, the figures and the numbers the prose quotes.
A driver that fails, a pinned number that no longer holds, or a listing that moved writes nothing,
so a page cannot drift from the code in silence. `make reference` writes SECTION 11 from the
docstrings.

### A first session

The session below loads a prescription that ships with MACOS, traces it, centers the reference
sphere at the exit pupil, and reads the wavefront there.

<!-- transcript: ch00_session -->

The wavefront error at the exit pupil, measured from the reference sphere the engine centers on the
chief ray, is %pin:ch00_rms_nm% rms and %pin:ch00_pv_nm% peak to valley, over %pin:ch00_nrays% rays.

![](media/ch00_wfe.png)

**FIGURE 1** The wavefront of the session above, in nm.
