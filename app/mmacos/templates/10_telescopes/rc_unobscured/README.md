# rc_unobscured — Parameterized unobscured off-axis Ritchey-Chretien designer

Pick the four design knobs below; the script builds the on-axis RC parent, takes an UNOBSCURED off-axis section (eccentric pupil), refigures + field-optimizes it to diffraction-limited, verifies it is unobscured, and saves the deliverable (.in + .mat + figures).

## Running it

From this directory, after `run('<path-to>/macos/app/mmacos/mmacos_setup.m')`:

    rc_unobscured

## What a run gives

With an f/1.5 primary at f/20 the eccentric pupil clears the secondary's shadow at a decenter of 0.642 m, and after the axial refigure and the field optimization the worst field over ±0.5′ is 0.0062 waves, diffraction-limited, with all three optics clear. Every solve holds each field's image where the design enters it (`'hold_image'`, on by default since 2026-11-28), so the plate scale is the layout's own. (Figures of 2026-11-28, with the wavefront read on the exit pupil's reference sphere and the image held; the mmacos manual's Part II still shows the earlier figures, which were read at the focal plane.)

## Source

Generated 2026-10-26 from the header of `rc_unobscured.m` and the mmacos manual's run of this template (Part II, macos 1b2ff44e); this README is the template's own now -- edit it with the code.
