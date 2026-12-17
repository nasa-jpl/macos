# tma_freeform — Off-axis unobscured three-mirror freeform designer

The companion to wf2_freeform, where freeform genuinely earns its keep. Pick the knobs below; the script seeds a coaxial Korsch TMA (3 conics null 3rd-order S_I/II/III), takes an UNOBSCURED off-axis section (eccentric pupil), refigures the 3 conics + rigid bodies to the best a 3-mirror can do over the field, then layers freeform Zernike departures on M2 + M3 -- holding every radius and conic -- and re-optimizes. Verifies it is unobscured and saves the deliverable (.in + .mat + figures).

## Running it

From this directory, after `run('<path-to>/macos/app/mmacos/mmacos_setup.m')`:

    tma_freeform

## What a run gives

Taken off axis by 0.89 m to clear its beams, the three-conic design reaches 0.0200 waves at its worst field over ±3′; freeform departures on M2 and M3, every radius and conic held, take it to 0.0087 waves, a factor of 2.3. Every solve holds each field's image where the design enters it (`'hold_image'`, on by default since 2026-11-28), so the plate scale is the layout's own. (Figures of 2026-11-28, with the wavefront read on the exit pupil's reference sphere and the image held; the mmacos manual's Part II still shows the earlier figures, which were read at the focal plane.) On this field the conic limit is already diffraction-limited, so the freeform is not what makes the design; `wf2_freeform` shows why a third mirror is what makes the freeform useful at all.

## Source

Generated 2026-10-26 from the header of `tma_freeform.m` and the mmacos manual's run of this template (Part II, macos 1b2ff44e); this README is the template's own now -- edit it with the code.
