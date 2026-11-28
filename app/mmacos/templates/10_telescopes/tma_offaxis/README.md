# tma_offaxis — Unobscured off-axis convex-secondary TMA

j18mono-geometry 3-mirror anastigmat (M1 concave, M2 CONVEX, M3 concave, f/20): exercise the convex-secondary seidel_seed fix (K=0 seed + correct unfolded focus), conic-optimize to a diffraction-limited on-axis anastigmat, then take it OFF-AXIS as an eccentric-pupil section, clear the beam, and re-balance over a 2-D field.

## Running it

From this directory, after `run('<path-to>/macos/app/mmacos/mmacos_setup.m')`:

    tma_offaxis

## What a run gives

The convex-secondary seed conic-optimizes on axis to 0.0018 waves; taken off axis by 4.360 m and re-balanced over a 3 x 3 grid on the ±2′ field, its worst field is 0.045 waves at 2.3 µm, inside λ/14: diffraction-limited. The field balance holds each field's image where the design enters it (`'hold_image'`), so the plate scale is the layout's own. Without the hold the same balance reports 0.024 waves, but at f/27.6 where the layout was built at f/20.0: a slower telescope, not a better one. (Figures of 2026-11-27, with the wavefront read on the exit pupil's reference sphere; the mmacos manual's Part II still shows the earlier figures, which were read at the focal plane.) Its all-sphere baseline line reads 0 waves, which an uncorrected sphere cannot be; not traced.

## Source

Generated 2026-10-26 from the header of `tma_offaxis.m` and the mmacos manual's run of this template (Part II, macos 1b2ff44e); this README is the template's own now -- edit it with the code.
