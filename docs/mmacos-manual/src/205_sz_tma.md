### `sz_tma`: Sphere + Zernike unobscured three-mirror telescope (e5mono-derived)

Three tilted base **spheres** (Kc = 0) set the first-order layout of an
8 m, f/21 telescope at 1 µm: the radii set the power, the fold tilts
unobscure the beam and keep it compact, and a convex secondary leaves a
real intermediate image between M2 and M3 (the metrology-injection
point). All correction is in Zernike departures on the three mirrors.
There are no conics, so none of the conic and telecentric coupling that
bogs down a Korsch search.

It is solved in three steps (the method of
`../freeform_unobscured`, which has the
evidence). One fold is **found**, so that the layout carries no
astigmatism linear in field. Each mirror is then **figured alone** for a
sharp image of the axial point. Last, **one polish over the field** with
the three mirrors together. What is left is field curvature, and M3's
**radius** sets it: with M3 at 6 m the design is diffraction limited over
its ±2′ field.

**Run it.**

```matlab
cd('<path-to>/macos/app/mmacos/templates/10_telescopes/sz_tma');
run(fullfile(pwd,'sz_tma.m'));
```

**The knobs** (`sz_tma.m`):

<!-- transcript: p2_sz_tma_knobs -->

**What it prints:**

<!-- transcript: p2_sz_tma_run -->

![](media/p2_sz_tma_fig.png)

**FIGURE 37** RMS wavefront error over the ±2′ field after the field polish (`sz_tma_wfe.png`), waves at 1 µm.

**The number it reproduces.** Figuring each mirror alone leaves %pin:p2_sz_tma_start% waves at the field center; the one polish over the field then takes the worst point from %pin:p2_sz_tma_worst0% to %pin:p2_sz_tma_worst% waves (%pin:p2_sz_tma_edgepv% waves peak to valley at the field edge), %pin:p2_sz_tma_area% area-weighted over ±2′: diffraction limited at 1 µm over the design field. The README has the trade against M3's radius.

**Adapt it.** *"Using templates/10_telescopes/sz_tma, rerun the design with M3's radius at 4.5 m, and tell me the worst and area-weighted residual over the ±2′ field and the envelope from the design report."*

