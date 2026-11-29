### `freeform_unobscured`: sphere+Zernike unobscured telescope: the visible 3+n front end

Three tilted **spheres** placed for packaging, with all correction in
Zernike (freeform) departures, at 500 nm on an 8 m aperture: the front
end for a coronagraph, imager and spectrometer. This is the direction
chosen after the conic eccentric-pupil section
(`../tma_unobscured`, kept as the trade study)
proved shroud-expensive and coupling-bound (Dave, 2026-07-06).

It is solved in three steps, each there for a measured reason. One fold
is **found**, so that the layout carries no astigmatism linear in field
(the freeforms cannot remove it without tilting the image). Each mirror
is then **figured alone** for a sharp image of the axial point. Last,
**one polish over the field** with the three mirrors together. The
design is diffraction limited over its ±1′ field; a wider field needs a
flatter field (a longer-radius M3, or the **+n** mirrors), not more
freeform terms on these three.

**Run it.**

```matlab
cd('<path-to>/macos/app/mmacos/templates/10_telescopes/freeform_unobscured');
run(fullfile(pwd,'freeform_unobscured.m'));
```

**The knobs** (`freeform_unobscured.m`):

<!-- transcript: p2_freeform_unobscured_knobs -->

**What it prints:**

<!-- transcript: p2_freeform_unobscured_run -->

![](media/p2_freeform_unobscured_fig.png)

**FIGURE 33** RMS wavefront error over the ±1′ field after the field polish (`freeform_unobscured_wfe.png`), waves at 500 nm.

**The number it reproduces.** Figuring each mirror alone leaves %pin:p2_freeform_unobscured_start% waves at the field center; the one polish over the field then takes the worst point from %pin:p2_freeform_unobscured_worst0% to %pin:p2_freeform_unobscured_worst% waves, %pin:p2_freeform_unobscured_area% area-weighted over ±1′: diffraction limited at 500 nm over the design field. The README has the wavefront by field ring with peak-to-valley, and the folds measured for the packaging trade.

**Adapt it.** *"Using templates/10_telescopes/freeform_unobscured, rerun the design for a 6 m aperture at 600 nm over a ±0.5′ field, and tell me the fold found for M2 and the worst and area-weighted residual after the field polish."*

