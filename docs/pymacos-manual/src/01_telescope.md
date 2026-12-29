## SECTION 1: A Telescope

This section follows one telescope from the request to a checked prescription: the folded three-mirror telescope
that the MATLAB manual's Section 1 designs. The first half **designs** it with the Python stage of the
end-to-end example. The second half **analyzes** a finished prescription of it.

The second half reads `docs/mmacos-manual/examples/s1_telescope.in`, the file the MATLAB manual publishes, so that
its analysis and its checks against the MATLAB manual's numbers are those of that file. The deck the Python stage
writes in the first half is a second copy of the same design; the last part of the first half compares the
two.

Each section speaks in three voices: *You ask* is the request, *The assistant reads* the files it reads first,
and *It runs* what it ran, with what it printed and drew. Every listing, figure and number below came from
that run.

### You ask (design)

> Design a 4 m visible telescope for me: a three-mirror anastigmat, f/1.75 primary, f/18 overall, with the back
> end folded behind the primary so the instruments sit on a bench. It should be diffraction-limited over a ±1′
> field at 500 nm. Give me the MACOS prescription, its first-order properties and the exit pupil, and show me the
> layout.

### The assistant reads (design)

- `app/pymacos/CLAUDE.md` -- the conventions of the interface: units, `opd`, `intensity`, `dx_at`.
- `app/pymacos/README.md` and `app/pymacos/src/pymacos/design/README.md` -- the package and its design layer,
  `pymacos.design`, with the `Telescope` builder.
- `optical_design/OPTICAL_DESIGN_AGENT_GUIDE.md` -- how to use the design reference and its fixtures; the sign and
  parameterization conventions are fixed, not guessed.
- `optical_design/TELESCOPE_DESIGN_REFERENCE.md` -- the closed-form first-order layout and the third-order
  conditions of the Korsch three-mirror anastigmat.
- `app/pymacos/templates/README.md` and `app/pymacos/templates/80_end_to_end/e2e/README.md` -- which template
  answers the request, and what the stage reads and writes.
- `src/notes/pupil_fex_stop.md` -- how the engine finds the exit pupil (FEX) and the stop, so that the pupil the
  report names is the one the engine uses.

The request is the first stage of the end-to-end example almost word for word, so the assistant does not write a
new design script; it runs the stage, with the request's numbers in its parameter file.

### It runs (design)

The knobs are one file, `e2e_params.py`. Its telescope block, as the run read it:

<!-- transcript: ch01_d_params -->

The aperture is %pin:ch01_d_D_m% m, the primary f/%pin:ch01_d_fno1%, the whole telescope f/%pin:ch01_d_fnosys%, and the
bar for diffraction-limited is %pin:ch01_d_dl% waves rms (Maréchal). Then the stage script, unchanged, from the
root of the repository (the output folder must be new or empty):

```
python app/pymacos/templates/80_end_to_end/e2e/s1_telescope.py --out DIR
```

The stage works in eight steps, each printed as it runs. Step 1 is the first-order Korsch layout in closed form
from the f-numbers and the feed magnification (`pymacos.design.seeds.tma_layout`): radii of %pin:ch01_d_R_m1%, %pin:ch01_d_R_m2% and %pin:ch01_d_R_m3% m for the three mirrors and an
effective focal length of %pin:ch01_d_efl% m (f/%pin:ch01_d_fno%), with the fold at z = %pin:ch01_d_fold_z% m behind
the primary's vertex plane and the third mirror at z = %pin:ch01_d_m3_z% m. Step 2 sweeps the off-axis field bias over
five values and judges each folded design for clearance. Here none of the five cleared (the printout says so),
and the stage takes the bias with the best solved wavefront: %pin:ch01_d_bias% arcminutes. Step 3 solves the three
conic constants at that bias, with the focal plane aligned; the printout gives the rms wavefront at the bias point
as %pin:ch01_d_conic_waves% waves (tilt removed), and K = %pin:ch01_d_K_m1%, %pin:ch01_d_K_m2% and
%pin:ch01_d_K_m3%. Step 4 adds freeform (Zernike) departures on the three
mirrors: the joint field solve takes the worst field from %pin:ch01_d_ff_before% to %pin:ch01_d_ff_after% waves; the
stage then tries a common-mode null of the primary's figure, reverts it because it degrades the worst field, and
reads the worst field of the ±1′ sample, raw, as %pin:ch01_d_worst_raw% waves. Step 5 sizes the primary's central
hole from the measured beam, %pin:ch01_d_hole_r% m in radius (the secondary's shadow sets it, as the floor), and fits
the focal plane to a grid of field foci: a tilt of %pin:ch01_d_fp_tilt% degrees and %pin:ch01_d_defocus% mm of defocus
removed; %pin:ch01_d_clear_n% of %pin:ch01_d_clear_of% bodies clear the beams, the one that does not being the
secondary's own central obscuration. Step 6 draws the views and the field maps. Step 7 saves the prescription and
reloads it alone: %pin:ch01_d_reload_elts% elements, %pin:ch01_d_reload_pass% of %pin:ch01_d_reload_of% rays pass.
Step 8 writes the design report. The printout of steps 1 to 7:

<!-- transcript: ch01_d_log -->

The design report reads top to bottom as the request does: the elements and their conics; the first-order
properties; the wavefront error over the field, ring by ring; the focal plane; the exit pupil; the packaging. The
field table is in waves at 500 nm. Each wavefront is read at the exit pupil, against the reference sphere that FEX
centers on that field point's chief ray; `raw` is its rms with only the mean removed, `-tilt` its rms with the mean
and tilt removed, and the Strehl ratio is from the tilt-removed wavefront. The `PV` to the right of each rms is
the peak to valley of the same wavefront over the same rays. A ring's row is the worst point on the ring. The ±1′
ring, the request's field, has a raw rms of %pin:ch01_d_ring1_raw% waves, below the bar (peak to valley
%pin:ch01_d_ring1_pv% waves, Strehl ratio %pin:ch01_d_ring1_strehl%); the 2′ ring has %pin:ch01_d_ring2_raw% waves. The achieved focal length is %pin:ch01_d_live_efl% m and the train is %pin:ch01_d_train% m long.

<!-- transcript: ch01_d_report -->

The stage also draws three figures. The layout comes from `pymacos.view.view_std`:

![](media/ch01_d_views.png)

**FIGURE 2** The designed telescope, from four directions: front view (behind the source), back view, isometric
view and side view; green lines are rays, and E1 to E5 label the elements by number (E1 the primary with its
central hole, E2 the secondary, E3 the fold, E4 the third mirror; the return elements are not drawn). The dark
green ring outlines the incoming beam. In the side view the light arrives from the left and the primary is the thin
disk at the right, with the fold and the third mirror just behind it.

![](media/ch01_d_wfe_field.png)

**FIGURE 3** The rms wavefront error over the field, filled contours in waves (the colorbar), against the field
angles θx (horizontal) and θy (vertical) in arcminutes, spanning ±%pin:ch01_d_fov% arcminute each. The error is smallest at
the center and grows toward the corners, where it reaches the top of the colorbar.

![](media/ch01_d_fpmap.png)

**FIGURE 4** The field curvature of the focal plane the stage fitted (FP tilt as in the title), filled contours of
the focus sag from the fitted plane in µm (the colorbar), against the field angles θx (horizontal) and θy
(vertical) in arcminutes, over a smaller range of field than FIGURE 3. The sag is largest at the center of the field and
falls toward the corners.

### How the Python design compares

The stage wrote a deck, `s1_telescope.in`. Against MATLAB's record of the same stage (the deck its test
keeps), the conic constants of the three powered mirrors differ by less than the bound the table prints, which the
driver enforces:

<!-- transcript: ch01_d_cmp_record -->

The conic constants differ in the last digits because the solve of step 3 amplifies one last bit of a fitted
plane normal (the focal plane's, from the last singular vector of the foci), which the two linear-algebra libraries
return differently; the repository's test of the stage measured that cause.

Against the deck the second half reads, the radii and conic constants of the three mirrors agree to within the
relative difference the last line gives, so the two files hold the same design:

<!-- transcript: ch01_d_cmp_pub -->

The published file and MATLAB's record deck are the same file (the driver checks that they are identical), which is
why the two comparisons agree. Both are bounded, not exact: the largest relative difference among the six numbers
is %pin:ch01_d_rel_pub% (relative), the bound the driver enforces.

The second half now analyzes the finished prescription, the published file.

### You ask (analysis)

> Here is the prescription of a folded three-mirror telescope. Show me what it is, draw it, and tell me how good
> its wavefront is at the exit pupil, at the field point the file gives and over a small field around it.
> Check what you tell me.

### The assistant reads (analysis)

- `app/pymacos/CLAUDE.md` -- the conventions of the interface: units, `opd`, `intensity`, `dx_at`.
- `app/pymacos/src/pymacos/macos.py` and `view.py` -- the docstrings of the functions used (SECTION 11).
- `docs/mmacos-manual/examples/s1_telescope.in` -- the prescription itself, the example the MATLAB manual's
  Section 1 publishes.
- `docs/mmacos-manual/src/transcripts/ch01_report.md` -- the MATLAB chapter's design report, read in the
  checks below.

### It runs (analysis)

**What the file is.** The session starts the engine at model size 256 and loads the file. The interface lists
the elements by number and type: `elt_info` gives an element's type and not its name, so the session reads the
names from the file's own `EltName` lines. The first-order properties are read now, before `fex` is run.

<!-- transcript: ch01_load -->

The telescope has %pin:ch01_nelt% elements and works in meters. `src_info` reports the source at a distance of
%pin:ch01_src_dist% and not finite; its documentation calls that a collimated beam. The wavelength is
%pin:ch01_wvl_nm%, the aperture %pin:ch01_ape_m%, and the chief ray is tilted %pin:ch01_tilt_arcmin% from the
axis, the field bias. The engine reads an effective focal length of %pin:ch01_efl_m% (%pin:ch01_fno%) and λ/D of
%pin:ch01_lamD_mas%.

**The layout.** `pymacos.view.view_std` draws the loaded prescription from four directions. It traces, so it
changes the engine's ray state, not the prescription.

<!-- transcript: ch01_views -->

![](media/ch01_views.png)

**FIGURE 5** The telescope, front, back, isometric and side views (`pymacos.view.view_std`; elements are
labeled by number, E1 the primary with its central hole). The return elements are not drawn.

The fold and the third mirror are a few pixels wide in FIGURE 5. `view_rx` draws a range of elements and can
draw into the caller's own matplotlib axes, so the session draws the elements behind the primary into its own
axes and sets the limits on a region.

<!-- transcript: ch01_closeup -->

![](media/ch01_closeup.png)

**FIGURE 6** Close-up of the elements behind the primary (`pymacos.view.view_rx` with `elts` and `view`), seen
along global Y with global X to the right and Z up, to scale (equal axes), the axes in meters. E3 is the fold
mirror (FM in the listing above) and E4 the third mirror (M3); the beam arrives from E2, below the region drawn.

**The wavefront at the exit pupil.** The house sequence is `modify`, a trace to the last element, `fex`,
`modify`, and a trace to the element before the last, which is the exit pupil's element. `opd` then holds the
wavefront there and `opd_mask` says which pixels hold a ray.

<!-- transcript: ch01_wave -->

The reference in force is the chief ray. The reference sphere is kept: it is the sphere the engine centers at
the chief ray's image point after `fex`, and nothing is fitted or removed but the mean. The rms is the standard
deviation of the rays in the mask, with N - 1 in the divisor. Over the %pin:ch01_wf_nrays% rays of the mask (of
%pin:ch01_launched% launched) the wavefront error is %pin:ch01_wf_rms_nm% rms (%pin:ch01_wf_rms_waves% at
%pin:ch01_wvl_nm%) and %pin:ch01_wf_pv_nm% peak to valley (%pin:ch01_wf_pv_waves%), both over the same rays. Tilt and focus
are in the numbers and in the map. `trace_rays` returned a grid of %pin:ch01_npts% points, and the map has the
shape %pin:ch01_map_n0% by %pin:ch01_map_n1%. After `fex` the effective focal length is unchanged on this file.

![](media/ch01_wfe.png)

**FIGURE 7** The wavefront at the exit pupil for the file's own field point, optical path difference against the
chief ray, in nm. White pixels hold no ray: the outside of the pupil and the central hole's shadow.

**The spot.** The session reloads the file and reads the ray crossings at the focal plane.

<!-- transcript: ch01_spot -->

The rms spot radius about the centroid is %pin:ch01_spot_rms_um%, against an Airy radius of %pin:ch01_airy_um%.

![](media/ch01_spot.png)

**FIGURE 8** Ray crossings at the focal plane about their centroid, in µm. Left, with the Airy radius
1.22 λF drawn for scale (F from the first-order f-number); right, the same rays enlarged.

**The image.** `intensity` propagates the field to the focal plane and `dx_at` gives the pixel pitch.

<!-- transcript: ch01_image -->

The pixel pitch is %pin:ch01_dx_um%.

![](media/ch01_image.png)

**FIGURE 9** The engine's propagated image at the focal plane, %pin:ch01_wvl_nm%, monochromatic, on a logarithmic scale of
four decades. The axes are the engine's grid axes, in µm from the peak, from `dx_at`; the documentation does
not say which array axis is the detector's x.

**Over the field.** The field is set with `src_fov`: the chief ray is turned about the file's field point and
re-aimed to meet element 1 where it did. At each of %pin:ch01_fld_npts% points within ±%pin:ch01_fld_extent%
arcminute the house sequence runs, and the rms and the peak to valley are read over the same rays. The session
ends by reloading the file.

<!-- transcript: ch01_field -->

The smallest rms is %pin:ch01_fld_min_nm% (peak to valley %pin:ch01_fld_min_pv_nm%), at the file's own field
point. The largest is %pin:ch01_fld_max_nm% (peak to valley %pin:ch01_fld_max_pv_nm%), at the corners of the
map.

![](media/ch01_wfe_field.png)

**FIGURE 10** The wavefront over the field about the file's field point, in nm: rms (left) and peak to valley
(right), both panels over the same rays at each point, measured as in FIGURE 7 (chief ray reference, nothing
removed but the mean). The MATLAB manual's field map of this telescope (its Section 1) plots the same measure, in waves: the rms with piston
removed against the chief-centered sphere after FEX.

### Checking the assistant's work

**The MATLAB manual's numbers for this file.** The MATLAB chapter's reload check measured the first five
quantities below from the same file; the sixth is the MATLAB run's design value of the hole radius, against the
first `ObsVec` entry of element 1 here. Two interfaces over one engine should agree to rounding, so the
largest relative difference of the six rows must be below the bound the last line prints, which the driver
enforces:

<!-- transcript: ch01_matlab -->

**The MATLAB manual's wavefront at the exit pupil.** The MATLAB manual's Section 1 reads the same wavefront
from the same file with the same sequence of calls and prints its rms and peak to valley. The driver reads those
from the MATLAB manual's pins and asserts that this run's values agree within one unit of the last digit printed
there, %pin:ch01_wave_ml_unit_nm%, and that the two masks hold the same number of rays:

<!-- transcript: ch01_wave_ml -->

**The MATLAB design report's field rings.** The MATLAB design report prints the rms wavefront and its peak to
valley, in waves, at the center and on rings of field radius, each the worst point of its ring by rms. Its `field_ring` gives a ring of
%pin:ch01_ml_ring_n% points at the ring's radius plus %pin:ch01_ml_inner_n% points at %pin:ch01_ml_inner_frac%
of it. This run has %pin:ch01_ring_pts% points on each ring it compares: the points of the grid at that radius.
The report's `raw` column and the `PV` column beside it are read from the file by the driver and compared with
this run's center values and, at each radius, with the rms and the peak to valley of this run's worst point
there, in waves at the file's wavelength. The driver asserts that each pair agrees within one unit of the
report's last printed digit, %pin:ch01_ml_unit_waves%:

<!-- transcript: ch01_rings -->

**The focal length, measured.** The chief ray's image displacement per unit of field angle, over
±%pin:ch01_plate_delta_arcmin% arcminute about the file's field point, is the local plate scale: a length. It is
read in each of the two field directions.

<!-- transcript: ch01_plate -->

The plate scale is %pin:ch01_plate_x_m% in the fx direction and %pin:ch01_plate_y_m% in the fy direction,
%pin:ch01_plate_x_ratio% and %pin:ch01_plate_y_ratio% of the engine's first-order value. The MATLAB design
report gives two lengths of its own, %pin:ch01_ml_plate_m% for the plate-scale length at the field point and
%pin:ch01_ml_sys_m% for the system length. They stand in the same order as these: the plate-scale length is the
shorter.

<!-- transcript: ch01_plate_ml -->

**The lost rays.** After a full trace, `ray_status` gives each ray's status and the element where it stopped.

<!-- transcript: ch01_lost -->

Of %pin:ch01_launched% rays, %pin:ch01_ok% reach the focal plane and %pin:ch01_lost% do not. The engine records
all of the lost rays as obscured at element %pin:ch01_lost_elt%. That element declares one obscuration, of type
code %pin:ch01_obs_type%, whose first `ObsVec` entry is %pin:ch01_hole_r_m%. The MATLAB chapter says the lost
rays fall through the primary's central hole; the engine's record is the one above.

### What to ask next

- *"Show the same wavefront referenced to the mean instead of the chief ray."* -- `opd_ref` of SECTION 11.
- *"Tilt the secondary a little and trace again."* -- `perturb`, a rigid-body perturbation of one element
  (SECTION 11).
- *"Move the source wavelength and rerun the image."* -- `src_wvl` and `intensity` (SECTION 11).
- *"Design it again with a faster primary."* -- the stage's `main(out_dir, primary_fnum=...)` replaces a knob of
  the parameter file by name; the stage runs again from its first step.
