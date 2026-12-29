## SECTION 2: Instruments

A telescope delivers a focus; an instrument decides what is done with the light there. Two of the four parts of
the MATLAB manual's Section 2 exist in Python and are here: the imaging relay behind the Section 1 telescope (the
second stage of the end-to-end example) and a bench built optic by optic. The coronagraph behind the telescope and
the small dedicated imager are not here yet; the MATLAB manual's Section 2 is the reference for them.

The imager is the Python stage `s2_instrument.py`, run unchanged after the Python stage 1 of Section 1. It starts
from the file stage 1 wrote in this same run, not from the MATLAB manual's published prescription.

### You ask

> Widen the field to ±2′ and put an imaging relay behind the telescope, re-imaging its focus onto a detector. Keep
> it diffraction-limited over the whole ±2′ at 500 nm, and tell me where the science field should be centered.

### The assistant reads

- `app/pymacos/templates/80_end_to_end/e2e/README.md` -- the stage's inputs (the JSON file stage 1 writes), the
  relay types it offers, and how its numbers compare with MATLAB's.
- `app/pymacos/templates/80_end_to_end/e2e/s2_instrument.py` and `e2e_params.py` -- the stage and its knobs.
- `app/pymacos/templates/README.md` -- which template answers the request.
- `optical_design/OPTICAL_DESIGN_AGENT_GUIDE.md` -- the sphere-plus-Zernike solve rules, now for a joint
  telescope-and-relay solve.
- `app/pymacos/CLAUDE.md` -- the conventions of the interface, for the check at the end.

### It runs

The instrument's knobs are the `P['inst']` block of the same `e2e_params.py`:

<!-- transcript: ch02_i_params -->

The default relay is an Offner (`'type'` is `'offner'`): a concentric ring-field 1:1 relay with a concave sphere of
radius %pin:ch02_i_offner_R% m and a convex sphere of half that radius, and a ring radius of %pin:ch02_i_offner_h% m. It
has no tilted powered surface. The widened half-field is %pin:ch02_i_fov% arcminutes, the diffraction-limited bar is
%pin:ch02_i_dl% waves rms (Maréchal), and the field center is chosen by the stage (`'auto'`). Stage 2 reads what
stage 1 wrote, so the two run lines are, in order, from the root of the repository (each output folder must be
new or empty):

```
python app/pymacos/templates/80_end_to_end/e2e/s1_telescope.py --out DIR1
python app/pymacos/templates/80_end_to_end/e2e/s2_instrument.py --s1 DIR1/s1_telescope.json --out DIR2
```

The relay that ran is the Offner. The stage rebuilds the telescope from stage 1's file, appends a flat routing
fold, the M4 corrector placed %pin:ch02_i_dpast% m past the telescope focus, and the relay (%pin:ch02_i_nchain% elements in the
chain printed at step 1, the focal plane included). The starting science-field center is stage 1's bias of
%pin:ch02_i_s1bias% arcminutes plus the parameter file's shift of %pin:ch02_i_dy0% arcminute, which is
%pin:ch02_i_bias_start% arcminutes. The stage then makes %pin:ch02_i_npass% field-center passes. In each it solves the
telescope and the relay together (the figures of M2 and M3 keep refining as the field widens) in this order:
the field-zone radii, a joint freeform field solve, a singular-value solve on the weak M4 corrector, a polish of
five mirrors, and a common-mode solve of M1. Each such solve is %pin:ch02_i_jac_rows% rows of the field grid long.
Pass 1 starts from a baseline wavefront over the ±%pin:ch02_i_fov2% arcminute field of
%pin:ch02_i_base_raw_1% waves rms (mean removed) and ends at %pin:ch02_i_fin_raw_1% waves raw
(%pin:ch02_i_fin_tilt_1% with tilt removed).

The stage then maps the wavefront over ±%pin:ch02_i_map_fov% arcminutes (a %pin:ch02_i_map_n% by
%pin:ch02_i_map_n% grid) and looks for the region where the raw rms is below %pin:ch02_i_thresh% waves. In pass 1
that region is %pin:ch02_i_g_raw_pts_1% of %pin:ch02_i_g_total% points, with its centroid %pin:ch02_i_off_1%
arcminutes in y from the chief ray, so pass 2 re-points the chief ray there: the bias becomes
%pin:ch02_i_rebias_1% arcminutes. In pass 2 the baseline is %pin:ch02_i_base_raw_2% waves and the solve ends at
%pin:ch02_i_fin_raw_2% raw (%pin:ch02_i_fin_tilt_2% with tilt removed); the good region now has %pin:ch02_i_g_raw_pts_2%
points, its centroid is %pin:ch02_i_within_1% arcminute from the chief ray, and the stage adopts the chief ray where it is. The
science field is therefore centered at %pin:ch02_i_rep_bias% arcminutes of bias, at the centroid of the region
under %pin:ch02_i_thresh% waves.

The distortion step does nothing in this run. The stage's [4e] step corrects distortion at the detector only when it
is at or over the %pin:ch02_i_dist_bar% µm bar; here it measured %pin:ch02_i_dist_1% µm rms in pass 1 and
%pin:ch02_i_dist_2% µm in pass 2, and "stands down" in both (%pin:ch02_i_dist_stand% times; the distortion solve ran
%pin:ch02_i_dist_solve% times). Last, the stage fits the detector plane through a grid of measured field foci and
polishes once more on that detector: worst field %pin:ch02_i_det_before% to %pin:ch02_i_det_tilt% waves rms with tilt
removed (%pin:ch02_i_det_raw% raw). Then it checks that moving the chief ray was worth it: the center scan shifts the field center in
steps of %pin:ch02_i_scan_step% arcminute over %pin:ch02_i_scan_n% positions, and the best is the adopted one
(%pin:ch02_i_scan_best% arcminutes, %pin:ch02_i_scan_best_tilt% waves). The M1 hole is %pin:ch02_i_hole_r% m in radius; the
true focal plane is tilted %pin:ch02_i_fp_tilt% degrees with a field-curvature sag of %pin:ch02_i_sag_lo% to
%pin:ch02_i_sag_hi% µm; %pin:ch02_i_clear_n% of %pin:ch02_i_clear_of% bodies clear the beams, the two that do not
being named in the printout. The saved deck reloads alone: %pin:ch02_i_reload_elts% elements, %pin:ch02_i_reload_pass% of
%pin:ch02_i_reload_of% rays pass. The printout up to the design report:

<!-- transcript: ch02_i_log -->

The design report is Section 1's with a stage-2 addendum. Its field table is in waves at %pin:ch02_i_lambda_m% m, read at the exit pupil
against each field point's chief-ray sphere: `raw` has the mean removed, `-tilt` the mean and tilt, each `PV` is the peak to valley over the
same rays, and a ring's row is its worst point by rms. Every ring through ±%pin:ch02_i_fov2% arcminutes is below the bar of
%pin:ch02_i_dl% waves in the tilt-removed column: the outermost ring has %pin:ch02_i_ring4_raw% waves raw,
%pin:ch02_i_ring4_tilt% with tilt removed, and a Strehl ratio of %pin:ch02_i_ring4_strehl%; the center has
%pin:ch02_i_ring0_raw% raw and %pin:ch02_i_ring0_tilt% with tilt removed. The plate-scale focal length at the field point is
%pin:ch02_i_plate_m% m against a system length of %pin:ch02_i_sys_m% m, at f/%pin:ch02_i_fno_fp% at the focal plane. The
distortion at the detector is %pin:ch02_i_rep_dist1% µm rms after the joint solve, %pin:ch02_i_rep_dist2% after the
M4 step and %pin:ch02_i_rep_dist3% µm after the closing polish.

<!-- transcript: ch02_i_report -->

The stage also draws three figures. The layout:

![](media/ch02_i_views.png)

**FIGURE 11** The telescope with its Offner relay (`pymacos.view.view_std`): front view (behind the source), back
view, isometric view and side view; green lines are rays and E1 to E9 label the elements by number. The dark green
ring outlines the incoming beam. In the side view the light arrives from the left and the primary is the thin disk
at the right, with the relay a small cluster behind it; in the back view the relay's beam zigzags across the
back of the primary.

![](media/ch02_i_wfe_field.png)

**FIGURE 12** The rms wavefront error over ±%pin:ch02_i_map_fov% arcminutes of field, filled contours in waves (the
colorbar), against the field angles θx (horizontal) and θy (vertical) in arcminutes. The dotted white box is the
±%pin:ch02_i_fov2% arcminute science field. The white plus is the chief ray (the adopted field center); the white circle is the centroid of
the region below %pin:ch02_i_thresh% waves, a little above the plus; the dashed black line is the %pin:ch02_i_thresh% wave contour of the
raw rms, here two lobes inside the box. The error is smallest through the middle of the box and rises toward its edges, and sharply at the bottom of the map.

![](media/ch02_i_fpmap.png)

**FIGURE 13** The field curvature of the focal plane the stage fitted (FP tilt as in the title): filled contours of
the focus sag from the fitted plane in µm (the colorbar), against θx and θy in arcminutes, over ±0.5 arcminute. The
sag is largest at the center and falls toward the corners.

### How the Python stage compares with MATLAB's record

The repository keeps MATLAB's record of this stage (its printed text and report). The stage's text is the record's:
this run printed %pin:ch02_cmp_lines_py% lines and the record %pin:ch02_cmp_lines%; with the decimals masked, %pin:ch02_cmp_ndiff% lines differ, so every rank, step scale, pass count and
branch is the same. The driver compared the two texts line by line (warnings and the lines naming folders left out). The field table of the report, 25 numbers, agrees as the next listing
shows, to within the bound it prints, which is one unit of the report's last digit:

<!-- transcript: ch02_i_cmp -->

The numbers of the stage are not equal to MATLAB's in the last bit because about twenty solves go through a singular-value decomposition, and numpy's is not MATLAB's to the last bit.

### A bench on its own

Off the thread: an optical bench built from nothing, optic by optic, with the design layer's `Bench` builder. The
library's example is a folded test-arm bench: a point source, a baffle, a collimating lens, a beam splitter to a
deformable mirror and back, two folds, an imaging lens, a focal mask and a detector.

> Lay out a folded test-arm bench in the X-Y plane with real angles of incidence: collimate onto the DM, focus at
> a field mask, and put the detector at the DM's pupil image. Then optimize it.

It runs the template unchanged:

```
python app/pymacos/templates/40_benches/bench_layout/example_bench_layout.py --out DIR
```

Page 222 has its knobs, figures and listing; its run is shown again here because this section cites it:

<!-- transcript: p2_bench_layout_run -->

The bench is %pin:p2_bench_layout_nelt% elements, and the builder's own chief ray and the engine's agree to
%pin:p2_bench_layout_chief% mm. Stage A moves the collimating lens's radius term from %pin:p2_bench_layout_l1kr0% to
%pin:p2_bench_layout_l1kr%, and the focus spot on the mask goes from %pin:p2_bench_layout_spot0% to
%pin:p2_bench_layout_spot% µm rms in stage B. The pupil is magnified by %pin:p2_bench_layout_mag% from the test mirror to the detector.

### Checking the assistant's work

The deck the stage saved, loaded alone in a fresh session through the plain interface, traced, with the exit pupil found by `fex` and the wavefront
read there at the design's field point:

<!-- transcript: ch02_i_check -->

The deck has %pin:ch02_chk_nelt% elements. Over the %pin:ch02_chk_nmask% rays of the mask (of %pin:ch02_chk_nrays% launched) the
wavefront is %pin:ch02_chk_rms_nm% rms (%pin:ch02_chk_rms_waves% at %pin:ch02_chk_wvl_nm%) and %pin:ch02_chk_pv_nm% peak to valley
(%pin:ch02_chk_pv_waves%), against the chief ray's reference sphere that `fex` centers, with only the mean removed (tilt and focus
kept). The report's center row (raw %pin:ch02_chk_rep_rms% rms and %pin:ch02_chk_rep_pv% peak to valley, waves at 500 nm)
is the same wavefront; the driver requires the two to agree within one unit of its last digit, %pin:ch02_chk_rep_unit% waves:

<!-- transcript: ch02_i_chk_rep -->

The same session confirms that the saved deck reloads with %pin:ch02_i_reload_pass% of %pin:ch02_i_reload_of% rays passing, as the stage printed.

### What to ask next

- *"Hold the stage to a tighter bar."* -- `main(out_dir, s1_json, dl_waves=...)` replaces a top-level parameter by name. In the code `dl_waves` only picks the word printed (`DIFFRACTION-LIMITED` or `residual`), so the solves are the same. Not run here.
- *"Run it without the figures."* -- `--no-figures` on the command line.
- *"Why was the field centered there, and what would the neighboring centers cost?"* -- the center scan in the printout above gives each neighbor's worst wavefront.
- *"Map the wavefront of the stage-2 deck over the field, as Section 1 did."* -- the calls of Section 1's field map, on `s2_instrument.in`.
