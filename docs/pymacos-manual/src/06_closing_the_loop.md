## SECTION 6: Closing the Loop

Sections 4 and 5 built a linear model of the telescope and its sensors. This section asks two questions of it. Is the
linear model the engine? Poke every degree of freedom in the engine, and compare the response with the model's
prediction. And does the loop built on it hold the wavefront? Play a disturbance history through the engine, with
wavefront control and the metrology loop running, and watch the wavefront for 500 seconds.

The telescope, the stages and the method are those of the MATLAB manual's Section 6. The sampling is smaller. The
MATLAB manual runs the engine at model size 512 on a 128-point ray grid; this section runs the deck the repository
keeps for the runners' tests, `e2e_pie.in` with its frames file `e2e_pieHx.m` (the same seven-segment deck with a
32-point ray grid), at model size 128, so that it regenerates in minutes. Every number on this page belongs to that
sampling. The Jacobian of Section 4 and the truss of Section 5 are made again here, by the same calls, so that this
section runs alone.

### You ask

> Check the linear model against the engine, degree of freedom by degree of freedom, for the wavefront, the metrology
> and the edge sensors. Then simulate 500 s of drift with image-based wavefront control, the metrology loop holding
> pose, and a maintenance recontrol at 400 s: once with a metrology bias the loop cannot see, once with a figure drift
> it cannot sense.

### The assistant reads

- `app/pymacos/src/pymacos/design/runners/README.md`, the `run_compare` and simulator sections -- what each runner
  pokes or plays, returns, writes and does not do, and the two-pass rule: the engine runs the uncorrected and the
  corrected histories as two passes, because plus and minus the control do not commute through the engine's incremental
  perturbation path.
- `app/pymacos/src/pymacos/design/runners/compare.py`, `simulate.py` and `exit_pupil.py` -- the runners and the
  exit-pupil step; each function names its MATLAB file and lines.
- `app/mmacos/templates/80_end_to_end/e2e/README.md`, the `s6_compare.m` and `s7_simulate.m` rows, and
  `s7_simulate.m` itself -- the two scenarios, whose parameters `make_history` copies.
- `app/pymacos/tests/design/ref/chain/README.md` -- MATLAB's record of these stages at the same size (`s6_ref.mat`,
  `s6_report.txt`, `s7A_report.txt`).
- `app/pymacos/tests/design/test_runners_compare.py` and `test_runners_simulate.py` -- working calls, and the bounds
  the package holds the runners to.

### It runs: the linear model against the engine

First what the stages need, Sections 4 and 5 again (the layout search of the truss is most of the time of this
section: between three and six minutes on the shared machine that made this page, depending on its load). The truss is run without its Monte-Carlo
draws, which this section does not use:

<!-- transcript: ch06_prep -->

Then the comparison. `run_compare` pokes each of the %pin:ch06_x_pokes% rigid-body degrees of freedom of the
%pin:ch06_nbodies% sensed bodies by 100 nrad or 100 nm, each of the %pin:ch06_z_pokes% figure modes and each of the
%pin:ch06_g_pokes% grid influence functions by 100 nm, in the engine, and compares the engine's response with the
linear model's: the center-field wavefront change, the metrology beam lengths and the edge readings. The call and its
summary:

<!-- transcript: ch06_compare_call -->

The report's header and its summary (the table of every poke is in the report file, `e2e_pie_compare_report.txt`):

<!-- transcript: ch06_compare_report -->

The runner draws no figures. These two are drawn here from the table it returned.

![](media/ch06_poke_scatter.png)

**FIGURE 19** The largest change of each rigid-body poke (100 nrad or 100 nm), in nm, in the metrology beam lengths
(left) and the edge-sensor readings (right): the engine's response (vertical) against the linear model's (horizontal),
one circle per poke; the black line is where the two are equal. The circles lie on the line in both panels. Some pokes
read zero in the right panel (the secondary and the fold carry no edge sensors).

![](media/ch06_poke_wrel.png)

**FIGURE 20** The wavefront residual of each poke, the rms of the engine's change minus the model's over the rms of the
engine's change at the center field (unitless, logarithmic axis), against the poke number: the rigid-body pokes first,
then the figure modes, then the grid influence functions. Pokes below the null floor are not drawn. The rigid-body
residuals are mostly between 1e-5 and 5e-5, with a few near 3e-3 (the segments' Rz) and a few near 4e-7 (the
segments' Tz); the figure modes sit between 1e-4 and 1e-3; the grid influence functions are the largest, a few 1e-3 to
%pin:ch06_g_w%.

What the Python runner does not do that the MATLAB section shows: the movie and the per-poke map figures (one rigid
poke, engine against model, and one grid poke), the demonstration of one poke under both OPD references, and the
options `visible`, `dwell` and `gif`. The MATLAB manual's Section 6 is the reference for them.

### Checking the assistant's work

The measurements agree to the noise of the comparison: the metrology beams to %pin:ch06_x_l% and the edge sensors to
%pin:ch06_x_e%, relative, for the rigid-body pokes. So does the wavefront: the worst rigid-body poke reads
%pin:ch06_x_w% and the worst figure mode %pin:ch06_z_w%, relative, the linearization error at these poke sizes. The
figure and grid pokes have no beam-length or edge numbers (`null`): the engine's metrology and sensor points are rigid
for a figure state, so its readings are zero, and the linear side shows what the figure-sensing model predicts; the
report says so.

Both sides read on the same sphere. The Section 4 harvest placed the exit pupil's reference sphere with the finder, for
each field's chief ray, and held it there through each poke. The comparison does the same before its baseline trace
(the `exit pupil` lines of the report's header), and then checks itself: its own baseline map less the nominal map the
harvest stored reads %pin:ch06_base_rms% nm rms and %pin:ch06_base_pv% nm peak to valley, mean removed, over
%pin:ch06_base_pixels% rays, and the pupil of the Jacobian and the engine's mask differ by %pin:ch06_mask_mismatch%
pixels. The OPD reference is the chief ray's, the harvest's own, and piston is removed on both sides, as the report's
`OPD reference` line says.

The grid channel's miss, %pin:ch06_g_w%, has a second cause the report names in its note: the engine's grid-surface
response is not proportional across sub-micrometer amplitudes on a meter-based prescription, an open engine question.
It is not a difference between the two codes: the MATLAB record has the same number.

The same quantities from MATLAB's record at the same size (`s6_ref.mat`), as the worst model-against-engine figure of
each channel, each held to the bound in its pin (ten times the worst difference measured in the run that wrote this
page, rounded up to one digit), as the difference over the record's number:

<!-- transcript: ch06_cmp_poke -->

The wavefront columns agree to rounding: the model is the same harvest, and the engine pokes the same deck. The
beam-length figure is equal to MATLAB's here (the runners' README gives the same for the record's truss). The edge
figure is not equal to the last digit, because it is a difference of two close numbers (the README says the same).

### It runs: the loop

`make_history` makes the two scenarios of the MATLAB example's `s7_simulate.m` with the same parameters, from numpy's
random generator and not MATLAB's `rng(7)`. The series below are therefore this run's own: they will not match the
MATLAB manual's numbers, and the comparison with MATLAB below is of what does not depend on the draws. Scenario A, the
metrology bias: the metrology's zero point drifts, so the loop faithfully holds a biased reading while the true pose
walks away, unseen. The history is 50 frames of 10 s, and `run_simulator` plays it twice, uncorrected and then
corrected:

<!-- transcript: ch06_sim_a -->

Every wavefront number the simulator reports is a change from the design wavefront: an rms, with the peak to valley of
the same map beside it. The map is the optical path difference at the center field, on the exit pupil's reference
sphere placed by the finder as in the harvest, less the same map of the undisturbed telescope, over the rays both traces
pass; the reference is the chief ray and the mean (piston) is removed. The Strehl ratio is the exact aperture form at
the band's center wavelength, %pin:ch06_lambda_m% m. The report, with the rows of the series table at 0, 20, 390, 400
and 500 s:

<!-- transcript: ch06_sim_a_report -->

Both scenarios start from a randomly misaligned telescope, scaled to 100 µm rms of wavefront in the linear model (the
`wfe_init` option); the engine reads %pin:ch06_a_unc0% µm rms (%pin:ch06_a_unc0_pv% µm peak to valley) at the start. Image-based wavefront control comes on at
%pin:ch06_wfc_time% s (frame %pin:ch06_wfc_frame%), it uses %pin:ch06_dirs% of the %pin:ch06_dirs_of% control directions
(those with a singular value above the ridge of %pin:ch06_ridge%), the metrology loop holds pose from then on, and a
wavefront-maintenance recontrol runs at %pin:ch06_reset_time% s. The control takes the wavefront to %pin:ch06_a_corr_20%
nm rms (%pin:ch06_a_corr_pv_20% nm peak to valley) at 20 s. The corrected wavefront then drifts, because the bias hides
the true drift from the loop: it reads %pin:ch06_a_corr_390% nm rms (%pin:ch06_a_corr_pv_390% nm peak to valley) at
390 s; the recontrol at 400 s takes it to %pin:ch06_a_corr_400% nm (%pin:ch06_a_corr_pv_400% nm), and it re-accumulates
to %pin:ch06_a_corr_500% nm (%pin:ch06_a_corr_pv_500% nm) by 500 s. The uncorrected wavefront stays at
%pin:ch06_a_unc_500% µm rms, as FIGURE 21 shows. The broadband Strehl column (`S_bb`) is `nan`: the Python runner
computes it only when asked.

Scenario B, a figure drift: each segment's focus and astigmatism trend, the low-order modes that drift thermally, with a
static grid-figure floor of 20 nm rms of wavefront, while the truss reads only rigid pose (`loop_senses_figure` is
false). It needs the metrology's response to the figure modes (`dmdz`), which the comparison above returned:

<!-- transcript: ch06_sim_b -->

<!-- transcript: ch06_sim_b_report -->

The figure accumulates unseen to %pin:ch06_b_corr_390% nm rms (%pin:ch06_b_corr_pv_390% nm peak to valley) at 390 s. At
20 s, just after the first control, it reads %pin:ch06_b_corr_20% nm, the size of the static grid-figure floor
(20 nm rms of wavefront), which rigid-body control does not reach. The recontrol, with a tight ridge of %pin:ch06_reset_ridge_b% (against %pin:ch06_reset_ridge_a%
for scenario A), takes it to %pin:ch06_b_corr_400% nm (%pin:ch06_b_corr_pv_400% nm), and it reads %pin:ch06_b_corr_500%
nm (%pin:ch06_b_corr_pv_500% nm) at 500 s.

![](media/ch06_sim_series.png)

**FIGURE 21** The rms wavefront change from the design at the center field, in nm on a logarithmic axis, against time in
seconds, uncorrected (gray) and corrected (red), for scenario A (left) and scenario B (right); the dashed line marks the
recontrol at 400 s. The uncorrected wavefront stays at 100 µm. The first control, at 20 s, takes the corrected one to
%pin:ch06_a_corr_20% nm in A and %pin:ch06_b_corr_20% nm in B; it then rises until the recontrol, which drops it.

What the Python runner does not do that the MATLAB section shows: the movie, the point-spread-function panels, and the
options `visible`, `dwell`, `gif`, `psf_crop` and `psf_floor`. The MATLAB manual's Section 6 is the reference for them.

### Checking the assistant's work: the loop

Only what does not depend on the random draws can be compared with MATLAB's record. The package's tests compare the
three recorded runs of the record, whole series of 51 frames each, with MATLAB's own histories (`test_runners_simulate.py`,
and the differences are in the runners' README); that is not repeated here. What follows is what this run's histories
and MATLAB's share:

<!-- transcript: ch06_cmp_sim -->

The counts, the nominal image and the baseline do not depend on the draws and are MATLAB's to the digit printed. The
scale of the uncorrected wavefront is set by construction to 100 µm in both, so the two differ only by the first
random-walk step, %pin:ch06_unc_record% and %pin:ch06_unc_run% µm, within %pin:ch06_unc_bound_pct% percent.

### What to ask next

- *"Poke only some of the degrees of freedom."* -- `run_compare(..., bodies=[1, 8], dofs=[1, 4])` pokes the first and
  eighth sensed body in Rx and Tx (these arguments are 1-based), and `z_pokes=["Elt 1 MonZern4"]` one figure mode. Not
  run here.
- *"Add the broadband Strehl ratio."* -- `run_simulator(..., broadband=True)`; it costs three propagations a frame. Not
  run here.
- *"Play the same scenario with other draws, or a longer history."* -- `make_history(..., seed=..., T=..., dt=...)`, and
  `wfc_reset_times=[...]` for the recontrol times. Not run here.
- *"What does all this cost in the error budget?"* -- Section 7 of the MATLAB manual; it is not in this manual yet.
