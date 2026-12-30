## SECTION 5: Laser Metrology

A segmented telescope drifts: each segment, the secondary and the fold move a little, all the time, by much less than
the wavefront can afford to lose between corrections. This section adds the sensors that watch those motions:
capacitive edge sensors across every gap, and a laser truss, with beams from launchers on the back of each segment to
fiducials on the secondary's rim and an aft ring on the fold watching the secondary through the primary's hole. Then it
asks how well the sensors see the motions that matter to the wavefront, and moves the launchers to see them better.

The telescope, the sensors and the method are those of the MATLAB manual's Section 5. The sampling is smaller. The
MATLAB manual runs the engine at model size 512 on a 128-point ray grid, where the Jacobian it reads has 59,750 rows;
this section runs the deck the repository keeps for the runners' tests, `e2e_pie.in` with its frames file
`e2e_pieHx.m` (the same seven-segment deck with a 32-point ray grid), at model size 128, so that it regenerates in
minutes (the layout search is most of the time). Every number on this page belongs to that sampling. The Jacobian it
reads is Section 4's, harvested again by the same call so that this section runs alone.

### You ask

> Add laser metrology to the segmented telescope: six launchers on each segment, six fiducials on the secondary's rim,
> and an aft ring on the bench-side fold watching the secondary through the hole. Use the edge sensors from the
> segmentation. Score how much of the drift wavefront each sensor set leaves after control, then optimize the launcher
> layout on the metrology alone.

### The assistant reads

- `app/pymacos/src/pymacos/design/runners/README.md`, the `run_met` section -- what the runner does, returns and writes,
  what it does not do, and its two differences from MATLAB.
- `app/pymacos/src/pymacos/design/runners/met.py`, `met_layout.py` and `met_layout_opt.py` -- the runner, the truss and
  the layout search; each function names its MATLAB file and lines.
- `app/mmacos/templates/80_end_to_end/e2e/README.md`, the `s5_met.m` row -- the truss, the edge-sensor model (two
  locations per shared edge, three axes each: piston, gap, shear), why the headline metrics are dimensionless, and the
  50 mm separation rule a layout must keep.
- `app/mmacos/templates/80_end_to_end/e2e/s5_met.m`, its header -- the geometry note: the aft ring sits on the fold, at
  the secondary's radius, because a ring at the third mirror would have no line of sight through the hole.
- `app/pymacos/tests/design/ref/chain/README.md` -- MATLAB's record of this stage at the same size (`s5_ref.mat`,
  `s5_report.txt`).
- `app/pymacos/tests/design/test_runners_met.py` -- working calls and the bounds the package holds the runner to.

### It runs

The Jacobian first (Section 4's call):

<!-- transcript: ch05_harvest -->

The knobs are the `P.met` block of the MATLAB example's `e2e_params.m`, written here in meters (the comments in the
call say what each is): %pin:ch05_n_fid% fiducials on the secondary's rim and launchers kept %pin:ch05_min_sep_m% m
apart. The runner takes a segmented deck and its frames file, the Jacobian file of Section 4, and the body numbers of
the secondary (`hub=8`, which carries the fiducials) and the fold (`aft=9`, which carries the aft ring). Its layout
search is off by default, and MATLAB's is on whenever a Jacobian is given, so this call turns it on with
`optimize=True`, with six fiducials as MATLAB's stage does. The search is most of the run (about seven minutes on the
shared machine that made this page):

<!-- transcript: ch05_call -->

The report is the runner's (numbers set by a numerical zero are printed as the bound they are known to sit under):

<!-- transcript: ch05_report -->

Read it in order. Step [1] builds the as-built truss, %pin:ch05_beams% beams, and checks that the aft beams clear the
hole, by %pin:ch05_hole_margin% m at the closest. The Python runner does not make MATLAB's trace-parity check (that
adding the truss changes no traced ray). Step [2] is the gate on the measurement model: the derivative of every beam
length with respect to every body motion (`dldx`), by finite differences in the engine and in closed form, agree to
a largest relative difference of %pin:ch05_dldx_fd%, against a gate of 5e-3. The edge-sensor matrix (`dedx`) has %pin:ch05_edge_rows% rows
for the %pin:ch05_dofs% sensed degrees of freedom (seven segments, the secondary and the fold, six each).

Step [3] scores the sensors. "Fraction of prior" is the wavefront drift left after control, as a fraction of the drift
with no sensing at all. The nanometer value beside each fraction is a statistical rms: the root of the mean-square
change of the wavefront from the design, expected over the drift's distribution and taken over the rays of all five
field points, each field's piston removed, the reference the harvest's chief ray. It is an expectation, not one map, so
no peak to valley goes with it. The WEM is the same residual wavefront per unit of gauge noise, a number
free of any assumed noise level, which is why it heads the comparison.

The WEM table splits the wavefront into tilt and non-tilt. The Python harvest carries no pupil-coordinate counts, so the
split is the projection: over each field's pupil the runner fits a piston and two tilts to every column of the Jacobian
(the report's `tilt split` line says so), the fitted part is the tilt column and the rest the non-tilt one, and the
squares of the two add to the square of the full one. The prior drift of %pin:ch05_prior_nm% nm is
%pin:ch05_prior_tilt_nm% nm of tilt and %pin:ch05_prior_ntilt_nm% nm of everything else. Tilt is image motion, which
pointing control removes, so a layout is judged on the non-tilt columns. The floor column is the share of the non-tilt
prior that no gauge accuracy removes, because the sensors cannot see the motions that make it: %pin:ch05_floor_met% for
the truss alone and %pin:ch05_floor_edgemet% with the edge sensors added. With both sets, the full WEM of
%pin:ch05_asbuilt_emet% is %pin:ch05_wem_tilt_edgemet% of tilt and %pin:ch05_asbuilt_emet_nt% of non-tilt, so most of
what is left after edge sensors and truss together is tilt.

Step [4] is the layout search: one launcher pattern per segment shape class (%pin:ch05_nclass% classes here, the center
hexagon with %pin:ch05_class1_members% member and the wedge with %pin:ch05_class2_members%), on the metrology-only,
non-tilt merit (the truss has to stand without the edge sensors). It scored %pin:ch05_n_eval% evaluations of
%pin:ch05_n_layouts% candidate layouts, and %pin:ch05_feasible_pct% percent of the evaluations were layouts that kept the
launchers %pin:ch05_minsep_rule_mm% mm apart. Step [4b] compares the as-built truss, the optimized one, and a hand-placed layout
of launcher pairs at each class's corners. The optimizer takes the metrology-only non-tilt WEM from
%pin:ch05_asbuilt_met_nt% to %pin:ch05_optimized_met_nt% (the full WEM from %pin:ch05_asbuilt_met% to
%pin:ch05_optimized_met%), and with the edge sensors from %pin:ch05_asbuilt_emet_nt% to %pin:ch05_optimized_emet_nt%
(full: %pin:ch05_asbuilt_emet% to %pin:ch05_optimized_emet%).

The runner draws no figures. These three are drawn here from the decks it wrote and the arrays it returned.

![](media/ch05_met_layout.png)

**FIGURE 16** The truss in plan view, from the decks the runner wrote: horizontal axis x and vertical axis y, in meters,
seen from behind the primary (the positive z side) looking toward the secondary. Each dot is a launcher, colored by
segment, and the numbers 1 to 7 mark the segments (1 is the center one). Gray lines run from each launcher to its
fiducial; the crosses are the six fiducials on the secondary's rim and the black triangles the six aft launchers on the
fold, both near the center at this scale. Left, the as-built truss. Right, the optimized truss: filled dots are the
optimized launchers, open circles the as-built ones. The optimized launchers of the outer segments sit in clusters
along the outer rim.

![](media/ch05_met_metric.png)

**FIGURE 17** The wavefront left after control, as a fraction of the drift with no sensing (unitless), for the as-built
truss: none, edge sensors only, the truss only, both, and both with the optimized truss. The bars read
%pin:ch05_frac_edge%, %pin:ch05_frac_met%, %pin:ch05_frac_edgemet% and %pin:ch05_frac_opt%. The edge sensors alone leave
the most; the truss does most of the work, and the edge sensors add a little to it.

![](media/ch05_met_wem.png)

**FIGURE 18** The non-tilt WEM (per unit gauge noise, unitless) of the three layouts of step [4b], for the truss alone
(orange) and the truss with the edge sensors (green). The optimized layout takes the truss alone from
%pin:ch05_asbuilt_met_nt% to %pin:ch05_optimized_met_nt%, and the hand-placed corner pairs reach %pin:ch05_corner_met_nt%.

What the Python runner does not do that the MATLAB section shows: the runner's figures (the three-dimensional scene and
the metric charts), the trace-parity lines of steps [0] and [1], and the options `visible` and `verbose`. The MATLAB
manual's Section 5 is the reference for them.

### Checking the assistant's work

Two things to check, both in the report.

The search's answer has to be a layout the hardware can build. The corner-pairs row of [4b] is close to the optimizer's
score (%pin:ch05_corner_met_nt% against %pin:ch05_optimized_met_nt% on the metrology-only non-tilt WEM), but its last
column is the closest separation of two launchers, %pin:ch05_corner_minsep_mm% mm, and the rule is
%pin:ch05_minsep_rule_mm% mm. The optimizer searches only layouts that keep the rule (`min_sep`). A score next to a
layout that cannot be built is not a result.

The statistics have to agree. Step [5] draws %pin:ch05_mc_draws% drifts from the prior, each with a noisy reading of
the edge sensors and the optimized truss, corrects each by its estimate, and measures the wavefront left:
%pin:ch05_mc_nm% nm, the root mean square over the draws and over the rays of the five field points, against the
%pin:ch05_mc_analytic_nm% nm the covariance gives for the same statistical rms. The draws are seeded numpy draws, not
MATLAB's, so the Monte-Carlo number is this run's own (MATLAB's record has %pin:ch05_mc_record_nm% nm against
%pin:ch05_mc_record_analytic%); what does not depend on the draws is the analytic one.

The second check is MATLAB's record of the same stage at the same size (`s5_ref.mat` and `s5_report.txt` in
`app/pymacos/tests/design/ref/chain/`). The decks and the Jacobian are the same, and the quantities of the next listing
are compared as the largest difference over the largest element of MATLAB's array, held to the bound given in each
row's pin (the bounds are ten times the worst difference measured in the run that wrote this page, rounded up to one
digit; the last row is the four residuals of step [3]):

<!-- transcript: ch05_cmp -->

The edge-sensor matrix is equal to MATLAB's. The matrices of the optimized truss and the numbers built only on it agree
to far more digits than those of the as-built truss, for one reason: the Python runner offsets a segment's boundary by
`edge_off` with numpy, in round joins, where MATLAB uses `polybuffer`, so the as-built launchers are not MATLAB's (they
differ by at most 2e-7 m on five segments and 7.2e-5 m on two, the runners' README says) and `dldx` carries that
difference. The search's winner, by contrast, is MATLAB's, to the printed line: the two classes' launcher angles in the
report are the record's, and so are the number of candidate layouts, %pin:ch05_cmp_n_layouts%, and of evaluations,
%pin:ch05_cmp_n_eval%. The gains and the products built on them (`dxde`, `dxdl`, `dwde`, `dwdl`) differ from MATLAB's
by a few parts in a million of their largest elements, because the gain is a solve with a condition number of about
3e6, and numpy's solve is not MATLAB's in the last bits.

### What to ask next

- *"Hold the layout from a saved preset and just score it."* -- `run_met(..., layout="preset", preset=<deck.in>,
  opt_in=<deck.in>)` scores a truss that is already in a deck, in seconds, and `opt_preset=<file>` holds a saved layout
  as the winner. Not run here.
- *"Optimize with the edge sensors in the merit."* -- `optimize_with_edge=True`. Not run here.
- *"Split the tilt the way MATLAB does when the pupil counts differ."* -- `tilt_split="matlab_fallback"` forces
  MATLAB's piston-only split, and `"projection"` the one used here. Not run here.
- *"Does the linear model match the engine?"* -- Section 6.
