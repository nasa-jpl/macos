# mmacos manual -- open questions and findings for Dave (TO, from 2026-10-23)

The report on Dave's return gathers this list (BRIEF_to_mmacos_manual.md, Report).

## Defaults taken so the work could start (overturn in one line)
1. **The thread's telescope = e2e** (`templates/80_end_to_end/e2e`, the 4 m f/18 folded Korsch TMA, all
   seven stages).  The brief first described it as "the 3 m f/20 TMA", which is e2e2 (design stages
   only); CC corrected the brief 2026-10-23.  e2e2 is chapter 1's pointer to the improved design flow.
2. **The forty uncalled helpers** are documented in one table (Part II), not deleted.

## Findings met while writing (no library change made; PLAN_CONSOLIDATION 1.2 if Dave wants them fixed)
- **ch. 1: the e2e template's committed stage-1 outputs are stale.**  A fresh run of the unchanged
  `s1_telescope.m` gives conics K = [-0.98972 -1.51153 -0.97231] (committed report: -0.98946 -1.50791
  -0.98712), worst +-1' WFE 0.0138 waves (committed 0.0158), M1 hole r 0.232 m (committed 0.095 m --
  the `hole_min_r_m` floor in `e2e_params.m` postdates the committed report).  The manual prints the
  live run; the template's `s1_report.txt` / `.in` / `.mat` / PNGs are from August.  Regenerating the
  committed template outputs is Dave's call (stages 2-7 consume them).
- **ch. 1: `design_report`'s "EFL" is the local plate scale at the biased field point** (chief-ray
  image displacement per field angle, +-0.1' about the 2' bias): 72.32 m, vs the engine's SYSPROP EFL
  72.14 m on the emitted deck.  Both are right for what they measure; the report's label could say
  "plate-scale EFL at the field point".

- **ch. 2: `templates/30_instruments/coro_walkthrough` no longer shows a coronagraph** (Rx_Coro_FPM.in,
  model 1024, run unchanged 2026-10-23).  The radial-contrast curve with the coronagraph is the no-mask
  curve's ring structure scaled down uniformly (~5e-8 at 0 lambda/D, dark-zone mean 1.49e-09); the
  FPM-plane panel is at the floor everywhere and the Lyot pupil is a filled disk, not the edge ring the
  README describes.  That is the signature of a focal mask covering the whole computed field (leakage
  ~1e-4 in amplitude), not of a dark hole.  Its figures are gitignored, so no committed picture shows
  what it drew before -- a producer that rotted silently, or a scaled deck that never worked; not
  diagnosed (no library change from this brief).  Round 2 (2026-10-28): chapter 2's coronagraph is now
  the CTB behind the thread's telescope (PLAN 1.2 (xxx), case C); neither demo is in the chapter.
- **ch. 2: `coro_planet_demo`'s planet page no longer shows a planet** (defaults, model 512, run unchanged
  2026-10-23).  Asked for a planet at sky-angle cosines [+2e-5 +2e-5], the engine puts the planet's
  chief ray at x = -2.0e-5, y = +2.0e-5; "planet light, by itself" is a shifted, clipped speckle
  field filling one corner of the composite, not a PSF (RMS spot 197x the star's; peak at the grid edge,
  [-21 -43] px, centroid [+9.9 -9.9] px); the planet peak equals the star-residual peak to the digit
  (2.13e+03), and the composite grid is 91x91 where the help text's default `npix` is 64.  The
  surfaces page (pupil, FPM, Lyot edge ring, suppressed star) is sound; chapter 2 printed it in round 1.
  The demo was pushed working (memory: the planet-injection redo); not diagnosed.  The index's T3
  coronagraph entry still names `coro_walkthrough` (above).
- **ch. 2: ImageDemo.in declares no BaseUnits**, so the engine's metre conversions use CBM = 1 and
  `first_order_properties().dpup_m` reads 380 (the deck's millimetres).  The camera template
  (PLAN_MMACOS_MANUAL, the ImageDemo note) should declare `BaseUnits= mm`.
- **ch. 3: the live pie clips 0 gap rays; the committed template run clipped 376.**  Live (s3 unchanged,
  on the live s2): 12128 source rays, 11950 pass bare and 11950 with apertures, first-fail element 1
  (the center segment's hole); committed `e2e_pie_seg_report.txt`: 12520 source rays, 12474 bare,
  12098 with apertures (376 clip), first-fail element 18.  The live footprint figure shows the gaps
  empty and every footprint inside its polygon, so the zero is no ray reaching a gap, not a missing
  aperture; why the source grid changed (12520 -> 12128; the parent 1305 -> 1185 rays) is not
  diagnosed -- the stale stage-1 outputs (above; the hole 0.095 -> 0.232 m) are the first suspect.
  Stages 4-7's committed products were built on the 376-clip deck.
- **ch. 5: e2e's committed `s5_report.txt` did not come from the committed `s5_met.m`** (PLAN_CONSOLIDATION
  1.2 (ggg)).  It says "layout held from preset (no search)" (run_met's `opt_preset`); the script passes
  none and run_met defaults to `optimize = true`.  The live search: center-hexagon class angles
  [170 190 50 70 -70 -50] deg vs the preset's [170 190 70 90 -90 -70] (wedges identical); optimized
  WEM MET-only 3.877 vs 3.707, edge+MET 1.782 vs 1.755.  The manual prints the live search, run on a
  copy of `s5_met.m` with its preset-library promotion cut (presets md5-identical before and after).
- **ch. 5: `e2e_pie_met_metric.png` drops a bar and `e2e_pie_met*_layout.png` mislabels an axis.**  The
  metric chart's log axis bottoms near 0.09, so the "edge+MET opt" bar (about 0.04 of prior by the WEM ratio; the chart does not print it) does not show; the
  hub-plane inset of the layout figures is labeled mm but plots metres (fiducials at r = 0.196).  The
  manual prints the layouts (the caption says the units) and leaves the metric chart out.  PLAN_CONSOLIDATION
  1.2 (hhh), (iii); the label is hard-coded at src/+macos/+design/met_view.m:199-200.
- **ch. 6: `run_compare`'s engine-vs-linear gate mixes two OPD references** (PLAN_CONSOLIDATION 1.2 (kkk)).
  The engine's OPD default is 'chief' since 2026-10-10; `run_sensitivities` harvests at 'mean'; the
  compare's engine truth takes the default.  Live worst w rel 0.945 / 0.990 / 0.987 (x / z / grid) vs the
  committed August 2.6e-3 / 1.8e-3 / 0.29.  Measured (ch06c): Seg 1 Tz +100 nm, engine 'chief' 188.9 nm
  rms (178.4 nm piston), 'mean' 61.98, the linear column 61.98.  Which reference the harvest uses is
  Dave's ruling.
  **RESOLVED.**  The harvest uses 'chief' and records it; `run_compare` reads the record (1.2 (kkk),
  A.1).  The simulator, `run_met` and `s7_simulate` remove piston over each field's pupil (1.2 (www),
  Dave 2026-10-27: piston removal is essential in an imager analysis), so a chief and a mean harvest
  give the same control, prior and simulation; the e2e s5-s7 rerun on the chief harvest reproduces
  the committed ch05 and ch06 pins exactly.  Chapter 6 tells the one-reference story.
- **ch. 7: `run_budget`'s per-group chart (`<name>_budget.png`) leaves out the rows that make its total.**
  It bars the alignment groups only; the actuator and sensing rows (2.595 + 1.281 + 1.251 + 0.092 nm of
  the 3.156 nm in its title) are not in it, and the controlled groups' bars are projection residuals
  (1e-9 .. 1e-12 nm, numerical zeros) drawn as results.  The manual prints it with a caption that says
  both.  No fix.
- **Part II: `tma_unobscured`'s closing design report reads NaN on every field ring** (step [6], after
  `add_pupil`; run unchanged 2026-10-23, the finder then the demo), while the template's own field ladder
  ([3]) is diffraction-limited to the 1' ring (0.032 waves, tilt removed).  `freeform_unobscured`'s report,
  same path, gives numbers.  Not diagnosed; the page prints the steps before [6] and says so.
- **Part II: `e2e6m`'s stage 1 no longer reproduces its page** (found 2026-11-29, branch
  `mr_merge_freeform_confocal`).  The page's listing is the run of 2026-10-30: 0.0702 waves worst over the
  0.35' field, f/11.76, detector tilt 0.835 deg.  Since the design layer reads the wavefront on the exit
  pupil's sphere (32deea49, 7f0884c9, e56faf0e), the stage's staged solve of three mirrors at once from the
  spheres ends at 5.33 waves, f/169.5 and a detector tilt of 81.7 deg; the same stage on the branch's base
  (9f77de6f) still prints the page's numbers.  The page is left as committed; a regeneration is refused by
  the listing gate.  Round 1's committed deck is sound but out of band: read on the exit pupil it is 0.007
  waves at the center and 0.044 rms / 0.18 PV at the worst point of the field, at f/25.6.  (An earlier
  version of this entry gave 0.015 and 0.059 / 0.30: those were a rebuilt copy, not the committed deck.)
  **DONE 2026-11-29: the telescope is redone as round 3, `e2e6m_r3`, with a page of its own after
  `e2e6m_r2`** (fold tied, each mirror alone, one polish; a new layout; f/16.66, 0.0003 waves, round 1's
  later stages rerun on it).  **Ruled 2026-11-30 (Dave: the manual is an efficient, easy-to-understand
  exposition of the example, the shape left to CCL):** the round-1 page is removed, since its stage no
  longer runs; the `e2e6m_r3` page is the example's one page (the flow, the telescope stage run live, and
  the table of every later stage, read from the template's reports) and comes before round 2's.  Round 1's
  folder keeps the stage runners and has no page.  Open: round 2's page still stands on round 1's
  telescope (moving it is a rerun of that round).
- **Part I: the thread's telescope (`e2e` stage 1) has moved a little on the same branch; chapters 1 to 8
  need a re-pin when it merges** (found 2026-11-29: `regen ch01_telescope` refused, nothing written).  The
  design is sound and slightly different: focal length 71.98 m against the pinned 72.14 (f/17.995 against
  f/18.035; the request is 72.00), M3's conic -0.821 against -0.972, center 0.001 waves against 0.005, the
  2' ring 0.067 against 0.069, detector tilt 1.10 deg against 0.002.  Every later chapter consumes this
  stage's deck, so the whole thread reruns.  Not done.
  **Corrected 2026-11-30: "sound and slightly different" held for stage 1 only.**  The whole thread was rerun
  on the branch (nine drivers, all completed) and NOT pinned: stage 2 ended at 0.28 waves over the +-2' field
  against the pinned 0.023.  Cause: `zern_jacobian_solve` still minimised the focal-plane reading and undid
  the pupil-merit solve before it.  With the solver on the pupil (fixed the same day) stage 2 is back under
  the script's diffraction-limit bar but weaker than the pinned design: on one scorer (exit pupil, tilt
  removed, 5x5 over +-2') 0.010 waves at the center and 0.089 at the worst corner, against 0.003 and 0.042
  for the deck the main tree makes, which reproduces these chapters' pins exactly.  The loss is field
  curvature.  Part I stays as pinned until the stage-2 recipe is settled on the pupil merit; the pins
  describe what the main tree produces, not what this branch produces.
  Same day, the stage-2 script was changed (it scored before its last step moved the detector, and the
  solver's damping held back the field corrector): the deck is now 0.034 at the center and 0.037 at the
  worst corner, and the script's reported figure is the deck's.  Better at the corner than the pinned
  design, weaker at the center.
  **RE-PINNED 2026-11-30 on that design** (nine drivers, `--repin`, the listings read before the commit).
  What a reader of Part I now sees against the pins of 2026-11-18: the instrument's rings nearly equal
  (0.028 to 0.037 waves, the center 0.034 where it was 0.007); the adopted field center 2.8' off axis
  (0.26'); distortion 56 um rms (208); the coronagraph behind it at 0.050 waves at its detector (0.010);
  the loop chapters unchanged to three digits (corrected 11.82 nm, Strehl 0.978).  Chapter 6's grid-poke
  linearity figure moved from 0.26 to 0.69 and is not explained beyond what the page already says.
  Open: the field center is weaker than `mr_merge`'s design; a different relay recipe, as round 3 was
  for the 6 m telescope, is the next step, and a re-pin follows it.  Chapter 8e still reads the
  library's committed stage 9 to 11 products, which stand on the older telescope.
- **Part II: `tma_onaxis`'s README table predates the engine it runs on** (1' bias: 0.0074 waves in the README,
  0.0059 live; the whole sweep lower by about a fifth, same shape).  The page prints the live sweep.
  **RESOLVED 2026-10-26 (Dave: the live numbers are the ones to show):** the README's table carries the live
  run's numbers (resources 5fea686).
- **Part II: `offset_imager()` with its defaults does not reproduce the rodgers3 ladder of record past S1.**
  Run unchanged 2026-10-23 (9841 s): S1 37.8 / 25.8 / 9.2 nm (map max / avg / std), exactly the record's
  (`challenges/rodgers3/t3/r3t_REPORT.md`); then S2 40824.4 (record 303585.5), S3 41849.9 (252.0), S4 28907.4
  (113.6), S5 12415.1 (118.2).  The record is `run_t3`: the exit beam pinned to [0 0 -1] at 0.1 deg and 30
  Gauss-Newton iterations a stage, against the defaults' report-only exit and 12.  The two part at S2 already
  (a focal-plane refit alone), so those differences are not shown to be the cause.  Not diagnosed; the README
  presents `offset_imager()` as "the five-stage ladder (rodgers3 instance)".  The page prints today's run.
- **Part II: `tg_psi_dm96_oap`'s layout figure (`<tag>_vlayout.png`) mislabels its colors.**  Its title reads
  "reference arm red, test arm (DM) blue, camera leg green"; the lens rig's figure (run 2026-10-23, bench stages)
  draws both arms red.  The figure-producers-rot class; the page's caption says so.
- **Part II: `e2e6m`'s telescope stage no longer reproduces its committed report.**  (Closed 2026-11-30 by
  the entry above: the page is removed and the telescope redone in `e2e6m_r3`.)  Run unchanged on a copy
  2026-10-23 (layout search, s1_telescope, s2_segmentation; 1095 s): the same all-sphere layout and S0 (0.8594
  waves), then S1 inner 0.3512 (committed 0.0200), S2 worst 0.0702 (0.0355), dense 7x7 raw max 0.1059 [FAIL]
  (0.0502 [PASS]), EFL 70.579 m f/11.76 (152.327 m f/25.39).  The template's files are unchanged since
  2026-08-25 (a9787a9); the library under them is not.  Not traced.  The same shape as offset_imager's (lll):
  the first stage reproduces, the next departs.
- **Tools appendix: `design_layer_api/example_sensitivities_from_rx.m` ends in `exit(0)`** (line 49), and its README
  says all four examples do; the library's own rule is no `exit` in an example (a batch wrapper supplies it).
  `example_telescope_design.m`, the one the page runs, does not.  One line to remove, yours to allow.
  **The two rules conflict, and that is the likely origin:** `app/mmacos/CLAUDE.md` ("`clear mmacos` hangs
  `matlab -batch` ... and so does implicit exit") says to end every batch script with `exit(0)`, because a
  batch MATLAB that has loaded the mex can hang at an implicit exit; your rule puts the exit in the
  `-batch` command instead, never in the example.  Section 11 (was 10) follows your rule.  Which one the library's
  record should state is yours.
- **Part II: refusals today** (pages print them): `zwfs_run` / `pdi_run` bare call (coat_oap 'protectedAl' on the
  lens rig, zwfs_run.m:195, (nnn); **FIXED 2026-10-26, resources 14cafc8: the default follows the rig, a coat on the lens rig warns; both pages print the bare run**); `e2e2` s1 conic-fixture gate (seidel_seed re-targeted 2026-10-03,
  the template's gate not, (ppp)); `rc_offaxis` final clipping assert (M2 cuts a foreign beam, (rrr)).
  **(rrr) RULED 2026-10-26 (Dave): rc_offaxis RETIRED behind rc_unobscured** (resources c143aa1: the template
  and its index row removed; its Part II page dropped, so the catalog has 34 pages; the refusal stays recorded
  here: M2 clearance -0.01573 m, 11 rays obstructed).
  `tg_psi_dm` / `tg_psi_dm_v2`'s registration gates (intensity zero after load_rx with POLARIZATION in
  force, (ooo)) pass since the engine fix macos c6c83d55 (CCL, 2026-10-24); their pages print the runs.

- **Ch. 5: the tilt columns read zero because the runner's tilt split fell back.**  **RESOLVED 2026-12-25.**
  `run_met` took each field's pixel coordinates from the nominal map's finite pixels, which are the whole
  canvas (the map reads 0, not NaN, where no ray lands), so the count never matched the Jacobian's rows and
  every real harvest fell back to piston only: the tilt columns read zero and the non-tilt columns, the
  layout optimizer's merit among them, included the tilt.  The split now takes its pixels from the harvest's
  valid-ray mask (`per_field_indx`).  Chapters 4 to 7 were rerun on that runner.  Chapter 5: the prior splits
  0.1077 nm tilt / 0.1887 nm non-tilt (it read < 1e-12 / 0.2173); as-built MET-only WEM 15.321 = 7.755 tilt
  and 13.214 non-tilt; the non-tilt floor with edge sensors and truss 0.0926 -> 0.0001 of the prior; the
  search, now on a merit without tilt, lands on the same launcher angles, and its engine check reads
  0.003433 nm (it read 0.0204 with the tilt in).  Chapters 4, 6 and 7: no pinned number moved with this
  repair.  Before
  2026-12-24 the chapter's text said the focal plane tracked the image, which holds for the detector's own
  motions only.
- **Ch. 6: the comparison's two sides read two reference spheres.**  **RESOLVED 2026-12-25.**  `run_compare`
  and `run_simulator` read the engine's wavefront on the element before the focal plane as the file holds
  it; the model's columns were taken on the sphere the finder (FEX) places for the center field.  Both
  runners now re-issue the stop and call the finder after each load, as the harvest did
  (`design/runners/harvest_exit_pupil.m`), and print the check.  On the thread, the engine's baseline map
  less the harvest's nominal map read 40.93 nm rms, 159.6 nm peak to valley on the file's sphere (mean
  removed, 11950 rays, both prescriptions) and reads 0 on the finder's.  The comparison is of changes, so
  the chapter's figures moved little: worst figure-mode w 6.12e-04 -> 6.24e-04, scenario A at 400 s
  0.8971 -> 0.8973 nm, the image's peak 5.82e+03 -> 5.73e+03, and the broadband Strehl ratio 1.0145 ->
  0.9800 (A) and 0.9852 -> 0.9743 (B); it no longer reads above 1.
- **Ch. 6 and 7: no peak to valley beside the single-map rms values.**  **RESOLVED 2026-12-25.**  The
  simulator prints a peak to valley beside each rms of a wavefront map (its table, its control lines, its
  final line and its frames), and the OPD-reference listing prints one for each map.  Chapter 7's numbers
  are statistical rms values and take none.
- **The stored metrology reports of two other examples predate the tilt-split repair.**
  **HALF RESOLVED 2026-12-25.**  `templates/20_segmentation/zemax_cassegrain`: both reports
  (`zc_hex1_met_report.txt`, `..._optimize.txt`) are regenerated on the repaired runner.  Every
  full-wavefront number reproduced, the search landed on the same launcher angles, and the tilt columns
  now carry tilt (as-built, per unit gauge noise: 1.025 tilt and 1.642 other for MET only).
  **Open:** `templates/80_end_to_end/e2e6m_r2/r3_met_report.txt`.  It cannot be regenerated alone: its
  sensitivities harvest is not stored (269 MB), and a harvest made today on the current library is not the
  stored one of 2026-08-26 (170235 rows against 170286; the grid channel's largest singular value
  1.424e+03 against 1.148e+03).  On today's harvest the metrology stage's full-wavefront numbers move in
  the fourth digit (edge + MET 0.864 -> 0.863) and its launcher angles stay; but the example's later
  stages, its records and its deck were made from the August harvest, so a new R3 report alone would
  disagree with them.  Decided 2026-12-25: the reports stay, and the example's README says they were made
  from the August harvest.  Open, as a change of its own: rerun the whole of round 2 on the current
  library.

## Questions
- Authorship / acknowledgment block in the front matter: copied from the MACOS manual as a placeholder.
- **The thread's error budget (ch. 7):** e2e has no budget stage, and its group table (an allowed sigma per
  error line, the control set, the sensing and actuator noise) is a design choice, so chapter 7 runs the
  library's e5hex1 budget (the same seven-segment class) and says how `run_budget` takes the thread's
  `s4_sens.mat`.  Do you want an e2e budget spec authored (and by whom), so chapter 7 joins the thread?
- **Part II, the READMEs the 15 un-README'd design templates lack:** the manual keeps their generated text in
  `docs/mmacos-manual/part2/<name>.md` (from the entry script's header and its run); writing them into the
  templates themselves is a library change -- yours to allow.  **RULED 2026-10-26 (Dave: "write them"):**
  promoted into the 14 templates (rc_offaxis retired; resources 5fea686), each README saying it was generated
  from the entry script's header and the manual's run; the pages read them like the other 20, and
  `docs/mmacos-manual/part2/` is gone.
- **Ch. 8, the coronagraph on the telescope (round 2 D, 2026-10-28):** chapter 8 runs the CTB's analyses on the
  bench's own diffraction model (its point source, the committed `ctb_dcr.in` / `ctb_dm.in`).  Running them on
  the telescope with the case-C CTB behind it (chapter 2) needs a diffraction model of the coupled train --
  the reference/return quartets of `ctb_prop_layout` regenerated behind the e2e exit beam -- which is new
  generator work, and it waits on PLAN 1.2 (zzz) (the generator's reference spheres no longer reproduce the
  committed decks).  Do you want it, and before or after the fold?  **RULED 2026-10-28 (Dave): AFTER the fold.**
  Until then the manual refers to the CTB bench example (`bench_ctb`).
  **DONE 2026-10-31 (CCL):** the coupled model is e2e stage 9 (PLAN_CONSOLIDATION 3a); Section 8's last part,
  "The coronagraph on the telescope" (driver ch08e, FIGURES 28-30), reads the products of stages 9-11 (the stages
  cost about eight hours; the driver says how to refresh the page).  Part II's figures are now 31-61.
- **Ch. 8, focal-plane sensing:** the EFC loop reads the complex field from the engine (perfect sensing).
  Pairwise probing (estimating the field from probe-pair images) is not in the library; chapter 8 says so
  and points to the DM-surface gauges instead.  Do you want the estimator built (a library change), and
  should chapter 8 then run EFC on estimated fields?  **RULED 2026-10-28 (Dave): YES**, a new beat: on the CTB
  first, then the fold, then the coupled model, then pairwise probing on the coupled system.
  **CTB leg DONE 2026-10-28 (TO):** `ctb_probe_estimate` and `ctb_efc('sensing', ...)`; Section 8 runs EFC on
  estimated fields (driver ch08d, FIGURES 24-27).  The fold, the coupled model and pairwise on it follow.
  **Fold, coupled model and pairwise on it DONE 2026-10-30 (CCL):** stages 8-11; stage 11's recompute-and-restart
  cycles reach 1e-8 on probe estimates (5 cycles) and on perfect sensing (4).  The estimate at the fifth fresh
  matrix was 17 % off: CAUSE FOUND 2026-10-31 (the bilinear grid-DM surface kinks rays at cell edges; macos
  a3b6a00b adds `GridSrfOrder= 3`, a C1 bicubic; the same state then estimates to 0.3 %).  Open: the stage
  records re-measured at order 3 (Dave's call).
