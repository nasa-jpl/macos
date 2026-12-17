# e2e6m_r3 — the 6 m unobscured coronagraph example: the telescope, and every later stage on it

The 6 m end-to-end example designs an unobscured 6 m visible telescope,
segments its primary, hangs an imager and an APLC coronagraph off it,
harvests the linear-model sensitivities, and plays a random time series
through the engine. Its three hard numbers are 500 nm, a telescope focal
ratio of f/12 to 20, and an 8 m launch shroud.

This folder is where the example runs. `s1r_telescope` designs the
telescope. `s1r_later_stages` runs every later stage on it with the
stage runners in [`../e2e6m`](../e2e6m) (round 1) and prints each number
beside round 1's. The knobs are in `e2e6m_r3_params.m`, which wraps
round 1's parameters, so one file reaches every stage.

The telescope is three tilted spheres that carry freeform departures,
and it is solved in three steps. M3's fold is tied to the value that
leaves no astigmatism linear in field; that value follows from the
radii, the spacings and the other two folds alone. Each mirror is then
figured alone for a sharp image on axis. One polish over the field
finishes it. The departures add no optical power, so the focal ratio is
the first order of the base spheres, and the layout search can steer it
into the band.

## Result (run of 2026-11-29)

RMS wavefront error at 500 nm on the exit pupil's reference sphere,
piston and tilt fitted out.

| Gate | Round 1 (committed) | Round 3 |
|---|---|---|
| Focal ratio, band f/12–20 | f/25.39, **fail** | f/16.66, pass |
| Worst over the ±0.35′ field | 0.0473 waves | 0.0003 waves |
| Shroud, gate 8 m | 7.450 m | 7.324 m |
| Bodies clear of every beam | 4 of 4 | 4 of 4 |
| Detector clear at its real size | not checked | 0.127 m (floor 0.050 m) |
| Saved deck on reload | 1185 of 1185 rays | 1185 of 1185 rays |

Other facts of the round-3 telescope: focal length 99.96 m; detector
tilt 0.000° to the chief ray; focus sag ±0.1 µm over the field; angle of
incidence spread 8.8° / 9.8° / 2.6° (preference under 15°); largest
departure coefficients 0.69 / 0.064 / 0.0018 mm on zone radii of 3.16 /
0.28 / 0.053 m; train 17.38 m.

Round 1's 0.0473 waves was read at the focal plane, where the engine's
path differences are not the wavefront. Read on the exit pupil, round
1's committed deck is 0.007 waves at the center and 0.044 rms / 0.18 PV
at its worst field point: a sound telescope at the wrong focal ratio.

## The later stages

`s1r_later_stages` runs round 1's own runners on this
telescope and puts round 1's committed numbers beside the new ones
(`s1r_later_stages.txt`).

| Stage | Quantity | Round 1 | Round 3 |
|---|---|---|---|
| S2 segmentation | rays through the bare segments / the apertures | 985 / 983 | 985 / 983 |
| S2 | one-segment poke gate | pass | pass |
| S3 back end | focal ratio fed in, collimated pupil | f/25.39, 47.3 mm | f/16.66, 47.3 mm |
| S3 | rays through the full train | 983 of 985 | 983 of 985 |
| S3 | shroud, full train | 7.451 m | 7.332 m |
| S3 coronagraph | dark-zone mean, monolithic primary | 3.64e-10 | 9.48e-12 |
| S3 coronagraph | dark-zone mean, segmented primary | 8.70e-07 | 8.33e-07 |
| S3c imager | RMS wavefront error, Strehl | 0.0042 waves, 0.9993 | 0.0006 waves, 1.0000 |
| S4 sensitivities | condition of the segment Jacobian | 2.16e+06 | 2.11e+06 |
| S5 time series | engine against the linear model, controlled DOFs | 0.0061 | 0.0061 |
| S5 | contrast at the end, uncorrected / corrected | 2.08e-06 / 1.99e-06 | 2.04e-06 / 1.92e-06 |
| S3b apodizer ladder | worst rung against its 3× bar | 39.96× (fail) | 37.79× (fail) |

Every gate that passed in round 1 passes here, and the two that failed
there fail here the same way (the time series' check over all six
degrees of freedom, and the apodizer ladder's 3× bar): both are
round 1's own recorded outcomes, not the telescope's. What moved most is
the monolithic dark zone, 38 times deeper, because round 1's telescope
wavefront was its floor. The segmented dark zone is set by the gaps and
barely moves.

Two defects in round 1's runners had to be mended before they would run
here. `s3_backend.m` declared a local function twice, a parse error.
`s5_timeseries.m` took its rows from the nonzero pixels of the nominal
wavefront map, which drops a valid pixel that reads exactly zero; this
telescope is good enough to have six. It now reads the sensitivity
harvest's own valid-ray mask, which is the same set of pixels wherever
the old test passed, so no round-1 number moves.

## Why a round 3

Round 1 solved the three mirrors at once from base spheres. That solve
spent optical power, so the focal ratio was an outcome, and the design
of record came out at f/25.4 against the band. On the current library
round 1's telescope stage no longer converges; its later-stage runners
are sound and are the ones used here.

| | Round 1 | Round 3 |
|---|---|---|
| Solve | three mirrors at once, from spheres, in three field stages | fold tied, each mirror figured alone, one polish over the field |
| Folds M1 / M2 / M3 | −5.6° / 5.9° / 8.0°, all three swept | −5.6° / 5.7° swept, M3 tied at 5.75° |
| M3 radius, M2→M3 | 2.0 m, 14.0 m | 4.0 m, 14.5 m |
| Focal ratio | an outcome of the solve | the base spheres' first order |
| Collimator after the telescope | 1.200 m | 0.788 m, so the collimated pupil stays 47.3 mm |

The tied fold is the one that leaves no astigmatism linear in field. It
follows from the radii, the spacings and the other two folds alone
(`design/src/linear_astig_fold.m`), so the layout search ties it for
every candidate at no cost, and the engine confirms it
(`confocal_fold`). Round 1's layout carried 1.24 waves of that
astigmatism over its field.

## Running it

After `run('<path-to>/macos/app/mmacos/mmacos_setup.m')`, from this
directory:

    s1r_layout_search();     % the layout pick, about 15 minutes
    s1r_telescope();         % the telescope, about 4 minutes
    s1r_later_stages();      % round 1's later stages on it, about 45 minutes

The later stages run the coronagraph at model 1024: allow 16 GB for the
whole run in one session, or give the apodizer ladder a session of its
own (`s1r_later_stages('stages',{'s3b_apodizer'})`), which is how the
committed reports were made.

| File | What it is |
|---|---|
| `e2e6m_r3_params.m` | round 1's parameters with the new layout and the collimator |
| `s1r_layout_search.m` | two-stage search: base spheres for what they can be trusted with, then the survivors figured and every body judged |
| `s1r_telescope.m` | the telescope stage; writes `s1_telescope.in`, `s1_run.mat` and the reports under round 1's names |
| `s1r_later_stages.m` | round 1's S2 to S5 pointed at this directory, and the comparison |

## Not done

- Round 2 ([`../e2e6m_r2`](../e2e6m_r2)) still stands on round 1's
  telescope. Moving it here is a rerun of that whole round.
- Round 1's layout renders (`s3_train_fig`) are not redrawn for this
  telescope.
