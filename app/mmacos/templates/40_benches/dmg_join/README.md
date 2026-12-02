# dmg_join: a DM-gauge bench with a joined reference beam, from one parameter sheet

A deformable mirror met at an angle is imaged on a camera, and a second beam (a local oscillator, or any reference)
joins the first at a combiner and shares the relay and the camera from there on. The whole bench follows from one
sheet of parameters: change the DM's size or actuator count, its angle of incidence, an f-number or the camera's
sampling, and one line rebuilds the bench, checks it through the engine, and reads the DM.

```
source -> collimator -> fold -> DM (the stop) -> combiner -> | join -> objective -> focus -> field lens -> camera
                     reference source -> collimator ---------^
```

## How to run it yourself

```matlab
run('<path-to>/macos/app/mmacos/mmacos_setup.m');
cd('<path-to>/macos/app/mmacos/templates/40_benches/dmg_join');
R = dmgj_run();                                             % the default bench: about 25 s at model size 512
R = dmgj_run('name', 'small', 'dm.nact', 32, 'dm.pitch', 0.4, 'aoi_deg', 10, 'src.fno', 20, 'relay.fno', 30, 'cam.ppa', 12);
R = dmgj_run('stages', 'build', 'dm.nact', 96);            % the layout and its first-order table only: no engine
```

Headless, under a memory cap: `./dmgj_batch.sh NAME "'dm.nact',32,'dm.pitch',0.4"`.

Everything is written to `runs/NAME/`: the two prescriptions (`NAME_test.in`, `NAME_ref.in`), the DM's grid, the
report, a `.mat` of every number, the layout picture and the reading's picture.

## The parameters (`dmgj_params.m`)

| Parameter | Default | What it is |
|---|---|---|
| `dm.nact`, `dm.pitch` | 64, 1.0 mm | actuators across and their pitch: the DM's size is their product |
| `dm.stop_frac` | 1.0 | the stop's radius on the DM over half the DM's width |
| `dm.grid_per_act` | 4 | points of the DM's surface grid per actuator |
| `aoi_deg` | 20 | angle of incidence at the DM |
| `overfill` | 1.08 | the test beam's radius over the stop's: the DM's stop sets the pupil |
| `src.fno` | 15 | the collimator's focal length over the beam's diameter |
| `relay.fno` | 15 | the objective's focal length over the test beam's diameter |
| `cam.pixel_um`, `cam.pixels` | 5.5, 2048 x 2048 | the camera |
| `cam.ppa` | 9 | camera pixels per actuator wanted along +y; this sets the field lens |
| `ref.fill`, `ref.fno`, `ref.leg` | 1.2, 15, 300 | the reference beam: how far it overfills, its collimator, its leg to the combiner |
| `comb.aoi_deg`, `comb.t`, `comb.n` | 45, 10 mm, 1.5151 | the combiner plate |
| `fold.aoi_deg`, `leg.*` | 10; 400, 900, 300, 30 | the fold before the DM and the four free legs, mm |
| `rays`, `model_size` | 247, 512 | rays across each beam; the engine's model size |
| `lens.n`, `lens.margin`, `lens.Kc_*` | 1.5, 1.4, builder's | the plano singlets |
| `read.*` | 10 nm poke; 30 nm rms; seed 7 | the DM states of the reading stage |

## What is found, not typed

- **Focal lengths** from the f-numbers and the beam each is quoted at.
- **The relay is afocal.** The DM sits at the objective's front focus, and the field lens one focal length past the
  objective's focus. The scale is then the ratio of the two focal lengths and nothing else, the beam is collimated
  at the camera, and no lens is fast. The field lens's focal length follows from `cam.ppa`.
- **The reference source** is placed back along the line that reflects, off the combiner's far face, onto the test
  beam's line.
- **The shared optics are one record.** The reference file's elements from the join to the camera are the test
  file's, copied; the two files are compared there character for character and the build stops if they differ.

## The three stages

| Stage | Engine | What it does |
|---|---|---|
| `build` | no | lays out both beams, prints the first-order table, writes the files and the layout picture |
| `check` | yes | nine lines, seven with a gate (below) |
| `read` | yes | a poke and a working surface on the DM, each read three ways |

| Check | Gate |
|---|---|
| a. the chief ray meets every element where the layout put it | 1 micron |
| b. the DM's stop, and nothing else, limits the test beam | none lost inside the stop |
| c. the DM is imaged at the first-order scale, both ways, and at one scale | 1 %; 0.5 % of the radius |
| d. how flat the test beam is at the camera | reported |
| e. the two files' chief rays on every shared element | 1e-6 mm |
| f. the reference covers the test beam at the camera, by where rays land | 95 % |
| g. the reference read between its rays, from two ray grids (0.003 pm rms on the default bench) | 1 pm rms |
| h. the fringes between the two beams: at common points, and cell by cell | reported |
| i. the camera is at the DM's image, by rays: the DM is tilted and no ray may move on the camera | a ripple of one actuator's period reads no more than 1 % low |

## Why "at common points"

A cell of the engine's field array is a ray of the prescription that was traced, and its phase is that ray's whole
path. Two prescriptions' rays do not land at the same camera points, so two files' arrays are not added cell by
cell; and one prescription's rays move on the camera when its DM changes. Three functions in `../dm_gauge_lib`
read beams where they can be compared:

| Function | For | Limit |
|---|---|---|
| `dmg_beam` | one file's beam at the camera, ray by ray; checks that each ray's cell holds that ray's path | stops if not |
| `dmg_change` | a change of ONE file at fixed camera points: the ray's path change, less its direction cosines (no units) times its shift along the camera (a length), plus the beam's local curvature times the shift squared | shifts small against the beam's structure; warns otherwise |
| `dmg_at_points`, `dmg_onto_cells` | any beam at any points: two different beams brought together | the rays' spacing, squared |

On the default bench (run of 2026-12-02; `runs/dmgj/dmgj_report.txt`):

| | At common points | Cell by cell |
|---|---|---|
| Between the two beams, tilt out | 0.184 wave PV, 0.049 rms | 1.214 wave PV, 0.325 rms |

| A 10 nm poke on the 30 nm working surface, against twice the surface x cos(incidence) | Left over |
|---|---|
| read by the file's own cells | 0.11 pm rms, 10.5 pm PV |
| read at the same point, by ray (`dmg_change`) | 0.01 pm rms, 0.8 pm PV |
| read at the same points, between rays (`dmg_onto_cells`) | 0.09 pm rms, 9.2 pm PV |

On THIS bench the cells' own change is already good, because the camera sits in a collimated beam at the DM's
image: that is what the afocal relay buys. On a bench whose camera beam is steep the cells are far off (18 % rms on
a 96 x 96 gauge deck with 4 waves a cell at the camera), and `dmg_change` is the reading to use.

## A faster bench: where the by-ray reading earns its place

```matlab
dmgj_run('name', 'wide', 'dm.nact', 48, 'dm.pitch', 2.0, 'aoi_deg', 30, 'src.fno', 8, 'relay.fno', 8, 'ref.fno', 8, 'cam.pixel_um', 6.5, 'cam.ppa', 6);
```

A 96 mm DM with f/8 singlets passes every gated check, but its beam at the camera is 1.8 waves rms (7.4 peak to
valley, check d). The steeper the camera beam, the worse the file's own cells read a change:

| A 30 nm working surface, error against twice the surface x cos(incidence), rms | small (f/20, f/30) | default (f/15) | wide (f/8) |
|---|---|---|---|
| read by the file's own cells | 0.072 % | 0.280 % | 1.394 % |
| read at the same point, by ray | 0.069 % | 0.263 % | 0.217 % |

## The camera is at the DM's image, and check i proves it

The layout puts the camera at the DM's image to first order. Check i tests it by rays, as the earlier benches
did (`bench_layout` stage C, the trim of tg96's detector): the DM is tilted 20 microradians about each of its
axes, and at its image no ray moves on the camera. From how far the rays do move, the check finds where the
image lies. Check c cannot see this: off the image the relay's scale is the same.

| Bench | Image from the camera, rays near the axis | Allowed (a ripple of one actuator's period 1 % low) | Outer zone of the pupil | Ripple there |
|---|---|---|---|---|
| small | 0.036 mm beyond | 0.310 mm | 0.056 mm before | 0.03 % low |
| default | 0.0001 mm before | 0.174 mm | 0.155 mm before | 0.79 % low |
| wide | 0.003 mm before | 0.108 mm | 0.076 mm before | 0.49 % low |

- The allowance is 0.045 pitch^2 / wavelength at the DM (71 mm for 1 mm at 632.8 nm) times the scale squared:
  a small image is shallow in focus.
- Singlets image the DM's edge nearer than its middle (the outer-zone column); the gate is on the rays near the axis.
- The two tilts differ by the combiner plate's astigmatism, about 3 mm at the DM: 0.007 mm at the default camera,
  0.073 mm on the small bench.
- `cam.off_image_mm` moves the camera off the image, to try the check: `tDmgJoin` G5 measures the move to 5 %
  and sees the check fail beyond the allowance.

## Limits

- The lenses are plano singlets. At f/15 they leave 0.2 wave rms at the camera (check d); `lens.Kc_coll` and
  `lens.Kc_obj` set their conics, and a real bench would use corrected lenses.
- The DM's grid must fit the model size: 256 points at 512, so 64 actuators at 4 points each. A 96 x 96 DM needs
  `model_size` 1024 (about 12 GB) or `dm.grid_per_act` 2.
- The existing gauge runners (`tg96_run`, `cophi_ctx`, `dmg_ifo_gauge`) still add two files' fields cell by cell;
  the functions above are not yet wired into them.
- The reading between rays takes off the beam's own low orders first (a polynomial of degree 4), so a smooth beam
  is read to 0.003 pm rms on 247 rays across (check g). Fine structure is another matter: a white-command surface
  at 3.6 rays per actuator leaves 0.3 nm rms. For a change of the DM use `dmg_change`.
- `dmg_change` is second order in the ray's shift. Its second-order term, the beam's local curvature times the
  shift squared, is 2.0 pm rms (112 peak to valley) under the default bench's working surface.
- No fold after the combiner, no polarization, one wavelength.

Tests: `tDmgJoin` (the sheet regenerates the bench; the small bench passes its checks; a camera off the DM's
image is measured and refused) and `tDmgReader` (the three
functions on made-up beams with known answers), both in the fast suite.
