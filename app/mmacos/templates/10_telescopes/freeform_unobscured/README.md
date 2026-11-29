# `freeform_unobscured/` — sphere+Zernike unobscured telescope: the visible 3+n front end

Three tilted **spheres** placed for packaging, with all correction in
Zernike (freeform) departures, at 500 nm on an 8 m aperture: the front
end for a coronagraph, imager and spectrometer. This is the direction
chosen after the conic eccentric-pupil section
([`../tma_unobscured`](../tma_unobscured), kept as the trade study)
proved shroud-expensive and coupling-bound (Dave, 2026-07-06).

It is solved in three steps, each there for a measured reason. One fold
is **found**, so that the layout carries no astigmatism linear in field
(the freeforms cannot remove it without tilting the image). Each mirror
is then **figured alone** for a sharp image of the axial point. Last,
**one polish over the field** with the three mirrors together. The
design is diffraction limited over its ±1′ field; a wider field needs a
flatter field (a longer-radius M3, or the **+n** mirrors), not more
freeform terms on these three.

## Result (run of 2026-11-28)

Diffraction limited over the ±1′ design field. The wavefront is read on
the exit pupil's reference sphere, piston and tilt fitted out; rings give
the worst point on the ring.

| Field | RMS WFE (waves) | PV (waves) | Strehl |
|---|---|---|---|
| center | 0.043 | 0.15 | 0.928 |
| 0.25′ ring | 0.043 | not read | 0.931 |
| 0.50′ ring | 0.041 | 0.14 | 0.937 |
| 1.00′ ring (design edge) | 0.059 | 0.27 | 0.873 |
| 1.40′ ring (outside the design field) | 0.128 | not read | 0.525 |

| | |
|---|---|
| all-sphere start | 1,920 waves |
| focal ratio, focal length | f/21.3, 170.4 m (825.9 µm per arcsecond) |
| detector tilt to the chief ray | 0.59° |
| envelope | 1.51 × D (the beams; this template sets no clear apertures), every body clear of every beam |
| angle of incidence M1 / M2 / M3 | 7.2° / 7.1° / 3.7° (spread over the beam 8.8° / 10.1° / 0.0°) |
| largest departure coefficient M1 / M2 / M3 | 1.74 / 1.07 / 0.68 mm (each mirror's tilt term), on radii of 4.23 / 0.63 / 0.155 m |
| largest coefficient past tilt M1 / M2 / M3 | 1.37 / 0.17 / 0.008 mm |

**What limits the field now:** field curvature and astigmatism quadratic
in field (focus sag of ±265 µm over ±1′). Everything else is under 0.003
waves once focus and astigmatism are fitted out. A wider field needs a
flatter field (a longer-radius M3, or the +n mirrors), not more freeform.

## How it is solved

| Step | What | Why |
|---|---|---|
| [1] | **M2's fold is found, not typed** (`confocal_fold`) | a chain of tilted mirrors has astigmatism linear in field, set by the folds; it has to go in the layout |
| [2] | **each mirror figured alone** for a sharp axial image: M1 for its focus, M2 for the intermediate image, M3 for the final image (`confocal_start`) | one mirror and one field per solve: seconds each, millimeter coefficients, each on a radius measured from its own beams |
| [3] | **one polish over the field**, three mirrors together, 11 fields, each field's image held | takes out what is left: 0.56 → 0.059 waves worst |
| [4]–[7] | detector fitted to the field foci, clearance, exit pupil, saved deck verified on reload, figures, design report | |

## What was wrong before, and the evidence

Until 2026-11-28 this template ended at 0.16 waves on axis and 0.8 to 7.2
waves from 0.1′ to 1′.

| Cause | Measured |
|---|---|
| The folds (−7.2°, 8.46°, 12°) carry **astigmatism linear in field** | 11.5 waves per arcminute; nothing else: with it fitted out, 0.04 waves are left at 1′ |
| It comes from **M3's fold** | 11.5, 5.7, 2.8 waves at 12°, 6°, 3°: the tangent of the fold; the sign turns with it. M1 and M2 at −7.2° and 8.46° are the pair that cancels for two mirrors; a 1:1 third mirror adds its own whatever they do |
| **The freeforms cannot buy it back** | three field solves took it to 2.2 waves per arcminute by tilting the image: the detector 33° off the chief ray and still climbing, 1 wave left at 1′ |
| All three mirrors solved at once **from the spheres** | 0.16 waves on axis; mirror by mirror, 0.0001 |
| A **normalization radius of 4 m** on every mirror | a coefficient of −272 m on M3, whose beams cover 0.15 m |
| The image **held at full stiffness** | the solve could not use M3 as a field mirror; the hold now runs at its own weight (a 0.1 % plate-scale change weighs like one wave) |

## Layouts measured (the packaging trade)

Each row: M2's fold found for no linear astigmatism, then the same polish.
M1's and M3's folds are the knobs.

| Folds M1 / M2 / M3 (deg) | Worst at 1′ (waves) | Envelope | M3 off the axis (m) | Detector to the intermediate image (m, about) |
|---|---|---|---|---|
| −7.2 / 8.46 / 12 (as it was) | 7.2, not correctable | 1.68 D | 6.70 | 1.3 |
| −7.2 / 12.64 / 12 | 0.070 | 2.70 D | 10.76 | 1.3 |
| −7.2 / 10.54 / 6 | 0.060 | 2.18 D | 8.73 | 0.63 |
| −7.2 / 9.85 / 4 | 0.058 | 2.04 D | 8.06 | 0.42 |
| −6.5 / 9.73 / 6 | 0.060 | 2.02 D | 8.10 | 0.63 |
| −6.5 / 9.03 / 4 | 0.058 | 1.89 D | 7.42 | 0.42 |
| −7.2 / 7.41 / −3 | 0.058 | 1.51 D | 5.68 | 0.31 |
| **−7.2 / 7.06 / −4 (shipped)** | **0.059** | **1.51 D** | **5.34** | **0.42** |
| −7.2 / 6.71 / −5 | 0.060 | 1.51 D | 4.99 | 0.53 |
| −7.2 / 6.36 / −6 | 0.061 | 1.51 D | 4.65 | 0.63 |

A positive M3 fold sends M3 outward and the envelope grows; a negative one
brings it in beside M1. The price of a small M3 fold is the detector
sitting close to the intermediate image (the metrology-injection point):
that spacing is the choice to make.

## Knobs (top of the script)

| Knob | Meaning |
|---|---|
| `D`, `LAM`, `FOV_ARCMIN` | aperture, wavelength (500 nm), design half-field |
| `R`, `TBET` | the spheres' radii and spacings (e5mono heritage) |
| `TILT` | fold tilts; the one named by `FOLD_SOLVE` is a starting guess |
| `FOLD_SOLVE` | the mirror whose fold is found (2); `[]` keeps `TILT` as typed, and step [2] then says how much linear astigmatism the layout carries |
| `MODES`, `ZTYPE` | the departures' Zernike set: every BornWolf term even across the fold plane, through radial order 6 |

Artifacts (`.in`/`.mat`/`.png`/`.txt`) regenerate on each run (about
8 minutes) and are git-ignored. `align_focal_plane` warns that the foci
are "near-collinear": the field is curved by ±265 µm, so the foci do not
lie in a plane; the fitted tilt (0.59°) agrees with the chief ray's turn.

[`../sz_tma`](../sz_tma) (1 µm, ±2′) is solved the same way, with M3's
radius lengthened to flatten its wider field. See
`../tma_centered/README.md` for the general adaptation guide.

## The +n roadmap (next stages)

1. **Repackage** — M2 closer to the input beam; intermediate focus
   closer to M2 (Dave's standing steps). Any change of a fold or a
   magnification changes the fold found in step [1].
2. **+1: the 4th powered mirror** — flatten and widen the shared imaging
   field (the relay serves each instrument a small patch).
3. **Coronagraph integration** at the FarField exit pupil; imager and
   spectrometer pickoffs at the aligned (tilted) focal plane.
4. Segment M1 (SegMirMaker) when the front end freezes.
