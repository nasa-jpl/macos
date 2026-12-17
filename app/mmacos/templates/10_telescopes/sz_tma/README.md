# sz_tma — Sphere + Zernike unobscured three-mirror telescope (e5mono-derived)

Three tilted base **spheres** (Kc = 0) set the first-order layout of an
8 m, f/21 telescope at 1 µm: the radii set the power, the fold tilts
unobscure the beam and keep it compact, and a convex secondary leaves a
real intermediate image between M2 and M3 (the metrology-injection
point). All correction is in Zernike departures on the three mirrors.
There are no conics, so none of the conic and telecentric coupling that
bogs down a Korsch search.

It is solved in three steps (the method of
[`../freeform_unobscured`](../freeform_unobscured), which has the
evidence). One fold is **found**, so that the layout carries no
astigmatism linear in field. Each mirror is then **figured alone** for a
sharp image of the axial point. Last, **one polish over the field** with
the three mirrors together. What is left is field curvature, and M3's
**radius** sets it: with M3 at 6 m the design is diffraction limited over
its ±2′ field.

## Running it

From this directory, after `run('<path-to>/macos/app/mmacos/mmacos_setup.m')`:

    sz_tma

About nine minutes. It writes `sz_tma.in`, `sz_tma.mat`, two figures and
`sz_tma_report.txt` beside itself.

## Result (run of 2026-11-29)

The wavefront is read on the exit pupil's reference sphere, piston and
tilt fitted out, in waves at 1 µm. Rings give the worst point on the ring;
PV is read at the points on the field axes and at the corners.

| Field | RMS WFE | PV | Strehl |
|---|---|---|---|
| center | 0.026 | 0.09 | 0.973 |
| 0.5′ ring | 0.026 | not read | 0.974 |
| 1′ ring | 0.024 | 0.09 | 0.977 |
| 2′ ring (design edge) | 0.035 | 0.16 | 0.953 |
| corners of the ±2′ square | 0.031 | 0.13 | not read |
| 2.8′ ring (outside the design field) | 0.073 | not read | 0.812 |

| | |
|---|---|
| all-sphere start | 980 waves |
| after each mirror is figured alone | 0.00004 waves on axis, 0.64 waves worst over the field |
| after the polish | 0.035 waves worst, 0.026 area-weighted |
| fold tilts M1 / M2 / M3 | −7.2° / 7.0645° (found) / −4° |
| focal ratio, focal length | f/21.3, 170.7 m (827.6 µm per arcsecond) |
| detector tilt to the chief ray | 0.37° |
| focus sag over the field | −0.32 to +0.32 mm |
| envelope, train length | 1.57 × D, 31.1 m; every body clear of every beam |
| angle of incidence M1 / M2 / M3 | 7.3° / 7.2° / 3.8° (spread over the beam 8.8° / 10.1° / 0.0°) |
| largest departure coefficient M1 / M2 / M3 | 1.36 / 0.65 / 0.92 mm, on radii of 4.23 / 0.64 / 0.32 m |
| detector to the intermediate image | about 0.84 m |
| saved deck on reload | 1185 of 1185 rays pass |

## M3's radius is the field knob

M3 sits its own radius past the intermediate image and reimages it 1:1,
so a longer radius moves M3 and the detector apart and flattens the
field. Same folds, same solve, 1 µm, ±2′:

| M3 radius | M2 to M3 | Center RMS | 2′ ring RMS | Strehl at 2′ | Focus sag | Envelope | Train |
|---|---|---|---|---|---|---|---|
| 3.0 m | 28.0 m | 0.091 | 0.119 | 0.569 | ±1.05 mm | 1.52 × D | 28.1 m |
| 4.5 m | 29.5 m | 0.047 | 0.062 | 0.858 | ±0.56 mm | 1.53 × D | 29.6 m |
| **6.0 m (shipped)** | **31.0 m** | **0.026** | **0.035** | **0.953** | **±0.32 mm** | **1.57 × D** | **31.1 m** |

The envelope is the farthest edge of any mirror's clear aperture, or
corner of the detector, from the incoming beam's axis, with the
apertures sized over the ±2′ field plus 5 %. M2's edge sets it at 3 m
and 4.5 m, the detector's corner at 6 m.

With focus and astigmatism fitted out, every row is under 0.008 waves:
the residual is field curvature and astigmatism quadratic in field, not
the freeform basis.

## What was here before

Until 2026-11-29 this template had M3 at 3 m, folds of −7.2° / 8.46° /
12°, and a staged solve of all three mirrors at once (center, inner
field, full field).

| | Before | Now |
|---|---|---|
| field center | 0.29 waves | 0.026 |
| worst over ±2′ | 5.84 waves | 0.035 |
| area-weighted over ±2′ | 3.68 waves | 0.026 |
| envelope | 1.68 × D (the same layout, measured on freeform_unobscured) | 1.57 × D |

The old folds carried astigmatism linear in field (M3's 12° fold), which
no freeform polish removes; the freeform_unobscured README has the
measurements. The still earlier figure of 0.0054 waves at the field
center stays withdrawn: it was read at the focal plane, where the
engine's path differences are not the wavefront.

## Knobs

| Knob | What it does |
|---|---|
| `R3` | M3's radius (6.0 m); the M2-to-M3 spacing follows it (25 m + `R3`) |
| `TILT` | fold tilts; M3's sign is the packaging choice (−4° brings M3 in beside M1) |
| `FOLD_SOLVE` | the mirror whose fold is found (2); `[]` keeps `TILT` as typed, and step [2] then says how much linear astigmatism the layout carries |
| `FOV_ARCMIN`, `LAM`, `D` | design half-field, wavelength, aperture |
| `MODES` | the Zernike terms of each departure (every term even across the fold plane, through radial order 6) |
