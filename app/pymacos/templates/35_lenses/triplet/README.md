# triplet (Python) -- the Cooke triplet

The Python port of `templates/35_lenses/triplet/triplet.m`: a thin-lens power split solved from the textbook
conditions (total power, zero axial color, a chosen Petzval sum), the thick seed scaled to the focal length, then CALIB in
alternating rounds on the six radii and on the axial positions of surfaces 3 to 6, each round accepted only if every gap
clears its floor, every edge thickness is positive, no ray is lost and the worst field's RMS (`lens_eval`) went down; then
the field scan.  Distortion is reported, never fitted.  Metric: per field, RMS wavefront error in waves at `LAMBDA_NM` over
the full entrance pupil on the chief-ray-centred exit-pupil sphere, piston removed, tilt and focus kept, image plane fixed.

## Run it yourself

    python triplet.py --out DIR [NAME=VALUE ...]
    >>> out = triplet(OUTDIR=DIR, HALF_FIELD=15, FNUM=4)

`OUTDIR` is required in Python (MATLAB defaults it beside the file).  An unknown option is refused with MATLAB's
message (`triplet: unknown choice NAME`).

| option | default | meaning |
|---|---|---|
| `EFL_MM` | 100 | focal length (mm) |
| `FNUM` | 5 | f-number |
| `HALF_FIELD` | 20 | semi-field (deg) |
| `CROWN` | `'SK16'` | outer elements (Taylor's classic pair: SK16 / F4) |
| `FLINT` | `'F4'` | central element |
| `PETZVAL` | 0.2 | Petzval sum x EFL (0 = flat; 0.2 to 0.3 is the classic compromise) |
| `T_MM` | `[5, 2, 5]` | centre thicknesses (mm) |
| `LAMBDA_NM` | 587.5618 | design wavelength (d); color is set by the seed |
| `CAL_FIELDS` | `[0, 0.7, 1]` | CALIB fields as fractions of `HALF_FIELD` |
| `N_CYCLES` | 3 | CALIB cycles (a radii round and a spacings round each) |
| `FLOOR_MM` | 1.0 | smallest axial gap, glass or air (mm) |
| `NGRID` | 45 | rays across the pupil |
| `MODEL` | 128 | engine model size |
| `OUTDIR` | (required) | the folder written into |

Written: `seed.in`, `round.in`, `calib_radii.in`, `calib_spacings.in`, `triplet.in` (the accepted lens), `triplet_report.txt`,
`triplet_field.png` and `triplet.json` (the output; MATLAB writes `triplet.mat`).  The output has MATLAB's field names:
`thin lens_seed lens stop_z image_z scan_seed scan rounds merit_seed merit efl`.

## Numbers to expect (the defaults, MATLAB's record)

Thin seed: f_a = f_c = 45.974 mm, f_b = -24.896 mm, air spaces 11.403 mm.  The thick seed scores 12.5 to 243.9 waves over
0 to 20 deg.  Two of the six rounds are accepted; the merit (RMS over 0, 14 and 20 deg) falls from 143.396 to 1.0089 waves;
the lens is R = [62.831 -105.690 -29.942 57.751 -3396237.714 -28.675] mm, gaps [5.551 7.490 2.221 7.490 5.551] mm; RMS
0.532 waves on axis and 1.164 at 20 deg, distortion -0.413 % at the edge.  Python takes about 20 s.
