# singlet (Python) -- the best-form singlet

The Python port of `templates/35_lenses/singlet/singlet.m`: the bending of a singlet that minimizes spherical
aberration.  It builds the plano singlet both ways round, Coddington's thin-lens best form
`X = -2 (n^2 - 1) p / (n + 2)`, and lets the engine find the bending (CALIB on both radii from an equi-convex start),
then scans the shape factor.  Metric: RMS wavefront error in waves at `LAMBDA_NM` over the full aperture, on the
exit-pupil sphere centred on the chief ray's image point, piston removed, tilt and focus kept, image plane at the
paraxial focus; "best focus" moves the image plane to the RMS minimum.  The stages and the printed text are MATLAB's.

## Run it yourself

    python singlet.py --out DIR [NAME=VALUE ...]          # from this folder; DIR is created if it is not there
    >>> out = singlet(OUTDIR=DIR, FNUM=4, GLASS='N-SF6')   # from Python; returns the output as a dict

`OUTDIR` is required in Python: nothing is written beside the template (MATLAB defaults it to `out/` beside the file).
An unknown option is refused with MATLAB's message (`singlet: unknown choice NAME`).

| option | default | meaning |
|---|---|---|
| `EFL_MM` | 100 | focal length (mm) |
| `FNUM` | 5 | f-number EFL / EPD (the stop at the first surface) |
| `GLASS` | `'N-BK7'` | any name in the glass table |
| `LAMBDA_NM` | 587.5618 | the design wavelength (He d line) |
| `THICK_MM` | 4 | centre thickness (mm) |
| `OBJECT_MM` | `inf` | object distance in front of the lens (`inf` = collimated; `NAME=inf` on the command line) |
| `NGRID` | 63 | rays across the entrance pupil |
| `MODEL` | 128 | engine model size |
| `NSCAN` | 41 | lenses in the bending scan (0 = skip the scan and its figure) |
| `OUTDIR` | (required) | the folder written into |

Written into `OUTDIR`: the decks `convex_plano.in`, `plano_convex.in`, `textbook.in`, `equiconvex.in`,
`calib_bending.in`, `calib.in` and (with a scan) `scan.in`; `singlet_report.txt`; `singlet_bending.png` (the scan, with a
scan); and `singlet.json`, the output (MATLAB writes `singlet.mat`; the lens fields are the dicts of their properties).
The output has MATLAB's field names: `n X_textbook X_calib rms_textbook rms_calib rms_convex_plano rms_plano_convex
rms_best_textbook R_textbook R_calib calib scan_X scan_rms scan_rms_best lens_textbook lens_calib`.

## Numbers to expect (the defaults, MATLAB's record)

n = 1.516800; convex-plano RMS 1.4006 waves, plano-convex 5.4548; textbook X = 0.7397 (R1 59.2348, R2 -395.8859 mm),
RMS 1.2941 waves at the paraxial focus, 0.3269 at best focus; CALIB (721 iterations, `floor`) X = 0.7393; its radii as solved
R1 60.1205, R2 -401.0366 mm, and after the lens is put back at the asked focal length (the radii of the table above)
R1 59.249, R2 -395.225 mm; the scan minimum on the grid at X = 0.70.  With `OBJECT_MM=300` the textbook and CALIB shape factors are
0.2466 and 0.2489.  Python takes about 25 s with the scan and 5 s without it.
