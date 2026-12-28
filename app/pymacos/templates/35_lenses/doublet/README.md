# doublet (Python) -- cemented achromat from its glass pair, and a vendor achromat from the catalog

The Python port of MATLAB's `templates/35_lenses/doublet/doublet.m`, stage for stage, with MATLAB's option names and defaults.
The physics is MATLAB's README: two glasses of different dispersion bring F and C to one focus (phi1 = phi V1/(V1 - V2),
phi2 = -phi V2/(V1 - V2)); the d focus left off it is the secondary spectrum f (P1 - P2)/(V1 - V2); the third radius, the
bending, is free and the engine's CALIB finds it. The stages:

1. thin-lens powers from the Abbe numbers;
2. the thick lens solved paraxially (y-nu) at F and C for an equi-convex crown;
3. CALIB on the three radii with F, d and C in the solve (and, for contrast, at d alone);
4. the focal shift across F, d, C from three engine traces, one wavelength per trace, against the textbook secondary spectrum;
5. a vendor achromat from `pymacos.design.lens.lens_catalog`, its EFL and BFL against the vendor's.

## Run it yourself

    from doublet import doublet
    out = doublet(OUTDIR="out")                       # the defaults
    out = doublet(OUTDIR="out", FLINT="SF2", FNUM=4)
    $ python doublet.py --out out FLINT=SF2 FNUM=4

`OUTDIR` is required in Python (nothing is written beside the template); MATLAB's default is a folder `out` beside it.

| option | default | meaning |
|---|---|---|
| `EFL_MM` | 100 | focal length at d (mm) |
| `FNUM` | 5 | f-number (stop at the first surface) |
| `CROWN` | `'N-BK7'` | front element (positive) |
| `FLINT` | `'F2'` | rear element (negative); any catalog name |
| `T_MM` | (6, 2.5) | centre thicknesses crown, flint (mm) |
| `LAM_NM` | (486.1327, 587.5618, 656.2725) | F, d, C (the achromat's pair is F and C) |
| `VENDOR_PART` | `'PAC095AR.14'` | a `lens_catalog` part (`''` skips stage 5) |
| `NGRID` | 63 | grid points across the pupil |
| `MODEL` | 128 | engine model size |
| `OUTDIR` | (required) | the folder written into |

Written into `OUTDIR`: `doublet_report.txt`, `doublet_focus.png` (the chromatic focal-shift curve), `doublet.json` (the output;
MATLAB's `doublet.mat`) and the decks `achromat_paraxial.in`, `calib_bending.in`, `achromat_calib.in`, `calib_bending_d.in`,
`achromat_calib_d.in`, `focus.in` and, with a vendor part, `vendor.in`.

## What to expect (defaults, N-BK7 + F2, f = 100 mm, f/5; MATLAB's record)

| lens | R1 (mm) | R2 (mm) | R3 (mm) | RMS F | RMS d | RMS C |
|---|---|---|---|---|---|---|
| paraxial achromat | 44.7813 | -41.5473 | -701.5949 | 0.2672 | 0.0239 | 0.0497 |
| CALIB at F, d, C | 46.4388 | -42.3535 | -476.9006 | 0.0403 | 0.0759 | 0.0509 |
| CALIB at d alone | | | -403.979 | 0.0922 | 0.0056 | 0.1270 |

CALIB at F, d, C converges in 158 iterations; at d alone it runs to the 3000 cap. The engine puts the paraxial achromat's d
focus 0.04895 mm short of the F/C focus (textbook 0.04993 mm). The vendor part PAC095AR.14: EFL 250.322 paraxial and engine,
250 vendor; BFL 239.883 paraxial, 240.1 vendor. The run takes about 11 s (MATLAB's record: 28 s).

## Test

`app/pymacos/tests/design/test_d8c_doublet.py` runs the template twice (defaults, and `VENDOR_PART=''`) against MATLAB's records and ports
`tLensDoublet`'s `test_template_pins` and `test_stop_on_a_vertex_goes_on_the_air_side`.
