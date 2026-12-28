# small_camera (Python) -- the small dedicated imager

The Python port of `templates/36_cameras/small_camera/small_camera.m`: a Cassegrain with a refractive field corrector, a
filter and one detector, the worked case being the deck beside it, `small_camera.in` (a copy of MATLAB's, unchanged; it is
the template's input): a 350 mm, f/10 Ritchey-Chretien imager with a 2048-pixel line array of 13 um pixels and a 500 to
900 nm band.  Five stages: the deck rebuilt by the builder and A/B'd against it; the glasses matched to the catalog and the
band traced; the bare closed-form RC; the camera from its spec (first-order solve, then CALIB rounds, the best round kept);
the sampling.  Metric: per field and wavelength, RMS wavefront error in waves on the chief-ray-centred exit-pupil sphere,
piston removed, tilt and focus kept, image plane fixed; distortion 100 (yR - yP)/yP; Marechal's 0.0714 wave quoted.

## Run it yourself

    python small_camera.py --out DIR [NAME=VALUE ...]
    >>> out = small_camera(OUTDIR=DIR, D_MM=200, EFL_MM=2400, PIXEL_UM=9)

`OUTDIR` is required in Python (MATLAB defaults it beside the file).  An unknown option is refused with MATLAB's message
(`small_camera: unknown choice NAME`).  On the command line a list is a Python literal: `BAND_NM="[500,700,900]"`.

| option | default | meaning |
|---|---|---|
| `DECK` | `''` | the deck; empty means `small_camera.in` beside the template |
| `D_MM` | 350 | aperture (mm) |
| `EFL_MM` | 3500 | camera focal length (mm) |
| `PRIMARY_FNUM` | `nan` | primary f-number; `nan` means the deck's, f/1.334 |
| `PIXEL_UM` | 13 | detector pitch (um) |
| `NPIX` | 2048 | pixels across the field (a line array) |
| `BAND_NM` | `[500, 700, 900]` | the band; the middle entry is the design wavelength |
| `GLASSES` | `[]` | corrector and filter glasses (three names or indices); empty means the catalog matches |
| `CAL_FIELDS` | `[0, 0.5, 1]` | CALIB fields as fractions of the half field |
| `N_ROUNDS` | 4 | stage-4 rounds (CALIB, then the first-order re-solve; the best is kept) |
| `NGRID` | 33 | ray grid |
| `MODEL` | 128 | engine model size |
| `OUTDIR` | (required) | the folder written into |

Written: the decks `deck_ab.in`, `deck_built.in`, `deck_scan.in`, `deck_glass.in`, `bare_rc.in`, `design_merit.in`,
`design_calib.in`, `design_seed.in`, `design.in`; `small_camera_report.txt` (the report of the stages); `small_camera_field.png`;
`small_camera.json` (the output; MATLAB writes `small_camera.mat`).  The output has MATLAB's field names (`deck info ab
ab_fields half0 C1 scan_deck glasses glass_match C3 scan_glass zpar_band m beta Ct scan_bare C5seed scan_seed C5
scan_design rounds merit_seed merit merit_fields corrector_R half fields fields5 Q lams layout opts`).

**The figure.**  MATLAB's has the deck's layout from the side (`macos.view_rx`) above the field curves.  The layout panel
needs the viewer of the engine's checkout (`pymacos.view`); when it is not there the figure holds the field curves only
and the template prints one line that says so.  The layout's data (the two field-edge bundles' centroids on the detector,
`out['layout']`) are computed from the engine's ray history either way.

**A fault of MATLAB's, kept.**  The rounds of stage 4 assign their candidate to the variable `Ct` that holds the bare RC
of stage 3, so `out['Ct']` is the last round's candidate, not the bare RC, and the figure's bare-RC curve is scaled by
that candidate's chief height.

## Numbers to expect (MATLAB's record)

Defaults: the deck's builder and the deck agree to 3.4e-10 wave; the deck's RMS at 700 nm is 0.0133 on axis and 0.0295 at
0.217 deg; the spec design (round 2 kept) scores 0.0447 waves: f = 3500.000 mm, f/10.0000, the detector 0.1270 mm behind the
filter, K1 -1.010134, K2 -1.946829, corrector R [-43.42805 22.94005 174.3436] mm; Q = 0.385, 0.538, 0.692 at 500, 700,
900 nm.  `D_MM=200 EFL_MM=2400 PIXEL_UM=9` keeps its seed.  Python takes about 15 s.
