    ==================== e2e6m round 3, S1 -- the 6 m unobscured telescope
    D = 6.00 m | lambda = 500 nm | model 256 | grid 41
    metric: RMS WFE @ 500 nm, exit-pupil referenced (add_pupil FarField),
            on the stage's fitted focal plane; raw keeps tilt, -tilt removes
            piston+tip/tilt.  TELESCOPE-ONLY config, anchored at the
            TELESCOPE best-focus exit pupil.
    gates : f/# in [12 20] | shroud <= 8.0 m (deployed, diameter-only)
            | UNOBSCURED | DL <= 0.071 waves | AOI spread < 15 deg (preference)
    apertures OFF (rule 1); clearance from check_clipping footprints

    [1] all-sphere layout  R = [38.400 3.800 4.000] m, T = [17.500 14.500] m,
        tilt = [-5.60 5.70 5.75] deg -> uncorrected 13240 waves

    [2] Zernike (freeform) correction, waves RMS @ 500 nm:
        modes (BornWolf): [3 4 5 9 10 11 12 13 19 20 21 22 23 24 25]
        M3's fold for no astigmatism linear in field: 5.7498 deg (first order 5.7498, layout 5.7498; 1 engine reading(s))
        each mirror alone   : 13240 -> 0.00004 waves on axis
        Zernike radius = the zone the beams use (m): 3.1612 0.2827 0.0533
        astigmatism linear in field left in the layout: +0.0003 waves at 0.35'
        field polish +-0.35' : worst 0.0841 -> 0.0002, area-weighted 0.0001 -> DIFFRACTION-LIMITED
        image held at weight 0.000295: plate scale +0.008 %, chief ray turned 0.001 deg
        largest departure coefficient (mm): 0.6947 0.0636 0.0018
        EFL after correction 99.955 m -> f/16.66 (first order of the spheres: 99.945 m)

    [3] fitted FP from a 5x5 field-foci grid: tilt 0.000 deg,
        defocus removed -0.000 mm, field-curvature sag -0.1 to +0.1 um

    [4] first order + packaging
        EFL 99.955 m -> f/16.66  [PASS]
        shroud 7.324 m diameter (1.221 x D), train 17.38 m  [PASS]
        clearance 4/4 bodies clear  [PASS]
        detector: nearest foreign ray 0.141 m from the image, half-diagonal 0.014 m -> 0.127 m clear (floor 0.050)  [PASS]
        dense 7x7 map over +-0.35': raw max 0.0003, -tilt max 0.0003 waves  [PASS]
        AOI spread per mirror: 8.8 9.8 2.6  deg (preference < 15)
        per-element radial extent (m): M1 2.970   M2 3.662   M3 3.477   FP 3.266   

    [5] saved s1_telescope.in (+ .mat)
        RELOAD GATE (rule 3): 6 elements, 1185/1185 rays pass  [PASS]

    [6] figures: layout, WFE field map, FP curvature, shroud fit
        shroud figure measures 7.324 m against the 8.0 m gate  [PASS]

    aoi_report  (limit 15 deg, 1 field(s))
      mirror   chief(deg)        min        max  SPREAD(deg)   ok
      M1             5.64       1.14       9.99         8.85   yes
      M2             5.75       0.78      10.56         9.78   yes
      M3             5.74       4.43       7.07         2.64   yes

    [7] design report -> s1_design_report.txt

    S1 DONE in <t> min
    mmacos: path set from <work>

    ==== e2e6m round 3: round 1's later stages on the round-3 telescope ====
    quantity                                        round 1        round 3
    S1  focal ratio                                   25.39          16.66
    S1  f/# gate                                       FAIL           PASS
    S1  dense map, -tilt max (waves)                 0.0473         0.0003
    S1  shroud (m)                                    7.450          7.324
    S1  bodies clear                                    4/4            4/4
    S2  rays through the bare segments                  985            985
    S2  rays through the apertures                      983            983
    S2  one-segment poke gate                          PASS           PASS
    S3  f/# fed to the back end                       25.39          16.66
    S3  collimated pupil (m)                         0.0473         0.0473
    S3  rays through the full train                 983/985        983/985
    S3  shroud, full train (m)                        7.451          7.332
    S3b dark zone mean, segmented                 8.700e-07      8.331e-07
    S3b dark zone mean, monolithic                3.640e-10      9.480e-12
    S3b gap cost (ratio of the means)               2389.80       87880.13
    S3c imager rms WFE (waves)                       0.0042         0.0006
    S3c imager Strehl                                0.9993         1.0000
    S3c shroud, both legs (m)                         7.451          7.332
    S4  segment Jacobian condition                2.162e+06      2.114e+06
    S5  engine vs model, controlled DOFs            0.00614        0.00609
    S5  uncorrected contrast, start               8.601e-07      8.236e-07
    S5  uncorrected contrast, end                 2.078e-06      2.036e-06
    S5  corrected contrast, end                   1.990e-06      1.918e-06
    S3b apodizer ladder, worst vs 3x bar              39.96          37.79

    gates printed [PASS] / [FAIL]                   round 1        round 3
    s1_report.txt                                     5 / 1          7 / 0
    s2_report.txt                                     1 / 0          1 / 0
    s3_seg_report.txt                                 3 / 0          3 / 0
    s3_coro_report.txt                                0 / 0          0 / 0
    s3_imager_report.txt                              6 / 0          6 / 0
    s4_report.txt                                     0 / 0          0 / 0
    s5_report.txt                                     1 / 1          1 / 1
    s3b_report.txt                                    0 / 1          0 / 1
