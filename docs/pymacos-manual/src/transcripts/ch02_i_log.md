    ====================================================================
     E2E stage 2: imaging instrument | 3-mirror relay | field +-1' -> +-2'
    ====================================================================
        field center: s1 bias 2' -0.7' shift -> 1.3'

    [1] chain (telescope + bench relay; M3->M4 = 4.179 m):
        M1   Reflector  Vpt=[   0.000    0.000    0.000]
        M2   Reflector  Vpt=[   0.000    0.000   -6.278]
        FM   Reflector  Vpt=[   0.000    0.000    0.300]
        M3   Reflector  Vpt=[   2.100    0.000    0.300]
        M4   Reflector  Vpt=[  -2.079    0.000    0.300]
        M5   Reflector  Vpt=[  -0.568   -0.266    0.300]
        M6   Reflector  Vpt=[  -1.494    0.153    0.300]
        M7   Reflector  Vpt=[  -0.481    0.234    0.300]
        FP   FocalPlane Vpt=[  -2.432    0.598    0.300]

    [2] baseline over +-2': worst 1.562 raw / 1.553 -tilt waves

    [3] Offner relay held (concentric spheres by design): bias point 0.9726 waves
        relay R = [1e+06 2 1 2] m, K = [0 0 0 0]

    [4] field-zone lMon (m): [2.1 0.221 0.166 0.0778 0.168 0.057 0.0604]
        (s1 zones were [2.1 0.219 0.137] -- M2/M3 grow with the wider field)
        [4a] joint field solve (elts [2 4 6 8]): worst 1.4670 -> 0.0904 waves
    [jacobian] pass 1: 29200 rows x 15 dofs, rank 12/15 (sv 4.64e+03..2.81e-02, lambda 1.4e+01)
    [jacobian] pass 1 WFE (waves @ 500 nm): worst 0.0887 -> 0.0815 (alpha 1.00)
    [jacobian] pass 2: 29200 rows x 15 dofs, rank 12/15 (sv 4.65e+03..2.81e-02, lambda 1.4e+01)
    [jacobian] pass 2 WFE (waves @ 500 nm): worst 0.0815 -> 0.0785 (alpha 1.00)
        [4b] M4 corrector (SVD rank 12): worst 0.0887 -> 0.0785 -tilt waves
    [jacobian] pass 1: 29200 rows x 75 dofs, rank 48/75 (sv 9.84e+03..5.43e-06, lambda 3.0e+01)
    [jacobian] pass 1 WFE (waves @ 500 nm): worst 0.0785 -> 0.0697 (alpha 0.10)
    [jacobian] pass 2: 29200 rows x 75 dofs, rank 48/75 (sv 9.81e+03..5.49e-06, lambda 2.9e+01)
    [jacobian] pass 2 WFE (waves @ 500 nm): worst 0.0697 -> 0.0697 (alpha 0.00)
        [4c] SVD polish (elts [2 4 5 6 8]): worst 0.0785 -> 0.0697 -tilt waves
    [jacobian] pass 1: 29200 rows x 15 dofs, rank 14/15 (sv 1.88e+02..1.73e-02, lambda 5.6e-01)
    [jacobian] pass 1 WFE (waves @ 500 nm): worst 0.0697 -> 0.0661 (alpha 1.00)
    [jacobian] pass 2: 29200 rows x 15 dofs, rank 14/15 (sv 1.88e+02..1.73e-02, lambda 5.6e-01)
    [jacobian] pass 2 WFE (waves @ 500 nm): worst 0.0661 -> 0.0661 (alpha 1.00)
        [4d] M1 common mode (SVD): worst 0.0697 -> 0.0661 -tilt; final +-2'': 0.0662 raw / 0.0661 -tilt -> DIFFRACTION-LIMITED
        coefficient sanity: max|coef| = [0.00053 0.00087 0.00025 2.8e-08 0.00076 0 0.00063] m

    [4e] distortion 51.6 um already below the 100 um bar -- M4 corrector stands down

    [4g] <0.02-waves region on the +-3' map (13x13):
         raw:     2/169 pts, centroid [+0.00 +1.50]'
         -tilt:   4/169 pts, centroid [+0.00 +1.25]'
         centroid +1.50' off the chief -> pass 2 re-solves there

    ==== field-center pass 2: chief re-pointed +1.50' -> bias 2.8' ====

    [2] baseline over +-2': worst 0.252 raw / 0.244 -tilt waves

    [3] Offner relay held (concentric spheres by design): bias point 0.0337 waves
        relay R = [1e+06 2 1 2] m, K = [0 0 0 0]

    [4] field-zone lMon (m): [2.1 0.221 0.166 0.0776 0.168 0.0573 0.0611]
        (s1 zones were [2.1 0.219 0.137] -- M2/M3 grow with the wider field)
        [4a] joint field solve (elts [2 4 6 8]): worst 0.2314 -> 0.0500 waves
    [jacobian] pass 1: 29200 rows x 15 dofs, rank 15/15 (sv 7.59e+02..1.95e-01, lambda 2.3e+00)
    [jacobian] pass 1 WFE (waves @ 500 nm): worst 0.0563 -> 0.0502 (alpha 0.50)
    [jacobian] pass 2: 29200 rows x 15 dofs, rank 15/15 (sv 7.58e+02..1.95e-01, lambda 2.3e+00)
    [jacobian] pass 2 WFE (waves @ 500 nm): worst 0.0502 -> 0.0502 (alpha 0.00)
        [4b] M4 corrector (SVD rank 15): worst 0.0563 -> 0.0502 -tilt waves
    [jacobian] pass 1: 29200 rows x 75 dofs, rank 50/75 (sv 8.83e+03..5.63e-06, lambda 2.6e+01)
    [jacobian] pass 1 WFE (waves @ 500 nm): worst 0.0502 -> 0.0490 (alpha 0.10)
    [jacobian] pass 2: 29200 rows x 75 dofs, rank 50/75 (sv 8.83e+03..5.64e-06, lambda 2.6e+01)
    [jacobian] pass 2 WFE (waves @ 500 nm): worst 0.0490 -> 0.0487 (alpha 0.10)
        [4c] SVD polish (elts [2 4 5 6 8]): worst 0.0502 -> 0.0487 -tilt waves
    [jacobian] pass 1: 29200 rows x 15 dofs, rank 15/15 (sv 1.88e+02..1.95e-02, lambda 5.6e-01)
    [jacobian] pass 1 WFE (waves @ 500 nm): worst 0.0487 -> 0.0487 (alpha 0.00)
        [4d] M1 common mode (SVD): worst 0.0487 -> 0.0487 -tilt; final +-2'': 0.0489 raw / 0.0487 -tilt -> DIFFRACTION-LIMITED
        coefficient sanity: max|coef| = [0.00053 0.00084 5e-05 6.4e-08 0.00075 0 0.0007] m

    [4e] distortion 20.1 um already below the 100 um bar -- M4 corrector stands down

    [4g] <0.02-waves region on the +-3' map (13x13):
         raw:    19/169 pts, centroid [+0.00 +0.39]'
         -tilt:  24/169 pts, centroid [+0.00 +0.00]'
         chief within 0.39' of the sweet-spot centroid -- adopted
    [jacobian] pass 1: 29200 rows x 15 dofs, rank 15/15 (sv 7.57e+02..1.95e-01, lambda 7.6e-02)
    [jacobian] pass 1 WFE (waves @ 500 nm): worst 0.0892 -> 0.0512 (alpha 1.00)
    [jacobian] pass 2: 29200 rows x 15 dofs, rank 15/15 (sv 7.58e+02..1.95e-01, lambda 7.6e-02)
    [jacobian] pass 2 WFE (waves @ 500 nm): worst 0.0512 -> 0.0512 (alpha 0.00)
    [jacobian] pass 1: 29200 rows x 90 dofs, rank 55/90 (sv 8.85e+03..5.37e-06, lambda 2.7e+00)
    [jacobian] pass 1 WFE (waves @ 500 nm): worst 0.0512 -> 0.0472 (alpha 0.50)
    [jacobian] pass 2: 29200 rows x 90 dofs, rank 56/90 (sv 9.06e+03..5.45e-06, lambda 2.7e+00)
    [jacobian] pass 2 WFE (waves @ 500 nm): worst 0.0472 -> 0.0418 (alpha 0.50)
    [jacobian] pass 3: 29200 rows x 90 dofs, rank 56/90 (sv 9.27e+03..6.29e-06, lambda 2.8e+00)
    [jacobian] pass 3 WFE (waves @ 500 nm): worst 0.0418 -> 0.0375 (alpha 0.50)
    [jacobian] pass 4: 29200 rows x 90 dofs, rank 56/90 (sv 9.42e+03..6.55e-06, lambda 2.8e+00)
    [jacobian] pass 4 WFE (waves @ 500 nm): worst 0.0375 -> 0.0370 (alpha 0.25)

    [4h] detector placed, closing polish on it (M4, then elts [1 2 4 5 6 8]): worst 0.0892 -> 0.0370 -tilt waves (0.0465 raw) -> DIFFRACTION-LIMITED

    [4f] field-center scan (relative to the adopted center 2.8'):
         dy'     worst raw   worst -tilt [waves]
        +0.70       0.0987      0.0712
        +0.35       0.0631      0.0496
        +0.00       0.0465      0.0370   <-- best
        -0.35       0.0978      0.0863
        -0.70       0.2269      0.2220

    [5] M1 hole r = 0.232 m; true FP: tilt 2.582 deg, sag -26.0..+26.1 um
        clearance: 7/9 bodies clear (M2,FM)

    [6] standard views: s2_views.png
        field maps: s2_wfe_field.png + s2_fpmap.png

        standalone reload: 11 elts, 1168/1185 rays pass -> VERIFIED
