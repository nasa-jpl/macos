    ====================================================================
     E2E stage 1: telescope | D=4.00 m | primary f/1.75 | system f/18 | 500 nm
    ====================================================================

    [1] layout: R=[14.0000 1.6508 3.2625] m  t=[6.2778 8.6778] m  EFL=72.00 m (f/18.00)
        intermediate focus z=-0.500 m (f/14.0 cone -- field stop / met injection); M3 z=+2.400 m
        fold FM at z=+0.300 m folds the feed into +x: back end behind M1

    [2] bias sweep (on-axis design taken slightly off-axis):
          bias(arcmin)   RMS WFE(waves)   clears (fold+FP)?
               1.0           0.1099       no  (M2,FM)
               2.0           0.0351       no  (M2,FM)
               3.0           0.1642       no  (M2,FM)
               4.0           0.3040       no  (M2,FM)
               6.0           0.6186       no  (M2,FM)
        (no bias fully cleared -- taking the best candidate; inspect!)
        RECOMMENDED bias = 2' (best solved WFE among clearing biases)

    [3] conics @ bias 2' (bias point, FP aligned): 0 -> 0.0427 waves (K=[-0.9928 -1.5524 -0.8208])

    [4] freeform refinement: field-zone lMon = [2.097 0.219 0.137] m
        [4a] joint field solve: worst 0.5338 -> 0.0138 waves
        [4b] M1 null REVERTED (worst-field degraded; guard)
        [4b] M1 common-mode null: bias point 0.0088 -> 0.0000 waves; worst-field 0.0137 raw / 0.0137 -tilt -> DIFFRACTION-LIMITED
        coefficient sanity: max|coef| = [5.33e-04 9.04e-04 1.78e-03] m, tilt mode = [5.3e-04 -9.0e-04 1.8e-03] m

    [5] M1 central hole: r = 0.232 m (max of 1.3x the through-beam and the 0.232 m SM-shadow floor)
        true FP from 5x5 field foci: tilt 1.101 deg, defocus removed +0.036 mm,
        field-curvature sag -2.8 to +2.8 um
        clearance: 4/5 bodies clear (M2 -- M2 central obscuration is the design)

    [6] standard views: s1_views.png
        field maps: s1_wfe_field.png + s1_fpmap.png

    [7] saved: <out>/s1_telescope.in
               + <out>/s1_telescope.json
        standalone reload: 7 elts, 1168/1185 rays pass -> VERIFIED
