    ==== run_simulator: <work>/e2e_pie.in ====
    [0] 9 bodies (7 segments), T = 50 frames, dt = 10 s
        states: x 54x50;  sim Rx <work>/s6/met/e2e_pie_metopt.in
        OPD reference chief (the harvest's), piston removed on both sides
      UNITS ---------------------------------------------------------------
        deck                 BaseUnits = m (1 m), WaveUnits = m (1 m)
        wavefront (OPD)      m, printed as nm (SI on any deck)
        rotations            rad
        translations         m
        inputs               ts.x rad and m; ts.z, ts.g BaseUnits of the surface; meas_noise, state_prior SI; wavelengths in WaveUnits
        The sensitivities file holds the OPD in the deck's BaseUnits; it is converted on load.
      ---------------------------------------------------------------------
    [1] baseline on <work>/s6/met/e2e_pie_metopt.in: 666 rays in pupil; psf @ elt 17, peak 1.15e+05;
        COMPOSE band [4.85e-07 5e-07 5.15e-07] WaveUnits, 128 px @ 2.08 um; engine l cross-checked (corrected leg)
        exit pupil: placed by the finder, as in the harvest; engine baseline less the harvest's nominal map:
        0 nm rms, 0 nm PV (mean removed)
    [2] channels in motion: 48 rigid, 0 zernike, 0 grid
    [3] pass 1 (uncorrected): 10 20 30 40 50 done
        initial wavefront control @ frame 2 (t=20 s): uncorrected w rms 99.54 um (PV 638.9) -> predicted residual 6.849 nm (PV 83.94)
        (u on 8 bodies, ridge 0.0003, 21/48 directions with sv > lam, |u| max 0.0001352)
        wfc iteration 2: engine residual 1190 nm rms (PV 4834) -> update |du| max 1.475e-06
        wfc iteration 3: engine residual 1.629 nm rms (PV 13.25) -> update |du| max 1.074e-06
    [3b] metrology loop ON (RBCS weighted-LS estimator + pose-error controller):
         R_meas = (H'N^-1 H + Rx^-1)^-1 H'N^-1, kp 0.5, rho 0; sensor sigma [1e-12 1e-09] m;
         state prior sigma 2e-11..2e-08 m (auto from drift stats); loop senses figure: 1; meas bias: 1
         WF-maintenance recontrol at t = 400 s (reset ridge 0.0003)

    [4]   t(s)  rms_unc(nm)  pv_unc(nm) rms_corr(nm) pv_corr(nm)   w_rel   S_unc  S_corr  S_bb   |l|max(nm) |e|max(nm)  l_rel
             0    9.953e+04   6.389e+05    9.953e+04   6.389e+05     null   0.000   0.000     nan           0          0  null
            20    9.954e+04   6.389e+05        1.404       11.16  1.20e-02   0.000   1.000     nan           0          0  3.69e-05
           390    9.954e+04   6.389e+05        44.57         209  1.20e-02   0.000   0.731     nan        10.7       13.4  3.69e-05
           400    9.954e+04   6.389e+05         1.26       9.882  1.20e-02   0.000   1.000     nan        14.7       11.8  3.68e-05
           500    9.954e+04   6.389e+05        10.27       48.94  1.20e-02   0.000   0.983     nan        22.2       16.8  3.68e-05
