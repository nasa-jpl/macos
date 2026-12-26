    ==== run_simulator: <thread>/e2e_pie.in ====
    [0] 9 bodies (7 segments), T = 50 frames, dt = 10 s
        states: x 54x50;  sim Rx <thread>/e2e_pie_metopt.in
        OPD reference chief (the harvest's), piston removed on both sides
      UNITS ---------------------------------------------------------------
        deck                 BaseUnits = m (1 m), WaveUnits = m (1 m)
        wavefront (OPD)      m, printed as nm (SI on any deck)
        rotations            rad
        translations         m
        inputs               ts.x rad and m; ts.z, ts.g BaseUnits of the surface; meas_noise, state_prior SI; wavelengths in WaveUnits
        The sensitivities file holds the OPD in the deck's BaseUnits; it is converted on load.
      ---------------------------------------------------------------------
    [1] baseline on <thread>/e2e_pie_metopt.in: 11950 rays in pupil; psf @ elt 17, peak 5.73e+03;
        COMPOSE band [4.85e-07 5e-07 5.15e-07] WaveUnits, 128 px @ 2.21 um; engine l cross-checked (corrected leg)
        exit pupil: placed by the finder, as in the harvest; engine baseline less the harvest's nominal map:
        < 0.001 nm rms, < 0.01 nm PV (mean removed)
    [2] channels in motion: 48 rigid, 0 zernike, 0 grid
    [3] pass 1 (uncorrected): 10 20 30 40 50 done
        initial wavefront control @ frame 2 (t=20 s): uncorrected w rms 100.3 um (PV 533.2) -> predicted residual 5.134 nm (PV 55.04)
        (u on 8 bodies, ridge 0.0003, 21/48 directions with sv > lam, |u| max 0.0001353)
        wfc iteration 2: engine residual 1235 nm rms (PV 4400) -> update |du| max 2.004e-06
        wfc iteration 3: engine residual 1.294 nm rms (PV 11.38) -> update |du| max 1.289e-06
    [3b] metrology loop ON (RBCS weighted-LS estimator + pose-error controller):
         R_meas = (H'N^-1 H + Rx^-1)^-1 H'N^-1, kp 0.5, rho 0; sensor sigma [1e-12 1e-09] m;
         state prior sigma 2.1e-11..2.1e-08 m (auto from drift stats); loop senses figure: 1; meas bias: 1
         WF-maintenance recontrol at t = 400 s (reset ridge 0.0003)

    [5] final: rms WFE 1.003e+05 nm (PV 5.332e+05) uncorrected vs 11.82 nm (PV 46.29) corrected;
        Strehl 0.0000 uncorrected vs 0.9781 corrected (0.9800 broadband); worst w_rel 1.23e-02
        engine-l cross-check (corrected leg): worst l_rel 3.47e-05

    artifacts: s7A_sim.mat, frames in s7A_sim_frames/, s7A_sim.gif, this report
