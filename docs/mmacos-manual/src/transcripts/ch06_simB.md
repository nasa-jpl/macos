    ==== run_simulator: <thread>/e2e_pie.in ====
    [0] 9 bodies (7 segments), T = 50 frames, dt = 10 s
        states: x 54x50, z 56x50, g 42x50;  sim Rx <thread>/s4_grid.in
        OPD reference chief (the harvest's), piston removed on both sides
      UNITS ---------------------------------------------------------------
        deck                 BaseUnits = m (1 m), WaveUnits = m (1 m)
        wavefront (OPD)      m, printed as nm (SI on any deck)
        rotations            rad
        translations         m
        inputs               ts.x rad and m; ts.z, ts.g BaseUnits of the surface; meas_noise, state_prior SI; wavelengths in WaveUnits
        The sensitivities file holds the OPD in the deck's BaseUnits; it is converted on load.
      ---------------------------------------------------------------------
    [1] baseline on <thread>/s4_grid.in: 11950 rays in pupil; psf @ elt 17, peak 5.73e+03;
        COMPOSE band [4.85e-07 5e-07 5.15e-07] WaveUnits, 128 px @ 2.21 um; (grid Rx: no metrology) engine l model-only
        exit pupil: placed by the finder, as in the harvest; engine baseline less the harvest's nominal map:
        < 0.001 nm rms, < 0.01 nm PV (mean removed)
    [2] channels in motion: 48 rigid, 21 zernike, 42 grid
    [3] pass 1 (uncorrected): 10 20 30 40 50 done
        initial wavefront control @ frame 2 (t=20 s): uncorrected w rms 100.3 um (PV 533.3) -> predicted residual 20.3 nm (PV 669.2)
        (u on 8 bodies, ridge 0.0003, 21/48 directions with sv > lam, |u| max 0.0001355)
        wfc iteration 2: engine residual 1235 nm rms (PV 4449) -> update |du| max 6.617e-06
        wfc iteration 3: engine residual 19.03 nm rms (PV 268.8) -> update |du| max 5.904e-06
    [3b] metrology loop ON (RBCS weighted-LS estimator + pose-error controller):
         R_meas = (H'N^-1 H + Rx^-1)^-1 H'N^-1, kp 0.5, rho 0; sensor sigma [1e-12 1e-09] m;
         state prior sigma 2.1e-11..2.1e-08 m (auto from drift stats); loop senses figure: 0; meas bias: 0
         WF-maintenance recontrol at t = 400 s (reset ridge 1e-05)

    [5] final: rms WFE 1.003e+05 nm (PV 5.332e+05) uncorrected vs 31.39 nm (PV 330) corrected;
        Strehl 0.0000 uncorrected vs 0.8589 corrected (0.9743 broadband); worst w_rel 1.23e-02
        m bars are the LINEAR measurement model (grid Rx declares no metrology;
        the engine METcalc/Hx hold met/sensor points rigid for figure states)

    artifacts: s7B_sim.mat, frames in s7B_sim_frames/, s7B_sim.gif, this report
