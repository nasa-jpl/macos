    ==== run_simulator: <work>/e2e_pie.in ====
    [0] 9 bodies (7 segments), T = 50 frames, dt = 10 s
        states: x 54x50, z 56x50, g 42x50;  sim Rx <work>/s4/s4_grid.in
        OPD reference chief (the harvest's), piston removed on both sides
      UNITS ---------------------------------------------------------------
        deck                 BaseUnits = m (1 m), WaveUnits = m (1 m)
        wavefront (OPD)      m, printed as nm (SI on any deck)
        rotations            rad
        translations         m
        inputs               ts.x rad and m; ts.z, ts.g BaseUnits of the surface; meas_noise, state_prior SI; wavelengths in WaveUnits
        The sensitivities file holds the OPD in the deck's BaseUnits; it is converted on load.
      ---------------------------------------------------------------------
    [1] baseline on <work>/s4/s4_grid.in: 666 rays in pupil; psf @ elt 17, peak 1.15e+05;
        COMPOSE band [4.85e-07 5e-07 5.15e-07] WaveUnits, 128 px @ 2.08 um; (grid Rx: no metrology) engine l model-only
        exit pupil: placed by the finder, as in the harvest; engine baseline less the harvest's nominal map:
        0 nm rms, 0 nm PV (mean removed)
    [2] channels in motion: 48 rigid, 21 zernike, 42 grid
    [3] pass 1 (uncorrected): 10 20 30 40 50 done
        initial wavefront control @ frame 2 (t=20 s): uncorrected w rms 99.54 um (PV 638.8) -> predicted residual 20.09 nm (PV 197.3)
        (u on 8 bodies, ridge 0.0003, 21/48 directions with sv > lam, |u| max 0.0001351)
        wfc iteration 2: engine residual 1189 nm rms (PV 4900) -> update |du| max 7.383e-06
        wfc iteration 3: engine residual 20.54 nm rms (PV 172.2) -> update |du| max 6.603e-06
    [3b] metrology loop ON (RBCS weighted-LS estimator + pose-error controller):
         R_meas = (H'N^-1 H + Rx^-1)^-1 H'N^-1, kp 0.5, rho 0; sensor sigma [1e-12 1e-09] m;
         state prior sigma 2e-11..2e-08 m (auto from drift stats); loop senses figure: 0; meas bias: 0
         WF-maintenance recontrol at t = 400 s (reset ridge 1e-05)

    [4]   t(s)  rms_unc(nm)  pv_unc(nm) rms_corr(nm) pv_corr(nm)   w_rel   S_unc  S_corr  S_bb   |l|max(nm) |e|max(nm)  l_rel
             0    9.953e+04   6.388e+05    9.953e+04   6.388e+05     null   0.000   0.000     nan           0          0  null
            20    9.954e+04   6.388e+05        19.99       169.2  1.19e-02   0.000   0.939     nan           0          0  null
           390    9.954e+04    6.39e+05        49.14       408.5  1.19e-02   0.001   0.702     nan        12.3       12.4  null
           400    9.954e+04    6.39e+05        25.92       169.8  1.19e-02   0.001   0.900     nan        15.1       10.8  null
           500    9.954e+04   6.391e+05        32.92       229.2  1.19e-02   0.001   0.844     nan        19.7       14.5  null
