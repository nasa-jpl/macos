    ==== run_compare: <work>/e2e_pie.in ====
    [0] 9 bodies (7 segments), channels [x z grid]; met Rx <work>/s6/met/e2e_pie_metopt.in
        jac: center field 666 x 54 x-cols; dedx 72x54; dldx 48x54
        baseline: 666 OPD pixels (jac mask mismatch 0 px), 48 met beams, 72 edge rows
        OPD reference: chief (the harvest's), piston removed on both sides
        exit pupil: placed by the finder, as in the harvest; engine baseline less the harvest's nominal map:
        0 nm rms, 0 nm PV (mean removed, 666 rays)

       (the table of every poke: e2e_pie_compare_report.txt)

    [3] worst engine-vs-linear agreement per channel:
        x     ( 54 pokes): w 2.98e-03 (Seg 2 Rz +100 nrad), l 1.18e-06, e 5.74e-08
        z     ( 56 pokes): w 9.36e-04 (Seg 4 Z8 +100 nm), l     null, e     null
        grid  ( 42 pokes): w 1.48e-02 (Seg 2 G5 +100 nm), l     null, e     null
        (4 poke(s) below the 0.001 nm response floor -- no physical
         response, engine delta is FD noise; rel = null)
        (rel = engine-vs-linear residual over the engine response;
         at these poke sizes this measures the linearization error.
         z/grid l/e: the LINEAR side shows the dmdz/dmdgrid figure-
         sensing model (mode shape at each mount point); the ENGINE
         METcalc/Hx hold met and sensor points RIGID, so its bars
         read zero -- a known engine-model gap, not a failure.)
        dmdz: |l| model up to 409.5 nm, |e_piston| up to 92.97 nm per 100 nm figure
        dmdgrid: |l| model up to 475.5 nm, |e_piston| up to 329.4 nm per 100 nm figure
        NOTE (grid w rel): the truth is a plain forward poke at 100 nm;
        the harvest Jacobian is central-FD at 1e-06 (BaseUnits).  The
        engine's grid-surface response is NOT proportional across
        sub-um amplitudes on metre-based prescriptions (central FD at
        the harvest delta reproduces the Jacobian to ~2e-5; forward
        100 nm deviates ~15-25% on e2e, <5% on the mm fixture) --
        flagged for engine review (FreeForm grid intersection path,
        2026-07-19).  x and z channels do not show this.
        control u = bodies [1 2 3 4 5 6 7 8] -> dwdu 3326 x 48 (multi-field stack) for the simulator
