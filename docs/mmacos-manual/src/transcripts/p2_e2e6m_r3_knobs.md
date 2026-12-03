        % ---- S1: the 0th-order unobscured layout ----------------------------
        % Picked by s1r_layout_search (s1r_layout_search.txt has the sweep).
        % M1's and M2's folds are the packaging knobs; M3's fold is TIED: it
        % is the fold that leaves no astigmatism linear in field, and
        % s1r_telescope confirms it with the engine.
        P.tel.R_m      = [38.400, 3.800, 4.000];  % M1 concave, M2 CONVEX, M3
        P.tel.T_m      = [17.500, 14.500];        % M1->M2, M2->M3 along the
                                                  % folded chief
        P.tel.tilt_deg = [-5.60, 5.70, 5.7498];   % fold about x; M3's is the
                                                  % first-order tied value
        P.tel.fold_solve = 3;          % the mirror whose fold the engine
                                       % refines for no linear astigmatism
                                       % ([] = keep tilt_deg as typed)
        P.tel.fp_clear_m = 0.05;       % the detector, at its real size (the
                                       % half-diagonal of the design field),
                                       % stands this far from every foreign
                                       % beam
        % round 1's solve knobs, which this solve does not have: the Zernike
        % radius is the zone each mirror's beams use, and there is no conic
        % pre-stage
        P.tel = rmfield(P.tel, {'lmon_mode','lmon_margin','conic_stage','conic_iters'});

        % ---- S3: the back end, at round 1's collimated pupil -----------------
        P.r3.pupil_m  = 0.0473;        % round 1: 1.20 m / f/25.39
        P.r3.fno_first = 16.66;        % this layout's first order (99.95 m / 6 m)
        P.bk.f_oap1   = 0.788;         % = pupil_m * fno_first: the collimator
