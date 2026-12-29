    # ====================  USER DESIGN CHOICES  ==========================
    PARAMS = {
        "MODEL": 256,
        # ---- parameters (mm) ----------------------------------------------
        "F1": 500, "F2": 250, "D_LENS": 60, "N_GLASS": 1.5,
        "R_BAFFLE": 12.5, "D_SB": 250, "FILL": 0.95,
        "BS_T": 1.5,                # front-coated plate (compensated below)
        "D_L1_BS": 150,
        "D_BS_TO": 250,             # BS -> test optic  (= BS -> PZT, symmetric)
        "D_BS_CMP": 100,            # BS -> compensator plate (test leg)
        "D_RECOMB": 5,              # BS exit -> recombination plane
        "D_RC_L2": 200,             # recomb -> L2
        "R_TO_AP": 30,              # test-optic aperture radius
        # L1/L2 conics: bench_layout optimized values (same conjugates)
        "L1_Kr": 236.866, "L1_Kc": -0.5829,
        "L2_Kr": -124.076, "L2_Kc": -0.5826,
        # the "unknown" figure on the test optic (truth to recover):
        #   A weak SPHERE, sized so the double-pass phase stays within +/-pi
        #   across the pupil -- the PSI arctangent output is WRAPPED, and
        #   keeping the truth inside one branch keeps this example free of 2-D
        #   phase unwrapping.  (A full-scale figure -- many fringes -- works
        #   identically through the interferometer; you then feed the wrapped
        #   phi into a real 2-D unwrapper before the surface fit.)
        #   Two calibration facts established while building this example:
        #   - NULL: with a FLAT test optic the two arms match to ~2.5e-9 rad
        #     -- the compensated-plate balance is exact, so what is recovered
        #     below is genuinely the injected truth.
        #   - TILT: a rigid tilt of the test optic is measured too, but its
        #     phase signature through this folded 45-deg-plate double-pass is
        #     NOT the naive 2*theta*x: it is ~2x larger and carries geometric
        #     cross terms (pupil tilt plus an even astigmatism-like term), so
        #     a tilt big enough for visible fringes wraps the phase.  The
        #     demo therefore injects SPHERE ONLY and uses the fitted tilt
        #     term as a null check; tilt metrology through this geometry (with
        #     an unwrapper + a calibrated tilt model) is a natural extension.
        "R_FIG": -2.0e7,            # weak sphere: sag ~ 13 nm at the edge
        "TILT": 0,                  # rad (see TILT note; 0 = null check)
        "LAM": 6.328e-4,            # mm
        "NFRAME": 7,
    }
    # The MATLAB script keeps the choices from F1 to TILT in the struct P; LAM, NFRAME and MODEL stand alone.
    _P_FIELDS = ("F1", "F2", "D_LENS", "N_GLASS", "R_BAFFLE", "D_SB", "FILL", "BS_T", "D_L1_BS", "D_BS_TO", "D_BS_CMP",
                 "D_RECOMB", "D_RC_L2", "R_TO_AP", "L1_Kr", "L1_Kc", "L2_Kr", "L2_Kc", "R_FIG", "TILT")
    # =====================================================================
