    # ====================  USER DESIGN CHOICES  ==========================
    PARAMS = {
        "MODEL": 256,
        # ---- bench parameters (all lengths mm; edit and re-run) ------------
        "F1": 500,          # L1 collimator EFL
        "F2": 250,          # L2 imager EFL
        "D_LENS": 60,       # lens clear diameter
        "N_GLASS": 1.5,
        "R_BAFFLE": 12.5,   # pupil-stop radius -> collimated beam ~ 2*R*F1/D_SB
        "D_SB": 250,        # source -> baffle
        "FILL": 0.95,       # source cone fill of the baffle (<1: no vignetting)
        "BS_T": 8,          # beam-splitter plate thickness
        "D_L1_BS": 150,     # L1 powered surface -> BS
        "D_BS_DM": 250,     # BS -> DM
        "D_BS_F1": 300,     # BS back face -> Fold1
        "D_F1_F2": 300,     # Fold1 -> Fold2
        "D_F2_L2": 200,     # Fold2 -> L2 powered surface
        "DM_TILT": 2e-4,    # Stage-C probe tilt (rad)
    }
    # =====================================================================
