    # ====================  KNOBS  ========================================
    PARAMS = {
        "D": 8.0,                  # aperture diameter (m)  -- e5mono
        "LAM": 1e-6,               # wavelength (m)         -- 1 um
        "MODEL": 256,              # engine model size
        "GRIDN": 41,               # circular ray-grid points (~1200 rays)
        "FOV_ARCMIN": 2.0,         # design HALF-field (arcmin)
        "DIFFRACTION_LIMIT": 0.07,  # "well-corrected" RMS WFE (waves)
        # --- 0th-order all-sphere layout (|radii| m, spacings m, fold tilts deg)
        "R3": 6.0,                 # M3's radius: THE FIELD KNOB.  Longer =
                                   # flatter field and a longer train
                                   # (3 m: 0.12 waves at 2'; 4.5 m: 0.062;
                                   # 6 m: 0.035)
        # None = derived from R3, as MATLAB: R = [51.534, 8.871, R3];  M1 concave, M2 CONVEX, M3 concave.  A value
        # given by the caller is used as given.
        "R": None,
        # None = derived from R3, as MATLAB: TBET = [22.0, 25.0 + R3];  M1->M2; M2->M3 = the intermediate image (25 m
        # past M2) + M3's radius, so M3 images it 1:1.  A value given by the caller is used as given.
        "TBET": None,
        "TILT": [-7.2, 7.06, -4.0],  # fold about x.  M1: e5mono's.  M3: small,
                                   # and turned so M3 comes IN beside M1.
                                   # M2: a starting guess when FOLD_SOLVE = 2
        "FOLD_SOLVE": 2,           # the mirror whose fold is found for no
                                   # linear astigmatism (None = keep TILT as
                                   # typed, and see what [2] reports)
        # --- correction: e5mono's BornWolf Zernike set (piston dropped) = every
        # term even across the fold plane, through radial order 6
        "MODES": [3, 4, 5, 9, 10, 11, 12, 13, 19, 20, 21, 22, 23, 24, 25],
        "ZTYPE": "BornWolf",
        "ITERS": 200,
    }
    # =====================================================================
