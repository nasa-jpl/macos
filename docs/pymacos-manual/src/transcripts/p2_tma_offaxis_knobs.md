    PARAMS = {
        "MODEL": 256,                          # diffraction grid model size
        "LAM": 2.3e-6,                         # j18mono band (2.3 um)
        "D": 6.605,                            # aperture (m)
        "R": [15.879722, 1.778913, 3.016227],  # |radii| m: M1 concave, M2 CONVEX, M3 concave
        "TBET": [7.169041556, 7.965313479],    # M1->M2, M2->M3 (m, along the folded chief ray)
        "FOV_ARCMIN": 2.0,                     # design HALF-field (arcmin)
        "NMAP": 7,                             # WFE field-map / aperture-scan grid
        "DIFFRACTION_LIMIT": 0.07,             # ~lambda/14 (waves)
    }
