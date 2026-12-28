    def small_camera(DECK='', D_MM=350, EFL_MM=3500, PRIMARY_FNUM=math.nan, PIXEL_UM=13, NPIX=2048,
                     BAND_NM=(500, 700, 900), GLASSES=(), CAL_FIELDS=(0, 0.5, 1), N_ROUNDS=4, NGRID=33, MODEL=128,
                     OUTDIR=None, **unknown):
        """The template.  Options by MATLAB's names (see the header); OUTDIR is required.  Returns the dict `out`."""
        # ====================  USER DESIGN CHOICES  ==========================
        #  DECK          the deck ('' = small_camera.in beside this runner)
        #  D_MM          aperture (mm)
        #  EFL_MM        camera focal length (mm)
        #  PRIMARY_FNUM  primary f-number (NaN = the deck's)
        #  PIXEL_UM      detector pitch (um)
        #  NPIX          pixels across the field (a line array)
        #  BAND_NM       band; the middle entry is the design wavelength
        #  GLASSES       corrector + filter glasses (empty = the catalog matches of the deck's indices)
        #  CAL_FIELDS    CALIB fields as fractions of the half field
        #  N_ROUNDS      stage-4 rounds (CALIB, then the first-order re-solve; the best is kept)
        #  NGRID, MODEL, OUTDIR
        # =====================================================================
