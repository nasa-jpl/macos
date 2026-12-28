    def triplet(EFL_MM=100, FNUM=5, HALF_FIELD=20, CROWN='SK16', FLINT='F4', PETZVAL=0.2, T_MM=(5, 2, 5),
                LAMBDA_NM=587.5618, CAL_FIELDS=(0, 0.7, 1), N_CYCLES=3, FLOOR_MM=1.0, NGRID=45, MODEL=128,
                OUTDIR=None, **unknown):
        """The template.  Options by MATLAB's names (see the header); OUTDIR is required.  Returns the dict `out`."""
        # ====================  USER DESIGN CHOICES  ==========================
        #  EFL_MM      focal length (mm)
        #  FNUM        f-number
        #  HALF_FIELD  semi-field (deg)
        #  CROWN       outer elements (Taylor's classic pair: SK16 / F4)
        #  FLINT       central element
        #  PETZVAL     Petzval sum x EFL (0 = flat; 0.2-0.3 is the classic compromise)
        #  T_MM        centre thicknesses (mm)
        #  LAMBDA_NM   design wavelength (d); color is set by the seed
        #  CAL_FIELDS  CALIB fields as fractions of HALF_FIELD
        #  N_CYCLES    CALIB cycles (a radii round + a spacings round each)
        #  FLOOR_MM    smallest axial gap, glass or air (mm)
        #  NGRID, MODEL, OUTDIR
        # =====================================================================
