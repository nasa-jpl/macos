    def doublet(EFL_MM=100, FNUM=5, CROWN='N-BK7', FLINT='F2', T_MM=(6, 2.5),
                LAM_NM=(486.1327, 587.5618, 656.2725), VENDOR_PART='PAC095AR.14', NGRID=63, MODEL=128,
                OUTDIR=None, **unknown):
        """The template.  Options by MATLAB's names (see the header); OUTDIR is required.  Returns the dict `out`."""
        # ====================  USER DESIGN CHOICES  ==========================
        #  EFL_MM       focal length at d (mm)
        #  FNUM         f-number (stop at the first surface)
        #  CROWN        front element (positive)
        #  FLINT        rear element (negative); any catalog name
        #  T_MM         centre thicknesses crown, flint (mm)
        #  LAM_NM       F, d, C (the achromat's pair is F and C)
        #  VENDOR_PART  a lens_catalog part ('' = skip stage 5)
        #  NGRID, MODEL, OUTDIR
        # =====================================================================
