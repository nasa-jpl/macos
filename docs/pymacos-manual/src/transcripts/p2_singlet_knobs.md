    def singlet(EFL_MM=100, FNUM=5, GLASS='N-BK7', LAMBDA_NM=587.5618, THICK_MM=4, OBJECT_MM=math.inf,
                NGRID=63, MODEL=128, NSCAN=41, OUTDIR=None, **unknown):
        """The template.  Options by MATLAB's names (see the header); OUTDIR is required.  Returns the dict `out`."""
        # ====================  USER DESIGN CHOICES  ==========================
        #  EFL_MM     focal length (mm)
        #  FNUM       f-number EFL / EPD (the stop at the first surface)
        #  GLASS      any name in data/macos_glass_list.txt
        #  LAMBDA_NM  the design wavelength (He d line)
        #  THICK_MM   centre thickness (mm)
        #  OBJECT_MM  object distance in front of the lens (Inf = collimated)
        #  NGRID      rays across the entrance pupil
        #  MODEL      engine model size
        #  NSCAN      lenses in the bending scan (0 = skip the scan and its figure)
        #  OUTDIR     the folder written into
        # =====================================================================
