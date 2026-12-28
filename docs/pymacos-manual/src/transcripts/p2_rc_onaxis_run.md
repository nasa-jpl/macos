    ====================================================================
     On-axis Ritchey-Chretien | D=1.00 m | primary f/2.0 | system f/10.0 | BFD=300 mm
    ====================================================================

    [1] on-axis RC built (3 elements): RMS WFE = 0.0004 waves (aplanat)
    [2] first-order properties:
          EFL = 10.000 m   (f/10.0)        secondary mag m = 5.00
          plate scale = 20.63 arcsec/mm   back focal dist = 300 mm (behind M1)
          central obscuration ~ 0.19 (secondary diam / aperture)

    [3] WFE vs field (as-built RC, +y):
          field(arcmin):   0.0   0.7   1.3   2.0   2.7   3.3   4.0
          WFE  (waves) : 0.000 0.002 0.011 0.025 0.044 0.069 0.100
          diffraction-limited (< 0.07 lambda) out to 3.3 arcmin
    [4] field-balanced (radius+conic over +-4'):
          WFE  (waves) : 0.038 0.035 0.027 0.015 0.013 0.035 0.065
          diffraction-limited out to 4.0 arcmin (was 3.3)

    [5] saved: <out>/rc_onaxis.in
               + <out>/rc_onaxis.json
        WFE-vs-field figure: <out>/rc_onaxis_wfe.png
        layout (YZ side view): <out>/rc_onaxis_layout.png

    --------------------------------------------------------------------
     D=1.00 m | f/10 | EFL 10.00 m | mag 5.0 | central obscuration 0.19
     aplanatic: diffraction-limited on-axis; field-limited by astigmatism
     diffraction-limited out to 4.0 arcmin (field-balanced)
    ====================================================================
