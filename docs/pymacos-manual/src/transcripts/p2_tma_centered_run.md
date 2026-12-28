    [1] CENTERED: axial 0.0041 | worst ring field 0.0525 waves -> DIFFRACTION-LIMITED

     field(arcmin x,y)     raw    -tilt   -focus  -astig   Z4(nm)  |Z5,6|(nm)
     ( +2.50, +0.00)     0.0224  0.0224  0.0177  0.0002    -23.9      44.2
     ( +1.77, +1.77)     0.0227  0.0227  0.0181  0.0002    -23.9      43.9
     ( +0.00, +2.50)     0.0223  0.0223  0.0175  0.0001    -24.0      43.6
     ( -1.77, +1.77)     0.0227  0.0227  0.0180  0.0002    -24.1      43.7
     ( -2.50, +0.00)     0.0224  0.0224  0.0176  0.0002    -24.1      44.0
     ( -1.77, -1.77)     0.0228  0.0228  0.0182  0.0002    -24.0      44.1
     ( -0.00, -2.50)     0.0224  0.0224  0.0177  0.0002    -23.9      44.2
     ( +1.77, -1.77)     0.0228  0.0228  0.0182  0.0002    -23.9      44.2
     ( +1.25, +0.00)     0.0359  0.0359  0.0045  0.0002    +62.0      11.1
     ( -1.25, +0.00)     0.0359  0.0359  0.0044  0.0002    +61.9      11.0
     worst:               0.0359  0.0359  0.0182  0.0002  (waves @ 1 um)
    [2] ladder: the centered family's residual survives the astig fit
        only at high order -- symmetric anastigmat behaviour.
    [3] clearance: 2/4 optics clear -- the CENTERED price is the
        central obscuration (M2 shadows the pupil).

    [4] SECTION (unobscured, decenter 0.66 D): worst ring field 0.0418 waves

    ================== A/B: 5'-dia circular field @ 1 um ==================
                           worst    -tilt   -focus  -astig    (waves)
     CENTERED (obscured)   0.0525   0.0359  0.0182  0.0002
     SECTION (unobscured)  0.0418   0.0290  0.0182  0.0054
     Read: the section's wavefront collapses once ASTIG is removed --
     the unobscured cut buys its clear pupil with induced field
     astigmatism.  j18's remaining edge is its 2.3 um yardstick
     (divide the waves by 2.3).
    ==========================================================================
    [5] saved: <out>/tma_centered.in
               + <out>/tma_centered.json
        figures: tma_centered_wfe.png + tma_centered_layout.png
