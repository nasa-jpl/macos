    ====================================================================
     3+1 coronagraph front end | D=6.61 m f/20 | 30" patch | j18 parent
    ====================================================================

    [1] TMA: axial 0.0041 waves; K=[-0.9960 -1.6502 -0.7348]; M3->focus 4.862 m
    [2] 3+1 coaxial, conics carried: 0.0303 waves on-axis at FP2
    [3] compact section (0.84 D) + axial refigure: 0.1207 waves
    [4] 30"-dia patch balance: worst 0.0029 waves
    [5] clearance: 5/5 clear -> UNOBSCURED
    exit-pupil surface @ elt 6  vertex [-0.000 0.045 -4.308] m  diam 31.2 mm
      defocus +0.135  astig [-0.076 -0.000]  coma [-0.000 +0.000]  sph +0.000  (mm)
      sag 0.750 mm RMS (1.781 P-V)  fit resid 0.000 mm  chief-vs-FEX 4.5e-04 m
    [6] relayed pupil: dia 31.2 mm, defocus +0.135 mm, astig 0.076 mm   (bare TMA: +0.7 / 1.1)

    aoi_report  (limit 15 deg, 11 field(s))
      mirror   chief(deg)        min        max  SPREAD(deg)   ok
      M1            19.34       8.13      29.03        20.90   ** >limit
      M2            22.00       9.23      33.22        23.99   ** >limit
      M3             1.29       0.33       2.23         1.89   yes
      M4             0.12       0.00       0.69         0.69   yes
    [7] worst AOI spread 24.0 deg -- OUT of the 15-deg preference on
        M1/M2 (f/1.2 parent; see tma_3plus1_aoi_search.py).
    [8] saved: <out>/tma_3plus1.in
               + <out>/tma_3plus1.json
        layout: tma_3plus1_layout.png
