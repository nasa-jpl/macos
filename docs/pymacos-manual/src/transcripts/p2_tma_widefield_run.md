    Stage 1 -- 2-mirror Ritchey-Chretien, D=1 m, f/8
    ==================================================================
    macos.design.Telescope  (family=ritchey_chretien)
      inputs [user]:  D=1 m  system f/8  primary f/2  BFD=0.25 m
      derived(layout): EFL=8 m  f1=2 m  m=4  beta=0.125
      quantity          value          units   [provenance]
      R1                    4              m   [derived(ritchey_chretien)]
      R2                  1.2              m   [derived(ritchey_chretien)]
      M1_M2_sep           1.55              m   [derived(ritchey_chretien)]
      BFD                0.25              m   [derived(ritchey_chretien)]
      K1           -1.0362903                  [derived(ritchey_chretien)]
      K2           -3.1600956                  [derived(ritchey_chretien)]
      k_ratio           0.225                  [derived(ritchey_chretien)]
      p_ratio             0.3                  [derived(ritchey_chretien)]
      3 elements:
        1  M1         Reflector  Vpt=[ 0  0  0]  [derived(ritchey_chretien)]
        2  M2         Reflector  Vpt=[ 0  0 -1.55]  [derived(ritchey_chretien)]
        3  FP         FocalPlane Vpt=[ 0  0  0.25]  [derived(ritchey_chretien)]

     Stage 2 -- 3-mirror Korsch TMA, D=1 m, f/8 (Seidel-seeded)
    ------------------------------------------------------------------
    macos.design.Telescope  (family=tma, 3 mirrors)
      inputs [user]:  D=1 m
      derived(layout): EFL=8 m  (f/8)  focus=2 m
      mirror         R (m)       conic K   spacing (m)
      M1                 8     -0.984127             3   [seidel]
      M2                 2     -0.814815           4.5   [seidel]
      M3                 4     -0.026455             2   [seidel]
      4 elements:
        1  M1         Reflector  Vpt=[ 0  0  0]  [derived(tma+seidel)]
        2  M2         Reflector  Vpt=[ 0  0 -3]  [derived(tma+seidel)]
        3  M3         Reflector  Vpt=[ 0  0  1.5]  [derived(tma+seidel)]
        4  FP         FocalPlane Vpt=[ 0  0 -0.5]  [derived(tma)]

     Stage 3 -- multi-field conic optimization (0 - 20 arcmin)
    ------------------------------------------------------------------

     Stage 4 -- residual RMS wavefront error vs field
    ------------------------------------------------------------------
      field(arcmin)   RC 2-mirror(lambda)   TMA 3-mirror(lambda)   gain
           0.0              0.6300                0.0329          19.2x
           2.0              0.6050                0.0318          19.0x
           5.0              0.5037                0.0270          18.7x
          10.0              0.2463                0.0249           9.9x
          15.0              0.6822                0.0600          11.4x
          20.0              1.5999                0.1200          13.3x

      well-corrected field (< 0.10 lambda RMS):  RC <= 0' ,  TMA <= 15'
      => the 3rd mirror's conic nulls field astigmatism the RC cannot:
         the 2-mirror walls at ~0.5-1.6 lambda; the TMA holds the field.
