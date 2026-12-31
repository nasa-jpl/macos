    ==================== DESIGN REPORT ====================
     family TMA | D = 4.000 m | lambda = 0.5 um | 7 elements
       M1         R =   14.0000 m  K =  -0.99277  Vpt=[  0.000   0.000   0.000]
       M2         R =    1.6508 m  K =  -1.55244  Vpt=[  0.000   0.000  -6.278]
       FM         Reflector  (flat)        Vpt=[  0.000   0.000   0.300]
       M3         R =    3.2625 m  K =  -0.82077  Vpt=[  2.100   0.000   0.300]
       FP_return  Return     (flat)        Vpt=[ -1.627   0.114   0.300]
       ExitPupil  R =    1.7557 m  K =  +0.00000  Vpt=[  0.126   0.030   0.300]
       FP         FocalPlane (flat)        Vpt=[ -1.627   0.114   0.300]
     -- first order --
       plate-scale EFL at the field point 71.97 m (system EFL 71.98 m) | f/# at M1 1.75 | f/# at FP 17.99
       plate scale 348.9 um/arcsec | lambda/D 25.78 mas
     -- field performance (RMS WFE about the field center) --
       bias +2.0' |    field       raw        PV     -tilt        PV    Strehl
              center     0.001     0.003     0.001     0.003     1.000
          0.25' ring     0.001     0.004     0.001     0.004     1.000
          0.50' ring     0.004     0.016     0.004     0.015     0.999
          1.00' ring     0.016     0.062     0.016     0.062     0.989
          2.00' ring     0.067     0.255     0.067     0.251     0.837
       (waves; the wavefront on the exit pupil's reference sphere, centered on each
        field's chief ray.  raw: mean removed; -tilt: mean and tilt removed.  PV: the
        peak to valley over the same rays as the rms to its left.  A ring's row is
        its worst point by that rms.)
       (Strehl = far-field peak / unaberrated-aperture peak, exact coherent sum over the
        EP-referenced OPD, tilt removed; worst ring point.  PSF products: INT at the FP.)
     -- focal plane --
       FP tilt 1.101 deg wrt the arriving chief ray
       aligned from 25 field foci: defocus removed +0.036 mm; field-curvature
       sag -2.8 to +2.8 um (rms 1.6 um); best-focus blur 3.58e-08 m (center)
     -- exit pupil (add_pupil / FEX) --
       1.756 m from the image, at [  0.126   0.030   0.300] (elt 6)
     -- packaging / clearance --
       shroud 1.05 x D | train length 6.69 m
       clearance: body-in-beam at M2 (FP vs its own pupil-retrace legs excluded)
       M1         AOI   0.1 deg (spread 8.0 deg across the beam)
       M2         AOI   0.3 deg (spread 9.2 deg across the beam)
       FM         AOI  45.0 deg (spread 4.1 deg across the beam)
       M3         AOI   1.2 deg (spread 0.5 deg across the beam)
    =======================================================
     -- stage-1 addendum: requested vs achieved --
       requested: D 4.00 m | primary f/1.75 | system f/18 | m2 8
       first-order: EFL 72.00 m (f/18.00); achieved live EFL 71.97 m (f/17.99)
       fold FM at z=+0.300 m -> bench behind M1: M3 [2.10 0.00 0.30], FP [-1.63 0.11 0.30]
       bias sweep [1 2 3 4 6]' -> recommended 2' (least whose folded design clears)
       conic solve (bias point): K = [-0.99277 -1.55244 -0.82077], 0.0427 waves
       freeform:  lMon = [2.097 0.219 0.137] m (field-zone), max|coef| = [5.3e-04 9.0e-04 1.8e-03] m
       bias point 0.0000 waves (DL); worst-field @ +-1': 0.0137 raw / 0.0137 -tilt waves @ 500 nm
       the +-1' spread is the telescope's field differential -- stage 2's instrument widens toward +-2'
       M1 hole r 0.232 m | intermediate focus f/14.0 at z=-0.500 m
    =======================================================
