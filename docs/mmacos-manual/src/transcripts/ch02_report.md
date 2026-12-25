    ==================== DESIGN REPORT ====================
     family TMA | D = 4.000 m | lambda = 0.5 um | 11 elements
       M1         R =   14.0000 m  K =  -0.99277  Vpt=[  0.000   0.000   0.000]
       M2         R =    1.6508 m  K =  -1.55244  Vpt=[  0.000   0.000  -6.278]
       FM         Reflector  (flat)        Vpt=[  0.000   0.000   0.300]
       M3         R =    3.2625 m  K =  -0.82077  Vpt=[  2.100   0.000   0.300]
       M4         R = 1000000.0000 m  K =  +0.00000  Vpt=[ -2.079   0.000   0.300]
       M5         R =    2.0000 m  K =  +0.00000  Vpt=[ -0.568  -0.266   0.300]
       M6         R =    1.0000 m  K =  +0.00000  Vpt=[ -1.494   0.153   0.300]
       M7         R =    2.0000 m  K =  +0.00000  Vpt=[ -0.481   0.234   0.300]
       FP_return  Return     (flat)        Vpt=[ -2.445   0.513   0.300]
       ExitPupil  R =    1.8495 m  K =  +0.00000  Vpt=[ -0.609   0.291   0.299]
       FP         FocalPlane (flat)        Vpt=[ -2.445   0.513   0.300]
     -- first order --
       plate-scale EFL at the field point 72.07 m (system EFL 72.04 m) | f/# at M1 1.75 | f/# at FP 18.02
       plate scale 349.4 um/arcsec | lambda/D 25.78 mas
     -- field performance (RMS WFE about the field center) --
       bias +2.8' |    field       raw        PV     -tilt        PV    Strehl
              center     0.039     0.156     0.034     0.132     0.956
          0.50' ring     0.040     0.164     0.036     0.131     0.974
          1.00' ring     0.043     0.230     0.031     0.129     0.985
          1.50' ring     0.044     0.278     0.028     0.122     0.981
          2.00' ring     0.045     0.313     0.037     0.245     0.949
       (waves; the wavefront on the exit pupil's reference sphere, centered on each
        field's chief ray.  raw: mean removed; -tilt: mean and tilt removed.  PV: the
        peak to valley over the same rays as the rms to its left.  A ring's row is
        its worst point by that rms.)
       (Strehl = far-field peak / unaberrated-aperture peak, exact coherent sum over the
        EP-referenced OPD, tilt removed; worst ring point.  PSF products: INT at the FP.)
     -- focal plane --
       FP tilt 2.581 deg wrt the arriving chief ray
       aligned from 25 field foci: defocus removed -0.292 mm; field-curvature
       sag -26.0 to +26.1 um (rms 15.3 um); best-focus blur 1.23e-06 m (center)
     -- exit pupil (add_pupil / FEX) --
       1.849 m from the image, at [ -0.609   0.291   0.299] (elt 10)
     -- packaging / clearance --
       shroud 1.25 x D | train length 6.69 m
       clearance: body-in-beam at M2, FM (FP vs its own pupil-retrace legs excluded)
       M1         AOI   0.1 deg (spread 8.0 deg across the beam)
       M2         AOI   0.2 deg (spread 9.1 deg across the beam)
       FM         AOI  45.0 deg (spread 4.1 deg across the beam)
       M3         AOI   0.4 deg (spread 0.4 deg across the beam)
       M4         AOI   3.9 deg (spread 3.1 deg across the beam)
       M5         AOI   6.6 deg (spread 0.1 deg across the beam)
       M6         AOI  13.7 deg (spread 0.1 deg across the beam)
       M7         AOI   6.1 deg (spread 0.0 deg across the beam)
    =======================================================
     -- stage-2 addendum: the imaging instrument --
       relay: M4 corrector 0.45 m past the telescope focus / M5 collimator / M6 corrector / M7 camera
       relay R = [1e+06 2 1 2] m, K = [0 0 0 0] (M5/M7 solved at the bias point)
       joint solve: CALIB M2/M3/M5/M6 (11 pts) + SVD M4 + polish M2..M6 + M1 common mode (5x5 grid)
       then the detector placed and a closing polish on it: 0.0892 -> 0.0370 -tilt waves
       field-zone lMon (m): [2.1 0.221 0.166 0.0776 0.168 0.0573 0.0611]  (s1: [2.1 0.219 0.137])
       baseline +-2': 0.244 -tilt -> after joint solve 0.0465 raw / 0.0370 -tilt waves (DL)
       bias point 0.0336 -tilt waves | max|coef| [0.00053 0.00084 5e-05 1.3e-06 0.00075 0 0.0007] m
       field center (auto): s1 bias 2' start -0.7' -> adopted 2.8' (chief at the <0.02-waves-region centroid; residual [+0.00 +0.39]'); center scan [dy' raw -tilt]:
         +0.70/0.099/0.071  +0.35/0.063/0.050  +0.00/0.046/0.037  -0.35/0.098/0.086  -0.70/0.227/0.222
       distortion at the detector, um rms: 20.1 after the joint solve -> 20.1 after the M4 field-corrector solve -> 55.9 after the closing polish
    =======================================================
