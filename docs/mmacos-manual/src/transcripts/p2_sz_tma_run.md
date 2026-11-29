    [1] M2's fold for no astigmatism linear in field:
        M2 fold    7.0600 deg: astigmatism linear in field   +0.0123 waves at 2 arcmin
        M2 fold    7.5600 deg: astigmatism linear in field   -1.3420 waves at 2 arcmin
        M2 fold    7.0645 deg: astigmatism linear in field   +0.0000 waves at 2 arcmin
        -> fold tilts [-7.20  7.0645  -4.00] deg (3 confocal starts)

    [2] all-sphere baseline (Kc=0, no Zernikes): RMS WFE = 980 waves (uncorrected)
        each mirror figured alone for a sharp axial image:
        M1 alone:    1461.5 -> 0.00003 waves (floor, 30 iterations); beam radius 4.0265 m, zone 4.0269 m, largest coefficient 1.37 mm
        M2 alone:     189.0 -> 0.00004 waves (floor, 14 iterations); beam radius 0.5890 m, zone 0.6067 m, largest coefficient 0.181 mm
        M3 alone:       3.2 -> 0.00004 waves (floor, 18 iterations); beam radius 0.1406 m, zone 0.3090 m, largest coefficient 0.0214 mm
        astigmatism linear in field at 2 arcmin: -0.000 waves (x field), +0.000 waves (y field)
        confocal start: 0.00004 waves on axis; linear astigmatism +0.000 waves at 2'

    [3] field polish (waves RMS @ 1 um), three mirrors, 11 fields:
        +-2': worst 0.6387 -> 0.0353, area-wtd 0.0264 waves -> DIFFRACTION-LIMITED
        image held at weight 5.04e-05: plate scale +0.040 %, chief ray turned 0.375 deg
        M1 departure: largest coefficient 1.3639 mm on a radius of 4.2283 m
        M2 departure: largest coefficient 0.6507 mm on a radius of 0.6370 m
        M3 departure: largest coefficient 0.9191 mm on a radius of 0.3245 m

    [4] detector fitted to 5x5 field foci (+center): tilt 0.374 deg to the chief ray,
        defocus removed +0.039 mm, field-curvature sag -323.3 to +315.2 um

    [5] wavefront on the exit pupil's sphere, piston and tilt fitted out (waves @ 1 um):
          field (arcmin)      RMS      PV
         (+0.00, +0.00)    0.026   0.091
         (+1.00, +0.00)    0.021   0.084
         (+0.00, +1.00)    0.021   0.087
         (+0.00, -1.00)    0.021   0.084
         (+2.00, +0.00)    0.035   0.161
         (+0.00, +2.00)    0.035   0.162
         (+0.00, -2.00)    0.035   0.160
         (+2.00, +2.00)    0.031   0.131
         (+2.00, -2.00)    0.031   0.130

    [6] orthographic layout: <work>/templates/10_telescopes/sz_tma/sz_tma_layout.png

    [7] field scan over +-2' -> WFE map + apertures
        clearance: 4/4 optics clear -> UNOBSCURED

    [8] saved: <work>/templates/10_telescopes/sz_tma/sz_tma.in
               + <work>/templates/10_telescopes/sz_tma/sz_tma.mat
        standalone reload: 6 elts, 1185/1185 rays pass -> VERIFIED

    [9] WFE field map: <work>/templates/10_telescopes/sz_tma/sz_tma_wfe.png

    [10] design report:
