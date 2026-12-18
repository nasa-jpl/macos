    [1] M2's fold for no astigmatism linear in field:
        M2 fold    7.0600 deg: astigmatism linear in field   +0.0082 waves at 1 arcmin
        -> fold tilts [-7.20  7.0600  -4.00] deg (1 confocal starts)

    [2] all-sphere layout: real intermediate focus between M2 and M3 (met injection);
        uncorrected baseline 1920 waves @ 500 nm
        each mirror figured alone for a sharp axial image:
        M1 alone:    2923.0 -> 0.00006 waves (floor, 31 iterations); beam radius 4.0265 m, zone 4.0267 m, largest coefficient 1.37 mm
        M2 alone:     377.6 -> 0.00009 waves (floor, 19 iterations); beam radius 0.5890 m, zone 0.5978 m, largest coefficient 0.173 mm
        M3 alone:       3.2 -> 0.00009 waves (floor, 21 iterations); beam radius 0.0703 m, zone 0.1472 m, largest coefficient 0.00972 mm
        astigmatism linear in field at 1 arcmin: +0.008 waves (x field), +0.008 waves (y field)
        confocal start: 0.00008 waves on axis; linear astigmatism +0.008 waves at 1'

    [3] field polish (waves RMS @ 500 nm), three mirrors, 11 fields:
        +-1': worst 0.5592 -> 0.0593, area-wtd 0.0437 waves -> DIFFRACTION-LIMITED
        image held at weight 5.06e-05: plate scale +0.035 %, chief ray turned 0.583 deg
        M1 departure: largest coefficient 1.7381 mm on a radius of 4.2280 m
        M2 departure: largest coefficient 1.0714 mm on a radius of 0.6277 m
        M3 departure: largest coefficient 0.6843 mm on a radius of 0.1546 m

    [4] true FP from 5x5 field foci (+center): tilt 0.589 deg, defocus removed +0.032 mm,
        field-curvature sag -267.1 to +260.5 um

    [5] clearance (bodies vs beams): 4/4 optics clear -> UNOBSCURED

    [6] saved: <work>/templates/10_telescopes/freeform_unobscured/freeform_unobscured.in
               + <work>/templates/10_telescopes/freeform_unobscured/freeform_unobscured.mat
        standalone reload: 6 elts, 1185/1185 rays pass -> VERIFIED
        figures: wfe + layout + fpmap PNGs in the example dir

    [7] design report:
