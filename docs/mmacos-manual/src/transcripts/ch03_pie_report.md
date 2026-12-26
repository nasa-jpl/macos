    ==== run_segmentation: <thread>/s2_instrument.in (elt 1, Pie rings=1, gap 0.025) ====
    [0] parent: 1185 src rays, 1168 pass
        parent wavefront at the exit pupil: rms 1.966e-08, PV 7.776e-08 (BaseUnits)

    [1] 7 segments, width 1.333 flat-to-flat, 17 elements
        parent obscurations carried onto the center segment: 1
          Seg1     center [        +0         +0 -6.079e-07]  lMon 0.7698
          Seg2     center [   -0.6667     +1.155   -0.06378]  lMon 0.7698
          Seg3     center [   +0.6667     +1.155   -0.06378]  lMon 0.7698
          Seg4     center [    +1.333         +0   -0.06349]  lMon 0.7698
          Seg5     center [   +0.6667     -1.155    -0.0632]  lMon 0.7698
          Seg6     center [   -0.6667     -1.155    -0.0632]  lMon 0.7698
          Seg7     center [    -1.333         +0   -0.06349]  lMon 0.7698
        bare segmented: 12128 src rays, 11950 pass
        bare wavefront at the exit pupil: rms 1.979e-08, PV 7.861e-08 (BaseUnits; rms +0.64% vs parent)
    [3] physical apertures (pad 0): 11950 pass (bare 11950) -- 0 gap/rim rays clip
        first-fail elements 1
        apertured wavefront at the exit pupil: rms 1.979e-08, PV 7.861e-08 (BaseUnits; rms +0.64% vs parent)
        footprint/aperture figure: <thread>/e2e_pie_footprints.png
    [4] standard views: <thread>/e2e_pie_views.png
    [5] artifact <thread>/e2e_pie.in: standalone reload 17 elts, 11950/12128 rays pass -> VERIFIED
