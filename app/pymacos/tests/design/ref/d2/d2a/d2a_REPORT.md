# t4smoke -- offset_imager run

2026-12-28 17:02:41.  EPD 200 mm, F/2.5 (EFL 0.500 m held as an identity), lambda 1.00 um, box 10x10° offset +12°, spacings [-0.1 0 1.1] m, model 256, nGridpts 21.

Every WFE number below: strict RMS WFE, sphere centred on the spot centroid on the stage's frozen FPA, anchored at the exit pupil, piston-only removal (design/src strict kernel); headline = dense-map MAXIMUM over the box.

## S1 coaxial, on-axis box

Metric: strict RMS WFE, centroid reference on the frozen stage FPA, exit-pupil anchor, piston-only removal; dense 5x5 map over the 10x10° box at YAN +0°; solve set 3x3 (solve set != scoring set).

| quantity | value |
|---|---|
| EFL (identity) | 0.500000 m = EPD 200 mm x F/2.5 |
| paraxial BFD | -1.2815 m |
| petzval c1-c2+c3 | -1.110e-16 1/m |
| plate scale | 145.44 um/arcmin |
| stop semi-diameter (traced) | 109.2 mm |
| radii R1..R3 | 2.14558 / -5.41235 / -1.53648 m |
| conics K1..K3 | 25.918 / 3.8957 / 0.081585 |
| solve | s1: 22345.3 -> 22.3 nm (qmean over solve set), 7 iters |
| **map max** | **31.1 nm** at XAN -5.0 YAN -5.0 |
| map avg / std / min | 14.9 / 7.5 / 8.5 nm |
| exit chief | 180.000° in Y-Z (report-only; no pin) |
| clearance floor | -121.5 mm (FAIL; gate >= 35 mm; WARN < 50 mm) |

Figures: `d2a_s1_layout.png`, `d2a_s1_map.png`.  Deck: `d2a_s1.in`.

## S2 offset box, FPA tilt/focus refit only

Metric: strict RMS WFE, centroid reference on the frozen stage FPA, exit-pupil anchor, piston-only removal; dense 5x5 map over the 10x10° box at YAN +12°; solve set 3x3 (solve set != scoring set).

| quantity | value |
|---|---|
| EFL (identity) | 0.500000 m = EPD 200 mm x F/2.5 |
| paraxial BFD | -1.2815 m |
| petzval c1-c2+c3 | -1.110e-16 1/m |
| plate scale | 145.44 um/arcmin |
| stop semi-diameter (traced) | 109.2 mm |
| radii R1..R3 | 2.14558 / -5.41235 / -1.53648 m |
| conics K1..K3 | 25.918 / 3.8957 / 0.081585 |
| solve | s2: 61153.8 -> 499.8 nm (qmean over solve set), 3 iters |
| **map max** | **895.4 nm** at XAN +5.0 YAN +17.0 |
| map avg / std / min | 298.8 / 293.7 / 32.8 nm |
| exit chief | -175.208° in Y-Z (report-only; no pin) |
| clearance floor | -122.7 mm (FAIL; gate >= 35 mm; WARN < 50 mm) |

Figures: `d2a_s2_layout.png`, `d2a_s2_map.png`.  Deck: `d2a_s2.in`.

**The cost of the offset:** map max grows 29x (31 -> 895 nm) when the box moves 12° off axis with nothing but the FPA allowed to follow.

## S3 symmetric surfaces re-solved at the offset box

Metric: strict RMS WFE, centroid reference on the frozen stage FPA, exit-pupil anchor, piston-only removal; dense 5x5 map over the 10x10° box at YAN +12°; solve set 3x3 (solve set != scoring set).

| quantity | value |
|---|---|
| EFL (identity) | 0.500000 m = EPD 200 mm x F/2.5 |
| paraxial BFD | -1.2814 m |
| petzval c1-c2+c3 | -1.110e-16 1/m |
| plate scale | 145.44 um/arcmin |
| stop semi-diameter (traced) | 108.9 mm |
| radii R1..R3 | 2.12355 / -5.56297 / -1.53688 m |
| conics K1..K3 | 25.256 / 10.291 / 0.082013 |
| solve | s3: 61153.8 -> 127.1 nm (qmean over solve set), 7 iters |
| **map max** | **165.8 nm** at XAN +0.0 YAN +12.0 |
| map avg / std / min | 116.8 / 28.5 / 57.4 nm |
| exit chief | -177.899° in Y-Z (report-only; no pin) |
| clearance floor | -121.8 mm (FAIL; gate >= 35 mm; WARN < 50 mm) |

Figures: `d2a_s3_layout.png`, `d2a_s3_map.png`.  Deck: `d2a_s3.in`.

Conic migration under the bias doctrine (solve at the used field): K = [25.92 3.896 0.08158] -> [25.26 10.29 0.08201].

## S4 + mirror tilt/decenter + radii

Metric: strict RMS WFE, centroid reference on the frozen stage FPA, exit-pupil anchor, piston-only removal; dense 5x5 map over the 10x10° box at YAN +12°; solve set 3x3 (solve set != scoring set).

| quantity | value |
|---|---|
| EFL (identity) | 0.500000 m = EPD 200 mm x F/2.5 |
| paraxial BFD | -1.2566 m |
| petzval c1-c2+c3 | -2.462e-02 1/m |
| plate scale | 145.44 um/arcmin |
| stop semi-diameter (traced) | 109.1 mm |
| radii R1..R3 | 2.17092 / -5.89393 / -1.52690 m |
| conics K1..K3 | 25.628 / 18.129 / 0.084347 |
| YDE (mm) | -16.084 / +4.042 / +8.681 |
| ADE (deg) | +0.2714 / +0.3047 / -0.1114 |
| solve | s4: 127.1 -> 168.1 nm (qmean over solve set), 3 iters |
| **map max** | **253.3 nm** at XAN +5.0 YAN +17.0 |
| map avg / std / min | 129.6 / 46.8 / 64.1 nm |
| exit chief | -178.371° in Y-Z (report-only; no pin) |
| clearance floor | -122.1 mm (FAIL; gate >= 35 mm; WARN < 50 mm) |

Figures: `d2a_s4_layout.png`, `d2a_s4_map.png`.  Deck: `d2a_s4.in`.

## S5 + Zernike departures (aspheres replaced)

Metric: strict RMS WFE, centroid reference on the frozen stage FPA, exit-pupil anchor, piston-only removal; dense 5x5 map over the 10x10° box at YAN +12°; solve set 3x3 (solve set != scoring set).

| quantity | value |
|---|---|
| EFL (identity) | 0.500000 m = EPD 200 mm x F/2.5 |
| paraxial BFD | -1.2786 m |
| petzval c1-c2+c3 | -6.044e-04 1/m |
| plate scale | 145.44 um/arcmin |
| stop semi-diameter (traced) | 107.1 mm |
| radii R1..R3 | 2.87327 / -3.25916 / -1.52563 m |
| conics K1..K3 | 32.011 / 6.9893 / 0.083693 |
| YDE (mm) | -26.773 / +4.484 / +17.221 |
| ADE (deg) | +0.4919 / +0.2460 / +0.0009 |
| solve | s5: 28247.9 -> 11855.5 nm (qmean over solve set), 7 iters |
| **map max** | **13141.8 nm** at XAN +0.0 YAN +7.0 |
| map avg / std / min | 11915.5 / 932.7 / 10331.8 nm |
| exit chief | -179.102° in Y-Z (report-only; no pin) |
| clearance floor | -120.0 mm (FAIL; gate >= 35 mm; WARN < 50 mm) |

Figures: `d2a_s5_layout.png`, `d2a_s5_map.png`.  Deck: `d2a_s5.in`.

## The ladder

| stage | map max (nm) | map avg | map std |
|---|---|---|---|
| s1 | 31.1 | 14.9 | 7.5 |
| s2 | 895.4 | 298.8 | 293.7 |
| s3 | 165.8 | 116.8 | 28.5 |
| s4 | 253.3 | 129.6 | 46.8 |
| s5 | 13141.8 | 11915.5 | 932.7 |
