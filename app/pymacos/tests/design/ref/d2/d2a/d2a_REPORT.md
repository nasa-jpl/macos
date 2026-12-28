# t4smoke -- offset_imager run

2026-12-25 22:03:41.  EPD 200 mm, F/2.5 (EFL 0.500 m held as an identity), lambda 1.00 um, box 10x10° offset +12°, spacings [-0.1 0 1.1] m, model 256, nGridpts 21.

Every WFE number below: strict RMS WFE, sphere centred on the spot centroid on the stage's frozen FPA, anchored at the exit pupil, piston-only removal (design/src strict kernel); headline = dense-map MAXIMUM over the box.

## S1 coaxial, on-axis box

Metric: strict RMS WFE, centroid reference on the frozen stage FPA, exit-pupil anchor, piston-only removal; dense 5x5 map over the 10x10° box at YAN +0°; solve set 3x3 (solve set != scoring set).

| quantity | value |
|---|---|
| EFL (identity) | 0.500000 m = EPD 200 mm x F/2.5 |
| paraxial BFD | -1.2812 m |
| petzval c1-c2+c3 | 0.000e+00 1/m |
| plate scale | 145.44 um/arcmin |
| stop semi-diameter (traced) | 108.2 mm |
| radii R1..R3 | 2.38643 / -4.28254 / -1.53247 m |
| conics K1..K3 | 16.567 / 9.8165 / 0.081169 |
| solve | s1: 22345.3 -> 38.6 nm (qmean over solve set), 7 iters |
| **map max** | **57.5 nm** at XAN +0.0 YAN +0.0 |
| map avg / std / min | 41.4 / 8.5 / 30.7 nm |
| exit chief | 180.000° in Y-Z (report-only; no pin) |
| clearance floor | -120.4 mm (FAIL; gate >= 35 mm; WARN < 50 mm) |

Figures: `d2a_s1_layout.png`, `d2a_s1_map.png`.  Deck: `d2a_s1.in`.

## S2 offset box, FPA tilt/focus refit only

Metric: strict RMS WFE, centroid reference on the frozen stage FPA, exit-pupil anchor, piston-only removal; dense 5x5 map over the 10x10° box at YAN +12°; solve set 3x3 (solve set != scoring set).

| quantity | value |
|---|---|
| EFL (identity) | 0.500000 m = EPD 200 mm x F/2.5 |
| paraxial BFD | -1.2812 m |
| petzval c1-c2+c3 | 0.000e+00 1/m |
| plate scale | 145.44 um/arcmin |
| stop semi-diameter (traced) | 108.2 mm |
| radii R1..R3 | 2.38643 / -4.28254 / -1.53247 m |
| conics K1..K3 | 16.567 / 9.8165 / 0.081169 |
| solve | s2: 61945.6 -> 526.8 nm (qmean over solve set), 3 iters |
| **map max** | **939.0 nm** at XAN -5.0 YAN +17.0 |
| map avg / std / min | 323.0 / 304.7 / 39.5 nm |
| exit chief | -175.123° in Y-Z (report-only; no pin) |
| clearance floor | -121.6 mm (FAIL; gate >= 35 mm; WARN < 50 mm) |

Figures: `d2a_s2_layout.png`, `d2a_s2_map.png`.  Deck: `d2a_s2.in`.

**The cost of the offset:** map max grows 16x (57 -> 939 nm) when the box moves 12° off axis with nothing but the FPA allowed to follow.

## S3 symmetric surfaces re-solved at the offset box

Metric: strict RMS WFE, centroid reference on the frozen stage FPA, exit-pupil anchor, piston-only removal; dense 5x5 map over the 10x10° box at YAN +12°; solve set 3x3 (solve set != scoring set).

| quantity | value |
|---|---|
| EFL (identity) | 0.500000 m = EPD 200 mm x F/2.5 |
| paraxial BFD | -1.2810 m |
| petzval c1-c2+c3 | 0.000e+00 1/m |
| plate scale | 145.44 um/arcmin |
| stop semi-diameter (traced) | 107.6 mm |
| radii R1..R3 | 2.47931 / -4.00313 / -1.53106 m |
| conics K1..K3 | 13.88 / 7.6958 / 0.080376 |
| solve | s3: 61945.6 -> 126.0 nm (qmean over solve set), 7 iters |
| **map max** | **164.9 nm** at XAN +0.0 YAN +12.0 |
| map avg / std / min | 115.4 / 28.4 / 56.8 nm |
| exit chief | -177.489° in Y-Z (report-only; no pin) |
| clearance floor | -120.1 mm (FAIL; gate >= 35 mm; WARN < 50 mm) |

Figures: `d2a_s3_layout.png`, `d2a_s3_map.png`.  Deck: `d2a_s3.in`.

Conic migration under the bias doctrine (solve at the used field): K = [16.57 9.816 0.08117] -> [13.88 7.696 0.08038].

## S4 + mirror tilt/decenter + radii

Metric: strict RMS WFE, centroid reference on the frozen stage FPA, exit-pupil anchor, piston-only removal; dense 5x5 map over the 10x10° box at YAN +12°; solve set 3x3 (solve set != scoring set).

| quantity | value |
|---|---|
| EFL (identity) | 0.500000 m = EPD 200 mm x F/2.5 |
| paraxial BFD | -1.2532 m |
| petzval c1-c2+c3 | -2.724e-02 1/m |
| plate scale | 145.44 um/arcmin |
| stop semi-diameter (traced) | 107.3 mm |
| radii R1..R3 | 2.64441 / -3.95162 / -1.51871 m |
| conics K1..K3 | 14.123 / 11.246 / 0.083069 |
| YDE (mm) | -18.243 / +2.830 / +8.574 |
| ADE (deg) | +0.2462 / +0.2567 / -0.1094 |
| solve | s4: 126.0 -> 143.5 nm (qmean over solve set), 4 iters |
| **map max** | **203.9 nm** at XAN -5.0 YAN +17.0 |
| map avg / std / min | 124.3 / 33.8 / 72.6 nm |
| exit chief | -177.928° in Y-Z (report-only; no pin) |
| clearance floor | -120.3 mm (FAIL; gate >= 35 mm; WARN < 50 mm) |

Figures: `d2a_s4_layout.png`, `d2a_s4_map.png`.  Deck: `d2a_s4.in`.

## S5 + Zernike departures (aspheres replaced)

Metric: strict RMS WFE, centroid reference on the frozen stage FPA, exit-pupil anchor, piston-only removal; dense 5x5 map over the 10x10° box at YAN +12°; solve set 3x3 (solve set != scoring set).

| quantity | value |
|---|---|
| EFL (identity) | 0.500000 m = EPD 200 mm x F/2.5 |
| paraxial BFD | -1.2590 m |
| petzval c1-c2+c3 | -2.096e-02 1/m |
| plate scale | 145.44 um/arcmin |
| stop semi-diameter (traced) | 107.5 mm |
| radii R1..R3 | 2.75563 / -3.64677 / -1.51961 m |
| conics K1..K3 | 13.5 / 7.1732 / 0.080503 |
| YDE (mm) | -38.027 / +3.407 / +17.441 |
| ADE (deg) | +0.5914 / +0.2761 / -0.0151 |
| solve | s5: 7699.2 -> 157.2 nm (qmean over solve set), 3 iters |
| **map max** | **240.5 nm** at XAN +0.0 YAN +14.5 |
| map avg / std / min | 166.8 / 51.3 / 96.3 nm |
| exit chief | -178.389° in Y-Z (report-only; no pin) |
| clearance floor | -120.6 mm (FAIL; gate >= 35 mm; WARN < 50 mm) |

Figures: `d2a_s5_layout.png`, `d2a_s5_map.png`.  Deck: `d2a_s5.in`.

## The ladder

| stage | map max (nm) | map avg | map std |
|---|---|---|---|
| s1 | 57.5 | 41.4 | 8.5 |
| s2 | 939.0 | 323.0 | 304.7 |
| s3 | 164.9 | 115.4 | 28.4 |
| s4 | 203.9 | 124.3 | 33.8 |
| s5 | 240.5 | 166.8 | 51.3 |
