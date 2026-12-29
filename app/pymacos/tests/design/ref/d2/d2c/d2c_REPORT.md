# t4smoke -- offset_imager run

2026-12-28 17:08:09.  EPD 200 mm, F/2.5 (EFL 0.500 m held as an identity), lambda 1.00 um, box 10x10° offset +12°, spacings [-0.1 0 1.1] m, model 256, nGridpts 21.

Every WFE number below: strict RMS WFE, sphere centred on the spot centroid on the stage's frozen FPA, anchored at the exit pupil, piston-only removal (design/src strict kernel); headline = dense-map MAXIMUM over the box.

## S1 coaxial, on-axis box

Metric: strict RMS WFE, centroid reference on the frozen stage FPA, exit-pupil anchor, piston-only removal; dense 3x3 map over the 10x10° box at YAN +0°; solve set 3x3 (solve set != scoring set).

| quantity | value |
|---|---|
| EFL (identity) | 0.500000 m = EPD 200 mm x F/2.5 |
| paraxial BFD | -1.2781 m |
| petzval c1-c2+c3 | 0.000e+00 1/m |
| plate scale | 145.44 um/arcmin |
| stop semi-diameter (traced) | 112.1 mm |
| radii R1..R3 | 1.69798 / -17.22657 / -1.54563 m |
| conics K1..K3 | 16.732 / 3.9255 / 0.050228 |
| solve | s1: 22345.3 -> 8372.2 nm (qmean over solve set), 5 iters |
| **map max** | **10466.7 nm** at XAN +5.0 YAN -5.0 |
| map avg / std / min | 7979.3 / 2688.5 / 2730.1 nm |
| exit chief | 180.000° in Y-Z; err 0.000° vs pin -> PASS |
| clearance floor | -124.6 mm (FAIL; gate >= 35 mm; WARN < 50 mm) |

Figures: `d2c_s1_layout.png`, `d2c_s1_map.png`.  Deck: `d2c_s1.in`.

## S2 offset box, FPA tilt/focus refit only

Metric: strict RMS WFE, centroid reference on the frozen stage FPA, exit-pupil anchor, piston-only removal; dense 3x3 map over the 10x10° box at YAN +12°; solve set 3x3 (solve set != scoring set).

| quantity | value |
|---|---|
| EFL (identity) | 0.500000 m = EPD 200 mm x F/2.5 |
| paraxial BFD | -1.2781 m |
| petzval c1-c2+c3 | 0.000e+00 1/m |
| plate scale | 145.44 um/arcmin |
| stop semi-diameter (traced) | 111.2 mm |
| radii R1..R3 | 1.69798 / -17.22657 / -1.54563 m |
| conics K1..K3 | 16.732 / 3.9255 / 0.050228 |
| solve | s2: 16612.0 -> 13206.6 nm (qmean over solve set), 3 iters |
| **map max** | **20390.0 nm** at XAN +5.0 YAN +17.0 |
| map avg / std / min | 11678.3 / 6541.4 / 2954.6 nm |
| exit chief | -180.000° in Y-Z; err 0.000° vs pin -> PASS |
| clearance floor | -124.4 mm (FAIL; gate >= 35 mm; WARN < 50 mm) |

Figures: `d2c_s2_layout.png`, `d2c_s2_map.png`.  Deck: `d2c_s2.in`.

**The cost of the offset:** map max grows 2x (10467 -> 20390 nm) when the box moves 12° off axis with nothing but the FPA allowed to follow.

## S3 symmetric surfaces re-solved at the offset box

Metric: strict RMS WFE, centroid reference on the frozen stage FPA, exit-pupil anchor, piston-only removal; dense 3x3 map over the 10x10° box at YAN +12°; solve set 3x3 (solve set != scoring set).

| quantity | value |
|---|---|
| EFL (identity) | 0.500000 m = EPD 200 mm x F/2.5 |
| paraxial BFD | -1.2785 m |
| petzval c1-c2+c3 | 1.110e-16 1/m |
| plate scale | 145.44 um/arcmin |
| stop semi-diameter (traced) | 111.0 mm |
| radii R1..R3 | 1.72476 / -14.82520 / -1.54502 m |
| conics K1..K3 | 16.246 / 835.71 / 0.064573 |
| solve | s3: 16612.0 -> 6747.8 nm (qmean over solve set), 5 iters |
| **map max** | **8908.4 nm** at XAN +5.0 YAN +17.0 |
| map avg / std / min | 6585.3 / 1561.1 / 5261.2 nm |
| exit chief | 179.904° in Y-Z; err 0.096° vs pin -> PASS |
| clearance floor | -124.1 mm (FAIL; gate >= 35 mm; WARN < 50 mm) |

Figures: `d2c_s3_layout.png`, `d2c_s3_map.png`.  Deck: `d2c_s3.in`.

Conic migration under the bias doctrine (solve at the used field): K = [16.73 3.925 0.05023] -> [16.25 835.7 0.06457].

## S4 + mirror tilt/decenter + radii

Metric: strict RMS WFE, centroid reference on the frozen stage FPA, exit-pupil anchor, piston-only removal; dense 3x3 map over the 10x10° box at YAN +12°; solve set 3x3 (solve set != scoring set).

| quantity | value |
|---|---|
| EFL (identity) | 0.500000 m = EPD 200 mm x F/2.5 |
| paraxial BFD | -1.2786 m |
| petzval c1-c2+c3 | 4.196e-05 1/m |
| plate scale | 145.44 um/arcmin |
| stop semi-diameter (traced) | 111.0 mm |
| radii R1..R3 | 1.72473 / -14.81951 / -1.54503 m |
| conics K1..K3 | 16.246 / 836.27 / 0.064593 |
| YDE (mm) | -0.003 / +0.002 / +0.005 |
| ADE (deg) | +0.0002 / -0.0004 / +0.0003 |
| solve | s4: 6747.8 -> 6714.2 nm (qmean over solve set), 4 iters |
| **map max** | **8856.8 nm** at XAN +5.0 YAN +17.0 |
| map avg / std / min | 6553.6 / 1548.6 / 5235.5 nm |
| exit chief | 179.904° in Y-Z; err 0.096° vs pin -> PASS |
| clearance floor | -124.1 mm (FAIL; gate >= 35 mm; WARN < 50 mm) |

Figures: `d2c_s4_layout.png`, `d2c_s4_map.png`.  Deck: `d2c_s4.in`.

## S5 + Zernike departures (aspheres replaced)

Metric: strict RMS WFE, centroid reference on the frozen stage FPA, exit-pupil anchor, piston-only removal; dense 3x3 map over the 10x10° box at YAN +12°; solve set 3x3 (solve set != scoring set).

| quantity | value |
|---|---|
| EFL (identity) | 0.500000 m = EPD 200 mm x F/2.5 |
| paraxial BFD | -1.2715 m |
| petzval c1-c2+c3 | -7.501e-03 1/m |
| plate scale | 145.44 um/arcmin |
| stop semi-diameter (traced) | 111.2 mm |
| radii R1..R3 | 1.76865 / -13.17023 / -1.54123 m |
| conics K1..K3 | 16.016 / 477.94 / 0.075279 |
| YDE (mm) | -2.710 / -0.089 / +2.798 |
| ADE (deg) | +0.2616 / -0.0816 / +0.0132 |
| solve | s5: 48060.6 -> 34110.2 nm (qmean over solve set), 5 iters |
| **map max** | **37289.1 nm** at XAN +5.0 YAN +17.0 |
| map avg / std / min | 34036.8 / 2398.8 / 31089.7 nm |
| exit chief | 179.961° in Y-Z; err 0.039° vs pin -> PASS |
| clearance floor | -124.6 mm (FAIL; gate >= 35 mm; WARN < 50 mm) |

Figures: `d2c_s5_layout.png`, `d2c_s5_map.png`.  Deck: `d2c_s5.in`.

## The ladder

| stage | map max (nm) | map avg | map std |
|---|---|---|---|
| s1 | 10466.7 | 7979.3 | 2688.5 |
| s2 | 20390.0 | 11678.3 | 6541.4 |
| s3 | 8908.4 | 6585.3 | 1561.1 |
| s4 | 8856.8 | 6553.6 | 1548.6 |
| s5 | 37289.1 | 34036.8 | 2398.8 |
