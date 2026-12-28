# t4smoke -- offset_imager run

2026-12-25 23:37:44.  EPD 200 mm, F/2.5 (EFL 0.500 m held as an identity), lambda 1.00 um, box 10x10° offset +12°, spacings [-0.1 0 1.1] m, model 256, nGridpts 21.

Every WFE number below: strict RMS WFE, sphere centred on the spot centroid on the stage's frozen FPA, anchored at the exit pupil, piston-only removal (design/src strict kernel); headline = dense-map MAXIMUM over the box.

## S1 coaxial, on-axis box

Metric: strict RMS WFE, centroid reference on the frozen stage FPA, exit-pupil anchor, piston-only removal; dense 3x3 map over the 10x10° box at YAN +0°; solve set 3x3 (solve set != scoring set).

| quantity | value |
|---|---|
| EFL (identity) | 0.500000 m = EPD 200 mm x F/2.5 |
| paraxial BFD | -1.2811 m |
| petzval c1-c2+c3 | -1.110e-16 1/m |
| plate scale | 145.44 um/arcmin |
| stop semi-diameter (traced) | 110.0 mm |
| radii R1..R3 | 1.99891 / -6.69318 / -1.53922 m |
| conics K1..K3 | 11.02 / 7.8204 / 0.051294 |
| solve | s1: 22345.3 -> 7075.5 nm (qmean over solve set), 5 iters |
| **map max** | **9079.6 nm** at XAN -5.0 YAN +5.0 |
| map avg / std / min | 6538.1 / 2869.0 / 571.1 nm |
| exit chief | 180.000° in Y-Z; err 0.000° vs pin -> PASS |
| clearance floor | -122.4 mm (FAIL; gate >= 35 mm; WARN < 50 mm) |

Figures: `d2c_s1_layout.png`, `d2c_s1_map.png`.  Deck: `d2c_s1.in`.

## S2 offset box, FPA tilt/focus refit only

Metric: strict RMS WFE, centroid reference on the frozen stage FPA, exit-pupil anchor, piston-only removal; dense 3x3 map over the 10x10° box at YAN +12°; solve set 3x3 (solve set != scoring set).

| quantity | value |
|---|---|
| EFL (identity) | 0.500000 m = EPD 200 mm x F/2.5 |
| paraxial BFD | -1.2811 m |
| petzval c1-c2+c3 | -1.110e-16 1/m |
| plate scale | 145.44 um/arcmin |
| stop semi-diameter (traced) | 109.3 mm |
| radii R1..R3 | 1.99891 / -6.69318 / -1.53922 m |
| conics K1..K3 | 11.02 / 7.8204 / 0.051294 |
| solve | s2: 21562.9 -> 15778.0 nm (qmean over solve set), 3 iters |
| **map max** | **22950.5 nm** at XAN -5.0 YAN +17.0 |
| map avg / std / min | 14620.4 / 6292.5 / 6529.7 nm |
| exit chief | -180.000° in Y-Z; err 0.000° vs pin -> PASS |
| clearance floor | -122.3 mm (FAIL; gate >= 35 mm; WARN < 50 mm) |

Figures: `d2c_s2_layout.png`, `d2c_s2_map.png`.  Deck: `d2c_s2.in`.

**The cost of the offset:** map max grows 3x (9080 -> 22951 nm) when the box moves 12° off axis with nothing but the FPA allowed to follow.

## S3 symmetric surfaces re-solved at the offset box

Metric: strict RMS WFE, centroid reference on the frozen stage FPA, exit-pupil anchor, piston-only removal; dense 3x3 map over the 10x10° box at YAN +12°; solve set 3x3 (solve set != scoring set).

| quantity | value |
|---|---|
| EFL (identity) | 0.500000 m = EPD 200 mm x F/2.5 |
| paraxial BFD | -1.2796 m |
| petzval c1-c2+c3 | 0.000e+00 1/m |
| plate scale | 145.44 um/arcmin |
| stop semi-diameter (traced) | 110.4 mm |
| radii R1..R3 | 1.79785 / -10.90406 / -1.54338 m |
| conics K1..K3 | 6.3602 / 144.15 / 0.091625 |
| solve | s3: 21562.9 -> 1865.9 nm (qmean over solve set), 5 iters |
| **map max** | **2163.5 nm** at XAN -5.0 YAN +17.0 |
| map avg / std / min | 1856.3 / 200.6 / 1666.9 nm |
| exit chief | -179.956° in Y-Z; err 0.044° vs pin -> PASS |
| clearance floor | -123.6 mm (FAIL; gate >= 35 mm; WARN < 50 mm) |

Figures: `d2c_s3_layout.png`, `d2c_s3_map.png`.  Deck: `d2c_s3.in`.

Conic migration under the bias doctrine (solve at the used field): K = [11.02 7.82 0.05129] -> [6.36 144.2 0.09162].

## S4 + mirror tilt/decenter + radii

Metric: strict RMS WFE, centroid reference on the frozen stage FPA, exit-pupil anchor, piston-only removal; dense 3x3 map over the 10x10° box at YAN +12°; solve set 3x3 (solve set != scoring set).

| quantity | value |
|---|---|
| EFL (identity) | 0.500000 m = EPD 200 mm x F/2.5 |
| paraxial BFD | -1.2517 m |
| petzval c1-c2+c3 | -2.837e-02 1/m |
| plate scale | 145.44 um/arcmin |
| stop semi-diameter (traced) | 110.1 mm |
| radii R1..R3 | 1.91676 / -9.67060 / -1.53025 m |
| conics K1..K3 | 6.4127 / 228.71 / 0.097153 |
| YDE (mm) | -17.941 / +2.956 / +7.865 |
| ADE (deg) | +0.3520 / +0.4072 / -0.1252 |
| solve | s4: 1865.9 -> 187.0 nm (qmean over solve set), 4 iters |
| **map max** | **278.5 nm** at XAN +5.0 YAN +17.0 |
| map avg / std / min | 177.4 / 62.8 / 114.5 nm |
| exit chief | 179.787° in Y-Z; err 0.213° vs pin -> PASS |
| clearance floor | -122.8 mm (FAIL; gate >= 35 mm; WARN < 50 mm) |

Figures: `d2c_s4_layout.png`, `d2c_s4_map.png`.  Deck: `d2c_s4.in`.

## S5 + Zernike departures (aspheres replaced)

Metric: strict RMS WFE, centroid reference on the frozen stage FPA, exit-pupil anchor, piston-only removal; dense 3x3 map over the 10x10° box at YAN +12°; solve set 3x3 (solve set != scoring set).

| quantity | value |
|---|---|
| EFL (identity) | 0.500000 m = EPD 200 mm x F/2.5 |
| paraxial BFD | -1.2523 m |
| petzval c1-c2+c3 | -2.787e-02 1/m |
| plate scale | 145.44 um/arcmin |
| stop semi-diameter (traced) | 110.4 mm |
| radii R1..R3 | 1.92959 / -9.31076 / -1.53018 m |
| conics K1..K3 | 6.6913 / 231.12 / 0.095296 |
| YDE (mm) | -26.070 / +3.283 / +10.420 |
| ADE (deg) | +0.5325 / +0.4252 / -0.1096 |
| solve | s5: 1255.3 -> 108.4 nm (qmean over solve set), 3 iters |
| **map max** | **174.6 nm** at XAN +0.0 YAN +12.0 |
| map avg / std / min | 101.8 / 39.3 / 73.5 nm |
| exit chief | 179.854° in Y-Z; err 0.146° vs pin -> PASS |
| clearance floor | -123.5 mm (FAIL; gate >= 35 mm; WARN < 50 mm) |

Figures: `d2c_s5_layout.png`, `d2c_s5_map.png`.  Deck: `d2c_s5.in`.

## The ladder

| stage | map max (nm) | map avg | map std |
|---|---|---|---|
| s1 | 9079.6 | 6538.1 | 2869.0 |
| s2 | 22950.5 | 14620.4 | 6292.5 |
| s3 | 2163.5 | 1856.3 | 200.6 |
| s4 | 278.5 | 177.4 | 62.8 |
| s5 | 174.6 | 101.8 | 39.3 |
