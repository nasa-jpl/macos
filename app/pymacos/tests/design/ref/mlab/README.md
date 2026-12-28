# ref/mlab: how MATLAB's arithmetic rounds

Known answers for `pymacos/design/mlab.py` and `pymacos/design/telescope/mlinalg.py`: the order in which MATLAB adds, so that
Python can give its last bit. MATLAB R2026a Update 2, Linux, x86-64 (AVX2), Intel MKL 2025.0.1, 2026-12-26. No
engine. Each file comes from a fixed random seed: a second run gives the same file.

| File | Made by | Holds |
|---|---|---|
| `mlab_sum.mat` | `export_mlab_sum.m` | `sum`, `mean`, `sum(x.^2)`, `var`, `cumsum` of 183 vectors of 1 to 20,000 numbers; `sum` and `mean` along both dimensions of four matrices |
| `mlab_small.mat` | `export_mlab_small.m` | 3,000 random cases of the small-vector arithmetic: `a.'*b`, `dot`, `sum(a.*b)`, a row times a matrix, a matrix times a vector, a matrix product, `norm`, `vecnorm`, `hypot`, `cross`, and the degree and inverse trigonometric functions |
| `mlab_rows.mat` | `export_mlab_rows.m` | `sum(A, 2)` and `mean(A, 2)` of twenty matrices of 3 and 7 rows and 100 to 4,097 columns |
| `mlab_text_empty.mat` | `export_mlab_text_empty.m` | 34 `sprintf` cases with an EMPTY argument (an empty text, an empty array) in each place, as character codes |
| `mlab_std.mat` | `export_mlab_std.m` | `std`, `var`, `std(x, 1)`, `rms` of 192 vectors of 2 to 20,000 numbers (column and row); `std` and `var` along both dimensions of five matrices |
| `mlab_prod.mat` | `export_mlab_prod.m` | the matrix product of 277 shapes (m x k) times (k x n; 285 sets), 1 to 100 cases a shape; `norm`, `vecnorm`, `dot` of vectors of 2 to 276 numbers |
| `mlab_prodt.mat` | `export_mlab_prodt.m` | a product with a transpose WRITTEN in it, beside the same numbers stored transposed first: `D*r.'`, `D*sum(D.*P, 1).'` (38 widths) and `D*D.'` (93 widths, 2 to 5,000) for D of 3 rows; 24 widths of probes (D all ones but one 2^53) that show where MATLAB cuts the sum |
| `mlab_edge.mat` | `export_mlab_edge.m` | what the first records did not reach: 6,484 powers, 8,628 arguments of `exp` and its relatives, `hypot` and `atan2` at extreme ratios, the trigonometric functions from 1e-320 to 1e300, sums of 20,001 to 100,000 numbers, `sum(A, 2)` of 1 to 100 rows, `linspace`, 146 `sprintf` cases as character codes, `colon` and `max`/`min` at their edges, 4,012 small solves by kind of matrix, 600 inverses, 11 wavefront fits |
| `mlab_solve.mat` | `export_mlab_solve.m` | `A \ b` for 3,000 systems of 2 x 2, 3,000 of 3 x 3 and 3,000 of 3 x 3 with rows of very different scale |
| `mlab_text.mat` | `export_mlab_text.m` | 700 colon ranges (`a:d:b`, `a:b`); 1,062 `sprintf` cases (31 formats by 33 values, then arrays, empties and several arguments); 25 `mat2str`; 13 `max` and `min` with NaN |
| `mlab_powarr.mat` | `export_mlab_powarr.m` | whole powers of an array base: 7,005 bases, the whole exponents -8 ... 12 and 16, each taken on the whole array, one element at a time, with an array exponent and as a scalar's matrix power (the four are the same number in MATLAB); a 40 x 50 matrix base; short arrays of 1 to 17 elements |
| `mlab_trig.mat` | `export_mlab_trig.m` | 4,000 arguments each of `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `hypot`, the degree forms (`sind` ... `atan2d`), `sqrt`, `log`, `log10`, `log2`, `exp`, `expm1`, `log1p`, four powers |
| `mlab_log.mat` | `export_mlab_log.m` | `log`, `log2`, `log10` of 142,309 arguments: 50,000 over 600 decades, 50,000 in [0.5, 2], 40,000 within 1/16 of 1 (the routine's own polynomial there), 1 +- 2^-k with their neighbours, every power of two |
| `mlab_svd.mat` | `export_mlab_svd.m` | `svd(A)`, `[U,S,V] = svd(A, 'econ')` and `pinv(A)` of 27 shapes (3 x N as in `align_focal_plane`, tall N x 3 and N x 4 to 1,184 rows, squares, wide ones), 16 cases a shape, the last four nearly dependent; `info` holds MATLAB's own statement of its linear-algebra library. Read by `probe_mkl.py` (below), not by a test |

## What was measured (the tests hold each line)

| MATLAB | Order | Cases equal |
|---|---|---|
| `sum(x)`, `mean(x)` of a vector, fewer than 44 elements | left to right | all |
| the same, 44 to 88,999 elements | four partial sums (element j to sum j mod 4, the leftover one to three to sums 0, 1, 2), then ((s0+s1)+s2)+s3 | all |
| `sum(A, 1)` | each column by the vector rule | all |
| `sum(A, 2)`, `mean(A, 2)`, 2 rows or more | each row left to right below 2,048 columns; from 2,048 on in blocks of 1,024 columns, the blocks' sums added left to right (2, 4, 5, 16, 100 rows measured) | all |
| `sum(A, 2)`, `mean(A, 2)`, `std(A, 0, 2)` of a matrix of ONE row | the vector rule (`msum`, `mstd`; `mlab.msum_dim`, `mlab.mstd_dim`); the row rule is wrong for 3 of the 4 one-row cases (1 x 100, 1 x 2,048, 1 x 5,000) | 23 of 23 matrices (edge record) |
| `sum(x)`, `mean(x)`, `std(x)` of 20,001 to 88,999 numbers | the four-sum rule | 9 of 9 lengths (edge record) |
| `linspace(a, b, n)` | `mlab.linspace`; an empty 1 x 0 for n < 1 | 90 of 90 |
| `std(x)`, `var(x)`, `std(x, 1)` of a vector (column or row), each column of `std(A, 0, 1)`; `rms(x)` | `sqrt(sum(abs(x - mean(x)).^2)/(n - 1))`, the mean and the sum by the vector rule (`mlab.mstd`); a row of `std(A, 0, 2)` by the row rule (`mlab.rowstd`) | 192 of 192 vectors; 2,672 columns and 1,530 rows: all |
| `a.'*b` and `dot(a, b)`, two 3-vectors | p1 = a1 b1, ...: (p2 + p3) + p1 | 3000 of 3000 |
| `sum(a.*b)` | (p1 + p2) + p3 | 3000 of 3000 |
| a 3 x 3 matrix times a vector; two 3 x 3 matrices | each element (p1 + p2) + p3 | 1800, 1800: all |
| a row of 3 times a 3 x N matrix | N up to 14: each element as `a.'*b`, (p2 + p3) + p1; N from 15 (to 5,000): (p1 + p2) + p3 (`mlinalg.rowtimes3`) | 25 widths, all |
| a matrix of 2 rows or more times a column (`B*c`, `D*s`) | left to right; every dimension at most 14: plain; otherwise each product fused into the sum (a fused multiply-add), to 5,000 rows and 1,023 columns (`mlab.mtimes`) | 127 shapes, all |
| the same with at most 12 rows and 1,024 columns or more (the sum is split among MATLAB's threads: 16 on the machine of the records; another thread count gives other bits in MATLAB itself) | 16 runs of equal length (the first ones one longer), each fused left to right; in each half of the runs, run i + run i+4, then i + i+2, then the two; the halves last | 3 x 1024, 2 x 1024, 3 x 1100, 3 x 1184: all |
| a row of 4 times a column or a matrix | (p1 + p2) + (p3 + p4) | 10 shapes, all |
| two matrices, every dimension at most 5 | each element left to right | 11 shapes, all |
| 3 x k times k x 3, both STORED (`Dt = D.'; D*Dt`), k from 6 (to 1,184) | two fused sums, of the odd and of the even terms, added; an odd last term fused onto the total. More than 256 terms: in blocks (256 terms while 512 or more are left, then two halves, the first the larger), each block so, the blocks' sums left to right | 29 widths, all |
| `X*X.'`, X of 3 rows, the transpose WRITTEN in the product (MATLAB passes it to its product as a flag: a symmetric update, another order than for the same numbers stored transposed; the two differ in MATLAB itself in 69 of 93 widths) | to 9 terms the plain sum left to right; 10 to 39 terms as the stored form; from 40 terms: the terms cut in blocks (one to 256 terms; two halves, the first the larger, to 383; from 384 blocks of 192, the rest last), in a block an element of the first two rows ONE fused sum, an element of the third row or column two fused sums (odd and even terms) over the largest multiple of four terms, added, the one to three terms left fused onto that total; the blocks' sums left to right (`mlab.mtimes(X, X.T, transposed=True)`) | record `prodt`: 93 widths (2 to 5,000), 4,275 elements, all; 24 widths of probes |
| a matrix times a transposed VECTOR written in the product (`D*r.'`, `D*sum(D.*P, 1).'`) | as the same numbers stored as a column: the transpose changes nothing | record `prodt`: 38 widths (2 to 1,184), all, in MATLAB itself and against `mlab.mtimes` |
| a row times a column (`x.'*y`), 2 to 50 terms | the products in adjacent pairs, the pairs' sums left to right; with an odd count the first product stands alone and is added after the first pair (3 terms: (p2 + p3) + p1) | 49 lengths, all |
| `norm(a)`, `vecnorm(A)` of 3-vectors | Python's `math.hypot(a1, a2, a3)` (3.13 here; not shown to be correctly rounded) | 3000 of 3000 |
| `norm(x)`, `vecnorm(X)` of 2 to 276 numbers | `math.hypot(*x)` | 192 of 192 (16 lengths, 2 to 276, record `prod`) |
| `dot(X, Y)` of two matrices, column by column | `mlab.msum` of the products: left to right below 44 terms, four sums from 44 (2 to 276 terms); of 3 rows `mlinalg.sumprod3`, NOT `dot3` (that is `dot(a, b)` of two vectors) | 192 of 192 |
| `sqrt(sum(X.^2, 1))` | the root of `mlab.msum(x.^2)` | 192 of 192 |
| `sqrt(sum(a.^2))` | the root of (s1 + s2) + s3 | 3000 of 3000 |
| `cross(a, b)` | each component one difference of two products | 3000 of 3000 |
| `deg2rad(a)` | a times (pi/180) | 3000 of 3000 |
| `A \ b`, 2 x 2 and 3 x 3 | elimination with partial pivoting, multipliers by division, no fused multiply-add, substitution column by column (`pydesign.mlsolve.solve`); numpy's solve gives the same bits in about half of the cases | 9000 of 9000 |
| the same, a LOWER triangular matrix (a diagonal one too) | forward substitution, no pivoting; the elimination above is wrong for 100 of 250 (2 x 2) and 183 of 250 (3 x 3) lower matrices. Upper, positive definite, symmetric indefinite, permuted triangular and general matrices: the elimination | 4,012 solves of 8 kinds (edge record) |
| the same, a zero pivot | IEEE division (Inf, NaN) and the warning `MATLAB:singularMatrix`; `MATLAB:nearlySingularMatrix` where the reciprocal condition number (1-norm) is below eps | 12 singular cases, values and warnings |
| `A \ b`, a tall matrix | `mlab.lsq` (LAPACK QR with pivoting): every coefficient within 5e-15 relative of MATLAB's (largest measured 8.2e-16), none equal to the bit; `mlab.mtimes(B, c)` with MATLAB's `c` is MATLAB's `B*c` and `mstd` of the residual is MATLAB's `std` | 11 of 11 fits, 6 to 5,000 rows |

## The elementary functions (measured 2026-12-26)

MATLAB's `hypot(x, y)` and `acos` are the classic public library's (fdlibm, Sun 1993): a Python transcription of
`e_hypot.c` gave MATLAB's result in 3,000 of 3,000 cases, and of `e_acos.c` in 3,000 of 3,000 (the C library of
this machine: 2,598 and 2,880). `rad2deg(acos(c))` is that arccosine times (180/pi): 3,000 of 3,000. Against the
C library of the Linux x86-64 machine, of 4,000 arguments each: `sqrt`, `log`, `log10`, `x.^2`, `x.^0.5`, `rad2deg`, `deg2rad` are
equal in all; `sin` 3,872, `cos` 3,858, `tan` 3,873, `asin` 3,862, `acos` 3,843, `atan` 3,982, `atan2` 3,352,
`exp` 3,616, `expm1` 3,998, `log2` 3,988, `log1p` 4,000 (but 3 of 8,627 of the edge record differ),
`x.^1.5` 3,073, `x.^(1/3)` 3,593. `pymacos/design/mlmath.py` holds
the transcriptions (20 functions, the degree forms and `log1p` included), `tests/test_mlmath.py` (the first
record) and `tests/test_mlab_edge.py` (the edge record) hold them against MATLAB.

The edge record (`export_mlab_edge.m`) reached what the first records did not:

| Function | Edge record | Now |
|---|---|---|
| `power` (x.^y) | 6,460 real cases and 24 complex | all 6,460 equal; the 24 complex ones (a negative base, -Inf, with a fractional exponent; (-Inf).^y for y > 0) raise `ValueError` |
| `power`, a whole y | 1,226 cases, 86 differed by fdlibm | the correctly rounded power of the exact x, for finite x and whole y up to 10 in magnitude (recorded: -6 ... 6 and 10): 1,182 of 1,182 finite positive bases |
| `power`, y near 2 and near 0.5, y = +-1 | fdlibm's shortcut tested the high word only: 298 of 595 and 282 of 581 differed | the shortcut needs the low word of y zero too |
| `power`, x = +-0, +-Inf, NaN | 14 of 102 wrong | IEEE, except `NaN.^0` and `1.^NaN` which are NaN (the record) |
| `exp` | 22 of 8,628 differed | the reduction starts at the high word 0x3fd62e42 (fdlibm: above it): 21 mended. **`exp(1)` is NOT**: MATLAB 2.718281828459045, here 2.7182818284590455; no rule found (1 of 8,628 differs; pinned in the test) |
| `expm1` | 8,628 | all equal |
| `log2` | 764 of 8,623 differed, all with x from 1 to 1.5 | log(x)/log(2) for 0.5 <= x < 1.5, the frexp form beyond: 12,628 of 12,628 positive cases of both records; the edge of the range lies between 1.49996 and 1.50021 |
| `log1p` | Python's `math.log1p` differs in 3 of 8,627 | `mlmath.log1p`, fdlibm's `s_log1p.c`: 8,628 and 4,000 of 4,000 |
| `log` | glibc's `log` (Linux x86-64, glibc 2.39) equals MATLAB's in 142,309 of 142,309 arguments of `mlab_log.mat` and in all 12,628 of the two earlier records; on an Apple-silicon Mac `math.log` differs in 12 of 8,628 | MATLAB's `log` is Arm's table-driven `log` (optimized routines, `math/log.c`; in glibc since 2.28) as that C library compiles it: with a fused multiply-add at EVERY product that feeds a sum, not only the one the source writes (`r = fma(z, invc, -1)`). It is not the correctly rounded logarithm (9 of 12,623 recorded arguments differ from a 70-digit one). `mlmath.log` carries out each sum as the library's machine code does (read from the code, 2026-12-27): 142,309 of 142,309 and 12,628 of 12,628, on Linux and on an Apple-silicon Mac. Against that C library itself on Linux: 1,000,000 of 1,000,000 random arguments; un-fusing one product at a time changes 0 to 57 of that million, so several of the fusings could not have been found from any record. A transcription of the source with only its own fused operation gave all 12,628 earlier cases and is wrong in 4 of the 142,309, all within 1/16 of 1: the earlier records could not tell. Python's `math.log` is no longer used; `log2` rests on `mlmath.log` (142,309 of 142,309). MATLAB's `log10` equals that C library's in 142,309 of 142,309; the module has none (nothing calls it) |
| `sqrt`, `rad2deg`, `deg2rad` | 0 of 8,628 and 0 of 4,000 differ | Python's `math` is used (`sqrt` is exact by IEEE); the tests hold it against both records |
| `log10` | glibc's equals MATLAB's in all on Linux x86-64 | not provided: nothing in the library calls it |
| `hypot` | `hypot(Inf, NaN)` NaN (fdlibm Inf): 2 of 4,019 | all equal |
| `atan2`, `atan2d` | `atan2(+-0, +-0)` is +0 for all four sign pairs: 3 of 4,021 | all equal |
| `sin cos tan atan sind cosd tand atand` | 6,150 arguments from 1e-320 to 1e300 | all equal (no fix needed) |
| `asin acos asind acosd`, \|x\| > 1 | MATLAB's result is complex | `ValueError` (not a silent NaN); a NaN stays NaN |

Branches of the fdlibm transcriptions, found by tracing the lines executed over both records (the edge and the trig
record): `hypot`'s re-read of the high words after scaling a subnormal and `expm1`'s k = 1024 ARE reached (and equal
MATLAB's). NOT reached by any record: `hypot`'s block for an Inf argument with a second argument of the same size (the
record has Inf only with 1 and with NaN, which return earlier); `power`'s whole branch for |y| above 2**31 (and its
exact over- and underflow ties), transcribed from the source; a whole y above 10 in magnitude; the two `y = +-1`
and `y = 2` shortcut returns (whole y goes to the exact power first); `log1p` of -1, of a NaN, below -1 (MATLAB's
complex result: `ValueError`), of 2**53 and above, and its |f| < 2**-20 branch.

## The library under MATLAB's `svd` and tall backslash (measured 2026-12-27)

MATLAB R2026a says of itself (`version -lapack`): Intel oneMKL 2025.0.1, "CNR branch AVX2", 16 threads on the
machine of these records. numpy and scipy from PyPI bring another library (OpenBLAS). `mlab.lsq` already calls the
LAPACK routines MATLAB's answer points to (through scipy); what differs is the library that carries them out.

| Routines | On PyPI's numpy and scipy (OpenBLAS) | On Intel's public library of MATLAB's version (`pip install mkl==2025.0.1`, loaded by `probe_mkl.py`) |
|---|---|---|
| `[U,S,V] = svd(A, 'econ')`: `dgesdd` (a wide matrix through its transpose) | 0 of 432 whole; a singular vector of a nearly dependent matrix differs by up to 2.8e-4 | 432 of 432 whole (416 with one thread) |
| tall `A \ b`: `dgeqp3`, `dormqr`, `dtrtrs` | 0 of 11 fits whole (within 8.2e-16 relative) | 10 of 11 whole (not the fit of 5,000 rows) |
| `pinv(A)` | 0 of 432 (`numpy.linalg.pinv`; within 3.5e-3 of the largest element for a nearly dependent matrix) | not worked out |

`dgesvd` on the same library gave none of the cases of a first, larger record (1,080 cases, not kept: over the
repository's file size): MATLAB's three-output `svd` is `dgesdd`. On that record the library's strict
reproducibility setting (`MKL_CBWR=AVX2,STRICT`) gave 467 of 1,080 and `COMPATIBLE` none. The library exists for
Intel and AMD processors only: an Apple-silicon Mac cannot use it. The port does not use it (fix list B39).

## What is NOT reproduced

- `x.'*y` of 51 terms or more (probes show 16 interleaved sums; their order was not found); a matrix of 13 rows
  or more and 258 columns or more times a column (MATLAB splits that sum among its threads from a column count
  that depends on the rows: 384 for 16 rows, 258 for 32; only the split for at most 12 rows was worked out);
  3 x 3 times 3 x N from N = 6 (`mlab.mtimes_reproduced` says which shapes are).
- A product with a transpose written in it other than `X*X.'` with X of 3 rows (in the table above): `X*Z.'` of
  two different matrices, `X.'*X`, and `X*X.'` for X of another number of rows are not measured;
  `mlab.mtimes(..., transposed=True)` raises for them.  With that rule both long products of
  `align_focal_plane` over the 1,184 rays of a field are MATLAB's: its foci equal MATLAB's in 13 of the 15
  recorded alignments and differ by one last bit of one component (1.1e-19 m) in two (cause not found).  The
  detector's normal is the third singular vector of the foci (an SVD: not reproduced).
- A least-squares solve over many rows (`\` of a tall matrix, `pinv`) and an SVD: `mlab.lsq` is within 5e-15 relative
  (11 fits), never equal to the bit. So the rms of a wavefront AFTER a fit is removed (`std(w - B*(B\w))`) can differ
  from MATLAB's in its last bit although `std` itself is MATLAB's: three stored rms of 1,184 samples do. A rule for
  `std` found by a search on those stored rms (halves of 280) fitted all eight of them and was wrong for 22 of the 192
  measured vectors; it is not in the library. A square matrix is not `lsq`'s (it raises: MATLAB's is an LU solve,
  `mlsolve.solve` for 2 x 2 and 3 x 3).
- `sum`, `mean`, `std` of 89,000 elements or more (several threads): the four-sum rule is used and no error is
  raised; it differs from MATLAB's in 4 of the 4 recorded lengths (89,000, 89,001, 89,004, 100,000). A split of the
  vector into 2 to 32 threads, each added by the four-sum rule, fitted no single thread count for all four.
- `exp(1)` (1 of 8,628 arguments of the edge record).
- `inv(A)`: not offered. The columns of `solve(A, e_j)` differ from MATLAB's `inv` in 523 of 600 cases.
- A solve of more than 3 x 3 (`mlsolve.solve` raises); `colon` with an infinite step; `sprintf` of `%b` or `%t` with a
  conversion other than `x X o u`; complex numbers anywhere (`TypeError`).
- `norm(x)` and `dot(X, Y)` rest on Python 3.13's `math.hypot` and on `msum`: 192 of 192 vectors of 2 to 276 numbers.
  Another Python's `hypot` may round differently.

Reproduced since the evening of 2026-12-26: the elementary functions (`pydesign.mlmath`, every recorded case but
`exp(1)`), `hypot(x, y)`, and a 2 x 2 or 3 x 3 `A \ b` (`pydesign.mlsolve`, values and warnings, 4,012 of 4,012).
