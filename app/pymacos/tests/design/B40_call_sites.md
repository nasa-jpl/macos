# B40: the platform arithmetic calls of oi/*.py, strict.py, lm.py, drawframe.py (working file; the lead decides if it is kept)

The measurement of the other machine's numbers is now `PYDESIGN_MEASURE=file.csv` with `measure_spread.py`.

Line numbers are those of the files BEFORE the change (copies in the builder's scratch folder). "ML" = the MATLAB line the
call ports. `math.sqrt` of a scalar and `np.sqrt` are correctly rounded on every machine: every `np.sqrt` and `math.sqrt`
is LEFT ALONE (strict.py:28, 30, score.py:79 and 98 keep `np.sqrt`; `mlab.mstd` and the new `math.sqrt(mmean(..))` use `math.sqrt`).
A square written `x * x` equals MATLAB's `x^2` and `x.^2`.

Status: R = replaced; C = left on numpy for cost (lead's ruling); F = formatting / figure / index / ordering only, "not arithmetic that is compared", left alone;
= = left alone because it already is the reproducing rule; N = "no reproducing function", left.

`norm` of a vector of 2 numbers (and of 2 to 276 numbers) is written `mlinalg.normv` (added in the fix round): `math.hypot(*v)` for 2 to 276 finite numbers, numpy's norm otherwise (a vector with a
NaN or an Inf, where `math.hypot(inf, nan)` is Inf).

## geometry.py
| py line | call | ML | replacement | status |
|---|---|---|---|---|
| 23 | `math.sin(math.radians(x))` | MATLAB built-in `sind` (oi_apply_fpa.m:17, oi_deck.m:53-56) | `mlmath.sind` | R |
| 35 | `math.cos(math.radians(x))` | built-in `cosd` (same lines) | `mlmath.cosd` | R |
| 45 | `math.tan(math.radians(x))` | built-in `tand` (oi_close.m:301) | `mlmath.tand` | R |
| 50 | `math.degrees(math.atan2(y, x))` | built-in `atan2d` (oi_close.m:202, 228, 230; oi_gates.m:51) | `mlmath.atan2d` | R |
| 97 | `np.linalg.norm(psi)` | oi_apply_fpa.m:15 `n = fpa.psi(:)/norm(fpa.psi)` | `norm3` | R |
| 101 | `Rx @ n` | oi_apply_fpa.m:18 `fpa.psi = Rx*n` | `mtimes3` | R |

## deck.py
| 83 | `np.linalg.norm(fv - M[2]["Vpt"])` | oi_deck.m:103 `norm(X.fpa.Vpt - M(3).Vpt)` | `norm3` | R |

## gates.py
| 58 | `np.linalg.norm(ed)` | oi_gates.m:53 `ed = P.exit_dir(:)/norm(P.exit_dir)` | `norm3` | R |
| 59 | `math.degrees(math.acos(..))`, `np.dot(ed, ex_d)` | oi_gates.m:54 `acosd(min(1, dot(ed, ex_d)))` | `mlmath.acosd`, `dot3` | R (the clamp `max(-1, min(1, .))` stays: see "not followed") |

## map.py
| 52 | `np.mean(wfin)` | oi_map_fig.m:48 `mean(W(fin))` | `mlab.mmean` | R |
| 53 | `np.std(wfin, ddof=1)` | oi_map_fig.m:48 `std(W(fin))` | `mlab.mstd` | R |

## zern.py
| 56 | `np.linalg.lstsq(B, sag, rcond=None)` | oi_zern_seed.m:45 `c = B\sag` (tall B) | `mlab.lsq` | R |
| 87 | `np.hypot(Q[0,:] - 0, Q[1,:] - yde[m])` | oi_zern_seed.m:80 `hypot(...)` | `mlmath.hypot` | R |

## solve.py
| 197 | `np.linalg.norm(cdir)` | oi_solve.m:330 `cdir = cdir/norm(cdir)` | `norm3` | R |
| 222 | `np.hypot(...)` | oi_solve.m:358 `hypot(Q(1,:) - 0, Q(2,:) - Xc.yde(m))` | `mlmath.hypot` | R |
| 230 | `np.sqrt(np.mean(w * w))` | oi_solve.m:369 `qmean_` / :223 `sqrt(mean(w(isfinite(w)).^2))` | `math.sqrt(mlab.mmean(w * w))` | R (the mean; sqrt exact) |
| 276 | `np.linalg.norm(F - [0 offset], axis=1)` | oi_solve.m:212 `vecnorm(F - [0 offset], 2, 2)` (rows of 2) | `normv` per row | R |
| 278 | `np.linalg.norm(ed)` | oi_solve.m:213 (`ed = P.exit_dir(:)/norm(P.exit_dir);`) | `norm3` | R |
| 283 | `math.degrees(math.acos(..))`, `np.dot(ed, dcv)` | oi_solve.m:218 `acosd(max(-1, min(1, dot(ed, dc))))` | `mlmath.acosd`, `dot3` | R |
| 362 | `np.linalg.norm(col)` | oi_solve.m:100 (a debug print) (`V(j).name, max(abs(rj)), sqrt(mean(rj.^2)), norm(J(:,j)), ...`) | - | F |

## run.py
| 245 | `np.sqrt(np.mean(w * w))` | offset_imager.m:212 `sqrt(mean(w(isfinite(w)).^2))` | `math.sqrt(mmean(..))` | R |
| 266 | `np.linalg.norm(stopC - old)` | offset_imager.m:241 `norm(X.stopC - old)` | `norm3` | R |
| 268 | same, twice (message text) | offset_imager.m:245 (`norm(X.stopC - old), span);`) | `norm3` | R (a printed number; replaced with its twin) |

## firstorder.py
| 115, 128 (x2), 132, 134 (x2) | `np.linalg.norm(r)`, `norm(f(..))` (vectors of 2 or 3) | oi_paraxial.m:95, 105, 110, 112 (`if norm(r) < 1e-14, return; end`) | `mlinalg.normv` | R |
| 123 | `np.linalg.solve(J, r)` (2 x 2 or 3 x 3) | oi_paraxial.m:101 `dx = -J\r` = `(-J)\r` | `mlsolve.solve(-J, r)` | R |
| 124 | `np.linalg.LinAlgError` | - | handler REMOVED (mlsolve never raises it: Inf/NaN and a DesignWarning, as MATLAB; same at score.py 246) | R |
| 281 | `np.sum(X["spacings"])` | oi_close.m:148 `sum(X.spacings)` | `mlab.msum` | R |
| 340, 372 | `np.linalg.norm(P["exit_dir"])` | oi_close.m:201, 229 (`ed = P.exit_dir(:)/norm(P.exit_dir);`) | `norm3` | R |
| 423 | `np.max(np.linalg.norm(Q - np.mean(Q, axis=1), axis=0))` | oi_close.m:265 `max(vecnorm(Q - mean(Q,2), 2, 1))`, Q 2 x N | `msum_dim(Q, 2) / N`, `normv` per column | R |
| 489 | `np.linalg.norm(d)` | oi_close.m:302 (`d = d/norm(d);`) | `norm3` | R |
| 495, 496 | `np.linalg.norm(d1)`, `(d2)` | oi_close.m:306 (`d1 = d1/norm(d1);  d2 = d2/norm(d2);`) | `norm3` | R |
| 498, 502 (x3), 503 (x3) | `np.dot` | oi_close.m:307, 309, 310 `dot(d1,d2)` ... | `dot3` | R |

## score.py
| 63 | `np.linalg.norm(psi)` | oi_score.m:62 (`Nd = G.fpa.psi(:)/norm(G.fpa.psi);  Vd = G.fpa.Vpt(:);`) | `norm3` | R |
| 74 | `np.mean([[min],[max]], axis=0)` | oi_score.m:73 `mean([min(..); max(..)], 1)` | - (two numbers: `(a+b)/2` is the same on every machine) | = |
| 77, 78, 96, 97 | `np.arcsin` | oi_score.m:76, 94 `asin` | `mlmath.asin` | R |
| 79, 98 | `np.sin` (x6) | oi_score.m:77, 95 `sin` | `mlmath.sin`; `np.sqrt` left | R |
| 117 | `np.mean(W[:,1])` | oi_score.m:111 `mean(W(:,2))` | `mlab.mmean` | R |
| 130 | `np.dot` (x2) | oi_score.m:124 `dot(Nd, Vd - p1)/dot(Nd, d1)` | `dot3` | R |
| 175 | `np.linalg.norm(pos2[0:2,0] - stopC[0:2])` | oi_score.m:160 (`miss = norm(r2.pos(1:2,1) - G.stopC(1:2));`) | `normv` | R |
| 239, 251, 253 | `np.linalg.norm(r0)` (2-vector) | oi_score.m:215, 224, 227 (`if norm(r0) >= tol`) | `normv` | R |
| 245, 246 | `np.linalg.solve(J, r0)` 2 x 2 | oi_score.m:220 `dp = -J\r0` | `mlsolve.solve(-J, r0)` | R |
| 280, 281 | `np.linalg.norm(d1)`, `(d2)` | oi_score.m:256 (`d1 = d1/norm(d1);  d2 = d2/norm(d2);`) | `norm3` | R |
| 283, 287, 288 | `np.dot` | oi_score.m:257, 268, 269 (`w0 = p1 - p2;  b = dot(d1,d2);  den = 1 - b^2;`) | `dot3` | R |

## clear.py
| 116 | `np.linalg.norm(psi)` | oi_clear.m:99 (`nrm = { [0;0;1], [0;0;1], [0;0;1], G.fpa.psi(:)/norm(G.fpa.psi) };`) | `norm3` | R |
| 121 | `np.mean(S, axis=1)` (3 x N) | oi_clear.m:104 `mean(S{q,k}, 2)` | `msum_dim(S, 2) / N` | R |
| 122 | `np.linalg.norm(S - C, axis=0)` | oi_clear.m:105 `vecnorm(S{q,k} - C, 2, 1)` | `norm3` per column | R |
| 127 | `np.dot(n, xa)` | oi_clear.m:108 `(n.'*xa)*n` | `dot3` | R |
| 128 | `np.linalg.norm(xa)` | oi_clear.m:108 (`xa = xa - (n.'*xa)*n;  xa = xa/norm(xa);  ya = cross(n, xa);`) | `norm3` | R |
| 129 | `np.cross(n, xa)` | oi_clear.m:108 `cross(n, xa)` | `cross3` | R |
| 132 | `np.vstack([xa, ya]) @ (S - C)` (2 x 3 times 3 x N) | oi_clear.m:111 `[xa.'; ya.'] * (S{q,k} - C)` | none: `rowtimes3` is for one row, `mtimes` reproduces 3 x 3 or small shapes only | N |
| 136 | `np.mean(H2, axis=1)` | oi_clear.m:115 `mean(H2, 2)` | `msum_dim(H2, 2) / M` | R |
| 191, 193, 194 | `U @ eq.T`, `np.mean`, `np.arctan2` in `convhull_` | none (MATLAB's `convhull` built-in; this port's rule for the points kept and their order) | - | F (selects indices) |
| 210, 211 | `n @ (A - C)`, `n @ (B - C)` | oi_clear.m:181, 182 `dk.n.'*(A - dk.C)` | `rowtimes3` | R |
| 218 | `np.vstack([xa, ya]) @ v` | oi_clear.m:188 `[dk.xa.'; dk.ya.'] * v` | none (as 132) | N |
| 222 | `np.linalg.norm(v - n*(n @ v), axis=0)` | oi_clear.m:192 `vecnorm(v - dk.n*(dk.n.'*v), 2, 1)` | `rowtimes3`, `norm3` per column | R |
| 230 | `np.linalg.norm(B - A, axis=0)` | oi_clear.m:201 (`ns = min(4001, max(51, ceil(max(vecnorm(B - A, 2, 1)) / ds)));`) | `norm3` per column | R |
| 237 | `np.einsum("i,sin->sn", n, v)` | oi_clear.m:205 `h = dk.n.'*v` | `rowtimes3` per sample exists | C: cost; lead's ruling 2026-12-28, stays on numpy |
| 239 | `np.einsum("ji,sin->jsn", [xa; ya], v)` | oi_clear.m:207 `[dk.xa.'; dk.ya.'] * v` | none (as 132) | N |
| 246 | `np.linalg.norm(Pp, axis=1)` | oi_clear.m:211 `vecnorm(Pp, 2, 1)` | `norm3` per column exists | C: cost; lead's ruling, stays on numpy |
| 248 | `np.hypot(ro, abs(h))` | oi_clear.m:214 `hypot(ro, abs(h))` | `mlmath.hypot` exists | C: cost; lead's ruling, stays on numpy |
| 261 | `np.sum(V2[0] * Vn[1] - ..)` | oi_clear.m:227 `sum(V2(1,:).*Vn(2,:) - ...)` | `mlab.msum` | R |
| 272 | `ab[:,0] @ ap`, `ab[:,0] @ ab[:,0]` | oi_clear.m:235 `(ab.'*ap) / max(ab.'*ab, eps)` | `mlab.mtimes` exists | C: cost; lead's ruling, stays on numpy |
| 274 | `np.linalg.norm(U2 - E, axis=0)` | oi_clear.m:237 `vecnorm(U2 - E, 2, 1)` (2-vectors) | `normv` per column exists | C: cost; lead's ruling, stays on numpy |

## strict.py
| 15 | `np.std(w, ddof=1)` | strict_refs.m:83, strict_rungs.m:91, 102 `std(.)` | `mlab.mstd` for a real vector; a COMPLEX vector (a ray that missed the sphere) keeps `np.std` | R / N (complex) |
| 24, 25 | `np.sum(v * D, axis=0)`, `np.sum(v * v, axis=0)` | strict_sphere_opl.m:18, 19 `sum(v.*D, 1).'`, `sum(v.^2, 1).'` | `mlab.msum_dim(., 1)` | R |
| 28, 30 | `np.sqrt` | strict_sphere_opl.m:20 (`W = L(:) - a - sqrt(R^2 + a.^2 - e);`) | - (exact) | = |
| 38, 40, 42 | `np.linalg.norm` | strict_rungs.m:59, 61, 62; strict_refs.m:89, 90 (`e3 = d1(:)/norm(d1(:));`) | `norm3` | R |
| 39, 41 | `np.dot([1,0,0], e3)` | strict_refs.m:88, 89 (`e1 = [1;0;0] - e3*dot([1;0;0],e3);`) | `dot3` | R |
| 43 | `np.cross(e3, e1)` | strict_refs.m:90 (`e1 = e1/norm(e1);   e2 = cross(e3,e1);`) | `cross3` | R |
| 54, 56 | `np.linalg.norm(Nd)`, `(d1)` | strict_refs.m:59 (`Nd = Nd(:)/norm(Nd);  d1 = d1(:)/norm(d1);  X = X(:);`) | `norm3` | R |
| 60, 62 | `np.dot` | strict_refs.m:60, 63 (`den = dot(Nd, d1);`) | `dot3` | R |
| 64 | `Nd @ (Vd - P)`, `Nd @ D` | strict_refs.m:69 `(Nd.'*(Vd(:) - P)) ./ (Nd.'*D)` | `rowtimes3` | R |
| 66 | `np.mean(Q, axis=1)` | strict_refs.m:71 `mean(Q, 2)` | `msum_dim(Q, 2) / N` | R |
| 71, 73, 74, 98 | `np.linalg.norm` | strict_refs.m:76, 79, 108 (`r.dcen_m = norm(r.dcen);`) | `norm3` | R |
| 81, 83, 84, 125, 127, 128 | `e3 @ (X - P)`, `e1 @ (...)`, `e2 @ (...)` | strict_refs.m:91, 93; strict_rungs.m:63, 64 (`tp = (e3.'*(X - P)) ./ (e3.'*D);`) | `rowtimes3` | R |
| 88, 94, 143 | `np.linalg.lstsq(A, Diff, rcond=None)` (tall) | strict_refs.m:98, 103; strict_rungs.m:101 `A\Diff` | `mlab.lsq` (a complex right side keeps numpy) | R / N (complex) |
| 92, 94, 143 | `A @ coef`, `A2 @ (...)`, `Am @ (...)` | strict_refs.m:101, 103; strict_rungs.m:101 `A*coef` | `mlab.mtimes` (a complex vector keeps `@`) | R / N (complex) |
| 96, 99, 101-105, 107 | `np.dot`, `np.linalg.norm`, `np.cross` | strict_refs.m:106, 109, 114-116, 118 (`dperp = r.dcen - e3*dot(e3, r.dcen);     % measured, transverse part`) | `dot3`, `norm3`, `cross3` | R |
| 97 | `np.linalg.norm(dcen_implied - dperp)` | strict_refs.m:107 (`r.dcen_err_m  = norm(r.dcen_implied - dperp);`) | `norm3`; a COMPLEX vector (rays that missed the sphere) keeps `np.linalg.norm` | R / N (complex) |

## lm.py (the MATLAB solver is not in this repository; the arithmetic of its docstring)
| 62 | `np.sqrt(np.mean(r * r))` | qmean_ `sqrt(mean(r.^2))` (oi_solve.m:369) | `math.sqrt(mmean(r * r))` | R |
| 76, 78, 79 | `np.linalg.solve(A, JTr)`, `scipy.linalg.solve(assume_a='pos')`, `LinAlgError` | `du = -A\(J.'*r)` (oi_solve.m:113), A of nvar x nvar | none: MATLAB's step is `(-A)\(J.'*r)`; its operands `J.'*J` and `J.'*r` have no reproducing function (transposed matrix operand, no record) and no record says which factorization MATLAB takes for `-A` (symmetric, negative definite). Left whole on numpy. | N |
| 118 | `J.T @ J` | `J.'*J` (a transposed MATRIX written in the product) | none: `mtimes(transposed=True)` is X*X.' of 3 rows only | N |
| 124 | `J.T @ r` | `J.'*r` | none: a transposed MATRIX operand, no record (reverted from `mtimes` in the fix round) | N |
| 134, 143, 151 | `np.linalg.norm(du)` | `norm(du)` (oi_solve.m:115, 120) | `mlinalg.normv` (numpy beyond 276 numbers or with an Inf/NaN) | R |

## drawframe.py
| 43 | `math.hypot(v[0], v[1], v[2])` | assert_draw_frame_global.m:65 `norm(v)` | already `norm3`'s rule (the module cannot import `telescope.mlinalg`: the package imports `drawframe`) | = |
| 43-45 | `u[0]*want[0] + u[1]*want[1] + u[2]*want[2]` | `dot(v/norm(v), want)` (:75) | (a hand sum, not a platform call; `dot3` is `(a2 b2 + a3 b3) + a1 b1`) | = |
| 49 | `math.degrees(math.acos(..))` | :84 `acosd(..)` in an error message's `%.2f deg off` | - | F |

## C: left for cost, lead's ruling 2026-12-28; the clearance is compared with MATLAB's at 1e-7 m (clear.py 237, 246, 248, 272, 274)
These five lines run on the proximity samples: `ns` (51 to 4001) samples times the N rays of a leg, in `poly_bdist_` the
samples times N columns at once. The reproducing functions exist but are Python loops: measured 2026-12-28 on this
machine, per element, `mlmath.hypot` 2.6 us, `norm3` per column 0.85 us, `rowtimes3` per column 0.59 us, against 0.06 us for
the three numpy calls together (about 60 times). Replaced, `test_clearances_hull[s4-d2a]` went from 2.4 s to 98 s and
`test_clearances_disk` ran over 7 minutes; the whole suite from about 25 minutes to over 60. Put back; the line gives a
MINIMUM over thousands of samples that feeds a clearance hinge, not a number compared to the last bit. The exact-piercing
part of the same function (210, 211, 222) and the per-patch set-up are replaced (a few hundred columns, once).

## Formulas the Python does not follow
| Python | MATLAB | difference |
|---|---|---|
| gates.py:59 `acosd(max(-1.0, min(1.0, dot3(ed, ex_d))))` | oi_gates.m:54 `gt.exit_err_deg = acosd(min(1, dot(ed, ex_d)));` | the clamp at -1 is not in MATLAB (a dot below -1 is complex there) |
| solve.py:283 `acosd(max(-1.0, min(1.0, dot3(ed, dcv))))` | oi_solve.m:218 `err_deg = acosd(max(-1, min(1, dot(ed, dc))));` | none: the clamp IS in oi_solve.m (listed so nobody searches for it); only gates.py differs |
| lm.py default `solver="solve"` (LU, `numpy.linalg.solve`) | oi_solve.m:113 `du = -A\(J.'*r);` | MATLAB's backslash on a symmetric matrix may take Cholesky (the option `solver="cholesky"`); the default here is LU |
| strict.py `_pupil_frame` (before the fix round) normalized d1 a second time | strict_refs.m:87 `e3 = d1;` | fixed in F4: refs does not normalize, rungs does (strict_rungs.m:59 `e3 = d1(:)/norm(d1(:));`) |
