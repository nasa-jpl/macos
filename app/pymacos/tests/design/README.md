# Tests of the design layer (`pymacos.design`)

This folder holds the tests of the package `src/pymacos/design/`, the helper modules they share (`*_cases.py`,
`d5t_common.py`, `design_checks.py`, `where.py`), and `ref/`, the stored records of MATLAB's own answers that the
tests compare with (`.mat`, `.json`, `.in`, `.txt`, and the MATLAB scripts and notes that made them). The example
scripts they run are in `app/pymacos/templates/`.

## Running

```bash
cd app/pymacos/tests/design
python -B -m pytest test_mlmath.py test_mlab*.py test_b45_powers.py test_b42_fixes.py -q -p no:cacheprovider   # seconds
python -B -m pytest . -q -p no:cacheprovider      # all of it: about an hour
```

The binding's own tests alone: from `app/pymacos/tests`, `python -m pytest --ignore=design`.

## Environment variables

- `PYMACOS_SRC`: the `src` folder of another build of the binding (as in the binding's `tests/context.py`); the
  default is this tree's `app/pymacos/src`. Child processes the tests start get the same folder.
- `PYDESIGN_STRICT`: `1` or `0` forces the exact (1) or the tolerance (0) comparison with MATLAB's records; unset,
  the tests ask the engine whether it reproduces MATLAB's rays to the last bit.
- `PYDESIGN_MEASURE=FILE.csv`: a measurement run: numeric comparisons are written to the file and do not fail, and
  the run ends with a non-zero exit status. It is not a test result.

## The two machines

On the machine that made the records (Linux x86-64) the engine's rays equal MATLAB's to the last bit
(`d5_cases.strict()`); on another machine (an Apple-silicon Mac) they differ in the last bits. The offset imager's
tests (`test_d2*.py`, with `test_d1b_strict.py` and `test_d1c_lm.py`) run on both: together with `test_b40_oi_arithmetic.py` they gave `333 passed` on Linux and `333 passed` on an
Apple-silicon Mac on 2026-12-28, after the exit-pupil anchor's denominator was fixed and the MATLAB records remade (before the fix `323 passed` on both; before the second bounds the Mac gave `13 failed, 300 passed`). Every comparison of a number the engine makes with a number MATLAB stored goes
through `d5_cases.measure` (`PYDESIGN_MEASURE=FILE.csv`, summarized by `measure_spread.py`); the comparisons that do
not are Python against Python, a deliberate break (a test that must see a difference), a round trip of a request, and
the hand values. In every mode a shape or NaN-place mismatch, a count, a name, a flag and a bound of 0 are asserted
(`test_d2_measure_mode.py`); a measuring run lets only a finite number above its bound through. A comparison that has a
second bound for `not strict()` is listed here; the others hold one bound on both. A second bound is 10 times the Mac's
worst (2026-12-28) rounded up to one significant digit, and was set only where a comparison failed on the Mac (or, for
the replay, where its strict bound is not the measured one); one that passed there keeps its bound.

`test_d2c_one.py` replays one solver iteration with MATLAB's logged anchors. Before the solve (the first residual, the
Jacobian's calls, the merit at the start) it is an identity on a strict machine, bound 1e-13: a return to a less exact
arithmetic shows there. After the solve the numbers differ by the solver's own conditioning (it amplifies a last-bit
difference by about 1e10 an iteration and its normal equations are numpy's): on a strict machine they hold the bounds
the file had before the Mac was measured, on another machine the second bounds below; the solver's logic (the calls,
`lam` to 1e-12 relative, the counts, the names) holds on every machine.

| comparison | cause | Mac's worst | second bound | still a real check |
|---|---|---|---|---|
| `test_map_numbers`: worst field `max_at` | a tie: the map is symmetric in x, the worst field is at x = +5 where the record has -5 | the two map values differ by 1.6e-8 of the largest | the mirror point, if they differ by < 2e-7 of the largest | yes (a tie only) |
| `test_gates`: `exit_err_deg` | ray noise in an angle from an arccosine near 1 | 1.7e-6 degrees | 2e-5 | yes |
| `test_score_solver_call`: `wfe_cen_nm`, `wfe_chf_nm` | ray noise | 3.7e-8 relative | 4e-7 | yes |
| `test_score_solver_call`: `resid` | ray noise | 1.2e-7 of the largest element | 2e-6 | yes |
| `test_first_residual_with_matlabs_first_anchor`: `rq` | ray noise | 3.8e-11 relative | 4e-10 | yes |
| the per-field wavefront numbers (`perfield_tol()`: `test_score_reported_call`, `test_map_numbers`) | ray noise | 1.3e-8 relative (measured after the anchor fix) | 2e-7 (the bound both machines had before the fix; the strict bound is now 4e-10) | yes |
| `test_first_residual_equals_matlabs`: `rq`, free-running | ray noise | 9.0e-12 relative | 1e-6 (as before the fix; strict 1e-13) | yes, loosely |
| `test_first_residual_of_a_built_entry_state`: `rq` | ray noise | 6.6e-10 relative | 1e-6 (as before the fix; strict 2e-13) | yes, loosely |
| `test_start_candidates_of_stage_3` | ray noise | 1.1e-12 relative | 1e-6 (as before the fix; strict 1e-13) | yes, loosely |
| `test_free_running_one_iteration_is_matlabs` (`test_d2_anchor.py`): the merit after one iteration with Python's own anchors | the solve | 2.0e-4 relative (d2c stage 3) | 2e-3 (strict 2e-9) | weak |
| replay, first residual, all rows but the last | ray noise | 1.5e-10 of the largest element | 1e-9 (the bound it had before; not weakened) | yes |
| replay, first residual, last row (the exit-direction error, an arccosine near 1) | ray noise | 3.4e-7 of the largest element | 4e-6 | yes |
| replay, Jacobian `rq`, `norm` | ray noise | 7.7e-11, 4.9e-11 | 8e-10, 5e-10 | yes |
| replay, merit at the start (`rms_path[0]`) | ray noise | 3.8e-11 | 1e-10 (its old bound) | yes |
| replay, Jacobian `u` | none | 0 | 1e-12 (its old bound) | yes |
| replay, after the solve: `u` of the tries | the solve | 1.4e-3 | 2e-2 | weak |
| replay, after the solve: `rq`, `norm`, `rms_path[1]`, `rms` | the solve | 2.6e-4 relative | 3e-3 | weak |
| replay, after the solve: the design but `fpa_refit` | the solve | 3.8e-4 of the largest element | 4e-3 | weak |
| replay, after the solve: `fpa_refit` | the solve (a 2-variable solve) | 3.2e-2 | 0.4 | no: checks the structure only |

The second row's tests (the bench examples, `beam_focus`, `zern_jacobian_solve` and the end-to-end example's stage 1) have
second bounds too, measured on one Apple-silicon Mac, 2026-12-29 and a second run of these files the same day (the same
rule: ten times the worst, one digit up; a number that is zero but for rounding gets an ABSOLUTE bound). A number not listed
keeps the default of its file (100 times its strict bound, or 1e-6 relative for the bench examples).

| comparison | cause | Mac's worst | second bound | still a real check |
|---|---|---|---|---|
| `test_beam_focus`: `rms`, `pv`, `defocus`, `rms_focus_out`, `pv_focus_out`, where \|MATLAB's\| >= 1e-6 waves | ray noise through a fit | relative 6.8e-6, 4.1e-5, 1.1e-5, 3.0e-6, 1.5e-4 | relative 7e-5, 5e-4, 2e-4, 4e-5, 2e-3 | yes |
| the same, where \|MATLAB's\| < 1e-6 waves | the rays' rounding is about the same in waves whatever the value | absolute 3.0e-11, 1.8e-10, 1.1e-10, 1.5e-10, 2.4e-10 waves | absolute 4e-10, 2e-9, 2e-9, 2e-9, 3e-9 waves | weak |
| `test_beam_focus`: `curvature`, \|MATLAB's\| >= 1e-4 | ray noise through a fit | 3.4e-11 relative | 4e-10 | yes |
| `test_beam_focus`: `curvature`, \|MATLAB's\| < 1e-4 | the same | 1.1e-13 absolute | 2e-12 | weak |
| `test_beam_focus`: `to_focus` | ratio of `defocus` | 1.1e-5 relative | 2e-4 | yes |
| `example_bench_layout`: `bfA.pv`, `out.dm_focus.pv` | a fit over rays on a beam of 4e-5 waves | 3.7e-6 relative | 4e-5 | yes |
| `example_bench_layout`: `bfA.pv_focus_out`, `out.dm_focus.pv_focus_out` | the same | 2.7e-6 relative | 3e-5 | yes |
| `example_bench_layout`: `dchief` | builder against engine chief ray, zero but for rounding | 3.4e-13 mm, absolute | 4e-12 mm | yes |
| `example_bench_layout`: `out.chief_err` | the largest of `dchief` | 5.4e-14 mm, absolute | 6e-13 mm | yes |
| `example_bench_ifo`: `dphi` | two phase estimators, equal but for rounding | 1.5e-9 rad, absolute | 2e-8 rad | yes |
| `example_bench_ifo`: `tilt_hat`, `out.tilt_hat` | injected 0 | 8.2e-17 rad, absolute | 9e-16 rad | yes |
| `example_bench_ifo`: `h_res`, `rmap` | the fit's residual (the processing error, 1.4e-3 nm rms), not zero | 1.7e-4 relative | 2e-3 | yes |
| `example_bench_ifo`: `out.resid_nm` | rms of that residual | 1.7e-6 relative | 2e-5 | yes |
| both bench examples: three printed numbers (the layout's "chief agreement", the interferometer's "agreement" and "tilt term") | zero but for rounding | differ in the last printed digits | masked off a strict machine (words and count of numbers kept) | yes |
| `test_e2e_zernsolve`: first row of `wfe` | ray noise in the wavefront column | 1.4e-7 relative | 2e-6 | yes |
| `test_e2e_s1_telescope`: replay's fit checks `foci_dev`, `fp_vpt_own_dev`, `fp_vpt_replay_dev`, `psi_dev` (worse of the two calls) | ray noise | 3.6e-9, 3.0e-9, 3.0e-9 m, 1.9e-7 | 4e-8, 3e-8, 3e-8 m, 2e-6 | yes |
| `test_e2e_s1_telescope`: the wavefront numbers in meters (`wi`, `wc`, `wfe_before` and `wfe_after` of `r3`, `r4`, `r4b`, `sv.rmsWFE`) | the engine's own rays, amplified by the conic solve | 2.1e-7 to 1.3e-4 relative | 3e-6 to 2e-3, each its own (`IN_METERS` in the test); at most 1.5 times MATLAB's | yes |
| `test_e2e_s1_telescope`: `r4b.chief_turn_deg` | 2^-26 rad, the arc cosine of the first double below 1; MATLAB has 0 | 8.5e-7 degrees, absolute | 9e-6 degrees | yes |
| `test_e2e_s1_telescope`: every other number, replay and free-running | the engine's own rays, amplified by the conic solve (free run, absolute differences: `K` 4.3e-6, `rpt.wfe_raw` 1.9e-6 waves, `rpt.wfe_pv_raw` 2.0e-5 waves) | 8.3e-4 of max(scale, 1e-3) (`dmap.pv_astig`) | `machine_spread.MACHINE_SPREAD["s1_telescope"]` = 2.50e-3; path records not compared, printed text by words | weak: structure, the wavefront rule in waves, and the bounds above |
| `test_runners_sensitivities.py`: `dwdx.J` (whole run) | the engine's rays differ from MATLAB's in the last bits; a step of 1e-8 divides that rounding | 2.31e-6 of the largest element | 3e-5 (strict: equal) | yes |
| same: `dwdx.J` of a subset run (first two centre columns; the rest) | as above | 2.15e-6; 2.52e-6 | 3e-5 (strict: equal; 2e-5) | yes |
| same: `dwdz.J` | as above, step 1e-6 | 5.03e-9 | 6e-8 (strict: equal) | yes |
| same, and `test_grid_harvest_with_the_records_basis`: `dwdgrid.J` | as above, step 1e-6 | 6.63e-9 | 7e-8 (strict: 2e-8 with the basis built here, equal with the record's) | yes |
| same: the nominal wavefronts `*.w0` | rounding of the wavefront itself (6.0e-14 m on 9.4e-8 m) | 6.46e-7 | 7e-6 (strict: equal) | yes |
| same: `rms.Elt1Rx`, `rms.Elt1Tx` | as the subset run | 7.3e-8; 1.59e-6 | 8e-7; 2e-5 (strict: equal; 2e-6) | yes |
| same: the fingerprint of the whole run (`s4_jacobians.fp.json`): Frobenius norm and column norms | the sums are in another order than MATLAB's; off strict, the Jacobian's own bound | not measured on the Mac | the Jacobian's bound (strict 2e-15 to 3e-12 of the norm) | yes |
| `test_runners_grid.py`, `test_runners_sensitivities.py`: the influence basis `B` | last bits of the Gram-Schmidt sums | 4.88e-15 (absolute, unit RMS) | 5e-14 (the strict bound too) | yes |
| `test_runners_grid.py`: the basis frame vectors and `gdx` of the basis | none: the same printed text | 0 | 0 (both machines) | yes |
| `test_runners_grid.py`: `gdx` of the deck writer against the record's | the record prints 8 decimals | 3.49e-9 absolute (both machines) | 5e-9, half a unit of the last printed digit (both machines) | yes |
| `test_runners_met.py`: `dedx`, `X`, `Re`, `Rl`, `dwdx`, `hole.r_hole` | none: no engine run makes them | 0 (the Linux machine of the record and one Apple-silicon Mac, 2026-12-29) | 0 (both machines) | yes |
| same: `dldx`, `dldx_opt` (the engine's finite differences on MATLAB's two trusses) | the engine's rays differ from MATLAB's in the last bits | 1.78e-9 relative | 2e-8 (strict: equal) | yes |
| same: `dxde`, `dxdl`, `K`, `dwde`, `dwdl` | the Mac's rays, amplified by the gain (a solve with a condition number of 3e6) | 9.4e-7, 4.0e-7, 4.0e-7, 8.2e-7, 1.3e-6 relative | 1e-5, 5e-6, 5e-6, 9e-6, 2e-5 (strict 2e-10, 9e-11, 9e-11, 2e-10, 2e-10) | yes |
| same: the merits `prior`, `edge`, `prior_tilt` | sums in another order | 6.0e-15, 7.4e-15, 2.4e-16 relative | 6e-14, 8e-14, 3e-15 (strict 2e-15) | yes |
| same: the merits `met`, `edge_met`, WEM full / tilt / non-tilt, `mc_analytic` | the Mac's rays, through the gain | 4.6e-9, 3.8e-9; 1.3e-7, 1.9e-7, 8.1e-10; 2.7e-9 | 5e-8, 4e-8; 2e-6, 2e-6, 9e-9; 3e-8 | yes |
| same: the floors (`floor_frac_dt`, the table's `floor_frac_nt`) and the table's WEM rows | the floor is a small remainder of two larger numbers | 1.6e-7, 1.6e-7, 3.5e-7 (floors); `cmp1.wem_met` 3.5e-8, `cmp1.wem_all` 1.6e-7, `cmp2.wem_met` 2.8e-8, `cmp2.wem_all` 1.1e-7 | 2e-6, 2e-6, 4e-6; 4e-7, 2e-6, 3e-7, 2e-6 | yes |
| same: `rfd`, `gate`, the hole clearance, the beams read back from MATLAB's deck | the Mac's rays | `rfd` 2.8e-10; the rest equal to the strict bounds' scale (`gate` 3.0e-9, `hole.margin` 4.9e-15, the beams 2.2e-16) | `rfd` 3e-9; the strict bounds 3e-8, 5e-14, 3e-15 | yes |
| same: the printed report | the report prints 4 digits | every line before the observability line within 50 units of its last printed digit; the smallest singular value 1.5e-19 against MATLAB's 2.0e-19 | each number within 50 units (the lines after the observability line were not reached by the Mac's run: NOT measured); the smallest singular value within 8e-10 of the largest, both machines (rank-deficiency noise) | yes |
| same: the largest singular value and the condition number | the report prints 4 and 3 digits | 4.9e-14 off the printed value, half a unit of the last digit being 5e-14 (Linux) | half a unit of the last printed digit, both machines | yes |
| same: `run_met` on a Python harvest (`pyharvest.*`) | the harvest of the nine bodies' channel pokes in another order than MATLAB's whole run | Mac: `dwdx` 1.8e-6, `dxde` 9.4e-7, `dwde` 1.9e-5, `dwdl` 2.2e-5, the merits 1.4e-9 to 1.1e-5 relative (Linux: `dwdx` 9.6e-7, `dwde` 9.0e-6, `dwdl` 2.1e-5) | ten times the Mac's worst and never below the strict bound: 3e-8 to 3e-4, each its own (`OTHER_REL`) | yes |
| same, and `test_runners_met_layout_opt.py`: the launchers of the polygon offset (not MATLAB's `polybuffer`) | the offset boundary is built from numpy, in 2-degree arcs (as-built) or 0.5-degree arcs (search) | as-built: 2.05e-7 m on five segments, 7.24e-5 m on two; search: 4.3e-8 m (baseline), 1.6e-8 m (the others): the same on the Mac | as-built 3e-6 m and 1e-4 m (both machines); search: 9.8e-8 m strict, 2e-7 m (5e-7 m for the baseline) off strict | yes |
| `test_runners_met_layout_opt.py`: the winner's merit and worst mode, the benchmark row | the polygon offset, through launchers up to 1.6e-8 m from MATLAB's | 9.8e-10, 1.4e-10; benchmark `rms` 1.2e-9, `worst` 7.3e-11 relative: the same on the Mac | 1e-8, 2e-9; 2e-8, 8e-10 (strict 1e-9, 1e-9; 2e-8, 8e-10) | yes |
| same: the searched rows of the table (`cmp2`, `cmp3`) and the preset's | the polygon offset, and the Mac's rays through the gain | `cmp2` `wem_met` 3.8e-8, `wem_all` 9.7e-8, floor 3.0e-6; `cmp3` `wem_met` 1.1e-9, `wem_all` 1.5e-9, floor 5.6e-8 relative | 4e-7, 1e-6, 3e-5; 2e-8, 2e-8, 6e-7 | yes |
| same: `dldx_opt`, `dxde`, `dxdl`, `dwde`, `dwdl`, `rfd` of the search | the polygon offset, the Mac's rays, the gain | 1.4e-8, 1.1e-6, 4.4e-7, 1.5e-6, 1.6e-6, 8.5e-10 relative | 2e-7, 2e-5, 5e-6, 2e-5, 2e-5, 9e-9 (strict `dwde`, `dwdl` 1e-5, the source's limit) | yes |
| same: the numbers of the deck the search wrote | the polygon offset | 1.58e-8 m absolute (both machines) | 9.8e-8 m strict (the source's limit), 2e-7 m off strict | yes |
| `test_runners_compare.py`: `dwdu`, `table.poke`, the structure (names, counts, NaN places) | none: no engine run makes them | 0 (Linux, and one Apple-silicon Mac, 2026-12-29) | 0 (both machines) | yes |
| same: the figure-sensing blocks `dmdz`, `dldz`, `dedz`, `dmdgrid`, `dldg`, `dedg` | the mode and the sums are numpy's, in the last bits; the segment frames come from the engine | 6.5e-16, 6.5e-16, 1.7e-15, 3.7e-16, 3.7e-16, 1.35e-16 of the largest element (one Apple-silicon Mac, 2026-12-29; Linux 8.7e-16, 8.7e-16, 1.8e-15, 3.7e-16, 3.7e-16, 1.3e-16) | 7e-15, 7e-15, 2e-14, 4e-15, 4e-15, 2e-15 (strict 9e-15, 9e-15, 2e-14, 4e-15, 4e-15, 2e-15: never below) | yes |
| same: the table's laser lengths `l_max_t`, `l_rel` | the engine's rays (a difference of lengths of 1 m, a response of 1e-7 m) | 8.9e-9, 0.112 of the largest (one Apple-silicon Mac, 2026-12-29; Linux 0, 0) | 9e-8, 2 (strict 0): `l_rel` is WEAK off strict (a bound above 1) | `l_max_t` yes, `l_rel` no |
| same: the table's wavefront `w_rms_t`, `w_rel` (the module takes the exit-pupil step itself) | the Mac's rays through the finder and the poke | 3.1e-8, 6.4e-3 of the largest (one Apple-silicon Mac, 2026-12-29; Linux 3.8e-15, 3.6e-15) | 4e-7, 7e-2 (strict 4e-14, 4e-14) | `w_rms_t` yes, `w_rel` weak |
| same: `worst.*.w`, `worst.*.l`, `worst.*.e` | as above; `worst.e` is a difference of two close numbers | x.w 1.9e-2, x.l 7.3e-2, x.e 0, z.w 6.3e-7, grid.w 1.9e-7 of itself (one Apple-silicon Mac, 2026-12-29; Linux x.w 1.5e-16, z.w 2.2e-15, grid.w 2.4e-16, x.e 1.7e-9) | x.w 2e-1, x.l 8e-1, x.e 2e-8 (its strict bound), z.w 7e-6, grid.w 2e-6 (strict 2e-15, 0, 2e-8, 3e-14, 3e-15) | z.w, grid.w yes; x.w, x.l weak |
| same: `e_max_t`, `l_max_m`, `e_max_m`, `e_rel` | rounding; `e_rel` is rounding noise for a translation, held to the column's largest | 1.3e-16, 5.6e-16, 2.8e-16, 2.3e-9 (one Apple-silicon Mac, 2026-12-29; Linux 2.7e-16, 7.8e-16, 2.8e-16, 3.5e-9) | 2e-15, 6e-15, 3e-15, 3e-8 (strict 3e-15, 8e-15, 3e-15, 4e-8: never below) | yes |
| same: the printed report's numbers (per-poke lines, figure-poke lines, summary), in units of the third printed digit | the report prints three digits; `rel` of `e` for a translation is rounding noise, held in the units of its column's largest | x lines 50 units, figure lines 0.01, summary 9 (one Apple-silicon Mac, 2026-12-29; Linux 1.3e-6, 0, 0) | 500, 0.1, 90 units (strict 2e-5, 0, 0) | weak for x |
| same: the baseline against the harvest's nominal map (report, fields, both routes), relative to the largest wavefront response | zero but for rounding | 7.1e-5 nm, 1.0e-6 of the response (one Apple-silicon Mac, 2026-12-29; Linux 0; the README route 0 on both) | 2e-5 of the response (strict 0); README route 0 | yes |
| same: the wavefront of a run with a made-up stamp `reset_xp` False (the deck's own sphere, no finder) | the step is not taken: a gap, not a difference between the codes | `w_rms_t` 3.9e-6, `w_rel` 1.6e-2 of the largest over the 54 rigid-body pokes (Linux) | not a bound: the test asserts the gaps are above 1e-6 and 1e-3 | the gap is the finding |
| same: a run on a subset of the pokes (`w_rms_t` of three pokes; `w_rel` of each relative to its own value); a run with a stamped stop (`w_rms_t`) | the engine keeps the rounding of earlier pokes; `rel` is a difference of two close numbers | `w_rms_t` 8.5e-10 of the largest, `w_rel` 7.8e-4 relative (Linux); `w_rel` 2.8e-2 relative (one Apple-silicon Mac, 2026-12-29); stamped stop 2.4e-15 (Linux) | 9e-9, 1e-2 strict; 3e-1 off strict for `w_rel`; `w_rms_t` of both: a hundred times the strict (9e-7, 3e-12): NOT measured on a Mac | yes, `w_rel` weak off strict |
| same: the README's route (a Python harvest and Python metrology): the table's `l`, `e`, `w_rms_t` | as above, and the Python harvest's pokes in another order | `e_rel` 3.0e-9, `l_max_t` 1.4e-8, `l_rel` 3.3e-2, `l_max_m` 1.9e-10, `w_rms_t` 2.5e-8 of the largest (one Apple-silicon Mac, 2026-12-29; Linux `e_rel` 3.0e-9, `w_rms_t` 4.9e-10, the others 0 to 1.3e-15) | 4e-8, 2e-7, 4e-1, 2e-9, 3e-7 (strict 4e-8, 0, 0, 4e-15, 5e-9) | `l_rel` weak |
| same: that route's `w_rel`, each poke relative to its OWN value | the Python harvest's Jacobian; a rel of 1e-5 is a difference of two numbers 1e5 larger | 5.1e-3 (Linux; no Mac measurement of this form: the Mac's run measured it against the largest, 1.3e-4) | 6e-2 strict; 6 off strict: NOT measured | yes |
| same: `dwdu` of bodies 1 and 8 of that route | the harvest pokes the channels in another order than MATLAB's whole run; the engine keeps the rounding of earlier pokes | 1.9e-6 of the largest element (one Apple-silicon Mac, 2026-12-29; Linux 9.1e-7) | 2e-5 off strict; 1e-5 strict (ten times, one digit up: looser than the 1e-6 the code's earlier check held for MATLAB's own Jacobian, which the measurement requires; the Linux value alone would pass 1e-6 with 9% to spare) | yes |
| same: the figure-sensing blocks of that route (the basis is built here, MATLAB's to 4e-15) | the basis, the sums | 4.8e-16 to 1.6e-15 of the largest (one Apple-silicon Mac, 2026-12-29; Linux 3.8e-16 to 1.5e-15) | 5e-15 to 2e-14 (strict 4e-15 to 2e-14) | yes |
| `test_runners_simulate.py`: `rms_wfe_unc`, `strehl_unc`, the table's `rms_unc_nm` (the uncorrected pass: the history on the engine), each frame to its own value | the engine's rays | 3.3e-16, 1.5e-14, 3.3e-16 (Linux; one Apple-silicon Mac, 2026-12-29: 1.6e-11, 1.6e-5, 1.6e-11) | 2e-10, 2e-4, 2e-10 (strict 4e-15, 2e-13, 4e-15) | yes (`strehl_unc`: weak: the Strehl of 100 um is a sum of phasors that nearly cancel) |
| same: `pv_wfe_unc` | the engine's rays (the same rays as `rms_wfe_unc`) | 0 (EQUAL, Linux; one Apple-silicon Mac, 2026-12-29: 1.0e-10) | 2e-9 (strict 0) | yes |
| same: `rms_wfe_corr` and the summary numbers (the corrected rms where the control turns on, before and after the reset, the last) | the first wavefront correction is a ridge solve through a singular-value decomposition: numpy's, not MATLAB's, to the last bit | 4.9e-7 (A at the reset frame), 1.1e-7 (B0), 5.6e-8 (B), relative to its own value (Linux; one Apple-silicon Mac, 2026-12-29: 8.1e-7) | 9e-6 (strict 1e-6: the limit the code's earlier check held; ten times the Linux measurement would be 5e-6, looser) | yes |
| same: `pv_wfe_corr`, the table's `pv_corr_nm` | as above, through the extremes of one pixel | 4.4e-6 (A, frame 11), 6.5e-7 (B0), 2.1e-7 (B) (Linux; one Apple-silicon Mac, 2026-12-29: 5.0e-6) | 6e-5 (strict 5e-5) | yes |
| same: `strehl_corr` | as above; before the first correction a Strehl of 3e-4 is a sum of phasors that nearly cancel | 3.6e-7 (A, frame 1), 3.4e-8 (B0), 5.0e-8 (B) (Linux; one Apple-silicon Mac, 2026-12-29: 1.0e-5) | 2e-4 (strict 4e-6) | yes |
| same: `u_hist`, `m_hist` | the correction, then the loop | 8.6e-9, 1.1e-8 of the largest element (Linux; one Apple-silicon Mac, 2026-12-29: 2.4e-8, 2.6e-8) | 3e-7, 3e-7 (strict 9e-8, 2e-7) | yes |
| same: the table's `w_rel`, `l_rel`, the gauge readings `l_max_nm`, `e_max_nm` | the correction; `l_rel` and `w_rel` are differences of two close numbers | 7.2e-10, 1.7e-6 relative; 1.2e-12, 1.4e-12 of the largest (Linux; one Apple-silicon Mac, 2026-12-29: 1.1e-9, 3.5e-6; 1.7e-12, 2.0e-12) | 2e-8, 4e-5, 2e-11, 2e-11 (strict 8e-9, 2e-5, 2e-11, 2e-11) | yes (`l_rel`: weak) |
| same: the broadband Strehl (`strehl_bb`, all 51 frames of the three runs, `broadband=True`) | the peak of an image of the corrected leg | 4.7e-8 relative (Linux; one Apple-silicon Mac, 2026-12-29: 3.7e-8) | 5e-7 (the strict bound: ten times the Mac's value would be 4e-7, never below strict) | yes |
| same: `dmdgrid` made in the run | the mode and the sums are numpy's, in the last bits | 3.7e-16 of the largest element (Linux and the Mac) | 4e-15 (strict 4e-15) | yes |
| same: `dmdz` of the result (the record of stage 6's against the one MATLAB made in its run) | the mode and the sums in the last bits | 1.3e-15 of the largest element (Linux; no Mac measurement) | 2e-12 (strict 2e-14): NOT measured | yes |
| same: `wavelengths`, `pix_dx` of the result | none: the same deck | 0 (EQUAL, Linux; no Mac measurement) | 1e-5 (strict 0): NOT measured | yes |
| same: the printed reports (every line: words, the ray count, the state sizes, the band, the whole numbers, `null` places, every number in units of the last printed digit) | the reports print 3 to 4 digits | 0 units (EQUAL, Linux; no Mac measurement: the Mac's run of the earlier form failed at the exit-pupil line) | 1 unit, a rounding flip of the last digit (strict 0): NOT measured | yes |
| same: the baseline against the harvest's nominal map (report and field), relative to the harvest map's peak to valley (7.6 nm) | zero but for rounding | 0 nm (EQUAL, Linux; one Apple-silicon Mac, 2026-12-29: 7.1e-5 nm, 9.3e-6 of the map) | 1e-4 (strict 0) | yes |
| same: a zero history stays at the nominal (rms, peak to valley, Strehl); the broadband Strehl of a zero history; the command `u` of a zero history | the engine's rays | 0, 0 (Linux and the Mac); `u` 0 (Linux; no Mac measurement) | 0, 0 (both machines); `u` 1e-5 (strict 0): NOT measured | yes |
| same: a small drift's uncorrected rms against the linear model (made up history, no record) | the engine's rays | 3.95e-6 (Linux and the Mac) | 4e-5 (the code's earlier check held 1e-2) | yes |
| same: the corrected rms before frame 2, the size of the difference before the first correction (`test_the_differences_start_at_the_first_correction`) | rounding, before the correction's SVD | 1.2e-12 relative (Linux; no Mac measurement) | 2e-9 (strict 2e-11): NOT measured | yes |
| same: the README's example (a Python harvest of the rigid-body and figure channels, Python metrology, a made-up history) against the same history on the record's Jacobian: `rms_wfe_unc`, `strehl_unc`, `rms_wfe_corr`, `pv_wfe_corr`, each frame to its own value | the Python harvest equals the record's Jacobian to the last bit on the Linux machine (the rigid-body channel is harvested first) | 0 (EQUAL, Linux). On the Mac these were measured in the earlier form, relative to the series' largest value: 2.9e-8 for the corrected series, so the two runs are NOT equal there | 1e-5 (strict 0): NOT measured (the own-value form has no Mac measurement) | yes |
| same: `u_hist` of that comparison, relative to its largest element | as above | 0 (EQUAL, Linux); one Apple-silicon Mac, 2026-12-29: 7.1e-5 | 8e-4 (strict 0) | yes |
| `test_runners_budget.py`: the group table's numbers, the columns each group selects, the groups' covariance models (`sigma_native`, `var`, `per_eng`, `sigma_eng`), the actuator and sensing records, the Jacobian after the unit and piston steps, the nominal wavefront, `X`, `H`, `R` of the metrology leg | none: no engine run and no linear algebra makes them | 0 (EQUAL; the Linux machine of the record, and one Apple-silicon Mac, 2026-12-29) | 0 (both machines) | yes |
| same: the Gram `G = Jk'Jk`, per entry relative to `sqrt(G_ii G_jj)` | the products are in another order than MATLAB's (BLAS) | 8.0e-14 (one Apple-silicon Mac, 2026-12-29; Linux 3.1e-15; the earlier check held nw * eps = 6.2e-13) | 9e-13 (strict 4e-14) | yes |
| same: the budget per group (alpha, var, wfe after control; alpha, var, wfe before), the actuator rows, `total_pre`, the metrology leg's groups and rows | the Gram and the controller in another order | after 3.6e-12, 7.2e-12, 3.6e-12; before 1.2e-14, 2.5e-14, 1.2e-14; actuator rows 4.9e-15, 9.6e-15, 4.7e-15; `total_pre` 8.9e-16; metrology groups 7.0e-11, rows 4.7e-12 (one Apple-silicon Mac, 2026-12-29; Linux 3.4e-12 / 1.6e-15 / 8.9e-16 / 2.2e-16 / 4.3e-12 / 2.1e-12) | after 4e-11, 8e-11, 4e-11; before 2e-13, 3e-13, 2e-13; rows 5e-14, 1e-13, 5e-14; 9e-15; 7e-10, 5e-11 (the earlier check held 1e-9 per entry) | yes |
| same: the totals after control (`cov.total`, `coef.total`, `total_post_wfc`, the csv lines made with them), `total_all` | the sensing row's rounding (below), 2.3 % of the variance here (1.3e-3 in the 51,225-row run of the earlier check) | 1.2e-7 (one Apple-silicon Mac, 2026-12-29; Linux 1.4e-7); `total_all` 3.8e-10 | 2e-6 (the earlier check held 1e-8: ten times the measurement is looser); `total_all` 5e-9 | yes |
| same: the sensing-noise row (alpha, wfe, var; the table's and the csv's cells of the row), the trace `trace(Gu pinv(Gu))` | the same arithmetic as MATLAB's on a matrix of condition 4e12: its rounding scatter is eps * cond = 9e-4 absolute on the rank 48 (2e-5 relative) | 5.1e-6, 5.1e-6, 1.0e-5; the trace 1.0e-5 (one Apple-silicon Mac, 2026-12-29; Linux 5.9e-6, 5.9e-6, 1.2e-5, 1.2e-5) | 6e-5, 6e-5, 2e-4; the trace 2e-4 (the earlier check held 1e-5) | weak: rounding of a nearly singular product |
| same: the post-control values of the eight groups the controller actuates (alpha, var, wfe; the coefficient struct, the table, the csv, the report), relative to the largest number of their kind | zero but for the rounding of `pinv` (1e-9 of the pre-control value or less; MATLAB's and numpy's differ by whole factors) | 1.8e-6, 6.7e-12, 2.1e-6; 1.1e-7, 9.1e-9, 9.1e-9, 1.3e-8 (one Apple-silicon Mac, 2026-12-29; Linux 7.4e-8, 5.0e-14, 4.6e-8; 4.5e-9, 2.0e-10, 2.0e-10, 2.8e-10) | 2e-5, 7e-11, 3e-5; 2e-6, 1e-7, 1e-7, 2e-7 | weak (held by role) |
| same: the controller's pieces `Gp`, `T`, `Gu`, the estimator `K`, `post`, `Q`, relative to the largest element | the pseudo-inverse and the solves in another order | 3.4e-12, 1.8e-10, 3.2e-14; 2.3e-16, 3.7e-16, 2.8e-10 (one Apple-silicon Mac, 2026-12-29; Linux 1.2e-12, 8.9e-11, 2.5e-15; 2.9e-16, 2.4e-16, 1.6e-10) | 4e-11, 2e-9, 4e-13; 3e-15, 4e-15, 3e-9 | yes |
| same: the 25 lines of the coefficient struct, the table's cells (the sensing row and the nulls apart) | as the budget | 3.6e-12 (lines), 1.2e-14 (table, before control); the metrology leg's lines 7.0e-11 (one Apple-silicon Mac, 2026-12-29) | 4e-11, 2e-13; 7e-10 | yes |
| same: the printed report, every number in units of its last (4th) printed digit | the report prints 4 digits | 0 units (EQUAL, Linux and one Apple-silicon Mac, 2026-12-29) | 0 (both machines; a rounding flip of a last digit would fail it) | yes |
| same: the route of the runners' README (the engine's harvest: 2,785 rows as MATLAB's, the Jacobian equal to the record's on Linux), `total_pre`, `total`, `coef.total`, each group's `wfe_pre`, `wfe`, the noise rows | the engine's rays (equal to MATLAB's on Linux: 0; the Jacobian and the nominal wavefront) and the sums | Linux 2.2e-16, 1.4e-7, 1.4e-7, 8.9e-16, 3.4e-12, 5.9e-6; the Jacobian 0, `w0` 0. One Apple-silicon Mac, 2026-12-29 (the same 2,785 rows): 2.2e-10, 8.2e-7, 8.2e-7, 1.3e-3, 5.1e-2, 3.8e-5; the Jacobian 7.8e-2 of a column's own norm in its worst column and 9.7e-7 of the largest element in the columns that are zero but for rounding; `w0` 1.27e-6 of its largest value (one row is a single rounding step of the path in the record and 0 there, so `w0` is not compared row by row) | strict 3e-15, 2e-6, 2e-6, 9e-15, 4e-11, 6e-5, the Jacobian and `w0` equal; off strict 3e-9, 9e-6, 9e-6, 2e-2, 0.6, 4e-4, the Jacobian 0.8 by column (WEAK: `devnotes/FIXLIST_PYTHON_DESIGN_LAYER.md`, B67) and 1e-5, `w0` 2e-5 | yes |
| same: the Monte Carlo against the covariance and against MATLAB's, in standard errors Z (measured from eight runs of other seeds; two samples: sqrt(2) times) | sampling noise: numpy's generator, not `rng(1)` | not a bound of rounding: Z <= 5 on every machine | Z <= 5 (the library's 15 % and 8 % also held against the covariance) | yes |

`test_score_test1_catches_the_per_field_anchor`: MATLAB's own two anchors differ by about 2e-6 in the chief-ray
wavefront figure and less in the centroid one. On a strict machine test 1 (bound 1e-8) is caught by `wfe_cen_nm`, more
than 1e-7 off; on another machine (bound 4e-7) the test asks that at least one wavefront quantity (`wfe_cen_nm` or
`wfe_chf_nm`) fails.

## Names in comments

"Fix list" and item tags such as A8 or B45 refer to `devnotes/FIXLIST_PYTHON_DESIGN_LAYER.md`. Names beginning
`SPEC_` or `FIXES_` are the port's working notes and are not in this repository.
