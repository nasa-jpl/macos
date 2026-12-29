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

`test_score_test1_catches_the_per_field_anchor`: MATLAB's own two anchors differ by about 2e-6 in the chief-ray
wavefront figure and less in the centroid one. On a strict machine test 1 (bound 1e-8) is caught by `wfe_cen_nm`, more
than 1e-7 off; on another machine (bound 4e-7) the test asks that at least one wavefront quantity (`wfe_cen_nm` or
`wfe_chf_nm`) fails.

## Names in comments

"Fix list" and item tags such as A8 or B45 refer to `devnotes/FIXLIST_PYTHON_DESIGN_LAYER.md`. Names beginning
`SPEC_` or `FIXES_` are the port's working notes and are not in this repository.
