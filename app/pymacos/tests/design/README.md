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

## Names in comments

"Fix list" and item tags such as A8 or B45 refer to `devnotes/FIXLIST_PYTHON_DESIGN_LAYER.md`. Names beginning
`SPEC_` or `FIXES_` are the port's working notes and are not in this repository.
