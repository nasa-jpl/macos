# tma_3plus1

3+1 coronagraph front end: a three-mirror unobscured conic TMA (j18mono geometry, 6.6 m f/20) with a fourth, small relay mirror (M4) that carries a 30-arcsecond patch to FP2 and flattens the exit pupil. Three scripts, Python twins of the MATLAB templates of the same names; same stages, same printed text (the printed pointers to `tma_3plus1_aoi_search.m` and `tma_3plus1_optimize.m` keep MATLAB's file names). The saved spec is JSON. The layout figure needs the figures slice (not ported yet) and prints 'skipped'.

| Script | What it does |
|---|---|
| `tma_3plus1.py` | the j18-geometry demo: conic TMA, M4 relay, compact section, patch balance, clearance, relayed pupil, AOI report. `python tma_3plus1.py --out DIR [--no-figures]` |
| `tma_3plus1_aoi_search.py` | steps the primary f/# until the per-mirror AOI spread is under 15 degrees; writes `tma_3plus1_geometry.json` in DIR (MATLAB: `.mat`). `python tma_3plus1_aoi_search.py --out DIR` |
| `tma_3plus1_optimize.py` | the full optimization at the geometry the search found. It stops with MATLAB's error unless it is given the geometry file: `python tma_3plus1_optimize.py --out DIR --geometry FILE`, FILE the search's `.json` or MATLAB's `.mat` (without `--geometry` it looks for `tma_3plus1_geometry.json` in DIR). |

`main(out_dir, *, figures=True, **overrides)` as in every template; the optimize script's `main` also takes `geometry=`. The search's `PF_STEPS` is `[base, step, limit]` (MATLAB's colon `1.2:0.2:3.2`), or the list of values when given as an override.

Tests: `app/pymacos/tests/design/test_d5t_tma_3plus1.py`, `app/pymacos/tests/design/test_d5t_tma_3plus1_aoi_search.py`, `app/pymacos/tests/design/test_d5t_tma_3plus1_optimize.py` (the last runs on MATLAB's recorded geometry, so it does not depend on the Python search).
