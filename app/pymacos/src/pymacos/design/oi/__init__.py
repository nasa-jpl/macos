"""The library's offset imager (a three-mirror imager with an offset field box): parameters, deck, first order.

Port of the MATLAB library's template `10_telescopes/offset_imager/` (files `offset_imager_params.m`, `oi_*.m`) and of
`design/src/oi_standoff.m`.  Second part (D2b): `score.py` (`oi_score`), `clear.py` (`oi_clear`), `gates.py`
(`oi_gates`), `zern.py` (`oi_zern_seed`), `map.py` (`oi_map`, the numbers of `oi_map_fig.m`).  This package stands alone: it
imports nothing from a study's package.

Third part (D2c): `solve.py` (`oi_solve`, the damped Gauss-Newton stage solve, with `varspec_`, `residual_`, `footprints_`
and `gn_loop`), `run.py` (`offset_imager`, the stage driver, and the report text), and the command line `python -m
pymacos.design.oi` (`__main__.py`); `state.py` also holds `save_out`, `load_saved` and `check_free`."""
