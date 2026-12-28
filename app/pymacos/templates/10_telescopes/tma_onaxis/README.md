# tma_onaxis

Korsch / j18mono three-mirror anastigmat with an intermediate focus: sweeps the field bias and builds the least bias that clears the focal plane and is diffraction-limited.

Run: `python tma_onaxis.py --out DIR [--no-figures]` (DIR new or empty). Python twin of the MATLAB template of the same name; same stages, same printed text. The saved spec is JSON. The layout figure needs the figures slice (not ported yet) and prints 'skipped'.

MATLAB ran it in 42.4 s; Python on the same machine 42 s. Test: `app/pymacos/tests/design/test_d5t_tma_onaxis.py`.
