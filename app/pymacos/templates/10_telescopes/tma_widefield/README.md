# tma_widefield

Wide-field comparison of a 2-mirror RC and a 3-mirror Korsch TMA at D = 1 m, f/8, both conic-optimized over 0 to 20 arcmin; the file is example_tma_widefield.py. It saves tma_widefield and rc_widefield decks and specs and a WFE-against-field plot.

Run: `python example_tma_widefield.py --out DIR [--no-figures]` (DIR new or empty). Python twin of the MATLAB template of the same name; same stages, same printed text. The saved spec is JSON. The line 'saved: ...{in,mat}' is printed as MATLAB prints it, though Python writes .json.

MATLAB ran it in 23.0 s; Python on the same machine 20 s. Test: `app/pymacos/tests/design/test_d5t_example_tma_widefield.py`.
