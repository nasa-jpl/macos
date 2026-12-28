# tma_offaxis

j18mono-geometry f/20 convex-secondary three-mirror anastigmat: conic-optimized on-axis, then taken off-axis as an eccentric-pupil section and re-balanced over a 2-D field.

Run: `python tma_offaxis.py --out DIR [--no-figures]` (DIR new or empty). Python twin of the MATLAB template of the same name; same stages, same printed text. The saved spec is JSON. The two figures need the figures slice (not ported yet) and print 'skipped'.

MATLAB ran it in 95.7 s; Python on the same machine 121 s. Test: `app/pymacos/tests/design/test_d5t_tma_offaxis.py`.
