# rc_unobscured

Unobscured off-axis Ritchey-Chretien: an eccentric section of an on-axis RC parent, refigured and field-balanced to diffraction-limited, checked for clearance.

Run: `python rc_unobscured.py --out DIR [--no-figures]` (DIR new or empty). Python twin of the MATLAB template of the same name; same stages, same printed text. The saved spec is JSON. The two figures need the figures slice (not ported yet) and print 'skipped'.

MATLAB ran it in 53.1 s; Python on the same machine 44 s. Test: `app/pymacos/tests/design/test_d5t_rc_unobscured.py`.
