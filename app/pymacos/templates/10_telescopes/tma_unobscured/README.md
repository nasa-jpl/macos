# tma_unobscured

Python twins of the MATLAB templates of `templates/10_telescopes/tma_unobscured/`: same stages, same printed text.
Run each as `python SCRIPT.py --out DIR` (DIR new or empty; nothing is written beside the script).

- `tma_unobscured_search.py` -- the visible-band unobscured TMA finder: walks the primary f/# ladder, builds each
  candidate from the closed-form Korsch layout, solves the conics, extracts the minimal unobscured section and
  judges each on clearance, per-mirror AOI spread and launch shroud. Writes `tma_unobscured_geometry.json` (the
  struct `chosen`; MATLAB writes `.mat`) and returns `chosen` in `ws`. MATLAB ran it in 64.9 s; Python 38 s.
  Test: `app/pymacos/tests/design/test_d5t_tma_unobscured_search.py`.

- `tma_unobscured.py` -- the visible-band unobscured TMA front end: rebuilds the geometry of the search, runs the
  correction ladder (refigure, field balance, freeform M1), aligns the true focal plane, re-checks clearance and
  packaging, and writes the deck, the spec, the design report and the figures. It needs the search's geometry file:
  `python tma_unobscured.py --out DIR --geometry FILE`, FILE the `.json` of `tma_unobscured_search.py` or MATLAB's
  `.mat`. MATLAB ran it in 159.5 s; Python 116 s (CLI, figures included). Test: `app/pymacos/tests/design/test_d5t_tma_unobscured.py`.
  Everything after `align_focal_plane` differs from MATLAB's in the last digits (marked `xfail` in the test).
