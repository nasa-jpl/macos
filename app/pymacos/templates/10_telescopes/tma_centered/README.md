# tma_centered

Python twins of the MATLAB templates of `templates/10_telescopes/tma_centered/`: one file a script, same stages,
same printed text. Run each as `python SCRIPT.py --out DIR` (DIR new or empty; nothing is written beside the script).

- `tma_centered.py` -- the centered (obscured) j18-family three-mirror anastigmat over a circular field, its per-field
  aberration ladder, and the unobscured section of the same recipe as the A/B. Writes `tma_centered.in` and
  `tma_centered.json` (the spec; MATLAB writes `.mat`). The field map and layout figures need the figures slice
  (not ported yet) and print `figures skipped`. MATLAB ran it in 200.3 s; Python on the same machine 195 s.
  Test: `app/pymacos/tests/design/test_d5t_tma_centered.py`.
- `tma_centered_fold_search.py` -- the finder that extracts the focal plane from the beam: field bias, M3 pushback
  and a flat fold behind the primary, each folded candidate judged by `check_clipping`. Writes
  `tma_centered_fold_geometry.json` (the struct `chosen`; MATLAB writes `.mat`) and returns `chosen` in `ws`. MATLAB
  ran it in 35.4 s; Python 28 s. Test: `app/pymacos/tests/design/test_d5t_tma_centered_fold_search.py`.

- `tma_centered_foldfp.py` -- the folded, field-biased centered TMA (the buildable j18): rebuilds the geometry of the
  search, corrects it at the bias point (conics, then a freeform M1), aligns the true focal plane, re-checks the
  clearance and writes the deck, the spec, the design report and the figures. It needs the search's geometry file:
  `python tma_centered_foldfp.py --out DIR --geometry FILE`, FILE the `.json` of `tma_centered_fold_search.py` or
  MATLAB's `.mat`; without it the script stops with MATLAB's message. MATLAB ran it in 95.4 s; Python 64 s (CLI,
  figures included). Test: `app/pymacos/tests/design/test_d5t_tma_centered_foldfp.py` (gives it MATLAB's recorded geometry).
  Everything after `align_focal_plane` differs from MATLAB's in the last digits (an ill-conditioned plane fit;
  the tests mark it `xfail`, see the test).

The text of the search still says `tma_centered_foldfp.m`, as MATLAB's does.
