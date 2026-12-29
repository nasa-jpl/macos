# templates (Python)

The telescope templates of the MATLAB library (`templates/10_telescopes/NAME/NAME.m`), ported one script to one
file, `10_telescopes/NAME/NAME.py`, with the same stages, the same calls and the same printed text. The offset imager's folder is the one exception, described below the table of scripts.

Each file (the offset imager's is the exception, below the table) has: the MATLAB header as its docstring; the user's choices as the dict `PARAMS` (a range of MATLAB is
the list of its VALUES, written with `pymacos.design.mltext.colon`); one entry point
`main(out_dir, *, figures=True, **overrides)` that returns the dict `ws` of the variables MATLAB's script leaves
(and only those it reaches: a name a failed `try` left unset is not there); MATLAB's local functions as functions of
the same name; and a command line `--out DIR [--no-figures]`. Every printed number goes through
`pymacos.design.mltext.sprintf` with MATLAB's format, and MATLAB's `max` and `min` are `mmax`, `mmin`, `mmax0`. Element
numbers given to `Telescope` are MATLAB's (1-based). Nothing is written beside the script.

## Run one

```
python 10_telescopes/NAME/SCRIPT.py --out DIR [--no-figures]
```

`DIR` is created and must be new or empty (exit 2 and one line on stderr otherwise). Every script but the offset imager's takes `--no-figures`;
the three that draw nothing (the two `design_layer_api` examples and `tma_3plus1_aoi_search`) accept it and ignore it.
The three scripts that read the geometry a search chose (`tma_centered_foldfp`, `tma_unobscured`,
`tma_3plus1_optimize`) require `--geometry FILE`: the `.json` the Python search wrote or MATLAB's `.mat` (one reader,
`pymacos.design.geometry.read_geometry`; the searches write with `write_geometry`). MATLAB looks beside the script, but here
the output folder must be new, so without `--geometry` the script says which file it wants and which script writes
it (exit 2).

## The twenty-two scripts

MATLAB s: `REF.seconds` of MATLAB's record; Python s: one run on this machine (2026-12-26/27, and 2026-12-28/29 for the end-to-end stages; loaded, one engine at a
time).

| Folder | Script | Designs | Needs first | MATLAB s | Python s |
|---|---|---|---|---|---|
| `10_telescopes/rc_onaxis/` | `rc_onaxis.py` | on-axis Ritchey-Chretien (aplanat), optionally field-balanced | nothing | 24.7 | 10 |
| `10_telescopes/rc_unobscured/` | `rc_unobscured.py` | unobscured off-axis RC, refigured and field-balanced | nothing | 53.1 | 33 |
| `10_telescopes/tma_onaxis/` | `tma_onaxis.py` | Korsch three-mirror anastigmat with a field-bias sweep (j18 form) | nothing | 42.4 | 25 |
| `10_telescopes/tma_offaxis/` | `tma_offaxis.py` | j18mono f/20 convex-secondary TMA as an unobscured eccentric-pupil section | nothing | 95.7 | 67 |
| `10_telescopes/tma_widefield/` | `example_tma_widefield.py` | 2-mirror RC against 3-mirror TMA over a wide field | nothing | 23.0 | 10 |
| `10_telescopes/tma_freeform/` | `tma_freeform.py` | off-axis unobscured three-mirror telescope with freeform M2 and M3 | nothing | 67.0 | 42 |
| `10_telescopes/wf2_freeform/` | `wf2_freeform.py` | wide-field two-mirror telescope with a freeform secondary | nothing | 68.4 | 42 |
| `10_telescopes/design_layer_api/` | `example_telescope_design.py` | walk-through of the design layer: an RC from intent to saved deck | nothing | 16.3 | 12 |
| `10_telescopes/design_layer_api/` | `example_telescope_align.py` | walk-through of aligning a Cassegrain | nothing | 15.4 | 16 |
| `10_telescopes/tma_3plus1/` | `tma_3plus1.py` | 3+1 coronagraph front end: unobscured conic TMA plus an M4 pupil relay (j18 parent) | nothing | 198.5 | 168 |
| `10_telescopes/tma_3plus1/` | `tma_3plus1_aoi_search.py` | the primary f/# step at which the 3+1's per-mirror AOI spread is under 15 deg; writes the geometry file | nothing | 417.5 | 370 |
| `10_telescopes/tma_3plus1/` | `tma_3plus1_optimize.py` | the 3+1 optimized at the geometry the search found | `tma_3plus1_aoi_search` (its geometry file) | 118.8 | 93 |
| `10_telescopes/tma_centered/` | `tma_centered.py` | centered (obscured) j18 TMA beside its unobscured section, with the wavefront-error ladder | nothing | 200.3 | 142 |
| `10_telescopes/tma_centered/` | `tma_centered_fold_search.py` | the M3 pushback and field bias that let the folded feed clear; writes the geometry file | nothing | 35.4 | 24 |
| `10_telescopes/tma_centered/` | `tma_centered_foldfp.py` | the folded, field-biased centered TMA at the geometry the search found, with the aligned detector and the design report | `tma_centered_fold_search` (its geometry file) | 95.4 | 59 |
| `10_telescopes/tma_unobscured/` | `tma_unobscured_search.py` | the slower-M1 ladder for the visible unobscured TMA; writes the geometry file | nothing | 64.9 | 32 |
| `10_telescopes/tma_unobscured/` | `tma_unobscured.py` | the visible unobscured TMA at the geometry the search found, with the aligned detector and the design report | `tma_unobscured_search` (its geometry file) | 159.5 | 105 |
| `10_telescopes/sz_tma/` | `sz_tma.py` | sphere-plus-Zernike unobscured three-mirror telescope (e5mono-derived), polished over the field | nothing | 837.4 | 491 |
| `10_telescopes/freeform_unobscured/` | `freeform_unobscured.py` | freeform unobscured three-mirror telescope built mirror by mirror | nothing | 539.2 | 475 |
| `10_telescopes/offset_imager/` | `offset_imager.py` | the five-stage offset imager (a thin script that calls `pymacos.design.oi`; its own README has the options and the parameters) | nothing | to be measured | to be measured |
| `80_end_to_end/e2e/` | `s1_telescope.py` | stage 1 of the end-to-end example: a folded, field-biased Korsch TMA with freeform refinement, its design report and its saved deck (parameters in `e2e_params.py`) | nothing | 405.2 | 430 |
| `80_end_to_end/e2e/` | `s2_instrument.py` | stage 2 of the end-to-end example: the imaging instrument (an Offner or a zigzag relay behind the telescope focus) that widens the corrected field, solved jointly with the telescope; run with `--s1 FILE` | `s1_telescope` (its `s1_telescope.json`) | 4191.6 | 2514 |

The offset imager is the one exception to the form above: `offset_imager.py` holds no design code, no `PARAMS` and no
`main(out_dir, ...)` of its own, and no `--no-figures` (an unknown option is refused). It imports the package's
`main(argv)` and passes its command line, `--out DIR [--over FILE.json] [--stages N ...] [--iters N] [--dry-run]`, to it:
the same call as `python -m pymacos.design.oi`, which draws no figure. It refuses a `DIR` that holds a result (a file ending
`_run.mat`, `_run.npz` or `_REPORT.md`), not one that is merely not empty. The folder's README lists the options, the
parameters and what is not ported.

## Lenses and a small camera (step D8)

The MATLAB library's four lens and camera templates. Each is one function with MATLAB's options, and a
script: `python 35_lenses/singlet/singlet.py --out DIR [NAME=VALUE ...]`. Each folder's README has "Run it yourself".

| Folder | Script | Designs | MATLAB s | Python s |
|---|---|---|---|---|
| `35_lenses/singlet/` | `singlet.py` | a best-form singlet: plano both ways, the textbook bending, the engine's own bending, a bending scan | 34.2 | 15 |
| `35_lenses/doublet/` | `doublet.py` | a cemented achromat: thin-lens powers, the thick lens solved at F and C, the engine's bending, the focal shift over the band, a bought achromat from the catalogue | 28.0 | 27 |
| `35_lenses/triplet/` | `triplet.py` | a Cooke triplet from a thin-lens seed, polished by rounds of the engine's optimizer over the field | 26.9 | 8 |
| `36_cameras/small_camera/` | `small_camera.py` | a 350 mm Ritchey-Chretien with a two-glass corrector: the deck as built, glasses matched, then a design from the specification alone | 44.1 | 10 |

The camera's figure holds the field
curves; its two layout panels are not drawn in Python yet. Tests: `app/pymacos/tests/design/test_d8c_*.py` against eight recorded MATLAB
runs (`app/pymacos/tests/design/ref/d8/templates/`).

## Bench examples (`40_benches/`)

The MATLAB library's two worked examples of the bench class (`templates/40_benches/NAME/example_NAME.m`), each one
function with MATLAB's options and a script: `python 40_benches/bench_layout/example_bench_layout.py --out DIR
[--no-figures]`. Each folder's README says what it writes. MATLAB s and Python s as above (Python: 2026-12-28, one
engine at a time).

| Folder | Script | Designs | MATLAB s | Python s |
|---|---|---|---|---|
| `40_benches/bench_layout/` | `example_bench_layout.py` | a 13-element folded bench laid out with the bench class, then optimized in three stages: collimate one lens, focus a second, put the detector at the image of a pupil | 61.6 | 31.6 |
| `40_benches/bench_ifo/` | `example_bench_ifo.py` | a Twyman-Green interferometer from two bench prescriptions: seven phase-shifted frames from the engine's propagation, the surface recovered by two phase-shifting formulas and fitted to a truth model | 53.4 | 3.5 |

Tests: `app/pymacos/tests/design/test_bench_example_*.py` (with `bench_common.py`) against two recorded MATLAB runs
(`app/pymacos/tests/design/ref/benches/templates/`; `ref/benches/README.md` says how they were made).

## Visualization (`60_visualization/`)

The MATLAB library's prescription-viewer demo, `templates/60_visualization/view_rx_demo/view_rx_demo.m`:
`python 60_visualization/view_rx_demo/view_rx_demo.py --out DIR [--model N] [--nrays N]`. It reads five stock decks
where the repository keeps them and writes five pictures, the met deck and a copy of `flat.txt` into `DIR`. The folder's
README has the details.

| Folder | Script | Shows | Python s |
|---|---|---|---|
| `60_visualization/view_rx_demo/` | `view_rx_demo.py` | `pymacos.view.view_rx` on a Cassegrain, a coronagraph train and a plain deck with met keywords added; `pymacos.view.view_std` on a hex-segmented and a pie-segmented primary | 21 |

Tests: `app/pymacos/tests/design/test_view_rx_demo.py`.

## Tests

Each template is tested by running it in a new process (`app/pymacos/tests/design/d5t_common.py`, the shared harness) and comparing what
it printed, the variables it left, the deck and the spec it saved with MATLAB's record in
`app/pymacos/tests/design/ref/d5/templates/NAME/` (the offset imager is the exception: its tests are `test_d2*.py` against `app/pymacos/tests/design/ref/d2/`, and `test_oi_template.py` for its command line); a run of a template is marked `template`: `-m "not template"` leaves them out. What is
measured downstream of `align_focal_plane` is held to `RTOL_AFTER_ALIGN` and `ATOL_AFTER_ALIGN` of the harness. The
bounds themselves (those two, and the absolute bounds of the wavefront rms, the peak to valley and the detector's tilt)
are in one place, `app/pymacos/tests/design/align_bounds.py`, which the harness, the tests of the class and the tests of the helpers
import.
