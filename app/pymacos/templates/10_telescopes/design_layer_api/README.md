# design_layer_api (Python) -- the design-layer walkthroughs

The Python ports of `example_telescope_design.m` (a 6 m f/20 Ritchey-Chretien: build, describe, compare with a
Cassegrain of the same layout, add the exit pupil, export) and `example_telescope_align.m` (a 1 m f/8 Cassegrain:
build, describe, add the exit pupil, export).

## The System class is not ported

Both MATLAB scripts also use `macos.design.System` (`from_rx`, `vary`, `evaluate`, `optimize`). Python has no such
class yet, so those stages are the function `stage_needs_system_`, which prints one line,
`  (this stage needs the System class, not yet in Python: skipped)`, and nothing else:

| Script | Skipped | Variables not in `ws` |
|---|---|---|
| `example_telescope_design.py` | Stage 3 (single-point evaluation), Stage 5 (align a perturbed secondary) | `s`, `wfe_nom`, `wfe_off`, `res` |
| `example_telescope_align.py` | steps 3 to 5 (`from_rx`, align baseline and +0.5 mm, optimize) | `s`, `m_nom`, `m_off`, `res` |

Every other stage runs.

## Running them

From the root of the repository:

    python app/pymacos/templates/10_telescopes/design_layer_api/example_telescope_design.py --out DIR
    python app/pymacos/templates/10_telescopes/design_layer_api/example_telescope_align.py --out DIR

MATLAB's `exdir = pwd` is `DIR`: required, created, and refused if it exists and is not empty (exit 2). The decks
(`rc_6m_f20.in`, `cass_1m_f8.in`) and specs (`.json` where MATLAB writes `.mat`) are written there. From Python:
`main(out_dir, **overrides)`; `example_telescope_design` has the one constant `MODEL`, `example_telescope_align`
none. The scripts draw no figure.

## Test

`app/pymacos/tests/design/test_d5t_example_telescope_design.py` and `app/pymacos/tests/design/test_d5t_example_telescope_align.py` (records in
`app/pymacos/tests/design/ref/d5/templates/`). The printed line of the temporary deck is compared with the name written `<TMP>.in`.
