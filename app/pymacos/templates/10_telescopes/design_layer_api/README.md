# design_layer_api (Python) -- the design-layer walkthroughs

The Python ports of `example_telescope_design.m` (a 6 m f/20 Ritchey-Chretien: build, describe, evaluate it on axis, compare with a
Cassegrain of the same layout, align a perturbed secondary with the optimizer, add the exit pupil, export)
and `example_telescope_align.m` (a 1 m f/8 Cassegrain: build, describe, align a 0.5 mm secondary despace with the
optimizer, add the exit pupil, export).

## The System class

Both scripts use `pymacos.design.system.System` (`app/pymacos/src/pymacos/design/system.py`): `System.from_rx`, `vary`,
`evaluate` and `optimize`, as the MATLAB scripts use `macos.design.System`. No stage is skipped; neither script prints a
"skipped" line, and the `System` object and its results are in the `ws` dictionary that `main` returns.

| Script | Stages that use `System` | Printed by them |
|---|---|---|
| `example_telescope_design.py` | Stage 3 (single-point evaluation, on axis), Stage 5 (align a perturbed secondary) | the on-axis RMS WFE of the nominal design; the RMS WFE with a +2 mm secondary despace and after `optimize` |
| `example_telescope_align.py` | the baseline and +0.5 mm despace evaluations and the `optimize` call | the WFE of the aligned baseline and of the +0.5 mm despace, then the optimizer's start and end merit, recovered despace and exit flag |

`ws` of `example_telescope_design` holds `s`, `wfe_nom`, `wfe_off` and `res`; that of `example_telescope_align` holds
`s`, `m_nom`, `m_off` and `res`.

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
