# rc_onaxis (Python) -- Parameterized on-axis Ritchey-Chretien designer

The Python port of the library's template of the same name. The classical Cassegrain-form RC: a two-mirror APLANAT
(zero 3rd-order spherical AND coma by construction), so it is diffraction-limited on-axis. Its field is limited by
ASTIGMATISM, which two conics cannot null. The driver builds the RC from your aperture and f-numbers, reports its
first-order properties (including the central obscuration the secondary casts), shows WFE vs field, then
field-balances the conics for a WIDER corrected field and saves that as the deliverable.

## Running it

From the root of the repository:

    python app/pymacos/templates/10_telescopes/rc_onaxis/rc_onaxis.py --out DIR [--no-figures]

`DIR` is required; it is created, and a `DIR` that exists and is not empty is refused (exit 2). The deck
`rc_onaxis.in`, the spec `rc_onaxis.json` (Python writes JSON where MATLAB writes `.mat`) and the figures are
written there, nothing beside the script. From Python: `main(out_dir, figures=True, **overrides)`; the overrides
replace values of the dict `PARAMS` by name (an unknown name is a `TypeError`) and `main` returns the dict `ws`
of the variables MATLAB's script leaves.

## What a run gives

The same text as MATLAB's (the files' folder aside). The layout view is not ported yet (the figures slice adds
`view_layout`): that block prints `layout skipped (...)`.

## Test

`app/pymacos/tests/design/test_d5t_rc_onaxis.py` runs the template in a new process and compares the text, every variable, the deck and
the saved spec with MATLAB's record in `app/pymacos/tests/design/ref/d5/templates/rc_onaxis/`.
