# example_bench_ifo (Python) -- a Twyman-Green interferometer with phase-shifted frames and a surface fit

The Python port of the library's example of the same name. Two prescriptions are built from one parameter set with
`pymacos.design.bench.Bench`: the test arm (beam-splitter, compensator plate, test optic that carries a weak sphere) and
the reference arm (beam-splitter, phase-shifting mirror, internal reflection), both ending in the same output train. The
example then runs it as an instrument:

- the reference arm's field at the recombination plane for seven mirror steps (a wavelength/8 step is pi/2 of fringe
  phase), by the engine's `complex_field`;
- the test arm's field, with each reference field injected at that plane (`apodize_complex`) and propagated to the
  detector, giving seven intensities;
- the phase by de Groot's windowed 7-frame formula and, for comparison, the Hariharan 5-frame formula;
- the surface height, and a least-squares fit of piston, tilt and defocus that recovers the sphere's radius.

## Running it

From the root of the repository:

    python app/pymacos/templates/40_benches/bench_ifo/example_bench_ifo.py --out DIR [--no-figures]

`DIR` is required; it is created, and a `DIR` that exists and is not empty is refused (exit 2). Written there: the two
decks `ifo_test_arm.in` and `ifo_ref_arm.in`, the output `bench_ifo.json` (Python writes JSON where MATLAB writes
`bench_ifo.mat`) and, unless `--no-figures`, the four figures `ifo_test_arm_params.png`, `ifo_ref_arm_params.png`,
`ifo_frames_and_phase.png` and `ifo_surface_recovery.png`. Nothing is written beside the script. From Python:
`main(out_dir, figures=True, **overrides)`; the overrides replace values of the dict `PARAMS` by name (an unknown name
is a `TypeError`) and `main` returns the dict `ws` of the variables MATLAB's script leaves, under MATLAB's names
(without the figure handles).

## What a run gives

The same text as MATLAB's (the files' folder aside) and the same two decks, byte for byte. The numbers of the frames
and of what is computed from them agree with MATLAB's to rounding, not to the last bit (the complex quotient that
builds the injected field is numpy's); the test file says which variable differs by how much and why.

## Test

`app/pymacos/tests/design/test_bench_example_bench_ifo.py` runs it in a new process and compares the text, every
variable, the decks and the saved output with MATLAB's record in
`app/pymacos/tests/design/ref/benches/templates/example_bench_ifo/`.
