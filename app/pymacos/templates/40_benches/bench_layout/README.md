# example_bench_layout (Python) -- a folded bench laid out with the bench class and optimized in three stages

The Python port of the library's example of the same name. A 13-element folded test bench (point source, baffle,
collimating lens L1, beam-splitter, test mirror, beam-splitter again, two folds, imaging lens L2, focal mask, detector)
is laid out sequentially with `pymacos.design.bench.Bench`, written as a deck, loaded, and checked against the engine
(the bench's chief ray and the engine's must agree within 1e-6 mm, the bar the script enforces; the run prints
the difference). Then three stages:

- **A** solves L1's radius and conic so the beam is collimated at the test mirror (a ray-direction cost), and reads the
  result by its wavefront with `pymacos.design.beam.beam_focus`;
- **B** freezes L1 and solves L2 for the smallest transverse spot on the mask;
- **C** trims the detector to the image of the test mirror's pupil: tilt the mirror a little and minimize the chief
  ray's displacement at the detector over its position (`pymacos.design.mlfminbnd.fminbnd`).

The two simplex searches are `pymacos.design.neldermead.fminsearch`, which follows MATLAB's `fminsearch` step for step.

## Running it

From the root of the repository:

    python app/pymacos/templates/40_benches/bench_layout/example_bench_layout.py --out DIR [--no-figures]

`DIR` is required; it is created, and a `DIR` that exists and is not empty is refused (exit 2). Written there: the
four decks `bench_layout_seed.in`, `bench_layout_stageA.in`, `bench_layout_stageB.in` and `bench_layout_opt.in`, the
output `bench_layout.json` (Python writes JSON where MATLAB writes `bench_layout.mat`) and, unless `--no-figures`, the
three figures `bench_layout_params.png` (the input schematic), `bench_layout_view_rx.png` and
`bench_layout_view_std.png`. Nothing is written beside the script. From Python: `main(out_dir, figures=True,
**overrides)`; the overrides replace values of the dict `PARAMS` by name (an unknown name is a `TypeError`) and `main`
returns the dict `ws` of the variables MATLAB's script leaves, under MATLAB's names (without the function handle
`shift` and the figure handles).

## What a run gives

The same text as MATLAB's (the files' folder aside) and the same four decks, byte for byte. About half a minute.

## Test

`app/pymacos/tests/design/test_bench_example_bench_layout.py` runs it in a new process and compares the text, every
variable, the decks and the saved output with MATLAB's record in
`app/pymacos/tests/design/ref/benches/templates/example_bench_layout/`.
