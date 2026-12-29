# Known answers for the bench examples

MATLAB R2026a (Update 2) on Linux, 2026-12-28. Two examples of the MATLAB library's `templates/40_benches/` were run,
each in a new MATLAB session and without an error, by the recorder of the telescope templates,
`ref/d5/export_d5_template.m`, in a scratch copy of the library's layout (so that the files an example writes beside
itself did not land in the library). The Python tests read these files and never start MATLAB.

`templates/SCRIPT/` for SCRIPT = `example_bench_layout` (MATLAB ran it in 62 s) and `example_bench_ifo` (53 s):

| file | what it is |
|---|---|
| `SCRIPT.txt` | everything the example printed, its own folder written `<HERE>`; a MATLAB warning about graphics acceleration is in it (the tests drop MATLAB's warning blocks) |
| `SCRIPT_ws.mat` | one struct `REF` (format v7): `REF.ws` every variable the example left (71 and 67), made plain (a bench object is the text `<macos.design.Bench>`, a figure the text `<matlab.ui.Figure>`, a function handle its text; a text holds `<HERE>` for the folder); `REF.seconds`, `REF.err` (empty), `REF.matlab`, `REF.script`. The complex fields of the interferometer (`Er`, `Et`, `E0`, `E1`, `Ed`, `Etk`, `M`, `q`) are complex arrays: read the file without scipy's `mat_dtype=True`, which drops the imaginary part (`bench_common.load_ref` does) |
| `bench_layout_seed.in`, `_stageA.in`, `_stageB.in`, `_opt.in` | the four decks the layout example saved |
| `ifo_test_arm.in`, `ifo_ref_arm.in` | the two decks the interferometer example saved |
| `bench_layout.mat`, `bench_ifo.mat` | the output struct `out` each example saved, with the deck paths reduced to file names |
| `*.png` | MATLAB's figures. Not compared: the tests only check that Python draws a picture of each name |

The stored numbers are the answers of one run on one machine. Python's engine gives the same rays to the last bit on
the machine that made them (`d5_cases.strict()`); `app/pymacos/tests/design/bench_common.py` compares exactly and names
each bound it allows (a measured value and a cause, in the test file).

`beam_focus_ref.mat` and `export_beam_focus.m` in this folder are the known answers of `beam_focus`, made
from the layout example's decks; they are not described here.
