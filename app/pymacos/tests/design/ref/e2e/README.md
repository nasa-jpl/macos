# ref/e2e -- MATLAB's record of the end-to-end example

What MATLAB made of each stage of the end-to-end example (`app/mmacos/templates/80_end_to_end/e2e/`), kept for the
tests of the Python stages (`tests/design/test_e2e_*.py`, helpers in `tests/design/e2e_common.py`). It is the same
kind of record as `ref/d5/templates/` holds for the telescope templates, made by the same recorder.

## How it was made

`run_e2e_stage.sh LIB OUT REFD5 SCRIPT [FILE ...]` runs one stage script in its own new MATLAB session, in a scratch
copy of the library's layout, through `export_d5_template.m` (in `ref/d5/`). The header of `run_e2e_stage.sh` says what
each argument is. Files of earlier stages the script reads are copied beside it first.
The saved spec's `rx_path` holds the deck's full path when MATLAB writes it; in this record it was reduced to the file
name, and nothing else was changed.

## `templates/s1_telescope/` (stage 1, recorded 2026-12-28, 405 s, no error)

| File | Holds |
|---|---|
| `s1_telescope.txt` | everything the stage printed; its own folder is written `<HERE>` |
| `s1_telescope_ws.mat` | one struct `REF`: `REF.ws`, the 65 variables the script left (the parameter struct `P` among them); `REF.seconds` |
| `s1_telescope.in` | the deck the stage saved |
| `s1_telescope.mat` | what the stage saved for stage 2: `spec` and the variables `P R bias fa lay lz pm r3 r4 r_hole rpt tsp` |
| `s1_report.txt` | the design report it wrote |
| `s1_views.png`, `s1_wfe_field.png`, `s1_fpmap.png` | MATLAB's figures (the tests check that the Python stage draws the same three, not that they look alike) |

## `templates/s1_telescope/s1_fit_replay.mat` and `s1_telescope_log.diff` (the instrumented copy)

`s1_fit_replay.mat` (one struct `REF`) holds what MATLAB made in stage [3] of stage 1: `conics_before_fit` (the conic
solve before the focal-plane fit), `fit` (MATLAB's return of `align_focal_plane('grid', 3, ...)`: `fields`, `foci`,
`fp_vpt`, `psi`, `tilt_deg`, `defocus_m`, `sag_m`, `spot_rms_m`, `fit_rms_m`), `conics_after_fit`, the two solves'
`wfe_before_fit` and `wfe_after_fit`, `bias` and `bias_seed`.  It was made by a COPY of the stage with three lines added,
not by the stage itself: `s1_telescope_log.diff` (in `ref/e2e/`) is the difference of the two, four lines: three added,
one changed.  The copy saved its variables to a scratch file (`DIAG_FILE.mat` in the diff: the solves' results and the fit's
return, and the specs) and stops after stage [3]; from that file MATLAB wrote the small record `s1_fit_replay.mat` (the two
conic solves' results and the fit's return; no spec, no path).  MATLAB's return of the later fit (grid 5) is `REF.ws.fa` of the main record.

Why: measured with it, the conic solve before the fit is Python's to the last bit; the fit's foci and center focus are
too, and its plane normal `psi` differs by 4.4e-16 (numpy's SVD is not MATLAB's); the solve after the fit then ends
6.7e-7 from MATLAB's, and with MATLAB's `psi` put in it equals MATLAB's exactly.  The tests replay MATLAB's `psi`
(`e2e_common.run_replay`) for the exact comparison, and bound the free-running run (`test_e2e_s1_telescope.py`).

## `templates/s2_instrument/` (stage 2, recorded 2026-12-29, 4192 s, no error)

Same files as stage 1 (`s2_instrument.txt`, `s2_instrument_ws.mat` with `REF.ws` and `REF.seconds`, `s2_instrument.in`,
`s2_instrument.mat`, `s2_report.txt`, three figures), without the instrumented copy. Its input was MATLAB's own
`s1_telescope.mat` above. The test for stage 2 writes that file as the JSON of a stage-1 run
(`e2e_common.write_s1_record_json`; the MATLAB `string` values of `P` are read from `REF.ws.P` of stage 1), so that stage 2
starts from MATLAB's stage-1 numbers bit for bit. The record keeps the stage's `s1.spec.rx_path` empty and its `.mat` holds
the file name only; the test compares neither.
