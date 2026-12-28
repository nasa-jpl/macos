# ref/d4: MATLAB's answers for step D4 (first-order tools and seeds)

Made on 2026-12-25 by `export_d4.m` in this folder, with MATLAB R2026a and the MATLAB library of the public macos
repository at `dev` commit 161dfd0b (the nine functions and the engine sources are the same there as on the
branch the run used). The Python tests `tests/test_d4_*.py` read these files and never start MATLAB.

| File | What |
|---|---|
| `d4_ref.mat` | one variable `REF`: 19 cases of `seidel_seed`, 7 of `seidel_seed_nflip`, 18 of `tma_layout`, 25 field sets, `first_order_properties` at four points of a sequence, 16 cases of `add_exit_pupil`, 9 of `append_rx` |
| `decks/Rx_*.in` | three fixture decks copied from the macos repository's tests |
| `decks/cass_*.in`, `ap_tel*.in`, `ap_back.in`, `ap_mmbench.in` | inputs made by the export: the Cassegrain fixture with one thing changed, and the telescope and the two benches of the MATLAB test `tAppendRx.m` |
| `decks/xp_*.in`, `cass_auto_xp.in`, `ap_*.in` (the others) | the decks MATLAB wrote: the answers the Python output is compared with |

To make them again: start MATLAB with the library on the path (`mmacos_setup`), add this folder to the path, and
call `export_d4(THIS_FOLDER, LIBRARY_FOLDER)`, where the second argument is the `app/mmacos` folder of a macos
checkout; then, in a NEW MATLAB process, `export_d4(THIS_FOLDER, LIBRARY_FOLDER, 'fop256')`. About one minute each. A case whose `err` is not empty is one MATLAB refused, with that error identifier.

Three things MATLAB's answers show about the library itself:

- `seidel_seed`'s option `stop` has no visible effect: for every stop the conics, the focus and the focal length
  agree to about 1e-13 (relative 1e-11 in the four-mirror case).
- `add_exit_pupil`'s option `mode` has no visible effect: the exit pupil is bit-identical between the chief-ray
  and the centroid mode in every pair of cases here, one of them an off-axis three-mirror deck probed at 5 mrad.
- A deck whose ray grid (`nGridpts`) is larger than the engine's model size is traced on a coarser grid: the
  far-field fixture (grid 256) read at model size 128 gives a focal length of 22.4743075 from
  `first_order_properties`, and 22.4742861 at 256 and at 512 (1e-6 relative). So its answers here were made in a
  second MATLAB process at model size 256, and the D4 tests start the engine at 256.
