"""The sensitivity drivers: the perturbation channels, the finite-difference Jacobian and the command-line drivers
for the rigid-body (dw/dx) and figure-mode (dw/dz) sweeps, single-field and multi-field.

They lived in `app/pymacos/tests/sensitivities/`, where files of the same names still call them
(`run_dw_dx.sh`, `run_dw_dz_zernike.sh`).  `pymacos.design.runners.sensitivities` runs the two multi-field drivers
with MATLAB's defaults."""
