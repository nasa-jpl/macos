    >>> import contextlib
    >>> import io
    >>> import math
    >>> import os
    >>> from pymacos.design.runners import run_met, run_sensitivities

    >>> with contextlib.redirect_stdout(io.StringIO()):                  # the drivers' own log
    ...     sens = run_sensitivities("e2e_pie.in", 2 * math.pi / 180 / 60, "s4", "s4", channels=("dwdx", "dwdz", "dwdgrid"),
    ...                              model_size=128, ng=64, verbose=False)
    >>> deck, hx, jac, out = (os.path.abspath(p) for p in ("e2e_pie.in", "e2e_pieHx.m", "s4/s4_sens.npz", "s6"))
    >>> met = run_met(deck, hx, jac, os.path.join(out, "met"), "e2e_pie", hub=8, aft=9, nf=6, fid_inset=0.025, edge_off=0.005,
    ...               min_sep=0.05, r_extra=0.232, hole_r=0.232, sig_rot=1e-10, sig_trans=1e-10, sig_edge=1e-11, sig_met=1e-12,
    ...               mc=0, model_size=128, piston="remove", optimize=True, opt={"nf_grid": (6,)}, verbose=False)
    >>> print("harvest", sens["dwdx_J"].shape, sens["dwdz_J"].shape, sens["dwdgrid_J"].shape)
    harvest (3326, 90) (3326, 56) (3326, 42)
    >>> print("truss: dldx", met["dldx"].shape, "dldx_opt", met["dldx_opt"].shape, "bodies", [int(b) for b in met["bodies"]])
    truss: dldx (48, 54) dldx_opt (48, 54) bodies [1, 2, 3, 4, 5, 6, 7, 8, 9]
