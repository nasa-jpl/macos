    >>> import numpy as np
    >>> from pymacos.design.runners import make_history, run_simulator
    >>> from pymacos.design.runners.met_layout import edge_sensors
    >>> from pymacos.design.runners.simulate import center_block, dwdx_cols

    >>> cbm = 1.0                                       # meters per base unit of the deck
    >>> bodies, nseg = met["bodies"], met["seg"]["nseg"]
    >>> nb = len(bodies)
    >>> Jx = center_block(jac, "dwdx", "remove", cbm)
    >>> Bc, _ = dwdx_cols(Jx["B"], Jx["names"], bodies)             # center-field OPD per rad and per m, the bodies' columns
    >>> es = edge_sensors(hx)
    >>> dedx = np.zeros((es["nmeas"], 6 * nb))
    >>> dedx[:, :6 * nseg] = es["dedx"]
    >>> for s in range(nseg):
    ...     dedx[:, 6 * s:6 * s + 3] *= cbm
    >>> dmdx = np.vstack([met["dldx_opt"], dedx])                   # the measurement matrix [dldx; dedx]

    >>> hA = make_history("A", Bc * cbm, dmdx, nb, nseg, T=50, dt=10.0)       # 50 frames of 10 s
    >>> artA = run_simulator(deck, hx, jac, met, hA["ts"], os.path.join(out, "simA"), "s7A", met_rx=met["metopt_in"],
    ...                      use_opt=True, model_size=128, meas_bias=hA["meas_bias"], verbose=False, **hA["run_kw"])
    >>> print("A:", artA["exit_pupil"], "| frames", len(artA["t"]), "| reset frames", [int(f) for f in artA["reset_frames"]])
    A: finder | frames 51 | reset frames [40]
