    >>> Jz = center_block(jac, "dwdz", "remove", cbm)
    >>> Jg = center_block(jac, "dwdgrid", "remove", cbm)
    >>> hB = make_history("B", Bc * cbm, dmdx, nb, nseg, z_names=list(Jz["names"]), Bz=Jz["B"] * cbm, Bg=Jg["B"] * cbm,
    ...                   T=50, dt=10.0)
    >>> artB = run_simulator(deck, hx, jac, met, hB["ts"], os.path.join(out, "simB"), "s7B", met_rx=met["metopt_in"],
    ...                      use_opt=True, model_size=128, dmdz=cmp["dmdz"], verbose=False, **hB["run_kw"])
    >>> print("B:", artB["exit_pupil"], "| states: x", hB["ts"]["x"].shape, "z", hB["ts"]["z"].shape, "g", hB["ts"]["g"].shape)
    B: finder | states: x (54, 50) z (56, 50) g (42, 50)
