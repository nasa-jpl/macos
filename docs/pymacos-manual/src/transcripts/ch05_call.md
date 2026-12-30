    >>> from pymacos.design.runners import run_met

    >>> deck, hx, jac, out = (os.path.abspath(p) for p in ("e2e_pie.in", "e2e_pieHx.m", "s4/s4_sens.npz", "s5"))
    >>> art = run_met(deck, hx, jac, out, "e2e_pie", hub=8, aft=9,       # hub: the secondary, aft: the fold
    ...               nf=6,                                              # fiducials on the secondary's rim
    ...               fid_inset=0.025,                                   # fiducial ring inset inside the rim, m
    ...               edge_off=0.005,                                    # launcher clearance outside a segment's edge, m
    ...               min_sep=0.05,                                      # separation of any two launchers, m
    ...               r_extra=0.232, hole_r=0.232,                       # aft ring radius, and the hole it must clear, m
    ...               sig_rot=1e-10, sig_trans=1e-10,                    # prior drift sigma: rad, m
    ...               sig_edge=1e-11, sig_met=1e-12,                     # edge-sensor and gauge noise, m
    ...               mc=200, model_size=128, piston="remove",
    ...               optimize=True, opt={"nf_grid": (6,)}, verbose=False)   # the layout search, six fiducials
    >>> print(sorted(f for f in os.listdir(out) if f.startswith("e2e_pie")))
    ['e2e_pie_met.in', 'e2e_pie_met.mat', 'e2e_pie_met.npz', 'e2e_pie_met_preset.mat', 'e2e_pie_met_report.txt', 'e2e_pie_metopt.in']
    >>> print("dedx", art["dedx"].shape, "dldx", art["dldx"].shape, "dwdx", art["dwdx"].shape, "gain dxdl", art["dxdl"].shape)
    dedx (72, 54) dldx (48, 54) dwdx (3326, 54) gain dxdl (54, 48)
