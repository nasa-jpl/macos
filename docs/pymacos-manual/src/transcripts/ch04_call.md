    >>> import contextlib
    >>> import io
    >>> import math
    >>> import os
    >>> import numpy as np
    >>> from pymacos.design.runners import run_sensitivities

    >>> fov = 2 * math.pi / 180 / 60                    # the half-field, +-2 arcmin, in radians
    >>> with contextlib.redirect_stdout(io.StringIO()) as log:      # the drivers' own log, one line per field and step
    ...     out = run_sensitivities("e2e_pie.in", fov, "s4", "s4", channels=("dwdx", "dwdz", "dwdgrid"),
    ...                             model_size=128, ng=64, verbose=False)
    >>> print(len(log.getvalue().splitlines()), "lines of log")
    85 lines of log
    >>> for ch in ("dwdx", "dwdz", "dwdgrid"):
    ...     print(f"{ch:8s} J {out[ch + '_J'].shape}, {len(out[ch + '_names'])} columns, first {out[ch + '_names'][0]}")
    dwdx     J (3326, 90), 90 columns, first Elt 1 Rx
    dwdz     J (3326, 56), 56 columns, first Elt 1 MonZern4
    dwdgrid  J (3326, 42), 42 columns, first Elt 1 Grid1
    >>> print("fields:", list(out["dwdx_field_names"]), "rays per field:", [int(n) for n in np.bincount(out["dwdx_row_field"])])
    fields: ['C', 'UL', 'UR', 'LL', 'LR'] rays per field: [666, 665, 665, 665, 665]
    >>> print("written:", sorted(f for f in os.listdir("s4") if f.startswith("s4_")))
    written: ['s4_grid.in', 's4_sens.mat', 's4_sens.npz']
