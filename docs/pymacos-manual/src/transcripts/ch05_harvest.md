    >>> import contextlib
    >>> import io
    >>> import math
    >>> import os
    >>> from pymacos.design.runners import run_sensitivities

    >>> with contextlib.redirect_stdout(io.StringIO()):                  # the drivers' own log
    ...     sens = run_sensitivities("e2e_pie.in", 2 * math.pi / 180 / 60, "s4", "s4", channels=("dwdx", "dwdz", "dwdgrid"),
    ...                              model_size=128, ng=64, verbose=False)
    >>> print("dwdx", sens["dwdx_J"].shape, "->", sorted(f for f in os.listdir("s4") if f.endswith(".npz")))
    dwdx (3326, 90) -> ['s4_sens.npz']
