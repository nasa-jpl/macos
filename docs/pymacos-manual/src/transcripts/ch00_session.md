    >>> import numpy as np
    >>> import pymacos.macos as macos
    >>> macos.init(256)
    >>> n_elt = macos.load("app/pymacos/tests/Rx/Rx_e5hex1.in")
    >>> n_elt
    13
    >>> macos.modify()
    >>> macos.trace_rays(-1)
    (3.6223468877552726e-05, 41712, 256)
    >>> macos.fex()
    array([-2.52373552e+03,  0.00000000e+00, -6.87444055e-02,  9.97634305e-01,
            0.00000000e+00, -6.45989795e+03,  1.15752663e+03])
    >>> macos.modify()
    >>> macos.trace_rays(-2)
    (1.106158689631852e-05, 41712, 256)
    >>> w = macos.opd()
    >>> ok = macos.opd_mask()
    >>> w_nm = w[ok] * 1e6   # the prescription's lengths are mm
    >>> print(f"{ok.sum()} rays passed; OPD in nm")
    41711 rays passed; OPD in nm
    >>> print(f"rms {w_nm.std():.1f} nm, peak to valley {np.ptp(w_nm):.1f} nm")
    rms 11.1 nm, peak to valley 60.1 nm
