    >>> import numpy as np
    >>> import pymacos.macos as macos
    >>> macos.init(256)
    >>> rx = "DIR2/s2_instrument.in"
    >>> n = macos.load(rx)
    >>> print(n, "elements; units (base, wave):", macos.sys_units())
    11 elements; units (base, wave): ('m', 'm')
    >>> names = [line.split("=")[1].strip() for line in open(rx) if line.strip().startswith("EltName")]
    >>> for k in range(1, n + 1):                            # the type from the engine, the name from the file
    ...     print(f"  {k:2d}  {macos.elt_info(k)['type']:11s} {names[k - 1]}")
       1  Reflector   M1
       2  Reflector   M2
       3  Reflector   FM
       4  Reflector   M3
       5  Reflector   M4
       6  Reflector   M5
       7  Reflector   M6
       8  Reflector   M7
       9  Return      FP_return
      10  Return      ExitPupil
      11  FocalPlane  FP
    >>> dist, pos, direc, finite, wvl, ape, _, _, _ = macos.src_info()
    >>> print(f"wavelength {wvl * 1e9:.1f} nm, source finite: {finite}")
    wavelength 500.0 nm, source finite: 0
    >>> macos.modify()
    >>> rms_all, n_rays, n_pts = macos.trace_rays(n)         # to the focal plane
    >>> xp = macos.fex()                                     # find the exit pupil
    >>> macos.modify()
    >>> rms_xp, n_rays, n_pts = macos.trace_rays(n - 1)      # to the exit pupil's element
    >>> print("OPD reference in force:", macos.opd_ref())
    OPD reference in force: chief
    >>> w = macos.opd()                                      # meters, base units are m
    >>> ok = macos.opd_mask()
    >>> w_nm = w[ok] * 1e9
    >>> rms = w_nm.std(ddof=1)                               # N - 1 in the divisor
    >>> pv = np.ptp(w_nm)
    >>> print(f"{ok.sum()} of {n_rays} rays in the mask")
    1168 of 1185 rays in the mask
    >>> print(f"rms {rms:.4f} nm = {rms / (wvl * 1e9):.5f} waves at {wvl * 1e9:.0f} nm")
    rms 19.6589 nm = 0.03932 waves at 500 nm
    >>> print(f"peak to valley {pv:.4f} nm = {pv / (wvl * 1e9):.5f} waves")
    peak to valley 77.7629 nm = 0.15553 waves
