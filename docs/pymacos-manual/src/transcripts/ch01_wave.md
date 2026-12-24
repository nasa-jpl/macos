    >>> print("OPD reference in force:", macos.opd_ref())
    OPD reference in force: chief
    >>> macos.modify()
    >>> rms_all, n_rays, n_pts = macos.trace_rays(n)         # to the focal plane
    >>> xp = macos.fex()                                     # find the exit pupil
    >>> macos.modify()
    >>> rms_xp, n_rays, n_pts = macos.trace_rays(n - 1)      # to the exit pupil's element
    >>> w = macos.opd()                                      # meters, base units are m
    >>> ok = macos.opd_mask()
    >>> print(f"trace_rays returned a {n_pts} point grid; the OPD map has shape {w.shape}")
    trace_rays returned a 41 point grid; the OPD map has shape (41, 41)
    >>> w_nm = w[ok] * 1e9
    >>> rms = w_nm.std(ddof=1)                               # N - 1 in the divisor
    >>> pv = np.ptp(w_nm)
    >>> print(f"{ok.sum()} of {n_rays} rays in the mask")
    1168 of 1185 rays in the mask
    >>> print(f"rms {rms:.4f} nm = {rms / (wvl * 1e9):.5f} waves at {wvl * 1e9:.0f} nm")
    rms 0.3977 nm = 0.00080 waves at 500 nm
    >>> print(f"peak to valley {pv:.4f} nm = {pv / (wvl * 1e9):.5f} waves")
    peak to valley 1.5652 nm = 0.00313 waves
    >>> print(f"the engine's own rms for the same trace: {rms_xp * 1e9:.4f} nm")
    the engine's own rms for the same trace: 0.3977 nm
    >>> efl_after = macos.first_order_properties()["efl_baseunits"]
    >>> print(f"effective focal length now, after fex: {efl_after:.4f} m (it was {fo['efl_baseunits']:.4f} m)")
    effective focal length now, after fex: 71.9804 m (it was 71.9804 m)
