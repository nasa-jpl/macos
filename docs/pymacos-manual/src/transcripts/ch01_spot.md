    >>> n = macos.load(rx)                                   # the file as shipped again
    >>> pts, center, shift, csys = macos.spot(n)             # crossings at the focal plane, meters
    >>> r_um = np.hypot(*(pts - pts.mean(axis=0)).T) * 1e6   # distance from their centroid, um
    >>> spot_rms = np.sqrt(np.mean(r_um ** 2))
    >>> airy = 1.22 * wvl * 1e6 * fo["fno"]                  # 1.22 lambda F, um
    >>> print(f"{len(pts)} rays; rms spot radius {spot_rms:.4f} um about the centroid")
    1168 rays; rms spot radius 0.0653 um about the centroid
    >>> print(f"Airy radius 1.22 lambda F = {airy:.4f} um (F = {fo['fno']:.4f}, lambda = {wvl * 1e9:.0f} nm)")
    Airy radius 1.22 lambda F = 10.9770 um (F = 17.9951, lambda = 500 nm)
