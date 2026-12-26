    >>> psf = macos.intensity(n)                             # the engine's image at the focal plane
    >>> dx = macos.dx_at(n) * 1e6                             # its pixel pitch, m to um
    >>> peak = [int(i) for i in np.unravel_index(psf.argmax(), psf.shape)]
    >>> print(f"{psf.shape[0]} x {psf.shape[1]} pixels, pitch {dx:.4f} um, peak at pixel {peak}")
    256 x 256 pixels, pitch 1.3703 um, peak at pixel [128, 128]
