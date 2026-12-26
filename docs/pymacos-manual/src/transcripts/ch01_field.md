    >>> def rotate(v, axis, angle):
    ...     axis = np.asarray(axis, float)
    ...     return (v * np.cos(angle) + np.cross(axis, v) * np.sin(angle)
    ...             + axis * (axis @ v) * (1 - np.cos(angle)))

    >>> dist, pos0, dir0, _ = macos.src_fov()                # the file's own field point
    >>> macos.ray_hist("on")
    >>> n_r = macos.trace_rays(n)[1]
    >>> on_m1 = macos.ray_pos_hist(n_r)["P"][:, 0, 1]        # where the chief ray meets element 1
    >>> macos.ray_hist("off")
    >>> lever = np.linalg.norm(on_m1 - pos0)

    >>> def set_field(fx, fy):
    ...     """Turn the chief ray by fx about y and -fy about x (radians); it still meets element 1 where it did."""
    ...     d = rotate(rotate(dir0, [0, 1, 0], fx), [1, 0, 0], -fy)
    ...     macos.src_fov(src_pos=on_m1 - lever * d, src_dir=d, src_dist=dist)

    >>> def wfe_nm(fx, fy):
    ...     set_field(fx, fy)
    ...     macos.modify(); macos.trace_rays(n); macos.fex()
    ...     macos.modify(); macos.trace_rays(n - 1)
    ...     w = macos.opd()[macos.opd_mask()] * 1e9
    ...     return w.std(ddof=1), np.ptp(w)                  # rms and peak to valley, the same rays

    >>> arcmin = np.pi / 180 / 60
    >>> grid = np.linspace(-1.0, 1.0, 5)                     # arcmin, in each field direction
    >>> res = np.array([[wfe_nm(fx * arcmin, fy * arcmin) for fx in grid] for fy in grid])
    >>> rms_map, pv_map = res[:, :, 0], res[:, :, 1]
    >>> for name, m_ in (("rms", rms_map), ("peak to valley", pv_map)):
    ...     print(f"{name} wavefront (nm), rows fy = +1 ... -1 arcmin, columns fx = -1 ... +1 arcmin")
    ...     for row in m_[::-1]:
    ...         print("  " + "  ".join(f"{v:7.3f}" for v in row))
    rms wavefront (nm), rows fy = +1 ... -1 arcmin, columns fx = -1 ... +1 arcmin
        9.984    7.864    8.175    7.864    9.984
        7.875    2.231    1.918    2.231    7.875
        8.208    1.903    0.398    1.903    8.208
        7.908    2.264    1.949    2.264    7.908
       10.022    7.923    8.248    7.923   10.022
    peak to valley wavefront (nm), rows fy = +1 ... -1 arcmin, columns fx = -1 ... +1 arcmin
       40.556   32.700   30.711   32.700   40.556
       32.722    9.422    7.907    9.422   32.722
       30.962    7.992    1.565    7.992   30.962
       33.024    9.476    8.147    9.476   33.024
       40.511   33.205   31.036   33.205   40.511
    >>> n = macos.load(rx)                                   # back to the file's own field
    >>> dist1, pos1, dir1, _ = macos.src_fov()
    >>> print("field restored, largest differences:", np.abs(dir1 - dir0).max(), np.abs(pos1 - pos0).max())
    field restored, largest differences: 0.0 0.0
