    >>> def chief_at_focal_plane(fx, fy):
    ...     set_field(fx, fy)                                 # the function of the field listing
    ...     macos.ray_hist("on")
    ...     macos.modify()
    ...     macos.trace_rays(n)
    ...     hist = macos.ray_pos_hist(n_r)
    ...     macos.ray_hist("off")
    ...     assert hist["ok"][0, n]                           # ray 1 reaches the focal plane
    ...     return hist["P"][:, 0, n]

    >>> delta = 0.1 * arcmin
    >>> efl_x = np.linalg.norm(chief_at_focal_plane(delta, 0) - chief_at_focal_plane(-delta, 0)) / (2 * delta)
    >>> efl_y = np.linalg.norm(chief_at_focal_plane(0, delta) - chief_at_focal_plane(0, -delta)) / (2 * delta)
    >>> n = macos.load(rx)                                   # back to the file's own field
    >>> print("image displacement per radian of field, +-0.1 arcmin about the field point:")
    image displacement per radian of field, +-0.1 arcmin about the field point:
    >>> print(f"  fx direction {efl_x:.4f} m, fy direction {efl_y:.4f} m")
      fx direction 71.9756 m, fy direction 71.9725 m
    >>> print(f"  engine first-order EFL {fo['efl_baseunits']:.4f} m")
      engine first-order EFL 71.9804 m
    >>> print(f"  ratios {efl_x / fo['efl_baseunits']:.5f}, {efl_y / fo['efl_baseunits']:.5f}")
      ratios 0.99993, 0.99989
