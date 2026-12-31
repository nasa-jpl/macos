    >>> macos.modify()
    >>> _, n_rays, _ = macos.trace_rays(n)                   # the full trace
    >>> rs = macos.ray_status(n_rays)
    >>> print(f"{n_rays} rays launched, {rs['n_ok']} reach the focal plane, {rs['n_lost']} are lost")
    1185 rays launched, 1168 reach the focal plane, 17 are lost
    >>> print(f"  obscured {rs['n_obscured']}, missed {rs['n_miss']}, bracket {rs['n_bracket']}, "
    ...       f"max iterations {rs['n_max_iter']}, undefined {rs['n_undef']}")
      obscured 17, missed 0, bracket 0, max iterations 0, undefined 0
    >>> elts, counts = np.unique(rs["fail_elt"][rs["status"] != 0], return_counts=True)
    >>> for e, c in zip(elts, counts):
    ...     print(f"  lost at element {e} ({macos.elt_info(int(e))['type']}): {c} rays")
      lost at element 1 (Reflector): 17 rays
    >>> ob = macos.elt_obs(1)
    >>> hole = ob["vec"][0, 0]
    >>> print(f"element 1 declares {ob['n']} obscuration, type code {int(ob['type'][0])}, first ObsVec entry {hole:.4f} m")
    element 1 declares 1 obscuration, type code 1, first ObsVec entry 0.2320 m
