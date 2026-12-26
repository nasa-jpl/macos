    >>> import numpy as np
    >>> import pymacos.macos as macos
    >>> macos.init(256)
    >>> rx = "docs/mmacos-manual/examples/s1_telescope.in"
    >>> n = macos.load(rx)
    >>> print(n, "elements; units (base, wave):", macos.sys_units())
    7 elements; units (base, wave): ('m', 'm')
    >>> names = [line.split("=")[1].strip() for line in open(rx) if line.strip().startswith("EltName")]
    >>> for k in range(1, n + 1):                            # the type from the engine, the name from the file
    ...     print(f"  {k}  {macos.elt_info(k)['type']:11s} {names[k - 1]}")
      1  Reflector   M1
      2  Reflector   M2
      3  Reflector   FM
      4  Reflector   M3
      5  Return      FP_return
      6  Return      ExitPupil
      7  FocalPlane  FP
    >>> dist, pos, direc, finite, wvl, ape, _, _, _ = macos.src_info()
    >>> tilt = np.degrees(np.arctan2(direc[0, 1], direc[0, 2])) * 60
    >>> print(f"source distance {dist:g} m, finite source: {finite}")
    source distance 1e+22 m, finite source: 0
    >>> print(f"wavelength {wvl * 1e9:.1f} nm, aperture {ape:.3f} m, chief ray tilted {tilt:.4f} arcmin")
    wavelength 500.0 nm, aperture 4.000 m, chief ray tilted 2.0000 arcmin
    >>> fo = macos.first_order_properties()
    >>> print(f"effective focal length {fo['efl_baseunits']:.4f} m, f/{fo['fno']:.4f}")
    effective focal length 71.9804 m, f/17.9951
    >>> print(f"entrance pupil {fo['dpup_m']:.3f} m, lambda/D {fo['lamD_arcsec'] * 1e3:.4f} mas")
    entrance pupil 4.000 m, lambda/D 25.7831 mas
