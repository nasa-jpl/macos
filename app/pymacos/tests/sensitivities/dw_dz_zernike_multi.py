"""`dw_dz_zernike_multi` now lives in the package: `pymacos.design.runners.drivers.dw_dz_zernike_multi`.  This file keeps the old
import path (`from sensitivities import dw_dz_zernike_multi`, `python -m sensitivities.dw_dz_zernike_multi`) and the command line working: imported,
the name `sensitivities.dw_dz_zernike_multi` IS the package's module (the same object, so a name patched through either is seen
through both); run as a script, it runs the package's `main`.  The code is in the package."""
import os
import sys

_SRC = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir, "src"))
if "pymacos" not in sys.modules and _SRC not in sys.path:          # as the drivers did: this tree's binding
    sys.path.insert(0, _SRC)

from pymacos.design.runners.drivers import dw_dz_zernike_multi as _impl  # noqa: E402

if __name__ != "__main__":
    sys.modules[__name__] = _impl
else:
    sys.exit(_impl.main())
