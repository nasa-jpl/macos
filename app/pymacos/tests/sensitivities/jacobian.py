"""`jacobian` now lives in the package: `pymacos.design.runners.drivers.jacobian`.  This file keeps the old
import path (`from sensitivities import jacobian`, `python -m sensitivities.jacobian`) and the command line working: imported,
the name `sensitivities.jacobian` IS the package's module (the same object, so a name patched through either is seen
through both); run as a script, it runs the package's `main`.  The code is in the package."""
import os
import sys

_SRC = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir, "src"))
if "pymacos" not in sys.modules and _SRC not in sys.path:          # as the drivers did: this tree's binding
    sys.path.insert(0, _SRC)

from pymacos.design.runners.drivers import jacobian as _impl  # noqa: E402

if __name__ != "__main__":
    sys.modules[__name__] = _impl
