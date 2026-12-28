"""offset_imager.py  (templates/10_telescopes/ -- the offset imager, run through the package)
=====================================================================
 WIDE-FIELD IMAGER WITH AN OFFSET FIELD -- THE TEMPLATE
=====================================================================
 Runs the five-stage design flow at the default parameter set (the
 rodgers3 challenge instance), or at the parameter set that overrides
 it (see the parameters in pymacos.design.oi.params, and the README of
 this folder): that is how a different instrument is run.

 This file holds no design code.  The flow is the package's
 (pymacos.design.oi); this script only finds this repository's package
 and hands it the command line, unchanged, so the options, the exit
 codes and the messages are the package's:

   $ python offset_imager.py --out DIR [--over FILE.json]
                             [--stages N ...] [--iters N] [--dry-run]

 It is the same call as  python -m pymacos.design.oi  with the same
 options.  DIR is required (there is no default folder); a folder that
 already holds a result is refused.  --dry-run prints the parameters
 and the variable names of each stage and runs nothing.
=====================================================================
"""
import os
import sys

# this repository's app/pymacos/src (PYMACOS_SRC names another build's), first on the path
_SRC = os.environ.get("PYMACOS_SRC") or os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                                     os.pardir, os.pardir, os.pardir, "src"))
if not sys.path or sys.path[0] != _SRC:
    sys.path.insert(0, _SRC)
_m = sys.modules.get("pymacos")
if _m is not None and getattr(_m, "__file__", None) is None:     # an empty namespace found by accident: not the package
    for _k in [k for k in sys.modules if k == "pymacos" or k.startswith("pymacos.")]:
        del sys.modules[_k]

from pymacos.design.oi.__main__ import main  # noqa: E402

if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
