"""Where things are, for every test of the design layer (one helper, computed from this file's own place).

REF        the stored MATLAB records, `tests/design/ref`
SRC        the folder that holds the package `pymacos` (`pymacos.design` is inside it): the environment variable
           PYMACOS_SRC when it is set (a run against another build, as in the binding's `tests/context.py`), else
           this tree's `app/pymacos/src`.  A test that starts a child Python gives the child this folder.
TEMPLATES  `app/pymacos/templates`, the example scripts (`10_telescopes/`, `35_lenses/`, `36_cameras/`)
"""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(HERE, "ref")
SRC = os.path.abspath(os.environ.get("PYMACOS_SRC", os.path.join(HERE, os.pardir, os.pardir, "src")))
TEMPLATES = os.path.abspath(os.path.join(HERE, os.pardir, os.pardir, "templates"))
