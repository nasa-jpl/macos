"""Where the repository's pymacos binding is, and putting it on sys.path.

This package is part of the binding `pymacos`, so the engine in use is the one `pymacos` was loaded from: the variable
MACOS_REPO does NOT choose the engine (a test run against another build sets PYMACOS_SRC, as the binding's tests do).
MACOS_REPO only moves the folder the data files are read from: `data/macos_glass_list.txt` (`glass.py`) and
`app/mmacos/src/+macos/+design/lens_catalog.txt` (`lens.py`); the default is the repository this package is in
(`app/pymacos/src/pymacos/design/paths.py` is five folders below its root)."""
import os
import sys


def repo():
    """The macos checkout the data files are read from (a folder path): the environment variable MACOS_REPO, else the
    repository this file is in
    (design -> pymacos -> src -> pymacos -> app -> the repository root)."""
    env = os.environ.get("MACOS_REPO")
    if env:
        return env
    root = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), *([os.pardir] * 5)))
    if not os.path.isdir(os.path.join(root, "app", "pymacos", "src", "pymacos")):
        raise RuntimeError(f"{os.path.join(root, 'app', 'pymacos', 'src')} not found; set MACOS_REPO to a macos checkout")
    return root


def pymacos_src():
    """The folder of the pymacos sources (a path): <repo>/app/pymacos/src."""
    return os.path.join(repo(), "app", "pymacos", "src")


def setup():
    """The folder the package `pymacos` is loaded from, when it is loaded (it is, inside `pymacos`): nothing else is
    done.  Only if `pymacos` is not imported yet: put <repo>/app/pymacos/src on sys.path (once); returns it."""
    loaded = sys.modules.get("pymacos")
    if loaded is not None and getattr(loaded, "__file__", None):
        return os.path.dirname(os.path.dirname(os.path.abspath(loaded.__file__)))
    sys.dont_write_bytecode = True      # the repository is read only: no __pycache__ written into it
    src = pymacos_src()
    if not os.path.isdir(src):
        raise RuntimeError(f"{src} not found; set MACOS_REPO to a macos checkout (now {repo()})")
    if src not in sys.path:
        sys.path.insert(0, src)
    return src
