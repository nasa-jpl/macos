"""The engine session: the binding started in this process, its model size, and the engine's console output made
quiet.

The engine works at one model size at a time (128, 256, 512, ...).  Two things depend on it: the largest ray grid
a deck may ask for, and the number of rays in a DRAWN fan (65 at size 128, 101 at 256 and above; measured
2026-12-26), from which the design layer sizes apertures and tests clipping.  So a result made from drawn fans is
the same as MATLAB's only when the engine is at the size MATLAB had it, and MATLAB's design classes put it at the
design's own `model_size` at every build.  `restart(size)` does that here.

Measured 2026-12-26 on a Linux build: the size changed 256, 128, 256, 128, 512, 128, 256 in one process, a load and
a trace after each, gave the same rays every time.  An earlier engine crashed on a change from 128 to 512; that
fault is not known to be closed on every build, so a code that needs no change of size should ask once for the
largest size it will need."""
import contextlib
import os
import sys

from . import paths

_M = {"macos": None, "size": None}


def macos(model_size=128):
    """The binding, started at model_size (128, 256, 512, ...) the first time.  Later: the same or a smaller size
    returns the engine as it is; a LARGER size re-initializes it at that size (the loaded deck is then gone)."""
    if _M["macos"] is None:
        paths.setup()
        from pymacos import macos as m
        with quiet():
            m.init(int(model_size))
        _M["macos"], _M["size"] = m, int(model_size)
    elif model_size > _M["size"]:
        restart(model_size)
    return _M["macos"]


def engine():
    """The binding, which must already be started (a scorer does not choose the model size: the caller does, as
    macos.init(P.model) is the caller's in the MATLAB).  Raises RuntimeError if `macos(size)` was not called."""
    if _M["macos"] is None:
        raise RuntimeError("the engine is not started: call session.macos(P['model']) first")
    return _M["macos"]


def restart(model_size=None):
    """MATLAB's `macos.init(size)` of an engine that is already started: the binding's `init` again, at
    `model_size` (default: the size the session has), which becomes the session's size.  At an unchanged size the
    engine zeroes its work arrays and keeps the loaded deck, the stop and the modes; at another size it allocates
    anew and the deck is gone.  Raises RuntimeError if the engine was never started."""
    if _M["macos"] is None:
        raise RuntimeError("the engine is not started: call session.macos(P['model']) first")
    n = int(_M["size"] if model_size is None else model_size)
    with quiet():
        _M["macos"].init(n)
    _M["size"] = n


def size():
    """The model size the engine is at, or None before the first `macos` call."""
    return _M["size"]


@contextlib.contextmanager
def quiet(on=True):
    """Send the engine's console output (fd 1, written by Fortran) to nowhere for the duration."""
    if not on:
        yield
        return
    sys.stdout.flush()
    saved = os.dup(1)
    null = os.open(os.devnull, os.O_WRONLY)
    try:
        os.dup2(null, 1)
        yield
    finally:
        os.dup2(saved, 1)
        os.close(null)
        os.close(saved)
