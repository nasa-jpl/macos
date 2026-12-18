"""Shared pytest fixtures for the pymacos test suite."""
import os
import sys

import pytest

# Windows: under pytest's default output capture the ifx runtime's console writes fail and end the
# process ("forrtl: severe (38): error during write, unit 6, file CONOUT$").  L. Marchen, batch A,
# reported 2026-11-30: 3 runs of 3 crashed with the console on, at the same test; 0 of 3 with
# MACOS_CONSOLE=off.  The engine reads the setting once, at its first init, so it is set here,
# before any test module loads the engine.  A caller's own MACOS_CONSOLE is left alone.
# Tests that start a child process to read the engine's printed text pass context.child_env().
if sys.platform == 'win32':
    os.environ.setdefault('MACOS_CONSOLE', 'off')


@pytest.fixture(scope="session")
def session_dir(tmp_path_factory):
    """Per-session scratch directory for tests that write a temp .in file.

    pytest cleans this up automatically when the session ends. Returns a
    pathlib.Path so callers can do `session_dir / "tempo.in"`.
    """
    return tmp_path_factory.mktemp("pymacos_session")
