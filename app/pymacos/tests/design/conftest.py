import os
import sys

import where
from design_checks import MEASURE_NOTE, measuring as _measuring

if where.SRC not in sys.path:
    sys.path.insert(0, where.SRC)          # the folder that holds pymacos (PYMACOS_SRC, else this tree's src)

# The hooks below act only on a run that collected at least one test from this folder.
_DESIGN = {"collected": False}


def _is_design(path):
    p = os.path.abspath(str(path))
    return p == where.HERE or p.startswith(where.HERE + os.sep)


def pytest_collection_modifyitems(config, items):
    _DESIGN["collected"] = any(_is_design(it.path) for it in items)
    if _DESIGN["collected"] and _measuring():
        config.get_terminal_writer().line("*** %s (file %s) ***" % (MEASURE_NOTE, os.environ["PYDESIGN_MEASURE"]),
                                          red=True, bold=True)


def pytest_configure(config):
    config.addinivalue_line("markers", "needs_macos: the test needs a macos checkout with pymacos")
    config.addinivalue_line("markers", "slow: about 50 s (a dense 11 x 11 map fixture); deselect with -m \"not slow\"")
    config.addinivalue_line("markers", "template: a whole template run, seconds to minutes; deselect with -m \"not template\"")


ENGINE_NEEDS = "45a0d817"          # the commit of this repository that the design layer needs


def _engine_checkout():
    """(repo, state): state is 'ok', 'old' or 'unknown' (git could not say)."""
    import subprocess
    from pymacos.design import paths
    repo = paths.repo()
    try:
        r = subprocess.run(["git", "-C", repo, "merge-base", "--is-ancestor", ENGINE_NEEDS, "HEAD"],
                           capture_output=True, text=True, timeout=20)
    except Exception:
        return repo, "unknown"
    return repo, {0: "ok", 1: "old"}.get(r.returncode, "unknown")


def pytest_sessionfinish(session, exitstatus):
    """A measurement run never ends with exit status 0, whatever passed: it cannot be taken for a green run."""
    if _DESIGN["collected"] and _measuring() and int(exitstatus) == 0:
        session.exitstatus = 1


def pytest_terminal_summary(terminalreporter):
    if not _DESIGN["collected"]:
        return
    if _measuring():
        terminalreporter.write_line("*** %s ***" % MEASURE_NOTE, red=True, bold=True)
    """A line at the end of a run when the engine checkout is older than ENGINE_NEEDS.  An older engine
    passes the tests of steps D1 to D4 and fails the wavefront tests of D5 (its exit-pupil finder leaves a pupil
    that loses every ray): say so in words, beside the failures."""
    repo, state = _engine_checkout()
    if state == "old":
        terminalreporter.write_line(
            "*** the engine checkout %s is OLDER than commit %s, which the design layer needs (an engine at or after it of this repository): the wavefront tests of "
            "design-layer step D5 fail on it.  Set PYMACOS_SRC to the src of a newer build. ***" % (repo, ENGINE_NEEDS))
    # B38b: on a machine whose rays are not MATLAB's, the rule each template was held to (said once a template)
    d5 = sys.modules.get("d5_cases")
    for name, rule in sorted(getattr(d5, "SPREAD_SAID", {}).items()):
        terminalreporter.write_line("template %s: %s" % (name, rule))


def pytest_runtest_setup(item):
    import pytest
    if _is_design(item.path) and item.get_closest_marker("needs_macos") is not None:
        from pymacos.design import paths
        if not os.path.isdir(paths.pymacos_src()):
            pytest.skip("needs a macos checkout with pymacos: set PYMACOS_SRC")
