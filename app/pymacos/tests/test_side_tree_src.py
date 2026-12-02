"""A child process a test starts must load the library the suite itself loaded.

PYMACOS_SRC points the suite at another build's src/ (context.py).  Five tests that start a
child Python gave it this tree's src/ instead, so in a side-tree run their children tested a
different library from the one under test (L. Marchen's Windows report, 2026-11-20, item O5).
context.SRC is the one name for that folder.
"""
import re
import subprocess
import sys
from pathlib import Path

from context import SRC, child_env      # puts SRC on sys.path; pymacos is importable after it

import pymacos

HERE = Path(__file__).resolve().parent


def test_a_child_given_SRC_loads_the_suites_own_library():
    code = "import sys; sys.path.insert(0, %r)\nimport pymacos\nprint('FROM', pymacos.__file__)" % SRC
    r = subprocess.run([sys.executable, '-c', code], env=child_env(), capture_output=True, text=True, timeout=120)
    assert r.returncode == 0, r.stderr[-1000:]
    child = Path(r.stdout.split('FROM', 1)[1].strip()).resolve()
    assert child == Path(pymacos.__file__).resolve(), (child, pymacos.__file__)


def test_no_test_hard_codes_the_source_folder_for_a_child():
    """A path put on a child's sys.path is SRC, or reads PYMACOS_SRC on the same line."""
    bad = []
    for f in sorted(HERE.rglob('*.py')):
        if f.name == Path(__file__).name:
            continue
        for k, line in enumerate(f.read_text(errors='replace').splitlines(), 1):
            if re.search(r"parent\s*/\s*'src'", line) and 'PYMACOS_SRC' not in line:
                bad.append('%s:%d' % (f.relative_to(HERE), k))
    assert not bad, bad
