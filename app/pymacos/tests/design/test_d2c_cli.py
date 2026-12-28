"""D2c test 10: the command line `python -m pymacos.design.oi`, with no engine: --dry-run prints the parameters and the
variable names and writes nothing; a folder that holds a stored result is refused."""
import json
import os
import re
import subprocess
import sys

import numpy as np
import pytest

from test_d2a_common import OVER
from test_d2c_vars import COUNTS

from where import SRC as PKG_ROOT  # noqa: E402          # the folder that holds the package pymacos


def over_file(tmp_path, run="d2c"):
    over = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in OVER[run].items()}
    p = tmp_path / "over.json"
    p.write_text(json.dumps(over))
    return str(p)


def cli(*args):
    return subprocess.run([sys.executable, "-B", "-m", "pymacos.design.oi", *args], cwd=PKG_ROOT, capture_output=True,
                          text=True, timeout=120)


def listing(folder):
    return sorted(os.path.join(d, f) for d, _, fs in os.walk(folder) for f in fs + ["."])


def test_dry_run_prints_and_writes_nothing(tmp_path):
    f = over_file(tmp_path)
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    before = listing(str(tmp_path))
    r = cli("--over", f, "--dry-run", "--out", str(scratch / "new"))
    assert r.returncode == 0, r.stderr
    assert listing(str(tmp_path)) == before                       # no folder made, no file written
    assert not (scratch / "new").exists()
    out = r.stdout
    assert "DRY RUN" in out and "EPD_m" in out and "t4smoke" in out
    for i, s in enumerate(("S1", "fpa", "S3", "S4", "S5")):
        assert "STAGE %s: %d variables" % (s, COUNTS["s%d" % (i + 1)]) in out
    assert "stop_y" in out.split("STAGE S3")[1] and "stop_y" not in out.split("STAGE S3")[0]
    assert "Z3_41" in out.split("STAGE S5")[1]


def test_dry_run_takes_stages_and_iters(tmp_path):
    r = cli("--over", over_file(tmp_path), "--dry-run", "--stages", "2", "5", "--iters", "3",
            "--out", str(tmp_path / "new"))
    assert r.returncode == 0, r.stderr
    assert "STAGE fpa" in r.stdout and "STAGE S5" in r.stdout and "STAGE S1" not in r.stdout
    assert re.search(r"gn_iters\s+3\n", r.stdout)


def test_a_run_without_an_output_folder_is_a_usage_error(tmp_path):
    f = over_file(tmp_path)
    for extra in (["--dry-run"], []):
        r = cli("--over", f, *extra)
        assert r.returncode == 2, (extra, r.stdout, r.stderr)
        assert "--out" in r.stderr and "Traceback" not in r.stderr and len(r.stderr.strip().splitlines()) == 1, r.stderr
        assert r.stdout == ""


def test_a_folder_holding_a_result_is_refused(tmp_path):
    f = over_file(tmp_path)
    for name in ("x_run.mat", "x_run.npz", "x_REPORT.md"):
        d = tmp_path / ("has_" + name.replace(".", "_"))
        d.mkdir()
        (d / name).write_text("stored")
        before = listing(str(d))
        for extra in (["--dry-run"], []):
            r = cli("--over", f, "--out", str(d), *extra)
            assert r.returncode != 0 and "already holds a result" in r.stderr, (name, extra, r.stdout, r.stderr)
            assert listing(str(d)) == before
