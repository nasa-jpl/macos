"""The template folder of the offset imager (`templates/10_telescopes/offset_imager/`): its script is a thin call of
`python -m pymacos.design.oi` and its `t4smoke.json` holds the overrides of the small instance of the D2 tests.  No
engine run (`--dry-run` starts none): the file takes seconds."""
import json
import os
import re
import subprocess
import sys

import pytest

from where import SRC, TEMPLATES

FOLDER = os.path.join(TEMPLATES, "10_telescopes", "offset_imager")
SCRIPT = os.path.join(FOLDER, "offset_imager.py")
SMOKE = os.path.join(FOLDER, "t4smoke.json")


def script(*args, cwd):
    # the child's environment is the outer one: PYMACOS_SRC only if the outer run set it (where.py), so that without it
    # the script's own path set-up finds the package
    return subprocess.run([sys.executable, "-B", SCRIPT, *args], cwd=str(cwd), capture_output=True, text=True,
                          timeout=120, env=dict(os.environ))


def package(*args):
    return subprocess.run([sys.executable, "-B", "-m", "pymacos.design.oi", *args], cwd=SRC, capture_output=True,
                          text=True, timeout=120)


def parameters(text):
    """The PARAMETERS block of a dry run: {name: the printed value}."""
    lines = text.split("\nSTAGE ")[0].split("PARAMETERS\n")[1].splitlines()
    return {m.group(1): m.group(2).strip() for m in (re.match(r"  (\w+)\s+(.*)$", ln) for ln in lines) if m}


def numbers(s):
    return [float(v) for v in re.findall(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?", s)]


def test_dry_run_prints_what_the_package_prints_and_exits_0(tmp_path):
    a, b = tmp_path / "new_a", tmp_path / "new_b"
    r = script("--dry-run", "--out", str(a), cwd=tmp_path)
    p = package("--dry-run", "--out", str(b))
    assert r.returncode == 0 and p.returncode == 0, (r.stderr, p.stderr)
    assert "DRY RUN" in r.stdout and "STAGE S5: 83 variables" in r.stdout        # the defaults: 23 modes a mirror
    assert r.stdout.replace(str(a), "<out>") == p.stdout.replace(str(b), "<out>")
    assert r.stderr == p.stderr == ""
    assert not a.exists() and not b.exists()                                     # a dry run writes nothing


def test_over_file_sets_the_parameters_printed(tmp_path):
    over = json.load(open(SMOKE))
    r = script("--over", SMOKE, "--dry-run", "--out", str(tmp_path / "new"), cwd=tmp_path)
    assert r.returncode == 0, r.stderr
    shown = parameters(r.stdout)
    assert shown["name"] == "'t4smoke'"
    for k, v in over.items():
        if k == "name":
            continue
        assert numbers(shown[k]) == [float(x) for x in (v if isinstance(v, list) else [v])], (k, shown[k])
    assert float(shown["EFL_m"]) == pytest.approx(over["EPD_m"] * over["Fno"], rel=1e-12)   # derived from the file
    assert shown["tag"] == "'oi'" and shown["outdir"] == "''" and shown["exit_dir"] == "None"   # not in the file
    p = package("--over", SMOKE, "--dry-run", "--out", str(tmp_path / "other"))
    assert p.returncode == 0 and r.stdout.replace(str(tmp_path / "new"), "<out>") == \
        p.stdout.replace(str(tmp_path / "other"), "<out>")


def test_options_pass_through_unchanged(tmp_path):
    args = ("--over", SMOKE, "--dry-run", "--stages", "2", "5", "--iters", "3", "--out", str(tmp_path / "new"))
    r = script(*args, cwd=tmp_path)
    assert r.returncode == 0, r.stderr
    assert "STAGE fpa" in r.stdout and "STAGE S5" in r.stdout and "STAGE S1" not in r.stdout
    assert parameters(r.stdout)["gn_iters"] == "3"                               # not the file's 7
    assert parameters(r.stdout)["stages"].split() == ["[2.", "5.]"]


def test_no_out_is_the_packages_usage_error(tmp_path):
    for extra in ((), ("--dry-run",)):
        r = script("--over", SMOKE, *extra, cwd=tmp_path)
        p = package("--over", SMOKE, *extra)
        assert r.returncode == p.returncode == 2, (extra, r.stderr)
        assert r.stderr == p.stderr and "--out" in r.stderr and "Traceback" not in r.stderr
        assert r.stdout == p.stdout == ""


def test_unknown_option_and_a_used_folder_are_the_packages(tmp_path):
    r = script("--no-such-option", cwd=tmp_path)
    p = package("--no-such-option")
    assert r.returncode == p.returncode and r.returncode != 0
    assert r.stderr == p.stderr and "unknown option" in r.stderr
    used = tmp_path / "used"
    used.mkdir()
    (used / "x_run.npz").write_text("stored")
    r = script("--over", SMOKE, "--dry-run", "--out", str(used), cwd=tmp_path)
    p = package("--over", SMOKE, "--dry-run", "--out", str(used))
    assert r.returncode == p.returncode != 0
    assert "already holds a result" in r.stderr and r.stderr.splitlines()[-1] == p.stderr.splitlines()[-1]
    assert sorted(os.listdir(used)) == ["x_run.npz"]


def test_the_scripts_own_path_setup_finds_this_trees_package(tmp_path):
    """Run the script's bootstrap lines (everything before its import of the package) in a child from another folder, and
    print which file the package is imported from: it must be under `where.SRC` (this tree's app/pymacos/src, or the
    PYMACOS_SRC the outer run named)."""
    text = open(SCRIPT, encoding="utf-8").read()
    boot = text.split("from pymacos.design.oi.__main__ import main")[0]
    code = ("__file__ = %r\n%s\nimport pymacos.design.oi\nprint(pymacos.design.oi.__file__)\n" % (SCRIPT, boot))
    r = subprocess.run([sys.executable, "-B", "-c", code], cwd=str(tmp_path), capture_output=True, text=True, timeout=120,
                       env=dict(os.environ))
    assert r.returncode == 0, r.stderr
    got = os.path.realpath(r.stdout.strip())
    assert got.startswith(os.path.realpath(SRC) + os.sep), (got, SRC)
    if "PYMACOS_SRC" not in os.environ:
        assert os.path.realpath(SRC).endswith(os.path.join("app", "pymacos", "src"))
