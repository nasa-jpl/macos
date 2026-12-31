"""Tests of tools/regen_pymacos_transcripts.py and tools/transcripts/pmlib.py (no engine, no pandoc).

Each regeneration test makes a toy manual root in tmp_path (PMMAN_ROOT) with one toy driver, whose
behavior the test sets through TOY_* environment variables, and runs the script as a subprocess.
"""
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parents[1]
REGEN = TOOLS / "regen_pymacos_transcripts.py"
sys.path.insert(0, str(TOOLS / "transcripts"))
import pmlib  # noqa: E402

TOY = '''
import os
from pathlib import Path
from matplotlib.figure import Figure
from pmlib import pm_figure, pm_pin, pm_session, pm_transcript, pm_work, pm_repo

rms = float(os.environ.get("TOY_RMS", "1.2345678"))
dec = float(os.environ.get("TOY_DEC", "0.123"))
word = os.environ.get("TOY_WORD", "alpha")
mode = os.environ.get("TOY_MODE", "")
pm_transcript("toy_text", f"{word} value {dec:.3f}\\nrms {rms:.7g}")
if mode == "paths":
    pm_transcript("toy_paths", f"work {pm_work()}\\nhome {Path.home()}/x\\nrepo {pm_repo()}")
if mode == "link":
    pm_transcript("toy_link", "work " + os.path.join(os.environ["TMPDIR"], Path(pm_work()).name) + "/f")
if mode == "home":
    pm_transcript("toy_home", "home " + os.environ.get("MACOS_HOME", "(unset)"))
if mode == "session":
    pm_session("toy_cs", "a = 1\\n# a comment\\nb = 2\\n\\nc = 3; d = 4\\nc + d\\n")
if mode == "sespin":
    pm_session("toy_sp", "from pmlib import pm_pin\\npm_pin('toy_in', 2.5, 'sig5')\\n")
if mode == "nofig":
    print("@@PM|F|toy_missing|" + os.path.join(pm_work(), "absent.png"), flush=True)
if mode == "raise":
    raise RuntimeError("toy failure")
if mode == "open":
    print("@@PM|T|toy_open|a line that is never closed", flush=True)
pm_session("toy_session", "x = 3\\nx")
fig = Figure(figsize=(1, 1))
fig.add_subplot(111).plot([0, 1], [0, 1])
png = os.path.join(pm_work(), "toy.png")
fig.savefig(png)
pm_figure("toy_fig", png)
pm_pin("toy_a", rms, "sig5")
pm_pin("toy_b", 5, "sig5", "5")
if mode == "bound":
    pm_pin("toy_z", 1e-3, "abs:1e-9", "< 1e-9")
'''


@pytest.fixture
def root(tmp_path):
    r = tmp_path / "man"
    (r / "tools" / "transcripts").mkdir(parents=True)
    (r / "tools" / "transcripts" / "toy.py").write_text(TOY)
    return r


def run(root, *args, **env):
    e = dict(os.environ)
    for k in [k for k in e if k.startswith("TOY_")]:
        del e[k]
    e.update({"PMMAN_ROOT": str(root), "PMMAN_PY": sys.executable, "PYMACOS_SRC": str(root)})
    e.update(env)
    return subprocess.run([sys.executable, "-B", str(REGEN), *args], env=e, capture_output=True, text=True)


def snap(root):
    return {str(p.relative_to(root)): p.read_bytes() for p in sorted(root.rglob("*"))
            if p.is_file() and "build" not in p.relative_to(root).parts and "tools" + os.sep + "transcripts" not in str(p)}


def test_01_passing_driver(root):
    p = run(root)
    assert p.returncode == 0, p.stdout + p.stderr
    t = (root / "src/transcripts/toy_text.md").read_text()
    assert t == "    alpha value 0.123\n    rms 1.234568\n"
    assert (root / "src/transcripts/toy_session.md").read_text() == "    >>> x = 3\n    >>> x\n    3\n"
    assert (root / "src/media/toy_fig.png").read_bytes()[:4] == b"\x89PNG"
    pins = (root / "tools/pins/toy.tsv").read_text().splitlines()
    f = pins[1].split("\t")
    assert f[0] == "toy_a" and float(f[1]) == 1.2345678 and f[2:] == ["sig5", "1.2346"]
    assert pins[2] == "toy_b\t5\tsig5\t5"
    assert (root / "src/transcripts/pins.tsv").read_text() == "toy_a\t1.2346\ntoy_b\t5\n"
    assert (root / "build/logs/toy.log").is_file()


def test_02_driver_raises(root):
    p = run(root, TOY_MODE="raise")
    assert p.returncode != 0
    for d in ("src/transcripts", "src/media", "tools/pins"):
        assert not (root / d).exists(), d
    assert (root / "build/logs/toy.log").is_file()


def test_03_sig5_pin_moved_4th_figure(root):
    assert run(root).returncode == 0
    before = snap(root)
    p = run(root, TOY_RMS="1.2355678")
    assert p.returncode != 0
    assert "toy_a" in p.stdout
    assert snap(root) == before


def test_04_sig5_pin_moved_7th_figure(root):
    assert run(root).returncode == 0
    before = snap(root)
    p = run(root, TOY_RMS="1.2345688")
    assert p.returncode == 0, p.stdout
    assert snap(root) == before          # pin file, committed listing, pins.tsv all unchanged


def test_05_listing_number_one_and_two_units(root):
    assert run(root).returncode == 0
    before = snap(root)
    p = run(root, TOY_DEC="0.124")       # one unit in the 3rd printed decimal
    assert p.returncode == 0, p.stdout
    assert "0.123" in (root / "src/transcripts/toy_text.md").read_text()
    assert snap(root) == before          # the committed text is kept
    p = run(root, TOY_DEC="0.125")       # two units
    assert p.returncode != 0
    assert snap(root) == before


def test_06_listing_text_changed(root):
    assert run(root).returncode == 0
    before = snap(root)
    p = run(root, TOY_WORD="beta")
    assert p.returncode != 0
    assert snap(root) == before


def test_07_bound_broken_on_first_run(root):
    p = run(root, TOY_MODE="bound")
    assert p.returncode != 0
    assert not (root / "tools/pins").exists()
    assert not (root / "src").exists()


def test_08_repin(root):
    assert run(root).returncode == 0
    assert run(root, TOY_RMS="1.2355678").returncode != 0
    p = run(root, "--repin", TOY_RMS="1.2355678")
    assert p.returncode == 0, p.stdout
    row = [l for l in (root / "tools/pins/toy.tsv").read_text().splitlines() if l.startswith("toy_a")][0]
    assert float(row.split("\t")[1]) == 1.2355678
    assert (root / "src/transcripts/pins.tsv").read_text() == "toy_a\t1.2356\ntoy_b\t5\n"


def lines_of(capfd):
    return [l for l in capfd.readouterr().out.splitlines() if l.startswith("@@PM|T|s|")]


def test_09_session(capfd):
    src = "for i in range(2):\n    print(i)\n1 + 2\nprint('hi')\ny = 7\n"
    ns = pmlib.pm_session("s", src)
    got = [l[len("@@PM|T|s|"):] for l in lines_of(capfd)]
    assert got == [">>> for i in range(2):", "...     print(i)", "0", "1",
                   ">>> 1 + 2", "3", ">>> print('hi')", "hi", ">>> y = 7"]
    assert ns["y"] == 7 and ns["i"] == 1


def test_09b_session_error_emits_nothing(capfd):
    with pytest.raises(ZeroDivisionError):
        pmlib.pm_session("s", "a = 1\n1 / 0\n")
    assert "@@PM" not in capfd.readouterr().out


def test_10_paths(root):
    p = run(root, TOY_MODE="paths")
    assert p.returncode == 0, p.stdout
    t = (root / "src/transcripts/toy_paths.md").read_text()
    assert "work <work>" in t and "home ~/x" in t and "repo <macos>" in t
    assert str(Path.home()) not in t


def test_11_zero_and_floor(capfd):
    out = pmlib.pm_zero("z", "resid 3.2e-13 and 4.1e-14 m", r"([-+0-9.eE]+) and", 1e-9)
    assert out == "resid < 1e-09 and 4.1e-14 m"
    out = pmlib.pm_zero("z2", "a 1e-14 b 2e-15", r"([-+0-9.eE]+)(?= b| *$)", 1e-9)
    assert "1e-14" not in out and "2e-15" not in out and out == "a < 1e-09 b < 1e-09"
    out = pmlib.pm_zero("z3", "1e-14 and 2e-15 and 3e-16", r"([-+0-9.eE]+)(?= and|$)", 1e-9)
    assert out == "< 1e-09 and < 1e-09 and < 1e-09"
    out = pmlib.pm_floor("f", "cond 4.5e+12 x", r"cond ([-+0-9.eE]+)", 1e10)
    assert out == "cond > 1e+10 x"
    out = pmlib.pm_floor("f2", "4.5e+12 and 7e+11 and 9e+13", r"([-+0-9.eE]+)(?= and|$)", 1e10)
    assert out == "> 1e+10 and > 1e+10 and > 1e+10"
    tags = [l for l in capfd.readouterr().out.splitlines() if l.startswith("@@PM|P|")]
    assert tags[0].endswith("|abs:1e-09|< 1e-09") and tags[-1].endswith("|min:1e+10|> 1e+10")
    with pytest.raises(ValueError):
        pmlib.pm_zero("z", "resid 3.2e-3", r"resid ([-+0-9.eE]+)", 1e-9)
    with pytest.raises(ValueError):
        pmlib.pm_floor("f", "cond 4.5e+3", r"cond ([-+0-9.eE]+)", 1e10)
    with pytest.raises(ValueError):
        pmlib.pm_zero("z", "nothing here", r"resid ([0-9.]+)", 1e-9)


def test_12_transcript_left_open(root):
    p = run(root, TOY_MODE="open")
    assert p.returncode != 0
    assert "not closed" in p.stdout
    for d in ("src/transcripts", "src/media", "tools/pins"):
        assert not (root / d).exists(), d


def test_13_first_run_listing_differs_no_pin_file(root):
    assert run(root).returncode == 0
    (root / "tools/pins/toy.tsv").unlink()          # a committed listing, no pin file
    before = (root / "src/transcripts/toy_text.md").read_bytes()
    p = run(root, TOY_WORD="beta")
    assert p.returncode != 0
    assert not (root / "tools/pins/toy.tsv").exists()
    assert (root / "src/transcripts/toy_text.md").read_bytes() == before


def test_14_missing_figure_source_writes_nothing(root):
    p = run(root, TOY_MODE="nofig")
    assert p.returncode != 0
    assert "figure source" in p.stdout
    for d in ("src/transcripts", "src/media", "tools/pins"):
        assert not (root / d).exists(), d


def test_15_symlinked_tmpdir(root, tmp_path):
    real = tmp_path / "real_tmp"
    real.mkdir()
    link = tmp_path / "link_tmp"
    link.symlink_to(real)
    p = run(root, TOY_MODE="link", TMPDIR=str(link))
    assert p.returncode == 0, p.stdout
    t = (root / "src/transcripts/toy_link.md").read_text()
    assert t == "    work <work>/f\n"
    assert str(tmp_path) not in t


def test_16_session_comments_blanks_shared_line(root):
    p = run(root, TOY_MODE="session")
    assert p.returncode == 0, p.stdout
    t = (root / "src/transcripts/toy_cs.md").read_text()
    assert t == "    >>> a = 1\n    >>> # a comment\n    >>> b = 2\n\n    >>> c = 3; d = 4\n    >>> c + d\n    7\n"


def test_17_pin_inside_session_reaches_tool(root):
    p = run(root, TOY_MODE="sespin")
    assert p.returncode == 0, p.stdout
    assert "toy_in\t2.5\tsig5" in (root / "tools/pins/toy.tsv").read_text()
    assert "toy_in\t2.5\n" in (root / "src/transcripts/pins.tsv").read_text()


def test_18_no_driver_exits_nonzero(tmp_path):
    r = tmp_path / "empty"
    (r / "tools" / "transcripts").mkdir(parents=True)
    p = run(r)
    assert p.returncode != 0 and "no driver" in p.stdout
    p = run(r, "nosuch")
    assert p.returncode != 0 and "no driver" in p.stdout


def test_19_macos_home(root, tmp_path):
    p = run(root, TOY_MODE="home", MACOS_HOME="/caller/value")
    assert p.returncode == 0, p.stdout
    assert (root / "src/transcripts/toy_home.md").read_text() == "    home /caller/value\n"
    assert "MACOS_HOME=/caller/value" in (root / "build/logs/toy.log").read_text()
    (root / "data").mkdir()
    (root / "data" / "macos_param.txt").write_text("x\n")
    p = run(root, "--repin", TOY_MODE="home", MACOS_HOME="/caller/value")
    assert p.returncode == 0, p.stdout
    t = (root / "src/transcripts/toy_home.md").read_text()
    assert t.startswith("    home ") and t.rstrip().endswith("/data")
    assert "/caller/value" not in t
    log = (root / "build/logs/toy.log").read_text()
    assert log.startswith("PYMACOS_SRC=") and "MACOS_HOME=" + str(root.resolve() / "data") in log
