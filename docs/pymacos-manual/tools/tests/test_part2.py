"""Tests of tools/gen_part2.py, pm_page (tools/transcripts/pmlib.py) and the regenerator's handling of a Part 2
driver (no engine, no pandoc): a stub design package with a stub template (an override through PYDESIGN_ROOT: with
no variable the tools use this repository's app/pymacos), a stub manual root, and the two engine figures stubbed out
through pm_page's `figures` parameter."""
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parents[1]
REGEN = TOOLS / "regen_pymacos_transcripts.py"
GEN = TOOLS / "gen_part2.py"
sys.path.insert(0, str(TOOLS / "transcripts"))
import pmlib  # noqa: E402

TEMPLATE = '''"""stub template"""
import argparse, os, sys
from pathlib import Path
# ====================  USER DESIGN CHOICES  ==========================
PARAMS = {"A": 1.5}      # a knob
# =====================================================================
ap = argparse.ArgumentParser()
ap.add_argument("--out", required=True)
a = ap.parse_args()
mode = os.environ.get("STUB_MODE", "")
out = Path(a.out)
out.mkdir(parents=True)
print("=" * 20)
print(" Stub design | A=%.2f" % PARAMS["A"])
print("=" * 20)
print("saved: %s" % (out / "stub.in"))
print("root: %s" % Path(__file__).resolve().parent)
if mode == "sleep":
    print("stub step one", flush=True)
    print("stub last line before the hang", flush=True)
    import time
    time.sleep(60)
if mode == "paths":
    print("home: %s" % os.path.expanduser("~"))
    print("cwd: %s" % os.getcwd())
    print("file: %s" % Path(__file__).resolve())
print("result X = %s units" % os.environ.get("STUB_X", "2.5000"))
(out / "stub_fig.png").write_bytes(Path(os.environ["STUB_PNG"]).read_bytes())
if mode == "fail":
    sys.exit(3)
if mode == "beside":
    (Path(__file__).parent / "junk.txt").write_text("x")
'''

DRIVER = '''
import os
from matplotlib.figure import Figure
from pmlib import pm_page

def figs(spec, name, out, work, root):
    assert os.path.isdir(out) and root
    r = {}
    for k in ("layout", "wfe"):
        f = Figure(figsize=(1, 1)); f.add_subplot(111).plot([0, 1], [0, 1])
        p = os.path.join(work, k + ".png"); f.savefig(p); r[k] = p
    if os.environ.get("STUB_NOMAP"):
        return {"layout": r["layout"], "wfe": None}
    r.update(rms=float(os.environ.get("STUB_RMS", "1.23456789")), pv=5.5, rms_waves=0.00195, pv_waves=0.0087,
             unit="nm", nrays=77, wvl_nm=633.0,
             field_arcmin=None if os.environ.get("STUB_NOFIELD") else float(os.environ.get("STUB_FIELD", "0")),
             dir=[0.6, 0.0, 0.8])
    return r

pm_page("stub", figures=figs)
'''

SPEC = {"section": "10_stubs", "entry": "python 10_stubs/stub/stub.py --out DIR",
        "knobs": {"file": "stub.py", "from": "^# =+  USER DESIGN CHOICES", "to": "^# =+$"},
        "figure": "stub_fig.png", "run": {"from": "=+\\n Stub design", "to": ""},
        "pins": [{"name": "x", "pattern": "result X = (\\S+) units", "rule": "printed", "format": "%.3f"}],
        "deck": "stub.in", "wfe": {"kind": "telescope", "model": 128, "unit": "nm", "stop": 1}, "title": "The stub designer",
        "caption": "The stub figure.", "number": "X is %pin:p2_stub_x% units.", "prompt": "Adapt the stub."}


def png(path):
    from matplotlib.figure import Figure
    f = Figure(figsize=(1, 1))
    f.add_subplot(111).plot([0, 1], [0, 1])
    f.savefig(str(path))
    return path


@pytest.fixture
def world(tmp_path):
    """A manual root with a stub driver and spec, and a design package with the stub template."""
    man = tmp_path / "man"
    (man / "tools" / "transcripts").mkdir(parents=True)
    (man / "tools" / "transcripts" / "p2_stub.py").write_text(DRIVER)
    (man / "tools" / "part2" / "specs").mkdir(parents=True)
    (man / "tools" / "part2" / "specs" / "stub.json").write_text(json.dumps(SPEC))
    pyd = tmp_path / "pkg"
    tdir = pyd / "templates" / "10_stubs" / "stub"
    tdir.mkdir(parents=True)
    (tdir / "stub.py").write_text(TEMPLATE)
    (tdir / "README.md").write_text("# stub (Python) -- The stub designer\n\nFirst paragraph.\n\nSecond paragraph.\n\n## More\n\nno\n")
    return man, pyd, png(tmp_path / "in.png")


def run(world, *args, pyd=True, **env):
    man, pkg, pic = world
    e = dict(os.environ)
    e.pop("PYDESIGN_ROOT", None)
    e.update({"PMMAN_ROOT": str(man), "PMMAN_PY": sys.executable, "PYMACOS_SRC": str(man), "STUB_PNG": str(pic)})
    if pyd:
        e["PYDESIGN_ROOT"] = str(pkg)
    e.update(env)
    return subprocess.run([sys.executable, "-B", str(REGEN), *args], env=e, capture_output=True, text=True)


def files(root):
    return {str(p.relative_to(root)) for p in root.rglob("*") if p.is_file() and "build" not in p.parts}


def test_01_page_material(world):
    man, pkg, _ = world
    p = run(world, "p2_stub")
    assert p.returncode == 0, p.stdout + p.stderr
    t = man / "src" / "transcripts"
    knobs = (t / "p2_stub_knobs.md").read_text().splitlines()
    assert knobs[0].strip().startswith("# ====") and "USER DESIGN CHOICES" in knobs[0]
    assert '"A": 1.5' in knobs[1] and knobs[-1].strip().startswith("# ===") and len(knobs) == 3
    run_txt = (t / "p2_stub_run.md").read_text()
    assert run_txt.splitlines()[1].strip() == "Stub design | A=1.50"
    assert "saved: <out>/stub.in" in run_txt and "root: <pydesign>/templates/10_stubs/stub" in run_txt
    for s in (str(man), str(pkg), "/tmp/", "/ho" + "me/"):
        assert s not in run_txt
    for k in ("fig", "layout", "wfe"):
        assert (man / "src" / "media" / f"p2_stub_{k}.png").read_bytes()[:4] == b"\x89PNG"
    pins = (man / "src/transcripts/pins.tsv").read_text()
    assert "p2_stub_x\t2.500" in pins
    assert "p2_stub_wfe_rms\t1.2346 nm" in pins and "p2_stub_wfe_pv\t5.5 nm" in pins
    assert "p2_stub_wfe_nrays\t77" in pins and "p2_stub_wfe_wvl\t633 nm" in pins
    assert "p2_stub_wfe_field\t0 arcmin" in pins
    log = (man / "build/logs/p2_stub.log").read_text()
    assert str(pkg) not in log and "PYDESIGN_ROOT=<pydesign>" in log
    assert log.startswith("PYMACOS_SRC=<another build>\n")      # the binding's source is outside this repository


def test_02_no_variable_uses_the_tree(world, monkeypatch):
    """With no variable the root is this repository's app/pymacos: the stub template is not there, so the page is
    refused, before anything runs, naming the in-tree folder and no machine path."""
    monkeypatch.delenv("PYDESIGN_ROOT", raising=False)
    man, _, _ = world
    before = files(man)
    p = run(world, "p2_stub", pyd=False)
    assert p.returncode != 0 and "the template 10_stubs/stub/stub.py is not in app/pymacos" in p.stdout
    assert "PYDESIGN_ROOT" not in p.stdout and "/ho" + "me/" not in p.stdout
    assert files(man) == before
    assert (TOOLS.parents[2] / "app" / "pymacos" / "templates").is_dir()
    assert pmlib.pm_design_root() == str(TOOLS.parents[2] / "app" / "pymacos")
    assert pmlib.pm_root_word(TOOLS.parents[2] / "app" / "pymacos") == "app/pymacos"


def test_02b_no_variable_scrubs_the_tree_root_to_a_relative_path(monkeypatch):
    """The in-tree root reads app/pymacos wherever it is printed (not <pydesign>, not a machine path)."""
    monkeypatch.delenv("PYDESIGN_ROOT", raising=False)
    root = pmlib.pm_design_root()
    assert pmlib.pm_scrub(f"x {root}/templates/10_telescopes/rc_onaxis y", None, root) == \
        "x app/pymacos/templates/10_telescopes/rc_onaxis y"


def test_02c_no_machine_path_reaches_a_transcript(world):
    """A template that prints its own place, the home folder and its working folder: none of it reaches the
    transcript, the pins or the pin file as a machine path."""
    man, pkg, _ = world
    p = run(world, "p2_stub", STUB_MODE="paths")
    assert p.returncode == 0, p.stdout + p.stderr
    txt = (man / "src/transcripts/p2_stub_run.md").read_text()
    assert "home: ~" in txt and "cwd: <work>" in txt and "file: <pydesign>/templates/10_stubs/stub/stub.py" in txt
    home = os.path.expanduser("~")
    for f in (txt, (man / "src/transcripts/pins.tsv").read_text()):
        assert str(pkg) not in f and os.path.realpath(str(pkg)) not in f
        assert home not in f and "/ho" + "me/" not in f and "/Us" + "ers/" not in f


def test_03_missing_template_writes_nothing(world):
    man, pkg, _ = world
    (pkg / "templates" / "10_stubs" / "stub" / "stub.py").unlink()
    before = files(man)
    p = run(world, "p2_stub")
    assert p.returncode != 0 and "is not in <pydesign>" in p.stdout
    assert str(pkg) not in p.stdout
    assert files(man) == before


def test_04_template_fails_page_refused(world):
    man, pkg, _ = world
    p = run(world, "p2_stub", STUB_MODE="fail")
    assert p.returncode != 0
    assert not (man / "src").exists() and not (man / "tools" / "pins").exists()
    assert "stub.py failed (rc 3)" in (man / "build/logs/p2_stub.log").read_text()


def test_04b_timeout_refuses_and_shows_the_last_lines(world):
    man, pkg, _ = world
    sp = json.loads((man / "tools/part2/specs/stub.json").read_text())
    sp["timeout_s"] = 1
    (man / "tools/part2/specs/stub.json").write_text(json.dumps(sp))
    p = run(world, "p2_stub", STUB_MODE="sleep")
    assert p.returncode != 0
    assert not (man / "src").exists() and not (man / "tools" / "pins").exists()
    log = (man / "build/logs/p2_stub.log").read_text()
    assert "did not finish in 1 s; the page is refused" in log
    assert "stub last line before the hang" in log and str(pkg) not in log


def test_05_write_beside_template_refused(world):
    man, pkg, _ = world
    p = run(world, "p2_stub", STUB_MODE="beside")
    assert p.returncode != 0
    assert not (man / "src").exists()
    assert "changed the template's folder" in (man / "build/logs/p2_stub.log").read_text()


def test_06_pin_moves(world):
    man, _, _ = world
    assert run(world, "p2_stub").returncode == 0
    p = run(world, "p2_stub", STUB_X="2.6000")
    assert p.returncode != 0 and "p2_stub_x" in p.stdout


def test_07_scrub(tmp_path):
    out, root = tmp_path / "o", tmp_path / "r"
    out.mkdir()
    root.mkdir()
    s = pmlib.pm_scrub(f"a {out}/f.in b {root}/templates/x", out, root)
    assert s == "a <out>/f.in b <pydesign>/templates/x"
    link = tmp_path / "lnk"
    link.symlink_to(root)
    assert pmlib.pm_scrub(f"{link}/q {root}/q", None, link) == "<pydesign>/q <pydesign>/q"
    assert pmlib.pm_scrub("plain", None, None) == "plain"


# ------------------------------------------------------------------------------------------------------ generator
def gen_world(tmp_path, specs=("a", "c"), none=(), order="a\nb\nc\n"):
    man = tmp_path / "gman"
    (man / "src" / "transcripts").mkdir(parents=True)
    (man / "src" / "media").mkdir()
    (man / "tools" / "part2" / "specs").mkdir(parents=True)
    (man / "src" / "01_x.md").write_text("**FIGURE 1** a\n\n**FIGURE 3** b\n")
    (man / "src" / "300_ref.md").write_text("later\n")
    (man / "tools" / "part2" / "order.txt").write_text("# order\n" + order)
    pkg = tmp_path / "gpkg"
    pins = []
    for n in ("a", "b", "c", "z"):
        d = pkg / "templates" / "10_stubs" / n
        d.mkdir(parents=True)
        (d / "README.md").write_text(f"# {n} (Python) -- Title of {n}\n\nOpening of {n}.\n\nSecond of {n}.\n\n## H\n\nx\n")
    for n in specs:
        s = dict(SPEC, number=f"Number of {n} is %pin:p2_{n}_x%.")
        s["wfe"] = {"kind": "none", "why": "this stub has no exit pupil"} if n in none else s["wfe"]
        pins.append(f"p2_{n}_wfe_field\t{'1 arcmin' if n == 'c' else '0 arcmin'}")
        (man / "tools" / "part2" / "specs" / f"{n}.json").write_text(json.dumps(s))
        t = man / "src" / "transcripts"
        (t / f"p2_{n}_knobs.md").write_text("    k\n")
        (t / f"p2_{n}_run.md").write_text("    r\n")
        (t / "pins.tsv").write_text("\n".join(pins) + "\n")
        for k in ("fig", "layout") + (() if n in none else ("wfe",)):
            png(man / "src" / "media" / f"p2_{n}_{k}.png")
        if n in none:
            (t / f"p2_{n}_wfe_none.md").write_text("    this stub has no exit pupil\n")
    return man, pkg


def gen(man, pkg):
    e = dict(os.environ, PMMAN_ROOT=str(man))
    e.pop("PYDESIGN_ROOT", None)
    if pkg:
        e["PYDESIGN_ROOT"] = str(pkg)
    return subprocess.run([sys.executable, str(GEN)], env=e, capture_output=True, text=True)


def test_10_gen_order_numbers_figures_blocks(tmp_path):
    man, pkg = gen_world(tmp_path)
    (man / "src" / "250_hand.md").write_text("mine\n")
    p = gen(man, pkg)
    assert p.returncode == 0, p.stdout + p.stderr
    src = man / "src"
    assert (src / "201_a.md").is_file() and (src / "203_c.md").is_file()
    assert not list(src.glob("202_*")), "a name with no spec makes no page"
    assert (src / "250_hand.md").read_text() == "mine\n"
    assert "SECTION 9" in (src / "200_part2.md").read_text()
    a = (src / "201_a.md").read_text()
    c = (src / "203_c.md").read_text()
    assert a.startswith("<!-- generated by tools/gen_part2.py; do not edit by hand -->\n### `a`: The stub designer\n\nOpening of a.\n\n")
    assert "on axis" in a and "off axis" not in a
    assert "at the field the deck holds, %pin:p2_c_wfe_field% off axis" in c
    assert "Second of a" not in a
    for blk in ("**Run it.**", "<!-- transcript: p2_a_knobs -->", "<!-- transcript: p2_a_run -->",
                "**The number it reproduces.**", "**Adapt it.**", "python app/pymacos/templates/10_stubs/stub/stub.py --out DIR"):
        assert blk in a
    assert "cd <pydesign>" not in a and "<pydesign>" not in (src / "200_part2.md").read_text()
    # the last figure before the part is 3: this part numbers 4, 5, 6 then 7, 8, 9, in page order
    assert [l.split("**")[1] for l in a.splitlines() if l.startswith("**FIGURE")] == ["FIGURE 4", "FIGURE 5", "FIGURE 6"]
    assert [l.split("**")[1] for l in c.splitlines() if l.startswith("**FIGURE")] == ["FIGURE 7", "FIGURE 8", "FIGURE 9"]
    assert "p2_a_fig.png" in a and "p2_a_layout.png" in a and "p2_a_wfe.png" in a
    assert "view_std" in a and "White pixels hold no ray" in a
    assert "%pin:p2_a_wfe_rms%" in a and "%pin:p2_a_wfe_pv%" in a and "%pin:p2_a_x%" in a
    assert str(pkg) not in a


def test_11_gen_removes_only_marked_pages(tmp_path):
    man, pkg = gen_world(tmp_path, specs=("a",))
    mark = "<!-- generated by tools/gen_part2.py; do not edit by hand -->"
    (man / "src" / "203_c.md").write_text(mark + "\nstale generated page of a name in the list\n")
    (man / "src" / "204_gone.md").write_text(mark + "\nstale generated page of a name that left the list\n")
    (man / "src" / "209_hand.md").write_text("written by hand\n")
    assert gen(man, pkg).returncode == 0
    assert not (man / "src" / "203_c.md").exists() and not (man / "src" / "204_gone.md").exists()
    assert (man / "src" / "209_hand.md").read_text() == "written by hand\n"


def test_14_gen_name_added_early_moves_the_page(tmp_path):
    import shutil
    man, pkg = gen_world(tmp_path, specs=("a", "c"), order="a\nb\nc\n")
    assert gen(man, pkg).returncode == 0
    assert (man / "src" / "203_c.md").is_file()
    (man / "tools" / "part2" / "order.txt").write_text("z\na\nb\nc\n")
    shutil.copy(man / "tools" / "part2" / "specs" / "a.json", man / "tools" / "part2" / "specs" / "z.json")
    for k in ("knobs", "run"):
        shutil.copy(man / "src" / "transcripts" / f"p2_a_{k}.md", man / "src" / "transcripts" / f"p2_z_{k}.md")
    for k in ("fig", "layout", "wfe"):
        shutil.copy(man / "src" / "media" / f"p2_a_{k}.png", man / "src" / "media" / f"p2_z_{k}.png")
    with open(man / "src" / "transcripts" / "pins.tsv", "a") as f:
        f.write("p2_z_wfe_field\t0 arcmin\n")
    assert gen(man, pkg).returncode == 0
    src = man / "src"
    pages = sorted(p.name for p in src.glob("2[0-9][0-9]_*.md"))
    assert pages == ["200_part2.md", "201_z.md", "202_a.md", "204_c.md"], pages     # one file per name
    figs = []
    for f in ("201_z.md", "202_a.md", "204_c.md"):
        figs += [l.split("**")[1] for l in (src / f).read_text().splitlines() if l.startswith("**FIGURE")]
    assert figs == [f"FIGURE {k}" for k in range(4, 13)]


def test_15_gen_takes_no_argument(tmp_path):
    man, pkg = gen_world(tmp_path)
    e = dict(os.environ, PMMAN_ROOT=str(man), PYDESIGN_ROOT=str(pkg))
    before = files(man)
    p = subprocess.run([sys.executable, str(GEN), "c"], env=e, capture_output=True, text=True)
    assert p.returncode == 2 and "usage:" in p.stdout and files(man) == before


def test_12_gen_no_map_page(tmp_path):
    man, pkg = gen_world(tmp_path, none=("a",))
    assert gen(man, pkg).returncode == 0
    a = (man / "src" / "201_a.md").read_text()
    assert "The wavefront map is left out: this stub has no exit pupil." in a
    assert "p2_a_wfe.png" not in a and "p2_a_wfe_rms" not in a
    assert [l.split("**")[1] for l in a.splitlines() if l.startswith("**FIGURE")] == ["FIGURE 4", "FIGURE 5"]
    c = (man / "src" / "203_c.md").read_text()
    assert "FIGURE 6" in c and "FIGURE 8" in c            # numbering continues from the page that has two


def test_16_gen_readme_path_fails_and_title_key(tmp_path):
    man, pkg = gen_world(tmp_path)
    readme = pkg / "templates" / "10_stubs" / "a" / "README.md"
    readme.write_text("# a (Python) -- Title of a\n\nSee /Users/someone/x for it.\n")
    before = files(man)
    p = gen(man, pkg)
    assert p.returncode == 1 and "machine path" in p.stdout and files(man) == before
    readme.write_text("# a\n\nSee " + str(pkg) + "/templates for it.\n")      # no dash title, the package's root
    s0 = json.loads((man / "tools/part2/specs/a.json").read_text())
    del s0["title"]
    (man / "tools/part2/specs/a.json").write_text(json.dumps(s0))
    p = gen(man, pkg)
    assert p.returncode == 1 and "needs a title" in p.stdout
    s = json.loads((man / "tools/part2/specs/a.json").read_text())
    s["title"] = "The spec's title"
    (man / "tools/part2/specs/a.json").write_text(json.dumps(s))
    p = gen(man, pkg)
    assert p.returncode == 0, p.stdout
    page = (man / "src/201_a.md").read_text()
    assert "### `a`: The spec's title" in page and "<pydesign>/templates for it" in page and str(pkg) not in page


def test_13_gen_refuses_cleanly(tmp_path):
    man, pkg = gen_world(tmp_path)
    before = files(man)
    p = gen(man, None)                      # no variable: the READMEs are read from the repository's templates
    assert p.returncode == 1 and files(man) == before
    assert "FAILED: no README for a: templates/10_stubs/a/README.md in app/pymacos; nothing written" in p.stdout
    assert "/tmp/" not in p.stdout and str(tmp_path) not in p.stdout and "/ho" + "me/" not in p.stdout
    p = gen(man, tmp_path / "nowhere")      # an override without a templates folder
    assert p.returncode == 1 and "templates folder is not there" in p.stdout and files(man) == before
    (man / "src" / "media" / "p2_c_layout.png").unlink()
    before = files(man)
    p = gen(man, pkg)
    assert p.returncode == 1 and "p2_c_layout.png" in p.stdout and files(man) == before


# ------------------------------------------------------------------------------------------ the map's arithmetic
def test_20_wfe_stats_pure():
    import numpy as np
    W = np.array([[1.0, 2.0, 99.0], [4.0, 7.0, 3.0]])            # base units of 2e-3 m; 99 is outside the mask
    M = np.array([[True, True, False], [True, True, True]])
    base, lam = 2e-3, 5e-7
    v, rms, pv = pmlib.wfe_stats(W, M, base, "waves", lam)
    exp = np.array([1.0, 2.0, 4.0, 7.0, 3.0]) * base / lam           # 5 pixels, the unit factor 4000 (not 1)
    assert np.allclose(np.sort(v), np.sort(exp))
    assert rms == pytest.approx(exp.std(ddof=1)) and rms != pytest.approx(exp.std(ddof=0))   # N - 1
    assert pv == pytest.approx(6.0 * 4000.0)                         # 7 - 1, the same five pixels
    v2, rms2, pv2 = pmlib.wfe_stats(W, M, base, "nm", lam)
    assert rms2 == pytest.approx(np.array([1.0, 2.0, 4.0, 7.0, 3.0]).std(ddof=1) * base * 1e9)
    assert pv2 == pytest.approx(6.0 * base * 1e9) and len(v2) == 5
    with pytest.raises(ValueError):
        pmlib.wfe_stats(W, M, base, "furlongs", lam)


def test_21_deck_field_and_exit_pupil_check():
    import math
    a = 2.9088820866572e-4
    up = "ChfRayDir=  0.0  %.17g  %.17g\n psiElt=  0.0 0.0 %s\n"
    ang, d = pmlib.deck_field(up % (math.sin(a), math.cos(a), "-1.0"))          # the axis -z, the beam toward +z
    assert ang == pytest.approx(1.0, abs=1e-6) and d[1] == pytest.approx(math.sin(a))
    assert pmlib.deck_field(up % (math.sin(a), math.cos(a), "1.0"))[0] == pytest.approx(1.0, abs=1e-6)
    # a beam travelling toward -z, along an axis of -z: the angle is from the axis, not 180 degrees from +z
    assert pmlib.deck_field("ChfRayDir= 0 %.17g %.17g\n psiElt= 0 0 -1\n" % (math.sin(a), -math.cos(a)))[0] \
        == pytest.approx(1.0, abs=1e-6)
    assert pmlib.deck_field("ChfRayDir= 0 0 1\n psiElt= 0 0 1\n")[0] == 0.0
    ang, d = pmlib.deck_field("ChfRayDir= 0 0 1\n psiElt= 0 1 0\n")       # an axis that is not z: no angle guessed
    assert ang is None and d == [0.0, 0.0, 1.0]
    spec = {"wfe": {"kind": "telescope"}}
    k, names = pmlib.check_deck(spec, "s", "EltName= M1\nEltName= ExitPupil\nEltName= FP\n", 3)
    assert k == 2 and names == ["M1", "ExitPupil", "FP"]
    with pytest.raises(RuntimeError, match="3 EltName lines but the engine loaded 4"):
        pmlib.check_deck(spec, "s", "EltName= M1\nEltName= ExitPupil\nEltName= FP\n", 4)
    with pytest.raises(RuntimeError, match="no exit-pupil element"):
        pmlib.check_deck(spec, "s", "EltName= M1\nEltName= M2\nEltName= FP\n", 3)
    with pytest.raises(ValueError, match="not the exit pupil"):
        pmlib.check_deck(spec, "s", "EltName= M1\nEltName= ExitPupil\nEltName= Return\nEltName= FP\n", 4)


def test_22_chief_ray_geometric_flag_stand_in():
    import numpy as np
    seen = []

    def info(ok_first):
        def f(n):
            seen.append(n)
            return (None, None, None, np.array([ok_first, True, True, False]), None)     # the last ray is lost
        return f

    def status(first):
        return lambda n: {"status": np.array([first, 0, 0, 2], dtype=np.int32)}
    pmlib.check_chief(info(True), status(0), 4, "s")
    assert seen == [4]                                         # called with the trace's ray count
    pmlib.check_chief(info(True), status(1), 4, "s")           # obscured and geometrically OK: it still serves
    with pytest.raises(RuntimeError, match="failed geometrically \\(status 1\\)"):
        pmlib.check_chief(info(False), status(1), 4, "s")      # status 1 (obscured) but the flag is false
    with pytest.raises(RuntimeError, match="failed geometrically \\(status 0\\)"):
        pmlib.check_chief(info(False), status(0), 4, "s")      # the flag alone decides
    with pytest.raises(RuntimeError, match="status none"):
        pmlib.check_chief(lambda n: (0, 0, 0, np.array([], dtype=bool), 0), lambda n: {"status": np.array([])}, 0, "s")


def test_24_deck_comments_reference_length_zero_cosines_why_none():
    deck = ("% EltName= Old\n/* block\nEltName= Blocked\n*/\nCommentBegin\nEltName= Blocked2\nCommentEnd\n"
            "EltName= M1   % EltName= note\n   EltName= ExitPupil\nEltName= FP\n")
    assert pmlib.re.findall(r"EltName=\s*(\S+)", pmlib.strip_comments(deck)) == ["M1", "ExitPupil", "FP"]
    spec = {"wfe": {"kind": "telescope"}}
    k, names = pmlib.check_deck(spec, "s", deck, 3)             # the commented-out elements are not counted
    assert k == 2 and names == ["M1", "ExitPupil", "FP"]
    with pytest.raises(RuntimeError, match="OPDRefRayLen"):
        pmlib.check_deck(spec, "s", "OPDRefRayLen= 3.0\n" + deck, 3)
    pmlib.check_deck(spec, "s", "% OPDRefRayLen= 3.0\n" + deck, 3)        # commented out: no refusal
    ang, d = pmlib.deck_field("ChfRayDir= -0.0 1e-17 1.0\n psiElt= 0 0 1\n")
    assert d == [0.0, 0.0, 1.0] and str(d[0]) == "0.0" and str(d[1]) == "0.0"
    assert pmlib.deck_field("ChfRayDir= 0.6 -0.0 0.8\n psiElt= 0 1 0\n")[1] == [0.6, 0.0, 0.8]
    for bad in ({"kind": "none", "why": None}, {"kind": "none", "why": 5}):
        with pytest.raises(ValueError, match="wfe.why is missing"):
            pmlib.check_wfe_spec({"wfe": bad}, "x.json")


def test_23_pupil_map_axes():
    import numpy as np
    W = np.zeros((5, 9))                       # [i, j] = (X, Y): 5 columns of X, 9 of Y
    ok = np.zeros((5, 9), dtype=bool)
    ok[0:4, 1:8] = True                        # X 0..3 (4 wide), Y 1..7 (7 tall): the bounding box is not square
    W[0, 7] = 9.0                              # the marked corner: smallest X, largest Y
    wxy, ext = pmlib.pupil_map(W, ok, 2.0)
    assert wxy.shape == (7, 4)                 # rows are Y, columns are X
    assert wxy[-1, 0] == 18.0                  # drawn with origin lower: the largest Y at the top, the smallest X left
    assert wxy.sum() == 18.0 and not wxy.mask.any()
    R = 3.0                                    # half the larger side (Y: 7 - 1)
    # the extent is (x0, x1, y0, y1): X first and Y second, X about its center 1.5, Y about its center 4
    assert ext == pytest.approx(((0 - 0.5 - 1.5) / R, (3 + 0.5 - 1.5) / R, (1 - 0.5 - 4) / R, (7 + 0.5 - 4) / R))


# -------------------------------------------------------------------------- the regenerator and the stub page
def files_bytes(root):
    return {str(p.relative_to(root)): p.read_bytes() for p in root.rglob("*")
            if p.is_file() and "build" not in p.parts}


def test_30_run_without_names_skips_p2_without_the_templates(world, tmp_path):
    man, _, _ = world
    empty = tmp_path / "empty"
    empty.mkdir()
    (man / "tools" / "transcripts" / "toy.py").write_text(
        "from pmlib import pm_transcript\npm_transcript('toy_t', 'hello')\n")
    p = run(world, pyd=False, PYDESIGN_ROOT=str(empty))          # an override with no templates folder: skipped
    assert p.returncode == 0, p.stdout + p.stderr
    assert "skipped 1 example page driver(s) (p2_*): <pydesign>/templates is not a folder" in p.stdout
    assert (man / "src/transcripts/toy_t.md").is_file() and not (man / "src/transcripts/p2_stub_knobs.md").exists()
    p = run(world, "p2_stub", pyd=False, PYDESIGN_ROOT=str(empty))      # named: a failure
    assert p.returncode != 0 and "<pydesign>/templates is not a folder" in p.stdout
    (man / "src/transcripts/toy_t.md").unlink()
    p = run(world, pyd=False)               # no variable: the repository's templates are there, so p2 drivers run
    assert "skipped" not in p.stdout and "== p2_stub: FAILED: the template 10_stubs/stub/stub.py is not in app/pymacos" in p.stdout


def test_31_package_not_a_folder_and_missing_spec(world, tmp_path):
    man, _, pic = world
    before = files(man)
    p = run(world, "p2_stub", PYDESIGN_ROOT=str(tmp_path / "nowhere"))
    assert p.returncode != 0 and "<pydesign>/templates is not a folder" in p.stdout and files(man) == before
    (man / "tools" / "part2" / "specs" / "stub.json").unlink()
    before = files(man)
    p = run(world, "p2_stub")
    assert p.returncode != 0 and "no spec tools/part2/specs/stub.json" in p.stdout and files(man) == before


def test_32_sig5_pin_moves_and_pin_not_produced(world):
    man, _, _ = world
    assert run(world, "p2_stub").returncode == 0
    before = files_bytes(man)
    p = run(world, "p2_stub", STUB_RMS="1.5")
    assert p.returncode != 0 and "p2_stub_wfe_rms" in p.stdout and files_bytes(man) == before
    s = json.loads((man / "tools/part2/specs/stub.json").read_text())
    s["pins"] = []                                             # the run no longer makes p2_stub_x
    (man / "tools/part2/specs/stub.json").write_text(json.dumps(s))
    before = files_bytes(man)
    p = run(world, "p2_stub")
    assert p.returncode != 0 and "p2_stub_x: pinned but not produced" in p.stdout and files_bytes(man) == before


def test_33_no_map_fails_unless_the_spec_says_none_and_stale_outputs_go(world):
    man, _, _ = world
    before = files(man)
    p = run(world, "p2_stub", STUB_NOMAP="1")
    assert p.returncode != 0 and files(man) == before
    assert "no wavefront map was made" in (man / "build/logs/p2_stub.log").read_text()
    assert run(world, "p2_stub").returncode == 0
    assert (man / "src/media/p2_stub_wfe.png").is_file()
    s = json.loads((man / "tools/part2/specs/stub.json").read_text())
    s["wfe"] = {"kind": "none", "why": "the stub has no pupil"}
    (man / "tools/part2/specs/stub.json").write_text(json.dumps(s))
    p = run(world, "p2_stub")                                  # the pins it no longer makes: a failure
    assert p.returncode != 0 and "pinned but not produced" in p.stdout
    assert (man / "src/media/p2_stub_wfe.png").is_file()       # nothing was touched
    p = run(world, "--repin", "p2_stub")
    assert p.returncode == 0, p.stdout
    assert not (man / "src/media/p2_stub_wfe.png").exists()
    assert (man / "src/transcripts/p2_stub_wfe_none.md").read_text().strip() == "the stub has no pupil"
    assert "wfe_rms" not in (man / "src/transcripts/pins.tsv").read_text()
    s["wfe"] = {"kind": "telescope", "model": 128, "unit": "nm", "stop": 1}      # the map is back: the note goes
    (man / "tools/part2/specs/stub.json").write_text(json.dumps(s))
    assert run(world, "--repin", "p2_stub").returncode == 0
    assert not (man / "src/transcripts/p2_stub_wfe_none.md").exists()
    assert (man / "src/media/p2_stub_wfe.png").is_file()


# ------------------------------------------------------------------------------------------------ the leak guard
def _banned():
    """The leak guard's patterns: no fix-list tag, no machine path, and PMMAN_BANNED when it is set."""
    banned = [re.compile(r"fix list", re.I), re.compile(r"FIXLIST"), re.compile(r"/hom[e]/"),
              re.compile(r"/User[s]/"), re.compile(r"\b[ABC][0-9]{1,3}\b(?=\))"),
              re.compile(r"/tm[p]/"), re.compile(r"(?<![\w.])~/")]
    if os.environ.get("PMMAN_BANNED"):
        banned.append(re.compile(os.environ["PMMAN_BANNED"], re.I))
    return banned


def test_40_no_leak_in_what_the_tools_wrote():
    """Every file the generator and the p2_ drivers write: no fix-list tag, no machine path.  More words to refuse
    (words that must not appear in the manual) come in the environment variable PMMAN_BANNED, a regular expression."""
    man = TOOLS.parent
    banned = _banned()
    written = (list((man / "src").glob("2[0-9][0-9]_*.md")) + list((man / "src" / "transcripts").glob("p2_*.md"))
               + list((man / "tools" / "pins").glob("p2_*.tsv")) + list((man / "tools" / "part2" / "specs").glob("*.json")) + [man / "src" / "transcripts" / "pins.tsv"])
    assert written
    hits = [f"{f.relative_to(man)}: {b.pattern}" for f in written for b in banned if b.search(f.read_text())]
    assert not hits, hits


def test_34_second_run_touches_nothing(world):
    import time
    man, _, _ = world
    assert run(world, "p2_stub").returncode == 0
    snap = {str(p.relative_to(man)): (p.read_bytes(), p.stat().st_mtime_ns) for p in man.rglob("*")
            if p.is_file() and "build" not in p.parts}
    time.sleep(0.05)
    assert run(world, "p2_stub").returncode == 0
    for k, (b, t) in snap.items():
        p = man / k
        assert p.read_bytes() == b and p.stat().st_mtime_ns == t, k


def test_35_axis_not_z_pins_three_cosines_and_second_run_holds(world):
    man, _, _ = world
    assert run(world, "p2_stub", STUB_NOFIELD="1").returncode == 0
    pins = (man / "src/transcripts/pins.tsv").read_text()
    assert "p2_stub_wfe_dirx\t0.60000" in pins and "p2_stub_wfe_dirz\t0.80000" in pins and "wfe_field" not in pins
    p = run(world, "p2_stub", STUB_NOFIELD="1")                # no --repin: the comparison must not crash
    assert p.returncode == 0, p.stdout + p.stderr


def test_36_kind_none_without_why_fails_cleanly(world, tmp_path):
    man, _, _ = world
    s = json.loads((man / "tools/part2/specs/stub.json").read_text())
    for why in ({}, {"why": ""}, {"why": "  "}, {"why": None}):
        s["wfe"] = dict({"kind": "none"}, **why)
        (man / "tools/part2/specs/stub.json").write_text(json.dumps(s))
        before = files(man)
        p = run(world, "p2_stub")
        assert p.returncode != 0 and "tools/part2/specs/stub.json: wfe.kind is none but wfe.why" in p.stdout
        assert files(man) == before
    gman, pkg = gen_world(tmp_path)
    sp = json.loads((gman / "tools/part2/specs/a.json").read_text())
    sp["wfe"] = {"kind": "none"}
    (gman / "tools/part2/specs/a.json").write_text(json.dumps(sp))
    before = files(gman)
    p = gen(gman, pkg)
    assert p.returncode == 1 and "specs/a.json: wfe.kind is none but wfe.why" in p.stdout and files(gman) == before
    with pytest.raises(ValueError, match="wfe.why is missing"):
        pmlib.check_wfe_spec({"wfe": {"kind": "none"}}, "x.json")


def test_37_caption_for_a_deck_whose_axis_is_not_z(tmp_path):
    man, pkg = gen_world(tmp_path)
    t = man / "src" / "transcripts" / "pins.tsv"
    rows = [ln for ln in t.read_text().splitlines() if not ln.startswith("p2_a_wfe_field")]
    rows += ["p2_a_wfe_dirx\t0.60000", "p2_a_wfe_diry\t0.00000", "p2_a_wfe_dirz\t0.80000"]
    t.write_text("\n".join(rows) + "\n")
    assert gen(man, pkg).returncode == 0
    a = (man / "src" / "201_a.md").read_text()
    cos = "(%pin:p2_a_wfe_dirx%, %pin:p2_a_wfe_diry%, %pin:p2_a_wfe_dirz%)"
    assert a.count("direction cosines " + cos) == 2             # in the figure's caption and in the sentence
    assert "on axis" not in a and "p2_a_wfe_field" not in a


PRE = '''import argparse, json, os
from pathlib import Path
ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True); a = ap.parse_args()
Path(a.out).mkdir(parents=True)
(Path(a.out) / "geom.json").write_text(json.dumps({"k": 1}))
print("search done; saved %s" % (Path(a.out) / "geom.json"))
'''
MAIN2 = '''import argparse, json, os, sys
from pathlib import Path
ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True); ap.add_argument("--geometry"); a = ap.parse_args()
assert json.loads(Path(a.geometry).read_text()) == {"k": 1}
out = Path(a.out); out.mkdir(parents=True)
print("[1] main step; geometry file %s" % a.geometry)
print("clearance foot 3.2e-07 OK")
print("result Y = 7.5 units")
(out / "stub_fig.png").write_bytes(Path(os.environ["STUB_PNG"]).read_bytes())
'''


def test_38_two_step_template_zeros_and_no_knobs(world):
    man, pkg, _ = world
    d = pkg / "templates" / "10_stubs" / "stub2"
    d.mkdir(parents=True)
    (d / "stub2_search.py").write_text(PRE)
    (d / "stub2.py").write_text(MAIN2)
    spec = {"section": "10_stubs", "script": "stub2.py", "entry": "x",
            "pre": {"script": "stub2_search.py", "geometry": "geom.json"},
            "figure": "stub_fig.png", "run": {"from": r"\[1\]", "to": ""},
            "zeros": [{"name": "foot", "pattern": r"foot (\S+) OK", "bound": 0.0001}],
            "pins": [{"name": "y", "pattern": r"Y = (\S+) units", "rule": "printed", "format": "%.2f"}],
            "deck": "stub.in", "wfe": dict(SPEC["wfe"])}
    (man / "tools/part2/specs/stub2.json").write_text(json.dumps(spec))
    (man / "tools/transcripts/p2_stub2.py").write_text(DRIVER.replace('pm_page("stub"', 'pm_page("stub2"'))
    p = run(world, "p2_stub2")
    assert p.returncode == 0, p.stdout + p.stderr
    t = (man / "src/transcripts/p2_stub2_run.md").read_text()
    assert "[1] main step; geometry file <out>/geom.json" in t           # the search's folder reads <out> too
    assert "clearance foot < 0.0001 OK" in t and "3.2e-07" not in t
    assert not (man / "src/transcripts/p2_stub2_knobs.md").exists()
    pins = (man / "src/transcripts/pins.tsv").read_text()
    assert "p2_stub2_foot\t< 0.0001" in pins and "p2_stub2_y\t7.50" in pins
    log = (man / "build/logs/p2_stub2.log").read_text()
    assert "search done" in log                                           # the whole run is in the log
    (d / "stub2_search.py").unlink()                                     # a missing script of the template: a clean failure
    before = files(man)
    p = run(world, "p2_stub2")
    assert p.returncode != 0 and "stub2_search.py is not in <pydesign>" in p.stdout and files(man) == before


# ------------------------------------------------------------------------------------ second-set review
def _two_step(world, search_text=PRE, main_text=MAIN2, spec_edit=None):
    man, pkg, _ = world
    d = pkg / "templates" / "10_stubs" / "stub2"
    d.mkdir(parents=True)
    (d / "stub2_search.py").write_text(search_text)
    (d / "stub2.py").write_text(main_text)
    spec = {"section": "10_stubs", "script": "stub2.py", "entry": "x",
            "pre": {"script": "stub2_search.py", "geometry": "geom.json"},
            "figure": "stub_fig.png", "run": {"from": r"\[1\]", "to": ""},
            "pins": [{"name": "y", "pattern": r"Y = (\S+) units", "rule": "printed", "format": "%.2f"}],
            "deck": "stub.in", "wfe": dict(SPEC["wfe"])}
    if spec_edit:
        spec_edit(spec)
    (man / "tools/part2/specs/stub2.json").write_text(json.dumps(spec))
    (man / "tools/transcripts/p2_stub2.py").write_text(DRIVER.replace('pm_page("stub"', 'pm_page("stub2"'))
    return man


def test_41_pin_matching_only_in_the_pre_output_fails(world):
    def edit(spec):
        spec["pins"].append({"name": "s", "pattern": r"search done", "rule": "printed", "format": "%s"})
    man = _two_step(world, search_text=PRE.replace("search done;", "search done; Z = 4.0 widgets;"), spec_edit=edit)
    spec = json.loads((man / "tools/part2/specs/stub2.json").read_text())
    spec["pins"] = [{"name": "z", "pattern": r"Z = (\S+) widgets", "rule": "printed", "format": "%.1f"}]
    (man / "tools/part2/specs/stub2.json").write_text(json.dumps(spec))
    before = files(man)
    p = run(world, "p2_stub2")
    assert p.returncode != 0 and files(man) == before
    assert "no match for pin z in the text the page shows" in (man / "build/logs/p2_stub2.log").read_text()
    spec["pins"][0]["from"] = "pre"                              # said so in the spec: it is searched in the search's text
    (man / "tools/part2/specs/stub2.json").write_text(json.dumps(spec))
    p = run(world, "p2_stub2")                                   # ... but the excerpt must then show that line
    assert p.returncode != 0 and files(man) == before
    assert "which the excerpt does not show" in (man / "build/logs/p2_stub2.log").read_text()
    spec["run"]["from"] = "search done"
    (man / "tools/part2/specs/stub2.json").write_text(json.dumps(spec))
    p = run(world, "p2_stub2")
    assert p.returncode == 0, p.stdout + p.stderr
    assert "p2_stub2_z\t4.0" in (man / "src/transcripts/pins.tsv").read_text()


def test_42_pre_script_exits_nonzero(world):
    man = _two_step(world, search_text=PRE + "import sys\nsys.exit(5)\n")
    before = files(man)
    p = run(world, "p2_stub2")
    assert p.returncode != 0 and files(man) == before
    assert "stub2_search.py failed (rc 5)" in (man / "build/logs/p2_stub2.log").read_text()


def test_43_gen_spec_without_knobs(tmp_path):
    man, pkg = gen_world(tmp_path)
    s = json.loads((man / "tools/part2/specs/a.json").read_text())
    del s["knobs"]
    (man / "tools/part2/specs/a.json").write_text(json.dumps(s))
    (man / "src/transcripts/p2_a_knobs.md").unlink()
    assert gen(man, pkg).returncode == 0
    a = (man / "src/201_a.md").read_text()
    assert "**The knobs**" not in a and "p2_a_knobs" not in a and "**Run it.**" in a


def test_44_stale_knobs_transcript_is_removed(world):
    man, _, _ = world
    assert run(world, "p2_stub").returncode == 0
    assert (man / "src/transcripts/p2_stub_knobs.md").is_file()
    s = json.loads((man / "tools/part2/specs/stub.json").read_text())
    del s["knobs"]
    (man / "tools/part2/specs/stub.json").write_text(json.dumps(s))
    assert run(world, "p2_stub").returncode == 0
    assert not (man / "src/transcripts/p2_stub_knobs.md").exists()


def test_45_zeros_test_every_match():
    t = pmlib._bounded("pm_zero", "n", "x 1e-9 x 2e-9", r"x (\S+)", 1e-6, True)
    assert t == "x < 1e-06 x < 1e-06"                           # every match is replaced
    with pytest.raises(ValueError, match="0.5 is not below the bound"):
        pmlib._bounded("pm_zero", "n", "x 1e-9 x 0.5", r"x (\S+)", 1e-6, True)     # the second is large
    with pytest.raises(ValueError, match="0.5 is not below the bound"):
        pmlib._bounded("pm_zero", "n", "x 0.5 x 1e-9", r"x (\S+)", 1e-6, True)
    with pytest.raises(ValueError, match="is not above the bound"):
        pmlib._bounded("pm_floor", "n", "y 9 y 0.1", r"y (\S+)", 1.0, False)


def test_46_template_script_uses_the_spec_key(tmp_path):
    d = tmp_path / "templates" / "sec" / "nm"
    d.mkdir(parents=True)
    (d / "other.py").write_text("")
    spec = {"section": "sec", "script": "other.py"}
    assert pmlib.template_script(spec, "nm", tmp_path) == d / "other.py"
    with pytest.raises(FileNotFoundError):
        pmlib.template_script({"section": "sec"}, "nm", tmp_path)             # no nm.py: the default name is not used


def test_47_intro_drop(tmp_path):
    man, pkg = gen_world(tmp_path)
    (pkg / "templates/10_stubs/a/README.md").write_text("# a (Python) -- T\n\nKeep this. Drop that. And this.\n")
    s = json.loads((man / "tools/part2/specs/a.json").read_text())
    s["intro_drop"] = [" Drop that."]
    (man / "tools/part2/specs/a.json").write_text(json.dumps(s))
    assert gen(man, pkg).returncode == 0
    assert "Keep this. And this." in (man / "src/201_a.md").read_text()
    s["intro_drop"] = [" Not there."]
    (man / "tools/part2/specs/a.json").write_text(json.dumps(s))
    before = files(man)
    p = gen(man, pkg)
    assert p.returncode == 1 and "intro_drop text not found" in p.stdout and files(man) == before


def test_48_waves_pins_and_sentence(world, tmp_path):
    man, _, _ = world
    assert run(world, "p2_stub").returncode == 0
    pins = (man / "src/transcripts/pins.tsv").read_text()
    assert "p2_stub_wfe_rms_waves\t0.00195 waves" in pins and "p2_stub_wfe_pv_waves\t0.0087 waves" in pins
    gman, pkg = gen_world(tmp_path)
    with open(gman / "src/transcripts/pins.tsv", "a") as f:
        f.write("p2_a_wfe_rms_waves\t0.001 waves\n")
    assert gen(gman, pkg).returncode == 0
    a = (gman / "src/201_a.md").read_text()
    assert a.count("%pin:p2_a_wfe_rms_waves%") == 2 and a.count("%pin:p2_a_wfe_pv_waves%") == 2     # caption, sentence


def test_49_pin_must_match_in_the_excerpt_not_only_in_the_whole_output(world):
    man = _two_step(world)
    spec = json.loads((man / "tools/part2/specs/stub2.json").read_text())
    spec["run"]["from"] = r"result Y"                           # the excerpt starts after "[1] main step ..."
    spec["pins"] = [{"name": "g", "pattern": r"geometry file (\S+)", "rule": "printed", "format": "%s"}]
    (man / "tools/part2/specs/stub2.json").write_text(json.dumps(spec))
    before = files(man)
    p = run(world, "p2_stub2")
    assert p.returncode != 0 and files(man) == before
    assert "no match for pin g in the text the page shows" in (man / "build/logs/p2_stub2.log").read_text()


# ------------------------------------------------------------------------ page 291, the tool template design_layer_api
def _tool_world(tmp_path, with_figure=False):
    """A stub manual with the pages a, c and the tool page design_layer_api (not in order.txt)."""
    man, pkg = gen_world(tmp_path, specs=("a", "c"))
    n = "design_layer_api"
    d = pkg / "templates" / "10_stubs" / n
    d.mkdir(parents=True)
    (d / "README.md").write_text(f"# {n} (Python) -- The walkthroughs\n\nOpening of {n}.\n\n## H\n\nx\n")
    sp = {k: v for k, v in SPEC.items() if k != "figure"}
    sp.update(number=f"Number of {n} is %pin:p2_{n}_x%.", run_note="The page runs one script of the folder.")
    if with_figure:
        sp["figure"] = "stub_fig.png"
    (man / "tools/part2/specs" / f"{n}.json").write_text(json.dumps(sp))
    t = man / "src" / "transcripts"
    (t / f"p2_{n}_knobs.md").write_text("    k\n")
    (t / f"p2_{n}_run.md").write_text("    r\n")
    with open(t / "pins.tsv", "a") as f:
        f.write(f"p2_{n}_wfe_field\t0 arcmin\n")
    for k in (("fig",) if with_figure else ()) + ("layout", "wfe"):
        png(man / "src" / "media" / f"p2_{n}_{k}.png")
    return man, pkg


def test_50_gen_tool_page_at_291_without_a_figure_of_its_own(tmp_path):
    man, pkg = _tool_world(tmp_path)
    p = gen(man, pkg)
    assert p.returncode == 0, p.stdout
    src = man / "src"
    assert sorted(f.name for f in src.glob("2[0-9][0-9]_*.md")) == [
        "200_part2.md", "201_a.md", "203_c.md", "290_tools.md", "291_design_layer_api.md"]
    assert "## SECTION 10: The Tool Templates" in (src / "290_tools.md").read_text()
    t = (src / "291_design_layer_api.md").read_text()
    assert t.startswith("<!-- generated by tools/gen_part2.py")
    assert "p2_design_layer_api_fig" not in t                       # the template draws nothing: no figure of its own
    assert "Number of design_layer_api is %pin:p2_design_layer_api_x%." in t
    figs = [l.split("**")[1] for l in t.splitlines() if l.startswith("**FIGURE")]
    assert figs == ["FIGURE 10", "FIGURE 11"]                       # a has 4-6, c has 7-9: this page continues
    assert t.index("The page runs one script") < t.index("<!-- transcript: p2_design_layer_api_run -->")
    assert "python app/pymacos/templates/10_stubs/stub/stub.py --out DIR" in t      # the spec's own entry line


def test_51_tool_page_with_a_figure_numbers_three(tmp_path):
    man, pkg = _tool_world(tmp_path, with_figure=True)
    assert gen(man, pkg).returncode == 0
    t = (man / "src/291_design_layer_api.md").read_text()
    figs = [l.split("**")[1] for l in t.splitlines() if l.startswith("**FIGURE")]
    assert figs == ["FIGURE 10", "FIGURE 11", "FIGURE 12"] and "media/p2_design_layer_api_fig.png" in t
    (man / "src/media/p2_design_layer_api_fig.png").unlink()        # a spec that names a figure needs its file
    before = files(man)
    p = gen(man, pkg)
    assert p.returncode == 1 and "p2_design_layer_api_fig.png" in p.stdout and files(man) == before


def test_52_tool_page_leaves_with_its_spec_and_never_with_the_others(tmp_path):
    man, pkg = _tool_world(tmp_path)
    assert gen(man, pkg).returncode == 0
    (man / "tools/part2/specs/design_layer_api.json").unlink()
    assert gen(man, pkg).returncode == 0
    names = sorted(f.name for f in (man / "src").glob("2[0-9][0-9]_*.md"))
    assert names == ["200_part2.md", "201_a.md", "203_c.md"], names     # no heading without its page
    (man / "src/289_mine.md").write_text("not generated\n")
    assert gen(man, pkg).returncode == 0 and (man / "src/289_mine.md").is_file()


def test_53_pm_page_without_a_figure_key_fails_unless_an_extra_page(world):
    man, pkg, _ = world
    s = json.loads((man / "tools/part2/specs/stub.json").read_text())
    del s["figure"]
    (man / "tools/part2/specs/stub.json").write_text(json.dumps(s))
    before = files(man)
    p = run(world, "p2_stub")                         # a lost key must not pass in silence
    assert p.returncode != 0 and files(man) == before
    assert "'figure' is missing" in (man / "build/logs/p2_stub.log").read_text()
    d = pkg / "templates" / "10_stubs" / "design_layer_api"          # the extra page may have none
    d.mkdir(parents=True)
    (d / "design_layer_api.py").write_text((pkg / "templates/10_stubs/stub/stub.py").read_text())
    (d / "stub.py").write_text((pkg / "templates/10_stubs/stub/stub.py").read_text())     # the knobs file of the spec
    (man / "tools/part2/specs/design_layer_api.json").write_text(json.dumps(s))
    (man / "tools/transcripts/p2_design_layer_api.py").write_text(DRIVER.replace('pm_page("stub"', 'pm_page("design_layer_api"'))
    p = run(world, "p2_design_layer_api")
    assert p.returncode == 0, p.stdout + p.stderr
    assert not (man / "src/media/p2_design_layer_api_fig.png").exists()
    assert (man / "src/media/p2_design_layer_api_layout.png").is_file()


def test_55_gen_spec_without_figure_fails_unless_an_extra_page(tmp_path):
    man, pkg = gen_world(tmp_path)
    s = json.loads((man / "tools/part2/specs/a.json").read_text())
    del s["figure"]
    (man / "tools/part2/specs/a.json").write_text(json.dumps(s))
    before = files(man)
    p = gen(man, pkg)
    assert p.returncode == 1 and "a.json" in p.stdout and "'figure' is missing" in p.stdout and files(man) == before


def test_54_the_real_page_291_its_pins_and_the_leak_guard():
    """The page in this manual: it exists, every pin in it is recorded, each pin of its spec matches in the text the
    page shows, no %pin is left unresolved, and the leak guard (PMMAN_BANNED too) holds for its files."""
    man = TOOLS.parent
    n = "design_layer_api"
    page = man / "src" / f"291_{n}.md"
    assert page.is_file() and page.read_text().startswith("<!-- generated by tools/gen_part2.py")
    assert (man / "src" / "290_tools.md").read_text().count("## SECTION 10: The Tool Templates") == 1
    text = page.read_text()
    spec = json.loads((man / "tools/part2/specs" / f"{n}.json").read_text())
    pinned = dict(ln.split("\t", 1) for ln in (man / "src/transcripts/pins.tsv").read_text().splitlines() if "\t" in ln)
    names = set(re.findall(r"%pin:([\w.-]+)%", text))
    assert names and names <= set(pinned), sorted(names - set(pinned))
    shown = (man / "src/transcripts" / f"p2_{n}_run.md").read_text()
    assert "%pin" not in shown
    for q in spec["pins"]:                                           # the pattern matches in the text the page shows
        m = re.search(q["pattern"], shown)
        assert m, q["name"]
        assert pinned[f"p2_{n}_{q['name']}"] == q["format"] % float(m.group(1))
        assert f"%pin:p2_{n}_{q['name']}%" in text
    for z in spec["zeros"]:                                          # a numerical zero shows as its bound, every match
        got = re.findall(z["pattern"].replace("(\\S+)", "(< \\S+)"), shown)
        assert got and set(got) == {"< 1e-09"}, z["name"]
        assert pinned[f"p2_{n}_{z['name']}"] == "< 1e-09"
    assert pinned[f"p2_{n}_wfe_field"] == "0 arcmin"                  # the map is read on axis, as the caption says
    assert "media/p2_design_layer_api_layout.png" in text and "media/p2_design_layer_api_wfe.png" in text
    assert f"p2_{n}_fig" not in text
    for b in _banned():
        for f in (page, man / "src" / "290_tools.md", man / "src/transcripts" / f"p2_{n}_run.md",
                  man / "tools/part2/specs" / f"{n}.json", man / "tools/pins" / f"p2_{n}.tsv",
                  man / "tools/transcripts" / f"p2_{n}.py"):
            assert not b.search(f.read_text()), (f.name, b.pattern)


def test_56_section_10_table_lists_a_page_less_template_by_its_readme_title(tmp_path):
    """A tool template with no page is one row of the Section 10 table (its README's title after the dash); with
    no README there is no table, and the heading is the one it always was."""
    sys.path.insert(0, str(TOOLS))
    import gen_part2
    root = tmp_path / "pkg"
    assert gen_part2.tools_head(root) == gen_part2.TOOLS_HEAD
    d = root / "templates" / "60_visualization" / "view_rx_demo"
    d.mkdir(parents=True)
    (d / "README.md").write_text("# view_rx_demo -- the stub visualizer\n\nOpening.\n")
    head = gen_part2.tools_head(root)
    assert head.startswith(gen_part2.TOOLS_HEAD)
    assert "| `view_rx_demo` | 60_visualization | the stub visualizer | README |" in head
    assert head.count("| `") == 1


@pytest.mark.parametrize("n,zeros", [("bench_layout", {"chief": "< 1e-09", "defocus": "< 0.0005", "shift": "< 1e-06"}),
                                     ("bench_ifo", {"agree": "< 1e-08", "tilt": "< 1e-12", "rerr": "< 0.005"})])
def test_57_the_real_bench_pages_their_pins_and_zeros(n, zeros):
    """The two bench pages of this manual: each pin of the spec matches in the text the page shows and is recorded
    as formatted, every number that is zero but for rounding shows as its bound, the page has no wavefront map and
    says why, and no %pin is left unresolved in the transcript."""
    man = TOOLS.parent
    page = next((man / "src").glob(f"2[0-9][0-9]_{n}.md"))
    text = page.read_text()
    assert text.startswith("<!-- generated by tools/gen_part2.py") and "The wavefront map is left out:" in text
    spec = json.loads((man / "tools/part2/specs" / f"{n}.json").read_text())
    pinned = dict(ln.split("\t", 1) for ln in (man / "src/transcripts/pins.tsv").read_text().splitlines() if "\t" in ln)
    shown = (man / "src/transcripts" / f"p2_{n}_run.md").read_text()
    assert "%pin" not in shown
    for q in spec["pins"]:
        m = re.search(q["pattern"], shown)
        assert m, q["name"]
        assert pinned[f"p2_{n}_{q['name']}"] == q["format"] % float(m.group(1))
        assert f"%pin:p2_{n}_{q['name']}%" in text
    for z in spec["zeros"]:
        assert pinned[f"p2_{n}_{z['name']}"] == zeros[z["name"]]
        assert f"%pin:p2_{n}_{z['name']}%" in text
        assert zeros[z["name"]] in shown
    assert f"p2_{n}_wfe_rms" not in text
