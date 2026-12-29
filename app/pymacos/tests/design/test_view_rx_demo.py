"""The prescription-viewer demo `templates/60_visualization/view_rx_demo/view_rx_demo.py` run whole in a child process:
what it prints, the met deck it writes (equal to the stored one of the MATLAB demo's folder, byte for byte), the five
pictures, the prescription the session is left with, the refusal of a non-empty `--out`, and that nothing is written
beside the script or into the MATLAB demo's folder."""
import os
import re
import subprocess
import sys

import numpy as np
import pytest

import where

pytestmark = pytest.mark.template

SCRIPT = os.path.join(where.TEMPLATES, "60_visualization", "view_rx_demo", "view_rx_demo.py")
OWN = os.path.dirname(SCRIPT)
MATLAB_DIR = os.path.abspath(os.path.join(where.TEMPLATES, os.pardir, os.pardir, "mmacos", "templates",
                                          "60_visualization", "view_rx_demo"))
PNGS = ["view_rx_cass.png", "view_rx_coro.png", "view_rx_met.png", "view_rx_e5hex1.png", "view_rx_e5pie.png"]
# main() in a child (a new engine session), then the element count of the prescription the session holds
_CODE = ("import importlib.util, sys\n"
         "s = importlib.util.spec_from_file_location('v', sys.argv[1]); m = importlib.util.module_from_spec(s)\n"
         "s.loader.exec_module(m)\n"
         "m.main(sys.argv[2])\n"
         "print('NELT', m.session.engine().num_elt())\n")


def _listing(d):
    return sorted((f, os.path.getsize(os.path.join(d, f))) for f in os.listdir(d))


def _n_elt_of(deck):
    with open(deck) as fh:
        return sum(1 for ln in fh if ln.strip().startswith("EltName="))


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    out = str(tmp_path_factory.mktemp("view_rx_demo") / "out")
    before = (_listing(OWN), _listing(MATLAB_DIR))
    r = subprocess.run([sys.executable, "-B", "-c", _CODE, SCRIPT, out], capture_output=True, text=True,
                       encoding="utf-8", env={k: v for k, v in os.environ.items() if k != "PYMACOS_SRC"} | {
                           "PYTHONPATH": where.SRC})
    assert r.returncode == 0, r.stderr[-3000:]
    after = (_listing(OWN), _listing(MATLAB_DIR))
    return r.stdout, out, before, after


def test_printed_lines(run):
    lines = run[0].splitlines()
    assert lines[:5] == ["[1] CassWithExitPupil.in", "[2] CoroExample.in", "[3] e5mono + met blocks",
                         "[4] e5hex1.in (segmented hex primary), standard views",
                         "[5] e5pie.in (pie segmentation), standard views"]
    assert len(lines) == 7 and lines[5].startswith("done: ") and run[1] in lines[5]
    assert re.fullmatch(r"NELT \d+", lines[6])


def test_met_deck_is_matlabs_byte_for_byte(run):
    with open(os.path.join(run[1], "e5mono_met.in"), "rb") as fh:
        py = fh.read()
    with open(os.path.join(MATLAB_DIR, "e5mono_met.in"), "rb") as fh:
        ref = fh.read()
    if py != ref:
        a, b = py.split(b"\n"), ref.split(b"\n")
        k = next((i for i in range(min(len(a), len(b))) if a[i] != b[i]), min(len(a), len(b)))
        pytest.fail("first differing line %d: %r against MATLAB's %r" % (k + 1, a[k:k + 1], b[k:k + 1]))
    assert b"nMetPos=  2" in py and b"\r" not in py
    assert os.path.getsize(os.path.join(run[1], "flat.txt")) == os.path.getsize(os.path.join(MATLAB_DIR, "flat.txt"))


@pytest.mark.parametrize("name", PNGS)
def test_picture_is_an_image_with_content(run, name):
    from PIL import Image
    p = os.path.join(run[1], name)
    assert os.path.isfile(p), name + " was not written"
    with Image.open(p) as im:
        im.load()
        a = np.asarray(im.convert("RGB")).reshape(-1, 3)
    assert a.shape[0] > 100000
    bg = np.bincount((a[:, 0].astype(int) << 16) | (a[:, 1].astype(int) << 8) | a[:, 2]).argmax()
    drawn = np.mean(((a[:, 0].astype(int) << 16) | (a[:, 1].astype(int) << 8) | a[:, 2]) != bg)
    assert len(np.unique(a, axis=0)) > 50 and drawn > 0.01, "%s: %.4f of its pixels differ from the background" % (
        name, drawn)


def test_session_holds_the_last_prescription(run):
    n = int(run[0].splitlines()[-1].split()[1])
    assert n == _n_elt_of(os.path.join(MATLAB_DIR, "e5pie.in")) and n > 5
    man = os.path.join(where.TEMPLATES, os.pardir, os.pardir, os.pardir, "docs", "macos-manual", "examples")
    earlier = [os.path.join(man, "CassWithExitPupil.in"), os.path.join(man, "CoroExample.in"),
               os.path.join(MATLAB_DIR, "e5mono_met.in")]
    assert all(_n_elt_of(d) != n for d in earlier)                   # not left at one of the earlier cases


def test_nothing_new_beside_the_script_or_in_the_matlab_folder(run):
    assert run[2] == run[3]
    assert not any(f.endswith(".png") for f, _ in run[3][0] + run[3][1])


def test_nonempty_out_is_refused_and_out_is_required(tmp_path):
    full = tmp_path / "full"
    full.mkdir()
    (full / "keep.txt").write_text("x")
    r = subprocess.run([sys.executable, "-B", SCRIPT, "--out", str(full)], capture_output=True, text=True)
    assert r.returncode == 2 and len(r.stderr.strip().splitlines()) == 1 and "view_rx_demo" in r.stderr, r.stderr
    assert os.listdir(full) == ["keep.txt"]
    assert subprocess.run([sys.executable, "-B", SCRIPT], capture_output=True, text=True).returncode == 2
