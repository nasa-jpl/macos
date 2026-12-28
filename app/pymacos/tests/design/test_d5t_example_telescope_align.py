"""Step D5, closing check: the template `example_telescope_align` run whole in Python beside what MATLAB made of it
(`ref/d5/templates/example_telescope_align/`, SPEC_D5_T part T2).  Comparisons are exact where `d5_cases.strict()` is True.

Steps 3 to 5 use the System class.  Exact against MATLAB's record: the printed lines of the baseline and the
disturbed merit, `m_nom`, `m_off`, `res.merit0`, `res.x0`, `res.vars`.  `optimize` is scipy's SLSQP here and
`fmincon` in MATLAB: its printed lines are compared with their numbers masked, and `res.x_opt`, `res.merit_opt`,
`res.exitflag` meet the lead's four inequalities (`system_stage_ws`).  `s` is checked for its class only."""
import os
import re
import subprocess
import sys

import numpy as np
import pytest

import d5_cases
import d5t_common as C
from pymacos.design.system import System
from pymacos.design.telescope import Telescope, specio

SCRIPT = "example_telescope_align"
PATH = C.template_path_in("design_layer_api", SCRIPT)
MATLAB_SECONDS = 15.4
# what MATLAB's workspace holds that is not compared: the template's own folder and the files in it (their names
# differ: .mat in MATLAB, .json in Python), and `rx`, the name of a temporary deck (its printed line is compared
# with the path written <TMP>.in)
SKIP = ("exdir", "out_rx", "out_spec", "rx")
# the variables of the System stages: compared by `system_stage_ws`, not by the generic walk (s: a System object,
# MATLAB's is not plain data; res: its optimize numbers are not MATLAB's)
LEFT_OUT = ("s", "m_nom", "m_off", "res")
# the printed lines that show what `optimize` returned (numbers masked)
OPTIMIZED = ("merit_opt (end)", "recovered despace", "exitflag")

NUMBER = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")


def mask(lines, starts):
    """`lines` with every number of the lines that begin (after blanks) with one of `starts` written `<n>`: the
    words and the count of numbers are compared, not the numbers.  Each of `starts` must be found once."""
    out = []
    hit = {k: 0 for k in starts}
    for x in lines:
        k = next((k for k in starts if x.strip().startswith(k)), None)
        if k is not None:
            hit[k] += 1
            x = NUMBER.sub("<n>", x)
        out.append(x)
    assert all(v == 1 for v in hit.values()), hit
    return out


def deck_n_elt(path):
    """`nElt` of a saved deck."""
    with open(path, encoding="utf-8") as fh:
        found = [int(m.group(1)) for m in re.finditer(r"^\s*nElt=\s*(\d+)", fh.read(), re.M)]
    assert len(found) == 1, found
    return found[0]


def system_stage_ws(py_ws, ref_ws, label, nom, off, n_elt):
    """The System stages' variables against MATLAB's record.  Exact (`ws_same`): the baseline and the disturbed
    merit (`nom`, `off`), `res.merit0`, `res.x0`, `res.vars`.  `res.x_opt`, `res.merit_opt`, `res.exitflag` and
    `res.output` come from `optimize` (scipy's SLSQP here, `fmincon` in MATLAB), another algorithm, so they are
    not MATLAB's numbers: the lead's four inequalities hold instead.  `s` is a `System` here and an object MATLAB
    cannot store as data: it is checked for its class and its element count `n_elt`, and left out of the comparison."""
    res, rres = py_ws["res"], ref_ws.res
    sub = {n: py_ws[n] for n in (nom, off)}
    sub["res"] = {n: res[n] for n in ("merit0", "x0", "vars")}
    rsub = {n: getattr(ref_ws, n) for n in (nom, off)}
    rsub["res"] = C._Rec({n: getattr(rres, n) for n in ("merit0", "x0", "vars")})
    C.ws_same(sub, C._Rec(rsub), label + " (System stages)")
    assert isinstance(py_ws["s"], System) and py_ws["s"].n_elt() == n_elt, (py_ws["s"].n_elt(), n_elt)
    xo = np.asarray(res["x_opt"], dtype=float)
    assert res["merit_opt"] <= 1.01 * float(rres.merit_opt), (res["merit_opt"], float(rres.merit_opt))
    assert res["merit_opt"] < py_ws[off] / 10, (res["merit_opt"], py_ws[off])
    assert np.all(np.abs(xo) < 0.05), xo
    assert res["exitflag"] in (0, 1), res["exitflag"]


SOLVE_PATHS = []

pytestmark = pytest.mark.template


@pytest.fixture(scope="module")
def out1(tmp_path_factory):
    return str(tmp_path_factory.mktemp("run1") / "out")


@pytest.fixture(scope="module")
def run1(out1):
    text, ws, sec, warns = C.run_template(PATH, out1, False)
    print("\nexample_telescope_align: %.1f s in Python (MATLAB: %.1f s); strict machine: %s" % (sec, MATLAB_SECONDS, d5_cases.strict()))
    return text, ws, sec, warns


def test_printed_text_equals_matlabs(run1, out1):
    text, ws, _sec, _w = run1
    # the temporary deck's name differs in every run: MATLAB's record has <TMP>.in
    assert ws["rx"] in text and text.count(ws["rx"]) == 1
    py = C.norm_text(text.replace(ws["rx"], "<TMP>.in"), out1)
    ref = C.norm_text(C.ref_text(SCRIPT), "")
    py, ref = mask(py, OPTIMIZED), mask(ref, OPTIMIZED)
    if not d5_cases.strict():
        # the printed ratio "(1681027638x worse)" divides by a baseline at the trace floor (2e-15 m), which another
        # machine's rays move by several percent: there the ratio's digits are not compared
        ratio = re.compile(r"\(\d+x worse\)")
        assert sum(1 for x in ref if ratio.search(x)) == 1
        py, ref = [ratio.sub("(<n>x worse)", x) for x in py], [ratio.sub("(<n>x worse)", x) for x in ref]
    assert len(ref) > 20 and not any("Warning" in x for x in ref)
    C.text_same(py, ref, "example_telescope_align text")


def test_every_variable_equals_matlabs(run1, out1):
    _text, ws, _sec, _w = run1
    ref = C.load_ws(SCRIPT)
    assert "t" in ref._fieldnames and all(n in ref._fieldnames for n in LEFT_OUT)
    assert all(n in ws for n in LEFT_OUT)
    skip = SKIP + LEFT_OUT
    system_stage_ws(ws, ref, "example_telescope_align ws", "m_nom", "m_off",
                    # `s` was made from the emitted deck, before add_pupil put 2 reference elements in `t`'s deck
                    deck_n_elt(os.path.join(out1, "cass_1m_f8.in")) - 2)
    C.ws_same(ws, ref, "example_telescope_align ws", skip=skip, solve_paths=SOLVE_PATHS)
    # every other variable of MATLAB's record was compared: nothing else is left out
    compared = [n for n in ref._fieldnames if n not in skip]
    assert len(compared) == 2 and "t" in compared
    print("\nexample_telescope_align: %d variables compared; System stages compared apart: %s; left out: %s (folder, files, temporary deck name)"
          % (len(compared), ", ".join(LEFT_OUT), ", ".join(SKIP)))
    assert os.path.basename(ws["out_rx"]) == "cass_1m_f8.in" and os.path.basename(ws["out_spec"]) == "cass_1m_f8.json"
    assert ws["rx"].endswith(".in")


def test_saved_deck_equals_matlabs(run1, out1):
    C.deck_same(os.path.join(out1, "cass_1m_f8.in"), os.path.join(C.ref_dir(SCRIPT), "cass_1m_f8.in"),
                "example_telescope_align deck", solved_elts=set(), near_elts={})


def test_saved_spec_equals_matlabs(run1, out1):
    py = Telescope.load_spec(os.path.join(out1, "cass_1m_f8.json")).spec
    ref = Telescope.load_spec(os.path.join(C.ref_dir(SCRIPT), "cass_1m_f8.mat")).spec
    # load_spec rebuilds a telescope from the saved spec; the pupil, the apertures and rx_path are not restored
    # (FIXLIST A8), so both sides lack them: the two are compared as read back
    d5_cases.spec_equal_solved(py, ref, [], SOLVE_PATHS, "example_telescope_align saved spec")
    # and the saved files themselves, not only what load_spec keeps
    raw_py = specio.read_spec(os.path.join(out1, "cass_1m_f8.json"))
    raw_ref = specio.read_spec(os.path.join(C.ref_dir(SCRIPT), "cass_1m_f8.mat"))
    near_paths = list(d5_cases.engine_paths(raw_py)) + list(d5_cases._ap_paths(raw_py, raw_ref))
    d5_cases.spec_equal_solved(raw_py, raw_ref, near_paths, SOLVE_PATHS, "example_telescope_align saved spec (raw)")


def test_warnings_equal_matlabs(run1):
    _text, _ws, _sec, warns = run1
    C.warnings_same(warns, C.ref_text(SCRIPT), "example_telescope_align")


def test_unknown_override_and_nonempty_out(tmp_path):
    code = ("import importlib.util, sys\n"
            "s = importlib.util.spec_from_file_location('t', sys.argv[1]); m = importlib.util.module_from_spec(s)\n"
            "s.loader.exec_module(m)\n"
            "try:\n    m.main(sys.argv[2], NO_SUCH_PARAMETER=1)\nexcept TypeError as e:\n    print('TypeError', e)\n"
            "else:\n    print('NO ERROR')\n")
    r = subprocess.run([sys.executable, "-B", "-c", code, PATH, str(tmp_path / "x")], capture_output=True, text=True)
    assert r.stdout.startswith("TypeError") and "NO_SUCH_PARAMETER" in r.stdout, r.stdout + r.stderr
    assert not os.path.exists(tmp_path / "x") or not os.listdir(tmp_path / "x")      # refused before any work
    full = tmp_path / "full"
    full.mkdir()
    (full / "keep.txt").write_text("x")
    r = subprocess.run([sys.executable, "-B", PATH, "--out", str(full)], capture_output=True, text=True)
    assert r.returncode == 2 and r.stderr.strip() != "" and len(r.stderr.strip().splitlines()) == 1, r.stderr
    assert sorted(os.listdir(full)) == ["keep.txt"]
    r = subprocess.run([sys.executable, "-B", PATH], capture_output=True, text=True)       # --out is required
    assert r.returncode == 2


def test_figures_flag_changes_nothing(tmp_path, run1):
    """The script draws no figure: `figures=True` gives the same text and the same names in `ws`."""
    text0, ws0, _s, _w = run1
    text1, ws1, _s1, _w1 = C.run_template(PATH, str(tmp_path / "fig"), True)
    assert sorted(ws1) == sorted(ws0)
    assert not any(f in ws1 for f in ("f1", "f2", "f3"))
    assert text1.count("\n") == text0.count("\n")
