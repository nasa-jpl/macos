"""Shared by the tests of the two bench examples (`templates/40_benches/NAME/example_NAME.py`).

The harness of the telescope templates (`d5t_common.py`) is tied to `templates/10_telescopes` and to
`ref/d5/templates`, and its variable comparison turns every number into a real one (a complex field would lose its
imaginary part).  This file adds what the bench examples need and changes nothing there:

- the paths of the two templates and of MATLAB's record (`ref/benches/templates/SCRIPT/`);
- `load_ref`: MATLAB's `REF.ws`, with the COMPLEX variables read as complex numbers;
- `run_counted`: the template run once in a child process (as the telescope tests run theirs), which also counts what
  each call of the package's `fminsearch` and `fminbnd` evaluated;
- `same`: a comparison of numbers that is EXACT (`==`, NaN equal to NaN, shapes equal, a logical only against a
  logical) where this machine's engine gives MATLAB's rays to the last bit (`d5_cases.strict()`), unless the caller
  names a bound for a variable; every differing leaf is listed with both values.  A bound is `{dotted name: relative
  bound}` and is the largest relative difference `max|py - ml| / max|ml|` of that variable.  Held through
  `test_d2a_common.tol`: a named bound `a` on a strict machine and the larger of `100 a` and 1e-6 on any other
  ("not measured on another machine"); a number with no named bound is exact on a strict machine and within 1e-6 on
  any other.  A caller may name a second bound for another machine, `other={dotted name: bound}`: a relative bound
  (largest |py - ml| / max|ml|), or `Abs(x)`, an ABSOLUTE bound for a number that is zero but for rounding (a relative
  bound means nothing for it); it replaces the default above on another machine only, a strict machine is untouched.
  Every compared array goes through `d5_cases.measure`, so a run with PYDESIGN_MEASURE=FILE.csv records the differences
  on another machine;
- `text_same` and `deck_same` (the harness's own rules off a strict machine: `d5t_common.text_same` and
  `deck_same`), `json_equals_mat` and `cli_checks`.
"""
import functools
import json
import os
import pickle
import re
import subprocess
import sys
import tempfile

import numpy as np
import scipy.io

import d5_cases
import d5t_common as C
import where
from test_d2a_common import tol

TEMPLATES = os.path.join(where.TEMPLATES, "40_benches")
REF = os.path.join(where.REF, "benches", "templates")

SEEN = {}                                  # label -> (largest absolute, largest relative difference) of a bounded leaf


class Abs(float):
    """An ABSOLUTE second bound (`same(..., other={name: Abs(x)})`), in the unit of the variable."""


def template_path(folder, script):
    """The Python example `templates/40_benches/FOLDER/SCRIPT.py` of this checkout."""
    return os.path.join(TEMPLATES, folder, script + ".py")


def ref_dir(script):
    """The folder of MATLAB's record of one example."""
    return os.path.join(REF, script)


# --- MATLAB's record ---------------------------------------------------------------------------------------------
def _is_struct(v):
    return hasattr(v, "_fieldnames")


def _loadmat(path, mat_dtype):
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")          # scipy's "casting complex values to real" of mat_dtype=True
        return scipy.io.loadmat(path, squeeze_me=True, struct_as_record=False, mat_dtype=mat_dtype)


def _has_complex(v):
    if isinstance(v, np.ndarray):
        if v.dtype == object:
            return any(_has_complex(x) for x in v.reshape(-1))
        return v.dtype.kind == "c"
    return False


def load_ref(script):
    """`REF` of MATLAB's record (a struct), `REF.ws` with its complex variables read as complex.  Raises when the
    record holds an error.  The record is read with `mat_dtype=True` (a logical is a bool, a double a float), which
    casts a complex array to a real one; the names that hold a complex array are taken from a second read without it."""
    p = os.path.join(ref_dir(script), script + "_ws.mat")
    R = _loadmat(p, True)["REF"]
    if not C._empty(getattr(R, "err", "")):
        raise RuntimeError("MATLAB's record of %s holds an error: %s" % (script, R.err))
    raw = _loadmat(p, False)["REF"].ws
    for n in raw._fieldnames:
        v = getattr(raw, n)
        if _has_complex(v):
            setattr(R.ws, n, v)
    return R


def ref_text(script):
    """What MATLAB's example printed (its folder written `<HERE>`)."""
    with open(os.path.join(ref_dir(script), script + ".txt"), "rb") as fh:
        return fh.read().decode("utf-8")


def ref_out(script, matname):
    """The output struct `out` MATLAB saved (`bench_layout.mat`, `bench_ifo.mat`)."""
    return _loadmat(os.path.join(ref_dir(script), matname), True)["out"]


# --- the run -----------------------------------------------------------------------------------------------------
_CHILD = r"""
import importlib.util, json, os, pickle, sys, time, warnings
sys.path.insert(0, sys.argv[5])        # the package under test, before anything else can import another `pymacos`
# the engine's own console output (Fortran, fd 1) goes to stderr; only Python's prints reach the captured stdout
_o = os.dup(1)
os.dup2(2, 1)
sys.stdout = os.fdopen(_o, "w", buffering=1, encoding="utf-8")
path, out, figures, pk = sys.argv[1:5]
kwargs = json.loads(sys.argv[6])
spec = importlib.util.spec_from_file_location("bench_under_test", path)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
counts = []
def counting(name):
    orig = getattr(mod, name)
    def wrapped(*a, **k):
        r = orig(*a, **k)
        o = r[3]
        counts.append((name, int(o["funcCount"]), int(o["iterations"])))
        return r
    setattr(mod, name, wrapped)
for _n in ("fminsearch", "fminbnd"):
    if hasattr(mod, _n):
        counting(_n)
t0 = time.time()
ws = mod.main(out, figures=(figures == "1"), **kwargs)
sec = time.time() - t0
def plain(v):
    if type(v).__name__ == "Bench":
        return {"class": "Bench", "n_elt": len(v.E), "name": v.name}
    if type(v).__name__ in ("Figure",) or hasattr(v, "savefig"):
        return {"class": "Figure"}
    if isinstance(v, dict):
        return {k: plain(x) for k, x in v.items()}
    if isinstance(v, list):
        return [plain(x) for x in v]
    return v
with open(pk, "wb") as fh:
    pickle.dump(({k: plain(v) for k, v in ws.items()}, counts, sec), fh)
sys.stdout.flush()
"""


def run_counted(script_path, out_dir, figures=False, **kwargs):
    """Run `main(out_dir, figures=..., **kwargs)` of an example in a CHILD process (a new engine session).  Returns
    `(text, ws, seconds, counts)`: what the child printed, the `ws` it returned (a `Bench` as `{'class': 'Bench',
    'n_elt': ...}`), the child's wall time of `main`, and `[(search, evaluations, iterations)]` for each call of the
    package's `fminsearch` / `fminbnd` the example made, in order.  A child that fails raises RuntimeError with its
    stderr.  Cached, so one example runs once per folder in a test session."""
    return _run(str(script_path), str(out_dir), bool(figures), json.dumps(kwargs, sort_keys=True))


@functools.lru_cache(maxsize=None)
def _run(script_path, out_dir, figures, kw):
    fd, pk = tempfile.mkstemp(suffix=".pkl")
    os.close(fd)
    try:
        r = subprocess.run([sys.executable, "-B", "-c", _CHILD, script_path, out_dir, "1" if figures else "0", pk,
                            where.SRC, kw], capture_output=True, text=True, encoding="utf-8")
        if r.returncode != 0:
            raise RuntimeError("the example %s stopped (exit %d):\n%s" % (script_path, r.returncode, r.stderr[-3000:]))
        with open(pk, "rb") as fh:
            ws, counts, sec = pickle.load(fh)
    finally:
        if os.path.exists(pk):
            os.remove(pk)
    return r.stdout, ws, sec, counts


# --- the comparison ----------------------------------------------------------------------------------------------
def _bound_for(path, bounds):
    """The relative bound named for `path` (a dotted name, or a prefix of it), or 0."""
    for name, b in bounds.items():
        if path == name or path.startswith(name + "."):
            return b
    return 0.0


def _other_for(path, other):
    """The second bound (another machine) named for `path` (a dotted name, or a prefix of it), or None."""
    for name, b in (other or {}).items():
        if path == name or path.startswith(name + "."):
            return b
    return None


def _kind(v):
    if isinstance(v, (bool, np.bool_)):
        return "b"
    return np.asarray(v).dtype.kind


def _leaf(a, b, label, path, bounds, errs, other=None):
    """A number or an array of numbers: exact, unless `bounds` names the variable."""
    if _kind(a) == "b" or _kind(b) == "b":
        if (_kind(a) == "b") != (_kind(b) == "b"):
            errs.append("%s: python holds %r, MATLAB %r: a logical against a number" % (label, a, b))
            return
    a = np.asarray(a)
    b = np.asarray(b)
    cplx = a.dtype.kind == "c" or b.dtype.kind == "c"
    a = a.astype(complex if cplx else float)
    b = b.astype(complex if cplx else float)
    if a.size == 1 and b.size == 1:
        a, b = a.reshape(()), b.reshape(())
    elif a.ndim != b.ndim or a.shape != b.shape:
        a = np.squeeze(a)                        # MATLAB's record has lost the 1 x n against n x 1 difference
        if a.shape != b.shape:
            errs.append("%s: shape %s vs %s" % (label, a.shape, b.shape))
            return
    nan_a, nan_b = np.isnan(a), np.isnan(b)
    if (nan_a != nan_b).any():
        errs.append("%s: NaN in one and not the other" % label)
        return
    equal = np.array_equal(a, b, equal_nan=True)
    bound = _bound_for(path, bounds)
    if d5_cases.measuring():                     # written, and not failed for the numbers' size
        def two(z):
            return np.concatenate([z.real.reshape(-1), z.imag.reshape(-1)]) if cplx else z
        d5_cases.measure(label, two(a), two(b), None, bound)
        if not equal:
            SEEN[label] = (0.0, 0.0)
        return
    if equal:
        return
    keep = ~nan_a
    d = np.abs(a[keep] - b[keep]) if a.ndim else np.abs(a - b).reshape(1)
    scale = float(np.max(np.abs(b[keep]))) if a.ndim else float(abs(b))
    rel = float(d.max()) / scale if scale > 0 else float("inf")
    SEEN[label] = (float(d.max()), rel)
    # a named bound: itself on a strict machine, 100 times it (at least 1e-6) elsewhere; no bound: exact on a strict
    # machine, 1e-6 elsewhere (not measured on another machine)
    o = _other_for(path, other)
    if isinstance(o, Abs) and not d5_cases.strict():          # zero but for rounding: an absolute bound, another machine
        if float(d.max()) <= float(o):
            return
        limit = float(o)
        k = int(np.argmax(d))
        pa = a[keep].reshape(-1)[k] if a.ndim else a
        pb = b[keep].reshape(-1)[k] if a.ndim else b
        errs.append("%s: python %r vs matlab %r (largest difference %.3g, over the absolute bound %g)"
                    % (label, pa, pb, float(d.max()), limit))
        return
    limit = tol(bound, max(100 * bound, 1e-6) if o is None or isinstance(o, Abs) else float(o))
    if rel <= limit:
        return
    k = int(np.argmax(d))
    pa = a[keep].reshape(-1)[k] if a.ndim else a
    pb = b[keep].reshape(-1)[k] if a.ndim else b
    errs.append("%s: python %r vs matlab %r (largest difference %.3g, relative to the largest value %.3g; bound %g)"
                % (label, pa, pb, float(d.max()), rel, limit))


def _walk(a, b, label, path, here, bounds, errs, other=None):
    if _is_struct(b):
        keys = list(b._fieldnames)
        if not isinstance(a, dict):
            errs.append("%s: python holds %s, MATLAB a struct" % (label, type(a).__name__))
            return
        miss = [k for k in keys if k not in a]
        extra = [k for k in a if k not in keys]
        if miss or extra:
            errs.append("%s: fields missing in python %s, extra in python %s" % (label, miss, extra))
        for k in keys:
            if k in a:
                _walk(a[k], getattr(b, k), label + "." + k, path + "." + k, here, bounds, errs, other)
        return
    if isinstance(b, np.ndarray) and b.dtype == object:
        if not isinstance(a, (list, tuple)) or len(a) != b.size:
            errs.append("%s: python holds %r, MATLAB a cell of %d" % (label, type(a).__name__, b.size))
            return
        for i, (x, y) in enumerate(zip(a, b.reshape(-1))):
            _walk(x, y, "%s{%d}" % (label, i), path, here, bounds, errs, other)
        return
    if isinstance(b, np.ndarray) and b.dtype.kind in "US" and b.size == 0:      # MATLAB's '' (an empty char array)
        b = ""
    if isinstance(b, str):
        if here and isinstance(a, str):
            a = a.replace(here, "<HERE>")
        if not (isinstance(a, str) and a == b):
            errs.append("%s: python %r vs matlab %r" % (label, a, b))
        return
    if isinstance(a, (str, dict)) or a is None:
        errs.append("%s: python %r, MATLAB %r" % (label, a, b))
        return
    _leaf(a, b, label, path, bounds, errs, other)


def same(py, ref, label, *, skip=None, bounds=None, here=None, extra=(), other=None):
    """Every variable of MATLAB's `REF.ws` (a struct) is in `py` (a dict) and equal, EXACTLY, but for the names in
    `bounds` ({dotted name: relative bound}, see the module text).  `skip` is {name: the reason it is not compared}
    (a figure handle, a function handle, an object whose class name is all the record holds): a name in it must be in
    MATLAB's record and must not be silently missing from it.  A name of `py` that MATLAB's record lacks is an error
    unless it is in `extra`.  `here`: the example's out folder, written `<HERE>` in MATLAB's record.  Every
    differing leaf is listed, with both values, in the one error raised.  `other`: {dotted name: second bound} for a
    machine whose rays are not MATLAB's (the module text): a relative bound, or `Abs(x)`."""
    skip = dict(skip or {})
    bounds = dict(bounds or {})
    errs = []
    names = list(ref._fieldnames)
    for n in skip:
        if n not in names:
            errs.append("%s: the skipped name %r is not in MATLAB's record" % (label, n))
    for n in bounds:
        if n.split(".")[0] not in names:
            errs.append("%s: the bound names %r, which is not in MATLAB's record" % (label, n))
    for n in (other or {}):
        if n.split(".")[0] not in names:
            errs.append("%s: the second bound names %r, which is not in MATLAB's record" % (label, n))
    for n in py:
        if n not in names and n not in extra:
            errs.append("%s: the variable %r is in python's ws and not in MATLAB's record" % (label, n))
    for n in names:
        if n in skip:
            continue
        if n not in py:
            errs.append("%s: the variable %r is not in python's ws" % (label, n))
            continue
        _walk(py[n], getattr(ref, n), "%s.%s" % (label, n), n, here, bounds, errs, other)
    if errs:
        raise AssertionError("%d difference(s):\n" % len(errs) + "\n".join(errs))
    return len(names) - len(skip)


def seen_report(prefix):
    """The bounded leaves of one comparison that differed, as `label: largest relative difference`."""
    return ["%s: %.3g (absolute %.3g)" % (k, v[1], v[0]) for k, v in sorted(SEEN.items()) if k.startswith(prefix)]


# --- text, decks, the saved output --------------------------------------------------------------------------------
def _mask_zero_lines(lines, zero_lines):
    """`lines` with the numbers of every line that matches a regular expression of `zero_lines` masked."""
    rx = [re.compile(z) for z in zero_lines]
    return [d5_cases._MASK.sub("#", x) if any(r.search(x) for r in rx) else x for x in lines]


def text_same(py_lines, ref_lines, label, solved_from=None, zero_lines=()):
    """The printed lines are equal, line for line, on a strict machine; elsewhere the harness's rule
    (`d5t_common.text_same`: the words equal, each number within its tolerance; with `solved_from`, a regular
    expression, the lines from the first it matches are numbers an optimizer made and are held more loosely).
    `zero_lines`: regular expressions of the printed lines whose number is zero but for rounding; on a machine whose
    rays are not MATLAB's their numbers are masked (the words and the count of numbers still compared), a strict
    machine compares them as every other line."""
    if py_lines == ref_lines:
        return
    if zero_lines and not d5_cases.strict():
        if d5_cases.measuring() and len(py_lines) == len(ref_lines):
            for i, (x, y) in enumerate(zip(py_lines, ref_lines)):
                if x != y and any(re.search(z, x) for z in zero_lines):
                    d5_cases.measure_text("%s line %d" % (label, i + 1), x, y)
        py_lines, ref_lines = _mask_zero_lines(py_lines, zero_lines), _mask_zero_lines(ref_lines, zero_lines)
        if py_lines == ref_lines:
            return
    if d5_cases.strict() and not d5_cases.measuring():
        for i in range(max(len(py_lines), len(ref_lines))):
            a = py_lines[i] if i < len(py_lines) else "<no line>"
            b = ref_lines[i] if i < len(ref_lines) else "<no line>"
            if a != b:
                break
        raise AssertionError("%s: line %d differs (%d lines vs %d)\n  python: %r\n  matlab: %r"
                             % (label, i + 1, len(py_lines), len(ref_lines), a, b))
    C.text_same(py_lines, ref_lines, label, solved_from=solved_from)


def deck_same(py_path, ref_path, label, solved_elts=()):
    """Two deck files: equal bytes on a strict machine; elsewhere `d5t_common.deck_same`, with `solved_elts` (iElt
    numbers an optimizer or the engine made: their numbers are compared by the harness's off-strict rule; every
    other line stays exact)."""
    C.deck_same(py_path, ref_path, label, solved_elts=solved_elts)


def _basename_paths(v):
    """`v` (what json gave) with every text that is a path reduced to its file name, as the record's `.mat` holds
    them (the recorder reduced MATLAB's full paths)."""
    if isinstance(v, dict):
        return {k: _basename_paths(x) for k, x in v.items()}
    if isinstance(v, list):
        return [_basename_paths(x) for x in v]
    if isinstance(v, str) and ("/" in v or os.sep in v):
        return os.path.basename(v)
    return v


def _arrays(v):
    """What json gave, with every list of numbers an array (a dict stays a dict)."""
    if isinstance(v, dict):
        return {k: _arrays(x) for k, x in v.items()}
    if isinstance(v, list):
        return np.asarray(v, dtype=float) if all(isinstance(x, (int, float)) and not isinstance(x, bool)
                                                 for x in v) else [_arrays(x) for x in v]
    return v


def json_equals_mat(json_path, ref_struct, label, bounds=None, other=None):
    """The saved `.json` against MATLAB's `.mat` (`out`), field by field, exactly but for `bounds` (and `other` on a
    machine whose rays are not MATLAB's: see `same`)."""
    with open(json_path, encoding="utf-8") as fh:
        got = _arrays(_basename_paths(json.load(fh)))
    errs = []
    _walk(got, ref_struct, label, "out", None, dict(bounds or {}), errs, other)
    if errs:
        raise AssertionError("%d difference(s):\n" % len(errs) + "\n".join(errs))


def cli_checks(path, tmp_path, name):
    """An unknown override raises TypeError naming it and writes nothing; a non-empty `--out` folder is refused with
    exit 2 and one line on stderr and is left as it was; `--out` is required."""
    code = ("import importlib.util, sys\n"
            "s = importlib.util.spec_from_file_location('t', sys.argv[1]); m = importlib.util.module_from_spec(s)\n"
            "s.loader.exec_module(m)\n"
            "try:\n    m.main(sys.argv[2], NO_SUCH_PARAMETER=1)\nexcept TypeError as e:\n    print('TypeError', e)\n"
            "else:\n    print('NO ERROR')\n")
    r = subprocess.run([sys.executable, "-B", "-c", code, path, str(tmp_path / "x")], capture_output=True, text=True)
    assert r.stdout.startswith("TypeError") and "NO_SUCH_PARAMETER" in r.stdout, r.stdout + r.stderr
    assert not os.path.exists(tmp_path / "x") or not os.listdir(tmp_path / "x")      # refused before any work
    full = tmp_path / "full"
    full.mkdir()
    (full / "keep.txt").write_text("x")
    r = subprocess.run([sys.executable, "-B", path, "--out", str(full)], capture_output=True, text=True)
    assert r.returncode == 2 and len(r.stderr.strip().splitlines()) == 1, r.stderr
    assert name in r.stderr
    assert sorted(os.listdir(full)) == ["keep.txt"]
    r = subprocess.run([sys.executable, "-B", path], capture_output=True, text=True)       # --out is required
    assert r.returncode == 2


def pictures(script, out_dir):
    """The pictures MATLAB's record of `script` holds (the `.png` names in its folder) exist in `out_dir` and none is
    empty.  Returns the names."""
    names = sorted(f for f in os.listdir(ref_dir(script)) if f.lower().endswith(".png"))
    assert names, "MATLAB's record of %s holds no picture" % script
    for f in names:
        p = os.path.join(out_dir, f)
        assert os.path.isfile(p) and os.path.getsize(p) > 0, "the picture %s is not in the Python run's folder" % f
    return names
