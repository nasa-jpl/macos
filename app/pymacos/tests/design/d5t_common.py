"""Shared by the tests of the telescope templates (step D5, `templates/10_telescopes/NAME/NAME.py`).

A template's test runs it once (`run_template`, in a child process, as MATLAB's record was made in a new MATLAB
session), then compares what it printed (`norm_text`, `text_same`), the variables it left (`ws_same`), the deck it
wrote (`deck_same`) and the spec it saved (the test reads both with `Telescope.load_spec` and uses `ws_same` or
`d5_cases.spec_equal_solved`) with MATLAB's record in `ref/d5/templates/NAME/`.  Comparisons are EXACT where
`d5_cases.strict()` is True (the machine that made MATLAB's record); elsewhere they use d5_cases's tolerances.
Nothing here loosens a tolerance: a disagreement is reported with the name and both values.
"""
import functools
import json
import os
import pickle
import re
import subprocess
import sys
import tempfile
import time

import numpy as np
import scipy.io

import d5_cases
import machine_spread
from pymacos.design.telescope import specio

import where  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
TEMPLATES = os.path.join(where.TEMPLATES, "10_telescopes")


def template_path(script):
    """The Python template `templates/10_telescopes/SCRIPT/SCRIPT.py` of this checkout."""
    return os.path.join(TEMPLATES, script, script + ".py")


def ref_dir(script):
    """The folder of MATLAB's record of one template: `ref/d5/templates/SCRIPT`."""
    return os.path.join(d5_cases.REFDIR, "templates", script)


def _load_ref(script):
    """`REF` of MATLAB's record, as scipy gives it (squeezed structs).  Raises when `REF.err` is not empty: a
    record of a script that stopped part way is not an answer."""
    R = scipy.io.loadmat(os.path.join(ref_dir(script), script + "_ws.mat"), squeeze_me=True,
                         struct_as_record=False, mat_dtype=True)["REF"]
    err = getattr(R, "err", "")
    if not _empty(err):
        raise RuntimeError("MATLAB's record of %s holds an error, the script stopped: %s" % (script, err))
    return R


def load_ws(script):
    """`REF.ws` of MATLAB's record (every variable the script left), as scipy gives it (squeezed structs).
    Raises RuntimeError when `REF.err` is not empty.  The record is read with `mat_dtype=True`, so every value
    has MATLAB's own class: a logical is a bool (scalar or array) and a double a float, whole-valued or not
    (without it scipy gives a whole-valued double as `uint8`, the type MATLAB stored it in)."""
    return _load_ref(script).ws


def ref_seconds(script):
    """`REF.seconds` of MATLAB's record: how long MATLAB's run of the template took (s).  Raises as `load_ws`."""
    return float(_load_ref(script).seconds)


def ref_text(script):
    """What MATLAB's template printed (the template's folder written `<HERE>`)."""
    with open(os.path.join(ref_dir(script), script + ".txt"), "rb") as fh:
        return fh.read().decode("utf-8")


# --- the run ----------------------------------------------------------------------------------------------------
_CHILD = r"""
import importlib.util, json, os, pickle, sys, warnings
sys.path.insert(0, sys.argv[5])        # the package under test, before anything else can import another `pymacos`
# the engine's own console output (Fortran, fd 1) goes to stderr; only Python's prints reach the captured stdout
_o = os.dup(1)
os.dup2(2, 1)
sys.stdout = os.fdopen(_o, "w", buffering=1, encoding="utf-8")
path, out, figures, pk = sys.argv[1:5]
kwargs = json.loads(sys.argv[6])
spec = importlib.util.spec_from_file_location("tmpl_under_test", path)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
from pymacos.design.errors import DesignWarning
with warnings.catch_warnings(record=True) as _wl:
    warnings.simplefilter("always")
    ws = mod.main(out, figures=(figures == "1"), **kwargs)
_wl = [str(w.message) for w in _wl if issubclass(w.category, DesignWarning)]
def plain(v):
    if hasattr(v, "spec") and type(v).__name__ == "Telescope":
        return {"class": "Telescope", "spec": v.spec}
    if isinstance(v, dict):
        return {k: plain(x) for k, x in v.items()}
    if isinstance(v, list):
        return [plain(x) for x in v]
    return v
with open(pk, "wb") as fh:
    pickle.dump(({k: plain(v) for k, v in ws.items()}, _wl), fh)
sys.stdout.flush()
"""


def run_template(script_path, out_dir, figures=False, **kwargs):
    """Run `main(out_dir, figures=..., **kwargs)` of a template file in a CHILD process (a new engine session).
    `kwargs` (an override of the template's PARAMS, the geometry file of a search...) must be JSON values (text,
    numbers, lists, None).  Returns `(text, ws, seconds, warns)`: what the child printed, the `ws` it returned (a
    `Telescope` as `{'class': 'Telescope', 'spec': t.spec}`), the child's wall time, and the list of the whole
    message texts of the `pymacos.design.errors.DesignWarning`s it raised (any other warning class, such as matplotlib's,
    is not counted).  A child that fails raises RuntimeError with its stderr.  Cached per (script, folder,
    figures, kwargs), so one template runs once in a test session."""
    return _run(str(script_path), str(out_dir), bool(figures), json.dumps(kwargs, sort_keys=True))


@functools.lru_cache(maxsize=None)
def _run(script_path, out_dir, figures, kw):
    """The cached child run of `run_template`."""
    fd, pk = tempfile.mkstemp(suffix=".pkl")
    os.close(fd)
    t0 = time.time()
    try:
        r = subprocess.run([sys.executable, "-B", "-c", _CHILD, script_path, out_dir, "1" if figures else "0", pk,
                            where.SRC, kw], capture_output=True, text=True, encoding="utf-8")
        sec = time.time() - t0
        if r.returncode != 0:
            raise RuntimeError("the template %s stopped (exit %d):\n%s" % (script_path, r.returncode, r.stderr[-3000:]))
        with open(pk, "rb") as fh:
            ws, warns = pickle.load(fh)
    finally:
        if os.path.exists(pk):
            os.remove(pk)
    return r.stdout, ws, sec, warns


# --- the printed text -------------------------------------------------------------------------------------------
def _drop_warnings(lines):
    """Remove MATLAB's warning blocks: from a line starting `[Warning:` to the line that ends the message (it ends
    in `] `), and, if the next line starts `[> In`, through the line ending `] ` that closes the stack block."""
    out, i, n = [], 0, len(lines)
    while i < n:
        if not lines[i].startswith("[Warning:"):
            out.append(lines[i])
            i += 1
            continue
        while i < n and not lines[i].rstrip().endswith("]"):
            i += 1
        i += 1                                   # the line that ends the message
        if i < n and lines[i].startswith("[> In"):
            while i < n and not lines[i].rstrip().endswith("]"):
                i += 1
            i += 1                               # the line that closes the stack
    return out


def norm_text(text, here):
    """The lines of a printed text, comparable between MATLAB and Python: `here` (the out folder, '' for none)
    written `<HERE>`; MATLAB's warning blocks removed; every line that holds `<HERE>` or `skipped (` removed
    (files and figures the two sides write in their own ways); trailing blanks stripped.  MATLAB's record has a
    backspace in the first and last character of a warning (bold on and off): removed first."""
    text = text.replace("\x08", "")              # MATLAB's bold on/off in a warning's first and last characters
    if here:
        text = text.replace(here, "<HERE>")
    lines = _drop_warnings(text.split("\n"))
    lines = [x.rstrip() for x in lines if "<HERE>" not in x and "skipped (" not in x]
    return lines


def warnings_of(text):
    """The first line of each MATLAB warning block of a text."""
    return [x.rstrip() for x in text.replace("\x08", "").split("\n") if x.startswith("[Warning:")]


def _loose_lines(py_lines, ref_lines, label):
    """Lines of numbers an optimizer made, on a machine that is not the strict one: the words are equal and each
    number is within `d5_cases.RTOL_SOLVE_LOOSE` of |MATLAB's| plus 0.02."""
    assert len(py_lines) == len(ref_lines), "%s: %d solved lines vs %d" % (label, len(py_lines), len(ref_lines))

    def num(t):
        try:
            return float(t)
        except ValueError:
            return None
    for i, (x, y) in enumerate(zip(py_lines, ref_lines)):
        tx, ty = x.split(), y.split()
        bad = "%s: solved line %d\n  python: %r\n  matlab: %r" % (label, i + 1, x, y)
        assert len(tx) == len(ty), bad
        for p, q in zip(tx, ty):
            fp, fq = num(p), num(q)
            if fp is None or fq is None:
                assert p == q, bad
            else:
                assert abs(fp - fq) <= d5_cases.RTOL_SOLVE_LOOSE * abs(fq) + 0.02, bad


def text_same(py_lines, ref_lines, label, *, solved_from=None, rtol=2e-4, atol=1e-11):
    """The printed lines are equal.  On a strict machine (`d5_cases.strict()`) exactly; elsewhere the words are
    equal and each number is within `atol + rtol |MATLAB's|`.  With `solved_from` (a regular expression) the
    lines from the first one it matches (the same line number on both sides) are numbers an optimizer made: there
    the words are equal and each number is within `d5_cases.RTOL_SOLVE_LOOSE` of |MATLAB's| plus 0.02, the lines
    before it as above.  A failure shows the first differing line of each side."""
    if py_lines == ref_lines:
        return
    if d5_cases.measuring():
        d5_cases.measure_lines(py_lines, ref_lines, label)      # written; then judged as outside the mode
    if d5_cases.spread() is not None:              # rule 5 of machine_spread.py: the words and the count of numbers
        d5_cases.masked_lines_equal(py_lines, ref_lines, label)
        return
    for i in range(max(len(py_lines), len(ref_lines))):
        a = py_lines[i] if i < len(py_lines) else "<no line>"
        b = ref_lines[i] if i < len(ref_lines) else "<no line>"
        if a != b:
            break
    else:
        i, a, b = 0, "", ""
    if d5_cases.strict():
        raise AssertionError("%s: line %d differs (%d lines vs %d)\n  python: %r\n  matlab: %r"
                             % (label, i + 1, len(py_lines), len(ref_lines), a, b))
    if solved_from is None:
        d5_cases.text_equal_near("\n".join(py_lines), "\n".join(ref_lines), label, atol, rtol)
        return
    rx = re.compile(solved_from)
    k = []
    for lines in (py_lines, ref_lines):
        hit = [n for n, x in enumerate(lines) if rx.search(x)]
        assert hit, "%s: no line matches solved_from %r" % (label, solved_from)
        k.append(hit[0])
    assert k[0] == k[1], "%s: the solved part starts at line %d in python, %d in MATLAB's" % (label, k[0] + 1, k[1] + 1)
    d5_cases.text_equal_near("\n".join(py_lines[:k[0]]), "\n".join(ref_lines[:k[1]]), label, atol, rtol)
    _loose_lines(py_lines[k[0]:], ref_lines[k[1]:], label)


# --- the variables ----------------------------------------------------------------------------------------------
def _is_struct(v):
    return hasattr(v, "_fieldnames")


def _is_telescope(v):
    if _is_struct(v):
        return "class" in v._fieldnames and str(getattr(v, "class")) == "Telescope" and "spec" in v._fieldnames
    return False


def _empty(v):
    if v is None:
        return True
    if isinstance(v, str):
        return len(v) == 0
    if isinstance(v, dict):
        return len(v) == 0
    return isinstance(v, (np.ndarray, list, tuple)) and np.size(v) == 0


def _is_empty_struct(v):
    """MATLAB's empty struct, as `export_d5_template.m` records it: a struct with the one field `xx_empty_struct`."""
    return _is_struct(v) and list(v._fieldnames) == ["xx_empty_struct"]


# The lead's ruling, 2026-12-26, from the pilot's measurement (rc_onaxis).  A number that MATLAB and numpy sum
# over many pupil samples or rays in another order agrees to rounding only, even on the machine that made the
# answers: the rms in realize_apertures' scan (`wfe`, waves) and check_clipping's footprint numbers (m) differed
# by 6.9e-18 to 5.6e-17 on values of 0.04 to 0.5, one or two last bits.  Slices S8 and S9 hold the same numbers
# to 1e-11.  Names a test passes in `rounding` are held to this; every other number stays exact.
RTOL_ROUND = 1e-13
ATOL_ROUND = 1e-15
ROUND_SEEN = {}                                # label -> the largest difference seen (for the test's printout)

# What follows `align_focal_plane` is held to the bounds of tests/align_bounds.py (the lead's ruling, with the table of
# measurements and the cause; two sets of values: the machine whose engine gives MATLAB's rays, and any other):
# RTOL_AFTER_ALIGN relative to the larger magnitude of the two values plus an absolute bound in the variable's own unit,
# `atol_after_align(label)` (a wavefront rms, a peak to valley and the detector's tilt have their own).  A variable NOT
# downstream of the call stays exact: say in the test which call makes the variable depend on the detector.
from align_bounds import RTOL_AFTER_ALIGN, ATOL_AFTER_ALIGN, atol_after_align   # noqa: E402 (one home: tests/align_bounds.py)
ALIGN_SEEN = {}                                # label -> (largest absolute, largest relative difference seen)
ALIGN_PENDING = {}                             # the same, but only since the last `align_report` (what the test compared)


def _note_align(label, d, scale):
    """Record the differences `d` (absolute, an array or a number) of numbers of magnitude `scale` (the larger of the
    two values of each pair) under `label`.  The relative figure is taken among the numbers larger than
    ATOL_AFTER_ALIGN only: a component that is zero but for rounding has a relative difference of order one and
    says nothing."""
    d = np.atleast_1d(np.asarray(d, dtype=float))
    scale = np.atleast_1d(np.asarray(scale, dtype=float))
    if not d.size:
        return
    big = scale > ATOL_AFTER_ALIGN
    ab = float(np.max(d))
    with np.errstate(invalid="ignore", divide="ignore"):
        rel = float(np.max(d[big] / scale[big])) if big.any() else 0.0
    for store in (ALIGN_SEEN, ALIGN_PENDING):
        old = store.get(label, (0.0, 0.0))
        store[label] = (max(old[0], ab), max(old[1], rel))


def align_report(script=None):
    """A text for a test's printout: what the calling test compared under the after-alignment rule, that is the
    labels recorded since the last call of this function (those of one template when `script` is given; the report
    consumes them, so the next test does not repeat this one's figure): the largest relative difference among the
    numbers larger than ATOL_AFTER_ALIGN with its label, and the largest absolute difference with its label."""
    take = [k for k in ALIGN_PENDING if script is None or k.startswith(script + " ")]
    seen = {k: ALIGN_PENDING.pop(k) for k in take}
    if not seen:
        return "after-alignment rule: nothing compared by this test"
    lr = max(seen, key=lambda k: seen[k][1])
    la = max(seen, key=lambda k: seen[k][0])
    return ("after-alignment rule (rtol %g, atol %g), this test: largest relative difference %.3g (%s, among numbers "
            "above %g), largest absolute %.3g (%s)"
            % (RTOL_AFTER_ALIGN, ATOL_AFTER_ALIGN, seen[lr][1], lr, ATOL_AFTER_ALIGN, seen[la][0], la))


# Fields of what `optimize` and `optimize_freeform` return that pass, in MATLAB, through an arccosine or a 3-term
# product in its BLAS (`chief_at_detector_`: `acos(u.'*U)`, `1/(2*tan(th))`): they agree to rounding only, even on
# the strict machine.  Measured 2026-12-26 on four templates: 1.1e-19 on 6.9e-4 deg, 8.9e-16 on 5.69 deg, 1.8e-15
# on a focal ratio of 8.0 (one unit in the last place).  Slices S6 and S7 ruled the two angles the same way.
SOLVE_ROUNDING_FIELDS = ("chief_turn_deg", "chief_off_normal_deg", "fnum_before", "fnum_after")


def solve_rounding(*names):
    """The dotted paths of SOLVE_ROUNDING_FIELDS for the solve results named (`"resf"` -> `"resf.chief_turn_deg"`,
    ...), to be added to a test's `rounding` list."""
    return tuple("%s.%s" % (n, f) for n in names for f in SOLVE_ROUNDING_FIELDS)



# T8 (the lead's ruling, 2026-12-27).  What may be held to rounding is a number made by a least-squares FIT over the
# rays or samples of a wavefront (MATLAB's backslash of a tall matrix, `pinv`: not reproduced to the last bit, see
# ref/mlab/README.md) and the angles already ruled (an arccosine).  Each test lists, for its template, every `ws` name
# of that kind, with a comment naming the call that makes it.  These are the fields of the three families, to be
# spelled out per variable by the helpers below:
#   wfe_field_diag after a fit:        FIT_FIELDS (the `rms_raw` and `pv_raw` fields have no fit: not here)
#   pupil_quality, fit coefficients:   PUPIL_FIT_FIELDS
#   aoi_report, an arccosine:          AOI_ANGLE_FIELDS
FIT_FIELDS = ("rms_tilt", "rms_focus", "rms_astig", "pv_tilt", "pv_focus", "pv_astig", "z4", "z56")
PUPIL_FIT_FIELDS = ("zern", "defocus", "astig", "coma", "spherical", "tilt", "fit_resid")
AOI_ANGLE_FIELDS = ("aoi_chief_deg", "aoi_min_deg", "aoi_max_deg", "aoi_spread_deg")


def _paths(names, fields):
    return tuple("%s.%s" % (n, f) for n in names for f in fields)


def fit_fields(*names):
    """The dotted paths of FIT_FIELDS of the `wfe_field_diag` results `names` (`"d0"` -> `"d0.rms_tilt"`, ...)."""
    return _paths(names, FIT_FIELDS)


def pupil_fit_fields(*names):
    """The dotted paths of PUPIL_FIT_FIELDS of the `pupil_quality` results `names`."""
    return _paths(names, PUPIL_FIT_FIELDS)


def aoi_angle_fields(*names):
    """The dotted paths of AOI_ANGLE_FIELDS of the `aoi_report` results `names` (a struct array: every element)."""
    return _paths(names, AOI_ANGLE_FIELDS)


def _present_bound(a, b, label, mode, kind):
    """The absolute bound `_leaf_present` applies to these numbers (for the measurement file)."""
    fin = np.isfinite(b)
    scale = float(np.max(np.abs(b[fin]))) if fin.any() else 0.0
    if mode == "align":
        return atol_after_align(label, kind) + RTOL_AFTER_ALIGN * scale
    if d5_cases.strict():
        return ATOL_ROUND + RTOL_ROUND * scale if mode == "round" else 0.0
    if mode == "solved":
        return d5_cases.RTOL_SOLVE_LOOSE * scale + d5_cases.ATOL_SOLVE_LOOSE.get(label.rsplit(".", 1)[-1],
                                                                              d5_cases.ATOL_SOLVE_LOOSE_OTHER)
    return float(d5_cases.near.atol)


def _leaf(a, b, label, mode, kind=None):
    """Numbers: exact on a strict machine (mode 'round': to RTOL_ROUND / ATOL_ROUND there); else `mode`
    'solved' (solve_near) or 'near' and 'round' (near, 1e-11).  Three more things (B38b): with PYDESIGN_MEASURE set,
    the comparison is written to the measurement file and does not fail for the numbers' size (the shapes, the NaN
    places and the infinities still must agree); on another machine, for a template in tests/machine_spread.py, a
    number that fails the rule above passes within the machine spread; and a wavefront number (kind `wfe` or `pv`)
    may not be much worse than MATLAB's (rule 3 of machine_spread.py: the other machine's design is as good)."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.size == 1 and b.size == 1:
        a, b = a.reshape(()), b.reshape(())
    if a.shape != b.shape:
        raise AssertionError("%s: shape %s vs %s" % (label, a.shape, b.shape))
    if d5_cases.measuring():
        within, why, _worse = d5_cases.spread_check(a, b, label, float("inf"), kind)
        if not within:
            raise AssertionError(why)
        d5_cases.measure(label, a, b, kind=kind, bound=_present_bound(a, b, label, mode, kind))
        return
    s = d5_cases.spread()
    if s is None:
        _leaf_present(a, b, label, mode, kind)
        return
    within, why, worse = d5_cases.spread_check(a, b, label, s, kind)
    try:
        _leaf_present(a, b, label, mode, kind)
    except AssertionError as e0:
        if not within:
            raise AssertionError("%s\n  (and over the machine spread %g: %s)" % (e0, s, why)) from None
    if worse:
        raise AssertionError(worse)


def _leaf_present(a, b, label, mode, kind=None):
    """`_leaf` without the measurement and the spread: `a` and `b` are float arrays of one shape."""
    if mode == "align":                         # tests/align_bounds.py
        if (np.isnan(a) != np.isnan(b)).any():
            raise AssertionError("%s: NaN in one and not the other: python %r vs matlab %r" % (label, a, b))
        inf = np.isinf(a) | np.isinf(b)
        if (inf & (a != b)).any():
            raise AssertionError("%s: python %r vs matlab %r (an infinity against another value)" % (label, a, b))
        fin = np.isfinite(a) & np.isfinite(b)
        af, bf = np.where(fin, a, 0.0), np.where(fin, b, 0.0)
        d = np.abs(af - bf)
        scale = np.maximum(np.abs(af), np.abs(bf))
        lim = atol_after_align(label, kind) + RTOL_AFTER_ALIGN * scale
        _note_align(label, d, scale)
        if (d > lim).any():
            k = np.unravel_index(np.argmax(d - lim), d.shape) if d.ndim else ()
            raise AssertionError("%s: python %r vs matlab %r (difference %r, over the after-alignment limit %r)"
                                 % (label, a[k], b[k], d[k], lim[k]))
        return
    if d5_cases.strict() and mode == "round":
        if (np.isnan(a) != np.isnan(b)).any():
            raise AssertionError("%s: NaN in one and not the other: python %r vs matlab %r" % (label, a, b))
        inf = np.isinf(a) | np.isinf(b)         # an infinity must meet the same infinity: no difference to take
        if (inf & (a != b)).any():
            k = np.unravel_index(np.argmax(inf & (a != b)), a.shape) if a.ndim else ()
            raise AssertionError("%s: python %r vs matlab %r (an infinity against another value)" % (label, a[k], b[k]))
        fin = np.isfinite(a) & np.isfinite(b)   # the difference and the limit over the finite pairs only
        af, bf = np.where(fin, a, 0.0), np.where(fin, b, 0.0)
        d = np.abs(af - bf)
        lim = ATOL_ROUND + RTOL_ROUND * np.abs(bf)
        if d.size:
            ROUND_SEEN[label] = float(np.max(d))
        if (d > lim).any():
            k = np.unravel_index(np.argmax(d - lim), d.shape) if d.ndim else ()
            raise AssertionError("%s: python %r vs matlab %r (difference %r, over the rounding limit %r)"
                                 % (label, a[k], b[k], d[k], lim[k]))
        return
    if d5_cases.strict():
        if not np.array_equal(a, b, equal_nan=True):
            ok = ~(np.isnan(a) & np.isnan(b)) & ~(np.isinf(a) & (a == b))
            with np.errstate(invalid="ignore"):
                d = np.where(ok, np.abs(a - b), 0.0)
            d = np.where(np.isnan(d), np.inf, d)  # a NaN against a number
            k = np.unravel_index(np.argmax(d), d.shape) if d.ndim else ()
            raise AssertionError("%s: python %r vs matlab %r (difference %r)" % (label, a[k], b[k], d[k]))
        return
    if mode == "solved":
        d5_cases.solve_near(a, b, label)
    else:
        d5_cases.near(a, b, label)


def _listed(path, names):
    """`path` ('rep.foot_r') is named by an entry of `names`: the entry itself or a dotted prefix of it ('rep')."""
    return any(path == n or path.startswith(n + ".") for n in names)


def _kind(v):
    """'b' for a bool (Python's or numpy's, scalar or array), else numpy's dtype kind of the value."""
    if isinstance(v, (bool, np.bool_)):
        return "b"
    return np.asarray(v).dtype.kind                # a numpy bool array is 'b' too


def _same_class(a, b, label):
    """A bool (Python's or numpy's, scalar or array) meets a MATLAB logical, and nothing else does.  The record is
    read with MATLAB's own classes (`load_ws`), so MATLAB's side `b` is a bool exactly when the variable was a
    logical; a number of either side (int or float, whole-valued or not) meets a number."""
    ka, kb = _kind(a), _kind(b)
    assert (ka == "b") == (kb == "b"), "%s: python holds %r (%s), MATLAB %r (%s): a logical against a number" % (
        label, a, np.asarray(a).dtype, b, np.asarray(b).dtype)


def _walk_each(a, b, label, mode, ctx, path, ipath=None):
    """`_walk` of one part of a struct or struct array: a disagreement is kept in ctx['errs'] (with the label and
    both values) and the walk goes on, so that one variable reports every differing leaf, not the first."""
    try:
        _walk(a, b, label, mode, ctx, path, ipath)
    except AssertionError as e:
        ctx["errs"].append(str(e))


def _is_exact(path, ipath, exact, hit=None):
    """`path` (dotted names, no indices) or `ipath` (with the index of each struct-array element, `rep[2].foot_r`) is
    named by an entry of `exact`: an entry without a bracket meets the field of every element, one with a bracket
    only that element's.  The entries that named something are added to the set `hit`."""
    for e in exact:
        if "[" in e:
            if ipath is not None and (ipath == e or ipath.startswith(e + ".") or ipath.startswith(e + "[")):
                if hit is not None:
                    hit.add(e)
                return True
        elif path is not None and (path == e or path.startswith(e + ".")):
            if hit is not None:
                hit.add(e)
            return True
    return False


def _skip_path_record(path):
    """A search's path is not compared (B38b, rule 4 of machine_spread.py): on another machine, for a template in the
    table, the leaves `n_iter` and `stop` and the variable `hist`; in the measurement mode a `hist` (its length is the
    path's), while `n_iter` and `stop` are measured."""
    if d5_cases.measuring():
        return any(p in machine_spread.PATH_VARIABLES for p in str(path).split("."))
    return d5_cases.spread() is not None and d5_cases.is_path_record(path)


def _walk(a, b, label, mode, ctx, path=None, ipath=None):
    """One value of the python ws against MATLAB's: structs field by field, struct arrays elementwise.  `path`
    (the dotted names, no indices) picks the mode of a number from ctx's `solved`, `rounding` lists.  Where the
    walk goes into a struct or a struct array, every differing leaf is collected into ctx['errs'] (see
    `_walk_each`); the caller raises once."""
    if path is not None:                           # note which entries of `exact` name something (a text field too)
        _is_exact(path, ipath, ctx.get("exact", ()), ctx.get("exact_hit"))
    if path is not None and _skip_path_record(path):
        return
    if _is_empty_struct(b):                        # MATLAB's empty struct equals an empty list, dict or None
        assert _empty(a), "%s: python %r, MATLAB an empty struct" % (label, a)
        return
    if _is_struct(b) and isinstance(a, (list, tuple)) and len(a) == 1 and isinstance(a[0], dict):
        a = a[0]                                   # a struct array of one element: squeeze_me gave a single struct
    if _is_telescope(b):
        spec_a = a.spec if hasattr(a, "spec") else a["spec"]
        spec_b = specio.spec_from_matlab(b.spec)
        near_paths = list(d5_cases.engine_paths(spec_a)) + list(d5_cases._ap_paths(spec_a, spec_b))
        if path is not None and _listed(path, ctx.get("after_align", ())) \
                and not _is_exact(path, ipath, ctx.get("exact", ()), ctx.get("exact_hit")):
            near_paths = align_spec_paths(spec_a) + near_paths
        d5_cases.spec_equal_solved(spec_a, spec_b, near_paths, ctx.get("solve_paths", ()), label)
        return
    if _is_struct(b):
        keys = list(b._fieldnames)
        assert isinstance(a, dict), "%s: python holds %s, MATLAB a struct" % (label, type(a).__name__)
        miss = [k for k in keys if k not in a]
        extra = [k for k in a if k not in keys]
        assert not miss and not extra, "%s: fields missing in python %s, extra in python %s" % (label, miss, extra)
        for k in keys:
            _walk_each(a[k], getattr(b, k), label + "." + k, mode, ctx, None if path is None else path + "." + k,
                       None if ipath is None else ipath + "." + k)
        return
    if isinstance(b, np.ndarray) and b.dtype == object:
        assert isinstance(a, (list, tuple)) or (isinstance(a, np.ndarray) and a.dtype == object), \
            "%s: python holds %s, MATLAB a struct array" % (label, type(a).__name__)
        assert len(a) == b.size, "%s: %d elements vs %d" % (label, len(a), b.size)
        for i, (x, y) in enumerate(zip(a, b.reshape(-1))):
            _walk_each(x, y, "%s[%d]" % (label, i), mode, ctx, path, None if ipath is None else "%s[%d]" % (ipath, i))
        return
    if _empty(b):
        assert _empty(a), "%s: python %r, MATLAB empty" % (label, a)
        return
    if isinstance(b, str):
        if ctx.get("here") and isinstance(a, str):
            a = a.replace(ctx["here"], "<HERE>")
        if isinstance(a, str) and a != b:
            if d5_cases.measuring():
                d5_cases.measure_text(label, a, b)              # written; then judged as outside the mode
            # printed text (a report's `text` field) at the machine spread: the words, not the numbers.  Every other
            # string leaf (a name, a family, a stop reason that is no path record) stays exact.
            if d5_cases.spread() is not None and label.rsplit(".", 1)[-1] == "text":
                d5_cases.masked_lines_equal(a.split("\n"), b.split("\n"), label)
                return
        assert isinstance(a, str) and a == b, "%s: python %r vs matlab %r" % (label, a, b)
        return
    assert not _empty(a) and not isinstance(a, (str, dict)), "%s: python %r, MATLAB %r" % (label, a, b)
    _same_class(a, b, label)
    if path is not None:
        mode = "solved" if _listed(path, ctx.get("solved", ())) else "near"
        if d5_cases.strict() and _listed(path, ctx.get("rounding", ())):
            mode = "round"
        if _listed(path, ctx.get("after_align", ())) \
                and not _is_exact(path, ipath, ctx.get("exact", ()), ctx.get("exact_hit")):
            mode = "align"
    kind = None
    if mode == "align" and path is not None:
        for name, k in (ctx.get("align_kind") or {}).items():
            if path == name or path.startswith(name + "."):
                kind = k
    _leaf(a, b, label, mode, kind)


def _ws_same(py_ws, ref_ws, label, *, skip=(), solved=(), near=(), solve_paths=(), rounding=(), extra=(), here=None,
            after_align=(), exact=(), align_kind=None):
    """Every variable of MATLAB's `REF.ws` (a struct) not in `skip` is in `py_ws` and equal: exactly on a strict
    machine, but the names in `rounding`, which are held to RTOL_ROUND / ATOL_ROUND there (see above: say in the
    test which method made each); elsewhere the names in `solved` (numbers an optimizer made) by
    `d5_cases.solve_near`, all others (the names in `near` and `rounding` too) by `d5_cases.near`.  An entry of
    `solved` or `rounding` is a whole variable (`"scan"`) or a dotted path to a field (`"sb.wfe"`; for a struct
    array the field of every element).  A name of `py_ws` that MATLAB's record lacks is flagged, unless it is in
    `extra`.  A `Telescope` (the object, or `{'class', 'spec'}`) against MATLAB's struct goes through
    `d5_cases.spec_equal_solved`, `solve_paths` being the spec keys (tuples) that a solve made.  A struct array
    of one element (a list of one dict) meets MATLAB's single struct; MATLAB's empty struct (the one field
    `xx_empty_struct`) meets an empty list, dict or None.  A bool meets a MATLAB logical and
    nothing else.  `here`, the template's out folder: it is replaced by `<HERE>` in Python's texts (MATLAB's
    record writes it so).  `after_align`: names or dotted paths of what is measured DOWNSTREAM of
    `align_focal_plane` (see RTOL_AFTER_ALIGN): held to the bounds of tests/align_bounds.py (for a
    `Telescope`, the detector's element and every element after it, and the spec's `pupil`, to ATOL_AFTER_ALIGN; see
    `align_spec_paths`).  `align_kind`: `{name: kind}` for an `after_align` variable whose name does not say what
    it is (`{"pj": "pv"}`; the kinds of `align_bounds.KINDS`).  `exact`: dotted paths INSIDE an `after_align` variable (`"fa.fields"`) that the
    detector's place does not enter (inputs, grids, field lists, counts, the rows of mirrors before the detector):
    they stay exact (as a variable that is not listed).  An entry without a bracket names the field of every element
    of a struct array (`"rep.name"`); one with a bracket names one element's field only (`"rep[0].foot_r"`: the
    first mirror's row).  Every differing leaf of a variable is listed, with both
    values, in the one error that is raised.  Each name in `skip` must be said by the caller (a folder name, a figure handle...)."""
    bad = []                                   # every disagreement is listed, not only the first
    ctx = {"solve_paths": solve_paths, "solved": tuple(solved), "rounding": tuple(rounding), "here": here,
           "after_align": tuple(after_align), "exact": tuple(exact), "errs": [], "exact_hit": set(),
           "align_kind": dict(align_kind or {})}
    for name in py_ws:
        if name not in ref_ws._fieldnames and name not in extra:
            bad.append("%s: the variable %r is in python's ws and not in MATLAB's record" % (label, name))
    for name in ref_ws._fieldnames:
        if name in skip:
            continue
        if name not in py_ws:
            bad.append("%s: the variable %r is not in python's ws" % (label, name))
            continue
        ctx["errs"] = []
        try:
            _walk(py_ws[name], getattr(ref_ws, name), "%s.%s" % (label, name), "near", ctx, name, name)
        except AssertionError as e:
            ctx["errs"].append(str(e))
        bad += ctx["errs"]
    # an entry of `exact` (or of `align_kind`) that names nothing in a variable that WAS compared is a stale name
    walked = [n for n in ref_ws._fieldnames if n not in skip and n in py_ws]
    for e in ctx["exact"]:
        top = re.split(r"[.\[]", e)[0]
        if top in walked and _listed(top, ctx["after_align"]) and e not in ctx["exact_hit"]:
            bad.append("%s: the entry %r of `exact` names no field of %r" % (label, e, top))
    for name in ctx["align_kind"]:
        top = name.split(".")[0]
        if top in walked and not _listed(name, ctx["after_align"]) and not _listed(top, ctx["after_align"]):
            bad.append("%s: `align_kind` names %r, which is not held to the after-alignment bound" % (label, name))
    if bad:
        raise AssertionError("%d difference(s):\n" % len(bad) + "\n".join(bad))


def align_first_elt(spec):
    """The (0-based) index of the detector in a Python spec: the first element after the mirrors that is not a fold
    or a mirror, i.e. the first whose kind is not `Reflector`/`Fold`-like; found as the first element named `FP...`
    or of kind `Return`.  Raises AssertionError when there is none."""
    for i, el in enumerate(spec["elt"]):
        if str(el.get("name", "")).startswith("FP") or str(el.get("kind", "")) == "Return":
            return i
    raise AssertionError("the spec has no detector element")


def _numeric_leaves(v, path):
    """`(path, value)` of every number or number array under `v` (a dict or list), path as a tuple of keys."""
    out = []
    if isinstance(v, dict):
        for k, x in v.items():
            out += _numeric_leaves(x, path + (k,))
    elif isinstance(v, (list, tuple)) and v and all(isinstance(x, (dict, list, tuple)) for x in v):
        for k, x in enumerate(v):
            out += _numeric_leaves(x, path + (k,))
    elif isinstance(v, (bool, np.bool_, str)) or v is None:
        pass
    else:
        try:
            a = np.asarray(v, dtype=float)
        except (TypeError, ValueError):
            return out
        if a.size and np.isfinite(a).all():
            out.append((path, v))
    return out


def align_spec_paths(spec):
    """`[(path, ATOL_AFTER_ALIGN)]` for the numbers of a Python spec that follow from `align_focal_plane`: those of
    the detector's element (found by `align_first_elt`) and of every element after it, and of the spec's `pupil`."""
    out = []
    first = align_first_elt(spec)
    for i in range(first, len(spec["elt"])):
        out += [(p, ATOL_AFTER_ALIGN) for p, _v in _numeric_leaves(spec["elt"][i], ("elt", i))]
    if isinstance(spec.get("pupil"), dict):
        out += [(p, ATOL_AFTER_ALIGN) for p, _v in _numeric_leaves(spec["pupil"], ("pupil",))]
    return out


def _same_layout(x, y):
    """Two printed lines of one layout: the same length, the same text outside their numbers, and each number in the
    same columns.  The one exception is the pair `-0.000` / `0.000` (any count of zeros, both zero): the sign takes
    the blank the other number is padded with, so the signed one starts one column earlier and the other line holds
    a blank there."""
    if len(x) != len(y):
        return False
    num = d5_cases._NUM
    mx, my = list(num.finditer(x)), list(num.finditer(y))
    if len(mx) != len(my):
        return False
    spans = []
    for a, b in zip(mx, my):
        if a.span() == b.span():
            spans.append(a.span())
            continue
        if a.end() != b.end() or abs(a.start() - b.start()) != 1:
            return False
        signed, plain, ps, pl = (a, b, x, y) if a.start() < b.start() else (b, a, y, x)
        if not (signed.group().startswith("-") and float(signed.group()) == 0.0 and float(plain.group()) == 0.0
                and not plain.group().startswith("-")):
            return False
        if pl[signed.start()] != " ":              # (the blank the plain number is padded with)
            return False
        spans.append((signed.start(), signed.end()))
    ox, oy = x, y
    for lo, hi in reversed(spans):
        ox, oy = ox[:lo] + "#" + ox[hi:], oy[:lo] + "#" + oy[hi:]
    return ox == oy


def _text_same_after_align(py_lines, ref_lines, label, exact=()):
    """`_text_same_after_align_present`, and (B38b) the measurement mode, and on another machine, for a template in
    tests/machine_spread.py, the words and the count of numbers where the present rule fails."""
    if d5_cases.measuring():
        d5_cases.measure_lines(py_lines, ref_lines, label)      # written; then judged as outside the mode
    try:
        _text_same_after_align_present(py_lines, ref_lines, label, exact)
    except AssertionError:
        if d5_cases.spread() is None:
            raise
        d5_cases.masked_lines_equal(py_lines, ref_lines, label)


def _text_same_after_align_present(py_lines, ref_lines, label, exact=()):
    """The lines of a text printed downstream of `align_focal_plane` (see RTOL_AFTER_ALIGN): the same number of
    lines, the words of each line equal, and each number within ATOL_AFTER_ALIGN + RTOL_AFTER_ALIGN x the larger
    magnitude of the two (tests/align_bounds.py).  A line that differs must be of the same layout (`_same_layout`: the same
    length, the same text outside its numbers, each number in the same columns; a `-0.000` against a `0.000` takes
    the one blank).  A line of MATLAB's
    text that starts with one of the `exact` prefixes does not depend on the detector (say in the test which call
    makes the others depend on it): it must be equal.  The largest relative difference seen is kept in ALIGN_SEEN
    under `label`."""
    assert len(py_lines) == len(ref_lines), "%s: %d lines vs %d" % (label, len(py_lines), len(ref_lines))
    num = d5_cases._NUM
    for i, (x, y) in enumerate(zip(py_lines, ref_lines)):
        if x == y:
            continue
        bad = "%s: line %d\n  python: %r\n  matlab: %r" % (label, i + 1, x, y)
        assert not any(y.startswith(p) for p in exact), bad + "\n  (this line does not depend on the detector)"
        assert _same_layout(x, y), bad + "\n  (the text outside the numbers or the columns of a number differ)"
        for p, q in zip(num.findall(x), num.findall(y)):
            fp, fq = float(p), float(q)
            scale = max(abs(fp), abs(fq))
            d = abs(fp - fq)
            _note_align(label, d, scale)
            assert d <= ATOL_AFTER_ALIGN + RTOL_AFTER_ALIGN * scale, bad


def _keeping_seen_only_on_success(fn):
    """`fn` with the largest differences it records (ROUND_SEEN, ALIGN_SEEN) kept only when it returns: a value seen
    inside a comparison that failed is not printed as accepted."""
    import functools as _ft

    @_ft.wraps(fn)
    def wrapper(*a, **k):
        snap = (dict(ROUND_SEEN), dict(ALIGN_SEEN), dict(ALIGN_PENDING))
        try:
            return fn(*a, **k)
        except BaseException:
            ROUND_SEEN.clear()
            ROUND_SEEN.update(snap[0])
            ALIGN_SEEN.clear()
            ALIGN_SEEN.update(snap[1])
            ALIGN_PENDING.clear()
            ALIGN_PENDING.update(snap[2])
            raise
    return wrapper


ws_same = _keeping_seen_only_on_success(_ws_same)
text_same_after_align = _keeping_seen_only_on_success(_text_same_after_align)


def round_seen(script):
    """The numbers held to rounding that differed from MATLAB's in the comparisons of ONE template (labels that
    start with `script` and a blank), for the test's printout: `{label: largest difference}`."""
    return {k: v for k, v in ROUND_SEEN.items() if v > 0 and k.startswith(script + " ")}


# --- the deck ---------------------------------------------------------------------------------------------------
def deck_same(py_path, ref_path, label, solved_elts=(), near_elts=None):
    """Two deck files: equal bytes on a strict machine; elsewhere `d5_cases.deck_equal_solved` with `solved_elts`
    (iElt numbers whose solved lines are compared by `solve_near`) and `near_elts` ({iElt: atol}, engine
    numbers)."""
    with open(py_path, "rb") as fh:
        a = fh.read()
    with open(ref_path, "rb") as fh:
        b = fh.read()
    if a == b:
        return
    if d5_cases.measuring():
        d5_cases.deck_walk(a.decode("utf-8"), b.decode("utf-8"), label)
        return
    if d5_cases.strict() and not near_elts:        # with `near_elts` the rows named there are compared by their numbers
        la, lb = a.decode("utf-8").split("\n"), b.decode("utf-8").split("\n")
        for i in range(max(len(la), len(lb))):
            x = la[i] if i < len(la) else "<no line>"
            y = lb[i] if i < len(lb) else "<no line>"
            if x != y:
                raise AssertionError("%s: deck line %d differs (%d lines vs %d)\n  python: %r\n  matlab: %r"
                                     % (label, i + 1, len(la), len(lb), x, y))
        raise AssertionError("%s: the decks differ in bytes (line ends?)" % label)
    d5_cases.deck_equal_solved(a.decode("utf-8"), b.decode("utf-8"), dict(near_elts or {}), set(solved_elts), label)


def deck_same_after_align(py_path, ref_path, label, detector_elts):
    """`_deck_same_after_align_present`, and (B38b) the measurement mode, and on another machine, for a template in
    tests/machine_spread.py, the machine spread (`d5_cases.deck_walk`) where the present rule fails."""
    if d5_cases.measuring() or d5_cases.spread() is not None:
        with open(py_path, "rb") as fh:
            a = fh.read().decode("utf-8")
        with open(ref_path, "rb") as fh:
            b = fh.read().decode("utf-8")
        if d5_cases.measuring():
            d5_cases.deck_walk(a, b, label)
            return
        try:
            _deck_same_after_align_present(py_path, ref_path, label, detector_elts)
        except AssertionError:
            d5_cases.deck_walk(a, b, label, d5_cases.spread())
        return
    _deck_same_after_align_present(py_path, ref_path, label, detector_elts)


def _deck_same_after_align_present(py_path, ref_path, label, detector_elts):
    """Two deck files, the second MATLAB's: a line equal, or a line of an element in `detector_elts` (the iElt
    numbers `align_focal_plane` placed and what is measured from it) whose words are equal and whose numbers are
    within the after-alignment bound (any key of the element, an aperture vector too).  Every other differing line
    is an error: the mirrors are compared exactly.  The largest relative difference seen is kept in ALIGN_SEEN."""
    with open(py_path, "rb") as fh:
        a = fh.read().decode("utf-8").split("\n")
    with open(ref_path, "rb") as fh:
        b = fh.read().decode("utf-8").split("\n")
    assert len(a) == len(b), "%s: deck has %d lines, MATLAB's %d" % (label, len(a), len(b))
    num = d5_cases._NUM
    cur = None
    for i, (x, y) in enumerate(zip(a, b)):
        if y.strip().startswith("iElt="):
            cur = int(y.strip().split("=")[1])
        if x == y:
            continue
        bad = "%s: deck line %d (element %s)\n  python: %r\n  matlab: %r" % (label, i + 1, cur, x, y)
        assert cur in detector_elts, bad + "\n  (this element does not depend on the detector)"
        assert num.sub("#", x).split() == num.sub("#", y).split(), bad
        for p, q in zip(num.findall(x), num.findall(y)):
            fp, fq = float(p), float(q)
            scale = max(abs(fp), abs(fq))
            d = abs(fp - fq)
            _note_align(label, d, scale)
            assert d <= ATOL_AFTER_ALIGN + RTOL_AFTER_ALIGN * scale, bad


deck_same_after_align = _keeping_seen_only_on_success(deck_same_after_align)


# --- warnings (SPEC_D5_T rule 6) ---------------------------------------------------------------------------------
def matlab_warning_messages(text):
    """The message of each MATLAB warning block of a text that is not a graphics warning, one string each with the
    line breaks and runs of blanks made single blanks (the text after `[Warning: ` up to the closing `]`)."""
    t = text.replace("\x08", "")
    out, lines, i = [], t.split("\n"), 0
    while i < len(lines):
        if lines[i].startswith("[Warning:"):
            msg = [lines[i][len("[Warning:"):]]
            while not msg[-1].rstrip().endswith("]") and i + 1 < len(lines):
                i += 1
                msg.append(lines[i])
            m = " ".join(" ".join(msg).split())
            if m.endswith("]"):
                m = m[:-1].rstrip()
            if "Graphics acceleration" not in m:
                out.append(m)
        i += 1
    return out


def warnings_same(py_warns, ref_text, label):
    """The library's warnings of the Python run equal MATLAB's (graphics warnings dropped), message by message,
    each WHOLE message (not its first line), line breaks and blank runs ignored, in order."""
    a = [" ".join(w.split()) for w in py_warns]
    b = matlab_warning_messages(ref_text)
    if d5_cases.measuring():
        if a != b:
            d5_cases.measure_text(label, " || ".join(a), " || ".join(b))      # written; then judged as outside
    if d5_cases.spread() is not None:              # a path that differs raises other warnings (rule 4): not compared
        return
    assert a == b, "%s: warnings differ\n  python: %r\n  matlab: %r" % (label, a, b)


# --- what the tests of single templates share (they were the part files d5t_common_t2 ... t5) -----------------------
def template_path_in(folder, script):
    """The Python template `templates/10_telescopes/FOLDER/SCRIPT.py` (a folder that holds several scripts)."""
    return os.path.join(TEMPLATES, folder, script + ".py")


def figures_exist(script, out_dir):
    """The pictures MATLAB's record of `script` holds (the `.png` names in `ref/d5/templates/SCRIPT/`) exist in the
    folder `out_dir` of a Python run with `figures=True`, and none is empty.  Returns the names (at least one: a
    script whose record has no picture is not asked here)."""
    names = sorted(f for f in os.listdir(ref_dir(script)) if f.lower().endswith(".png"))
    assert names, "MATLAB's record of %s holds no picture" % script
    for f in names:
        p = os.path.join(out_dir, f)
        assert os.path.isfile(p) and os.path.getsize(p) > 0, "the picture %s is not in the Python run's folder" % f
    return names


def drop_between(lines, first, last):
    """`lines` without the block from the first line for which `first(line)` is true through the next line for
    which `last(line)` is true (both ends included).  Each must be found: a block that is not there is an error."""
    i = next((k for k, x in enumerate(lines) if first(x)), None)
    assert i is not None, "the first line of the block is not in the text"
    j = next((k for k in range(i, len(lines)) if last(lines[k])), None)
    assert j is not None, "the last line of the block is not in the text"
    return lines[:i] + lines[j + 1:]


def squeeze_like_loadmat(v):
    """A copy of a python `ws` (or one value of it) in which every array is squeezed as `scipy.io.loadmat(...,
    squeeze_me=True)` squeezes MATLAB's: a 1 x n or n x 1 matrix is a vector, a 1 x 1 a scalar.  MATLAB's record
    has lost that information, so the comparison must lose it on both sides.  A `Telescope` stand-in
    (`{'class', 'spec'}`) is left as it is: it is compared through `specio`."""
    if isinstance(v, dict):
        if v.get("class") == "Telescope" and "spec" in v:
            return v
        return {k: squeeze_like_loadmat(x) for k, x in v.items()}
    if isinstance(v, list):
        if len(v) == 1 and isinstance(v[0], str):
            return v[0]                              # a cellstr of one text is that text in the squeezed record
        return [squeeze_like_loadmat(x) for x in v]
    if isinstance(v, np.ndarray) and v.ndim >= 2 and v.dtype != object:
        return np.squeeze(v)
    return v


class _Rec(object):
    """A made-up MATLAB struct: `_fieldnames` and the fields, as `ws_same` wants its `ref_ws`."""
    def __init__(self, d):
        self._fieldnames = list(d)
        for k, v in d.items():
            setattr(self, k, v)


def ws_same_subset(py_ws, ref_ws, names, label, **kw):
    """`ws_same(py_ws, ref_ws, label, **kw)` for the variables `names` only: every one of them must be in MATLAB's
    record.  A name that `py_ws` lacks is reported by `ws_same` as missing.  The other variables of `py_ws` are left
    out of the comparison."""
    missing = [n for n in names if n not in ref_ws._fieldnames]
    assert not missing, "%s: not in MATLAB's record: %s" % (label, missing)
    extras = [n for n in py_ws if n not in ref_ws._fieldnames and n not in kw.get("extra", ())]
    assert not extras, "%s: the variables %s are in python's ws and not in MATLAB's record" % (label, extras)
    ref = _Rec({n: getattr(ref_ws, n) for n in names})
    py = {n: py_ws[n] for n in names if n in py_ws}
    ws_same(py, ref, label, **kw)


def strip_figure_blocks(raw_text, blocks):
    """MATLAB's raw printed text without each of `blocks` (a message the template prints only when its figure
    succeeds, such as `"\\n[7] orthographic layout: <HERE>/sz_tma_layout.png\\n"`, the blank line before it
    included): each must occur exactly once.  A Python run with `figures=False` prints none of them."""
    t = raw_text
    for b in blocks:
        assert t.count(b) == 1, "the figure message %r occurs %d times in MATLAB's text" % (b, t.count(b))
        t = t.replace(b, "")
    return t


def drop_lines(lines, drop):
    """`lines` without the lines equal to one of `drop`; each must be there exactly once."""
    out = list(lines)
    for d in drop:
        assert out.count(d) == 1, "the line %r occurs %d times" % (d, out.count(d))
        out.remove(d)
    return out


def first_line_with(lines, text):
    """The index of the first line that holds `text` (AssertionError when there is none)."""
    for i, x in enumerate(lines):
        if text in x:
            return i
    raise AssertionError("no line holds %r" % text)


def deck_head_same(py_path, ref_path, marker, label, min_lines):
    """The decks' header and mirrors (the lines before `marker`) are equal: exactly where the engine is MATLAB's, as the
    tests held them (`a == b`); on another machine, for a template in tests/machine_spread.py, the structure exactly and
    the numbers within the machine spread (`d5_cases.deck_walk`); in the measurement mode the numbers are written."""
    a = deck_head(py_path, marker)
    b = deck_head(ref_path, marker)
    assert len(a) > min_lines, "the deck's header and mirrors are short: %d lines" % len(a)
    if a == b:
        return
    if d5_cases.measuring():
        d5_cases.deck_walk("\n".join(a), "\n".join(b), label)
        return
    s = d5_cases.spread()
    if s is not None:
        d5_cases.deck_walk("\n".join(a), "\n".join(b), label, s)
        return
    assert a == b, "the deck's header and mirrors differ"


def deck_head(path, marker):
    """The lines of a deck file before the first line equal to `marker` (e.g. `"             iElt=  4"`: the
    first element after the mirrors), as a list.  The marker must be in the file."""
    with open(path, "rb") as fh:
        lines = fh.read().decode("utf-8").split("\n")
    assert marker in lines, "the deck %s has no line %r" % (path, marker)
    return lines[:lines.index(marker)]


def spec_without(spec, n_elts, keys=("pupil",)):
    """A deep copy of a spec dict that keeps only its first `n_elts` elements and lacks the top-level `keys`
    (what the focal-plane alignment and the exit-pupil finder place)."""
    import copy
    s = copy.deepcopy(spec)
    s["elt"] = s["elt"][:n_elts]
    for k in keys:
        s.pop(k, None)
    return s


def file_lines(path):
    """The lines of a text file (trailing blanks stripped, a final empty line dropped)."""
    with open(path, "rb") as fh:
        lines = [x.rstrip() for x in fh.read().decode("utf-8").split("\n")]
    while lines and lines[-1] == "":
        lines.pop()
    return lines


def squeeze_paths(ws, paths, shape):
    """A copy of `ws` in which the arrays at the dotted `paths` ('d0.fields') are squeezed.  MATLAB's record is read
    with `squeeze_me`, which turns a 1 x N row (a single field `[0 0]` is 1 x 2) into a vector of N; Python holds
    the 1 x N array.  Each array must have exactly `shape` (an AssertionError otherwise, so that a wrong shape is not
    hidden); `ws_same` then compares the squeezed vector against the squeezed record."""
    out = dict(ws)
    for p in paths:
        parts = p.split(".")
        d = out
        for k in parts[:-1]:
            d[k] = dict(d[k])
            d = d[k]
        a = np.asarray(d[parts[-1]])
        assert a.shape == tuple(shape), "%s: shape %s, not %s" % (p, a.shape, tuple(shape))
        d[parts[-1]] = a.reshape(-1)
    return out


# --- the geometry file of the searches (pymacos.design.geometry is its one writer and reader) ---------------------------
def _same_value(a, b, label):
    """`a` (read back from the geometry file: float, bool, str, list, dict, array) equals `b` (the template's
    value: numpy array, numpy or Python number, bool, str, dict, list): exactly, NaN meeting NaN, and of the same
    TYPE: a number is not a bool is not a str, a bool array is not a float array, a 1-D array is not a 2-D one.
    The one thing MATLAB cannot tell apart is allowed: a scalar `a` meets a one-element 1-D `b`."""
    if isinstance(b, dict):
        assert isinstance(a, dict), "%s: %r (%s) vs a struct" % (label, a, type(a).__name__)
        assert list(a) == list(b), "%s: keys %r vs %r" % (label, list(a), list(b))
        for k in b:
            _same_value(a[k], b[k], label + "." + k)
        return
    if isinstance(b, str):
        assert isinstance(a, str) and a == b, "%s: %r (%s) vs %r (a str)" % (label, a, type(a).__name__, b)
        return
    if isinstance(b, (bool, np.bool_)):
        assert isinstance(a, (bool, np.bool_)) and bool(a) == bool(b), "%s: %r (%s) vs %r (a bool)" % (
            label, a, type(a).__name__, b)
        return
    if isinstance(b, (list, tuple)) and len(b) == 1 and isinstance(b[0], dict) and isinstance(a, dict):
        _same_value(a, b[0], label)                # a struct array of one is a struct to MATLAB
        return
    if isinstance(b, (list, tuple)) and any(isinstance(x, (dict, str)) for x in b):
        assert isinstance(a, list) and len(a) == len(b), "%s: length" % label
        for i, (x, y) in enumerate(zip(a, b)):
            _same_value(x, y, "%s[%d]" % (label, i))
        return
    assert not isinstance(a, (str, dict)), "%s: %r (%s) vs a number %r" % (label, a, type(a).__name__, b)
    assert (_kind(a) == "b") == (_kind(b) == "b"), "%s: %r (%s) vs %r (%s): a bool against a number" % (
        label, a, np.asarray(a).dtype, b, np.asarray(b).dtype)
    x = np.asarray(a, dtype=float)
    y = np.asarray(b, dtype=float)
    if x.ndim == 0 and y.ndim == 1 and y.size == 1:
        y = y.reshape(())                          # MATLAB cannot tell a one-element vector from a scalar
    assert x.shape == y.shape, "%s: shape %s vs %s" % (label, x.shape, y.shape)
    assert np.array_equal(x, y, equal_nan=True), "%s: %r vs %r" % (label, x, y)


def geometry_file_equals(path, chosen, hist=None):
    """The geometry file at `path`, read back with `pymacos.design.geometry.read_geometry`, equals `chosen` (and `hist`
    when given: a list of dicts), every number exactly.  Raises AssertionError naming the first field that
    differs."""
    from pymacos.design.geometry import read_geometry
    got = read_geometry(path)
    want = ["chosen"] + (["hist"] if hist is not None else [])
    assert list(got) == want, "the file holds %r, not %r" % (list(got), want)
    _same_value(got["chosen"], chosen, "chosen")
    if hist is not None:
        _same_value(got["hist"], list(hist), "hist")


def geometry_mat_as_ws(script, matname):
    """MATLAB's `.mat` the script saved (`ref/d5/templates/SCRIPT/MATNAME`, holding `chosen`), as an object with
    the field `chosen`, read as `load_ws` reads it (`squeeze_me`, structs as objects, `mat_dtype=True`: MATLAB's
    own classes, so a logical is a bool and a whole-valued double a float)."""
    d = scipy.io.loadmat(os.path.join(ref_dir(script), matname), squeeze_me=True, struct_as_record=False,
                         mat_dtype=True)
    return _Rec({"chosen": d["chosen"]})


# --- stand-ins, to run a template's branch without the engine (the tests of T3) --------------------------------------
def load_template(script_path):
    """The template file as a module in THIS process (not a child): for a test that replaces a name of the module
    (`Telescope`, `wf_waves`, `pupil_quality`...) with a stand-in and calls `main` directly.  A new module object
    each call."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("tmpl_inproc_%d" % next(_COUNTER), str(script_path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


_COUNTER = iter(range(1, 10 ** 9))


def load_template_with(script_path, replacements):
    """The template file as a module in THIS process, with its source text changed first: `replacements` is a list
    of `(old, new)` texts, each of which must occur exactly once.  For a test that shows a variable of `ws` comes
    from the code that makes it (change the code, see the variable change) where the template's own values would
    make a wrong `ws` look right."""
    import types
    with open(str(script_path), encoding="utf-8") as fh:
        src = fh.read()
    for old, new in replacements:
        assert src.count(old) == 1, "%r occurs %d times in %s" % (old, src.count(old), script_path)
        src = src.replace(old, new)
    mod = types.ModuleType("tmpl_mutated_%d" % next(_COUNTER))
    mod.__file__ = str(script_path)
    exec(compile(src, str(script_path), "exec"), mod.__dict__)
    return mod


def fake_telescope_with_alignment(**kw):
    """`fake_telescope(**kw)`, whose `align_focal_plane` answers the dict a template prints from."""
    base = fake_telescope(**kw)

    class Aligned(base):
        def align_focal_plane(self, *a, **k):
            base.log.append(("align_focal_plane", a, k))
            return {"tilt_deg": 0.5, "defocus_m": 1e-4, "fit_rms_m": 1e-6, "spot_rms_m": np.array([1e-7]),
                    "sag_m": np.array([0.0, 2e-6]),
                    "map": {"thx_arcmin": np.zeros((2, 2)), "thy_arcmin": np.zeros((2, 2)), "sag_m": np.zeros((2, 2))}}
    return Aligned


def fake_field_diag(t, F, **kw):
    """A stand-in for `wfe_field_diag`: the dict of per-field numbers a template prints from."""
    n = max(1, int(np.atleast_2d(F).shape[0]))
    return {"rms_raw": np.full(n, 0.02), "rms_tilt": np.full(n, 0.03), "rms_focus": np.full(n, 0.04),
            "rms_astig": np.full(n, 0.05)}


def fake_telescope(wfe=(1e-8,), opt_before=(2e-6, 1e-6, 1e-6), opt_after=(5e-8, 6e-8, 4e-8), names=("M1", "M2", "M3", "FP"),
                   clip_ok=True, raises=None, ff_after=None):
    """A class that stands in for `pymacos.design.telescope.Telescope` where a test needs a template's branch and no
    engine.  Every method is a no-op that records its call in `cls.log` (`(method, args, kwargs)`), except:
    `wavefront()` returns `(None, None, r)`, `r` taken from the sequence `wfe` call by call (the last value
    repeats; a NaN is a lost field); `optimize` and `optimize_freeform` return a dict with `wfe_before`,
    `wfe_after` (the two sequences; `optimize_freeform` returns `ff_after` where that is given), `fields_arcmin` and
    the chief-ray fields; `set_offaxis` returns 1.0;
    `check_clipping` a list of one dict per name of `names` (`ok` = `clip_ok`); `realize_apertures` a scan dict
    (`wfe`, `fields`); `add_pupil` fills `spec['pupil']`; `save` and `save_spec` write a file; a `view_*` method
    returns an object whose `savefig` writes a file.  `raises` maps a method name to an exception that the method
    raises instead of answering.  `spec` holds `elt` (a dict per name: `name`, `kind`, `Vpt`, `Kc`, `Kr`),
    `derived` and, after `add_pupil`, `pupil`."""
    raises = dict(raises or {})
    state = {"n_wfe": 0}

    class _Fig(object):
        def savefig(self, path, *a, **k):
            with open(path, "wb") as fh:
                fh.write(b"fakepng")

    class FakeTelescope(object):
        log = []

        def __init__(self, **kw):
            FakeTelescope.log.append(("__init__", (), kw))
            self.spec = {"elt": [{"name": n, "kind": "Reflector", "Vpt": [0.0, 0.0, float(i)], "Kc": -1.0 - i,
                                  "Kr": -float(i + 1)} for i, n in enumerate(names)],
                         "derived": {"EFL": 10.0, "fnum": 8.0}}

        def wavefront(self, **kw):
            FakeTelescope.log.append(("wavefront", (), kw))
            if "wavefront" in raises:
                raise raises["wavefront"]
            r = wfe[min(state["n_wfe"], len(wfe) - 1)]
            state["n_wfe"] += 1
            return None, None, r

        def _opt(self, name, kw):
            FakeTelescope.log.append((name, (), kw))
            if name in raises:
                raise raises[name]
            after = ff_after if (name == "optimize_freeform" and ff_after is not None) else opt_after
            return {"wfe_before": np.array(opt_before, dtype=float), "wfe_after": np.array(after, dtype=float),
                    "fields_arcmin": np.array([0.0, 1.0, 2.0][:len(after)]), "chief_turn_deg": 0.0,
                    "chief_off_normal_deg": 0.0, "fnum_before": 8.0, "fnum_after": 8.0}

        def optimize(self, *a, **kw):
            return self._opt("optimize", kw)

        def optimize_freeform(self, *a, **kw):
            return self._opt("optimize_freeform", kw)

        def set_offaxis(self, *a, **kw):
            FakeTelescope.log.append(("set_offaxis", a, kw))
            if "set_offaxis" in raises:
                raise raises["set_offaxis"]
            return 1.0

        def check_clipping(self, *a, **kw):
            FakeTelescope.log.append(("check_clipping", a, kw))
            if "check_clipping" in raises:
                raise raises["check_clipping"]
            return [{"name": n, "ok": bool(clip_ok), "obstructs": 0 if clip_ok else 1, "foot_r": 0.1,
                     "margin": 0.01, "clearance": 1.0} for n in names]

        def realize_apertures(self, *a, **kw):
            FakeTelescope.log.append(("realize_apertures", a, kw))
            if "realize_apertures" in raises:
                raise raises["realize_apertures"]
            n = len(opt_after)
            return {"wfe": np.array(opt_after, dtype=float), "fields": np.column_stack([np.zeros(n), np.arange(n, dtype=float)])}

        def add_pupil(self, *a, **kw):
            FakeTelescope.log.append(("add_pupil", a, kw))
            if "add_pupil" in raises:
                raise raises["add_pupil"]
            self.spec["pupil"] = {"ep_vpt": [0.0, 0.0, 2.0], "ep_radius": 0.1, "img_elt": 1, "ep_elt": 2, "fp_elt": 3}

        def save(self, path, *a, **kw):
            FakeTelescope.log.append(("save", (path,), kw))
            with open(path, "wb") as fh:
                fh.write(b"deck")

        save_spec = save

        def __getattr__(self, name):
            if name.startswith("_"):
                raise AttributeError(name)
            if name.startswith("view_"):
                def view(*a, **kw):
                    FakeTelescope.log.append((name, a, kw))
                    if name in raises:
                        raise raises[name]
                    return _Fig()
                return view

            def call(*a, **kw):
                FakeTelescope.log.append((name, a, kw))
                if name in raises:
                    raise raises[name]
                return None
            return call

    return FakeTelescope


# --- the fields of a solve's result that an optimizer made (T5: `solved` names fields, not whole results) ---------------
SOLVE_RESULT_FIELDS = ("n_iter", "wfe_after", "conics", "chief_shift_m", "chief_turn_deg", "chief_off_normal_deg",
                       "fnum_after", "plate_scale_change")


def solve_fields(*names):
    """The dotted paths of the fields of the solve results `names` (what `optimize` and `optimize_freeform` return)
    that an optimizer made, for a test's `solved` list: `solve_fields("r0")` -> `("r0.n_iter", "r0.wfe_after", ...)`.
    What the call was given (`wfe_before`, `fnum_before`, `fields_arcmin`, `modes`, `elts`) is not in it."""
    return tuple("%s.%s" % (n, f) for n in names for f in SOLVE_RESULT_FIELDS)
