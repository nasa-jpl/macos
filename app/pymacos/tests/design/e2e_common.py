"""Shared by the tests of the end-to-end example's stages (`templates/80_end_to_end/e2e/`).

The telescope templates' harness (`d5t_common`) is tied to `templates/10_telescopes` and to MATLAB's record in
`ref/d5/templates`.  These functions are the same for the stages of the end-to-end example: its templates and its
record (`ref/e2e/templates/STAGE/`, made by `ref/e2e/run_e2e_stage.sh` with the same recorder).  Nothing of
`d5t_common` is changed; what it does for any template path (`run_template`, `norm_text`, `ws_same`, `deck_same`...)
is used as it is.
"""
import functools
import os
import pickle
import subprocess
import sys
import tempfile
import time

import numpy as np
import scipy.io

import d5t_common as C
import where

E2E_TEMPLATES = os.path.join(where.TEMPLATES, "80_end_to_end", "e2e")
REF_E2E = os.path.join(where.REF, "e2e", "templates")


def template_path(script):
    """The Python stage `templates/80_end_to_end/e2e/SCRIPT.py` of this checkout."""
    return os.path.join(E2E_TEMPLATES, script + ".py")


def ref_dir(script):
    """The folder of MATLAB's record of one stage: `ref/e2e/templates/SCRIPT`."""
    return os.path.join(REF_E2E, script)


def _load_ref(script):
    R = scipy.io.loadmat(os.path.join(ref_dir(script), script + "_ws.mat"), squeeze_me=True,
                         struct_as_record=False, mat_dtype=True)["REF"]
    err = getattr(R, "err", "")
    if not C._empty(err):
        raise RuntimeError("MATLAB's record of %s holds an error, the script stopped: %s" % (script, err))
    return R


def load_ws(script):
    """`REF.ws` of MATLAB's record (every variable the stage left), read as `d5t_common.load_ws` reads one."""
    return _load_ref(script).ws


def ref_seconds(script):
    """`REF.seconds` of MATLAB's record: how long MATLAB's run of the stage took (s)."""
    return float(_load_ref(script).seconds)


def ref_text(script):
    """What MATLAB's stage printed (its folder written `<HERE>`)."""
    with open(os.path.join(ref_dir(script), script + ".txt"), "rb") as fh:
        return fh.read().decode("utf-8")


def figures_exist(script, out_dir):
    """The pictures of MATLAB's record of `script` (the `.png` names in `ref/e2e/templates/SCRIPT/`) exist in the folder
    `out_dir` of a Python run with `figures=True`, and none is empty.  Returns the names."""
    names = sorted(f for f in os.listdir(ref_dir(script)) if f.lower().endswith(".png"))
    assert names, "MATLAB's record of %s holds no picture" % script
    for f in names:
        p = os.path.join(out_dir, f)
        assert os.path.isfile(p) and os.path.getsize(p) > 0, "the picture %s is not in the Python run's folder" % f
    return names


def same_saved(a, b, label, leaf=None):
    """A variable read back from the JSON file of the Python stage (`a`) equals the same variable of MATLAB's `.mat` (`b`),
    both read to Python values by `pymacos.design.geometry` (`_from_json`, `_from_mat`): a dict has the same keys (their
    ORDER is not compared: MATLAB's field order is a property of its struct, not of what it holds) and equal values, a
    list the same length and equal elements, a number or an array the same numbers EXACTLY, with the type and shape
    checks of `d5t_common._same_value`."""
    if isinstance(b, dict):
        assert isinstance(a, dict), "%s: %r (%s) vs a struct" % (label, a, type(a).__name__)
        assert sorted(a) == sorted(b), "%s: keys only in Python %s, only in MATLAB %s" % (
            label, sorted(set(a) - set(b)), sorted(set(b) - set(a)))
        for k in b:
            same_saved(a[k], b[k], label + "." + k, leaf)
        return
    if isinstance(b, (list, tuple)) and any(isinstance(x, dict) for x in b):
        assert isinstance(a, (list, tuple)) and len(a) == len(b), "%s: length" % label
        for i, (x, y) in enumerate(zip(a, b)):
            same_saved(x, y, "%s[%d]" % (label, i), leaf)
        return
    (leaf or C._same_value)(a, b, label)


def fill_opaque(b, ref):
    """`b` (a variable of MATLAB's `.mat`, read by `geometry._from_mat`) with each MATLAB `string` value in it (scipy
    cannot decode that class: it gives a `MatlabOpaque`) replaced by the same leaf of `ref` (the same variable as the
    recorder wrote it into `REF.ws`, where a string is a char array, read by `geometry._from_mat` too).  A dict
    is followed key by key and a list element by element; the value is returned (a dict or a list is changed in place)."""
    if isinstance(b, dict):
        for k in b:
            b[k] = fill_opaque(b[k], ref[k])
        return b
    if isinstance(b, list):
        for i in range(len(b)):
            b[i] = fill_opaque(b[i], ref[i])
        return b
    if type(b).__name__ == "MatlabOpaque":
        return ref
    return b


# --- MATLAB's stage-1 record as the input of stage 2 -------------------------------------------------------------------
S1_RECORD_ORDER = ("P", "R", "tsp", "lay", "bias", "r3", "r4", "lz", "fa", "rpt", "pm", "r_hole")


def write_s1_record_json(path, order=S1_RECORD_ORDER):
    """Write MATLAB's `s1_telescope.mat` (the record of stage 1, `ref/e2e/templates/s1_telescope/`) as the file
    `s1_telescope.py` writes, `s1_telescope.json`: the key `spec` (`specio`'s JSON of the saved spec, `format` and `version`
    beside it) and, in the order of `order` (the order `s1_telescope.py` saves them in), the variables MATLAB saved beside
    it.  Every number is MATLAB's, bit for bit (a JSON number is the shortest text that reads back to the same double), so
    a stage-2 run that reads this file starts from MATLAB's stage-1 numbers.  The MATLAB `string` values of `P` (a class
    scipy cannot decode) are read from `REF.ws.P` of the stage-1 record, where the recorder wrote them as char.  Returns
    `path`."""
    import json
    from pymacos.design import geometry
    from pymacos.design.telescope import specio
    mpath = os.path.join(ref_dir("s1_telescope"), "s1_telescope.mat")
    mat = scipy.io.loadmat(mpath, squeeze_me=True, struct_as_record=False, mat_dtype=True)
    doc = json.loads(specio.spec_to_json_text(specio.read_spec(mpath)))
    for name in order:
        v = geometry._from_mat(mat[name])
        if name == "P":
            v = fill_opaque(v, geometry._from_mat(load_ws("s1_telescope").P))
        doc[name] = geometry._to_json(v)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, indent=1, allow_nan=False)
        fh.write("\n")
    return path


def layout_signature(v):
    """The nesting and shape of a value read from a JSON file by `geometry._from_json` (a list of one is that element, a list
    of numbers an array): a dict by its sorted keys, a list by its length and each element, an array by its shape, a number,
    a flag and a text by its kind."""
    if isinstance(v, dict):
        return {k: layout_signature(v[k]) for k in sorted(v)}
    if isinstance(v, list):
        return [layout_signature(x) for x in v]
    if isinstance(v, np.ndarray):
        return ("array", v.shape, v.dtype.kind)
    if isinstance(v, (bool, np.bool_)):
        return "bool"
    if isinstance(v, (int, float, np.integer, np.floating)):
        return "number"
    return type(v).__name__


def _first_layout_difference(a, b, path):
    """The first place where two layout signatures (`layout_signature`) differ, as a text; '' when equal."""
    if isinstance(a, dict) and isinstance(b, dict):
        if sorted(a) != sorted(b):
            return "%s: keys %s vs %s" % (path, sorted(a), sorted(b))
        for k in a:
            m = _first_layout_difference(a[k], b[k], path + "." + k)
            if m:
                return m
        return ""
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return "%s: %d elements vs %d" % (path, len(a), len(b))
        for i, (x, y) in enumerate(zip(a, b)):
            m = _first_layout_difference(x, y, "%s[%d]" % (path, i))
            if m:
                return m
        return ""
    return "" if a == b else "%s: %s vs %s" % (path, a, b)


def layout_differences(path_a, path_b):
    """What differs in the layout (keys and their order, nesting, shapes, kinds of the values as `geometry._from_json` reads
    them) between two `s1_telescope.json` files: a list of texts, empty when the layouts are the same."""
    import json
    from pymacos.design import geometry
    with open(path_a, "r", encoding="utf-8") as fh:
        a = json.load(fh)
    with open(path_b, "r", encoding="utf-8") as fh:
        b = json.load(fh)
    out = []
    if list(a) != list(b):
        out.append("keys %s vs %s" % (list(a), list(b)))
    for k in b:
        if k in a:
            m = _first_layout_difference(layout_signature(geometry._from_json(a[k])), layout_signature(geometry._from_json(b[k])), k)
            if m:
                out.append(m)
    return out


# --- the replay of the focal plane's fit -----------------------------------------------------------------------------
# `Telescope.align_focal_plane` ends in a singular value decomposition of the foci; its third left singular vector is the
# focal plane's normal `psi`.  numpy's library is not MATLAB's: the vector differs in the last bit (4.4e-16 measured), and
# the conic solve that follows amplifies that bit about 1e9 times at one field.  The REPLAY run puts MATLAB's `psi` in
# where the library takes its own, and nothing else: inside the call, that one column of `U` (the call's own `foci`,
# `fp_vpt`, `sag_m`, `tilt_deg`, `defocus_m`, the map and the deck are made by the library's code from it, so they are
# tested, not copied).  Before replacing it the wrapper records whether Python's own fit agreed with MATLAB's: the
# foci exactly, the center focus on the plane (`fp_vpt`) when made from Python's own `psi`, and `psi` itself
# (sign aside): the wrapper writes their largest differences from MATLAB's (`checks`), the test holds them (exact on a
# machine whose rays are MATLAB's, else to the suite's bound of a traced position).  The wrapper fails the run at once if a
# fit call arrives that the replay record does not cover (one record per call: a third call is an IndexError), and the
# test fails if fewer than the two recorded calls were made.  The template is not changed and knows nothing of this.
_PATCH = r'''
import numpy as _np
_RP = pickle.load(open(sys.argv[7], "rb"))
_EV = {"opt": [], "n_align": 0, "checks": []}
from pymacos.design.telescope import Telescope as _T
from pymacos.design.telescope import offaxis as _OA
from pymacos.design.telescope.mlinalg import dot3 as _dot3
from pymacos.design.mlab import rowsum as _rowsum
_ALIGN, _OPT = _T.align_focal_plane, _T.optimize


class _Lin(object):
    def __init__(self, real, psi, box):
        self.real, self.psi, self.box = real, psi, box

    def svd(self, a, *aa, **kk):
        out = self.real.svd(a, *aa, **kk)
        if kk.get("compute_uv", True) is False:
            return out
        U, sv, Vt = out
        own = U[:, 2].copy()
        s = 1.0 if _np.max(_np.abs(own - self.psi)) <= _np.max(_np.abs(own + self.psi)) else -1.0
        box_ = self.box
        box_["own"], box_["dev"] = own * s, float(_np.max(_np.abs(own * s - self.psi)))
        U = U.copy()
        U[:, 2] = self.psi
        return U, sv, Vt


class _Np(object):
    def __init__(self, real, lin):
        self._real, self.linalg = real, lin

    def __getattr__(self, name):
        return getattr(self._real, name)


def _opt(self, *a, **k):
    r = _OPT(self, *a, **k)
    _EV["opt"].append((_EV["n_align"], [float(x["Kc"]) for x in self.spec["elt"]
                                         if x["kind"] == "Reflector" and abs(x["Kr"]) < 1e21]))
    return r


def _align(self, *a, **k):
    n = _EV["n_align"]
    _EV["n_align"] += 1
    ml = _RP["fits"][n]
    box = {}
    real = _OA.np
    _OA.np = _Np(real, _Lin(real.linalg, ml["psi"], box))
    try:
        res = _ALIGN(self, *a, **k)
    finally:
        _OA.np = real
    foci = _np.asarray(res["foci"], dtype=float)
    nF = foci.shape[1]
    C = _np.array([_rowsum(foci[i, :]) / nF for i in range(3)])
    own = box["own"]
    v_own = foci[:, 0] - own * _dot3(own, foci[:, 0] - C)          # the library's line, from Python's own psi
    _EV["checks"].append({"call": n, "foci_dev": float(_np.max(_np.abs(foci - ml["foci"]))),
                          "fp_vpt_own_dev": float(_np.max(_np.abs(v_own - ml["fp_vpt"]))),
                          "fp_vpt_replay_dev": float(_np.max(_np.abs(_np.asarray(res["fp_vpt"]) - ml["fp_vpt"]))),
                          "psi_dev": box["dev"]})
    return res


_T.optimize = _opt
_T.align_focal_plane = _align
'''


def _child_replay():
    src = C._CHILD
    a = "spec = importlib.util.spec_from_file_location("
    b = '    ws = mod.main(out, figures=(figures == "1"), **kwargs)\n'
    assert src.count(a) == 1 and src.count(b) == 1
    return src.replace(a, _PATCH + a).replace(b, b + '    ws["__replay__"] = _EV\n')


_REPLAY_ARRAYS = ("fields", "foci", "fp_vpt", "psi")


def replay_fits(script):
    """MATLAB's focal-plane fits of the stage in call order: the first `align_focal_plane` (`ref/.../s1_fit_replay.mat`,
    `REF.fit`, the conic solve's own instrumented copy) and the later grid=5 one (`REF.ws.fa` of the main record), as
    dicts of the arrays the wrapper checks and puts in."""
    import scipy.io
    rp = scipy.io.loadmat(os.path.join(ref_dir(script), "s1_fit_replay.mat"), squeeze_me=True, struct_as_record=False,
                          mat_dtype=True)["REF"]
    fa = load_ws(script).fa
    return [{k: np.asarray(getattr(f, k), dtype=float) for k in _REPLAY_ARRAYS} for f in (rp.fit, fa)]


@functools.lru_cache(maxsize=None)
def _run_replay(script_path, out_dir, script):
    fd, pk = tempfile.mkstemp(suffix=".pkl")
    os.close(fd)
    fd2, rp = tempfile.mkstemp(suffix=".pkl")
    os.close(fd2)
    t0 = time.time()
    try:
        with open(rp, "wb") as fh:
            pickle.dump({"fits": replay_fits(script)}, fh)
        r = subprocess.run([sys.executable, "-B", "-c", _child_replay(), script_path, out_dir, "0", pk, where.SRC, "{}", rp],
                           capture_output=True, text=True, encoding="utf-8")
        sec = time.time() - t0
        if r.returncode != 0:
            raise RuntimeError("the replayed stage %s stopped (exit %d):\n%s" % (script_path, r.returncode, r.stderr[-3000:]))
        with open(pk, "rb") as fh:
            ws, warns = pickle.load(fh)
    finally:
        for p in (pk, rp):
            if os.path.exists(p):
                os.remove(p)
    ev = ws.pop("__replay__")
    return r.stdout, ws, sec, warns, ev


def run_replay(script, out_dir):
    """Run the stage `script` (figures off) in a child process with the focal plane's fit replayed (above).  Returns
    `(text, ws, seconds, warns, events)`; `events` holds `opt` (the powered mirrors' conics after each `optimize`, with
    the count of fits made before it) and `checks` (one dict per fit: the largest differences from MATLAB's `foci_dev`,
    `fp_vpt_own_dev` (from Python's own `psi`), `fp_vpt_replay_dev`, and `psi_dev`).  Cached per folder."""
    return _run_replay(template_path(script), str(out_dir), script)


# --- the free-running run: numbers held to bounds measured here ------------------------------------------------------
# The template as a user runs it differs from MATLAB's record in the conic solve of stage [3] on: one last bit of the
# focal plane's fitted normal, amplified by that solve at one field (measured, see the replay above).  `Bounded` compares
# a free run with MATLAB's record, every number at the bound of a table (label -> absolute bound, made by the measuring
# mode, `PYDESIGN_MEASURE=file.csv`: every compared array is written, nothing fails for its size).  A label missing from
# the table is EXACT where the engine's rays are MATLAB's (`d5_cases.strict()`); on another machine it is held to
# `d5_cases.near.atol`, the harness's rule for a number the engine made, unless the running test names a template in
# `machine_spread.MACHINE_SPREAD` (`d5_cases.SPREAD_TEMPLATE`): then a number is also accepted within that template's
# machine spread, a wavefront number may not be much worse than MATLAB's, a path record (`n_iter`, `stop`, `hist`) is not
# compared and a printed text is compared by its words and its count of numbers (rules 2 to 5 of machine_spread.py).
# The labels in `skip` are not compared: a path
# record (`n_iter`, `stop`: `d5_cases.is_path_record`), which the harness leaves out of a run that is not MATLAB's.
import d5_cases  # noqa: E402
from d5_cases import measuring, measure  # noqa: E402
from test_d2a_common import tol  # noqa: E402,F401   (the bound of a machine: strict one or the other machine's)


_BLUR = __import__("re").compile(r"best-focus blur \S+ m")


def mask_blur(text):
    """The design report's text with the number of its 'best-focus blur' line masked: that printed number is compared by
    `within_last_digit` (free-running), the rest of the text exactly."""
    assert len(_BLUR.findall(text)) == 1
    return _BLUR.sub("best-focus blur # m", text)


def key_of(label):
    """The table key of a label: the label without its first part (`ws.r3.conics` -> `r3.conics`)."""
    return label.split(".", 1)[1] if "." in label else label


def _numeric(v):
    if isinstance(v, (bool, np.bool_)):
        return False
    if isinstance(v, (int, float, np.integer, np.floating)):
        return True
    if isinstance(v, np.ndarray):
        return v.dtype.kind in "fiu"
    if isinstance(v, (list, tuple)):
        return all(_numeric(x) and not isinstance(x, (list, tuple)) for x in v)
    return False


class Bounded(object):
    def __init__(self, bounds, skip=(), held=None, printed=()):
        """`held(a, b, key)` (another machine only): `(handled, message)`; a message is an error, `handled` ends the
        comparison of that array (a bound of its own that replaces the spread).  `printed`: names of ws variables that are
        printed text (a string, or a list of strings): off a strict machine the lines of them that differ are compared by
        their words and their count of numbers (rule 5 of machine_spread.py), the others exactly."""
        self.bounds, self.skip = dict(bounds), frozenset(skip)
        self.held, self.printed = held, tuple(printed)

    # -- one array of numbers --
    def num(self, a, b, key, errs):
        a = np.asarray(a, dtype=float)
        b = np.asarray(b, dtype=float)
        if a.size == 1 and b.size == 1:
            a, b = a.reshape(()), b.reshape(())
        if a.shape != b.shape:
            errs.append("%s: shape %s vs %s" % (key, a.shape, b.shape))
            return
        if (np.isnan(a) != np.isnan(b)).any():
            errs.append("%s: NaN in one and not the other" % key)
            return
        inf = np.isinf(a) | np.isinf(b)
        if (inf & (a != b)).any():
            errs.append("%s: an infinity against another value" % key)
            return
        fin = np.isfinite(a) & np.isfinite(b)
        dd = np.where(fin, np.abs(np.where(fin, a, 0.0) - np.where(fin, b, 0.0)), 0.0)
        d = float(dd.max()) if dd.size else 0.0
        scale = float(np.max(np.abs(b[fin]))) if fin.any() else 0.0
        measure(key, a, b)
        if measuring():
            return
        if key in self.skip:
            return
        s = d5_cases.spread()                       # another machine, a template of the table: None otherwise
        if s is not None and d5_cases.is_path_record(key):
            return
        if s is not None and self.held is not None:
            handled, msg = self.held(a, b, key)
            if msg:
                errs.append(msg)
            if handled:
                return
        bound = self.bounds.get(key, 0.0 if d5_cases.strict() else float(d5_cases.near.atol))
        if s is not None:
            within, why, worse = d5_cases.spread_check(a, b, key, s)
            if worse:
                errs.append(worse)
                return
            if within:
                return
        if d > bound:
            k = np.unravel_index(int(np.argmax(dd)), dd.shape) if dd.ndim else ()
            errs.append("%s: python %r vs matlab %r (difference %.3g, bound %.3g)" % (key, a[k], b[k], d, bound))

    # -- any value: dicts, lists, texts, numbers --
    def walk(self, a, b, key, errs):
        if isinstance(b, dict):
            if not isinstance(a, dict) or sorted(a) != sorted(b):
                errs.append("%s: keys %s vs MATLAB's %s" % (key, sorted(a) if isinstance(a, dict) else type(a).__name__,
                                                             sorted(b)))
                return
            for k in b:
                self.walk(a[k], b[k], key + "." + str(k), errs)
            return
        if isinstance(b, str) or isinstance(a, str):
            if a != b:
                if measuring():
                    d5_cases.measure_text(key, str(a), str(b))
                s = d5_cases.spread()
                if s is not None and d5_cases.is_path_record(key):          # a stop reason of a search: not compared
                    return
                if s is not None and isinstance(a, str) and isinstance(b, str) and any(
                        p in ("text", "addtxt", "add") for p in key.split(".")):       # printed text: words and count of numbers
                    try:
                        d5_cases.masked_lines_equal(a.split("\n"), b.split("\n"), key)
                    except AssertionError as e:
                        errs.append(str(e))
                    return
                errs.append("%s: %r vs MATLAB's %r" % (key, a, b))
            return
        if isinstance(b, (bool, np.bool_)) or (isinstance(b, np.ndarray) and b.dtype.kind == "b") \
                or (isinstance(a, np.ndarray) and a.dtype.kind == "b"):
            if not np.array_equal(np.asarray(a), np.asarray(b)):
                errs.append("%s: %r vs MATLAB's %r" % (key, a, b))
            return
        if a is None or b is None:
            if not (a is None and b is None) and not ((a is None) != (b is None) and np.size(b if a is None else a) == 0):
                errs.append("%s: %r vs MATLAB's %r" % (key, a, b))
            return
        if _numeric(a) and _numeric(b):
            self.num(a, b, key, errs)
            return
        if isinstance(b, (list, tuple, np.ndarray)) and isinstance(a, (list, tuple, np.ndarray)):
            if len(a) != len(b):
                errs.append("%s: length %d vs %d" % (key, len(a), len(b)))
                return
            for i, (x, y) in enumerate(zip(a, b)):
                self.walk(x, y, "%s.%d" % (key, i), errs)
            return
        errs.append("%s: %s vs MATLAB's %s" % (key, type(a).__name__, type(b).__name__))

    # -- a comparison made by the harness, with its numbers at the bounds --
    def _leaf(self, a, b, label, mode="near", kind=None):
        errs = []
        self.num(a, b, key_of(label), errs)
        if errs:
            raise AssertionError(errs[0])

    def _spec(self, py, ref, near_paths, solve_paths, label, *a, **k):
        errs = []
        py, ref = dict(py), dict(ref)
        py.pop("rx_path", None)
        ref.pop("rx_path", None)
        self.walk(py, ref, key_of(label), errs)
        if errs:
            raise AssertionError("%d difference(s) in %s:\n%s" % (len(errs), label, "\n".join(errs[:40])))

    def ws(self, ws, ref_ws, names, here):
        """`d5t_common.ws_same_subset` with every number at its bound."""
        saved = (C._leaf, d5_cases.spec_equal_solved)
        C._leaf, d5_cases.spec_equal_solved = self._leaf, self._spec
        undo = []
        if self.printed and d5_cases.spread() is not None:
            ws = dict(ws)
            for n in self.printed:
                if n in ws and hasattr(ref_ws, n):
                    new_a, new_b = mask_differing(ws[n], getattr(ref_ws, n), "ws." + n)
                    undo.append((n, getattr(ref_ws, n)))
                    ws[n] = new_a
                    setattr(ref_ws, n, new_b)
        try:
            C.ws_same_subset(ws, ref_ws, names, "ws", here=here)
        finally:
            C._leaf, d5_cases.spec_equal_solved = saved
            for n, v in undo:
                setattr(ref_ws, n, v)

    def spec(self, py, ref, label):
        """Two specs (dicts) at the bounds; `label` is `NAME.part` (the key's first part is dropped)."""
        self._spec(py, ref, (), (), label)

    def deck(self, py_path, ref_path, label="deck"):
        """Two deck files: the same lines but for numbers; the numbers of a line that differs are one array, held to the
        bound of `deck.<iElt>.<key>`."""
        with open(py_path, "rb") as fh:
            a = fh.read().decode("utf-8").split("\n")
        with open(ref_path, "rb") as fh:
            b = fh.read().decode("utf-8").split("\n")
        assert len(a) == len(b), "deck: %d lines vs MATLAB's %d" % (len(a), len(b))
        errs, cur, key = [], None, None
        for i, (x, y) in enumerate(zip(a, b)):
            ys = y.strip()
            if ys.startswith("iElt="):
                cur, key = int(ys.split("=")[1]), None
            if "=" in ys:
                key = ys.split("=")[0].strip()
            if x == y:
                continue
            if d5_cases._NUM.sub("#", x) != d5_cases._NUM.sub("#", y):
                errs.append("deck line %d: the words differ\n  python: %r\n  matlab: %r" % (i + 1, x, y))
                continue
            self.num([float(v) for v in d5_cases._NUM.findall(x)], [float(v) for v in d5_cases._NUM.findall(y)],
                     "%s.%s.%s" % (label, cur, key), errs)
        assert not errs, "%d difference(s) in the deck:\n%s" % (len(errs), "\n".join(errs[:40]))

    def saved(self, jpath, mpath, refws, names, order):
        """The Python stage's JSON file against MATLAB's `.mat` at the bounds: the spec as read back by the class and as
        the file holds it (keys `saved_spec`, `saved_spec_raw`), then each variable of `names` (keys `saved.NAME`).
        Returns the list of differences (empty when equal).  The file's keys come in `order`; the `.mat` holds the
        names and `spec`; its MATLAB `string` values (scipy gives a `MatlabOpaque`) are read from `refws.P`."""
        import json
        from pymacos.design import geometry
        from pymacos.design.telescope import Telescope, specio
        errs = []
        self.walk(Telescope.load_spec(jpath).spec, Telescope.load_spec(mpath).spec, "saved_spec", errs)
        raw_py, raw_ref = specio.read_spec(jpath), specio.read_spec(mpath)
        raw_py.pop("rx_path", None)
        raw_ref.pop("rx_path", None)
        self.walk(raw_py, raw_ref, "saved_spec_raw", errs)
        with open(jpath, "r", encoding="utf-8") as fh:
            doc = json.load(fh)
        assert [k for k in doc if k not in ("format", "version", "spec")] == list(order)
        mat = scipy.io.loadmat(mpath, squeeze_me=True, struct_as_record=False, mat_dtype=True)
        assert sorted(k for k in mat if not k.startswith("__")) == sorted(("spec",) + tuple(names))
        for name in names:
            m_val = geometry._from_mat(mat[name])
            if name == "P":
                m_val = fill_opaque(m_val, geometry._from_mat(refws.P))
            p_val = geometry._from_json(doc[name])
            if name == "rpt":
                p_val["text"], m_val["text"] = mask_blur(p_val["text"]), mask_blur(m_val["text"])
            self.walk(p_val, m_val, "saved." + name, errs)
        return errs


def _mask_numbers(line):
    return " ".join(d5_cases._MASK.sub("#", line).split())


def _mask_pair(x, y, label):
    """Two printed texts (strings): a line that differs has its numbers masked on both sides (rule 5 of machine_spread.py:
    the words and the count of numbers are what is compared); lines that are equal stay as they are."""
    if x == y:
        return x, y
    lx, ly = x.split("\n"), y.split("\n")
    if len(lx) != len(ly):
        return x, y                                      # the structure differs: compared as it is, and it fails
    ox, oy = [], []
    for i, (p, q) in enumerate(zip(lx, ly)):
        if p != q:
            if measuring():
                d5_cases.measure_text("%s line %d" % (label, i + 1), p, q)
            p, q = _mask_numbers(p), _mask_numbers(q)
        ox.append(p)
        oy.append(q)
    return "\n".join(ox), "\n".join(oy)


def mask_differing(a, b, label):
    """A printed variable of the workspace (`a`: a string or a list of strings; `b`: MATLAB's, a string or an array or list
    of strings) with the numbers of the lines that differ masked on both sides.  The containers are kept."""
    if isinstance(a, str) and isinstance(b, str):
        return _mask_pair(a, b, label)
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple, np.ndarray)) and len(a) == np.size(b) \
            and all(isinstance(x, str) for x in a):
        bl = list(np.asarray(b, dtype=object).reshape(-1))
        if all(isinstance(y, str) for y in bl):
            pairs = [_mask_pair(x, y, "%s[%d]" % (label, i)) for i, (x, y) in enumerate(zip(a, bl))]
            nb = [q for _p, q in pairs]
            nb = np.array(nb, dtype=object).reshape(np.shape(b)) if isinstance(b, np.ndarray) else type(b)(nb)
            return [p for p, _q in pairs], nb
    return a, b


def within_last_digit(py_lines, ref_lines, label):
    """Printed lines: equal, or the same words and each differing number within one unit of its last printed digit (the
    number's own: `3.59e-08` has the unit 1e-10).  Free-running only: a printed number can turn its last digit on a
    difference far below it."""
    assert len(py_lines) == len(ref_lines), "%s: %d lines vs %d" % (label, len(py_lines), len(ref_lines))
    for i, (x, y) in enumerate(zip(py_lines, ref_lines)):
        if x == y:
            continue
        bad = "%s: line %d\n  python: %r\n  matlab: %r" % (label, i + 1, x, y)
        assert d5_cases._NUM.sub("#", x) == d5_cases._NUM.sub("#", y), bad
        for p, q in zip(d5_cases._NUM.findall(x), d5_cases._NUM.findall(y)):
            mant, _, ex = p.lower().partition("e")
            dec = len(mant.partition(".")[2])
            unit = 10.0 ** (-dec) * 10.0 ** (int(ex) if ex else 0)
            assert abs(float(p) - float(q)) <= unit * (1 + 1e-9), bad + "\n  (more than one unit of the last printed digit)"
