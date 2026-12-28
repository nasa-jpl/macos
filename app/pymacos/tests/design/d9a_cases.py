"""Step D9a: the record of the class `Bench` (ref/d9/d9a_ref.mat, made by ref/d9/export_d9a.m) as the tests read it:
the loader, the replay of a script (all 35 in order, one shared table of names), and the comparisons.

scipy reads MATLAB's whole numbers as small integer types, a one-element cell as its content and a 1 x 1 struct array
as one struct: `L`, `txt`, `vec` undo that.  Every comparison of a number is `==` (`exact`): a NaN meets a NaN, an
infinity the same infinity, a zero the same SIGN of zero; nothing is within a bound."""
import contextlib
import io
import math
import os
import sys

import numpy as np
import scipy.io

HERE = os.path.dirname(os.path.abspath(__file__))
from where import REF, SRC, TEMPLATES  # noqa: E402
PYDIR = SRC
for _p in (PYDIR, HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from pymacos.design.bench import Bench  # noqa: E402
from pymacos.design.errors import DesignError  # noqa: E402
from pymacos.design.lens import Lens  # noqa: E402

REFDIR = os.path.join(REF, "d9")
FIELDS = ["name", "element", "surface", "Kr", "Kc", "psi", "vpt", "rpt", "indref", "extinc", "aptype", "aprad",
          "gridfile", "gridn", "griddx", "polaxis", "retard", "coat", "glass", "glasscoef", "proptype", "zelt", "s"]
TOTALS = {"scripts": 35, "steps": 205, "refused": 53, "elements": 212, "decks": 28, "loaded": 27, "statics": 44,
          "statics_refused": 6}

# the number of positional arguments of each method (after the receiver); the rest are name-value pairs
NPOS = {"add_baffle": 2, "add_lens": 3, "add_optic": 2, "add_bs_reflect": 2, "add_mirror": 1,
        "add_bs_reflect_return": 1, "add_oap": 2, "add_relay": 1, "add_fold": 2, "plate": 2, "add_bs_transmit": 1,
        "pbs_cube": 2, "add_pbs_pass": 1, "add_polarizer": 2, "add_waveplate": 3, "add_substrate": 3,
        "add_detector": None, "add_reference": None}


def load_ref():
    return scipy.io.loadmat(os.path.join(REFDIR, "d9a_ref.mat"), squeeze_me=True, struct_as_record=False)["REF"]


def L(x):
    """A MATLAB cell / struct array as a list ([] for the empty array, [x] for a single element)."""
    if isinstance(x, np.ndarray):
        return list(x.reshape(-1)) if x.size else []
    return [x]


def cell(x):
    """A stored cell of arguments as a list: an object array is its elements, anything else (a one-element cell,
    squeezed to its content) is that one element, an empty array is none."""
    if isinstance(x, np.ndarray) and x.dtype == object:
        return list(x.reshape(-1))
    if isinstance(x, np.ndarray) and x.size == 0:
        return []
    return [x]


def txt(x):
    if isinstance(x, np.ndarray):
        return "" if x.size == 0 else str(x.reshape(-1)[0])
    return str(x)


def vec(x):
    return np.atleast_1d(np.asarray(x, dtype=float)).reshape(-1)


def is_empty(x):
    return isinstance(x, np.ndarray) and x.size == 0


def exact(a, b, what=""):
    a, b = vec(a), vec(b)
    assert a.shape == b.shape, "%s: shape %s vs MATLAB %s" % (what, a.shape, b.shape)
    assert np.array_equal(a, b, equal_nan=True), "%s: %r vs MATLAB %r" % (what, a, b)
    z = (a == 0) & (b == 0)                      # the sign of a zero counts too (MATLAB's deck prints it)
    assert not np.any(z & (np.signbit(a) != np.signbit(b))), "%s: sign of a zero: %r vs MATLAB %r" % (what, a, b)


def maxdiff(a, b):
    a, b = vec(a), vec(b)
    if a.shape != b.shape:
        return math.inf
    with np.errstate(invalid="ignore"):
        d = np.where((a == b) | (np.isnan(a) & np.isnan(b)), 0.0, np.abs(a - b))
    return float(d.max()) if d.size else 0.0


# ---- a stored lens -------------------------------------------------------------------------------------------------
def glass_items(g):
    """A stored glass cell (squeezed) as a list of media: a name, a number or a dict row."""
    if isinstance(g, np.ndarray) and g.dtype == object:
        items = list(g.reshape(-1))
    elif isinstance(g, np.ndarray) and g.dtype.kind in "iuf":
        items = [float(v) for v in g.reshape(-1)]
    else:
        items = [g]
    out = []
    for x in items:
        if hasattr(x, "_fieldnames"):
            out.append({"name": txt(x.name), "B": vec(x.B), "C": vec(x.C)})
        elif isinstance(x, str):
            out.append(x)
        else:
            out.append(float(x))
    return out


def lens_from(s):
    """A `Lens` from a stored lens struct (the fields of export_d9a.m's lens_)."""
    sn = [] if is_empty(s.surf_names) else [str(q) for q in L(s.surf_names)]
    return Lens(R=vec(s.R), K=vec(s.K), t=vec(s.t), glass=glass_items(s.glass), D=float(s.D), semidia=vec(s.semidia),
                surf_names=sn, name=txt(s.name), source=txt(s.source))


def lens_equal(lens, s, what):
    exact(lens.R, s.R, what + " R")
    exact(lens.K, s.K, what + " K")
    exact(lens.t, s.t, what + " t")
    gl = glass_items(s.glass)
    assert len(lens.glass) == len(gl), what + " glass count"
    for q, (a, b) in enumerate(zip(lens.glass, gl)):
        if isinstance(b, str):
            assert a == b, (what, q)
        elif isinstance(b, dict):
            assert isinstance(a, dict) and a["name"] == b["name"], (what, q)
            exact(a["B"], b["B"], what + " glass B")
            exact(a["C"], b["C"], what + " glass C")
        else:
            assert not isinstance(a, (str, dict)) and float(a) == b, (what, q)
    exact(lens.D, s.D, what + " D")
    exact(lens.semidia, s.semidia, what + " semidia")
    sn = [] if is_empty(s.surf_names) else [str(q) for q in L(s.surf_names)]
    assert list(lens.surf_names) == sn, what + " surf_names"
    assert lens.name == txt(s.name) and lens.source == txt(s.source), what


# ---- a stored value against mine -----------------------------------------------------------------------------------
def same(mine, rec, what="value"):
    """`mine` (a dict, a Lens, a tuple, an array, a number, a string) against the stored `rec`: every field, ==."""
    if hasattr(rec, "_fieldnames"):
        if isinstance(mine, Lens):
            return lens_equal(mine, rec, what)
        assert isinstance(mine, dict), (what, type(mine))
        assert list(mine) == list(rec._fieldnames), "%s: fields %s vs MATLAB %s" % (what, list(mine), rec._fieldnames)
        for f in rec._fieldnames:
            same(mine[f], getattr(rec, f), what + "." + f)
    elif isinstance(rec, str):
        assert mine == rec, (what, mine, rec)
    elif isinstance(rec, np.ndarray) and rec.dtype.kind in "US":
        assert size_of_text(rec) == 0 and mine == "" or mine == txt(rec), (what, mine, rec)
    elif isinstance(rec, np.ndarray) and rec.dtype == object:
        items = list(rec.reshape(-1))
        assert isinstance(mine, (tuple, list)) and len(mine) == len(items), what
        for q, (a, b) in enumerate(zip(mine, items)):
            same(a, b, "%s[%d]" % (what, q))
    else:
        exact(mine, rec, what)


def size_of_text(x):
    return x.size


# ---- the replay ----------------------------------------------------------------------------------------------------
class Run:
    """One replayed script: the bench (None when the constructor refused), `ctor_exc`, `steps` (a list of dicts
    `ret exc pos dir path_len nE`), `emit_exc`, `text` (the file's text, '' when emit refused), `chain`, `path`."""

    def __init__(self, rec):
        self.rec = rec
        self.bench = None
        self.ctor_exc = None
        self.steps = []
        self.emit_exc = None
        self.text = ""
        self.chain = ""
        self.path = None


def _arg(a, table):
    """A stored argument as the Python call takes it."""
    if hasattr(a, "_fieldnames"):
        if a._fieldnames == ["ref"]:
            return table[txt(a.ref)]
        if a._fieldnames == ["lens"]:
            return lens_from(a.lens)
        raise AssertionError("unknown stored struct %r" % (a._fieldnames,))
    if isinstance(a, np.ndarray) and a.dtype.kind in "iuf":
        return a.astype(float)
    if isinstance(a, (int, np.integer, np.floating)) and not isinstance(a, bool):
        return float(a)
    return a


def split_args(method, args):
    """(positional, keywords) of a stored call."""
    n = NPOS[method]
    if n is None:
        n = 2 if method == "add_reference" and len(args) >= 2 else 1
        if method == "add_detector":
            n = len(args)
    pos = args[:n]
    rest = args[n:]
    assert len(rest) % 2 == 0, (method, args)
    kw = {str(rest[q]): rest[q + 1] for q in range(0, len(rest), 2)}
    return pos, kw


def make_bench(ctor):
    args = [_arg(a, {}) for a in cell(ctor)]
    kw = {str(args[q]): args[q + 1] for q in range(1, len(args), 2)}
    return Bench(args[0], **kw)


def run_script(rec, table, folder):
    run = Run(rec)
    try:
        b = make_bench(rec.ctor)
    except DesignError as e:
        run.ctor_exc = e
        return run
    run.bench = b
    for st in L(rec.steps):
        args = [_arg(a, table) for a in cell(st.args)]
        pos, kw = split_args(st.method, args)
        ret = exc = None
        try:
            ret = getattr(b, st.method)(*pos, **kw)
            if txt(st.out) != "":
                table[txt(st.out)] = ret[1] if st.method == "add_bs_reflect" else ret
        except DesignError as e:
            exc = e
        run.steps.append({"ret": ret, "exc": exc, "pos": b.pos.copy(), "dir": b.dir.copy(), "path_len": b.path_len,
                          "nE": len(b.E)})
    run.path = os.path.join(folder, txt(rec.name) + ".in")
    try:
        b.emit(run.path)
        with open(run.path, "r", encoding="utf-8", newline="") as fh:
            run.text = fh.read()
    except DesignError as e:
        run.emit_exc = e
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        b.print_chain()
    run.chain = buf.getvalue()
    return run


def replay_all(ref, folder):
    table = {}
    return [run_script(s, table, folder) for s in L(ref.scripts)]


# ---- records of elements -------------------------------------------------------------------------------------------
def rec_dict(e):
    """A stored element record as a dict."""
    d = {}
    for f in e._fieldnames:
        v = getattr(e, f)
        d[f] = txt(v) if isinstance(v, (str, np.ndarray)) and (isinstance(v, str) or v.dtype.kind in "US") else v
    return d


def check_err(exc, rec, what):
    assert exc is not None, what + ": MATLAB refused, the port did not"
    assert exc.identifier == txt(rec.id), "%s: identifier %r vs MATLAB %r" % (what, exc.identifier, txt(rec.id))
    assert str(exc) == txt(rec.msg), "%s: text %r vs MATLAB %r" % (what, str(exc), txt(rec.msg))


def check_element(mine, rec, what):
    assert list(mine) == FIELDS == list(rec._fieldnames), what + " fields"
    for f in FIELDS:
        v = getattr(rec, f)
        m = mine[f]
        if f in ("name", "element", "surface", "aptype", "gridfile", "glass", "proptype"):
            assert isinstance(m, str) and m == txt(v), "%s %s: %r vs MATLAB %r" % (what, f, m, txt(v))
        elif f == "coat":
            a = np.asarray(m, dtype=float)
            b = np.asarray(v, dtype=float).reshape(-1, 3)
            assert a.shape == b.shape, "%s coat shape %s vs %s" % (what, a.shape, b.shape)
            exact(a, b, what + " coat")
        else:
            exact(m, v, "%s %s" % (what, f))


# ---- a whole bench (step D9c): the elements, the properties, the deck and print_chain's text -----------------------
def emit_text(b, path):
    """The deck `b.emit` writes to PATH, read back."""
    b.emit(path)
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return fh.read()


def chain_text(b):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        b.print_chain()
    return buf.getvalue()


def check_arm(b, arm, text, chain, what):
    """A bench against a stored arm (`.E .props .text .chain`): every field of every element record (==), the
    properties (==), the deck byte for byte and print_chain's text."""
    recs = L(arm.E)
    assert len(b.E) == len(recs), "%s: %d elements vs MATLAB %d" % (what, len(b.E), len(recs))
    for k, (mine, rec) in enumerate(zip(b.E, recs), start=1):
        check_element(mine, rec, "%s E(%d)" % (what, k))
    p = arm.props
    assert b.name == txt(p.name) and b.baseunits == txt(p.baseunits), what
    for f in ("wavelen", "aperture", "zsource", "ngridpts", "src_pos", "src_dir", "pos", "dir", "path_len"):
        exact(getattr(b, f), getattr(p, f), "%s prop %s" % (what, f))
    assert text == txt(arm.text), "%s: deck text differs" % what
    assert chain == txt(arm.chain), "%s: print_chain text differs" % what
    return len(recs)


def load_ref_c():
    return scipy.io.loadmat(os.path.join(REFDIR, "d9c_ref.mat"), squeeze_me=True, struct_as_record=False)["REF"]


def call_kwargs(c):
    """The name-value arguments of a stored call (`c.args`) as the keywords of the Python function: text stays text,
    a number or an array is passed as MATLAB stored it (the function's own checks turn it into a double)."""
    out = {}
    items = cell(c.args)
    assert len(items) % 2 == 0, c.tag
    for q in range(0, len(items), 2):
        v = items[q + 1]
        if isinstance(v, np.ndarray) and v.dtype.kind in "iuf":
            v = v.astype(float)
        out[str(items[q])] = v
    return out
