"""Shared by the tests of step D9d (prop_layout): the record of known answers, the cases in the order of
ref/d9/export_d9d.m, and the comparisons.

On a machine whose engine gives MATLAB's rays to the last bit (`d5_cases.strict()`) every comparison is `==` and byte
for byte.  On another machine: the same structure, the numbers at TOL (relative) with an absolute floor FLOOR, set from a
measurement (see TOL below)."""
import contextlib
import io
import os
import re

import numpy as np
import scipy.io

from d5_cases import Tol, strict
from pymacos.design import session
from pymacos.design.errors import DesignError
from pymacos.design.prop_layout import prop_layout

REFPATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref", "d9", "d9d_ref.mat")
REF = scipy.io.loadmat(REFPATH, squeeze_me=True, struct_as_record=False)["REF"]
CASES = list(REF.cases)
TAGS = [c.tag for c in CASES]
KINDS = [str(q) for q in np.atleast_1d(REF.fixture.kinds)]
MODEL = int(REF.fixture.model)

# Off the strict machine (the lead's ruling from a measurement on an Apple-silicon Mac, 2026-12-27, all six accepted
# cases): the exit-pupil radii differ from MATLAB's by 5.0e-12 m at most (2.6e-11 relative; the pupil is found from two
# nearly parallel chief rays, which amplifies the rays' rounding), the deck's numbers by the same, the PSF peak by 3e-11
# relative, and the chief-ray agreement (itself rounding residue of 5e-16 m) by 2.7e-16.  The relative bound is about
# forty times the largest measured; the absolute floor is for the numbers that are residue.
TOL = Tol(1e-9, strict=0.0)
FLOOR = 1e-12
PRINT_FLOOR = 1e-10                   # the printed numbers carry 10 decimals


def write_fixture(folder):
    """Write the fixture deck as `tprop_geo.in` in `folder` (the name matters: one refusal names it); returns its path."""
    p = os.path.join(str(folder), "tprop_geo.in")
    with open(p, "w", newline="", encoding="utf-8") as fh:
        fh.write(REF.fixture.text)
    return p


def rule_text():
    """The rule the comparisons of this step run, as one line for the output of a test module."""
    if strict():
        return "prop_layout numbers and decks compared by the STRICT rule (== and byte for byte)"
    return "prop_layout numbers and decks compared by the OTHER-MACHINE rule (TOL relative with FLOOR absolute)"


def kwargs_of(c):
    """The name-value options of a record's case as keyword arguments of `prop_layout`."""
    a = list(np.atleast_1d(c.opts))
    kw = {}
    for i in range(0, len(a), 2):
        nm, v = str(a[i]), a[i + 1]
        if nm == "model":
            kw[nm] = int(v)
        elif nm == "stop_name":
            kw[nm] = str(v)
        elif nm == "verify":
            kw[nm] = bool(v)
        elif nm == "nf_legs":
            kw[nm] = np.atleast_1d(v).astype(float)
        elif nm == "ngridpts":
            kw[nm] = int(v)
        else:
            raise AssertionError("unknown option " + nm)
    return kw


def case_kinds(c):
    return [str(q) for q in np.atleast_1d(c.kinds)]


def out_name(c):
    return "" if np.size(c.out_name) == 0 else str(c.out_name)


def run_case(c, folder):
    """What the exporter does for one case, in the same folder: returns a dict `info`, `printed`, `err` (a
    DesignError or None), `path` of the output deck, `after` (the peaks the exporter reads, or None)."""
    folder = str(folder)
    src = os.path.join(folder, "tprop_geo.in")
    if c.tag == "e_file":
        src = os.path.join(folder, "no_such_deck.in")
    kw = kwargs_of(c)
    on = out_name(c)
    if on:
        kw["out"] = os.path.join(folder, on)
    r = {"tag": c.tag, "info": None, "printed": "", "err": None, "path": None, "after": None, "text": None}
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf):
            info = prop_layout(src, case_kinds(c), **kw)
        r["info"] = info
        r["path"] = info["out"]
        # the deck is read NOW: the next case may write the same file (verify and noverify do)
        with open(info["out"], "r", newline="", encoding="utf-8") as fh:
            r["text"] = fh.read()
        if c.tag in ("noverify", "nf_legs"):
            m = session.engine()
            session.restart(MODEL)
            with session.quiet():
                m.load(info["out"])
                m.intensity(info["ix"]["Apodizer"])
                Ia = m.intensity(info["ix"]["Apodizer"], reset_trace=False)
                Il = m.intensity(info["ix"]["Lyot"], reset_trace=False)
            r["after"] = (float(np.max(Ia)), float(np.max(Il)), tuple(np.asarray(Ia).shape))
    except DesignError as e:
        r["err"] = e
    r["printed"] = buf.getvalue()
    return r


def cut_folder(text, folder):
    """The exporter's `strip_`: the fixture's folder cut (with and without the separator)."""
    folder = str(folder)
    return text.replace(folder + os.sep, "").replace(folder, "")


def scratch(text):
    """The exporter's `scratch_`: prop_layout's scratch folder written `<SCRATCH>/` (names there are `tp` and
    lower-case letters, digits and underscores)."""
    return re.sub(r"/\S*/tp[0-9a-z_]+/", "<SCRATCH>/", text)


# ---- comparisons --------------------------------------------------------------------------------------------------
def close(a, b, floor=FLOOR):
    """a and b (scalars or arrays of numbers) equal: `==` (NaNs in the same places) on the strict machine, else
    within TOL relative to b with the absolute floor."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.shape != b.shape:
        return False
    nan = np.isnan(b)
    if not np.array_equal(np.isnan(a), nan):
        return False
    a, b = a[~nan], b[~nan]
    if strict():
        return bool(np.array_equal(a, b))
    return bool(np.all(np.abs(a - b) <= np.maximum(floor, float(TOL) * np.abs(b))))


_NUM = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][-+]?\d+)?")


def text_equal(a, b, floor=FLOOR):
    """Texts `a` and `b` equal: byte for byte on the strict machine; else the same lines, the same text between the
    numbers of each line and the numbers within TOL with `floor`.  Returns None when equal, else a description."""
    if strict() or a == b:
        if a == b:
            return None
        n = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
        return "first difference at character %d: %r vs %r" % (n, a[max(0, n - 30):n + 30], b[max(0, n - 30):n + 30])
    la, lb = a.split("\n"), b.split("\n")
    if len(la) != len(lb):
        return "line count %d != %d" % (len(la), len(lb))
    for i, (x, y) in enumerate(zip(la, lb)):
        if _NUM.sub("#", x) != _NUM.sub("#", y):
            return "line %d: %r vs %r" % (i + 1, x, y)
        nx, ny = _NUM.findall(x), _NUM.findall(y)
        for p, q in zip(nx, ny):
            fp, fq = float(p.replace("D", "e").replace("d", "e")), float(q.replace("D", "e").replace("d", "e"))
            if abs(fp - fq) > max(floor, float(TOL) * abs(fq)):
                return "line %d: %s vs %s" % (i + 1, p, q)
    return None


def chk_fields(chk):
    """The ten fields of a record's `chk` (a mat_struct) or of ours (a dict), as a dict."""
    if isinstance(chk, dict):
        return dict(chk)
    return {f: getattr(chk, f) for f in chk._fieldnames}


def n_compared(info):
    """How many numbers of `info` the test compares (station, ix, R, and every number of chk)."""
    n = len(info["station"]) + len(info["ix"]) + len(info["R"]) + 1      # + nElt
    if info["chk"] is not None:
        for v in chk_fields(info["chk"]).values():
            n += int(np.size(v))
    return n
