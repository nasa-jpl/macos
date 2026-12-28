"""Reader of a stored run of the offset imager: the variable `OUT` of a `NAME_run.mat` that offset_imager.m saved.

No MATLAB counterpart (the MATLAB code only writes the file).  `load_out(run_mat, stage)` returns a `Stored`: the
stage's parts as Python.  A MATLAB struct is a dict; a numeric array is a float numpy array (a 3 x 1 or 1 x 3 vector
is of shape (3,); a scalar is a float); a logical is a bool; an EMPTY MATLAB value is `None`; a char vector is a str.
X['zern'] is a list of three entries, each None (MATLAB [], stages 1 to 4) or {'modes': (N,), 'coef': (N,), 'lMon':
float} (a struct, stage 5).  Units are those of the MATLAB fields (m, deg, nm)."""
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import scipy.io as sio
from scipy.io.matlab import mat_struct


def _conv(v):
    """A value read by scipy.io.loadmat (struct_as_record=False, squeeze_me=True) as a plain Python value."""
    if isinstance(v, mat_struct):
        return {f: _conv(getattr(v, f)) for f in v._fieldnames}
    if isinstance(v, np.ndarray):
        if v.dtype == object:
            return [_conv(e) for e in v.ravel()]
        if v.size == 0:
            return None
        if v.dtype.kind == "b":
            return v.copy() if v.ndim else bool(v)
        if v.dtype.kind in "iuf":
            return v.astype(float) if v.ndim else float(v)
        if v.dtype.kind == "U":
            return str(v) if v.ndim == 0 else v
        return v
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, (int, np.integer, float, np.floating)):
        return float(v)
    return v


def _zern(z):
    """One entry of X.zern: None (MATLAB []) or {modes, coef, lMon}."""
    if z is None:
        return None
    return {"modes": np.atleast_1d(np.asarray(z["modes"], float)),
            "coef": np.atleast_1d(np.asarray(z["coef"], float)),
            "lMon": float(z["lMon"])}


@dataclass
class Stored:
    """The stage of a stored run: P (parameters), X (design), G (scorer geometry), fo (first order), map, gates,
    hist, plus the run's `when`, the stage's `deck` file name, and the whole stage as `raw`."""
    P: dict
    X: dict
    G: dict
    fo: dict
    map: dict
    gates: dict
    hist: dict
    deck: Any = None
    when: Any = None
    stage: str = "s5"
    raw: dict = field(default_factory=dict, repr=False)


def load_out(run_mat, stage="s5"):
    """Read OUT.<stage> ('s1' to 's5') of a stored run (a .mat with one variable OUT) as a `Stored`."""
    m = sio.loadmat(str(run_mat), squeeze_me=True, struct_as_record=False)
    O = m["OUT"]
    S = _conv(getattr(O, stage))
    P = _conv(O.P)
    X = S["X"]
    X["zern"] = [_zern(z) for z in X["zern"]]
    return Stored(P=P, X=X, G=S["G"], fo=S["fo"], map=S["map"], gates=S["gates"], hist=S["hist"],
                  deck=S.get("deck"), when=_conv(O.when), stage=stage, raw=S)


# ---------------------------------------------------------------------------------------------------------------
# D2c: the state of a run made in Python (NAME_run.npz + NAME_run.json), and the refusal of a folder that holds a result
import json
import os

RESULT_PATTERNS = ("_run.mat", "_run.npz", "_REPORT.md")


def check_free(folder):
    """Raise FileExistsError if `folder` already holds a result: a file whose name ends `_run.mat`, `_run.npz` or
    `_REPORT.md`.  A folder that does not exist, or one that holds nothing of the kind, is free.  No MATLAB
    counterpart (the MATLAB driver overwrites)."""
    if os.path.isdir(folder):
        for f in sorted(os.listdir(folder)):
            if f.endswith(RESULT_PATTERNS):
                raise FileExistsError("%s already holds a result (%s); give a new output folder" % (folder, f))


def _nf_name(x):
    return "NaN" if x != x else ("Infinity" if x > 0 else "-Infinity")


def _enc(v, arrs):
    """The JSON form of a value.  Every numpy array goes to `arrs` (saved in the .npz, exact) and a marker
    {"__nd__": key, "shape", "dtype"[, "list"]} stays in the JSON (a short finite numeric array also as a list, for
    the reader).  A non-finite float is {"__f__": "NaN" | "Infinity" | "-Infinity"} (standard JSON has none).  A
    Python int stays an int, a bool a bool, None null; a list or tuple a list; a dict a dict (keys are text)."""
    if v is None or isinstance(v, (bool, str)):
        return v
    if isinstance(v, np.bool_):
        return bool(v)
    if isinstance(v, (int, np.integer)):
        return int(v)
    if isinstance(v, (float, np.floating)):
        x = float(v)
        return x if np.isfinite(x) else {"__f__": _nf_name(x)}
    if isinstance(v, np.ndarray):
        key = "a%d" % len(arrs)
        arrs[key] = np.array(v)
        d = {"__nd__": key, "shape": list(v.shape), "dtype": str(v.dtype)}
        if v.size <= 64 and v.dtype.kind in "biuf" and (v.dtype.kind != "f" or bool(np.all(np.isfinite(v)))):
            d["list"] = v.tolist()
        return d
    if isinstance(v, dict):
        return {str(k): _enc(x, arrs) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_enc(x, arrs) for x in v]
    raise TypeError("save_out: cannot store a %s" % type(v).__name__)


def _dec(v, arrs):
    if isinstance(v, dict):
        if "__nd__" in v:
            return np.array(arrs[v["__nd__"]])
        if "__f__" in v:
            return float(v["__f__"].replace("Infinity", "inf").replace("NaN", "nan"))
        return {k: _dec(x, arrs) for k, x in v.items()}
    if isinstance(v, list):
        return [_dec(x, arrs) for x in v]
    return v


def _prefix(path):
    b = str(path)
    for suf in ("_run.json", "_run.npz"):
        if b.endswith(suf):
            return b[:-len(suf)]
    return b


def save_out(path, OUT):
    """Write a run's OUT (a dict: P, when, one dict per stage 's1'..'s5', ladder) as `path`_run.npz (every array,
    binary, exact) and `path`_run.json (the structure: plain numbers, lists and strings; an array is a marker naming
    its entry in the .npz).  `path` is the prefix, folder and tag (a trailing `_run.json` or `_run.npz` is dropped).
    Overwrites the two files (the driver saves after every stage; refusing a folder that holds a result is
    `check_free`'s, once, at the start).  Floats are written by repr, exact.  The file holds no machine path:
    P['outdir'] is written as its last component.  Returns (json path, npz path).  No MATLAB counterpart."""
    O = dict(OUT)
    if isinstance(O.get("P"), dict) and isinstance(O["P"].get("outdir"), str):
        O["P"] = dict(O["P"], outdir=os.path.basename(O["P"]["outdir"].replace("\\", "/").rstrip("/")))
    arrs = {}
    js = _enc(O, arrs)
    b = _prefix(path)
    pj, pz = b + "_run.json", b + "_run.npz"
    np.savez(pz, **arrs)
    with open(pj, "w", encoding="utf-8") as fh:
        json.dump(js, fh, indent=1, allow_nan=False)
    return pj, pz


def load_saved(path):
    """Read what `save_out` wrote (`path` = its prefix, or the path of the .json or .npz): the OUT dict.  An array
    comes back with its dtype and shape, a float, int, bool, None and a string as written, a list as a list; every
    number exactly (NaN and Infinity restored)."""
    b = _prefix(path)
    with open(b + "_run.json", encoding="utf-8") as fh:
        js = json.load(fh)
    with np.load(b + "_run.npz", allow_pickle=False) as z:
        arrs = {k: z[k] for k in z.files}
    return _dec(js, arrs)
