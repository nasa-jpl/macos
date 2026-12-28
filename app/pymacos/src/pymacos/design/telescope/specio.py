"""The two file forms of a Telescope's `spec`, and the reader of MATLAB's struct.

The spec is a dict with MATLAB's field names (rule 2 of specs/SPEC_D5_S1): struct = dict; struct array (`elt`,
`mirrors`, `folds`, `holes`) = list of dicts; an absent field = an absent key; `[]` in an element's `pole`, `nrm`,
`ap`, `ap_rect`, `asph`, `freeform` = None; number = float (int for `model_size`, `sampling`, `derived['N']`);
logical = bool; row vector = float array of shape (n,); `field_points` shape (N, 2); text = str; cell of text =
list of str.

ONE table (`TABLE`) says what each key is.  scipy's reader loses MATLAB's shapes (a struct array of one, a cell
of one text, a 1 x 2 `field_points`, the integer class a v7 file gives to a double that holds an integer, and the
logical class); the table restores them.  A key the table does not know is an error, so that a later slice's new
field is not passed through unseen: the later slice adds the key here.

The JSON file is `{"format": "pydesign.telescope.spec", "version": 1, "spec": {...}}`, strict JSON: NaN, Inf and
-Inf are the strings "NaN", "Infinity", "-Infinity".
"""
import json
import math

import numpy as np
import scipy.io

from ..errors import DesignError

FORMAT = "pydesign.telescope.spec"
VERSION = 1

# --- the table.  A kind is a string, or ('struct', sub-table), ('structarr', sub-table), ('optstruct', sub-table)
_ELT = {
    "name": "text", "kind": "text", "Vpt": "vec", "psi": "vec", "Kr": "num", "Kc": "num", "ap_r": "num",
    "provenance": "text", "zElt": "num",
    "pole": "optvec", "nrm": "optvec", "ap": "optvec", "ap_rect": "optvec", "asph": "optvec",
    "freeform": ("optstruct", {"modes": "vec", "coef": "vec", "type": "text", "lmon": "optnum"}),
}
_DERIVED = {
    # two-mirror (resolve_, TEL 3701)
    "f": "num", "f1": "num", "m": "num", "beta": "num", "R1": "num", "R2": "num", "sep": "num", "bfd": "num",
    "k": "num", "p": "num", "K1": "num", "K2": "num",
    # N-mirror (resolve_nmirror_, seen in the stored specs; slice S2 owns them)
    "N": "int", "R": "vec", "K": "vec", "t": "vec", "z": "vec", "EFL": "num", "fnum": "num", "t_focus": "num",
    "mag": "num", "u_out": "num", "exit_dia": "num", "iface_dist": "num",
    "Vpt": "mat3", "psi": "mat3", "tilt_deg": "vec", "folded": "bool",
}
# The optimizer's state (obj.spec.opt, TEL 1351 and 1688; written by slices S6 and later, read by emit_ of S3).
# `tol` is [] when the user gave none (TEL 1164) -> None; `zern_modes` is a cell of row vectors (TEL 1693).
# `fields` is 0 x 3 when there is no off-axis field (TEL 1334 to 1339); `dof_mask` is the user's `dofs`, declared
# (:,8) at TEL 1168, so it can have several rows.  A matrix kind names its column count ("mat3", "mat8"), so that
# an empty one keeps its shape through JSON and a single row read from MATLAB is 1 x n.
_MAT_COLS = {"mat3": 3, "mat8": 8}                     # a matrix of N rows and this many columns
_OPT = {
    "target": "text", "wf_elt": "num", "max_iters": "num", "tol": "optnum", "fields": "mat3", "weights": "vec",
    "var_elts": "vec", "dof_mask": "mat8", "dof_rows": "mat8", "fex": "bool", "asph_elts": "vec", "asph_terms": "vec",
    "zern_elts": "vec", "zern_modes": "veclist",
}
_XPRES = {"vpt": "vec", "miss_m": "num", "mag": "num", "offset_m": "num", "chief_dir": "vec", "dist_m": "num",
          "iface_vpt": "vec", "iface_psi": "vec", "placed": "bool"}
TABLE = {
    "source": "text", "family": "text", "model_size": "int", "wavelength": "num", "field_points": "arr2",
    "field_bias": "num", "aperture_decenter": "num", "sampling": "int",
    "in": ("struct", {"D": "num", "system_fnum": "num", "primary_fnum": "num", "BFD": "num"}),
    "derived": ("struct", _DERIVED),
    "elt": ("structarr", _ELT),
    "is_nmirror": "bool",
    "mirrors": ("structarr", {"name": "text", "R": "num", "t": "num", "derive": "bool", "tilt_deg": "num",
                              "convex": "bool", "conic": "num"}),
    "fp_name": "text", "fp_ap_r": "num", "base_sphere": "bool", "offaxis_section": "bool",
    "afocal": ("struct", {"name": "text", "dist": "num", "ap_r": "num", "aligned": "bool",
                          "pupil": ("struct", _XPRES)}),       # slice S5: exit_pupil's result (TEL 1007)
    "folds": ("structarr", {"name": "text", "after": "text", "dist": "num", "to": "vec", "ap_r": "num"}),
    "holes": ("structarr", {"name": "text", "r": "num"}),
    "declare_apertures": "textlist",
    "bandwidth": "vec",
    "rx_path": "text",
    "opt": ("struct", _OPT),                                  # slice S6 (optimize), S7 (optimize_freeform)
    "pupil": ("optstruct", {"img_elt": "num", "ep_elt": "num", "fp_elt": "num", "ep_vpt": "vec",
                            "ep_radius": "num"}),             # slice S5 (add_pupil, TEL 881)
    "trace_field": "vec",                                     # slice S4 (TEL 2049: [thx thy], rad)
}


def _unknown(path, key):
    return DesignError("pydesign:telescope:spec:unknownKey",
                       "spec key '%s' is not in the table of pymacos.design.telescope.specio (a later slice adds it)"
                       % (path + key))


def _bad(path, why):
    return DesignError("pydesign:telescope:spec:badValue", "spec field '%s': %s" % (path, why))


# --- MATLAB (scipy) -> forms of rule 2 ------------------------------------------------------------------------
def _unwrap(v):
    """A 1-element object array (a 1 x 1 struct array or cell, as scipy gives it without squeeze) -> its element."""
    while isinstance(v, np.ndarray) and v.dtype == object and v.size == 1:
        v = v.flat[0]
    return v


def _is_empty(v):
    return isinstance(v, np.ndarray) and v.size == 0


def _m_num(v, path):
    v = _unwrap(v)
    a = np.asarray(v)
    if a.size != 1:
        raise _bad(path, "expected one number, got %d" % a.size)
    return float(a.reshape(-1)[0])


def _m_vec(v, path):
    return np.asarray(_unwrap(v), dtype=float).reshape(-1).copy()


def _m_text(v, path):
    v = _unwrap(v)
    if isinstance(v, str):
        return v
    if isinstance(v, np.ndarray):
        if v.size == 0:
            return ""
        if v.size == 1:
            return str(v.reshape(-1)[0])
    raise _bad(path, "expected text")


def _is_mat_struct(v):
    return isinstance(v, scipy.io.matlab.mat_struct)


def _m_struct_dict(s, sub, path):
    out = {}
    for f in s._fieldnames:
        if f not in sub:
            raise _unknown(path, f)
        out[f] = _m_convert(getattr(s, f), sub[f], path + f)
    return out


def _m_convert(v, kind, path):
    if isinstance(kind, tuple):
        k, sub = kind
        if k == "struct":
            v = _unwrap(v)
            if not _is_mat_struct(v):
                raise _bad(path, "expected a struct")
            return _m_struct_dict(v, sub, path + ".")
        if k == "optstruct":
            v = _unwrap(v)
            if _is_empty(v):
                return None
            if not _is_mat_struct(v):
                raise _bad(path, "expected a struct or []")
            return _m_struct_dict(v, sub, path + ".")
        if k == "structarr":
            if _is_empty(v):
                return []
            if _is_mat_struct(v):
                items = [v]
            elif isinstance(v, np.ndarray) and v.dtype == object:
                items = [_unwrap(x) for x in v.reshape(-1)]
            else:
                raise _bad(path, "expected a struct array")
            return [_m_struct_dict(x, sub, path + "[].") for x in items]
    if kind == "num":
        return _m_num(v, path)
    if kind == "optnum":
        return None if _is_empty(_unwrap(v)) else _m_num(v, path)
    if kind == "veclist":
        v = _unwrap(v) if not (isinstance(v, np.ndarray) and v.dtype == object and v.size > 1) else v
        if isinstance(v, np.ndarray) and v.dtype == object:
            return [_m_vec(x, path) for x in v.reshape(-1)]
        return [_m_vec(v, path)]
    if kind == "int":
        return int(round(_m_num(v, path)))
    if kind == "bool":
        return bool(_m_num(v, path))
    if kind == "vec":
        return _m_vec(v, path)
    if kind == "optvec":
        return None if _is_empty(_unwrap(v)) else _m_vec(v, path)
    if kind == "arr2":
        a = np.asarray(_unwrap(v), dtype=float)
        if a.size % 2:
            raise _bad(path, "expected N x 2")
        return a.reshape(-1, 2).copy()
    if kind in _MAT_COLS:
        a = np.asarray(_unwrap(v), dtype=float)
        if a.size % _MAT_COLS[kind]:
            raise _bad(path, "expected N x %d" % _MAT_COLS[kind])
        return a.reshape(-1, _MAT_COLS[kind]).copy()
    if kind == "text":
        return _m_text(v, path)
    if kind == "textlist":
        if _is_empty(v):
            return []
        v = _unwrap(v) if not (isinstance(v, np.ndarray) and v.dtype == object and v.size > 1) else v
        if isinstance(v, str):
            return [v]
        if isinstance(v, np.ndarray) and v.dtype == object:
            return [_m_text(x, path) for x in v.reshape(-1)]
        return [_m_text(v, path)]
    raise AssertionError("unknown kind %r" % (kind,))


def spec_from_matlab(obj):
    """A MATLAB struct as scipy.io.loadmat gives it (struct_as_record=False; with or without squeeze_me) -> the
    spec in the forms of rule 2.  A key the table does not know is a DesignError."""
    obj = _unwrap(obj)
    if not _is_mat_struct(obj):
        raise _bad("spec", "expected a struct")
    return _m_struct_dict(obj, TABLE, "")


# --- forms of rule 2 -> JSON ----------------------------------------------------------------------------------
def _j_num(x):
    x = float(x)
    if math.isnan(x):
        return "NaN"
    if math.isinf(x):
        return "Infinity" if x > 0 else "-Infinity"
    return x


def _j_convert(v, kind, path):
    if isinstance(kind, tuple):
        k, sub = kind
        if k == "optstruct" and v is None:
            return None
        if k in ("struct", "optstruct"):
            return _j_dict(v, sub, path + ".")
        return [_j_dict(x, sub, path + "[].") for x in v]
    if kind == "num":
        return _j_num(v)
    if kind == "optnum":
        return None if v is None else _j_num(v)
    if kind == "veclist":
        return [[_j_num(x) for x in np.asarray(w, float).reshape(-1)] for w in v]
    if kind == "int":
        return int(v)
    if kind == "bool":
        return bool(v)
    if kind == "text":
        return str(v)
    if kind == "textlist":
        return [str(x) for x in v]
    if kind == "optvec" and v is None:
        return None
    if kind in ("vec", "optvec"):
        return [_j_num(x) for x in np.asarray(v, float).reshape(-1)]
    if kind == "arr2" or kind in _MAT_COLS:
        ncol = 2 if kind == "arr2" else _MAT_COLS[kind]
        return [[_j_num(x) for x in row] for row in np.asarray(v, float).reshape(-1, ncol)]
    raise AssertionError("unknown kind %r" % (kind,))


def _j_dict(d, table, path):
    out = {}
    for key, val in d.items():
        if key not in table:
            raise _unknown(path, key)
        out[key] = _j_convert(val, table[key], path + key)
    return out


def _from_json_num(x, path):
    if isinstance(x, str):
        if x in ("NaN", "Infinity", "-Infinity"):
            return float(x)
        raise _bad(path, "text '%s' where a number is expected" % x)
    return float(x)


def _r_convert(v, kind, path):
    if isinstance(kind, tuple):
        k, sub = kind
        if k == "optstruct" and v is None:
            return None
        if k in ("struct", "optstruct"):
            return _r_dict(v, sub, path + ".")
        return [_r_dict(x, sub, path + "[].") for x in v]
    if kind == "num":
        return _from_json_num(v, path)
    if kind == "optnum":
        return None if v is None else _from_json_num(v, path)
    if kind == "veclist":
        return [np.array([_from_json_num(x, path) for x in w], dtype=float) for w in v]
    if kind == "int":
        return int(v)
    if kind == "bool":
        return bool(v)
    if kind == "text":
        return str(v)
    if kind == "textlist":
        return [str(x) for x in v]
    if kind == "optvec" and v is None:
        return None
    if kind in ("vec", "optvec"):
        return np.array([_from_json_num(x, path) for x in v], dtype=float)
    if kind == "arr2":
        a = np.array([[_from_json_num(x, path) for x in row] for row in v], dtype=float)
        return a.reshape(-1, 2)
    if kind in _MAT_COLS:
        a = np.array([[_from_json_num(x, path) for x in row] for row in v], dtype=float)
        return a.reshape(-1, _MAT_COLS[kind])
    raise AssertionError("unknown kind %r" % (kind,))


def _r_dict(d, table, path):
    out = {}
    for key, val in d.items():
        if key not in table:
            raise _unknown(path, key)
        out[key] = _r_convert(val, table[key], path + key)
    return out


def _refuse_constant(name):
    raise DesignError("pydesign:telescope:spec:badJson", "the file is not strict JSON (found %s)" % name)


def spec_to_json_text(spec):
    """The JSON text of a spec (strict: allow_nan=False)."""
    doc = {"format": FORMAT, "version": VERSION, "spec": _j_dict(spec, TABLE, "")}
    return json.dumps(doc, allow_nan=False, indent=1) + "\n"


def spec_from_json_text(text):
    doc = json.loads(text, parse_constant=_refuse_constant)
    if not isinstance(doc, dict) or doc.get("format") != FORMAT:
        raise DesignError("pydesign:telescope:spec:format", "not a %s file" % FORMAT)
    if doc.get("version") != VERSION:
        raise DesignError("pydesign:telescope:spec:version",
                          "spec file version %r is not supported (this reader knows %d)"
                          % (doc.get("version"), VERSION))
    return _r_dict(doc["spec"], TABLE, "")


def write_spec(spec, path):
    """Write a spec as JSON.  A path ending in .mat is refused (Python does not write MATLAB's file)."""
    path = str(path)
    if path.lower().endswith(".mat"):
        raise DesignError("pydesign:telescope:save_spec:mat",
                          "save_spec writes JSON; a .mat name is refused (%s)" % path)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(spec_to_json_text(spec))


def read_spec(path):
    """Read a spec: MATLAB's .mat (a variable `spec`, as save_spec of TEL line 738 writes it) when the path ends in
    .mat, else the JSON."""
    path = str(path)
    if path.lower().endswith(".mat"):
        S = scipy.io.loadmat(path, squeeze_me=True, struct_as_record=False, variable_names=["spec"])
        if "spec" not in S:
            raise DesignError("pydesign:telescope:spec:novar", "no variable 'spec' in %s" % path)
        return spec_from_matlab(S["spec"])
    with open(path, "r", encoding="utf-8") as fh:
        return spec_from_json_text(fh.read())
