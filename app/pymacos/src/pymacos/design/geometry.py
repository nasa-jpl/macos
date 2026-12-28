"""The geometry file of the telescope searches: one writer and one reader.

Three template searches (`tma_centered_fold_search`, `tma_unobscured_search`, `tma_3plus1_aoi_search`) end by
saving the geometry they chose, and three scripts (`tma_centered_foldfp`, `tma_unobscured`,
`tma_3plus1_optimize`) read it.  MATLAB saves the struct `chosen` (and, in the 3+1 search, the struct array
`hist`) in a `.mat`; here `write_geometry` writes the same content as a `.json`, and `read_geometry` reads that
or MATLAB's own `.mat`, so that a Python script can follow a MATLAB search and the other way round.

JSON holds what MATLAB's workspace holds: a struct is an object, a struct array a list of objects, a vector a
list of numbers, a text a string, a logical `true` / `false`.  NaN, Inf and -Inf are the strings `"NaN"`,
`"Infinity"`, `"-Infinity"` (as the spec files of `pymacos.design.telescope` write them), because standard JSON has
no such numbers.

What `read_geometry` returns is the same from either file: a dict with `chosen` (a dict) and, where the file
has it, `hist` (a list of dicts).  Every number is a float (a whole-valued double is a float, as MATLAB's class
is: the `.mat` is read with `mat_dtype=True`, which also keeps a logical a bool), a vector a 1-D float array
(a logical vector a 1-D bool array), a 2-D matrix a 2-D float array (rows as MATLAB's), a text a str (the empty
text `''` is the empty str).

MATLAB cannot tell some things apart, so neither does the reader: a one-element vector is a scalar (a float, or
a bool for a logical), a 1 x n or n x 1 matrix a vector, and a struct array of one element a struct (a dict).  Only
the top-level `hist` is forced to a list (a list of one dict, an empty list for an empty array): it is a struct
array by its role.

The text `"NaN"`, `"Infinity"` or `"-Infinity"` cannot be told from the number in JSON, so `write_geometry`
raises ValueError for a str with one of those three values.
"""
import json
import math

import numpy as np

__all__ = ['write_geometry', 'read_geometry']

_SPECIAL = {'NaN': math.nan, 'Infinity': math.inf, '-Infinity': -math.inf}


def _to_json(v):
    """A Python or numpy value as JSON-ready: dict, list, str, bool, int, float (a NaN or an infinity a string)."""
    if isinstance(v, dict):
        return {str(k): _to_json(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_to_json(x) for x in v]
    if isinstance(v, np.ndarray):
        return _to_json(v.tolist())
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, (int, np.integer)):
        return int(v)
    if isinstance(v, (float, np.floating)):
        v = float(v)
        if math.isnan(v):
            return 'NaN'
        if math.isinf(v):
            return 'Infinity' if v > 0 else '-Infinity'
        return v
    if isinstance(v, str) and v in _SPECIAL:
        raise ValueError("the text %r cannot be told from the number of that name in the JSON geometry file" % v)
    return v


def write_geometry(path, chosen, hist=None):
    """Write `chosen` (a dict) and, when given, `hist` (a list of dicts) as the JSON geometry file `path`.

    `hist` is optional, as it is in MATLAB, where the 3+1 search saves it beside `chosen` and its reader uses
    `chosen` only.  Numpy arrays are written as lists; NaN, Inf and -Inf as the strings `"NaN"`, `"Infinity"`,
    `"-Infinity"` (`read_geometry` turns them back)."""
    doc = {'chosen': _to_json(chosen)}
    if hist is not None:
        doc['hist'] = _to_json(hist)
    with open(path, 'w', encoding='utf-8') as fh:
        json.dump(doc, fh, indent=1, allow_nan=False)
        fh.write('\n')


def _from_json(v):
    """JSON value -> Python value, as MATLAB's file reads: a list of one element is that element (MATLAB cannot
    tell a one-element vector from a scalar, nor a struct array of one from a struct); a list of numbers (and the
    strings NaN / Infinity / -Infinity) a float array, of bools a bool array, of equal-length vectors of one kind a
    2-D array; a list of anything else a list.  An integer is a float (a bool stays a bool), a NaN string a NaN."""
    if isinstance(v, dict):
        return {k: _from_json(x) for k, x in v.items()}
    if isinstance(v, list):
        w = [_from_json(x) for x in v]
        if not w:
            return np.zeros(0)
        if len(w) == 1:
            return w[0]
        if all(isinstance(x, bool) for x in w):
            return np.array(w, dtype=bool)
        if all(isinstance(x, float) for x in w):
            return np.array(w, dtype=float)
        if all(isinstance(x, np.ndarray) and x.ndim >= 1 for x in w) and len({x.shape for x in w}) == 1:
            if all(x.dtype == bool for x in w) or all(x.dtype == float for x in w):
                return np.array(w)
        return w
    if isinstance(v, str) and v in _SPECIAL:
        return _SPECIAL[v]
    if isinstance(v, bool):
        return v
    if isinstance(v, (int, float)):
        return float(v)
    return v


def _from_mat(v):
    """A value read by `scipy.io.loadmat(squeeze_me=True, struct_as_record=False, mat_dtype=True)` as the Python
    value of the same content: a struct a dict, a struct array of more than one element a list of dicts, a number
    array a float array (2-D stays 2-D), a scalar a float, a logical a bool (a vector a bool array), a text a str."""
    if hasattr(v, '_fieldnames'):
        return {k: _from_mat(getattr(v, k)) for k in v._fieldnames}
    if isinstance(v, np.ndarray) and v.dtype == object:
        return [_from_mat(x) for x in v.reshape(-1)]
    if isinstance(v, np.ndarray) and v.ndim == 0:
        v = v.item()
    if isinstance(v, np.ndarray) and v.dtype.kind == 'U' and v.size == 0:
        return ''                                  # MATLAB's '' (scipy gives an empty char array)
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, (int, float, np.integer, np.floating)):
        return float(v)
    if isinstance(v, np.ndarray) and v.dtype.kind in 'iuf':
        return v.astype(float)
    if isinstance(v, np.ndarray) and v.dtype.kind == 'b':
        return v.astype(bool)
    return v


def _hist_list(h):
    """`hist` as a list of dicts: one struct is a list of one, an empty array an empty list."""
    if isinstance(h, dict):
        return [h]
    if isinstance(h, np.ndarray) and h.size == 0:
        return []
    return h


def read_geometry(path):
    """The geometry file `path` as `{'chosen': dict}` and, when the file holds it, `'hist': list of dicts`.

    `path` is the `.json` of `write_geometry` or MATLAB's `.mat` (any other ending is read as JSON).  A file that
    is not there raises FileNotFoundError.  Both kinds give the same Python values (see the module text)."""
    path = str(path)
    if path.lower().endswith('.mat'):
        import scipy.io
        d = scipy.io.loadmat(path, squeeze_me=True, struct_as_record=False, mat_dtype=True)
        out = {'chosen': _from_mat(d['chosen'])}
        if 'hist' in d:
            out['hist'] = _hist_list(_from_mat(d['hist']))
        return out
    with open(path, 'r', encoding='utf-8') as fh:
        out = _from_json(json.load(fh))
    if 'hist' in out:
        out['hist'] = _hist_list(out['hist'])
    return out
