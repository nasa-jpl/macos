"""Step D8a: MATLAB's `macos.design.glass` (app/mmacos/src/+macos/+design/glass.m): the refractive index of a catalog
glass from the ENGINE's own table.

`glass(name, lambda_nm, file="")` returns `(n, S)`, MATLAB's `[n, S] = macos.design.glass(name, lambda_nm, 'file', f)`.
Wavelengths are in nm; the Sellmeier coefficients are Schott's (C in um^2).  `name` is text (a catalog name, matched
EXACTLY and case-insensitively; 'air' is 1), a number >= 1 (a fixed, non-dispersive index) or a dict with `name`,
`B`, `C` (MATLAB's struct row).  `n` has the shape of `lambda_nm` (a float for a scalar).  `S` is a dict with
MATLAB's fields `name`, `B`, `C`, `file`.

The table is the file the engine reads: `$MACOS_HOME/macos_glass_list.txt` when that exists, else
`<paths.repo()>/data/macos_glass_list.txt`.  It is read once per path (a module-level cache, as MATLAB's
`persistent`).  MATLAB reads it with `textscan(fid, '%s %f %f %f %f %f %f %*[^\\n]')`; `_textscan_table` below
reproduces what that call did with the six stored cases of ref/d8/d8_ref.mat (`glass.table`, `glass.tables`):

  * a row is a name and six numbers; the rest of the line (any further words) is ignored;
  * blank lines are skipped, and the last line needs no newline;
  * a row with fewer than seven words is read with NaN for the missing numbers, and is then dropped (a row is kept
    only when its name is not empty and its six numbers are all finite);
  * a word in a number position that is not a number (a comment line `% a comment`) STOPS the reading there: the
    rows after it are not read (the stored table that begins with a comment line holds no glass at all);
  * NaN and Inf are numbers (the row is read and then dropped as not finite); a D exponent (1.2D0) is read as E.
What the six cases do not show is listed in the report of step D8a as NOT PINNED (the case of `d`/`D`, a stop at a
short row whose last word is not a number, other spellings of Inf).
"""
import math
import os
import re

import numpy as np

from . import paths
from .errors import DesignError
from .mltext import sprintf

_CACHE = {}                                   # MATLAB's persistent containers.Map: path -> table dict

_NUM = re.compile(r'^[+-]?(\d+\.?\d*|\.\d+)([eEdD][+-]?\d+)?$')
_SPEC = re.compile(r'^[+-]?(nan|inf)$', re.I)


def _must_be_positive_arg(x, position):
    """`{mustBePositive}` of an `arguments` block: every element > 0 (a NaN fails).  Text as MATLAB's, position 1-based."""
    a = np.asarray(x, dtype=float)
    if not bool(np.all(a > 0)):
        raise DesignError("MATLAB:validators:mustBePositive",
                          "Invalid argument at position %d. Value must be positive." % position)


def _num(tok):
    """A word as textscan's %f reads it (a D exponent is E), or None when it is not a number."""
    if _NUM.match(tok):
        return float(re.sub(r'[dD]', 'e', tok))
    if _SPEC.match(tok):
        return float(tok.lower())
    return None


def _textscan_table(text):
    """The rows `textscan(fid, '%s %f %f %f %f %f %f %*[^\\n]')` returns for `text`, as (names, coef) after the
    filter `~isempty(name) & all(isfinite(coef), 2)` of glass.m (see the module text for the rules)."""
    names = []
    coef = []
    for line in re.split(r'\r\n|\n|\r', text):
        toks = [t for t in re.split(r'[ \t\b]+', line) if t != ""]
        if not toks:
            continue
        row = []
        stop = False
        for tok in toks[1:7]:
            v = _num(tok)
            if v is None:
                stop = True
                break
            row.append(v)
        if stop:
            break
        row = row + [math.nan] * (6 - len(row))
        if all(math.isfinite(v) for v in row):
            names.append(toks[0])
            coef.append(row)
    return names, np.array(coef, dtype=float).reshape(-1, 6)


def _default_file():
    """glass.m `default_file_`: $MACOS_HOME/macos_glass_list.txt if it exists, else <repo>/data/macos_glass_list.txt."""
    h = os.environ.get("MACOS_HOME", "")
    if h and os.path.isfile(os.path.join(h, "macos_glass_list.txt")):
        return os.path.join(h, "macos_glass_list.txt")
    return os.path.join(paths.repo(), "data", "macos_glass_list.txt")


def table_(file=""):
    """glass.m `table_`: the table of `file` (default file when empty) as a dict `names` (list), `coef` (n x 6), `file`;
    read once per path."""
    if not file:
        file = _default_file()
    if file in _CACHE:
        return _CACHE[file]
    if not os.path.isfile(file):
        raise DesignError("", sprintf("macos.design.glass: glass table %s not found (set MACOS_HOME to the directory "
                                      "that holds macos_glass_list.txt)", file))
    with open(file, "rb") as fh:
        text = fh.read().decode("latin-1")
    names, coef = _textscan_table(text)
    T = {"names": names, "coef": coef, "file": file}
    _CACHE[file] = T
    return T


def sellmeier_(B, C, lambda_nm):
    """glass.m `sellmeier_`: n from n^2 = 1 + sum_k B(k) L2/(L2 - C(k)), L2 = (lambda_um)^2, the three terms added in
    a loop, one after the other.  `lambda_nm` in nm (float or array); returns the same shape."""
    lam = np.asarray(lambda_nm, dtype=float)
    x = lam * 1e-3
    L2 = x * x                                              # .^2
    n2 = 1.0
    with np.errstate(all="ignore"):
        for k in range(3):
            n2 = n2 + (float(B[k]) * L2) / (L2 - float(C[k]))
        n = np.sqrt(n2)
    return float(n) if np.ndim(n) == 0 else n


def _is_number(x):
    return isinstance(x, (int, float, np.integer, np.floating)) and not isinstance(x, (bool, np.bool_)) or \
        (isinstance(x, np.ndarray) and x.dtype.kind in "iuf")


def glass(name, lambda_nm, file=""):
    """MATLAB `[n, S] = macos.design.glass(name, lambda_nm, 'file', file)` (glass.m).  `lambda_nm` in nm, positive
    (float or array: `n` has its shape).  Returns `(n, S)`; `S` has `name`, `B` (1x3), `C` (1x3), `file`.
    Refusals: `MATLAB:validators:mustBePositive` (the wavelength), '' (the asserts on `name`),
    `macos:design:glass:unknown` (a name the table does not carry).  Reads the table by `table_`."""
    _must_be_positive_arg(lambda_nm, 2)
    lam = np.asarray(lambda_nm, dtype=float)
    if not isinstance(file, str):
        raise DesignError("MATLAB:validation:UnableToConvert", "Invalid value for 'file' argument. Value must be text.")
    if isinstance(name, dict):
        ok = all(k in name for k in ("name", "B", "C")) and np.size(name["B"]) == 3 and np.size(name["C"]) == 3
        if not ok:
            raise DesignError("", "macos.design.glass: a glass row is struct('name', .., 'B', [1x3], 'C', [1x3])")
        B = np.asarray(name["B"], dtype=float).reshape(-1)
        C = np.asarray(name["C"], dtype=float).reshape(-1)
        n = sellmeier_(B, C, lambda_nm)
        S = {"name": str(name["name"]), "B": B, "C": C, "file": "(row given)"}
        return n, S
    if _is_number(name):
        a = np.asarray(name, dtype=float)
        if not (a.size == 1 and float(a.reshape(-1)[0]) >= 1):
            raise DesignError("", "macos.design.glass: a numeric index must be a scalar >= 1")
        v = float(a.reshape(-1)[0])
        n = v * np.ones(lam.shape)
        n = float(n) if np.ndim(n) == 0 else n
        return n, {"name": sprintf("n=%.10g", v), "B": np.zeros(0), "C": np.zeros(0), "file": ""}
    if not isinstance(name, str):
        raise DesignError("", "macos.design.glass: NAME must be a glass name or a numeric index")
    if name.lower() == "air":
        n = np.ones(lam.shape)
        n = float(n) if np.ndim(n) == 0 else n
        return n, {"name": "air", "B": np.zeros(0), "C": np.zeros(0), "file": ""}
    T = table_(file)
    i = None
    for q, nm in enumerate(T["names"]):
        if nm.lower() == name.lower():
            i = q
            break
    if i is None:
        raise DesignError("macos:design:glass:unknown", sprintf(
            "macos.design.glass: %s is not in %s (%d glasses; names are exact, e.g. N-BK7, SF6, F2, CaF2)",
            name, T["file"], len(T["names"])))
    B = T["coef"][i, 0:3].copy()
    C = T["coef"][i, 3:6].copy()
    n = sellmeier_(B, C, lambda_nm)
    return n, {"name": T["names"][i], "B": B, "C": C, "file": T["file"]}
