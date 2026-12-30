"""Stage "budget": the Python counterpart of app/mmacos/design/runners/run_budget.m and the package
app/mmacos/src/+macos/+budget/.

A port, not a redesign: the same objects (an assembled model M, a group table, a spec, a covariance budget `rc`, a
Monte Carlo `rm`, a control stage, a metrology stage, a roll-up table, a coefficient struct) with the same fields and the
same formulas.  Every function quotes the MATLAB file and lines it ports.  The package is app/mmacos/src/+macos/+budget/,
the runner app/mmacos/design/runners/run_budget.m, the harvest helpers app/mmacos/src/+macos/piston.m and
app/mmacos/src/+macos/dwdx_trans_per_metre.m.

The method is Redding 2014 (SPIE): a properly formed RSS budget is a covariance analysis,
    var_g = trace(Pu D_g Sigma_g D_g' Pu') / nw = trace(Sigma_g (Pu D_g)'(Pu D_g)) / nw      (Gram form, app/mmacos/src/+macos/+budget/cov_budget.m:6-7)
and Monte Carlo gives the same answer when the assumptions match.  The kernel never forms a rays-by-rays matrix: it works
on the Gram G = Jk'Jk (Nz x Nz) and on Jk-sized products (app/mmacos/src/+macos/+budget/cov_budget.m:9-13).

Ported: read_spec (list of rows / dict of columns / CSV / a table of the MATLAB record read as a dict), assemble,
select_columns, spec_from_table, suggest_groups, covariance_model (iid normal / uniform / worstcase, full, psd), cov_budget,
mc_budget, project_control, project_met, mc_met, rollup, to_coef; run_budget (writes `<name>_budget.csv`, `.npz`, `.mat`
(v7), `_report.txt`, and the JSON payload a spreadsheet could be built from).

NOT ported: the SPOT metric (`dcdx`; the Python harvest has no centroid channel: NotImplementedError), the `dwdsurf` and
`dwdgrid` channels (the Python harvest of `run_sensitivities` is read by default for its rigid-body and figure channels
only; a channel list built by hand is accepted, and nothing here was checked against MATLAB for those two channels),
Excel and `.m` group tables (read_spec: CSV, rows, columns), a flat `save_dw_flat` file as input, `zernike_decomp`
(needs macos.noll_mode), the bar-chart figure (app/mmacos/design/runners/run_budget.m:174-188), and the spreadsheets:
`write_xlsx.m` and `write_workbook.m` (app/mmacos/src/+macos/+budget/) have no twin; no workbook is written.

Differences from MATLAB that are NOT faithful, all named:
  * `image_motion` (option of assemble / run_budget, OFF by default): MATLAB has no such option.  See `assemble`.
  * `cov_data` (option of spec_from_table): MATLAB's table path can never carry a covariance matrix
    (app/mmacos/src/+macos/+budget/spec_from_table.m:233 sets cov_data = [], so Cov = 'full'/'psd' in a table becomes iid,
    now with the warning budget:spec:covNoData, app/mmacos/src/+macos/+budget/spec_from_table.m:97-101); here a dict name -> matrix can be given, and then no warning.
  * A 'psd' covariance that is singular is sampled through an eigen-factor; MATLAB's chol
    (app/mmacos/src/+macos/+budget/covariance_model.m:51) errors.
  * Random streams: MATLAB's rng(1) Mersenne twister cannot be reproduced; Monte Carlo numbers agree with MATLAB's to the
    sampling scatter, never exactly.  The covariance numbers are MATLAB's to rounding.
  * run_budget writes `<name>_budget.npz` and `<name>_budget_wb.json` besides MATLAB's files, and the report line of the
    piston step adds "image motion removed (option)" when that option is on.
"""
import csv
import json
import math
import os
import re
import warnings
from collections import OrderedDict
from types import SimpleNamespace as NS

import numpy as np

REALMIN = float(np.finfo(float).tiny)


class BudgetWarning(UserWarning):
    """The warnings of app/mmacos/src/+macos/+budget/spec_from_table.m (id budget:spec) and of app/mmacos/src/+macos/+budget/spec_from_table.m:97-101 (id budget:spec:covNoData)."""


def _isnan(x):
    try:
        return bool(np.isnan(x))
    except TypeError:
        return False


# ------------------------------------------------------------------------------------------------------------------
# the group table: read_spec (app/mmacos/src/+macos/+budget/read_spec.m), canon_table_ (app/mmacos/src/+macos/+budget/spec_from_table.m:239-261)
# ------------------------------------------------------------------------------------------------------------------
NEED = ("Name", "Elements", "DOFs", "Modes", "Param", "Channel", "Dist", "Sigma", "Units", "Min", "Max", "Cov", "Control")
NUMERIC = ("Sigma", "Min", "Max")


def read_spec(src):
    """The canonical group table from a list of row dicts, a dict of columns, a `.csv` path, or a table already read.
    Port of app/mmacos/src/+macos/+budget/read_spec.m:24-47 (MATLAB reads table / struct array / .csv / .xlsx / .m; here: rows (a struct array), columns (a table), .csv;
    .xlsx and .m raise NotImplementedError) followed by canon_table_ (app/mmacos/src/+macos/+budget/spec_from_table.m:239-261): column names matched
    case-insensitively, a missing optional column added empty (NaN for Sigma, Min, Max).  Returns NS(rows, has_section)."""
    if isinstance(src, NS) and hasattr(src, "rows"):
        return src
    if isinstance(src, (str, os.PathLike)):
        p = str(src)
        ext = os.path.splitext(p)[1].lower()
        if ext == ".csv":
            with open(p, newline="") as f:
                rows = list(csv.DictReader(f))
        else:
            raise NotImplementedError(f"read_spec: '{ext}' tables are not ported (app/mmacos/src/+macos/+budget/read_spec.m:32-43 reads .xlsx and .m); "
                                      "use a .csv, a list of rows or a dict of columns")
    elif isinstance(src, dict):
        cols = {k: list(np.atleast_1d(v)) if not isinstance(v, (list, tuple)) else list(v) for k, v in src.items()}
        n = max(len(v) for v in cols.values())
        rows = [{k: v[i] for k, v in cols.items()} for i in range(n)]
    else:
        rows = [dict(r) for r in src]
    lut = {}
    for r in rows:
        for k in r:
            lut.setdefault(str(k).lower(), str(k))
    out = []
    for r in rows:
        d = {}
        for k in NEED:
            key = lut.get(k.lower())
            if key is not None and key in r:
                v = r[key]
            else:
                v = float("nan") if k in NUMERIC else ""
            if k in NUMERIC and isinstance(v, str):
                v = _tonum(v)
            d[k] = v
        skey = lut.get("section")
        if skey is not None:
            d["Section"] = r.get(skey, "")
        out.append(d)
    return NS(rows=out, has_section="section" in lut)


def _char(x):
    """app/mmacos/src/+macos/+budget/spec_from_table.m:263-268 char_: '' for missing / 'nan', else the stripped text."""
    if isinstance(x, (list, tuple)):                      # a cell element read from a MATLAB file
        x = x[0] if len(x) else ""
    if isinstance(x, np.ndarray):
        x = "" if x.size == 0 else (x.item() if x.size == 1 else x.ravel()[0])
    if x is None or _isnan(x):
        return ""
    if isinstance(x, (float, np.floating)) and float(x) == int(x):
        s = str(int(x))
    else:
        s = str(x).strip()
    return "" if s.lower() == "nan" else s


def _tonum(x):
    """app/mmacos/src/+macos/+budget/spec_from_table.m:270-274 tonum_."""
    if isinstance(x, (list, tuple)):
        x = x[0] if len(x) else float("nan")
    if isinstance(x, np.ndarray):
        x = x.item() if x.size == 1 else float("nan")
    if isinstance(x, (int, float, np.integer, np.floating)):
        return float(x)
    try:
        return float(str(x).strip())
    except ValueError:
        return float("nan")


# ------------------------------------------------------------------------------------------------------------------
# the harvest: channels (app/mmacos/src/+macos/+budget/assemble.m:101-246), piston (macos.piston), translations per metre (macos.dwdx_trans_per_metre)
# ------------------------------------------------------------------------------------------------------------------
_DOFMAP = {"Rx": 0, "Ry": 1, "Rz": 2, "Tx": 3, "Ty": 4, "Tz": 5}
_UNIT_M = {"m": 1.0, "cm": 1e-2, "mm": 1e-3, "um": 1e-6, "micron": 1e-6, "nm": 1e-9, "pm": 1e-12}


def deck_base_units(path):
    """(BaseUnits word, metres per BaseUnit) from the deck's `BaseUnits=` line (the engine's `cbm`)."""
    with open(path) as f:
        txt = f.read()
    t = re.search(r"(?m)^\s*BaseUnits=\s*(\w+)", txt)
    if not t:
        raise ValueError(f"{path}: no BaseUnits= line (pass cbm= and base_units=)")
    u = t.group(1).lower()
    if u not in _UNIT_M:
        raise ValueError(f"{path}: BaseUnits={u} is not one of {sorted(_UNIT_M)} (pass cbm=)")
    return u, _UNIT_M[u]


def _default_kind(ch, nz):
    """app/mmacos/src/+macos/+budget/assemble.m:209-218 default_kind_."""
    s = {"dwdx": "RigidBody", "dwdz": "MonZern", "dwdsurf": "Surf", "dwdgrid": "Grid"}.get(ch, "")
    return [s] * nz


def _parse_names(names, iElt, dof, mode, param, kind, ch):
    """app/mmacos/src/+macos/+budget/assemble.m:182-206 parse_names_: recover iElt / dof / mode / param from 'Elt K Rx', 'Elt K Z4', 'Elt K Kr', 'Source...'
    for the columns whose iElt is NaN.  ('Elt K MonZern4', the Python harvest's name for a MonZernike mode, is also read:
    mode 4; MATLAB's own struct carries .mode so never reaches this parse.)"""
    for j, nm in enumerate(names):
        if not _isnan(iElt[j]) or not nm:
            continue
        t = re.match(r"^Elt\s+(\d+)\s+(.*)$", nm)
        if t:
            iElt[j] = float(t.group(1))
            tag = t.group(2).strip()
            if tag in _DOFMAP:
                dof[j] = float(_DOFMAP[tag])
            else:
                z = re.match(r"^(?:Mon)?[Zz](?:ern)?(\d+)$", tag)
                if z:
                    mode[j] = float(z.group(1))
                elif tag.lower() in ("kr", "kc"):
                    param[j] = tag
        elif re.match(r"^Source", nm):
            iElt[j] = 0.0
    if ch == "dwdx" and all(not k for k in kind):
        kind[:] = _default_kind(ch, len(names))
    return iElt, dof, mode, param, kind


def make_channel(tag, J, names, iElt=None, dof=None, mode=None, param=None, map_idx=None, kind=None, w0=None,
                 cbm=1.0, base_units="", trans_output="", opd_piston="kept", row_group=None, opd_ref=""):
    """One channel record (what app/mmacos/src/+macos/+budget/assemble.m:139-179 channel_ extracts from a dw_d*_multi struct): J the stacked
    Jacobian (rows = fields stacked), per-column metadata (NaN / '' where unknown, then recovered from the names)."""
    J = np.array(J, float)
    nz = J.shape[1]
    names = [str(s) for s in names]

    def num(v):
        if v is None:
            return np.full(nz, np.nan)
        v = np.asarray(v, float).ravel()
        return v.copy() if v.size == nz else np.full(nz, np.nan)
    iElt, dof, mode, mp = num(iElt), num(dof), num(mode), num(map_idx)
    param = [str(s) for s in param] if param is not None and len(param) == nz else [""] * nz
    kind = [str(s) for s in kind] if kind is not None and len(kind) == nz else _default_kind(tag, nz)
    iElt, dof, mode, param, kind = _parse_names(names, iElt, dof, mode, param, kind, tag)
    return NS(tag=tag, J=J, names=names, iElt=iElt, dof=dof, mode=mode, param=param, map=mp, kind=kind,
              w0=None if w0 is None else np.asarray(w0, float).ravel(), cbm=float(cbm), base_units=str(base_units),
              trans_output=str(trans_output), opd_piston=str(opd_piston),
              row_group=None if row_group is None else np.asarray(row_group, int).ravel(), opd_ref=str(opd_ref))


def channels_from_harvest(h, cbm=None, base_units=None, channels=("dwdx", "dwdz")):
    """Channel records from the dict `pymacos.design.runners.run_sensitivities` returns (or `load_npz` reads): keys
    `<c>_J`, `<c>_names`, `<c>_w0`, `<c>_row_field` and `meta`.  The units of that harvest (runners/sensitivities.py):
    OPD in BaseUnits, rotations per rad, translations per BaseUnit (= MATLAB's trans_output 'base'), piston kept.
    `cbm` (metres per BaseUnit) defaults to the deck's BaseUnits= line (meta['deck'])."""
    meta = h.get("meta", {})
    if cbm is None:
        bu, cbm = deck_base_units(meta["deck"])
        base_units = base_units or bu
    out = []
    for c in channels:
        if c + "_J" not in h:
            continue
        out.append(make_channel(c, h[c + "_J"], list(h[c + "_names"]), w0=h.get(c + "_w0"), cbm=cbm,
                                base_units=base_units or "", trans_output="base" if c == "dwdx" else "",
                                opd_piston="removed" if meta.get("piston") == "remove" else "kept",
                                row_group=h.get(c + "_row_field"), opd_ref=meta.get("opd_ref", "")))
    if not out:
        raise ValueError("assemble: no sensitivity channels found in input")
    return out


def _has(o, k):
    """`isfield(o, k) && ~isempty(o.(k))` (app/mmacos/src/+macos/+budget/assemble.m:152)."""
    v = o.get(k) if isinstance(o, dict) else None
    return v is not None and np.size(v) > 0


def _cellstr(x, nz):
    """`getcell_` (app/mmacos/src/+macos/+budget/assemble.m:242-246): a list of nz strings, blanks when absent or of another length."""
    if x is None or np.size(x) == 0:
        return [""] * nz
    v = [x] if isinstance(x, str) else list(np.asarray(x, dtype=object).ravel())
    v = ["" if t is None else str(t) for t in v]
    return v if len(v) == nz else [""] * nz


def stacked_groups(i, j, n, field_table):
    """The field (0-based) of each stacked row of a multi-field harvest: the canvas tile of its (i, j) pixel is looked up in the
    harvest's field table (app/mmacos/src/+macos/piston.m:93-109, `stacked_groups_`: tr = floor((i - 1) / N), tc = floor((j - 1) / N),
    field_table = [dx dy tile_row tile_col]).  None when a row belongs to no field, as MATLAB's empty `g`."""
    i = np.asarray(i, float).ravel()
    j = np.asarray(j, float).ravel()
    tr = np.floor((i - 1) / n)
    tc = np.floor((j - 1) / n)
    g = np.zeros(i.size, int)
    ft = np.atleast_2d(np.asarray(field_table, float))
    for f in range(ft.shape[0]):
        g[(tr == ft[f, 2]) & (tc == ft[f, 3])] = f + 1
    return None if np.any(g == 0) else g - 1


def _row_group(o):
    """The field of every Jacobian row of a harvest struct (a dict): its `row_field` (1-based, as a saved record may carry it), else
    rebuilt from `indxall` (a struct with i, j; or the flat `indxall_i`, `indxall_j`), `field_table` and the tile size (the first
    `per_field_w_nom_2d`, or `tile_n`) as app/mmacos/src/+macos/piston.m:93-109 does; None when it cannot be."""
    if _has(o, "row_field"):
        return np.asarray(o["row_field"], int).ravel() - 1
    ix = o.get("indxall")
    if isinstance(ix, dict) and "i" in ix:
        i, j = ix["i"], ix["j"]
    elif _has(o, "indxall_i"):
        i, j = o["indxall_i"], o["indxall_j"]
    else:
        return None
    n = None
    if _has(o, "per_field_w_nom_2d"):
        m = o["per_field_w_nom_2d"]
        m = m[0] if isinstance(m, (list, tuple)) else m
        n = int(np.asarray(m).shape[0])
    elif _has(o, "tile_n"):
        n = int(o["tile_n"])
    if n is None or not _has(o, "field_table"):
        return None
    return stacked_groups(i, j, n, o["field_table"])


def channel_from_struct(o, default="dwdx"):
    """One channel record from a dw_d*_multi struct read as a dict (what app/mmacos/src/+macos/+budget/assemble.m:139-179 `channel_`
    extracts): the stacked Jacobian `dwdxall` (else `dwdx`), the per-column metadata the struct carries, and the channel found
    from the struct's own fields: `mode` -> dwdz, `param` -> dwdsurf, `map_idx` -> dwdgrid, `dof_idx` -> dwdx, else `default`
    (app/mmacos/src/+macos/+budget/assemble.m:154-164).  None when the struct has no Jacobian."""
    if _has(o, "dwdxall"):
        J = o["dwdxall"]
    elif _has(o, "dwdx"):
        J = o["dwdx"]
    else:
        return None
    J = np.asarray(J, float)
    if J.ndim == 1:
        J = J.reshape(-1, 1)
    nz = J.shape[1]
    tag = ("dwdz" if _has(o, "mode") else "dwdsurf" if _has(o, "param") else "dwdgrid" if _has(o, "map_idx")
           else "dwdx" if _has(o, "dof_idx") else default)
    w0 = o["w0_stacked"] if _has(o, "w0_stacked") else o["w_nom_vec"] if _has(o, "w_nom_vec") else None
    return make_channel(tag, J, _cellstr(o.get("channel_names"), nz), iElt=o.get("iElt"), dof=o.get("dof_idx"), mode=o.get("mode"),
                        param=_cellstr(o.get("param"), nz) if _has(o, "param") else None, map_idx=o.get("map_idx"),
                        kind=_cellstr(o.get("kind"), nz) if _has(o, "kind") else None, w0=w0,
                        cbm=float(np.asarray(o["cbm"]).ravel()[0]) if _has(o, "cbm") else 0.0,
                        base_units=_char(o.get("base_units", "")), trans_output=_char(o.get("trans_output", "")),
                        opd_piston=_char(o.get("opd_piston", "")) or "kept", row_group=_row_group(o),
                        opd_ref=_char(o.get("opd_ref", "")))


def channels_from_matlab(H):
    """Channel records from a MATLAB harvest read as a dict by `read_mat`: a dw_dx_multi struct as run_budget received it, with its
    own iElt, dof_idx, kind and channel_names (the record app/pymacos/tests/design/ref/chain/budget/ref_harvest.mat holds one,
    with the field of each row as `row_field`).  A struct with the fields ox / oz / os / og (a `<name>_sens.mat`) gives one
    record per channel it holds."""
    return channels_from_sens(H)


def channels_from_sens(sens, cbm=None, base_units=None):
    """The channel records of what MATLAB's assemble takes (app/mmacos/src/+macos/+budget/assemble.m:9-15, `load_sens_` :101-125):
      * a path to `<name>_sens.mat`: MATLAB's (the nested ox / oz / os / og structs) or this package's (the arrays of
        `run_sensitivities`), or to this package's `<name>_sens.npz`;
      * a struct (a dict) with the fields ox / oz / os / og, any of them empty;
      * a single dw_d*_multi struct (a dict that carries `dwdxall`);
      * the dict `run_sensitivities` returns (`cbm` and `base_units` as in `channels_from_harvest`);
      * a list of channel records (`make_channel`).
    Anything else raises budget:input, as MATLAB does."""
    if isinstance(sens, (str, os.PathLike)):
        p = str(sens)
        if os.path.splitext(p)[1].lower() == ".npz":
            from .sensitivities import load_npz
            sens = load_npz(p)
        else:
            sens = read_mat(p)
    if isinstance(sens, (list, tuple)) and sens and all(hasattr(c, "tag") and hasattr(c, "J") for c in sens):
        return list(sens)
    if isinstance(sens, dict):
        if any(k in sens for k in ("ox", "oz", "os", "og")):
            out = []
            for key, tag in (("ox", "dwdx"), ("oz", "dwdz"), ("os", "dwdsurf"), ("og", "dwdgrid")):
                o = sens.get(key)
                c = channel_from_struct(o, tag) if isinstance(o, dict) else None
                if c is not None:
                    out.append(c)
            if not out:
                raise ValueError("budget:empty no sensitivity channels found in input")
            return out
        if "dwdxall" in sens or "dwdx" in sens:
            c = channel_from_struct(sens, "dwdx")
            if c is None:
                raise ValueError("budget:empty no sensitivity channels found in input")
            return [c]
        if any(str(k).endswith("_J") for k in sens):
            return channels_from_harvest(sens, cbm=cbm, base_units=base_units)
    raise ValueError("budget:input unrecognized sensitivities input")


def _remove_rows(D, g):
    """macos.piston's local remove_rows_ (app/mmacos/src/+macos/piston.m:76-84): each column loses its mean over the finite rows of each group."""
    if D.size == 0:
        return D
    D = D.copy()
    if g is None:
        g = np.zeros(D.shape[0], int)
    ok = np.all(np.isfinite(D), axis=1)
    for k in np.unique(g):
        r = g == k
        if np.any(r & ok):
            D[r] = D[r] - D[r & ok].mean(axis=0)
    return D


def remove_image_motion(D, g, B):
    """Take a constant AND the image-motion basis out of every column, per field.  B is (2, nrows): per row, the two
    basis functions of that row's field (the wavefront change of a move of the image point in the detector's plane: the
    caller computes them from its optical model).  For each field (group of g) the finite rows r get the least-squares fit
    [1, B[0,r], B[1,r]] of every column removed (the wavefront split into piston, image motion and the rest).  Piston removal
    is the special case without B.  Returns the filtered matrix."""
    B = np.asarray(B, float)
    if B.shape != (2, D.shape[0]):
        raise ValueError(f"image_motion basis must be (2, {D.shape[0]}) = one column of two functions per Jacobian row, "
                         f"got {B.shape}")
    D = D.copy()
    ok = np.all(np.isfinite(D), axis=1)
    if g is None:
        g = np.zeros(D.shape[0], int)
    for k in np.unique(g):
        r = (g == k) & ok
        if not np.any(r):
            continue
        A = np.column_stack([np.ones(int(r.sum())), B[0, r], B[1, r]])
        c = np.linalg.lstsq(A, D[r], rcond=None)[0]
        D[r] = D[r] - A @ c
    return D


def image_motion_basis(per_field, row_group, n_rows):
    """Assemble the (2, nrows) basis from a dict {field index: (2, n_f) basis} and the rows' field index `row_group`
    (the rows of field f, in row order, take the columns of per_field[f] in order)."""
    B = np.full((2, n_rows), np.nan)
    for f, b in per_field.items():
        r = np.flatnonzero(np.asarray(row_group) == f)
        b = np.asarray(b, float)
        if b.shape != (2, r.size):
            raise ValueError(f"basis of field {f} has shape {b.shape}, the field has {r.size} rows")
        B[:, r] = b
    return B


def assemble(sens, metric="opd", trans_per_metre=True, piston="remove", image_motion=None, cbm=None, base_units=None):
    """Load sensitivity Jacobians into one metric-agnostic model.  Port of app/mmacos/src/+macos/+budget/assemble.m:43-98.

    sens: what `channels_from_sens` takes: a `<name>_sens.mat` or `.npz` path, a struct with ox / oz / os / og, a single
    dw_d*_multi struct, the dict `run_sensitivities` returns, or a list of channel records (make_channel).
    Steps per channel, in the order dwdx, dwdz, dwdsurf, dwdgrid (app/mmacos/src/+macos/+budget/assemble.m:54-85):
      1. metric 'opd': `macos.piston(o, piston)` (app/mmacos/src/+macos/+budget/assemble.m:62): 'remove' subtracts from every column its mean over each field's
         finite rows (app/mmacos/src/+macos/piston.m:47-84, rows assigned to fields by `row_group`); 'keep' changes nothing; a channel already
         'removed' is left alone (app/mmacos/src/+macos/piston.m:43-45).
      2. dwdx and trans_per_metre: `macos.dwdx_trans_per_metre` (app/mmacos/src/+macos/+budget/assemble.m:64-67): when trans_output is 'base', translation columns
         (dof >= 3) are multiplied by 1/cbm so a sigma in metres is unit-consistent (app/mmacos/src/+macos/dwdx_trans_per_metre.m:22-53).
      3. J = [J, Jc] (app/mmacos/src/+macos/+budget/assemble.m:70-77); keep = all rows finite (:88); G = Jk'Jk (:91).
    metric 'spot' is not ported (NotImplementedError).

    image_motion (OFF by default; MATLAB has NO such option): a (2, nrows) array (or a dict {field: (2, n_f)}, see
    image_motion_basis) of the per-field image-motion basis, taken out of every opd column together with piston before
    the budget (remove_image_motion).  Why it matters: an imager with a pointing / centroiding loop does not see a wavefront
    tilt as error, the image only moves; MATLAB's budget counts it (the library's piston step removes only the constant),
    so for a system where the image is held the budget over-states the tilt-like terms (a fit linear in pupil coordinates
    leaves a focus-like part for an inclined detector, hence the exact basis).
    Applied to every channel's J after the piston step; the model records M.image_motion = True."""
    if metric.lower() != "opd":
        raise NotImplementedError("assemble: metric 'spot' (dcdx) is not ported; the Python harvest has no centroid channel")
    if piston not in ("remove", "keep"):
        raise ValueError("piston must be 'remove' or 'keep'")
    sens = channels_from_sens(sens, cbm=cbm, base_units=base_units)
    order = {"dwdx": 0, "dwdz": 1, "dwdsurf": 2, "dwdgrid": 3}
    chans = sorted(sens, key=lambda c: order[c.tag])
    J = None
    w0 = None
    meta = NS(channel=[], iElt=np.empty(0), dof=np.empty(0), kind=[], mode=np.empty(0), param=[], map=np.empty(0), name=[])
    cbm_, bu_, trans_output = 1.0, "", ""
    for o in chans:
        Jc = o.J
        if o.row_group is not None and len(o.row_group) != Jc.shape[0]:
            raise ValueError("row_group must have one entry per Jacobian row")
        if piston == "remove" and o.opd_piston != "removed":
            Jc = _remove_rows(Jc, o.row_group)
        if image_motion is not None:
            B = image_motion_basis(image_motion, o.row_group, Jc.shape[0]) if isinstance(image_motion, dict) else image_motion
            Jc = remove_image_motion(Jc, o.row_group, B)
        if o.tag == "dwdx" and trans_per_metre:
            if o.trans_output == "base":
                if not o.cbm > 0:
                    raise ValueError("trans_output='base' harvest carries no cbm")
                t = o.dof >= 3                                   # NaN >= 3 is False, as in MATLAB
                f = 1.0 / o.cbm
                Jc = Jc.copy()
                Jc[:, t] = Jc[:, t] * f
            trans_output = "si"
        if J is None:
            J = Jc
            w0 = o.w0
        else:
            if Jc.shape[0] != J.shape[0]:
                raise ValueError(f"budget:rows channel {o.tag} has {Jc.shape[0]} rows, expected {J.shape[0]} (same field set?)")
            J = np.hstack([J, Jc])
        meta.channel += [o.tag] * Jc.shape[1]
        meta.iElt = np.concatenate([meta.iElt, o.iElt])
        meta.dof = np.concatenate([meta.dof, o.dof])
        meta.kind += list(o.kind)
        meta.mode = np.concatenate([meta.mode, o.mode])
        meta.param += list(o.param)
        meta.map = np.concatenate([meta.map, o.map])
        meta.name += list(o.names)
        if o.cbm:
            cbm_ = o.cbm
        if o.base_units:
            bu_ = o.base_units
    if J is None:
        raise ValueError("budget:empty no sensitivity channels found in input")
    keep = np.all(np.isfinite(J), axis=1)
    Jk = J[keep]
    M = NS(J=J, Jk=Jk, G=Jk.T @ Jk, keep=keep, nw=int(keep.sum()), w0=w0, meta=meta, cbm=cbm_, base_units=bu_,
           trans_output=trans_output, opd_piston="removed" if piston == "remove" else "kept",
           units=NS(cbm=cbm_, base_units=bu_, trans_output=trans_output, metric="opd"),
           harvest_opd_ref=(chans[0].opd_ref or "unrecorded"), image_motion=image_motion is not None)
    return M


# ------------------------------------------------------------------------------------------------------------------
# column selection and the spec (app/mmacos/src/+macos/+budget/select_columns.m, app/mmacos/src/+macos/+budget/spec_from_table.m)
# ------------------------------------------------------------------------------------------------------------------
def select_columns(meta, selector):
    """Logical column mask of a group's selector: the AND of every predicate present.  Port of app/mmacos/src/+macos/+budget/select_columns.m:33-60.
    selector: dict with any of channel, kind, iElt, dof, mode, param, map, name_rx."""
    nz = len(meta.channel)
    mask = np.ones(nz, bool)

    def in_list(vals, items):
        s = set(items)
        return np.array([v in s for v in vals], bool)

    def in_num(vals, items):
        return np.isin(np.asarray(vals, float), np.asarray(items, float))
    if selector.get("channel"):
        mask &= in_list(meta.channel, selector["channel"])
    if selector.get("kind"):
        mask &= in_list(meta.kind, selector["kind"])
    if selector.get("iElt") is not None and len(selector["iElt"]):
        mask &= in_num(meta.iElt, selector["iElt"])
    if selector.get("dof") is not None and len(selector["dof"]):
        mask &= in_num(meta.dof, selector["dof"])
    if selector.get("mode") is not None and len(selector["mode"]):
        mask &= in_num(meta.mode, selector["mode"])
    if selector.get("param"):
        mask &= in_list(meta.param, selector["param"])
    if selector.get("map") is not None and len(selector["map"]):
        mask &= in_num(meta.map, selector["map"])
    if selector.get("name_rx"):
        mask &= np.array([re.search(selector["name_rx"], n) is not None for n in meta.name], bool)
    return mask


def _resolve_elements(el, roles):
    """app/mmacos/src/+macos/+budget/spec_from_table.m:186-195."""
    if isinstance(el, (list, tuple, np.ndarray)) and not isinstance(el, str):
        v = np.asarray(el, float).ravel()
        return [float(x) for x in v if not np.isnan(x)]
    if isinstance(el, (int, float, np.integer, np.floating)):
        return [] if np.isnan(el) else [float(el)]
    s = str(el).strip()
    if s == "" or s.lower() == "all":
        return []
    if roles and s in roles:
        return [float(x) for x in np.atleast_1d(roles[s])]
    num = [_tonum(t) for t in re.findall(r"[-\d.]+", s)]
    if num and not any(np.isnan(num)):
        return num
    raise ValueError(f"budget:elements cannot resolve Elements \"{s}\" (no such role)")


_DOF_WORDS = {"tilt": [0, 1], "clock": [2], "clocking": [2], "decenter": [3, 4], "despace": [5], "piston": [5],
              "rx": [0], "ry": [1], "rz": [2], "tx": [3], "ty": [4], "tz": [5]}


def _resolve_dofs(d):
    """app/mmacos/src/+macos/+budget/spec_from_table.m:198-213 (words tilt clock decenter despace piston Rx..Tz or digits; unknown words ignored)."""
    if isinstance(d, (list, tuple, np.ndarray)) and not isinstance(d, str):
        return [float(x) for x in np.asarray(d, float).ravel() if not np.isnan(x)]
    if isinstance(d, (int, float, np.integer, np.floating)):
        return [] if np.isnan(d) else [float(d)]
    s = str(d).strip().lower()
    if not s:
        return []
    v = []
    for t in re.findall(r"[a-z]+|\d+", s):
        if t in _DOF_WORDS:
            v += _DOF_WORDS[t]
        elif re.fullmatch(r"\d+", t):
            v.append(int(t))
    return sorted(set(float(x) for x in v))


def _resolve_list(x):
    """app/mmacos/src/+macos/+budget/spec_from_table.m:216-225: '4-10', '11,13,15' or numeric."""
    if isinstance(x, (list, tuple, np.ndarray)) and not isinstance(x, str):
        return [float(t) for t in np.asarray(x, float).ravel() if not np.isnan(t)]
    if isinstance(x, (int, float, np.integer, np.floating)):
        return [] if np.isnan(x) else [float(x)]
    s = str(x).strip()
    if not s:
        return []
    t = re.fullmatch(r"(\d+)\s*-\s*(\d+)", s)
    if t:
        return [float(i) for i in range(int(t.group(1)), int(t.group(2)) + 1)]
    return [float(t) for t in re.findall(r"\d+", s)]


def _selector(row, roles):
    """app/mmacos/src/+macos/+budget/spec_from_table.m:158-183."""
    sel = {}
    elv = _resolve_elements(row["Elements"], roles)
    if elv:
        sel["iElt"] = elv
    dv = _resolve_dofs(row["DOFs"])
    if dv:
        sel["dof"] = dv
    mv = _resolve_list(row["Modes"])
    if mv:
        sel["mode"] = mv
    pv = _char(row["Param"])
    if pv:
        sel["param"] = [pv]
    chv = _char(row["Channel"])
    if chv:
        sel["channel"] = [chv]
    elif mv:
        sel["channel"] = ["dwdz"]
    elif pv:
        sel["channel"] = ["dwdsurf"]
    elif dv:
        sel["channel"] = ["dwdx"]
    return sel


def _stat(row):
    """app/mmacos/src/+macos/+budget/spec_from_table.m:228-236."""
    g = NS(sigma=_tonum(row["Sigma"]), units=_char(row["Units"]), dist=_char(row["Dist"]) or "normal",
           cov=_char(row["Cov"]) or "iid", cov_data=None, range=[_tonum(row["Min"]), _tonum(row["Max"])])
    return g


def spec_from_table(T, M, roles=None, wfs_sigma=None, act_sigma=None, cov_data=None):
    """Resolve a group table into a validated spec.  Port of app/mmacos/src/+macos/+budget/spec_from_table.m:52-120.
    Each group gets .name .selector .cols (bool mask over M's columns) .cm (covariance_model) .is_control .stage .section;
    warns (BudgetWarning) on a group that selects no columns, on columns claimed twice and on unclaimed columns.
    wfs_sigma: (sigma, units) or a number in nm (app/mmacos/src/+macos/+budget/spec_from_table.m:123-134); act_sigma: rows (name, sigma, units) (:137-155).
    cov_data: {group name: matrix}, an extension (see the module docstring).
    A group whose Cov is full or psd and that has no matrix in cov_data warns (budget:spec:covNoData) and is treated as iid."""
    T = read_spec(T)
    nz = len(M.meta.channel)
    assigned = np.zeros(nz, bool)
    noverlap = 0
    groups = []
    names = []
    for r, row in enumerate(T.rows):
        g = NS()
        g.name = _char(row["Name"])
        if not g.name:
            raise ValueError(f"budget:spec row {r + 1} has empty Name")
        if g.name in names:
            raise ValueError(f"budget:spec duplicate group name \"{g.name}\"")
        names.append(g.name)
        sel = _selector(row, roles or {})
        cols = select_columns(M.meta, sel)
        if not cols.any():
            warnings.warn(f"group \"{g.name}\" selects no columns", BudgetWarning)
        noverlap += int((cols & assigned).sum())
        assigned |= cols
        g.selector, g.cols = sel, cols
        g.is_control = bool(_char(row["Control"]))
        g.stage = _char(row["Control"]).lower()
        g.section = "Optics"
        if T.has_section:
            sv = _char(row.get("Section", ""))
            if sv:
                g.section = sv
        gg = _stat(row)
        gg.name = g.name
        if cov_data and g.name in cov_data:
            gg.cov_data = np.asarray(cov_data[g.name], float)
        if gg.cov.lower() in ("full", "psd") and gg.cov_data is None:        # app/mmacos/src/+macos/+budget/spec_from_table.m:97-101
            warnings.warn('budget:spec:covNoData group "%s": Cov = %s, but a table carries no covariance matrix -- '
                          'the group is treated as iid' % (g.name, gg.cov), BudgetWarning)
        g.cm = covariance_model(gg, M, cols)
        groups.append(g)
    if noverlap > 0:
        warnings.warn(f"{noverlap} column(s) claimed by more than one group (double-counted)", BudgetWarning)
    orphans = np.flatnonzero(~assigned)
    if orphans.size:
        warnings.warn(f"{orphans.size} Jacobian column(s) claimed by no group", BudgetWarning)
    spec = NS(groups=groups, assigned=assigned, orphans=orphans, noverlap=noverlap)
    spec.wfs = _wfs(wfs_sigma, M)
    spec.act = _act(act_sigma, groups, M)
    return spec


def _wfs(x, M):
    """app/mmacos/src/+macos/+budget/spec_from_table.m:123-134: the WFS noise per wavefront sample -> native BaseUnit."""
    if x is None:
        return None
    if isinstance(x, (int, float, np.integer, np.floating)):
        x = (x, "nm")
    s, u = float(x[0]), str(x[1])
    g = NS(name="WFS", sigma=s, units=u, dist="normal", cov="iid", cov_data=None, range=[np.nan, np.nan])
    fake = NS(cbm=M.cbm, meta=NS(channel=["dwdz"], dof=np.array([np.nan]), param=[""]))
    cm = covariance_model(g, fake, np.array([True]))
    return NS(sigma=cm.sigma_native, sigma_eng=s, units=u, per_eng=cm.per_eng)


def _act(x, groups, M):
    """app/mmacos/src/+macos/+budget/spec_from_table.m:137-155: one actuator-noise record per control group named in x."""
    a = []
    if x is None:
        return a
    if isinstance(x, dict):                                    # a table: Name / Sigma / Units columns (any case)
        lut = {str(k).lower(): k for k in x}
        x = list(zip(np.atleast_1d(x[lut["name"]]), np.atleast_1d(x[lut["sigma"]]), np.atleast_1d(x[lut["units"]])))
    for row in x:
        if isinstance(row, dict):                              # a list of Name / Sigma / Units rows
            lut = {str(k_).lower(): k_ for k_ in row}
            row = (row[lut["name"]], row[lut["sigma"]], row[lut["units"]])
        gname = str(row[0])
        k = next((i for i, g in enumerate(groups) if g.name == gname), None)
        if k is None:
            raise ValueError(f"budget:act act_sigma names no group \"{gname}\"")
        if not groups[k].is_control:
            raise ValueError(f"budget:act act_sigma group \"{gname}\" is not a control group (Control column empty)")
        g = NS(name=gname + " Actuator", sigma=float(row[1]), units=str(row[2]), dist="normal", cov="iid", cov_data=None,
               range=[np.nan, np.nan])
        cm = covariance_model(g, M, groups[k].cols)
        a.append(NS(name=g.name, group=gname, cols=groups[k].cols, cm=cm))
    return a


# ------------------------------------------------------------------------------------------------------------------
# the covariance model (app/mmacos/src/+macos/+budget/covariance_model.m)
# ------------------------------------------------------------------------------------------------------------------
def _angle_to_rad(u):
    """app/mmacos/src/+macos/+budget/covariance_model.m:132-141."""
    t = {"rad": 1.0, "radian": 1.0, "radians": 1.0, "mrad": 1e-3, "urad": 1e-6, "microrad": 1e-6, "nrad": 1e-9,
         "arcsec": math.pi / 180 / 3600}
    if u not in t:
        raise ValueError(f"budget:unit unknown angle unit \"{u}\"")
    return t[u]


def _length_to_m(u):
    """app/mmacos/src/+macos/+budget/covariance_model.m:143-152."""
    t = dict(_UNIT_M, metre=1.0, meter=1.0)                      # the words of covariance_model.m:145
    if u not in t:
        raise ValueError(f"budget:unit unknown length unit \"{u}\"")
    return t[u]


def _to_native(x, units, cls, cbm):
    """app/mmacos/src/+macos/+budget/covariance_model.m:115-130: an engineering value in the column's native unit."""
    u = units.lower().strip()
    u = re.sub(r"\s*/\s*zi$", "", u)
    u = re.sub(r"\s*/\s*mode$", "", u)
    if cls == "angle":
        return x * _angle_to_rad(u)
    if cls == "length_si":
        return x * _length_to_m(u)
    if cls == "length_base":
        return x * _length_to_m(u) / cbm
    return x                                                     # 'none'


def _native_class(M, cols):
    """app/mmacos/src/+macos/+budget/covariance_model.m:90-112: the unit class shared by a group's columns (must be homogeneous)."""
    ch = [M.meta.channel[i] for i in np.flatnonzero(cols)]
    dof = np.asarray(M.meta.dof, float)[cols]
    par = [M.meta.param[i] for i in np.flatnonzero(cols)]
    c = []
    for j in range(len(ch)):
        if ch[j] == "dwdx":
            c.append("angle" if dof[j] <= 2 else "length_si")
        elif ch[j] in ("dwdz", "dwdgrid"):
            c.append("length_base")
        elif ch[j] == "dwdsurf":
            c.append("none" if par[j].lower() == "kc" else "length_base")
        else:
            c.append("length_base")
    u = sorted(set(c))
    if len(u) != 1:                                   # also the empty group: MATLAB's isscalar(unique({})) is false
        raise ValueError(f"budget:units a group mixes unit classes ({', '.join(u)}) -- split it")
    return u[0]


def _half_range(g, cls, cbm):
    """app/mmacos/src/+macos/+budget/covariance_model.m:81-87."""
    rg = np.asarray(g.range, float)
    if rg.size != 2 or not np.all(np.isfinite(rg)):
        raise ValueError(f"budget:range group \"{g.name}\": uniform/worstcase needs Min and Max")
    return _to_native(0.5 * (rg[1] - rg[0]), g.units, cls, cbm)


def covariance_model(g, M, cols):
    """Per-group covariance descriptor in the Jacobian's units.  Port of app/mmacos/src/+macos/+budget/covariance_model.m:32-78.
    g: NS(name, sigma, units, dist, range, cov, cov_data); cols: the group's column mask.
    cm fields: type 'iid'|'full', var, sigma_native, Sigma, sampler(rng) -> nc-vector draw, cls (MATLAB .class), units,
    per_eng (native per engineering unit), sigma_eng.
    Second moments (so covariance == Monte Carlo by construction, app/mmacos/src/+macos/+budget/covariance_model.m:25-27): normal s -> s^2; uniform half-width h ->
    h^2/3; worstcase bound h -> h^2.  cov 'full'/'psd' with cov_data given: type 'full', Sigma used as is (native units,
    :46-48), sigma_native = sqrt(mean(diag Sigma)), per_eng 1 (:49-50)."""
    cols = np.asarray(cols, bool)
    nc = int(cols.sum())
    cls = _native_class(M, cols)
    cm = NS(cls=cls)
    dist = (g.dist or "normal").lower().strip() or "normal"
    if str(g.cov).lower() in ("full", "psd") and g.cov_data is not None and np.size(g.cov_data):
        Sig = np.asarray(g.cov_data, float)
        if Sig.ndim == 0 or Sig.size == 1:
            Sig = float(Sig.ravel()[0]) * np.eye(nc)
        if Sig.shape != (nc, nc):
            raise ValueError(f"budget:cov group \"{g.name}\": cov_data must be {nc}x{nc}")
        cm.type, cm.Sigma, cm.var = "full", Sig, float("nan")
        cm.sigma_native = math.sqrt(float(np.mean(np.diag(Sig))))
        cm.units, cm.per_eng, cm.sigma_eng = "native", 1.0, cm.sigma_native
        try:
            L = np.linalg.cholesky(Sig)
        except np.linalg.LinAlgError:
            if str(g.cov).lower() != "psd":
                raise
            w, V = np.linalg.eigh(0.5 * (Sig + Sig.T))
            L = V * np.sqrt(np.clip(w, 0, None))
        cm.sampler = lambda rng, L=L, nc=nc: L @ rng.standard_normal(nc)
        return cm
    if dist == "normal":
        s = _to_native(g.sigma, g.units, cls, M.cbm)
        cm.var, cm.sigma_native = s * s, s
        cm.sampler = lambda rng, s=s, nc=nc: s * rng.standard_normal(nc)
    elif dist == "uniform":
        h = _half_range(g, cls, M.cbm)
        cm.var = h * h / 3
        cm.sigma_native = math.sqrt(cm.var)
        cm.sampler = lambda rng, h=h, nc=nc: (2 * rng.random(nc) - 1) * h
    elif dist == "worstcase":
        h = _half_range(g, cls, M.cbm)
        cm.var, cm.sigma_native = h * h, h
        cm.sampler = lambda rng, h=h, nc=nc: np.sign(rng.standard_normal(nc)) * h
    else:
        raise ValueError(f"budget:dist group \"{g.name}\": unknown Dist \"{dist}\"")
    cm.type = "iid"
    cm.Sigma = None
    cm.units = str(g.units)
    cm.per_eng = _to_native(1.0, g.units, cls, M.cbm)
    cm.sigma_eng = cm.sigma_native / cm.per_eng
    return cm


# ------------------------------------------------------------------------------------------------------------------
# the control stage (app/mmacos/src/+macos/+budget/project_control.m)
# ------------------------------------------------------------------------------------------------------------------
def _tol(A):
    """MATLAB's tolerance of `pinv` and `rank`: max(size(A)) * eps(norm(A)), eps(x) the spacing of the doubles at x (not numpy's
    1e-15 of the largest singular value, nor its machine epsilon times it)."""
    smax = float(np.linalg.norm(A, 2)) if np.size(A) else 0.0
    return max(A.shape) * float(np.spacing(smax))


def _pinv(A):
    """MATLAB's `pinv(A)`: singular values at or below `_tol(A)` are zero (numpy takes `rcond` relative to the largest one)."""
    smax = float(np.linalg.norm(A, 2)) if np.size(A) else 0.0
    return np.linalg.pinv(A, rcond=_tol(A) / smax if smax > 0 else 0.0)


def _rank(A):
    """MATLAB's `rank(A)`: the singular values above `_tol(A)`."""
    return int(np.linalg.matrix_rank(A, tol=_tol(A)))


def project_control(M, ctrl):
    """Control-projected Gram Gp = (Pu Jk)'(Pu Jk), Pu = I - Ju pinv(Ju), Ju = Jk[:, ctrl] (Redding 2014 Eq. 23).
    Port of app/mmacos/src/+macos/+budget/project_control.m:29-47; Pu is never formed (PuJk = Jk - Ju (pinv(Ju) Jk), :41).  Returns (Gp, ctl) with
    ctl = NS(idx, Ju, Gpi, Gu = Ju'Ju, rank, T = Gpi Jk, apply(A) = A - Ju (Gpi A)); (M.G, None) when nothing is controlled."""
    ctrl = np.asarray(ctrl, bool).ravel()
    Jk = M.Jk
    if ctrl.size != Jk.shape[1]:
        raise ValueError(f"budget:control control mask length {ctrl.size} ~= Nz {Jk.shape[1]}")
    if not ctrl.any():
        return M.G, None
    Ju = Jk[:, ctrl]
    Gpi = _pinv(Ju)
    T = Gpi @ Jk
    PuJk = Jk - Ju @ T
    Gp = PuJk.T @ PuJk
    ctl = NS(idx=np.flatnonzero(ctrl), Ju=Ju, Gpi=Gpi, Gu=Ju.T @ Ju, rank=_rank(Ju), T=T,
             apply=lambda A, Ju=Ju, Gpi=Gpi: A - Ju @ (Gpi @ A))
    return Gp, ctl


# ------------------------------------------------------------------------------------------------------------------
# the covariance budget (app/mmacos/src/+macos/+budget/cov_budget.m)
# ------------------------------------------------------------------------------------------------------------------
def _group_term(cm, Ggg, nw):
    """app/mmacos/src/+macos/+budget/cov_budget.m:149-159: one group's coefficient and variance from its Gram block."""
    if cm.type == "iid":
        a2 = float(np.trace(Ggg)) / nw                   # sigma-free coefficient^2
        return math.sqrt(max(a2, 0.0)), cm.var * a2
    v = max(float(np.sum(cm.Sigma * Ggg.T)) / nw, 0.0)    # trace(Sigma Ggg)/nw
    return math.sqrt(v), v


def _row(name, kind, sigma, a2, v, units="", per_eng=1.0):
    """app/mmacos/src/+macos/+budget/cov_budget.m:161-167."""
    return NS(name=name, kind=kind, sigma=sigma, alpha=math.sqrt(max(a2, 0.0)), var=v, wfe=math.sqrt(max(v, 0.0)),
              units=units, sigma_eng=sigma / per_eng, per_eng=per_eng)


def cov_budget(M, spec, control=None, met=None):
    """Covariance error budget (Redding 2014).  Port of app/mmacos/src/+macos/+budget/cov_budget.m:59-146.
    Per group: alpha (sigma-free coefficient), var, wfe = sqrt(var); under control these are POST-WFC (Eq. 30) and
    alpha_pre / var_pre / wfe_pre / total_pre keep the uncontrolled values (app/mmacos/src/+macos/+budget/cov_budget.m:30-33).  Under control: the WFS sensing row
    (Eq. 32, alpha^2 = trace(Gu pinv(Gu))/nw = rank/nw, :115) and one actuator row per control group (Eq. 31, NOT projected,
    :120-127); total = sqrt(sum var + sum extra var) (:129).  met = dict/NS(drift, H, R[, hcols, act, gauge_units,
    gauge_per_eng]) runs project_met (:131-145) -> rc.met and rc.total_all = sqrt(total^2 + met.total_post^2)."""
    nw, G = M.nw, M.G
    ctl = None
    ctrl = None if control is None else np.asarray(control, bool).ravel()
    rc = NS(controlled=False)
    if ctrl is not None and ctrl.any():
        G, ctl = project_control(M, ctrl)
        rc.controlled = True
    ng = len(spec.groups)
    rc.names = [g.name for g in spec.groups]
    rc.cls = [""] * ng
    rc.sigma = np.full(ng, np.nan)
    rc.alpha, rc.var, rc.wfe = np.zeros(ng), np.zeros(ng), np.zeros(ng)
    rc.alpha_pre, rc.var_pre = np.zeros(ng), np.zeros(ng)
    rc.section = ["Optics"] * ng
    rc.type = ["iid"] * ng
    rc.units = [""] * ng
    rc.sigma_eng = np.full(ng, np.nan)
    rc.per_eng = np.ones(ng)
    for k, g in enumerate(spec.groups):
        cm = g.cm
        c = np.flatnonzero(g.cols)
        rc.cls[k] = cm.cls
        rc.sigma[k] = cm.sigma_native
        rc.alpha[k], rc.var[k] = _group_term(cm, G[np.ix_(c, c)], nw)
        rc.alpha_pre[k], rc.var_pre[k] = _group_term(cm, M.G[np.ix_(c, c)], nw)
        rc.wfe[k] = math.sqrt(rc.var[k])
        rc.type[k] = cm.type
        if getattr(g, "section", ""):
            rc.section[k] = g.section
        rc.units[k], rc.per_eng[k], rc.sigma_eng[k] = cm.units, cm.per_eng, cm.sigma_eng
    rc.wfe_pre = np.sqrt(rc.var_pre)
    rc.total_pre = math.sqrt(float(rc.var_pre.sum()))
    rc.extra = []
    if rc.controlled:
        if getattr(spec, "wfs", None) is not None:
            a2 = float(np.trace(ctl.Gu @ _pinv(ctl.Gu))) / nw
            rc.extra.append(_row("WFS Sensing Error", "wfs", spec.wfs.sigma, a2, spec.wfs.sigma * spec.wfs.sigma * a2, spec.wfs.units,
                                 spec.wfs.sigma / max(spec.wfs.sigma_eng, REALMIN)))
        for ac in getattr(spec, "act", []) or []:
            c = np.flatnonzero(ac.cols)
            a, v = _group_term(ac.cm, M.G[np.ix_(c, c)], nw)
            rc.extra.append(_row(ac.name, "act", ac.cm.sigma_native, a * a, v, ac.cm.units, ac.cm.per_eng))
    rc.total = math.sqrt(float(rc.var.sum()) + sum(e.var for e in rc.extra))
    rc.met = None
    if met is not None:
        mt = met if isinstance(met, NS) else NS(**met)
        act = getattr(mt, "act", None)
        if act is None:
            act = getattr(spec, "act", None)
        rc.met = project_met(M, mt.drift, mt.H, mt.R, control=ctrl, hcols=getattr(mt, "hcols", None), act=act,
                             gauge_units=getattr(mt, "gauge_units", "native"),
                             gauge_per_eng=getattr(mt, "gauge_per_eng", 1.0))
        rc.total_all = math.sqrt(rc.total * rc.total + rc.met.total_post * rc.met.total_post)
    return rc


# ------------------------------------------------------------------------------------------------------------------
# the metrology / drift stage (app/mmacos/src/+macos/+budget/project_met.m, app/mmacos/src/+macos/+budget/mc_met.m)
# ------------------------------------------------------------------------------------------------------------------
def _met_inputs(H, R, hcols, nz):
    """app/mmacos/src/+macos/+budget/project_met.m:134-149."""
    H = np.atleast_2d(np.asarray(H, float))
    if hcols is not None and len(hcols):
        hcols = np.asarray(hcols, int).ravel() - 1                  # 1-based, as MATLAB
        if hcols.size != H.shape[1]:
            raise ValueError(f"budget:met hcols has {hcols.size} entries, H has {H.shape[1]} columns")
        Hf = np.zeros((H.shape[0], nz))
        Hf[:, hcols] = H
        H = Hf
    if H.shape[1] != nz:
        raise ValueError(f"budget:met H has {H.shape[1]} columns, the model {nz} (pass hcols)")
    nm = H.shape[0]
    R = np.asarray(R, float)
    if R.size == 1:
        R = float(R.ravel()[0]) * np.eye(nm)
    elif R.ndim == 1 or min(R.shape) == 1:
        R = np.diag(R.ravel())
    if R.shape != (nm, nm):
        raise ValueError(f"budget:met R must be {nm}x{nm}")
    return H, R


def _drift_cov(dspec, nz):
    """app/mmacos/src/+macos/+budget/project_met.m:151-162: the drift covariance over the model's columns."""
    X = np.zeros((nz, nz))
    for g in dspec.groups:
        c = np.flatnonzero(g.cols)
        if g.cm.type == "iid":
            X[np.ix_(c, c)] += g.cm.var * np.eye(c.size)
        else:
            X[np.ix_(c, c)] += g.cm.Sigma
    return X


def project_met(M, dspec, H, R, control=None, hcols=None, act=None, gauge_units="native", gauge_per_eng=1.0):
    """Metrology / drift stage (iSeq = 2).  Port of app/mmacos/src/+macos/+budget/project_met.m:57-131.  With the drift state x (covariance X from the
    drift groups), y = H x + n (n ~ R), x_est = K y, K = X H'(H X H' + R)^-1 (app/mmacos/src/+macos/+budget/project_met.m:72-73, the estimator of app/mmacos/design/runners/run_met.m), u = -G Jk x_est
    + du, G = pinv(Ju), w = Jk x + Ju u = Jk (I - E T K H) x - Jk E T K n + Ju du (app/mmacos/src/+macos/+budget/project_met.m:11-15):
      pre-metrology  per group  trace(X_g G)/nw            (:93)
      post-metrology per group  trace(X_g Q'GQ)/nw, Q = I - E T K H, A = Q'GQ    (:81-82, :94)
      gauge row (kind 'met')    trace(R B'GB)/nw, B = E T K    (:83, :112)
      actuator rows ('act')     as the WFC stage, from `act`   (:119-126)
    A drift the metrology does not see passes UNCORRECTED (post = pre, :23-27)."""
    ctrl = None if control is None else np.asarray(control, bool).ravel()
    Jk, nw, G = M.Jk, M.nw, M.G
    nz = Jk.shape[1]
    H, R = _met_inputs(H, R, hcols, nz)
    X = _drift_cov(dspec, nz)
    S = H @ X @ H.T + R
    post = X - X @ H.T @ np.linalg.solve(S, H @ X)
    K = np.linalg.solve(S.T, (X @ H.T).T).T                          # (X H') / S
    ETK = np.zeros((nz, H.shape[0]))
    if ctrl is not None and ctrl.any():
        _, ctl = project_control(M, ctrl)
        ETK[ctl.idx, :] = ctl.T @ K
    Q = np.eye(nz) - ETK @ H
    A = Q.T @ G @ Q
    B = ETK.T @ G @ ETK
    ng = len(dspec.groups)
    rt = NS(names=[g.name for g in dspec.groups], sigma=np.full(ng, np.nan), alpha_met=np.zeros(ng),
            alpha_met_post=np.zeros(ng), var_pre=np.zeros(ng), var_post=np.zeros(ng))
    for k, g in enumerate(dspec.groups):
        c = np.flatnonzero(g.cols)
        rt.sigma[k] = g.cm.sigma_native
        rt.alpha_met[k], rt.var_pre[k] = _group_term(g.cm, G[np.ix_(c, c)], nw)
        rt.alpha_met_post[k], rt.var_post[k] = _group_term(g.cm, A[np.ix_(c, c)], nw)
    rt.wfe_pre, rt.wfe_post = np.sqrt(rt.var_pre), np.sqrt(rt.var_post)
    rt.units = [""] * ng
    rt.per_eng = np.ones(ng)
    rt.sigma_eng = rt.sigma.copy()
    rt.section = ["Metrology"] * ng
    for k, g in enumerate(dspec.groups):
        if getattr(g, "section", ""):
            rt.section[k] = g.section
        rt.units[k], rt.per_eng[k], rt.sigma_eng[k] = g.cm.units, g.cm.per_eng, g.cm.sigma_eng
    rt.extra = []
    vg = max(float(np.sum(R * B.T)) / nw, 0.0)
    sg = math.sqrt(float(np.mean(np.diag(R))))
    fg = gauge_per_eng
    rt.extra.append(NS(name="Metrology Gauge Noise", kind="met", sigma=sg, alpha=math.sqrt(vg) / max(sg, REALMIN), var=vg,
                       wfe=math.sqrt(vg), units=str(gauge_units), sigma_eng=sg / fg, per_eng=fg))
    for a_ in act or []:
        c = np.flatnonzero(a_.cols)
        a, v = _group_term(a_.cm, G[np.ix_(c, c)], nw)
        u, f = a_.cm.units, a_.cm.per_eng
        rt.extra.append(NS(name=a_.name, kind="act", sigma=a_.cm.sigma_native, alpha=a, var=v, wfe=math.sqrt(v), units=u,
                           sigma_eng=a_.cm.sigma_native / f, per_eng=f))
    rt.total_pre = math.sqrt(float(rt.var_pre.sum()))
    rt.total_post = math.sqrt(float(rt.var_post.sum()) + sum(e.var for e in rt.extra))
    rt.K, rt.X, rt.post, rt.Q, rt.H, rt.R = K, X, post, Q, H, R
    rt.controlled = ctrl is not None and bool(ctrl.any())
    return rt


def mc_met(M, dspec, H, R, control=None, hcols=None, act=None, ndraw=400, seed=1):
    """Monte Carlo of the metrology stage, estimator in the loop.  Port of app/mmacos/src/+macos/+budget/mc_met.m:19-90:
    y = H x + n, x_est = K y, u = -G Jk x_est + du, w = Jk x + Ju u.  Returns NS(names, wfe_pre, wfe_post, extra (gauge noise
    alone, then each actuator group alone), total_pre, total_post, ndraw)."""
    nd = int(round(ndraw))
    ctrl = None if control is None else np.asarray(control, bool).ravel()
    rt = project_met(M, dspec, H, R, control=ctrl, hcols=hcols)
    K, Hf, Rf = rt.K, rt.H, rt.R
    Jk = M.Jk
    nz = Jk.shape[1]
    ng = len(dspec.groups)
    hasc = ctrl is not None and ctrl.any()
    if hasc:
        cidx = np.flatnonzero(ctrl)
        Ju = Jk[:, ctrl]
        Gpi = _pinv(Ju)
    else:
        cidx = np.empty(0, int)
        Ju = np.zeros((Jk.shape[0], 0))
        Gpi = np.zeros((0, Jk.shape[0]))
    act = list(act or [])
    apos = []
    for a in act:
        pos = np.searchsorted(cidx, np.flatnonzero(a.cols))
        if cidx.size == 0 or np.any(pos >= cidx.size) or np.any(cidx[np.minimum(pos, cidx.size - 1)] != np.flatnonzero(a.cols)):
            raise ValueError(f"budget:act actuator group \"{a.name}\" has columns outside the control set")
        apos.append(pos)
    Lr = np.linalg.cholesky(Rf)
    ctrl_of = lambda xe: -Gpi @ (Jk @ xe)
    rng = np.random.default_rng(seed)
    accp, accq, accx = np.zeros(ng), np.zeros(ng), np.zeros(1 + len(act))
    acc0 = acct = 0.0
    for _ in range(nd):
        x = np.zeros(nz)
        for k, g in enumerate(dspec.groups):
            c = np.flatnonzero(g.cols)
            xk = g.cm.sampler(rng)
            xg = np.zeros(nz)
            xg[c] = xk
            w0 = Jk @ xg
            accp[k] += np.mean(w0 * w0)
            wq = w0 + Ju @ ctrl_of(K @ (Hf @ xg))
            accq[k] += np.mean(wq * wq)
            x = x + xg
        n = Lr @ rng.standard_normal(Rf.shape[0])
        wn = Ju @ ctrl_of(K @ n)
        accx[0] += np.mean(wn * wn)
        du = np.zeros(cidx.size)
        for a, ap in enumerate(apos):
            dua = act[a].cm.sampler(rng)
            du[ap] += dua
            wa = Ju[:, ap] @ dua
            accx[1 + a] += np.mean(wa * wa)
        w0 = Jk @ x
        acc0 += np.mean(w0 * w0)
        w = w0 + Ju @ (ctrl_of(K @ (Hf @ x + n)) + du)
        acct += np.mean(w * w)
    rm = NS(names=[g.name for g in dspec.groups], wfe_pre=np.sqrt(accp / nd), wfe_post=np.sqrt(accq / nd))
    rm.extra = [NS(name="Metrology Gauge Noise", kind="met", wfe=math.sqrt(accx[0] / nd))]
    for a, ac in enumerate(act):
        rm.extra.append(NS(name=ac.name, kind="act", wfe=math.sqrt(accx[1 + a] / nd)))
    rm.total_pre, rm.total_post, rm.ndraw = math.sqrt(acc0 / nd), math.sqrt(acct / nd), nd
    return rm


# ------------------------------------------------------------------------------------------------------------------
# Monte Carlo (app/mmacos/src/+macos/+budget/mc_budget.m)
# ------------------------------------------------------------------------------------------------------------------
def mc_budget(M, spec, ndraw=400, seed=1, control=None):
    """Monte-Carlo error budget.  Port of app/mmacos/src/+macos/+budget/mc_budget.m:39-136.  Draws each group from its distribution (cm.sampler),
    propagates w = Jk x and reports the RMS per group alone and for all together.  Under control the loop is Redding
    2014 Eq. 22: w_est = w + dw (dw ~ spec.wfs.sigma per sample), u = -Gpi w_est + du (du from spec.act), w1 = w + Ju u;
    noise draws come AFTER the group draws (app/mmacos/src/+macos/+budget/mc_budget.m:33-35).  Returns NS(names, wfe_pre, wfe (post-WFC group alone under control),
    extra (name, kind, wfe), total, ndraw).  `seed` seeds numpy's default_rng (MATLAB: rng(seed), not reproducible here)."""
    nd = int(round(ndraw))
    Jk = M.Jk
    nz = Jk.shape[1]
    ng = len(spec.groups)
    ctrl = None if control is None else np.asarray(control, bool).ravel()
    Gpi = None
    cidx = None
    if ctrl is not None and ctrl.any():
        cidx = np.flatnonzero(ctrl)
        Ju = Jk[:, ctrl]
        Gpi = _pinv(Ju)
    sw = 0.0
    act = []
    if Gpi is not None:
        if getattr(spec, "wfs", None) is not None:
            sw = spec.wfs.sigma
        for a in getattr(spec, "act", []) or []:
            ci = np.flatnonzero(a.cols)
            pos = np.searchsorted(cidx, ci)
            if np.any(pos >= cidx.size) or np.any(cidx[np.minimum(pos, cidx.size - 1)] != ci):
                raise ValueError(f"budget:act actuator group \"{a.name}\" has columns outside the control set")
            act.append(NS(name=a.name, pos=pos, cm=a.cm))
    haswfs = Gpi is not None and getattr(spec, "wfs", None) is not None
    nx = int(haswfs) + len(act)
    nwr = Jk.shape[0]
    rng = np.random.default_rng(seed)
    acc, accp, accx = np.zeros(ng), np.zeros(ng), np.zeros(nx)
    acct = 0.0
    cols = [np.flatnonzero(g.cols) for g in spec.groups]
    for _ in range(nd):
        xfull = np.zeros(nz)
        for k in range(ng):
            xk = spec.groups[k].cm.sampler(rng)
            wk = Jk[:, cols[k]] @ xk
            acc[k] += np.mean(wk * wk)
            if Gpi is not None:
                wk = wk - Ju @ (Gpi @ wk)
                accp[k] += np.mean(wk * wk)
            xfull[cols[k]] += xk
        w = Jk @ xfull
        if Gpi is not None:
            west = w
            q = 0
            if haswfs:
                dw = sw * rng.standard_normal(nwr)
                west = west + dw
                wd = Ju @ (Gpi @ dw)
                accx[q] += np.mean(wd * wd)
                q += 1
            du = np.zeros(cidx.size)
            for a in act:
                dua = a.cm.sampler(rng)
                du[a.pos] += dua
                wa = Ju[:, a.pos] @ dua
                accx[q] += np.mean(wa * wa)
                q += 1
            u = -Gpi @ west + du
            w = w + Ju @ u
        acct += np.mean(w * w)
    rm = NS(names=[g.name for g in spec.groups], wfe_pre=np.sqrt(acc / nd))
    rm.wfe = rm.wfe_pre if Gpi is None else np.sqrt(accp / nd)
    xn = (["WFS Sensing Error"] if haswfs else []) + [a.name for a in act]
    xk = (["wfs"] if haswfs else []) + ["act"] * len(act)
    rm.extra = [NS(name=xn[q], kind=xk[q], wfe=math.sqrt(accx[q] / nd)) for q in range(nx)]
    rm.total, rm.ndraw = math.sqrt(acct / nd), nd
    return rm


# ------------------------------------------------------------------------------------------------------------------
# to_coef and rollup (app/mmacos/src/+macos/+budget/to_coef.m, app/mmacos/src/+macos/+budget/rollup.m)
# ------------------------------------------------------------------------------------------------------------------
def _blank():
    """app/mmacos/src/+macos/+budget/to_coef.m:148-155."""
    return dict(name="", cls="", units="", alpha=0.0, alpha_post=0.0, alpha_met=0.0, alpha_met_post=0.0, sigma=0.0, wfe=0.0,
                kind="", section="", sigma_eng=0.0, coef_pre=0.0, coef_post=0.0, sigma_drift=0.0, units_drift="",
                coef_met=0.0, coef_met_post=0.0, wfe_pre=0.0, wfe_met=0.0, wfe_met_post=0.0, total=0.0)


def _drift(e, met, j, tonm):
    """app/mmacos/src/+macos/+budget/to_coef.m:157-168: fill a line's iSeq = 2 slots from drift group j of the metrology stage."""
    pe = met.per_eng[j]
    e["alpha_met"] = float(met.alpha_met[j])
    e["alpha_met_post"] = float(met.alpha_met_post[j])
    e["sigma_drift"] = float(met.sigma_eng[j])
    e["units_drift"] = met.units[j]
    e["coef_met"] = e["alpha_met"] * tonm * pe
    e["coef_met_post"] = e["alpha_met_post"] * tonm * pe
    e["wfe_met"] = float(met.wfe_pre[j]) * tonm
    e["wfe_met_post"] = float(met.wfe_post[j]) * tonm
    return e


def _noise(x, tonm, stage):
    """app/mmacos/src/+macos/+budget/to_coef.m:170-182: a noise row; its coefficient is post-control only."""
    e = _blank()
    e["name"], e["kind"], e["cls"] = x.name, x.kind, x.kind
    e["section"] = "Metrology" if x.kind == "met" else "WFC"
    e["units"], e["sigma"] = x.units, float(x.sigma)
    if stage == 1:
        e["sigma_eng"] = float(x.sigma_eng)
        e["alpha_post"] = float(x.alpha)
        e["coef_post"] = float(x.alpha) * tonm * x.per_eng
        e["wfe"] = float(x.wfe) * tonm
    return e


def _noise2(e, x, tonm):
    """app/mmacos/src/+macos/+budget/to_coef.m:184-190: the iSeq = 2 slots of a noise row."""
    e["sigma_drift"], e["units_drift"] = float(x.sigma_eng), x.units
    e["alpha_met_post"] = float(x.alpha)
    e["coef_met_post"] = float(x.alpha) * tonm * x.per_eng
    e["wfe_met_post"] = float(x.wfe) * tonm
    return e


def _sanitize(nm):
    """app/mmacos/src/+macos/+budget/to_coef.m:200-203."""
    s = re.sub(r"[^A-Za-z0-9]", "_", str(nm))
    if not s or not s[0].isalpha():
        s = "g_" + s
    return s


class Coef:
    """The coefficient struct (app/mmacos/src/+macos/+budget/to_coef.m:1-145): one line (dict) per budget line under `lines[key]`, in `order`; the
    scalars total, total_pre_wfc, total_post_wfc, total_pre_met, total_post_met; meta = dict(cbm, tonm, order, controlled,
    has_met, metric).  `coef[key]` is the line."""

    def __init__(self):
        self.lines = OrderedDict()
        self.total = self.total_pre_wfc = self.total_post_wfc = self.total_pre_met = self.total_post_met = 0.0
        self.meta = {}

    def __getitem__(self, k):
        return self.lines[k]

    @property
    def order(self):
        return self.meta["order"]


def to_coef(rc, M=None, spec=None, cbm=None):
    """The coefficient struct a budget workbook consumes (HabEx layout).  Port of app/mmacos/src/+macos/+budget/to_coef.m:45-145.
    One entry per budget LINE with Pre/Post x iSeq (1 = WFC, 2 = metrology) coefficients: error groups first (their drift
    twin by name from rc.met), then the WFC noise rows (with their iSeq = 2 twins by name), then metrology-only lines.
    sigma_eng * coef_pre = wfe_pre, sigma_eng * coef_post = wfe, sigma_drift * coef_met_post = wfe_met_post; total per line =
    sqrt(wfe^2 + wfe_met_post^2); coef.total = sqrt(sum total^2).  A 'full' group has sigma_eng 1, units '(cov)'."""
    dcbm, metric = 1.0, ""
    if M is not None:
        dcbm = M.cbm
        metric = M.units.metric
    cbm = dcbm if cbm is None else cbm
    tonm = cbm * 1e9
    ctl = bool(rc.controlled)
    met = getattr(rc, "met", None)
    L = []
    ng = len(rc.names)
    for k in range(ng):
        e = _blank()
        e["name"], e["kind"], e["cls"] = rc.names[k], "error", rc.cls[k]
        e["section"] = rc.section[k] or "Optics"
        e["units"] = rc.units[k] or ""
        e["sigma"] = float(rc.sigma[k])
        a_pre = float(rc.alpha_pre[k])
        e["alpha"] = e["alpha_post"] = a_pre
        if ctl:
            e["alpha_post"] = float(rc.alpha[k])
        pe = float(rc.per_eng[k])
        if rc.type[k] == "full":
            e["sigma_eng"], e["units"] = 1.0, "(cov)"
            e["coef_pre"], e["coef_post"] = a_pre * tonm, e["alpha_post"] * tonm
        else:
            e["sigma_eng"] = float(rc.sigma_eng[k])
            e["coef_pre"], e["coef_post"] = a_pre * tonm * pe, e["alpha_post"] * tonm * pe
        e["wfe_pre"] = float(rc.wfe_pre[k]) * tonm
        e["wfe"] = float(rc.wfe[k]) * tonm
        e["alpha_met"] = e["alpha_met_post"] = e["alpha"]
        e["coef_met"] = e["coef_met_post"] = e["coef_pre"]
        if met is not None and e["name"] in met.names:
            e = _drift(e, met, met.names.index(e["name"]), tonm)
        L.append(e)
    for x in rc.extra:
        e = _noise(x, tonm, 1)
        if met is not None:
            nm = [y.name for y in met.extra]
            if e["name"] in nm:
                e = _noise2(e, met.extra[nm.index(e["name"])], tonm)
        L.append(e)
    if met is not None:
        have = [e["name"] for e in L]
        for j, nme in enumerate(met.names):
            if nme in have:
                continue
            e = _blank()
            e["name"], e["kind"], e["section"] = nme, "drift", met.section[j]
            L.append(_drift(e, met, j, tonm))
        for x in met.extra:
            if x.name in have:
                continue
            L.append(_noise2(_noise(x, tonm, 2), x, tonm))
    coef = Coef()
    keys = []
    tot2 = 0.0
    for i, e in enumerate(L):
        e["total"] = math.sqrt(e["wfe"] * e["wfe"] + e["wfe_met_post"] * e["wfe_met_post"])      # app/mmacos/src/+macos/+budget/to_coef.m:127
        tot2 += e["total"] * e["total"]
        key = _sanitize(e["name"])
        while key in coef.lines or key in keys:
            key += "_"
        keys.append(key)
        coef.lines[key] = e
    coef.total = math.sqrt(tot2)
    coef.total_pre_wfc = float(rc.total_pre) * tonm
    coef.total_post_wfc = float(rc.total) * tonm
    if met is not None:
        coef.total_pre_met = float(met.total_pre) * tonm
        coef.total_post_met = float(met.total_post) * tonm
    coef.meta = dict(cbm=cbm, tonm=tonm, order=keys, controlled=ctl, has_met=met is not None, metric=metric)
    return coef


class Table:
    """A column table (dict name -> list), the roll-up of app/mmacos/src/+macos/+budget/rollup.m; `description` as the MATLAB table's."""

    def __init__(self, cols, description=""):
        self.cols = OrderedDict(cols)
        self.description = description

    def __len__(self):
        return len(next(iter(self.cols.values()))) if self.cols else 0

    def __getitem__(self, k):
        return self.cols[k]

    def row(self, i):
        return {k: v[i] for k, v in self.cols.items()}

    def find(self, name, kind=None):
        for i, (n, kd) in enumerate(zip(self.cols["Name"], self.cols["Kind"])):
            if n == name and (kind is None or kd == kind):
                return i
        return None


def _rss(m):
    m = np.asarray(m, float)
    return np.sqrt(np.sum(m * m, axis=0))


def _rssn(m):
    """app/mmacos/src/+macos/+budget/rollup.m:127-132: RSS over rows with NaN omitted, NaN where every row is NaN."""
    m = np.asarray(m, float)
    if m.shape[0] == 0:
        return np.full(2, np.nan)
    r = np.sqrt(np.nansum(m * m, axis=0))
    r[np.all(np.isnan(m), axis=0)] = np.nan
    return r


def rollup(rc, mc=None, mc_met=None, cbm=1.0, design_wfe=0.0, requirement=float("nan"), focus="", coef=None):
    """The budget table (HabEx calculator columns).  Port of app/mmacos/src/+macos/+budget/rollup.m:32-125.  One row per budget line (to_coef's order)
    then the summary rows, nm: Section Name Kind | Sigma Units | Pre_WFC_nm Post_WFC_nm | Drift_Sigma Drift_Units |
    Pre_MET_nm Post_MET_nm | Total_nm [| MC_Post_WFC_nm | MC_Post_MET_nm].  Summary rows (Kind 'summary'): '<section> WFE'
    per section (RSS of its lines in every column), 'Everything Else' (lines outside the focus section, default the first
    line's), 'TOTAL', 'Design WFE', 'Payload WFE' = sqrt(TOTAL^2 + Design^2), 'WFE Requirement', 'WFE Margin' = 1 -
    Payload/Requirement (a fraction, units 'fraction')."""
    tonm = cbm * 1e9
    if coef is None:
        coef = to_coef(rc, None, None, cbm=cbm)
    keys = coef.order
    n = len(keys)
    E = [coef[k] for k in keys]
    Section = [e["section"] for e in E]
    Name = [e["name"] for e in E]
    Kind = [e["kind"] for e in E]
    Units = [e["units"] for e in E]
    Drift_Units = [e["units_drift"] for e in E]
    Sigma = [e["sigma_eng"] for e in E]
    Drift_Sigma = [e["sigma_drift"] for e in E]
    Pre_WFC = [e["wfe_pre"] for e in E]
    Post_WFC = [e["wfe"] for e in E]
    Pre_MET = [e["wfe_met"] for e in E]
    Post_MET = [e["wfe_met_post"] for e in E]
    Total = [e["total"] for e in E]
    mcw = np.full(n, np.nan)
    mcm = np.full(n, np.nan)
    ng = len(rc.names)
    if mc is not None:
        for i in range(n):
            k = rc.names.index(Name[i]) if Name[i] in rc.names else None
            if k is not None and k < ng and Kind[i] == "error":
                mcw[i] = mc.wfe[k] * tonm
            elif getattr(mc, "extra", None):
                nm = [x.name for x in mc.extra]
                if Name[i] in nm:
                    mcw[i] = mc.extra[nm.index(Name[i])].wfe * tonm
    if mc_met is not None:
        for i in range(n):
            if Name[i] in mc_met.names:
                mcm[i] = mc_met.wfe_post[mc_met.names.index(Name[i])] * tonm
            else:
                nm = [x.name for x in mc_met.extra]
                if Name[i] in nm:
                    mcm[i] = mc_met.extra[nm.index(Name[i])].wfe * tonm
    cols = np.column_stack([Pre_WFC, Post_WFC, Pre_MET, Post_MET, Total]) if n else np.empty((0, 5))
    mcc = np.column_stack([mcw, mcm]) if n else np.empty((0, 2))
    secs = list(OrderedDict.fromkeys(Section))
    focus = focus or (Section[0] if n else "")
    S, V, VM = [], [], []
    for s in secs:
        inn = np.array([x == s for x in Section])
        S.append(f"{s} WFE")
        V.append(_rss(cols[inn]))
        VM.append(_rssn(mcc[inn]))
    ee = np.array([x != focus for x in Section])
    S.append("Everything Else")
    V.append(_rss(cols[ee]))
    VM.append(_rssn(mcc[ee]))
    S.append("TOTAL")
    V.append(_rss(cols))
    VM.append(_rssn(mcc))
    tot = V[-1][4]
    pay = math.sqrt(tot * tot + design_wfe * design_wfe)
    nan = float("nan")
    S += ["Design WFE", "Payload WFE", "WFE Requirement", "WFE Margin"]
    V += [np.array([nan, nan, nan, nan, design_wfe]), np.array([nan, nan, nan, nan, pay]),
          np.array([nan, nan, nan, nan, requirement]),
          np.array([nan, nan, nan, nan, 1 - pay / requirement if requirement != 0 else float("-inf")])]
    VM += [np.full(2, nan)] * 4
    m = len(S)
    V = np.array(V)
    VM = np.array(VM)
    Units_all = Units + ["nm"] * m
    Units_all[-1] = "fraction"
    T = OrderedDict([
        ("Section", Section + ["WFE Summary"] * m), ("Name", Name + S), ("Kind", Kind + ["summary"] * m),
        ("Sigma", Sigma + [nan] * m), ("Units", Units_all),
        ("Pre_WFC_nm", Pre_WFC + list(V[:, 0])), ("Post_WFC_nm", Post_WFC + list(V[:, 1])),
        ("Drift_Sigma", Drift_Sigma + [nan] * m), ("Drift_Units", Drift_Units + [""] * m),
        ("Pre_MET_nm", Pre_MET + list(V[:, 2])), ("Post_MET_nm", Post_MET + list(V[:, 3])),
        ("Total_nm", Total + list(V[:, 4]))])
    if mc is not None:
        T["MC_Post_WFC_nm"] = list(mcw) + list(VM[:, 0])
    if mc_met is not None:
        T["MC_Post_MET_nm"] = list(mcm) + list(VM[:, 1])
    return Table(T, "error budget: %d lines; Total WFE %.4g nm, Payload %.4g nm" % (n, tot, pay))


def suggest_groups(M, roles=None, bands=((4, 10), (11, 21), (22, 45))):
    """Auto-propose the default budget group table (placeholder sigmas = 1).  Port of app/mmacos/src/+macos/+budget/suggest_groups.m:18-88: per role,
    tilt / clock / decenter / despace groups of the dwdx columns, figure-mode bands (dwdz), Kr / Kc (dwdsurf), grid."""
    meta = M.meta
    ch = np.array(meta.channel)
    if not roles:
        roles = {f"Elt{int(e)}": [e] for e in sorted(set(x for x in meta.iElt if not np.isnan(x) and x > 0))}
    bandnm = ("Low", "Mid", "High")
    dofgrp = (("Tilt", "tilt", [0, 1]), ("Clock", "clock", [2]), ("Decenter", "decenter", [3, 4]), ("Despace", "despace", [5]))
    rows = []
    for role in sorted(roles):                                  # MATLAB: containers.Map keys are sorted
        ev = np.atleast_1d(roles[role])
        inrole = np.isin(meta.iElt, ev)
        for nm, word, dd in dofgrp:
            if np.any(inrole & (ch == "dwdx") & np.isin(meta.dof, dd)):
                u = "nrad" if all(d <= 2 for d in dd) else "nm"
                rows.append(dict(Name=f"{role} {nm}", Elements=role, DOFs=word, Modes="", Param="", Channel="dwdx",
                                 Dist="normal", Sigma=1.0, Units=u, Min=np.nan, Max=np.nan, Cov="iid", Control=""))
        for b, (lo, hi) in enumerate(bands):
            if np.any(inrole & (ch == "dwdz") & np.isin(meta.mode, np.arange(lo, hi + 1))):
                rows.append(dict(Name=f"{role} {bandnm[min(b, 2)]} Figure", Elements=role, DOFs="", Modes=f"{lo}-{hi}",
                                 Param="", Channel="dwdz", Dist="normal", Sigma=1.0, Units="nm", Min=np.nan, Max=np.nan,
                                 Cov="iid", Control=""))
        for prm in ("Kr", "Kc"):
            if np.any(inrole & (ch == "dwdsurf") & (np.array([p.lower() for p in meta.param]) == prm.lower())):
                rows.append(dict(Name=f"{role} {prm}", Elements=role, DOFs="", Modes="", Param=prm, Channel="dwdsurf",
                                 Dist="normal", Sigma=1.0, Units="" if prm == "Kc" else "nm", Min=np.nan, Max=np.nan,
                                 Cov="iid", Control=""))
        if np.any(inrole & (ch == "dwdgrid")):
            rows.append(dict(Name=f"{role} Grid Figure", Elements=role, DOFs="", Modes="", Param="", Channel="dwdgrid",
                             Dist="normal", Sigma=1.0, Units="nm", Min=np.nan, Max=np.nan, Cov="iid", Control=""))
    return read_spec(rows)


# ------------------------------------------------------------------------------------------------------------------
# the runner (run_budget.m) and its files
# ------------------------------------------------------------------------------------------------------------------
def _control_mask(c, spec, M):
    """app/mmacos/design/runners/run_budget.m:207-220 control_mask_: False -> none, True -> the union of the groups tagged Control, a logical array (or a
    numeric array of more than one element) -> as given, a numeric scalar -> none."""
    nz = len(M.meta.channel)
    if c is None:
        return None
    a = np.asarray(c)
    if a.size == 1 and a.dtype == bool:
        if not bool(a.ravel()[0]):
            return None
        ctrl = np.zeros(nz, bool)
        for g in spec.groups:
            if g.is_control:
                ctrl |= g.cols
        return ctrl
    if a.size == 1:
        return None
    return a.astype(bool).ravel()


def _names(sens, name, out_dir):
    """app/mmacos/design/runners/run_budget.m:194-205 names_: the base name and the folder from a `<name>_sens.mat` path (the `_sens` ending dropped), else
    'budget' and the working folder."""
    name = "" if name is None else str(name)
    od = "" if out_dir is None else str(out_dir)
    if isinstance(sens, (str, os.PathLike)) and os.path.isfile(str(sens)):
        d, b = os.path.split(str(sens))
        if not name:
            name = re.sub(r"_sens$", "", os.path.splitext(b)[0])
        if not od:
            od = d
    return name or "budget", od or os.getcwd()


def _g(x, w, p=4):
    """A %{w}.{p}g that prints NaN and the infinities as MATLAB does."""
    x = float(x)
    if math.isnan(x):
        s = "NaN"
    elif math.isinf(x):
        s = "Inf" if x > 0 else "-Inf"
    else:
        s = "%.*g" % (p, x)
    return s.rjust(w)


def fmt_csv(x):
    if isinstance(x, str):
        return x
    x = float(x)
    if math.isnan(x):
        return "NaN"
    if math.isinf(x):
        return "Inf" if x > 0 else "-Inf"
    return "%.15g" % x


def write_csv(T, path):
    """app/mmacos/src/+macos/+budget/write_csv.m: the roll-up table, comma separated, numbers to 15 significant digits, NaN as `NaN` (the layout of
    MATLAB's writetable, e.g. app/pymacos/tests/design/ref/chain/budget/e5hex1_budget.csv)."""
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(list(T.cols))
        for i in range(len(T)):
            w.writerow([fmt_csv(v[i]) for v in T.cols.values()])


def read_csv(path):
    """A table CSV back: (header, rows of str)."""
    with open(path, newline="") as f:
        r = list(csv.reader(f))
    return r[0], r[1:]


def write_report(path, name, M, rc, rm, ctrl, T):
    """app/mmacos/design/runners/run_budget.m:223-274 write_report_ (same lines)."""
    tonm = M.cbm * 1e9
    L = []
    L.append(f"MACOS error budget: {name}")
    L.append("metric=%s  base_units=%s  cbm=%g  nw=%d  Nz=%d" % (M.units.metric, M.base_units, M.cbm, M.nw, len(M.meta.channel)))
    L.append(f"piston {M.opd_piston} (harvest opd_ref {M.harvest_opd_ref})" + ("  image motion removed (option)" if M.image_motion else ""))
    L.append("control: none (uncontrolled)" if ctrl is None else f"control: {int(np.sum(ctrl))} DOFs projected (post-WFC)")
    L.append("")
    L.append("%-24s %-12s %12s %12s %12s" % ("group", "class", "sigma", "alpha", "WFE(nm)"))
    for k in range(len(rc.names)):
        L.append("%-24s %-12s %s %s %s" % (rc.names[k], rc.cls[k], _g(rc.sigma[k], 12), _g(rc.alpha[k], 12),
                                          _g(rc.wfe[k] * tonm, 12)))
    for e in rc.extra:
        L.append("%-24s %-12s %s %s %s" % (e.name, e.kind, _g(e.sigma, 12), _g(e.alpha, 12), _g(e.wfe * tonm, 12)))
    if rc.controlled:
        L.append("%-24s %-12s %12s %12s %s" % ("pre-WFC TOTAL", "", "", "", _g(rc.total_pre * tonm, 12)))
    L.append("%-24s %-12s %12s %12s %s" % ("TOTAL (RSS)", "", "", "", _g(rc.total * tonm, 12)))
    if rm is not None:
        L.append("")
        L.append("Monte-Carlo (%d draws) total: %.4g nm  (cov %.4g nm)" % (rm.ndraw, rm.total * tonm, rc.total * tonm))
    if rc.met is not None:
        L.append("")
        L.append("metrology stage (iSeq = 2): pre %.4g nm, post %.4g nm" % (rc.met.total_pre * tonm, rc.met.total_post * tonm))
        for k in range(len(rc.met.names)):
            L.append("  %-22s pre %s  post %s nm" % (rc.met.names[k], _g(rc.met.wfe_pre[k] * tonm, 10), _g(rc.met.wfe_post[k] * tonm, 10)))
        for e in rc.met.extra:
            L.append("  %-22s           post %s nm" % (e.name, _g(e.wfe * tonm, 10)))
    L.append("")
    L.append("%-24s %10s %10s %10s %10s %10s" % ("summary", "preWFC", "postWFC", "preMET", "postMET", "Total"))
    for i in range(len(T)):
        if T["Kind"][i] == "summary":
            L.append("%-24s %s %s %s %s %s" % (T["Name"][i], _g(T["Pre_WFC_nm"][i], 10), _g(T["Post_WFC_nm"][i], 10),
                                              _g(T["Pre_MET_nm"][i], 10), _g(T["Post_MET_nm"][i], 10), _g(T["Total_nm"][i], 10)))
    L.append("")
    L.append("method: Redding 2014, linearized ray-trace covariance budget.")
    with open(path, "w") as f:
        f.write("\n".join(L) + "\n")


def _coef_to_mat(coef):
    """`save(art.mat, '-struct', 'coef')` (app/mmacos/design/runners/run_budget.m:172): every line a struct, the totals, meta."""
    d = {}
    for k, e in coef.lines.items():
        d[k] = {("class" if f == "cls" else f): v for f, v in e.items()}
    d.update(total=coef.total, total_pre_wfc=coef.total_pre_wfc, total_post_wfc=coef.total_post_wfc,
             total_pre_met=coef.total_pre_met, total_post_met=coef.total_post_met)
    d["meta"] = dict(cbm=coef.meta["cbm"], tonm=coef.meta["tonm"], order=np.array(coef.meta["order"], dtype=object),
                     controlled=float(coef.meta["controlled"]), has_met=float(coef.meta["has_met"]),
                     metric=coef.meta["metric"])
    return d


def workbook_payload(coef, T, design_wfe=0.0, requirement=float("nan"), title="budget", log=(), wavelength_nm=500.0):
    """The JSON-able record a budget spreadsheet could be built from (no spreadsheet is written here): the lines (coef order),
    the totals, the MC columns by line name, the options."""
    mcw, mcm = {}, {}
    if T is not None:
        for i in range(len(T)):
            if T["Kind"][i] == "summary":
                continue
            if "MC_Post_WFC_nm" in T.cols:
                mcw.setdefault(T["Name"][i], T["MC_Post_WFC_nm"][i])
            if "MC_Post_MET_nm" in T.cols:
                mcm.setdefault(T["Name"][i], T["MC_Post_MET_nm"][i])

    def clean(v):
        if isinstance(v, float) and not math.isfinite(v):
            return None
        return v
    return dict(title=title, design_wfe=design_wfe, requirement=clean(float(requirement)), wavelength_nm=wavelength_nm,
                lines=[{k: clean(v) for k, v in coef[key].items()} for key in coef.order],
                total=coef.total, total_pre_wfc=coef.total_pre_wfc, total_post_wfc=coef.total_post_wfc,
                total_pre_met=coef.total_pre_met, total_post_met=coef.total_post_met, meta=coef.meta,
                mc_post_wfc={k: clean(float(v)) for k, v in mcw.items()}, mc_post_met={k: clean(float(v)) for k, v in mcm.items()},
                log=list(log))


def run_budget(sens, spec=None, name=None, out_dir=None, roles=None, control=False, wfs_sigma=None, act_sigma=None,
               met=None, design_wfe=0.0, requirement=float("nan"), ndraw=400, mc_tol=0.10, metric="opd", piston="remove",
               image_motion=None, trans_per_metre=True, seed=1, cbm=None, base_units=None, cov_data=None, say=print,
               write=True):
    """Optical error budget from dw_d* sensitivity Jacobians.  Port of app/mmacos/design/runners/run_budget.m:52-191 (same steps, same
    lines; the options are MATLAB's name/value options as keywords).
    sens: what MATLAB's takes (see `channels_from_sens`): a `<name>_sens.mat` path, a struct with ox / oz / os / og, a single
    dw_d*_multi struct; also this package's harvest dict, its `.npz`, or a list of channel records.
    spec: a group table (a list of row dicts, a dict of columns, a `.csv` path), else suggest_groups proposes one.
    [1] assemble, [2] the group spec (suggest_groups when none, placeholder sigmas 1), [3] the control mask (True = the groups
    tagged Control; an array = given), [3b] the metrology stage (met = dict(drift=table|spec, H, R[, hcols, gauge_units,
    gauge_per_eng])), [4] cov_budget + mc_budget (+ mc_met), [5] to_coef, rollup, the files.
    name, out_dir: from a `<name>_sens.mat` path as MATLAB does (the base name, its folder), else 'budget' and the working folder.
    Files (write=True), in out_dir: `<name>_budget.csv`, `<name>_budget.npz`, `<name>_budget.mat` (coef, v7),
    `<name>_budget_report.txt`, `<name>_budget_wb.json` (the payload a spreadsheet could be built from).  Returns NS(M, spec, cov,
    mc, mc_met, table, coef, total_nm, control, met, csv, npz, mat, report, wbjson).  Warns when cov and MC totals differ by more
    than mc_tol."""
    name, out_dir = _names(sens, name, out_dir)
    out_dir = os.path.abspath(out_dir)
    pth = lambda suf: os.path.join(out_dir, name + suf)
    M = assemble(sens, metric=metric, trans_per_metre=trans_per_metre, piston=piston, image_motion=image_motion, cbm=cbm,
                 base_units=base_units)
    say("\n[1] assembled %s: J %dx%d, nw=%d, channels={%s}, metric=%s" % (
        name, M.J.shape[0], M.J.shape[1], M.nw, ",".join(sorted(set(M.meta.channel))), M.units.metric))
    say("    piston %s (harvest opd_ref %s)%s" % (M.opd_piston, M.harvest_opd_ref, "; image motion removed" if M.image_motion else ""))
    if spec is None:
        T = suggest_groups(M, roles=roles)
        say("[2] no spec given -- suggest_groups proposed %d groups (PLACEHOLDER sigmas = 1; edit them)" % len(T.rows))
    else:
        T = read_spec(spec)
        say("[2] spec: %d group rows" % len(T.rows))
    sp = spec_from_table(T, M, roles=roles, wfs_sigma=wfs_sigma, act_sigma=act_sigma, cov_data=cov_data)
    ctrl = _control_mask(control, sp, M)
    if ctrl is not None and ctrl.any():
        say("[3] control: %d actuator DOFs projected out (post-WFC)" % int(ctrl.sum()))
    else:
        ctrl = None
        say("[3] control: none (uncontrolled budget)")
    mt = None
    if met is not None:
        mt = NS(**met) if isinstance(met, dict) else met
        if not hasattr(mt.drift, "groups"):
            mt.drift = spec_from_table(read_spec(mt.drift), M, roles=roles)
        if not hasattr(mt, "hcols"):
            mt.hcols = None
        say("[3b] metrology: %d drift groups, %d gauges" % (len(mt.drift.groups), np.atleast_2d(mt.H).shape[0]))
    tonm = M.cbm * 1e9
    rc = cov_budget(M, sp, control=ctrl, met=mt)
    rm = rmm = None
    if ndraw > 0:
        rm = mc_budget(M, sp, ndraw=ndraw, control=ctrl, seed=seed)
        rel = abs(rm.total - rc.total) / max(rc.total, np.finfo(float).eps)
        say("[4] covariance total %.4g nm;  MC (%d draws) %.4g nm  [%.1f%%]" % (rc.total * tonm, ndraw, rm.total * tonm, 100 * rel))
        if rel > mc_tol:
            warnings.warn("budget:mc cov vs MC total disagree by %.1f%% (> %.0f%%)" % (100 * rel, 100 * mc_tol), BudgetWarning)
        if rc.controlled:
            say("    uncontrolled (pre-WFC) total %.4g nm;  %d noise row(s)" % (rc.total_pre * tonm, len(rc.extra)))
        if mt is not None:
            act = getattr(sp, "act", None)                       # run_budget.m:134-137: the spec's, not the stage's
            rmm = mc_met(M, mt.drift, mt.H, mt.R, control=ctrl, hcols=mt.hcols, act=act, ndraw=ndraw, seed=seed)
            relm = abs(rmm.total_post - rc.met.total_post) / max(rc.met.total_post, np.finfo(float).eps)
            say("[4b] post-metrology %.4g nm (pre %.4g);  MC %.4g nm  [%.1f%%]" % (
                rc.met.total_post * tonm, rc.met.total_pre * tonm, rmm.total_post * tonm, 100 * relm))
            if relm > mc_tol:
                warnings.warn("budget:mc cov vs MC post-metrology disagree by %.1f%%" % (100 * relm), BudgetWarning)
    else:
        say("[4] covariance total %.4g nm (MC skipped)" % (rc.total * tonm))
    coef = to_coef(rc, M, sp, cbm=M.cbm)
    Tout = rollup(rc, mc=rm, mc_met=rmm, cbm=M.cbm, coef=coef, design_wfe=design_wfe, requirement=requirement)
    say("[5] Total WFE %.4g nm (post-WFC %.4g, post-metrology %.4g)" % (coef.total, coef.total_post_wfc, coef.total_post_met))
    art = NS(M=M, spec=sp, cov=rc, mc=rm, mc_met=rmm, table=Tout, coef=coef, total_nm=coef.total, control=ctrl, met=mt,
             csv=pth("_budget.csv"), npz=pth("_budget.npz"), mat=pth("_budget.mat"), report=pth("_budget_report.txt"),
             wbjson=pth("_budget_wb.json"))
    if write:
        os.makedirs(out_dir, exist_ok=True)
        write_csv(Tout, art.csv)
        say("wrote %s" % art.csv)
        write_report(art.report, name, M, rc, rm, ctrl, Tout)
        say("wrote %s" % art.report)
        save_artifacts(art, name, dict(piston=piston, metric=metric, ndraw=ndraw, seed=seed, image_motion=image_motion is not None))
        lg = [f"budget {name} from a Python harvest (pymacos.design.runners.budget)",
              "piston %s (harvest opd_ref %s)" % (M.opd_piston, M.harvest_opd_ref)]
        with open(art.wbjson, "w") as f:
            json.dump(workbook_payload(coef, Tout, design_wfe, requirement, title=name + " WFE budget", log=lg), f, indent=1)
        say("\nartifacts: %s_budget.{csv,npz,mat,json}, report" % name)
    return art


def save_artifacts(art, name, params):
    """`<name>_budget.npz` (arrays of the model, the budget, the control stage, the table and the coefficients) and
    `<name>_budget.mat` (the coef struct, MATLAB v7, app/mmacos/design/runners/run_budget.m:172)."""
    import scipy.io
    M, rc, rm, T = art.M, art.cov, art.mc, art.table
    d = dict(J=M.J, G=M.G, keep=M.keep, w0=np.asarray([] if M.w0 is None else M.w0), channel=np.array(M.meta.channel, dtype=object),
             iElt=M.meta.iElt, dof=M.meta.dof, mode=M.meta.mode, col_name=np.array(M.meta.name, dtype=object), cbm=M.cbm,
             names=np.array(rc.names, dtype=object), cls=np.array(rc.cls, dtype=object), sigma=rc.sigma, alpha=rc.alpha,
             var=rc.var, wfe=rc.wfe, alpha_pre=rc.alpha_pre, wfe_pre=rc.wfe_pre, total=rc.total, total_pre=rc.total_pre,
             extra_names=np.array([e.name for e in rc.extra], dtype=object), extra_wfe=np.array([e.wfe for e in rc.extra]),
             extra_alpha=np.array([e.alpha for e in rc.extra]),
             control=np.zeros(0, bool) if art.control is None else art.control, coef_total=art.coef.total,
             meta_json=np.array(json.dumps(params)))
    if rm is not None:
        d.update(mc_wfe=rm.wfe, mc_wfe_pre=rm.wfe_pre, mc_total=rm.total, mc_extra_wfe=np.array([e.wfe for e in rm.extra]))
    if art.control is not None and art.control.any():
        Gp, ctl = project_control(M, art.control)
        d.update(Gp=Gp, ctl_idx=ctl.idx, ctl_Gu=ctl.Gu, ctl_rank=ctl.rank, ctl_T=ctl.T)
    if rc.met is not None:
        d.update(met_total_pre=rc.met.total_pre, met_total_post=rc.met.total_post, met_K=rc.met.K, met_post=rc.met.post)
    for k, v in T.cols.items():
        d["T_" + k] = np.array(v, dtype=object) if isinstance(v[0], str) else np.array(v, float)
    np.savez(art.npz, **d)
    scipy.io.savemat(art.mat, _coef_to_mat(art.coef), do_compression=True, oned_as="column")


# ------------------------------------------------------------------------------------------------------------------
# reading MATLAB's files (the record app/pymacos/tests/design/ref/chain/budget/*.mat, a `<name>_sens.mat`)
# ------------------------------------------------------------------------------------------------------------------
def read_mat(path):
    """A MATLAB -v7 file as nested dicts / numpy arrays / lists of str (structs -> dicts, cellstr -> list)."""
    import scipy.io

    def conv(x):
        if isinstance(x, scipy.io.matlab.mat_struct):
            return {k: conv(getattr(x, k)) for k in x._fieldnames}
        if isinstance(x, np.ndarray) and x.dtype == object:
            if x.ndim == 0:
                return conv(x.item())
            if x.ndim == 2:                                   # a cell matrix: a list of rows
                return [[conv(v) for v in row] for row in x]
            return [conv(v) for v in x.ravel()]
        if isinstance(x, np.ndarray) and x.dtype.kind in "US":
            return "" if x.size == 0 else (x.tolist() if x.ndim else str(x))
        return x
    d = scipy.io.loadmat(path, squeeze_me=True, struct_as_record=False)
    return {k: conv(v) for k, v in d.items() if not k.startswith("__")}
