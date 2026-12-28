"""Port of `+macos/+design/prop_layout.m`: a geometric bench deck turned into a diffraction deck.

Method (the MATLAB's).  The source deck has one label per element, in light order: `optic` and `marker` are copied
verbatim, `focus` becomes a focal-mask QUARTET (four Return surfaces: a flat at the focus, the exit-pupil sphere
with `PropType=NF1`, the focus itself as the mask plane `NF2`, the same sphere again), `image` becomes the far-field
TRIPLE (a flat Return, the `ExitPupil` sphere with `FarField`, the detector as a FocalPlane) and a requested leg
`k -> k+1` (`nf_legs`) gets a near-field PAIR (`Prop<k>_start` at station k with `zElt = -L`, `Prop<k>_end` at
station k+1 with `zElt = 0`, L the chief-ray distance).  Every inserted surface has its vertex on the traced chief
pierce of its station and its axis along the chief.  The segment directions come from the PIERCE POINTS, never from
the ray buffer's direction.

The sign that is load-bearing: both spheres of a quartet carry `zElt = +R`, written from one variable, so that the
engine's chirp argument of the sandwich is zero and the round trip with no mask is the identity.

R of each focus is MEASURED: the engine's exit-pupil finder is run on a truncated deck (the optics before the
focus, then the quartet's first two surfaces and the focus as a FocalPlane), written to a scratch folder.  The
`ExitPupil` sphere of the terminal is first written with a seed radius, then re-measured on the assembled deck
(radius, vertex and axis) and rewritten.  `verify` (default true) reloads the output deck, traces it, compares the
chief pierce at every original station with the source's and reads the PSF peak (it must sit on the pixel
`floor(N/2) + 1`).

Units: those of the deck (its `BaseUnits`); the radii, vertices and lengths written are in them.  Element numbers
are 1-based (the engine's), the list `B` of blocks is 0-based inside Python.  The engine is started again at
`model` several times, as the MATLAB does (`session.restart`): the order of the engine calls is the MATLAB's.

Returns a dict: `out` (as given), `nElt`, `ix` (element name -> its 1-based number in the output deck), `R` (focus
name -> radius, and `ExitPupil`), `station` (the 1-based numbers of the original stations in the output deck),
`chk` (a dict of ten fields, or None when `verify` is false).

MATLAB behaviour reproduced that is a fault or a quirk, listed in the report of the slice: `regexprep` replaces
EVERY match (the text of `sub_` and `write_deck_` says "one" nowhere); the focus at station 1 or an image at
station 1 raise MATLAB's subscript error; a failed intensity read in `verify_` leaves the PSF fields as the MATLAB
leaves them (its `catch` is empty) and the closing `fprintf` of `verify_` then fails on the field `psf_centre`:
that failure is MATLAB's OWN, reproduced here as a DesignError `MATLAB:nonExistentField`, not a fault of the port."""
import math
import os
import re
import shutil
import tempfile

import numpy as np

from . import session
from .errors import DesignError
from .mltext import sprintf
from .rxtext import _read
from .pupilq import fex as _fex
from .system import _load_rx, check_model_size
from .telescope.mlinalg import norm3

_M = re.M | re.A          # MATLAB 'lineanchors' (and \s as ASCII white space)

_KEYWORDS = ("break", "case", "catch", "classdef", "continue", "else", "elseif", "end", "for", "function", "global",
             "if", "otherwise", "parfor", "persistent", "return", "spmd", "switch", "try", "while")


def make_valid_name(s):
    """MATLAB `matlab.lang.makeValidName(s)` (default options): a keyword gets the prefix `x` and a capital; white
    space is removed and the letter after it capitalized; any other character not a letter, digit or underscore
    becomes `_`; a first character that is not a letter gets the prefix `x`; at most 63 characters.  Only names of
    letters, digits and underscores that start with a letter are in the record (the rest is not pinned)."""
    if re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", s) and s not in _KEYWORDS and len(s) <= 63:
        return s
    if s in _KEYWORDS:
        return "x" + s[0].upper() + s[1:]
    out = []
    up = False
    for ch in s:
        if ch in " \t\n\r\f\v":
            up = True
            continue
        if not re.fullmatch(r"[A-Za-z0-9_]", ch):
            ch = "_"
        if up and out:
            ch = ch.upper()
        up = False
        out.append(ch)
    t = "".join(out)
    if not t or not re.match(r"[A-Za-z]", t):
        t = "x" + t
    return t[:63]


def _validate_model(model):
    """`opts.model (1,1) double {mustBeInteger, mustBePositive}` (the texts are MATLAB's for mustBePositive)."""
    a = np.asarray(model)
    if a.size != 1 or a.dtype.kind not in "biuf":
        raise DesignError("MATLAB:validation:IncompatibleSize", "Invalid value for 'model' argument. "
                          "Value must be a real scalar.")
    v = float(a.reshape(-1)[0])
    if not (math.isfinite(v) and v == math.floor(v)):
        raise DesignError("MATLAB:validators:mustBeInteger", "Invalid value for 'model' argument. "
                          "Value must be integer.")
    if not v > 0:
        raise DesignError("MATLAB:validators:mustBePositive", "Invalid value for 'model' argument. "
                          "Value must be positive.")
    return int(v)


def _fileparts_default(src):
    """`[d, b] = fileparts(src); fullfile(d, [b '_prop.in'])`."""
    i = src.rfind("/")
    d = src[:i + 1] if i >= 0 else ""
    name = src[i + 1:]
    j = name.rfind(".")
    b = name[:j] if j >= 0 else name
    f = b + "_prop.in"
    if not d:
        return f
    if d.endswith("/") and len(d) >= 1:
        return d + f
    return d + "/" + f


def _init(model):
    """MATLAB `macos.init(model)`: the size check, then the engine started (the first time) or started again."""
    check_model_size(model)
    if session.size() is None:
        session.macos(model)
    else:
        session.restart(model)


def _ix0(k, n):
    """The 1-based `k` as a 0-based index of an array of length `n`; MATLAB's subscript error where it is outside."""
    if k < 1 or k > n:
        raise DesignError("MATLAB:badsubscript", "Index in position 2 is invalid. Array indices must be positive "
                          "integers or logical values.")
    return k - 1


# =================================================================================================================
def prop_layout(src, kinds, out="", nf_legs=None, ngridpts=None, model=512, stop_name="", verify=True):
    """MATLAB `macos.design.prop_layout(src, kinds, 'out', out, 'nf_legs', nf_legs, 'ngridpts', ngridpts,
    'model', model, 'stop_name', stop_name, 'verify', verify)`.  See the module text.

    `src` the geometric deck (path); `kinds` a list of `optic`, `marker`, `focus`, `image` (one per element);
    `out` the output path (default: the source's folder and stem plus `_prop.in`); `nf_legs` the stations whose gap
    to the next gets a near-field pair (default: the gap entering the first marker, if it is not the first element);
    `ngridpts` the ray grid of the output deck (odd; None keeps the source's); `model` the engine's model size;
    `stop_name` the EltName of the aperture stop ('' : the deck declares its own); `verify` trace and check the
    result.  Raises DesignError with MATLAB's identifier and text."""
    # MATLAB's argument block: `src`, then `kinds`, then the options (here: `model`), then the body.
    if not isinstance(src, str):
        raise DesignError("MATLAB:validation:UnableToConvert", "Invalid value for 'src' argument.")
    if not isinstance(kinds, (list, tuple)):                     # NOT PINNED: the identifier and text of `(1,:) cell`
        raise DesignError("MATLAB:validation:UnableToConvert", "Invalid value for 'kinds' argument.")
    model = _validate_model(model)
    if not os.path.isfile(src):
        raise DesignError("", sprintf("prop_layout: %s not found", src))
    valid = ("optic", "marker", "focus", "image")
    kinds = [str(q) for q in kinds]
    for k in range(1, len(kinds) + 1):
        if kinds[k - 1] not in valid:
            raise DesignError("", sprintf('prop_layout: kinds{%d} = "%s" is not one of optic|marker|focus|image',
                                          k, kinds[k - 1]))
    if not out:
        out = _fileparts_default(src)
    nST = len(kinds)
    verify = bool(verify)

    # ---- 1) chief-ray pierce at every station ----------------------------------------------------------------
    # Segment directions come from the PIERCE POINTS, never from the ray buffer's direction.
    _init(model)
    nE = _load_rx(src)
    if nE != nST:
        raise DesignError("", sprintf("prop_layout: %s has %d elements, kinds has %d", src, nE, nST))
    m = session.engine()
    # ONE traced pass, read through the engine's RayPosHist; ray 1 is the chief.
    with session.quiet():
        m.ray_hist("on")
        _rms, nrays, _npts = m.trace_rays(int(nE))
        h = m.ray_pos_hist(int(nrays))
        m.ray_hist("off")
    cp = np.asarray(h["P"], dtype=float)[:, 0, 1:]               # 3 x nST, chief pierces
    ok_st = np.asarray(h["ok"], dtype=bool)[0, 1:]               # chief reached this station

    def uin(k):
        return unit_(cp[:, _ix0(k, cp.shape[1])] - cp[:, _ix0(k - 1, cp.shape[1])])

    def need(k):
        if not ok_st[_ix0(k, ok_st.shape[0])]:
            raise DesignError("", sprintf("prop_layout: the chief ray does not reach station %d (%s) -- its pose "
                                          "cannot be measured", k, kinds[k - 1]))

    nf = np.zeros(0) if nf_legs is None else np.asarray(nf_legs, dtype=float).reshape(-1)
    if nf.size == 0:
        im = [i for i, q in enumerate(kinds, start=1) if q == "marker"]
        if im and im[0] > 1:
            nf = np.array([float(im[0] - 1)])

    # ---- 2) sphere radius per focus, by FEX on a truncated deck ----------------------------------------------
    blocks = split_elements_(_read(src))
    hdr = blocks[0]
    foot = blocks[-1]
    ebl = blocks[1:-1]
    tmpd = tempfile.mkdtemp(prefix="tp")
    try:
        R = {}
        fnames = {}
        for k in [i for i, q in enumerate(kinds, start=1) if q == "focus"]:
            need(k)
            need(k - 1)
            nm = eltname_(ebl[k - 1], sprintf("Focus%d", k))
            fnames[k] = nm
            ck = cp[:, k - 1]
            R[make_valid_name(nm)] = fex_radius_(hdr, foot, ebl, k, ck, uin(k),
                                                 0.5 * norm3(ck - cp[:, k - 2]), nm, model, tmpd, stop_name)
            print(sprintf("[prop_layout] %-12s exit-pupil radius = %.10f (FEX)\n", nm, R[make_valid_name(nm)]),
                  end="")

        # ---- 3) assemble -------------------------------------------------------------------------------------
        Z_PLANE = 1.0e22
        KR_FLAT = -1.0e22
        B = []
        rs_seed = math.nan
        newidx = np.zeros(nST, dtype=int)
        for k in range(1, nST + 1):
            kind = kinds[k - 1]
            if kind == "focus":
                nm = fnames[k]
                r = R[make_valid_name(nm)]
                u = uin(k)
                F = cp[:, k - 1]
                B.append(render_(nm + "_FPreturn", "Return", "Flat", "Geometric", F, u, KR_FLAT, Z_PLANE))
                B.append(render_(nm + "_EPreturn", "Return", "Conic", "NF1", F - r * u, u, -r, r))
                B.append(convert_marker_(ebl[k - 1], "Return", "Flat", "NF2", F, u, KR_FLAT, Z_PLANE))
                newidx[k - 1] = len(B)                           # the MASK plane, 3rd of four
                B.append(render_(nm + "_EPreturn2", "Return", "Conic", "Geometric", F - r * u, u, -r, r))
            elif kind == "image":
                need(k)
                need(k - 1)
                u = uin(k)
                F = cp[:, k - 1]
                rs_seed = 0.5 * norm3(cp[:, k - 1] - cp[:, k - 2])
                B.append(render_("FP_return", "Return", "Flat", "Geometric", F, -u, KR_FLAT, Z_PLANE))
                B.append(render_("ExitPupil", "Return", "Conic", "FarField", F - rs_seed * u, u, -rs_seed, rs_seed))
                B.append(convert_marker_(ebl[k - 1], "", "Flat", "Geometric", F, u, KR_FLAT, Z_PLANE))
                newidx[k - 1] = len(B)                           # the detector, 3rd of three
            else:
                B.append(ebl[k - 1])
                newidx[k - 1] = len(B)

            if np.any(nf == k) and k < nST:
                need(k)
                need(k + 1)
                d = cp[:, k] - cp[:, k - 1]
                u = unit_(d)
                L = norm3(d)
                B.append(render_(sprintf("Prop%d_start", k), "Reference", "Flat", "NFPlane", cp[:, k - 1], u,
                                 KR_FLAT, -L))
                B.append(render_(sprintf("Prop%d_end", k), "Reference", "Flat", "Geometric", cp[:, k], u,
                                 KR_FLAT, 0.0))
        write_deck_(out, hdr, B, foot, ngridpts)

        # ---- 4) re-measure the terminal sphere on the ASSEMBLED deck ------------------------------------------
        if not math.isnan(rs_seed):
            _init(model)
            _load_rx(out)
            iep = find_named_(B, "ExitPupil")
            set_stop_(out, stop_name)
            s = fex_(out)
            rs = abs(s["rad"])
            # Take FEX's POSE, not just its radius (a radius alone is not a pupil).
            B[iep - 1] = render_("ExitPupil", "Return", "Conic", "FarField", s["vpt"], s["psi"], -rs, rs)
            write_deck_(out, hdr, B, foot, ngridpts)
            print(sprintf("[prop_layout] %-12s exit-pupil radius = %.10f (FEX, seed %.10f)\n",
                          "ExitPupil", rs, rs_seed), end="")
            R["ExitPupil"] = rs

        info = {"out": out, "nElt": len(B), "ix": index_map_(B), "R": R, "station": newidx, "chk": None}
        if verify:
            info["chk"] = verify_(out, src, newidx, cp, model)
        return info
    finally:
        shutil.rmtree(tmpd)


# =================================================================================================================
def verify_(out, src, newidx, cp, model):
    """The diffraction deck must put the chief ray where the geometric one did, at every ORIGINAL station (`newidx`
    comes from the assembly), and the far-field terminal must put the on-axis PSF on the pixel `floor(N/2) + 1`.
    Returns the dict of ten fields (nElt, nRays, nPass, chief_max, chief, psf_row, psf_col, psf_centred, psf_peak,
    psf_centre); prints one line."""
    _init(model)
    n = _load_rx(out)
    m = session.engine()
    with session.quiet():
        _rms, nrays, _npts = m.trace_rays(int(n))
        nrays = int(nrays)
        _pos, _dr, _opl, ok_trace, ok_pass = m.getRayInfo(nrays)
    nPass = int(np.count_nonzero(np.asarray(ok_pass, dtype=bool).reshape(-1)
                                 & np.asarray(ok_trace, dtype=bool).reshape(-1)))
    chk = {"nElt": int(n), "nRays": nrays, "nPass": nPass}
    with session.quiet():
        m.ray_hist("on")
        m.trace_rays(int(n))
        hh = m.ray_pos_hist(nrays)
        m.ray_hist("off")
    d = np.full(len(newidx), np.nan)
    HP = np.asarray(hh["P"], dtype=float)
    HK = np.asarray(hh["ok"], dtype=bool)
    for k in range(1, len(newidx) + 1):
        if not HK[0, int(newidx[k - 1])]:                        # chief not at this station
            continue
        d[k - 1] = norm3(HP[:, 0, int(newidx[k - 1])] - cp[:, k - 1])
    fin = d[np.isfinite(d)]
    chk["chief_max"] = float(np.max(fin)) if fin.size else np.zeros(0)
    chk["chief"] = d
    # PSF centring: a mis-posed exit-pupil sphere still traces and still makes a PSF, just not there.
    chk["psf_row"] = math.nan
    chk["psf_col"] = math.nan
    chk["psf_centred"] = False
    try:
        with session.quiet():
            I = np.asarray(m.intensity(int(n)), dtype=float)
        flat = I.ravel(order="F")
        if np.all(np.isnan(flat)):
            ii = 0
            peak = math.nan
        else:
            ii = int(np.nanargmax(flat))
            peak = float(flat[ii])
        nr = I.shape[0]
        chk["psf_peak"] = peak
        chk["psf_row"] = ii % nr + 1
        chk["psf_col"] = ii // nr + 1
        ctr = nr // 2 + 1
        chk["psf_centre"] = ctr
        chk["psf_centred"] = bool(chk["psf_row"] == ctr and chk["psf_col"] == ctr)
    except Exception:
        pass
    if "psf_centre" not in chk:
        raise DesignError("MATLAB:nonExistentField", 'Unrecognized field name "psf_centre".')
    print(sprintf("[prop_layout] verify: %d elements, %d/%d rays, chief agrees with %s to %.3g; PSF peak at "
                  "[%d %d] (centre %d) -> %s\n", n, chk["nPass"], chk["nRays"], src, chk["chief_max"],
                  chk["psf_row"], chk["psf_col"], chk["psf_centre"],
                  "CENTRED" if chk["psf_centred"] else "OFF-CENTRE"), end="")
    return chk


def find_named_(B, nm):
    """The 1-based number of the first block whose first EltName is `nm`."""
    for k in range(1, len(B) + 1):
        t = re.search(r"^\s*EltName=\s*(\S+)", B[k - 1], _M)
        if t is not None and t.group(1) == nm:
            return k
    raise DesignError("prop_layout:noElt", sprintf("no element named %s in the assembled deck", nm))


def eltname_(blk, dflt):
    """The block's EltName, or `dflt`."""
    t = re.search(r"^\s*EltName=\s*(\S+)", blk, _M)
    return dflt if t is None else t.group(1)


def fex_radius_(hdr, foot, ebl, k, F, u, rs, nm, model, tmpd, stopnm):
    """Exit-pupil radius conjugate to the focus at station k: the optics 1..k-1, the flat at the focus, the seed
    sphere, the focus as a FocalPlane, written to the scratch folder, the engine started, the deck loaded, the stop
    set by name, FEX; the radius is `abs(rad)`."""
    B = list(ebl[:k - 1])
    B.append(render_(nm + "_FPreturn", "Return", "Flat", "Geometric", F, u, -1.0e22, 1.0e22))
    B.append(render_(nm + "_EPreturn", "Return", "Conic", "Geometric", F - rs * u, u, -rs, rs))
    B.append(render_(nm, "FocalPlane", "Flat", "Geometric", F, u, -1.0e22, 1.0e22))
    f = tmpd + "/" + sprintf("fex_%s.in", make_valid_name(nm))
    write_deck_(f, hdr, B, foot, None)                           # keep the bare ray grid
    _init(model)
    _load_rx(f)
    set_stop_(f, stopnm)
    s = fex_(f)
    return abs(s["rad"])


def set_stop_(rx, stopnm):
    """Point the engine's stop at the named element in THIS deck (by name: quartets shift every downstream index).
    '' does nothing.  Raises `macos:design:prop_layout:stop` when no element has that name."""
    if not stopnm:
        return
    nm = [t.group(1) for t in re.finditer(r"^\s*EltName=\s*(\S+)", _read(rx), _M)]
    if stopnm not in nm:
        raise DesignError("macos:design:prop_layout:stop",
                          sprintf('prop_layout: no element named "%s" to use as the stop', stopnm))
    i = nm.index(stopnm) + 1
    m = session.engine()
    with session.quiet():
        m.stop(int(i), np.array([0.0, 0.0]))


def fex_(rx):
    """`macos.fex()` (the session's axis) with the actionable hint attached: `macos:fex:noStop` becomes
    `macos:design:prop_layout:nostop`.  Returns a dict vpt, psi (3,), rad."""
    m = session.engine()
    mode = 0 if m.modes()["centroid"] else 1                     # mode = double(~md.centroid)
    try:
        vpt, psi, rad = _fex(mode)
    except DesignError as e:
        if e.identifier == "macos:fex:noStop":
            raise DesignError("macos:design:prop_layout:nostop", sprintf(
                "prop_layout: %s declares no aperture stop, so FEX cannot find the exit pupil.  Pass 'stop_name' "
                "(the EltName of the stop), or emit ApStop= in the deck header.", rx))
        raise
    return {"vpt": np.asarray(vpt, dtype=float).reshape(-1), "psi": np.asarray(psi, dtype=float).reshape(-1),
            "rad": float(rad)}


def write_deck_(path, hdr, B, foot, ngridpts):
    """Renumber `iElt`, patch `nElt` and `nGridpts`, write.  The `iElt` substitution is line-anchored ('iElt' is a
    substring of 'psiElt').  `regexprep` replaces every match."""
    n = len(B)
    B = list(B)
    for k in range(1, n + 1):
        B[k - 1] = re.sub(r"^(\s*)iElt=\s+\d+",
                          lambda mm, k=k: mm.group(1) + sprintf("iElt=  %d", k), B[k - 1], flags=_M)
    hdr = re.sub(r"^(\s*)nElt=\s+\d+", lambda mm: mm.group(1) + sprintf("nElt=  %d", n), hdr, flags=_M)
    if ngridpts is not None and np.size(ngridpts) > 0:
        hdr = re.sub(r"^(\s*)nGridpts=\s+\d+",
                     lambda mm: mm.group(1) + sprintf("nGridpts=  %d", ngridpts), hdr, flags=_M)
    try:
        with open(path, "w", newline="", encoding="utf-8", errors="surrogateescape") as fh:
            fh.write(hdr)
            for k in range(n):
                fh.write(B[k])
            fh.write(foot)
    except OSError:
        raise DesignError("", sprintf("prop_layout: cannot write %s", path))


def render_(nm, element, surface, prop, vpt, psi, kr, zElt):
    """One inserted surface block.  `zElt` is written with the same format everywhere, so a quartet's two spheres,
    fed the same variable, carry byte-identical digits."""
    def F(v):
        return sprintf("  %.16E  %.16E  %.16E", float(v[0]), float(v[1]), float(v[2]))
    L = [""]
    L.append("             iElt=  0")
    L.append(sprintf("          EltName=  %s", nm))
    L.append(sprintf("          Element=  %s", element))
    L.append(sprintf("          Surface=  %s", surface))
    L.append(sprintf("            KrElt=%.16E", kr))
    L.append("            KcElt=0.0E+00")
    L.append(sprintf("           psiElt=%s", F(psi)))
    L.append(sprintf("           VptElt=%s", F(vpt)))
    L.append(sprintf("           RptElt=%s", F(vpt)))
    L.append("           IndRef=1.0E+00")
    L.append("           Extinc=0.0E+00")
    L.append("            nCoat=  0")
    L.append("             nObs=  0")
    L.append("           ApType=  None")
    L.append(sprintf("         PropType=  %s", prop))
    L.append(sprintf("             zElt=%.16E", zElt))
    L.append("          nECoord= -6")
    return "\n".join(L) + "\n"


def convert_marker_(blk, element, surface, prop, vpt, psi, kr, z):
    """Retype a bare-deck marker in place, keeping every other field verbatim.  element='' leaves Element= alone."""
    def v3(v):
        return sprintf("  %.16E  %.16E  %.16E", float(v[0]), float(v[1]), float(v[2]))
    if element:
        blk = sub_(blk, "Element", "  " + element)
    blk = sub_(blk, "Surface", "  " + surface)
    blk = sub_(blk, "PropType", "  " + prop)
    blk = sub_(blk, "KrElt", sprintf("%.16E", kr))
    blk = sub_(blk, "zElt", sprintf("%.16E", z))
    blk = sub_(blk, "psiElt", v3(psi))
    blk = sub_(blk, "VptElt", v3(vpt))
    blk = sub_(blk, "RptElt", v3(vpt))
    return blk


def sub_(blk, key, value):
    """Replace a key's value in a block (`regexprep` with 'lineanchors', 'dotexceptnewline'; EVERY match is
    replaced, and each key occurs once in a block).  The replacement is passed LITERALLY."""
    return re.sub(r"^(\s*)" + key + r"=.*$", lambda mm: mm.group(1) + key + "=" + value, blk, flags=_M)


def split_elements_(txt):
    """[header, e1..eN, footer], split on `iElt=` / `nOutCord=`; each block ends with one newline added to the
    joined lines (so the footer ends with an extra one when the text ends with a newline)."""
    lines = re.split(r"\r?\n", txt)
    ei = [i + 1 for i, ln in enumerate(lines) if re.search(r"^\s*iElt=", ln, re.A) is not None]
    fi = [i + 1 for i, ln in enumerate(lines) if re.search(r"^\s*nOutCord=", ln, re.A) is not None]
    if not ei:
        raise DesignError("", "prop_layout: no iElt= lines found")
    if not fi:
        raise DesignError("", "prop_layout: no nOutCord= footer found")
    fi = fi[0]

    def join_(a, b):
        return "\n".join(lines[a - 1:b]) + "\n"
    blocks = [join_(1, ei[0] - 1)]
    for k in range(len(ei)):
        b = ei[k + 1] - 1 if k < len(ei) - 1 else fi - 1
        blocks.append(join_(ei[k], b))
    blocks.append(join_(fi, len(lines)))
    return blocks


def index_map_(B):
    """EltName (made a valid name) -> 1-based number of its block (a later block of the same name wins)."""
    ix = {}
    for k in range(1, len(B) + 1):
        nm = re.search(r"^\s*EltName=\s*(\S+)", B[k - 1], _M)
        if nm is None:
            continue
        ix[make_valid_name(nm.group(1))] = k
    return ix


def unit_(v):
    """`v(:)/norm(v)`."""
    v = np.asarray(v, dtype=float).reshape(-1)
    return v / norm3(v)
