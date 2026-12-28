"""Step D9b: MATLAB's `macos.design.ideal_lens` and `macos.design.ideal_lens_emit`
(app/mmacos/src/+macos/+design/ideal_lens.m, ideal_lens_emit.m): the two surfaces of an ideal plano singlet and their
Rx element text.

Units: lengths in the unit of the prescription (mm in the record).  The two surfaces are in light order along +axis:
a flat front (air to glass) then the powered back (glass to air), for both modes.  `Kr` of the flat is the engine's
sentinel -1e22; the powered surface has `Kr = +(n-1)*|f|`, `Kc = -n^2` (type 'conic') or 0 ('spherical').
"""
import math

import numpy as np

from .coating import opt_member, opt_nonnegative, opt_positive
from .errors import DesignError
from .glass import _must_be_positive_arg
from .lens import _div
from .mltext import sprintf
from .telescope.mlinalg import norm3


def conic_sag(Rmag, Kc, r):
    """MATLAB `conic_sag` of ideal_lens.m: the exact sag of a conic of vertex radius `Rmag` and conic constant `Kc`
    at height `r`, z = c r^2 / (1 + sqrt(1 - (1+Kc) c^2 r^2)), c = 1/Rmag; the parabolic 0.5 c r^2 where the radicand
    is not positive."""
    c = _div(1.0, Rmag)
    rad = 1 - ((1 + Kc) * (c * c)) * (r * r)
    if rad <= 0:
        return (0.5 * c) * (r * r)
    return _div(c * (r * r), 1 + math.sqrt(rad))


def ideal_lens(f, D, type="conic", mode="focus", n=1.5, thickness=0, edge_margin=2.0, name="lens"):
    """MATLAB `macos.design.ideal_lens(f, D, 'type', ..., 'mode', ..., 'n', ..., 'thickness', ..., 'edge_margin',
    ..., 'name', ...)`: a dict with MATLAB's fields `f D n type mode thickness name Rmag surf vertex_span`; `surf` is
    a list of two dicts (`name kind surface Kr Kc ap indref dz`).  `thickness` 0 means the sag-aware default (the
    conic sag at D/2 plus `edge_margin`).  Refusals: `MATLAB:validators:*` for the arguments; identifier '' when the
    surfaces would overlap (thickness not above the sag)."""
    f = float(f)
    D = float(D)
    if f == 0:
        raise DesignError("MATLAB:validators:mustBeNonzero", "Invalid argument at position 1. Value must not be zero.")
    _must_be_positive_arg(D, 2)
    opt_member(type, "type", ("conic", "spherical"))
    opt_member(mode, "mode", ("focus", "collimate"))
    n = float(n)
    opt_positive(n, "n")
    thickness = float(thickness)
    opt_nonnegative(thickness, "thickness")
    edge_margin = float(edge_margin)
    opt_nonnegative(edge_margin, "edge_margin")

    Rmag = (n - 1) * abs(f)
    a = D / 2
    Kc_pow_ = 0.0
    if type == "conic":
        Kc_pow_ = -(n * n)
    sag = conic_sag(Rmag, Kc_pow_, a)
    t = thickness
    if t == 0:
        t = sag + edge_margin
    if not t > sag:
        raise DesignError("", sprintf("ideal_lens: thickness %.3g < powered-surface sag %.3g at r=%.3g -> surfaces "
                                      "overlap in the beam. Increase thickness.", t, sag, a))

    L = {}
    L["f"] = f
    L["D"] = D
    L["n"] = n
    L["type"] = type
    L["mode"] = mode
    L["thickness"] = t
    L["name"] = name

    L["Rmag"] = (n - 1) * abs(f)
    Kr_pow = +L["Rmag"]
    if type == "conic":
        Kc_pow = -(n * n)
    else:
        Kc_pow = 0.0
    KR_FLAT = -1.0e22

    flat = {"name": name + "_flat", "kind": "Refractor", "surface": "Flat", "Kr": KR_FLAT, "Kc": 0.0, "ap": D / 2}
    pow_ = {"name": name + "_pow", "kind": "Refractor", "surface": "Conic", "Kr": Kr_pow, "Kc": Kc_pow, "ap": D / 2}

    s1 = dict(flat)
    s1["indref"] = n
    s1["dz"] = 0.0
    s2 = dict(pow_)
    s2["indref"] = 1.0
    s2["dz"] = t
    L["surf"] = [s1, s2]
    L["vertex_span"] = t
    return L


def ideal_lens_emit(L, iElt0, vpt_front, psi=(0, 0, 1), fmt="%.10E"):
    """MATLAB `macos.design.ideal_lens_emit(L, iElt0, vpt_front, psi, 'fmt', fmt)`: the two Refractor element blocks
    of the lens `L` (a dict from `ideal_lens`) as Rx text, numbered from `iElt0`, front vertex at `vpt_front` (3
    numbers; a scalar is expanded to three equal ones, likewise `psi`), optical axis `psi` (3 numbers, normalized here; zeros give NaN as in MATLAB); the second vertex is
    `L['surf'][1]['dz']` along `psi`.  Lines joined by a newline; the text ends with the newline after the last
    block's empty line, as MATLAB's.  Refusals: `MATLAB:validators:mustBeInteger`/`mustBePositive` (iElt0, position
    2) and `MATLAB:validation:IncompatibleSize` (a vector of other than 3 numbers, positions 3 and 4)."""
    iElt0 = float(iElt0)
    if not (math.isfinite(iElt0) and iElt0 == math.floor(iElt0)):
        raise DesignError("MATLAB:validators:mustBeInteger", "Invalid argument at position 2. Value must be integer.")
    _must_be_positive_arg(iElt0, 2)
    vpt_front = np.asarray(vpt_front, dtype=float).reshape(-1)
    if vpt_front.size == 1:                      # a scalar is expanded to three equal numbers (MATLAB's argument block)
        vpt_front = np.full(3, vpt_front[0])
    if vpt_front.size != 3:
        raise DesignError("MATLAB:validation:IncompatibleSize",
                          "Invalid argument at position 3. Value must be a vector with 3 elements.")
    psi = np.asarray(psi, dtype=float).reshape(-1)
    if psi.size == 1:
        psi = np.full(3, psi[0])
    if psi.size != 3:
        raise DesignError("MATLAB:validation:IncompatibleSize",
                          "Invalid argument at position 4. Value must be a vector with 3 elements.")
    nrm = norm3(psi)
    psi = np.array([_div(float(psi[i]), nrm) for i in range(3)])
    F = fmt
    lines = []
    for k in range(1, len(L["surf"]) + 1):
        s = L["surf"][k - 1]
        vpt = [float(vpt_front[i]) + s["dz"] * float(psi[i]) for i in range(3)]
        ie = iElt0 + (k - 1)
        lines.append(sprintf("             iElt=  %d", ie))
        lines.append(sprintf("          EltName=  %s", s["name"]))
        lines.append("          Element=  Refractor")
        lines.append(sprintf("          Surface=  %s", s["surface"]))
        lines.append(sprintf("            KrElt=  " + F, s["Kr"]))
        lines.append(sprintf("            KcElt=  " + F, s["Kc"]))
        lines.append(sprintf("           psiElt=  %.10E  %.10E  %.10E", *[float(x) for x in psi]))
        lines.append(sprintf("           VptElt=  %.10E  %.10E  %.10E", *vpt))
        lines.append(sprintf("           RptElt=  %.10E  %.10E  %.10E", *vpt))
        lines.append(sprintf("           IndRef=  " + F, s["indref"]))
        lines.append("           Extinc=  0.0D+00")
        lines.append("            nCoat=  0")
        lines.append("             xObs=  1.0D+00  0.0D+00  0.0D+00")
        lines.append("             nObs=  0")
        lines.append("           ApType=  Circular")
        lines.append(sprintf("            ApVec=  " + F + "  0.0D+00  0.0D+00", s["ap"]))
        lines.append("         PropType=  Geometric")
        lines.append("             zElt=  1.0D+22")
        lines.append("          nECoord=  -6")
        lines.append("")
    return "\n".join(lines)
