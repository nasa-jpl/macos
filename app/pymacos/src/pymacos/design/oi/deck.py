"""Port of oi_deck.m and of the helper fill_ of offset_imager.m: the prescription ("deck") text of the offset
imager's five-element train from a design struct.

Pure text emission, no engine call.  One global frame, metres, the beam enters +z, KrElt = signed CODE V radius,
psiElt (0,0,-1)-style tilted by alpha about x.  The stop is a REFERENCE element (element 2) at the stop plane with its
vertex at the stop centre; there is no ApStop= line.  Element numbers are the engine's, 1-based.  MATLAB's
oi_deck.m header mentions `oi_write`, which does not exist in the library; `write` here only writes the text to
a file (no MATLAB counterpart)."""
import numpy as np

from ..errors import DesignError
from ..telescope.mlinalg import norm3
from .geometry import cosd, nonempty, sind


def _v3(v):
    return "%.16E  %.16E  %.16E" % (v[0], v[1], v[2])


def deck_text(X):
    """oi_deck.m (lines 1 to 133): the .in text of design X (dict).  Fields (units as the MATLAB header gives
    them): R (3, m, signed radii), K (3, conics), asph (3x3, engine AsphCoefs per mirror, h^4 h^6 h^8 terms, m^-3,
    m^-5, m^-7; a zero row emits Surface=Conic), zern (list of 3: None or {modes (N), coef (N, m), lMon (m)},
    BornWolf, engine mode numbers; its asph row must be zero), yde (3, m, global y), ade (3, deg, tilt about x),
    z_m1 (m), spacings (3, m, signed [m1->stop, stop->m2, m2->m3]), stopC (3, m, global), fpa {Vpt (3, m),
    psi (3, unit normal)}, EPD_m (m), WL_m (m), sampling (count), name (str).  The source lines are placeholders."""
    z_m1 = X["z_m1"]
    z_stop = z_m1 + X["spacings"][0]
    z_m2 = z_stop + X["spacings"][1]
    z_m3 = z_m2 + X["spacings"][2]
    zEl = [z_m1, z_m2, z_m3]

    M = []
    for m in range(3):
        al = X["ade"][m]
        M.append(dict(Vpt=np.array([0.0, X["yde"][m], zEl[m]]),
                      psi=np.array([0.0, sind(al), -cosd(al)]),
                      frame=dict(x=np.array([1.0, 0.0, 0.0]),
                                 y=np.array([0.0, cosd(al), sind(al)]),
                                 z=np.array([0.0, -sind(al), cosd(al)]))))

    s = "%% MACOS prescription -- offset_imager template (%s)\n" % X["name"]
    s += "% emitted by oi_deck.m; stop = Reference elt 2 (native STOP aiming)\n"
    s += "% Source Definition\n"
    s += "        ChfRayDir=  %s\n" % _v3([0.0, 0.0, 1.0])
    s += "        ChfRayPos=  %s\n" % _v3([0.0, 0.0, -1.0])
    s += "          zSource=1.0E+22\n"
    s += "        BaseUnits=  m\n"
    s += "        WaveUnits=  m\n"
    s += "           IndRef=1.0E+00\n"
    s += "           Extinc=0.0E+00\n"
    s += "          Wavelen=%.16E\n" % X["WL_m"]
    s += "             Flux=1.0E+00\n"
    s += "         Aperture=%.16E\n" % X["EPD_m"]
    s += "         Obscratn=0.0E+00\n"
    s += "         GridType=  Circular\n"
    s += "         nGridpts=  %d\n" % X["sampling"]
    s += "            xGrid=  %s\n" % _v3([1.0, 0.0, 0.0])
    s += "            yGrid=  %s\n" % _v3([0.0, 1.0, 0.0])
    s += "% Element Definitions\n"
    s += "             nElt=  5\n"

    s += elt_mirror_(1, "M1", X, M[0], abs(z_stop - z_m1), 1)

    stopC = X["stopC"]
    s += "             iElt=  2\n"
    s += "          EltName=  Stop\n"
    s += "          Element=  Reference\n"
    s += "          Surface=  Flat\n"
    s += "            KrElt=-1.0000000000000000E+22\n"
    s += "            KcElt=0.0000000000000000E+00\n"
    s += "           psiElt=  %s\n" % _v3([0.0, 0.0, -1.0])
    s += "           VptElt=  %s\n" % _v3(stopC)
    s += "           RptElt=  %s\n" % _v3(stopC)
    s += "           IndRef=1.0E+00\n"
    s += "           Extinc=0.0E+00\n"
    s += "             nObs=  0\n"
    s += "           ApType=  None\n"
    s += "         PropType=  Geometric\n"
    s += "             zElt=%.16E\n" % abs(X["spacings"][1])

    s += elt_mirror_(3, "M2", X, M[1], abs(z_m3 - z_m2), 2)
    fv = np.asarray(X["fpa"]["Vpt"], float).ravel()
    s += elt_mirror_(4, "M3", X, M[2], norm3(fv - M[2]["Vpt"]), 3)

    s += "             iElt=  5\n"
    s += "          EltName=  FP\n"
    s += "          Element=  FocalPlane\n"
    s += "          Surface=  Flat\n"
    s += "            KrElt=-1.0000000000000000E+22\n"
    s += "            KcElt=0.0000000000000000E+00\n"
    s += "           psiElt=  %s\n" % _v3(X["fpa"]["psi"])
    s += "           VptElt=  %s\n" % _v3(X["fpa"]["Vpt"])
    s += "           RptElt=  %s\n" % _v3(X["fpa"]["Vpt"])
    s += "           IndRef=1.0E+00\n"
    s += "           Extinc=0.0E+00\n"
    s += "             nObs=  0\n"
    s += "           ApType=  None\n"
    s += "         PropType=  Geometric\n"
    s += "             zElt=1.0000000000000000E+20\n"

    s += "% Output Coordinate System Definition\n"
    s += "         nOutCord=  5\n"
    s += "             Tout="
    T = np.array([[1, 0, 0, 0, 0, 0, 0], [0, 1, 0, 0, 0, 0, 0], [0, 0, 0, 1, 0, 0, 0],
                  [0, 0, 0, 0, 1, 0, 0], [0, 0, 0, 0, 0, 0, 1]], dtype=float)
    for r in range(5):
        if r > 0:
            s += "                  "
        s += "  %s\n" % ("%.16E  " * 7 % tuple(T[r, :])).strip()
    return s


def elt_mirror_(ie, nm, X, E, zNext, m=1):
    """elt_mirror_ of oi_deck.m (lines 136 to 189): the text of one mirror element.  ie = the engine's element
    number (1-based), nm = its name, E = its frame dict (Vpt, psi, frame), zNext = the distance to the next
    element (m), m = the mirror's number 1 to 3 (1-based; indexes X's R, K, asph, zern)."""
    zr = X["zern"][m - 1]
    asph = np.asarray(X["asph"], float).reshape(3, 3)[m - 1, :]
    hasA = bool(np.any(asph != 0))
    s = "             iElt=  %d\n" % ie
    s += "          EltName=  %s\n" % nm
    s += "          Element=  Reflector\n"
    if nonempty(zr):
        if hasA:
            raise DesignError("oi_deck:zern_asph",
                              "%s carries both an asphere and a Zernike -- not emittable" % nm)
        s += "          Surface=  Zernike\n"
    elif hasA:
        s += "          Surface=  Aspheric\n"
    else:
        s += "          Surface=  Conic\n"
    s += "            KrElt=%.16E\n" % X["R"][m - 1]
    s += "            KcElt=%.16E\n" % X["K"][m - 1]
    if hasA:
        s += "       nAsphCoefs=  3\n"
        s += "        AsphCoefs=  %.16E %.16E %.16E\n" % tuple(asph)
    if nonempty(zr):
        modes = np.asarray(zr["modes"], float).ravel()
        coef = np.asarray(zr["coef"], float).ravel()
        n = len(modes)
        s += "         ZernType=  BornWolf\n"
        s += "             lMon=%.16E\n" % zr["lMon"]
        s += "             pMon=  %s\n" % _v3(E["Vpt"])
        s += "             xMon=  %s\n" % _v3(E["frame"]["x"])
        s += "             yMon=  %s\n" % _v3(E["frame"]["y"])
        s += "             zMon=  %s\n" % _v3(E["frame"]["z"])
        s += "        nZernCoef=  %d\n" % n
        s += "        ZernModes= %s\n" % "".join(" %d" % int(v) for v in modes)
        s += "         ZernCoef= %s\n" % "".join(" %.16E" % v for v in coef[:min(6, n)])
        i = 7                                  # MATLAB's 1-based running index
        while i <= n:
            j = min(i + 5, n)
            s += "                   %s\n" % "".join(" %.16E" % v for v in coef[i - 1:j])
            i = j + 1
    s += "           psiElt=  %s\n" % _v3(E["psi"])
    s += "           VptElt=  %s\n" % _v3(E["Vpt"])
    s += "           RptElt=  %s\n" % _v3(E["Vpt"])
    s += "           IndRef=1.0E+00\n"
    s += "           Extinc=0.0E+00\n"
    s += "             nObs=  0\n"
    s += "           ApType=  None\n"
    s += "         PropType=  Geometric\n"
    s += "             zElt=%.16E\n" % zNext
    return s


def fill(X, P):
    """fill_ of offset_imager.m (lines 347 to 351): a copy of the design X (dict, shallow) with the deck's aperture
    (EPD_m, m), wavelength (WL_m = P['lambda_m'], m), sampling (count) and name taken from the parameters P."""
    D = dict(X)
    D["EPD_m"] = P["EPD_m"]
    D["WL_m"] = P["lambda_m"]
    D["sampling"] = P["sampling"]
    D["name"] = P["name"]
    return D


def write(path, txt):
    """Write the deck text to `path` (no MATLAB counterpart; the MATLAB code does it with fopen and fprintf)."""
    with open(path, "w") as f:
        f.write(txt)
