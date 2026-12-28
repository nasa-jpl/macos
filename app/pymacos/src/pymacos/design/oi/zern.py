"""Port of the template's `oi_zern_seed.m` (82 lines): prepare a design for the Zernike stage (stage 5): the
aspheres replaced by Zernike surfaces.

Per mirror, lMon is FROZEN at 1.05 x the traced box-centre footprint radius about the mirror's vertex axis, the mode
set is P['zern_modes'], and the coefficients are seeded by a LEAST-SQUARES REFIT of the current asphere sag onto the
basis's rotationally symmetric members 13, 25, 41 (the BornWolf r^4, r^6, r^8 families), NEGATED (the asphere's sag
rides +psi, a Zernike's rides +zMon = -psi).  The r^2 remainder of the fit is dropped deliberately.

Units: metres (sag, lMon, coefficients; the asphere coefficients are per the engine's AsphCoef convention, unit not
stated in the source); mode numbers are the engine's (BornWolf numbering).  Elements are the engine's (M1 = 1,
M2 = 3, M3 = 4 of the five-element train); mirror m = 0, 1, 2 here.

`B\\sag` of the MATLAB (a tall matrix: a least-squares solve by QR with column pivoting) is `numpy.linalg.lstsq`
(an SVD solve); the two agree to rounding for this well-conditioned 201 x (2 + k) matrix."""
import copy

import numpy as np

from .. import mlmath as _mm
from ..mlab import linspace, lsq
from ..mlmath import power as _pw   # MATLAB's x^n: the correctly rounded whole power
from .deck import deck_text
from .deck import fill as fill_
from .firstorder import oi_close
from .score import oi_score


def oi_zern_seed(X, P, modes=None):
    """oi_zern_seed.m lines 1 to 61.  A COPY of the design X (dict) with every X['asph'] row moved into
    X['zern'][m] = {modes (the mode numbers, float array), coef (m, same length), lMon (m)} and the row set to zero.
    modes: override of P['zern_modes'] (MATLAB: 'modes', M; empty or None means P['zern_modes']).  A mirror with
    zero aspheres seeds zero coefficients (the sphere-plus-Zernike start).  Needs the started engine (the footprints
    are traced).  An empty `modes` list means P['zern_modes'] (MATLAB: isempty).  An empty or malformed X['asph'] or
    P['zern_modes'] (no stored answer): MATLAB carries an empty value on; here numpy raises ValueError and it is left."""
    X = copy.deepcopy(X)
    if modes is None or np.size(modes) == 0:
        modes = P["zern_modes"]
    modes = np.asarray(modes, float).ravel()

    h = footprints_(X, P)
    rho = linspace(0, 1, 201)
    Rsym = {13: 6 * _pw(rho, 4) - 6 * (rho * rho) + 1,
            25: 20 * _pw(rho, 6) - 30 * _pw(rho, 4) + 12 * (rho * rho) - 1,
            41: 70 * _pw(rho, 8) - 140 * _pw(rho, 6) + 90 * _pw(rho, 4) - 20 * (rho * rho) + 1}
    ksym = sorted(set([13, 25, 41]) & set(int(v) for v in modes))     # MATLAB intersect: sorted, unique

    asph = np.array(X["asph"], float).reshape(3, 3)
    X["zern"] = list(X["zern"]) if X.get("zern") is not None else [None] * 3
    for m in range(3):
        lMon = 1.05 * h[m]
        A = asph[m, :]
        coef = np.zeros(len(modes))
        if np.any(A != 0):
            r = rho * lMon
            sag = A[0] * _pw(r, 4) + A[1] * _pw(r, 6) + A[2] * _pw(r, 8)
            B = np.column_stack([np.ones_like(rho), rho * rho] + [Rsym[k] for k in ksym])
            c = lsq(B, sag)
            # SIGN: engine aspheres sag along +psi (AsphCoef = -ASP, the Stage-0 convention) while Zernike sag
            # rides +zMon = -psi, so reproducing the asphere requires NEGATED coefficients.
            for i in range(len(ksym)):
                coef[modes == ksym[i]] = -c[2 + i]
        X["zern"][m] = dict(modes=modes.copy(), coef=coef, lMon=float(lMon))
        asph[m, :] = 0
    X["asph"] = asph
    return X


# =========================================================================
def footprints_(X, P):
    """footprints_ (oi_zern_seed.m lines 63 to 82): the traced box-centre beam footprint radius about each mirror's
    vertex axis, m, shape (3,): the largest distance of a traced ray's (x, y) at the mirror from (0, yde[m]), the
    chief ray (ray 1) left out.  Closes the design first (oi_close), traces with the shared anchor, 'rays' on."""
    Xc, G, _fo = oi_close(X, P)
    D = fill_(Xc, P)
    txt = deck_text(D)
    sc = oi_score(txt, G, [[0.0, P["offset_deg"]]], anchor="center", rays=True)
    E = sc["rays"][0]
    ie = [1, 3, 4]                                  # M1 M2 M3 element ids (the engine's, 1-based)
    h = np.full(3, np.nan)
    for m in range(3):
        e = E[ie[m] - 1]
        ok = e["ok"].copy()
        ok[0] = False
        Q = e["pos"][0:2, ok]
        # vertex-radial extent (the Zernike rho is about pMon = the vertex): the unit disk must COVER the offset
        # footprint or the peak-normalized modes extrapolate wildly outside rho = 1.
        yde = np.asarray(Xc["yde"], float).ravel()
        h[m] = float(np.max(_mm.hypot(Q[0, :] - 0, Q[1, :] - yde[m])))
    return h
