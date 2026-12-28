"""The numbers of the template's `oi_map_fig.m` (lines 1 to 49 and 76 to 77: everything but the drawing): the strict
centroid-rung wavefront error over a P['map_n'] x P['map_n'] grid of fields spanning the box, scored with per-field
exit-pupil anchors (the reportable metric).  The statistic the ladder quotes is the MAP MAXIMUM.

Units: the wavefront in nm; fields in degrees ([XAN YAN], tangent-composed).  `W[i, j]` is the field `XG[i, j]`,
`YG[i, j]` (MATLAB's reshape of the column-major field list: i runs along YAN, j along XAN).

Local functions of the MATLAB file: fill_ is `deck.fill` (D2a: the same text), imported under that name."""
import numpy as np

from ..errors import DesignError
from ..mlab import mmean, mstd
from .deck import deck_text
from .deck import fill as fill_
from .geometry import oi_fieldset
from .score import oi_score


def oi_map(X, G, P, offset_deg, deck_txt=None):
    """oi_map_fig.m lines 1 to 49 and 76 to 77.  F = oi_fieldset(P, offset, P['map_n']); sc = oi_score(deck, G, F);
    W = the wfe_cen_nm reshaped (map_n, map_n) in MATLAB's column order.  deck_txt (optional): score a committed deck
    verbatim (MATLAB's `deck_txt`, empty or absent means the deck of the design).  Returns the dict mp: W, XG, YG
    (map_n x map_n; W in nm, XG and YG in deg), max_nm, avg_nm, std_nm (sample std, divisor N-1), min_nm (nm; over
    the finite cells), max_at [XAN, YAN] (deg), wfe_cen_nm (n*n,), fields (n*n, 2), n_fields, n_failed (fields that
    lost every ray), valid (True when none failed).  If every field is lost the statistics are NaN, max_at is
    [NaN, NaN] and valid is False.  The engine must be started."""
    n = int(P["map_n"])
    F = oi_fieldset(P, offset_deg, P["map_n"])
    if deck_txt is None or len(deck_txt) == 0:
        txt = deck_text(fill_(X, P))
    else:
        txt = deck_txt                               # gate hook: score a committed deck verbatim
    sc = oi_score(txt, G, F)
    W = np.reshape(sc["wfe_cen_nm"], (n, n), order="F")
    XG = np.reshape(F[:, 0], (n, n), order="F")
    YG = np.reshape(F[:, 1], (n, n), order="F")

    # fields that lose every ray are REPORTED, never silently folded in: mp.valid is false the moment ANY field
    # failed.
    fin = np.isfinite(W)
    nfld = W.size
    nbad = nfld - int(np.count_nonzero(fin))
    if not np.any(fin):
        return dict(W=W, XG=XG, YG=YG, max_nm=np.nan, avg_nm=np.nan, std_nm=np.nan, min_nm=np.nan,
                    max_at=np.array([np.nan, np.nan]), wfe_cen_nm=sc["wfe_cen_nm"], fields=F,
                    n_fields=nfld, n_failed=nbad, valid=False)
    Wf = W.flatten(order="F")
    finf = fin.flatten(order="F")
    v = Wf - 1e12 * (~finf)
    im = int(np.nanargmax(v))                         # MATLAB max ignores NaN and takes the first maximum
    mx = float(v[im])
    wfin = Wf[finf]                                   # W(fin) in MATLAB's column order
    mp = dict(W=W, XG=XG, YG=YG, max_nm=mx, avg_nm=mmean(wfin),
              std_nm=mstd(wfin) if wfin.size > 1 else 0.0, min_nm=float(np.min(wfin)),
              max_at=np.array([XG.flatten(order="F")[im], YG.flatten(order="F")[im]]),
              wfe_cen_nm=sc["wfe_cen_nm"], fields=F, n_fields=nfld, n_failed=nbad, valid=nbad == 0)
    # numeric self-check: the stats must describe W (oi_map_fig.m lines 76 to 77)
    if not abs(mp["max_nm"] - np.max(wfin)) < 1e-9:
        raise DesignError("oi_map_fig:stats", "oi_map_fig: the map statistics do not describe W")
    return mp
