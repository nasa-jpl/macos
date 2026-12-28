"""Port of the template's `oi_gates.m` (89 lines): the constraint gates of a closed offset-imager design, the exit-beam
direction and the beam/mirror clearances.

Units and frames: global frame, metres; angles in degrees; the element map is the library's (M1 = 1, Stop = 2,
M2 = 3, M3 = 4, FP = 5), so the post-M3 chief is element 4 (index 3 of a ray-state list).

Local functions of the MATLAB file: fill_ is `deck.fill` (D2a: the same text as offset_imager.m's fill_), imported
under that name; tancomp_ (defined and not used by oi_gates.m) is `firstorder.tancomp_`, imported."""
import math

import numpy as np

from .. import mlmath as _mm
from ..telescope.mlinalg import dot3, norm3
from .clear import oi_clear
from .deck import deck_text
from .deck import fill as fill_
from .firstorder import tancomp_          # noqa: F401  (oi_gates.m defines it and does not call it)
from .geometry import atan2d, nonempty
from .score import oi_score


def oi_gates(X, G, P, offset_deg):
    """oi_gates.m lines 1 to 78.  Traces the box-centre and the four box-corner fields (the record path: per-field
    anchor, P['sampling']) and evaluates the gates.  Returns a dict gt: exit_dir (3,) the post-M3 chief direction of
    the box centre, exit_ang_deg (deg, atan2d(dy, dz)), exit_err_deg (deg, angle to P['exit_dir']; NaN if
    unpinned), exit_pass (bool), clear_table (list of 9 dicts leg, mirror (''), min_m (m)), clear_min_m (m),
    clear_pass (bool: min >= min(P['clear_m']) - 1.5 mm, a hinge knee), clear_warn (bool: min < max(P['clear_m'])).
    A box-centre field that loses every ray makes the exit direction unmeasurable and the gate FAIL (a message, not
    an error).  The engine must be started.

    Cases with no stored answer, following the MATLAB text: an empty or absent P['clear_m'] gives MATLAB empty
    `clear_pass` and `clear_warn` (here None, no error); MATLAB's `acosd(min(1, x))` for x < -1 is 180 deg with a tiny
    imaginary part (here the argument is clamped at -1 as well, giving 180 deg); min and max of clear_m ignore NaN."""
    # ---- fields: centre + corners
    bx = P["box_deg"][0] / 2
    by = P["box_deg"][1] / 2
    F = np.array([[0.0, offset_deg],
                  [-bx, offset_deg - by], [-bx, offset_deg + by],
                  [bx, offset_deg - by], [bx, offset_deg + by]], dtype=float)

    txt = deck_text(fill_(X, P))
    sc = oi_score(txt, G, F, rays=True)

    # ---- exit chief (guarded: a box-centre field that loses every ray hands back no states)
    gt = {}
    Ec = sc["rays"][0]
    if Ec is None or len(Ec) < 4 or np.size(Ec[3]["pos"]) == 0:
        print("  oi_gates: box-centre field lost every ray -- exit direction unmeasurable (gate FAIL)")
        gt["exit_dir"] = np.full(3, np.nan)
        gt["exit_ang_deg"] = np.nan
        gt["exit_err_deg"] = np.nan
        gt["exit_pass"] = False
    else:
        ex_d = Ec[3]["dir"][:, 0]                            # post-M3 chief
        gt["exit_dir"] = ex_d
        gt["exit_ang_deg"] = atan2d(ex_d[1], ex_d[2])
        if nonempty(P.get("exit_dir")):
            ed = np.asarray(P["exit_dir"], float).ravel()
            ed = ed / norm3(ed)
            gt["exit_err_deg"] = _mm.acosd(max(-1.0, min(1.0, dot3(ed, ex_d))))
            gt["exit_pass"] = bool(gt["exit_err_deg"] <= P["exit_tol_deg"])
        else:
            gt["exit_err_deg"] = np.nan
            gt["exit_pass"] = True                            # report-only

    # ---- clearances (the oi_clear model, identical to the S4/S5 solve hinge)
    pairs = ["in->M1 x M2", "in->M1 x M3", "in->M1 x FP",
             "M1->M2 x M3", "M1->M2 x FP", "M2->M3 x M1", "M2->M3 x FP",
             "M3->FP x M1", "M3->FP x M2"]
    dmin, dvec = oi_clear(X, G, P, offset_deg)
    gt["clear_table"] = [dict(leg=pairs[j], mirror="", min_m=float(dvec[j])) for j in range(9)]
    gt["clear_min_m"] = float(dmin)
    if not nonempty(P.get("clear_m")):                 # MATLAB: min([]) is [], the comparison is empty
        gt["clear_pass"] = None
        gt["clear_warn"] = None
    else:
        cm = np.atleast_1d(np.asarray(P["clear_m"], float)).ravel()
        gt["clear_pass"] = bool(gt["clear_min_m"] >= np.nanmin(cm) - 1.5e-3)  # hinge knee
        gt["clear_warn"] = bool(gt["clear_min_m"] < np.nanmax(cm))
    return gt
