"""Port of offset_imager_params.m: the parameter set of the offset imager (the library's template).

Parameters are a plain dict with the MATLAB field names.  MATLAB's empty array `[]` is `None`; a row vector is a
float numpy array of shape (n,).  Units as the MATLAB header states them: lengths in m (`EPD_m`, `z_m1_m`,
`spacings_m`, `clear_m`, `lambda_m`, `seed_R1_m`, `seed_R_m`, `bfd_m`), angles in deg (`box_deg`, `offset_deg`,
`exit_tol_deg`), `exit_wt` in nm per deg, `s1_target_nm` in nm.  Unit not stated in the source: `nsolve`, `map_n`,
`nsolve_s5`, `sampling`, `solve_sampling`, `gn_iters`, `model` (counts), `exit_dir` (a unit vector, no unit),
`Fno` (ratio)."""
import numpy as np

from ..errors import DesignError


def _a(*v):
    return np.array(v, dtype=float)


def defaults():
    """Lines 'P.name = ...' to 'P.outdir = ...' of offset_imager_params.m (lines 87 to 169), in that order (the
    derived EFL_m is added by `params`).  The defaults are the MATLAB's: the challenge instance."""
    P = {}
    P["name"] = "rodgers3"
    P["tag"] = "oi"
    P["EPD_m"] = 0.075
    P["Fno"] = 4.0
    P["lambda_m"] = 1.0e-6

    P["box_deg"] = _a(20, 20)
    P["offset_deg"] = 22
    P["nsolve"] = 3
    P["map_n"] = 11

    P["z_m1_m"] = 0.6649568
    P["spacings_m"] = _a(-0.7228968, 0, 0.7408280)
    P["bfd_m"] = None

    P["exit_dir"] = None
    P["exit_tol_deg"] = 1.0
    P["exit_wt"] = 1e4
    P["clear_m"] = _a(0.050, 0.035)
    P["clear_footprint"] = "disk"

    P["s1_target_nm"] = None
    P["nsolve_s5"] = None

    P["stages"] = np.arange(1, 6, dtype=float)
    P["zern_modes"] = _a(1, 4, 9, 10, 11, 12, 13, 19, 20, 21, 22, 23, 24, 25,
                         33, 34, 35, 36, 37, 38, 39, 40, 41)

    P["model"] = 256
    P["sampling"] = 41
    P["solve_sampling"] = 21
    P["seed_R1_m"] = 8.8
    P["seed_R_m"] = None
    P["hold_R1"] = False
    P["gn_iters"] = 12

    P["outdir"] = ""
    return P


def params(over=None):
    """P = offset_imager_params(over).  `over` is a dict of overrides (default none): each value replaces the
    default; a list or tuple becomes a float row vector (as MATLAB's [a b c]); None stands for MATLAB's [].  An
    unknown field raises DesignError('offset_imager_params:unknown', 'unknown parameter "<name>"').  Adds the derived
    P['EFL_m'] = EPD_m * Fno (m, positive; computed after the overrides)."""
    P = defaults()
    for k, v in (over or {}).items():
        if k not in P:
            raise DesignError("offset_imager_params:unknown", 'unknown parameter "%s"' % k)
        if isinstance(v, (list, tuple)):
            v = np.array(v, dtype=float)
        P[k] = v
    P["EFL_m"] = P["EPD_m"] * P["Fno"]
    return P
