"""The end-to-end example's stage 2 (`templates/80_end_to_end/e2e/s2_instrument.py`) run whole in Python beside what
MATLAB made of it (`ref/e2e/templates/s2_instrument/`, one new MATLAB session of 4192 s, `ref/e2e/run_e2e_stage.sh`).

The whole run happens ONCE per test session, in a child process, cached per folder (`d5t_common.run_template`), with the
figures drawn (the figures' test checks their files; a second run is not made for it).

The input.  The run starts from MATLAB's own stage-1 numbers, bit for bit (`e2e_common.write_s1_record_json` writes
MATLAB's `s1_telescope.mat` in the layout `s1_telescope.py` writes its JSON), so that stage 2 is tested and not stage 1
again.

What can be equal and what cannot.  The stage makes about twenty solves through a singular value decomposition
(`zern_jacobian_solve`); numpy's is not MATLAB's to the last bit (a solve's result is within 5.6e-7 of MATLAB's, relative,
measured on six recorded cases).  So the numbers of this stage are NOT equal to MATLAB's: each is held at a bound (`BOUNDS`,
ten times the largest difference measured in the run, `PYDESIGN_MEASURE=file.csv`, rounded up to one digit, the measured value
in a comment).  The stage also takes discrete decisions from those numbers (a rank, a step scale `alpha`, a pass count, the
count of map points under 0.02 waves, whether pass 2 runs); the printed text is compared with its decimals masked, so that
every such decision is compared exactly (`test_printed_decisions_equal_matlabs`), and the numbers by `TEXT_REL`.

Another machine: the bounds have not been measured; each is 100 times the one measured here (`bound`, NOT measured)."""
import json
import os
import re
import subprocess
import sys

import numpy as np
import pytest

import d5_cases
import d5t_common as C
import e2e_common as E
from e2e_common import tol
from pymacos.design import geometry
from pymacos.design.telescope import Telescope, specio

SCRIPT = "s2_instrument"
PATH = E.template_path(SCRIPT)
PARAMS_PATH = E.template_path("e2e_params")
S1_SCRIPT = "s1_telescope"
# What MATLAB's workspace holds that cannot be compared, each with its reason:
#   exdir, matfile   the stage's own folder and the file name of its saved spec (`.mat` in MATLAB, `.json` here)
#   fid              the number MATLAB's fopen gave the report file (a file identifier, no result)
#   fv, f1, fg, cb, ax   the figure handles, the colorbar handle and the axes handle (the figures are tested for existing)
SKIP = ("exdir", "matfile", "fid", "fv", "f1", "fg", "cb", "ax")
# the variables MATLAB's `save(matfile, ..., '-append')` wrote beside `spec`
SAVED = ("P", "d0", "d4", "d4e", "d5a", "dx0", "dx1", "dx2", "fa", "lz", "pm", "r3", "r4", "r4b", "r4c", "r4w", "r5c", "r5w",
         "r_hole", "relay", "rpt")
# the order the Python stage writes them in: MATLAB's `save(matfile, 'P', 'r3', 'r4', 'r4b', 'lz', 'fa', 'rpt', 'pm', 'relay',
# 'r4w', 'r4c', 'r_hole', 'd0', 'd4', 'd4e', 'dx0', 'dx1', 'dx2', 'r5w', 'r5c', 'd5a', '-append')`
SAVED_ORDER = ("P", "r3", "r4", "r4b", "lz", "fa", "rpt", "pm", "relay", "r4w", "r4c", "r_hole", "d0", "d4", "d4e", "dx0",
               "dx1", "dx2", "r5w", "r5c", "d5a")

pytestmark = [pytest.mark.template, pytest.mark.slow]


@pytest.fixture(scope="module", autouse=True)
def _machine_spread_of_this_template():
    """Name the template to the harness (`d5_cases.spread()`): on a machine whose rays are not MATLAB's its rules 2 to 5 run
    here (machine_spread.py); a strict machine is not touched (spread() is None there)."""
    saved = d5_cases.SPREAD_TEMPLATE[0]
    d5_cases.SPREAD_TEMPLATE[0] = SCRIPT
    yield
    d5_cases.SPREAD_TEMPLATE[0] = saved


# Off a strict machine: the wavefront numbers in METERS (the rms of a wavefront in the solves, `wp`, the engine's `sv.rmsWFE`) are
# 1e-7 to 1e-12, so the spread's floor (1e-3) would allow 2.7e-7 and check nothing: each is held BEFORE the spread to a relative
# bound of its own (largest |py - ml| over the largest |ml| of the array), ten times the Apple-silicon Mac's worst (2026-12-29),
# one digit up, the measured value beside it; and may not exceed MATLAB's by more than half of MATLAB's own value.
IN_METERS = {"wp": 5e-4,               # 4.1e-5
             "r3.wfe_before": 5e-4,    # 4.1e-5
             "r3.wfe_after": 5e-4,     # 4.1e-5
             "r4.wfe_before": 3e-4,    # 2.2e-5
             "r4.wfe_after": 8e-5,     # 7.5e-6
             "r4b.wfe": 7e-5,          # 6.8e-6
             "r4w.wfe": 9e-5,          # 8.6e-6
             "r4c.wfe": 1e-4,          # 9.7e-6
             "r5w.wfe": 6e-5,          # 5.3e-6
             "r5c.wfe": 6e-4,          # 5.2e-5
             "sv.rmsWFE": 6e-4}        # 5.5e-5
# No number of this stage is zero but for rounding in MATLAB's record and not on the Mac (the Mac's csv has none), so there is no
# table of absolute bounds.


def _named(label, table):
    for k in table:
        if label == k or label.endswith("." + k):
            return k
    return None


def held(a, b, label):
    """Another machine only: `(handled, message)` for a leaf with a bound of its own (`IN_METERS`); a message is a failure.
    Shapes and NaN places are left to the harness."""
    if d5_cases.strict() or d5_cases.spread() is None or d5_cases.measuring():
        return False, ""
    km = _named(label, IN_METERS)
    if km is None:
        return False, ""
    try:
        x, y = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    except (TypeError, ValueError):
        return False, ""
    if x.shape != y.shape or (np.isnan(x) != np.isnan(y)).any() or not (np.isfinite(x) | np.isnan(x)).all():
        return False, ""
    fin = np.isfinite(x) & np.isfinite(y)
    if not fin.any():
        return False, ""
    x, y = x[fin], y[fin]
    rel = float(np.max(np.abs(x - y))) / float(np.max(np.abs(y)))
    if rel > IN_METERS[km]:
        return False, "%s: relative difference %.3g over its bound %g" % (label, rel, IN_METERS[km])
    return False, ""


def bound(a):
    """The bound of a number: `a` where the engine's rays are MATLAB's (measured here), else 100 times it (NOT measured)."""
    return tol(a, 100 * a)


# Free-running bounds: ten times the largest difference measured in the run (2026-12-29), rounded up to one digit; the
# measured value beside it.  A label missing from the table is EXACT.  Filled from the measuring mode's file.
BOUNDS = {
    "cmax": bound(7e-08),  # 6.6e-09
    "d0.pv_astig": bound(0.0002),  # 1.9e-05
    "d0.pv_focus": bound(0.0005),  # 4e-05
    "d0.pv_raw": bound(0.0001),  # 9.1e-06
    "d0.pv_tilt": bound(0.0002),  # 1.3e-05
    "d0.rms_astig": bound(3e-05),  # 2.6e-06
    "d0.rms_focus": bound(6e-05),  # 5.1e-06
    "d0.rms_raw": bound(5e-05),  # 4.1e-06
    "d0.rms_tilt": bound(4e-05),  # 3.8e-06
    "d0.z4": bound(4e-11),  # 3.8e-12
    "d0.z56": bound(7e-11),  # 7e-12
    "d4.pv_astig": bound(2e-05),  # 1.5e-06
    "d4.pv_focus": bound(2e-05),  # 1.5e-06
    "d4.pv_raw": bound(3e-05),  # 2e-06
    "d4.pv_tilt": bound(2e-05),  # 1.5e-06
    "d4.rms_astig": bound(2e-06),  # 1.5e-07
    "d4.rms_focus": bound(2e-06),  # 1.5e-07
    "d4.rms_raw": bound(3e-06),  # 2.2e-07
    "d4.rms_tilt": bound(2e-06),  # 1.7e-07
    "d4.z4": bound(2e-12),  # 1.4e-13
    "d4.z56": bound(2e-12),  # 1.8e-13
    "d4e.pv_astig": bound(6e-05),  # 5.6e-06
    "d4e.pv_focus": bound(8e-05),  # 7.4e-06
    "d4e.pv_raw": bound(7e-05),  # 6.1e-06
    "d4e.pv_tilt": bound(7e-05),  # 6.2e-06
    "d4e.rms_astig": bound(7e-06),  # 6.3e-07
    "d4e.rms_focus": bound(9e-06),  # 8.1e-07
    "d4e.rms_raw": bound(6e-06),  # 5.8e-07
    "d4e.rms_tilt": bound(7e-06),  # 6.4e-07
    "d4e.z4": bound(5e-12),  # 4.2e-13
    "d4e.z56": bound(2e-11),  # 1.1e-12
    "d5a.pv_astig": bound(2e-05),  # 1.5e-06
    "d5a.pv_focus": bound(2e-05),  # 1.4e-06
    "d5a.pv_raw": bound(2e-05),  # 1.8e-06
    "d5a.pv_tilt": bound(2e-05),  # 1.4e-06
    "d5a.rms_astig": bound(2e-06),  # 1.5e-07
    "d5a.rms_focus": bound(2e-06),  # 1.5e-07
    "d5a.rms_raw": bound(3e-06),  # 2.5e-07
    "d5a.rms_tilt": bound(3e-06),  # 2.8e-07
    "d5a.z4": bound(3e-12),  # 2.4e-13
    "d5a.z56": bound(2e-12),  # 1.8e-13
    "deck.1.ZernCoef": bound(4e-11),  # 3.1e-12
    "deck.1.lMon": bound(2e-12),  # 1.1e-13
    "deck.10.KrElt": bound(4e-06),  # 3.4e-07
    "deck.10.RptElt": bound(4e-06),  # 4e-07
    "deck.10.TElt": bound(3e-06),  # 2.3e-07
    "deck.10.VptElt": bound(4e-06),  # 4e-07
    "deck.10.psiElt": bound(3e-06),  # 2.3e-07
    "deck.10.zElt": bound(4e-06),  # 3.4e-07
    "deck.11.RptElt": bound(7e-06),  # 6.4e-07
    "deck.11.TElt": bound(3e-06),  # 2.7e-07
    "deck.11.VptElt": bound(7e-06),  # 6.4e-07
    "deck.11.psiElt": bound(3e-06),  # 2.7e-07
    "deck.2.ZernCoef": bound(3e-09),  # 2.8e-10
    "deck.2.lMon": bound(3e-09),  # 2.1e-10
    "deck.4.ZernCoef": bound(5e-08),  # 4.6e-09
    "deck.4.lMon": bound(2e-08),  # 1.8e-09
    "deck.5.ZernCoef": bound(6e-11),  # 5.5e-12
    "deck.5.lMon": bound(7e-09),  # 6.1e-10
    "deck.6.ZernCoef": bound(2e-08),  # 1.5e-09
    "deck.6.lMon": bound(4e-09),  # 3.6e-10
    "deck.8.ZernCoef": bound(7e-08),  # 6.6e-09
    "deck.8.lMon": bound(5e-08),  # 4.9e-09
    "deck.9.RptElt": bound(7e-06),  # 6.4e-07
    "deck.9.TElt": bound(4e-06),  # 3.3e-07
    "deck.9.VptElt": bound(7e-06),  # 6.4e-07
    "deck.9.psiElt": bound(4e-06),  # 3.3e-07
    "deck.9.zElt": bound(4e-06),  # 3.4e-07
    "dq.pv_astig": bound(0.0003),  # 2e-05
    "dq.pv_focus": bound(0.0005),  # 4.6e-05
    "dq.pv_raw": bound(0.0005),  # 4.5e-05
    "dq.pv_tilt": bound(0.0005),  # 4.3e-05
    "dq.rms_astig": bound(3e-05),  # 2.9e-06
    "dq.rms_focus": bound(8e-05),  # 7.1e-06
    "dq.rms_raw": bound(8e-05),  # 7.1e-06
    "dq.rms_tilt": bound(7e-05),  # 6.9e-06
    "dq.z4": bound(2e-11),  # 1.8e-12
    "dq.z56": bound(8e-11),  # 7.9e-12
    "dw.pv_astig": bound(5e-05),  # 5e-06
    "dw.pv_focus": bound(0.0002),  # 1.5e-05
    "dw.pv_raw": bound(0.0002),  # 1.5e-05
    "dw.pv_tilt": bound(0.0002),  # 1.6e-05
    "dw.rms_astig": bound(4e-06),  # 3.8e-07
    "dw.rms_focus": bound(4e-05),  # 3.2e-06
    "dw.rms_raw": bound(4e-05),  # 3.8e-06
    "dw.rms_tilt": bound(4e-05),  # 3.7e-06
    "dw.z4": bound(5e-11),  # 4e-12
    "dw.z56": bound(5e-11),  # 4.3e-12
    "dwf.pv_astig": bound(0.0004),  # 3.8e-05
    "dwf.pv_focus": bound(0.0009),  # 8.8e-05
    "dwf.pv_raw": bound(0.001),  # 9.2e-05
    "dwf.pv_tilt": bound(0.0009),  # 8.4e-05
    "dwf.rms_astig": bound(6e-05),  # 5.5e-06
    "dwf.rms_focus": bound(0.0002),  # 1.4e-05
    "dwf.rms_raw": bound(0.0002),  # 1.5e-05
    "dwf.rms_tilt": bound(0.0002),  # 1.5e-05
    "dwf.z4": bound(5e-11),  # 4.7e-12
    "dwf.z56": bound(2e-10),  # 1.6e-11
    "dx0": bound(2e-09),  # 1.8e-10
    "dx1": bound(2e-09),  # 1.8e-10
    "dx2": bound(7e-09),  # 6.7e-10
    "fa.defocus_m": bound(2e-07),  # 1.4e-08
    "fa.fit_rms_m": bound(1e-09),  # 9.6e-11
    "fa.foci": bound(7e-06),  # 6.4e-07
    "fa.fp_vpt": bound(7e-06),  # 6.4e-07
    "fa.map.sag_m": bound(2e-09),  # 1.7e-10
    "fa.psi": bound(3e-06),  # 2.7e-07
    "fa.sag_m": bound(2e-09),  # 1.7e-10
    "fa.spot_rms_m": bound(2e-10),  # 1.2e-11
    "fa.tilt_deg": bound(0.0003),  # 2.9e-05
    "lz": bound(7e-08),  # 6.5e-09
    "r3.wfe_after": bound(9e-12),  # 8.1e-13
    "r3.wfe_before": bound(9e-12),  # 8.1e-13
    "r4.wfe_after": bound(2e-12),  # 1e-13
    "r4.wfe_before": bound(3e-11),  # 2.7e-12
    "r4b.coef": bound(4e-11),  # 3.5e-12
    "r4b.lmon": bound(2e-12),  # 1.1e-13
    "r4b.wfe": bound(9e-13),  # 8.3e-14
    "r4c.coef[0]": bound(3e-09),  # 2.8e-10
    "r4c.coef[1]": bound(5e-08),  # 4.6e-09
    "r4c.coef[2]": bound(3e-11),  # 2.5e-12
    "r4c.coef[3]": bound(2e-08),  # 1.5e-09
    "r4c.coef[4]": bound(7e-08),  # 6.6e-09
    "r4c.lmon": bound(5e-08),  # 4.9e-09
    "r4c.wfe": bound(9e-13),  # 8.9e-14
    "r4w.coef": bound(3e-11),  # 2.6e-12
    "r4w.lmon": bound(7e-09),  # 6.1e-10
    "r4w.wfe": bound(2e-12),  # 1.1e-13
    "r5c.coef[0]": bound(4e-11),  # 3.1e-12
    "r5c.coef[1]": bound(3e-09),  # 2.8e-10
    "r5c.coef[2]": bound(5e-08),  # 4.6e-09
    "r5c.coef[3]": bound(6e-11),  # 5.5e-12
    "r5c.coef[4]": bound(2e-08),  # 1.5e-09
    "r5c.coef[5]": bound(7e-08),  # 6.6e-09
    "r5c.lmon": bound(5e-08),  # 4.9e-09
    "r5c.wfe": bound(6e-12),  # 5.3e-13
    "r5w.coef": bound(6e-11),  # 5.4e-12
    "r5w.lmon": bound(7e-09),  # 6.1e-10
    "r5w.wfe": bound(2e-12),  # 1.4e-13
    "rep[1].clearance": bound(3e-09),  # 2.3e-10
    "rep[1].foot_r": bound(3e-09),  # 2.4e-10
    "rep[1].margin": bound(3e-09),  # 2.4e-10
    "rep[2].clearance": bound(7e-07),  # 6.5e-08
    "rep[2].foot_r": bound(4e-09),  # 3.1e-10
    "rep[2].margin": bound(4e-09),  # 3.1e-10
    "rep[3].foot_r": bound(2e-09),  # 1.3e-10
    "rep[3].margin": bound(2e-09),  # 1.3e-10
    "rep[4].clearance": bound(8e-06),  # 7.7e-07
    "rep[4].foot_r": bound(2e-08),  # 1.7e-09
    "rep[4].margin": bound(2e-08),  # 1.7e-09
    "rep[5].clearance": bound(2e-06),  # 1.4e-07
    "rep[5].foot_r": bound(8e-08),  # 7.1e-09
    "rep[5].margin": bound(8e-08),  # 7.1e-09
    "rep[6].clearance": bound(2e-06),  # 1.6e-07
    "rep[6].foot_r": bound(5e-09),  # 4.4e-10
    "rep[6].margin": bound(5e-09),  # 4.4e-10
    "rep[7].clearance": bound(4e-06),  # 3.3e-07
    "rep[7].foot_r": bound(4e-09),  # 3.8e-10
    "rep[7].margin": bound(4e-09),  # 3.8e-10
    "rep[8].foot_r": bound(2e-09),  # 1.7e-10
    "rep[8].margin": bound(2e-09),  # 1.7e-10
    "rpt.EFL_m": bound(2e-05),  # 1.9e-06
    "rpt.EFL_sys_m": bound(8e-07),  # 7.4e-08
    "rpt.aoi[0].aoi_chief_deg": bound(5e-10),  # 4.5e-11
    "rpt.aoi[0].aoi_max_deg": bound(7e-09),  # 6.2e-10
    "rpt.aoi[0].aoi_min_deg": bound(5e-10),  # 4.5e-11
    "rpt.aoi[0].aoi_spread_deg": bound(6e-09),  # 5.8e-10
    "rpt.aoi[1].aoi_chief_deg": bound(7e-07),  # 7e-08
    "rpt.aoi[1].aoi_max_deg": bound(7e-07),  # 6.6e-08
    "rpt.aoi[1].aoi_min_deg": bound(3e-07),  # 2.8e-08
    "rpt.aoi[1].aoi_spread_deg": bound(4e-07),  # 3.8e-08
    "rpt.aoi[2].aoi_chief_deg": bound(8e-09),  # 7.6e-10
    "rpt.aoi[2].aoi_max_deg": bound(2e-08),  # 1.3e-09
    "rpt.aoi[2].aoi_min_deg": bound(3e-09),  # 2.3e-10
    "rpt.aoi[2].aoi_spread_deg": bound(2e-08),  # 1e-09
    "rpt.aoi[3].aoi_chief_deg": bound(2e-05),  # 1.3e-06
    "rpt.aoi[3].aoi_max_deg": bound(2e-05),  # 1.3e-06
    "rpt.aoi[3].aoi_min_deg": bound(2e-05),  # 1.4e-06
    "rpt.aoi[3].aoi_spread_deg": bound(3e-07),  # 2.2e-08
    "rpt.aoi[4].aoi_chief_deg": bound(3e-05),  # 2.5e-06
    "rpt.aoi[4].aoi_max_deg": bound(3e-05),  # 2.5e-06
    "rpt.aoi[4].aoi_min_deg": bound(3e-05),  # 2.6e-06
    "rpt.aoi[4].aoi_spread_deg": bound(2e-06),  # 1.6e-07
    "rpt.aoi[5].aoi_chief_deg": bound(6e-05),  # 5.9e-06
    "rpt.aoi[5].aoi_max_deg": bound(7e-05),  # 6.1e-06
    "rpt.aoi[5].aoi_min_deg": bound(6e-05),  # 5.8e-06
    "rpt.aoi[5].aoi_spread_deg": bound(3e-06),  # 2.8e-07
    "rpt.aoi[6].aoi_chief_deg": bound(0.0002),  # 1.3e-05
    "rpt.aoi[6].aoi_max_deg": bound(0.0002),  # 1.3e-05
    "rpt.aoi[6].aoi_min_deg": bound(0.0002),  # 1.3e-05
    "rpt.aoi[6].aoi_spread_deg": bound(3e-06),  # 2.7e-07
    "rpt.aoi[7].aoi_chief_deg": bound(0.0002),  # 1.3e-05
    "rpt.aoi[7].aoi_max_deg": bound(0.0002),  # 1.3e-05
    "rpt.aoi[7].aoi_min_deg": bound(0.0002),  # 1.3e-05
    "rpt.aoi[7].aoi_spread_deg": bound(2e-07),  # 1.1e-08
    "rpt.fno_fp": bound(5e-06),  # 4.6e-07
    "rpt.fp_tilt_deg": bound(0.0003),  # 2.9e-05
    "rpt.plate_um_per_arcsec": bound(0.0001),  # 9e-06
    "rpt.pupil.ep_radius": bound(4e-06),  # 3.4e-07
    "rpt.pupil.ep_vpt": bound(4e-06),  # 4e-07
    "rpt.shroud_over_D": bound(2e-07),  # 1e-08
    "rpt.strehl": bound(2e-05),  # 1.6e-06
    "rpt.train_length_m": bound(6e-09),  # 5.7e-10
    "rpt.wfe_pv_raw": bound(5e-05),  # 5e-06
    "rpt.wfe_pv_tilt": bound(7e-05),  # 6.1e-06
    "rpt.wfe_raw": bound(6e-06),  # 5.4e-07
    "rpt.wfe_tilt": bound(7e-06),  # 6.4e-07
    "rv.dir": bound(3e-06),  # 2.3e-07
    "rv.opl": bound(3e-07),  # 2.4e-08
    "rv.pos": bound(7e-06),  # 6.4e-07
    "saved.d0.pv_astig": bound(0.0002),  # 1.9e-05
    "saved.d0.pv_focus": bound(0.0005),  # 4e-05
    "saved.d0.pv_raw": bound(0.0001),  # 9.1e-06
    "saved.d0.pv_tilt": bound(0.0002),  # 1.3e-05
    "saved.d0.rms_astig": bound(3e-05),  # 2.6e-06
    "saved.d0.rms_focus": bound(6e-05),  # 5.1e-06
    "saved.d0.rms_raw": bound(5e-05),  # 4.1e-06
    "saved.d0.rms_tilt": bound(4e-05),  # 3.8e-06
    "saved.d0.z4": bound(4e-11),  # 3.8e-12
    "saved.d0.z56": bound(7e-11),  # 7e-12
    "saved.d4.pv_astig": bound(2e-05),  # 1.5e-06
    "saved.d4.pv_focus": bound(2e-05),  # 1.5e-06
    "saved.d4.pv_raw": bound(3e-05),  # 2e-06
    "saved.d4.pv_tilt": bound(2e-05),  # 1.5e-06
    "saved.d4.rms_astig": bound(2e-06),  # 1.5e-07
    "saved.d4.rms_focus": bound(2e-06),  # 1.5e-07
    "saved.d4.rms_raw": bound(3e-06),  # 2.2e-07
    "saved.d4.rms_tilt": bound(2e-06),  # 1.7e-07
    "saved.d4.z4": bound(2e-12),  # 1.4e-13
    "saved.d4.z56": bound(2e-12),  # 1.8e-13
    "saved.d4e.pv_astig": bound(6e-05),  # 5.6e-06
    "saved.d4e.pv_focus": bound(8e-05),  # 7.4e-06
    "saved.d4e.pv_raw": bound(7e-05),  # 6.1e-06
    "saved.d4e.pv_tilt": bound(7e-05),  # 6.2e-06
    "saved.d4e.rms_astig": bound(7e-06),  # 6.3e-07
    "saved.d4e.rms_focus": bound(9e-06),  # 8.1e-07
    "saved.d4e.rms_raw": bound(6e-06),  # 5.8e-07
    "saved.d4e.rms_tilt": bound(7e-06),  # 6.4e-07
    "saved.d4e.z4": bound(5e-12),  # 4.2e-13
    "saved.d4e.z56": bound(2e-11),  # 1.1e-12
    "saved.d5a.pv_astig": bound(2e-05),  # 1.5e-06
    "saved.d5a.pv_focus": bound(2e-05),  # 1.4e-06
    "saved.d5a.pv_raw": bound(2e-05),  # 1.8e-06
    "saved.d5a.pv_tilt": bound(2e-05),  # 1.4e-06
    "saved.d5a.rms_astig": bound(2e-06),  # 1.5e-07
    "saved.d5a.rms_focus": bound(2e-06),  # 1.5e-07
    "saved.d5a.rms_raw": bound(3e-06),  # 2.5e-07
    "saved.d5a.rms_tilt": bound(3e-06),  # 2.8e-07
    "saved.d5a.z4": bound(3e-12),  # 2.4e-13
    "saved.d5a.z56": bound(2e-12),  # 1.8e-13
    "saved.dx0": bound(2e-09),  # 1.8e-10
    "saved.dx1": bound(2e-09),  # 1.8e-10
    "saved.dx2": bound(7e-09),  # 6.7e-10
    "saved.fa.defocus_m": bound(2e-07),  # 1.4e-08
    "saved.fa.fit_rms_m": bound(1e-09),  # 9.6e-11
    "saved.fa.foci": bound(7e-06),  # 6.4e-07
    "saved.fa.fp_vpt": bound(7e-06),  # 6.4e-07
    "saved.fa.map.sag_m": bound(2e-09),  # 1.7e-10
    "saved.fa.psi": bound(3e-06),  # 2.7e-07
    "saved.fa.sag_m": bound(2e-09),  # 1.7e-10
    "saved.fa.spot_rms_m": bound(2e-10),  # 1.2e-11
    "saved.fa.tilt_deg": bound(0.0003),  # 2.9e-05
    "saved.lz": bound(7e-08),  # 6.5e-09
    "saved.r3.wfe_after": bound(9e-12),  # 8.1e-13
    "saved.r3.wfe_before": bound(9e-12),  # 8.1e-13
    "saved.r4.wfe_after": bound(2e-12),  # 1e-13
    "saved.r4.wfe_before": bound(3e-11),  # 2.7e-12
    "saved.r4b.coef": bound(4e-11),  # 3.5e-12
    "saved.r4b.lmon": bound(2e-12),  # 1.1e-13
    "saved.r4b.wfe": bound(9e-13),  # 8.3e-14
    "saved.r4c.coef": bound(7e-08),  # 6.6e-09
    "saved.r4c.lmon": bound(5e-08),  # 4.9e-09
    "saved.r4c.wfe": bound(9e-13),  # 8.9e-14
    "saved.r4w.coef": bound(3e-11),  # 2.6e-12
    "saved.r4w.lmon": bound(7e-09),  # 6.1e-10
    "saved.r4w.wfe": bound(2e-12),  # 1.1e-13
    "saved.r5c.coef": bound(7e-08),  # 6.6e-09
    "saved.r5c.lmon": bound(5e-08),  # 4.9e-09
    "saved.r5c.wfe": bound(6e-12),  # 5.3e-13
    "saved.r5w.coef": bound(6e-11),  # 5.4e-12
    "saved.r5w.lmon": bound(7e-09),  # 6.1e-10
    "saved.r5w.wfe": bound(2e-12),  # 1.4e-13
    "saved.rpt.EFL_m": bound(2e-05),  # 1.9e-06
    "saved.rpt.EFL_sys_m": bound(8e-07),  # 7.4e-08
    "saved.rpt.aoi.0.aoi_chief_deg": bound(5e-10),  # 4.5e-11
    "saved.rpt.aoi.0.aoi_max_deg": bound(7e-09),  # 6.2e-10
    "saved.rpt.aoi.0.aoi_min_deg": bound(5e-10),  # 4.5e-11
    "saved.rpt.aoi.0.aoi_spread_deg": bound(6e-09),  # 5.8e-10
    "saved.rpt.aoi.1.aoi_chief_deg": bound(7e-07),  # 7e-08
    "saved.rpt.aoi.1.aoi_max_deg": bound(7e-07),  # 6.6e-08
    "saved.rpt.aoi.1.aoi_min_deg": bound(3e-07),  # 2.8e-08
    "saved.rpt.aoi.1.aoi_spread_deg": bound(4e-07),  # 3.8e-08
    "saved.rpt.aoi.2.aoi_chief_deg": bound(8e-09),  # 7.6e-10
    "saved.rpt.aoi.2.aoi_max_deg": bound(2e-08),  # 1.3e-09
    "saved.rpt.aoi.2.aoi_min_deg": bound(3e-09),  # 2.3e-10
    "saved.rpt.aoi.2.aoi_spread_deg": bound(2e-08),  # 1e-09
    "saved.rpt.aoi.3.aoi_chief_deg": bound(2e-05),  # 1.3e-06
    "saved.rpt.aoi.3.aoi_max_deg": bound(2e-05),  # 1.3e-06
    "saved.rpt.aoi.3.aoi_min_deg": bound(2e-05),  # 1.4e-06
    "saved.rpt.aoi.3.aoi_spread_deg": bound(3e-07),  # 2.2e-08
    "saved.rpt.aoi.4.aoi_chief_deg": bound(3e-05),  # 2.5e-06
    "saved.rpt.aoi.4.aoi_max_deg": bound(3e-05),  # 2.5e-06
    "saved.rpt.aoi.4.aoi_min_deg": bound(3e-05),  # 2.6e-06
    "saved.rpt.aoi.4.aoi_spread_deg": bound(2e-06),  # 1.6e-07
    "saved.rpt.aoi.5.aoi_chief_deg": bound(6e-05),  # 5.9e-06
    "saved.rpt.aoi.5.aoi_max_deg": bound(7e-05),  # 6.1e-06
    "saved.rpt.aoi.5.aoi_min_deg": bound(6e-05),  # 5.8e-06
    "saved.rpt.aoi.5.aoi_spread_deg": bound(3e-06),  # 2.8e-07
    "saved.rpt.aoi.6.aoi_chief_deg": bound(0.0002),  # 1.3e-05
    "saved.rpt.aoi.6.aoi_max_deg": bound(0.0002),  # 1.3e-05
    "saved.rpt.aoi.6.aoi_min_deg": bound(0.0002),  # 1.3e-05
    "saved.rpt.aoi.6.aoi_spread_deg": bound(3e-06),  # 2.7e-07
    "saved.rpt.aoi.7.aoi_chief_deg": bound(0.0002),  # 1.3e-05
    "saved.rpt.aoi.7.aoi_max_deg": bound(0.0002),  # 1.3e-05
    "saved.rpt.aoi.7.aoi_min_deg": bound(0.0002),  # 1.3e-05
    "saved.rpt.aoi.7.aoi_spread_deg": bound(2e-07),  # 1.1e-08
    "saved.rpt.fno_fp": bound(5e-06),  # 4.6e-07
    "saved.rpt.fp_tilt_deg": bound(0.0003),  # 2.9e-05
    "saved.rpt.plate_um_per_arcsec": bound(0.0001),  # 9e-06
    "saved.rpt.pupil.ep_radius": bound(4e-06),  # 3.4e-07
    "saved.rpt.pupil.ep_vpt": bound(4e-06),  # 4e-07
    "saved.rpt.shroud_over_D": bound(2e-07),  # 1e-08
    "saved.rpt.strehl": bound(2e-05),  # 1.6e-06
    "saved.rpt.train_length_m": bound(6e-09),  # 5.7e-10
    "saved.rpt.wfe_pv_raw": bound(5e-05),  # 5e-06
    "saved.rpt.wfe_pv_tilt": bound(7e-05),  # 6.1e-06
    "saved.rpt.wfe_raw": bound(6e-06),  # 5.4e-07
    "saved.rpt.wfe_tilt": bound(7e-06),  # 6.4e-07
    "saved_spec.elt.0.freeform.coef": bound(4e-11),  # 3.1e-12
    "saved_spec.elt.0.freeform.lmon": bound(2e-12),  # 1.1e-13
    "saved_spec.elt.1.freeform.coef": bound(3e-09),  # 2.8e-10
    "saved_spec.elt.1.freeform.lmon": bound(3e-09),  # 2.1e-10
    "saved_spec.elt.10.Vpt": bound(7e-06),  # 6.4e-07
    "saved_spec.elt.10.psi": bound(3e-06),  # 2.7e-07
    "saved_spec.elt.3.freeform.coef": bound(5e-08),  # 4.6e-09
    "saved_spec.elt.3.freeform.lmon": bound(2e-08),  # 1.8e-09
    "saved_spec.elt.4.freeform.coef": bound(6e-11),  # 5.5e-12
    "saved_spec.elt.4.freeform.lmon": bound(7e-09),  # 6.1e-10
    "saved_spec.elt.5.freeform.coef": bound(2e-08),  # 1.5e-09
    "saved_spec.elt.5.freeform.lmon": bound(4e-09),  # 3.6e-10
    "saved_spec.elt.7.freeform.coef": bound(7e-08),  # 6.6e-09
    "saved_spec.elt.7.freeform.lmon": bound(5e-08),  # 4.9e-09
    "saved_spec.elt.8.Vpt": bound(7e-06),  # 6.4e-07
    "saved_spec.elt.8.psi": bound(4e-06),  # 3.3e-07
    "saved_spec.elt.8.zElt": bound(4e-06),  # 3.4e-07
    "saved_spec.elt.9.Kr": bound(4e-06),  # 3.4e-07
    "saved_spec.elt.9.Vpt": bound(4e-06),  # 4e-07
    "saved_spec.elt.9.psi": bound(3e-06),  # 2.3e-07
    "saved_spec.elt.9.zElt": bound(4e-06),  # 3.4e-07
    "saved_spec_raw.elt.0.freeform.coef": bound(4e-11),  # 3.1e-12
    "saved_spec_raw.elt.0.freeform.lmon": bound(2e-12),  # 1.1e-13
    "saved_spec_raw.elt.1.freeform.coef": bound(3e-09),  # 2.8e-10
    "saved_spec_raw.elt.1.freeform.lmon": bound(3e-09),  # 2.1e-10
    "saved_spec_raw.elt.10.Vpt": bound(7e-06),  # 6.4e-07
    "saved_spec_raw.elt.10.psi": bound(3e-06),  # 2.7e-07
    "saved_spec_raw.elt.3.freeform.coef": bound(5e-08),  # 4.6e-09
    "saved_spec_raw.elt.3.freeform.lmon": bound(2e-08),  # 1.8e-09
    "saved_spec_raw.elt.4.freeform.coef": bound(6e-11),  # 5.5e-12
    "saved_spec_raw.elt.4.freeform.lmon": bound(7e-09),  # 6.1e-10
    "saved_spec_raw.elt.5.freeform.coef": bound(2e-08),  # 1.5e-09
    "saved_spec_raw.elt.5.freeform.lmon": bound(4e-09),  # 3.6e-10
    "saved_spec_raw.elt.7.freeform.coef": bound(7e-08),  # 6.6e-09
    "saved_spec_raw.elt.7.freeform.lmon": bound(5e-08),  # 4.9e-09
    "saved_spec_raw.elt.8.Vpt": bound(7e-06),  # 6.4e-07
    "saved_spec_raw.elt.8.psi": bound(4e-06),  # 3.3e-07
    "saved_spec_raw.elt.8.zElt": bound(4e-06),  # 3.4e-07
    "saved_spec_raw.elt.9.Kr": bound(4e-06),  # 3.4e-07
    "saved_spec_raw.elt.9.Vpt": bound(4e-06),  # 4e-07
    "saved_spec_raw.elt.9.psi": bound(3e-06),  # 2.3e-07
    "saved_spec_raw.elt.9.zElt": bound(4e-06),  # 3.4e-07
    "saved_spec_raw.pupil.ep_radius": bound(4e-06),  # 3.4e-07
    "saved_spec_raw.pupil.ep_vpt": bound(4e-06),  # 4e-07
    "scan.wfe": bound(0.0002),  # 1.5e-05
    "scan_w": bound(7e-05),  # 6.6e-06
    "sv.rmsWFE": bound(2e-11),  # 1.2e-12
    "t.elt.0.freeform.coef": bound(4e-11),  # 3.1e-12
    "t.elt.0.freeform.lmon": bound(2e-12),  # 1.1e-13
    "t.elt.1.freeform.coef": bound(3e-09),  # 2.8e-10
    "t.elt.1.freeform.lmon": bound(3e-09),  # 2.1e-10
    "t.elt.10.Vpt": bound(7e-06),  # 6.4e-07
    "t.elt.10.psi": bound(3e-06),  # 2.7e-07
    "t.elt.3.freeform.coef": bound(5e-08),  # 4.6e-09
    "t.elt.3.freeform.lmon": bound(2e-08),  # 1.8e-09
    "t.elt.4.freeform.coef": bound(6e-11),  # 5.5e-12
    "t.elt.4.freeform.lmon": bound(7e-09),  # 6.1e-10
    "t.elt.5.freeform.coef": bound(2e-08),  # 1.5e-09
    "t.elt.5.freeform.lmon": bound(4e-09),  # 3.6e-10
    "t.elt.7.freeform.coef": bound(7e-08),  # 6.6e-09
    "t.elt.7.freeform.lmon": bound(5e-08),  # 4.9e-09
    "t.elt.8.Vpt": bound(7e-06),  # 6.4e-07
    "t.elt.8.psi": bound(4e-06),  # 3.3e-07
    "t.elt.8.zElt": bound(4e-06),  # 3.4e-07
    "t.elt.9.Kr": bound(4e-06),  # 3.4e-07
    "t.elt.9.Vpt": bound(4e-06),  # 4e-07
    "t.elt.9.psi": bound(3e-06),  # 2.3e-07
    "t.elt.9.zElt": bound(4e-06),  # 3.4e-07
    "t.pupil.ep_radius": bound(4e-06),  # 3.4e-07
    "t.pupil.ep_vpt": bound(4e-06),  # 4e-07
    "wfe_ff": bound(4e-06),  # 4e-07
    "wfe_ft": bound(7e-06),  # 6.4e-07
    "wfe_pt": bound(2e-05),  # 1.6e-06
    "wp": bound(9e-12),  # 8.1e-13
}
# not compared: the iteration count of the joint freeform solve is a path record, as the harness treats `n_iter`
# (d5_cases.is_path_record)
SKIP_PATH = ("r4.n_iter", "saved.r4.n_iter")
# the workspace variables that are printed text: the lines of them that differ are settled by `TEXT_REL` and `_settle`
PRINTED = ("add", "addtxt")

# A printed number of a line that differs is within one unit of its last printed digit, or within TEXT_REL of the largest
# number MATLAB printed on the same line: the smallest singular value a solve prints (5e-06 beside 9e+03 on its line) is
# determined by the decomposition to rounding of the largest only.  Measured: eight lines differ, each by its smallest
# singular value, by up to 4.5e-12 of the line's largest number (4 units of its last digit); ten times that, one digit up.
TEXT_REL = bound(5e-11)

# decimals are masked, integers (a rank, a count of points, a pass number, element numbers) and the step scale `alpha` stay
# (a number does not start inside a word or right after a lone point: `8.83e+03..5.67e-06` is two numbers)
_FLOAT = re.compile(r"(?<!\w)(?<![^.]\.)(?:[-+]?(?:\d+\.\d*|\.\d+)(?:[Ee][-+]?\d+)?|[-+]?\d+[Ee][-+]?\d+)")


def _mask_floats(line):
    def sub(m):
        return m.group(0) if line[:m.start()].endswith("alpha ") else "#"
    return _FLOAT.sub(sub, line)


def _unit(tok):
    mant, _, ex = tok.lower().partition("e")
    dec = len(mant.partition(".")[2])
    return 10.0 ** (-dec) * 10.0 ** (int(ex) if ex else 0)


def _decisions(py_lines, ref_lines, label):
    """Every printed line equal with its decimals masked: the words, the line count, and every integer and `alpha`."""
    assert len(py_lines) == len(ref_lines), "%s: %d lines vs MATLAB's %d" % (label, len(py_lines), len(ref_lines))
    for i, (x, y) in enumerate(zip(py_lines, ref_lines)):
        assert _mask_floats(x) == _mask_floats(y), "%s: line %d differs in its words or in a printed decision\n  python: %r\n  matlab: %r" % (
            label, i + 1, x, y)


def _close(py_lines, ref_lines, label):
    """The decimals of every line that differs: within one unit of the last printed digit, or `TEXT_REL` of MATLAB's value."""
    _decisions(py_lines, ref_lines, label)
    for i, (x, y) in enumerate(zip(py_lines, ref_lines)):
        if x == y:
            continue
        d5_cases.measure_text("%s line %d" % (label, i + 1), x, y)
        if d5_cases.measuring():
            continue
        big = max([abs(float(q)) for q in _FLOAT.findall(y)] + [0.0])
        for p, q in zip(_FLOAT.findall(x), _FLOAT.findall(y)):
            if p == q:
                continue
            d = abs(float(p) - float(q))
            assert d <= _unit(p) * (1 + 1e-9) or d <= TEXT_REL * big, (
                "%s: line %d: %s vs MATLAB's %s (difference %.3g, one unit %.3g, TEXT_REL %g of the line's largest)\n  python: %r\n  matlab: %r" % (
                    label, i + 1, p, q, d, _unit(p), TEXT_REL, x, y))


def _text_lines(text, here):
    """The printed lines of the run and of MATLAB's record, comparable: the last line names the next stage's script (`.m` in
    MATLAB, `.py` here)."""
    py = C.norm_text(text, here)
    mtext = E.ref_text(SCRIPT)
    assert mtext.count("s3_segmentation.m") == 1
    ref = C.norm_text(mtext.replace("s3_segmentation.m", "s3_segmentation.py"), "")
    assert len(ref) > 150 and not any("Warning" in x for x in ref)
    return py, ref


# --- the fixtures: one run ----------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def s1json(tmp_path_factory):
    """MATLAB's stage-1 record as the `s1_telescope.json` a stage-1 run writes."""
    return E.write_s1_record_json(str(tmp_path_factory.mktemp("e2e_s2_in") / "s1_telescope.json"))


@pytest.fixture(scope="module")
def out(tmp_path_factory):
    return str(tmp_path_factory.mktemp("e2e_s2_free") / "out")


@pytest.fixture(scope="module")
def run(out, s1json):
    """The whole run, once: figures drawn, from MATLAB's stage-1 numbers."""
    text, ws, sec, warns = C.run_template(PATH, out, True, s1_json=s1json)
    print("\n%s free-running: %.1f s in Python (MATLAB: %.1f s); strict machine: %s"
          % (SCRIPT, sec, E.ref_seconds(SCRIPT), d5_cases.strict()))
    return text, ws, sec, warns


# The singular values a solve prints and stores (`r4b.sv`, `r4w.sv`, `r5w.sv`, `r4c.sv`, `r5c.sv`): the values the solve keeps (at or
# over SV_CUT times the largest, the `svd_rel` of `zern_jacobian_solve`; the rank of every one of the recorded solves is the
# count of those) are compared one by one, relative to the value; the values below the cut (they run down to 5e-06 over a scale
# of 1e+04: the decomposition determines them to rounding of the largest only) at an absolute bound relative to the largest.
# Measured on this machine, 2026-12-29: the kept ones differ by at most KEPT_MEASURED relative, the ones below the cut by at most
# BELOW_MEASURED of the largest; each bound is ten times that, one digit up.
SV_CUT = 1e-4
SV_REL = bound(2e-4)       # KEPT_MEASURED: 1.4e-05 (r4c)
SV_ABS = bound(8e-9)       # BELOW_MEASURED: 7.7e-10 (r4c)


class Bounded(E.Bounded):
    """`e2e_common.Bounded`, and (1) rule 3 of machine_spread.py for a wavefront number (`align_bounds.kind_of` says `wfe` or
    `pv`): no element of Python's may exceed MATLAB's by more than half of max(MATLAB's, floor), the floor being 1e-3 (waves)
    or the array's own largest value when that is smaller (a wavefront in meters); (2) the singular values, one by one (above);
    (3) a printed text (a string whose name ends `text`) by the one rule of `_close`."""

    def walk(self, a, b, key, errs):
        if isinstance(a, str) and isinstance(b, str) and a != b and key.rsplit(".", 1)[-1] == "text":
            try:
                _close(a.split("\n"), b.split("\n"), "s2_instrument " + key)
            except AssertionError as e:
                errs.append(str(e))
            return
        super().walk(a, b, key, errs)

    def _sv(self, a, b, key, errs):
        x, y = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
        if x.shape != y.shape or x.ndim != 1 or not np.isfinite(y).all() or not np.isfinite(x).all():
            errs.append("%s: shape %s vs %s or a number that is not finite" % (key, x.shape, y.shape))
            return
        d5_cases.measure(key, x, y)
        kept = y >= SV_CUT * float(np.max(y))
        rel = np.abs(x - y)[kept] / np.abs(y[kept])
        ab = np.abs(x - y)[~kept] / float(np.max(y))
        d5_cases.measure(key + " [kept, relative]", rel, np.zeros_like(rel))
        d5_cases.measure(key + " [below the cut, over the largest]", ab, np.zeros_like(ab))
        if d5_cases.measuring():
            return
        if rel.size and float(rel.max()) > SV_REL:
            j = int(np.argmax(rel))
            errs.append("%s: a kept singular value, python %r vs matlab %r (relative difference %.3g, bound %.3g)" % (
                key, float(x[kept][j]), float(y[kept][j]), float(rel[j]), SV_REL))
        if ab.size and float(ab.max()) > SV_ABS:
            j = int(np.argmax(ab))
            errs.append("%s: a singular value below the cut, python %r vs matlab %r (difference over the largest %.3g, "
                        "bound %.3g)" % (key, float(x[~kept][j]), float(y[~kept][j]), float(ab[j]), SV_ABS))

    def num(self, a, b, key, errs):
        if key.rsplit(".", 1)[-1] == "sv" and key not in self.skip:
            self._sv(a, b, key, errs)
            return
        n0 = len(errs)
        super().num(a, b, key, errs)
        if len(errs) > n0 or d5_cases.measuring() or key in self.skip:
            return
        import align_bounds
        if align_bounds.kind_of(key) not in ("wfe", "pv"):
            return
        x, y = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
        if x.shape != y.shape or not np.isfinite(y).all() or not np.isfinite(x).all() or y.size == 0:
            return
        floor = min(1e-3, float(np.max(np.abs(y))))
        over = (x - y) - 0.5 * np.maximum(y, floor)
        if (over > 0).any():
            j = int(np.argmax(over.reshape(-1)))
            errs.append("%s: python %r is worse than matlab %r by more than half of matlab's value" % (
                key, float(x.reshape(-1)[j]), float(y.reshape(-1)[j])))


class _Exact(Bounded):
    """Every number equal, on every machine (a file written and read back is input and output: no bound)."""

    def num(self, a, b, key, errs):
        x, y = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
        if x.size == 1 and y.size == 1:
            x, y = x.reshape(()), y.reshape(())
        if x.shape != y.shape or not np.array_equal(x, y, equal_nan=True):
            errs.append("%s: python %r vs matlab %r (shape %s vs %s)" % (key, x, y, x.shape, y.shape))


# --- 1. the input and the parameter file (no engine) ---------------------------------------------------------------------
def test_params_equal_matlabs():
    ref = E.load_ws(SCRIPT)
    P = C.load_template(PARAMS_PATH).e2e_params()
    C.ws_same_subset({"P": P}, ref, ("P",), "e2e_params")


def test_the_s1_record_file_has_the_key_order_of_a_stage_1_run_and_matlabs_numbers(s1json):
    """MATLAB's `s1_telescope.mat` written by `e2e_common.write_s1_record_json` has the keys, in the order, of the
    `s1_telescope.json` a stage-1 run writes (`SAVED_ORDER` of the stage-1 test; the full layout, nesting and shapes, is
    checked beside the stage-1 run in `test_e2e_s1_telescope.py`).  And the numbers read from it are MATLAB's, bit for bit, on
    every machine (a file written and read back: no bound)."""
    from test_e2e_s1_telescope import SAVED_ORDER as S1_ORDER
    with open(s1json, "r", encoding="utf-8") as fh:
        doc = json.load(fh)
    assert [k for k in doc if k not in ("format", "version", "spec")] == list(S1_ORDER)
    assert doc["format"] and doc["version"]
    mpath = os.path.join(E.ref_dir(S1_SCRIPT), "s1_telescope.mat")
    errs = []
    _Exact({}).walk(specio.read_spec(s1json), specio.read_spec(mpath), "spec", errs)
    assert not errs, errs[:5]
    mat = E.scipy.io.loadmat(mpath, squeeze_me=True, struct_as_record=False, mat_dtype=True)
    for name in ("R", "tsp", "lay", "bias", "lz", "pm", "r_hole", "fa", "r3", "r4", "rpt"):
        errs = []
        _Exact({}).walk(geometry._from_json(doc[name]), geometry._from_mat(mat[name]), name, errs)
        assert not errs, errs[:5]


def test_last_wfe_ignores_a_nan_as_matlabs_any_does():
    """Python only (MATLAB's `any(w, 2)` measured on the rows `[NaN NaN]` and `[NaN 0]`: false, so the row does not count):
    the last row of a solve's `wfe` with a nonzero number that is not NaN."""
    last = C.load_template(PATH).last_wfe_
    w = np.array([[1.0, 2.0], [3.0, 0.0], [np.nan, np.nan], [np.nan, 0.0], [0.0, 0.0]])
    assert last({"wfe": w}).tolist() == [3.0, 0.0]
    assert last({"wfe": np.vstack([w, [np.nan, 5.0]])}).tolist()[1] == 5.0      # a NaN beside a nonzero number counts


# --- 2. the printed text ----------------------------------------------------------------------------------------------------
def test_printed_decisions_equal_matlabs(run, out):
    """Words, line count and every integer and `alpha` of the printed text equal MATLAB's (decimals masked).  A difference
    here is a different PATH of the stage (a rank, a step scale, a pass count, a count of map points, a branch): not a number
    to put a bound on."""
    py, ref = _text_lines(run[0], out)
    _decisions(py, ref, "s2_instrument text")


def test_sections_1_and_2_print_what_matlab_prints_exactly_where_strict(run, out):
    """On the machine whose engine gives MATLAB's rays, every printed line before the first `[3]` (the header, the chain of
    [1], the pass-1 baseline of [2]: no solve through a singular value decomposition has happened yet) equals MATLAB's.
    Pass 2 overwrites the baseline `d0` in the workspace, so this is what holds pass 1's."""
    py, ref = _text_lines(run[0], out)
    i, j = C.first_line_with(py, "[3] "), C.first_line_with(ref, "[3] ")
    assert i == j and i > 10
    if d5_cases.strict():
        assert py[:i] == ref[:j], [(x, y) for x, y in zip(py[:i], ref[:j]) if x != y][:1]
    else:
        _decisions(py[:i], ref[:j], "s2_instrument text up to [3]")


def test_printed_numbers_equal_matlabs_to_their_bounds(run, out):
    py, ref = _text_lines(run[0], out)
    _close(py, ref, "s2_instrument text")


def test_the_library_warnings_are_matlabs(run):
    """The library's warnings are MATLAB's (graphics warnings dropped), in order, message by message with the decimals
    masked (the ratio of two singular values is printed in one)."""
    a = [" ".join(w.split()) for w in run[3]]
    b = C.matlab_warning_messages(E.ref_text(SCRIPT))
    assert len(a) == len(b), (len(a), len(b), a, b)
    _decisions(a, b, "s2_instrument warnings")


def test_the_distortion_solve_is_not_taken(run):
    """The two numpy routines of the M4 distortion solve ([4e]: the 15 x 15 solve and the 2-norm of the Jacobian) are not
    MATLAB's to the last bit and no recorded run takes that branch: the run compared with MATLAB stands down in each of its two
    field-center passes, as MATLAB's does."""
    needle = "[4e] distortion"
    stand = "M4 corrector stands down"
    py, ref = _text_lines(run[0], "")
    assert sum(needle in x for x in ref) == 2 and sum(stand in x for x in ref) == 2
    assert sum(needle in x for x in py) == 2 and sum(stand in x for x in py) == 2, [x for x in py if needle in x]
    assert "M4 distortion solve" not in run[0]


# --- 3. the variables -------------------------------------------------------------------------------------------------------
def _settle(lines_py, lines_ref, label):
    """The printed lines of a variable: equal in words and decisions, the decimals close (`_close`); returns MATLAB's lines
    taken as Python's (so that the exact comparison of the rest passes)."""
    _close(lines_py, lines_ref, label)
    return list(lines_py)


def _free_ws(run):
    ref = E.load_ws(SCRIPT)
    ws = C.squeeze_like_loadmat(run[1])
    # `loadmat(squeeze_me=True)` turns a cell of ONE array into that array: the `coef` of a solve of one mirror (r4b, r4w, r5w)
    for n in ("r4b", "r4w", "r5w", "r4c", "r5c"):
        c = ws[n]["coef"]
        if isinstance(c, list) and len(c) == 1:
            ws[n] = dict(ws[n], coef=c[0])
    # the record holds `s1.spec.rx_path` empty (the recorder blanked the path of MATLAB's scratch folder); the stage never
    # reads it, and the deck's file name is no part of what stage 2 makes
    assert ws["s1"]["spec"]["rx_path"] == "s1_telescope.in"
    ws["s1"] = dict(ws["s1"], spec=dict(ws["s1"]["spec"], rx_path=""))
    # printed text: the lines of the addendum, the report's text
    ws["addtxt"], ref.addtxt = _text_pair(ws["addtxt"], ref.addtxt, "addtxt")
    pa, ra = list(ws["add"]), [str(x) for x in np.asarray(ref.add, dtype=object).reshape(-1)]
    ws["add"] = pa
    ref.add = np.array(_settle(pa, ra, "add"), dtype=object)
    ws["rpt"] = dict(ws["rpt"])
    ws["rpt"]["text"], ref.rpt.text = _text_pair(ws["rpt"]["text"], ref.rpt.text, "rpt.text")
    return ws, ref, [n for n in ref._fieldnames if n not in SKIP]


def _text_pair(a, b, label):
    """A printed text held to MATLAB's by the text rule (`_close`: the words, and each number within its last printed
    digit).  Returns Python's text TWICE, on purpose: the comparison of every variable that follows compares strings
    exactly, and this text has just been judged by the rule that fits it."""
    la, lb = a.split("\n"), b.split("\n")
    _close(la, lb, "s2_instrument " + label)
    return "\n".join(la), "\n".join(la)


def test_every_variable_at_its_bound(run, out):
    ws, ref, names = _free_ws(run)
    assert len(ref._fieldnames) == len(set(ref._fieldnames)) and len(names) == len(ref._fieldnames) - len(SKIP)
    assert {"P", "t", "s1", "r3", "r4", "r4b", "r4c", "r4w", "r5c", "r5w", "fa", "rpt", "d0", "d4", "d4e", "d5a", "rv", "sv", "e",
            "rep", "add", "pm", "dx0", "dx1", "dx2", "a_pick", "fc_pass", "mr", "mt", "mrf"} <= set(names)
    assert not [k for k in SKIP if k in ws and k in ("fid", "fv", "f1", "fg", "cb", "ax")]    # no handle and no file id in ws
    Bounded(BOUNDS, SKIP_PATH, held, PRINTED).ws(ws, ref, names, out)


# --- 4. the deck, 5. the report ---------------------------------------------------------------------------------------------
def test_saved_deck_at_its_bounds(run, out):
    Bounded(BOUNDS, SKIP_PATH, held).deck(os.path.join(out, "s2_instrument.in"), os.path.join(E.ref_dir(SCRIPT), "s2_instrument.in"))


def _report(path):
    with open(path, "rb") as fh:
        return [x.rstrip() for x in fh.read().decode("utf-8").split("\n")]


def test_report_file_equals_matlabs(run, out):
    a = _report(os.path.join(out, "s2_report.txt"))
    b = _report(os.path.join(E.ref_dir(SCRIPT), "s2_report.txt"))
    assert len(b) > 50 and b[-1] == ""                     # each line ends in a line break
    _close(a, b, "s2_report.txt")


# --- 6. the saved file -----------------------------------------------------------------------------------------------------
def test_saved_json_holds_what_matlabs_mat_holds(run, out):
    errs = Bounded(BOUNDS, SKIP_PATH, held).saved(os.path.join(out, "s2_instrument.json"),
                                            os.path.join(E.ref_dir(SCRIPT), "s2_instrument.mat"), E.load_ws(SCRIPT),
                                            SAVED, SAVED_ORDER)
    assert not errs, "%d difference(s):\n%s" % (len(errs), "\n".join(errs[:40]))


# --- 7. the script's own behavior ------------------------------------------------------------------------------------------
def test_unknown_override_and_nonempty_out_and_missing_s1_are_refused(tmp_path, s1json):
    code = ("import importlib.util, sys\n"
            "s = importlib.util.spec_from_file_location('t', sys.argv[1]); m = importlib.util.module_from_spec(s)\n"
            "s.loader.exec_module(m)\n"
            "try:\n    m.main(sys.argv[2], sys.argv[3], NO_SUCH_PARAMETER=1)\nexcept TypeError as e:\n    print('TypeError', e)\n"
            "else:\n    print('NO ERROR')\n")
    r = subprocess.run([sys.executable, "-B", "-c", code, PATH, str(tmp_path / "x"), s1json], capture_output=True, text=True)
    assert r.stdout.startswith("TypeError") and "NO_SUCH_PARAMETER" in r.stdout, r.stdout + r.stderr
    assert not os.path.exists(tmp_path / "x") or not os.listdir(tmp_path / "x")      # refused before any work
    full = tmp_path / "full"
    full.mkdir()
    (full / "keep.txt").write_text("x")
    r = subprocess.run([sys.executable, "-B", PATH, "--s1", s1json, "--out", str(full)], capture_output=True, text=True)
    assert r.returncode == 2 and len(r.stderr.strip().splitlines()) == 1, r.stderr
    assert sorted(os.listdir(full)) == ["keep.txt"]
    # a stage-1 file that is not there: refused, one line, nothing made
    new = tmp_path / "new"
    r = subprocess.run([sys.executable, "-B", PATH, "--s1", str(tmp_path / "no_such.json"), "--out", str(new)],
                       capture_output=True, text=True)
    assert r.returncode == 2 and len(r.stderr.strip().splitlines()) == 1, r.stderr
    assert not os.path.exists(new)
    r = subprocess.run([sys.executable, "-B", PATH, "--out", str(new)], capture_output=True, text=True)       # --s1 is required
    assert r.returncode == 2 and not os.path.exists(new)
    r = subprocess.run([sys.executable, "-B", PATH, "--s1", s1json], capture_output=True, text=True)           # --out is required
    assert r.returncode == 2


# --- 8. the figures ----------------------------------------------------------------------------------------------------------
def test_figures_are_drawn(run, out):
    # not compared with MATLAB.  The one run above drew them (a second run of an hour is not made for this test).
    text, ws = run[0], run[1]
    assert E.figures_exist(SCRIPT, out) == ["s2_fpmap.png", "s2_views.png", "s2_wfe_field.png"]      # all three, not empty
    assert "skipped (" not in text, text
    assert "[6] standard views: s2_views.png" in text and "    field maps: s2_wfe_field.png + s2_fpmap.png" in text
    for f in ("s2_instrument.in", "s2_instrument.json", "s2_report.txt"):
        p = os.path.join(out, f)
        assert os.path.isfile(p) and os.path.getsize(p) > 0, f
    assert not [k for k in ("fv", "f1", "fg", "cb", "ax") if k in ws]      # the handles are no part of ws
