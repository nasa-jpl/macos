"""The end-to-end example's stage 1 (`templates/80_end_to_end/e2e/s1_telescope.py`) run whole in Python beside what
MATLAB made of it (`ref/e2e/templates/s1_telescope/`, one new MATLAB session, `ref/e2e/run_e2e_stage.sh`).

Two runs of the stage, each made once per test session (a child process each):

* the REPLAY run (`e2e_common.run_replay`): MATLAB's focal-plane normal put in where `align_focal_plane` takes its own
  (the cause of the free run's differences, below).  Compared EXACTLY (`d5_cases.strict()`) with MATLAB's record, but for
  the wavefront-fit numbers the harness holds to rounding (`ROUNDING`).
* the FREE-RUNNING run (the template as a user runs it, `d5t_common.run_template`): every number at a bound measured on
  this machine (`BOUNDS`, from the measuring mode; a number with no entry is exact here and near on another machine);
  the printed 'best-focus blur' to one unit of its last digit; the search's iteration count (`n_iter`) not compared.

Why the two: the conic solve of stage [3] was measured (instrumented MATLAB run of stages [1] to [3], Python replay):
before the focal plane's fit Python's conics equal MATLAB's exactly; the fit's foci and center focus equal MATLAB's
exactly and its plane normal `psi` differs by 4.4e-16 (the last bit of a singular vector: numpy's library is not
MATLAB's); the solve after the fit, free running, ends 6.7e-7 from MATLAB's, and with MATLAB's `psi` put in it equals
MATLAB's exactly.  One last bit of the fitted normal is amplified about 1e9 times by that solve at one field.

Another machine (an Apple-silicon Mac: the engine's own rays differ from MATLAB's in the last bits, so the conic solve
ends elsewhere in the REPLAY run too; measured on one such Mac, 2026-12-29).  Both runs hold, off a strict
machine, the suite's machine spread (`machine_spread.MACHINE_SPREAD["s1_telescope"]`, rules 2 to 5 of that file, which the
test module switches on by naming the template to `d5_cases.SPREAD_TEMPLATE`): the structure exactly; a number within 3
times the largest `maxabs / max(scale, 1e-3)` the Mac showed, a wavefront number not much worse than MATLAB's; a search's
path (`n_iter`, `stop`) not compared; a printed text by its words and its count of numbers.  Where this file's own bounds
are tighter (the table `BOUNDS` of the free-running run) a number that passes either is accepted, as the harness does.
Two kinds of number have a bound of their own that is asked BEFORE the spread (below): the wavefront numbers in meters
(`IN_METERS`: the spread's floor, 1e-3, is thousands of times the number there) and `r4b.chief_turn_deg` (`ABS_OTHER`)."""
import contextlib
import json
import os
import re
import subprocess
import sys

import numpy as np
import pytest

import d5_cases
import d5t_common as C
import align_bounds as AB
import e2e_common as E
from e2e_common import tol
from test_d2a_common import passes
from pymacos.design import geometry
from pymacos.design.telescope import Telescope, specio

SCRIPT = "s1_telescope"
PATH = E.template_path(SCRIPT)
PARAMS_PATH = E.template_path("e2e_params")
# What MATLAB's workspace holds that cannot be compared, each with its reason:
#   exdir, matfile   the stage's own folder and the file name of its saved spec (`.mat` in MATLAB, `.json` here)
#   fid              the number MATLAB's fopen gave the report file (a file identifier, no result)
#   fv, f1, fg, cb   the figure handles and the colorbar handle (the figures are tested for existing)
SKIP = ("exdir", "matfile", "fid", "fv", "f1", "fg", "cb")
# the variables MATLAB's `save(matfile, ..., '-append')` wrote beside `spec`
SAVED = ("P", "R", "bias", "fa", "lay", "lz", "pm", "r3", "r4", "r_hole", "rpt", "tsp")
# the order the Python stage writes them in: MATLAB's `save(matfile, 'P', 'R', 'tsp', 'lay', 'bias', 'r3', 'r4', 'lz',
# 'fa', 'rpt', 'pm', 'r_hole', '-append')`
SAVED_ORDER = ("P", "R", "tsp", "lay", "bias", "r3", "r4", "lz", "fa", "rpt", "pm", "r_hole")

# Held to rounding (d5t_common.RTOL_ROUND) in the replay run, by the harness's own ruling T8 (a number made by a
# least-squares fit over the rays of a wavefront: MATLAB's backslash of a tall matrix is not reproduced to the last bit,
# ref/mlab/README.md).  Each with the call that makes it, all measured here as one to a few last bits:
#   wi, wfe                 Telescope.wavefront(): the rms third output, after the tilt fit
#   d4.<fit fields>, dmap.<fit fields>   wfe_field_diag: the fits of its ladder
#   rpt.wfe_tilt, rpt.wfe_pv_tilt        design_report: the -tilt columns, the same fits
ROUNDING = ("wi", "wfe", "rpt.wfe_tilt", "rpt.wfe_pv_tilt") + C.fit_fields("d4", "dmap")

# Free-running bounds: ten times the largest difference measured here (2026-12-28), rounded up to one digit; a label
# missing from the table is EXACT.  The cause of every one, in one line: the focal plane's fitted normal, one last bit,
# amplified by the conic solve at one field.  `bound(a)` is `tol(a, 100 * a)`: the other machine's bound is not measured.
def bound(a):
    return tol(a, 100 * a)


BOUNDS = {
    "K": bound(6e-06),
    "c3": bound(1e-07),
    "cmax": bound(1e-07),
    "d4.pv_astig": bound(5e-05),
    "d4.pv_focus": bound(8e-05),
    "d4.pv_raw": bound(4e-05),
    "d4.pv_tilt": bound(8e-05),
    "d4.rms_astig": bound(3e-06),
    "d4.rms_focus": bound(8e-06),
    "d4.rms_raw": bound(7e-06),
    "d4.rms_tilt": bound(8e-06),
    "d4.z4": bound(9e-12),
    "d4.z56": bound(2e-11),
    "deck.1.KcElt": bound(9e-08),
    "deck.1.ZernCoef": bound(1e-07),
    "deck.1.lMon": bound(2e-12),
    "deck.2.KcElt": bound(2e-06),
    "deck.2.ZernCoef": bound(8e-08),
    "deck.2.lMon": bound(2e-09),
    "deck.4.KcElt": bound(6e-06),
    "deck.4.ZernCoef": bound(2e-08),
    "deck.4.lMon": bound(2e-09),
    "deck.5.RptElt": bound(3e-08),
    "deck.5.TElt": bound(5e-11),
    "deck.5.VptElt": bound(3e-08),
    "deck.5.psiElt": bound(5e-11),
    "deck.5.zElt": bound(4e-08),
    "deck.6.KrElt": bound(4e-08),
    "deck.6.RptElt": bound(5e-07),
    "deck.6.TElt": bound(3e-07),
    "deck.6.VptElt": bound(5e-07),
    "deck.6.psiElt": bound(3e-07),
    "deck.6.zElt": bound(4e-08),
    "deck.7.RptElt": bound(3e-08),
    "deck.7.TElt": bound(2e-06),
    "deck.7.VptElt": bound(3e-08),
    "deck.7.psiElt": bound(2e-06),
    "dmap.pv_astig": bound(5e-05),
    "dmap.pv_focus": bound(9e-05),
    "dmap.pv_raw": bound(4e-05),
    "dmap.pv_tilt": bound(8e-05),
    "dmap.rms_astig": bound(3e-06),
    "dmap.rms_focus": bound(9e-06),
    "dmap.rms_raw": bound(9e-06),
    "dmap.rms_tilt": bound(9e-06),
    "dmap.z4": bound(6e-12),
    "dmap.z56": bound(2e-11),
    "e[0].Kc": bound(9e-08),
    "e[0].freeform.coef": bound(1e-07),
    "e[0].freeform.lmon": bound(2e-12),
    "e[1].Kc": bound(2e-06),
    "e[1].freeform.coef": bound(8e-08),
    "e[1].freeform.lmon": bound(2e-09),
    "e[3].Kc": bound(6e-06),
    "e[3].freeform.coef": bound(2e-08),
    "e[3].freeform.lmon": bound(2e-09),
    "e[4].Vpt": bound(3e-08),
    "e[4].psi": bound(5e-11),
    "e[4].zElt": bound(4e-08),
    "e[5].Kr": bound(4e-08),
    "e[5].Vpt": bound(5e-07),
    "e[5].psi": bound(3e-07),
    "e[5].zElt": bound(4e-08),
    "e[6].Vpt": bound(3e-08),
    "e[6].psi": bound(2e-06),
    "fa.defocus_m": bound(3e-08),
    "fa.fit_rms_m": bound(4e-11),
    "fa.foci": bound(4e-08),
    "fa.fp_vpt": bound(3e-08),
    "fa.map.sag_m": bound(7e-10),
    "fa.psi": bound(2e-06),
    "fa.sag_m": bound(7e-10),
    "fa.spot_rms_m": bound(5e-10),
    "fa.tilt_deg": bound(7e-05),
    "ff.coef": bound(2e-08),
    "ff.lmon": bound(2e-09),
    "ff1_pre.coef": bound(1e-07),
    "ff1_pre.lmon": bound(2e-12),
    "lz": bound(2e-09),
    "r3.chief_off_normal_deg": bound(1e-09),
    "r3.chief_shift_m": bound(7e-11),
    "r3.conics": bound(6e-06),
    "r3.fnum_after": bound(3e-07),
    "r3.wfe_after": bound(3e-15),
    "r3.wfe_before": bound(5e-16),
    "r4.beam_wt": bound(9e-13),
    "r4.chief_off_normal_deg": bound(2e-05),
    "r4.chief_shift_m": bound(6e-11),
    "r4.chief_turn_deg": bound(2e-05),
    "r4.fnum_after": bound(2e-06),
    "r4.fnum_before": bound(3e-07),
    "r4.plate_scale_change": bound(2e-08),
    "r4.wfe_after": bound(4e-12),
    "r4.wfe_before": bound(2e-12),
    # noise: a shift of 1e-14 m (2.2e-15 against MATLAB's 1.06e-14); the bounded r3 and r4 shifts differ by up to 6e-12 m
    "r4b.chief_shift_m": bound(9e-14),
    "r4b.beam_wt": bound(2e-10),
    "r4b.chief_off_normal_deg": bound(2e-05),
    "r4b.fnum_after": bound(8e-07),
    "r4b.fnum_before": bound(2e-06),
    "r4b.wfe_after": bound(1e-14),
    "r4b.wfe_before": bound(3e-13),
    "rep[1].clearance": bound(4e-07),
    "rep[1].foot_r": bound(7e-09),
    "rep[1].margin": bound(7e-09),
    "rep[2].clearance": bound(5e-07),
    "rep[2].foot_r": bound(2e-10),
    "rep[2].margin": bound(2e-10),
    "rep[3].foot_r": bound(5e-09),
    "rep[3].margin": bound(5e-09),
    "rep[4].clearance": bound(5e-07),
    "rep[4].foot_r": bound(6e-10),
    "rep[4].margin": bound(6e-10),
    "rpt.EFL_m": bound(5e-06),
    "rpt.EFL_sys_m": bound(2e-06),
    "rpt.aoi[0].aoi_chief_deg": bound(2e-06),
    "rpt.aoi[0].aoi_max_deg": bound(3e-06),
    "rpt.aoi[0].aoi_min_deg": bound(2e-06),
    "rpt.aoi[0].aoi_spread_deg": bound(5e-06),
    "rpt.aoi[1].aoi_chief_deg": bound(4e-06),
    "rpt.aoi[1].aoi_max_deg": bound(4e-06),
    "rpt.aoi[1].aoi_min_deg": bound(3e-06),
    "rpt.aoi[1].aoi_spread_deg": bound(6e-06),
    "rpt.aoi[2].aoi_chief_deg": bound(2e-08),
    "rpt.aoi[2].aoi_max_deg": bound(8e-08),
    "rpt.aoi[2].aoi_min_deg": bound(4e-08),
    "rpt.aoi[2].aoi_spread_deg": bound(2e-07),
    "rpt.aoi[3].aoi_chief_deg": bound(6e-06),
    "rpt.aoi[3].aoi_max_deg": bound(6e-06),
    "rpt.aoi[3].aoi_min_deg": bound(6e-06),
    "rpt.aoi[3].aoi_spread_deg": bound(2e-08),
    "rpt.fno_fp": bound(2e-06),
    "rpt.fp_tilt_deg": bound(7e-05),
    "rpt.plate_um_per_arcsec": bound(2e-05),
    "rpt.pupil.ep_radius": bound(4e-08),
    "rpt.pupil.ep_vpt": bound(5e-07),
    "rpt.shroud_over_D": bound(6e-09),
    "rpt.strehl": bound(8e-05),
    "rpt.train_length_m": bound(3e-10),
    "rpt.wfe_pv_raw": bound(0.0002),
    "rpt.wfe_pv_tilt": bound(0.0002),
    "rpt.wfe_raw": bound(2e-05),
    "rpt.wfe_tilt": bound(2e-05),
    "rv.dir": bound(3e-07),
    "rv.opl": bound(1e-08),
    "rv.pos": bound(3e-08),
    "saved.fa.defocus_m": bound(3e-08),
    "saved.fa.fit_rms_m": bound(4e-11),
    "saved.fa.foci": bound(4e-08),
    "saved.fa.fp_vpt": bound(3e-08),
    "saved.fa.map.sag_m": bound(7e-10),
    "saved.fa.psi": bound(2e-06),
    "saved.fa.sag_m": bound(7e-10),
    "saved.fa.spot_rms_m": bound(5e-10),
    "saved.fa.tilt_deg": bound(7e-05),
    "saved.lz": bound(2e-09),
    "saved.r3.chief_off_normal_deg": bound(1e-09),
    "saved.r3.chief_shift_m": bound(7e-11),
    "saved.r3.conics": bound(6e-06),
    "saved.r3.fnum_after": bound(3e-07),
    "saved.r3.wfe_after": bound(3e-15),
    "saved.r3.wfe_before": bound(5e-16),
    "saved.r4.beam_wt": bound(9e-13),
    "saved.r4.chief_off_normal_deg": bound(2e-05),
    "saved.r4.chief_shift_m": bound(6e-11),
    "saved.r4.chief_turn_deg": bound(2e-05),
    "saved.r4.fnum_after": bound(2e-06),
    "saved.r4.fnum_before": bound(3e-07),
    "saved.r4.plate_scale_change": bound(2e-08),
    "saved.r4.wfe_after": bound(4e-12),
    "saved.r4.wfe_before": bound(2e-12),
    "saved.rpt.EFL_m": bound(5e-06),
    "saved.rpt.EFL_sys_m": bound(2e-06),
    "saved.rpt.aoi.0.aoi_chief_deg": bound(2e-06),
    "saved.rpt.aoi.0.aoi_max_deg": bound(3e-06),
    "saved.rpt.aoi.0.aoi_min_deg": bound(2e-06),
    "saved.rpt.aoi.0.aoi_spread_deg": bound(5e-06),
    "saved.rpt.aoi.1.aoi_chief_deg": bound(4e-06),
    "saved.rpt.aoi.1.aoi_max_deg": bound(4e-06),
    "saved.rpt.aoi.1.aoi_min_deg": bound(3e-06),
    "saved.rpt.aoi.1.aoi_spread_deg": bound(6e-06),
    "saved.rpt.aoi.2.aoi_chief_deg": bound(2e-08),
    "saved.rpt.aoi.2.aoi_max_deg": bound(8e-08),
    "saved.rpt.aoi.2.aoi_min_deg": bound(4e-08),
    "saved.rpt.aoi.2.aoi_spread_deg": bound(2e-07),
    "saved.rpt.aoi.3.aoi_chief_deg": bound(6e-06),
    "saved.rpt.aoi.3.aoi_max_deg": bound(6e-06),
    "saved.rpt.aoi.3.aoi_min_deg": bound(6e-06),
    "saved.rpt.aoi.3.aoi_spread_deg": bound(2e-08),
    "saved.rpt.fno_fp": bound(2e-06),
    "saved.rpt.fp_tilt_deg": bound(7e-05),
    "saved.rpt.plate_um_per_arcsec": bound(2e-05),
    "saved.rpt.pupil.ep_radius": bound(4e-08),
    "saved.rpt.pupil.ep_vpt": bound(5e-07),
    "saved.rpt.shroud_over_D": bound(6e-09),
    "saved.rpt.strehl": bound(8e-05),
    "saved.rpt.train_length_m": bound(3e-10),
    "saved.rpt.wfe_pv_raw": bound(0.0002),
    "saved.rpt.wfe_pv_tilt": bound(0.0002),
    "saved.rpt.wfe_raw": bound(2e-05),
    "saved.rpt.wfe_tilt": bound(2e-05),
    "saved_spec.derived.K": bound(6e-06),
    "saved_spec.elt.0.Kc": bound(9e-08),
    "saved_spec.elt.0.freeform.coef": bound(1e-07),
    "saved_spec.elt.0.freeform.lmon": bound(2e-12),
    "saved_spec.elt.1.Kc": bound(2e-06),
    "saved_spec.elt.1.freeform.coef": bound(8e-08),
    "saved_spec.elt.1.freeform.lmon": bound(2e-09),
    "saved_spec.elt.3.Kc": bound(6e-06),
    "saved_spec.elt.3.freeform.coef": bound(2e-08),
    "saved_spec.elt.3.freeform.lmon": bound(2e-09),
    "saved_spec.elt.4.Vpt": bound(3e-08),
    "saved_spec.elt.4.psi": bound(5e-11),
    "saved_spec.elt.4.zElt": bound(4e-08),
    "saved_spec.elt.5.Kr": bound(4e-08),
    "saved_spec.elt.5.Vpt": bound(5e-07),
    "saved_spec.elt.5.psi": bound(3e-07),
    "saved_spec.elt.5.zElt": bound(4e-08),
    "saved_spec.elt.6.Vpt": bound(3e-08),
    "saved_spec.elt.6.psi": bound(2e-06),
    "saved_spec.mirrors.0.conic": bound(9e-08),
    "saved_spec.mirrors.1.conic": bound(2e-06),
    "saved_spec.mirrors.2.conic": bound(6e-06),
    "saved_spec_raw.derived.K": bound(6e-06),
    "saved_spec_raw.elt.0.Kc": bound(9e-08),
    "saved_spec_raw.elt.0.freeform.coef": bound(1e-07),
    "saved_spec_raw.elt.0.freeform.lmon": bound(2e-12),
    "saved_spec_raw.elt.1.Kc": bound(2e-06),
    "saved_spec_raw.elt.1.freeform.coef": bound(8e-08),
    "saved_spec_raw.elt.1.freeform.lmon": bound(2e-09),
    "saved_spec_raw.elt.3.Kc": bound(6e-06),
    "saved_spec_raw.elt.3.freeform.coef": bound(2e-08),
    "saved_spec_raw.elt.3.freeform.lmon": bound(2e-09),
    "saved_spec_raw.elt.4.Vpt": bound(3e-08),
    "saved_spec_raw.elt.4.psi": bound(5e-11),
    "saved_spec_raw.elt.4.zElt": bound(4e-08),
    "saved_spec_raw.elt.5.Kr": bound(4e-08),
    "saved_spec_raw.elt.5.Vpt": bound(5e-07),
    "saved_spec_raw.elt.5.psi": bound(3e-07),
    "saved_spec_raw.elt.5.zElt": bound(4e-08),
    "saved_spec_raw.elt.6.Vpt": bound(3e-08),
    "saved_spec_raw.elt.6.psi": bound(2e-06),
    "saved_spec_raw.mirrors.0.conic": bound(9e-08),
    "saved_spec_raw.mirrors.1.conic": bound(2e-06),
    "saved_spec_raw.mirrors.2.conic": bound(6e-06),
    "saved_spec_raw.pupil.ep_radius": bound(4e-08),
    "saved_spec_raw.pupil.ep_vpt": bound(5e-07),
    "scan.wfe": bound(9e-06),
    "sv.rmsWFE": bound(8e-14),
    "t.derived.K": bound(6e-06),
    "t.elt.0.Kc": bound(9e-08),
    "t.elt.0.freeform.coef": bound(1e-07),
    "t.elt.0.freeform.lmon": bound(2e-12),
    "t.elt.1.Kc": bound(2e-06),
    "t.elt.1.freeform.coef": bound(8e-08),
    "t.elt.1.freeform.lmon": bound(2e-09),
    "t.elt.3.Kc": bound(6e-06),
    "t.elt.3.freeform.coef": bound(2e-08),
    "t.elt.3.freeform.lmon": bound(2e-09),
    "t.elt.4.Vpt": bound(3e-08),
    "t.elt.4.psi": bound(5e-11),
    "t.elt.4.zElt": bound(4e-08),
    "t.elt.5.Kr": bound(4e-08),
    "t.elt.5.Vpt": bound(5e-07),
    "t.elt.5.psi": bound(3e-07),
    "t.elt.5.zElt": bound(4e-08),
    "t.elt.6.Vpt": bound(3e-08),
    "t.elt.6.psi": bound(2e-06),
    "t.mirrors.0.conic": bound(9e-08),
    "t.mirrors.1.conic": bound(2e-06),
    "t.mirrors.2.conic": bound(6e-06),
    "t.pupil.ep_radius": bound(4e-08),
    "t.pupil.ep_vpt": bound(5e-07),
    "wc": bound(3e-14),
    "wfe": bound(2e-15),
    "wfe_con": bound(5e-08),
    "wfe_ff": bound(7e-06),
    "wfe_ft": bound(8e-06),
    "wi": bound(6e-22),
}
# Not compared free-running: the iteration count of the joint freeform solve (100 against MATLAB's 95) is a path record, as
# the harness treats `n_iter` (machine_spread.PATH_LEAVES, d5_cases.is_path_record); under the replay it is exact.
SKIP_FREE = ("r4.n_iter", "saved.r4.n_iter")
# the workspace variables that are printed text (the addendum's lines): off a strict machine compared by their words and
# their count of numbers (`E.Bounded`)
PRINTED = ("add", "addtxt")

pytestmark = pytest.mark.template


@pytest.fixture(scope="module", autouse=True)
def _machine_spread_of_this_template():
    """Name the template to the harness (`d5_cases.spread()`): on a machine whose rays are not MATLAB's its rule 2 to 5 run
    here; a strict machine is not touched (spread() is None there)."""
    saved = d5_cases.SPREAD_TEMPLATE[0]
    d5_cases.SPREAD_TEMPLATE[0] = SCRIPT
    yield
    d5_cases.SPREAD_TEMPLATE[0] = saved


# The replay's own checks on another machine (`test_replay_made_the_fits...`), one Apple-silicon Mac, 2026-12-29, ten times
# the worse of the two calls (the same bound for both), one digit up.  Measured, call 0 and call 1: `foci_dev` (meters)
# 2.79e-9 and 3.56e-9; `fp_vpt_own_dev` 7.06e-10 and 2.99e-9 and `fp_vpt_replay_dev` 7.06e-10 and 2.99e-9 (meters);
# `psi_dev` (the normal's components) 1.90e-7 and 1.01e-7.
REPLAY_OTHER = {"foci_dev": 4e-8, "fp_vpt_own_dev": 3e-8, "fp_vpt_replay_dev": 3e-8, "psi_dev": 2e-6}

# The wavefront numbers in METERS (the rms of a wavefront in `optimize` and `Telescope.wavefront`, divided by the
# wavelength by the stage to print waves: `wi`, `wc`, `wfe_before` and `wfe_after` of the conic solves `r3`, `r4`, `r4b`;
# `sv.rmsWFE` is the engine's own rms of the final trace, in meters too).  They are 3e-7 to 1e-11, so the spread's floor
# (1e-3, `machine_spread.FLOOR`) would allow 2.5e-6 m, eight times the largest of them, and rule 3 5e-4 m: off a strict
# machine each is held BEFORE the spread to a relative bound of its own (largest |py - ml| over the largest |ml| of the
# array; ten times the Mac's worst, 2026-12-29, one digit up; the measured value beside it), and may not exceed MATLAB's by
# more than half of MATLAB's own value (rule 3 with the number's own size in place of the floor).  The wavefront numbers in
# waves (`wfe`, `wfe_con`, `wfe_ff`, `wfe_ft`, `d4.*`, `dmap.*`, `scan.wfe`, `rpt.wfe_*`) are of order 1e-2 to 1 and are held
# by the spread.
IN_METERS = {"wi": 3e-6,                # 2.1e-7
         "wc": 9e-6,                # 8.5e-7
         "r3.wfe_before": 3e-5,     # 2.9e-6
         "r3.wfe_after": 1e-5,      # 9.8e-7
         "r4.wfe_before": 6e-5,     # 5.4e-6
         "r4.wfe_after": 6e-4,      # 5.8e-5
         "r4b.wfe_before": 2e-4,    # 1.0e-5
         "r4b.wfe_after": 2e-3,     # 1.3e-4 (the replay run; 8.8e-5 free-running)
         "sv.rmsWFE": 7e-4}         # 6.1e-5
# `r4b.chief_turn_deg` is 8.54e-7 degrees on the Mac and 0 in MATLAB's record: 2^-26 radian, the arc cosine of the first
# double below 1, zero but for rounding.  An ABSOLUTE bound (degrees), ten times that, one digit up; it replaces the spread.
ABS_OTHER = {"r4b.chief_turn_deg": 9e-6}


def _named(label, table):
    for k in table:
        if label == k or label.endswith("." + k):
            return k
    return None


def held(a, b, label):
    """Another machine only: `(handled, message)` for a leaf with a bound of its own (`ABS_OTHER`, `IN_METERS`); a message is a
    failure.  `handled` ends the comparison (the spread is not asked).  Shapes and NaN places are left to the harness."""
    if d5_cases.strict() or d5_cases.spread() is None or d5_cases.measuring():
        return False, ""
    ka, km = _named(label, ABS_OTHER), _named(label, IN_METERS)
    if ka is None and km is None:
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
    d = float(np.max(np.abs(x - y)))
    if ka is not None:
        if d <= ABS_OTHER[ka]:
            return True, ""
        return True, "%s: difference %.3g over the absolute bound %g (python %r vs matlab %r)" % (
            label, d, ABS_OTHER[ka], float(x[np.argmax(np.abs(x - y))]), float(y[np.argmax(np.abs(x - y))]))
    rel = d / float(np.max(np.abs(y)))
    if rel > IN_METERS[km]:
        return False, "%s: relative difference %.3g over its bound %g (python %r vs matlab %r)" % (
            label, rel, IN_METERS[km], float(x[np.argmax(np.abs(x - y))]), float(y[np.argmax(np.abs(x - y))]))
    over = (x - y) - 0.5 * np.abs(y)
    if (over > 0).any():
        j = int(np.argmax(over))
        return False, "%s: python %r is worse than matlab %r by more than half of matlab's value" % (label, float(x[j]),
                                                                                                         float(y[j]))
    return False, ""


@contextlib.contextmanager
def _held_in_harness():
    """The harness's number comparison (`d5t_common._leaf`) asks `held` first."""
    orig = C._leaf

    def leaf(a, b, label, mode, kind=None):
        handled, msg = held(a, b, label)
        if msg:
            raise AssertionError(msg)
        if handled:
            return
        return orig(a, b, label, mode, kind)

    C._leaf = leaf
    try:
        yield
    finally:
        C._leaf = orig


@pytest.fixture(scope="module")
def out1(tmp_path_factory):
    return str(tmp_path_factory.mktemp("e2e_s1_free") / "out")


@pytest.fixture(scope="module")
def out2(tmp_path_factory):
    return str(tmp_path_factory.mktemp("e2e_s1_replay") / "out")


@pytest.fixture(scope="module")
def run1(out1):
    """The free-running run, once."""
    text, ws, sec, warns = C.run_template(PATH, out1, False)
    print("\n%s free-running: %.1f s in Python (MATLAB: %.1f s); strict machine: %s"
          % (SCRIPT, sec, E.ref_seconds(SCRIPT), d5_cases.strict()))
    return text, ws, sec, warns


@pytest.fixture(scope="module")
def run2(out2):
    """The replay run, once."""
    text, ws, sec, warns, ev = E.run_replay(SCRIPT, out2)
    print("\n%s replayed: %.1f s in Python" % (SCRIPT, sec))
    return text, ws, sec, warns, ev

# --- 1. the parameter file (no engine) --------------------------------------------------------------------------------
def _same_order(py, ref, label):
    """The fields of a dict in the order of MATLAB's struct, at every level."""
    assert list(py) == list(ref._fieldnames), "%s: fields %s vs MATLAB's %s" % (label, list(py), list(ref._fieldnames))
    for k in py:
        sub = getattr(ref, k)
        if C._is_struct(sub):
            _same_order(py[k], sub, label + "." + k)


def test_params_equal_matlabs():
    ref = E.load_ws(SCRIPT)
    P = C.load_template(PARAMS_PATH).e2e_params()
    assert len(ref.P._fieldnames) == 30
    _same_order(P, ref.P, "P")
    C.ws_same_subset({"P": P}, ref, ("P",), "e2e_params")
    # a fresh dict every call: a change of one (a stage's override) does not reach the next
    P["D_m"] = 1.0
    P["inst"]["fov_arcmin"] = 9.0
    again = C.load_template(PARAMS_PATH).e2e_params()
    assert again["D_m"] == ref.P.D_m and again["inst"]["fov_arcmin"] == ref.P.inst.fov_arcmin


# --- the replay: what it did, and that the conic solves are MATLAB's -------------------------------------------------------
def test_replay_made_the_fits_it_was_to_and_the_conics_are_matlabs(run2):
    ev = run2[4]
    rp = E.scipy.io.loadmat(os.path.join(E.ref_dir(SCRIPT), "s1_fit_replay.mat"), squeeze_me=True, struct_as_record=False,
                            mat_dtype=True)["REF"]
    ch = ev["checks"]
    assert len(ch) == 2 and [c["call"] for c in ch] == [0, 1]       # the grid=3 fit and the later grid=5 one, no other
    for c in ch:
        # Python's own fit before the replacement: the foci and the center focus exactly, `psi` to 1e-14 (sign aside), where
        # the engine's rays are MATLAB's; on another machine a traced position is held to the suite's bound of one
        # (align_bounds.ATOL_AFTER_ALIGN, metres and the normal's components)
        if d5_cases.strict():
            assert c["foci_dev"] == 0 and c["fp_vpt_own_dev"] == 0 and c["fp_vpt_replay_dev"] == 0, c
            assert c["psi_dev"] <= 1e-14, c
        else:
            for k in ("foci_dev", "fp_vpt_own_dev", "fp_vpt_replay_dev", "psi_dev"):
                d5_cases.measure("s1_telescope replay fit %d.%s" % (c["call"], k), c[k], 0.0)
                assert passes(c[k], REPLAY_OTHER.get(k, AB.ATOL_AFTER_ALIGN)), c
    assert max(c["psi_dev"] for c in ch) > 0            # the replay changed something: Python's own psi is not MATLAB's
    before = [k for n, k in ev["opt"] if n == 0][-1]    # the last solve before the first fit
    after = [k for n, k in ev["opt"] if n == 1][0]      # the first solve after it
    for what, got, ml in (("before the first fit", before, rp.conics_before_fit), ("after it", after, rp.conics_after_fit)):
        ml = np.asarray(ml, dtype=float)
        if d5_cases.strict():
            assert np.array_equal(got, ml), (what, got, ml)
            continue
        # another machine: the conics differ by up to 3e-6 (the engine's rays, amplified by the solve): the machine spread
        label = "s1_telescope replay conics " + what
        d5_cases.measure(label, got, ml)
        ok, why, _worse = d5_cases.spread_check(got, ml, label, float("inf") if d5_cases.measuring() else d5_cases.spread())
        assert ok, why


# --- 2. the printed text ----------------------------------------------------------------------------------------------
FIG_FIRST = "[6] standard views: s1_views.png"
FIG_LAST = "    field maps: s1_wfe_field.png + s1_fpmap.png"


def _text_lines(text, here):
    """The printed lines of a Python run and of MATLAB's record, comparable: the last line names the next stage's script
    (`.m` in MATLAB, `.py` here); a run without figures prints neither of MATLAB's two figure messages (nor the blank
    line before the first)."""
    py = C.norm_text(text, here)
    mtext = E.ref_text(SCRIPT)
    assert mtext.count("s2_instrument.m") == 1
    ref = C.norm_text(mtext.replace("s2_instrument.m", "s2_instrument.py"), "")
    assert len(ref) > 60 and not any("Warning" in x for x in ref)
    i, j = C.first_line_with(ref, FIG_FIRST), C.first_line_with(ref, FIG_LAST)
    assert ref[i - 1] == "" and j == i + 1
    return py, ref[:i - 1] + ref[j + 1:]


def _file_lines(text, here):
    """The two lines that name the files (dropped by `norm_text`, as every line with the folder): the same but for the name
    of the saved spec, `.json` here, `.mat` in MATLAB."""
    py = [x for x in text.replace(here, "<HERE>").split("\n") if "<HERE>" in x]
    ref = [x.replace("s1_telescope.mat", "s1_telescope.json") for x in E.ref_text(SCRIPT).split("\n") if "<HERE>" in x]
    assert len(ref) == 2 and py == ref, (py, ref)


def test_printed_text_equals_matlabs(run2, out2):
    # replay run: every printed line equal
    py, ref = _text_lines(run2[0], out2)
    C.text_same(py, ref, "s1_telescope text (replay)")
    _file_lines(run2[0], out2)
    # the library's warnings are MATLAB's (graphics warnings dropped): none
    C.warnings_same(run2[3], E.ref_text(SCRIPT), "s1_telescope warnings (replay)")


# --- 3. the variables -------------------------------------------------------------------------------------------------
def test_every_variable_equals_matlabs(run2, out2):
    ref = E.load_ws(SCRIPT)
    ws = C.squeeze_like_loadmat(run2[1])
    names = [n for n in ref._fieldnames if n not in SKIP]
    assert len(ref._fieldnames) == 65 and len(names) == 65 - len(SKIP)
    assert {"P", "t", "ti", "r3", "r4", "r4b", "fa", "rpt", "lay", "dmap", "d4", "rv", "sv", "e", "rep", "add"} <= set(names)
    assert not [k for k in SKIP if k in ws and k in ("fid", "fv", "f1", "fg", "cb")]    # no handle and no file id in ws
    with _held_in_harness():
        C.ws_same_subset(ws, ref, names, "s1_telescope ws (replay)", skip=SKIP, rounding=ROUNDING, here=out2)
    print("\ns1_telescope (replay): numbers held to rounding that differ from MATLAB's: %s"
          % sorted("%s %.2g" % (k.split(" ", 1)[1], v) for k, v in C.ROUND_SEEN.items() if k.startswith("s1_telescope ws (replay)") and v > 0))


# --- what does agree free-running: stages [1] and [2], to the last bit but for the wavefront rms (extra to the eight) --------
# `wi` and `wfe` are the rms third output of `Telescope.wavefront()` (the rms after the tilt fit, a least-squares
# backslash over the rays), held to rounding as the telescope templates hold `wfe0`: one last bit (5.3e-23 on 3.09e-7), the
# operation inside it not isolated.  Every other name is exact, the telescope `ti` and the numbers that make the deck
# (`rh`, `pick`, `bias`) included.
BEFORE_SOLVE = ("D", "LAM", "P", "R", "tsp", "lay", "fno_int", "nb", "wfe", "clr", "ic", "pick", "i", "bias", "ti", "pm", "wi",
                "rh", "ib", "bias_seed")


def test_stages_1_and_2_equal_matlabs(run1, out1):
    py = C.norm_text(run1[0], out1)
    ref = C.norm_text(E.ref_text(SCRIPT), "")
    i, j = C.first_line_with(py, "[3] conics"), C.first_line_with(ref, "[3] conics")
    assert i == j and i > 15
    C.text_same(py[:i], ref[:j], "s1_telescope text up to stage [3]")
    with _held_in_harness():
        C.ws_same_subset(C.squeeze_like_loadmat(run1[1]), E.load_ws(SCRIPT), BEFORE_SOLVE, "s1_telescope ws before the solve",
                         rounding=("wi", "wfe"), here=out1)


# --- 4. the deck, 5. the report ---------------------------------------------------------------------------------------
def test_saved_deck_equals_matlabs(run2, out2):
    C.deck_same(os.path.join(out2, "s1_telescope.in"), os.path.join(E.ref_dir(SCRIPT), "s1_telescope.in"),
                "s1_telescope deck (replay)")


def _report(path):
    with open(path, "rb") as fh:
        return fh.read().decode("utf-8").split("\n")


def test_report_file_equals_matlabs(run2, out2):
    a = _report(os.path.join(out2, "s1_report.txt"))
    b = _report(os.path.join(E.ref_dir(SCRIPT), "s1_report.txt"))
    assert len(b) == 51 and b[-1] == ""                    # 50 lines, each ending in a line break
    C.text_same([x.rstrip() for x in a], [x.rstrip() for x in b], "s1_report.txt (replay)")


# --- 6. the saved file ------------------------------------------------------------------------------------------------
def _is_text_or_flag(v):
    """A text, a bool, or a list that holds one (not a number or an array of numbers)."""
    if isinstance(v, (str, bool, np.bool_)):
        return True
    if isinstance(v, np.ndarray):
        return v.dtype.kind in "bUSO"
    return isinstance(v, (list, tuple)) and any(_is_text_or_flag(x) for x in v)


def _saved_leaf(a, b, label):
    """A saved number: exact, but the two the design report makes by a wavefront fit (held to rounding as `ROUNDING`)."""
    s = d5_cases.spread()
    if not d5_cases.strict() and s is not None:    # another machine, the template in the table: rules 2 to 5 of machine_spread.py
        if d5_cases.is_path_record(label):
            return
        if isinstance(a, str) and isinstance(b, str) and a != b and label.rsplit(".", 1)[-1] == "text":
            d5_cases.masked_lines_equal(a.split("\n"), b.split("\n"), "s1_telescope saved " + label)      # printed text
            return
        if _is_text_or_flag(a) or _is_text_or_flag(b):         # a name, a list of names, a flag: as on a strict machine
            C._same_value(a, b, label)
            return
        handled, msg = held(a, b, label)
        assert not msg, msg
        if handled:
            return
        x, y = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
        lab = "s1_telescope saved " + label
        within, why, worse = d5_cases.spread_check(x, y, lab, float("inf") if d5_cases.measuring() else s)
        assert within, why
        d5_cases.measure(lab, x, y)
        assert not worse or d5_cases.measuring(), worse
        return
    if label in ("rpt.wfe_tilt", "rpt.wfe_pv_tilt"):               # strict machine, or another one without a rule of the table
        x, y = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
        assert x.shape == y.shape and np.all(np.abs(x - y) <= C.ATOL_ROUND + C.RTOL_ROUND * np.abs(y)), (label, a, b)
        return
    if not d5_cases.strict():                      # another machine, no rule of the table: the harness's rule for the engine's numbers
        d5_cases.near(a, b, label)
        return
    C._same_value(a, b, label)


def test_saved_json_holds_what_matlabs_mat_holds(run2, out2):
    jpath = os.path.join(out2, "s1_telescope.json")
    mpath = os.path.join(E.ref_dir(SCRIPT), "s1_telescope.mat")
    # the spec, as the telescope templates compare a saved spec: as read back (the class's own reader), and the file
    # itself (rx_path, the pupil and the apertures included)
    d5_cases.spec_equal_solved(Telescope.load_spec(jpath).spec, Telescope.load_spec(mpath).spec, [], [],
                               "s1_telescope saved spec")
    raw_py, raw_ref = specio.read_spec(jpath), specio.read_spec(mpath)
    near_paths = list(d5_cases.engine_paths(raw_py)) + list(d5_cases._ap_paths(raw_py, raw_ref))
    d5_cases.spec_equal_solved(raw_py, raw_ref, near_paths, [], "s1_telescope saved spec (raw)")
    # the other variables MATLAB saved
    with open(jpath, "r", encoding="utf-8") as fh:
        doc = json.load(fh)
    assert [k for k in doc if k not in ("format", "version", "spec")] == list(SAVED_ORDER)
    mat = E.scipy.io.loadmat(mpath, squeeze_me=True, struct_as_record=False, mat_dtype=True)
    assert sorted(k for k in mat if not k.startswith("__")) == sorted(("spec",) + SAVED)
    # The `.mat` holds the MATLAB `string` values of P (inst.type, inst.field_center, seg.variants, seg.variant, piston,
    # sim.engine), a class scipy cannot decode; they are read from `REF.ws.P`, where the recorder wrote them as char.
    refws = E.load_ws(SCRIPT)
    bad = []
    for name in SAVED:
        m_val = geometry._from_mat(mat[name])
        if name == "P":
            m_val = E.fill_opaque(m_val, geometry._from_mat(refws.P))
        try:
            E.same_saved(geometry._from_json(doc[name]), m_val, name, leaf=_saved_leaf)
        except AssertionError as e:
            bad.append(str(e))
    assert not bad, "%d saved variable(s) differ:\n%s" % (len(bad), "\n".join(bad))


# --- the same, free-running: every number at its bound ---------------------------------------------------------------------
# What differs free-running is one cause: the focal plane's fitted normal, one last bit, amplified by the conic solve at
# one field.  The bounds are those of `BOUNDS`.  The printed 'best-focus blur' number of the design report (3.59e-08 m
# against MATLAB's 3.58e-08, the number behind it `fa.spot_rms_m[0]`, bounded) is compared to one unit of its last digit
# (`E.within_last_digit`) and masked in the texts that hold it.
def _free_ws(run, out):
    ref = E.load_ws(SCRIPT)
    ws = C.squeeze_like_loadmat(run[1])
    blur_py = [x for x in ws["rpt"]["text"].split("\n") if "best-focus blur" in x]
    blur_ml = [x for x in ref.rpt.text.split("\n") if "best-focus blur" in x]
    E.within_last_digit(blur_py, blur_ml, "rpt.text blur line")
    ws["rpt"] = dict(ws["rpt"], text=E.mask_blur(ws["rpt"]["text"]))
    ref.rpt.text = E.mask_blur(ref.rpt.text)
    return ws, ref, [n for n in ref._fieldnames if n not in SKIP]


def _mask(lines):
    return [re.sub(r"best-focus blur \S+ m", "best-focus blur # m", x) for x in lines]


def _blur(lines):
    return [x for x in lines if "best-focus blur" in x]


def test_free_running_text_equals_matlabs(run1, out1):
    py, ref = _text_lines(run1[0], out1)
    assert len(_blur(py)) == 1
    C.text_same(_mask(py), _mask(ref), "s1_telescope text (free-running)")      # every other printed line
    E.within_last_digit(_blur(py), _blur(ref), "s1_telescope text (free-running)")
    _file_lines(run1[0], out1)
    C.warnings_same(run1[3], E.ref_text(SCRIPT), "s1_telescope warnings (free-running)")


def test_free_running_variables_at_their_bounds(run1, out1):
    ws, ref, names = _free_ws(run1, out1)
    E.Bounded(BOUNDS, SKIP_FREE, held, PRINTED).ws(ws, ref, names, out1)


def test_free_running_deck_at_its_bounds(run1, out1):
    E.Bounded(BOUNDS, SKIP_FREE, held).deck(os.path.join(out1, "s1_telescope.in"), os.path.join(E.ref_dir(SCRIPT), "s1_telescope.in"))


def test_free_running_report_file_equals_matlabs(run1, out1):
    a = [x.rstrip() for x in _report(os.path.join(out1, "s1_report.txt"))]
    b = [x.rstrip() for x in _report(os.path.join(E.ref_dir(SCRIPT), "s1_report.txt"))]
    assert len(a) == len(b) == 51
    C.text_same(_mask(a), _mask(b), "s1_report.txt (free-running)")
    E.within_last_digit(_blur(a), _blur(b), "s1_report.txt (free-running)")


def test_free_running_saved_json_at_its_bounds(run1, out1):
    errs = E.Bounded(BOUNDS, SKIP_FREE, held).saved(os.path.join(out1, "s1_telescope.json"),
                                              os.path.join(E.ref_dir(SCRIPT), "s1_telescope.mat"), E.load_ws(SCRIPT),
                                              SAVED, SAVED_ORDER)
    assert not errs, "%d difference(s):\n%s" % (len(errs), "\n".join(errs[:40]))


# --- the record of stage 1 as the input of stage 2 ------------------------------------------------------------------------
def test_the_s1_record_json_has_the_layout_of_this_runs_json(run2, out2, tmp_path):
    """`e2e_common.write_s1_record_json` (MATLAB's `s1_telescope.mat` written as stage 1's JSON, the input of the stage-2 test)
    has the keys, their order, the nesting and the shapes of the `s1_telescope.json` this file's stage-1 run wrote."""
    p = E.write_s1_record_json(str(tmp_path / "s1_telescope.json"))
    assert E.layout_differences(p, os.path.join(out2, "s1_telescope.json")) == []


# --- 7. the script's own behavior ------------------------------------------------------------------------------------
def test_unknown_override_and_nonempty_out(tmp_path):
    code = ("import importlib.util, sys\n"
            "s = importlib.util.spec_from_file_location('t', sys.argv[1]); m = importlib.util.module_from_spec(s)\n"
            "s.loader.exec_module(m)\n"
            "try:\n    m.main(sys.argv[2], NO_SUCH_PARAMETER=1)\nexcept TypeError as e:\n    print('TypeError', e)\n"
            "else:\n    print('NO ERROR')\n")
    r = subprocess.run([sys.executable, "-B", "-c", code, PATH, str(tmp_path / "x")], capture_output=True, text=True)
    assert r.stdout.startswith("TypeError") and "NO_SUCH_PARAMETER" in r.stdout, r.stdout + r.stderr
    assert not os.path.exists(tmp_path / "x") or not os.listdir(tmp_path / "x")      # refused before any work
    full = tmp_path / "full"
    full.mkdir()
    (full / "keep.txt").write_text("x")
    r = subprocess.run([sys.executable, "-B", PATH, "--out", str(full)], capture_output=True, text=True)
    assert r.returncode == 2 and r.stderr.strip() != "" and len(r.stderr.strip().splitlines()) == 1, r.stderr
    assert sorted(os.listdir(full)) == ["keep.txt"]
    r = subprocess.run([sys.executable, "-B", PATH], capture_output=True, text=True)       # --out is required
    assert r.returncode == 2


# --- 8. the figures ---------------------------------------------------------------------------------------------------
def test_figures_are_drawn(tmp_path):
    # not compared with MATLAB: a second run, with figures
    out = str(tmp_path / "fig")
    text, ws, _sec, _w = C.run_template(PATH, out, True)
    assert E.figures_exist(SCRIPT, out) == ["s1_fpmap.png", "s1_views.png", "s1_wfe_field.png"]      # all three, not empty
    assert "skipped (" not in text, text
    assert FIG_FIRST in text and FIG_LAST in text
    for f in ("s1_telescope.in", "s1_telescope.json", "s1_report.txt"):
        p = os.path.join(out, f)
        assert os.path.isfile(p) and os.path.getsize(p) > 0, f
    assert not [k for k in ("fv", "f1", "fg", "cb") if k in ws]           # the handles are no part of ws
