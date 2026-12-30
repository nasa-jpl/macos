"""`pymacos.design.runners.run_budget` and the functions of `runners/budget.py` against MATLAB's small record of the library's
seven-hexagon error-budget example (`ref/chain/budget/`: a rigid-body harvest of eleven bodies at engine model size 128 on a
32-point ray grid, 2,785 rows by 66 columns, then `run_budget` with wavefront control of the primary segments and the
secondary; `ref/chain/budget/README.md` says what each file holds).

What is compared, stage by stage, always on MATLAB's own harvest (`ref_harvest.mat`) as the input: the group table of the
example (`budget_spec_e5hex1.m` ported below as test data) against `ref_spec.mat` (the groups, the columns selected, the resolved
covariance models); `assemble` against `ref_model.mat` (the Jacobian after the unit and piston steps, the Gram, what is kept);
`cov_budget` against `ref_cov.mat` (per group, per noise row, the totals before and after control); `project_control` against
`ref_control.mat`; `to_coef` and `rollup` against `ref_outputs.mat`; the csv text and the report text of `run_budget` against
the example's own files; a metrology leg (`ref_met.mat`, a leg the record's saver adds: `met_leg_` in `budget_ref_save_all.m`).
The Monte Carlo is held to the covariance budget by the library's own tolerances (`app/mmacos/tests/tRunBudget.m:132-146`), and
to MATLAB's Monte Carlo within sampling noise (numpy's draws are not MATLAB's `rng(1)`).  The route a user takes
(`run_sensitivities` on the record's deck, then `run_budget` on that harvest: the example of the runners' README) is the only
test that runs the engine; the first comparison of the session makes `d5_cases.strict()` ask a child process whether this
machine's engine is MATLAB's to the last bit (it starts the engine once there).

Bounds.  A number goes through `d5_cases.measure` and is held to `tol(strict, other)`.  On the machine that made the record
(`d5_cases.strict()` true) the strict bound is ten times the largest difference measured there, one digit up (the measured value is
in the comment of `STRICT`), and 0 where the numbers are EQUAL; never looser than the limit the code's own earlier check held for
the same quantity, except where said beside the bound (then both numbers are there).  Off a strict machine there is no
measurement yet: a number that no engine run makes and that is EQUAL here (the Jacobian, the masks, the models of the groups, every
text) has the bound 0 on every machine; a number made by a product, a pinv or a solve (the Gram, the controller, the budget) has a
hundred times its strict bound there, NOT measured, because numpy's linear algebra (the BLAS and the singular value decomposition
behind `pinv`) differs between machines in the last bits and the record's MATLAB used another one; a number the engine makes (the
route) has 1e-5 where its strict bound is 0.  `PYDESIGN_MEASURE=FILE.csv` measures them on another machine: no number then fails
for its size (structure, names, masks, counts and the equal text still do).

How a number is held.  `own`: each element relative to its OWN value in MATLAB's record (a zero of MATLAB's must be matched
exactly).  `big`: relative to the largest number of its kind in MATLAB's array (or to a stated scale): used for the numbers that
are zero but for rounding, the post-control values of the groups the controller actuates (their residual after `pinv` is round-off,
1e-9 of the pre-control value, and MATLAB's and numpy's differ by whole factors there: judged by ROLE, never by value) and the
matrices.  The Gram is held per entry to `sqrt(G_ii G_jj)`, as an entry that cancels has no scale of its own.  The WFS sensing row
is `trace(Gu pinv(Gu))/nw`, a trace of a nearly singular product: it has its own labels.

Not compared with MATLAB: MATLAB's Monte Carlo columns cell by cell (statistical tests below), the hand tests (made up inputs, so
called), the input forms (Python against Python: named so)."""
import copy
import csv
import io
import json
import math
import os
import re
import shutil
import warnings
from types import SimpleNamespace as NS

import numpy as np
import pytest
import scipy.io

import d5_cases
from d5_cases import measure, measuring
from test_d2a_common import passes, tol
from where import REF
from pymacos.design.runners import budget as B
from pymacos.design.runners import run_budget

# the hand tests and the example's tables leave some columns to no group on purpose: that warning is tested where it is the point
pytestmark = pytest.mark.filterwarnings("ignore:.*claimed by no group:UserWarning")

CHAIN = os.path.join(REF, "chain")
BUD = os.path.join(CHAIN, "budget")
NAN = float("nan")

# --------------------------------------------------------------------------------------------------- the bounds
# STRICT: ten times the largest difference measured on the Linux machine of the record, one digit up, in the form of the
# label (own: relative to each element's own value; big: relative to the largest number of the kind; gram: per entry to
# sqrt(G_ii G_jj); units: units of the last printed digit); 0 where EQUAL.  The measured value is beside each.
# The earlier check of the code (1e-9 per entry of the budget, 1e-12 for the Jacobian, nw * eps for the Gram, 1e-8 for the totals,
# 1e-5 for the sensing row and the trace it is made of, 1e-6 of the pre-control value for the nulls) is not exceeded except where
# said beside the bound: the sensing row, its trace and the totals (this record has 2,785 rows where that check's had 51,225,
# so the sensing row carries a larger share of the variance); the nulls are held here relative to the largest post-control
# number of their kind, not to the pre-control value.
STRICT = {
    "big.coef.null": 5e-08,  # 4.53e-09
    "big.coef2.null": 5e-08,  # 4.53e-09
    "big.control.Gp": 2e-11,  # 1.21e-12
    "big.control.Gu": 3e-14,  # 2.46e-15
    "big.control.T": 9e-10,  # 8.9e-11
    "big.cov.alpha_null": 8e-07,  # 7.38e-08
    "big.cov.var_null": 5e-13,  # 4.96e-14
    "big.cov.wfe_null": 5e-07,  # 4.61e-08
    "big.csv.null": 3e-09,  # 2.01e-10
    "big.met.H": 0.0,  # 0 (EQUAL)
    "big.met.K": 3e-15,  # 2.88e-16
    "big.met.Q": 2e-09,  # 1.62e-10
    "big.met.R": 0.0,  # 0 (EQUAL)
    "big.met.X": 0.0,  # 0 (EQUAL)
    "big.met.post": 3e-15,  # 2.41e-16
    "big.report.null": 3e-09,  # 2.83e-10
    "big.table.Post_WFC_nm_null": 3e-09,  # 2.01e-10
    "big.table.Total_nm_null": 3e-09,  # 2.01e-10
    "big.table2.Post_WFC_nm_null": 3e-09,  # 2.01e-10
    "big.table2.Total_nm_null": 2e-10,  # 1.13e-11
    "col.model.J": 0.0,  # 0 (EQUAL)
    "col.route.J": 0.0,  # 0 (EQUAL), on the rows both have (matched by pixel), the columns with an effect
    "colnull.route.J": 0.0,  # 0 (EQUAL): the columns that are zero but for rounding, relative to the largest element of the Jacobian
    "gram.model.G": 4e-14,  # 3.1e-15
    "own.coef.lines": 4e-11,  # 3.41e-12
    "own.coef.meta.cbm": 0.0,  # 0 (EQUAL)
    "own.coef.total": 2e-06,  # 1.37e-07
    "own.coef.total_post_met": 0.0,  # 0 (EQUAL)
    "own.coef.total_post_wfc": 2e-06,  # 1.37e-07
    "own.coef.total_pre_met": 0.0,  # 0 (EQUAL)
    "own.coef.total_pre_wfc": 3e-15,  # 2.22e-16
    "own.coef.wfs": 6e-05,  # 5.92e-06
    "own.coef2.lines": 5e-11,  # 4.33e-12
    "own.coef2.meta.cbm": 0.0,  # 0 (EQUAL)
    "own.coef2.total": 5e-09,  # 4.4e-10
    "own.coef2.total_post_met": 0.0,  # 0 (EQUAL)
    "own.coef2.total_post_wfc": 2e-06,  # 1.37e-07
    "own.coef2.total_pre_met": 3e-15,  # 2.22e-16
    "own.coef2.total_pre_wfc": 3e-15,  # 2.22e-16
    "own.coef2.wfs": 6e-05,  # 5.92e-06
    "own.control.trace": 0.0002,  # 1.18e-05; the earlier check held 1e-5: 1.2e-5 measured (both traces scatter around the rank 48 by eps * cond(Gu), cond 4e12)
    "own.cov.alpha": 4e-11,  # 3.41e-12
    "own.cov.alpha_pre": 7e-15,  # 6.66e-16
    "own.cov.extra.alpha": 5e-15,  # 4.44e-16
    "own.cov.extra.per_eng": 0.0,  # 0 (EQUAL)
    "own.cov.extra.sigma": 0.0,  # 0 (EQUAL)
    "own.cov.extra.sigma_eng": 0.0,  # 0 (EQUAL)
    "own.cov.extra.var": 9e-15,  # 8.88e-16
    "own.cov.extra.wfe": 5e-15,  # 4.44e-16
    "own.cov.extra.wfs.alpha": 6e-05,  # 5.92e-06; the sensing row is the SAME arithmetic as MATLAB's, trace(Gu pinv(Gu))/nw, on a matrix of condition 4e12: its rounding scatter is eps * cond(Gu) = 2.2e-16 * 4e12 = 9e-4 absolute on the rank 48, 2e-5 relative, so 6e-6 is rounding, not a different formula
    "own.cov.extra.wfs.var": 0.0002,  # 1.18e-05; the earlier check held the sensing row at 1e-5: 1.2e-5 measured (the square of the same rounding)
    "own.cov.extra.wfs.wfe": 6e-05,  # 5.92e-06
    "own.cov.per_eng": 0.0,  # 0 (EQUAL)
    "own.cov.sigma": 0.0,  # 0 (EQUAL)
    "own.cov.sigma_eng": 0.0,  # 0 (EQUAL)
    "own.cov.total": 2e-06,  # 1.37e-07; ten times is looser than the 1e-8 the earlier check held: the sensing row (alpha^2 = 48/2785, 2.3 % of the variance here, 1.3e-3 in the 51,225-row run of that check) differs by 5.9e-6, and 2.3 % of that is 1.4e-7
    "own.cov.total_nm": 2e-06,  # 1.37e-07
    "own.cov.total_pre": 3e-15,  # 2.22e-16
    "own.cov.var": 7e-11,  # 6.82e-12
    "own.cov.var_pre": 2e-14,  # 1.55e-15
    "own.cov.wfe": 4e-11,  # 3.41e-12
    "own.cov.wfe_pre": 9e-15,  # 8.88e-16
    "own.csv.lines": 2e-06,  # 1.37e-07
    "own.csv.wfs": 6e-05,  # 5.92e-06
    "own.met.alpha_met": 3e-15,  # 2.22e-16
    "own.met.alpha_met_post": 5e-11,  # 4.33e-12
    "own.met.extra.alpha": 3e-11,  # 2.11e-12
    "own.met.extra.per_eng": 0.0,  # 0 (EQUAL)
    "own.met.extra.sigma": 0.0,  # 0 (EQUAL)
    "own.met.extra.sigma_eng": 0.0,  # 0 (EQUAL)
    "own.met.extra.var": 5e-11,  # 4.23e-12
    "own.met.extra.wfe": 3e-11,  # 2.11e-12
    "own.met.per_eng": 0.0,  # 0 (EQUAL)
    "own.met.sigma": 0.0,  # 0 (EQUAL)
    "own.met.sigma_eng": 0.0,  # 0 (EQUAL)
    "own.met.stage1.total": 2e-06,  # 1.37e-07
    "own.met.total_all": 5e-09,  # 4.4e-10
    "own.met.total_post": 3e-15,  # 2.22e-16
    "own.met.total_pre": 3e-15,  # 2.22e-16
    "own.met.var_post": 9e-11,  # 8.66e-12
    "own.met.var_pre": 5e-15,  # 4.44e-16
    "own.met.wfe_post": 5e-11,  # 4.33e-12
    "own.met.wfe_pre": 5e-15,  # 4.44e-16
    "own.model.cbm": 0.0,  # 0 (EQUAL)
    "own.model.w0": 0.0,  # 0 (EQUAL)
    "route.rows_only": 0.0,  # 0: the harvest and the record have the same rows (2,785) on the machine of the record
    "own.route.coef_total": 2e-06,  # 1.37e-07
    "own.route.extra.wfe": 6e-05,  # 5.92e-06
    "own.route.total": 2e-06,  # 1.37e-07
    "own.route.total_pre": 3e-15,  # 2.22e-16
    "big.route.w0": 0.0,  # 0 (EQUAL)
    "own.route.wfe": 4e-11,  # 3.41e-12
    "own.route.wfe_pre": 9e-15,  # 8.88e-16
    "own.spec.act.cm.per_eng": 0.0,  # 0 (EQUAL)
    "own.spec.act.cm.sigma_eng": 0.0,  # 0 (EQUAL)
    "own.spec.act.cm.sigma_native": 0.0,  # 0 (EQUAL)
    "own.spec.act.cm.var": 0.0,  # 0 (EQUAL)
    "own.spec.act.sigma": 0.0,  # 0 (EQUAL)
    "own.spec.cm.per_eng": 0.0,  # 0 (EQUAL)
    "own.spec.cm.sigma_eng": 0.0,  # 0 (EQUAL)
    "own.spec.cm.sigma_native": 0.0,  # 0 (EQUAL)
    "own.spec.cm.var": 0.0,  # 0 (EQUAL)
    "own.spec.table.Max": 0.0,  # 0 (EQUAL)
    "own.spec.table.Min": 0.0,  # 0 (EQUAL)
    "own.spec.table.Sigma": 0.0,  # 0 (EQUAL)
    "own.spec.wfs.per_eng": 0.0,  # 0 (EQUAL)
    "own.spec.wfs.sigma": 0.0,  # 0 (EQUAL)
    "own.spec.wfs.sigma_eng": 0.0,  # 0 (EQUAL)
    "own.table.Drift_Sigma": 0.0,  # 0 (EQUAL)
    "own.table.Post_MET_nm": 0.0,  # 0 (EQUAL)
    "own.table.Post_WFC_nm": 6e-05,  # 5.92e-06
    "own.table.Pre_MET_nm": 0.0,  # 0 (EQUAL)
    "own.table.Pre_WFC_nm": 9e-15,  # 8.88e-16
    "own.table.Sigma": 0.0,  # 0 (EQUAL)
    "own.table.Total_nm": 6e-05,  # 5.92e-06
    "own.table2.Drift_Sigma": 0.0,  # 0 (EQUAL)
    "own.table2.Post_MET_nm": 5e-11,  # 4.33e-12
    "own.table2.Post_WFC_nm": 6e-05,  # 5.92e-06
    "own.table2.Pre_MET_nm": 5e-15,  # 4.44e-16
    "own.table2.Pre_WFC_nm": 9e-15,  # 8.88e-16
    "own.table2.Sigma": 0.0,  # 0 (EQUAL)
    "own.table2.Total_nm": 6e-05,  # 5.92e-06
    "report.units": 0.0,  # 0 (EQUAL)
}
# Off a strict machine: ten times the worst difference of one Apple-silicon Mac (2026-12-29), one digit up, never below the strict bound;
# the Mac's value beside each.  A label that is not listed has a hundred times its strict bound (1e-5 where that is 0 and the engine
# makes the number), NOT measured.
OTHER = {
    "big.coef.null": 2e-06,  # 1.11e-07 (one Apple-silicon Mac, 2026-12-29)
    "big.coef2.null": 2e-06,  # 1.11e-07 (one Apple-silicon Mac, 2026-12-29)
    "big.control.Gp": 4e-11,  # 3.41e-12 (one Apple-silicon Mac, 2026-12-29)
    "big.control.Gu": 4e-13,  # 3.22e-14 (one Apple-silicon Mac, 2026-12-29)
    "big.control.T": 2e-09,  # 1.78e-10 (one Apple-silicon Mac, 2026-12-29)
    "big.cov.alpha_null": 2e-05,  # 1.81e-06 (one Apple-silicon Mac, 2026-12-29)
    "big.cov.var_null": 7e-11,  # 6.69e-12 (one Apple-silicon Mac, 2026-12-29)
    "big.cov.wfe_null": 3e-05,  # 2.09e-06 (one Apple-silicon Mac, 2026-12-29)
    "big.csv.null": 1e-07,  # 9.09e-09 (one Apple-silicon Mac, 2026-12-29)
    "big.met.H": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "big.met.K": 3e-15,  # 2.3e-16 (one Apple-silicon Mac, 2026-12-29)
    "big.met.Q": 3e-09,  # 2.82e-10 (one Apple-silicon Mac, 2026-12-29)
    "big.met.R": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "big.met.X": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "big.met.post": 4e-15,  # 3.67e-16 (one Apple-silicon Mac, 2026-12-29)
    "big.report.null": 2e-07,  # 1.28e-08 (one Apple-silicon Mac, 2026-12-29)
    "big.table.Post_WFC_nm_null": 1e-07,  # 9.09e-09 (one Apple-silicon Mac, 2026-12-29)
    "big.table.Total_nm_null": 1e-07,  # 9.09e-09 (one Apple-silicon Mac, 2026-12-29)
    "col.model.J": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "gram.model.G": 9e-13,  # 8.03e-14 (one Apple-silicon Mac, 2026-12-29)
    "own.coef.lines": 4e-11,  # 3.6e-12 (one Apple-silicon Mac, 2026-12-29)
    "own.coef.meta.cbm": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.coef.total": 2e-06,  # 1.18e-07 (one Apple-silicon Mac, 2026-12-29)
    "own.coef.total_post_met": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.coef.total_post_wfc": 2e-06,  # 1.18e-07 (one Apple-silicon Mac, 2026-12-29)
    "own.coef.total_pre_met": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.coef.total_pre_wfc": 7e-15,  # 6.66e-16 (one Apple-silicon Mac, 2026-12-29)
    "own.coef.wfs": 6e-05,  # 5.09e-06 (one Apple-silicon Mac, 2026-12-29)
    "own.coef2.lines": 7e-10,  # 6.98e-11 (one Apple-silicon Mac, 2026-12-29)
    "own.coef2.meta.cbm": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.coef2.total": 5e-09,  # 3.78e-10 (one Apple-silicon Mac, 2026-12-29)
    "own.coef2.total_post_met": 9e-15,  # 8.88e-16 (one Apple-silicon Mac, 2026-12-29)
    "own.coef2.total_post_wfc": 2e-06,  # 1.18e-07 (one Apple-silicon Mac, 2026-12-29)
    "own.coef2.total_pre_met": 7e-15,  # 6.66e-16 (one Apple-silicon Mac, 2026-12-29)
    "own.coef2.total_pre_wfc": 7e-15,  # 6.66e-16 (one Apple-silicon Mac, 2026-12-29)
    "own.coef2.wfs": 6e-05,  # 5.09e-06 (one Apple-silicon Mac, 2026-12-29)
    "own.control.trace": 0.0002,  # 1.02e-05 (one Apple-silicon Mac, 2026-12-29)
    "own.cov.alpha": 4e-11,  # 3.6e-12 (one Apple-silicon Mac, 2026-12-29)
    "own.cov.alpha_pre": 2e-13,  # 1.24e-14 (one Apple-silicon Mac, 2026-12-29)
    "own.cov.extra.alpha": 5e-14,  # 4.88e-15 (one Apple-silicon Mac, 2026-12-29)
    "own.cov.extra.per_eng": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.cov.extra.sigma": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.cov.extra.sigma_eng": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.cov.extra.var": 1e-13,  # 9.55e-15 (one Apple-silicon Mac, 2026-12-29)
    "own.cov.extra.wfe": 5e-14,  # 4.66e-15 (one Apple-silicon Mac, 2026-12-29)
    "own.cov.extra.wfs.alpha": 6e-05,  # 5.09e-06 (one Apple-silicon Mac, 2026-12-29)
    "own.cov.extra.wfs.var": 0.0002,  # 1.02e-05 (one Apple-silicon Mac, 2026-12-29)
    "own.cov.extra.wfs.wfe": 6e-05,  # 5.09e-06 (one Apple-silicon Mac, 2026-12-29)
    "own.cov.per_eng": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.cov.sigma": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.cov.sigma_eng": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.cov.total": 2e-06,  # 1.18e-07 (one Apple-silicon Mac, 2026-12-29)
    "own.cov.total_nm": 2e-06,  # 1.18e-07 (one Apple-silicon Mac, 2026-12-29)
    "own.cov.total_pre": 9e-15,  # 8.88e-16 (one Apple-silicon Mac, 2026-12-29)
    "own.cov.var": 8e-11,  # 7.2e-12 (one Apple-silicon Mac, 2026-12-29)
    "own.cov.var_pre": 3e-13,  # 2.46e-14 (one Apple-silicon Mac, 2026-12-29)
    "own.cov.wfe": 4e-11,  # 3.6e-12 (one Apple-silicon Mac, 2026-12-29)
    "own.cov.wfe_pre": 2e-13,  # 1.23e-14 (one Apple-silicon Mac, 2026-12-29)
    "own.csv.lines": 2e-06,  # 1.18e-07 (one Apple-silicon Mac, 2026-12-29)
    "own.csv.wfs": 6e-05,  # 5.09e-06 (one Apple-silicon Mac, 2026-12-29)
    "own.met.alpha_met": 3e-14,  # 2.44e-15 (one Apple-silicon Mac, 2026-12-29)
    "own.met.alpha_met_post": 7e-10,  # 6.98e-11 (one Apple-silicon Mac, 2026-12-29)
    "own.met.extra.alpha": 5e-11,  # 4.66e-12 (one Apple-silicon Mac, 2026-12-29)
    "own.met.extra.per_eng": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.met.extra.sigma": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.met.extra.sigma_eng": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.met.extra.var": 1e-10,  # 9.32e-12 (one Apple-silicon Mac, 2026-12-29)
    "own.met.extra.wfe": 5e-11,  # 4.66e-12 (one Apple-silicon Mac, 2026-12-29)
    "own.met.per_eng": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.met.sigma": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.met.sigma_eng": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.met.stage1.total": 2e-06,  # 1.18e-07 (one Apple-silicon Mac, 2026-12-29)
    "own.met.total_all": 5e-09,  # 3.78e-10 (one Apple-silicon Mac, 2026-12-29)
    "own.met.total_post": 9e-15,  # 8.88e-16 (one Apple-silicon Mac, 2026-12-29)
    "own.met.total_pre": 9e-15,  # 8.88e-16 (one Apple-silicon Mac, 2026-12-29)
    "own.met.var_post": 2e-09,  # 1.4e-10 (one Apple-silicon Mac, 2026-12-29)
    "own.met.var_pre": 5e-14,  # 4.88e-15 (one Apple-silicon Mac, 2026-12-29)
    "own.met.wfe_post": 7e-10,  # 6.98e-11 (one Apple-silicon Mac, 2026-12-29)
    "own.met.wfe_pre": 3e-14,  # 2.44e-15 (one Apple-silicon Mac, 2026-12-29)
    "own.model.cbm": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.model.w0": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    # the route: the Mac's harvest has the record's 2,785 rows; the Jacobian, `w0` and the totals as measured there
    "col.route.J": 8e-01,  # 7.8e-2 on one Apple-silicon Mac, 2026-12-29: WEAK. Each column is held to its OWN norm, and a
    #   weak column (a degree of freedom with little effect) carries the finite difference's rounding, 2.5e-6 of the
    #   Jacobian's largest element there, as a large part of itself.  The totals and the groups hold the Jacobian tightly.
    "colnull.route.J": 1e-05,  # 9.7e-7 of the largest element on one Apple-silicon Mac, 2026-12-29
    "big.route.w0": 2e-05,  # 1.27e-06 (one Apple-silicon Mac, 2026-12-29)
    "route.rows_only": 0.0,  # 0 on the Mac too (2026-12-29): its harvest has the record's rows
    "own.route.coef_total": 9e-06,  # 8.17e-07 (one Apple-silicon Mac, 2026-12-29)
    "own.route.extra.wfe": 0.0004,  # 3.84e-05 (one Apple-silicon Mac, 2026-12-29)
    "own.route.total": 9e-06,  # 8.17e-07 (one Apple-silicon Mac, 2026-12-29)
    "own.route.total_pre": 3e-09,  # 2.21e-10 (one Apple-silicon Mac, 2026-12-29)
    "own.route.wfe": 0.6,  # 0.0509 (one Apple-silicon Mac, 2026-12-29)
    "own.route.wfe_pre": 0.02,  # 0.00134 (one Apple-silicon Mac, 2026-12-29)
    "own.spec.act.cm.per_eng": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.spec.act.cm.sigma_eng": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.spec.act.cm.sigma_native": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.spec.act.cm.var": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.spec.act.sigma": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.spec.cm.per_eng": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.spec.cm.sigma_eng": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.spec.cm.sigma_native": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.spec.cm.var": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.spec.table.Max": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.spec.table.Min": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.spec.table.Sigma": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.spec.wfs.per_eng": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.spec.wfs.sigma": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.spec.wfs.sigma_eng": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.table.Drift_Sigma": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.table.Post_MET_nm": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.table.Post_WFC_nm": 6e-05,  # 5.09e-06 (one Apple-silicon Mac, 2026-12-29)
    "own.table.Pre_MET_nm": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.table.Pre_WFC_nm": 2e-13,  # 1.23e-14 (one Apple-silicon Mac, 2026-12-29)
    "own.table.Sigma": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
    "own.table.Total_nm": 6e-05,  # 5.09e-06 (one Apple-silicon Mac, 2026-12-29)
    "report.units": 0.0,  # 0 (EQUAL) (one Apple-silicon Mac, 2026-12-29)
}
OFF_STRICT_ZERO = 1e-5      # NOT measured: the engine makes the number (the route) and the strict bound is 0
OFF_STRICT_FACTOR = 100     # NOT measured: a number of linear algebra


def _bound(label, scale=1.0):
    s = STRICT.get(label)
    if s is None:
        assert measuring(), "no strict bound for %s: run once with PYDESIGN_MEASURE=FILE.csv and set it" % label
        s = 1.0                                            # the measuring run of the file that sets the bounds
    if label in OTHER:
        o = OTHER[label]
    elif s == 0.0:
        o = OFF_STRICT_ZERO if label.startswith("route.") else 0.0
    else:
        o = OFF_STRICT_FACTOR * s
    return tol(s * scale, max(o, s) * scale)


def _finite_pair(label, py, ml_):
    py, ml_ = np.atleast_1d(np.asarray(py, float)), np.atleast_1d(np.asarray(ml_, float))
    assert py.shape == ml_.shape, (label, py.shape, ml_.shape)
    assert np.array_equal(np.isnan(py), np.isnan(ml_)), (label, "NaN places differ")
    return py, ml_


ZERO_ROWS = 2e-6      # off strict: the size of a number that is 0 in MATLAB's record, as a fraction of the array's largest value
#                       (measured 1.5e-11 of about 1e-4 on one Apple-silicon Mac, 2026-12-29; ten times, one digit up)


def _zero_rows(label, py, ml_):
    """The elements that are exactly 0 in MATLAB's record (the wavefront of the ray on the chief ray's own path): held EXACTLY on a
    strict machine; on another machine rounding (1.5e-11 of the deck's unit on one Apple-silicon Mac, 2026-12-29), so their size is
    measured under `zero.<label>` as a fraction of the array's largest value and held at ZERO_ROWS; never by size in measuring mode."""
    k = np.isfinite(ml_) & (ml_ != 0)
    z = np.isfinite(ml_) & (ml_ == 0)
    if d5_cases.strict() or not z.any():
        assert np.array_equal(py[z], ml_[z]), (label, "a zero of MATLAB's is not matched")
        return
    zmax = float(np.max(np.abs(py[z]))) / max(float(np.max(np.abs(ml_[k]))) if k.any() else 1.0, 1e-300)
    measure("zero." + label, np.array([zmax]), np.zeros(1))
    assert passes(zmax, ZERO_ROWS), (label, "a zero of MATLAB's is not small here", zmax)


def _own_d(label, py, ml_):
    py, ml_ = _finite_pair(label, py, ml_)
    k = np.isfinite(ml_) & (ml_ != 0)
    _zero_rows(label, py, ml_)
    ratio = py[k] / ml_[k]
    measure("own." + label, ratio, np.ones_like(ratio))
    return (float(np.abs(ratio - 1.0).max()) if k.any() else 0.0), _bound("own." + label)


def own(label, py, ml_):
    """`py` against MATLAB's `ml_`, each element relative to its OWN value, within the bound of `own.<label>`."""
    d, b = _own_d(label, py, ml_)
    assert passes(d, b), (label, d, b)
    return d


def _big_d(label, py, ml_, scale=None):
    py, ml_ = _finite_pair(label, py, ml_)
    k = np.isfinite(ml_)
    d = float(np.max(np.abs(py[k] - ml_[k]))) if k.any() else 0.0
    mx = float(np.max(np.abs(ml_[k]))) if k.any() else 0.0
    sc = mx if scale is None else float(scale)
    if scale is None:
        measure("big." + label, py, ml_)
    else:                                                  # the scale is a number of the kind that is not in the array
        measure("big." + label, np.append(py[k], sc), np.append(ml_[k], sc))
    return d, _bound("big." + label, sc)


def big(label, py, ml_, scale=None):
    """The difference relative to the largest finite element of MATLAB's array (or to `scale`)."""
    d, b = _big_d(label, py, ml_, scale)
    assert passes(d, b), (label, d, b)
    return d


def gram(label, py, ml_):
    """A Gram matrix: each entry's difference relative to sqrt(G_ii G_jj) of MATLAB's (an entry that cancels has no scale of its own)."""
    py, ml_ = _finite_pair(label, py, ml_)
    dg = np.sqrt(np.outer(np.diag(ml_), np.diag(ml_)))
    dg = np.where(dg == 0, 1.0, dg)
    rel = np.abs(py - ml_) / dg
    measure("gram." + label, rel, np.zeros_like(rel))
    d = float(rel.max())
    b = _bound("gram." + label)
    assert passes(d, b), (label, d, b)
    return d


def colrel(label, py, ml_):
    """A Jacobian: each column's difference in norm relative to the column's norm (a column that is zero in MATLAB's, an
    insensitive degree of freedom, relative to 1e-12 of the largest column norm), over the finite rows."""
    py, ml_ = _finite_pair(label, py, ml_)
    f = np.isfinite(ml_).all(axis=1)
    nm = np.linalg.norm(ml_[f], axis=0)
    den = np.maximum(nm, 1e-12 * nm.max())
    rel = np.linalg.norm(py[f] - ml_[f], axis=0) / den
    measure("col." + label, rel, np.zeros_like(rel))
    d = float(rel.max())
    b = _bound("col." + label)
    assert passes(d, b), (label, d, b)
    return d


def colrel2(label, py, ml_, tiny=1e-6):
    """A Jacobian in two kinds of column.  A column whose norm is below `tiny` of the largest column's norm is zero but for
    rounding (a degree of freedom with no first-order effect: the record's Elt 10 Tx and Rz are exactly 0 and Elt 10 Ty is 1.8e-7 of
    the largest, the next column 7e-6): held relative to the largest element of the whole Jacobian (label `colnull.<label>`).  Every
    other column relative to its own norm (label `col.<label>`).  Both over the finite rows."""
    py, ml_ = _finite_pair(label, py, ml_)
    f = np.isfinite(ml_).all(axis=1)
    nm = np.linalg.norm(ml_[f], axis=0)
    null = nm < tiny * nm.max()
    rel = np.linalg.norm(py[f][:, ~null] - ml_[f][:, ~null], axis=0) / nm[~null]
    measure("col." + label, rel, np.zeros_like(rel))
    d = float(rel.max())
    assert passes(d, _bound("col." + label)), (label, d)
    scale = float(np.abs(ml_[f]).max())
    dn = np.abs(py[f][:, null] - ml_[f][:, null])
    measure("colnull." + label, np.append(dn.ravel(), scale), np.append(np.zeros(dn.size), scale))
    dn = float(dn.max()) / scale if dn.size else 0.0
    assert passes(dn, _bound("colnull." + label, 1.0)), (label, dn)
    return d, dn


def held(label, d, scale=1.0):
    """A number a check holds that no record holds (a statistic, a difference of the code from itself): recorded by `measure` as a
    difference from 0, held to the bound of `held.<label>`."""
    measure("held." + label, np.array([float(d)]), np.zeros(1))
    b = _bound("held." + label, scale)
    assert passes(d, b), (label, d, b)
    return d


def same_text(a, b, what=""):
    assert list(a) == list(b), (what, a, b)


# ------------------------------------------------------------------------------------------------ the example's table
def e5hex1_spec():
    """The example's group table, its actuator noise and its sensing noise: a port of
    `app/mmacos/templates/50_sensitivities/e5hex1_budget/budget_spec_e5hex1.m:34-68`.  Columns: Name Elements DOFs Modes Param
    Channel Dist Sigma Units Min Max Cov Control Section."""
    seg = "1 2 3 4 5 6 7"
    R = [  # :36-51
        ("PM Seg Tilt", seg, "tilt", "", "", "dwdx", "normal", 50, "nrad", NAN, NAN, "iid", "WFC", "Primary Mirror"),
        ("PM Seg Clocking", seg, "clock", "", "", "dwdx", "normal", 100, "nrad", NAN, NAN, "iid", "WFC", "Primary Mirror"),
        ("PM Seg Decenter", seg, "decenter", "", "", "dwdx", "normal", 100, "nm", NAN, NAN, "iid", "WFC", "Primary Mirror"),
        ("PM Seg Piston", seg, "despace", "", "", "dwdx", "uniform", NAN, "nm", -200, 200, "iid", "WFC", "Primary Mirror"),
        ("SM Tilt", "8", "tilt", "", "", "dwdx", "normal", 50, "nrad", NAN, NAN, "iid", "WFC", "Secondary Mirror"),
        ("SM Clocking", "8", "clock", "", "", "dwdx", "normal", 100, "nrad", NAN, NAN, "iid", "WFC", "Secondary Mirror"),
        ("SM Decenter", "8", "decenter", "", "", "dwdx", "normal", 100, "nm", NAN, NAN, "iid", "WFC", "Secondary Mirror"),
        ("SM Despace", "8", "despace", "", "", "dwdx", "uniform", NAN, "nm", -200, 200, "iid", "WFC", "Secondary Mirror"),
        ("Lens Tilt", "9 10", "tilt", "", "", "dwdx", "normal", 50, "nrad", NAN, NAN, "iid", "", "Lens"),
        ("Lens Clocking", "9 10", "clock", "", "", "dwdx", "normal", 100, "nrad", NAN, NAN, "iid", "", "Lens"),
        ("Lens Decenter", "9 10", "decenter", "", "", "dwdx", "normal", 100, "nm", NAN, NAN, "iid", "", "Lens"),
        ("Lens Despace", "9 10", "despace", "", "", "dwdx", "uniform", NAN, "nm", -200, 200, "iid", "", "Lens"),
        ("FPA Tilt", "13", "tilt", "", "", "dwdx", "normal", 50, "nrad", NAN, NAN, "iid", "", "Detector"),
        ("FPA Clocking", "13", "clock", "", "", "dwdx", "normal", 100, "nrad", NAN, NAN, "iid", "", "Detector"),
        ("FPA Decenter", "13", "decenter", "", "", "dwdx", "normal", 100, "nm", NAN, NAN, "iid", "", "Detector"),
        ("FPA Despace", "13", "despace", "", "", "dwdx", "uniform", NAN, "nm", -200, 200, "iid", "", "Detector")]
    names = ("Name", "Elements", "DOFs", "Modes", "Param", "Channel", "Dist", "Sigma", "Units", "Min", "Max", "Cov", "Control",
             "Section")
    T = [dict(zip(names, r)) for r in R]
    r_seg = (2666.666666666667 - 50) / math.sqrt(3) * 1e-3          # :56  m
    r_sm = 615e-3                                                    # :57
    e = 1e-9                                                         # :58  1 nm edge motion
    act = [("PM Seg Tilt", e / r_seg * 1e9, "nrad"), ("PM Seg Clocking", e / r_seg * 1e9, "nrad"),
           ("PM Seg Decenter", 1, "nm"), ("PM Seg Piston", 1, "nm"),
           ("SM Tilt", e / r_sm * 1e9, "nrad"), ("SM Clocking", e / r_sm * 1e9, "nrad"),
           ("SM Decenter", 1, "nm"), ("SM Despace", 1, "nm")]       # :59-67
    return T, act, (3, "nm")                                          # :68


def role_free_table():
    """`app/mmacos/tests/tRunBudget.m:116-122`: the table without roles whose total the example's uncontrolled total must equal."""
    names = ("Name", "Elements", "DOFs", "Modes", "Param", "Channel", "Dist", "Sigma", "Units", "Min", "Max", "Cov", "Control")
    R = [("Optics Tilt", "all", "tilt", "", "", "dwdx", "normal", 50, "nrad", NAN, NAN, "iid", ""),
         ("Optics Clocking", "all", "clock", "", "", "dwdx", "normal", 100, "nrad", NAN, NAN, "iid", ""),
         ("Optics Decenter", "all", "decenter", "", "", "dwdx", "normal", 100, "nm", NAN, NAN, "iid", ""),
         ("Optics Despace", "all", "despace", "", "", "dwdx", "uniform", NAN, "nm", -200, 200, "iid", "")]
    return [dict(zip(names, r)) for r in R]


@pytest.fixture(scope="module")
def rec():
    """MATLAB's record, each file read as nested dicts (`read_mat`)."""
    r = {n[:-4]: B.read_mat(os.path.join(BUD, n)) for n in sorted(os.listdir(BUD)) if n.endswith(".mat")}
    r["csv"] = open(os.path.join(BUD, "e5hex1_budget.csv")).read()
    r["report"] = open(os.path.join(BUD, "e5hex1_budget_report.txt")).read()
    return r


@pytest.fixture(scope="module")
def model(rec):
    return B.assemble(B.channels_from_matlab(rec["ref_harvest"]))


@pytest.fixture(scope="module")
def specs(rec, model):
    T, act, wfs = e5hex1_spec()
    spec = B.spec_from_table(T, model, wfs_sigma=wfs, act_sigma=act)
    return NS(T=T, act=act, wfs=wfs, spec=spec, ctrl=B._control_mask(True, spec, model))


@pytest.fixture(scope="module")
def cov(model, specs):
    return B.cov_budget(model, specs.spec, control=specs.ctrl)


@pytest.fixture(scope="module")
def coef(cov, model, specs):
    return B.to_coef(cov, model, specs.spec, cbm=model.cbm)


@pytest.fixture(scope="module")
def route(rec, tmp_path_factory):
    """`run_budget` as the example calls it, on MATLAB's harvest (a struct, as the example's `ox`), with the example's table, its
    control, its noise and 1,000 draws: the files and the art."""
    d = tmp_path_factory.mktemp("budget")
    T, act, wfs = e5hex1_spec()
    lines = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", B.BudgetWarning)
        art = run_budget(rec["ref_harvest"], T, name="e5hex1", out_dir=str(d), control=True, wfs_sigma=wfs, act_sigma=act,
                         ndraw=1000, say=lines.append)
    return NS(art=art, dir=str(d), lines=lines)


def _is_null_role(spec):
    """The groups the controller actuates, by their role in the table (`Control` set)."""
    return np.array([g.is_control for g in spec.groups])


# ------------------------------------------------------------------------------------------------------------ the spec
def test_the_table_and_the_noise_inputs_equal_the_records(rec, specs):
    """The ported table of `budget_spec_e5hex1.m` against the table `ref_spec.mat` holds: every text cell equal (through
    `read_spec`, which types every column as MATLAB's table does), Sigma, Min and Max through `measure` (they are the same
    constants: EQUAL), the actuator noise rows and the sensing noise."""
    S = rec["ref_spec"]
    mine, theirs = B.read_spec(specs.T), B.read_spec(S["table"])
    assert len(mine.rows) == len(theirs.rows) == 16 and mine.has_section and theirs.has_section
    for a, b in zip(mine.rows, theirs.rows):
        for k in ("Name", "Elements", "DOFs", "Modes", "Param", "Channel", "Dist", "Units", "Cov", "Control", "Section"):
            assert B._char(a[k]) == B._char(b[k]), (a["Name"], k)
    for k in ("Sigma", "Min", "Max"):
        own("spec.table." + k, [r[k] for r in mine.rows], [r[k] for r in theirs.rows])
    act = S["act"]
    assert len(act) == len(specs.act) == 8
    for row, (n, s, u) in zip(act, specs.act):
        assert str(row[0]) == n and str(row[2]) == u
    own("spec.act.sigma", [a[1] for a in specs.act], [float(r[1]) for r in act])
    assert str(S["wfs"][1]) == specs.wfs[1]
    own("spec.wfs.sigma", [specs.wfs[0]], [float(S["wfs"][0])])


def test_the_groups_select_the_records_columns_and_resolve_its_covariance_models(rec, specs, model):
    """Per group: the name, the selector (elements, degrees of freedom, channel), the column mask, the class, the type, the units,
    the control flag, the stage and the section equal; `sigma_native`, `var`, `per_eng`, `sigma_eng` through `measure`; then the
    sensing noise and the actuator records."""
    S = rec["ref_spec"]["spec"]
    spec = specs.spec
    ml_groups = S["groups"]
    assert len(spec.groups) == len(ml_groups) == 16
    for g, r in zip(spec.groups, ml_groups):
        assert g.name == r["name"]
        assert np.array_equal(g.cols, np.asarray(r["cols"], bool)), g.name
        sel = r["selector"]
        assert sorted(g.selector["iElt"]) == sorted(np.atleast_1d(sel["iElt"]).tolist()), g.name
        assert sorted(g.selector["dof"]) == sorted(np.atleast_1d(sel["dof"]).tolist()), g.name
        assert g.selector["channel"] == [str(c) for c in np.atleast_1d(sel["channel"])], g.name
        assert int(g.is_control) == int(r["is_control"]) and g.stage == str(r["stage"]).strip()
        assert g.section == r["section"]
        assert g.cm.cls == r["cm"]["class"] and g.cm.type == r["cm"]["type"] and g.cm.units == r["cm"]["units"]
    assert np.array_equal(spec.assigned, np.asarray(S["assigned"], bool)) and list(spec.orphans) == list(np.atleast_1d(S["orphans"])) == []
    assert spec.noverlap == int(S["noverlap"]) == 0
    for k in ("sigma_native", "var", "per_eng", "sigma_eng"):
        own("spec.cm." + k, [getattr(g.cm, k) for g in spec.groups], [float(r["cm"][k]) for r in ml_groups])
    w = S["wfs"]
    assert spec.wfs.units == w["units"]
    for k in ("sigma", "sigma_eng", "per_eng"):
        own("spec.wfs." + k, [getattr(spec.wfs, k)], [float(w[k])])
    assert len(spec.act) == len(S["act"]) == 8
    for a, r in zip(spec.act, S["act"]):
        assert a.name == r["name"] and a.group == r["group"] and np.array_equal(a.cols, np.asarray(r["cols"], bool))
        assert a.cm.cls == r["cm"]["class"] and a.cm.units == r["cm"]["units"]
    for k in ("sigma_native", "var", "per_eng", "sigma_eng"):
        own("spec.act.cm." + k, [getattr(a.cm, k) for a in spec.act], [float(r["cm"][k]) for r in S["act"]])


# --------------------------------------------------------------------------------------------------------- the model
def check_assemble(M, R):
    """`assemble` on MATLAB's harvest against `ref_model.mat`: the first array that differs is the one the message names.
    Structure first (shape, kept rows, counts, names, metadata), then the numbers."""
    assert M.J.shape == np.shape(R["J"]), ("J", M.J.shape, np.shape(R["J"]))
    assert np.array_equal(np.isnan(M.J), np.isnan(R["J"])), "J: NaN places"
    assert np.array_equal(M.keep, np.asarray(R["keep"], bool)) and M.nw == int(R["nw"])
    m = R["meta"]
    assert M.meta.name == list(m["name"]) and M.meta.channel == list(m["channel"]) and M.meta.kind == list(m["kind"])
    mp = [m["param"]] if isinstance(m["param"], str) else [str(p) for p in m["param"]]
    assert M.meta.param == mp or (all(p == "" for p in M.meta.param) and all(p == "" for p in mp)), "param"
    for k in ("iElt", "dof", "mode", "map"):
        assert np.array_equal(getattr(M.meta, k), np.asarray(m[k], float), equal_nan=True), k
    assert M.opd_piston == R["opd_piston"] and M.trans_output == R["trans_output"] and M.base_units == R["base_units"]
    assert M.harvest_opd_ref == R["harvest_opd_ref"] and M.units.metric == R["units"]["metric"]
    out = {}
    out["cbm"] = own("model.cbm", [M.cbm], [float(R["cbm"])])
    out["J"] = colrel("model.J", M.J, R["J"])
    out["w0"] = own("model.w0", M.w0, np.asarray(R["w0"], float).ravel())
    out["G"] = gram("model.G", M.G, R["G"])
    return out


def test_assemble_on_matlabs_harvest_equals_the_records_model(rec, model):
    """The assembled model (`ref_model.mat`): the Jacobian after the unit step (translations per BaseUnit to per metre: the
    harvest says `trans_output = 'base'`, cbm 0.001) and the piston step (the harvest carries it kept; the default removes it per
    field, the rows assigned to fields by the harvest's `indxall` and field table), the Gram, the kept rows, the names, the
    metadata, the stamps."""
    H = rec["ref_harvest"]
    assert H["trans_output"] == "base" and H["opd_piston"] == "kept" and float(H["cbm"]) == 1e-3
    assert model.trans_output == "si" and model.opd_piston == "removed"
    check_assemble(model, rec["ref_model"])


def test_the_piston_removal_is_per_field_by_the_harvests_own_tiles(rec):
    """`stacked_groups` rebuilds the field of each row from `indxall`, the tile size and the field table (the record's
    `row_field` is the saver's own restatement of the same formula): the two agree row for row, and the model built from either is
    one model."""
    H = rec["ref_harvest"]
    g = B.stacked_groups(H["indxall_i"], H["indxall_j"], int(H["tile_n"]), H["field_table"])
    assert g is not None and np.array_equal(g + 1, np.asarray(H["row_field"], int))
    assert sorted(set(g.tolist())) == [0, 1, 2, 3, 4]
    flat = {k: v for k, v in H.items() if k != "row_field"}
    assert np.array_equal(B.assemble(B.channels_from_matlab(flat)).J, B.assemble(B.channels_from_matlab(H)).J)
    nest = {k: v for k, v in flat.items() if not k.startswith("indxall") and k != "tile_n"}
    nest["indxall"] = dict(i=H["indxall_i"], j=H["indxall_j"])
    nest["per_field_w_nom_2d"] = [np.zeros((int(H["tile_n"]), int(H["tile_n"])))]
    assert np.array_equal(B.assemble(B.channels_from_matlab(nest)).J, B.assemble(B.channels_from_matlab(H)).J)
    assert B.stacked_groups([1, 100], [1, 1], 32, H["field_table"]) is None          # a row in no field's tile


def test_the_input_forms_give_one_model(rec, model, tmp_path):
    """`assemble` takes what MATLAB's takes: a struct with `ox`, a single dw_dx_multi struct, a `<name>_sens.mat` path (nested, as
    MATLAB saves it), and also this package's `.npz`.  The same record in each form (made up wrappers of the record's harvest:
    Python against Python, not a comparison with MATLAB): the same model."""
    H = {k: v for k, v in rec["ref_harvest"].items()}
    one = B.assemble(H)
    two = B.assemble({"ox": H, "oz": [], "og": []})
    p = tmp_path / "wrapped_sens.mat"
    scipy.io.savemat(str(p), {"ox": {k: v for k, v in H.items() if k not in ("kind", "channel_names", "field_names")} | dict(
        kind=np.array(H["kind"], dtype=object).reshape(-1, 1), channel_names=np.array(H["channel_names"], dtype=object).reshape(-1, 1))})
    three = B.assemble(str(p))
    for M in (two, three):
        assert np.array_equal(M.J, one.J) and np.array_equal(M.G, one.G) and M.meta.name == one.meta.name
        assert M.opd_piston == one.opd_piston and M.cbm == one.cbm
    assert np.array_equal(one.J, model.J)
    with pytest.raises(ValueError, match="budget:input"):
        B.assemble({"nothing": 1})
    with pytest.raises(ValueError, match="budget:empty"):
        B.assemble({"ox": [], "oz": []})
    with pytest.raises(NotImplementedError):
        B.assemble(H, metric="spot")


# ---------------------------------------------------------------------------------------------------- the covariance
def _split(a, null, kind):
    return np.asarray(a, float)[null], np.asarray(a, float)[~null]


def check_cov(rc, R, null_role, wfs_row=True):
    """`cov_budget` against `ref_cov.mat`: per group (the post-control entries of the groups the controller actuates by `big` to
    the largest of their kind, all other entries `own`), per noise row (the sensing row on its own labels), the totals."""
    X = R["rc"]
    assert rc.names == list(X["names"]) and rc.cls == list(X["class"]) and rc.type == list(X["type"])
    assert rc.section == list(X["section"]) and rc.units == list(X["units"])
    assert int(rc.controlled) == int(X["controlled"]) == 1
    nul = np.asarray(null_role, bool)
    assert nul.sum() == 8
    out = {}
    for k in ("sigma", "alpha_pre", "var_pre", "wfe_pre", "per_eng", "sigma_eng"):
        out[k] = own("cov." + k, getattr(rc, k), X[k])
    for k in ("alpha", "var", "wfe"):
        py, ml_ = np.asarray(getattr(rc, k), float), np.asarray(X[k], float)
        out[k] = own("cov." + k, py[~nul], ml_[~nul])
        out[k + "_null"] = big("cov.%s_null" % k, py[nul], ml_[nul], scale=np.max(np.abs(ml_)))
    ex = X["extra"]
    assert [e.name for e in rc.extra] == [e["name"] for e in ex] and [e.kind for e in rc.extra] == [e["kind"] for e in ex]
    assert [e.units for e in rc.extra] == [e["units"] for e in ex]
    isw = np.array([e.kind == "wfs" for e in rc.extra])
    for k in ("sigma", "alpha", "var", "wfe", "sigma_eng", "per_eng"):
        py = np.array([getattr(e, k) for e in rc.extra], float)
        ml_ = np.array([float(e[k]) for e in ex])
        out["extra." + k] = own("cov.extra." + k, py[~isw], ml_[~isw])
        if k in ("alpha", "var", "wfe"):
            out["extra.wfs." + k] = own("cov.extra.wfs." + k, py[isw], ml_[isw])
    out["total"] = own("cov.total", [rc.total], [float(X["total"])])
    out["total_pre"] = own("cov.total_pre", [rc.total_pre], [float(X["total_pre"])])
    return out


def test_cov_budget_equals_the_records_per_group_per_noise_row_and_the_totals(rec, cov, specs, model):
    """Per group (sigma, alpha, var, wfe after control and before it), per noise row (the sensing row and the eight actuator
    rows), the total before and after control.  The post-control entries of the eight groups the controller actuates are zero but
    for rounding (`Pu Ju = 0`): held by role, relative to the largest of their kind."""
    nul = _is_null_role(specs.spec)
    assert np.array_equal(specs.ctrl, np.asarray(rec["ref_cov"]["control"], bool)) and int(specs.ctrl.sum()) == 48
    check_cov(cov, rec["ref_cov"], nul)
    own("cov.total_nm", [cov.total * model.cbm * 1e9], [float(rec["ref_cov"]["total_nm"])])


def test_the_uncontrolled_total_is_the_role_free_tables_total(model, cov):
    """`tRunBudget.m:116-125`: the example's pre-control total equals the total of the role-free four-row table (1e-12 relative, the
    library's own limit); a made up second table of the same degrees of freedom over the same columns."""
    rc1 = B.cov_budget(model, B.spec_from_table(role_free_table(), model))
    rel = abs(cov.total_pre - rc1.total) / rc1.total
    assert passes(rel, 1e-12), rel                           # the library's limit (a physical identity)


# --------------------------------------------------------------------------------------------------------- control
def check_control(M, ctrl, R):
    Gp, ctl = B.project_control(M, ctrl)
    out = {}
    assert ctl.rank == int(R["rank"]) and np.array_equal(ctl.idx + 1, np.asarray(R["idx"], int))
    out["Gp"] = big("control.Gp", Gp, R["Gp"])
    out["T"] = big("control.T", ctl.T, R["T"])
    out["Gu"] = big("control.Gu", ctl.Gu, R["Gu"])
    out["trace"] = own("control.trace", [np.trace(ctl.Gu @ np.linalg.pinv(ctl.Gu))], [float(R["trace_Gu_pinvGu"])])
    return out


def test_project_control_equals_the_records_pieces(rec, model, specs):
    """The projected Gram, the controller's response `T = pinv(Ju) Jk`, the actuator Gram `Gu`, the rank, the control columns, and
    the trace of `Gu pinv(Gu)` (the sensing row's coefficient, equal to the rank up to the conditioning of `Gu`)."""
    check_control(model, specs.ctrl, rec["ref_control"])
    Gp, none = B.project_control(model, np.zeros(66, bool))
    assert none is None and Gp is model.G


# --------------------------------------------------------------------------------------------------- the outputs
FIELDS_WFS = ("alpha_post", "coef_post", "wfe", "total")
PRE_OF = dict(alpha_post="alpha", coef_post="coef_pre", wfe="wfe_pre", total="wfe_pre")


def check_coef(coef, C, null_names, drifting=(), label="coef"):
    """`to_coef` against MATLAB's struct: the order, the texts, and every number of every line: `own`, except (by role) the
    post-WFC entries of the lines of groups the controller actuates (`big`, to the largest post-WFC value of the line kind) and the
    lines of the sensing noise (their own labels)."""
    assert coef.order == list(C["meta"]["order"]) and int(coef.meta["controlled"]) == int(C["meta"]["controlled"])
    assert int(coef.meta["has_met"]) == int(C["meta"]["has_met"]) and coef.meta["metric"] == C["meta"]["metric"]
    own(label + ".meta.cbm", [coef.meta["cbm"], coef.meta["tonm"]], [float(C["meta"]["cbm"]), float(C["meta"]["tonm"])])
    nulls_py, nulls_ml, plain_py, plain_ml, wfs_py, wfs_ml = [], [], [], [], [], []
    scale = max(float(C[k]["wfe"]) for k in coef.order)
    for k in coef.order:
        e, m = coef[k], C[k]
        for f, v in e.items():
            mf = "class" if f == "cls" else f
            if isinstance(v, str):
                assert v == m[mf], (k, f)
                continue
            if e["kind"] == "wfs" and f in FIELDS_WFS:
                wfs_py.append(v), wfs_ml.append(float(m[mf]))
            elif e["name"] in null_names and e["kind"] == "error" and f in FIELDS_WFS and not (f == "total" and e["name"] in drifting):
                nulls_py.append(v), nulls_ml.append(float(m[mf]))
            else:
                plain_py.append(v), plain_ml.append(float(m[mf]))
    out = {}
    out["lines"] = own(label + ".lines", plain_py, plain_ml)
    out["wfs"] = own(label + ".wfs", wfs_py, wfs_ml)
    out["null"] = big(label + ".null", nulls_py, nulls_ml, scale=scale)
    return out


def check_totals(coef, C, label="coef"):
    return dict((k, own(label + "." + k, [getattr(coef, k)], [float(C[k])]))
                for k in ("total", "total_pre_wfc", "total_post_wfc", "total_pre_met", "total_post_met"))


def test_coef_equals_the_records_lines_and_totals(rec, coef, specs):
    """`to_coef`: all 25 lines in MATLAB's order (the 16 groups, the sensing row, the eight actuator rows), every field of every
    line, and the five totals."""
    C = rec["ref_outputs"]["coef"]
    assert len(coef.order) == 25
    names = {g.name for g in specs.spec.groups if g.is_control}
    check_coef(coef, C, names)
    check_totals(coef, C)


def _table_numbers(T, X, null_rows, label):
    """The roll-up's columns against MATLAB's: the texts equal, then the numbers: the cells of actuated groups' post-control
    columns (`null_rows`) by `big` to the column's largest, the rest `own`.  The Monte Carlo columns are statistical."""
    cols = [k for k in X if not k.startswith("MC_")]
    assert [k for k in T.cols] == cols
    for k in ("Section", "Name", "Kind", "Units", "Drift_Units"):
        assert list(T[k]) == list(X[k]), k
    out = {}
    for k in ("Sigma", "Pre_WFC_nm", "Drift_Sigma", "Pre_MET_nm", "Post_MET_nm"):
        out[k] = own(label + "." + k, T[k], np.asarray(X[k], float))
    for k in ("Post_WFC_nm", "Total_nm"):
        py, ml_ = np.asarray(T[k], float), np.asarray(X[k], float)
        nl = np.asarray(null_rows[k], bool)
        out[k] = own(label + "." + k, py[~nl], ml_[~nl])
        out[k + "_null"] = big(label + "." + k + "_null", py[nl], ml_[nl], scale=np.nanmax(np.abs(ml_)))
    return out


def null_cells(T, null_names, drifting=()):
    """By role: the post-WFC and total cells of the lines of actuated groups (the total only where the line carries no drift
    group), and the section subtotals of the sections whose lines are all actuated groups (the total again only where no line of
    the section carries a drift group)."""
    names, kinds, secs = list(T["Name"]), list(T["Kind"]), list(T["Section"])
    isn = np.array([(n in null_names and kd == "error") for n, kd in zip(names, kinds)])
    nodrift = np.array([n not in drifting for n in names])
    allact, anydrift = {}, {}
    for s_ in set(secs):
        if s_ == "WFE Summary":
            continue
        mem = [(n, kd) for n, kd, s2 in zip(names, kinds, secs) if s2 == s_ and kd != "summary"]
        allact[s_] = all((n in null_names and kd == "error") for n, kd in mem)
        anydrift[s_] = any(n in drifting for n, kd in mem)
    sect = np.array([(kd == "summary" and n.endswith(" WFE") and allact.get(n[:-4], False)) for n, kd in zip(names, kinds)])
    sect_tot = np.array([(kd == "summary" and n.endswith(" WFE") and allact.get(n[:-4], False) and not anydrift.get(n[:-4], True))
                         for n, kd in zip(names, kinds)])
    return dict(Post_WFC_nm=isn | sect, Total_nm=(isn & nodrift) | sect_tot)


def test_rollup_equals_the_records_table(rec, cov, coef, specs):
    """The budget table: 25 lines then 11 summary rows, every column but the Monte Carlo one (statistical), the texts equal."""
    X = rec["ref_outputs"]["table"]
    T = B.rollup(cov, cbm=0.001, coef=coef)
    assert len(T) == 36 == len(X["Name"])
    nm = {g.name for g in specs.spec.groups if g.is_control}
    _table_numbers(T, X, null_cells(T, nm), "table")
    assert T.description == "error budget: 25 lines; Total WFE %.4g nm, Payload %.4g nm" % (coef.total, coef.total)


def _cells(text):
    return list(csv.reader(io.StringIO(text)))


def _csv_compare(py_text, ml_text, null_names, label, drifting=()):
    """The csv text against MATLAB's: the header and every text cell equal, the cells that are numbers through `measure` (the
    columns of the Monte Carlo are statistical: only their places of NaN are held)."""
    p, m = _cells(py_text), _cells(ml_text)
    assert p[0] == m[0] and len(p) == len(m), (p[0], m[0], len(p), len(m))
    head = m[0]
    mc = [j for j, h in enumerate(head) if h.startswith("MC_")]
    assert mc, "the record's csv carries a Monte Carlo column"
    nl = null_cells({"Name": [r[1] for r in m[1:]], "Kind": [r[2] for r in m[1:]], "Section": [r[0] for r in m[1:]]}, null_names, drifting)
    plain, nulls, wfs = ([], []), ([], []), ([], [])
    colmax = {}
    for j, h in enumerate(head):
        v = []
        for r in m[1:]:
            try:
                v.append(abs(float(r[j])))
            except ValueError:
                pass
        colmax[h] = max([t for t in v if math.isfinite(t)] or [0.0])
    for i, (a, b) in enumerate(zip(p[1:], m[1:])):
        assert len(a) == len(b)
        for j, (x, y) in enumerate(zip(a, b)):
            try:
                fy = float(y)
            except ValueError:
                assert x == y, (head[j], x, y)
                continue
            fx = float(x)
            assert math.isnan(fx) == math.isnan(fy), (head[j], i)
            if j in mc or math.isnan(fy):
                continue
            tgt = plain
            if b[2] == "wfs":
                tgt = wfs
            elif head[j] in nl and nl[head[j]][i]:
                tgt = nulls
            tgt[0].append(fx), tgt[1].append(fy)
    out = {}
    out["lines"] = own(label + ".lines", *plain)
    out["wfs"] = own(label + ".wfs", *wfs)
    out["null"] = big(label + ".null", *nulls, scale=max(colmax["Post_WFC_nm"], colmax["Total_nm"]))
    return out


def test_the_csv_text_equals_the_records_csv(rec, route, specs):
    """The file `run_budget` writes against the example's own `e5hex1_budget.csv`: the header, the 36 rows, every text cell equal; the
    numbers (written to 15 digits) through `measure`; the Monte Carlo column holds its places of NaN only."""
    nm = {g.name for g in specs.spec.groups if g.is_control}
    py = open(os.path.join(route.dir, "e5hex1_budget.csv")).read()
    _csv_compare(py, rec["csv"], nm, "csv")
    assert py.splitlines()[0] == rec["csv"].splitlines()[0]
    # `NaN` is written as MATLAB's writetable writes it, an empty text as nothing
    assert ",NaN," in py and ",," in py


# ------------------------------------------------------------------------------------------------------ the report
_NUM = re.compile(r"^[-+]?(?:\d+\.?\d*(?:[eE][-+]?\d+)?|\.\d+(?:[eE][-+]?\d+)?|NaN|Inf)$")


def _unit_sig(v, digits):
    """One unit of the last of `digits` significant digits of a printed number."""
    return 10.0 ** (math.floor(math.log10(abs(v))) - (digits - 1)) if v != 0 and np.isfinite(v) else 1.0


def _is_num(t):
    return bool(_NUM.match(t))


def _report_compare(py_text, ml_text, null_names, null_summary):
    """The report against MATLAB's: the same number of lines; in each line the words, the whole numbers and the places of NaN equal;
    every other printed number (4 significant digits) as (python, MATLAB) in units of its last printed digit.  By role the nulls: an
    actuated group's alpha and WFE (group lines named in `null_names`) and the post-WFC and Total cells of the subtotals named in
    `null_summary`, each relative to the largest printed number of its column.  The Monte Carlo total of the draws is not compared.
    Returns (units py, units ml, [(column, py nulls, ml nulls, scale)])."""
    p, m = py_text.split("\n"), ml_text.split("\n")
    assert len(p) == len(m), (len(p), len(m))
    keys = {"%s %s" % (n, c) for n in null_names for c in ("angle", "length_si", "length_base", "none")}
    st, kinds = None, []
    colmax = {"alpha": 0.0, "wfe": 0.0, "post": 0.0, "total": 0.0}
    for b in m:                                                           # MATLAB's lines: which are nulls, the columns' largest
        tb = b.split()
        if b.startswith("group "):
            st = "grp"
        elif b.startswith("summary "):
            st = "sum"
        elif not b.strip():
            st = None
        k = None
        if st == "grp" and len(tb) >= 4 and all(_is_num(t) for t in tb[-3:]):
            k = "gnull" if " ".join(tb[:-3]) in keys else "grp"
            colmax["alpha"] = max(colmax["alpha"], abs(float(tb[-2])))
            colmax["wfe"] = max(colmax["wfe"], abs(float(tb[-1])))
        if st == "sum" and len(tb) >= 6 and all(_is_num(t) for t in tb[-5:]):
            k = "snull" if " ".join(tb[:-5]) in null_summary else "sum"
            for c, j in (("post", -4), ("total", -1)):
                if math.isfinite(float(tb[j])):
                    colmax[c] = max(colmax[c], abs(float(tb[j])))
        kinds.append(k)
    pu, mu = [], []
    nulls = {c: ([], []) for c in colmax}
    for i, (a, b, k) in enumerate(zip(p, m, kinds)):
        ta, tb = a.split(), b.split()
        assert len(ta) == len(tb), (i, a, b)
        nullcol = {}
        if k == "gnull":
            nullcol = {len(tb) - 2: "alpha", len(tb) - 1: "wfe"}
        elif k == "snull":
            nullcol = {len(tb) - 4: "post", len(tb) - 1: "total"}
        for j, (x, y) in enumerate(zip(ta, tb)):
            if not (_is_num(x) and _is_num(y)):
                assert x == y, (i, x, y)
                continue
            if b.startswith("Monte-Carlo") and tb[j - 1] == "total:":
                continue                                                  # the draws' own total: statistical
            fx, fy = float(x), float(y)
            assert math.isnan(fx) == math.isnan(fy), (i, x, y)
            if math.isnan(fy):
                continue
            if re.fullmatch(r"\d+", y):                                   # a whole number (the draws)
                assert x == y, (i, x, y)
                continue
            if j in nullcol:
                nulls[nullcol[j]][0].append(fx), nulls[nullcol[j]][1].append(fy)
                continue
            u = _unit_sig(fy, 4)
            pu.append(fx / u), mu.append(fy / u)
    return np.array(pu), np.array(mu), [(c, np.array(v[0]), np.array(v[1]), colmax[c]) for c, v in nulls.items()]


def test_the_report_text_equals_the_records_report(rec, route, specs):
    """`<name>_budget_report.txt` against the example's own: the same lines in the same order (the 25 group and noise lines, the
    totals, the Monte Carlo line, the summary rows), every word and whole number equal, every printed number (4 significant
    digits) within a bound in units of its last printed digit; the nulls (an actuated group's alpha and WFE, the subtotals of the
    sections made only of such groups) relative to the largest printed number of their column; the Monte Carlo total (draws of
    numpy) is not compared."""
    names = [g.name for g in specs.spec.groups if g.is_control]
    secs = {g.section for g in specs.spec.groups}
    null_secs = {s_ + " WFE" for s_ in secs if all(g.is_control for g in specs.spec.groups if g.section == s_)}
    assert null_secs == {"Primary Mirror WFE", "Secondary Mirror WFE"}
    py = open(os.path.join(route.dir, "e5hex1_budget_report.txt")).read()
    pu, mu, nulls = _report_compare(py, rec["report"], names, null_secs)
    assert pu.size > 70 and [len(n[1]) for n in nulls] == [8, 8, 2, 2]
    measure("report.units", pu, mu)
    d = float(np.abs(pu - mu).max())
    assert passes(d, _bound("report.units")), d
    for c, a, b, sc in nulls:
        big("report.null", a, b, scale=sc)


def test_the_runs_prints_are_matlabs_words(route, specs):
    """The `say` lines of `run_budget` (`app/mmacos/design/runners/run_budget.m:77-170`), their words and counts: the steps [1] to
    [5], the line of the control, of the uncontrolled total and the noise rows, then the two `wrote` lines and `artifacts:`."""
    L = route.lines
    assert L[0] == "\n[1] assembled e5hex1: J 2785x66, nw=2785, channels={dwdx}, metric=opd"
    assert L[1] == "    piston removed (harvest opd_ref chief)"
    assert L[2] == "[2] spec: 16 group rows" and L[3] == "[3] control: 48 actuator DOFs projected out (post-WFC)"
    assert re.fullmatch(r"\[4\] covariance total 2\.\d{3} nm;  MC \(1000 draws\) \d\.\d{3} nm  \[\d\.\d%\]", L[4])
    assert re.fullmatch(r"    uncontrolled \(pre-WFC\) total 2\d\d\.\d nm;  9 noise row\(s\)", L[5])
    assert re.fullmatch(r"\[5\] Total WFE 2\.\d{3} nm \(post-WFC 2\.\d{3}, post-metrology 0\)", L[6])
    assert L[7].startswith("wrote ") and L[7].endswith("e5hex1_budget.csv") and L[8].endswith("e5hex1_budget_report.txt")
    assert L[9] == "\nartifacts: e5hex1_budget.{csv,npz,mat,json}, report" and len(L) == 10


# ------------------------------------------------------------------------------------------------- the metrology leg
@pytest.fixture(scope="module")
def metleg(rec, model, specs):
    Q = rec["ref_met"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", B.BudgetWarning)
        dsp = B.spec_from_table(B.read_spec(Q["drift_table"]), model)
        met = dict(drift=dsp, H=Q["H"], R=Q["R"], gauge_units=str(Q["gauge_units"]), gauge_per_eng=float(Q["gauge_per_eng"]))
        rc2 = B.cov_budget(model, specs.spec, control=specs.ctrl, met=met)
    coef2 = B.to_coef(rc2, model, specs.spec, cbm=model.cbm)
    return NS(Q=Q, dsp=dsp, met=met, rc2=rc2, coef2=coef2)


def test_the_metrology_leg_equals_the_records(rec, metleg, model, specs):
    """`cov_budget(..., met=...)` against `ref_met.mat`: the five drift groups (pre and post metrology, alpha and wfe), the gauge row
    and the eight actuator rows of the stage, the estimator `K`, the posterior `post`, `Q`, the totals before and after, and
    `total_all`; the drift table through `read_spec` as the example's."""
    Q, mt = metleg.Q, metleg.rc2.met
    R = Q["rc"]["met"]
    assert mt.names == list(R["names"]) and mt.section == list(R["section"]) and mt.units == list(R["units"])
    assert int(mt.controlled) == int(R["controlled"])
    for k in ("sigma", "alpha_met", "alpha_met_post", "var_pre", "var_post", "wfe_pre", "wfe_post", "per_eng", "sigma_eng"):
        own("met." + k, getattr(mt, k), R[k])
    ex = R["extra"]
    assert [e.name for e in mt.extra] == [e["name"] for e in ex] and [e.kind for e in mt.extra] == [e["kind"] for e in ex]
    for k in ("sigma", "alpha", "var", "wfe", "sigma_eng", "per_eng"):
        own("met.extra." + k, [getattr(e, k) for e in mt.extra], [float(e[k]) for e in ex])
    for k in ("K", "X", "post", "Q"):
        big("met." + k, getattr(mt, k), R[k])
    big("met.H", mt.H, R["H"])
    big("met.R", mt.R, R["R"])
    for k in ("total_pre", "total_post"):
        own("met." + k, [getattr(mt, k)], [float(R[k])])
    own("met.total_all", [metleg.rc2.total_all], [float(Q["rc"]["total_all"])])
    # the first stage inside the same call is the example's: its totals again
    own("met.stage1.total", [metleg.rc2.total], [float(Q["rc"]["total"])])


def test_the_metrology_coef_and_table_equal_the_records(rec, metleg, specs):
    """`to_coef` and `rollup` with both stages (the drift twins of the lines, the metrology-only lines, the gauge row): 29 lines,
    the totals, the table of 39 rows.  By role: the post-WFC entries of the actuated groups (the WFC stage's round-off) are nulls;
    a line's total is a null only where it carries no drift group."""
    Q = rec["ref_met"]
    drifting = {g.name for g in metleg.dsp.groups}
    nm = {g.name for g in specs.spec.groups if g.is_control}
    C = Q["coef"]
    assert len(metleg.coef2.order) == len(C["meta"]["order"])
    check_coef(metleg.coef2, C, nm, drifting, label="coef2")
    check_totals(metleg.coef2, C, label="coef2")
    T = B.rollup(metleg.rc2, cbm=0.001, coef=metleg.coef2)
    X = Q["table"]
    assert len(T) == len(X["Name"])
    _table_numbers(T, X, null_cells(T, nm, drifting), "table2")


# -------------------------------------------------------------------------------------------------- Monte Carlo
# The Monte Carlo is a sample: its numbers differ from the covariance's and from MATLAB's by the sampling noise.  The standard error
# of each number is measured here, from the spread of eight runs of the same size with other seeds (`default_rng(11..18)`), and the
# difference is held in units of it: Z = |difference| / SE against a covariance (the expectation), Z = |difference| / (sqrt(2) SE)
# against MATLAB's sample (two samples).  Z_LIMIT is five (eight runs make the SE itself uncertain by a quarter).  The
# largest Z measured on the example (Linux): 1.4 for a group, 2.3 for a noise row, 1.0 for the total against the covariance; 1.4 and
# 0.4 against MATLAB's sample.  The standard error of the total is 0.43 % of it.
Z_LIMIT = 5.0
SEEDS = tuple(range(11, 19))


@pytest.fixture(scope="module")
def mc_se(route):
    """Standard errors of the 1,000-draw Monte Carlo of the example: per group (alone, before control and after), per noise row, the
    total; from eight runs with other seeds."""
    art = route.art
    runs = [B.mc_budget(art.M, art.spec, ndraw=1000, seed=sd, control=art.control) for sd in SEEDS]
    se = lambda f: np.std(np.array([f(r) for r in runs]), axis=0, ddof=1)
    return NS(wfe=se(lambda r: r.wfe), wfe_pre=se(lambda r: r.wfe_pre), extra=se(lambda r: [e.wfe for e in r.extra]),
              total=float(se(lambda r: r.total)))


def _z(py, ref, se, two=False):
    py, ref, se = (np.atleast_1d(np.asarray(v, float)) for v in (py, ref, se))
    return float(np.max(np.abs(py - ref) / (se * (math.sqrt(2.0) if two else 1.0))))


def test_monte_carlo_equals_the_covariance_budget_within_its_sampling_noise(route, mc_se):
    """With the controller in the loop (sensing and actuator draws) the Monte Carlo equals the covariance budget on every non-null
    group, every noise row and the total within Z_LIMIT standard errors (the library's own limits, 15 % and 8 % of
    `tRunBudget.m:132-146`, are held as well), and the controlled total is below the uncontrolled one."""
    art = route.art
    rc, rm = art.cov, art.mc
    nul = _is_null_role(art.spec)
    zg = _z(rm.wfe[~nul], rc.wfe[~nul], mc_se.wfe[~nul])
    zp = _z(rm.wfe_pre, rc.wfe_pre, mc_se.wfe_pre)
    ze = _z([e.wfe for e in rm.extra], [e.wfe for e in rc.extra], mc_se.extra)
    zt = _z(rm.total, rc.total, mc_se.total)
    assert passes(max(zg, zp, ze, zt), Z_LIMIT), (zg, zp, ze, zt)
    d = np.abs(rm.wfe[~nul] - rc.wfe[~nul]) / rc.wfe[~nul]
    dt = abs(rm.total - rc.total) / rc.total
    assert passes(float(d.max()), 0.15) and passes(dt, 0.08), (d.max(), dt)
    assert rm.ndraw == 1000 and rc.total < rc.total_pre
    # the null groups: the Monte Carlo sees the null too (post-WFC residual 1e-6 of the pre-control value or less)
    assert passes(float(np.max(rm.wfe[nul] / rm.wfe_pre[nul])), 1e-6)


def test_monte_carlo_against_matlabs_monte_carlo_within_sampling_noise(rec, route, mc_se):
    """MATLAB's Monte Carlo (`ref_mc.mat`, 1,000 draws of `rng(1)`) and numpy's are two independent samples: every non-null group, the
    groups alone before control, the noise rows and the total differ by at most Z_LIMIT standard errors of a difference of two
    samples (sqrt(2) times the standard error measured above).  The names and the draws' count equal."""
    R = rec["ref_mc"]["rm"]
    rm, nul = route.art.mc, _is_null_role(route.art.spec)
    assert rm.names == list(R["names"]) and rm.ndraw == int(R["ndraw"]) == 1000
    assert [e.name for e in rm.extra] == [e["name"] for e in R["extra"]]
    zg = _z(rm.wfe[~nul], np.asarray(R["wfe"], float)[~nul], mc_se.wfe[~nul], True)
    zp = _z(rm.wfe_pre, R["wfe_pre"], mc_se.wfe_pre, True)
    ze = _z([e.wfe for e in rm.extra], [float(e["wfe"]) for e in R["extra"]], mc_se.extra, True)
    zt = _z(rm.total, float(R["total"]), mc_se.total, True)
    assert passes(max(zg, zp, ze, zt), Z_LIMIT), (zg, zp, ze, zt)


def test_the_metrology_monte_carlo_equals_the_covariance_and_matlabs_within_sampling_noise(rec, metleg, model, specs):
    """`mc_met` with the estimator in the loop (400 draws, as the record's): the total, every drift group before and after metrology
    and the gauge row against the covariance stage, and against MATLAB's `mc_met` (`ref_met.mat`, `rng(1)`, two samples), within
    Z_LIMIT standard errors measured from eight runs of 400 draws with other seeds."""
    Q = metleg.Q
    kw = dict(control=specs.ctrl, act=specs.spec.act, ndraw=400)
    rmm = B.mc_met(model, metleg.dsp, Q["H"], Q["R"], seed=1, **kw)
    runs = [B.mc_met(model, metleg.dsp, Q["H"], Q["R"], seed=sd, **kw) for sd in SEEDS]
    se = lambda f: np.std(np.array([f(r) for r in runs]), axis=0, ddof=1)
    se_post, se_pre, se_g, se_t = se(lambda r: r.wfe_post), se(lambda r: r.wfe_pre), se(lambda r: r.extra[0].wfe), se(lambda r: r.total_post)
    mt, M_ = metleg.rc2.met, Q["mc_met"]
    assert rmm.names == list(M_["names"]) and rmm.ndraw == int(M_["ndraw"]) == 400
    assert [e.name for e in rmm.extra] == [e["name"] for e in M_["extra"]]
    zc = max(_z(rmm.wfe_post, mt.wfe_post, se_post), _z(rmm.wfe_pre, mt.wfe_pre, se_pre), _z(rmm.extra[0].wfe, mt.extra[0].wfe, se_g),
             _z(rmm.total_post, mt.total_post, se_t))
    zm = max(_z(rmm.wfe_post, M_["wfe_post"], se_post, True), _z(rmm.wfe_pre, M_["wfe_pre"], se_pre, True),
             _z(rmm.extra[0].wfe, float(M_["extra"][0]["wfe"]), se_g, True), _z(rmm.total_post, float(M_["total_post"]), se_t, True))
    assert passes(max(zc, zm), Z_LIMIT), (zc, zm)


# ------------------------------------------------------------------------------------- warnings and what MATLAB gained
def test_a_table_row_with_cov_full_warns_and_stays_iid_made_up_inputs(tmp_path):
    """`app/mmacos/tests/tBudgetKernel.m:569-598` (made up inputs): a table row cannot carry a covariance matrix, so Cov = full or
    psd falls back to iid and must say so (budget:spec:covNoData), once a row; an iid row is silent; with a matrix in `cov_data` the
    group is full and silent."""
    rng = np.random.default_rng(5)
    M = toy_model(rng.standard_normal((400, 12)), ["Elt %d %s" % (e, d) for e in (3, 4) for d in ("Rx", "Ry", "Rz", "Tx", "Ty", "Tz")],
                  cbm=1e-3)

    def table(cv):
        return [dict(Name="Rot", Elements="all", DOFs="Rx,Ry,Rz", Dist="normal", Sigma=50, Units="nrad", Cov=cv),
                dict(Name="Trans", Elements="all", DOFs="Tx,Ty,Tz", Dist="normal", Sigma=100, Units="nm", Cov="iid")]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        B.spec_from_table(table("iid"), M)
    for cv in ("full", "psd"):
        with pytest.warns(B.BudgetWarning, match=r"budget:spec:covNoData group \"Rot\": Cov = %s, but a table carries no covariance "
                                                    r"matrix -- the group is treated as iid" % cv) as w:
            spec = B.spec_from_table(table(cv), M)
        assert len([x for x in w if "covNoData" in str(x.message)]) == 1 and spec.groups[0].cm.type == "iid"
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        sp = B.spec_from_table(table("full"), M, cov_data={"Rot": 4e-16 * np.eye(6)})
    assert sp.groups[0].cm.type == "full"


# ================================================================================================ the route
README = os.path.join(os.path.dirname(__file__), os.pardir, os.pardir, "src", "pymacos", "design", "runners", "README.md")


def readme_example():
    """The first code block under "# The error budget" in the runners' README: the example, as written."""
    txt = open(README).read()
    sec = txt[txt.index("# The error budget: `run_budget`"):]
    return re.search(r"```python\n(.*?)```", sec, re.S).group(1)


@pytest.fixture(scope="module")
def pyroute(tmp_path_factory):
    """The README's example itself (read from the README and executed, the same calls in the same order) in a folder that holds
    the record's deck: `run_sensitivities` on `e5hex1.in` at the record's size with the eleven bodies and the record's field, then
    `run_budget` on the file it wrote."""
    from pymacos.design import session
    work = tmp_path_factory.mktemp("pybudget") / "ex"
    os.makedirs(str(work))
    shutil.copy(os.path.join(BUD, "e5hex1.in"), str(work))
    session.macos(128)
    here = os.getcwd()
    os.chdir(str(work))
    try:
        ns = {}
        exec(compile(readme_example(), "README.md", "exec"), ns)
        ns["work"] = str(work)
    finally:
        os.chdir(here)
    return ns


@pytest.mark.needs_macos
def test_the_readme_route_runs_the_harvest_and_the_budget(pyroute):
    """The README's example: both stages run, the files are there, and the table the example builds is the example's own
    (`budget_spec_e5hex1.m`, cell for cell)."""
    ns = pyroute
    T, act, wfs = e5hex1_spec()
    assert len(ns["table"]) == 16
    for a, b in zip(ns["table"], T):
        for k, v in b.items():
            if isinstance(v, float) and math.isnan(v):
                assert math.isnan(float(a.get(k, NAN))), (a["Name"], k)
            elif k in ("Modes", "Param", "Cov"):
                assert a.get(k, "") == v or a.get(k) is None and v in ("", "iid"), (a["Name"], k)
            else:
                assert a[k] == v, (a["Name"], k)
    assert [r[0] for r in ns["act"]] == [r[0] for r in act]
    assert np.allclose([r[1] for r in ns["act"]], [r[1] for r in act], rtol=0, atol=0) and [r[2] for r in ns["act"]] == [r[2] for r in act]
    art = ns["art"]
    for f in ("csv", "npz", "mat", "report", "wbjson"):
        assert os.path.isfile(getattr(art, f)), f
    assert os.path.isfile(os.path.join(ns["out"], "e5hex1_sens.mat"))
    assert art.M.J.shape[1] == 66 and int(art.control.sum()) == 48 and art.cov.controlled
    assert art.M.J.shape[0] == art.M.nw                       # no NaN row: every row of the harvest is a valid ray


def route_rows(rec, ns):
    """The rows the harvest of the engine and the record have in common, matched by PIXEL (field, i, j), not by position: an edge ray
    can pass on one machine and not on another (the rays differ in the last bits), so the two row sets can differ.  Returns the
    row numbers in the harvest, those in the record, and the number of rows only one side has."""
    from pymacos.design.runners.sensitivities import load_npz
    h = load_npz(os.path.join(ns["out"], "e5hex1_sens.npz"))
    H = rec["ref_harvest"]
    py = {(int(f), int(i), int(j)): k for k, (f, i, j) in enumerate(zip(h["dwdx_row_field"], h["dwdx_i"], h["dwdx_j"]))}
    ml_ = {(int(f) - 1, int(i), int(j)): k for k, (f, i, j) in enumerate(zip(np.atleast_1d(H["row_field"]), H["indxall_i"], H["indxall_j"]))}
    both = sorted(set(py) & set(ml_), key=lambda t: py[t])
    return (np.array([py[t] for t in both]), np.array([ml_[t] for t in both]), len(py) + len(ml_) - 2 * len(both))


def _rows_only(n):
    """The rows only one side has: 0 on a strict machine; off strict a stand-in (NOT measured), see OTHER."""
    measure("route.rows_only", np.array([float(n)]), np.zeros(1))
    assert passes(float(n), _bound("route.rows_only")), n


@pytest.mark.needs_macos
def test_the_readme_route_totals_equal_the_records(rec, pyroute):
    """The route a user takes against MATLAB's run: the Python harvest of the engine, then the budget.  The numbers the record
    holds: the totals before and after control (cov and MC), the per-line post-control wavefront error, the model's shape and
    columns.  Bounds measured here; MATLAB's own harvest as the input gives the stage bounds above."""
    art = pyroute["art"]
    R = rec["ref_cov"]["rc"]
    assert art.M.meta.name == list(rec["ref_model"]["meta"]["name"])
    assert np.array_equal(art.control, np.asarray(rec["ref_cov"]["control"], bool))
    kp, km, n_only = route_rows(rec, pyroute)
    _rows_only(n_only)
    own("route.total_pre", [art.cov.total_pre], [float(R["total_pre"])])
    own("route.total", [art.cov.total], [float(R["total"])])
    own("route.coef_total", [art.coef.total], [float(rec["ref_outputs"]["coef"]["total"])])
    nul = _is_null_role(art.spec)
    own("route.wfe_pre", art.cov.wfe_pre, R["wfe_pre"])
    own("route.wfe", np.asarray(art.cov.wfe)[~nul], np.asarray(R["wfe"], float)[~nul])
    own("route.extra.wfe", [e.wfe for e in art.cov.extra], [float(e["wfe"]) for e in R["extra"]])
    # the harvest of the engine against MATLAB's: the same rows (the valid-ray mask, 2,785), the Jacobian and the nominal wavefront
    # compared on the rows both have, matched by pixel
    colrel2("route.J", art.M.J[kp], np.asarray(rec["ref_model"]["J"], float)[km])
    # the nominal wavefront relative to its largest value, not row by row: the row of a field's own chief ray holds 0 or one
    # rounding step of the path length (1.455e-11 in MATLAB's record at the first field, 0 there on an Apple-silicon Mac)
    big("route.w0", art.M.w0[kp], np.asarray(rec["ref_model"]["w0"], float).ravel()[km])
    # the Monte Carlo of this run against the covariance: the library's limits
    assert passes(abs(art.mc.total - art.cov.total) / art.cov.total, 0.08)


@pytest.mark.needs_macos
def test_the_budget_takes_the_harvest_file_and_the_dict_alike(pyroute, tmp_path):
    """MATLAB's `run_budget` takes a `_sens.mat` path or the struct: so does this one, with this package's `.mat`, its `.npz` and the
    dict `run_sensitivities` returned: the same model and the same budget (Python against Python)."""
    ns = pyroute
    out = ns["out"]
    from pymacos.design.runners.sensitivities import load_npz
    h = load_npz(os.path.join(out, "e5hex1_sens.npz"))
    T, act, wfs = e5hex1_spec()
    kw = dict(control=True, wfs_sigma=wfs, act_sigma=act, ndraw=0, say=lambda s: None, write=False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", B.BudgetWarning)
        a1 = run_budget(os.path.join(out, "e5hex1_sens.mat"), T, **kw)
        a2 = run_budget(os.path.join(out, "e5hex1_sens.npz"), T, **kw)
        a3 = run_budget(h, T, **kw)
    assert a1.total_nm == a2.total_nm == a3.total_nm == ns["art"].total_nm and np.array_equal(a1.M.J, a3.M.J)


# ================================================================================================ hand tests (made up)
def toy_model(J, names, cbm=1.0, trans_output="", row_group=None):
    """A model of the 'dwdx' columns `names` ('Elt 1 Rx'...) with the Jacobian J, piston kept (so J is what the test gave): made up."""
    ch = B.make_channel("dwdx", J, names, cbm=cbm, base_units="m", trans_output=trans_output, row_group=row_group)
    return B.assemble([ch], piston="keep")


def rows(*r):
    return [dict(Name=n, Elements=e, DOFs=d, Modes="", Param="", Channel="dwdx", Dist=dist, Sigma=s, Units=u, Min=mn, Max=mx,
                 Cov="iid", Control=c) for (n, e, d, dist, s, u, mn, mx, c) in r]


def test_kernel_hand_answer():
    # made up: Jk = [[1,0],[0,2],[1,0],[0,2]]: G = diag(2, 8), nw = 4.  Group A = Tx, sigma 3 m: alpha^2 = 2/4, var = 9*0.5 = 4.5.
    # Group B = Ty, sigma 1 m: alpha^2 = 8/4 = 2, var = 2.  Total = sqrt(6.5).
    J = np.array([[1, 0], [0, 2], [1, 0], [0, 2.0]])
    M = toy_model(J, ["Elt 1 Tx", "Elt 1 Ty"])
    spec = B.spec_from_table(rows(("A", "1", "Tx", "normal", 3, "m", NAN, NAN, ""),
                                  ("B", "1", "Ty", "normal", 1, "m", NAN, NAN, "")), M)
    rc = B.cov_budget(M, spec)
    assert M.nw == 4
    np.testing.assert_allclose(M.G, np.diag([2.0, 8.0]), atol=1e-14)
    np.testing.assert_allclose(rc.var, [4.5, 2.0], rtol=1e-14)
    np.testing.assert_allclose(rc.wfe, np.sqrt([4.5, 2.0]), rtol=1e-14)
    assert rc.total == pytest.approx(math.sqrt(6.5), rel=1e-14)
    np.testing.assert_allclose(rc.alpha, np.sqrt([0.5, 2.0]), rtol=1e-14)
    np.testing.assert_allclose(rc.wfe, rc.sigma * rc.alpha, rtol=1e-14)         # WFE = sigma * alpha
    assert rc.total * rc.total == pytest.approx(np.sum(rc.wfe * rc.wfe), rel=1e-14)       # the RSS identity
    assert not rc.controlled and rc.extra == []


def test_cov_equals_mc_on_random_groups():
    rng = np.random.default_rng(7)
    J = rng.standard_normal((500, 20))                      # made up
    names = [f"Elt {e} {d}" for e in (1, 2, 3, 4) for d in ("Tx", "Ty", "Tz", "Rx", "Ry")]
    M = toy_model(J, names)
    spec = B.spec_from_table(rows(("g1", "1 2", "Tx Ty", "normal", 50, "nm", NAN, NAN, ""),
                                  ("g2", "3", "tilt", "normal", 100, "nrad", NAN, NAN, ""),
                                  ("g3", "4", "Tz", "uniform", NAN, "nm", -300, 300, ""),
                                  ("g4", "3", "Tz", "worstcase", NAN, "nm", -200, 200, ""),
                                  ("g5", "1 2 4", "tilt", "normal", 20, "nrad", NAN, NAN, "")), M)
    rc = B.cov_budget(M, spec)
    rm = B.mc_budget(M, spec, ndraw=20000, seed=3)
    np.testing.assert_allclose(rm.wfe, rc.wfe, rtol=0.05)
    assert rm.total == pytest.approx(rc.total, rel=0.05)


def test_uniform_and_worstcase_second_moments():
    # made up: uniform on [-200, 200] nm: h = 200 nm, var = h^2/3; worst case +-200 nm: var = h^2; normal 50 nm: 2500 nm^2
    M = toy_model(np.eye(4), ["Elt 1 Tx", "Elt 1 Ty", "Elt 1 Tz", "Elt 1 Rx"])
    g = lambda dist, sg, mn, mx: NS(name="x", sigma=sg, units="nm", dist=dist, range=[mn, mx], cov="iid", cov_data=None)
    cols = np.array([True, False, False, False])
    h = 200e-9
    cu = B.covariance_model(g("uniform", NAN, -200, 200), M, cols)
    cw = B.covariance_model(g("worstcase", NAN, -200, 200), M, cols)
    cn = B.covariance_model(g("normal", 50, NAN, NAN), M, cols)
    assert cu.var == pytest.approx(h * h / 3, rel=1e-14) and cu.sigma_eng == pytest.approx(200 / math.sqrt(3), rel=1e-13)
    assert cw.var == pytest.approx(h * h, rel=1e-14) and cw.sigma_eng == pytest.approx(200.0, rel=1e-13)
    assert cn.var == pytest.approx((50e-9) * (50e-9), rel=1e-14) and cn.per_eng == pytest.approx(1e-9)
    rng = np.random.default_rng(1)
    for cm in (cu, cw, cn):                                   # the sampler really draws that variance
        x = np.concatenate([cm.sampler(rng) for _ in range(40000)])
        assert x.var() == pytest.approx(cm.var, rel=0.03)
    x = np.concatenate([cw.sampler(rng) for _ in range(100)])
    assert set(np.round(np.abs(x) / h, 9)) == {1.0}           # a worst-case draw sits AT +-h
    with pytest.raises(ValueError, match="needs Min and Max"):
        B.covariance_model(g("uniform", NAN, NAN, NAN), M, cols)


def test_units_class_mixing_and_conversions():
    # made up: nrad on an angle column -> rad; nm on a length column of an mm deck: translation (dwdx) is per SI metre -> metres;
    # a figure column (dwdz) is per BaseUnit -> nm / cbm
    cbm = 1e-3
    J = np.eye(3)
    ch = B.make_channel("dwdx", J[:, :2], ["Elt 3 Rx", "Elt 3 Tz"], cbm=cbm, base_units="mm", trans_output="si")
    cz = B.make_channel("dwdz", J[:, 2:], ["Elt 3 MonZern5"], cbm=cbm, base_units="mm")
    M = B.assemble([ch, cz], piston="keep")
    assert list(M.meta.mode[2:]) == [5.0] and M.meta.channel == ["dwdx", "dwdx", "dwdz"]
    t = B.read_spec([dict(Name="rot", Elements="3", DOFs="Rx", Sigma=50, Units="nrad"),
                     dict(Name="len", Elements="3", DOFs="Tz", Sigma=10, Units="nm"),
                     dict(Name="fig", Elements="3", Modes="4-10", Sigma=10, Units="nm/Zi")])
    spec = B.spec_from_table(t, M)
    assert spec.groups[0].cm.sigma_native == pytest.approx(5e-8, rel=1e-14) and spec.groups[0].cm.cls == "angle"
    assert spec.groups[1].cm.sigma_native == pytest.approx(1e-8, rel=1e-14) and spec.groups[1].cm.cls == "length_si"
    assert spec.groups[2].cm.sigma_native == pytest.approx(1e-5, rel=1e-14) and spec.groups[2].cm.cls == "length_base"
    assert spec.groups[2].selector["channel"] == ["dwdz"]
    bad = B.read_spec([dict(Name="mixed", Elements="3", DOFs="Rx Tz", Sigma=1, Units="nm")])
    with pytest.raises(ValueError, match="mixes unit classes"):
        B.spec_from_table(bad, M)
    with pytest.raises(ValueError, match="unknown angle unit"):
        B.spec_from_table(B.read_spec([dict(Name="r", Elements="3", DOFs="Rx", Sigma=1, Units="nm")]), M)


def test_spec_warnings_orphans_overlap():
    M = toy_model(np.eye(3), ["Elt 1 Tx", "Elt 1 Ty", "Elt 1 Tz"])
    t = B.read_spec(rows(("a", "1", "Tx Ty", "normal", 1, "nm", NAN, NAN, ""),
                         ("b", "1", "Ty", "normal", 1, "nm", NAN, NAN, "")))
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        spec = B.spec_from_table(t, M)
    msgs = [str(x.message) for x in w]
    assert any("claimed by more than one group" in m for m in msgs) and any("claimed by no group" in m for m in msgs)
    assert spec.noverlap == 1 and list(spec.orphans) == [2]
    with pytest.raises(ValueError, match="duplicate group name"):
        B.spec_from_table(B.read_spec(rows(("a", "1", "Tx", "normal", 1, "nm", NAN, NAN, ""),
                                           ("a", "1", "Ty", "normal", 1, "nm", NAN, NAN, ""))), M)


def test_full_and_psd_covariance():
    # made up: J columns (1,1,0,1) and (1,1,1,0): G = [[3,2],[2,3]], nw = 4.  Sigma = [[4,2],[2,4]] (native m^2):
    # var = sum(Sigma .* G)/nw = (4*3 + 2*2*2 + 4*3)/4 = 8.  The same as iid sigma 2 plus the correlation term 2*2*2/4 = 2:
    # an iid group of sigma 2 gives (4*3 + 4*3)/4 = 6, so the correlation matters.
    J = np.array([[1, 1], [1, 1], [0, 1], [1, 0.0]])
    M = toy_model(J, ["Elt 1 Tx", "Elt 1 Ty"])
    cols = np.array([True, True])
    Sig = np.array([[4.0, 2.0], [2.0, 4.0]])
    g = NS(name="f", sigma=NAN, units="m", dist="normal", range=[NAN, NAN], cov="full", cov_data=Sig)
    cm = B.covariance_model(g, M, cols)
    assert cm.type == "full" and cm.per_eng == 1.0 and cm.sigma_native == pytest.approx(2.0)
    spec = NS(groups=[NS(name="f", cols=cols, cm=cm, section="Optics", is_control=False)])
    rc = B.cov_budget(M, spec)
    assert rc.var[0] == pytest.approx(8.0, rel=1e-14) and rc.alpha[0] == pytest.approx(math.sqrt(8.0), rel=1e-14)
    iid = B.covariance_model(NS(name="i", sigma=2.0, units="m", dist="normal", range=[NAN] * 2, cov="iid", cov_data=None),
                             M, cols)
    rci = B.cov_budget(M, NS(groups=[NS(name="i", cols=cols, cm=iid, section="Optics", is_control=False)]))
    assert rci.var[0] == pytest.approx(6.0, rel=1e-14)
    rm = B.mc_budget(M, spec, ndraw=20000, seed=4)
    assert rm.wfe[0] == pytest.approx(rc.wfe[0], rel=0.03)                      # the sampler draws the covariance
    # psd (singular) Sigma = [[1,1],[1,1]] * 4: draws are (z, z) * 2; var = 4*(3+3+2*2)/4 = 10; chol fails for 'full'
    Sp = 4.0 * np.ones((2, 2))
    gp = NS(name="p", sigma=NAN, units="m", dist="normal", range=[NAN] * 2, cov="psd", cov_data=Sp)
    cmp_ = B.covariance_model(gp, M, cols)
    sp = NS(groups=[NS(name="p", cols=cols, cm=cmp_, section="Optics", is_control=False)])
    rcp = B.cov_budget(M, sp)
    assert rcp.var[0] == pytest.approx(10.0, rel=1e-14)
    assert B.mc_budget(M, sp, ndraw=20000, seed=5).wfe[0] == pytest.approx(rcp.wfe[0], rel=0.03)
    with pytest.raises(np.linalg.LinAlgError):
        B.covariance_model(NS(**dict(vars(gp), cov="full")), M, cols)


def test_control_projection_4x2_toy():
    # made up: control column u = (1,1,1,1), error column e = (1,2,3,4).  Pu = I - u u'/4 removes the mean: Pu e = (-1.5,-.5,.5,1.5),
    # |Pu e|^2 = 5, so the error's post-control Gram entry is 5 and alpha^2 = 5/4; the controlled column is nulled; rank 1.
    # WFS row (Eq. 32): alpha^2 = rank/nw = 1/4.
    J = np.column_stack([[1, 2, 3, 4.0], [1, 1, 1, 1.0]])
    M = toy_model(J, ["Elt 1 Tx", "Elt 1 Ty"])
    spec = B.spec_from_table(rows(("err", "1", "Tx", "normal", 2, "m", NAN, NAN, ""),
                                  ("act", "1", "Ty", "normal", 3, "m", NAN, NAN, "WFC")), M,
                             wfs_sigma=(0.5, "m"), act_sigma=[("act", 0.25, "m")])
    ctrl = B._control_mask(True, spec, M)
    assert list(ctrl) == [False, True]
    Gp, ctl = B.project_control(M, ctrl)
    np.testing.assert_allclose(Gp, [[5.0, 0.0], [0.0, 0.0]], atol=1e-13)
    assert ctl.rank == 1 and list(ctl.idx) == [1]
    np.testing.assert_allclose(ctl.T, [[2.5, 1.0]], atol=1e-13)                  # pinv(u) J = (mean e, 1)
    np.testing.assert_allclose(ctl.apply(J), [[-1.5, 0], [-.5, 0], [.5, 0], [1.5, 0]], atol=1e-13)
    rc = B.cov_budget(M, spec, control=ctrl)
    assert rc.controlled
    assert rc.alpha[0] * rc.alpha[0] == pytest.approx(5 / 4, rel=1e-13) and rc.var[0] == pytest.approx(4 * 5 / 4, rel=1e-13)
    assert rc.alpha[1] < 1e-12 and rc.alpha_pre[1] * rc.alpha_pre[1] == pytest.approx(1.0, rel=1e-13)       # actuated: null; pre = |u|^2/4
    assert rc.var_pre[0] == pytest.approx(4 * 30 / 4, rel=1e-13)                              # |e|^2 = 30
    wfs, act = rc.extra
    assert wfs.kind == "wfs" and wfs.alpha * wfs.alpha == pytest.approx(1 / 4, rel=1e-13) and wfs.var == pytest.approx(0.25 * 0.25)
    assert act.kind == "act" and act.alpha == pytest.approx(rc.alpha_pre[1], rel=1e-13)         # unprojected (Eq. 31)
    assert act.var == pytest.approx(0.25 * 0.25 * 1.0, rel=1e-13)
    assert rc.total * rc.total == pytest.approx(rc.var.sum() + wfs.var + act.var, rel=1e-14)
    rm = B.mc_budget(M, spec, ndraw=20000, seed=2, control=ctrl)                # cov == MC on every row, noise too
    assert rm.wfe[0] == pytest.approx(rc.wfe[0], rel=0.04)
    assert rm.extra[0].wfe == pytest.approx(wfs.wfe, rel=0.04) and rm.extra[1].wfe == pytest.approx(act.wfe, rel=0.04)
    assert rm.total == pytest.approx(rc.total, rel=0.04)
    with pytest.raises(ValueError, match="not a control group"):
        B.spec_from_table(B.read_spec(rows(("err", "1", "Tx", "normal", 2, "m", NAN, NAN, ""))), M,
                          act_sigma=[("err", 1, "m")])


def test_the_act_sigma_table_forms_are_one_form():
    """`act_sigma` is a table (Name, Sigma, Units) or rows, as MATLAB's takes: the same records (made up inputs)."""
    J = np.column_stack([[1, 2, 3, 4.0], [1, 1, 1, 1.0]])
    M = toy_model(J, ["Elt 1 Tx", "Elt 1 Ty"])
    T = rows(("err", "1", "Tx", "normal", 2, "m", NAN, NAN, ""), ("act", "1", "Ty", "normal", 3, "m", NAN, NAN, "WFC"))
    s1 = B.spec_from_table(T, M, act_sigma=[("act", 0.25, "m")])
    s2 = B.spec_from_table(T, M, act_sigma=dict(Name=["act"], Sigma=[0.25], Units=["m"]))
    s3 = B.spec_from_table(T, M, act_sigma=[dict(name="act", sigma=0.25, units="m")])
    for s in (s2, s3):
        assert s.act[0].name == s1.act[0].name == "act Actuator" and s.act[0].cm.var == s1.act[0].cm.var == 0.25 * 0.25


def test_metrology_formula_2x2_toy():
    # made up: Jk = I (nw = 2), G = I; both states actuated (T = I).  Drift groups: g1 = state 0 (sigma 1), g2 = state 1 (sigma 2).
    # One gauge H = [1 0] (sees state 0 only), R = 1.  K = X H'/(H X H' + R) = (1/2, 0)'.  Q = I - K H = diag(1/2, 1).
    # post g1 = 1 * (1/2)^2 / nw = 0.125; g2 is unseen: it passes UNCORRECTED, post = pre = 4/2 = 2;
    # gauge row: R * B / nw with B = K'K = 1/4: 0.125.  total_post = sqrt(0.125 + 2 + 0.125) = 1.5; total_pre = sqrt(0.5 + 2).
    M = toy_model(np.eye(2), ["Elt 1 Tx", "Elt 1 Ty"])
    dsp = B.spec_from_table(B.read_spec(rows(("g1", "1", "Tx", "normal", 1, "m", NAN, NAN, ""),
                                             ("g2", "1", "Ty", "normal", 2, "m", NAN, NAN, ""))), M)
    H = np.array([[1.0, 0.0]])
    rt = B.project_met(M, dsp, H, 1.0, control=np.array([True, True]))
    np.testing.assert_allclose(rt.K, [[0.5], [0.0]], atol=1e-14)
    np.testing.assert_allclose(rt.Q, np.diag([0.5, 1.0]), atol=1e-14)
    np.testing.assert_allclose(rt.var_pre, [0.5, 2.0], rtol=1e-14)
    np.testing.assert_allclose(rt.var_post, [0.125, 2.0], rtol=1e-14)
    assert rt.extra[0].kind == "met" and rt.extra[0].var == pytest.approx(0.125, rel=1e-14)
    assert rt.total_post == pytest.approx(1.5, rel=1e-14) and rt.total_pre == pytest.approx(math.sqrt(2.5), rel=1e-14)
    # the posterior of run_met.m: X - X H'(H X H' + R)^-1 H X = diag(1/2, 4); every state actuated: sum of rows = sqrt(trace(post G)/nw)
    np.testing.assert_allclose(rt.post, np.diag([0.5, 4.0]), atol=1e-14)
    assert rt.total_post == pytest.approx(math.sqrt(np.trace(rt.post @ M.G) / M.nw), rel=1e-14)       # Joseph: noise row included
    # no actuators: the estimate corrects nothing, post == pre (app/mmacos/src/+macos/+budget/project_met.m:23-27)
    r0 = B.project_met(M, dsp, H, 1.0)
    np.testing.assert_allclose(r0.wfe_post, r0.wfe_pre, rtol=1e-14)
    assert r0.extra[0].wfe == 0.0
    # no gauges seeing anything: the seen group's post rises to its pre value (the must-fail leg)
    r1 = B.project_met(M, dsp, 0 * H, 1.0, control=np.array([True, True]))
    np.testing.assert_allclose(r1.wfe_post, r1.wfe_pre, rtol=1e-14)
    # the Monte Carlo of the loop agrees
    rm = B.mc_met(M, dsp, H, 1.0, control=np.array([True, True]), ndraw=20000, seed=4)
    assert rm.total_post == pytest.approx(rt.total_post, rel=0.03)
    np.testing.assert_allclose(rm.wfe_post, rt.wfe_post, rtol=0.04)
    assert rm.extra[0].wfe == pytest.approx(rt.extra[0].wfe, rel=0.04)


def harvest_channel(seed=5, nw=400, trans="si", cbm=1e-3, nan_row=None, nfields=2):
    rng = np.random.default_rng(seed)
    dofs = ("Rx", "Ry", "Rz", "Tx", "Ty", "Tz")
    names = [f"Elt {e} {d}" for e in (3, 4) for d in dofs]
    J = rng.standard_normal((nw, 12))
    if nan_row is not None:
        J[nan_row, :] = np.nan
    rg = np.repeat(np.arange(nfields), nw // nfields)
    return B.make_channel("dwdx", J, names, cbm=cbm, base_units="mm", trans_output=trans, row_group=rg, w0=rng.standard_normal(nw))


def test_assemble_trans_per_metre_base_equals_si():
    # made up: a 'base' harvest (translations per BaseUnit) must give the SAME model as its per-SI-metre twin
    # (`app/mmacos/tests/tBudgetKernel.m:600-633`); app/mmacos/src/+macos/dwdx_trans_per_metre.m:22-53
    si = harvest_channel(trans="si")
    bu = harvest_channel(trans="base")
    t = bu.dof >= 3
    bu.J[:, t] = bu.J[:, t] * bu.cbm                                  # per BaseUnit
    Ms, Mb = B.assemble([si], piston="keep"), B.assemble([bu], piston="keep")
    np.testing.assert_allclose(Mb.J, Ms.J, rtol=1e-12)
    assert Mb.trans_output == "si"
    # and the budgets agree; without the conversion the translation groups would be 1/cbm too small
    t1 = B.read_spec([dict(Name="Dec", Elements="all", DOFs="decenter", Sigma=100, Units="nm")])
    rs = B.cov_budget(Ms, B.spec_from_table(t1, Ms))
    rb = B.cov_budget(Mb, B.spec_from_table(t1, Mb))
    assert rb.total == pytest.approx(rs.total, rel=1e-12)
    Mn = B.assemble([bu], piston="keep", trans_per_metre=False)
    assert B.cov_budget(Mn, B.spec_from_table(t1, Mn)).total == pytest.approx(rs.total * 1e-3, rel=1e-10)


def test_assemble_piston_and_nan_rows():
    ch = harvest_channel(nan_row=7)                               # made up
    M = B.assemble([ch], piston="remove")
    assert M.nw == 399 and not M.keep[7] and M.opd_piston == "removed" and M.G.shape == (12, 12)
    # every field's finite rows have zero mean in every column (app/mmacos/src/+macos/piston.m:76-84)
    for f in (0, 1):
        r = (ch.row_group == f) & M.keep
        np.testing.assert_allclose(M.J[r].mean(axis=0), 0.0, atol=1e-12)
    Mk = B.assemble([harvest_channel(nan_row=7)], piston="keep")
    assert Mk.opd_piston == "kept" and np.abs(Mk.J[Mk.keep & (ch.row_group == 0)].mean(axis=0)).max() > 1e-3
    # a channel already piston-free is not filtered twice
    ch2 = harvest_channel()
    ch2.opd_piston = "removed"
    np.testing.assert_array_equal(B.assemble([ch2], piston="remove").J, B.assemble([harvest_channel()], piston="keep").J)
    assert B.assemble([harvest_channel()], piston="remove").opd_piston == "removed"
    with pytest.raises(NotImplementedError):
        B.assemble([harvest_channel()], metric="spot")


def test_image_motion_removes_exactly_the_basis():
    nw, nf = 120, 2                                                    # made up
    rng = np.random.default_rng(11)
    rg = np.repeat(np.arange(nf), nw // nf)
    Bm = rng.standard_normal((2, nw))                                  # a per-row basis (field 0 and field 1 differ)
    A = [np.column_stack([np.ones(60), Bm[0, f * 60:(f + 1) * 60], Bm[1, f * 60:(f + 1) * 60]]) for f in (0, 1)]
    orth = rng.standard_normal((nw, 1))
    for f in (0, 1):                                                   # a column orthogonal to [1, b1, b2] in each field
        s = slice(f * 60, (f + 1) * 60)
        orth[s, 0] -= A[f] @ np.linalg.lstsq(A[f], orth[s, 0], rcond=None)[0]
    pure = np.zeros((nw, 1))                                           # exactly 3 nm of constant + 2 b1 - 5 b2 in each field
    for f in (0, 1):
        pure[f * 60:(f + 1) * 60, 0] = A[f] @ np.array([3.0, 2.0, -5.0]) * (f + 1)
    J = np.hstack([pure, orth, pure + orth])
    ch = B.make_channel("dwdx", J, ["Elt 1 Tx", "Elt 1 Ty", "Elt 1 Tz"], cbm=1.0, base_units="m", trans_output="si", row_group=rg)
    off = B.assemble([ch], piston="remove")                            # default: the library's behaviour, no image motion
    assert not off.image_motion and np.abs(off.J[:, 0]).max() > 1.0    # tilt-like column untouched beyond piston
    on = B.assemble([ch], piston="remove", image_motion=Bm)
    assert on.image_motion
    np.testing.assert_allclose(on.J[:, 0], 0.0, atol=1e-12)            # exactly the basis is gone
    np.testing.assert_allclose(on.J[:, 1], orth[:, 0], atol=1e-12)     # and nothing else
    np.testing.assert_allclose(on.J[:, 2], orth[:, 0], atol=1e-12)
    for f in (0, 1):
        s = slice(f * 60, (f + 1) * 60)
        np.testing.assert_allclose(A[f].T @ on.J[s], 0.0, atol=1e-10)  # every column orthogonal to [1, b1, b2] per field
    d = B.assemble([ch], piston="remove", image_motion={0: Bm[:, :60], 1: Bm[:, 60:]})   # the per-field dict form
    np.testing.assert_allclose(d.J, on.J, atol=1e-12)
    with pytest.raises(ValueError, match="image_motion basis must be"):
        B.assemble([ch], image_motion=Bm[:, :10])
    t = B.read_spec([dict(Name="all", Elements="1", DOFs="Tx Ty Tz", Sigma=1, Units="m")])
    assert B.cov_budget(on, B.spec_from_table(t, on)).total < 0.7 * B.cov_budget(off, B.spec_from_table(t, off)).total


VN = ("Name", "Elements", "DOFs", "Modes", "Param", "Channel", "Dist", "Sigma", "Units", "Min", "Max", "Cov", "Control", "Section")


def two_stage(seed=15):
    """Made up: the synthetic of `app/mmacos/tests/tBudgetKernel.m` (the kernel with both stages): an mm deck, sections."""
    ch = harvest_channel(seed=seed, nw=400, trans="si", nfields=1)
    M = B.assemble([ch], piston="keep")
    T = [dict(zip(VN, r)) for r in (
        ("E3 Tilt", "3", "tilt", "", "", "dwdx", "normal", 50, "nrad", NAN, NAN, "iid", "WFC", "Primary"),
        ("E3 Despace", "3", "despace", "", "", "dwdx", "uniform", NAN, "nm", -200, 200, "iid", "", "Primary"),
        ("E4 Decenter", "4", "decenter", "", "", "dwdx", "normal", 100, "nm", NAN, NAN, "iid", "WFC", "Secondary"))]
    spec = B.spec_from_table(T, M, wfs_sigma=(3, "nm"), act_sigma=[("E3 Tilt", 0.5, "nrad"), ("E4 Decenter", 1, "nm")])
    D = [dict(zip(VN, r)) for r in (
        ("E3 Tilt", "3", "tilt", "", "", "dwdx", "normal", 5, "nrad", NAN, NAN, "iid", "", "Primary"),
        ("E4 Decenter", "4", "decenter", "", "", "dwdx", "normal", 20, "nm", NAN, NAN, "iid", "", "Secondary"),
        ("E4 Tilt", "4", "tilt", "", "", "dwdx", "normal", 10, "nrad", NAN, NAN, "iid", "", ""))]
    dspec = B.spec_from_table(D, M)
    rng = np.random.default_rng(16)
    H = np.zeros((6, 12))
    H[:, 9:11] = rng.standard_normal((6, 2))                           # the gauges see E4 Tx, Ty
    met = dict(drift=dspec, H=H, R=(1e-10) * (1e-10) * np.eye(6), gauge_units="nm", gauge_per_eng=1e-9)
    ctrl = spec.groups[0].cols | spec.groups[2].cols
    return M, spec, met, ctrl


def test_coef_and_rollup_carry_the_habex_arithmetic():
    # made up inputs: per line sigma * coef reproduces each WFE column (E = C*D, F = C*E, I = G*G', J = G*H'), line total =
    # hypot(post WFC, post MET), coef.total = both stages RSS'd, the summary rows
    M, spec, met, ctrl = two_stage()
    rc = B.cov_budget(M, spec, control=ctrl, met=met)
    coef = B.to_coef(rc, M, spec)
    kinds = sorted(set(coef[k]["kind"] for k in coef.order))
    assert kinds == ["act", "drift", "error", "met", "wfs"]
    for k in coef.order:
        c = coef[k]
        v = [c[f] for f in ("alpha", "alpha_post", "alpha_met", "alpha_met_post", "coef_pre", "coef_post", "coef_met", "coef_met_post")]
        assert np.all(np.isfinite(v)), c["name"]
        assert c["sigma_eng"] * c["coef_pre"] == pytest.approx(c["wfe_pre"], abs=1e-12 * (1 + c["wfe_pre"]))
        assert c["sigma_eng"] * c["coef_post"] == pytest.approx(c["wfe"], abs=1e-12 * (1 + c["wfe"]))
        assert c["sigma_drift"] * c["coef_met_post"] == pytest.approx(c["wfe_met_post"], abs=1e-12 * (1 + c["wfe_met_post"]))
        if c["kind"] in ("error", "drift"):
            assert c["sigma_drift"] * c["coef_met"] == pytest.approx(c["wfe_met"], abs=1e-12 * (1 + c["wfe_met"]))
        assert c["total"] == pytest.approx(math.hypot(c["wfe"], c["wfe_met_post"]), rel=1e-12)
    tonm = M.cbm * 1e9
    assert coef.total == pytest.approx(rc.total_all * tonm, rel=1e-12)
    assert coef.total == pytest.approx(math.hypot(coef.total_post_wfc, coef.total_post_met), rel=1e-12)
    assert coef["E3_Tilt"]["sigma_eng"] == pytest.approx(50, rel=1e-12)
    assert coef["E3_Despace"]["sigma_eng"] == pytest.approx(200 / math.sqrt(3), rel=1e-12)
    assert coef["E3_Tilt"]["sigma_drift"] == pytest.approx(5, rel=1e-12)
    assert coef["E3_Tilt_Actuator"]["sigma_drift"] == pytest.approx(0.5, rel=1e-12)             # both stages
    assert coef["Metrology_Gauge_Noise"]["sigma_drift"] == pytest.approx(0.1, rel=1e-12)
    assert coef["WFS_Sensing_Error"]["coef_post"] == pytest.approx(math.sqrt(np.linalg.matrix_rank(M.Jk[:, ctrl]) / M.nw), rel=1e-12)
    T = B.rollup(rc, cbm=M.cbm, coef=coef, design_wfe=12, requirement=30)
    row = lambda nm: T.find(nm, "summary")
    kinds_col = np.array(T["Kind"])
    lines = kinds_col != "summary"
    sec = np.array(T["Section"])
    tot = np.array(T["Total_nm"], float)
    pay = math.hypot(coef.total, 12)
    assert tot[row("TOTAL")] == pytest.approx(coef.total, rel=1e-12)
    assert tot[row("Payload WFE")] == pytest.approx(pay, rel=1e-12)
    assert tot[row("WFE Margin")] == pytest.approx(1 - pay / 30, rel=1e-12)
    inP = lines & (sec == "Primary")
    assert np.array(T["Post_WFC_nm"], float)[row("Primary WFE")] == pytest.approx(
        math.sqrt(np.sum(np.array(T["Post_WFC_nm"], float)[inP] ** 2)), rel=1e-12)
    assert tot[row("Everything Else")] == pytest.approx(math.sqrt(np.sum(tot[lines & (sec != "Primary")] ** 2)), rel=1e-12)
    assert T["Units"][row("WFE Margin")] == "fraction"
    # no control, no metrology: post == pre, met == pre, total is the uncontrolled one
    rc0 = B.cov_budget(M, spec)
    c0 = B.to_coef(rc0, M, spec)
    assert c0["E3_Tilt"]["alpha_post"] == c0["E3_Tilt"]["alpha"] and c0["E3_Tilt"]["alpha_met_post"] == c0["E3_Tilt"]["alpha"]
    assert c0.total == pytest.approx(rc0.total * tonm, rel=1e-12)
    # the metrology stage on the same model: cov == MC
    rmm = B.mc_met(M, met["drift"], met["H"], met["R"], control=ctrl, act=spec.act, ndraw=4000, seed=6)
    assert rmm.total_post == pytest.approx(rc.met.total_post, rel=0.08)


def test_csv_table_roundtrip(tmp_path):
    M, spec, met, ctrl = two_stage()                                   # made up
    rc = B.cov_budget(M, spec, control=ctrl)
    coef = B.to_coef(rc, M, spec)
    T = B.rollup(rc, mc=B.mc_budget(M, spec, ndraw=50, control=ctrl), cbm=M.cbm, coef=coef)
    p = str(tmp_path / "t.csv")
    B.write_csv(T, p)
    head, rows_ = B.read_csv(p)
    assert head[:5] == ["Section", "Name", "Kind", "Sigma", "Units"] and head[-1] == "MC_Post_WFC_nm"
    assert len(rows_) == len(T)
    tot = [r for r in rows_ if r[1] == "TOTAL"][0]
    assert float(tot[head.index("Total_nm")]) == pytest.approx(coef.total, rel=1e-14)
    assert [r for r in rows_ if r[1] == "Design WFE"][0][head.index("Post_WFC_nm")] == "NaN"   # writetable's NaN
    # a table back from the CSV through read_spec
    sp = tmp_path / "spec.csv"
    sp.write_text("name,Elements,dofs,SIGMA,units,dist\nE3 Tilt,3,tilt,50,nrad,normal\nE4 Dec,4,decenter,100,nm,\n")
    t = B.read_spec(str(sp))
    assert t.rows[0]["Sigma"] == 50.0 and t.rows[1]["DOFs"] == "decenter" and np.isnan(t.rows[0]["Min"]) and not t.has_section
    sps = B.spec_from_table(t, M)
    assert sps.groups[0].cm.sigma_native == pytest.approx(5e-8) and sps.groups[1].cm.sigma_native == pytest.approx(1e-7)


def test_suggest_groups_units():
    # `app/mmacos/tests/tRunBudget.m:71-93`: every suggested group of angle DOFs carries an angle unit (made up Jacobian)
    M, *_ = two_stage()
    T = B.suggest_groups(M)
    assert len(T.rows) == 8                                            # 2 elements x (tilt, clock, decenter, despace)
    for r in T.rows:
        assert (r["Units"] == "nrad") == (r["DOFs"] in ("tilt", "clock")), r
    B.spec_from_table(T, M)                                            # and the table runs


def test_run_budget_end_to_end_and_files(tmp_path):
    M, spec, met, ctrl = two_stage()                                   # made up inputs
    ch = harvest_channel(seed=15, nw=400, trans="si", nfields=1)
    tbl = [dict(zip(VN, r)) for r in (
        ("E3 Tilt", "3", "tilt", "", "", "dwdx", "normal", 50, "nrad", NAN, NAN, "iid", "WFC", "Primary"),
        ("E3 Despace", "3", "despace", "", "", "dwdx", "uniform", NAN, "nm", -200, 200, "iid", "", "Primary"),
        ("E4 Decenter", "4", "decenter", "", "", "dwdx", "normal", 100, "nm", NAN, NAN, "iid", "WFC", "Secondary"),
        ("E4 Tilt", "4", "tilt", "", "", "dwdx", "normal", 20, "nrad", NAN, NAN, "iid", "", "Secondary"))]
    lines = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", B.BudgetWarning)
        art = B.run_budget([ch], tbl, name="syn", out_dir=str(tmp_path), control=True, wfs_sigma=(3, "nm"),
                           act_sigma=[("E3 Tilt", 0.5, "nrad"), ("E4 Decenter", 1, "nm")], met=met, ndraw=1500,
                           design_wfe=12, requirement=30, piston="keep", say=lines.append)
    for suf in ("_budget.csv", "_budget.npz", "_budget.mat", "_budget_report.txt", "_budget_wb.json"):
        assert os.path.isfile(tmp_path / ("syn" + suf)), suf
    assert art.cov.total == pytest.approx(art.mc.total, rel=0.1)
    assert art.cov.met.total_post == pytest.approx(art.mc_met.total_post, rel=0.1)
    txt = "\n".join(lines)
    for tag in ("[1] assembled syn", "[2] spec: 4 group rows", "[3] control:", "[3b] metrology:", "[4] covariance total",
                "[4b] post-metrology", "[5] Total WFE", "wrote ", "artifacts: syn_budget."):
        assert tag in txt, tag
    rep = (tmp_path / "syn_budget_report.txt").read_text()
    assert "MACOS error budget: syn" in rep and "TOTAL (RSS)" in rep and "metrology stage (iSeq = 2)" in rep
    z = np.load(tmp_path / "syn_budget.npz", allow_pickle=True)
    assert float(z["coef_total"]) == pytest.approx(art.coef.total, rel=1e-14) and z["J"].shape == (400, 12)
    m = scipy.io.loadmat(str(tmp_path / "syn_budget.mat"), squeeze_me=True, struct_as_record=False)
    assert float(m["total"]) == pytest.approx(art.coef.total, rel=1e-14) and "E3_Tilt" in m
    wb = json.loads((tmp_path / "syn_budget_wb.json").read_text())
    assert wb["total"] == pytest.approx(art.coef.total, rel=1e-14) and wb["requirement"] == 30 and len(wb["lines"]) == len(art.coef.order)
    # no spec: suggest_groups proposes one and the budget still runs; uncontrolled: no extra rows
    a2 = B.run_budget([ch], None, name="nospec", out_dir=str(tmp_path), ndraw=100, say=lambda s: None)
    assert a2.cov.extra == [] and a2.total_nm > 0
    # a Monte Carlo that disagrees is reported (here: a tolerance that cannot be met)
    with pytest.warns(B.BudgetWarning, match="cov vs MC total disagree"):
        B.run_budget([ch], tbl, name="tol", out_dir=str(tmp_path), ndraw=5, mc_tol=1e-9, say=lambda s: None, write=False,
                     piston="keep")


def test_the_name_and_the_folder_come_from_a_sens_mat_path_as_matlabs(rec, tmp_path):
    """`run_budget.m:194-205` `names_`: given a file `<name>_sens.mat` the base name drops `_sens` and the files go beside it; with
    nothing, 'budget' in the working folder (made up wrapper of the record's harvest)."""
    H = rec["ref_harvest"]
    p = tmp_path / "wrapped_sens.mat"
    scipy.io.savemat(str(p), {"ox": {k: v for k, v in H.items() if k not in ("kind", "channel_names", "field_names")} | dict(
        kind=np.array(H["kind"], dtype=object).reshape(-1, 1), channel_names=np.array(H["channel_names"], dtype=object).reshape(-1, 1))})
    art = run_budget(str(p), None, ndraw=0, say=lambda s: None)
    assert art.csv == str(tmp_path / "wrapped_budget.csv") and os.path.isfile(art.csv) and os.path.isfile(art.report)
    assert B._names({"ox": 1}, None, None) == ("budget", os.getcwd())
    assert B._names(str(p), "mine", str(tmp_path / "x")) == ("mine", str(tmp_path / "x"))


def test_the_control_option_forms_are_matlabs():
    """`run_budget.m:207-220` `control_mask_` (made up spec): false and a numeric scalar give none, true the union of the groups
    tagged Control, a logical array is taken as given."""
    M = toy_model(np.eye(3), ["Elt 1 Tx", "Elt 1 Ty", "Elt 1 Tz"])
    spec = B.spec_from_table(rows(("a", "1", "Tx", "normal", 1, "m", NAN, NAN, "WFC"), ("b", "1", "Ty", "normal", 1, "m", NAN, NAN, ""),
                                  ("c", "1", "Tz", "normal", 1, "m", NAN, NAN, "")), M)
    assert B._control_mask(False, spec, M) is None and B._control_mask(None, spec, M) is None and B._control_mask(1, spec, M) is None
    assert list(B._control_mask(True, spec, M)) == [True, False, False]
    assert list(B._control_mask([False, True, True], spec, M)) == [False, True, True]


def test_the_report_writes_matlabs_nan_and_infinity():
    """`%12.4g` of MATLAB prints NaN and the infinities as `NaN`, `Inf`, `-Inf`."""
    assert B._g(float("nan"), 6) == "   NaN" and B._g(float("inf"), 6) == "   Inf" and B._g(-float("inf"), 6) == "  -Inf"
    assert B._g(5e-8, 12) == "       5e-08" and B._g(3.2271e-8, 12) == "   3.227e-08"


# ================================================================================================ deliberate breaks
def _breaks_ready(rec):
    return B.channels_from_matlab(rec["ref_harvest"])


def _differs(d, tiny=1e-6):
    """A break is seen when some difference from the record is far above any machine's rounding."""
    return max(d.values()) > tiny


def test_the_piston_removal_skipped_in_assemble_is_caught(rec, monkeypatch):
    """Deliberate break (the piston step of `assemble` skipped): the assembled Jacobian is not the record's: the check names it."""
    monkeypatch.setattr(B, "_remove_rows", lambda D, g: D)
    M = B.assemble(_breaks_ready(rec))
    assert M.opd_piston == "removed"                               # the stamp still claims it
    d = {}
    d["J"] = float(np.linalg.norm(M.J[M.keep] - rec["ref_model"]["J"][np.asarray(rec["ref_model"]["keep"], bool)]) /
                   np.linalg.norm(rec["ref_model"]["J"][np.asarray(rec["ref_model"]["keep"], bool)]))
    assert _differs(d)
    if not measuring():
        with pytest.raises(AssertionError):
            check_assemble(M, rec["ref_model"])


def test_the_control_projection_left_out_of_cov_budget_is_caught(rec, model, specs, monkeypatch):
    """Deliberate break (the control projection left out: cov_budget uses the unprojected Gram): the post-control entries are the
    pre-control ones, thousands of times the record's."""
    orig = B.project_control
    monkeypatch.setattr(B, "project_control", lambda M, c: (M.G, orig(M, c)[1]))
    rc = B.cov_budget(model, specs.spec, control=specs.ctrl)
    ml_ = np.asarray(rec["ref_cov"]["rc"]["wfe"], float)
    nul = _is_null_role(specs.spec)
    assert np.max(np.abs(np.asarray(rc.wfe)[nul] - ml_[nul])) / ml_.max() > 1e-3
    if not measuring():
        with pytest.raises(AssertionError):
            check_cov(rc, rec["ref_cov"], nul)


def test_a_groups_units_conversion_dropped_is_caught(rec, model, monkeypatch):
    """Deliberate break (the units conversion of the groups dropped: a sigma in nrad or nm is taken as the native unit): the models
    of the groups are not the record's."""
    monkeypatch.setattr(B, "_to_native", lambda x, units, cls, cbm: x)
    T, act, wfs = e5hex1_spec()
    spec = B.spec_from_table(T, model, wfs_sigma=wfs, act_sigma=act)
    ml_ = np.array([float(r["cm"]["sigma_native"]) for r in rec["ref_spec"]["spec"]["groups"]])
    py = np.array([g.cm.sigma_native for g in spec.groups])
    assert np.max(np.abs(py / ml_ - 1)) > 1e-3
    if not measuring():
        with pytest.raises(AssertionError):
            own("spec.cm.sigma_native", py, ml_)
