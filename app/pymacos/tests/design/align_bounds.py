"""The bounds of every number measured AFTER `Telescope.align_focal_plane`, in one place (a ruling of this port; the tests
of the class, of the helpers and of the templates import them).

`align_focal_plane` puts the detector on the plane fitted to the fields' best foci.  Since 2026-12-27 its arithmetic is
MATLAB's to the last bit but for one step: the two long products over the rays of a field (`D*D.'`, a transpose written
in the product, and `D*s`) are reproduced (`pymacos.design.mlab.mtimes`, ref/mlab/README.md) and so is the 3 x 3 solve; the
detector's NORMAL is the third singular vector of the foci about their mean (`svd`: not reproduced).

**On the machine whose engine gives MATLAB's rays to the last bit** (`d5_cases.strict()`), measured 2026-12-27 on the
fifteen recorded alignments, the six recorded reports of the helpers and the four templates that align (every bound
of this file switched off): the foci are MATLAB's (one last bit of one component in 2 alignments of 15), the normal
differs by 8.6e-15 at most.  What is measured on the detector after that:

| what | largest difference measured | bound |
|---|---|---|
| focal length, focal ratio, plate scale | 7.8e-13 relative | RTOL |
| the last mirror's angles of incidence | 2.4e-10 relative (4.7e-12 degrees on 0.02) | RTOL |
| the Strehl ratio; a wavefront rms of thousands of waves | 4.2e-10 relative; 4.5e-14 relative | RTOL |
| an optical path, a ray's place, a body radius, a footprint, the normal's components | 1.4e-14 m (one last bit of a path of 64 to 128 m) | ATOL, metres or no unit |
| a wavefront rms in waves, where it is small | 2.6e-10 | ATOL_WFE_WAVES |
| a wavefront peak to valley, waves | 2.8e-8: two last bits of the path at the two extreme rays, at 0.5 um | ATOL_PV_WAVES |
| the detector's tilt from the chief ray, degrees | 1.48e-6: two last bits of a cosine next to 1 (2.6e-13 where the tilt is not zero) | ATOL_TILT_DEG |

**On another machine** the engine's rays differ from MATLAB's stored ones (2.3e-13 m on an Apple-silicon Mac), a
focus by about as much, and the normal by that over the foci's spread (8e-4 m): 1e-9.  The second values below are
the ones this machine needed while its own foci differed from MATLAB's by 1e-13 m (before the products were
reproduced: focal length 2.4e-10 relative, a footprint 9.9e-9 relative, peak to valley 5.7e-8 waves).  They are NOT
measured on another machine.

A number passes when |a - b| <= ATOL + RTOL * max(|a|, |b|), ATOL in the number's own unit.  The bounds apply ONLY to
numbers the detector's place enters; every other number of a call after the alignment is compared as before it.
Each bound is the smallest of 1, 2, 5 x 10^k that is at least ten times the measured value."""
import re

import d5_cases

STRICT = d5_cases.strict()

RTOL_AFTER_ALIGN = 5e-9 if STRICT else 1e-7
ATOL_AFTER_ALIGN = 2e-13 if STRICT else 1e-9                # metres, and numbers without a unit
ATOL_AFTER_ALIGN_WFE_WAVES = 5e-9                           # a wavefront rms in waves (both kinds of machine)
ATOL_AFTER_ALIGN_PV_WAVES = 5e-7 if STRICT else 1e-6        # a wavefront peak to valley in waves
ATOL_AFTER_ALIGN_TILT_DEG = 2e-5                            # the detector's tilt, degrees (both kinds of machine)


KINDS = {"m": ATOL_AFTER_ALIGN, "wfe": ATOL_AFTER_ALIGN_WFE_WAVES, "pv": ATOL_AFTER_ALIGN_PV_WAVES,
         "tilt": ATOL_AFTER_ALIGN_TILT_DEG}


def atol_after_align(name, kind=None):
    """The absolute bound for the field called `name` (the last part of its label, an index dropped): a name that
    ends in `_m` is in metres whatever else it says; `...tilt_deg` is the detector's tilt; `pv_...`, `..._pv_...` a
    peak to valley in waves; `wfe...`, `rms_...` an rms in waves; anything else ATOL_AFTER_ALIGN.  A variable whose
    name does not say what it is (a template's `pj`, `wt`) is given its `kind` by the test: one of KINDS
    (`"m"`, `"wfe"`, `"pv"`, `"tilt"`), which then decides."""
    if kind is not None:
        return KINDS[kind]
    last = re.sub(r"\[\d+\]$", "", name.split(".")[-1])
    if last.endswith("_m"):
        return ATOL_AFTER_ALIGN
    if "tilt_deg" in last:
        return ATOL_AFTER_ALIGN_TILT_DEG
    if last == "pv" or last.startswith("pv_") or "_pv_" in last or last.endswith("_pv"):
        return ATOL_AFTER_ALIGN_PV_WAVES
    if last.startswith("wfe") or last.startswith("rms_"):
        return ATOL_AFTER_ALIGN_WFE_WAVES
    return ATOL_AFTER_ALIGN


# ---- the bounds of the numbers that depend on the engine's rays, on a machine whose rays are not MATLAB's (B38b) -------
# Each is a `Tol(value on another machine, strict=what the test holds on the strict machine)`: `float(X)` is the other
# machine's value; `X.strict` is the strict machine's, or None where the test keeps its own rule there (an equality, or
# the fits' relative bounds of d6_cases).  Nothing here changes what a test holds on the strict machine.  The cause numbers
# are those of SPEC_B38b section 1: 1 ray noise (a number made directly from the rays of a given design), 2 the exit pupil
# (two nearly parallel chief rays), 3 a tie (two fields of nearly equal rms swap places), 4 a step of a label's leader, 5 a
# solve's path.  "Measured" is the largest difference seen on one Apple-silicon Mac, 2026-12-27 (the probes).
Tol = d5_cases.Tol

ATOL_RMS_WAVES = Tol(2e-8, strict=None)       # cause 1.  Every rms of a wavefront of a given design (`wfe_raw`, `wfe_tilt`, `rms_*`
#                                               of `design_report` and `wfe_field_diag`; after an alignment too).  Measured 3.2e-9 waves.
RTOL_WAVE = Tol(1e-9, strict=None)            # cause 1.  The relative term of every rms and peak-to-valley bound above: `abs <=
#                                               ATOL + RTOL_WAVE * |MATLAB's value|` (a wavefront of thousands of waves: `sz_tma`).
#                                               Measured 2.1e-10 relative (5.7e-07 waves absolute), one Apple-silicon Mac, 2026-12-27.
ATOL_PV_WAVES = Tol(2e-7, strict=None)        # cause 1.  `pv_*` of `wfe_field_diag`; `wfe_pv_*` of `design_report` in the rows whose
#                                               ring is 0.  Measured 3.7e-8 waves.
RTOL_PV_RING = Tol(5e-2, strict=None)         # cause 3.  `wfe_pv_raw`, `wfe_pv_tilt` of `design_report` in the rows whose ring is not 0:
#                                               relative to MATLAB's value.  Measured 8.7e-3 (`tma_fold` row 4: 0.00899039 on Linux,
#                                               0.00891249 on the Mac).  A row whose peak to valley is below ATOL_PV_WAVES may differ by
#                                               that absolute bound instead: a relative bound means nothing there (`cass`: 1.4e-9 on 1.7e-8).
ATOL_STREHL_RAYS = Tol(2e-7, strict=None)          # cause 1.  `strehl`.  Measured 2.2e-8.
ATOL_FP_TILT_DEG = Tol(ATOL_AFTER_ALIGN_TILT_DEG, strict=None)   # cause 1.  `fp_tilt_deg`: degrees.  Measured 8.5e-7 (MATLAB's 0 on `cass`).
RTOL_RAY_LENGTH = Tol(1e-11, strict=0.0)      # cause 1.  A length made of the rays: `r_beam`, `r_body` of `packaging_report` after
ATOL_RAY_LENGTH_M = Tol(1e-13, strict=0.0)    #           `realize_apertures`; the zone radii of `field_zone_lmon` and `info["zone"]`.
#                                               Relative, with this absolute floor in metres.  Measured 2.05e-13 relative (`sz_tma`).
RTOL_FIT_COEF_TRIAL1 = Tol(1e-7, strict=2e-15)  # cause 1.  A wavefront fit coefficient: trial 1 of the fold searches (`linear_astig_m` at the
#                                               start tilt), relative to the largest |MATLAB reading|.  Measured 5.6e-9.
RTOL_FOLD_TILT_LATER = Tol(1e-6, strict=2e-15)  # cause 5.  Trials 2 and later of `fold_secant` (a short well-conditioned search): a tilt,
RTOL_FOLD_READING_LATER = Tol(1e-6, strict=2e-15)  #         relative to MATLAB's; a reading, relative to the largest |MATLAB reading|.
#                                               Measured 1.3e-8 (tilt) and 4e-8 (reading).
ATOL_RECIPE_POLE_M = Tol(1e-3, strict=None)   # cause 5.  `centered.state.spec.elt.Vpt`, `section.state.spec.elt.Vpt` of test_d6h2_recipe.py: a
#                                               decenter the merit does not determine below a fraction of a millimetre (0.3 of scale before).
#                                               Absolute, metres.  Measured 2.2e-4.
RTOL_RECIPE_STATE = Tol(3e-3, strict=None)    # cause 5.  Every number of the state after `tma_conic_recipe` (a SOLVED design: spec and deck):
#                                               within this of the array's largest |MATLAB value|, or within ATOL_RECIPE_POLE_M absolute.
#                                               Measured on one Apple-silicon Mac, 2026-12-27: KcElt 7.7e-4 relative, KrElt 5.5e-4, Vpt 2.3e-4 m
#                                               absolute on an array of 4e-4 m.
RTOL_CONFOCAL_STATE = Tol(3e-5, strict=None)  # cause 5.  The confocal start's zone radii (`info["zone"]`), `lmon` / `lMon` and `ZernCoef` of the
ATOL_CONFOCAL_COEF_M = 1e-11                  # with it for a deck line of ZernCoef: a line of coefficients of 2e-9 m differed by
                                              # 6.6e-13 m (3e-4 of the line, 6e-8 of the surface's largest coefficient): a ruling of this port
#                                               returned state: relative to |MATLAB's value|.  Measured, one Apple-silicon Mac, 2026-12-27:
#                                               ZernCoef 6.6e-6, lmon 3.1e-9, zone 3.4e-11.  (The zone radii of `field_zone_lmon` on a GIVEN
#                                               design keep RTOL_RAY_LENGTH.)
RTOL_XP_OF_RADIUS = Tol(5e-8, strict=0.0)     # cause 2.  `xp.vpt` (a component) and `xp.rad` of `lens_eval`, relative to |rad| of MATLAB's
#                                               exit pupil (found from two nearly parallel chief rays, which amplifies the rays' rounding).
#                                               Measured 1.7e-5 mm where rad is 1,423 mm (1.2e-8 of |rad|), one Apple-silicon Mac, 2026-12-27.
ATOL_XP_PSI = Tol(1e-12, strict=0.0)          # cause 2.  A component of `xp.psi` of `lens_eval`.  Measured 1.1e-14, same machine and day.
ATOL_FIG = Tol(1e-10, strict=0.0)             # cause 1.  A scene's coordinate, metres (figures, parts 1 and 2).  Measured 1.6e-11.
ATOL_FIG_FOLD_PUPIL_M = 2e-5                  # cause 2.  Every number of the part-2 scenes of run `h03_fold` (after `add_pupil` of the
#                                               folded telescope).  Measured 4.1e-6.  Metres; on the other machine only.


def kind_of(name, kind=None):
    """The kind of a compared number, for the measurement (PYDESIGN_MEASURE) and the wavefront rule of
    tests/machine_spread.py: `kind` where the test gives it, else by the last part of the label (an index and a unit in
    brackets dropped), in the order of `atol_after_align`: `count` (`n_iter`, a name ending `_count`), `m` (ends `_m`),
    `tilt` (holds `tilt_deg`), `pv` (`pv`, `pv_...`, `..._pv_...`, `..._pv`), `wfe` (starts `wfe` or `rms_`), then
    `strehl`, `deg` (ends `_deg`, or starts `aoi`), `m` again for the names of a spec or a report that are lengths
    (METRE_NAMES), else `other`."""
    if kind is not None:
        return kind
    last = re.sub(r"\[\d+\]$", "", name.split(".")[-1])
    last = re.sub(r"\s*\(.*\)$", "", last)
    if last == "n_iter" or last.endswith("_count"):
        return "count"
    if last.endswith("_m"):
        return "m"
    if "tilt_deg" in last:
        return "tilt"
    if last == "pv" or last.startswith("pv_") or "_pv_" in last or last.endswith("_pv"):
        return "pv"
    if last.startswith("wfe") or last.startswith("rms_"):
        return "wfe"
    if last == "strehl":
        return "strehl"
    if last.endswith("_deg") or last.startswith("aoi"):
        return "deg"
    if last in METRE_NAMES:
        return "m"
    return "other"


METRE_NAMES = ("Vpt", "ap", "ap_rect", "ap_r", "radius", "center", "clearance", "foot_r", "margin", "r_body", "r_beam",
               "zElt", "Kr", "hw", "c_in", "c_out", "hw_in", "hw_out", "gap", "ep_vpt", "ep_radius", "foci", "fp_vpt")
