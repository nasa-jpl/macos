"""How far from MATLAB's record a template may be on a machine whose rays are not MATLAB's to the last bit (step B38b).

On the machine that made the record (`d5_cases.strict()`) nothing here is used: every comparison is as before.  On
another machine (an Apple-silicon Mac: the rays differ from MATLAB's by 2.3e-13 m) an optimizer or a search takes
another path, and a number made from the solved design differs by far more than the rays do.  For a template whose
name is in `MACHINE_SPREAD` the harness (`d5t_common`, `d5_cases.spec_equal_solved`) holds, on that machine:

1. the STRUCTURE exactly: the same variables, classes, shapes, NaN places, field names, text line count, spec and
   deck keys and line structure;
2. a NUMBER (a leaf array of the workspace, of a spec, a numeric token of a deck): it passes the test's present
   other-machine rule, or `maxabs <= s * max(scale, FLOOR)`, `scale` the largest |MATLAB value| of that array;
3. a WAVEFRONT number (kind `wfe` or `pv` of `align_bounds.kind_of`) may not be much worse than MATLAB's: no element
   of Python's may exceed MATLAB's by more than WFE_WORSE * max(MATLAB's, FLOOR); better is allowed;
4. PATH records are not compared: leaves named `n_iter`, `stop`, the workspace's `hist`, the warnings' texts and
   their count;
5. printed text is compared with every number masked (the same words, the same count of numbers).

A template that is not in the table keeps its present rule on every machine.  The table is filled from the
measurement of the other machine (`PYDESIGN_MEASURE=file.csv`, `measure_spread.py file.csv`)."""

# A spread of 1 or more means the solve sits in a flat valley: on another machine its parameters are not MATLAB's (percent
# and more) though the wavefront is about the same; for such a template only the structure and the wavefront rule are a
# real check.
# Each value is 3 x the largest `maxabs / max(scale, FLOOR)` over the numeric leaves that are not path records, seen on one
# Apple-silicon Mac, 2026-12-27 (floored at 1e-9).
MACHINE_SPREAD = {       # template name -> the largest relative difference from MATLAB allowed on a machine whose rays are not MATLAB's
    "tma_centered": 4.78,
    "tma_3plus1_optimize": 2.39,
    "rc_unobscured": 2.01,
    "tma_3plus1": 1.5,
    "tma_unobscured": 0.286,
    "tma_3plus1_aoi_search": 0.268,
    "tma_freeform": 0.211,
    "tma_offaxis": 0.143,
    "wf2_freeform": 2.56e-3,
    "freeform_unobscured": 8.64e-4,
    "tma_onaxis": 8.14e-4,
    "tma_unobscured_search": 7.41e-4,
    "sz_tma": 6.7e-4,
    "tma_centered_fold_search": 1.62e-5,
    "tma_centered_foldfp": 9.87e-6,
    "example_tma_widefield": 9.48e-6,
    "rc_onaxis": 8.46e-8,
    "example_telescope_design": 1e-9,
    "example_telescope_align": 1e-9,
    # the end-to-end example's stage 1 (`test_e2e_s1_telescope.py`, which names it to `d5_cases.SPREAD_TEMPLATE`), the replay
    # and the free-running run together, one Apple-silicon Mac, 2026-12-29.  The largest ratio, without the replay's fit
    # checks and without `r4b.chief_turn_deg` (2^-26 rad: zero but for rounding, held by an absolute bound of its own in
    # the test), is 8.35e-4, set by `dmap.pv_astig` (4.8e-6 against a scale of 5.75e-3 waves).
    "s1_telescope": 2.50e-3,
    # the end-to-end example's stage 2 (`test_e2e_s2_instrument.py`), one Apple-silicon Mac, 2026-12-29, started from MATLAB's own stage-1
    # numbers: the Mac kept MATLAB's path (every printed decision equal).  3 x the largest ratio over the numeric leaves that are not
    # path records, 9.09e-5, set by `dq.rms_focus` (1.77e-5 against a scale of 0.194 waves); the wavefront numbers in meters
    # are held by a bound of their own in the test (`IN_METERS`).
    "s2_instrument": 2.73e-4,
    # the lens and camera templates (step D8d), by the tag of the recorded run (None would mean "not measured": the run's
    # other-machine tests are then skipped).  Measured on one Apple-silicon Mac, 2026-12-27, radii compared as
    # curvatures and path records left out: the largest ratios were 8.37e-3 (small_camera_off: the exit pupil's
    # vertex in a deck, z -2.657 against -2.635 mm), 5.37e-3 (small_camera: an rms of the design's scan), 3.08e-3
    # (triplet: distortion), 2.41e-4, 2.41e-4, 1.52e-5.  These solves are well conditioned: the Mac's designs are
    # MATLAB's to a percent or better.
    "singlet": 7.23e-4,
    "singlet_inf": 7.23e-4,
    "singlet_fin": 4.57e-5,
    "triplet": 9.24e-3,
    "small_camera": 0.0161,
    "small_camera_off": 0.0251,
    "doublet": 5.25e-3,    # measured 1.75e-3 on an Apple-silicon Mac, 2026-12-27 (the rms of the CALIB design at d)
    "doublet_novendor": 5.25e-3,    # measured 1.75e-3 on an Apple-silicon Mac, 2026-12-27 (the rms of the CALIB design at d)
}
FLOOR = 1e-3             # a leaf smaller than this (metres, degrees, waves) is compared as if it were this large
WFE_WORSE = 0.5          # a wavefront number may be worse than MATLAB's by at most this fraction (plus FLOOR)

# the leaves of a search's path: not compared on the other machine (a path that differs has other counts and reasons)
PATH_LEAVES = ("n_iter", "stop")
PATH_VARIABLES = ("hist",)
