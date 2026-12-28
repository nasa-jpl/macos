"""The 19 cases of ref/d5/d5_emit.mat as Python calls (the same calls as ref/d5/export_d5_emit.m), for the tests
of slices S1 to S3 of step D5.

CASES: name -> a function of no arguments that returns the Telescope.  What a case cannot do yet is in PARTIAL
(name -> why); for those the function stops before the step that needs a later slice, and the test says so.
Slice S7 finished tma_freeform, tma_pole and tma_freeform_types (they need `set_freeform`): only tma_asph is left.
"""
import json
import os
import re

from pymacos.design.telescope import Telescope
from where import SRC

REFDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref", "d5")
FIXTURES = os.path.join(REFDIR, "fixtures", "telescope_design_fixtures.json")


def fixture_designs():
    with open(FIXTURES, "r", encoding="utf-8") as fh:
        return json.load(fh)["designs"]


def make2_(family, D, f, mg, bt):
    """tests/tDesignTelescope.m make_: a two-mirror telescope from (D, f, m, beta)."""
    return Telescope(family=family, aperture_diameter_m=D, system_fnum=f / D, primary_fnum=f / (mg * D),
                     BFD_m=bt * f / mg, model_size=128, grid_npts=21)


def tma_():
    """tests/tDesignTelescope.m make_tma_."""
    t = Telescope(family="TMA", aperture_diameter_m=1.0, model_size=128, grid_npts=21)
    t.add_mirror("M1", radius_m=8.0, spacing_after_m=3.0)
    t.add_mirror("M2", radius_m=2.0, spacing_after_m=4.5)
    t.add_mirror("M3", radius_m=4.0, spacing_after="derive")
    return t


def _fx(i):
    def make():
        d = fixture_designs()[i]
        inp = d["inputs"]
        return make2_(d["family"], inp["D_m"], inp["f_m"], inp["m"], inp["beta"])
    return make


def _cass_hole():
    t = make2_("Cassegrain", 1.0, 8.0, 4.0, 0.125)
    t.set_hole("M1", 0.15)
    return t


def _tma_fp():
    t = tma_()
    t.add_focal_plane("FP")
    return t


def _tma_bias_decenter():
    t = _tma_fp()
    t.set_field_bias(20)
    t.set_aperture_decenter(0.03)
    return t


def _tma_fold():
    t = _tma_fp()
    t.add_fold("FM", after="M2", dist_m=2.0)
    return t


def _tma_declare():
    t = _tma_fp()
    t.declare_apertures(["M1"])
    return t


def _tma_conics():
    t = Telescope(family="TMA", aperture_diameter_m=1.0, model_size=128)
    t.add_mirror("M1", radius_m=8.0, spacing_after_m=3.0, conic=-0.5)
    t.add_mirror("M2", radius_m=2.0, spacing_after_m=4.5)
    t.add_mirror("M3", radius_m=4.0, spacing_after="derive", conic=-2.0)
    return t


def _tma_freeform():
    """export_d5_emit.m: tma_fp, build without validation (resolves the layout), set_freeform(2, [5 6], [1e-8 0],
    'lmon', 0.31)."""
    t = _tma_fp()
    t.build("", validate=False)
    t.set_freeform(2, [5, 6], [1e-8, 0], lmon=0.31)
    return t


def _tma_freeform_types():
    """export_d5_layout.m: tma_fp, build without validation, set_freeform(3, [4 7 8], [2e-9 0 -3e-9], 'type',
    'BornWolf'), set_freeform(1, [11], []) (no lmon in either)."""
    t = _tma_fp()
    t.build("", validate=False)
    t.set_freeform(3, [4, 7, 8], [2e-9, 0, -3e-9], type="BornWolf")
    t.set_freeform(1, [11], None)
    return t


def tma_pole_spec_in():
    """export_d5_emit.m: tma_fp, build without validation, set_freeform(2, 4:11, (1:8)*1e-9, 'type', 'Fringe'), then
    the spec changed: elt(2).nrm = [0 sind(3) -cosd(3)], elt(2).pole = elt(2).Vpt + [0 0.05 0].  This is REF.tma_pole.
    spec_in."""
    import numpy as _np
    t = _tma_fp()
    t.build("", validate=False)
    t.set_freeform(2, list(range(4, 12)), _np.arange(1, 9) * 1e-9, type="Fringe")
    sp = t.spec
    sp["elt"][1]["nrm"] = _np.array([0.0, _sind(3), -_cosd(3)])
    sp["elt"][1]["pole"] = sp["elt"][1]["Vpt"] + _np.array([0.0, 0.05, 0.0])
    sp.pop("rx_path", None)
    return sp


def _sind(x):
    """MATLAB's sind(x) for the one whole number of degrees this module needs (not a general port)."""
    import math as _m
    return _m.sin(_m.radians(x))


def _cosd(x):
    import math as _m
    return _m.cos(_m.radians(x))


def _tma_pole():
    """export_d5_emit.m: the telescope of `tma_pole_spec_in` through the class's own load of a saved spec."""
    return Telescope.from_spec_(tma_pole_spec_in())


def _sz_tma():
    t = Telescope(family="TMA", aperture_diameter_m=8.0, model_size=128, grid_npts=21, wavelength_m=1e-6)
    t.set_base_sphere(True)
    t.add_mirror("M1", radius_m=51.534, spacing_after_m=22.0, tilt_deg=-7.2)
    t.add_mirror("M2", radius_m=8.871, spacing_after_m=28.0, tilt_deg=8.46, convex=True)
    t.add_mirror("M3", radius_m=3.0, spacing_after="derive", tilt_deg=12.0)
    t.add_focal_plane("FP")
    return t


def _mersenne():
    t = Telescope(family="tma", aperture_diameter_m=1.0, wavelength_m=1e-6, grid_npts=21, model_size=256)
    t.add_mirror("M1", radius_m=4.0, spacing_after_m=1.6, conic=-1)
    t.add_mirror("M2", radius_m=0.8, spacing_after_m=1.0, conic=-1, convex=True)
    t.add_exit_reference("ColdStop")
    return t


def _four_mirror():
    t = Telescope(family="TMA", aperture_diameter_m=1.0, model_size=128, grid_npts=21)
    t.add_mirror("M1", radius_m=8.0, spacing_after_m=3.0, conic=-0.98)
    t.add_mirror("M2", radius_m=2.0, spacing_after_m=4.5, convex=True, conic=-0.81)
    t.add_mirror("M3", radius_m=4.0, spacing_after_m=2.6, conic=-0.03)
    t.add_mirror("M4", radius_m=0.8, spacing_after="derive", conic=0)
    t.add_focal_plane("FP2")
    return t


def _tma_two_folds():
    t = _tma_fp()
    t.add_fold("FM1", after="M2", dist_m=2.0)
    t.add_fold("FM2", after="FM1", dist_m=1.0, to=[1, 0, 0], ap_r=0.07)
    return t


def _tma_fp_apr():
    t = tma_()
    t.add_focal_plane("Det", ap_r=0.11)
    return t


def _tma_base_sphere():
    t = _tma_fp()
    t.set_base_sphere(True)
    return t


def _tma_base_sphere_conic():
    t = Telescope(family="TMA", aperture_diameter_m=1.0, model_size=128, grid_npts=21)
    t.set_base_sphere(True)
    t.add_mirror("M1", radius_m=8.0, spacing_after_m=3.0)
    t.add_mirror("M2", radius_m=2.0, spacing_after_m=4.5, conic=-0.7)
    t.add_mirror("M3", radius_m=4.0, spacing_after="derive")
    return t


def _sz_fold():
    t = _sz_tma()
    t.add_fold("FM", after="M2", dist_m=10.0, to=[1, 0, 0])
    return t


def _tma_tilted():
    t = Telescope(family="TMA", aperture_diameter_m=1.0, model_size=128, grid_npts=21)
    t.add_mirror("M1", radius_m=8.0, spacing_after_m=3.0, tilt_deg=-5.0)
    t.add_mirror("M2", radius_m=2.0, spacing_after_m=4.5, tilt_deg=6.0)
    t.add_mirror("M3", radius_m=4.0, spacing_after="derive", tilt_deg=-4.0, conic=-0.3)
    return t


def _tma_tilt_one_zero():
    t = Telescope(family="TMA", aperture_diameter_m=1.0, model_size=128, grid_npts=21)
    t.add_mirror("M1", radius_m=8.0, spacing_after_m=3.0, tilt_deg=-5.0)
    t.add_mirror("M2", radius_m=2.0, spacing_after_m=4.5, tilt_deg=0.0)
    t.add_mirror("M3", radius_m=4.0, spacing_after="derive", tilt_deg=4.0)
    t.add_focal_plane("FP")
    return t


def _tma_bias_only():
    t = _tma_fp()
    t.set_field_bias(20)
    return t


def _tma_decenter_only():
    t = _tma_fp()
    t.set_aperture_decenter(0.03)
    return t


def _cass_bias():
    t = make2_("Cassegrain", 1.0, 8.0, 4.0, 0.125)
    t.set_field_bias(-7.5)
    return t


def _cass_hole_zero():
    t = make2_("Cassegrain", 1.0, 8.0, 4.0, 0.125)
    t.set_hole("M1", 0.15)
    t.set_hole("M2", 0.02)
    t.set_hole("M1", 0)
    return t


def _tma_declare_none():
    t = _tma_fp()
    t.declare_apertures([])
    return t


def _tma_declare_two():
    t = _tma_fp()
    t.declare_apertures(["M3", "FP"])
    return t


def _tma_bandwidth():
    t = _tma_fp()
    t.set_bandwidth([1.5e-6, 2.0e-6])
    t.set_field_points([[0, 0], [1e-3, 0]])
    return t


def _mersenne_dist():
    t = Telescope(family="tma", aperture_diameter_m=1.0, wavelength_m=1e-6, grid_npts=21, model_size=256)
    t.add_mirror("M1", radius_m=4.0, spacing_after_m=1.6, conic=-1)
    t.add_mirror("M2", radius_m=0.8, spacing_after_m=1.0, conic=-1, convex=True)
    t.add_exit_reference("ColdStop", dist_mm=700, ap_r=0.12)
    return t


def _afocal3_convex():
    t = Telescope(family="tma", aperture_diameter_m=1.0, wavelength_m=1e-6, grid_npts=21, model_size=256)
    t.add_mirror("M1", radius_m=4.0, spacing_after_m=1.6, conic=-1)
    t.add_mirror("M2", radius_m=0.8, spacing_after_m=1.0, conic=-1, convex=True)
    t.add_mirror("M3", radius_m=3.0, spacing_after_m=0.5, convex=True)
    t.add_exit_reference("XP")
    return t


def _five_mirror():
    t = Telescope(family="TMA", aperture_diameter_m=1.0, model_size=128, grid_npts=21)
    t.add_mirror("M1", radius_m=8.0, spacing_after_m=3.0, conic=-0.98)
    t.add_mirror("M2", radius_m=2.0, spacing_after_m=4.5, convex=True, conic=-0.81)
    t.add_mirror("M3", radius_m=4.0, spacing_after_m=2.6, conic=-0.03)
    t.add_mirror("M4", radius_m=0.8, spacing_after_m=0.3, conic=0, convex=True)
    t.add_mirror("M5", radius_m=1.1, spacing_after="derive", conic=0)
    t.add_focal_plane("FP5")
    return t


CASES = {
    "fx1": _fx(0), "fx2": _fx(1), "fx3": _fx(2), "fx4": _fx(3), "fx5": _fx(4),
    "cass": lambda: make2_("Cassegrain", 1.0, 8.0, 4.0, 0.125),
    "cass_hole": _cass_hole,
    "tma": tma_,
    "tma_fp": _tma_fp,
    "tma_bias_decenter": _tma_bias_decenter,
    "tma_fold": _tma_fold,
    "tma_declare": _tma_declare,
    "tma_conics": _tma_conics,
    "tma_freeform": _tma_freeform,
    "sz_tma": _sz_tma,
    "mersenne": _mersenne,
    "four_mirror": _four_mirror,
    "tma_asph": _tma_fp,              # PARTIAL: stops at add_focal_plane
    "tma_pole": _tma_pole,
}

PARTIAL = {
    "tma_asph": "made from spec_in by from_spec_ after a resolved layout (slice S2): REF.tma_asph.spec_in; the "
                "function stops after add_focal_plane",
}
# Cases whose calls resolve the layout (they `build` without validation): their spec is whole, not the unresolved
# description of the N-mirror cases (slice S7).
RESOLVED_BY_CALLS = ("tma_freeform", "tma_pole")

# The eighteen cases of ref/d5/d5_layout.mat (export_d5_layout.m), for slices S2 and S3.  They are kept apart from
# CASES so that the tests of slice S1, which run over CASES against d5_emit.mat, are unchanged; ALL_CASES is both.
LAYOUT_CASES = {
    "tma_two_folds": _tma_two_folds, "tma_fp_apr": _tma_fp_apr, "tma_base_sphere": _tma_base_sphere,
    "tma_base_sphere_conic": _tma_base_sphere_conic, "sz_fold": _sz_fold, "tma_tilted": _tma_tilted,
    "mersenne_dist": _mersenne_dist, "afocal3_convex": _afocal3_convex, "five_mirror": _five_mirror,
    "tma_tilt_one_zero": _tma_tilt_one_zero,
    # for the deck writer (slice S3)
    "tma_bias_only": _tma_bias_only, "tma_decenter_only": _tma_decenter_only, "cass_bias": _cass_bias,
    "cass_hole_zero": _cass_hole_zero, "tma_declare_none": _tma_declare_none,
    "tma_declare_two": _tma_declare_two, "tma_bandwidth": _tma_bandwidth,
    "tma_freeform_types": _tma_freeform_types,
}
ALL_CASES = dict(CASES)
ALL_CASES.update(LAYOUT_CASES)

TWO_MIRROR = ("fx1", "fx2", "fx3", "fx4", "fx5", "cass", "cass_hole")       # those of d5_emit.mat (slice S1's tests)
NMIRROR = tuple(n for n in CASES if n not in TWO_MIRROR)


# --- helpers shared by the tests of slices S1 to S3 ------------------------------------------------------------
import math  # noqa: E402

import numpy as np  # noqa: E402
import scipy.io  # noqa: E402

from pymacos.design.telescope import specio  # noqa: E402


def load_ref(squeeze_me=True):
    """REF of ref/d5/d5_emit.mat as scipy gives it (struct_as_record=False)."""
    return scipy.io.loadmat(os.path.join(REFDIR, "d5_emit.mat"), squeeze_me=squeeze_me,
                            struct_as_record=False)["REF"]


def load_ref_layout(squeeze_me=True):
    """REF of ref/d5/d5_layout.mat (eighteen more cases, same form)."""
    return scipy.io.loadmat(os.path.join(REFDIR, "d5_layout.mat"), squeeze_me=squeeze_me,
                            struct_as_record=False)["REF"]


def resolve(t):
    """What MATLAB's `build` does before it writes (TEL 675 to 677): resolve_nmirror_ when the telescope is
    N-mirror and `elt` is empty."""
    if t.is_nmirror_() and ("elt" not in t.spec or len(t.spec["elt"]) == 0):
        t.resolve_nmirror_()
    return t


def ref_spec(REF, name, field="spec"):
    """REF.(name).(field) as the forms of rule 2 of SPEC_D5_S1."""
    if isinstance(REF, np.ndarray):                    # not squeezed: a 1 x 1 struct array
        REF = REF.flat[0]
    s = getattr(REF, name)
    if isinstance(s, np.ndarray):
        s = s.flat[0]
    return specio.spec_from_matlab(getattr(s, field))


class Diff:
    """Differences between two specs in the forms of rule 2.  Numbers: relative `tol` to the stored value b,
    exact where b is 0 (or both NaN, or both the same infinity); types and shapes must agree.  `max_rel` is the
    largest relative difference seen over every instance of a Diff (class attribute)."""
    max_rel = 0.0

    def __init__(self, a, b, tol=1e-14, ignore=(), atol=None, label=""):
        self.tol = tol
        self.label = label                  # the caller's label, for the measurement mode (PYDESIGN_MEASURE)
        self.atol = atol                    # given: numbers differ only when |a - b| > atol (no relative rule)
        self.ignore = set(ignore)
        self.out = []
        self._walk(a, b, "", top=True)

    @staticmethod
    def _kind(v):
        if v is None:
            return "None"
        if isinstance(v, np.generic):
            return "numpy scalar " + type(v).__name__    # rule 2 asks for plain bool, int, float
        if isinstance(v, bool):
            return "bool"
        if isinstance(v, int):
            return "int"
        if isinstance(v, float):
            return "float"
        if isinstance(v, str):
            return "str"
        if isinstance(v, np.ndarray):
            return "array"
        if isinstance(v, dict):
            return "dict"
        if isinstance(v, list):
            return "list"
        return type(v).__name__

    def _num(self, a, b, path):
        if math.isnan(b) or math.isnan(a):
            if not (math.isnan(a) and math.isnan(b)):
                self.out.append("%s: %r vs %r" % (path, a, b))
            return
        if math.isinf(a) or math.isinf(b):
            if a != b:
                self.out.append("%s: %r vs %r" % (path, a, b))
            return
        d = abs(a - b)
        rel = d if b == 0 else d / abs(b)
        if measuring():
            measure(self._lab(path), a, b, bound=self.atol if self.atol is not None else self.tol * abs(b))
            return
        if self.atol is not None:
            if not (d <= self.atol):
                self.out.append("%s: %r vs %r (abs %.3g)" % (path, a, b, d))
            return
        Diff.max_rel = max(Diff.max_rel, rel)
        if b == 0:
            if d != 0:
                self.out.append("%s: %r vs %r (stored value 0, not exact)" % (path, a, b))
        elif not (rel <= self.tol):
            self.out.append("%s: %r vs %r (rel %.3g)" % (path, a, b, rel))

    def _lab(self, path):
        return "%s.%s" % (self.label, path.lstrip(".")) if self.label else path

    def _walk(self, a, b, path, top=False):
        ka, kb = self._kind(a), self._kind(b)
        if ka != kb:
            self.out.append("%s: type %s vs %s" % (path, ka, kb))
            return
        if ka == "dict":
            for key in sorted(set(a) | set(b)):
                p = path + "." + key if path else key
                if top and key in self.ignore:
                    continue
                if key not in a:
                    self.out.append("%s: missing in the first" % p)
                elif key not in b:
                    self.out.append("%s: missing in the second" % p)
                else:
                    self._walk(a[key], b[key], p)
        elif ka == "list":
            if len(a) != len(b):
                self.out.append("%s: length %d vs %d" % (path, len(a), len(b)))
                return
            for i, (x, y) in enumerate(zip(a, b)):
                self._walk(x, y, "%s[%d]" % (path, i))
        elif ka == "array":
            if a.shape != b.shape or a.dtype != b.dtype:
                self.out.append("%s: array %s %s vs %s %s" % (path, a.shape, a.dtype, b.shape, b.dtype))
                return
            if measuring():            # only the SIZE of a difference of finite numbers is exempt
                if a.dtype.kind != "f":
                    if not np.array_equal(a, b):
                        self.out.append("%s: arrays differ" % path)
                    return
                if not np.array_equal(np.isnan(a), np.isnan(b)) or ((np.isinf(a) | np.isinf(b)) & (a != b)).any():
                    self.out.append("%s: NaN places or infinities differ" % path)
                    return
                measure(self._lab(path), a, b)
                return
            for idx in np.ndindex(*a.shape):
                self._num(float(a[idx]), float(b[idx]), "%s%s" % (path, list(idx)))
        elif ka == "float":
            self._num(float(a), float(b), path)
        elif ka in ("int", "bool", "str"):
            if a != b:
                self.out.append("%s: %r vs %r" % (path, a, b))
        elif ka == "None":
            pass
        else:
            self.out.append("%s: unexpected type %s" % (path, ka))


# --- helpers of slice S4 (the engine) ----------------------------------------------------------------------------
def load_ref_trace(squeeze_me=True):
    """REF of ref/d5/d5_trace.mat (twelve cases that run the engine, see ref/d5/export_d5_trace.m)."""
    return scipy.io.loadmat(os.path.join(REFDIR, "d5_trace.mat"), squeeze_me=squeeze_me,
                            struct_as_record=False)["REF"]


class Near:
    """Comparison of numbers that come from the engine: absolute `atol` (1e-11), NaNs in the same places.  Records
    the largest absolute and relative (to the stored value, where it is not 0) difference seen per `label`."""
    atol = 1e-11

    def __init__(self):
        self.seen = {}

    def __call__(self, a, b, label, atol=None):
        atol = self.atol if atol is None else atol
        if getattr(atol, "strict", None) is not None and strict():
            # the engine is MATLAB's bit for bit here: the tolerance for that (0), or the floor of the label's cause
            atol = max(atol.strict, strict_floor(label))
        a = np.asarray(a, dtype=float)
        b = np.asarray(b, dtype=float)
        assert a.shape == b.shape, "%s: shape %s vs %s" % (label, a.shape, b.shape)
        na, nb = np.isnan(a), np.isnan(b)
        assert np.array_equal(na, nb), "%s: NaNs are not in the same places" % label
        ok = ~na
        d = np.abs(a[ok] - b[ok])
        sa, sb = a[ok], b[ok]
        # an infinity equal on both sides is a zero difference
        same_inf = np.isinf(sa) & (sa == sb)
        d = np.where(same_inf, 0.0, d)
        mx = float(d.max()) if d.size else 0.0
        if measuring():
            measure(label, a, b, bound=float(atol))
            return
        nz = (sb != 0) & ~np.isinf(sb)
        rel = float((d[nz] / np.abs(sb[nz])).max()) if np.any(nz) else 0.0
        old = self.seen.get(label, (0.0, 0.0))
        self.seen[label] = (max(old[0], mx), max(old[1], rel))
        if not np.allclose(a, b, rtol=0, atol=atol, equal_nan=True):
            k = int(np.argmax(d)) if d.size else 0
            raise AssertionError("%s: python %r vs matlab %r (largest difference %g, atol %g)"
                                 % (label, sa[k], sb[k], mx, float(atol)))


near = Near()

# --- the numbers that MATLAB and Python make in another order, even where the engine is MATLAB's bit for bit -------
# (`strict()`; fix list ARITH, 2026-12-26).  Every other number of a `Tol` is compared EQUAL there.  Each row:
# (a regular expression on the label, the floor, the largest difference measured, the cause: a thing MATLAB does that
# Python cannot reproduce to the last bit).  A label takes the largest floor of the rows it matches.  The floors are
# the smallest of the forms 1, 2, 5 x 10^k that are at least ten times the largest difference measured, except where
# said; none is above the value this slice had before.
STRICT_FLOORS = [
    # (the rows of `bundle.pup` and of the clear apertures' radius, hw, ap and ApVec are gone: with `mlmath.hypot`
    # those numbers are EQUAL to MATLAB's, 0 of 12 and 0 of 343 labels differ; the row of `mag` likewise, with
    # `mlmath.atan2`)
    (r"\.(rms|rms_piston|rms_tilt|rms_focus|wfe_m)$", 1e-19, 6.8e-21,
     "the least-squares fit that is removed from a wavefront over thousands of samples (backslash of a long "
     "matrix: not reproduced); measured at o15_afocal.w.rms (before `mlmath.hypot` and `mlab.mtimes`: 2.2e-19)"),
    (r"^mersenne\w*\..*\b(vpt|offset_m|dist_m)$", 5e-13, 2.1e-14,
     "pinv: the SVD of the 3 x 3 matrix of two nearly parallel chief lines, which amplifies one last bit"),
    # align_focal_plane: the foci are the solution of a 3 x 3 system (`mlsolve.solve`) whose matrix is `D*D.'` over the
    # 1,184 rays of a field and whose right side holds `D*s`: both products are MATLAB's to the last bit since
    # 2026-12-27 (`mlab.mtimes`, `transposed=True` for the first: ref/mlab/mlab_prodt.mat).  Measured then with this
    # floor at 0: the foci equal MATLAB's in 13 of the 15 recorded alignments and differ by one last bit of a small
    # component (1.1e-19 m) in two; the detector's place (a mean of the foci moved along the fitted normal, an SVD:
    # tests/align_bounds.py) differs in components that are zero but for rounding, by 3.9e-22 m at most.
    (r"^a\d\d_\w+\.(foci|fp_vpt|defocus_m|fit_rms_m|state\.spec\.elt\.\d+\.Vpt"
     r"|state\.deck\.(VptElt|RptElt))$", 2e-18, 1.1e-19,
     "one last bit of a focus in 2 of 15 alignments, cause not found (1.1e-13 before `D*D.'` was reproduced, "
     "4.4e-13 before `D*s` was, 5.9e-13 with numpy's solve)"),
    (r"\.state_(dr|end)\.spec\.elt\.\d+\.Vpt$|\.state_(dr|end)\.deck\.(VptElt|RptElt)$", 5e-22, 3.8e-23,
     "the same plane fit, after design_report's align (d6h3): components of the detector's place that are zero "
     "but for rounding"),
    (r"\.state_end\.spec\.elt\.\d+\.ap_rect$|\.state_end\.deck\.ApVec$", 5e-16, 2.9e-17,
     "the apertures that follow the detector the fit moved"),
    (r"^\w+\.real\.ap\.(radius|center)$", 2e-16, 1.4e-17, "the apertures of the footprints on the moved detector"),
    (r"^\w+\.real\.wfe_m$", 2e-16, 1.5e-17, "the wavefront read on the detector the fit moved, and its fit"),
    (r"^[gh]\d\d_\w+\.scan(_grid|_line)?\.wfe \(m\)$", 2e-22, 1.4e-23,
     "the same rms in metres (the figures' tests compare waves times the wavelength)"),
    (r"^[gh]\d\d_sz\w*\.scan(_grid|_line)?\.wfe \(m\)$", 5e-18, 4.4e-19,
     "the same for sz_tma, in metres"),
    (r"^a\d\d_\w+\.(sag_m|map\.sag_m)$", 1e-16, 6.9e-18,
     "the fields' foci measured from the fitted plane, whose normal is the SVD's"),
    (r"^a\d\d_\w+\.spot_rms_m$", 2e-22, 1.3e-23, "the spot rms on the detector, whose normal is the SVD's"),
    (r"^a\d\d_\w+\.w\.rms$", 2e-16, 1.5e-17, "the rms of the wavefront read on the plane the fit moved"),
    (r"^\w+\.w_end\.W$", 2e-14, 1.8e-15, "the wavefront read on the detector the fit moved: one last bit of a path"),
    (r"^\w+\.w_end\.rms$", 2e-16, 1.5e-17, "its rms"),
    (r"^mersenne\w*\..*\.miss_m$", 5e-16, 3.1e-17, "pinv (an SVD)"),
    (r"^a\d\d_\w+\.w\.W$", 1e-13, 7.1e-15, "the wavefront read on the plane the fit moved"),
]
_STRICT_FLOORS_RX = [(re.compile(r), f) for r, f, _m, _c in STRICT_FLOORS]


def strict_floor(label):
    """The floor of STRICT_FLOORS for `label` (0.0 where no row matches)."""
    return max([f for rx, f in _STRICT_FLOORS_RX if rx.search(label)] + [0.0])



class Tol(float):
    """A tolerance with a second, tighter value for a machine whose engine is MATLAB's bit for bit (`strict()`):
    `near` uses `.strict` there.  For numbers that differ between machines only because the engines' rays do."""

    def __new__(cls, value, strict):
        t = super().__new__(cls, value)
        t.strict = strict
        return t


near.atol = Tol(1e-11, strict=0.0)       # S4's ATOL: where the engine is MATLAB's bit for bit, the numbers are equal


# --- is this machine's engine MATLAB's, bit for bit? ---------------------------------------------------------------
# The stored answers were made by MATLAB on one machine.  Where the Python engine gives that machine's rays to the
# last bit (measured so on the Linux machine that made them), a number the engine did not make must be EQUAL to
# MATLAB's and only the listed engine-made numbers get a tolerance.  On another machine (an Apple-silicon Mac: rays
# within 2.3e-13 m) numbers that DEPEND on engine-made ones differ too (the source's stand-off in a deck's header
# follows the exit pupil's place, a moved detector's reference point follows its vertex), so there every number of
# a state the engine has touched is compared at the tolerance.  PYDESIGN_STRICT=1 or 0 in the environment forces
# either rule.
_STRICT = {"v": None}
_PROBE = r'''
import os, sys, tempfile
import numpy as np, scipy.io
sys.path.insert(0, sys.argv[1])
from pymacos.design import session
R = scipy.io.loadmat(sys.argv[2], squeeze_me=True, struct_as_record=False)["REF"].sz_tma.build
fd, p = tempfile.mkstemp(suffix=".in"); os.write(fd, str(R.txt).encode("utf-8")); os.close(fd)
m = session.macos(256)
with session.quiet():
    n = m.load(p)
    _r, nr, _n = m.trace_rays(n)
    pos, d, opl, ok, okp = m.getRayInfo(int(nr))
os.remove(p)
same = (np.array_equal(pos, np.asarray(R.ray.pos, dtype=float)) and np.array_equal(d, np.asarray(R.ray.dir, dtype=float))
        and np.array_equal(np.ravel(opl), np.ravel(np.asarray(R.ray.opl, dtype=float))))
sys.stderr.write("STRICT=%d\n" % int(same))
'''


def strict():
    """True where the engine reproduces MATLAB's stored rays to the last bit (asked once, of a child process, so
    that the engine of the running tests is not touched), or as PYDESIGN_STRICT says."""
    if _STRICT["v"] is None:
        env = os.environ.get("PYDESIGN_STRICT", "")
        if env in ("0", "1"):
            _STRICT["v"] = env == "1"
        else:
            import subprocess
            import sys
            r = subprocess.run([sys.executable, "-B", "-c", _PROBE, SRC,
                                os.path.join(REFDIR, "d5_trace.mat")], capture_output=True, text=True)
            _STRICT["v"] = "STRICT=1" in r.stderr
    return _STRICT["v"]


# --- the measurement mode and the machine spread (B38b) -------------------------------------------------------------
# PYDESIGN_MEASURE=<file.csv>: every comparison of numbers with MATLAB's in the harnesses appends one line per compared
# array (`measure`) and does not fail for a number's size; structure, shapes, NaN places, text and identifiers still
# fail.  `tests/measure_spread.py FILE.csv` summarizes the file.  The columns:
#   group   the template's name (test_d5t_NAME.py), `helpers` (test_d6h*.py), `figures` (test_d5s10_*.py), else `other`
#   test    the pytest node name (PYTEST_CURRENT_TEST), without the phase
#   label   the label of the compared leaf, as the failure messages print it
#   kind    m, wfe, pv, tilt, deg, count, strehl, other (`align_bounds.kind_of`: by the last word of the label), and
#           `text` for a printed line that differs (py and ml hold the two lines; n, maxabs, scale are empty)
#   n       the number of elements; maxabs the largest |python - matlab|; scale the largest |matlab|
#   py, ml  the two values at the largest difference (17 digits); bound the absolute bound the test would have applied
import machine_spread  # noqa: E402

HARNESS_TESTS = ("common", "rules", "geometry")          # test_d5t_NAME.py that test the harness, not a template


def measuring():
    """True when PYDESIGN_MEASURE names a file (read at each call, so that a test may set it)."""
    return bool(os.environ.get("PYDESIGN_MEASURE", ""))


def _where():
    """`(group, test)` of the running pytest test, or None for a test of the harness itself."""
    cur = os.environ.get("PYTEST_CURRENT_TEST", "")
    f, _, rest = cur.partition("::")
    base = os.path.basename(f)
    test = rest.rsplit(" (", 1)[0] if rest else ""
    m = re.match(r"test_d5t_(.+)\.py$", base)
    if m:
        return None if m.group(1) in HARNESS_TESTS else (m.group(1), test)
    if base.startswith("test_d6h"):
        return "helpers", test
    if base.startswith("test_d5s10"):
        return "figures", test
    return "other", test


def _append(row):
    """One line to the measurement file: opened, written in one call and closed, so that processes may share it."""
    import csv
    import io
    path = os.environ.get("PYDESIGN_MEASURE", "")
    buf = io.StringIO()
    csv.writer(buf, lineterminator="\n").writerow(row)
    fd = os.open(path, os.O_WRONLY | os.O_APPEND | os.O_CREAT, 0o644)
    try:
        head = "group,test,label,kind,n,maxabs,scale,py,ml,bound\n" if os.fstat(fd).st_size == 0 else ""
        os.write(fd, (head + buf.getvalue()).encode("utf-8"))
    finally:
        os.close(fd)


def measure(label, py, ml, kind=None, bound=None):
    """Append the line of one compared array (python `py` against MATLAB's `ml`); the caller has checked the shapes
    and the NaN places.  Does nothing when not measuring or when the running test is a test of the harness."""
    if not measuring():
        return
    where = _where()
    if where is None:
        return
    import align_bounds
    a = np.atleast_1d(np.asarray(py, dtype=float)).reshape(-1)
    b = np.atleast_1d(np.asarray(ml, dtype=float)).reshape(-1)
    n = min(a.size, b.size)
    a, b = a[:n], b[:n]
    fin = np.isfinite(a) & np.isfinite(b)
    d = np.where(fin, np.abs(np.where(fin, a, 0.0) - np.where(fin, b, 0.0)), 0.0)
    if n and fin.any():
        i = int(np.argmax(d))
        mx, pv, mv = float(d[i]), float(a[i]), float(b[i])
        sc = float(np.max(np.abs(b[fin])))
    else:
        mx = sc = 0.0
        pv = mv = float("nan")
    _append([where[0], where[1], label, align_bounds.kind_of(label, kind), n, "%.17g" % mx, "%.17g" % sc,
             "%.17g" % pv, "%.17g" % mv, "" if bound is None else "%.17g" % bound])


def measure_text(label, py_line, ml_line):
    """Append a printed line that differs (kind `text`)."""
    if not measuring():
        return
    where = _where()
    if where is None:
        return
    _append([where[0], where[1], label, "text", "", "", "", py_line, ml_line, ""])


def measure_lines(py_lines, ref_lines, label):
    """The printed lines of two texts in the measurement mode: the same number of lines (structure), and each line
    that differs is written with the two lines."""
    assert len(py_lines) == len(ref_lines), "%s: %d lines vs %d" % (label, len(py_lines), len(ref_lines))
    for i, (x, y) in enumerate(zip(py_lines, ref_lines)):
        if x != y:
            measure_text("%s line %d" % (label, i + 1), x, y)


SPREAD_TEMPLATE = [None]          # a test may name the template whose rule is to run (else: test_d5t_NAME.py's NAME)
SPREAD_SAID = {}                  # template -> the rule that ran, said once (the conftest prints it at the end of a run)


def current_template():
    """The template the running test is of (`test_d5t_NAME.py`: NAME), or None."""
    if SPREAD_TEMPLATE[0] is not None:
        return SPREAD_TEMPLATE[0]
    f = os.environ.get("PYTEST_CURRENT_TEST", "").partition("::")[0]
    m = re.match(r"test_d5t_(.+)\.py$", os.path.basename(f))
    return None if m is None or m.group(1) in HARNESS_TESTS else m.group(1)


def spread():
    """The machine spread `s` of the running template (tests/machine_spread.py) when this machine's rays are not
    MATLAB's and the template is in the table; else None (the present rule).  Says which rule ran, once a template."""
    if strict():
        return None
    t = current_template()
    if t is None:
        return None
    s = machine_spread.MACHINE_SPREAD.get(t)
    SPREAD_SAID.setdefault(t, "present rule" if s is None else "compared at machine spread %g" % s)
    return s


def is_path_record(path):
    """A leaf or variable of a search's PATH (`n_iter`, `stop`, a `hist`): a name given as a dotted path."""
    parts = str(path).split(".")
    return parts[-1] in machine_spread.PATH_LEAVES or any(p in machine_spread.PATH_VARIABLES for p in parts)


def spread_check(a, b, label, s, kind=None):
    """Python's `a` against MATLAB's `b` (arrays of one shape) at the machine spread `s` (rules 2 and 3 of
    machine_spread.py).  Returns `(within, why, worse)`: `within` is True when `maxabs <= s * max(scale, FLOOR)`
    (`scale` the largest |b| of the array; the NaN places and the infinities must be equal), `why` says how far it
    is when not; `worse` is a message when a wavefront number (kind `wfe` or `pv`) of Python's exceeds MATLAB's by
    more than WFE_WORSE * max(MATLAB's, FLOOR), else ''."""
    import align_bounds
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.shape != b.shape:
        return False, "%s: shape %s vs %s" % (label, a.shape, b.shape), ""
    if (np.isnan(a) != np.isnan(b)).any():
        return False, "%s: NaN in one and not the other" % label, ""
    inf = np.isinf(a) | np.isinf(b)
    if (inf & (a != b)).any():
        return False, "%s: an infinity against another value" % label, ""
    fin = np.isfinite(a) & np.isfinite(b)
    if not fin.any():
        return True, "", ""
    af, bf = a[fin], b[fin]
    d = np.abs(af - bf)
    k = int(np.argmax(d))
    scale = float(np.max(np.abs(bf)))
    lim = s * max(scale, machine_spread.FLOOR)
    why, within = "", True
    if float(d[k]) > lim:
        within = False
        why = ("%s: python %r vs matlab %r (largest difference %g, over %g = machine spread %g x max(scale %g, %g))"
               % (label, float(af[k]), float(bf[k]), float(d[k]), lim, s, scale, machine_spread.FLOOR))
    worse = ""
    if align_bounds.kind_of(label, kind) in ("wfe", "pv"):
        over = (af - bf) - machine_spread.WFE_WORSE * np.maximum(bf, machine_spread.FLOOR)
        if (over > 0).any():
            j = int(np.argmax(over))
            worse = ("%s: python %r is worse than matlab %r by more than %g x max(matlab, %g)"
                     % (label, float(af[j]), float(bf[j]), machine_spread.WFE_WORSE, machine_spread.FLOOR))
    return within, why, worse


# A number of printed text is a token of its own: not preceded by a letter, digit, underscore, `/` or `.`, nor (when
# unsigned) by `x+` or `x-` with x a word character, and not followed by a letter, digit, underscore or a sign and digit.
# So `M1`, `FP2`, `5x5`, `f/8` and `3+1` keep their digits; `0.0281`, `-24.0`, `1e-06`, `+12`, `13 %` are numbers; an
# integer alone inside square brackets (`[4]`, a stage label) is not.
_MASK = re.compile(r"\s*(?<![\w/.])(?<!\w[-+])[-+]?(?:\d+\.\d*|\.\d+|(?:(?<!\[)\d+|\d+(?!\])))"
                   r"(?:[Ee][-+]?\d+)?(?!\w|[-+]\d)")


def masked_lines_equal(py_lines, ref_lines, label):
    """Printed lines at the machine spread (rule 5): the same number of lines, and in each line the same words and the
    same count of numbers (every number, with the blanks before it, is masked: a sign or a width may move a blank)."""
    assert len(py_lines) == len(ref_lines), "%s: %d lines vs %d" % (label, len(py_lines), len(ref_lines))
    for i, (x, y) in enumerate(zip(py_lines, ref_lines)):
        if x == y:
            continue
        mx, my = [" ".join(_MASK.sub("#", z).split()) for z in (x, y)]
        assert mx == my, "%s: line %d differs in its words or in the count of its numbers\n  python: %r\n  matlab: %r" % (
            label, i + 1, x, y)


def rel_near(a, b, label, rtol, atol=0.0):
    """`a` within `rtol` of the largest |b|, plus `atol` (a relative bound on an array; NaN places and infinities equal).  In the
    measurement mode the comparison is written and only the size of a finite difference is exempt."""
    ok, why, _w = spread_check(a, b, label, float("inf"))
    assert ok, why
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if measuring():
        measure(label, a, b, bound=atol + rtol * (float(np.max(np.abs(b[np.isfinite(b)]))) if np.isfinite(b).any() else 0.0))
        return
    fin = np.isfinite(a) & np.isfinite(b)
    if not fin.any():
        return
    d = np.abs(a[fin] - b[fin])
    k = int(np.argmax(d))
    lim = atol + rtol * float(np.max(np.abs(b[fin])))
    assert float(d[k]) <= lim, "%s: python %r vs matlab %r (largest difference %g, over %g = %g x the largest |matlab| + %g)" % (
        label, float(a[fin][k]), float(b[fin][k]), float(d[k]), lim, rtol, atol)


def state_check(a, b, label, rtol, atol):
    """A number of a SOLVED state: within `rtol` of the array's largest |b| or within `atol` absolute.  Returns
    `(within, why, '')` as `spread_check` does."""
    ok, why, _w = spread_check(a, b, label, float("inf"))
    if not ok:
        return False, why, ""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    fin = np.isfinite(a) & np.isfinite(b)
    if not fin.any():
        return True, "", ""
    d = np.abs(a[fin] - b[fin])
    k = int(np.argmax(d))
    lim = max(rtol * float(np.max(np.abs(b[fin]))), atol)
    if float(d[k]) > lim:
        return False, "%s: python %r vs matlab %r (largest difference %g, over %g)" % (
            label, float(a[fin][k]), float(b[fin][k]), float(d[k]), lim), ""
    return True, "", ""


def _swalk(a, b, path, label, s, errs, rule=None):
    """One value of a spec (or any dict/list/array/number tree) against MATLAB's: the structure exactly, every
    number measured (measuring) or held to the machine spread `s` (`spread_check`)."""
    ka, kb = Diff._kind(a), Diff._kind(b)
    if ka != kb:
        errs.append("%s: type %s vs %s" % (path, ka, kb))
        return
    last = path.rsplit(".", 1)[-1]
    if (s is not None or rule is not None) and last in machine_spread.PATH_LEAVES:
        return

    def num(x, y):
        lab = "%s.%s" % (label, path.lstrip(".")) if path else label
        if measuring():
            ok, why, _w = spread_check(x, y, lab, float("inf"))      # only the size of a finite difference is exempt
            if not ok:
                errs.append(why)
            else:
                measure(lab, x, y)
            return
        if rule is not None:
            ok, why, worse = state_check(x, y, lab, rule[0], rule[1])
        else:
            ok, why, worse = spread_check(x, y, lab, s)
        if not ok:
            errs.append(why)
        elif worse:
            errs.append(worse)
    if ka == "dict":
        for key in sorted(set(a) | set(b)):
            p = path + "." + key if path else key
            if key not in a:
                errs.append("%s: missing in the first" % p)
            elif key not in b:
                errs.append("%s: missing in the second" % p)
            else:
                _swalk(a[key], b[key], p, label, s, errs, rule)
    elif ka == "list":
        if len(a) != len(b):
            errs.append("%s: length %d vs %d" % (path, len(a), len(b)))
        elif a and all(Diff._kind(x) == "float" for x in a) and all(Diff._kind(x) == "float" for x in b):
            num(np.array(a, dtype=float), np.array(b, dtype=float))
        else:
            for i, (x, y) in enumerate(zip(a, b)):
                _swalk(x, y, "%s.%d" % (path, i), label, s, errs, rule)
    elif ka == "array":
        if a.shape != b.shape or a.dtype != b.dtype:
            errs.append("%s: array %s %s vs %s %s" % (path, a.shape, a.dtype, b.shape, b.dtype))
        elif a.dtype.kind == "f":
            num(a, b)
        elif not np.array_equal(a, b):
            errs.append("%s: arrays differ" % path)
    elif ka == "float":
        num(np.array(a), np.array(b))
    elif ka in ("int", "bool", "str"):
        if a != b:
            errs.append("%s: %r vs %r" % (path, a, b))
    elif ka != "None":
        errs.append("%s: unexpected type %s" % (path, ka))


def spec_walk(py, ref, label, s=None, rule=None):
    """A spec against MATLAB's, ignoring `rx_path`: structure exactly; numbers measured (PYDESIGN_MEASURE) or held to
    the machine spread `s`.  Raises AssertionError listing the first five differences."""
    py, ref = dict(py), dict(ref)
    py.pop("rx_path", None)
    ref.pop("rx_path", None)
    errs = []
    _swalk(py, ref, "", label, s, errs, rule)
    assert errs == [], "%s: %s" % (label, errs[:5])


def deck_walk(py_txt, ref_txt, label, s=None, rule=None):
    """A deck against MATLAB's: the same number of lines and, in a line that differs, the same words (the numbers with a
    decimal point masked); the numbers of such a line are one array, measured or held to the machine spread `s`."""
    a, b = py_txt.split("\n"), ref_txt.split("\n")
    assert len(a) == len(b), "%s: deck has %d lines, MATLAB's %d" % (label, len(a), len(b))
    cur, key, errs = None, None, []
    for i, (x, y) in enumerate(zip(a, b)):
        ys = y.strip()
        if ys.startswith("iElt="):
            cur, key = int(ys.split("=")[1]), None
        if "=" in ys:
            key = ys.split("=")[0].strip()
        if x == y:
            continue
        if _NUM.sub("#", x) != _NUM.sub("#", y):
            errs.append("line %d: the words differ\n  python: %r\n  matlab: %r" % (i + 1, x, y))
            continue
        va = np.array([float(v) for v in _NUM.findall(x)])
        vb = np.array([float(v) for v in _NUM.findall(y)])
        lab = "%s.deck.%s" % (label, key)
        if measuring():
            ok, why, _w = spread_check(va, vb, lab, float("inf"))
            if not ok:
                errs.append("line %d: %s" % (i + 1, why))
            else:
                measure(lab, va, vb)
            continue
        if rule is not None:
            ok, why, _w = state_check(va, vb, lab, rule[0], rule[1])
        else:
            ok, why, _w = spread_check(va, vb, lab, s)
        if not ok:
            errs.append("line %d (element %s, key %s): %s\n  python: %r\n  matlab: %r" % (i + 1, cur, key, why, x, y))
    assert errs == [], "%s: %s" % (label, errs[:3])


# --- helpers of slice S5 (the exit pupil and the wavefront) --------------------------------------------------------
import copy  # noqa: E402
import re  # noqa: E402

# The lead's ruling of 2026-12-26, from a run of these tests on an Apple-silicon Mac (engine rays within 2.3e-13 m
# of MATLAB's): the largest differences there were 1.6e-11 m in an exit pupil's place (found from the crossing of
# two chief rays 3e-4 rad apart, which amplifies the rays' last bits) and 6.9e-11 m in an afocal exit pupil's
# (two nearly parallel lines).  On a machine whose engine is MATLAB's bit for bit (`strict()`) both are 1e-11.
ATOL_PUPIL = Tol(1e-9, strict=0.0)     # m: every number downstream of the exit-pupil finder
ATOL_XP = Tol(1e-8, strict=0.0)        # m: the results of exit_pupil and what it writes

from pymacos.design.telescope import Telescope as _Telescope  # noqa: E402


def _mersenne_bias():
    t = _mersenne()
    t.set_field_bias(5)
    return t


# the twelve cases of ref/d5/d5_pupil.mat: those of ALL_CASES and mersenne_bias (kept out of ALL_CASES, whose names
# the tests of slice S3 pair with d5_emit.mat and d5_layout.mat)
PUPIL_CASES = dict(ALL_CASES)
PUPIL_CASES["mersenne_bias"] = _mersenne_bias


def load_ref_pupil(squeeze_me=True):
    """REF of ref/d5/d5_pupil.mat (twelve cases that run the engine, see ref/d5/export_d5_pupil.m)."""
    return scipy.io.loadmat(os.path.join(REFDIR, "d5_pupil.mat"), squeeze_me=squeeze_me,
                            struct_as_record=False)["REF"]


def snap(t):
    """The export's `state_`: the spec without rx_path, the text of the deck last written, the engine's source."""
    from pymacos.design import session
    sp = t.spec
    path = sp.pop("rx_path", "")
    txt = ""
    if path:
        with open(path, "rb") as fh:
            txt = fh.read().decode("utf-8")
    with session.quiet():
        zsrc, pos, dr, finite = session.engine().src_fov()
    return {"spec": sp, "txt": txt, "fov": {"zSrc": float(zsrc), "src_pos": np.array(pos, dtype=float),
                                            "src_dir": np.array(dr, dtype=float), "src_finite": bool(finite)}}


def engine_paths(spec):
    """The keys of a Python spec that hold numbers the engine found: `[(path, atol)]` (SPEC_D5_S5 section 5).  After
    add_pupil: the exit pupil's Vpt, psi, Kr, zElt, the image reference's zElt, pupil.ep_vpt and pupil.ep_radius;
    after align_exit_reference and exit_pupil: the terminal's Vpt and psi and afocal.pupil (not `placed`)."""
    out = []
    p = spec.get("pupil")
    if p:
        ep, im = int(p["ep_elt"]) - 1, int(p["img_elt"]) - 1
        for k in ("Vpt", "psi", "Kr", "zElt"):
            out.append((("elt", ep, k), ATOL_PUPIL))
        out.append((("elt", im, "zElt"), ATOL_PUPIL))
        out.append((("pupil", "ep_vpt"), ATOL_PUPIL))
        out.append((("pupil", "ep_radius"), ATOL_PUPIL))
    af = spec.get("afocal")
    if af and af.get("aligned"):
        n = len(spec["elt"]) - 1
        out.append((("elt", n, "Vpt"), ATOL_XP))
        out.append((("elt", n, "psi"), ATOL_XP))
        for k in af.get("pupil", {}):
            if k != "placed":
                out.append((("afocal", "pupil", k), ATOL_XP))
    return out


def _get(d, path):
    for k in path:
        d = d[k]
    return d


def spec_equal_except(py, ref, near_paths, label):
    """ONE comparison of a spec: equal (S1's Diff at tolerance 0) except the keys of `near_paths`, which are
    compared by `near` (each with its own atol) and then taken from the reference.  Where the engine is not
    MATLAB's bit for bit (`strict()` false) and the spec holds engine-made numbers (`near_paths` not empty), every
    other number is compared at the largest of those tolerances; types, shapes, keys and text stay equal."""
    py = copy.deepcopy(py)
    py.pop("rx_path", None)
    for path, atol in near_paths:
        b = _get(ref, path)
        a = _get(py, path)
        near(a, b, label + "." + ".".join(str(k) for k in path), atol)
        node = _get(py, path[:-1])
        node[path[-1]] = copy.deepcopy(b)
    loose = None if (strict() or not near_paths) else max(atol for _p, atol in near_paths)
    d = Diff(py, ref, tol=0, ignore=("rx_path",), atol=loose, label=label)
    assert d.out == [], "%s: %s" % (label, d.out[:5])


_NUM = re.compile(r"[-+]?\d+\.\d*(?:[Ee][-+]?\d+)?")
_DECK_KEYS = ("KrElt", "psiElt", "VptElt", "RptElt", "zElt", "TElt")


def deck_equal_except(py_txt, ref_txt, near_elts, label):
    """ONE comparison of a deck: line for line equal, except the lines of the keys KrElt, psiElt, VptElt, RptElt,
    zElt and TElt (and the continuation lines of TElt) inside the blocks `iElt=` of `near_elts` ({iElt: atol}),
    which must have the same text but for their numbers; the numbers go through `near`.  Where the engine is
    not MATLAB's bit for bit (`strict()` false) and the deck holds engine-made numbers (`near_elts` not empty), any
    other line may differ in its numbers too, by no more than the largest of those tolerances."""
    if measuring():
        deck_walk(py_txt, ref_txt, label)
        return
    loose = None if (strict() or not near_elts) else max(near_elts.values())
    a, b = py_txt.split("\n"), ref_txt.split("\n")
    assert len(a) == len(b), "%s: deck has %d lines, MATLAB's %d" % (label, len(a), len(b))
    cur, key = None, None
    for i, (x, y) in enumerate(zip(a, b)):
        ys = y.strip()
        if ys.startswith("iElt="):
            cur, key = int(ys.split("=")[1]), None
        if "=" in ys:
            key = ys.split("=")[0].strip()
        if x == y:
            continue
        if not (cur in near_elts and key in _DECK_KEYS) and loose is not None:
            assert _NUM.sub("#", x) == _NUM.sub("#", y), "%s line %d\n  python: %r\n  matlab: %r" % (label, i + 1, x, y)
            near([float(v) for v in _NUM.findall(x)], [float(v) for v in _NUM.findall(y)],
                 label + ".deck.other lines", loose)
            continue
        assert cur in near_elts and key in _DECK_KEYS, "%s line %d (element %s, key %s)\n  python: %r\n  matlab: %r" \
            % (label, i + 1, cur, key, x, y)
        assert _NUM.sub("#", x) == _NUM.sub("#", y), "%s line %d\n  python: %r\n  matlab: %r" % (label, i + 1, x, y)
        near([float(v) for v in _NUM.findall(x)], [float(v) for v in _NUM.findall(y)], label + ".deck." + key,
             near_elts[cur])


def lines_equal_near(py_lines, ref_lines, label, atol):
    """Two lists of deck lines: equal; where the engine is not MATLAB's bit for bit (`strict()` false) a line may
    differ in its numbers, by no more than `atol`."""
    if py_lines == ref_lines:
        return
    if measuring():
        measure_lines(py_lines, ref_lines, label)          # written; then judged as outside the measurement mode
    bad = [(i, x, y) for i, (x, y) in enumerate(zip(py_lines, ref_lines)) if x != y]
    assert len(py_lines) == len(ref_lines), "%s: %d lines vs %d" % (label, len(py_lines), len(ref_lines))
    assert not strict(), "%s line %d\n  python: %r\n  matlab: %r" % ((label,) + bad[0])
    for i, x, y in bad:
        assert _NUM.sub("#", x) == _NUM.sub("#", y), "%s line %d\n  python: %r\n  matlab: %r" % (label, i, x, y)
        near([float(v) for v in _NUM.findall(x)], [float(v) for v in _NUM.findall(y)], label + ".lines", atol)


_ZERO_SIGN = re.compile(r"[-+](?=0\.0+(?!\d))")


def _unsigned_zero(tok):
    """`tok` with the sign taken off every number in it that is zero at its printed precision (`-0.000`, `+0.00`)."""
    return _ZERO_SIGN.sub("", tok)


def text_equal_near(py_txt, ref_txt, label, atol=1e-11, rtol=2e-4):
    """A printed table: equal text; where the engine is not MATLAB's bit for bit (`strict()` false) the words must
    be equal and each printed number within `atol + rtol |MATLAB's|` (a number printed to four or five figures
    can turn its last figure on a difference in the fifteenth, and one that is rounding, 4e-15, prints anew)."""
    if py_txt == ref_txt:
        return
    if measuring():
        measure_lines(py_txt.split("\n"), ref_txt.split("\n"), label)      # written; then judged as outside
    assert not strict(), "%s:\n%s\nMATLAB:\n%s" % (label, py_txt, ref_txt)
    a, b = py_txt.split("\n"), ref_txt.split("\n")
    assert len(a) == len(b), "%s: %d lines vs %d" % (label, len(a), len(b))

    def num(t):
        try:
            return float(t)
        except ValueError:
            return None
    for i, (x, y) in enumerate(zip(a, b)):
        tx, ty = x.split(), y.split()
        assert len(tx) == len(ty), "%s line %d\n  python: %r\n  matlab: %r" % (label, i + 1, x, y)
        for p, q in zip(tx, ty):
            fp, fq = num(p), num(q)
            if fp is None or fq is None:
                # another machine: a printed number that is zero at its printed precision has no sign (`-0.000` is
                # `+0.000`: the sign of a rounding residue is not a result; on the strict machine the text is exact)
                assert p == q or _unsigned_zero(p) == _unsigned_zero(q), \
                    "%s line %d\n  python: %r\n  matlab: %r" % (label, i + 1, x, y)
            else:
                assert abs(fp - fq) <= atol + rtol * abs(fq), "%s line %d\n  python: %r\n  matlab: %r" % (label, i + 1, x, y)


def engine_elts(spec):
    """`{iElt: atol}` of the elements whose deck lines hold engine numbers (as `engine_paths`)."""
    out = {}
    p = spec.get("pupil")
    if p:
        out[int(p["ep_elt"])] = ATOL_PUPIL
        out[int(p["img_elt"])] = ATOL_PUPIL
    af = spec.get("afocal")
    if af and af.get("aligned"):
        out[len(spec["elt"])] = ATOL_XP
    return out


def state_equal(snp, S, label):
    """A state (`snap`) against the export's state S: the spec, the deck text and the engine's source."""
    ref_spec_ = specio.spec_from_matlab(S.spec)
    spec_equal_except(snp["spec"], ref_spec_, engine_paths(snp["spec"]), label + ".spec")
    deck_equal_except(snp["txt"], str(S.txt), engine_elts(snp["spec"]), label)
    f, g = snp["fov"], S.fov
    # the source stands off from the lowest element, so its position follows an engine-placed element's
    tol = max([near.atol] + [a for _p, a in engine_paths(snp["spec"])])
    near(f["zSrc"], float(g.zSrc), label + ".fov.zSrc", tol)
    near(f["src_pos"], np.asarray(g.src_pos, dtype=float).reshape(-1), label + ".fov.src_pos", tol)
    near(f["src_dir"], np.asarray(g.src_dir, dtype=float).reshape(-1), label + ".fov.src_dir", tol)
    assert f["src_finite"] == bool(g.src_finite), label + ".fov.src_finite"


# --- helpers of slice S9 (the apertures) -------------------------------------------------------------------------
ATOL_AP = Tol(1e-11, strict=0.0)            # every aperture number (m) that the engine's rays make: S4's ATOL

# the ten runs of ref/d5/d5_apertures.mat: name -> (case of PUPIL_CASES, prep, fields); the same calls as
# ref/d5/export_d5_apertures.m
_F3 = [[0.0, 0.0], [3e-4, 0.0], [0.0, -3e-4], [-2e-4, 2e-4]]
APERTURE_RUNS = {
    "p01_tma": ("tma_fp", "", None),
    "p02_tma_fp3": ("tma_fp", "fp3", _F3),
    "p03_bias_dec": ("tma_bias_decenter", "fp3", _F3),
    "p04_fold": ("tma_fold", "fp3", _F3),
    "p05_sz": ("sz_tma", "", _F3),
    "p06_cass": ("cass", "fp3", None),
    "p07_hole": ("cass_hole", "", _F3),
    "p08_afocal": ("mersenne", "fp3", _F3),
    "p09_pupil": ("tma_fp", "fp3_pupil", None),
    "p10_four": ("four_mirror", "", None),
}


def load_ref_apertures(squeeze_me=True):
    """REF of ref/d5/d5_apertures.mat (ten runs and the fourteen frames, see ref/d5/export_d5_apertures.m)."""
    return scipy.io.loadmat(os.path.join(REFDIR, "d5_apertures.mat"), squeeze_me=squeeze_me,
                            struct_as_record=False)["REF"]


def ap_snap(t):
    """The export's `state_` of slice S9: the spec without rx_path and the text of the deck last written."""
    sp = t.spec
    path = sp.pop("rx_path", "")
    txt = ""
    if path:
        with open(path, "rb") as fh:
            txt = fh.read().decode("utf-8")
    return {"spec": sp, "txt": txt}


def _ap_paths(py_spec, ref_spec_):
    """`[(path, ATOL_AP)]` of the elements' `ap` and `ap_rect` that are numbers (in both, or the test fails here)."""
    out = []
    for i, (a, b) in enumerate(zip(py_spec["elt"], ref_spec_["elt"])):
        for key in ("ap", "ap_rect"):
            assert (a[key] is None) == (b[key] is None), "element %d %s: %r vs %r" % (i + 1, key, a[key], b[key])
            if a[key] is not None:
                out.append((("elt", i, key), ATOL_AP))
    return out


def deck_equal_keys(py_txt, ref_txt, near_keys, label):
    """Like `deck_equal_except`, with the allowed keys per element: `near_keys` = {iElt: (set of keys, atol)}.
    The same rule for a machine whose engine is not MATLAB's bit for bit: other lines may then differ in their
    numbers by no more than the largest tolerance given."""
    if measuring():
        deck_walk(py_txt, ref_txt, label)
        return
    loose = None if (strict() or not near_keys) else max(v[1] for v in near_keys.values())
    a, b = py_txt.split("\n"), ref_txt.split("\n")
    assert len(a) == len(b), "%s: deck has %d lines, MATLAB's %d" % (label, len(a), len(b))
    cur, key = None, None
    for i, (x, y) in enumerate(zip(a, b)):
        ys = y.strip()
        if ys.startswith("iElt="):
            cur, key = int(ys.split("=")[1]), None
        if "=" in ys:
            key = ys.split("=")[0].strip()
        if x == y:
            continue
        if not (cur in near_keys and key in near_keys[cur][0]) and loose is not None:
            assert _NUM.sub("#", x) == _NUM.sub("#", y), "%s line %d\n  python: %r\n  matlab: %r" % (label, i + 1, x, y)
            near([float(v) for v in _NUM.findall(x)], [float(v) for v in _NUM.findall(y)],
                 label + ".deck.other lines", loose)
            continue
        assert cur in near_keys and key in near_keys[cur][0], \
            "%s line %d (element %s, key %s)\n  python: %r\n  matlab: %r" % (label, i + 1, cur, key, x, y)
        assert _NUM.sub("#", x) == _NUM.sub("#", y), "%s line %d\n  python: %r\n  matlab: %r" % (label, i + 1, x, y)
        near([float(v) for v in _NUM.findall(x)], [float(v) for v in _NUM.findall(y)], label + ".deck." + key,
             near_keys[cur][1])


def ap_state_equal(snp, S, label):
    """A state of slice S9 against the export's state S: spec and deck text equal but for the numbers the engine
    made: the apertures (`ap`, `ap_rect`, the `ApVec` lines; ATOL_AP) and, with a pupil, S5's."""
    ref_spec_ = specio.spec_from_matlab(S.spec)
    paths = engine_paths(snp["spec"]) + _ap_paths(snp["spec"], ref_spec_)
    spec_equal_except(snp["spec"], ref_spec_, paths, label + ".spec")
    keys = {}
    for k, atol in engine_elts(snp["spec"]).items():
        keys[k] = ({"KrElt", "psiElt", "VptElt", "RptElt", "zElt", "TElt"}, atol)
    for i, e in enumerate(ref_spec_["elt"]):
        if e["ap"] is not None or e["ap_rect"] is not None:
            old = keys.get(i + 1, (set(), ATOL_AP))
            keys[i + 1] = (old[0] | {"ApVec"}, max(old[1], ATOL_AP))
    deck_equal_keys(snp["txt"], str(S.txt), keys, label)


# --- helpers of slice S8 (clipping, off-axis sections, focal-plane alignment) ----------------------------------------
ATOL_OFFAXIS = Tol(1e-11, strict=0.0)       # every number of ref/d5/d5_offaxis.mat that the engine or a fit made (S4's ATOL)
# The lead's ruling on align_focal_plane's fitted plane (2026-12-26; the strict values measured again 2026-12-27, with
# both long products of the method MATLAB's to the last bit and every floor at 0).  The plane's normal is the third
# singular vector of the foci about their centre (`svd`: not reproduced).  On the machine that made the answers the
# foci are MATLAB's (but one last bit in 2 of 15 alignments) and the normal differs by 5.9e-15 at most, mostly by one
# last bit.  `tilt_deg` is acosd of a cosine that is 1 to a few 1e-16 where the detector faces the chief ray: two last
# bits of that cosine are 1.5e-6 degrees (measured: 1.48e-6 in `a07_fold`, 8.5e-7 in `a15_hole`, 2.6e-13 at most where
# the tilt is not zero).  Each strict value is the smallest of 1, 2, 5 x 10^k at least ten times the measurement.
# On another machine the rays differ (2.3e-13 m) and a focus by 6e-13 m, which is 1e-9 in the normal: the first values.
ATOL_AFP_PSI = Tol(1e-8, strict=1e-13)       # the detector's fitted normal (a unit vector's components; 1e-8 rad is 0.002 arc second)
ATOL_AFP_TILT_DEG = Tol(2e-5, strict=2e-5)   # degrees


def load_ref_offaxis(squeeze_me=True):
    """REF of ref/d5/d5_offaxis.mat (REF.clip, REF.off, REF.afp: see ref/d5/export_d5_offaxis.m)."""
    return scipy.io.loadmat(os.path.join(REFDIR, "d5_offaxis.mat"), squeeze_me=squeeze_me,
                            struct_as_record=False)["REF"]


def snap_txt(t):
    """The export's `state_` of slice S8: the spec without rx_path and the text of the deck last written."""
    sp = t.spec
    path = sp.pop("rx_path", "")
    txt = ""
    if path:
        with open(path, "rb") as fh:
            txt = fh.read().decode("utf-8")
    return {"spec": sp, "txt": txt}


def ml_str(x):
    """A MATLAB char as scipy gives it: '' for an empty one."""
    return "" if np.size(x) == 0 else str(x)


def kwargs_of(args):
    """The name-value cell of the export as a dict of Python keyword arguments."""
    a = list(np.atleast_1d(args)) if np.size(args) else []
    out = {}
    for i in range(0, len(a), 2):
        v = a[i + 1]
        out[str(a[i])] = v if isinstance(v, (str, bool)) else (np.asarray(v, dtype=float) if np.ndim(v) else float(v))
    return out


def state_equal_txt(snp, S, label, extra_paths=(), extra_elts=None):
    """A state (`snap_txt`) against the export's state S (spec and deck text), as `state_equal` does, with the
    keys and deck lines of `extra_paths` ([(path, atol)]) and `extra_elts` ({iElt: atol}) taken by `near`, beside
    those the pupil put there."""
    ref = specio.spec_from_matlab(S.spec)
    paths = list(engine_paths(snp["spec"])) + list(extra_paths)
    elts = dict(engine_elts(snp["spec"]))
    elts.update(extra_elts or {})
    spec_equal_except(snp["spec"], ref, paths, label + ".spec")
    deck_equal_except(snp["txt"], str(S.txt), elts, label)


# --- helpers of slice S6 (optimize) --------------------------------------------------------------------------------
import warnings  # noqa: E402

from pymacos.design.errors import DesignWarning  # noqa: E402

# Every number that comes out of a solve (the solved conics, radii, positions, asphere terms, wfe_after, the chief_*,
# fnum_after, plate_scale_change, and what follows from them in `after`, `w`, `T`) is compared as
#     abs(a - b) <= RTOL_SOLVE * scale + ATOL_SOLVE,   scale = the largest |b| of the quantity.
# The lead's ruling of 2026-12-26, from the tables of differences on two machines:
# - Where the engine is MATLAB's bit for bit (`strict()`; the Linux machine that made the answers): both 0.  Every
#   solved number of the twenty stored solves came out EQUAL to MATLAB's there, the counts of iterations and the
#   stop reasons too.
# - On another machine (an Apple-silicon Mac, rays within 2.3e-13 m of MATLAB's) the engine's optimizer takes
#   another path: other iteration counts, other stop reasons, and designs that differ by what the merit leaves
#   undetermined where a solve stopped.  Measured there: conics up to 0.5 % (a solve of three conics on one field)
#   and 0.4 %, an asphere term 3 %, a wavefront error after the solve 3.5 %, image points 4e-9 m.  That is the
#   optimizer's reproducibility between machines, MATLAB's own included, not the port's.  So there the solved
#   numbers get a sanity bound only, RTOL_SOLVE_LOOSE of the quantity's scale plus a floor by kind, and the counts
#   and stop reasons are not compared.
RTOL_SOLVE = 0.0
ATOL_SOLVE = 0.0
RTOL_SOLVE_LOOSE = 0.3          # the Mac's largest: a map after a solve with tilts free, 18 % of its scale
ATOL_SOLVE_LOOSE = {            # floors, by the last word of a label; measured largest on the Mac in brackets
    "wfe_after": 1e-12, "W": 1e-12, "rms": 1e-12,                    # m   [3.8e-15, 2.3e-14 where the scale is as small]
    "chief_shift_m": 1e-8, "T": 1e-7,                                # m   [3e-9, 4.2e-9]
    "chief_turn_deg": 1e-5, "chief_off_normal_deg": 1e-5,            # deg [3.5e-7]
    "plate_scale_change": 1e-9,                                      # -   [6.3e-15]
}
ATOL_SOLVE_LOOSE_OTHER = 1e-9   # design variables and deck numbers


class SolveNear:
    """Comparison of numbers that come out of a solve.  Records, per label, the largest absolute difference and the
    scale of the quantity (the largest |stored|)."""

    def __init__(self):
        self.seen = {}

    def __call__(self, a, b, label):
        a = np.asarray(a, dtype=float)
        b = np.asarray(b, dtype=float)
        assert a.shape == b.shape, "%s: shape %s vs %s" % (label, a.shape, b.shape)
        na, nb = np.isnan(a), np.isnan(b)
        assert np.array_equal(na, nb), "%s: NaNs are not in the same places" % label
        ok = ~na
        sa, sb = a[ok], b[ok]
        d = np.where(np.isinf(sa) & (sa == sb), 0.0, np.abs(sa - sb))
        mx = float(d.max()) if d.size else 0.0
        scale = float(np.max(np.abs(sb[np.isfinite(sb)]))) if np.any(np.isfinite(sb)) else 0.0
        old = self.seen.get(label, (0.0, 0.0))
        self.seen[label] = (max(old[0], mx), max(old[1], scale))
        k = int(np.argmax(np.where(np.isinf(sa) & (sa == sb), 0.0, np.abs(sa - sb)))) if sa.size else 0
        if strict():
            bound = RTOL_SOLVE * scale + ATOL_SOLVE
            # (`chief_turn_deg` and `chief_off_normal_deg` had an allowance of two units in the last place of the
            # angle, for MATLAB's acosd; with `mlmath.acosd` they are equal: no allowance)
        else:
            bound = RTOL_SOLVE_LOOSE * scale + ATOL_SOLVE_LOOSE.get(label.rsplit(".", 1)[-1], ATOL_SOLVE_LOOSE_OTHER)
        if measuring():
            measure(label, a, b, bound=bound)
            return
        assert mx <= bound, "%s: python %r vs matlab %r (largest difference %g, scale %g, bound %g)" % (
            label, sa[k] if sa.size else None, sb[k] if sb.size else None, mx, scale, bound)


solve_near = SolveNear()


def spec_equal_solved(py, ref, near_paths, solve_paths, label, atol_last=None, rel_last=None):
    """`spec_equal_except` with a second list, `solve_paths`, of keys that come out of a solve (compared by
    `solve_near`; the keys named in `atol_last`, {last key of the path: atol}, by `near` at that absolute bound).
    On another machine a template that is in tests/machine_spread.py is held, when the rule above fails, to the
    machine spread (`spec_walk`: the structure exactly, the numbers within the spread)."""
    try:
        _spec_equal_solved(py, ref, near_paths, solve_paths, label, atol_last, rel_last)
    except AssertionError as e0:
        s = spread()
        if s is None:
            raise
        try:
            spec_walk(py, ref, label, s)
        except AssertionError as e1:
            raise AssertionError("%s\n  (the present rule said first: %s)" % (e1, str(e0)[:300])) from None


def _spec_equal_solved(py, ref, near_paths, solve_paths, label, atol_last=None, rel_last=None):
    py = copy.deepcopy(py)
    py.pop("rx_path", None)
    for path, atol in near_paths:
        b, a = _get(ref, path), _get(py, path)
        near(a, b, label + "." + ".".join(str(k) for k in path), atol)
        _get(py, path[:-1])[path[-1]] = copy.deepcopy(b)
    for path in solve_paths:
        b, a = _get(ref, path), _get(py, path)
        if rel_last and path[-1] in rel_last:
            rel_near(a, b, label + "." + ".".join(str(k) for k in path if not isinstance(k, int)), rel_last[path[-1]])
        elif atol_last and path[-1] in atol_last:
            near(a, b, label + "." + ".".join(str(k) for k in path if not isinstance(k, int)), atol_last[path[-1]])
        else:
            solve_near(a, b, label + "." + ".".join(str(k) for k in path if not isinstance(k, int)))
        _get(py, path[:-1])[path[-1]] = copy.deepcopy(b)
    # on another machine's engine, what remains may hold numbers that follow from engine-made ones (as in
    # spec_equal_except): compared at the largest tolerance of the listed keys
    loose = None if (strict() or not near_paths) else max(atol for _p, atol in near_paths)
    d = Diff(py, ref, tol=0, ignore=("rx_path",), atol=loose, label=label)
    assert d.out == [], "%s: %s" % (label, d.out[:5])


_SOLVE_DECK_KEYS = _DECK_KEYS + ("KcElt", "AsphCoef")


def deck_equal_solved(py_txt, ref_txt, near_elts, solve_elts, label, keys=None, atol_keys=None, rel_keys=None):
    """`deck_equal_except` with `solve_elts` (a set of iElt) whose lines of KrElt, KcElt, psiElt, VptElt, RptElt,
    TElt and AsphCoef may differ in their numbers, which go through `solve_near`.  `keys`: the deck keys of those
    lines when they are not that default (slice S7 adds ZernCoef); `atol_keys`: {key: atol}, the keys of those
    lines held to `near` at that absolute bound instead.  On another machine a template that is in
    tests/machine_spread.py is held, when the rule above fails, to the machine spread (`deck_walk`)."""
    if measuring():
        deck_walk(py_txt, ref_txt, label)
        return
    try:
        _deck_equal_solved(py_txt, ref_txt, near_elts, solve_elts, label, keys, atol_keys, rel_keys)
    except AssertionError as e0:
        s = spread()
        if s is None:
            raise
        try:
            deck_walk(py_txt, ref_txt, label, s)
        except AssertionError as e1:
            raise AssertionError("%s\n  (the present rule said first: %s)" % (e1, str(e0)[:300])) from None


def _deck_equal_solved(py_txt, ref_txt, near_elts, solve_elts, label, keys=None, atol_keys=None, rel_keys=None):
    keys = _SOLVE_DECK_KEYS if keys is None else keys
    a, b = py_txt.split("\n"), ref_txt.split("\n")
    assert len(a) == len(b), "%s: deck has %d lines, MATLAB's %d" % (label, len(a), len(b))
    cur, key = None, None
    for i, (x, y) in enumerate(zip(a, b)):
        ys = y.strip()
        if ys.startswith("iElt="):
            cur, key = int(ys.split("=")[1]), None
        if "=" in ys:
            key = ys.split("=")[0].strip()
        if x == y:
            continue
        assert _NUM.sub("#", x) == _NUM.sub("#", y), "%s line %d\n  python: %r\n  matlab: %r" % (label, i + 1, x, y)
        va, vb = [float(v) for v in _NUM.findall(x)], [float(v) for v in _NUM.findall(y)]
        if cur in solve_elts and rel_keys and key in rel_keys:
            rk = rel_keys[key]                                   # a relative bound, or (relative, absolute)
            rel_near(va, vb, label + ".deck." + key, *(rk if isinstance(rk, tuple) else (rk,)))
        elif cur in solve_elts and atol_keys and key in atol_keys:
            near(va, vb, label + ".deck." + key, atol_keys[key])
        elif cur in solve_elts and key in keys:
            solve_near(va, vb, label + ".deck." + key)
        elif not (cur in near_elts and key in _DECK_KEYS) and not strict() and near_elts:
            near(va, vb, label + ".deck.other lines", max(near_elts.values()))
        else:
            assert cur in near_elts and key in _DECK_KEYS, "%s line %d (element %s, key %s)\n  python: %r\n  matlab: %r" \
                % (label, i + 1, cur, key, x, y)
            near(va, vb, label + ".deck." + key, near_elts[cur])


def load_ref_optimize(squeeze_me=True):
    """REF of ref/d5/d5_optimize.mat (twenty runs of optimize and REF.errors, see ref/d5/export_d5_optimize.m)."""
    return scipy.io.loadmat(os.path.join(REFDIR, "d5_optimize.mat"), squeeze_me=squeeze_me,
                            struct_as_record=False)["REF"]


def m2py(v):
    """A value of a MATLAB `args` cell as scipy gives it -> what `optimize` is called with: a 0-d or 1 x 1 number is
    a float, an array is a float array, a char row is a str."""
    if isinstance(v, str):
        return v
    a = np.asarray(v)
    if a.dtype.kind in "US":
        return str(v)
    a = a.astype(float)
    return float(a) if a.ndim == 0 else a


def args_to_kwargs(args):
    """The `args` cell of a stored run (names and values in order) as keyword arguments of `optimize`; `hold_image`
    is a bool."""
    a = list(args)
    kw = {}
    for i in range(0, len(a), 2):
        name, val = str(a[i]), a[i + 1]
        kw[name] = bool(np.asarray(val).reshape(-1)[0]) if name == "hold_image" else m2py(val)
    return kw


def prep_telescope(base, prep):
    """The export's `run_` before the solve: the telescope `base` and what `prep` does to it."""
    t = ALL_CASES[base]()
    if prep == "":
        pass
    elif prep == "build":
        t.build()
    elif prep == "bias2":
        t.set_field_bias(2.0)
        t.build()
    elif prep == "pupil":
        t.build()
        t.add_pupil()
    else:
        raise ValueError(prep)
    return t


_OPT_RUNS = {}


def run_optimize(name):
    """ONE run of ref/d5/export_d5_optimize.m (`run_`) in Python, cached: the telescope, the call, and the states
    the export stored.  Returns a dict: `t`, `kw` (the arguments), `before` (snap), `res`, `warns` (the
    DesignWarnings raised, in order), `opt_txt` (the text of the deck optimize wrote for the solve), `after`
    (snap), `w` (W, M, rms after the solve), `T` (image_points after the solve)."""
    from pymacos.design import session
    if name in _OPT_RUNS:
        return _OPT_RUNS[name]
    session.macos(256)
    R = getattr(load_ref_optimize(), name)
    t = prep_telescope(str(R.base), "" if np.size(R.prep) == 0 else str(R.prep))
    kw = args_to_kwargs(R.args)
    prep = "" if np.size(R.prep) == 0 else str(R.prep)
    if prep == "":                                  # no deck of THIS telescope is loaded yet: the export's fov is []
        sp = t.spec
        sp.pop("rx_path", None)
        before = {"spec": sp, "txt": "", "fov": None}
    else:
        before = snap(t)
    o = {"t": t, "kw": kw, "before": before}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        o["res"] = t.optimize(**kw)
    o["warns"] = [x.message for x in caught if isinstance(x.message, DesignWarning)]
    with open(t._last_opt_rx, "rb") as fh:
        o["opt_txt"] = fh.read().decode("utf-8")
    o["after"] = snap(t)
    W, M, rms = t.wavefront()
    o["w"] = {"W": W, "M": M, "rms": rms}
    o["T"] = t.image_points([[0.0, 0.0], [0.0, 4e-4]])
    _OPT_RUNS[name] = o
    return o


# --- helpers of slice S7 (freeforms and aspheres) -----------------------------------------------------------------------
SOLVE_DECK_KEYS_FREEFORM = _SOLVE_DECK_KEYS + ("ZernCoef",)


def load_ref_freeform(squeeze_me=True):
    """REF of ref/d5/d5_freeform.mat (thirteen runs of optimize_freeform, five of optimize_aspheres, REF.errors,
    REF.set_freeform_errors and REF.nm: see ref/d5/export_d5_freeform.m)."""
    return scipy.io.loadmat(os.path.join(REFDIR, "d5_freeform.mat"), squeeze_me=squeeze_me,
                            struct_as_record=False)["REF"]


def prep_freeform(base, prep):
    """The export's `run_` of d5_freeform before the call: `prep` '' (nothing), 'build', 'pupil' (build, add_pupil:
    as `prep_telescope`) or 'seed' (build without validation, set_freeform(2, [5 6], [1e-8 0], 'lmon', 0.31))."""
    if prep == "seed":
        t = ALL_CASES[base]()
        t.build("", validate=False)
        t.set_freeform(2, [5, 6], [1e-8, 0], lmon=0.31)
        return t
    return prep_telescope(base, prep)


def run_arg(name, val):
    """One value of a stored `args` cell as the keyword argument `name` takes it (as `args_to_kwargs`)."""
    return args_to_kwargs([name, val])[name]


_FF_RUNS = {}


def run_freeform(name):
    """ONE run of ref/d5/export_d5_freeform.m (`run_`) in Python, cached: the telescope, the call, and the states the
    export stored.  Returns a dict: `t`, `method`, `kw` (the arguments), `before` (snap_txt), `res`, `warns` (the
    DesignWarnings raised, in order), `opt_txt` (optimize_freeform: the text of the deck written for the solve),
    `after` (snap_txt), `w` (W, M, rms after the call)."""
    from pymacos.design import session
    if name in _FF_RUNS:
        return _FF_RUNS[name]
    session.macos(256)
    R = getattr(load_ref_freeform(), name)
    prep = ml_str(R.prep)
    t = prep_freeform(str(R.base), prep)
    kw = args_to_kwargs(R.args)
    o = {"t": t, "method": str(R.method), "kw": kw, "before": snap_txt(t)}
    elts = np.atleast_1d(np.asarray(R.elts, dtype=float))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        o["res"] = getattr(t, o["method"])(elts, **kw)
    o["warns"] = [x.message for x in caught if isinstance(x.message, DesignWarning)]
    if o["method"] == "optimize_freeform":
        with open(t._last_opt_rx, "rb") as fh:
            o["opt_txt"] = fh.read().decode("utf-8")
    o["after"] = snap_txt(t)
    W, M, rms = t.wavefront()
    o["w"] = {"W": W, "M": M, "rms": rms}
    _FF_RUNS[name] = o
    return o


# --- helpers of slice S10 (the figures: ref/d5/d5_figures.mat, ref/d5/export_d5_figures.m) ---------------------------
import shutil  # noqa: E402
import struct  # noqa: E402
import tempfile  # noqa: E402


def _rc():
    return make2_("RC", 1.0, 8.0, 4.0, 0.125)


# the ten runs of the export: run name -> the case of d5_case.m (`rc` is not one of PUPIL_CASES)
FIGURE_RUNS = {"g01_tma": "tma_fp", "g02_sz": "sz_tma", "g03_cass": "cass", "g04_hole": "cass_hole",
               "g05_bias_dec": "tma_bias_decenter", "g06_fold": "tma_fold", "g07_szfold": "sz_fold",
               "g08_four": "four_mirror", "g09_afocal": "mersenne", "g10_rc": "rc"}
FIGURE_CASES = dict(PUPIL_CASES)
FIGURE_CASES["rc"] = _rc

# The figure calls of the export in order, on ONE object: name -> (scene method, its arguments as a function of nE
# and the zoom rectangle).  The four SAVE calls are also made through the public method with `save`.
SAVE_CALLS = ("diagram", "layout_yz", "ortho", "map")

# the tolerance of the numbers a figure takes from the engine's rays (and of what is built from them): 0 where the
# engine is MATLAB's bit for bit (`strict()`: the rule of this slice), S4's ATOL elsewhere
def __getattr__(name):
    """`ATOL_FIG` (the tolerance of a figure's numbers from the engine's rays) is kept in tests/align_bounds.py with the
    other values that differ between machines; `from d5_cases import ATOL_FIG` still works."""
    if name == "ATOL_FIG":
        import align_bounds
        return align_bounds.ATOL_FIG
    raise AttributeError("module %r has no attribute %r" % (__name__, name))


def load_ref_figures(squeeze_me=True):
    """REF of ref/d5/d5_figures.mat (ten runs of 22 figure calls each, see ref/d5/export_d5_figures.m)."""
    return scipy.io.loadmat(os.path.join(REFDIR, "d5_figures.mat"), squeeze_me=squeeze_me,
                            struct_as_record=False)["REF"]


def png_size(path):
    """[width, height] in pixels of a PNG file, from its header."""
    with open(path, "rb") as fh:
        head = fh.read(24)
    assert head[:8] == b"\x89PNG\r\n\x1a\n", "not a PNG: %s" % path
    return list(struct.unpack(">II", head[16:24]))


def _stored_scan(S):
    """A `realize_apertures` scan of the record (fields, wfe, metric) as the dict `view_field_map` reads."""
    return {"fields": np.atleast_2d(np.asarray(S.fields, dtype=float)), "wfe": np.atleast_1d(np.asarray(S.wfe,
            dtype=float)).copy(), "metric": str(S.metric)}


_FIG_RUNS = {}


def run_figures(name):
    """The calls of ref/d5/export_d5_figures.m for one run, made once on ONE object in the export's order.  Returns
    a dict: `calls` (key -> {'scene', 'err', 'msg', 'png'}: the scene the call made, or the identifier and message
    it was refused with; `png` the pixel size of the PNG the public method saved, for the SAVE calls), `state0`,
    `state_views`, `state_end` (`ap_snap` of the object), `w_views` ({'W','M','rms','err'}), `scan_grid`,
    `scan_line`, `map_err`, `nE`, `zoom_rect`."""
    if name in _FIG_RUNS:
        return _FIG_RUNS[name]
    from pymacos.design.errors import DesignError
    from pymacos.design.fields import field_grid
    tmp = tempfile.mkdtemp(prefix="d5s10_")
    o = {"calls": {}}
    _FIG_RUNS[name] = o
    t = FIGURE_CASES[FIGURE_RUNS[name]]()

    def call(key, scene_f, pub_f=None):
        r = {"scene": None, "err": "", "msg": "", "png": None}
        try:
            r["scene"] = scene_f()
            if pub_f is not None:
                p = os.path.join(tmp, key + ".png")
                pub_f(p)
                r["png"] = png_size(p)
        except DesignError as e:
            r["err"], r["msg"] = e.identifier, str(e)
        o["calls"][key] = r

    try:
        call("diagram0", t.diagram_scene_)
        t.build()
        nE = len(t.spec["elt"])
        o["nE"] = nE
        o["state0"] = ap_snap(t)
        call("diagram", t.diagram_scene_, lambda p: t.diagram(save=p, visible=False))
        call("layout_yz", lambda: t.layout_scene_("YZ"), lambda p: t.view_layout("YZ", save=p, visible=False))
        call("layout_xz", lambda: t.layout_scene_("XZ", nrays=11))
        call("layout_xy", lambda: t.layout_scene_("XY", nrays=7))
        call("layout_opt", lambda: t.layout_scene_("YZ", hide=[1, nE], istart=1, iend=nE - 1, nrays=5))
        call("layout_def", lambda: t.layout_scene_())
        call("ortho", lambda: t.orthoviews_scene_(), lambda p: t.view_orthoviews(save=p, visible=False))
        call("ortho3", lambda: t.orthoviews_scene_("YZ XZ XY", nrays=9))
        call("ortho_cell", lambda: t.orthoviews_scene_(["XZ"], nrays=9, hide=2))
        v = t.spec["elt"][nE - 1]["Vpt"]
        zr = [v[2] - 0.2, v[2] + 0.2, v[1] - 0.1, v[1] + 0.1]
        o["zoom_rect"] = zr
        call("ortho_zoom", lambda: t.orthoviews_scene_(["YZ", "XZ"], nrays=9, zoom=("YZ", zr)))
        call("ortho_zoom3", lambda: t.orthoviews_scene_(["YZ"], nrays=9, zoom=("XY", [-0.3, 0.3, -0.3, 0.3], [2, nE]),
                                                        fans="x", zoom_fans="y"))
        call("ortho_fans", lambda: t.orthoviews_scene_(["XY"], nrays=9, fans="y"))
        call("ortho_badzoom", lambda: t.orthoviews_scene_(["YZ"], zoom=("YZ", [0, 1, 2])))
        call("ortho_badpl", lambda: t.orthoviews_scene_(""))
        o["state_views"] = ap_snap(t)
        w = {"W": None, "M": None, "rms": float("nan"), "err": ""}
        try:
            W, M, rms = t.wavefront()
            w.update(W=W, M=M, rms=rms)
        except DesignError as e:
            w["err"] = e.identifier
        o["w_views"] = w

        o["map_err"] = ""
        try:
            G = field_grid(2, 3, units="arcmin")
            o["scan_grid"] = t.realize_apertures(fields=G, quiet=True)
            o["scan_line"] = t.realize_apertures(quiet=True)
            # The maps are made from MATLAB's STORED scans: a map is a function of its scan, and the scan's WFE is
            # the engine's (slice S9's tolerance: it differs from MATLAB's by 1.7e-18 waves in g01_tma), so a map of
            # this object's own scan could not be compared at tolerance 0.  The scans themselves are compared in
            # test_d5s10_figures.test_the_scans_the_maps_read.
            R = getattr(load_ref_figures(), name)
            scan = _stored_scan(R.scan_grid)
            line = _stored_scan(R.scan_line)
            sn = _stored_scan(R.scan_nan)
            sl2 = dict(line)
            sl2["wfe"] = line["wfe"].copy()
            sl2["wfe"][0] = float("nan")
            s3 = {k: val for k, val in scan.items() if k != "metric"}
            call("map", lambda: t.field_map_scene_(scan), lambda p: t.view_field_map(scan, save=p, visible=False))
            call("map_surf", lambda: t.field_map_scene_(scan, kind="surf"))
            call("map_nan", lambda: t.field_map_scene_(sn))
            call("map_scatter", lambda: t.field_map_scene_(line))
            call("map_scatter_nan", lambda: t.field_map_scene_(sl2))
            call("map_nometric", lambda: t.field_map_scene_(s3))
            call("map_badkind", lambda: t.field_map_scene_(scan, kind="image"))
        except DesignError as e:
            o["map_err"] = e.identifier
        o["state_end"] = ap_snap(t)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return o


# --- helpers of the review of slice S10 (ref/d5/d5_figures2.mat: PART 2 of ref/d5/export_d5_figures.m) -------------
# the four runs of part 2: run name -> the case of d5_case.m
FIGURE2_RUNS = {"h01_tma": "tma_fp", "h02_bias_dec": "tma_bias_decenter", "h03_fold": "tma_fold", "h04_sz": "sz_tma"}
FIGURE2_CALLS = ["diagram_pupil", "layout_pupil", "layout_ap_yz", "layout_ap_xz", "layout_ap_xy", "ortho_ap",
                 "ortho_fans_x", "ortho_zoom1", "ortho_hide", "map_const", "map_allnan", "map_one", "map_jitter",
                 "map_offgrid"]


def load_ref_figures2(squeeze_me=True):
    """REF of ref/d5/d5_figures2.mat (four runs of fourteen figure calls each, see PART 2 of the export's header)."""
    return scipy.io.loadmat(os.path.join(REFDIR, "d5_figures2.mat"), squeeze_me=squeeze_me,
                            struct_as_record=False)["REF"]


_FIG2_RUNS = {}


def run_figures2(name):
    """The calls of part 2 of ref/d5/export_d5_figures.m for one run, made once on ONE object in the export's order:
    build, add_pupil, the two pupil figures, realize_apertures on the 2 x 3 grid, then the rest.  Returns a dict:
    `calls` (key -> {'scene', 'err', 'msg'}), `nE`, `zoom_rect`, `state0`, `state_ap`, `state_end`, `scan` (the
    object's own scan), `scan_jitter`, `scan_offgrid` (made as the export makes them, from MATLAB's STORED scan:
    a map is a function of its scan and the engine's WFE differs from MATLAB's in the last bits), `w_end`."""
    if name in _FIG2_RUNS:
        return _FIG2_RUNS[name]
    from pymacos.design.errors import DesignError
    from pymacos.design.fields import field_grid
    o = {"calls": {}}
    _FIG2_RUNS[name] = o
    t = FIGURE_CASES[FIGURE2_RUNS[name]]()

    def call(key, scene_f):
        r = {"scene": None, "err": "", "msg": ""}
        try:
            r["scene"] = scene_f()
        except DesignError as e:
            r["err"], r["msg"] = e.identifier, str(e)
        o["calls"][key] = r

    t.build()
    t.add_pupil(len(t.spec["elt"]))
    nE = len(t.spec["elt"])
    o["nE"] = nE
    o["state0"] = ap_snap(t)
    call("diagram_pupil", t.diagram_scene_)
    call("layout_pupil", lambda: t.layout_scene_("YZ", nrays=9))
    o["scan"] = t.realize_apertures(fields=field_grid(2, 3, units="arcmin"), quiet=True)
    o["state_ap"] = ap_snap(t)
    call("layout_ap_yz", lambda: t.layout_scene_("YZ", nrays=9))
    call("layout_ap_xz", lambda: t.layout_scene_("XZ", nrays=9))
    call("layout_ap_xy", lambda: t.layout_scene_("XY", nrays=9))
    call("ortho_ap", lambda: t.orthoviews_scene_(["YZ", "XZ"], nrays=9))
    call("ortho_fans_x", lambda: t.orthoviews_scene_(["XY"], nrays=9, fans="x"))
    v = t.spec["elt"][nE - 1]["Vpt"]
    zr = [v[2] - 0.2, v[2] + 0.2, v[1] - 0.1, v[1] + 0.1]
    o["zoom_rect"] = zr
    call("ortho_zoom1", lambda: t.orthoviews_scene_(["YZ"], nrays=9, zoom=("YZ", zr, 2)))
    call("ortho_hide", lambda: t.orthoviews_scene_(["YZ", "XZ"], nrays=9, hide=[2, 3], istart=2))
    scan = _stored_scan(getattr(load_ref_figures2(), name).scan)
    s = dict(scan, wfe=np.full(scan["wfe"].shape, 0.25))
    call("map_const", lambda: t.field_map_scene_(s))
    s = dict(scan, wfe=np.full(scan["wfe"].shape, np.nan))
    call("map_allnan", lambda: t.field_map_scene_(s))
    w5 = scan["wfe"][4]
    s = dict(scan, wfe=np.full(scan["wfe"].shape, np.nan))
    s["wfe"][4] = w5
    call("map_one", lambda: t.field_map_scene_(s))
    a = float(np.max(np.abs(scan["fields"])))
    sgn = np.ones(scan["fields"].size)
    sgn[0::2] = -1.0                                   # MATLAB's sg(1:2:end) = -1 in column-major order
    sgn = sgn.reshape(scan["fields"].shape, order="F")
    s = dict(scan, fields=scan["fields"] + 3e-10 * a * sgn)
    o["scan_jitter"] = s
    call("map_jitter", lambda: t.field_map_scene_(s))
    f = scan["fields"].copy()
    f[1, 0] = f[1, 0] + 1e-3
    s = dict(scan, fields=f)
    o["scan_offgrid"] = s
    call("map_offgrid", lambda: t.field_map_scene_(s))
    o["state_end"] = ap_snap(t)
    w = {"W": None, "M": None, "rms": float("nan"), "err": ""}
    try:
        W, M, rms = t.wavefront()
        w.update(W=W, M=M, rms=rms)
    except DesignError as e:
        w["err"] = e.identifier
    o["w_end"] = w
    return o
