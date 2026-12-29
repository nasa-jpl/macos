"""Step D8a: the record of the lens chain (ref/d8/d8_ref.mat, made by ref/d8/export_d8.m) as the tests read it, and
the calls they share.

scipy reads MATLAB's whole numbers as small integer types and a one-element cell as its content: `L`, `f64`, `txt`,
`vec`, `glass_list` undo that.  Inputs whose SHAPE matters are built here from the literals of export_d8.m (not from
the squeezed record).  Numbers that did not come from the engine are compared with == (`exact`); the engine's
(`lens_eval`) with `check_F` (== where d5_cases.strict(), else the bounds of align_bounds.py, one per kind of number)."""
import json
import math
import os
import sys

import numpy as np
import scipy.io

HERE = os.path.dirname(os.path.abspath(__file__))
from where import REF, SRC, TEMPLATES  # noqa: E402
PYDIR = SRC
for _p in (PYDIR, HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import d5_cases  # noqa: E402
from d5_cases import Tol, strict  # noqa: E402,F401
import align_bounds as AB  # noqa: E402

REFDIR = os.path.join(REF, "d8")
INF = math.inf
NAN = math.nan


def load_ref():
    return scipy.io.loadmat(os.path.join(REFDIR, "d8_ref.mat"), squeeze_me=True, struct_as_record=False)["REF"]


def L(x):
    """A MATLAB cell / struct array as a list ([] for the empty array, [x] for a single element)."""
    if isinstance(x, np.ndarray):
        return list(x.reshape(-1)) if x.size else []
    return [x]


def f64(x):
    return np.asarray(x, dtype=float)


def txt(x):
    if isinstance(x, np.ndarray):
        return "" if x.size == 0 else str(x.reshape(-1)[0])
    return str(x)


def vec(x):
    return np.atleast_1d(f64(x)).reshape(-1)


def is_empty(x):
    return isinstance(x, np.ndarray) and x.size == 0


def glass_list(x):
    """A stored glass cell (1 x (N-1)) as a list."""
    if isinstance(x, np.ndarray) and x.dtype == object:
        return list(x.reshape(-1))
    return [x]


def exact(a, b, what=""):
    a, b = vec(a), vec(b)
    assert a.shape == b.shape, "%s: shape %s vs %s" % (what, a.shape, b.shape)
    assert np.array_equal(a, b, equal_nan=True), "%s: %r vs MATLAB %r" % (what, a, b)


def _bound_check(a, b, bound, what):
    """|a - b| <= bound elementwise; a NaN meets a NaN, an infinity the same infinity (`bound` an array or a number)."""
    a, b = f64(a), f64(b)
    assert a.shape == b.shape, "%s: shape %s vs %s" % (what, a.shape, b.shape)
    bd = np.broadcast_to(np.asarray(bound, dtype=float), a.shape)
    with np.errstate(invalid="ignore"):
        eq = (a == b) | (np.isnan(a) & np.isnan(b))
        ok = eq | (np.isfinite(a) & np.isfinite(b) & (np.abs(a - b) <= bd))
    if not ok.all():
        k = int(np.argmin(ok.reshape(-1)))
        raise AssertionError("%s: %r vs MATLAB %r, bound %r (%d of %d numbers outside)"
                             % (what, a.reshape(-1)[k], b.reshape(-1)[k], bd.reshape(-1)[k], int((~ok).sum()), a.size))


def rule_text():
    """The rule `check_F` runs, as one line for the output of an eval test."""
    if strict():
        return "lens_eval numbers compared by the STRICT rule (==)"
    return "lens_eval numbers compared by the OTHER-MACHINE rule (bounds of align_bounds.py, one per kind of number)"


def check_F(F, R, lambda_mm, what):
    """The numbers of a `lens_eval` result `F` against the stored `R` (every kind by its own rule; == where strict()).
    `lambda_mm`: the wavelength of the step in mm.  The structure (`xp_virtual`, `M`, `nLaunched`, `nLost`) is equal on
    every machine."""
    assert F["xp_virtual"] == bool(R.xp_virtual), what + " xp_virtual"
    assert F["nLaunched"] == int(R.nLaunched) and F["nLost"] == int(R.nLost), what
    assert np.array_equal(F["M"], np.asarray(R.M) != 0), what + " M"
    assert F["W"].shape == np.asarray(R.W).shape, what + " W shape"
    st = strict()
    exact(F["yP"], R.yP, what + " yP")
    exact(F["theta_deg"], R.theta_deg, what + " theta_deg")
    if st:
        for k in ("rms_mm", "rms_waves", "rms_waves_opd", "W", "yR", "dist_pct"):
            exact(F[k], getattr(R, k), "%s %s" % (what, k))
        for k in ("vpt", "psi", "rad"):
            exact(np.atleast_1d(F["xp"][k]), np.atleast_1d(getattr(R.xp, k)), "%s xp %s" % (what, k))
        return
    for k in ("rms_waves", "rms_waves_opd"):
        b = f64(getattr(R, k))
        _bound_check(F[k], b, float(AB.ATOL_RMS_WAVES) + float(AB.RTOL_WAVE) * np.abs(b), "%s %s" % (what, k))
    b = f64(R.rms_mm)
    _bound_check(F["rms_mm"], b, float(AB.ATOL_RMS_WAVES) * lambda_mm + float(AB.RTOL_WAVE) * np.abs(b),   # mm
                 what + " rms_mm")
    # W: inside MATLAB's mask the bound of a peak to valley (in mm), outside it equal
    W, Wm, M = f64(F["W"]), f64(R.W), np.asarray(R.M) != 0
    _bound_check(np.where(M, W, 0.0), np.where(M, Wm, 0.0), float(AB.ATOL_PV_WAVES) * lambda_mm, what + " W in the mask")
    exact(np.where(M, 0.0, W), np.where(M, 0.0, Wm), what + " W outside the mask")
    yR, yP = f64(R.yR), f64(R.yP)
    rtol, a_floor = float(AB.RTOL_RAY_LENGTH), 1e-10                 # mm (ATOL_RAY_LENGTH_M is 1e-13 m)
    _bound_check(F["yR"], yR, rtol * np.abs(yR) + a_floor, what + " yR")
    with np.errstate(all="ignore"):
        bd = 100 * (rtol * np.abs(yR) + a_floor) / np.abs(yP)
    _bound_check(F["dist_pct"], R.dist_pct, bd, what + " dist_pct")
    rad = f64(R.xp.rad)
    bd = float(AB.RTOL_XP_OF_RADIUS) * np.abs(rad) if np.all(np.isfinite(rad)) else 0.0
    _bound_check(np.atleast_1d(F["xp"]["vpt"]), np.atleast_1d(f64(R.xp.vpt)), bd, what + " xp vpt")
    _bound_check(np.atleast_1d(F["xp"]["rad"]), np.atleast_1d(rad), bd, what + " xp rad")
    _bound_check(np.atleast_1d(F["xp"]["psi"]), np.atleast_1d(f64(R.xp.psi)), float(AB.ATOL_XP_PSI), what + " xp psi")


def maxdiff(a, b):
    a, b = vec(a), vec(b)
    both = ~(np.isnan(a) & np.isnan(b))
    if a.shape != b.shape:
        return math.inf
    with np.errstate(invalid="ignore"):
        d = np.where(a == b, 0.0, np.abs(a - b))
    d[~both] = 0
    d[np.isnan(d)] = math.inf
    return float(d.max()) if d.size else 0.0


def cut(msg, extra=()):
    """What export_d8.m's strip_ did to a message: the temporary folder, the checkout above the glass table and the
    library folder of the catalogue are not in the record's text."""
    from pymacos.design import paths
    from pymacos.design.glass import _default_file
    from pymacos.design.lens import _catalog_default
    for d in list(extra) + [os.path.dirname(os.path.dirname(_default_file())), os.path.dirname(_catalog_default()),
                            paths.repo()]:
        msg = msg.replace(d + os.sep, "")
    return msg


def check_err(exc, rec, extra=(), prefix_only=False):
    """A DesignError against a stored {id, msg}: the identifier equal, the message equal after `cut` (or only its
    beginning when prefix_only)."""
    assert exc.identifier == txt(rec.id), (exc.identifier, txt(rec.id))
    got = cut(str(exc), extra)
    want = txt(rec.msg)
    if prefix_only:
        assert got.startswith(want[:40]), (got, want)
    else:
        assert got == want, (got, want)


# ---- the lenses, as export_d8.m's lens_args_ builds them ----------------------------------------------------------
ROW = {"name": "TESTGLASS", "B": np.array([1.39757037, 0.159201403, 1.2686543]),
       "C": np.array([0.00995906143, 0.0546931752, 119.248346])}

LENS_ARGS = {
    "sing": dict(R=[51.68, INF], t=5, glass=["N-BK7"], D=25, name="sing"),
    "doub": dict(R=[61.47, -44.64, -129.94], t=[6, 2.5], glass=["N-BK7", "N-SF6"], D=25, name="doub"),
    "trip": dict(R=[40, -200, -45, 38, 150, -42], K=[0, -0.5, 0, 0.3, 0, -1.2], t=[5, 6, 1.5, 7, 5],
                 glass=["SK16", "air", "F4", "AIR", "SK16"], D=20, semidia=[10, 10, 8, 8, 9.5, 9.5],
                 surf_names=["a1", "a2", "b1", "b2", "c1", "c2"], name="trip", source="a test triplet"),
    "relay": dict(R=[-42.41546, 31.5595, 553.32376], t=[1.50114, 3.9497], glass=[1.61783, 1.657863], D=12,
                  name="relay"),
    "row": dict(R=[80, -60], t=4, glass=[ROW], D=30, semidia=[15, 14]),
    "conic": dict(R=[20, -25], K=[-2.3, 4.0], t=9, glass=["N-BK7"], D=30, name="conic"),
    "bare": dict(R=[30, -30], t=3),
    "named": dict(R=[INF, 35, -35, INF], t=[2, 3, 2], glass=["F4", 1, "CaF2"], D=18, name="named"),
}


def make_lens(key):
    from pymacos.design.lens import Lens
    return Lens(**LENS_ARGS[key])


def lens_equal(L_, rec, what=""):
    """A Lens against a stored lens struct (the fields of export_d8.m's lens_): every field, == ."""
    exact(L_.R, rec.R, what + " R")
    exact(L_.K, rec.K, what + " K")
    exact(L_.t, rec.t, what + " t")
    gl = glass_list(rec.glass)
    assert len(L_.glass) == len(gl), what + " glass count"
    for q, (a, b) in enumerate(zip(L_.glass, gl)):
        if isinstance(b, str):
            assert a == b, (what, q, a, b)
        elif hasattr(b, "_fieldnames"):
            assert isinstance(a, dict) and a["name"] == txt(b.name), (what, q)
            exact(a["B"], b.B, what + " glass B")
            exact(a["C"], b.C, what + " glass C")
        else:
            assert not isinstance(a, (str, dict)) and float(a) == float(b), (what, q, a, b)
    exact(L_.D, rec.D, what + " D")
    exact(L_.semidia, rec.semidia, what + " semidia")
    sn = [] if is_empty(rec.surf_names) else glass_list(rec.surf_names)
    assert list(L_.surf_names) == [str(s) for s in sn], what + " surf_names"
    assert L_.name == txt(rec.name), what
    assert L_.source == txt(rec.source), what
    assert L_.N == int(rec.N), what
    exact(L_.z, rec.z, what + " z")
    exact(L_.span, rec.span, what + " span")


def pairs(opts):
    """A stored options struct (or [] when empty) as a dict {name: value} in field order."""
    if hasattr(opts, "_fieldnames"):
        return {f: getattr(opts, f) for f in opts._fieldnames}
    return {}


def kw_value(v):
    """A stored option value as the Python call takes it."""
    if isinstance(v, np.ndarray):
        return v.astype(float) if v.size else None
    if isinstance(v, (np.bool_, bool)):
        return bool(v)
    if isinstance(v, (int, float, np.integer, np.floating)):
        return float(v)
    return v


def pupil_call(L_, lam, opts):
    """lens_pupils called as export_d8.m's pup_ did, from the stored options."""
    from pymacos.design.lens import lens_pupils
    kw = {k: kw_value(v) for k, v in pairs(opts).items()}
    return lens_pupils(L_, float(lam), **kw)


def calib_dict(c):
    """A stored calib struct as a dict (field order kept); numbers as floats, arrays as float arrays."""
    return {f: kw_value(getattr(c, f)) if not isinstance(getattr(c, f), (bool, np.bool_)) else bool(getattr(c, f))
            for f in c._fieldnames}


def emit_call(L_, P, path, opts):
    """lens_emit called as export_d8.m's emit_ did, from the stored options."""
    from pymacos.design.lens import lens_emit
    kw = {}
    for k, v in pairs(opts).items():
        if k == "calib":
            kw[k] = calib_dict(v)
        elif k == "title":
            kw[k] = txt(v)
        elif k in ("stop_clips", "apertures"):
            kw[k] = bool(v)
        else:
            kw[k] = float(v)
    return lens_emit(L_, P, path, **kw)


def all_lenses():
    """The lenses of export_d8.m's LL: the eight and `part`."""
    from pymacos.design.lens import lens_catalog
    LL = {k: make_lens(k) for k in LENS_ARGS}
    LL["part"] = lens_catalog("PAC095AR.14")[0]
    return LL


# ==== step D8b: the cameras of REF.cam, as export_d8.m's camera section builds them ===================================
_MR = {"R1": 933.7886403, "K1": -1.009724001, "R2": 156.59354, "K2": -1.932283999, "sep": 400.25416}


def cam_lenses():
    """The four relay lenses of export_d8.m's camera section (relA, relB, relC, relW)."""
    from pymacos.design.lens import Lens
    return {
        "relA": Lens(R=[-42.41546, 31.5595, 553.32376], t=[1.50114, 3.9497], glass=[1.61783, 1.657863], name="RA"),
        "relB": Lens(R=[-42.4, 31.6, 553], t=[1.5, 3.95], glass=["SK10", "SF19"], name="RB"),
        "relC": Lens(R=[INF, -80], t=3, glass=["N-BK7"], name="RC", surf_names=["c_flat", "c_pow"]),
        "relW": Lens(R=[-42.4, 31.6, 553], t=[1.5, 3.95], glass=[1.6, 1.65], name="RW"),
    }


def cam_args():
    """The keyword arguments of the 19 `cass_camera` calls of export_d8.m (dict key -> kwargs), in the record's order."""
    r = cam_lenses()
    MR = dict(_MR)
    MRn = dict(MR, R1=-MR["R1"], R2=-MR["R2"])
    MRbad = {k: v for k, v in MR.items() if k != "K2"}
    MRfar = dict(MR, sep=500)
    ar = {}
    ar["c_cass"] = dict(family="cassegrain", D=350, primary_fnum=1.334, telescope_fnum=9, bfd=47, obscuration=0.27)
    ar["c_rc"] = dict(family="rc", D=350, primary_fnum=1.334, telescope_fnum=9, bfd=47, obscuration=0.27)
    ar["c_rc0"] = dict(primary_fnum=1.5, telescope_fnum=8, bfd=60)
    ar["c_relay"] = dict(mirrors=MR, relay=[(r["relA"], 39.88054)], obscuration=0.27)
    ar["c_glass"] = dict(mirrors=MR, relay=[(r["relB"], 40)], obscuration=0.27)
    ar["c_opts"] = dict(mirrors=MRn, relay=[(r["relB"], 40)], K1=-1.02, K2=-2.1, image=120, field_deg=0.2, name="cam5",
                        lambda_nm=550, D=300, obscuration=0.3)
    ar["c_two"] = dict(mirrors=MR, relay=[(r["relA"], 39.88054), (r["relC"], 60)], obscuration=0.27, name="two")
    ar["c_hole"] = dict(mirrors=MR, relay=[(r["relW"], 40)], obscuration=0.005, field_deg=0.2)
    ar["c_K1only"] = dict(family="cassegrain", D=200, primary_fnum=2, telescope_fnum=12, bfd=30, K1=-1.1)
    ar["e_nofnum"] = dict(D=350, primary_fnum=1.334)
    ar["e_field"] = dict(mirrors=MRbad)
    ar["e_sep"] = dict(mirrors=MRfar)
    ar["e_relay3"] = dict(mirrors=MR, relay=[(r["relA"], 40, 1)])
    ar["e_notlens"] = dict(mirrors=MR, relay=[({"R": 1}, 40)])
    ar["e_overlap"] = dict(mirrors=MR, relay=[(r["relA"], 40), (r["relC"], 42)])
    ar["e_front"] = dict(mirrors=MR, relay=[(r["relA"], -5)])
    ar["e_obs"] = dict(mirrors=MR, obscuration=1)
    ar["e_D"] = dict(mirrors=MR, D=-1)
    ar["e_family"] = dict(family="gregorian", D=350, primary_fnum=1.334, telescope_fnum=9, bfd=47)
    return ar


def make_cam(key):
    """cass_camera of case `key`: (C or None, exception or None, [DesignWarning])."""
    import warnings
    from pymacos.design.camera import cass_camera
    from pymacos.design.errors import DesignError, DesignWarning
    kw = cam_args()[key]
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try:
            C, exc = cass_camera(**kw), None
        except DesignError as e:
            C, exc = None, e
    return C, exc, [x.message for x in w if isinstance(x.message, DesignWarning)]


def cam_calibs():
    """The calib structs of export_d8.m's camera_emit section (k1, k2)."""
    k1 = {"fields_deg": [0, 0.2], "var_K": 2, "var_sep": True, "var_R": [1, 3], "var_fp": True}
    k2 = {"var_K": [1, 2], "var_pos": 2, "max_iters": 100, "tol": 1e-10, "ray_grid": 31, "fov_weights": [1, 1.5],
          "fields_deg": [0, 0.2], "fex": False, "wavelengths_nm": [500, 700, 900]}
    return k1, k2


def cam_emit_args():
    """The 26 `camera_emit` calls of export_d8.m: (camera key, kwargs), in the record's order."""
    k1, k2 = cam_calibs()
    return [("c_cass", {}), ("c_cass", {"nGridpts": 129}), ("c_rc", {"standoff": 250, "title": "a title"}),
            ("c_rc0", {}), ("c_relay", {"nGridpts": 17}), ("c_glass", {}), ("c_opts", {}), ("c_two", {}),
            ("c_hole", {}), ("c_K1only", {}),
            ("c_glass", {"calib": k1}), ("c_glass", {"calib": k2}), ("c_glass", {"calib": {"var_fp": False}}),
            ("c_cass", {"calib": {"var_K": [1, 2], "var_sep": True, "var_fp": True}}),
            ("c_two", {"calib": {"var_R": [1, 5], "var_pos": [2, 4], "fields_deg": [0.1, 0, 0.2]}}),
            ("c_glass", {"calib": {"var_R": 2, "var_pos": 2}}), ("c_glass", {"calib": {"var_R": 4}}),
            ("c_glass", {"calib": {"var_pos": 0}}), ("c_glass", {"calib": {"var_K": 3}}),
            ("c_glass", {"calib": {"var_q": 1}}),
            ("c_glass", {"calib": {"fields_deg": [0, 0.2], "fov_weights": 1}}),
            ("c_two", {"calib": {"var_R": 4}}), ("c_cass", {"calib": {"var_R": 1}}),
            ("c_cass", {"nGridpts": 0}), ("c_cass", {"nGridpts": 2.5}), ("c_cass", {"standoff": 0})]


_CAMS = {}


def cam(key):
    """The camera of case `key` (built once; the warning of `c_hole` is swallowed)."""
    if key not in _CAMS:
        C, exc, _w = make_cam(key)
        assert exc is None, (key, exc)
        _CAMS[key] = C
    return _CAMS[key]


def _calib_arg(c):
    """A calib dict as the camera_emit call takes it: arrays as float arrays, scalars as floats."""
    out = {}
    for k, v in c.items():
        out[k] = v if isinstance(v, (bool, str)) else (np.asarray(v, dtype=float) if np.ndim(v) else float(v))
    return out


def emit_camera(key, path, kw):
    """camera_emit of camera `key` with the keywords of a case; returns E."""
    from pymacos.design.camera import camera_emit
    kw = dict(kw)
    if "calib" in kw:
        kw["calib"] = _calib_arg(kw["calib"])
    return camera_emit(cam(key), path, **kw)


def relay_pairs(rel):
    """A stored N x 2 relay cell as a list of (lens struct, z) rows."""
    flat = np.asarray(rel, dtype=object)
    if flat.ndim == 2:
        return [(flat[j, 0], float(flat[j, 1])) for j in range(flat.shape[0])]
    flat = flat.reshape(-1)
    return [(flat[j], float(flat[j + 1])) for j in range(0, flat.size, 2)]


def struct_dict(s):
    return {f: getattr(s, f) for f in s._fieldnames}


def cam_equal(C, rec, what=""):
    """A camera `C` against a stored `C`: every field, == (the relay's lenses by their properties)."""
    assert list(C) == list(rec._fieldnames), (what, list(C))
    assert C["name"] == txt(rec.name), what
    exact(C["D"], rec.D, what + " D")
    exact(C["lambda_nm"], rec.lambda_nm, what + " lambda_nm")
    exact(C["obscuration"], rec.obscuration, what + " obscuration")
    ms = struct_dict(rec.mirrors)
    assert list(C["mirrors"]) == list(ms), (what, list(C["mirrors"]), list(ms))
    for k, v in ms.items():
        exact(C["mirrors"][k], v, what + " mirrors." + k)
    ts = struct_dict(rec.telescope)
    assert list(C["telescope"]) == list(ts), what
    for k, v in ts.items():
        if isinstance(v, str):
            assert C["telescope"][k] == v, (what, k)
        else:
            exact(C["telescope"][k], v, what + " telescope." + k)
    rp = relay_pairs(rec.relay)
    assert len(C["relay"]) == len(rp), what + " relay rows"
    for j, ((Ls, z), (rl, rz)) in enumerate(zip(C["relay"], rp)):
        lens_equal(Ls, rl, "%s relay %d" % (what, j))
        exact(z, rz, "%s relay %d z" % (what, j))
    ss = L(rec.surf)
    assert len(C["surf"]) == len(ss), what + " surf count"
    for q, (a, b) in enumerate(zip(C["surf"], ss)):
        assert list(a) == list(b._fieldnames), (what, q)
        for k in b._fieldnames:
            if k in ("name", "kind"):
                assert a[k] == txt(getattr(b, k)), (what, q, k)
            else:
                exact(a[k], getattr(b, k), "%s surf %d %s" % (what, q, k))
    ps = struct_dict(rec.par)
    assert list(C["par"]) == list(ps), what
    for k, v in ps.items():
        if hasattr(v, "_fieldnames"):
            sv = struct_dict(v)
            assert list(C["par"][k]) == list(sv), (what, k)
            for k2, v2 in sv.items():
                exact(C["par"][k][k2], v2, "%s par.%s.%s" % (what, k, k2))
                if k2 == "clears":
                    assert isinstance(C["par"][k][k2], bool)
        else:
            exact(C["par"][k], v, "%s par.%s" % (what, k))


CEFIELDS = ["iObs", "iM1", "iM2", "iStop", "iSurf", "iImgRet", "iXP", "iFP", "nElt", "path", "z_img", "z_src",
            "lambda_mm", "D", "finite", "standoff", "semidia", "P"]


LEFIELDS = ["iSurf", "iStop", "iImgRet", "iXP", "iFP", "nElt", "path", "z_img", "z_src", "lambda_mm", "D", "finite",
            "semidia", "standoff", "stop_after"]


def lens_E_equal(E, rec, path, what=""):
    """A lens_emit result against a stored `E`: every field == (`path` is the word DECK in the record; E's is `path`)."""
    assert list(E) == LEFIELDS, what
    for k in LEFIELDS:
        if k == "path":
            assert txt(rec.path) == "DECK" and E["path"] == path and os.path.exists(path), what
        else:
            exact(E[k], getattr(rec, k), "%s %s" % (what, k))
    assert isinstance(E["finite"], bool), what


def val_same(py, ml, what):
    """A Python call argument against the value the record stores: a struct by its field names in MATLAB's order
    (a dict, or a Lens by its properties), a cell elementwise (a list; a relay's rows flattened), text equal, a logical
    a bool, a number == (the record's arrays and scalars)."""
    from pymacos.design.lens import Lens
    if isinstance(py, (list, tuple)) and (isinstance(ml, np.ndarray) and ml.dtype == object or isinstance(ml, (str,)) or
                                           hasattr(ml, "_fieldnames")):
        flat = []
        for x in py:
            flat.extend(x if isinstance(x, (list, tuple)) else [x])
        mls = list(ml.reshape(-1)) if isinstance(ml, np.ndarray) else [ml]
        assert len(flat) == len(mls), (what, len(flat), len(mls))
        for q, (x, y) in enumerate(zip(flat, mls)):
            val_same(x, y, "%s{%d}" % (what, q))
        return
    if hasattr(ml, "_fieldnames"):
        if isinstance(py, Lens):
            lens_equal(py, ml, what)
            return
        assert isinstance(py, dict), (what, py)
        assert list(py) == list(ml._fieldnames), (what, list(py), list(ml._fieldnames))
        for k in ml._fieldnames:
            val_same(py[k], getattr(ml, k), what + "." + k)
        return
    if isinstance(ml, str):
        assert isinstance(py, str) and py == ml, (what, py, ml)
        return
    if isinstance(ml, (bool, np.bool_)):
        assert isinstance(py, bool) and py == bool(ml), (what, py, ml)
        return
    if isinstance(py, bool):                   # scipy reads some of MATLAB's logicals as the numbers 0 and 1
        assert isinstance(ml, (int, np.integer)) and int(ml) in (0, 1) and bool(ml) == py, (what, py, ml)
        return
    assert not isinstance(py, (str, dict)), (what, py, ml)
    exact(py, ml, what)


def args_same(kw, names_values, what):
    """The keyword arguments `kw` (a dict) against a stored flat name/value list: the same names in the same order, the
    same values."""
    flat = list(names_values) if isinstance(names_values, np.ndarray) else ([] if is_empty(names_values) else
                                                                           [names_values])
    names = [str(x) for x in flat[0::2]]
    assert list(kw) == names, (what, list(kw), names)
    for k, v in zip(names, flat[1::2]):
        val_same(kw[k], v, "%s %s" % (what, k))


def opts_same(kw, rec, what):
    """The keyword arguments `kw` against a stored options struct (or [] for none): names in order, values equal."""
    ms = pairs(rec)
    assert list(kw) == list(ms), (what, list(kw), list(ms))
    for k, v in ms.items():
        val_same(kw[k], v, "%s %s" % (what, k))


def read_text(path):
    if not os.path.exists(path):
        return ""
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return fh.read()


def emit_equal(E, rec, what="", path=None):
    """A camera_emit result against a stored `E` (path is the word DECK in the record; `path`, the one passed, is E's)."""
    assert list(E) == CEFIELDS, what
    for k in CEFIELDS:
        v = getattr(rec, k)
        if k == "path":
            assert txt(v) == "DECK" and os.path.exists(E["path"]), what
            if path is not None:
                assert E["path"] == path, what
        elif k == "P":
            assert list(E["P"]) == list(v._fieldnames), what
            for k2 in v._fieldnames:
                exact(E["P"][k2], getattr(v, k2), "%s P.%s" % (what, k2))
        else:
            exact(E[k], v, "%s %s" % (what, k))
    assert E["finite"] is False


# ==== step D8c: the lens and camera templates (templates/35_lenses, templates/36_cameras) run beside MATLAB's record
# ref/d8/templates/d8t_TAG.mat (made by ref/d8/export_d8_template.m: REF.args .out .printed .files .err .seconds) =======
import functools  # noqa: E402
import pickle  # noqa: E402
import re  # noqa: E402
import subprocess  # noqa: E402
import tempfile  # noqa: E402
import time  # noqa: E402


import machine_spread  # noqa: E402

AUTO = object()                          # "decide the rule from this machine and the table" (a spread given is used as it is)
TAGS = ("singlet", "singlet_inf", "singlet_fin", "triplet", "small_camera", "small_camera_off", "doublet",
        "doublet_novendor")

# Where d5_cases.strict() is False (step D8d; the rule is that of tests/machine_spread.py, applied through its functions
# `d5_cases.spread_check` and the measurement file `d5_cases._append`).  Leaves are named by the last word of their
# label, an index dropped.  Each entry is from reading the three templates.
#
# RADII of curvature: compared as 1/R (Inf is 0): a nearly flat surface has a radius of millions of mm.
#   R            a lens's radii (`lens_*`, `lens`, `lens_seed`, the camera's relay lenses and the corrector's `deck.R`)
#   R_textbook   singlet: the radii of the textbook bending (Ltb.R)
#   R_calib      singlet: the radii CALIB solved (Rs)
#   corrector_R  small_camera: the solved corrector's three radii (F5["R"][0])
#   R1, R2       small_camera: the two mirrors' radii (`mirrors`, `deck.M`)
#   R_paraxial, R_calib_d   doublet: the radii of the paraxial achromat (`R_paraxial`, doublet.py `out = {...}`) and of the
#                  CALIB-at-d-alone contrast lens (`R_calib_d`, from `R1 = ... get_elt_kr_` of stage 3)
RADIUS_LEAVES = ("R", "R_textbook", "R_calib", "corrector_R", "R1", "R2", "R_paraxial", "R_calib_d")
# WAVEFRONT numbers (an rms in waves or a merit made of them): rule 3, no element of Python's worse than MATLAB's by more
# than WFE_WORSE * max(MATLAB's, FLOOR), in addition to rule 2.
#   rms, scan_rms, scan_rms_best, merit, merit_seed   an rms or a merit over fields (scans, rounds, the output)
#   ab   small_camera: the rms of the deck as built and as read, waves (`merit_fields` is a list of field angles, not here)
#   rms_textbook, rms_calib, rms_convex_plano, rms_plano_convex, rms_best_textbook   singlet's rms (waves) of each form
#   old_wfe, new_wfe   CALIB's wavefront before and after (the singlet's `out.calib`, mm)
#   calib_worst   the worst field of a CALIB round (small_camera's rounds)
#   rms_paraxial, rms_calib_d   doublet: the rms (waves) at F, d, C of the paraxial achromat (`r0`) and of the contrast lens
#                 (`r1`), each from `eval_rms` (`rms_calib`, the CALIB lens's, is named above)
WFE_LEAVES = ("rms", "rms_textbook", "rms_calib", "rms_convex_plano", "rms_plano_convex", "rms_best_textbook",
              "scan_rms", "scan_rms_best", "merit", "merit_seed", "calib_worst", "old_wfe", "new_wfe", "ab",
              "rms_paraxial", "rms_calib_d")
# PATH records of the optimizer: their presence and kind (a number, a text, a logical) are compared, not their value.
#   n_iter, stop_reason, converged, rtn_flag, n_rejected, n_failed   the fields of macos CALIB's result `res` (singlet's
#                    `calib`, the triplet's per-round `n_iter`/`stop`): its iterations, why it stopped, its flags
#   stop             a round's `stop_reason` (triplet.py and small_camera.py `rounds`)
#   accepted         whether the round's candidate beat the best so far (a path decision)
#   why              the text of that decision ('merit 1.0097 not below 1.0089', 'not the best yet', ...)
#   clamped          triplet: how many gaps the round's solve left at the floor (nclamp)
# and `rounds` itself: how many rounds a run made (the camera's rounds end when one loses rays) is the path's length, so
# its elements are compared up to the shorter list.
PATH_LEAVES = ("n_iter", "stop", "stop_reason", "converged", "rtn_flag", "n_rejected", "n_failed", "accepted", "why",
               "clamped")
PATH_LISTS = ("rounds",)
# ... but only where the count of rounds IS the path: the camera's rounds stop early when one loses rays
# (small_camera.py, the loop of stage 4).  The triplet always makes 2 x N_CYCLES rounds: its count is the input's, and
# a run with another count is wrong on every machine (a review of step D8d, 2026-12-27).
PATH_LENGTH_TAGS = ("small_camera",)
# PATH LINES of a printed text or a report.  A stage line (one per round, a stage label then the path) is compared by
# its label only, and the lists of them up to the shorter; in any other line the part that reports a count of iterations
# or of accepted rounds, with the stop reason after it, is replaced by `<path>` before the numbers are masked.
#   triplet.py line 183   `cycle N radii   : 62 it (floor) -> accepted, merit ...`
#   small_camera.py line 293   `round N: CALIB (...) 22 iterations, converged; after the re-solve ... -- KEPT`
#   singlet.py lines 135 and 258   `721 iterations (floor), image plane held ...`, `CALIB 721 iterations, floor`
#   triplet.py line 188   `2 of 6 accepted; merit ...`
STAGE_LINE = re.compile(r"^(\s*(?:cycle \d+ \w+|round \d+))\s*:")
PATH_PARTS = ((re.compile(r"\b\d+ iterations \([^)]*\)"), "<path>"), (re.compile(r"\b\d+ iterations, .*$"), "<path>"),
              (re.compile(r"\b\d+ of (\d+) accepted"), r"<path> of total\1 accepted"))     # the total is the input's
# A number of printed text, as d5_cases._MASK has it, and also: `f/8.8865` and `3.9x` and `x1.1185` (the template prints
# these solved numbers with a letter beside them).
_MASK = re.compile(r"\s*(?<![A-Za-wyz_0-9.])(?<!(?<!f)/)(?<!\w[-+])[-+]?(?:\d+\.\d*|\.\d+|(?:(?<!\[)\d+|\d+(?!\])))"
                   r"(?:[Ee][-+]?\d+)?(?![A-Za-wyz_0-9]|[-+]\d)")


def template_path(group, name):
    """`templates/GROUP/NAME/NAME.py` of this checkout."""
    return os.path.join(TEMPLATES, group, name, name + ".py")


@functools.lru_cache(maxsize=None)
def template_ref(tag):
    """`REF` of MATLAB's run `ref/d8/templates/d8t_TAG.mat` with MATLAB's own classes (a logical is a bool).  Raises
    when `REF.err` is not empty: a record of a run that stopped part way is not an answer."""
    R = scipy.io.loadmat(os.path.join(REFDIR, "templates", "d8t_%s.mat" % tag), squeeze_me=True,
                         struct_as_record=False, mat_dtype=True)["REF"]
    if not is_empty(R.err) and not (isinstance(R.err, str) and R.err == ""):
        raise RuntimeError("MATLAB's record %s holds an error: %s" % (tag, R.err))
    return R


def ref_files(R):
    """MATLAB's files of one run: `{name: struct(name, bytes, text)}`."""
    return {str(f.name): f for f in L(R.files)}


_CHILD = r"""
import importlib.util, os, pickle, sys, warnings
sys.path.insert(0, sys.argv[5])        # the package under test, before anything else can import another `pymacos`
_o = os.dup(1)                         # the engine's console output (Fortran, fd 1) goes to stderr: only Python's
os.dup2(2, 1)                          # prints reach the captured stdout
sys.stdout = os.fdopen(_o, "w", buffering=1, encoding="utf-8")
path, func, out, pk = sys.argv[1:5]
import json
kwargs = json.loads(sys.argv[6])
spec = importlib.util.spec_from_file_location("tmpl_under_test", path)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
from pymacos.design.errors import DesignWarning
with warnings.catch_warnings(record=True) as _wl:
    warnings.simplefilter("always")
    res = getattr(mod, func)(OUTDIR=out, **kwargs)
_wl = [str(w.message) for w in _wl if issubclass(w.category, DesignWarning)]
with open(pk, "wb") as fh:
    pickle.dump((mod.plain_(res), _wl), fh)
sys.stdout.flush()
"""


def run_template(group, name, out_dir, **kwargs):
    """Run the function `name` of `templates/GROUP/NAME/NAME.py` with `OUTDIR=out_dir` and `kwargs` (JSON values) in a
    CHILD process (a new engine session, as MATLAB's record was made in a new MATLAB session).  Returns `(text, out,
    seconds, warns)`: what the child printed, the output as plain dicts, lists and numbers (a lens is the dict of its
    properties), the child's wall time, the whole message texts of the `DesignWarning`s the run raised (any other
    warning class is not counted).  A child that fails raises RuntimeError with its stderr."""
    return _run(template_path(group, name), name, str(out_dir), json.dumps(kwargs, sort_keys=True))


@functools.lru_cache(maxsize=None)
def _run(path, func, out_dir, kw):
    fd, pk = tempfile.mkstemp(suffix=".pkl")
    os.close(fd)
    t0 = time.time()
    try:
        r = subprocess.run([sys.executable, "-B", "-c", _CHILD, path, func, out_dir, pk, SRC, kw], capture_output=True, text=True, encoding="utf-8")
        sec = time.time() - t0
        if r.returncode != 0:
            raise RuntimeError("the template %s stopped (exit %d):\n%s" % (path, r.returncode, r.stderr[-3000:]))
        with open(pk, "rb") as fh:
            out, warns = pickle.load(fh)
    finally:
        if os.path.exists(pk):
            os.remove(pk)
    return r.stdout, out, sec, warns


# ---- the rule off the strict machine (step D8d) ------------------------------------------------------------------------
def leaf_name(label):
    """The last word of a leaf's label, an index dropped: `out.rounds[0].n_iter` -> `n_iter`."""
    return re.sub(r"\[[\d,]+\]$", "", label.rsplit(".", 1)[-1])


def _path_kind(v):
    """`logical`, `text` (a string or empty) or `number`: what a path record is."""
    if isinstance(v, np.ndarray) and v.dtype == object and v.size == 1:
        v = v.reshape(-1)[0]
    if isinstance(v, (bool, np.bool_)) or (isinstance(v, np.ndarray) and v.dtype == bool):
        return "logical"
    if isinstance(v, str) or _empty(v):
        return "text"
    return "number"


def _curvature(x):
    """1/R of an array of radii; Inf (and a radius of 0) is a curvature of 0, NaN stays NaN."""
    x = np.asarray(x, dtype=float)
    c = np.zeros(x.shape)
    ok = np.isfinite(x) & (x != 0)
    c[ok] = 1.0 / x[ok]
    c[np.isnan(x)] = math.nan
    return c


def _test_name():
    cur = os.environ.get("PYTEST_CURRENT_TEST", "")
    rest = cur.partition("::")[2]
    return rest.rsplit(" (", 1)[0] if rest else ""


def _measure(tag, label, py, ml, kind=None):
    """One line of the measurement file (`d5_cases.measure`'s columns), group = the run's tag."""
    import align_bounds
    a = np.atleast_1d(np.asarray(py, dtype=float)).reshape(-1)
    b = np.atleast_1d(np.asarray(ml, dtype=float)).reshape(-1)
    n = min(a.size, b.size)
    a, b = a[:n], b[:n]
    fin = np.isfinite(a) & np.isfinite(b)
    d = np.where(fin, np.abs(np.where(fin, a, 0.0) - np.where(fin, b, 0.0)), 0.0)
    if n and fin.any():
        i = int(np.argmax(d))
        mx, pv, mv, sc = float(d[i]), float(a[i]), float(b[i]), float(np.max(np.abs(b[fin])))
    else:
        mx = sc = 0.0
        pv = mv = math.nan
    d5_cases._append([tag, _test_name(), label, align_bounds.kind_of(label, kind), n, "%.17g" % mx, "%.17g" % sc,
                      "%.17g" % pv, "%.17g" % mv, ""])


def _measure_text(tag, label, py_line, ml_line):
    d5_cases._append([tag, _test_name(), label, "text", "", "", "", py_line, ml_line, ""])


class Rule:
    """What a number of a run is held to off the strict machine: `s` the spread (`maxabs <= s * max(scale, FLOOR)`), or,
    `measuring`, nothing but the NaN places and infinities (and every comparison is written to the measurement file)."""

    def __init__(self, tag, s, measuring):
        self.tag, self.s, self.measuring = tag, s, measuring

    def number(self, x, y, label):
        """Python's array `x` against MATLAB's `y`, of one shape: '' or the reason it fails."""
        name = leaf_name(label)
        if name in RADIUS_LEAVES:                                 # a radius is compared as a curvature
            x, y, label = _curvature(x), _curvature(y), label + " (1/R)"
        kind = "wfe" if name in WFE_LEAVES else None
        if self.measuring:
            ok, why, _w = d5_cases.spread_check(x, y, label, math.inf, kind)
            if not ok:
                return why
            _measure(self.tag, label, x, y, kind)
            return ""
        ok, why, worse = d5_cases.spread_check(x, y, label, self.s, kind)
        return why or worse


def make_rule(tag, s=AUTO):
    """The Rule for the run `tag`, or None where every number is held equal (the strict machine).  A spread `s` given is
    used as it is (the hand tests); else a measurement run (PYDESIGN_MEASURE) measures; else the strict machine is exact;
    else the table: a spread not measured yet skips the test that asks."""
    if s is not AUTO:
        return Rule(tag, s, False)
    if d5_cases.measuring():
        return Rule(tag, math.inf, True)
    if strict():
        return None
    if tag not in machine_spread.MACHINE_SPREAD:           # a misspelled tag must not turn into a quiet skip
        raise KeyError("no entry for the run %r in machine_spread.MACHINE_SPREAD" % (tag,))
    v = machine_spread.MACHINE_SPREAD[tag]
    if v is None:
        import pytest
        pytest.skip("spread not measured yet")
    return Rule(tag, v, False)


def _path_sub(line):
    for rx, rep_ in PATH_PARTS:
        line = rx.sub(rep_, line)
    return line


def _mask(line):
    return " ".join(_MASK.sub("#", line).split())


def text_lines_rule(py_lines, ref_lines, label, rule):
    """Printed lines (or a report's) at the machine-spread rule: the same number of lines other than stage lines, in each
    the same words and the same count of numbers (a count of iterations and a stop reason first replaced by `<path>`);
    the stage lines compared by their stage label, up to the shorter list.  Lines that differ are written when measuring."""
    def split(lines):
        body, stages = [], []
        for ln in lines:
            m = STAGE_LINE.match(ln)
            if m:
                stages.append(m.group(1).strip())
            else:
                body.append(_path_sub(ln))
        return body, stages
    pb, ps = split(py_lines)
    rb, rs = split(ref_lines)
    assert len(pb) == len(rb), "%s: %d lines vs %d (stage lines aside)" % (label, len(pb), len(rb))
    errs = []
    for i, (x, y) in enumerate(zip(pb, rb)):
        if x == y:
            continue
        if _mask(x) != _mask(y):
            errs.append("line %d differs in its words or in the count of its numbers\n  python: %r\n  matlab: %r" % (i + 1, x, y))
        elif rule.measuring:
            _measure_text(rule.tag, "%s line %d" % (label, i + 1), x, y)
    if bool(ps) != bool(rs):
        errs.append("stage lines in one text and not in the other")
    if len(ps) != len(rs) and not rule.tag.startswith(PATH_LENGTH_TAGS):
        errs.append("%d stage lines in python, %d in MATLAB" % (len(ps), len(rs)))
    for i in range(min(len(ps), len(rs))):
        if ps[i] != rs[i]:
            errs.append("stage line %d: %r vs %r" % (i + 1, ps[i], rs[i]))
    assert errs == [], "%s: %s" % (label, errs[:3])


def _num_token(t):
    """A token of a deck that is a measured or solved number.  A whole number (an element count, an index, a grid size,
    a flag of VarElt) is a word: it must be equal, as the telescope decks' comparison has it (d5_cases._NUM)."""
    if re.fullmatch(r"[-+]?\d+", t):
        return False
    try:
        float(t)
        return True
    except ValueError:
        return False


def deck_same(py_txt, ref_txt, label, rule):
    """A deck at the machine-spread rule: the same number of lines; a comment line (`%`) with the same words and count of
    numbers; any other line with the same keyword (the text before `=`), the same number of tokens, the same text in every
    token that is not a number, and its numeric tokens one array held to the rule (`KrElt` a radius: compared as a
    curvature)."""
    a, b = py_txt.split("\n"), ref_txt.split("\n")
    assert len(a) == len(b), "%s: deck has %d lines, MATLAB's %d" % (label, len(a), len(b))
    key, errs = "", []
    stem = label.replace(" ", ".")
    for i, (x, y) in enumerate(zip(a, b)):
        if y.lstrip().startswith("%"):
            if _mask(x) != _mask(y):
                errs.append("line %d: comment differs in its words or its count of numbers\n  python: %r\n  matlab: %r" % (i + 1, x, y))
            elif x != y and rule.measuring:
                _measure_text(rule.tag, "%s line %d" % (label, i + 1), x, y)
            continue
        if "=" in y:
            kx, _, vx = x.partition("=")
            ky, _, vy = y.partition("=")
            if kx.strip() != ky.strip():
                errs.append("line %d: keyword %r != %r" % (i + 1, kx.strip(), ky.strip()))
                continue
            key = ky.strip()
        else:
            vx, vy = x, y
        tx, ty = vx.split(), vy.split()
        if len(tx) != len(ty):
            errs.append("line %d (%s): %d tokens != %d" % (i + 1, key, len(tx), len(ty)))
            continue
        nx, ny, bad = [], [], False
        for p, q in zip(tx, ty):
            if _num_token(p) and _num_token(q):
                nx.append(float(p))
                ny.append(float(q))
            elif p != q:
                errs.append("line %d (%s): %r != %r" % (i + 1, key, p, q))
                bad = True
        if bad or not nx:
            continue
        lab = "%s.%s" % (stem, key)
        xs, ys = np.array(nx), np.array(ny)
        if key == "KrElt":
            xs, ys, lab = _curvature(xs), _curvature(ys), lab + " (1/R)"
        if rule.measuring:
            ok, why, _w = d5_cases.spread_check(xs, ys, lab, math.inf)
            if ok:
                _measure(rule.tag, lab, xs, ys)
        else:
            ok, why, _w = d5_cases.spread_check(xs, ys, lab, rule.s)
        if not ok:
            errs.append("line %d: %s\n  python: %r\n  matlab: %r" % (i + 1, why, x, y))
    assert errs == [], "%s: %s" % (label, errs[:3])


def warnings_equal(warns, R, label):
    """The library's warnings of the Python run equal MATLAB's in `REF.printed` (its graphics warnings aside), message
    by message (`d5t_common.warnings_same`).  Returns how many there are on MATLAB's side."""
    import d5t_common as C
    if make_rule(label.split(" ")[0], AUTO) is None:       # off the strict machine the warnings are a path record
        C.warnings_same(warns, str(R.printed), label)
    return len(C.matlab_warning_messages(str(R.printed)))


# what each test module compared, for the one line it prints at its end: module -> [leaves, lines, files]
_TALLY = {}


def tally(module, leaves=0, lines=0, files=0):
    t = _TALLY.setdefault(module, [0, 0, 0])
    t[0] += leaves
    t[1] += lines
    t[2] += files


def tally_line(module):
    """The one line a test module prints at its end: the mode it ran and what it compared."""
    t = _TALLY.get(module, [0, 0, 0])
    return "%s: %s mode; compared %d numbers, %d printed lines, %d decks and reports" % (
        module, "strict (exact)" if strict() else "other-machine (machine_spread rule)", *t)


def printed_lines(text, out_dir=None, drop=()):
    """The lines of a printed text as the two sides compare them: `out_dir` written `<OUT>` (MATLAB's record has it so),
    MATLAB's bold marks and its warning blocks removed, and every line that starts with a text of `drop` removed (the
    Python note that the layout panel needs the viewer)."""
    import d5t_common as C
    t = text.replace("\x08", "")
    if out_dir:
        t = t.replace(out_dir + os.sep, "<OUT>/").replace(out_dir, "<OUT>")
    lines = C._drop_warnings(t.split("\n"))
    return [x for x in lines if not any(x.startswith(d) for d in drop)]


def same_text(py_lines, ref_lines, label, s=AUTO):
    """The printed lines equal: exactly on the strict machine; else (rule 5 of the spec) the same number of lines, the same
    words and the same count of numbers in each, a path line by its stage only.  `label` starts with the run's tag."""
    rule = make_rule(label.split(" ")[0], s)
    if rule is None:
        import d5t_common as C
        C.text_same(py_lines, ref_lines, label, rtol=0.0, atol=0.0)
        return
    text_lines_rule(py_lines, ref_lines, label, rule)


class Cmp:
    """What `walk` found: the numbers compared, the numbers equal (== , NaN place equal), the largest relative difference
    of those that are not, and every disagreement as a text."""

    def __init__(self, label, rule=None):
        self.label, self.n, self.eq, self.maxrel, self.bad = label, 0, 0, 0.0, []
        self.rule = rule                # None: every number equal; else a Rule

    def __str__(self):
        return "%s: %d numbers compared, %d equal, largest relative difference %.3g, %d disagreements" % (
            self.label, self.n, self.eq, self.maxrel, len(self.bad))

    def check(self):
        assert not self.bad, "%s\n" % self + "\n".join(self.bad[:40])


def _empty(v):
    if v is None:
        return True
    if isinstance(v, (str, dict, list, tuple)):
        return len(v) == 0
    return isinstance(v, np.ndarray) and v.size == 0


def _short(v):
    s = repr(np.asarray(v).tolist() if isinstance(v, np.ndarray) else v)
    return s if len(s) < 200 else s[:200] + "..."


def _squeezed(a):
    """The shape of a number or array with its length-1 dimensions removed (MATLAB's squeeze; the record has no 1 x N)."""
    return tuple(int(n) for n in np.asarray(a, dtype=float).shape if n != 1)


def _flat(a):
    return np.asarray(a, dtype=float).reshape(-1)


def walk(a, b, label, c, here="", skip=()):
    """Python's value `a` against a value `b` of MATLAB's record (loaded by `template_ref`), every number into `c`: the
    structs by field names (the same names, in MATLAB's order), cells and struct arrays elementwise (a 2-column cell
    as rows), texts equal (`here`, the run's folder, written `<OUT>`), numbers exactly on the strict machine, else
    by the Rule of `c` (machine_spread; `c.rule` None: equal).  A bool meets a MATLAB logical and nothing else does.  `skip`: labels not compared."""
    if label in skip:
        return
    if isinstance(b, np.ndarray) and b.dtype == object and b.size == 1 and not isinstance(a, (list, tuple, dict)):
        b = b.reshape(-1)[0]
    if c.rule is not None and leaf_name(label) in PATH_LEAVES and not hasattr(b, "_fieldnames"):
        ka, kb = _path_kind(a), _path_kind(b)                 # a path record: present and of the same kind, nothing more
        if ka != kb:
            c.bad.append("%s: a path record that is %s in python and %s in MATLAB" % (label, ka, kb))
        return
    if hasattr(b, "_fieldnames"):
        if isinstance(a, (list, tuple)) and len(a) == 1:
            a = a[0]
        if not isinstance(a, dict):
            c.bad.append("%s: python holds %s, MATLAB a struct" % (label, type(a).__name__))
            return
        ks, ka = list(b._fieldnames), list(a)
        if ks != ka:
            c.bad.append("%s: fields %s in python, %s in MATLAB (names and order)" % (label, ka, ks))
            ks = [k for k in ks if k in a]
        for k in ks:
            walk(a[k], getattr(b, k), label + "." + k, c, here, skip)
        return
    if isinstance(b, np.ndarray) and b.dtype == object:
        if not isinstance(a, (list, tuple)):
            c.bad.append("%s: python holds %s, MATLAB a cell or struct array" % (label, type(a).__name__))
            return
        if b.ndim == 2 and len(a) == b.shape[0] and all(isinstance(r, (list, tuple)) for r in a):
            for i in range(b.shape[0]):
                if len(a[i]) != b.shape[1]:                       # a row is compared by its length as well as content
                    c.bad.append("%s[%d]: a row of %d elements in python, %d in MATLAB" % (label, i, len(a[i]), b.shape[1]))
                    continue
                for j in range(b.shape[1]):
                    walk(a[i][j], b[i, j], "%s[%d,%d]" % (label, i, j), c, here, skip)
            return
        flat = b.reshape(-1)
        if len(a) != flat.size and c.rule is not None and leaf_name(label) in PATH_LISTS \
                and c.rule.tag.startswith(PATH_LENGTH_TAGS):
            a, flat = a[:min(len(a), flat.size)], flat[:min(len(a), flat.size)]     # the path's length: the common part
        if len(a) != flat.size:
            c.bad.append("%s: %d elements in python, %d in MATLAB" % (label, len(a), flat.size))
            return
        for i, (x, y) in enumerate(zip(a, flat)):
            walk(x, y, "%s[%d]" % (label, i), c, here, skip)
        return
    if isinstance(b, str):
        if isinstance(a, (list, tuple)) and len(a) == 1:
            a = a[0]
        if b == "<OUT>/":                              # the exporter's strip_ writes the run's own folder so (a bare
            b = "<OUT>"                                # folder name, no file): the same folder here
        if here and isinstance(a, str):
            a = a.replace(here + os.sep, "<OUT>/").replace(here, "<OUT>")
        if not (isinstance(a, str) and a == b) and not (b == "" and _empty(a)):
            c.bad.append("%s: python %s vs MATLAB %r" % (label, _short(a), b))
        return
    if _empty(b):
        if not _empty(a):
            c.bad.append("%s: python %s, MATLAB empty" % (label, _short(a)))
        return
    if isinstance(a, (str, dict)) or _empty(a):
        c.bad.append("%s: python %s vs MATLAB %s" % (label, _short(a), _short(b)))
        return
    if (isinstance(b, (bool, np.bool_)) or (isinstance(b, np.ndarray) and b.dtype == bool)) != \
            (isinstance(a, (bool, np.bool_)) or (isinstance(a, np.ndarray) and a.dtype == bool)
             or (isinstance(a, (list, tuple)) and len(a) > 0 and all(isinstance(x, (bool, np.bool_)) for x in a))):
        c.bad.append("%s: python %s vs MATLAB %s (a logical against a number)" % (label, _short(a), _short(b)))
        return
    x, y = _flat(a), _flat(b)
    sa, sb = _squeezed(a), _squeezed(b)
    if sa != sb:                                   # the SHAPES, after MATLAB's squeeze (a 1 x N and an N-vector are one)
        c.bad.append("%s: shape %s in python, %s in MATLAB (after squeeze)" % (label, sa, sb))
        return
    with np.errstate(invalid="ignore"):
        same = (x == y) | (np.isnan(x) & np.isnan(y))
    c.n += x.size
    c.eq += int(same.sum())
    if not same.all():
        fin = np.isfinite(x) & np.isfinite(y)
        d = np.abs(x - y)
        rel = np.where(fin & ~same, d / np.where(y != 0, np.abs(y), 1.0), np.inf)
        c.maxrel = max(c.maxrel, float(rel[~same].max()))
    if c.rule is not None and not isinstance(b, (bool, np.bool_)) and not (isinstance(b, np.ndarray) and b.dtype == bool):
        err = c.rule.number(x, y, label)                      # the machine-spread rule (also writes the measurement)
        if err:
            c.bad.append(err)
        return
    if not same.all():                                        # a logical, or the strict machine: equal
        k = int(np.argmax(np.where(~same, rel, -1)))
        c.bad.append("%s: python %r vs MATLAB %r (relative difference %.3g, %d of %d numbers differ)"
                     % (label, x[k], y[k], rel[k], int((~same).sum()), x.size))


def compare_output(out, R, out_dir, label, skip=(), s=AUTO):
    """The template's output (plain dicts) against `REF.out` of the record: returns the `Cmp`.  `label` starts with the
    run's tag (the key of machine_spread.MACHINE_SPREAD); `s` a spread given (else by `make_rule`)."""
    c = Cmp(label, make_rule(label.split(" ")[0], s))
    walk(out, R.out, "out", c, out_dir, skip)
    return c


def files_same(out_dir, R, label, standin=".json", s=AUTO):
    """The files a run wrote against MATLAB's: the same names (MATLAB's `.mat` is the Python `standin`), each `.in` and
    `.txt` equal (exactly on the strict machine, else by the rule of machine_spread: `deck_same`, `text_lines_rule`), each
    figure there and not empty.  Returns `(decks compared, decks equal)`."""
    rule = make_rule(label.split(" ")[0], s)
    ref = ref_files(R)
    want = sorted(n[:-4] + standin if n.endswith(".mat") else n for n in ref)
    got = sorted(os.listdir(out_dir))
    assert got == want, "%s: files %s vs MATLAB's %s" % (label, got, want)
    n = eq = 0
    for name, f in ref.items():
        p = os.path.join(out_dir, name[:-4] + standin if name.endswith(".mat") else name)
        assert os.path.getsize(p) > 0, p
        if name.endswith((".in", ".txt")):
            with open(p, "r", encoding="utf-8", newline="") as fh:
                a = fh.read()
            b = str(f.text)
            n += 1
            if a == b:
                eq += 1
            if rule is None:
                if a != b:
                    import d5_cases
                    d5_cases.text_equal_near(a, b, "%s %s" % (label, name), 0.0, 0.0)
            elif name.endswith(".in"):
                deck_same(a, b, "%s %s" % (label, name), rule)
            else:
                text_lines_rule(a.split("\n"), b.split("\n"), "%s %s" % (label, name), rule)
    return n, eq


def lens_of(d):
    """A `Lens` from the plain dict a template returned (the properties of a lens)."""
    from pymacos.design.lens import Lens
    return Lens(R=d["R"], K=d["K"], t=d["t"], glass=list(d["glass"]), D=d["D"], semidia=d["semidia"],
                surf_names=list(d["surf_names"]), name=d["name"], source=d["source"])


def load_template_module(group, name):
    """The template's module, loaded from its file (as the child does)."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("tmpl_" + name, template_path(group, name))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
