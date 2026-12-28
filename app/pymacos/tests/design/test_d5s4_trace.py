"""Step D5, slice 4: the engine half of Telescope against MATLAB's stored answers (ref/d5/d5_trace.mat).

Each case is run ONCE on ONE object in the order of ref/d5/export_d5_trace.m (build, ray_bundle, trace_at_field,
image_points, center_focal_plane, build with init=False), because the engine's state carries from one call to the
next; the tests then compare the pieces.  Engine numbers: absolute 1e-11 (d5_cases.near); everything else equal."""
import numpy as np
import pytest

from d5_cases import Diff, REFDIR, deck_equal_except, load_ref_trace, near, spec_equal_except, strict
from d5_cases import ALL_CASES
from pymacos.design import session
from pymacos.design.errors import DesignError
from pymacos.design.telescope import specio

pytestmark = pytest.mark.needs_macos

REF = load_ref_trace()
NAMES = list(REF._fieldnames)
_RUNS = {}


def _arr(x):
    return np.asarray(x)


def _live():
    """The engine, started at 256 as every engine test of this package starts it."""
    return session.macos(256)


def _rays(n_expect=None):
    m = session.engine()
    return m


def _info(t, n):
    pos, dr, opl, okt, okp = t._ray_info_(n)
    return dict(pos=pos, dir=dr, opl=opl, ok_trace=okt, ok_pass=okp)


def _traced(t, k):
    n, rms = t._trace_(k)
    r = _info(t, n)
    r["nRays"] = n
    r["rmsWFE"] = rms
    return r


def _nopath(sp):
    sp = dict(sp)
    sp.pop("rx_path", None)
    return sp


def make(name):
    return ALL_CASES[name]()            # tma_freeform included: its calls (set_freeform, slice S7) are in the case


def run(name):
    """The calls of the export on one object; the results of each step."""
    if name in _RUNS:
        return _RUNS[name]
    _live()
    R = getattr(REF, name)
    fxy, F = _arr(R.fxy), _arr(R.F)
    o = {}
    t = make(name)
    rx = t.build()
    o["t"] = t
    with open(rx, "rb") as fh:
        o["build_txt"] = fh.read().decode("utf-8")
    o["build_spec"] = _nopath(t.spec)
    o["build_nelt"] = session.engine().num_elt()
    o["build_ray"] = _traced(t, o["build_nelt"])

    B = t.ray_bundle(fields=[[0, 0], list(fxy)])
    o["bundle"] = B
    o["bundle_spec"] = _nopath(t.spec)
    o["bundle_ray"] = _info(t, B["nray"])

    t.trace_at_field(fxy)
    o["taf_txt"] = open(t.spec["rx_path"], "rb").read().decode("utf-8")
    o["taf_spec"] = _nopath(t.spec)
    o["taf_ray"] = _info(t, B["nray"])
    t.trace_at_field([])
    o["taf0_txt"] = open(t.spec["rx_path"], "rb").read().decode("utf-8")
    o["taf0_spec"] = _nopath(t.spec)
    o["taf0_ray"] = _info(t, B["nray"])

    o["ip_T"] = t.image_points(F)
    o["ip_spec"] = _nopath(t.spec)
    o["ip_ray"] = _traced(t, len(t.spec["elt"]))

    o["cfp_err"] = ""
    try:
        o["cfp_d"] = t.center_focal_plane()
        o["cfp_spec"] = _nopath(t.spec)
        o["cfp_ray"] = _info(t, B["nray"])
    except DesignError as e:
        o["cfp_err"] = e.identifier
    rx = t.build("", init=False)
    o["cfp_txt"] = open(rx, "rb").read().decode("utf-8")
    o["cfp_ray2"] = _traced(t, len(t.spec["elt"]))
    _RUNS[name] = o
    return o


def _err(R):
    """`cfp.err`: '' (scipy gives an empty array) or the identifier."""
    e = R.cfp.err
    return "" if np.size(e) == 0 else str(e)


def _cmp_rays(py, ref, label, traced):
    """Every field of a stored ray record (pos, dir, opl: near; the masks: equal; and where the export traced
    before reading (`traced`): nRays equal, rmsWFE near)."""
    for k in ("pos", "dir", "opl"):
        near(py[k], _arr(getattr(ref, k)), label + "." + k)
    for k in ("ok_trace", "ok_pass"):
        assert np.array_equal(py[k], _arr(getattr(ref, k)).astype(bool)), label + "." + k
    assert hasattr(ref, "nRays") == traced, label
    if traced:
        assert py["nRays"] == int(ref.nRays)
        near(py["rmsWFE"], float(ref.rmsWFE), label + ".rmsWFE")


def _spec_equal(py, ref_obj, ignore=()):
    """S1's Diff at tolerance 0 against MATLAB's spec (rx_path left out)."""
    d = Diff(py, specio.spec_from_matlab(ref_obj), tol=0, ignore=("rx_path",) + tuple(ignore))
    assert d.out == [], d.out[:5]


def _deck_equal(py_txt, ref_txt):
    if py_txt != ref_txt:
        a, b = py_txt.split("\n"), ref_txt.split("\n")
        for i in range(max(len(a), len(b))):
            x = a[i] if i < len(a) else "<none>"
            y = b[i] if i < len(b) else "<none>"
            if x != y:
                pytest.fail("deck differs at line %d\n  python: %r\n  matlab: %r" % (i + 1, x, y))
    assert py_txt == ref_txt


# ---- 1. build ------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", NAMES)
def test_build(name):
    o, R = run(name), getattr(REF, name)
    _deck_equal(o["build_txt"], str(R.build.txt))
    _spec_equal(o["build_spec"], R.build.spec)
    assert o["build_nelt"] == int(R.build.nelt)
    _cmp_rays(o["build_ray"], R.build.ray, name + ".build.ray", True)


# ---- 2. ray_bundle -------------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", NAMES)
def test_ray_bundle(name):
    o, R = run(name), getattr(REF, name)
    B, S = o["bundle"], R.bundle
    assert list(B) == ["nelt", "fields", "pos", "ok", "pup", "nray"]
    assert isinstance(B["nelt"], int) and B["nelt"] == int(S.nelt)
    assert isinstance(B["nray"], int) and B["nray"] == int(S.nray)
    assert np.array_equal(B["fields"], _arr(S.fields)) and B["fields"].shape == (2, 2)
    assert len(B["pos"]) == len(B["ok"]) == 2
    for f in range(2):
        P, OK = _arr(S.pos[f]), _arr(S.ok[f])
        assert B["pos"][f].shape == (3, B["nray"], B["nelt"]) == P.shape
        assert B["ok"][f].dtype == bool and B["ok"][f].shape == (B["nray"], B["nelt"])
        near(B["pos"][f], P, name + ".bundle.pos")
        assert np.array_equal(B["ok"][f], OK.astype(bool))
    near(B["pup"], _arr(S.pup), name + ".bundle.pup")
    _spec_equal(o["bundle_spec"], R.bundle_spec)
    _cmp_rays(o["bundle_ray"], R.bundle_ray, name + ".bundle_ray", False)


# ---- 3. trace_at_field ---------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", NAMES)
def test_trace_at_field(name):
    o, R = run(name), getattr(REF, name)
    for key, S in (("taf", R.taf), ("taf0", R.taf0)):
        _deck_equal(o[key + "_txt"], str(S.txt))
        _spec_equal(o[key + "_spec"], S.spec)
        _cmp_rays(o[key + "_ray"], S.ray, name + "." + key + ".ray", False)
    assert "trace_field" in o["taf_spec"] and "trace_field" not in o["taf0_spec"]


# ---- 4. image_points -----------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", NAMES)
def test_image_points(name):
    o, R = run(name), getattr(REF, name)
    T = o["ip_T"]
    assert T.shape == (3, 5) and T.dtype == float
    near(T, _arr(R.ip.T), name + ".ip.T")
    _spec_equal(o["ip_spec"], R.ip.spec)
    _cmp_rays(o["ip_ray"], R.ip.ray, name + ".ip.ray", True)


def test_image_points_nan_columns():
    """cass_hole: the chief ray is lost in the primary's hole, every column is NaN (MATLAB's too); cass_bias: the
    fifth field (0.4 rad) lands far off axis."""
    assert np.all(np.isnan(run("cass_hole")["ip_T"]))
    assert np.all(np.isnan(_arr(REF.cass_hole.ip.T)))
    T = run("cass_bias")["ip_T"]
    assert np.all(np.isfinite(T))


# ---- 5. center_focal_plane -----------------------------------------------------------------------------------
@pytest.mark.parametrize("name", NAMES)
def test_center_focal_plane(name):
    o, R = run(name), getattr(REF, name)
    assert o["cfp_err"] == _err(R)
    if _err(R) == "":
        assert isinstance(o["cfp_d"], float)
        near(o["cfp_d"], float(R.cfp.d), name + ".cfp.d")
        # the spec equals MATLAB's except the focal plane's Vpt, which is compared by `near`
        py, ms = o["cfp_spec"], specio.spec_from_matlab(R.cfp.spec)
        fk = max(i for i, e in enumerate(py["elt"]) if e["kind"] == "FocalPlane")
        spec_equal_except(py, ms, [(("elt", fk, "Vpt"), near.atol)], name + ".cfp")
        _cmp_rays(o["cfp_ray"], R.cfp.ray, name + ".cfp.ray", False)
    else:
        assert _err(R) == "macos:design:Telescope:center_fp:none"
    moved = {}
    if _err(R) == "":
        kinds = [e["kind"] for e in o["cfp_spec"]["elt"]]
        moved = {max(i for i, k in enumerate(kinds) if k == "FocalPlane") + 1: near.atol}
    deck_equal_except(o["cfp_txt"], str(R.cfp.txt), moved, name + ".cfp")
    _cmp_rays(o["cfp_ray2"], R.cfp.ray2, name + ".cfp.ray2", True)


def test_every_case_is_covered():
    assert NAMES == ["cass", "cass_hole", "cass_bias", "tma_fp", "tma_bias_decenter", "tma_fold",
                     "tma_two_folds", "tma_freeform", "sz_tma", "four_mirror", "tma", "mersenne"]
    assert [n for n in NAMES if _err(getattr(REF, n)) != ""] == ["mersenne"]


# ---- the largest differences seen (print with -s) ------------------------------------------------------------
def test_zz_table_of_differences():
    by = {}
    for label, (a, r) in near.seen.items():
        q = label.split(".", 1)[1] if "." in label else label
        q = q.replace("ray2", "ray").replace("bundle_ray", "bundle_ray")
        x = by.get(q, (0.0, 0.0))
        by[q] = (max(x[0], a), max(x[1], r))
    for q in sorted(by):
        print("DIFF %-24s abs %.3g  rel %.3g" % (q, by[q][0], by[q][1]))
    if not near.seen:
        pytest.skip("nothing was recorded: the tests that compare did not run in this process")


def test_which_rule_this_machine_gets():
    """Says in the run's output (with -s) whether this machine's engine gives MATLAB's rays to the last bit, which
    decides how strictly the engine-touched specs and decks are compared (d5_cases.strict)."""
    print("STRICT (the engine reproduces MATLAB's stored rays bit for bit):", strict())
    assert strict() in (True, False)
