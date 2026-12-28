"""Step D8b: `cass_camera` against MATLAB's record (REF.cam.cases, 19 cases): every field of C == MATLAB's (no
tolerance: no engine is involved, so this holds on every machine), the warning's identifier and text or its absence, or
the refusal.  Cases are built from the literals of export_d8.m (d8_cases.cam_args)."""
import pytest

from d8_cases import L, args_same, cam_args, cam_equal, check_err, is_empty, load_ref, make_cam, txt
from pymacos.design.camera import cass_camera
from pymacos.design.errors import DesignError

REF = L(load_ref().cam.cases)


def test_record_size():
    assert len(REF) == 19
    assert [txt(o.key) for o in REF] == list(cam_args())
    assert sum(1 for o in REF if not is_empty(o.err)) == 10


@pytest.mark.parametrize("i", range(len(REF)))
def test_call_is_the_recorded_call(i):
    """The call rebuilt here has the arguments the record stores: the same names in the same order, the same values (a
    relay's lens by its properties)."""
    args_same(cam_args()[txt(REF[i].key)], REF[i].args, txt(REF[i].key))


@pytest.mark.parametrize("i", range(len(REF)))
def test_case(i):
    o = REF[i]
    key = txt(o.key)
    C, exc, ws = make_cam(key)
    if is_empty(o.warn.id):
        assert ws == [], key
    else:
        assert len(ws) == 1, key
        assert ws[0].identifier == txt(o.warn.id) and str(ws[0]) == txt(o.warn.msg), key
    if is_empty(o.err):
        assert exc is None, (key, exc)
        cam_equal(C, o.C, key)
    else:
        assert exc is not None and C is None, key
        check_err(exc, o.err)


def test_warning_only_where_the_hole_is_too_small():
    """The one warning of the record is the shadow smaller than the beam's hole; the C of that case still returns."""
    n = 0
    for o in REF:
        if not is_empty(o.warn.id):
            n += 1
            C, exc, ws = make_cam(txt(o.key))
            assert exc is None and C["par"]["hole"]["clears"] is False
            assert C["par"]["hole"]["r_need"] > C["par"]["hole"]["r_shadow"] > 0
    assert n == 1


def test_given_mirrors_take_abs_and_overrides():
    """Radii given with MATLAB's sign are unsigned in C; K1 and K2 replace the given conics (case c_opts)."""
    C, exc, ws = make_cam("c_opts")
    assert C["mirrors"]["R1"] > 0 and C["mirrors"]["R2"] > 0
    assert C["mirrors"]["K1"] == -1.02 and C["mirrors"]["K2"] == -2.1
    assert C["telescope"]["family"] == "given" and C["telescope"]["source"] == "mirrors given"
    assert [s["z"] for s in C["surf"][:2]] == [0.0, -C["mirrors"]["sep"]]


def test_mirrors_as_none_or_empty_dict_is_the_empty_struct():
    kw = dict(primary_fnum=1.5, telescope_fnum=8, bfd=60)
    a = cass_camera(mirrors=None, **kw)
    b = cass_camera(mirrors={}, **kw)
    assert a["mirrors"] == b["mirrors"] and a["telescope"]["source"] == "macos.design.Telescope closed form"


def test_a_flat_relay_is_one_pair():                     # not compared with MATLAB
    """MATLAB's `{L, 40}` is a 1 x 2 cell, one element; the flat Python [L, 40] and (L, 40) are the same camera."""
    a = cam_args()["c_relay"]
    L0, z0 = a["relay"][0]
    nested = cass_camera(**a)
    for flat in ([L0, z0], (L0, z0)):
        C = cass_camera(**dict(a, relay=flat))
        assert C["par"]["efl"] == nested["par"]["efl"] and C["par"]["z_img"] == nested["par"]["z_img"]
        assert [s["z"] for s in C["surf"]] == [s["z"] for s in nested["surf"]]
        assert len(C["relay"]) == 1


def test_a_relay_that_is_not_a_cell_of_pairs_is_refused():     # not compared with MATLAB
    a = cam_args()["c_relay"]
    L0 = a["relay"][0][0]
    for bad in ([5], [L0, 40, 1], [3, 4], [(L0, 40), 7]):
        with pytest.raises(DesignError) as ei:
            cass_camera(**dict(a, relay=bad))
        assert ei.value.identifier == "" and "relay is an N x 2 cell {Lens, z_front}" in str(ei.value), bad


def test_an_n_mirror_family_is_a_design_error():           # not compared with MATLAB
    """`family='tma'` gives a Telescope without two-mirror `derived` values: a field-name refusal (text NOT PINNED), never
    a KeyError."""
    with pytest.raises(DesignError) as ei:
        cass_camera(family="tma", D=350, primary_fnum=1.334, telescope_fnum=9, bfd=47)
    assert ei.value.identifier == "MATLAB:nonExistentField"


def test_refusals_not_in_the_record():
    with pytest.raises(DesignError) as ei:
        cass_camera(mirrors=cam_args()["c_relay"]["mirrors"], lambda_nm=0)
    assert ei.value.identifier == "MATLAB:validators:mustBePositive"
    with pytest.raises(DesignError) as ei:
        cass_camera(mirrors=cam_args()["c_relay"]["mirrors"], field_deg=-0.1)
    assert ei.value.identifier == "MATLAB:validators:mustBeNonnegative"
