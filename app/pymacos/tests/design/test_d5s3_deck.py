"""Step D5, slice 3: the deck writer (emit_, surf_frame_, build, save) against MATLAB's stored decks
(ref/d5/d5_emit.mat, d5_layout.mat, decks/NAME.in).  Tests 1 to 4 of specs/SPEC_D5_S3."""
import copy
import os

import numpy as np
import pytest

from d5_cases import (ALL_CASES, LAYOUT_CASES, PARTIAL, REFDIR, load_ref, load_ref_layout, ref_spec, resolve)
from pymacos.design.errors import DesignError
from pymacos.design.telescope import Telescope, specio
from pymacos.design.telescope.mlinalg import cross3

REF1 = load_ref()
REF2 = load_ref_layout()
BY_CALLS = [n for n in ALL_CASES if n not in PARTIAL]          # 36 cases (tma_asph only is made from a spec)
ALL_NAMES = list(ALL_CASES)                                    # 37 cases
PFX = "macos:design:Telescope:"


def _raw(name):
    return getattr(REF2 if name in LAYOUT_CASES else REF1, name)


def _stored_txt(name):
    return str(_raw(name).txt)


def _first_difference(a, b):
    """The first differing line of two texts, for the failure message."""
    la, lb = a.split("\n"), b.split("\n")
    for i in range(max(len(la), len(lb))):
        x = la[i] if i < len(la) else "<no line>"
        y = lb[i] if i < len(lb) else "<no line>"
        if x != y:
            return "line %d\n  python: %r\n  matlab: %r" % (i + 1, x, y)
    return "no difference"


def _deck_file(name):
    with open(os.path.join(REFDIR, "decks", name + ".in"), "rb") as fh:
        return fh.read()


def _object_with_spec(spec):
    """A Telescope whose `_spec` is `spec` put in directly (not through from_spec_)."""
    t = Telescope.__new__(Telescope)
    t._spec = spec
    return t


# ---- 1. from the calls --------------------------------------------------------------------------------------------
def test_number_of_cases():
    """Every case MATLAB stored is tested: 19 in d5_emit.mat and 18 in d5_layout.mat, of which one (tma_asph) is
    made from a changed spec and is written from MATLAB's spec only; the other three that waited for slice S7
    (tma_freeform, tma_pole, tma_freeform_types) are written from their calls."""
    assert len(BY_CALLS) == 36
    assert len(ALL_NAMES) == 37
    stored = set(load_ref()._fieldnames) | set(load_ref_layout()._fieldnames)
    assert set(ALL_NAMES) == stored


@pytest.mark.parametrize("name", BY_CALLS)
def test_save_writes_matlabs_deck_bytes(name, tmp_path):
    t = ALL_CASES[name]()                                      # N-mirror: save resolves, as MATLAB's build
    path = str(tmp_path / (name + ".in"))
    out = t.save(path)
    assert out == path
    with open(path, "rb") as fh:
        got = fh.read()
    want = _deck_file(name)
    assert got == want, _first_difference(got.decode(), want.decode())


@pytest.mark.parametrize("name", BY_CALLS)
def test_emit_equals_stored_text(name):
    t = resolve(ALL_CASES[name]())
    got = t.emit_()
    want = _stored_txt(name)
    assert got == want, _first_difference(got, want)
    assert got.endswith("\n") and not got.endswith("\n\n")


@pytest.mark.parametrize("name", BY_CALLS)
def test_stored_text_is_the_deck_file(name):
    """The two stored forms agree (the file has MATLAB's text, no newline translation)."""
    assert _deck_file(name).decode() == _stored_txt(name)


# ---- 2. from MATLAB's spec, all 29 --------------------------------------------------------------------------------
@pytest.mark.parametrize("name", ALL_NAMES)
def test_emit_from_matlabs_spec(name):
    t = _object_with_spec(ref_spec(REF2 if name in LAYOUT_CASES else REF1, name))
    got = t.emit_()
    want = _stored_txt(name)
    assert got == want, _first_difference(got, want)


# ---- 3. through from_spec_ ----------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", ["tma_asph", "tma_pole"])
def test_emit_through_from_spec(name):
    sp_in = ref_spec(REF1, name, "spec_in")
    t = Telescope.from_spec_(sp_in)
    got = resolve(t).emit_()
    want = _stored_txt(name)
    assert got == want, _first_difference(got, want)


def test_those_decks_have_the_branches():
    """tma_asph: a second AsphCoef line, a rectangular and a circular aperture; tma_pole: a second ZernCoef line
    and a pole that differs from the vertex."""
    a = _stored_txt("tma_asph")
    assert "nAsphCoef=  5" in a and "ApType=  Rectangular" in a and "ApType=  Circular" in a
    assert "Surface=  Aspheric" in a
    p = _stored_txt("tma_pole")
    assert "ZernType=  Fringe" in p and "nZernCoef=  8" in p


# ---- 4. build and save ---------------------------------------------------------------------------------------------
def test_build_returns_path_and_sets_rx_path(tmp_path):
    t = ALL_CASES["tma_fp"]()
    path = str(tmp_path / "x.in")
    assert "rx_path" not in t.spec
    assert t.build(path, validate=False) == path
    assert t.spec["rx_path"] == path
    assert isinstance(t.spec["rx_path"], str)


def test_save_without_validation_returns_path(tmp_path):
    t = ALL_CASES["cass"]()
    path = str(tmp_path / "c.in")
    assert t.save(path) == path
    assert t.spec["rx_path"] == path


def test_build_without_path_makes_a_temporary_file():
    t = ALL_CASES["tma_fp"]()
    path = t.build(validate=False)
    try:
        assert os.path.isfile(path) and path.endswith(".in")
        with open(path, "rb") as fh:
            assert fh.read() == _deck_file("tma_fp")
        assert t.spec["rx_path"] == path
    finally:
        os.unlink(path)


def test_two_temporary_files_differ():
    a = ALL_CASES["cass"]()
    b = ALL_CASES["cass"]()
    pa, pb = a.build(validate=False), b.build(validate=False)
    try:
        assert pa != pb
    finally:
        os.unlink(pa)
        os.unlink(pb)


def test_build_resolves_an_empty_nmirror_layout(tmp_path):
    t = ALL_CASES["tma_fp"]()
    assert t.spec["elt"] == []
    t.build(str(tmp_path / "a.in"), validate=False)
    assert len(t.spec["elt"]) == 4 and "derived" in t.spec


def test_build_keeps_a_resolved_layout_and_writes_a_changed_number(tmp_path):
    """A resolved object made through from_spec_ is not re-resolved: a changed Kc is in the text."""
    sp = copy.deepcopy(resolve(ALL_CASES["tma_fp"]()).spec)
    old = sp["elt"][1]["Kc"]
    new = -0.123456789012345
    assert old != new
    sp["elt"][1]["Kc"] = new
    t = Telescope.from_spec_(sp)
    path = str(tmp_path / "k.in")
    t.save(path)
    txt = open(path, "rb").read().decode()
    assert t.spec["elt"][1]["Kc"] == new                       # not re-resolved
    assert "KcElt=" + "%.16E" % new in txt
    assert "KcElt=" + "%.16E" % old not in txt


@pytest.mark.needs_macos
def test_build_validate_true_writes_then_loads(tmp_path):
    """Slice S4 made `validate=True` load the deck (it raised NotImplementedError in S3): the file is written, the
    engine holds the deck, and `rx_path` is set."""
    from pymacos.design import session
    m = session.macos(256)
    t = ALL_CASES["tma_fp"]()
    path = str(tmp_path / "v.in")
    assert t.build(path) == path                               # validate defaults to True
    assert open(path, "rb").read() == _deck_file("tma_fp")
    assert t.spec["rx_path"] == path
    assert m.num_elt() == len(t.spec["elt"]) == 4


def test_build_check_alone_does_nothing(tmp_path):
    """MATLAB reads `check` only inside `if validate`."""
    t = ALL_CASES["tma_fp"]()
    path = str(tmp_path / "c.in")
    assert t.build(path, validate=False, check=True) == path
    assert open(path, "rb").read() == _deck_file("tma_fp")


def test_unwritable_path_is_refused(tmp_path):
    t = ALL_CASES["cass"]()
    path = str(tmp_path / "no_such_folder" / "x.in")
    with pytest.raises(DesignError) as ei:
        t.save(path)
    assert ei.value.identifier == PFX + "write"
    assert "cannot open" in str(ei.value) and path in str(ei.value)
    assert "rx_path" not in t.spec


def test_file_is_bytes_without_newline_translation(tmp_path):
    t = ALL_CASES["cass"]()
    path = str(tmp_path / "b.in")
    t.save(path)
    raw = open(path, "rb").read()
    assert b"\r" not in raw and raw.endswith(b"\n") and not raw.endswith(b"\n\n")


def test_two_mirror_save_needs_no_resolution(tmp_path):
    t = ALL_CASES["fx3"]()
    path = str(tmp_path / "f.in")
    t.save(path)
    assert open(path, "rb").read() == _deck_file("fx3")


# ---- surf_frame_ and cross3 -----------------------------------------------------------------------------------------
def test_surf_frame_known_frames():
    t = ALL_CASES["cass"]()
    # TEL 3196: psi = (0,0,-1) -> x = (-1,0,0), y = (0,1,0), z = (0,0,-1)
    R = t.surf_frame_([0.0, 0.0, -1.0])
    assert R.shape == (3, 3)
    assert np.array_equal(R, np.array([[-1.0, 0, 0], [0, 1.0, 0], [0, 0, -1.0]]))
    # a normal along +y takes the x axis as the helper (TEL 3201), by hand: z = (0,1,0), yhat = (1,0,0),
    # y = yhat - 0*z = (1,0,0), x = y x z = (0*0-0*1, 0*0-1*0, 1*1-0*0) = (0,0,1)
    R = t.surf_frame_([0.0, 2.0, 0.0])
    assert np.array_equal(R, np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]))


def test_surf_frame_is_right_handed_and_orthonormal_for_a_tilt():
    t = ALL_CASES["cass"]()
    psi = np.array([0.0, np.sin(0.2), -np.cos(0.2)])
    R = t.surf_frame_(psi)
    assert np.allclose(R.T @ R, np.eye(3), atol=1e-15)
    assert np.allclose(np.cross(R[:, 0], R[:, 1]), R[:, 2], atol=1e-15)
    assert np.allclose(R[:, 2], psi, atol=1e-15)


def test_cross3_is_matlabs_formula():
    a = np.array([1.0, 2.0, 3.0])
    b = np.array([-4.0, 5.0, 0.5])
    # (2*0.5 - 3*5, 3*(-4) - 1*0.5, 1*5 - 2*(-4)) = (-14, -12.5, 13)
    assert np.array_equal(cross3(a, b), np.array([-14.0, -12.5, 13.0]))
    # the sign of a zero as a difference of two products gives it
    c = cross3(np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.0, -1.0]))
    assert np.array_equal(c, np.array([-1.0, 0.0, 0.0]))
    assert not np.signbit(c[1]) and not np.signbit(c[2])       # 0*0 - 0*(-1) = 0 - (-0) = +0
    d = cross3(np.array([0.0, 0.0, -0.0]), np.array([1.0, 1.0, 1.0]))
    assert np.signbit(d[1])                                    # a3*b1 - a1*b3 = (-0) - (+0) = -0


# ---- the table of specio ---------------------------------------------------------------------------------------------
def test_spec_table_knows_the_later_slices_keys():
    for key in ("opt", "pupil", "trace_field"):
        assert key in specio.TABLE


def test_opt_spec_round_trips_through_json():
    sp = {"opt": {"target": "WFE", "wf_elt": 4.0, "max_iters": 60.0, "tol": None,
                  "fields": np.array([[0.0, 0.5, 0.75]]), "weights": np.array([1.0, 2.0]),
                  "var_elts": np.array([2.0]), "dof_mask": np.zeros((1, 8)), "dof_rows": np.ones((1, 8)), "fex": True,
                  "asph_elts": np.zeros(0), "asph_terms": np.array([1.0, 2.0]), "zern_elts": np.array([2.0]),
                  "zern_modes": [np.array([5.0, 6.0])]},
          "pupil": None, "trace_field": np.array([0.01, 0.02])}
    back = specio.spec_from_json_text(specio.spec_to_json_text(sp))
    from d5_cases import Diff
    assert Diff(back, sp, tol=0.0).out == []
