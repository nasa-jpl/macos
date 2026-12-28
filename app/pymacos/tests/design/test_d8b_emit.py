"""Step D8b: `camera_emit` against MATLAB's record (REF.cam.emit, 26 cases, and the bad path): the file's text equal to
the stored text byte for byte (the partial text for a refused case), every field of E (path is the word DECK in the
record), or the refusal.  No engine: holds on every machine."""
import os

import pytest

from d8_cases import (L, cam, cam_emit_args, check_err, emit_camera, emit_equal, is_empty, load_ref, opts_same,
                      read_text, txt)
from pymacos.design.camera import camera_emit
from pymacos.design.errors import DesignError

REFALL = load_ref().cam
REF = L(REFALL.emit)
ARGS = cam_emit_args()


def run(key, kw, path):
    try:
        return emit_camera(key, path, kw), None
    except DesignError as e:
        return None, e


def test_record_size():
    assert len(REF) == 26 == len(ARGS)
    assert [(txt(o.cam)) for o in REF] == [a[0] for a in ARGS]
    assert sum(1 for o in REF if not is_empty(o.err)) == 11


@pytest.mark.parametrize("i", range(len(REF)))
def test_case(i, tmp_path):
    o = REF[i]
    key, kw = ARGS[i]
    path = str(tmp_path / ("cam%d.in" % i))
    E, exc = run(key, kw, path)
    want = "" if is_empty(o.text) else txt(o.text)
    assert read_text(path) == want, "case %d: text differs" % i
    if is_empty(o.err):
        assert exc is None, (i, exc)
        emit_equal(E, o.E, "case %d" % i, path)
    else:
        assert exc is not None, i
        check_err(exc, o.err, (str(tmp_path),))


@pytest.mark.parametrize("i", range(len(REF)))
def test_call_is_the_recorded_call(i):
    """The call rebuilt here has the options the record stores: the same names in the same order, the same values."""
    opts_same(ARGS[i][1], REF[i].opts, "emit case %d" % i)


def test_bad_path(tmp_path):
    o = REFALL.emit_badpath
    path = str(tmp_path / "no_such_folder" / "x.in")
    E, exc = run("c_cass", {}, path)
    assert E is None and exc is not None
    check_err(exc, o.err, (str(tmp_path),))
    assert not os.path.exists(path)


def test_refused_after_the_file_is_open_keeps_the_partial_text(tmp_path):
    """Case 22 (a radius DOF on a plano relay surface) fails at relay surface 4, after the header and the first
    surfaces: the file holds them and stops before that surface's VarElt line."""
    path = str(tmp_path / "p.in")
    E, exc = run(*ARGS[21], path)
    t = read_text(path)
    assert exc is not None and "plano" in str(exc)
    assert t.count("Refractor") == 4 and "nElt=  11" in t and "ImgReturn" not in t
    assert t.endswith("           Extinc=  0.0E+00\n")


def test_title_and_name(tmp_path):
    """An empty title writes the camera's name on the first line (c_two is named `two`), else the title."""
    p1, p2 = str(tmp_path / "a.in"), str(tmp_path / "b.in")
    camera_emit(cam("c_two"), p1)
    camera_emit(cam("c_two"), p2, title="mine")
    assert read_text(p1).startswith("% two -- emitted by")
    assert read_text(p2).startswith("% mine -- emitted by")


def test_none_for_a_calib_field_is_matlabs_empty(tmp_path):     # not compared with MATLAB
    """`None` in any of the seven fields that may be empty is MATLAB's [] ("not given")."""
    p1, p2 = str(tmp_path / "a.in"), str(tmp_path / "b.in")
    camera_emit(cam("c_glass"), p1, calib={"max_iters": 7})
    camera_emit(cam("c_glass"), p2, calib={"max_iters": 7, "tol": None, "ray_grid": None, "fov_weights": None,
                                           "wavelengths_nm": None, "var_R": None, "var_pos": None, "var_K": None})
    t = read_text(p1)
    assert read_text(p2) == t and "OptMaxItrs=  7" in t and "OptTol" not in t and "NaN" not in t


def test_a_vector_ray_grid_repeats_the_line(tmp_path):          # not compared with MATLAB
    """MATLAB's `fprintf(fid, [fmt '\\n'], v)` repeats the whole line for a vector (camera_emit.m line 125)."""
    p = str(tmp_path / "c.in")
    camera_emit(cam("c_glass"), p, calib={"ray_grid": [31, 41]})
    t = read_text(p)
    assert "       OptRayGrid=  31\n       OptRayGrid=  41\n" in t and t.count("OptRayGrid") == 2
