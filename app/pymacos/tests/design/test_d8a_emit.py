"""Step D8a: `lens_emit` against MATLAB's record (REF.emit, 44 cases, and the bad path): the text of the file byte for
byte (for a refused case the partial text), every field of E, the warning or its absence, or the refusal."""
import os
import warnings


from d8_cases import all_lenses, check_err, emit_call, is_empty, lens_E_equal, load_ref, pupil_call, txt, L
from pymacos.design.errors import DesignError, DesignWarning

REFALL = load_ref()
REF = L(REFALL.emit)


def _text(path):
    if not os.path.exists(path):
        return ""
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return fh.read()


def run_case(o, LL, path):
    """Returns (E or None, exception or None, [warnings])."""
    lens = LL[txt(o.lens)]
    P = pupil_call(lens, o.lam, o.pup)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try:
            E = emit_call(lens, P, path, o.opts)
            exc = None
        except DesignError as e:
            E, exc = None, e
    return E, exc, [x.message for x in w if isinstance(x.message, DesignWarning)]


def test_all_cases(tmp_path):
    assert len(REF) == 46
    LL = all_lenses()
    n_ok = n_err = n_warn = 0
    for i, o in enumerate(REF):
        path = str(tmp_path / ("emit%d.in" % i))
        E, exc, ws = run_case(o, LL, path)
        want = "" if is_empty(o.text) else txt(o.text)
        assert _text(path) == want, "case %d: text differs" % i
        if is_empty(o.warn.id):
            assert ws == [], i
        else:
            assert len(ws) == 1 and ws[0].identifier == txt(o.warn.id) and str(ws[0]) == txt(o.warn.msg), i
            n_warn += 1
        if is_empty(o.err):
            assert exc is None, (i, exc)
            lens_E_equal(E, o.E, path, "case %d" % i)
            n_ok += 1
        else:
            assert exc is not None, i
            check_err(exc, o.err, (str(tmp_path),))
            n_err += 1
    assert (n_ok, n_err, n_warn) == (35, 11, 2)


def test_bad_path(tmp_path):
    o = REFALL.emit_badpath
    LL = all_lenses()
    path = str(tmp_path / "no_such_folder" / "x.in")
    E, exc, ws = run_case(o, LL, path)
    assert E is None and exc is not None
    check_err(exc, o.err, (str(tmp_path),))
    assert not os.path.exists(path)


def test_refusal_leaves_partial_text(tmp_path):
    """Case 3 (apertures asked of a lens with no semidia) leaves the lines written before the failing one."""
    o = REF[3]
    LL = all_lenses()
    path = str(tmp_path / "p.in")
    E, exc, ws = run_case(o, LL, path)
    assert exc.identifier == "MATLAB:badsubscript"
    t = _text(path)
    assert 0 < len(t) < 2100 and t.rstrip("\n").endswith("ApType=  Circular")


def test_glass_coef_has_twelve_significant_digits(tmp_path):     # not compared with MATLAB
    """GlassCoef= is `sprintf('%.12G')` of the row: a row with more digits than 12 is cut at the twelfth."""
    from pymacos.design.lens import Lens, lens_emit, lens_pupils
    row = {"name": "WIDE", "B": [1.23456789012345, 0.5, 0.25], "C": [0.0123456789012345, 0.05, 100.123456789012345]}
    Lx = Lens(R=[50.0, -50.0], t=3.0, glass=[row], D=10.0)
    P = lens_pupils(Lx, 587.5618, stop=[-5.0, 4.0])
    path = str(tmp_path / "w.in")
    lens_emit(Lx, P, path)
    assert "        GlassCoef=  1.23456789012  0.5  0.25  0.0123456789012  0.05  100.123456789\n" in _text(path)


def _hand_deck(tmp_path, name, calib):
    from pymacos.design.lens import Lens, lens_emit, lens_pupils
    Lx = Lens(R=[50.0, -50.0], t=3.0, glass=["N-BK7"], D=10.0)
    P = lens_pupils(Lx, 587.5618, stop=[-5.0, 4.0])
    path = str(tmp_path / name)
    lens_emit(Lx, P, path, calib=calib)
    return _text(path)


def test_none_for_a_calib_field_is_matlabs_empty(tmp_path):     # not compared with MATLAB
    """`None` in tol, ray_grid, fov_weights, wavelengths_nm, var_R or var_pos is MATLAB's [] ("not given"): the deck is the
    one of the calib without the field (no `OptTol=  NaN`, no refusal)."""
    base = _hand_deck(tmp_path, "a.in", {"max_iters": 7})
    none = _hand_deck(tmp_path, "b.in", {"max_iters": 7, "tol": None, "ray_grid": None, "fov_weights": None,
                                         "wavelengths_nm": None, "var_R": None, "var_pos": None})
    assert none == base and "OptMaxItrs=  7" in base and "OptTol" not in base and "NaN" not in base


def test_a_vector_ray_grid_repeats_the_line(tmp_path):          # not compared with MATLAB
    """MATLAB's `fprintf(fid, [fmt '\\n'], v)` repeats the whole line for a vector (lens_emit.m line 153)."""
    t = _hand_deck(tmp_path, "c.in", {"ray_grid": [31, 41]})
    assert "       OptRayGrid=  31\n       OptRayGrid=  41\n" in t and t.count("OptRayGrid") == 2
