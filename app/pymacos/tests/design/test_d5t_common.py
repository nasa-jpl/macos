"""Tests of the harness `d5t_common` on made-up inputs and on MATLAB's record of `rc_onaxis` (no engine).  Each
comparer is shown to FAIL on a changed number, a missing name and a changed word."""
import copy
import os
import warnings

import numpy as np
import pytest

import d5_cases
import d5t_common as C
from pymacos.design.telescope import specio

if os.environ.get("PYDESIGN_MEASURE"):
    pytest.skip("a measurement run (PYDESIGN_MEASURE): these tests show that each comparer fails where it must, and in "
                "this mode numeric comparisons do not fail", allow_module_level=True)

WARN = ("[\x08Warning: Graphics acceleration hardware is unavailable. Graphics quality and\n"
        "performance might be diminished. See <a href=\"https://x\">MATLAB System Requirements</a>.]\x08 \n"
        "[\x08> In alternatePrintPath\n"
        "In print (line 56)\n"
        "In run (line 100)\n"
        "In export_d5_template (line 25)]\x08 \n")


def test_norm_text_here_warnings_and_skipped():
    here = "/some/where/out"
    text = ("first  \nsaved: %s/a.in\n" % here + WARN + "    figure: %s/f.png\n    layout skipped (no)\nlast\n\n" % here)
    assert C.norm_text(text, here) == ["first", "last", "", ""]
    assert C.norm_text("a <HERE>/x\nb\n[Warning: one line] \nc\n", "") == ["b", "c", ""]
    # a warning with no stack block, and one whose stack follows
    assert C.norm_text("x\n[Warning: w1\nw2] \ny\n", "") == ["x", "y", ""]
    assert C.warnings_of("a\n" + WARN + "b\n[Warning: two] \n") == [
        "[Warning: Graphics acceleration hardware is unavailable. Graphics quality and", "[Warning: two]"]


def test_norm_text_on_matlabs_record():
    lines = C.norm_text(C.ref_text("rc_onaxis"), "")
    assert not any("Warning" in x or "<HERE>" in x or "skipped (" in x or x != x.rstrip() for x in lines)
    assert any(x.startswith("[3] WFE vs field") for x in lines) and not any(x.startswith("[> In") for x in lines)
    assert len(C.warnings_of(C.ref_text("rc_onaxis"))) == 1


def test_text_same_fails_on_changed_word_and_number():
    a = ["[1] built (3 elements): RMS WFE = 0.0004 waves", "WFE : 0.000 0.002"]
    C.text_same(list(a), list(a), "same")
    for b in (["[1] built (3 elements): RMS WFE = 0.0004 wafers", a[1]],      # a word
              [a[0], "WFE : 0.000 0.003"],                                    # a number (1e-3 absolute)
              [a[0]]):                                                        # a missing line
        with pytest.raises(AssertionError):
            C.text_same(list(a), b, "diff")
    with pytest.raises(AssertionError) as e:
        C.text_same(list(a), [a[0], "WFE : 0.000 0.003"], "label here")
    assert "label here" in str(e.value) and "0.003" in str(e.value) and "0.002" in str(e.value)


class _S:
    """A stand-in for scipy's mat_struct."""
    def __init__(self, **kw):
        self.__dict__.update(kw)
        self._fieldnames = list(kw)


def _ref():
    return _S(x=2.0, v=np.array([1.0, 2.0, 3.0]), name="abc", flag=True, none=np.zeros(0),
              rep=np.array([_S(n="M1", r=0.5), _S(n="M2", r=0.25)], dtype=object), skipme=7.0)


def _py():
    return {"x": 2.0, "v": np.array([1.0, 2.0, 3.0]), "name": "abc", "flag": True, "none": None,
            "rep": [{"n": "M1", "r": 0.5}, {"n": "M2", "r": 0.25}], "extra_py_only": 1}


def test_ws_same_passes_on_equal_and_fails_on_each_change():
    C.ws_same(_py(), _ref(), "ok", skip=("skipme",), extra=("extra_py_only",))
    cases = []
    p = _py(); p["x"] = 2.001; cases.append(("a number", p))
    p = _py(); p["v"] = np.array([1.0, 2.0, 3.5]); cases.append(("a vector element", p))
    p = _py(); p["v"] = np.array([1.0, 2.0]); cases.append(("a shape", p))
    p = _py(); p["name"] = "abd"; cases.append(("a word", p))
    p = _py(); del p["x"]; cases.append(("a missing name", p))
    p = _py(); p["rep"][1]["r"] = 0.3; cases.append(("a field of a struct array", p))
    p = _py(); del p["rep"][1]["n"]; cases.append(("a missing field", p))
    p = _py(); p["rep"] = p["rep"][:1]; cases.append(("a struct array's length", p))
    p = _py(); p["none"] = np.ones(2); cases.append(("an empty against a value", p))
    for what, p in cases:
        with pytest.raises(AssertionError):
            C.ws_same(p, _ref(), what, skip=("skipme",), extra=("extra_py_only",))


def test_ws_same_solved_names_still_fail_on_a_large_change():
    r = _S(w=np.array([0.01, 0.02, 0.03]))
    C.ws_same({"w": np.array([0.01, 0.02, 0.03])}, r, "ok", solved=("w",))
    with pytest.raises(AssertionError):
        C.ws_same({"w": np.array([0.1, 0.2, 0.3])}, r, "bad", solved=("w",))      # ten times: over any bound
    with pytest.raises(AssertionError):
        C.ws_same({"w": np.array([0.1, 0.2, 0.3])}, r, "bad", near=("w",))


def test_ws_same_error_names_the_variable_and_both_values(monkeypatch):
    monkeypatch.setattr(d5_cases, "strict", lambda: True)          # the strict rule prints both values
    with pytest.raises(AssertionError) as e:
        C.ws_same({"x": 2.5}, _S(x=2.0), "L")
    s = str(e.value)
    assert "L.x" in s and "2.5" in s and "2.0" in s


def test_ws_same_telescope_against_matlabs_struct():
    ref = C.load_ws("rc_onaxis")
    spec = specio.spec_from_matlab(ref.t.spec)
    only_t = _S(t=ref.t)
    C.ws_same({"t": {"class": "Telescope", "spec": copy.deepcopy(spec)}}, only_t, "t")
    bad = copy.deepcopy(spec)
    bad["elt"][1]["Kc"] = bad["elt"][1]["Kc"] * 1.01
    with pytest.raises(AssertionError):
        C.ws_same({"t": {"class": "Telescope", "spec": bad}}, only_t, "t")
    bad = copy.deepcopy(spec)
    bad["family"] = "Cassegrain"
    with pytest.raises(AssertionError):
        C.ws_same({"t": {"class": "Telescope", "spec": bad}}, only_t, "t")


def test_deck_same(tmp_path):
    txt = "iElt= 1\nKrElt= -4.000000000000000e+00\nKcElt= -1.018940553161437e+00\nend\n"
    a, b, c, d = (tmp_path / n for n in "abcd")
    a.write_text(txt)
    b.write_text(txt)
    C.deck_same(str(a), str(b), "same")
    c.write_text(txt.replace("-1.018940553161437", "-1.018940553161438"))
    with pytest.raises(AssertionError) as e:
        C.deck_same(str(c), str(b), "tail")
    assert "tail" in str(e.value) and "1.018940553161438" in str(e.value)
    d.write_text(txt.replace("KcElt=", "KdElt="))
    with pytest.raises(AssertionError):
        C.deck_same(str(d), str(b), "word", solved_elts={1}, near_elts={1: 1e-9})
    d.write_text(txt.replace("-4.000000000000000e+00", "-8.000000000000000e+00"))
    with pytest.raises(AssertionError):
        C.deck_same(str(d), str(b), "number")
    d.write_text(txt + "extra\n")
    with pytest.raises(AssertionError):
        C.deck_same(str(d), str(b), "length", solved_elts={1})


def test_run_template_returns_text_ws_and_seconds(tmp_path):
    good = tmp_path / "good.py"
    good.write_text("import numpy as np\n"
                    "def main(out_dir, *, figures=True):\n"
                    "    print('hello', out_dir, figures)\n"
                    "    return {'a': np.arange(3.0), 'b': {'c': 2}}\n")
    out = str(tmp_path / "o")
    text, ws, sec, warns = C.run_template(str(good), out, False)
    assert warns == []
    assert text == "hello %s False\n" % out and sec > 0
    assert np.array_equal(ws["a"], [0.0, 1.0, 2.0]) and ws["b"] == {"c": 2}
    assert C.run_template(str(good), out, False) is C.run_template(str(good), out, False)      # cached
    text2, _ws2, _s2, _w2 = C.run_template(str(good), out, True)
    assert text2.endswith("True\n")                                                           # figures reaches main


def test_run_template_failure_carries_stderr(tmp_path):
    bad = tmp_path / "bad.py"
    bad.write_text("def main(out_dir, *, figures=True):\n    raise ValueError('boom here')\n")
    with pytest.raises(RuntimeError) as e:
        C.run_template(str(bad), str(tmp_path / "o"), False)
    assert "boom here" in str(e.value)


def test_ref_files_are_where_the_harness_looks():
    assert os.path.isdir(C.ref_dir("rc_onaxis")) and C.template_path("rc_onaxis").endswith("rc_onaxis.py")
    assert os.path.dirname(os.path.dirname(C.ref_dir("rc_onaxis"))) == d5_cases.REFDIR     # ref/d5/templates/NAME
    assert os.path.isfile(os.path.join(C.ref_dir("rc_onaxis"), "rc_onaxis_ws.mat"))


# --- the fixes of the review of 2026-12-26 (FIXES_D5_T0_review) ----------------------------------------------------
INF = float("inf")


@pytest.fixture
def strict_on(monkeypatch):
    monkeypatch.setattr(d5_cases, "strict", lambda: True)


@pytest.fixture
def strict_off(monkeypatch):
    monkeypatch.setattr(d5_cases, "strict", lambda: False)


# (python, matlab) pairs of the rounding rule: the ones that must fail and the ones that must pass
ROUND_FAIL = [(0.3, INF), (-INF, INF), (INF, 0.3), (INF, -INF), (float("nan"), 0.3), (0.3, float("nan")),
              (np.ones(2), np.ones(3)), (1e-12, 0.0), (0.5 + 1e-12, 0.5),
              (np.array([1.0, INF, 2.0]), np.array([1.0, 5.0, 2.0])),
              (np.array([1.0, INF, 2.0]), np.array([1.0, INF, 2.1]))]
ROUND_PASS = [(INF, INF), (-INF, -INF), (0.5 + 5e-17, 0.5), (float("nan"), float("nan")), (0.0, 0.0),
              (np.array([1.0, INF, 2.0]), np.array([1.0, INF, 2.0 + 1e-16]))]


def test_leaf_round_infinity_nan_shape_and_limit(strict_on):
    with warnings.catch_warnings():
        warnings.simplefilter("error")                               # no numpy warning (inf - inf)
        for a, b in ROUND_FAIL:
            with pytest.raises(AssertionError):
                C._leaf(a, b, "r", "round")
        for a, b in ROUND_PASS:
            C._leaf(a, b, "r", "round")


def test_ws_same_rounding_mode_through_ws_same(strict_on):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for a, b in ROUND_FAIL:
            with pytest.raises(AssertionError):
                C.ws_same({"x": a}, _S(x=b), "top", rounding=("x",))                   # a top-level number / array
            with pytest.raises(AssertionError):
                C.ws_same({"s": {"c": a}}, _S(s=_S(c=b)), "fld", rounding=("s.c",))    # a field of a struct
        for a, b in ROUND_PASS:
            C.ws_same({"x": a}, _S(x=b), "top", rounding=("x",))
            C.ws_same({"s": {"c": a}}, _S(s=_S(c=b)), "fld", rounding=("s.c",))
    # a name that is not listed stays exact
    with pytest.raises(AssertionError):
        C.ws_same({"x": 0.5 + 5e-17 * 3}, _S(x=0.5), "exact")
    C.ws_same({"x": 0.5 + 5e-17 * 3}, _S(x=0.5), "listed", rounding=("x",))


def test_dotted_paths_name_only_the_field(strict_on):
    ref = _S(sb=_S(wfe=np.array([0.1, 0.2]), fields=np.array([0.0, 1.0])),
             rep=np.array([_S(foot_r=0.5, lam=2.0), _S(foot_r=0.25, lam=3.0)], dtype=object))
    py = {"sb": {"wfe": np.array([0.1 + 1e-17 * 3, 0.2]), "fields": np.array([0.0, 1.0])},
          "rep": [{"foot_r": 0.5 + 5e-17, "lam": 2.0}, {"foot_r": 0.25, "lam": 3.0}]}
    C.ws_same(py, ref, "ok", rounding=("sb.wfe", "rep.foot_r"))                        # the named fields may differ
    with pytest.raises(AssertionError):
        C.ws_same(py, ref, "bare", rounding=())                                        # not named: exact
    bad = copy.deepcopy(py)
    bad["sb"]["fields"] = np.array([0.0, 1.0 + 1e-15])
    with pytest.raises(AssertionError):
        C.ws_same(bad, ref, "other field", rounding=("sb.wfe", "rep.foot_r"))          # another field of sb
    bad = copy.deepcopy(py)
    bad["rep"][1]["lam"] = 3.0 + 1e-15
    with pytest.raises(AssertionError):
        C.ws_same(bad, ref, "other field of an array", rounding=("sb.wfe", "rep.foot_r"))
    bad = copy.deepcopy(py)
    bad["rep"][1]["foot_r"] = 0.25 + 1e-9                                              # named, but too far
    with pytest.raises(AssertionError):
        C.ws_same(bad, ref, "too far", rounding=("sb.wfe", "rep.foot_r"))
    C.ws_same(py, ref, "whole", rounding=("sb", "rep"))                                # a bare name: the whole variable


def test_dotted_paths_for_solved_names(strict_off):
    ref = _S(sb=_S(wfe=np.array([0.1, 0.2]), fields=np.array([0.0, 1.0])))
    py = {"sb": {"wfe": np.array([0.11, 0.21]), "fields": np.array([0.0, 1.0])}}
    C.ws_same(py, ref, "ok", solved=("sb.wfe",))
    with pytest.raises(AssertionError):
        C.ws_same(py, ref, "bare", near=("sb.wfe",))
    py["sb"]["fields"] = np.array([0.0, 1.05])
    with pytest.raises(AssertionError):
        C.ws_same(py, ref, "other field", solved=("sb.wfe",))


def test_text_same_not_strict(strict_off):
    a = ["[1] built: RMS WFE = 1.0000 waves", "[2] x  3.0"]
    C.text_same(list(a), list(a), "equal")
    C.text_same([a[0].replace("1.0000", "1.0001"), a[1]], a, "inside 2e-4")
    with pytest.raises(AssertionError):
        C.text_same([a[0].replace("1.0000", "1.0010"), a[1]], a, "outside")
    C.text_same([a[0].replace("1.0000", "1.0010"), a[1]], a, "own rtol", rtol=2e-3)
    with pytest.raises(AssertionError):
        C.text_same([a[0].replace("waves", "wafers"), a[1]], a, "word")
    with pytest.raises(AssertionError):
        C.text_same(a[:1], a, "length")
    # the part from a line matching solved_from: loose rule, RTOL_SOLVE_LOOSE of the scale plus 0.02
    ref = a + ["[4] balanced: 2.0000 waves", "    w  0.0100 0.0200"]
    py = a + ["[4] balanced: 2.5000 waves", "    w  0.0300 0.0000"]                   # 0.5 < 0.3*2+0.02, 0.02 < 0.02+...
    py2 = list(py)
    C.text_same(py, ref, "loose", solved_from=r"^\[4\]")
    with pytest.raises(AssertionError):
        C.text_same(py, ref, "no solved_from")                                       # the same lines, the strict rule
    with pytest.raises(AssertionError):
        C.text_same(a + ["[4] balanced: 3.0000 waves", ref[-1]], ref, "outside loose", solved_from=r"^\[4\]")
    with pytest.raises(AssertionError):
        C.text_same(a + [ref[2].replace("balanced", "balancd"), ref[3]], ref, "word in solved", solved_from=r"^\[4\]")
    with pytest.raises(AssertionError):                                              # before the solved part: not loose
        C.text_same([a[0].replace("1.0000", "1.0300"), a[1]] + ref[2:], ref, "before", solved_from=r"^\[4\]")
    with pytest.raises(AssertionError):
        C.text_same(py2, ref, "no match", solved_from=r"^\[9\]")


def test_ws_same_not_strict(strict_off):
    ref = _S(x=2.0, v=np.array([1.0, 2.0]), name="abc", w=np.array([0.5, 1.0]))
    py = {"x": 2.0, "v": np.array([1.0, 2.0]), "name": "abc", "w": np.array([0.5, 1.0])}
    C.ws_same(copy.deepcopy(py), ref, "equal", solved=("w",))
    p = copy.deepcopy(py); p["x"] = 2.0 + 1e-12; p["w"] = np.array([0.55, 1.1])
    C.ws_same(p, ref, "inside", solved=("w",))                                       # 1e-12 < 1e-11; 10 % of a solve
    p = copy.deepcopy(py); p["x"] = 2.0 + 1e-6
    with pytest.raises(AssertionError):
        C.ws_same(p, ref, "outside")
    p = copy.deepcopy(py); p["w"] = np.array([5.0, 10.0])
    with pytest.raises(AssertionError):
        C.ws_same(p, ref, "outside solved", solved=("w",))
    p = copy.deepcopy(py); p["name"] = "abd"
    with pytest.raises(AssertionError):
        C.ws_same(p, ref, "word", solved=("w",))
    p = copy.deepcopy(py); del p["v"]
    with pytest.raises(AssertionError):
        C.ws_same(p, ref, "missing")


def test_deck_same_not_strict(strict_off, tmp_path):
    txt = "iElt= 1\nKrElt= -4.000000000000000e+00\nKcElt= -1.018940553161437e+00\nend\n"
    ref, got = tmp_path / "ref.in", tmp_path / "got.in"
    ref.write_text(txt)
    got.write_text(txt)
    C.deck_same(str(got), str(ref), "equal")
    got.write_text(txt.replace("-1.018940553161437", "-1.018940553161438"))
    C.deck_same(str(got), str(ref), "solved elt, a last digit", solved_elts={1})
    got.write_text(txt.replace("-1.018940553161437", "-1.200000000000000"))
    C.deck_same(str(got), str(ref), "solved elt, inside the loose bound", solved_elts={1})
    with pytest.raises(AssertionError):
        C.deck_same(str(got), str(ref), "not a solved elt")
    got.write_text(txt.replace("-4.000000000000000e+00", "-8.000000000000000e+00"))
    with pytest.raises(AssertionError):
        C.deck_same(str(got), str(ref), "outside the bound", solved_elts={1})
    got.write_text(txt.replace("KcElt=", "KdElt="))
    with pytest.raises(AssertionError):
        C.deck_same(str(got), str(ref), "word", solved_elts={1})


class _Stub:
    """A stand-in for a MATLAB struct array of one element's single struct, an empty struct, ... (scipy's mat_struct)."""


def test_struct_array_of_one_element_meets_a_single_struct():
    ref = _S(rep=_S(n="M1", r=0.5))                                                  # squeeze_me: one element = a struct
    C.ws_same({"rep": [{"n": "M1", "r": 0.5}]}, ref, "one")
    C.ws_same({"rep": {"n": "M1", "r": 0.5}}, ref, "dict")
    with pytest.raises(AssertionError):
        C.ws_same({"rep": [{"n": "M1", "r": 0.6}]}, ref, "value")
    with pytest.raises(AssertionError):
        C.ws_same({"rep": [{"n": "M1", "r": 0.5}, {"n": "M2", "r": 0.5}]}, ref, "two elements")
    with pytest.raises(AssertionError):
        C.ws_same({"rep": [{"n": "M1"}]}, ref, "missing field")


def test_matlabs_empty_struct():
    ref = _S(e=_S(xx_empty_struct=np.array([0, 0, 2])))
    for empty in ([], {}, None, (), np.zeros(0)):
        C.ws_same({"e": empty}, ref, "empty %r" % (empty,))
    for full in ([{"a": 1}], {"a": 1}, 3.0, "text", np.ones(2)):
        with pytest.raises(AssertionError):
            C.ws_same({"e": full}, ref, "not empty %r" % (full,))
    C.ws_same({"s": {"inner": []}}, _S(s=_S(inner=_S(xx_empty_struct=np.array([1, 0, 0])))), "nested")


def test_here_is_replaced_in_pythons_texts():
    ref = _S(msg="saved <HERE>/a.in", more=np.array(["x <HERE>/y", "z"], dtype=object))
    py = {"msg": "saved /tmp/out/a.in", "more": ["x /tmp/out/y", "z"]}
    C.ws_same(py, ref, "here", here="/tmp/out")
    with pytest.raises(AssertionError):
        C.ws_same(py, ref, "no here")                                                # not asked: the texts differ
    with pytest.raises(AssertionError):
        C.ws_same({"msg": "saved /tmp/other/a.in", "more": py["more"]}, ref, "other folder", here="/tmp/out")


def test_extra_names_of_python_are_flagged():
    ref = _S(x=1.5)
    with pytest.raises(AssertionError) as e:
        C.ws_same({"x": 1.5, "y": 2.0}, ref, "extra")
    assert "'y'" in str(e.value)
    C.ws_same({"x": 1.5, "y": 2.0}, ref, "listed", extra=("y",))
    C.ws_same({"x": 1.5, "y": 2.0}, ref, "listed", extra=["y"])


def test_logical_meets_bool_and_nothing_else():
    # the record is read with MATLAB's own classes: a logical is a bool, a double a float
    ref = _S(flag=np.True_, flags=np.array([True, False, True]), num=0.5, nums=np.array([0.5, 1.5]),
             whole=4.0, wholes=np.array([1.0, 2.0, 3.0]))
    ok = {"flag": True, "flags": np.array([True, False, True]), "num": 0.5, "nums": np.array([0.5, 1.5]),
          "whole": 4, "wholes": np.array([1.0, 2.0, 3.0])}
    C.ws_same(ok, ref, "ok")
    for k, v in (("flag", False), ("flags", np.array([True, True, True])),         # a bool of another value
                 ("flag", 1.0), ("flags", np.array([1.0, 0.0, 1.0])),               # a number for a logical
                 ("num", True), ("nums", np.array([True, True])),                   # a bool for a double
                 ("whole", True), ("wholes", np.array([True, True, True]))):
        bad = dict(ok); bad[k] = v
        with pytest.raises(AssertionError):
            C.ws_same(bad, ref, "bad " + k)


def test_the_record_keeps_matlabs_classes():
    ref = C.load_ws("rc_onaxis")
    assert ref.ir.dtype == np.bool_ and ref.ib.dtype == np.bool_                 # `ir`, `ib`: logical in MATLAB
    assert isinstance(ref.BALANCE_FIELD, (bool, np.bool_))                       # a logical scalar
    assert isinstance(ref.FOV_ARCMIN, float) and ref.FOV_ARCMIN == 4.0           # a whole-valued double is a float
    assert ref.fld.dtype == np.float64


def _write_record(tmp_path, monkeypatch, err):
    d = tmp_path / "rec"
    d.mkdir(exist_ok=True)
    import scipy.io
    scipy.io.savemat(str(d / "fake_ws.mat"), {"REF": {"ws": {"a": 1.0}, "err": err, "seconds": 3.5}})
    monkeypatch.setattr(C, "ref_dir", lambda script: str(d))


def test_load_ws_raises_on_a_recorded_error(tmp_path, monkeypatch):
    _write_record(tmp_path, monkeypatch, "Unrecognized function or variable 'foo'.")
    with pytest.raises(RuntimeError) as e:
        C.load_ws("fake")
    assert "Unrecognized function" in str(e.value)
    with pytest.raises(RuntimeError):
        C.ref_seconds("fake")
    _write_record(tmp_path, monkeypatch, "")
    assert C.load_ws("fake").a == 1.0
    assert C.ref_seconds("fake") == 3.5


def test_ref_seconds_reads_the_record():
    s = C.ref_seconds("rc_onaxis")
    assert isinstance(s, float) and 1.0 < s < 3600.0


def test_child_pins_the_package_under_test(tmp_path, monkeypatch):
    # the child runs `python -c`, so the working folder is first on its path: a decoy package `pymacos` there
    # (no `telescope` in it) must not be the one the template imports
    work = tmp_path / "work"
    (work / "pymacos").mkdir(parents=True)
    (work / "pymacos" / "__init__.py").write_text("")
    script = tmp_path / "which.py"
    script.write_text("import pymacos.design.telescope as T\n"
                      "def main(out_dir, *, figures=True):\n"
                      "    return {'where': T.__file__}\n")
    monkeypatch.chdir(work)
    _t, ws, _s, _w = C.run_template(str(script), str(tmp_path / "o"), False)
    assert os.path.abspath(ws["where"]).startswith(os.path.dirname(os.path.dirname(HERE_PKG)))


HERE_PKG = os.path.abspath(specio.__file__)         # .../pymacos/design/telescope/specio.py


# --- the runner: keyword arguments for main, and the library's warnings (whole messages) -------------------------------
def test_run_template_passes_keywords_and_returns_whole_warnings(tmp_path):
    script = tmp_path / "kw.py"
    script.write_text("import warnings\n"
                      "from pymacos.design.errors import DesignWarning\n"
                      "def main(out_dir, *, figures=True, **kw):\n"
                      "    warnings.warn(DesignWarning('macos:x', 'first line\\nsecond line'))\n"
                      "    warnings.warn('not a library warning')\n"
                      "    return {'kw': kw, 'figures': figures}\n")
    out = str(tmp_path / "o")
    _t, ws, _s, warns = C.run_template(str(script), out, False, A=[1, 2], B=None, C="x")
    assert ws["kw"] == {"A": [1, 2], "B": None, "C": "x"} and ws["figures"] is False
    assert warns == ["first line\nsecond line"]                  # the whole message, only the library's class
    # a different keyword is a different run
    _t, ws2, _s, _w = C.run_template(str(script), out, False, A=[3])
    assert ws2["kw"] == {"A": [3]}


def test_warnings_same_compares_the_whole_message():
    ref = "[Warning: first line\nsecond line]\n"
    C.warnings_same(["first line\nsecond line"], ref, "same")
    C.warnings_same(["first   line second line"], ref, "blanks and breaks do not count")
    with pytest.raises(AssertionError):
        C.warnings_same(["first line"], ref, "only the first line")            # the old rule accepted this
    with pytest.raises(AssertionError):
        C.warnings_same(["first line\nsecond lines"], ref, "a changed word")
    with pytest.raises(AssertionError):
        C.warnings_same([], ref, "a missing warning")


# --- after align_focal_plane (RTOL_AFTER_ALIGN, ATOL_AFTER_ALIGN) ------------------------------------------------------
def test_after_align_constants_are_the_rulings():
    # one home (tests/align_bounds.py), two sets of values: the machine whose engine gives MATLAB's rays, and any other
    import align_bounds
    assert C.RTOL_AFTER_ALIGN is align_bounds.RTOL_AFTER_ALIGN and C.ATOL_AFTER_ALIGN is align_bounds.ATOL_AFTER_ALIGN
    assert (C.RTOL_AFTER_ALIGN, C.ATOL_AFTER_ALIGN) == ((5e-9, 2e-13) if align_bounds.STRICT else (1e-7, 1e-9))
    assert align_bounds.atol_after_align("x ws.dr.pv_raw") == align_bounds.ATOL_AFTER_ALIGN_PV_WAVES
    assert align_bounds.atol_after_align("x ws.rpt.wfe_pv_tilt") == align_bounds.ATOL_AFTER_ALIGN_PV_WAVES
    assert align_bounds.atol_after_align("x ws.dmap.rms_astig") == align_bounds.ATOL_AFTER_ALIGN_WFE_WAVES
    assert align_bounds.atol_after_align("x ws.scan.wfe") == align_bounds.ATOL_AFTER_ALIGN_WFE_WAVES
    assert align_bounds.atol_after_align("x ws.fa.tilt_deg") == align_bounds.ATOL_AFTER_ALIGN_TILT_DEG
    for metres in ("x ws.fa.fit_rms_m", "x ws.sv.rmsWFE", "x ws.rep[3].clearance", "x ws.real.wfe_m", "x ws.rv.opl"):
        assert align_bounds.atol_after_align(metres) == align_bounds.ATOL_AFTER_ALIGN, metres


@pytest.mark.parametrize("strict", [True, False])
def test_ws_same_after_align_holds_on_every_machine_and_stays_exact_elsewhere(monkeypatch, strict):
    monkeypatch.setattr(d5_cases, "strict", lambda: strict)
    ref = _S(f=np.array([170.708133729101, 0.001]), g=np.array([170.708133729101, 0.001]))
    R, A = C.RTOL_AFTER_ALIGN, C.ATOL_AFTER_ALIGN
    # inside: half the relative bound on the large value, half the absolute bound on the small one
    py_f = np.array([170.708133729101 * (1 + 0.5 * R), 0.001 + 0.5 * A])
    C.ws_same({"f": py_f, "g": ref.g.copy()}, ref, "ok", after_align=("f",))
    # outside: three times the relative bound on the large value, three times the absolute bound on the small one
    for bad in (np.array([170.708133729101 * (1 + 3 * R), 0.001]), np.array([170.708133729101, 0.001 + 3 * A + 3e-3 * R])):
        with pytest.raises(AssertionError) as e:
            C.ws_same({"f": bad, "g": ref.g.copy()}, ref, "bad", after_align=("f",))
        assert "after-alignment" in str(e.value) and "bad.f" in str(e.value)
    # a name NOT listed stays exact: the same small difference fails on g
    with pytest.raises(AssertionError):
        C.ws_same({"f": ref.f.copy(), "g": py_f}, ref, "exact", after_align=("f",))
    # NaN and shape still fail
    with pytest.raises(AssertionError):
        C.ws_same({"f": np.array([np.nan, 0.001]), "g": ref.g.copy()}, ref, "nan", after_align=("f",))
    with pytest.raises(AssertionError):
        C.ws_same({"f": np.ones(3), "g": ref.g.copy()}, ref, "shape", after_align=("f",))


def test_ws_same_after_align_names_a_field_by_a_dotted_path():
    ref = _S(r=_S(a=np.array([1.0, 2.0]), b=np.array([1.0, 2.0])))
    py = {"r": {"a": np.array([1.0, 2.0 + 1e-10]), "b": np.array([1.0, 2.0])}}
    C.ws_same(py, ref, "ok", after_align=("r.a",))
    py["r"]["b"] = np.array([1.0, 2.0 + 1e-10])
    with pytest.raises(AssertionError):
        C.ws_same(py, ref, "b is not listed", after_align=("r.a",))


def test_align_report_names_the_largest_relative_difference():
    C.ALIGN_SEEN.clear()
    C.ALIGN_PENDING.clear()
    ref = _S(f=np.array([100.0, 2.0]))
    C.ws_same({"f": np.array([100.0 * (1 + 0.4 * C.RTOL_AFTER_ALIGN), 2.0])}, ref, "rep", after_align=("f",))
    txt = C.align_report()
    assert "rep.f" in txt and ("%.3g" % (0.4 * C.RTOL_AFTER_ALIGN)) in txt, txt


def test_text_same_after_align_accepts_a_number_inside_and_rejects_outside():
    ref = ["focal length 170.708133729 m", "tilt -0.000 deg", "  words only"]
    C.text_same_after_align(list(ref), ref, "same")
    # inside: half the relative bound on 170.7; -0.000 against 0.000 is one number
    inside = "focal length %.9f m" % (170.708133729 * (1 + 0.5 * C.RTOL_AFTER_ALIGN))
    assert inside != ref[0] and len(inside) == len(ref[0])
    C.text_same_after_align([inside, "tilt  0.000 deg", "  words only"], ref, "inside")
    C.text_same_after_align(["x Vpt=[ -0.000  -5.766", "  words only"], ["x Vpt=[  0.000  -5.766", "  words only"], "blanks")
    for what, bad in (("a number 6.5e-6 relative", ["focal length 170.70900 m", ref[1], ref[2]]),
                      ("a small number, 1e-3 absolute", [ref[0], "tilt -0.001 deg", ref[2]]),
                      ("a word", [ref[0], "tilt -0.000 degrees", ref[2]]),
                      ("a missing line", ref[:2])):
        with pytest.raises(AssertionError):
            C.text_same_after_align(bad, ref, what)


def test_align_spec_paths_cover_the_detector_and_what_follows():
    spec = {"elt": [{"name": "M1", "kind": "Reflector", "Vpt": [0.0, 0.0, 0.0]},
                    {"name": "FP", "kind": "FocalPlane", "Vpt": [0.0, 1.0, 2.0], "psi": [0.0, 0.0, 1.0]},
                    {"name": "XP", "kind": "Return", "Vpt": [0.0, 0.0, 3.0], "label": "x"}],
            "pupil": {"ep_vpt": [0.0, 0.0, 3.0]}}
    paths = [p for p, a in C.align_spec_paths(spec)]
    assert all(a == C.ATOL_AFTER_ALIGN for _p, a in C.align_spec_paths(spec))
    assert ("elt", 1, "Vpt") in paths and ("elt", 1, "psi") in paths and ("elt", 2, "Vpt") in paths
    assert ("pupil", "ep_vpt") in paths and ("elt", 0, "Vpt") not in paths and ("elt", 2, "label") not in paths


# --- the pictures (T4) -------------------------------------------------------------------------------------------
def test_figures_exist_names_a_missing_or_empty_picture(tmp_path):
    # rc_onaxis' record holds two pictures
    for f in ("rc_onaxis_wfe.png", "rc_onaxis_layout.png"):
        (tmp_path / f).write_bytes(b"\x89PNG")
    assert C.figures_exist("rc_onaxis", str(tmp_path)) == ["rc_onaxis_layout.png", "rc_onaxis_wfe.png"]
    (tmp_path / "rc_onaxis_layout.png").write_bytes(b"")
    with pytest.raises(AssertionError) as e:
        C.figures_exist("rc_onaxis", str(tmp_path))
    assert "rc_onaxis_layout.png" in str(e.value)
    os.remove(tmp_path / "rc_onaxis_layout.png")
    with pytest.raises(AssertionError):
        C.figures_exist("rc_onaxis", str(tmp_path))
    with pytest.raises(AssertionError):
        C.figures_exist("example_telescope_design", str(tmp_path))            # a record with no picture is not asked


# --- the geometry file (R9, T8) -------------------------------------------------------------------------------------
def test_geometry_file_equals_and_the_mat_is_read_with_matlabs_classes(tmp_path):
    from pymacos.design.geometry import write_geometry
    ref = C.geometry_mat_as_ws("tma_unobscured_search", "tma_unobscured_geometry.mat")
    tele = ref.chosen.info.telecentric
    assert tele is False or tele is np.False_ or tele == 0 and isinstance(tele, (bool, np.bool_)), repr(tele)
    chosen = {"a": np.array([1.0, np.nan, np.inf]), "b": True, "c": "text", "d": 2.0, "e": {"f": np.array([3.0, 4.0])}}
    hist = [{"x": 1.0}, {"x": np.array([1.0, 2.0])}]
    path = str(tmp_path / "g.json")
    write_geometry(path, chosen, hist)
    C.geometry_file_equals(path, chosen, hist)
    for bad in (dict(chosen, d=2.0000000001), dict(chosen, b=False), dict(chosen, c="texx"),
                dict(chosen, a=np.array([1.0, 0.0, np.inf]))):
        with pytest.raises(AssertionError):
            C.geometry_file_equals(path, bad, hist)
    with pytest.raises(AssertionError):
        C.geometry_file_equals(path, chosen, hist[:1])


def test_deck_same_after_align_compares_mirrors_exactly_and_the_detector_at_the_bound(tmp_path):
    base = "iElt=  1\n  KcElt=  -1.0000000000000000E+00\niElt=  2\n  ApVec=  2.0448853386554864E-02  3.0E-02\n"
    ref = tmp_path / "ref.in"
    ref.write_text(base)

    def run(text, name):
        p = tmp_path / name
        p.write_text(text)
        C.deck_same_after_align(str(p), str(ref), name, {2})
    run(base, "same.in")
    run(base.replace("2.0448853386554864E-02", "2.0448853388545525E-02"), "detector_inside.in")     # 2e-12 on 2e-2
    with pytest.raises(AssertionError):                                   # a mirror row that differs in the last digit
        run(base.replace("-1.0000000000000000E+00", "-1.0000000000000002E+00"), "mirror.in")
    with pytest.raises(AssertionError):                                   # a detector row outside the bound
        run(base.replace("3.0E-02", "3.1E-02"), "detector_outside.in")
    with pytest.raises(AssertionError):
        run(base.replace("ApVec", "BpVec"), "word.in")


# --- round 2: T4 (types in _same_value), T7 (layout), T9 (exact inside an after_align variable), T10, T11 -------------
@pytest.mark.parametrize("a,b", [
    (1.0, True), (True, 1.0), ("1", 1.0), (1.0, "1"), (np.array([1.0, 2.0]), np.array([True, True])),
    (np.array([True, False]), np.array([1.0, 0.0])), (np.arange(6.0), np.arange(6.0).reshape(2, 3)),
    (np.arange(6.0).reshape(2, 3), np.arange(6.0)), (np.array([1.0, 2.0]), np.array([[1.0, 2.0]])),
    ("", np.zeros(0)), (np.zeros(0), ""), ({"a": 1.0}, 1.0), (1.0, {"a": 1.0})])
def test_same_value_sees_a_difference_of_type(a, b):
    with pytest.raises(AssertionError):
        C._same_value(a, b, "t")


def test_same_value_accepts_equal_values_and_matlabs_one_element_vector():
    C._same_value(1.0, 1.0, "t")
    C._same_value(np.arange(6.0).reshape(2, 3), np.arange(6.0).reshape(2, 3), "t")
    C._same_value(np.array([True, False]), np.array([True, False]), "t")
    C._same_value("", "", "t")
    C._same_value(3.0, np.array([3.0]), "t")              # MATLAB cannot tell a one-element vector from a scalar
    C._same_value({"a": 1.0}, [{"a": 1.0}], "t")          # nor a struct array of one from a struct


@pytest.mark.parametrize("py,ok", [
    ("x Vpt=[  0.000  -5.766", True),                       # equal
    ("x Vpt=[ -0.000  -5.766", True),                       # the sign takes the blank
    ("x Vpt=[ -0.000000  -5.766", False),                  # not the same columns / length
    ("x Vpt=[   0.000  -5.766", False),                    # a wider field: the line is longer
    ("x Vpt=[0.000   -5.766", False),                      # the number moved a column: same length, other columns
    ("x Vpt=[  0.000 -5.766", False),                      # the second number moved
    ("x Vpt=[  0.000  -5.767", True)])                     # a number differing within the bound? (1e-3: see below)
def test_text_same_after_align_layout(py, ok):
    ref = ["x Vpt=[  0.000  -5.766"]
    if py.endswith("-5.767"):                              # a number outside the bound is an error whatever the layout
        with pytest.raises(AssertionError):
            C.text_same_after_align([py], ref, "layout")
        return
    if ok:
        C.text_same_after_align([py], ref, "layout")
    else:
        with pytest.raises(AssertionError) as e:
            C.text_same_after_align([py], ref, "layout")
        assert "outside the numbers or the columns" in str(e.value)


def test_text_same_after_align_blank_exception_is_only_signed_zero():
    ref = ["a  0.0  b"]
    C.text_same_after_align(["a -0.0  b"], ref, "any count of zeros")
    with pytest.raises(AssertionError):                    # -0.1 takes the blank of a 0.0: a number, not a signed zero
        C.text_same_after_align(["a -0.1  b"], ref, "a real number")
    with pytest.raises(AssertionError):                    # the blank is not a blank
        C.text_same_after_align(["ax-0.0  b"], ref, "no blank to take")
    with pytest.raises(AssertionError):                    # a word moved by a blank
        C.text_same_after_align(["a  0.0   b"], ref, "a longer line")


def test_ws_same_exact_keeps_a_field_exact_inside_an_after_align_variable():
    ref = _S(r=_S(f=np.array([1.0, 2.0]), grid=np.array([1.0, 2.0])))
    py = {"r": {"f": np.array([1.0, 2.0 + 1e-10]), "grid": np.array([1.0, 2.0])}}
    C.ws_same(py, ref, "plain", after_align=("r",))                              # inside the bound
    C.ws_same(py, ref, "exact elsewhere", after_align=("r",), exact=("r.grid",))
    py["r"]["grid"] = np.array([1.0, 2.0 + 1e-10])                              # the same small difference on the grid
    C.ws_same(py, ref, "plain again", after_align=("r",))                       # passes without `exact`
    with pytest.raises(AssertionError) as e:
        C.ws_same(py, ref, "grid exact", after_align=("r",), exact=("r.grid",))
    assert "grid exact.r.grid" in str(e.value) and "r.f" not in str(e.value).replace("grid exact.r.grid", "")


def test_ws_same_lists_every_differing_leaf_of_a_variable():
    ref = _S(rows=np.array([_S(n="a", v=1.0), _S(n="b", v=2.0), _S(n="c", v=3.0)], dtype=object),
             st=_S(p=1.0, q=2.0))
    py = {"rows": [{"n": "a", "v": 1.5}, {"n": "b", "v": 2.0}, {"n": "c", "v": 3.5}], "st": {"p": 9.0, "q": 8.0}}
    with pytest.raises(AssertionError) as e:
        C.ws_same(py, ref, "all")
    msg = str(e.value)
    assert "all.rows[0].v" in msg and "all.rows[2].v" in msg and "all.rows[1]" not in msg
    assert "all.st.p" in msg and "all.st.q" in msg
    assert "1.5" in msg and "3.5" in msg and "9.0" in msg and "8.0" in msg
    assert msg.startswith("4 difference(s)")


def test_align_report_is_of_the_calling_test_and_the_relative_figure_ignores_tiny_numbers():
    C.ALIGN_SEEN.clear()
    C.ALIGN_PENDING.clear()
    R, A = C.RTOL_AFTER_ALIGN, C.ATOL_AFTER_ALIGN
    fig = "%.3g" % (0.4 * R)
    ref = _S(f=np.array([100.0, 2.0]), z=np.array([0.0, 0.0]))
    C.ws_same({"f": np.array([100.0 * (1 + 0.4 * R), 2.0]), "z": np.array([0.0, 0.5 * A])}, ref, "tst one",
              after_align=("f", "z"))
    first = C.align_report("tst")
    # z's second component is half the absolute bound off zero: a relative difference of 1, not told; f's is
    assert "tst one.f" in first and fig in first, first
    assert "relative difference 1 " not in first and ("relative difference " + fig) in first, first
    C.ws_same({"f": np.array([100.0, 2.0 * (1 + 0.1 * R)]), "z": np.array([0.0, 0.0])}, ref, "tst two",
              after_align=("f", "z"))
    second = C.align_report("tst")
    assert "tst two.f" in second and "tst one" not in second and fig not in second, second          # not the first's figure
    assert "nothing compared" in C.align_report("tst")                                              # consumed


def test_align_report_gives_the_largest_absolute_one_with_its_label():
    C.ALIGN_SEEN.clear()
    C.ALIGN_PENDING.clear()
    ref = _S(a=np.array([1.0]), b=np.array([50.0]))
    C.ws_same({"a": np.array([1.0 + 3e-10]), "b": np.array([50.0 + 4e-8])}, ref, "tst 3", after_align=("a", "b"))
    t = C.align_report("tst")
    assert "largest absolute 4e-08 (tst 3.b)" in t, t


def test_ws_same_exact_with_an_index_names_one_row_of_a_struct_array():
    ref = _S(rep=np.array([_S(n="M1", f=1.0), _S(n="FP", f=2.0)], dtype=object))
    py = {"rep": [{"n": "M1", "f": 1.0}, {"n": "FP", "f": 2.0 + 1e-10}]}
    C.ws_same(py, ref, "plain", after_align=("rep",))                                  # the detector row inside the bound
    C.ws_same(py, ref, "row 0 exact", after_align=("rep",), exact=("rep[0].f", "rep.n"))   # row 1 still at the bound
    py["rep"][0]["f"] = 1.0 + 1e-10                                                     # a mirror row off by 1e-10
    C.ws_same(py, ref, "plain", after_align=("rep",))                                  # inside the bound without `exact`
    with pytest.raises(AssertionError) as e:
        C.ws_same(py, ref, "row 0 exact", after_align=("rep",), exact=("rep[0].f",))
    assert "row 0 exact.rep[0].f" in str(e.value) and "rep[1]" not in str(e.value)
    py["rep"][0]["f"] = 1.0
    py["rep"][1]["n"] = "FQ"                                                            # a name is a name
    with pytest.raises(AssertionError):
        C.ws_same(py, ref, "name", after_align=("rep",), exact=("rep[0].f",))


# --- the `ROUNDING` lists of the nineteen tests (T8): every name is in MATLAB's record, and of the allowed kinds ------------
_TEST_MODULES = [(m[:-3], m[len("test_d5t_"):-3]) for m in sorted(os.listdir(os.path.dirname(os.path.abspath(__file__))))
                 if m.startswith("test_d5t_") and m.endswith(".py")
                 and m not in ("test_d5t_common.py", "test_d5t_geometry.py", "test_d5t_rules.py")]
_ALLOWED_LEAVES = set(C.FIT_FIELDS) | set(C.PUPIL_FIT_FIELDS) | set(C.AOI_ANGLE_FIELDS) | set(C.SOLVE_ROUNDING_FIELDS) | {
    "wfe", "wfe_axial", "linear_astig_m", "spread", "aoi_spread"}
_ALLOWED_WHOLE = {"wfe0", "wfe_oa", "wfe_ax", "wfe_c", "wfe_off", "wfe_f", "w_rc", "w_bal", "w_conic", "w_free", "wfe", "la",
                  "rW", "wt", "spr"}


def _resolve(ws, dotted):
    v = ws
    for part in dotted.split("."):
        if isinstance(v, np.ndarray) and v.dtype == object:
            v = v.reshape(-1)[0]
        assert hasattr(v, "_fieldnames") and part in v._fieldnames, "%s: no field %r" % (dotted, part)
        v = getattr(v, part)
    return v


@pytest.mark.parametrize("module,script", _TEST_MODULES, ids=[s for _m, s in _TEST_MODULES])
def test_every_rounding_name_is_in_matlabs_record_and_of_an_allowed_kind(module, script):
    import importlib
    rounding = getattr(importlib.import_module(module), "ROUNDING", None)
    if rounding is None:                                    # the two walk-throughs hold nothing to rounding
        assert script in ("example_telescope_align", "example_telescope_design"), "%s has no ROUNDING list" % module
        return
    record = {"example_tma_widefield": "example_tma_widefield"}.get(script, script)
    ref = C.load_ws(record)
    for name in rounding:
        _resolve(ref, name)                                # a dead name (no such field in the record) fails here
        leaf = name.split(".")[-1]
        assert (leaf in _ALLOWED_LEAVES) if "." in name else (name in _ALLOWED_WHOLE), \
            "%s: %r is not a number a least-squares fit or an arccosine makes" % (module, name)


# --- the second review of round 2 (the lead, 2026-12-27) --------------------------------------------------------------
def test_ws_same_flags_an_exact_entry_that_names_nothing():
    ref = _S(rep=np.array([_S(n="M1", f=1.0), _S(n="FP", f=2.0)], dtype=object), other=np.array([1.0]))
    py = {"rep": [{"n": "M1", "f": 1.0}, {"n": "FP", "f": 2.0}], "other": np.array([1.0])}
    C.ws_same(py, ref, "ok", after_align=("rep",), exact=("rep[0].f", "rep.n"))            # a text field is named too
    for stale in ("rep.g", "rep[2].f", "rep[0].g"):
        with pytest.raises(AssertionError) as e:
            C.ws_same(py, ref, "stale", after_align=("rep",), exact=("rep[0].f", stale))
        assert "names no field" in str(e.value) and stale in str(e.value)
    # an entry of a variable that is not compared in this call is not judged
    C.ws_same_subset(py, ref, ("other",), "subset", after_align=("rep", "other"), exact=("rep.g",))


def test_ws_same_align_kind_gives_a_variable_the_bound_its_name_does_not_say():
    import align_bounds
    pv, m = align_bounds.ATOL_AFTER_ALIGN_PV_WAVES, align_bounds.ATOL_AFTER_ALIGN
    assert pv > 100 * m
    d = 0.5 * pv                                               # half the peak-to-valley bound: far over the plain one
    ref = _S(pj=np.array([0.2]), q=np.array([0.2]))
    py = {"pj": np.array([0.2 + d]), "q": np.array([0.2])}
    with pytest.raises(AssertionError):
        C.ws_same(py, ref, "no kind", after_align=("pj",))
    C.ws_same(py, ref, "pv", after_align=("pj",), align_kind={"pj": "pv"})
    py["pj"] = np.array([0.2 + 3 * pv])
    with pytest.raises(AssertionError):
        C.ws_same(py, ref, "pv, outside", after_align=("pj",), align_kind={"pj": "pv"})
    with pytest.raises(AssertionError) as e:                    # a kind for a variable that is not at the bound
        C.ws_same({"pj": np.array([0.2]), "q": np.array([0.2])}, ref, "stray", after_align=("pj",), align_kind={"q": "pv"})
    assert "align_kind" in str(e.value)
    with pytest.raises(KeyError):
        align_bounds.atol_after_align("x", "waves")


def test_seen_or_skip_skips_only_when_nothing_at_all_was_compared():
    from d6_cases import seen_or_skip
    with pytest.raises(pytest.skip.Exception):
        seen_or_skip({}, "a.b")
    assert seen_or_skip({"a.b": (1.0, 2.0)}, "a.b") == (1.0, 2.0)
    with pytest.raises(AssertionError) as e:                    # others were compared and this one never was
        seen_or_skip({"a.c": (0.0, 0.0)}, "a.b")
    assert "never compared" in str(e.value)


# --- the machine spread and the measurement mode (B38b) ------------------------------------------------------------------
# Each test forces the other-machine rule (`strict_off`) and names a template ("demo") that is, or is not, in the table of
# tests/machine_spread.py, so that they hold on every machine; each rule is shown to FAIL where it must.
import machine_spread  # noqa: E402


@pytest.fixture
def spread_on(monkeypatch):
    """The other-machine rule, with the template `demo` at a machine spread of 1e-3."""
    monkeypatch.setattr(d5_cases, "strict", lambda: False)
    monkeypatch.setitem(machine_spread.MACHINE_SPREAD, "demo", 1e-3)
    monkeypatch.setattr(d5_cases, "SPREAD_TEMPLATE", ["demo"])
    monkeypatch.setattr(d5_cases, "SPREAD_SAID", {})                  # what a test said is not the run's


def test_spread_applies_to_a_template_in_the_table_only(strict_off, monkeypatch):
    monkeypatch.setattr(d5_cases, "SPREAD_SAID", {})
    ref = _S(x=np.array([100.0, 3.0]))
    py = {"x": np.array([100.05, 3.0])}
    monkeypatch.setattr(d5_cases, "SPREAD_TEMPLATE", ["other"])           # not in the table: the present rule
    with pytest.raises(AssertionError):
        C.ws_same(py, ref, "present")
    assert d5_cases.SPREAD_SAID["other"] == "present rule"
    monkeypatch.setitem(machine_spread.MACHINE_SPREAD, "other", 1e-3)    # in the table: 1e-3 of the largest (100)
    C.ws_same(py, ref, "spread")
    assert d5_cases.SPREAD_SAID["other"] == "present rule"               # said once: the first rule is kept
    d5_cases.SPREAD_SAID.pop("other")
    C.ws_same(py, ref, "spread")
    assert d5_cases.SPREAD_SAID["other"] == "compared at machine spread 0.001"


def test_spread_a_leaf_off_by_twice_the_spread_fails_and_the_floor_holds(spread_on):
    ref = _S(x=np.array([100.0, 3.0]), tiny=np.array([1e-9, 2e-9]))
    C.ws_same({"x": np.array([100.09, 3.0]), "tiny": np.array([1e-9, 2e-9])}, ref, "inside")        # 0.09 < 0.1
    with pytest.raises(AssertionError) as e:
        C.ws_same({"x": np.array([100.2, 3.0]), "tiny": np.array([1e-9, 2e-9])}, ref, "twice")      # 0.2 > 0.1
    assert "machine spread 0.001" in str(e.value) and "twice.x" in str(e.value)
    # a leaf smaller than FLOOR is compared as if it were FLOOR large: 1e-3 * 1e-3 = 1e-6
    C.ws_same({"x": np.array([100.0, 3.0]), "tiny": np.array([1e-9 + 9e-7, 2e-9])}, ref, "floor in")
    with pytest.raises(AssertionError):
        C.ws_same({"x": np.array([100.0, 3.0]), "tiny": np.array([1e-9 + 2e-6, 2e-9])}, ref, "floor out")


def test_spread_keeps_the_structure_exact(spread_on):
    ref = _S(x=np.array([100.0, 3.0]), y=np.array([1.0, np.nan]), name="abc", st=_S(p=1.0))
    py = {"x": np.array([100.0, 3.0]), "y": np.array([1.0, np.nan]), "name": "abc", "st": {"p": 1.0}}
    C.ws_same(copy.deepcopy(py), ref, "same")
    for what, change in (("a variable is missing", lambda p: p.pop("x")),
                         ("a shape", lambda p: p.update(x=np.array([100.0, 3.0, 4.0]))),
                         ("a NaN place", lambda p: p.update(y=np.array([np.nan, 1.0]))),
                         ("a word", lambda p: p.update(name="abd")),
                         ("a field name", lambda p: p.update(st={"q": 1.0})),
                         ("a class", lambda p: p.update(x=True))):
        p = copy.deepcopy(py)
        change(p)
        with pytest.raises(AssertionError):
            C.ws_same(p, ref, what)


def test_spread_a_wavefront_number_may_not_be_much_worse_but_may_be_better(spread_on, monkeypatch):
    monkeypatch.setitem(machine_spread.MACHINE_SPREAD, "demo", 0.9)       # wide: only the wavefront rule is in question
    ref = _S(wfe=np.array([0.010, 0.020]), other=np.array([0.010, 0.020]))
    ok = {"wfe": np.array([0.014, 0.005]), "other": np.array([0.014, 0.005])}        # worse by < half, and better
    C.ws_same(ok, ref, "within")
    bad = {"wfe": np.array([0.0160, 0.020]), "other": np.array([0.0160, 0.020])}     # 60 % worse
    with pytest.raises(AssertionError) as e:
        C.ws_same(bad, ref, "worse")
    assert "worse than matlab" in str(e.value) and "worse.wfe" in str(e.value)
    C.ws_same({"wfe": ok["wfe"], "other": bad["other"]}, ref, "not a wavefront name")   # the rule is of kind wfe and pv
    C.ws_same({"pj": np.array([0.014, 0.005])}, _S(pj=np.array([0.010, 0.020])), "kind", align_kind={"pj": "pv"},
              after_align=("pj",))
    with pytest.raises(AssertionError):
        C.ws_same({"pj": np.array([0.0160, 0.020])}, _S(pj=np.array([0.010, 0.020])), "kind bad",
                  align_kind={"pj": "pv"}, after_align=("pj",))


def test_spread_path_records_are_not_compared_and_stay_compared_outside_the_table(spread_on, monkeypatch):
    ref = _S(r=_S(n_iter=11.0, stop="floor", conics=np.array([1.0, 2.0])), hist=np.array([_S(a=1.0), _S(a=2.0)], dtype=object))
    py = {"r": {"n_iter": 30.0, "stop": "converged", "conics": np.array([1.0, 2.0])}, "hist": [{"a": 5.0}]}
    C.ws_same(py, ref, "path")                                           # the count, the reason and the history differ
    py["r"]["conics"] = np.array([1.0, 2.5])
    with pytest.raises(AssertionError) as e:                              # a number of the design still counts
        C.ws_same(py, ref, "design")
    assert "design.r.conics" in str(e.value) and "n_iter" not in str(e.value) and "stop" not in str(e.value)
    monkeypatch.setattr(d5_cases, "SPREAD_TEMPLATE", ["not in the table"])
    py["r"]["conics"] = np.array([1.0, 2.0])
    with pytest.raises(AssertionError) as e:
        C.ws_same(py, ref, "present")
    assert "n_iter" in str(e.value)


def test_spread_text_is_compared_with_the_numbers_masked(spread_on):
    a = ["    M1 alone:    2923.0 -> 0.00006 waves (floor, 27 iterations); beam 4.0265 m", "tilt  -0.000  +0.012 deg"]
    b = ["    M1 alone:    2923.0 -> 0.00006 waves (floor, 31 iterations); beam 4.0300 m", "tilt   0.000  +0.013 deg"]
    C.text_same(a, b, "numbers differ")
    for bad in ([b[0].replace("floor", "cap"), b[1]],                  # a word
                [b[0].replace(" -> ", " ->  7 "), b[1]],               # one more number
                [b[0]],                                                # a line less
                [b[0], b[1].replace("deg", "rad")]):
        with pytest.raises(AssertionError):
            C.text_same(a, bad, "text")
    C.text_same_after_align(a, b, "after align")
    with pytest.raises(AssertionError):
        C.text_same_after_align(a, [b[0].replace("floor", "cap"), b[1]], "after align word")
    # a text variable of the workspace is compared the same way, outside the table by the present rule
    C.ws_same({"rpt": {"text": a[0] + "\n" + a[1]}}, _S(rpt=_S(text=b[0] + "\n" + b[1])), "ws text")
    with pytest.raises(AssertionError):
        C.ws_same({"rpt": {"text": a[0] + "\n" + a[1]}}, _S(rpt=_S(text=b[0].replace("beam", "bean") + "\n" + b[1])), "ws word")


def test_spread_warnings_are_not_compared_on_the_other_machine(spread_on, monkeypatch):
    ref_text = "x\n[Warning: one thing] \ny\n"
    C.warnings_same(["something else", "and another"], ref_text, "w")
    monkeypatch.setattr(d5_cases, "SPREAD_TEMPLATE", ["not in the table"])
    with pytest.raises(AssertionError):
        C.warnings_same(["something else"], ref_text, "w")


def test_spread_spec_and_deck(spread_on, tmp_path):
    ref = {"elt": [{"name": "M1", "Vpt": [0.0, 0.0, 10.0], "Kc": -1.0}], "n": 3}
    py = {"elt": [{"name": "M1", "Vpt": [0.0, 0.0, 10.0 + 1e-3], "Kc": -1.0 - 5e-4}], "n": 3}
    with pytest.raises(AssertionError):                                   # the present rule fails (1e-11) ...
        d5_cases._spec_equal_solved(py, ref, [], [], "spec")
    d5_cases.spec_equal_solved(py, ref, [], [], "spec")                   # ... the spread (1e-3 of 10) passes
    for bad in ({"elt": [{"name": "M2", "Vpt": py["elt"][0]["Vpt"], "Kc": -1.0}], "n": 3},       # a name
                {"elt": [{"name": "M1", "Vpt": [0.0, 0.0, 10.5], "Kc": -1.0}], "n": 3},          # twice the spread, and more
                {"elt": [{"name": "M1", "Vpt": [0.0, 0.0], "Kc": -1.0}], "n": 3},                # a length
                {"elt": [{"name": "M1", "Vpt": py["elt"][0]["Vpt"], "Kc": -1.0}], "n": 4}):      # an integer
        with pytest.raises(AssertionError):
            d5_cases.spec_equal_solved(bad, ref, [], [], "spec bad")
    deck = "iElt= 1\nKrElt= -4.000000000000000e+00 1.000000000000000e+01\nend\n"
    near = "iElt= 1\nKrElt= -4.000000000000000e+00 1.000100000000000e+01\nend\n"
    far = "iElt= 1\nKrElt= -4.000000000000000e+00 1.200000000000000e+01\nend\n"
    word = "iElt= 1\nKrElt= -4.000000000000000e+00 1.000000000000000e+01 7\nend\n"
    ref_p, py_p = tmp_path / "ref.in", tmp_path / "py.in"
    ref_p.write_text(deck)
    for txt, ok in ((near, True), (far, False), (word, False)):
        py_p.write_text(txt)
        if ok:
            C.deck_same(str(py_p), str(ref_p), "deck")
            C.deck_same_after_align(str(py_p), str(ref_p), "deck after align", {1})
        else:
            with pytest.raises(AssertionError):
                C.deck_same(str(py_p), str(ref_p), "deck")


def test_measure_mode_writes_one_line_per_array_and_does_not_fail_for_a_size(monkeypatch, tmp_path):
    out = tmp_path / "m.csv"
    monkeypatch.setenv("PYDESIGN_MEASURE", str(out))
    monkeypatch.setenv("PYTEST_CURRENT_TEST", "tests/test_d5t_demo.py::test_x[p] (call)")
    monkeypatch.setattr(d5_cases, "strict", lambda: True)               # the strict rule would be exact
    ref = _S(wfe=np.array([0.5, 1.5]), x=np.array([2.0, 3.0]), name="abc")
    C.ws_same({"wfe": np.array([0.5, 1.75]), "x": np.array([2.0, 3.0]), "name": "abc"}, ref, "demo ws")   # no failure
    with pytest.raises(AssertionError):                                  # a differing word still fails; it is written first
        C.ws_same({"wfe": np.array([0.5, 1.75]), "x": np.array([2.0, 3.0]), "name": "abd"}, ref, "demo ws")
    with pytest.raises(AssertionError):                                  # a NaN place in a Diff array of a spec
        d5_cases.spec_equal_solved({"v": np.array([1.0, np.nan])}, {"v": np.array([1.0, 2.0])}, [], [], "demo spec")
    with pytest.raises(AssertionError):                                  # an integer array is not a number's size
        d5_cases.spec_equal_solved({"v": np.array([1, 2])}, {"v": np.array([1, 3])}, [], [], "demo spec")
    import csv
    rows = list(csv.reader(open(out)))
    assert rows[0][:4] == ["group", "test", "label", "kind"]
    by = {r[2]: r for r in rows[1:]}
    r = by["demo ws.wfe"]
    assert r[0] == "demo" and r[1] == "test_x[p]" and r[3] == "wfe" and r[4] == "2" and float(r[5]) == 0.25
    assert float(r[6]) == 1.5 and float(r[7]) == 1.75 and float(r[8]) == 1.5 and float(r[9]) == 0.0
    assert float(by["demo ws.x"][5]) == 0.0
    assert by["demo ws.name"][3] == "text" and by["demo ws.name"][7] == "abd" and by["demo ws.name"][8] == "abc"
    # the session of a measurement run says so and ends with a non-zero status (conftest hooks)
    import design_checks
    assert "MEASUREMENT RUN" in design_checks.MEASURE_NOTE and design_checks.measuring()
    with pytest.raises(AssertionError):                                  # the structure still fails
        C.ws_same({"wfe": np.array([0.5]), "x": np.array([2.0, 3.0]), "name": "abc"}, ref, "demo shape")
    with pytest.raises(AssertionError):
        C.ws_same({"wfe": np.array([np.nan, 1.5]), "x": np.array([2.0, 3.0]), "name": "abc"}, ref, "demo nan")
    with pytest.raises(AssertionError):
        C.ws_same({"x": np.array([2.0, 3.0]), "name": "abc"}, ref, "demo missing")
    # a test of the harness itself writes nothing
    monkeypatch.setenv("PYTEST_CURRENT_TEST", "tests/test_d5t_common.py::test_y (call)")
    n = len(out.read_text().splitlines())
    C.ws_same({"wfe": np.array([0.5, 1.75]), "x": np.array([2.0, 3.0]), "name": "abc"}, ref, "demo harness")
    assert len(out.read_text().splitlines()) == n


def test_spread_masks_a_number_that_is_a_token_of_its_own_only(spread_on):
    def same(a, b):
        C.text_same([a], [b], "t")

    def differs(a, b):
        with pytest.raises(AssertionError):
            C.text_same([a], [b], "t")
    same("tilt 0.588 deg", "tilt 0.589 deg")
    same("a -24.0 1e-06 +12 13 %", "a -23.9 2e-06 +13 14 %")
    same("[4] tilt 0.588 deg", "[4] tilt 0.589 deg")
    differs("M1 R 3.0", "M2 R 3.0")
    differs("[4] tilt 0.588 deg", "[5] tilt 0.589 deg")
    differs("FP2 R 3.0", "FP3 R 3.0")
    differs("5x5 field", "3x3 field")
    differs("3+1 coaxial", "2+1 coaxial")
    differs("at f/8 now", "at f/9 now")


def test_spread_a_workspace_string_stays_exact_except_printed_text_and_path_records(spread_on):
    ref = _S(r=_S(stop="floor", family="RC", text="a 1.5 b"))
    py = {"r": {"stop": "cap", "family": "RC", "text": "a 2.5 b"}}
    C.ws_same(py, ref, "ws")                                    # `stop` is a path record, `text` printed text
    py["r"]["family"] = "TMA"
    with pytest.raises(AssertionError):
        C.ws_same(py, ref, "ws")
    py["r"]["family"] = "RC"
    py["r"]["text"] = "a 2.5 c"
    with pytest.raises(AssertionError):
        C.ws_same(py, ref, "ws")
    ref2 = _S(label=_S(kind="floor"))
    with pytest.raises(AssertionError):                         # a string that is no path record: floor against cap
        C.ws_same({"label": {"kind": "cap"}}, ref2, "ws")
