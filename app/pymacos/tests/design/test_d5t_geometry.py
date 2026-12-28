"""`pymacos.design.geometry`: the one writer and the one reader of the geometry file of the three searches (rule R9).
Tested on MATLAB's own three records (a `.mat` each) and on made-up content with NaN and Inf."""
import math
import os

import numpy as np
import pytest

import d5t_common as C
from pymacos.design.geometry import read_geometry, write_geometry

RECORDS = [("tma_centered_fold_search", "tma_centered_fold_geometry.mat", False),
           ("tma_unobscured_search", "tma_unobscured_geometry.mat", False),
           ("tma_3plus1_aoi_search", "tma_3plus1_geometry.mat", True)]


@pytest.mark.parametrize("script,name,has_hist", RECORDS)
def test_matlabs_mat_is_read_and_survives_the_json_round_trip(tmp_path, script, name, has_hist):
    g = read_geometry(os.path.join(C.ref_dir(script), name))
    assert ("hist" in g) == has_hist and isinstance(g["chosen"], dict)
    # MATLAB's classes: every number is a float (a whole-valued double too), a vector a float array
    for k, v in g["chosen"].items():
        assert isinstance(v, (float, bool, str, dict, np.ndarray)), (k, type(v))
        if isinstance(v, np.ndarray):
            assert v.dtype == np.float64, k
    path = str(tmp_path / "g.json")
    write_geometry(path, g["chosen"], g.get("hist"))
    again = read_geometry(path)
    assert list(again) == list(g)
    C.geometry_file_equals(path, g["chosen"], g.get("hist"))
    if has_hist:
        assert len(again["hist"]) == 5 and all(isinstance(h, dict) for h in again["hist"])


def test_unobscured_chosen_info_keeps_matlabs_logical_and_whole_valued_doubles():
    info = read_geometry(os.path.join(C.ref_dir("tma_unobscured_search"), "tma_unobscured_geometry.mat"))[
        "chosen"]["info"]
    assert info["telecentric"] is False                          # MATLAB's logical: a bool, not 0
    assert type(info["m2"]) is float and type(info["fnum"]) is float and info["stop"] == "M1"


def test_nan_inf_bools_texts_and_integers_round_trip(tmp_path):
    chosen = {"a": np.array([1.0, np.nan, np.inf, -np.inf]), "b": np.bool_(True), "c": "text", "d": 2,
              "e": {"f": np.array([3.0, 4.0]), "g": [{"x": 1.0}, {"x": np.nan}]}, "h": np.float64(0.1)}
    path = str(tmp_path / "g.json")
    write_geometry(path, chosen)
    got = read_geometry(path)
    assert list(got) == ["chosen"]                               # `hist` is optional, as in MATLAB
    c = got["chosen"]
    assert math.isnan(c["a"][1]) and c["a"][2] == math.inf and c["a"][3] == -math.inf and c["a"][0] == 1.0
    assert c["b"] is True and c["c"] == "text" and c["d"] == 2.0 and type(c["d"]) is float and c["h"] == 0.1
    assert c["e"]["f"].dtype == np.float64 and math.isnan(c["e"]["g"][1]["x"])
    # a plain standard-JSON reader can read it (no NaN or Infinity token)
    import json
    with open(path, "r", encoding="utf-8") as fh:
        text = fh.read()
    assert "NaN" in text and json.loads(text)["chosen"]["a"][1] == "NaN"
    assert '"Infinity"' in text and '"-Infinity"' in text


def test_the_three_searches_use_the_same_file_format(tmp_path):
    # the same chosen written by the one writer is what each search's reader gets (no private copy of either)
    chosen = {"pf": 2.0, "R": np.array([10.0, 2.0, 3.0]), "info": {"telecentric": False}}
    p = str(tmp_path / "x.json")
    write_geometry(p, chosen)
    assert read_geometry(p)["chosen"]["info"]["telecentric"] is False
    with pytest.raises(FileNotFoundError):
        read_geometry(str(tmp_path / "none.json"))


# --- one value from either file (the JSON of `write_geometry` and MATLAB's `.mat`, saved here by scipy) -----------
def _same_types(a, b, label="x"):
    """The two values read back are the same in content AND in type, field by field."""
    assert type(a) is type(b), "%s: %s vs %s" % (label, type(a).__name__, type(b).__name__)
    if isinstance(a, dict):
        assert list(a) == list(b), label
        for k in a:
            _same_types(a[k], b[k], label + "." + k)
    elif isinstance(a, list):
        assert len(a) == len(b), label
        for i, (x, y) in enumerate(zip(a, b)):
            _same_types(x, y, "%s[%d]" % (label, i))
    elif isinstance(a, np.ndarray):
        assert a.dtype == b.dtype and a.shape == b.shape, "%s: %s%s vs %s%s" % (label, a.dtype, a.shape, b.dtype, b.shape)
        assert np.array_equal(a, b, equal_nan=True), label
    else:
        assert (a == b) or (a != a and b != b), label


CASES = {
    "matrix2d": np.arange(6.0).reshape(2, 3),
    "one_element_vector": np.array([3.0]),
    "logical_vector": np.array([True, False, True]),
    "one_element_logical_vector": np.array([True]),
    "empty_text": "",
    "struct_array_of_one": [{"a": 1.0, "b": np.array([1.0, 2.0])}],
    "struct_array_of_two": [{"a": 1.0}, {"a": 2.0}],
    "column": np.arange(3.0).reshape(3, 1),
    "row": np.arange(3.0).reshape(1, 3),
    "nested": {"m": np.arange(4.0).reshape(2, 2), "l": np.array([False, True]), "s": ""},
    "empty_vector": np.zeros(0),
}
EXPECT = {"matrix2d": (np.ndarray, (2, 3), np.float64), "one_element_vector": (float, None, None),
          "logical_vector": (np.ndarray, (3,), np.bool_), "one_element_logical_vector": (bool, None, None),
          "empty_text": (str, None, None), "struct_array_of_one": (dict, None, None),
          "struct_array_of_two": (list, None, None), "column": (np.ndarray, (3,), np.float64),
          "row": (np.ndarray, (3,), np.float64), "nested": (dict, None, None),
          "empty_vector": (np.ndarray, (0,), np.float64)}


@pytest.mark.parametrize("case", sorted(CASES))
def test_json_and_mat_read_back_as_one_value(tmp_path, case):
    import scipy.io
    chosen = {case: CASES[case]}
    jp, mp = str(tmp_path / "g.json"), str(tmp_path / "g.mat")
    write_geometry(jp, chosen)
    scipy.io.savemat(mp, {"chosen": chosen})
    a, b = read_geometry(jp)["chosen"][case], read_geometry(mp)["chosen"][case]
    _same_types(a, b, case)
    typ, shape, dt = EXPECT[case]
    assert type(a) is typ, (case, type(a))
    if shape is not None:
        assert a.shape == shape and a.dtype == dt, (case, a.shape, a.dtype)
    # and the template's own value is the same, type for type (MATLAB's squeeze: a 1 x n or n x 1 is a vector)
    C.geometry_file_equals(jp, C.squeeze_like_loadmat(chosen))


def test_hist_is_a_list_even_when_one_struct(tmp_path):
    p = str(tmp_path / "g.json")
    write_geometry(p, {"a": 1.0}, [{"x": 1.0}])
    h = read_geometry(p)["hist"]
    assert isinstance(h, list) and len(h) == 1 and h[0] == {"x": 1.0}


@pytest.mark.parametrize("text", ["NaN", "Infinity", "-Infinity"])
def test_a_text_that_reads_as_a_number_is_refused(tmp_path, text):
    with pytest.raises(ValueError):
        write_geometry(str(tmp_path / "g.json"), {"info": {"name": text}})
    with pytest.raises(ValueError):
        write_geometry(str(tmp_path / "g.json"), {"a": 1.0}, [{"name": text}])
    assert not os.path.exists(str(tmp_path / "g.json"))
    write_geometry(str(tmp_path / "ok.json"), {"name": "NaN of the day"})   # another text is fine
