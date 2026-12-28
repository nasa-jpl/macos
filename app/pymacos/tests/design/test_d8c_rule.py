"""Step D8d: the rule the lens and camera templates are held to on a machine whose rays are not MATLAB's
(tests/machine_spread.py as d8_cases applies it), tested on made-up small records.  # not compared with MATLAB
Every test here runs on every machine, strict or not: the spread is given directly (1e-3), the machine is not asked
(except where a test sets it on purpose)."""
import math
import types

import numpy as np
import pytest

import d5_cases
import d8_cases as D
import machine_spread

S = 1e-3


def rec(**kw):
    """A MATLAB struct as scipy loads it: attributes and `_fieldnames` (in the order given)."""
    r = types.SimpleNamespace(**kw)
    r._fieldnames = list(kw)
    return r


def cell(*xs):
    a = np.empty(len(xs), dtype=object)
    for i, x in enumerate(xs):
        a[i] = x
    return a


def bad(out, ref, s=S, tag="hand"):
    c = D.compare_output(out, rec(out=rec(**ref)), "", tag, s=s)
    return c.bad


# ---- a number (rule 2) ---------------------------------------------------------------------------------------------
def test_a_number_inside_the_spread_passes_and_one_outside_fails():                 # not compared with MATLAB
    ref = {"x": np.array([1.0, 2.0])}                                              # scale 2: the bound is 2e-3
    assert bad({"x": [1.0005, 2.0]}, ref) == []
    b = bad({"x": [1.0, 2.01]}, ref)
    assert len(b) == 1 and "x" in b[0]
    assert bad({"x": [1.0, 2.01]}, ref, s=0.01) == []                              # the same numbers at a wider spread


def test_a_leaf_below_the_floor_is_compared_as_if_it_were_the_floor():             # not compared with MATLAB
    ref = {"x": np.array([1e-6])}                                                  # bound 1e-3 * FLOOR = 1e-6
    assert bad({"x": [1.5e-6]}, ref) == []
    assert len(bad({"x": [5e-6]}, ref)) == 1


# ---- radii as curvatures (rule 3) ------------------------------------------------------------------------------------
def test_a_radius_is_compared_as_a_curvature():                                    # not compared with MATLAB
    assert bad({"R": [1e6, 3e6]}, {"R": np.array([2e6, 3e6])}) == []               # 5e-7 against the floor bound 1e-6
    assert len(bad({"R": [50.0, -3e6]}, {"R": np.array([51.0, -3e6])})) == 1       # 3.9e-4 against 2e-5
    assert bad({"R": [math.inf, 80.0]}, {"R": np.array([math.inf, 80.0])}) == []   # Inf is a curvature of 0
    # a leaf that is not a radius keeps the plain rule: the same 1e6 and 2e6 differ by half
    assert len(bad({"t": [1e6]}, {"t": np.array([2e6])})) == 1


# ---- a wavefront number may not be much worse (rule 4) ---------------------------------------------------------------
def test_a_wavefront_number_60_percent_worse_fails_and_60_percent_better_passes():  # not compared with MATLAB
    ref = {"rms_calib": np.array([1.0]), "dist": np.array([1.0])}
    b = bad({"rms_calib": [1.6], "dist": [1.0]}, ref, s=1.0)                       # the spread allows 0.6; the wfe rule does not
    assert len(b) == 1 and "worse" in b[0] and "rms_calib" in b[0]
    assert bad({"rms_calib": [0.4], "dist": [1.0]}, ref, s=1.0) == []             # better is allowed
    assert bad({"rms_calib": [1.0], "dist": [1.6]}, ref, s=1.0) == []              # a number that is no wavefront: only rule 2
    assert bad({"rms_calib": [1.4], "dist": [1.0]}, ref, s=1.0) == []             # worse, but by less than 50 %
    for name in ("merit", "scan_rms", "calib_worst"):                               # the other names of the list
        assert len(bad({name: [1.6]}, {name: np.array([1.0])}, s=1.0)) == 1


# ---- path records (rule 5) -------------------------------------------------------------------------------------------
def test_a_path_record_may_differ_but_not_in_kind():                               # not compared with MATLAB
    ref = {"rounds": cell(rec(n_iter=57.0, stop="floor", accepted=True, why=np.array([]), clamped=0.0, merit=1.0089),
                          rec(n_iter=14.0, stop="floor", accepted=False, why="merit 1.0097 not below 1.0089",
                              clamped=1.0, merit=1.0097)),
           "calib": rec(converged=True, n_iter=721.0, stop_reason="floor", rtn_flag=0.0, n_rejected=3.0, n_failed=0.0)}
    out = {"rounds": [{"n_iter": 62, "stop": "converged", "accepted": False, "why": "edge thickness 1 mm", "clamped": 2,
                       "merit": 1.0089},
                      {"n_iter": 99, "stop": "floor", "accepted": True, "why": "", "clamped": 0, "merit": 1.0097}],
           "calib": {"converged": False, "n_iter": 30, "stop_reason": "converged", "rtn_flag": 1.0, "n_rejected": 0.0,
                     "n_failed": 2.0}}
    assert bad(out, ref) == []
    out["rounds"][0]["n_iter"] = "many"                                             # a text where a number is
    out["calib"]["converged"] = 1.0                                                 # a number where a logical is
    b = bad(out, ref)
    assert len(b) == 2 and any("n_iter" in x for x in b) and any("converged" in x for x in b)


def test_the_list_of_rounds_is_compared_up_to_the_shorter():                       # not compared with MATLAB
    one = {"n_iter": 5, "stop": "floor", "accepted": True, "why": "", "clamped": 0, "merit": 1.0}
    ref = {"rounds": cell(rec(n_iter=5.0, stop="floor", accepted=True, why="", clamped=0.0, merit=1.0),
                          rec(n_iter=5.0, stop="floor", accepted=True, why="", clamped=0.0, merit=2.0))}
    assert bad({"rounds": [one]}, ref, tag="small_camera") == []                   # the camera: the path's length
    assert len(bad({"rounds": [one]}, ref)) == 1                                   # any other run: the count is the input's
    two = dict(one, merit=1.5)
    assert len(bad({"rounds": [one, two]}, ref)) == 1                               # a merit of a round that is there counts


# ---- structure, exactly ----------------------------------------------------------------------------------------------
def test_structure_differences_fail():                                             # not compared with MATLAB
    ref = {"a": np.array([1.0, 2.0]), "b": np.array([3.0, 4.0]), "glass": cell("SK16", "F4")}
    good = {"a": [1.0, 2.0], "b": [3.0, 4.0], "glass": ["SK16", "F4"]}
    assert bad(good, ref) == []
    assert any("fields" in x for x in bad({"a": [1.0, 2.0], "glass": ["SK16", "F4"]}, ref))            # a missing field
    assert any("fields" in x for x in bad(dict(good, c=1.0), ref))                                     # an extra field
    assert any("fields" in x for x in bad({"b": [3.0, 4.0], "a": [1.0, 2.0], "glass": ["SK16", "F4"]}, ref))  # the order
    assert any("shape" in x for x in bad(dict(good, a=[1.0, 2.0, 3.0]), ref))                          # a changed shape
    assert any("NaN" in x for x in bad(dict(good, a=[math.nan, 2.0]), ref))                            # NaN against a number
    assert any("NaN" in x for x in bad(dict(good, a=[1.0, 2.0]), dict(ref, a=np.array([1.0, math.nan]))))
    b = bad(dict(good, glass=["SK16", "F5"]), ref)                                                     # a changed glass name
    assert len(b) == 1 and "glass" in b[0]
    assert any("logical" in x for x in bad(dict(good, a=True), dict(ref, a=np.array([1.0]))))          # a logical is no number


# ---- printed text and reports ----------------------------------------------------------------------------------------
def test_a_printed_line_with_another_number_passes_and_with_another_word_fails():  # not compared with MATLAB
    ml = ["[3] CALIB: R = [62.831 -105.690 -3396237.714 ] mm, f/8.8865, 3.9x worse, x1.1185", "      RMS 1.2941 waves"]
    py = ["[3] CALIB: R = [62.801 -105.600 -7800000.5 ] mm, f/9.1234, 4.2x worse, x1.2", "      RMS 1.3112 waves"]
    D.same_text(py, ml, "hand text", s=S)
    with pytest.raises(AssertionError):                                             # another word
        D.same_text([py[0], "      RMS 1.3112 seconds"], ml, "hand text", s=S)
    with pytest.raises(AssertionError):                                             # one number more
        D.same_text([py[0], "      RMS 1.3112 3 waves"], ml, "hand text", s=S)
    with pytest.raises(AssertionError):                                             # one line more
        D.same_text(py + ["extra"], ml, "hand text", s=S)


def test_a_path_line_may_have_other_words_but_not_another_stage():                 # not compared with MATLAB
    ml = ["[2] seed", "      cycle 1 radii   :   62 it (floor) -> accepted, merit 1.0764 waves",
          "      cycle 1 spacings:   99 it (floor) -> rejected: edge thickness -2.118 mm at r = 13.0 mm (1 gap(s) clamped)",
          "[3] CALIB rounds at [0 14 20] deg, EFL held at 100: 2 of 6 accepted; merit 143.396 -> 1.0089 waves"]
    py = ["[2] seed", "      cycle 1 radii   :   14 it (converged) -> rejected: merit 1.0097 not below 1.0089",
          "      cycle 1 spacings:   10 it (floor) -> accepted, merit 1.0071 waves",
          "[3] CALIB rounds at [0 14 20] deg, EFL held at 100: 3 of 6 accepted; merit 143.396 -> 1.0071 waves"]
    D.same_text(py, ml, "hand text", s=S)
    D.same_text(py[:3] + [py[3]], ml, "hand text", s=S)
    with pytest.raises(AssertionError):                                             # another stage
        D.same_text([py[0], py[1].replace("cycle 1 radii", "cycle 2 radii")] + py[2:], ml, "hand text", s=S)
    with pytest.raises(AssertionError):                                             # a path-less line with another word
        D.same_text(py[:3] + [py[3].replace("rounds", "turns")], ml, "hand text", s=S)
    D.same_text(py[:2] + py[3:], ml, "small_camera text", s=S)                      # the camera: one stage line fewer
    with pytest.raises(AssertionError):                                             # any other run: the count is the input's
        D.same_text(py[:2] + py[3:], ml, "hand text", s=S)
    r = ["      round 1: CALIB (corrector radii, both conics) 22 iterations, converged; after the re-solve 0.1466 waves -- not the best yet"]
    D.same_text(["      round 1: CALIB (corrector radii, both conics) 40 iterations, floor; after the re-solve 0.1 waves -- KEPT"],
                r, "hand text", s=S)
    D.same_text(["a line"], ["a line"], "hand text", s=S)


def test_an_iteration_count_in_a_line_is_a_path_part():                            # not compared with MATLAB
    ml = ["      721 iterations (floor), image plane held at the start's paraxial focus",
          "shape factor: CALIB 0.7393 vs textbook 0.7397 (-0.0004); CALIB 721 iterations, floor"]
    py = ["      99 iterations (converged), image plane held at the start's paraxial focus",
          "shape factor: CALIB 0.7390 vs textbook 0.7397 (-0.0007); CALIB 99 iterations, converged"]
    D.same_text(py, ml, "hand text", s=S)
    with pytest.raises(AssertionError):
        D.same_text([py[0].replace("held", "kept"), py[1]], ml, "hand text", s=S)


# ---- decks -----------------------------------------------------------------------------------------------------------
DECK = ["% Lens triplet: R [62.7805 -105.605 ] mm; stop at z = 14.1401 mm.",
        "             iElt=  1", "          EltName=  tripletS1", "            KrElt=  -6.278051375482628E+01",
        "           VptElt=  0.0E+00  0.0E+00  1.0E+01", "         GlassElt=  SK16"]


def deck(**changes):
    lines = list(DECK)
    for i, v in changes.items():
        lines[int(i[1:])] = v
    return "\n".join(lines)


def test_a_deck_number_inside_the_spread_passes_and_one_outside_fails():           # not compared with MATLAB
    rule = D.Rule("hand", S, False)
    D.deck_same(deck(), deck(), "hand d.in", rule)
    D.deck_same(deck(l4="           VptElt=  0.0E+00  0.0E+00  1.0004E+01"), deck(), "hand d.in", rule)
    with pytest.raises(AssertionError):
        D.deck_same(deck(l4="           VptElt=  0.0E+00  0.0E+00  1.1E+01"), deck(), "hand d.in", rule)
    D.deck_same(deck(l0="% Lens triplet: R [62.9 -105.8 ] mm; stop at z = 14.2 mm."), deck(), "hand d.in", rule)   # a comment: its numbers
    with pytest.raises(AssertionError):
        D.deck_same(deck(l0="% Lens doublet: R [62.9 -105.8 ] mm; stop at z = 14.2 mm."), deck(), "hand d.in", rule)


def test_a_deck_radius_is_a_curvature_and_its_structure_is_exact():                # not compared with MATLAB
    rule = D.Rule("hand", S, False)
    flat = lambda r: "            KrElt=  %.15E" % r      # noqa: E731
    D.deck_same(deck(l3=flat(-1e6)), deck(l3=flat(-2e6)), "hand d.in", rule)         # curvature 5e-7 against the floor bound
    with pytest.raises(AssertionError):
        D.deck_same(deck(l3=flat(-50.0)), deck(l3=flat(-51.0)), "hand d.in", rule)
    with pytest.raises(AssertionError):                                              # another keyword
        D.deck_same(deck(l3="            KcElt=  -6.278051375482628E+01"), deck(), "hand d.in", rule)
    with pytest.raises(AssertionError):                                              # another glass
        D.deck_same(deck(l5="         GlassElt=  F4"), deck(), "hand d.in", rule)
    with pytest.raises(AssertionError):                                              # one line fewer
        D.deck_same("\n".join(DECK[:-1]), deck(), "hand d.in", rule)
    with pytest.raises(AssertionError):                                              # one number more on a line
        D.deck_same(deck(l4="           VptElt=  0.0E+00  0.0E+00  1.0E+01  2.0"), deck(), "hand d.in", rule)


# ---- the strict machine and the measurement mode ---------------------------------------------------------------------
def test_on_the_strict_machine_every_number_is_equal(monkeypatch):                 # not compared with MATLAB
    monkeypatch.setitem(d5_cases._STRICT, "v", True)
    monkeypatch.delenv("PYDESIGN_MEASURE", raising=False)
    ref = rec(x=np.array([1.0, 2.0]), R=np.array([1e6]), n_iter=5.0)
    ref = rec(out=ref)
    assert D.compare_output({"x": [1.0, 2.0], "R": [1e6], "n_iter": 5}, ref, "", "singlet").bad == []
    for out in ({"x": [1.0, 2.0 + 1e-15], "R": [1e6], "n_iter": 5}, {"x": [1.0, 2.0], "R": [2e6], "n_iter": 5},
                {"x": [1.0, 2.0], "R": [1e6], "n_iter": 6}):                          # not even a path record or a radius
        assert len(D.compare_output(out, ref, "", "singlet").bad) == 1
    D.same_text(["a 1.0"], ["a 1.0"], "singlet text")
    with pytest.raises(AssertionError):
        D.same_text(["a 1.1"], ["a 1.0"], "singlet text")


def test_off_the_strict_machine_a_spread_not_measured_skips(monkeypatch):          # not compared with MATLAB
    monkeypatch.setitem(d5_cases._STRICT, "v", False)
    monkeypatch.delenv("PYDESIGN_MEASURE", raising=False)
    for tag in D.TAGS:                                   # a spread of None in the table means "not measured": a skip
        monkeypatch.setitem(machine_spread.MACHINE_SPREAD, tag, None)
    for tag in D.TAGS:
        with pytest.raises(pytest.skip.Exception, match="spread not measured yet"):
            D.compare_output({}, rec(), "", tag)
    with pytest.raises(pytest.skip.Exception):
        D.same_text([], [], "triplet text")
    monkeypatch.setitem(machine_spread.MACHINE_SPREAD, "triplet", 1e-3)             # a number in the table is used
    ref = rec(out=rec(x=np.array([1.0])))
    assert D.compare_output({"x": [1.0004]}, ref, "", "triplet").bad == []
    assert len(D.compare_output({"x": [1.01]}, ref, "", "triplet").bad) == 1


def test_measurement_mode_writes_every_comparison_and_fails_no_difference(monkeypatch, tmp_path):   # not compared with MATLAB
    f = tmp_path / "m.csv"
    monkeypatch.setenv("PYDESIGN_MEASURE", str(f))
    monkeypatch.setitem(d5_cases._STRICT, "v", False)
    ref = rec(x=np.array([1.0, 2.0]), R=np.array([1e6, 50.0]), n_iter=5.0, rms=np.array([1.0]), name="a")
    ref = rec(out=ref)
    out = {"x": [1.0, 2.5], "R": [2e6, 51.0], "n_iter": 9, "rms": [3.0], "name": "a"}
    c = D.compare_output(out, ref, "", "triplet")
    assert c.bad == [], "a difference is not a failure"
    rows = [r.split(",") for r in f.read_text().strip().split("\n")]
    assert rows[0][:4] == ["group", "test", "label", "kind"]
    got = {r[2]: r for r in rows[1:]}
    assert set(got) == {"out.x", "out.R (1/R)", "out.rms"}, "path records are not written, radii are curvatures"
    assert all(r[0] == "triplet" for r in rows[1:])
    assert got["out.x"][5] == "0.5" and got["out.x"][6] == "2"
    assert abs(float(got["out.R (1/R)"][5]) - (1 / 50 - 1 / 51)) < 1e-15
    assert got["out.rms"][3] == "wfe"
    assert len(D.compare_output(dict(out, x=[1.0]), ref, "", "triplet").bad) == 1                  # structure still fails
    assert len(D.compare_output(dict(out, name="b"), ref, "", "triplet").bad) == 1                 # so does a text
    assert len(D.compare_output(dict(out, x=[1.0, math.nan]), ref, "", "triplet").bad) == 1        # and a NaN place
    D.same_text(["a 1.0", "b"], ["a 2.0", "b"], "triplet text")                                      # a number in a line: written
    with pytest.raises(AssertionError):
        D.same_text(["a 1.0", "c"], ["a 2.0", "b"], "triplet text")                                  # a word: fails
    last = f.read_text().strip().split("\n")[-1].split(",")
    assert last[0] == "triplet" and last[3] == "text" and "line 1" in last[2]



def test_the_triplets_count_of_rounds_is_compared_and_the_cameras_is_path(monkeypatch):      # not compared with MATLAB
    monkeypatch.setitem(d5_cases._STRICT, "v", False)
    monkeypatch.delenv("PYDESIGN_MEASURE", raising=False)
    for tag in ("triplet", "small_camera"):
        monkeypatch.setitem(machine_spread.MACHINE_SPREAD, tag, 1e-3)
    ref = rec(out=rec(rounds=np.array([rec(merit=1.0), rec(merit=1.0)], dtype=object)))
    out = {"rounds": [{"merit": 1.0}]}
    assert len(D.compare_output(out, ref, "", "triplet").bad) == 1                # 2 x N_CYCLES rounds, always
    assert D.compare_output(out, ref, "", "small_camera").bad == []               # its rounds may stop early
    rule = D.make_rule("triplet", 1e-3)
    two = ["  cycle 1 radii   : 62 it (floor) -> accepted, merit 1.07", "  cycle 1 spacings: 9 it (floor) -> accepted, merit 1.07"]
    with pytest.raises(AssertionError):
        D.text_lines_rule(two[:1] + ["end"], two + ["end"], "t", rule)
    with pytest.raises(AssertionError):                                           # the total of rounds is the input's
        D.text_lines_rule(["  2 of 6 accepted; merit 1.0"], ["  2 of 8 accepted; merit 1.0"], "t", rule)
    D.text_lines_rule(["  3 of 6 accepted; merit 1.0"], ["  2 of 6 accepted; merit 1.0"], "t", rule)


def test_a_whole_number_of_a_deck_is_a_word(monkeypatch):                                    # not compared with MATLAB
    assert not D._num_token("45") and not D._num_token("-6") and D._num_token("4.5E+01") and D._num_token("1.0D+00") is False
    rule = D.make_rule("triplet", 0.5)
    a = "         nGridpts=  45\n             nElt=  10\n            KrElt=  -5.0E+01\n"
    D.deck_same(a, a.replace("-5.0E+01", "-5.1E+01"), "deck", rule)               # a solved number inside the spread
    with pytest.raises(AssertionError):
        D.deck_same(a, a.replace("45", "46"), "deck", rule)                       # a grid size is not a solved number


def test_a_run_that_is_not_in_the_table_is_refused_not_skipped(monkeypatch):                 # not compared with MATLAB
    monkeypatch.setitem(d5_cases._STRICT, "v", False)
    monkeypatch.delenv("PYDESIGN_MEASURE", raising=False)
    with pytest.raises(KeyError):
        D.make_rule("tripplet")
