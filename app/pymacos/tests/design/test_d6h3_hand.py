"""Step D6, part H3: `design_report` by hand, where the record does not reach: the Strehl ratio of a known wavefront
(and its NaN), the maximum that skips NaN, the fallbacks of the first-order lines, the arguments."""
import math
import re

import numpy as np
import pytest

import pymacos.design.reports as rp
from d5_cases import ALL_CASES
from d6_cases_h3 import REF, REP_NAMES, run_pup, run_rep
from pymacos.design import session
from pymacos.design.errors import DesignError

pytestmark = [pytest.mark.needs_macos]


class _Stub:
    """A design as `strehl_` reads it: one wavefront."""

    def __init__(self, W, M):
        self.W, self.M = W, M
        self.asked = []

    def wavefront(self, *, field=None, remove="tilt"):
        self.asked.append(np.array(field))
        return self.W, self.M, 0.0


def test_strehl_of_a_checkerboard_is_cos_squared():
    """A +-a checkerboard on a 8 x 8 grid is orthogonal to piston and tilt, so the de-tilted OPD is itself and
    S = |mean(exp(i k W))|^2 = cos(k a)^2 with k = 2 pi / lambda.  With a = lambda / 10: cos(0.2 pi)^2.  Piston and
    tilt added on top change nothing (they are removed): the answer is the same."""
    lam, n = 5e-7, 8
    X, Y = np.meshgrid(np.arange(n), np.arange(n))
    chk = np.where((X + Y) % 2 == 0, 1.0, -1.0)
    a = lam / 10
    S0 = rp.strehl_(_Stub(a * chk, np.ones((n, n), dtype=bool)), np.array([1e-4, 0.0]), lam)
    assert abs(S0 - math.cos(2 * math.pi * a / lam) ** 2) < 1e-14
    S1 = rp.strehl_(_Stub(a * chk + 3e-7 + 2e-8 * X - 5e-8 * Y, np.ones((n, n), dtype=bool)), np.zeros(2), lam)
    assert abs(S1 - S0) < 1e-12 and 0.6 < S1 < 0.7


def test_strehl_nan_when_fewer_than_six_lit_and_sentinel_excluded():
    lam, n = 5e-7, 6
    W = np.zeros((n, n))
    M = np.zeros((n, n), dtype=bool)
    M[0, :5] = True
    st = _Stub(W, M)
    assert math.isnan(rp.strehl_(st, np.array([1e-4, 2e-4]), lam))
    assert st.asked[0].tolist() == [1e-4, 2e-4]                   # read at the field asked
    # the all-lost sentinel 9.9999e36 and NaN are not lit samples: 4 good + 2 bad samples is NaN again
    M2 = np.zeros((n, n), dtype=bool)
    M2[0, :6] = True
    W2 = np.zeros((n, n))
    W2[0, 4], W2[0, 5] = 9.9999e36, np.nan
    assert math.isnan(rp.strehl_(_Stub(W2, M2), np.zeros(2), lam))
    # a flat (piston only) wavefront on a full grid has Strehl exactly 1 up to rounding
    X, Y = np.meshgrid(np.arange(n), np.arange(n))
    s = rp.strehl_(_Stub(np.full((n, n), 1.3e-6) + 1e-9 * X, np.ones((n, n), dtype=bool)), np.zeros(2), lam)
    assert abs(s - 1.0) < 1e-12


def test_max_first_skips_nan_and_takes_the_first_of_equals():
    assert rp._max_first([1.0, 3.0, 3.0, 2.0]) == (3.0, 1)
    assert rp._max_first([float("nan"), 2.0, float("nan"), 5.0]) == (5.0, 3)
    m, i = rp._max_first([float("nan"), float("nan")])
    assert math.isnan(m) and i == 0


def test_dl_marker_follows_the_second_column():
    """`<- DL` stands on a row of the yardstick column exactly when -tilt * lambda / yardstick < dl_waves: the record's
    `.dr_align` (yardstick 2 um, dl_waves 0.05) of every telescope, read from the report's own numbers and text; and the
    column is there with its heading."""
    seen = False
    for name in REP_NAMES:
        o = run_rep(name)
        rep = o["dr_align"][1]
        lam = rep["lambda_m"]
        lines = [x for x in rep["text"].split("\n") if re.match(r"^ +(center|\d+\.\d\d' ring) +\S", x)]
        assert len(lines) == 3 and "  -tilt @2um" in rep["text"]
        for i, ln in enumerate(lines):
            w2 = rep["wfe_tilt"][i] * lam / 2e-6
            assert ln.endswith("<- DL") == (w2 < 0.05), (name, ln)
            if not math.isnan(w2):
                assert ("%9.3f" % w2) in ln
            seen = seen or ln.endswith("<- DL")
    assert seen


def test_first_order_fallbacks(monkeypatch):
    """No trace for the EFL (an engine error): the Seidel seed `spec.derived.EFL` when there is one; no SYSPROP:
    the system EFL is NaN, printed as MATLAB prints it, and the report goes on."""
    t = ALL_CASES["tma_fp"]()
    session.macos(t.spec["model_size"])
    t.build()
    seed = t.spec["derived"]["EFL"]
    base = rp.design_report(t, rings_arcmin=[], quiet=True)
    assert base["EFL_m"] != seed and abs(base["EFL_m"] / seed - 1) < 1e-3 and abs(base["EFL_sys_m"] / seed - 1) < 1e-3

    real = rp._trace_n
    calls = []

    def boom(srf):                       # the EFL's first trace fails (inside MATLAB's try); the rest are the engine's
        calls.append(srf)
        if len(calls) == 1:
            raise RuntimeError("no trace")
        return real(srf)
    monkeypatch.setattr(rp, "_trace_n", boom)
    rep = rp.design_report(t, rings_arcmin=[], quiet=True)
    assert rep["EFL_m"] == seed and rep["fno_fp"] == seed / rep["D_m"]
    assert abs(rep["plate_um_per_arcsec"] - seed * 4.8481368e-6 * 1e6) < 1e-12
    # (MATLAB leaves the field at +0.1' when the first trace fails: SYSPROP is then read at it, 6e-6 of its value off)
    assert abs(rep["EFL_sys_m"] / base["EFL_sys_m"] - 1) < 1e-5
    monkeypatch.undo()

    eng = session.engine()

    def nosys(srf):
        raise RuntimeError("no sysprop")
    monkeypatch.setattr(eng, "first_order_properties", nosys)
    rep = rp.design_report(t, rings_arcmin=[], quiet=True)
    assert math.isnan(rep["EFL_sys_m"]) and rep["EFL_m"] == base["EFL_m"]
    assert "(system EFL NaN m)" in rep["text"]


def test_no_trace_and_no_seed_gives_nan_efl(monkeypatch):
    t = ALL_CASES["tma_fp"]()
    session.macos(t.spec["model_size"])
    t.build()
    real = rp._trace_n
    calls = []

    def boom(srf):
        calls.append(srf)
        if len(calls) == 1:
            raise RuntimeError("no trace")
        return real(srf)
    monkeypatch.setattr(rp, "_trace_n", boom)
    assert "derived" in t.spec
    t._spec["derived"] = {}                                       # no seed
    rep = rp.design_report(t, rings_arcmin=[], quiet=True)
    assert math.isnan(rep["EFL_m"]) and math.isnan(rep["fno_fp"]) and math.isnan(rep["plate_um_per_arcsec"])
    assert "plate-scale EFL at the field point NaN m" in rep["text"]


def test_design_report_arguments():
    t = ALL_CASES["tma_fp"]()
    for kw in (dict(rings_arcmin=[[1.0, 2.0], [3.0, 4.0]]), dict(align=[1, 2]), dict(strehl=2), dict(file=5),
               dict(quiet="no"), dict(dl_waves=[1, 2]), dict(yardstick_m=[[1.0, 2.0], [3.0, 4.0]])):
        with pytest.raises(DesignError):
            rp.design_report(t, **kw)
    with pytest.raises(TypeError):
        rp.design_report(t, bogus=1)


def test_row_double_takes_a_column_as_matlabs_1_by_n_does():
    """H9a: MATLAB's `arguments` block makes a column vector given for a `(1,:)` option a row; a matrix is refused."""
    assert rp._row_double([[0.5], [1.0]], "x").tolist() == [0.5, 1.0]
    assert rp._row_double(np.array([[0.5, 1.0]]), "x").tolist() == [0.5, 1.0]
    assert rp._row_double([], "x").shape == (0,) and rp._row_double(None, "x").shape == (0,)
    with pytest.raises(DesignError) as e:
        rp._row_double([[0.5, 1.0], [2.0, 3.0]], "x")
    assert e.value.identifier == "MATLAB:validation:IncompatibleSize"


def test_design_report_rings_and_yardstick_as_columns():
    """H9a: a column of rings and a column of yardsticks make the report a row of each makes (the first yardstick)."""
    t = ALL_CASES["tma_fp"]()
    session.macos(t.spec["model_size"])
    t.build()
    row = rp.design_report(t, rings_arcmin=[0.5, 1.0], yardstick_m=[2e-6, 3e-6], strehl=False, quiet=True)
    col = rp.design_report(t, rings_arcmin=np.array([[0.5], [1.0]]), yardstick_m=np.array([[2e-6], [3e-6]]),
                           strehl=False, quiet=True)
    assert col["rings_arcmin"].tolist() == [0.0, 0.5, 1.0] == row["rings_arcmin"].tolist()
    assert col["text"] == row["text"] and "-tilt @2um" in col["text"]


def test_a_design_with_no_powered_mirror_raises_matlabs_error():
    """H9b: `ip = find(abs([e.Kr]) < 1e21, 1)` is empty and `e(ip).Kr` gives `abs()` no argument: MATLAB's error
    `MATLAB:minrhs`, 'Not enough input arguments.' (not read from a record: no record reaches it).  The field is
    restored first (the first-order block ran)."""
    t = ALL_CASES["tma_fp"]()
    session.macos(t.spec["model_size"])
    t.build()
    for el in t._spec["elt"]:
        if el["Kr"] is not None and abs(el["Kr"]) < 1e21:
            el["Kr"] = -1e22
    with pytest.raises(DesignError) as e:
        rp.design_report(t, rings_arcmin=[], quiet=True)
    assert e.value.identifier == "MATLAB:minrhs" and str(e.value) == "Not enough input arguments."
    assert "trace_field" not in t.spec                                    # the field is restored, as the text says


def test_the_branches_the_tests_rely_on_are_in_the_reports():
    """Which branches the report reaches, read from the PORT's text (equal to the record's by `test_d6h3_design_report`):
    `.dr` of tma_fp states a body in a beam, those with a pupil say CLEAR; a pupil gives the Strehl column and no pupil
    does not."""
    assert "body-in-beam at M1, M2" in run_rep("tma_fp")["dr"][1]["text"]
    txt = run_pup("sz_tma")["dr"][1]["text"]
    assert "every body CLEAR of every beam (FP vs its own pupil-retrace legs excluded)" in txt
    assert "    Strehl" in txt and "Strehl" not in run_rep("tma_fp")["dr"][1]["text"]
    # and the record has the same lines
    assert "body-in-beam at M1, M2" in REF.rep_tma_fp.dr.printed
    assert "    Strehl" in REF.pup_sz_tma.dr.printed


# ---- the comparers of the after-alignment tests (H3, H5): they must refuse what they are meant to refuse ----------------
def _rules():
    from d6_cases_h3 import align_rules
    spec = {"elt": [{"name": "M1", "kind": "Reflector"}, {"name": "M2", "kind": "Reflector"},
                    {"name": "FP", "kind": "FocalPlane"}]}
    aoi = [{"name": "M1", "elt": 1}, {"name": "M2", "elt": 2}]
    return spec, aoi, align_rules(spec, aoi)


def test_text_lines_accept_only_the_detectors_numbers_within_the_bounds():
    from d6_cases_h3 import text_lines
    _spec, _aoi, rules = _rules()
    plate = "   plate-scale EFL at the field point 20.00 m (system EFL 20.00 m) | f/# at M1 4.00 | f/# at FP 8.00"
    text_lines("a\n" + plate, "a\n" + plate, "t", [])                      # equal lines need no rule
    # the detector's own line: a number within ATOL (1e-9) + RTOL (1e-7) * larger passes, one beyond it does not
    sag = "   sag -1.0 to +2.0 um (rms 0.5 um); best-focus blur %s m (center)"
    text_lines(sag % "1.0000000e-07", sag % "1.0000001e-07", "t", rules)           # 1e-14 m: inside the absolute bound
    sag_big = "   sag -1.0 to +2.0 um (rms 0.5 um); best-focus blur %s m (center)"
    with pytest.raises(AssertionError):
        text_lines(sag_big % "1.0e+02", sag_big % "1.1e+02", "t", rules)             # 10 % off
    with pytest.raises(AssertionError):
        text_lines(sag % "1.0e-07", (sag % "1.0e-07").replace("rms 0.5", "rms 0.6"), "t", rules)    # 0.1 um off
    # in a line with several numbers, f/# at M1 is not the detector's: exact
    with pytest.raises(AssertionError):
        text_lines(plate.replace("M1 4.00", "M1 4.01"), plate, "t", rules)
    with pytest.raises(AssertionError):                                      # f/# at FP is the detector's but 0.01 is not 1e-7
        text_lines(plate.replace("FP 8.00", "FP 8.01"), plate, "t", rules)
    # a mirror's line, and a word, are exact
    other = "   M1         R =    8.0000 m  K =  -0.98413  Vpt=[  0.000   0.000   0.000]"
    with pytest.raises(AssertionError):
        text_lines(other.replace("8.0000", "8.0001"), other, "t", rules)
    with pytest.raises(AssertionError):
        text_lines((sag % "1.0e-07").replace("sag", "sog"), sag % "1.0e-07", "t", rules)
    # the detector's Vpt: -0.000 and 0.000 are the same number, printed with another width
    fp = "   FP         FocalPlane (flat)        Vpt=[%s   0.000   5.290]"
    text_lines(fp % "  0.000", fp % " -0.000", "t", rules)


def test_soft_after_align_names_only_the_detectors_fields():
    from d6_cases_h3 import DETECTOR_FIELDS, soft_after_align
    from d6_cases import RTOL_AFTER_ALIGN, ATOL_AFTER_ALIGN
    from align_bounds import atol_after_align
    from d5_cases import strict
    if not strict():
        pytest.skip("another machine: every ray-made number has ATOL_RAYS")
    spec, aoi, _r = _rules()
    s = soft_after_align(spec, aoi)
    for k in DETECTOR_FIELDS:
        assert s[k] == (RTOL_AFTER_ALIGN, atol_after_align(k), "larger"), k
    assert (RTOL_AFTER_ALIGN, ATOL_AFTER_ALIGN) == (5e-9, 2e-13)             # the strict machine's (tests/align_bounds.py)
    for k in ("D_m", "lambda_m", "fno_m1", "lamD_mas", "bias_arcmin", "rings_arcmin", "clear_ok"):
        assert k not in s, k                                     # exact: the detector's place does not enter them
    assert "aoi[1].aoi_chief_deg" in s and "aoi[0].aoi_chief_deg" not in s     # M2 is followed by the detector, M1 not
    assert s["aoi[1].aoi_chief_deg"][0] == RTOL_AFTER_ALIGN
