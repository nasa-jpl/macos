"""Step D8c: the template `triplet` run as a user runs it, beside MATLAB's own run of it (ref/d8/templates/d8t_triplet.mat,
the defaults).  Compared: the output struct, the printed text, the files; and the asserts of MATLAB's own tLensTriplet on
the same run.  Exact where d5_cases.strict() is True; elsewhere the rule of machine_spread.py (d8_cases: step D8d)."""
import math
import os

import numpy as np
import pytest

import d5_cases
import d8_cases as D
from pymacos.design.errors import DesignError
from pymacos.design.glass import glass
from pymacos.design.mlab import msum

GROUP, NAME, TAG = "35_lenses", "triplet", "triplet"

MODNAME = "d8c triplet"

pytestmark = pytest.mark.template


@pytest.fixture(scope="module", autouse=True)
def _mode_line():
    """The one line naming the mode this module ran and what it compared (shown under -s)."""
    yield
    print("\n" + D.tally_line(MODNAME))


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    d = str(tmp_path_factory.mktemp("triplet") / "out")
    text, out, sec, warns = D.run_template(GROUP, NAME, d)
    return text, out, sec, d, warns


def test_output_equals_matlabs(run):
    text, out, sec, d, warns = run
    R = D.template_ref(TAG)
    c = D.compare_output(out, R, d, TAG)
    D.tally(MODNAME, leaves=c.n)
    print("\n%s; Python %.1f s (MATLAB %.1f s); strict machine: %s" % (c, sec, float(R.seconds), d5_cases.strict()))
    assert c.n > 100
    c.check()


def test_printed_text_equals_matlabs(run):
    text, out, sec, d, warns = run
    ref = D.printed_lines(str(D.template_ref(TAG).printed))
    py = D.printed_lines(text, d)
    assert len(ref) > 25 and not any("Warning" in x for x in ref)
    print("\n%s: %d lines compared" % (TAG, len(ref)))
    D.tally(MODNAME, lines=len(ref))
    D.same_text(py, ref, TAG + " text")


def test_files_equal_matlabs(run):
    text, out, sec, d, warns = run
    n, eq = D.files_same(d, D.template_ref(TAG), TAG)
    D.tally(MODNAME, files=n)
    print("\n%s: %d decks and reports compared, %d byte-equal" % (TAG, n, eq))
    assert n == 6 and (eq == n or not d5_cases.strict())
    assert os.path.getsize(os.path.join(d, "triplet_field.png")) > 0


def test_library_warnings_equal_matlabs(run):
    text, out, sec, d, warns = run
    n = D.warnings_equal(warns, D.template_ref(TAG), TAG + " warnings")
    print("\n%s: %d library warnings in MATLAB's text, %d in Python's" % (TAG, n, len(warns)))


# ---- MATLAB's own asserts (tLensTriplet) --------------------------------------------------------------------------
def test_matlab_thin_seed_meets_the_textbook_conditions(run):
    x = run[1]["thin"]
    f, ld = 100, 587.5618

    def nn(g, lam):
        return float(glass(g, lam)[0])
    na, nb = nn("SK16", ld), nn("F4", ld)
    Va = (na - 1) / (nn("SK16", 486.1327) - nn("SK16", 656.2725))
    Vb = (nb - 1) / (nn("F4", 486.1327) - nn("F4", 656.2725))
    p = [x[0], x[1], x[0]]
    y = [1.0, 0.0, 0.0]
    u = -p[0]
    y[1] = 1 + x[2] * u
    u = u - y[1] * p[1]
    y[2] = y[1] + x[2] * u
    u = u - y[2] * p[2]
    assert abs(-u - 1 / f) <= 1e-10 * (1 / f), "total power"
    assert abs(f * msum(np.array([y[i] ** 2 * p[i] / v for i, v in enumerate([Va, Vb, Va])]))) <= 1e-10, "axial color"
    assert abs(f * msum(np.array([p[0] / na, p[1] / nb, p[2] / na])) - 0.2) <= 1e-10, "Petzval sum"


def test_matlab_result_pins(run):
    o = run[1]
    L = D.lens_of(o["lens"])
    S = o["scan"]
    assert abs(L.paraxial(587.5618)["efl"] - 100) <= 1e-9 * 100
    assert float(np.min(L.t)) >= 1.0 - 1e-12, "gap floor"
    assert float(np.min(L.edge_thickness(13))) > 0, "edge thickness at the clear radius"
    assert np.array_equal(np.asarray(S["lost"]), np.zeros(len(S["lost"]))), "no ray lost at any field"
    assert abs(o["merit_seed"] - 143.4) <= 0.02 * 143.4
    assert abs(o["merit"] - 1.009) <= 0.02 * 1.009
    assert float(np.max(S["rms"])) < 1.5
    assert abs(S["dist"][-1]) < 1.0, "distortion reported, not fitted"
    c = L.curv()
    assert list(np.sign([c[0] - c[1], c[2] - c[3], c[4] - c[5]])) == [1, -1, 1], "+ - + element powers"
    assert c[2] < 0 and c[3] > 0, "biconcave flint"


def test_unknown_choice_is_refused_with_matlabs_message(tmp_path):
    mod = D.load_template_module(GROUP, NAME)
    with pytest.raises(DesignError) as ei:
        mod.triplet(OUTDIR=str(tmp_path / "x"), NO_SUCH_CHOICE=1)
    assert str(ei.value) == "triplet: unknown choice NO_SUCH_CHOICE" and ei.value.identifier == ""
    assert not os.path.exists(tmp_path / "x"), "refused before anything is written"
    with pytest.raises(DesignError) as ei:
        mod.triplet()
    assert "OUTDIR is required" in str(ei.value)
