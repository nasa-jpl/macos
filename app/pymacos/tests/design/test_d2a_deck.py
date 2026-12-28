"""D2a test 3: the deck from each stored stage's X against MATLAB's NAME_sK.in, and the deliberate break of test 9
(one conic changed by 1e-6).  No engine."""
import copy

import numpy as np
import pytest

from pymacos.design.oi.deck import deck_text, fill
from test_d2a_common import RUNS, STAGES, deck_diffs, deck_in, stored

def nonfinite_numbers(txt):
    """The tokens of a deck text that read as a number and are not finite (design_checks.compare_decks cannot see a NaN:
    abs(nan - x) > tol is False)."""
    bad = []
    for line in txt.splitlines():
        if line.lstrip().startswith("%"):
            continue
        for t in line.partition("=")[2].split():
            try:
                v = float(t)
            except ValueError:
                continue
            if not np.isfinite(v):
                bad.append(t)
    return bad


# Keywords excepted from the comparison: none.
EXCEPT_KEYS = ()


@pytest.mark.parametrize("run", RUNS)
@pytest.mark.parametrize("stage", STAGES)
def test_deck_matches_stored_in(run, stage):
    S = stored(run, stage)
    ref = open(deck_in(run, stage)).read()
    diffs = deck_diffs(deck_text(fill(S.X, S.P)), ref, "deck.%s_%s" % (run, stage), except_keys=EXCEPT_KEYS)
    assert diffs == [], diffs[:5]
    assert nonfinite_numbers(deck_text(fill(S.X, S.P))) == []


def test_a_nan_in_the_deck_is_reported():
    """compare_decks passes a NaN; the finite-number check does not."""
    S = stored("d2a", "s1")
    ref = open(deck_in("d2a", "s1")).read()
    X = copy.deepcopy(S.X)
    X["K"] = np.array(X["K"], float)
    X["K"][0] = np.nan
    txt = deck_text(fill(X, S.P))
    assert nonfinite_numbers(txt), "the NaN was not seen"
    assert nonfinite_numbers(ref) == []


@pytest.mark.parametrize("run", RUNS)
def test_deck_stage_forms(run):
    """Stage 1 to 4: Aspheric surfaces (asph rows nonzero), no Zernike; stage 5: three Zernike mirrors."""
    t1 = deck_text(fill(stored(run, "s1").X, stored(run, "s1").P))
    t5 = deck_text(fill(stored(run, "s5").X, stored(run, "s5").P))
    assert "nElt=  5" in t1 and "EltName=  Stop" in t1 and "ApStop" not in t1
    assert t1.count("Surface=  Aspheric") == 3 and "Zernike" not in t1
    assert t5.count("Surface=  Zernike") == 3 and "Aspheric" not in t5


@pytest.mark.parametrize("run", RUNS)
@pytest.mark.parametrize("stage", ("s1", "s5"))
def test_deliberate_conic_break_is_reported(run, stage):
    S = stored(run, stage)
    ref = open(deck_in(run, stage)).read()
    X = copy.deepcopy(S.X)
    X["K"] = np.array(X["K"], float)
    X["K"][1] += 1e-6
    diffs = deck_diffs(deck_text(fill(X, S.P)), ref, except_keys=EXCEPT_KEYS, record=False)
    assert diffs and any("KcElt" in d for d in diffs), diffs
