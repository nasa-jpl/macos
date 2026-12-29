"""Step D9c: `psri_bench` against MATLAB's record (REF.psri: 20 calls, 6 refused) and the decks the engine loaded
(REF.load, the `psri` ones)."""
import pytest

from d9a_cases import (L, call_kwargs, chain_text, check_arm, check_err, emit_text, is_empty, load_ref_c, same, txt)
from pymacos.design.errors import DesignError
from pymacos.design.interferometers import psri_bench, psri_chief_opl

REF = load_ref_c()
CASES = L(REF.psri)
LOADS = [x for x in L(REF.load) if txt(x.kind) == "psri"]
FIELDS = ["T", "R", "bs2", "bs3", "det_leg", "balance", "frame", "P"]


# MATLAB accepts an option name in any letter case or abbreviated; Python takes the exact name (a ruling of this port).
INEXACT = {"name_case": ("ngridPts", "ngridpts")}


def refused(c):
    return not is_empty(c.err)


class Run:
    pass


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    folder = tmp_path_factory.mktemp("d9c_psri")
    out = []
    for i, c in enumerate(CASES, start=1):
        r = Run()
        r.G = r.exc = None
        r.text = {}
        r.chain = {}
        r.path = {}
        kw = call_kwargs(c)
        if txt(c.tag) in INEXACT:
            old, new = INEXACT[txt(c.tag)]
            kw = {(new if k == old else k): v for k, v in kw.items()}
        try:
            r.G = psri_bench(**kw)
        except DesignError as e:
            r.exc = e
        if r.G is not None:
            for arm, tag in (("bt", "t"), ("br", "r")):
                p = str(folder / ("ps%d_%s.in" % (i, tag)))
                r.path[arm] = p
                r.text[arm] = emit_text(r.G[arm], p)
                r.chain[arm] = chain_text(r.G[arm])
        out.append(r)
    return out


def test_record_totals(runs):
    assert len(CASES) == len(runs) == 20
    assert sum(refused(c) for c in CASES) == 6
    assert sum(1 for r in runs if r.exc is not None) == 6
    assert sum(1 for r in runs if r.G is not None) == 14
    assert sum(len(L(c.G.bt.E)) + len(L(c.G.br.E)) for c in CASES if not refused(c)) > 500
    assert len(LOADS) == 2 * sum(1 for i, c in enumerate(CASES) if not refused(c) and "GridFile=" not in txt(c.G.bt.text))
    assert len(LOADS) == 26


@pytest.mark.parametrize("i", range(len(CASES)), ids=[txt(c.tag) for c in CASES])
def test_case(i, runs):
    c = CASES[i]
    r = runs[i]
    what = "psri " + txt(c.tag)
    if refused(c):
        assert r.G is None, what + ": MATLAB refused, the port did not"
        check_err(r.exc, c.err, what)
        return
    assert r.exc is None, "%s: refused by the port: %s" % (what, r.exc)
    G = r.G
    rec = c.G
    fields = list(rec._fieldnames)
    assert fields[-2:] == ["bt", "br"]
    assert fields[:-2] == FIELDS
    assert list(G)[:2] == ["bt", "br"] and list(G)[2:] == FIELDS, "%s: fields %s" % (what, list(G))
    for f in FIELDS:
        same(G[f], getattr(rec, f), "%s %s" % (what, f))
    n = 0
    for arm in ("bt", "br"):
        n += check_arm(G[arm], getattr(rec, arm), r.text[arm], r.chain[arm], "%s %s" % (what, arm))
    assert n > 40
    # the balance the function reports is the one it built: the two chief-ray optical paths of the returned decks are
    # the reported ones, and their difference is the reported dopl
    bal = G["balance"]
    assert psri_chief_opl(G["bt"], G["T"]["iDET"]) == bal["opl_test_mm"]
    assert psri_chief_opl(G["br"], G["R"]["iDET"]) == bal["opl_ref_mm"]
    assert bal["opl_ref_mm"] - bal["opl_test_mm"] == bal["dopl_mm"]
    assert bal["t_comp_mm"] > 0


@pytest.mark.needs_macos
def test_decks_load_and_trace(runs):
    from pymacos.design import session
    from pymacos.design.system import _load_rx
    m = session.macos(128)
    n = 0
    for x in LOADS:
        assert bool(x.ok), (txt(x.kind), int(x.index), txt(x.msg))
        r = runs[int(x.index) - 1]
        _load_rx(r.path[txt(x.arm)])
        nelt = int(m.num_elt())
        with session.quiet():
            _rms, nrays, _npts = m.trace_rays(nelt)
        assert nelt == int(x.nElt), "psri %d %s: nElt %d vs MATLAB %d" % (int(x.index), txt(x.arm), nelt, int(x.nElt))
        assert int(nrays) == int(x.nRays), "psri %d %s: nRays %d vs MATLAB %d" % (int(x.index), txt(x.arm),
                                                                                int(nrays), int(x.nRays))
        n += 1
    assert n == len(LOADS) == 26


def test_inexact_name_refused():
    """MATLAB accepted the recorded `name_case` call; Python refuses the inexact name with its unknown-option refusal
    (the exact name's result is compared with the record in test_case)."""
    c = [x for x in CASES if txt(x.tag) == "name_case"][0]
    assert not refused(c)
    with pytest.raises(DesignError) as ei:
        psri_bench(**call_kwargs(c))
    assert ei.value.identifier == "MATLAB:TooManyInputs"
    assert str(ei.value).startswith("Invalid argument name 'ngridPts'. Name must be one of these:\n")


def test_logical_options_none_declared():
    """psri_bench declares no logical option, so a NaN is simply an unknown value for a double: nothing to refuse."""
    from pymacos.design.interferometers import _PS_SPEC, _logical
    assert all(s[2] is not _logical for s in _PS_SPEC)


def test_unknown_option_text():
    """The record holds the text of the refusal for an unknown name; the list ends with the last option."""
    with pytest.raises(DesignError) as ei:
        psri_bench(NO_SUCH=1)
    assert ei.value.identifier == "MATLAB:TooManyInputs"
    assert str(ei.value).endswith("    'DET_TRIM'\n")
