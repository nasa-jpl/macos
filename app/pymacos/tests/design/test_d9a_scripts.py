"""Step D9a: the 35 scripts of the record (REF.scripts) replayed IN ORDER with one shared table of names: the
constructor's refusal, or for every step the return value (every field) or the refusal's identifier and text, and the
bench after the step (`pos`, `dir`, `path_len`, the number of elements); then the element records (every field, ==),
`station` of each, the properties, the emitted text byte for byte or the refusal of `emit`, and `print_chain`'s text.
For the decks the engine loaded in MATLAB: loaded here at model size 128 and traced to the last element, the element
count and the ray count equal the record's."""
import numpy as np
import pytest

from d9a_cases import (Bench, L, TOTALS, check_element, check_err, exact, is_empty, load_ref, replay_all, same, txt)

REF = load_ref()
SCRIPTS = L(REF.scripts)


@pytest.fixture(scope="session")
def runs(tmp_path_factory):
    folder = str(tmp_path_factory.mktemp("d9a_decks"))
    return replay_all(REF, folder)


def test_record_totals(runs):
    """A loop over nothing cannot pass: the record's and the replay's totals."""
    assert len(SCRIPTS) == len(runs) == TOTALS["scripts"]
    steps = sum(len(L(s.steps)) for s in SCRIPTS)
    refused = sum(1 for s in SCRIPTS for st in L(s.steps) if hasattr(st.err, "id"))
    elements = sum(len(L(s.E)) for s in SCRIPTS)
    decks = sum(1 for s in SCRIPTS if not is_empty(s.text))
    loaded = sum(1 for s in SCRIPTS if hasattr(s.load, "ok") and s.load.ok)
    assert (steps, refused, elements, decks, loaded) == (TOTALS["steps"], TOTALS["refused"], TOTALS["elements"],
                                                         TOTALS["decks"], TOTALS["loaded"])
    # and what the port did
    assert sum(len(r.steps) for r in runs) == steps
    assert sum(1 for r in runs for st in r.steps if st["exc"] is not None) == refused
    assert sum(len(r.bench.E) for r in runs if r.bench is not None) == elements
    assert sum(1 for r in runs if r.text != "") == decks


@pytest.mark.parametrize("i", range(len(SCRIPTS)), ids=[txt(s.name) for s in SCRIPTS])
def test_script(i, runs):
    s = SCRIPTS[i]
    r = runs[i]
    what = txt(s.name)
    if hasattr(s.ctor_err, "id"):
        check_err(r.ctor_exc, s.ctor_err, what + " ctor")
        assert r.bench is None
        return
    assert r.ctor_exc is None and r.bench is not None, what
    b = r.bench
    steps = L(s.steps)
    assert len(r.steps) == len(steps)
    for j, (st, mine) in enumerate(zip(steps, r.steps)):
        w = "%s step %d (%s)" % (what, j, st.method)
        if hasattr(st.err, "id"):
            check_err(mine["exc"], st.err, w)
        else:
            assert mine["exc"] is None, "%s: refused by the port: %s" % (w, mine["exc"])
            same(mine["ret"], st.ret, w + " ret")
        exact(mine["pos"], st.pos, w + " pos")
        exact(mine["dir"], st.dir, w + " dir")
        exact(mine["path_len"], st.path_len, w + " path_len")
        assert mine["nE"] == int(st.nE), "%s: %d elements vs MATLAB %d" % (w, mine["nE"], int(st.nE))
    # the element records and where each sits on the beam
    recs = L(s.E)
    assert len(b.E) == len(recs)
    st_rec = np.asarray(s.station, dtype=float).reshape(3, -1)
    for k, (mine, rec) in enumerate(zip(b.E, recs), start=1):
        check_element(mine, rec, "%s E(%d)" % (what, k))
        assert b.elt(k) is mine
        exact(Bench.station(mine), st_rec[:, k - 1], "%s station(%d)" % (what, k))
    p = s.props
    assert b.name == txt(p.name) and b.baseunits == txt(p.baseunits)
    for f in ("wavelen", "aperture", "zsource", "ngridpts", "src_pos", "src_dir", "pos", "dir", "path_len"):
        exact(getattr(b, f), getattr(p, f), "%s prop %s" % (what, f))
    # the deck, byte for byte, or the refusal of emit
    if hasattr(s.emit_err, "id"):
        check_err(r.emit_exc, s.emit_err, what + " emit")
        assert r.text == "" and is_empty(s.text)
    else:
        assert r.emit_exc is None, "%s: emit refused: %s" % (what, r.emit_exc)
        assert r.text == txt(s.text), "%s: deck text differs" % what
    assert r.chain == txt(s.chain), "%s: print_chain text differs" % what


@pytest.mark.needs_macos
def test_decks_load_and_trace(runs):
    """The 27 decks the engine loaded in MATLAB (the one with a GridFile is not loaded): loaded at model size 128 and
    traced to the last element; the element count and the number of rays equal the record's."""
    from pymacos.design import session
    from pymacos.design.system import _load_rx
    m = session.macos(128)
    n = 0
    for s, r in zip(SCRIPTS, runs):
        if not hasattr(s.load, "ok"):
            assert "GridFile=" in r.text or r.text == "", txt(s.name)
            continue
        assert s.load.ok
        _load_rx(r.path)
        nelt = int(m.num_elt())
        with session.quiet():
            _rms, nrays, _npts = m.trace_rays(nelt)
        assert nelt == int(s.load.nElt), "%s: nElt %d vs MATLAB %d" % (txt(s.name), nelt, int(s.load.nElt))
        assert int(nrays) == int(s.load.nRays), "%s: nRays %d vs MATLAB %d" % (txt(s.name), int(nrays), int(s.load.nRays))
        n += 1
    assert n == TOTALS["loaded"]
