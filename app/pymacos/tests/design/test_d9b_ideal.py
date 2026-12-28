"""Step D9b: `ideal_lens` (REF.ideal, 22 cases: 11 accepted, 11 refused) and `ideal_lens_emit` (REF.emit, 16 cases:
13 accepted, 3 refused) against MATLAB's record."""
import numpy as np
import pytest

from d9_cases import check_err, exact, load_ref, L as cell, refused, txt
from pymacos.design.errors import DesignError
from pymacos.design.ideal_lens import ideal_lens, ideal_lens_emit

R = load_ref()
IDEAL = R.ideal
EMIT = R.emit
LFIELDS = ["f", "D", "n", "type", "mode", "thickness", "name", "Rmag", "surf", "vertex_span"]
SFIELDS = ["name", "kind", "surface", "Kr", "Kc", "ap", "indref", "dz"]


def split_args(a):
    a = list(np.asarray(a, dtype=object).reshape(-1)) if np.size(a) else []
    pos = []
    while a and not isinstance(a[0], str):
        pos.append(a.pop(0))
    kw = {}
    for k in range(0, len(a), 2):
        v = a[k + 1]
        kw[str(a[k])] = str(v) if isinstance(v, str) else float(v)
    return pos, kw


def call_ideal(c):
    pos, kw = split_args(c.args)
    return ideal_lens(*[float(x) for x in pos], **kw)


@pytest.mark.parametrize("i", range(len(IDEAL)))
def test_ideal_lens(i):
    c = IDEAL[i]
    if refused(c):
        with pytest.raises(DesignError) as ei:
            call_ideal(c)
        check_err(ei.value, c.err)
        return
    S = call_ideal(c)
    Lr = c.L
    assert list(S.keys()) == LFIELDS == list(Lr._fieldnames)
    for f in LFIELDS:
        if f == "surf":
            continue
        if f in ("type", "mode", "name"):
            assert S[f] == txt(getattr(Lr, f)), f
        else:
            exact(S[f], getattr(Lr, f), f)
    ss = cell(Lr.surf)
    assert len(S["surf"]) == len(ss) == 2
    for a, b in zip(S["surf"], ss):
        assert list(a.keys()) == SFIELDS == list(b._fieldnames)
        for f in SFIELDS:
            if f in ("name", "kind", "surface"):
                assert a[f] == txt(getattr(b, f)), f
            else:
                exact(a[f], getattr(b, f), f)


def stored_lens(Lr):
    """A stored lens struct as the dict `ideal_lens` returns."""
    d = {}
    for f in Lr._fieldnames:
        v = getattr(Lr, f)
        if f == "surf":
            d[f] = [{g: (txt(getattr(s, g)) if g in ("name", "kind", "surface") else float(getattr(s, g)))
                     for g in s._fieldnames} for s in cell(v)]
        elif f in ("type", "mode", "name"):
            d[f] = txt(v)
        else:
            d[f] = float(v)
    return d


def call_emit(c):
    a = list(np.asarray(c.args, dtype=object).reshape(-1))
    pos = []
    while a and not isinstance(a[0], str):
        pos.append(a.pop(0))
    kw = {str(a[k]): str(a[k + 1]) for k in range(0, len(a), 2)}
    pos = [np.asarray(x, dtype=float) if np.ndim(x) else float(x) for x in pos]
    return ideal_lens_emit(stored_lens(IDEAL[int(c.lens) - 1].L), *pos, **kw)


@pytest.mark.parametrize("i", range(len(EMIT)))
def test_ideal_lens_emit(i):
    c = EMIT[i]
    if refused(c):
        with pytest.raises(DesignError) as ei:
            call_emit(c)
        check_err(ei.value, c.err)
        return
    got = call_emit(c)
    assert isinstance(got, str)
    assert got == txt(c.text), (got, txt(c.text))


def test_counts():
    assert len(IDEAL) == 22 and sum(refused(c) for c in IDEAL) == 11
    assert len(EMIT) == 16 and sum(refused(c) for c in EMIT) == 3
