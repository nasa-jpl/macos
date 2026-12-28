"""Step D4: rx_blocks and append_rx against MATLAB's stored decks (ref/d4/decks) and counts (ref/d4/d4_ref.mat)."""
import os
import shutil

import numpy as np
import pytest
import scipy.io

from pymacos.design import session
from pymacos.design.errors import DesignError
from pymacos.design.rxtext import append_rx, rx_blocks

REFDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref", "d4")
DECKS = os.path.join(REFDIR, "decks")
REF = scipy.io.loadmat(os.path.join(REFDIR, "d4_ref.mat"), squeeze_me=True, struct_as_record=False)["REF"]
CASES = list(REF.ap.cases)


def _is_assert(s):
    return isinstance(s.errmsg, str) and s.errmsg == "assert"


def _kwargs(s):
    kw = {}
    for nm, v in zip(np.atleast_1d(s.opt_names), np.atleast_1d(s.opt_values)):
        kw[str(nm)] = v if isinstance(v, str) else int(v)
    return kw


def _run(s, tmp_path):
    return append_rx(os.path.join(DECKS, s.base), os.path.join(DECKS, s.add), str(tmp_path / s.out), **_kwargs(s))


def byte_diff(path, ref_path):
    """None when the two files are the same bytes, else the first differing offset (or the length difference)."""
    with open(path, "rb") as f:
        a = f.read()
    with open(ref_path, "rb") as f:
        b = f.read()
    if a == b:
        return None
    for i, (x, y) in enumerate(zip(a, b)):
        if x != y:
            return i
    return min(len(a), len(b))


def _engine_counts(path):
    m = session.macos(256)                      # one size for all the D4 files (see test_d4_firstorder.py)
    with session.quiet():
        n = m.load(path)
        _, nr, _ = m.trace_rays(n)
        _pos, _dir, _opl, ok, okp = m.getRayInfo(int(nr))
    return int(n), int(nr), int(np.sum(np.asarray(ok, bool).ravel() & np.asarray(okp, bool).ravel()))


@pytest.mark.parametrize("s", CASES, ids=[s.name for s in CASES])
def test_d4_append_rx_text_matches_matlab(s, tmp_path):
    if np.size(s.err) > 0:
        with pytest.raises(DesignError) as e:
            _run(s, tmp_path)
        assert e.value.identifier == s.err
    elif _is_assert(s):
        with pytest.raises(ValueError) as e:
            _run(s, tmp_path)
        assert not isinstance(e.value, DesignError)
    else:
        info = _run(s, tmp_path)
        assert byte_diff(str(tmp_path / s.out), os.path.join(DECKS, s.out)) is None
        for k in ("n_base", "n_add", "n_out"):
            assert info[k] == getattr(s.info, k)
        assert info["baseunits"] == s.info.baseunits
        assert os.path.basename(info["out"]) == s.info.out


@pytest.mark.needs_macos
@pytest.mark.parametrize("s", [c for c in CASES if np.size(c.err) == 0 and not _is_assert(c)],
                         ids=lambda s: s.name)
def test_d4_append_rx_traces_like_matlab(s, tmp_path):
    _run(s, tmp_path)
    n, nr, npass = _engine_counts(str(tmp_path / s.out))
    assert (n, nr, npass) == (int(s.engine.n), int(s.engine.nRays), int(s.engine.npass))


@pytest.mark.needs_macos
def test_d4_base_deck_traces_like_matlab():
    n, nr, npass = _engine_counts(os.path.join(DECKS, "ap_tel.in"))
    assert (n, nr, npass) == (int(REF.ap.base.n), int(REF.ap.base.nRays), int(REF.ap.base.npass))


def test_d4_byte_comparison_sees_one_changed_byte(tmp_path):
    s = CASES[0]
    _run(s, tmp_path)
    out = tmp_path / s.out
    assert byte_diff(str(out), os.path.join(DECKS, s.out)) is None
    data = bytearray(out.read_bytes())
    i = data.index(b"nElt=") + 8
    data[i] = ord("9") if data[i] != ord("9") else ord("8")
    out.write_bytes(bytes(data))
    assert byte_diff(str(out), os.path.join(DECKS, s.out)) is not None


def test_d4_rx_blocks_splits_a_deck():
    B = rx_blocks(os.path.join(DECKS, "ap_tel.in"), "append_rx")
    assert B["units"] == "m"
    assert len(B["elts"]) == int(REF.ap.cases[1].info.n_base)
    assert all(e.lstrip().startswith("iElt=") for e in B["elts"])
    assert B["tail"].lstrip().startswith("%") or "nOutCord" in B["tail"]
    assert not B["header"].endswith(("\n", " "))


def test_d4_append_rx_refusals(tmp_path):
    with pytest.raises(FileNotFoundError):
        append_rx(str(tmp_path / "nothing.in"), os.path.join(DECKS, "ap_back.in"), str(tmp_path / "o.in"))
    with pytest.raises(FileNotFoundError):
        append_rx(os.path.join(DECKS, "ap_tel.in"), str(tmp_path / "nothing.in"), str(tmp_path / "o.in"))
