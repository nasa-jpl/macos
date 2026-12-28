"""Step D8a: `lens_catalog`, `Lens` (constructor, methods, `plano`, `from_iodc`, refusals) against MATLAB's record
(ref/d8/d8_ref.mat, `REF.catalog` and `REF.lens`).  Every number is compared with == (NaN places equal)."""
import math

import numpy as np
import pytest

from d8_cases import (LENS_ARGS, L, check_err, exact, f64, is_empty, lens_equal, load_ref, make_lens, txt, vec,
                      glass_list, val_same)
from pymacos.design.errors import DesignError
from pymacos.design.lens import Lens, lens_catalog

REFALL = load_ref()
CAT = REFALL.catalog
LENS = REFALL.lens


# ---- lens_catalog -------------------------------------------------------------------------------------------------
def _info_equal(info, rec, what=""):
    for k in ("part", "vendor", "source"):
        if hasattr(rec, k):
            assert info[k] == txt(getattr(rec, k)), what + k
    for k in ("efl", "bfl", "lambda_nm"):
        if hasattr(rec, k):
            exact(info[k], getattr(rec, k), what + k)
    assert info["file"].endswith(txt(rec.file))
    rows = L(rec.glass_rows)
    assert len(info["glass_rows"]) == len(rows), what
    for a, b in zip(info["glass_rows"], rows):
        assert a["name"] == txt(b.name)
        exact(a["B"], b.B)
        exact(a["C"], b.C)
        if hasattr(b, "nd"):
            exact(a["nd"], b.nd)
            assert a["source"] == txt(b.source)


def test_default_catalogue():
    parts, info = lens_catalog()
    assert parts == [str(p) for p in CAT.parts] and len(parts) == 2
    _info_equal(info, CAT.info0)
    assert len(CAT.part) == 2
    for p in CAT.part:
        Lp, ip = lens_catalog(txt(p.name))
        lens_equal(Lp, p.L, txt(p.name))
        _info_equal(ip, p.info)
    Ll, il = lens_catalog(txt(CAT.lower.name))
    lens_equal(Ll, CAT.lower.L, "lower")
    _info_equal(il, CAT.lower.info)


def test_test_catalogues(tmp_path):
    files = L(CAT.files)
    assert len(files) == 17
    n_ok = n_err = 0
    for o in files:
        f = tmp_path / txt(o.file)
        f.write_bytes(txt(o.text).encode("utf-8"))
        call = [str(c) for c in L(o.call)]
        part = call[0] if call else ""
        if is_empty(o.err):
            Lc, info = lens_catalog(part, file=str(f))
            if part:
                lens_equal(Lc, o.L, txt(o.file))
            else:
                assert Lc == [str(c) for c in L(o.L)]
            _info_equal(info, o.info, txt(o.file))
            n_ok += 1
        else:
            with pytest.raises(DesignError) as ei:
                lens_catalog(part, file=str(f))
            check_err(ei.value, o.err, (str(tmp_path),))
            n_err += 1
    assert n_ok + n_err == 17 and n_err == 7
    with pytest.raises(DesignError) as ei:
        lens_catalog("X", file=str(tmp_path / "no_such.txt"))
    check_err(ei.value, CAT.nofile, (str(tmp_path),))


# ---- Lens ---------------------------------------------------------------------------------------------------------
def test_keys():
    assert [str(k) for k in LENS.keys] == list(LENS_ARGS) and len(LENS_ARGS) == 8


@pytest.mark.parametrize("key", list(LENS_ARGS))
def test_lens_every_result(key):
    o = getattr(LENS, key)
    L_ = make_lens(key)
    lens_equal(L_, o.props, key + " props")
    exact(L_.curv(), o.curv, "curv")
    assert L_.names() == [str(s) for s in glass_list(o.names)]
    exact(L_.powered(), o.powered, "powered")
    lams = vec(o.lams)
    idx = np.atleast_2d(f64(o.index))
    if idx.shape[0] != len(lams):
        idx = idx.reshape(len(lams), -1)
    for q, lam in enumerate(lams):
        exact(L_.index(lam), idx[q], "index")
    for lam, pr in zip((587.5618, 852.11), o.paraxial):
        _paraxial_equal(L_.paraxial(lam), pr, key)
    r = vec(o.sag_r)
    sag = np.atleast_2d(f64(o.sag))
    for k in range(1, L_.N + 1):
        exact(L_.sag(k, r), sag[k - 1], "sag row %d" % k)
    exact(L_.sag(1, r.reshape(-1, 1)).reshape(-1), o.sag_col, "sag col")
    assert L_.sag(1, r.reshape(-1, 1)).shape == (len(r), 1)
    exact(L_.edge_thickness(), o.edge0, "edge0")
    exact(L_.edge_thickness(float(o.edge_s_r)), o.edge_s, "edge_s")
    exact(L_.edge_thickness(vec(o.edge_v_r)), o.edge_v, "edge_v")
    Lf = L_.flip()
    lens_equal(Lf, o.flip, key + " flip")
    _paraxial_equal(Lf.paraxial(587.5618), o.flip_paraxial, key + " flip")
    lens_equal(Lf.flip(), o.flip_flip, key + " flip_flip")
    Ls = L_.scale(2.5)
    lens_equal(Ls, o.scale, key + " scale")
    _paraxial_equal(Ls.paraxial(587.5618), o.scale_paraxial, key + " scale")
    lens_equal(L_.scale(0.1), o.scale_small, key + " scale_small")


def _paraxial_equal(P, rec, what):
    assert is_empty(rec.err), what
    o = rec.out
    assert list(P) == ["efl", "power", "bfl", "ffl", "h1", "h2", "n", "c", "z", "y", "u", "lambda_nm"]
    for k in P:
        exact(P[k], getattr(o, k), what + " paraxial " + k)


def test_plano_cases():
    cases = L(LENS.plano)
    assert len(cases) == 12
    for i, o in enumerate(cases):
        a = list(L(o.args))
        pos = [float(a[0]), float(a[1])]
        kw = {}
        for q in range(2, len(a), 2):
            kw[str(a[q])] = a[q + 1] if isinstance(a[q + 1], str) else float(a[q + 1])
        if is_empty(o.err):
            lens_equal(Lens.plano(*pos, **kw), o.L, "plano %d" % i)
        else:
            with pytest.raises(DesignError) as ei:
                Lens.plano(*pos, **kw)
            check_err(ei.value, o.err)


IODC_LI = [
    {"N": 3, "Rk": [50, -40, -120], "t": [5, 2, 95], "glass": ["N-BK7", "N-SF6", "air"], "name": "g1",
     "semidia": [12, 12, 12]},
    {"N": 3, "R": [50, 40, 0], "sgn": [1, -1, 0], "t": [5, 2, 95], "glass": ["N-BK7", 1.7, "air"], "name": "g2",
     "semidia": [12, math.nan, 12]},
    {"N": 3, "R": [50, 40, 120], "sgn": -1, "t": [5, 2, 95], "glass": ["N-BK7", 1.7, "air"], "name": "g3"},
    {"N": 2, "Rk": [], "R": np.array([[50.0], [40.0]]), "sgn": [1, -1], "t": [5, 95], "glass": ["N-BK7", "air"],
     "name": "g4", "semidia": []},
    {"N": 2, "Rk": [50, -40], "t": [5, 95], "glass": ["N-BK7", "air"]},
    {"N": 2, "R": 51.95, "sgn": [1, 0], "t": [8, math.nan], "glass": ["N-BK7", "air"], "name": "green2",
     "semidia": [], "Rk": []},
    {"N": 4, "R": 40, "sgn": [1, -1, 0, -1], "t": [6, 2, 3, 90], "glass": ["N-BK7", "N-SF6", 1.6, "air"],
     "name": "green4", "semidia": [11, 11, 10, 10]},
]


def test_from_iodc_cases():
    cases = L(LENS.iodc)
    assert len(cases) == len(IODC_LI) == 7
    n_ok = 0
    for i, (o, Li) in enumerate(zip(cases, IODC_LI)):
        if is_empty(o.err):
            lens_equal(Lens.from_iodc(Li), o.L, "iodc %d" % i)
            n_ok += 1
        else:
            with pytest.raises(DesignError) as ei:
                Lens.from_iodc(Li)
            check_err(ei.value, o.err)
    assert n_ok == 4


def _lens_call(i):
    def f_scale(s):
        return make_lens("sing").scale(s)
    return [
        lambda: Lens(R=[50]), lambda: Lens(R=[50, 0]), lambda: Lens(R=[50, -50], K=[0]),
        lambda: Lens(R=[50, -50], t=[1, 2]), lambda: Lens(R=[50, -50], t=0),
        lambda: Lens(R=[50, -50, 60], t=[1, 2]), lambda: Lens(R=[50, -50], glass=[0.9]),
        lambda: Lens(R=[50, -50], glass=[[1.5, 1.6]]), lambda: Lens(R=[50, -50], glass=[{"name": "x"}]),
        lambda: Lens(R=[50, -50], semidia=[5]), lambda: Lens(R=[50, -50], semidia=[5, -5]),
        lambda: Lens(R=[50, -50], surf_names=["a"]), lambda: Lens(R=[50, -50], glass=["NOPE"]).index(500.0),
        lambda: Lens().paraxial(500.0), lambda: f_scale(0), lambda: f_scale(-1),
        lambda: make_lens("sing").sag(3, 1.0)][i]


def test_lens_refusals():
    errs = L(LENS.errors)
    assert len(errs) == 17
    for i, e in enumerate(errs):
        with pytest.raises(DesignError) as ei:
            _lens_call(i)()
        check_err(ei.value, e)


def test_default_lens():
    lens_equal(Lens(), LENS.default, "default")


def test_flip_and_scale_leave_the_receiver_unchanged():     # not compared with MATLAB
    a = make_lens("trip")
    before = (a.R.copy(), a.K.copy(), a.t.copy(), list(a.glass), a.D, a.semidia.copy(), list(a.surf_names), a.name)
    b = a.flip()
    c = a.scale(2.0)
    assert b is not a and c is not a
    assert np.array_equal(a.R, before[0]) and np.array_equal(a.K, before[1]) and np.array_equal(a.t, before[2])
    assert a.glass == before[3] and a.D == before[4] and np.array_equal(a.semidia, before[5])
    assert a.surf_names == before[6] and a.name == before[7]
    assert not np.array_equal(b.R, a.R) and c.D == 2.0 * a.D
    b.R[0] = 1.0
    assert a.R[0] == 40.0


@pytest.mark.parametrize("key", list(LENS_ARGS))
def test_call_is_the_recorded_call(key):
    """The constructor call rebuilt here has the arguments the record stores: the same names in the same order, the same
    values."""
    val_same(LENS_ARGS[key], getattr(LENS, key).args, key)


def test_flip_scale_and_constructor_share_nothing():            # not compared with MATLAB
    """A Lens is a value: a change made to a glass row of the flipped, the scaled or the constructor's own input does not
    reach the lens they came from."""
    row = {"name": "ROW", "B": np.array([1.4, 0.16, 1.27]), "C": np.array([0.01, 0.055, 119.0])}
    a = Lens(R=[80.0, -60.0, 90.0], t=[4.0, 3.0], glass=[row, "N-BK7"], D=30.0)
    row["B"][0] = 9.0
    assert a.glass[0]["B"][0] == 1.4                              # the constructor copied the row
    for other in (a.flip(), a.scale(2.0)):
        assert other.glass is not a.glass
        for g in other.glass:
            if isinstance(g, dict):
                assert g is not a.glass[0] and g["B"] is not a.glass[0]["B"]
                g["B"][0] = 7.0
                g["name"] = "CHANGED"
        assert a.glass[0]["B"][0] == 1.4 and a.glass[0]["name"] == "ROW"
