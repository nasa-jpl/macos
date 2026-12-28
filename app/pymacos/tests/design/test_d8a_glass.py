"""Step D8a: `glass` against MATLAB's record (ref/d8/d8_ref.mat, `REF.glass`): the engine's table, every glass at eight
wavelengths, every stored case, and the five small test tables that pin what `textscan` does with an imperfect file."""
import numpy as np
import pytest

from d8_cases import L, check_err, exact, load_ref, txt, vec
from pymacos.design.errors import DesignError
from pymacos.design.glass import glass, table_

REF = load_ref().glass


def _call(c, tmp=None):
    name = c.name
    if hasattr(name, "_fieldnames"):
        name = {"name": txt(name.name), "B": np.asarray(getattr(name, "B", []), float),
                "C": np.asarray(getattr(name, "C", []), float)}
        if not hasattr(c.name, "C"):
            del name["C"]
        if not hasattr(c.name, "B"):
            del name["B"]
    elif isinstance(name, np.ndarray):
        name = "" if name.dtype.kind == "U" else name.astype(float)
    elif isinstance(name, str):
        pass
    else:
        name = float(name)
    return name


def _check_case(c, call, extra=()):
    if isinstance(c.err, np.ndarray) and c.err.size == 0:
        n, S = call()
        exact(n, c.n, "n")
        assert np.shape(n) == np.shape(c.n) or np.size(c.n) == 1
        assert S["name"] == txt(c.S.name)
        exact(S["B"], c.S.B, "B") if np.size(c.S.B) else None
        exact(S["C"], c.S.C, "C") if np.size(c.S.C) else None
        assert np.size(S["B"]) == np.size(c.S.B)
        if txt(c.S.file) == "":
            assert S["file"] == "", S["file"]
        else:
            assert S["file"].replace("\\", "/").endswith(txt(c.S.file))
    else:
        with pytest.raises(DesignError) as ei:
            call()
        check_err(ei.value, c.err, extra)


def test_table_names_and_coefficients():
    T = table_("")
    names = [str(s) for s in REF.table.names]
    assert T["names"] == names and len(names) == 205
    assert np.array_equal(T["coef"], np.asarray(REF.table.coef, float))


def test_every_glass_at_eight_wavelengths():
    lams = vec(REF.lams)
    assert lams.size == 8
    for i, nm in enumerate(REF.table.names):
        n, _ = glass(str(nm), lams)
        assert np.array_equal(n, np.asarray(REF.n_all, float)[i]), nm


def test_stored_cases():
    cases = L(REF.cases)
    assert len(cases) == 24
    for i, c in enumerate(cases):
        if i == 22:                       # {'N-BK7'} (a cell): not a Python type; text of the assert checked below
            continue
        if i == 15:
            name = ""
        elif i == 17:
            name = np.array([1.5, 1.6])
        elif i == 18:
            name = {"name": "x", "B": np.array([1.0, 2, 3])}
        elif i == 19:
            name = {"name": "x", "B": np.array([1.0, 2]), "C": np.array([1.0, 2, 3])}
        elif i == 9:
            name = "AIR"
        else:
            name = _call(c)
        lam = np.asarray(c.lam, float)
        opts = {}
        if i == 23:
            opts = {"file": "no_such_table.txt"}
            call = lambda: glass(name, lam, **opts)  # noqa: E731
            with pytest.raises(DesignError) as ei:
                call()
            check_err(ei.value, c.err)
            continue
        if i == 5:
            lam = np.array([500.0, 600.0])
        _check_case(c, lambda: glass(name, lam), ())


def test_cell_name_is_refused():
    c = L(REF.cases)[22]
    with pytest.raises(DesignError) as ei:
        glass(["N-BK7"], 500.0)
    check_err(ei.value, c.err)


def test_case_shapes():
    # a column of wavelengths gives a column; a 2 x 2 gives a 2 x 2 (record cases 3 and 9)
    n, _ = glass("SK16", np.array([[486.1327], [587.5618], [656.2725]]))
    assert n.shape == (3, 1)
    n, _ = glass("AIR", np.array([[500.0, 600.0], [700.0, 800.0]]))
    assert n.shape == (2, 2) and np.all(n == 1)
    n, _ = glass("N-BK7", 587.5618)
    assert isinstance(n, float)


def test_small_tables(tmp_path):
    tables = L(REF.tables)
    assert len(tables) == 5
    n = 0
    for t in tables:
        assert len(L(t.cases)) == 10, txt(t.file)
        f = tmp_path / txt(t.file)
        f.write_bytes(txt(t.text).encode("latin-1"))
        for c in L(t.cases):
            name = txt(c.name) if not isinstance(c.name, str) else c.name
            _check_case(c, lambda: glass(name, float(c.lam), file=str(f)), (str(tmp_path),))
            n += 1
    assert n == 50


def test_prefix_is_not_a_match():
    with pytest.raises(DesignError) as ei:
        glass("N-BK", 587.5618)
    assert ei.value.identifier == "macos:design:glass:unknown"
