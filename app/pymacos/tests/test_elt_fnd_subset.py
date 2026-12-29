"""The surface searches on a LIST of elements: elt_grating_fnd, elt_zrn_fnd,
elt_grid_fnd, elt_grp_fnd, and the api's elt_srf_ff_fnd.

The api answers with one flag per element ASKED FOR: flag j belongs to iElt(j).
Five routines stored the flag at the element's own number instead, so asking for
element 8 alone wrote entry 8 of a 1-entry array (memory outside the array: a crash,
or a wrong answer).  The veneer in turn returned the flag's position, not the Srf. ID
its docstring promises.

The full list 1..nElt hides both, so the tests here ask for less than that, or in
another order.
"""
import numpy as np
import pytest

from context import pymacos as m
from context import pymacosf90 as lib
from context import rx_path

MODEL = 128

# Rx_SaveKeys.in: a Zernike Srf. at 3, a GridData Srf. at 8; the tests add a group at 5
ZRN, GRID, GRP = 3, 8, 5
GRID_DATA = 9           # SrfType GridData
ANY_GRID = (ZRN, GRID)  # with no type given, elt_grid_fnd counts the Zernike Srf. too

# Rx_GratingConcave_air.in: a reflective grating at 2
GRATING = 2
REFLECTIVE = 1          # elt_grating_fnd's Grating ID

# the list asked for, for a surface at element s of n
LISTS = {
    'alone': lambda s, n: [s],
    'last': lambda s, n: [1, s],
    'first': lambda s, n: [s, 1],
    'all_reversed': lambda s, n: list(range(n, 0, -1)),
}


@pytest.fixture
def n_elt():
    m.init(MODEL)
    n = m.load(rx_path('Rx_SaveKeys.in'))
    m.elt_grp(GRP, [GRP, GRP + 1])
    return n


@pytest.fixture
def n_elt_grating():
    m.init(MODEL)
    return m.load(rx_path('Rx_GratingConcave_air.in'))


@pytest.fixture(params=LISTS)
def ask(request):
    return LISTS[request.param]


def test_grating(n_elt_grating, ask):
    srf, kind = m.elt_grating_fnd(ask(GRATING, n_elt_grating))
    assert list(srf) == [GRATING]
    assert list(kind) == [REFLECTIVE]


def test_zernike(n_elt, ask):
    assert list(m.elt_zrn_fnd(ask(ZRN, n_elt))) == [ZRN]


def test_grid(n_elt, ask):
    srf = ask(GRID, n_elt)
    assert list(m.elt_grid_fnd(srf)) == [s for s in srf if s in ANY_GRID]


def test_grid_of_one_type(n_elt, ask):
    assert list(m.elt_grid_fnd(ask(GRID, n_elt), GRID_DATA)) == [GRID]


def test_group(n_elt, ask):
    assert list(m.elt_grp_fnd(ask(GRP, n_elt))) == [GRP]


def test_scalar(n_elt):
    """One element as a plain integer, as the docstrings allow."""
    assert list(m.elt_zrn_fnd(ZRN)) == [ZRN]
    assert list(m.elt_grid_fnd(GRID)) == [GRID]
    assert list(m.elt_grp_fnd(GRP)) == [GRP]


def test_scalar_grating(n_elt_grating):
    assert list(m.elt_grating_fnd(GRATING)[0]) == [GRATING]


def test_not_found(n_elt):
    """A list without the surface finds nothing."""
    assert len(m.elt_zrn_fnd([1, 2])) == 0
    assert len(m.elt_grid_fnd([1, 2])) == 0
    assert len(m.elt_grp_fnd([1, 2])) == 0


def test_not_found_grating(n_elt_grating):
    assert len(m.elt_grating_fnd([1])[0]) == 0


def test_no_list(n_elt):
    """No list given: every element is searched, as before."""
    assert list(m.elt_zrn_fnd()) == [ZRN]
    assert list(m.elt_grid_fnd()) == list(ANY_GRID)
    assert list(m.elt_grid_fnd(None, GRID_DATA)) == [GRID]
    assert list(m.elt_grp_fnd()) == [GRP]


def test_no_list_grating(n_elt_grating):
    assert list(m.elt_grating_fnd()[0]) == [GRATING]


@pytest.mark.parametrize('srf, want', [
    ([4], [1]),
    ([1, 4], [0, 1]),
    ([4, 1], [1, 0]),
    ([4, 3, 2, 1], [1, 0, 0, 0]),
])
def test_freeform_flags(srf, want):
    """elt_srf_ff_fnd has no veneer that takes a list; read its flags (Rx_Coro_DM.in:
    FreeForm at 4)."""
    m.init(MODEL)
    m.load(rx_path('Rx_Coro_DM.in'))
    ok, flags = lib.api.elt_srf_ff_fnd(np.array(srf, dtype=np.int32))
    assert ok
    assert [int(f != 0) for f in flags] == want
