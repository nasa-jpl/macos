"""offner_layout against MATLAB's stored answers (ref/e2e/e2e_s2_helpers.mat, REF.offner: 53 calls)."""
import os

import numpy as np
import pytest
import scipy.io

from pymacos.design.errors import DesignError
from pymacos.design.offner import offner_layout

_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref", "e2e", "e2e_s2_helpers.mat")
REF = scipy.io.loadmat(_FILE, squeeze_me=True, struct_as_record=False)["REF"].offner
OK = [(i, c) for i, c in enumerate(REF) if np.size(c.err) == 0]
ERR = [(i, c) for i, c in enumerate(REF) if np.size(c.err) > 0]


def _same(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    return a.shape == b.shape and bool(np.all(a == b))


@pytest.mark.parametrize("i,c", OK, ids=["c%d" % i for i, _ in OK])
def test_offner_matches_matlab_exactly(i, c):
    legs, tilts, geom = offner_layout(float(c.R), float(c.h), fno=float(c.fno))
    assert _same(legs, c.legs), (legs, c.legs)
    assert _same(tilts, c.tilts), (tilts, c.tilts)
    assert sorted(geom) == sorted(c.geom._fieldnames)
    for name in c.geom._fieldnames:
        assert _same(geom[name], getattr(c.geom, name)), (name, geom[name], getattr(c.geom, name))


@pytest.mark.parametrize("i,c", ERR, ids=["c%d" % i for i, _ in ERR])
def test_offner_errors_match_matlab(i, c):
    with pytest.raises(DesignError) as e:
        offner_layout(float(c.R), float(c.h), fno=float(c.fno))
    assert e.value.identifier == str(c.err)


def test_offner_record_has_the_cases():
    assert len(REF) == 53 and len(OK) == 50 and len(ERR) == 3


def test_offner_closes_the_geometry():
    # independent of the record: 1:1 inversion, symmetric legs and tilts, tilts in degrees
    legs, tilts, geom = offner_layout(2.0, 0.3)
    assert abs(geom["I"][0] + 0.3) < 1e-12
    assert abs(legs[0] - legs[3]) < 1e-12 and abs(tilts[0] - tilts[2]) < 1e-12
    assert np.allclose(geom["inc_deg"] * 180 / np.pi, np.abs(tilts))
    assert legs.shape == (4,) and tilts.shape == (3,)


@pytest.mark.parametrize("args,kw,ident", [
    ((-1.0, 0.1), {}, "MATLAB:validators:mustBePositive"),
    ((1.0, 0.0), {}, "MATLAB:validators:mustBePositive"),
    ((1.0, float("nan")), {}, "MATLAB:validators:mustBePositive"),
    ((1.0, 0.1), {"fno": -3}, "MATLAB:validators:mustBePositive"),
    ((np.array([1.0, 2.0]), 0.1), {}, "MATLAB:validation:IncompatibleSize"),
    ((1.0, 0.5), {}, "offner_layout:ring"),
])
def test_offner_argument_checks(args, kw, ident):
    with pytest.raises(DesignError) as e:
        offner_layout(*args, **kw)
    assert e.value.identifier == ident


def test_offner_unknown_option_is_refused():
    with pytest.raises(TypeError):
        offner_layout(1.0, 0.1, foo=1)
