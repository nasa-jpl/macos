"""Step D5, slice 7: `Telescope.set_freeform` against MATLAB's stored answers: the three cases that waited for it
(tma_freeform in d5_emit.mat, tma_freeform_types in d5_layout.mat, tma_pole's spec_in in d5_emit.mat) and the six
refusals of REF.set_freeform_errors (d5_freeform.mat).  No engine is started."""
import numpy as np
import pytest

from d5_cases import (ALL_CASES, Diff, load_ref, load_ref_freeform, load_ref_layout, ml_str, ref_spec, resolve,
                      tma_pole_spec_in)
from pymacos.design.errors import DesignError
from pymacos.design.telescope import Telescope

REF1 = load_ref()
REF2 = load_ref_layout()
REFF = load_ref_freeform()
PFX = "macos:design:Telescope:freeform:"


def _stored(name):
    return ref_spec(REF2 if name == "tma_freeform_types" else REF1, name)


# ---- 1. the three cases whole ------------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", ["tma_freeform", "tma_freeform_types"])
def test_spec_after_set_freeform_equals_matlabs(name):
    t = ALL_CASES[name]()
    d = Diff(t.spec, _stored(name), tol=0, ignore=("rx_path",))
    assert d.out == []


def test_tma_pole_spec_in_equals_matlabs():
    """The spec made by set_freeform(2, 4:11, (1:8)*1e-9, 'type', 'Fringe') and the two edits, before the reload."""
    sp = tma_pole_spec_in()
    d = Diff(sp, ref_spec(REF1, "tma_pole", "spec_in"), tol=0, ignore=("rx_path",))
    assert d.out == []
    assert sp["elt"][1]["freeform"]["modes"].tolist() == [4, 5, 6, 7, 8, 9, 10, 11]


@pytest.mark.parametrize("name", ["tma_freeform", "tma_freeform_types", "tma_pole"])
def test_deck_after_set_freeform_equals_matlabs_text(name):
    t = resolve(ALL_CASES[name]())
    want = str((REF2 if name == "tma_freeform_types" else REF1).__getattribute__(name).txt)
    assert t.emit_() == want


def test_the_freeform_has_the_forms_of_the_spec():
    """The dict of S1's rule 2: `modes`, `coef` float (n,), `type` str, `lmon` a float (NaN when not given)."""
    t = ALL_CASES["tma_freeform_types"]()
    ff = t._spec["elt"][2]["freeform"]
    assert list(ff) == ["modes", "coef", "type", "lmon"]
    assert ff["modes"].dtype == float and ff["modes"].shape == (3,) and ff["coef"].shape == (3,)
    assert ff["coef"].tolist() == [2e-9, 0.0, -3e-9] and ff["type"] == "BornWolf"
    assert type(ff["lmon"]) is float and np.isnan(ff["lmon"])
    f1 = t._spec["elt"][0]["freeform"]                    # set_freeform(1, [11], []): coefficients zero
    assert f1["modes"].tolist() == [11.0] and f1["coef"].tolist() == [0.0] and f1["type"] == "ANSI"
    g = ALL_CASES["tma_freeform"]()._spec["elt"][1]["freeform"]
    assert g["lmon"] == 0.31 and type(g["lmon"]) is float and g["type"] == "ANSI"
    assert ALL_CASES["tma_freeform"]()._spec["elt"][0]["freeform"] is None


# ---- 2. the refusals ------------------------------------------------------------------------------------------------------
def _value(v):
    a = np.asarray(v)
    a = a.astype(float)
    return float(a) if a.ndim == 0 else a


@pytest.mark.parametrize("i", range(len(REFF.set_freeform_errors)))
def test_set_freeform_refusals(i):
    E = REFF.set_freeform_errors[i]
    args = [_value(v) for v in E.args]
    t = ALL_CASES["tma_fp"]()
    t.build("", validate=False)
    with pytest.raises(DesignError) as ei:
        t.set_freeform(*args)
    assert ei.value.identifier == ml_str(E.id), args
    assert all(e["freeform"] is None for e in t.spec["elt"])           # a refused call writes nothing


def test_the_six_refusals_are_these():
    assert [ml_str(E.id) for E in REFF.set_freeform_errors] == [
        PFX + "len", PFX + "range", PFX + "kind", "MATLAB:validators:mustBePositive",
        "MATLAB:validators:mustBeInteger", "MATLAB:validators:mustBePositive"]


# ---- 3. by hand (not yet compared with MATLAB) ----------------------------------------------------------------------------
def test_set_freeform_resolves_the_layout_first_of_an_n_mirror_telescope():
    # not yet compared with MATLAB: the stored cases all build first; TEL 1545 to 1547
    t = ALL_CASES["tma_fp"]()
    assert t.spec["elt"] == []
    t.set_freeform(2, [5, 6])
    sp = t.spec
    assert len(sp["elt"]) == 4 and sp["elt"][3]["name"] == "FP"
    assert sp["elt"][1]["freeform"]["coef"].tolist() == [0.0, 0.0]        # no coef: zeros
    assert sp["elt"][0]["freeform"] is None and sp["elt"][2]["freeform"] is None


def test_set_freeform_replaces_the_whole_figure_of_the_element():
    # not yet compared with MATLAB: TEL 1561 to 1563 write the struct whole, they do not merge modes
    t = ALL_CASES["tma_fp"]()
    t.set_freeform(3, [5, 6, 7], [1e-8, 2e-8, 3e-8], lmon=0.25)
    t.set_freeform(3, [8], [4e-8], type="Fringe")
    ff = t.spec["elt"][2]["freeform"]
    assert ff["modes"].tolist() == [8.0] and ff["coef"].tolist() == [4e-8] and ff["type"] == "Fringe"
    assert np.isnan(ff["lmon"])


def test_set_freeform_validators_of_type_and_lmon_and_row_shape():
    # not yet compared with MATLAB: the shapes of MATLAB's `arguments` block
    t = ALL_CASES["tma_fp"]()
    with pytest.raises(DesignError) as ei:
        t.set_freeform(2, [5, 6], [1.0, 2.0], lmon=[0.1, 0.2])
    assert ei.value.identifier == "MATLAB:validation:IncompatibleSize"
    with pytest.raises(DesignError) as ei:
        t.set_freeform(2, [[5], [6]])
    assert ei.value.identifier == "MATLAB:validation:IncompatibleSize"
    with pytest.raises(DesignError) as ei:
        t.set_freeform(2, [5, 6], type=3)
    assert ei.value.identifier == "MATLAB:validation:UnableToConvert"
