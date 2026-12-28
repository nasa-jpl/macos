"""Step D9a: hand tests of what the record cannot show (each marked `# not compared with MATLAB`): the handle
semantics, tokens left unchanged, `elt(k)`, `sketch`, and the two recorded plano singlets that write one deck."""
import copy
import os

import numpy as np
import pytest

from d9a_cases import Bench, L, load_ref, replay_all, txt
from pymacos.design.errors import DesignError

REF = load_ref()


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    return {txt(r.rec.name): r for r in replay_all(REF, str(tmp_path_factory.mktemp("d9a_hand")))}


def test_a_method_changes_its_bench():                           # not compared with MATLAB
    b = Bench("h")
    assert b.E == [] and b.path_len == 0
    i = b.add_baffle(100, 5)
    assert i == 1 and len(b.E) == 1 and b.path_len == 100 and np.array_equal(b.pos, [100, 0, 0])
    j = b.add_detector(50)
    assert j == 2 and len(b.E) == 2 and b.pos[0] == 150 and b.E[1]["s"] == 150
    b.add_mirror(10, out=[0, 1, 0])
    assert np.array_equal(b.dir, [0, 1, 0])


def test_two_benches_share_nothing():                            # not compared with MATLAB
    p = np.array([1.0, 2.0, 3.0])
    d = np.array([0.0, 0.0, 1.0])
    a = Bench("a", pos=p, dir=d)
    b = Bench("b", pos=p, dir=d)
    p[0] = 99.0
    d[2] = -1.0
    assert a.src_pos[0] == 1.0 and a.src_dir[2] == 1.0               # the arguments were copied
    assert a.src_pos is not b.src_pos and a.pos is not b.pos and a.dir is not b.dir and a.E is not b.E
    a.add_baffle(10, 1)
    assert len(a.E) == 1 and len(b.E) == 0 and b.path_len == 0 and np.array_equal(b.pos, [1, 2, 3])
    b.add_baffle(20, 1)
    pos0 = a.pos[0]
    a.E[0]["vpt"][0] = -5.0                                          # an element's vector belongs to its own bench
    assert a.pos[0] == pos0 and pos0 != -5.0                         # ... it is not the bench's point
    assert b.E[0]["vpt"][0] == 1.0 and a.pos[2] == 13.0
    a.pos[0] = 7.0                                                   # nor does a record alias the bench's point
    assert a.E[0]["vpt"][0] == -5.0 and pos0 != 7.0                  # ... the record kept its edit, not 7
    assert a.E[0]["vpt"][1] == 2.0 and b.pos[0] == 1.0
    q = a.src_pos
    a.add_baffle(1, 1)
    assert a.src_pos is q and q[0] == 1.0                            # the source is not the moving point


def test_a_token_is_not_changed_by_the_method_that_uses_it():    # not compared with MATLAB
    for meth in ("add_bs_transmit", "add_bs_reflect_return"):
        b = Bench("t")
        tok = b.plate(50, [1, 0.3, 0], thickness=6, n=1.5, name="Comp")   # the beam enters by the back face
        snap = copy.deepcopy(tok)
        n0 = len(b.E)
        getattr(b, meth)(tok)
        assert len(b.E) > n0                                         # the method did work
        assert list(tok) == list(snap)
        for k in tok:
            assert np.array_equal(tok[k], snap[k]), (meth, k)
        b.E[0]["psi"][0] = 123.0                                     # an element's vector is not the token's array
        b.E[0]["vpt"][1] = 123.0
        for k in tok:
            assert np.array_equal(tok[k], snap[k]), (meth, k, "after editing an element")
    d = Bench("d")
    cube = d.pbs_cube(40, [0, 1, 0], coat=[[2.3, 0, 0.25]], ar=[[1.38, 0, 0.25]])
    snap = copy.deepcopy(cube)
    d.add_pbs_pass(cube, mode="reflect")
    for k in cube:
        assert np.array_equal(cube[k], snap[k]), k
    assert d.E[0]["coat"] is not cube["ar"] and d.E[1]["coat"] is not cube["coat"]
    d.E[1]["psi"][0] = 123.0
    d.E[0]["coat"][0, 0] = 9.0
    for k in cube:
        assert np.array_equal(cube[k], snap[k]), k


def test_elt_is_E_k_minus_one():                                 # not compared with MATLAB
    b = Bench("e")
    b.add_baffle(10, 1, name="one")
    b.add_reference(10, "two")
    b.add_detector(10, "three")
    assert b.elt(1) is b.E[0] and b.elt(2) is b.E[1] and b.elt(3) is b.E[2]
    assert [b.elt(k)["name"] for k in (1, 2, 3)] == ["one", "two", "three"]


@pytest.mark.parametrize("key", ["e2e", "oap_f"])
def test_sketch_makes_the_figure(key, runs):                     # not compared with MATLAB
    b = runs[key].bench
    n = len(b.E)
    labels = ["z%d" % k if k % 2 else "" for k in range(1, n + 1)]
    fig = b.sketch(labels=labels, title="my title")
    ax = fig.axes[0]
    chief = [ln for ln in ax.lines if ln.get_gid() == "chief"]
    assert len(chief) == 1 and len(chief[0].get_xdata()) == n + 1
    pts = np.stack([b.src_pos] + [Bench.station(e) for e in b.E], axis=1)
    assert np.array_equal(chief[0].get_xdata(), pts[0]) and np.array_equal(chief[0].get_ydata(), pts[1])
    bars = [ln for ln in ax.lines if ln.get_gid() == "bar"]
    names = [t for t in ax.texts if t.get_gid() == "name"]
    assert len(bars) == n and len(names) == n
    for k, (bar, t) in enumerate(zip(bars, names), start=1):
        assert t.get_text().startswith("%d:%s" % (k, b.E[k - 1]["name"]))
    assert ax.get_title() == "my title"
    assert ax.get_xlabel() == "X (mm)" and ax.get_ylabel() == "Y (mm)"
    legs = [t.get_text() for t in ax.texts if t.get_gid() == "leg"]
    assert any(" = " in s for s in legs) and any(" = " not in s for s in legs)
    assert any("Source: Aperture=" in t.get_text() for t in ax.texts)
    assert runs[key].bench.sketch().axes[0].get_title() == "%s -- bench layout (XY plane)" % b.name


def test_sketch_of_an_empty_bench_is_refused():                  # not compared with MATLAB
    with pytest.raises(DesignError) as ei:
        Bench("x").sketch()
    assert ei.value.identifier == "" and str(ei.value) == "Bench.sketch: no elements."


def test_plano_optic_and_plano_lens_write_one_deck(runs):        # not compared with MATLAB (MATLAB's own tLens asserts it)
    a, b = runs["plano_optic"].text, runs["plano_lens"].text
    assert a != "" and a == b


def test_emit_cannot_write(tmp_path):                            # not compared with MATLAB
    b = Bench("w")
    b.add_baffle(10, 1)
    path = str(tmp_path / "no_such_folder" / "x.in")
    with pytest.raises(DesignError) as ei:
        b.emit(path)
    assert ei.value.identifier == "" and str(ei.value) == "Bench.emit: cannot write %s" % path
    assert not os.path.exists(path)
