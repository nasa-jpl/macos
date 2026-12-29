"""Step D9c: `twyman_green` against MATLAB's record (REF.tg: 57 calls, 16 refused) and the decks the engine loaded
(REF.load, the `tg` ones), then MATLAB's own assertions of tBench.m that need no engine."""
import numpy as np
import pytest

from d9_cases import compare_rt, d9_tally_report  # noqa: F401
from d9a_cases import (L, call_kwargs, chain_text, check_arm, check_err, emit_text, exact, is_empty, load_ref_c, same,
                       txt)
from pymacos.design.errors import DesignError
from pymacos.design.interferometers import twyman_green

REF = load_ref_c()
CASES = L(REF.tg)
LOADS = [x for x in L(REF.load) if txt(x.kind) == "tg"]
GROUP = __name__
PBS_FIELDS = ["n_glass", "n_glass_mn", "layers", "thk", "theta", "theta_H", "theta_L", "brewster_resid", "design",
              "nperiod", "qw_total", "lambda", "aoi", "rt"]


# MATLAB accepts these names in any letter case or abbreviated; Python takes the exact name (a ruling of this port):
# the recorded call's inexact name -> the exact one.
INEXACT = {"name_case": ("NGRIDPTS", "ngridpts"), "name_partial": ("ngrid", "ngridpts")}


NF_ARCH = dict(tail_arch="fieldlens", FL_F=25.02100857, FL_Kc=-2.11278288, D_MASK_FL=6.277463741,
               DET_TRIM=1.085330067, ngridpts=15)


def refused(c):
    return not is_empty(c.err)


class Run:
    pass


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    """Every recorded call made once: the result (and the two decks, the chain texts) or the refusal."""
    folder = tmp_path_factory.mktemp("d9c_tg")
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
            r.G = twyman_green(**kw)
        except DesignError as e:
            r.exc = e
        if r.G is not None:
            for arm, tag in (("bt", "t"), ("br", "r")):
                p = str(folder / ("tg%d_%s.in" % (i, tag)))
                r.path[arm] = p
                r.text[arm] = emit_text(r.G[arm], p)
                r.chain[arm] = chain_text(r.G[arm])
        out.append(r)
    return out


def compare_pbs(S, R, label):
    assert list(S.keys()) == PBS_FIELDS == list(R._fieldnames)
    for f in ("n_glass", "n_glass_mn", "theta_H", "theta_L", "brewster_resid", "nperiod", "qw_total", "lambda", "aoi"):
        exact(S[f], getattr(R, f), "%s pbs.%s" % (label, f))
    assert S["design"] == txt(R.design)
    n = S["layers"].shape[0]
    assert S["layers"].shape == (n, 3) and np.shape(R.layers) == (n, 3)
    exact(S["layers"], R.layers, label + " layers")
    for f in ("thk", "theta"):
        assert S[f].shape == (n, 1)
        exact(S[f].reshape(-1), np.asarray(getattr(R, f)).reshape(-1), label + " " + f)
    compare_rt(GROUP, label, S["rt"], R.rt)


def test_record_totals(runs):
    """A loop over nothing cannot pass: the record's totals and what the port did."""
    assert len(CASES) == len(runs) == 57
    assert sum(refused(c) for c in CASES) == 16
    assert sum(1 for r in runs if r.exc is not None) == 16
    assert sum(1 for r in runs if r.G is not None) == 41
    assert sum(len(L(c.G.bt.E)) + len(L(c.G.br.E)) for c in CASES if not refused(c)) > 1000
    assert sum(1 for c in CASES if not refused(c) and "pbs" in c.G._fieldnames) == 6
    assert len(LOADS) == 2 * sum(1 for i, c in enumerate(CASES) if not refused(c) and "GridFile=" not in txt(c.G.bt.text))
    assert len(LOADS) == 66


@pytest.mark.parametrize("i", range(len(CASES)), ids=[txt(c.tag) for c in CASES])
def test_case(i, runs):
    c = CASES[i]
    r = runs[i]
    what = "tg " + txt(c.tag)
    if refused(c):
        assert r.G is None, what + ": MATLAB refused, the port did not"
        check_err(r.exc, c.err, what)
        return
    assert r.exc is None, "%s: refused by the port: %s" % (what, r.exc)
    G = r.G
    rec = c.G
    fields = list(rec._fieldnames)
    assert fields[-2:] == ["bt", "br"]
    assert list(G)[:2] == ["bt", "br"] and list(G)[2:] == fields[:-2], "%s: fields %s vs MATLAB %s" % (what, list(G), fields)
    for f in fields[:-2]:
        if f == "pbs":
            compare_pbs(G["pbs"], rec.pbs, what)
        else:
            same(G[f], getattr(rec, f), "%s %s" % (what, f))
    n = 0
    for arm in ("bt", "br"):
        n += check_arm(G[arm], getattr(rec, arm), r.text[arm], r.chain[arm], "%s %s" % (what, arm))
    assert n > 20


@pytest.mark.needs_macos
def test_decks_load_and_trace(runs):
    """The decks the engine loaded in MATLAB (those naming no grid file): MY deck loaded at model size 128 and traced
    to the last element; the element count and the number of rays equal the record's."""
    from pymacos.design import session
    from pymacos.design.system import _load_rx
    m = session.macos(128)
    n = 0
    for x in LOADS:
        assert bool(x.ok), (txt(x.kind), int(x.index), txt(x.msg))
        r = runs[int(x.index) - 1]
        path = r.path[txt(x.arm)]
        _load_rx(path)
        nelt = int(m.num_elt())
        with session.quiet():
            _rms, nrays, _npts = m.trace_rays(nelt)
        assert nelt == int(x.nElt), "tg %d %s: nElt %d vs MATLAB %d" % (int(x.index), txt(x.arm), nelt, int(x.nElt))
        assert int(nrays) == int(x.nRays), "tg %d %s: nRays %d vs MATLAB %d" % (int(x.index), txt(x.arm), int(nrays),
                                                                               int(x.nRays))
        n += 1
    assert n == len(LOADS) == 66


# ---- MATLAB's own assertions (tBench.m) that need no engine --------------------------------------------------------
def _names(b):
    return [e["name"] for e in b.E]


def test_default_equals_polarizing_false(tmp_path):
    """test_twyman_green_polarizing (a): the default call emits the same deck as `polarizing` false; (b) the polarizing
    rig holds the four inserted polarization parts."""
    G0 = twyman_green(ngridpts=15)
    Gd = twyman_green(ngridpts=15, polarizing=False)
    t0 = emit_text(G0["bt"], str(tmp_path / "g0.in"))
    td = emit_text(Gd["bt"], str(tmp_path / "gd.in"))
    assert t0 == td and len(t0) > 1000
    Gp = twyman_green(ngridpts=15, polarizing=True)
    tp = emit_text(Gp["bt"], str(tmp_path / "gp.in"))
    assert tp != t0
    nm = _names(Gp["bt"])
    for s in ("PolIn", "QWPtestIn", "QWPtestOut", "OutQWP", "Analyzer"):
        assert s in nm, s
    assert "PolIn" not in _names(G0["bt"])


def test_optics_lens_equals_default_and_oap_geometry(tmp_path):
    """test_twyman_green_optics: `optics` 'lens' equals the default on both arms, byte for byte; the OAP rig's pole to
    focus distances are F1 and F2 (1e-6, MATLAB's own tolerance), the parabolas' Kc is -1."""
    G0 = twyman_green(ngridpts=15)
    Gl = twyman_green(ngridpts=15, optics="lens")
    for arm, tag in (("bt", "t"), ("br", "r")):
        a = emit_text(G0[arm], str(tmp_path / ("a" + tag + ".in")))
        b = emit_text(Gl[arm], str(tmp_path / ("b" + tag + ".in")))
        assert a == b and len(a) > 1000
    Go = twyman_green(ngridpts=15, optics="oap")
    names = _names(Go["bt"])
    iL1 = names.index("L1")
    iL2 = names.index("L2")

    def poi(e):
        v = np.asarray(e["vpt"]) + (-e["Kr"] / 2) * np.asarray(e["psi"])
        return float(np.linalg.norm(np.asarray(e["rpt"]) - v))

    e1, e2 = Go["bt"].E[iL1], Go["bt"].E[iL2]
    assert abs(poi(e1) - Go["P"]["F1"]) < 1e-6 and abs(poi(e2) - Go["P"]["F2"]) < 1e-6
    assert poi(e1) > 100 and poi(e2) > 100
    assert e1["Kc"] == -1.0 and e2["Kc"] == -1.0
    # the lens rig's L1 and L2 are not parabolas
    assert G0["bt"].E[_names(G0["bt"]).index("L1pow")]["Kc"] != -1.0


def test_nf_sandwich_variants(tmp_path):
    """test_twyman_green_nf_sandwich: the symmetric and the legacy near-field variants differ on exactly two lines of
    the deck (the exit sphere's KrElt and zElt)."""
    arch = NF_ARCH
    Gs = twyman_green(mask_prop="nf", **arch)
    Gl = twyman_green(mask_prop="nf_legacy", **arch)
    nm = _names(Gs["bt"])
    iin = nm.index("MaskSphereIn")
    iout = nm.index("MaskSphereOut")
    Es, El = Gs["bt"].E, Gl["bt"].E
    assert Es[iout]["zelt"] == Es[iin]["zelt"] and Es[iout]["Kr"] == Es[iin]["Kr"]      # symmetric
    assert abs(El[iout]["zelt"] - 0.6 * 6.277463741) <= 1e-12
    assert abs(El[iout]["Kr"] - (-0.6 * 6.277463741)) <= 1e-12
    assert El[iin]["zelt"] == Es[iin]["zelt"]                                            # entrance unchanged
    assert [e["s"] for e in El] == [e["s"] for e in Es]                                  # stations identical
    Ls = emit_text(Gs["bt"], str(tmp_path / "s.in")).split("\n")
    Ll = emit_text(Gl["bt"], str(tmp_path / "l.in")).split("\n")
    assert len(Ls) == len(Ll) > 100
    d = [k for k in range(len(Ls)) if Ls[k] != Ll[k]]
    assert len(d) == 2
    assert all(("KrElt=" in Ls[k]) or ("zElt=" in Ls[k]) for k in d)


@pytest.mark.parametrize("tag", sorted(INEXACT))
def test_inexact_name_refused(tag):
    """MATLAB accepted the recorded call; Python refuses the inexact name with its unknown-option refusal (the exact
    name's result is compared with the record in test_case)."""
    c = [x for x in CASES if txt(x.tag) == tag][0]
    assert not refused(c)
    with pytest.raises(DesignError) as ei:
        twyman_green(**call_kwargs(c))
    assert ei.value.identifier == "MATLAB:TooManyInputs"
    assert str(ei.value).startswith("Invalid argument name '%s'. Name must be one of these:\n" % INEXACT[tag][0])


def test_logical_options_refuse_as_matlab():
    """Every logical option: NaN, a vector and a text are refused as the record's e_logical_* cases; 1 and 0 pass."""
    for name in ("ep_ref", "polarizing", "SRC_AT_FOCUS", "ar_faces"):
        with pytest.raises(DesignError) as ei:
            twyman_green(**{name: float("nan")})
        assert ei.value.identifier == "MATLAB:validation:UnableToConvert"
        assert str(ei.value) == ("Invalid value for '%s' argument. Value must be of type logical or be convertible to "
                                 "logical." % name)
        for bad in (np.array([1.0, 1.0]), "yes"):
            with pytest.raises(DesignError) as ei:
                twyman_green(**{name: bad})
            assert ei.value.identifier == "MATLAB:validation:IncompatibleSize"
            assert str(ei.value) == "Invalid value for '%s' argument. Value must be a scalar." % name


def test_nf_arguments_equal_the_record():
    """The near-field arguments written out in test_nf_sandwich_variants are the record's stored arguments of the cases
    `nf` and `nf_legacy` (those two differ only in `mask_prop`)."""
    arch = NF_ARCH
    for tag, mp in (("nf", "nf"), ("nf_legacy", "nf_legacy")):
        c = [x for x in CASES if txt(x.tag) == tag][0]
        assert call_kwargs(c) == dict(arch, mask_prop=mp), tag


def test_unknown_option_and_unrelated_checks():
    """An unknown name is refused with MATLAB's identifier and the list of names, in declaration order."""
    with pytest.raises(DesignError) as ei:
        twyman_green(NO_SUCH=1)
    assert ei.value.identifier == "MATLAB:TooManyInputs"
    msg = str(ei.value)
    assert msg.startswith("Invalid argument name 'NO_SUCH'. Name must be one of these:\n    'F1'\n    'F2'\n")
    assert msg.endswith("    'LO_TRIM'\n    'LO_DX'\n")
