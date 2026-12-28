"""Step D9d: prop_layout against MATLAB's stored answers (ref/d9/d9d_ref.mat, made by ref/d9/export_d9d.m).

The 13 cases are run ONCE, in the exporter's order and in one folder, because the engine keeps state from one call to
the next (the exporter ran them so); the tests then compare the pieces.  On the strict machine every comparison is `==`
and byte for byte (d9d_cases)."""
import os
import re
import tempfile

import numpy as np
import pytest

from d5_cases import strict
import d9d_cases as D
from pymacos.design import session
from pymacos.design.errors import DesignError
from pymacos.design.mltext import sprintf
import pymacos.design.prop_layout as PL
from pymacos.design.prop_layout import (convert_marker_, make_valid_name, prop_layout, render_, split_elements_, sub_,
                                  write_deck_)

pytestmark = pytest.mark.needs_macos


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    folder = tmp_path_factory.mktemp("d9d")
    D.write_fixture(folder)
    session.macos(D.MODEL)
    print(D.rule_text())
    out = {"folder": folder}
    for c in D.CASES:
        out[c.tag] = D.run_case(c, folder)
    return out


@pytest.fixture()
def geo(tmp_path):
    return D.write_fixture(tmp_path)


# ---- the 13 cases ---------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("c", D.CASES, ids=D.TAGS)
def test_case_against_matlab(c, runs):
    r = runs[c.tag]
    folder = runs["folder"]
    if np.size(c.err) > 0:                                          # a refusal
        assert r["err"] is not None, "MATLAB refuses this case (%s), the port did not" % c.err.msg
        eid = "" if np.size(c.err.id) == 0 else str(c.err.id)
        assert r["err"].identifier == eid
        assert D.scratch(D.cut_folder(str(r["err"]), folder)) == str(c.err.msg)
        return
    assert r["err"] is None, "the port refused: [%s] %s" % (r["err"].identifier, r["err"])
    info = r["info"]
    ref = c.info
    # the output deck, byte for byte
    txt = r["text"]                       # read inside the runner, straight after the case
    assert D.text_equal(txt, str(c.text)) is None, D.text_equal(txt, str(c.text))
    assert os.path.basename(info["out"]) == str(ref.out)
    assert info["nElt"] == int(ref.nElt)
    assert list(info["ix"].keys()) == list(ref.ix._fieldnames)
    assert [info["ix"][k] for k in ref.ix._fieldnames] == [int(getattr(ref.ix, k)) for k in ref.ix._fieldnames]
    assert list(info["R"].keys()) == list(ref.R._fieldnames)
    for k in ref.R._fieldnames:
        assert D.close(info["R"][k], getattr(ref.R, k)), (k, info["R"][k], getattr(ref.R, k))
    assert np.array_equal(np.asarray(info["station"]), np.atleast_1d(ref.station))
    if np.size(ref.chk) == 0:
        assert info["chk"] is None
    else:
        want = D.chk_fields(ref.chk)
        got = D.chk_fields(info["chk"])
        assert list(got.keys()) == list(want.keys())
        for k in want:
            if k in ("psf_centred",):
                assert bool(got[k]) == bool(want[k])
            elif k in ("nElt", "nRays", "nPass", "psf_row", "psf_col", "psf_centre"):
                assert int(got[k]) == int(want[k]), k
            else:
                assert D.close(got[k], want[k]), (k, got[k], want[k])
    # what it printed (the fixture's folder cut)
    pr = D.cut_folder(r["printed"], folder)
    assert D.text_equal(pr, str(c.printed), floor=D.PRINT_FLOOR) is None, D.text_equal(pr, str(c.printed), D.PRINT_FLOOR)


def test_default_output_name_is_beside_the_source(runs):
    r = runs["default_out"]
    assert r["err"] is None
    assert r["info"]["out"] == os.path.join(str(runs["folder"]), "tprop_geo_prop.in")
    assert os.path.isfile(r["info"]["out"])


@pytest.mark.parametrize("tag", ["noverify", "nf_legs"])
def test_engine_peaks_after(tag, runs):
    rec = [a for a in D.REF.after if str(a.tag) == tag]
    assert len(rec) == 1
    a = rec[0]
    got = runs[tag]["after"]
    assert got is not None
    assert got[2] == tuple(int(q) for q in np.atleast_1d(a.size))
    assert D.close(got[0], a.peak_apodizer), (got[0], a.peak_apodizer)
    assert D.close(got[1], a.peak_lyot), (got[1], a.peak_lyot)


# ---- MATLAB's tests/tPropLayout.m -----------------------------------------------------------------------------------
def _run(geo, tmp_path, verify):
    out = str(tmp_path / "tprop_prop.in")
    return prop_layout(geo, D.KINDS, out=out, model=D.MODEL, stop_name="Apodizer", verify=verify), out


def _peaks(out, info):
    m = session.engine()
    session.restart(D.MODEL)
    with session.quiet():
        m.load(out)
        m.intensity(info["ix"]["Apodizer"])
        Ia = m.intensity(info["ix"]["Apodizer"], reset_trace=False)
        Il = m.intensity(info["ix"]["Lyot"], reset_trace=False)
    return float(np.max(Ia)), float(np.max(Il))


def flip_zelt_(src, dst, eltname):
    """MATLAB's `flip_zelt_`: negate one named element's zElt, leaving everything else."""
    with open(src, "r", newline="") as fh:
        txt = fh.read()
    M = re.M | re.A
    blocks = re.split(r"(?m)^\s*iElt=", txt)
    heads = re.findall(r"(?m)^\s*iElt=", txt)
    for k in range(1, len(blocks)):
        nm = re.search(r"^\s*EltName=\s*(\S+)", blocks[k], M)
        if nm is None or nm.group(1) != eltname:
            continue
        z = re.search(r"^\s*zElt=\s*(\S+)", blocks[k], M)
        newz = sprintf("%.16E", -float(z.group(1)))
        blocks[k] = re.sub(r"^(\s*zElt=)\s*\S+", lambda mm: mm.group(1) + newz, blocks[k], count=1, flags=M)
    out = blocks[0]
    for k in range(1, len(blocks)):
        out += heads[k - 1] + blocks[k]
    with open(dst, "w", newline="") as fh:
        fh.write(out)


def test_chief_ray_and_psf_centring(geo, tmp_path):
    info, _out = _run(geo, tmp_path, True)
    assert info["chk"]["chief_max"] < 1e-9, "the diffraction deck moved the chief ray"
    assert info["chk"]["psf_centred"], "PSF peak at [%d %d], centre %d" % (
        info["chk"]["psf_row"], info["chk"]["psf_col"], info["chk"]["psf_centre"])
    assert info["R"]["FPM"] > 0
    assert info["R"]["ExitPupil"] > 0


def test_empty_quartet_is_the_identity(geo, tmp_path):
    info, out = _run(geo, tmp_path, False)
    pa, pl = _peaks(out, info)
    assert pa > 0
    assert abs(pl - pa) <= 1e-6 * abs(pa), "an EMPTY focal quartet changed the pupil: %r vs %r" % (pl, pa)


def test_the_sign_is_load_bearing(geo, tmp_path):
    info, out = _run(geo, tmp_path, False)
    pa, pl = _peaks(out, info)
    ref = pl / pa
    bad = str(tmp_path / "tprop_badsign.in")
    flip_zelt_(out, bad, "FPM_EPreturn2")
    pa2, pl2 = _peaks(bad, info)
    badratio = pl2 / pa2
    assert abs(badratio - ref) > 1e-3 * ref, "flipping EPreturn2's zElt sign did NOT disturb the round trip"


# ---- the scratch folder ---------------------------------------------------------------------------------------------
def test_scratch_folder_removed_after_success(geo, tmp_path, monkeypatch):
    sc = tmp_path / "scratch"
    sc.mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(sc))
    prop_layout(geo, D.KINDS, out=str(tmp_path / "o.in"), model=D.MODEL, stop_name="Apodizer", verify=False)
    assert os.listdir(str(sc)) == []


def test_scratch_folder_removed_after_a_refusal(geo, tmp_path, monkeypatch):
    sc = tmp_path / "scratch"
    sc.mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(sc))
    with pytest.raises(DesignError) as e:
        prop_layout(geo, D.KINDS, out=str(tmp_path / "o.in"), model=D.MODEL, stop_name="Nowhere", verify=False)
    assert e.value.identifier == "macos:design:prop_layout:stop"
    assert os.listdir(str(sc)) == []


def test_scratch_folder_is_where_the_refusal_names_it(geo, tmp_path, monkeypatch):
    sc = tmp_path / "scratch"
    sc.mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(sc))
    with pytest.raises(DesignError) as e:
        prop_layout(geo, D.KINDS, out=str(tmp_path / "o.in"), model=D.MODEL, verify=False)
    assert e.value.identifier == "macos:design:prop_layout:nostop"
    assert str(e.value).startswith("prop_layout: %s/tp" % sc)
    assert str(e.value).endswith("/fex_FPM.in declares no aperture stop, so FEX cannot find the exit pupil.  Pass "
                                 "'stop_name' (the EltName of the stop), or emit ApStop= in the deck header.")


# ---- the text operations, without the engine ------------------------------------------------------------------------
BLOCK = ("\n             iElt=  7\n          EltName=  M\n          Element=  Reflector\n            KrElt=1.5E+00\n"
         "          Surface=  Conic\n           psiElt=  0  0  1\n           VptElt=  5  5  5\n"
         "           RptElt=  5  5  5\n         PropType=  Geometric\n             zElt=1E+22\n"
         "          nECoord= -6\n")


def test_write_deck_renumbers_iElt_but_not_psiElt_and_patches_counts(tmp_path):
    p = str(tmp_path / "w.in")
    hdr = "   nElt=  3\n nGridpts=  63\n"
    write_deck_(p, hdr, [BLOCK, BLOCK], "nOutCord=  0\n", 31)
    with open(p, newline="") as fh:
        t = fh.read()
    assert t.startswith("   nElt=  2\n nGridpts=  31\n")
    assert t.count("iElt=  1\n") == 1 and t.count("iElt=  2\n") == 1
    assert t.count("psiElt=  0  0  1") == 2                       # untouched
    assert t.endswith("nOutCord=  0\n")
    write_deck_(p, hdr, [BLOCK], "nOutCord=  0\n", None)          # no ngridpts: the header's own stays
    with open(p, newline="") as fh:
        assert fh.read().startswith("   nElt=  1\n nGridpts=  63\n")


def test_sub_is_literal_and_keeps_the_rest():
    b = sub_(BLOCK, "zElt", "%.16E" % 1e22)
    assert "zElt=1.0000000000000000E+22\n" in b and "\\" not in b
    assert b.replace("zElt=1.0000000000000000E+22", "zElt=1E+22") == BLOCK
    c = convert_marker_(BLOCK, "Return", "Flat", "NF2", np.array([1.0, 2.0, 3.0]), np.array([0.0, 0.0, 1.0]),
                        -1.0e22, 1.0e22)
    assert "Element=  Reflector" not in c and "          Element=  Return\n" in c
    assert "KrElt=-1.0000000000000000E+22\n" in c and "zElt=1.0000000000000000E+22\n" in c
    v = "VptElt=  1.0000000000000000E+00  2.0000000000000000E+00  3.0000000000000000E+00\n"
    assert v in c and v.replace("Vpt", "Rpt") in c
    assert "Surface=  Flat\n" in c and "PropType=  NF2\n" in c and "VptElt=  5" not in c


def test_render_and_split_text():
    s = render_("A", "Return", "Conic", "NF1", np.array([1.0, -0.0, 3.0]), np.array([0.0, 0.0, 1.0]), -2.0, 2.0)
    assert s.startswith("\n             iElt=  0\n          EltName=  A\n")
    assert "           VptElt=  1.0000000000000000E+00  -0.0000000000000000E+00  3.0000000000000000E+00\n" in s
    assert s.endswith("             zElt=2.0000000000000000E+00\n          nECoord= -6\n")
    blocks = split_elements_("h1\nh2\n iElt= 1\na\n iElt= 2\nb\nnOutCord= 0\nt\n")
    assert blocks == ["h1\nh2\n", " iElt= 1\na\n", " iElt= 2\nb\n", "nOutCord= 0\nt\n\n"]
    with pytest.raises(DesignError):
        split_elements_("h\n")


def test_make_valid_name():
    assert make_valid_name("FPM") == "FPM"
    assert make_valid_name("for") == "xFor"
    assert make_valid_name("1a") == "x1a"
    assert make_valid_name("a-b") == "a_b"


# ---- hand tests (not compared with MATLAB) ----------------------------------------------------------------------------
def _scratch(tmp_path, monkeypatch):
    sc = tmp_path / "scratch"
    sc.mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(sc))
    return sc


def test_scratch_folder_removed_after_the_nostop_refusal(geo, tmp_path, monkeypatch):
    sc = _scratch(tmp_path, monkeypatch)
    with pytest.raises(DesignError) as e:
        prop_layout(geo, D.KINDS, out=str(tmp_path / "o.in"), model=D.MODEL, verify=False)
    assert e.value.identifier == "macos:design:prop_layout:nostop"
    assert os.listdir(str(sc)) == []


def test_scratch_folder_removed_after_a_refusal_in_the_fourth_step(geo, tmp_path, monkeypatch):
    # not compared with MATLAB: the second exit-pupil call (the reload of the output deck) is made to raise
    sc = _scratch(tmp_path, monkeypatch)
    real = PL.fex_
    calls = []

    def second_raises(rx):
        calls.append(rx)
        if len(calls) == 2:
            raise DesignError("hand:test", "second exit-pupil call refused")
        return real(rx)
    monkeypatch.setattr(PL, "fex_", second_raises)
    with pytest.raises(DesignError) as e:
        prop_layout(geo, D.KINDS, out=str(tmp_path / "o.in"), model=D.MODEL, stop_name="Apodizer", verify=False)
    assert e.value.identifier == "hand:test"
    assert len(calls) == 2 and calls[1] == str(tmp_path / "o.in")      # it was the fourth step's call
    assert os.listdir(str(sc)) == []


def test_failed_intensity_read_is_matlabs_own_failure(geo, tmp_path, monkeypatch):
    # not compared with MATLAB: MATLAB's empty `catch` leaves `chk.psf_centre` unset and its closing fprintf raises
    sc = _scratch(tmp_path, monkeypatch)
    m = session.engine()

    def boom(*a, **k):
        raise RuntimeError("intensity failed")
    monkeypatch.setattr(m, "intensity", boom)
    with pytest.raises(DesignError) as e:
        prop_layout(geo, D.KINDS, out=str(tmp_path / "o.in"), model=D.MODEL, stop_name="Apodizer", verify=True)
    assert e.value.identifier == "MATLAB:nonExistentField"
    assert os.listdir(str(sc)) == []


def test_arguments_are_checked_in_matlabs_order(geo):
    # not compared with MATLAB (the text of the `kinds` refusal is NOT PINNED)
    with pytest.raises(DesignError) as e:                         # src and model both wrong: src first
        prop_layout(5, D.KINDS, model=0)
    assert e.value.identifier == "MATLAB:validation:UnableToConvert" and "'src'" in str(e.value)
    with pytest.raises(DesignError) as e:                         # kinds and model both wrong: kinds first
        prop_layout(geo, "optic", model=0)
    assert "'kinds'" in str(e.value)
    with pytest.raises(DesignError) as e:                         # model and a missing file: model first
        prop_layout(geo + ".none", D.KINDS, model=0)
    assert e.value.identifier == "MATLAB:validators:mustBePositive"
