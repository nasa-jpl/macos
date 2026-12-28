"""Step D4: macos.first_order_properties and add_exit_pupil against MATLAB's stored answers (ref/d4), and the
textbook exit pupil of a Cassegrain."""
import math
import os
import shutil

import numpy as np
import pytest
import scipy.io

from pymacos.design import session
from pymacos.design.errors import DesignError
from pymacos.design.rxtext import add_exit_pupil

REFDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref", "d4")
DECKS = os.path.join(REFDIR, "decks")
REF = scipy.io.loadmat(os.path.join(REFDIR, "d4_ref.mat"), squeeze_me=True, struct_as_record=False)["REF"]
CASES = list(REF.xp)

pytestmark = pytest.mark.needs_macos


def _num(t):
    try:
        float(t)
        return True
    except ValueError:
        return False


def line_diffs(text, ref_text):
    """Line-by-line differences between a deck text and MATLAB's: the same number of lines; on each line the same
    keyword (text left of the first '=') and the same words; each number to abs(a-b) <= 1e-9*abs(b) +
    1e-12*max(1, largest size of a number on that line in MATLAB's file).  Returns a list of text."""
    a, b = text.splitlines(), ref_text.splitlines()
    out = []
    if len(a) != len(b):
        out.append(f"line count {len(a)} vs {len(b)}")
    for i, (x, y) in enumerate(zip(a, b)):
        kx, ex, vx = x.partition("=")
        ky, ey, vy = y.partition("=")
        if kx.strip() != ky.strip() or bool(ex) != bool(ey):
            out.append(f"line {i + 1}: keyword {kx.strip()!r} vs {ky.strip()!r}")
            continue
        tx, ty = vx.split(), vy.split()
        if len(tx) != len(ty):
            out.append(f"line {i + 1}: {len(tx)} words vs {len(ty)}")
            continue
        size = max([1.0] + [abs(float(t)) for t in ty if _num(t)])
        for p, q in zip(tx, ty):
            if _num(p) and _num(q):
                fp, fq = float(p), float(q)
                if not (math.isfinite(fp) and math.isfinite(fq)):
                    if p != q:
                        out.append(f"line {i + 1} ({ky.strip()}): {p} vs {q}")
                elif not (abs(fp - fq) <= 1e-9 * abs(fq) + 1e-12 * size):
                    out.append(f"line {i + 1} ({ky.strip()}): {p} vs {q}")
            elif p != q:
                out.append(f"line {i + 1} ({ky.strip()}): {p!r} vs {q!r}")
    return out


def _read(path):
    with open(path, "r", newline="") as f:
        return f.read()


@pytest.fixture(scope="module")
def engine():
    # 256: the far-field fixture's ray grid is 256, and MATLAB's answers for it were made at model size 256
    # (at 128 the engine traces a coarser grid and the focal length it reports moves by 1e-6 relative).
    return session.macos(256)


def _kwargs(s):
    kw = {}
    for nm, v in zip(np.atleast_1d(s.opt_names), np.atleast_1d(s.opt_values)):
        kw[str(nm)] = float(v) if nm == "field_rad" else int(v)   # field_rad (rad) or mode / stop_elt
    return kw


def _run(s, tmp_path):
    src = os.path.join(DECKS, s.rx_in)
    if s.name == "auto_name":
        shutil.copy(src, tmp_path / s.rx_in)
        src = str(tmp_path / s.rx_in)
        out = ""
        expect = tmp_path / "cass_auto_xp.in"
    else:
        out = str(tmp_path / s.rx_out)
        expect = tmp_path / s.rx_out
    return add_exit_pupil(src, out, init=False, verbose=False, **_kwargs(s)), expect


def _near(a, b, size):
    return np.all(np.abs(np.asarray(a, float) - np.asarray(b, float)) <= 1e-9 * np.abs(b) + 1e-12 * max(1.0, size))


def info_diffs(info, ref):
    out = []
    for k in ("n_in", "n_out", "img_elt", "ep_elt", "fp_elt", "nrays_in", "nrays_out"):
        if info[k] != int(getattr(ref, k)):
            out.append(f"{k}: {info[k]} vs {getattr(ref, k)}")
    for k in ("stop", "units"):
        if info[k] != getattr(ref, k):
            out.append(f"{k}: {info[k]!r} vs {getattr(ref, k)!r}")
    if os.path.basename(info["rx_out"]) != ref.rx_out:
        out.append(f"rx_out: {info['rx_out']} vs {ref.rx_out}")
    size = float(np.max(np.abs(np.atleast_1d(ref.ep_vpt))))
    for k in ("ep_vpt", "ep_psi", "ep_radius", "chief_miss_fp"):
        if not _near(info[k], getattr(ref, k), size):
            out.append(f"{k}: {info[k]} vs {getattr(ref, k)}")
    if not (abs(info["rms_ep"] - ref.rms_ep) <= 1e-6 * abs(ref.rms_ep) + 1e-12):
        out.append(f"rms_ep: {info['rms_ep']} vs {ref.rms_ep}")
    return out


@pytest.mark.parametrize("s", CASES, ids=[s.name for s in CASES])
def test_d4_add_exit_pupil_matches_matlab(s, engine, tmp_path):
    if np.size(s.err) > 0:
        with pytest.raises(DesignError) as e:
            _run(s, tmp_path)
        assert e.value.identifier == s.err
        return
    info, out = _run(s, tmp_path)
    assert line_diffs(_read(str(out)), _read(os.path.join(DECKS, (s.rx_out if isinstance(s.rx_out, str) and s.rx_out else "cass_auto_xp.in")))) == []
    assert info_diffs(info, s.info) == []
    assert info["ep_vpt"].shape == (3,) and info["ep_psi"].shape == (3,)


def test_d4_line_comparison_sees_a_changed_pupil_radius(engine, tmp_path):
    s = next(c for c in CASES if c.name == "default")
    ref_text = _read(os.path.join(DECKS, s.rx_out))
    assert line_diffs(ref_text, ref_text) == []
    lines = ref_text.split("\n")
    ie = next(i for i, ln in enumerate(lines) if ln.strip().startswith("EltName=") and ln.split()[-1] == "ExitPupil")
    idx = next(i for i in range(ie, len(lines)) if lines[i].strip().startswith("KrElt="))   # the pupil's radius
    k, _, v = lines[idx].partition("=")
    lines[idx] = k + "=" + "%24.16E" % (float(v) * (1 + 1e-6))
    d = line_diffs("\n".join(lines), ref_text)
    assert len(d) == 1 and d[0].startswith(f"line {idx + 1} (KrElt)")


def test_d4_comparisons_see_a_nan():
    ref_text = _read(os.path.join(DECKS, "xp_default.in"))
    lines = ref_text.split("\n")
    idx = next(i for i, ln in enumerate(lines) if ln.strip().startswith("VptElt="))
    k, _, v = lines[idx].partition("=")
    toks = v.split()
    lines[idx] = k + "=" + " ".join(["NaN"] + toks[1:])
    assert line_diffs("\n".join(lines), ref_text) != []
    s = next(c for c in CASES if c.name == "default")
    info = dict(n_in=3, n_out=5, img_elt=3, ep_elt=4, fp_elt=5, nrays_in=int(s.info.nrays_in),
                nrays_out=int(s.info.nrays_out), stop=s.info.stop, units=s.info.units, rx_out=s.info.rx_out,
                ep_vpt=np.array(s.info.ep_vpt, float), ep_psi=np.array(s.info.ep_psi, float),
                ep_radius=float(s.info.ep_radius), chief_miss_fp=float(s.info.chief_miss_fp),
                rms_ep=float(s.info.rms_ep))
    assert info_diffs(info, s.info) == []
    assert info_diffs(dict(info, rms_ep=math.nan), s.info) != []
    assert info_diffs(dict(info, ep_radius=math.nan), s.info) != []


_PAIRS = [("mode0", "mode1"), ("two_mode0", "two_mode1"), ("two_big_mode0", "two_big_mode1")]


@pytest.mark.parametrize("a,b", _PAIRS)
def test_d4_matlab_answers_do_not_depend_on_the_mode(a, b):
    # MATLAB's exit pupil is bit-identical between the two finder modes in these cases, so no result shows which
    # mode the port used: the mode is tested at the call (test below), not at the result.
    ia = next(c for c in CASES if c.name == a).info
    ib = next(c for c in CASES if c.name == b).info
    assert np.array_equal(np.asarray(ia.ep_vpt, float), np.asarray(ib.ep_vpt, float))
    assert float(ia.ep_radius) == float(ib.ep_radius)


def test_d4_mode_reaches_the_finder(engine, tmp_path, monkeypatch):
    m = session.engine()
    real = m.fex
    calls = []

    def spy(*args, **kw):
        calls.append((args, kw))
        return real(*args, **kw)

    monkeypatch.setattr(m, "fex", spy)
    src = os.path.join(DECKS, "Rx_Cass_Zemax.in")
    for mode, expect in ((0, ((0,), {})), (1, ((1,), {})), (None, ((), {}))):
        calls.clear()
        add_exit_pupil(src, str(tmp_path / f"m{mode}.in"), mode=mode, init=False, verbose=False)
        assert calls == [expect], (mode, calls)


def test_d4_cassegrain_pupil_is_the_stop_image(engine, tmp_path):
    R2, D12, ZFP = -240.0, 400.0, 200.0                         # the deck, mm
    sp = 1 / (2 / R2 - 1 / D12)                                 # mirror equation
    z_ep = -D12 + sp
    radius = ZFP - z_ep
    out = str(tmp_path / "xp.in")
    info = add_exit_pupil(os.path.join(DECKS, "Rx_Cass_Zemax.in"), out, init=False, verbose=False)
    assert abs(info["ep_vpt"][2] - z_ep) < 1e-6
    assert abs(info["ep_radius"] - radius) < 1e-6
    assert math.hypot(info["ep_vpt"][0], info["ep_vpt"][1]) < 1e-9
    assert np.max(np.abs(info["ep_psi"] - np.array([0.0, 0.0, 1.0]))) < 1e-9
    assert info["nrays_out"] == info["nrays_in"]
    m = session.engine()
    with session.quiet():
        assert m.load(out) == info["n_out"]
        e3, e4, e5 = m.elt_info(3), m.elt_info(4), m.elt_info(5)
        kr3, kr4 = float(np.ravel(m.elt_kr(3))[0]), float(np.ravel(m.elt_kr(4))[0])
    assert e3["elt_id"] in (3, 8) and e4["elt_id"] in (3, 8) and e5["type"] == "FocalPlane"
    assert abs(kr3) > 1e21 and abs(kr4) < 1e21
    assert abs(kr4 + info["ep_radius"]) <= 1e-12 * info["ep_radius"]
    assert abs(info["ep_radius"] - (ZFP + D12)) / radius > 0.1      # the seed radius is 13 % off


def _close(a, b):
    a, b = float(a), float(b)
    if b == 0:
        return a == 0
    return abs(a - b) <= 1e-9 * abs(b)


def _fop_bad(p, ref):
    if set(p) != set(ref._fieldnames):
        return {"keys": (sorted(p), ref._fieldnames)}
    return {k: (p[k], getattr(ref, k)) for k in ref._fieldnames if not _close(p[k], getattr(ref, k))}


def test_d4_first_order_properties_match_matlab(engine):
    """MATLAB's sequence on ONE load of the far-field deck: properties(), properties(6), intensity(6),
    properties(6); then the second deck."""
    m = engine
    assert int(REF.fop.far_model) == 256 and session.size() >= 256
    with session.quiet():
        m.load(os.path.join(DECKS, "Rx_Cass_FarField.in"))
        p1 = m.first_order_properties()
        p2 = m.first_order_properties(6)
        m.intensity(6)
        p3 = m.first_order_properties(6)
    assert _fop_bad(p1, REF.fop.far_default) == {}
    assert _fop_bad(p2, REF.fop.far_det) == {}
    assert _fop_bad(p3, REF.fop.far_det_after_int) == {}
    with session.quiet():
        m.load(os.path.join(DECKS, "Rx_Cass_Zemax.in"))
        p4 = m.first_order_properties()
    assert _fop_bad(p4, REF.fop.cass_default) == {}
