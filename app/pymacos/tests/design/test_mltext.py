"""mltext against MATLAB's recorded answers (ref/mlab/mlab_text.mat).

Every recorded case is compared exactly: == on text, and `same_bits` on values (shape included, NaN meeting NaN, -0
told from +0).  Each function also has a test showing that the obvious Python way is wrong on recorded cases.  The
edge record (ref/mlab/mlab_edge.mat) is held by test_mlab_edge.py.
"""
import math
import os
import sys

import numpy as np
import pytest
import scipy.io as sio

HERE = os.path.dirname(os.path.abspath(__file__))

from pymacos.design import mltext  # noqa: E402

MAT = os.path.join(HERE, 'ref', 'mlab', 'mlab_text.mat')


def same_bits(a, b):
    """Equal to the last bit and in shape: a NaN meets a NaN (any payload), -0 is not +0."""
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    if a.shape != b.shape:
        return False
    a = np.ascontiguousarray(a).reshape(-1)
    b = np.ascontiguousarray(b).reshape(-1)
    na, nb = np.isnan(a), np.isnan(b)
    return bool(np.all(na == nb) and np.all(a.view(np.uint64)[~na] == b.view(np.uint64)[~nb]))


def _txt(x):
    a = np.asarray(x)
    return ''.join(a.ravel().tolist()) if a.size else ''


def _arg(x):
    """One sprintf argument as MATLAB had it: text as str; numbers keep shape and dtype.

    Returns None for a MATLAB string object (scipy gives an opaque void array).
    """
    if x.dtype.kind == 'U':
        return _txt(x)
    if x.dtype.kind == 'V':
        return None
    return x


@pytest.fixture(scope='module')
def rec():
    m = sio.loadmat(MAT, struct_as_record=False, mat_dtype=True)
    return {k: [s.ravel()[0] for s in m[k].ravel()]
            for k in ('colon', 'colon1', 'sp', 'm2s', 'mm')}


@pytest.fixture(scope='module')
def sp_cases(rec):
    cases = []
    unreadable = 0
    for s in rec['sp']:
        args = [_arg(x) for x in s.args.ravel()]
        if any(a is None for a in args):
            unreadable += 1
            continue
        cases.append((_txt(s.fmt), args, _txt(s.out), _txt(s.err)))
    return cases, unreadable


@pytest.fixture(scope='module')
def ranges(rec):
    out = []
    for c in rec['colon']:
        out.append((float(np.ravel(c.a)[0]), float(np.ravel(c.d)[0]),
                    float(np.ravel(c.b)[0]), np.asarray(c.v, float).ravel()))
    for c in rec['colon1']:
        out.append((float(np.ravel(c.a)[0]), None,
                    float(np.ravel(c.b)[0]), np.asarray(c.v, float).ravel()))
    return out


# ------------------------------------------------------------------ reader
def test_reader_five_cases(sp_cases):
    """The reader gives arguments as MATLAB had them (five cases by eye)."""
    cases, _ = sp_cases
    byfmt = {}
    for f, a, o, e in cases:
        byfmt.setdefault(f, []).append((a, o))
    # 1. '%d' with [] : a 0 x 0 double, not a text
    nd = [c for c in byfmt['%d'] if not isinstance(c[0][0], str)]
    a = [c for c in nd if c[1] == ''][0][0][0]
    assert a.shape == (0, 0) and a.dtype == np.float64
    assert any(isinstance(c[0][0], str) and c[0][0] == '' for c in byfmt['%d'])
    # 2. '%d' with true: a bool
    assert any(c[0][0].dtype == np.bool_ and c[1] == '1' for c in nd)
    # 3. '%g,' with a 2 x 3 matrix: shape kept, column order gives 1,4,2,5,3,6
    a, o = byfmt['%g,'][0]
    assert a[0].shape == (2, 3) and o == '1,4,2,5,3,6,'
    # 4. '%d' with int8(-5): int8 kept
    a, o = [c for c in nd if c[0][0].dtype == np.int8][0]
    assert a[0].ravel()[0] == -5 and o == '-5'
    # 5. '%s=%g; ' with 'a', 1, 'bc', 2.5: text args are str, numbers 1 x 1
    a, o = byfmt['%s=%g; '][0]
    assert a[0] == 'a' and a[2] == 'bc' and a[1].shape == (1, 1) and o == 'a=1; bc=2.5; '


# ------------------------------------------------------------------ colon
def _bits(ranges, f):
    return sum(1 for a, d, b, v in ranges
               if same_bits(f(a, d, b, len(v)), v))


def test_colon_all_recorded(ranges):
    assert len(ranges) == 700
    bad = []
    for i, (a, d, b, v) in enumerate(ranges):
        r = mltext.colon(a, b) if d is None else mltext.colon(a, d, b)
        assert r.ndim == 1
        if not same_bits(r, v):
            bad.append(i)
    assert bad == []


def test_colon_simpler_rules_are_wrong(ranges):
    """a + k*d, numpy's arange and linspace, each given MATLAB's length, miss many."""
    def kd(a, d, b, n):
        return a + np.arange(n) * (1.0 if d is None else d)

    def ar(a, d, b, n):
        step = 1.0 if d is None else d
        return np.arange(a, b + step / 2, step)

    def ls(a, d, b, n):
        return np.linspace(a, b, n) if n > 1 else np.array([a] * n)
    ok = {f.__name__: _bits(ranges, f) for f in (kd, ar, ls)}
    print('simple colon rules fit (of 700):', ok)
    # the empty ranges count as fitting for a+k*d
    assert ok['kd'] < 700 - 100
    assert ok['ar'] < 700 - 100
    assert ok['ls'] < 700 - 100


def test_colon_mid_value_rule_matters(ranges):
    """Replacing the even-n middle value by a + k*d, or by (a+c)/2 alone, loses ranges."""
    hits = {'a+kd': 0, '(a+c)/2': 0, 'a+(c-a)/2': 0, 'rule': 0}
    for a, d, b, v in ranges:
        n = len(v) - 1
        if n < 2 or n % 2:
            continue
        step = 1.0 if d is None else d
        c = v[-1]
        k = n // 2
        hits['a+kd'] += (a + k * step == v[k])
        hits['(a+c)/2'] += ((a + c) / 2 == v[k])
        hits['a+(c-a)/2'] += (a + (c - a) / 2 == v[k])
        hits['rule'] += 1
    print('middle value fits:', hits)
    assert hits['a+kd'] < hits['rule'] and hits['(a+c)/2'] < hits['rule']
    assert hits['a+(c-a)/2'] < hits['rule']


# ------------------------------------------------------------------ sprintf
def test_sprintf_all_recorded(sp_cases):
    cases, unreadable = sp_cases
    assert unreadable == 2 and len(cases) == 1060
    bad = []
    nul = 0
    for fmt, args, out, err in cases:
        assert err == ''
        got = mltext.sprintf(fmt, *args)
        # this reader (numpy's text arrays) cannot hold a NUL at the END of a text: char(0) of `%c` and `%s` of 0 ends
        # the output and reads as nothing.  MATLAB keeps it,
        # and so does sprintf; every NUL is checked by character codes in test_mlab_edge.py.
        nul += '\x00' in got
        if got.rstrip('\x00') != out:
            bad.append((fmt, got, out))
    assert bad == []
    assert nul == 12


def _naive(fmt, args):
    vals = []
    for a in args:
        if isinstance(a, np.ndarray):
            vals.extend(a.ravel(order='F').tolist())
        else:
            vals.append(a)
    f = fmt.replace('\\n', '\n').replace('\\t', '\t')
    try:
        return f % tuple(vals)
    except Exception:
        return None


def test_sprintf_python_percent_is_wrong(sp_cases):
    cases, _ = sp_cases
    wrong = [(f, a, o) for f, a, o, e in cases if _naive(f, a) != o]
    print('Python % wrong on', len(wrong), 'of', len(cases))
    assert len(wrong) > 300
    assert _naive('%g', [np.array([[float('nan')]])]) == 'nan'
    assert mltext.sprintf('%g', float('nan')) == 'NaN'
    assert mltext.sprintf('%5.3f %5.3f', float('nan'), 1.0) == '  NaN 1.000'


def test_sprintf_behaviors():
    assert mltext.sprintf('%d items', 3.5) == '3.500000e+00 items'
    assert mltext.sprintf('%d %d\\n', 1, 2, 3) == '1 2\n3 '
    assert mltext.sprintf('(0 - %g arcmin)', np.zeros((0, 0))) == '(0 -  arcmin)'
    assert mltext.sprintf('%.0f %.0f', 0.5, 2.5) == '0 2'
    with pytest.raises(ValueError):
        mltext.sprintf('%y', 1)


# ------------------------------------------------------------------ mat2str
def _p(c):
    return None if np.asarray(c.p).size == 0 else int(np.ravel(c.p)[0])


def test_mat2str_all_recorded(rec):
    assert len(rec['m2s']) == 25
    n = 0
    for c in rec['m2s']:
        x = c.x
        if isinstance(x, np.ndarray) and x.dtype.kind == 'U':
            x = _txt(x)
        assert mltext.mat2str(x) == _txt(c.out)
        n += 1
        if _p(c) is not None:
            assert mltext.mat2str(x, _p(c)) == _txt(c.outp)
            n += 1
    assert n == 25 + sum(_p(c) is not None for c in rec['m2s'])


def test_mat2str_python_repr_is_wrong(rec):
    wrong = 0
    for c in rec['m2s']:
        if isinstance(c.x, np.ndarray) and c.x.dtype.kind == 'U':
            continue
        if str(np.asarray(c.x).tolist()) != _txt(c.out):
            wrong += 1
    assert wrong >= 20
    assert mltext.mat2str(np.array([[1.5, np.nan]])) == '[1.5 NaN]'
    assert mltext.mat2str(np.zeros((1, 0))) == 'zeros(1,0)'


# ------------------------------------------------------------------ max / min
def _one(a):
    a = np.asarray(a)
    return None if a.size == 0 else float(a.ravel()[0])


def test_maxmin_all_recorded(rec):
    assert len(rec['mm']) == 13
    for c in rec['mm']:
        x = c.x
        for f, v, i in ((mltext.mmax, c.max, c.imax), (mltext.mmin, c.min, c.imin)):
            gv, gi = f(x)
            ev, ei = _one(v), _one(i)
            if ev is None:
                assert gv is None and gi is None
            else:
                assert (gv == ev) or (math.isnan(gv) and math.isnan(ev))
                assert gi == int(ei) and isinstance(gi, int)
        got = mltext.mmax0(x)
        assert got == float(np.ravel(c.maxc)[0]) and isinstance(got, float)


def test_python_max_does_not_skip_nan(rec):
    wrong = 0
    total = 0
    for c in rec['mm']:
        row = np.asarray(c.x, float).ravel().tolist()
        if not row:
            continue
        total += 1
        ev = float(np.ravel(c.max)[0])
        pm = max(row)
        if not (pm == ev or (math.isnan(pm) and math.isnan(ev))):
            wrong += 1
    print('python max wrong on', wrong, 'of', total)
    assert wrong >= 1
    assert max([float('nan'), 2.0, 3.0]) != 3.0 and mltext.mmax([float('nan'), 2.0, 3.0]) == (3.0, 3)
    assert mltext.mmin([2.0, 1.0, 1.0]) == (1.0, 2)


def test_an_empty_argument_among_others_prints_as_an_empty_field():
    """MATLAB takes an empty argument (an empty text, an empty array of any class) as one datum that prints nothing
    but its padding; the next argument goes to the next conversion.  34 recorded cases (ref/mlab/mlab_text_empty.mat,
    made by export_mlab_text_empty.m), compared by character code.  `Telescope.describe` prints an empty unit so."""
    import os
    import scipy.io as sio
    d = sio.loadmat(os.path.join(os.path.dirname(__file__), "ref", "mlab", "mlab_text_empty.mat"),
                    squeeze_me=True, struct_as_record=False, mat_dtype=True)
    n = 0
    for c in d["sp"]:
        kinds = [str(k) for k in np.atleast_1d(c.kinds)]
        if "string" in kinds:
            continue                           # MATLAB's string class is not read back from a .mat
        empties = [bool(e) for e in np.atleast_1d(c.empties)]
        raw = list(np.atleast_1d(c.args)) if len(kinds) > 1 else [c.args]
        args = []
        for k, e, a in zip(kinds, empties, raw):
            if e:
                args.append("" if k == "char" else np.zeros(0))
            else:
                args.append(str(a) if k == "char" else a)
        want = "".join(chr(int(t)) for t in np.atleast_1d(np.asarray(c.codes, dtype=float)).reshape(-1))
        assert mltext.sprintf(str(c.fmt), *args) == want, (str(c.fmt), kinds)
        n += 1
    assert n == 31
    assert mltext.sprintf("%14s|%d", "", 5) == " " * 14 + "|5"
