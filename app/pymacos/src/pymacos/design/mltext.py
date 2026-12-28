"""MATLAB's text and range built-ins, to the character and to the last bit.

Five built-ins of MATLAB R2026a (Linux) are reproduced here: the colon
operator ``a:d:b``, ``sprintf``, ``mat2str`` and the NaN-skipping ``max`` and
``min``.  A Python port of a MATLAB script must print the text MATLAB prints
and step through the values MATLAB steps through; Python's ``%`` prints
``nan`` where MATLAB prints ``NaN``, ``a + k*d`` differs from MATLAB's colon
in the last bit, and Python's ``max`` does not skip NaN.

The known answers are in ``ref/mlab/mlab_text.mat`` (made by
``ref/mlab/export_mlab_text.m``); ``tests/test_mltext.py`` compares every
recorded case exactly.  Each function says below what was measured and what
was not.  Only numpy is used.
"""
import math

import numpy as np

from .mlab import as_real

__all__ = ['colon', 'sprintf', 'mat2str', 'mmax', 'mmin', 'mmax0']

_EPS = float(np.finfo(float).eps)


# --------------------------------------------------------------------------
# colon
# --------------------------------------------------------------------------
def colon(a, d, b=None):
    """MATLAB's ``a:d:b`` (``colon(a, b)`` is ``a:b``, step 1) as a 1-D float array.

    Rule (fits all 700 recorded ranges, the 600 with a step and the 100
    without; 9 of them are empty; and the 40 edge cases of
    ``ref/mlab/mlab_edge.mat``).  With ``tol = 2*eps*max(|a|, |b|)`` and
    ``sig = sign(d)``:
      * a NaN operand gives ONE NaN (MATLAB's 1 x 1 NaN), not an empty range;
      * empty when ``d == 0`` or when the step points away from ``b``;
      * an infinite ``a`` or ``b`` (with the step pointing toward ``b``) raises
        ValueError naming ``MATLAB:pmaxsize``, the error MATLAB raises (3 of 3
        recorded cases);
      * ``n = floor((b - a)/d + 0.5)`` (MATLAB's round), reduced by one when
        ``sig*(a + n*d - b) > tol``;
      * ``c = a + n*d``, replaced by ``b`` when ``sig*(c - b) > -tol``;
      * the values are built from both ends: ``v[k] = a + k*d`` for
        ``k = 0..n//2`` and ``v[n-k] = c - k*d`` for ``k = 0..n//2``; the first
        is ``a`` itself when ``a`` and ``d`` are both whole numbers
        (``-0:1:2`` starts with -0, record ``col``; with a fractional step
        the sign of the zero start is lost as in ``a + 0*d``: ``-0:0.3:5.7``
        starts with +0, ``-0:-0.204:-4.857`` with -0, record ``colon``; only
        the step 1 is recorded among the whole ones); for an even ``n`` the
        middle value is then ``a + (c - a)/2`` when ``a`` and ``c`` are both
        positive or both negative (compared by sign, not by the product
        ``a*c``, which underflows for ends near 1e-200) and ``(a + c)/2``
        when not.
    The middle-value rule was found by fitting: ``(a + c)/2`` alone fits 671
    of the 700, ``a + (c - a)/2`` alone fits 660.  The simpler rules, given
    MATLAB's own length, fit 235 (``a + k*d``), 142 (``np.arange(a, b + d/2,
    d)``) and 159 (``np.linspace(a, b, n)``) of the 700.  Not measured: an
    infinite step (ValueError here), ranges longer than the recorded ones (at
    most 41 values), integer class operands.
    """
    if b is None:
        a, d, b = a, 1.0, d
    for v in (a, d, b):
        if isinstance(v, complex) or (isinstance(v, (np.ndarray, np.generic)) and np.asarray(v).dtype.kind == 'c'):
            raise TypeError('colon takes real numbers, not complex ones')
    a = float(a)
    d = float(d)
    b = float(b)
    if math.isnan(a) or math.isnan(d) or math.isnan(b):
        return np.full(1, np.nan)
    if d == 0.0 or (d > 0 and a > b) or (d < 0 and a < b):
        return np.zeros(0)
    if math.isinf(d):
        raise ValueError('colon with an infinite step is not measured')
    if math.isinf(a) or math.isinf(b):
        raise ValueError('MATLAB:pmaxsize: colon %r:%r:%r is too large' % (a, d, b))
    tol = 2.0 * _EPS * max(abs(a), abs(b))
    sig = 1.0 if d > 0 else -1.0
    n = int(math.floor((b - a) / d + 0.5))
    if sig * (a + n * d - b) > tol:
        n -= 1
    if n < 0:
        return np.zeros(0)
    c = a + n * d
    if sig * (c - b) > -tol:
        c = b
    v = np.empty(n + 1)
    h = n // 2
    k = np.arange(h + 1, dtype=float)
    v[:h + 1] = a + k * d
    if a == math.floor(a) and d == math.floor(d):
        v[0] = a                                   # a whole range keeps the sign of a zero start: -0:1:2 begins -0
    v[n - h:] = c - k[::-1] * d
    if n % 2 == 0:
        same_sign = (a > 0 and c > 0) or (a < 0 and c < 0)
        v[h] = (a + (c - a) / 2.0) if same_sign else (a + c) / 2.0
    return v


# --------------------------------------------------------------------------
# sprintf
# --------------------------------------------------------------------------
_ESC = {'n': '\n', 't': '\t', '\\': '\\', 'r': '\r', 'a': '\a', 'b': '\b',
        'f': '\f', 'v': '\v', '"': '"', "'": "'"}


_HEX = '0123456789abcdefABCDEF'


def _parse(fmt):
    """Split a format into ('lit', text) and ('conv', dict) tokens."""
    toks = []
    lit = []
    i = 0
    n = len(fmt)
    while i < n:
        ch = fmt[i]
        if ch == '\\' and i + 1 < n and fmt[i + 1] == 'x' and i + 2 < n and fmt[i + 2] in _HEX:
            k = i + 2                              # \xHH: one or two hexadecimal digits (record: \x41 is A)
            while k < n and k < i + 4 and fmt[k] in _HEX:
                k += 1
            lit.append(chr(int(fmt[i + 2:k], 16)))
            i = k
            continue
        if ch == '\\' and i + 1 < n and fmt[i + 1] in '01234567':
            k = i + 1                              # \NNN: one to three octal digits (record: \101 is A)
            while k < n and k < i + 4 and fmt[k] in '01234567':
                k += 1
            lit.append(chr(int(fmt[i + 1:k], 8)))
            i = k
            continue
        if ch == '\\' and i + 1 < n and fmt[i + 1] in _ESC:
            lit.append(_ESC[fmt[i + 1]])
            i += 2
            continue
        if ch != '%':
            lit.append(ch)
            i += 1
            continue
        if i + 1 < n and fmt[i + 1] == '%':
            lit.append('%')
            i += 2
            continue
        j = i + 1
        num = None
        k = j
        while k < n and fmt[k].isdigit():
            k += 1
        if k < n and k > j and fmt[k] == '$':
            num = int(fmt[j:k])
            j = k + 1
        flags = ''
        while j < n and fmt[j] in '-+ 0#':
            flags += fmt[j]
            j += 1
        width = ''
        if j < n and fmt[j] == '*':
            width = '*'
            j += 1
        else:
            while j < n and fmt[j].isdigit():
                width += fmt[j]
                j += 1
        prec = None
        if j < n and fmt[j] == '.':
            j += 1
            if j < n and fmt[j] == '*':
                prec = '*'
                j += 1
            else:
                prec = ''
                while j < n and fmt[j].isdigit():
                    prec += fmt[j]
                    j += 1
                if prec == '':
                    prec = '0'
        sub = ''
        lenmod = ''
        while j < n and fmt[j] in 'lhLqjztb':
            if fmt[j] in 'bt':
                sub = fmt[j]                       # %bx: the bits of the double; %tx: of the single
            else:
                lenmod += fmt[j]
            j += 1
        if j >= n or fmt[j] not in 'diuxXoeEfgGcs':
            raise ValueError('sprintf: bad conversion in %r' % fmt)
        if lit:
            toks.append(('lit', ''.join(lit)))
            lit = []
        toks.append(('conv', dict(num=num, flags=flags, width=width,
                                  prec=prec, conv=fmt[j], sub=sub, lenmod=lenmod)))
        i = j + 1
    if lit:
        toks.append(('lit', ''.join(lit)))
    return toks


def _scalar(x):
    """A numpy or Python scalar as float, or int for integer and logical."""
    if isinstance(x, (bool, np.bool_)):
        return int(x)
    if isinstance(x, (int, np.integer)):
        return int(x)
    return float(x)


_EMPTY = object()                      # an empty argument: one datum that prints as nothing (padding kept)


def _flatten(args):
    """The arguments as a list of items: str, number, list of numbers, or `_EMPTY` for an empty argument."""
    items = []
    for a in args:
        if isinstance(a, str):
            items.append(a if a else _EMPTY)
            continue
        arr = np.asarray(a)
        if arr.dtype.kind == 'c':
            raise TypeError('sprintf takes real numbers, not complex ones')
        if arr.dtype.kind in 'US':
            s = ''.join(arr.ravel(order='F').tolist())
            items.append(s if s else _EMPTY)
            continue
        flat = [_scalar(v) for v in arr.ravel(order='F')]
        if len(flat) == 1:
            items.append(flat[0])
        elif flat:
            items.append(flat)
        else:
            items.append(_EMPTY)
    if all(it is _EMPTY for it in items):
        return []                      # no data at all: the format is printed once, every conversion empty
    return items


def _is_char(v):
    return (not isinstance(v, str) and not math.isnan(v) and not math.isinf(v)
            and float(v) == math.floor(v) and 0 <= v <= 65535)


def _take(items, conv):
    """Next datum for a conversion: a str, a number, or `_EMPTY`."""
    head = items[0]
    if head is _EMPTY:
        items.pop(0)
        return head
    if isinstance(head, str):
        if conv == 's':
            items.pop(0)
            return head
        ch, rest = head[0], head[1:]
        if rest:
            items[0] = rest
        else:
            items.pop(0)
        return ch if conv == 'c' else ord(ch)
    if isinstance(head, list):
        if conv == 's' and all(_is_char(v) for v in head):
            items.pop(0)
            return ''.join(chr(int(v)) for v in head)
        v = head.pop(0)
        if len(head) == 1:
            items[0] = head[0]
        return v
    items.pop(0)
    return head


def _pad(text, spec, zero=False):
    w = int(spec['width']) if spec['width'] not in ('', '*') else 0
    if len(text) >= w:
        return text
    if '-' in spec['flags']:
        return text + ' ' * (w - len(text))
    if zero and '0' in spec['flags']:
        return '0' * (w - len(text)) + text
    return ' ' * (w - len(text)) + text


def _pyspec(spec, conv, prec=True):
    p = '' if (spec['prec'] is None or not prec) else '.' + spec['prec']
    return '%' + spec['flags'] + spec['width'] + p + conv


def _fmt_int(spec, conv, iv):
    """C's integer conversion of the int `iv` (>= 0 unless conv is d or i): sign from ``+`` and space for d and i
    only (MATLAB ignores them under %u %x %X %o), precision as a minimum of digits (``%.0d`` of 0 is empty), ``#``
    giving a leading 0 under %o and 0x under %x, ``0`` flag padding between sign and digits."""
    flags = spec['flags']
    prec = None if spec['prec'] is None else int(spec['prec'])
    w = int(spec['width']) if spec['width'] not in ('', '*') else 0
    mag = abs(iv)
    if conv in 'diu':
        digits = str(mag)
    elif conv == 'o':
        digits = '%o' % mag
    else:
        digits = ('%x' if conv == 'x' else '%X') % mag
    if prec is not None:
        digits = '' if (prec == 0 and mag == 0) else digits.zfill(prec)
    prefix = ''
    if conv in 'di':
        prefix = '-' if iv < 0 else ('+' if '+' in flags else (' ' if ' ' in flags else ''))
    if '#' in flags:
        if conv == 'o' and not digits.startswith('0'):
            digits = '0' + digits
        elif conv in 'xX' and mag != 0:
            prefix = '0x' if conv == 'x' else '0X'
    body = prefix + digits
    if len(body) < w:
        if '-' in flags:
            body = body + ' ' * (w - len(body))
        elif '0' in flags and prec is None:
            body = prefix + '0' * (w - len(body)) + digits
        else:
            body = ' ' * (w - len(body)) + body
    return body


def _bits(v, sub):
    """The IEEE bits of the double (b) or of the single (t) nearest `v`, as an unsigned integer."""
    if sub == 'b':
        return int(np.asarray(float(v), dtype=np.float64).view(np.uint64))
    with np.errstate(over='ignore'):
        return int(np.asarray(float(v), dtype=np.float64).astype(np.float32).view(np.uint32))


def _one(spec, v):
    """Format one datum (str or number) under one conversion."""
    conv = spec['conv']
    if spec['sub']:
        if conv not in 'xXou':
            raise ValueError('sprintf: %%%s%s is not measured' % (spec['sub'], conv))
        return _fmt_int(spec, conv, _bits(v, spec['sub']))
    if spec['lenmod'] and conv in 'eEfgG':
        return ''                                  # MATLAB: %lf and the like print nothing (record)
    if isinstance(v, str):
        if conv == 's' and spec['prec'] is not None:
            v = v[:int(spec['prec'])]
        return _pad(v, spec)
    if isinstance(v, float) and (math.isnan(v) or math.isinf(v)):
        if math.isnan(v):
            t = 'NaN'
        elif v < 0:
            t = '-Inf'
        else:
            t = '+Inf' if '+' in spec['flags'] else (
                ' Inf' if ' ' in spec['flags'] else 'Inf')
        return _pad(t, spec)
    if conv in 'sc':
        if _is_char(v):
            return _pad(chr(int(v)), spec)
        return _pyspec(spec, 'e', prec=False) % float(v)
    if conv in 'diuxXo':
        whole = isinstance(v, int) or float(v) == math.floor(v)
        big = abs(v) >= 2.0 ** 63
        if whole and not big and not (conv in 'uxXo' and v < 0):
            return _fmt_int(spec, conv, int(v))
        return _pyspec(spec, 'e') % float(v)
    return _pyspec(spec, conv) % float(v)


def _resolve_star(spec, items):
    spec = dict(spec)
    for key in ('width', 'prec'):
        if spec[key] == '*':
            v = _take(items, 'd')
            v = int(v)
            if key == 'width':
                spec['width'] = str(abs(v))        # a negative width is its magnitude, right-justified (record)
            else:
                spec['prec'] = str(v) if v >= 0 else None
    return spec


def sprintf(fmt, *args):
    r"""MATLAB's ``sprintf(fmt, args...)``; raises ValueError where MATLAB errors.

    Measured on the 1,062 cases of ``ref/mlab/mlab_text.mat`` (31 conversions
    with flags and widths against 33 values, and 38 hand-picked cases; 1,060
    of them can be read from the file, two use a MATLAB ``string`` object that
    scipy cannot decode) and the 146 of ``ref/mlab/mlab_edge.mat`` (compared as
    character CODES, so that a NUL is seen).  Rules the records show, all
    implemented:
      * conversions ``%d %i %u %g %G %e %E %f %s %c %x %X %o``, flags
        ``- + space 0 #``, width, precision, ``*`` for either, ``%%``, escapes
        ``\n \t \\ \r \a \b \f \v`` in the format, ``\xHH`` (one or two
        hexadecimal digits) and ``\NNN`` (one to three octal digits: the
        record has ``\x41`` and ``\101``, both ``A``; the digit counts are
        C's, not measured); numbered ``%3$s`` takes the 3rd argument.
      * ``%d %i %u %x`` of a value that is not a whole number, is too big
        (>= 2**63), or is negative under ``%u %x``, print as ``%e`` with the
        same flags, width and precision (``%d`` of 3.5 is ``3.500000e+00``).
      * the integer conversions are C's: ``+`` and space are ignored under
        ``%u %x %X %o``; ``%#o`` of 8 is ``010``, ``%#x`` of 255 ``0xff``;
        ``%.0d`` of 0 is empty; a precision is a minimum of digits.
      * a ``*`` width that is negative is its magnitude, right-justified
        (``%*d`` with -5 and 42 is ``   42``); a negative ``*`` precision is
        left out.
      * ``%bx %bo %bu %bX`` print the bits of the double, ``%tx`` and the
        like the bits of the single (``%bx`` of 1 is ``3ff0000000000000``,
        ``%tx`` of 1 is ``3f800000``); ``%b`` or ``%t`` with another
        conversion raises ValueError (not measured).
      * a length modifier (``l h L q j z``) is ignored under ``%d %u``...
        (``%ld %lu %hd`` measured) and makes ``%lf`` print nothing (record).
      * NaN, Inf, -Inf under any conversion print as ``NaN``, ``Inf``,
        ``-Inf`` (``+Inf`` with ``+``, `` Inf`` with a space) padded to the
        width with spaces; the precision and the 0 flag are ignored.
      * ``%s`` and ``%c`` of a whole number 0..65535 print the character,
        also char(0) (the first record's reader lost a NUL at the end of an
        output; MATLAB keeps it: ``sprintf('%c', 0)`` is one character of
        code 0); of any other number they print the ``%e`` form.  A numeric
        array whose elements are all characters is taken whole by ``%s``
        (``'[%s]'`` with ``[72 105]`` gives ``[Hi]``).
      * a text under a numeric conversion is taken as its character codes,
        one per conversion; under ``%s`` it is taken whole.
      * all arguments are flattened in column order and the format is
        repeated until they are used up; a pass stops at the first
        conversion that finds no data left (the text before it is printed).
      * when there is no data at all (no argument, or only empty ones) the
        format is printed once with every conversion empty, padded to its
        width (zeros under the 0 flag).
      * an EMPTY argument among others (an empty text, an empty array of
        any class) is one datum: its conversion prints nothing but its
        padding, and the next argument goes to the next conversion
        (``sprintf('%14s|%d', '', 5)`` is 14 blanks, ``|5``; measured,
        ref/mlab/mlab_text_empty.mat, 34 cases).
    A complex argument raises TypeError.  Not measured: ``%o %X`` with flags
    beyond the records, ``*`` with several data, int64 above 2**53, the exact
    cutoff above which a whole number under ``%s`` becomes ``%e`` (the
    record has 65 -> ``A`` and 100000 -> ``1.000000e+05``; 65535 is a guess),
    ``%e`` fallback with a precision, cell arguments.
    """
    if not isinstance(fmt, str):
        raise ValueError('sprintf: the format must be text')
    toks = _parse(fmt)
    convs = [t for t in toks if t[0] == 'conv']
    out = []
    items = _flatten(args)
    if not convs:
        out.append(''.join(t[1] for t in toks))
    elif any(t[1]['num'] is not None for t in convs):
        flat = []
        for it in items:
            if it is _EMPTY:
                continue
            flat.extend(it if isinstance(it, list) else [it])
        for kind, t in toks:
            if kind == 'lit':
                out.append(t)
                continue
            if t['num'] is None or not 1 <= t['num'] <= len(flat):
                raise ValueError('sprintf: bad argument number')
            out.append(_one(t, flat[t['num'] - 1]))
    elif not items:
        for kind, t in toks:
            if kind == 'lit':
                out.append(t)
            else:
                out.append(_pad('', t, zero=True))
    else:
        done = False
        while items and not done:
            for kind, t in toks:
                if kind == 'lit':
                    out.append(t)
                    continue
                if not items:
                    done = True
                    break
                t = _resolve_star(t, items)
                if not items:
                    done = True
                    break
                v = _take(items, t['conv'])
                out.append(_pad('', t, zero=True) if v is _EMPTY else _one(t, v))
    return ''.join(out)


# --------------------------------------------------------------------------
# mat2str
# --------------------------------------------------------------------------
def _m2s_num(v, p):
    if isinstance(v, (bool, np.bool_)):
        return 'true' if v else 'false'
    v = float(v)
    if math.isnan(v):
        return 'NaN'
    if math.isinf(v):
        return 'Inf' if v > 0 else '-Inf'
    if v == 0.0:
        return '0'
    return '%.*g' % (p, v)


def mat2str(x, p=15):
    """MATLAB's ``mat2str(x)`` and ``mat2str(x, p)`` for real, logical and text x.

    Measured on the 25 recorded cases (scalars, a row, a column, matrices,
    empties of each shape, logicals, text, NaN/Inf, 15 digits by default,
    ``p`` digits when given): ``%.{p}g`` per element, rows joined by a space,
    matrix rows by ``;`` inside ``[ ]``, a 1x1 without brackets, ``[]`` for
    0x0, ``zeros(r,c)`` for another empty shape, ``true``/``false`` for
    logicals (``p`` unused), ``NaN``, ``Inf``, ``-Inf``, and -0 as ``0``
    (not ``-0``).  A text row is quoted with ``'`` (a ``'`` inside doubled).
    A Python scalar is a 1x1 and a 1-D array is a row; a column must be
    given as an (n, 1) array.  Not measured: an empty text (``""`` is from
    MATLAB's documentation), a text matrix, complex, int and single classes.
    """
    if isinstance(x, str):
        return '""' if x == '' else "'" + x.replace("'", "''") + "'"
    arr = np.asarray(x)
    if arr.dtype.kind == 'c':
        raise TypeError('mat2str takes real numbers, not complex ones')
    if arr.dtype.kind in 'US':
        return mat2str(''.join(arr.ravel().tolist()))
    if arr.ndim == 0:
        arr = arr.reshape(1, 1)
    elif arr.ndim == 1:
        arr = arr.reshape(1, -1)
    r, c = arr.shape
    if r * c == 0:
        return '[]' if (r == 0 and c == 0) else 'zeros(%d,%d)' % (r, c)
    if r * c == 1:
        return _m2s_num(arr[0, 0], p)
    rows = [' '.join(_m2s_num(arr[i, j], p) for j in range(c))
            for i in range(r)]
    return '[' + ';'.join(rows) + ']'


# --------------------------------------------------------------------------
# max / min
# --------------------------------------------------------------------------
def _vec(x):
    """x as a flat float array in column order; a complex x raises TypeError."""
    return as_real(x, 'max/min').ravel(order='F')


def _vector(x):
    """x as a flat array for max and min; a matrix (2 rows and 2 columns or more) raises ValueError: MATLAB works
    by columns there and this function does not."""
    a = as_real(x, 'max/min')
    if a.ndim >= 2 and sum(1 for t in a.shape if t > 1) > 1:
        raise ValueError('mmax/mmin take a vector; MATLAB works by columns on a matrix (shape %r)' % (a.shape,))
    return a.ravel(order='F')


def _extreme(x, big):
    v = _vector(x)
    if v.size == 0:
        return None, None
    idx = np.flatnonzero(~np.isnan(v))
    if idx.size == 0:
        return float('nan'), 1
    sub = v[idx]
    j = int(np.argmax(sub) if big else np.argmin(sub))        # the first of equal values
    return float(sub[j]), int(idx[j]) + 1


def mmax(x):
    """MATLAB's ``[m, i] = max(x)`` of a vector: ``(value, 1-based index)``.

    NaN is skipped, the first of equal values wins (``[NaN -Inf]`` gives
    ``(-Inf, 2)``), all-NaN gives ``(nan, 1)`` and an empty input
    ``(None, None)`` (MATLAB: ``[]``, ``[]``).  Measured on the 13 recorded
    vectors of ``mlab_text.mat`` and the 18 of ``mlab_edge.mat`` (rows, a
    column, NaN first, middle and last, all NaN, Inf, -Inf, ties, signed
    zeros, empty of three shapes, scalar).  A matrix (2 rows and 2 columns or
    more) raises ValueError: MATLAB works by columns there (record: 2 of the
    18 cases).
    """
    return _extreme(x, True)


def mmin(x):
    """MATLAB's ``[m, i] = min(x)`` of a vector; see :func:`mmax`."""
    return _extreme(x, False)


def mmax0(x):
    """MATLAB's ``max([0, x])`` as a float: the largest of 0 and the non-NaN
    elements of x (0.0 for an empty or all-NaN x).  Measured on the 13
    recorded vectors (the record's ``maxc``)."""
    v = _vec(x)
    v = v[~np.isnan(v)]
    return float(max(0.0, v.max())) if v.size else 0.0
