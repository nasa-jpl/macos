"""Elementary functions that give MATLAB's numbers to the last bit.

MATLAB's elementary functions are the classic freely distributable math library's (fdlibm 5.3), operation for
operation in IEEE double arithmetic with no fused multiply-add (`log` excepted: see its block below).  The C
library behind Python's `math` gives
another last bit in 1 to 16 percent of the cases; one unit in the last place of a number that goes into an
optimizer can change the design it finds, so a port of a MATLAB design library uses these instead.

The routines below are transcriptions of the algorithms of fdlibm 5.3 (e_hypot, e_asin, e_acos, s_atan, e_atan2,
k_sin, k_cos, k_tan, e_rem_pio2, k_rem_pio2, s_sin, s_cos, s_tan, e_exp, s_expm1, e_pow), in plain Python floats,
the high and low 32-bit words read and set with `struct`.  fdlibm's notice:

    Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
    Developed at SunSoft, a Sun Microsystems, Inc. business.
    Permission to use, copy, modify, and distribute this software is freely granted, provided that this notice
    is preserved.

Each function takes a float (or a numpy array, element by element) and returns the same kind.

Left to Python's `math`, because it already equals MATLAB in every recorded case (tests/test_mlmath.py holds them
against both records): `sqrt`,
`x**2`, `x**0.5`, `rad2deg` (`a*(180/pi)`), `deg2rad` (`a*(pi/180)`).

`log` is not Python's `math.log` (on some machines it differs from MATLAB's) nor fdlibm's: it is Arm's table-driven
log (see the block "log" below).  There is no `log10`: nothing in the library calls one.
"""
import math
import struct
from fractions import Fraction

import numpy as np

__all__ = []

_pack = struct.pack
_unpack = struct.unpack


def _words(x):
    q = _unpack('<Q', _pack('<d', x))[0]
    return (q >> 32) & 0xffffffff, q & 0xffffffff


def _hi(x):
    """High word as a signed 32-bit integer (fdlibm's __HI)."""
    h = (_unpack('<Q', _pack('<d', x))[0] >> 32) & 0xffffffff
    return h - (1 << 32) if h & 0x80000000 else h


def _lo(x):
    return _unpack('<Q', _pack('<d', x))[0] & 0xffffffff


def _from_words(h, l):
    return _unpack('<d', _pack('<Q', ((h & 0xffffffff) << 32) | (l & 0xffffffff)))[0]


def _set_hi(x, h):
    return _from_words(h, _lo(x))


def _set_lo0(x):
    """x with the low word cleared."""
    return _from_words(_hi(x), 0)


def _vec(f, name=None):
    """Make a scalar function also accept arrays (element by element)."""
    name = name or f.__name__.lstrip('_')

    def g(*args):
        args = tuple(np.asarray(a) if isinstance(a, (list, tuple)) else a for a in args)   # a list is an array
        for a in args:
            if isinstance(a, complex) or (isinstance(a, (np.ndarray, np.generic)) and a.dtype.kind == 'c'):
                raise TypeError("%s takes real numbers, not complex ones (MATLAB's result would be complex)" % name)
        if any(isinstance(a, np.ndarray) for a in args):
            b = np.broadcast_arrays(*[np.asarray(a, dtype=float) for a in args])
            out = np.empty(b[0].shape, dtype=float)
            fl = [t.ravel() for t in b]
            of = out.reshape(-1)
            for i in range(of.size):
                of[i] = f(*[float(t[i]) for t in fl])
            return out
        return f(*[float(a) for a in args])
    g.__name__ = name
    g.__qualname__ = name
    g.__doc__ = f.__doc__ or ("%s(x): fdlibm 5.3 %s, MATLAB's %s to the last bit (float or array)." % (name, name, name))
    __all__.append(name)
    return g


_INF = math.inf
_NAN = math.nan
_huge = 1.0e300
_tiny = 1.0e-300


# ---------------------------------------------------------------- hypot (e_hypot.c)
def _hypot(x, y):
    """fdlibm 5.3 e_hypot.c, except that a NaN argument gives NaN even beside an Inf (hypot(Inf, NaN) is NaN in MATLAB,
    Inf in fdlibm and C99: record `hy` of ref/mlab/mlab_edge.mat)."""
    if x != x or y != y:
        return _NAN
    ha = _hi(x) & 0x7fffffff
    hb = _hi(y) & 0x7fffffff
    if hb > ha:
        a, b = y, x
        ha, hb = hb, ha
    else:
        a, b = x, y
    a = _set_hi(a, ha)
    b = _set_hi(b, hb)
    if ha - hb > 0x3c00000:
        return a + b
    k = 0
    if ha > 0x5f300000:
        if ha >= 0x7ff00000:
            w = a + b
            if ((ha & 0xfffff) | _lo(a)) == 0:
                w = a
            if ((hb ^ 0x7ff00000) | _lo(b)) == 0:
                w = b
            return w
        ha -= 0x25800000
        hb -= 0x25800000
        k += 600
        a = _set_hi(a, ha)
        b = _set_hi(b, hb)
    if hb < 0x20b00000:
        if hb <= 0x000fffff:
            if (hb | _lo(b)) == 0:
                return a
            t1 = _from_words(0x7fd00000, 0)
            b *= t1
            a *= t1
            k -= 1022
            ha = _hi(a)
            hb = _hi(b)
            if hb > ha:
                a, b = b, a
                ha, hb = hb, ha
        else:
            ha += 0x25800000
            hb += 0x25800000
            k -= 600
            a = _set_hi(a, ha)
            b = _set_hi(b, hb)
    w = a - b
    if w > b:
        t1 = _from_words(ha, 0)
        t2 = a - t1
        w = math.sqrt(t1 * t1 - (b * (-b) - t2 * (a + t1)))
    else:
        a = a + a
        y1 = _from_words(hb, 0)
        y2 = b - y1
        t1 = _from_words(ha + 0x00100000, 0)
        t2 = a - t1
        w = math.sqrt(t1 * y1 - (w * (-w) - (t1 * y2 + t2 * b)))
    if k != 0:
        t1 = _from_words(0x3ff00000 + (k << 20), 0)
        return t1 * w
    return w


hypot = _vec(_hypot)

# ---------------------------------------------------------------- asin, acos (e_asin.c, e_acos.c)
_pio2_hi = 1.57079632679489655800e+00
_pio2_lo = 6.12323399573676603587e-17
_pio4_hi = 7.85398163397448278999e-01
_pS0 = 1.66666666666666657415e-01
_pS1 = -3.25565818622400915405e-01
_pS2 = 2.01212532134862925881e-01
_pS3 = -4.00555345006794114027e-02
_pS4 = 7.91534994289814532176e-04
_pS5 = 3.47933107596021167570e-05
_qS1 = -2.40339491173441421878e+00
_qS2 = 2.02094576023350569471e+00
_qS3 = -6.88283971605453293030e-01
_qS4 = 7.70381505559019352791e-02
_pi = 3.14159265358979311600e+00


def _outside_unit(x):
    """asin, acos, asind, acosd of an |x| > 1 (Inf included): MATLAB returns a COMPLEX number (record `inv1` of
    ref/mlab/mlab_edge.mat: asin(1.5) = 1.5708 - 0.9624i), which a real function cannot hold, and a silent NaN would
    hide the fault: ValueError.  A NaN stays NaN (MATLAB's asin(NaN) is NaN)."""
    if x != x:
        return _NAN
    raise ValueError("MATLAB's asin/acos of %r (outside [-1, 1]) is complex" % x)


def _asin(x):
    hx = _hi(x)
    ix = hx & 0x7fffffff
    if ix >= 0x3ff00000:
        if ((ix - 0x3ff00000) | _lo(x)) == 0:
            return x * _pio2_hi + x * _pio2_lo
        return _outside_unit(x)
    elif ix < 0x3fe00000:
        if ix < 0x3e400000:
            return x
        t = x * x
        p = t * (_pS0 + t * (_pS1 + t * (_pS2 + t * (_pS3 + t * (_pS4 + t * _pS5)))))
        q = 1.0 + t * (_qS1 + t * (_qS2 + t * (_qS3 + t * _qS4)))
        w = p / q
        return x + x * w
    w = 1.0 - abs(x)
    t = w * 0.5
    p = t * (_pS0 + t * (_pS1 + t * (_pS2 + t * (_pS3 + t * (_pS4 + t * _pS5)))))
    q = 1.0 + t * (_qS1 + t * (_qS2 + t * (_qS3 + t * _qS4)))
    s = math.sqrt(t)
    if ix >= 0x3FEF3333:
        w = p / q
        t = _pio2_hi - (2.0 * (s + s * w) - _pio2_lo)
    else:
        w = _set_lo0(s)
        c = (t - w * w) / (s + w)
        r = p / q
        p = 2.0 * s * r - (_pio2_lo - 2.0 * c)
        q = _pio4_hi - 2.0 * w
        t = _pio4_hi - (p - q)
    return t if hx > 0 else -t


def _acos(x):
    hx = _hi(x)
    ix = hx & 0x7fffffff
    if ix >= 0x3ff00000:
        if ((ix - 0x3ff00000) | _lo(x)) == 0:
            if hx > 0:
                return 0.0
            return _pi + 2.0 * _pio2_lo
        return _outside_unit(x)
    if ix < 0x3fe00000:
        if ix <= 0x3c600000:
            return _pio2_hi + _pio2_lo
        z = x * x
        p = z * (_pS0 + z * (_pS1 + z * (_pS2 + z * (_pS3 + z * (_pS4 + z * _pS5)))))
        q = 1.0 + z * (_qS1 + z * (_qS2 + z * (_qS3 + z * _qS4)))
        r = p / q
        return _pio2_hi - (x - (_pio2_lo - x * r))
    elif hx < 0:
        z = (1.0 + x) * 0.5
        p = z * (_pS0 + z * (_pS1 + z * (_pS2 + z * (_pS3 + z * (_pS4 + z * _pS5)))))
        q = 1.0 + z * (_qS1 + z * (_qS2 + z * (_qS3 + z * _qS4)))
        s = math.sqrt(z)
        r = p / q
        w = r * s - _pio2_lo
        return _pi - 2.0 * (s + w)
    else:
        z = (1.0 - x) * 0.5
        s = math.sqrt(z)
        df = _set_lo0(s)
        c = (z - df * df) / (s + df)
        p = z * (_pS0 + z * (_pS1 + z * (_pS2 + z * (_pS3 + z * (_pS4 + z * _pS5)))))
        q = 1.0 + z * (_qS1 + z * (_qS2 + z * (_qS3 + z * _qS4)))
        r = p / q
        w = r * s + c
        return 2.0 * (df + w)


asin = _vec(_asin)
acos = _vec(_acos)

# ---------------------------------------------------------------- atan, atan2 (s_atan.c, e_atan2.c)
_atanhi = (4.63647609000806093515e-01, 7.85398163397448278999e-01,
           9.82793723247329054082e-01, 1.57079632679489655800e+00)
_atanlo = (2.26987774529616870924e-17, 3.06161699786838301793e-17,
           1.39033110312309984516e-17, 6.12323399573676603587e-17)
_aT = (3.33333333333329318027e-01, -1.99999999998764832476e-01, 1.42857142725034663711e-01,
       -1.11111104054623557880e-01, 9.09088713343650656196e-02, -7.69187620504482999495e-02,
       6.66107313738753120669e-02, -5.83357013379057348645e-02, 4.97687799461593236017e-02,
       -3.65315727442169155270e-02, 1.62858201153657823623e-02)


def _atan(x):
    hx = _hi(x)
    ix = hx & 0x7fffffff
    if ix >= 0x44100000:
        if ix > 0x7ff00000 or (ix == 0x7ff00000 and _lo(x) != 0):
            return x + x
        if hx > 0:
            return _atanhi[3] + _atanlo[3]
        return -_atanhi[3] - _atanlo[3]
    if ix < 0x3fdc0000:
        if ix < 0x3e200000:
            return x
        i = -1
    else:
        x = abs(x)
        if ix < 0x3ff30000:
            if ix < 0x3fe60000:
                i = 0
                x = (2.0 * x - 1.0) / (2.0 + x)
            else:
                i = 1
                x = (x - 1.0) / (x + 1.0)
        else:
            if ix < 0x40038000:
                i = 2
                x = (x - 1.5) / (1.0 + 1.5 * x)
            else:
                i = 3
                x = -1.0 / x
    z = x * x
    w = z * z
    s1 = z * (_aT[0] + w * (_aT[2] + w * (_aT[4] + w * (_aT[6] + w * (_aT[8] + w * _aT[10])))))
    s2 = w * (_aT[1] + w * (_aT[3] + w * (_aT[5] + w * (_aT[7] + w * _aT[9]))))
    if i < 0:
        return x - x * (s1 + s2)
    z = _atanhi[i] - ((x * (s1 + s2) - _atanlo[i]) - x)
    return -z if hx < 0 else z


_pi_o_4 = 7.8539816339744827900E-01
_pi_o_2 = 1.5707963267948965580E+00
_pi_lo = 1.2246467991473531772E-16


def _atan2(y, x):
    hx = _hi(x)
    ix = hx & 0x7fffffff
    lx = _lo(x)
    hy = _hi(y)
    iy = hy & 0x7fffffff
    ly = _lo(y)
    if (ix | ((lx | -lx) >> 31) & 1) > 0x7ff00000 or (iy | ((ly | -ly) >> 31) & 1) > 0x7ff00000:
        return x + y
    if ((hx - 0x3ff00000) | lx) == 0:
        return _atan(y)
    m = ((hy >> 31) & 1) | ((hx >> 30) & 2)
    if (iy | ly) == 0 and (ix | lx) == 0:
        return 0.0                                  # MATLAB: +0 for the four sign pairs (fdlibm: 0, -0, pi, -pi)
    if (iy | ly) == 0:
        if m < 2:
            return y
        if m == 2:
            return _pi + _tiny
        return -_pi - _tiny
    if (ix | lx) == 0:
        return -_pi_o_2 - _tiny if hy < 0 else _pi_o_2 + _tiny
    if ix == 0x7ff00000:
        if iy == 0x7ff00000:
            return (_pi_o_4 + _tiny, -_pi_o_4 - _tiny, 3.0 * _pi_o_4 + _tiny, -3.0 * _pi_o_4 - _tiny)[m]
        return (0.0, -0.0, _pi + _tiny, -_pi - _tiny)[m]
    if iy == 0x7ff00000:
        return -_pi_o_2 - _tiny if hy < 0 else _pi_o_2 + _tiny
    k = (iy - ix) >> 20
    if k > 60:
        z = _pi_o_2 + 0.5 * _pi_lo
    elif hx < 0 and k < -60:
        z = 0.0
    else:
        z = _atan(abs(y / x))
    if m == 0:
        return z
    if m == 1:
        return -z
    if m == 2:
        return _pi - (z - _pi_lo)
    return (z - _pi_lo) - _pi


atan = _vec(_atan)
atan2 = _vec(_atan2)

# ---------------------------------------------------------------- sin, cos, tan (k_sin, k_cos, k_tan, e_rem_pio2)
_S1 = -1.66666666666666324348e-01
_S2 = 8.33333333332248946124e-03
_S3 = -1.98412698298579493134e-04
_S4 = 2.75573137070700676789e-06
_S5 = -2.50507602534068634195e-08
_S6 = 1.58969099521155010221e-10
_C1 = 4.16666666666666019037e-02
_C2 = -1.38888888888741095749e-03
_C3 = 2.48015872894767294178e-05
_C4 = -2.75573143513906633035e-07
_C5 = 2.08757232129817482790e-09
_C6 = -1.13596475577881948265e-11
_T = (3.33333333333334091986e-01, 1.33333333333201242699e-01, 5.39682539762260521377e-02,
      2.18694882948595424599e-02, 8.86323982359930005737e-03, 3.59207910759131235356e-03,
      1.45620945432529025516e-03, 5.88041240820264096874e-04, 2.46463134818469906812e-04,
      7.81794442939557092300e-05, 7.14072491382608190305e-05, -1.85586374855275456654e-05,
      2.59073051863633712884e-05)


def _kernel_sin(x, y, iy):
    ix = _hi(x) & 0x7fffffff
    if ix < 0x3e400000:
        if int(x) == 0:
            return x
    z = x * x
    v = z * x
    r = _S2 + z * (_S3 + z * (_S4 + z * (_S5 + z * _S6)))
    if iy == 0:
        return x + v * (_S1 + z * r)
    return x - ((z * (0.5 * y - v * r) - y) - v * _S1)


def _kernel_cos(x, y):
    ix = _hi(x) & 0x7fffffff
    if ix < 0x3e400000:
        if int(x) == 0:
            return 1.0
    z = x * x
    r = z * (_C1 + z * (_C2 + z * (_C3 + z * (_C4 + z * (_C5 + z * _C6)))))
    if ix < 0x3FD33333:
        return 1.0 - (0.5 * z - (z * r - x * y))
    if ix > 0x3fe90000:
        qx = 0.28125
    else:
        qx = _from_words(ix - 0x00200000, 0)
    hz = 0.5 * z - qx
    a = 1.0 - qx
    return a - (hz - (z * r - x * y))


_pio4 = 7.85398163397448278999e-01
_pio4lo = 3.06161699786838301793e-17


def _kernel_tan(x, y, iy):
    hx = _hi(x)
    ix = hx & 0x7fffffff
    if ix < 0x3e300000:
        if int(x) == 0:
            if ((ix | _lo(x)) | (iy + 1)) == 0:
                return 1.0 / abs(x)
            if iy == 1:
                return x
            w = x + y
            z = _set_lo0(w)
            v = y - (z - x)
            a = -1.0 / w
            t = _set_lo0(a)
            s = 1.0 + t * z
            return t + a * (s + t * v)
    if ix >= 0x3FE59428:
        if hx < 0:
            x = -x
            y = -y
        z = _pio4 - x
        w = _pio4lo - y
        x = z + w
        y = 0.0
    z = x * x
    w = z * z
    r = _T[1] + w * (_T[3] + w * (_T[5] + w * (_T[7] + w * (_T[9] + w * _T[11]))))
    v = z * (_T[2] + w * (_T[4] + w * (_T[6] + w * (_T[8] + w * (_T[10] + w * _T[12])))))
    s = z * x
    r = y + z * (s * (r + v) + y)
    r += _T[0] * s
    w = x + r
    if ix >= 0x3FE59428:
        v = float(iy)
        return float(1 - ((hx >> 30) & 2)) * (v - 2.0 * (x - (w * w / (w + v) - r)))
    if iy == 1:
        return w
    z = _set_lo0(w)
    v = r - (z - x)
    a = -1.0 / w
    t = _set_lo0(a)
    s = 1.0 + t * z
    return t + a * (s + t * v)


_two_over_pi = (
    0xA2F983, 0x6E4E44, 0x1529FC, 0x2757D1, 0xF534DD, 0xC0DB62,
    0x95993C, 0x439041, 0xFE5163, 0xABDEBB, 0xC561B7, 0x246E3A,
    0x424DD2, 0xE00649, 0x2EEA09, 0xD1921C, 0xFE1DEB, 0x1CB129,
    0xA73EE8, 0x8235F5, 0x2EBB44, 0x84E99C, 0x7026B4, 0x5F7E41,
    0x3991D6, 0x398353, 0x39F49C, 0x845F8B, 0xBDF928, 0x3B1FF8,
    0x97FFDE, 0x05980F, 0xEF2F11, 0x8B5A0A, 0x6D1F6D, 0x367ECF,
    0x27CB09, 0xB74F46, 0x3F669E, 0x5FEA2D, 0x7527BA, 0xC7EBE5,
    0xF17B3D, 0x0739F7, 0x8A5292, 0xEA6BFB, 0x5FB11F, 0x8D5D08,
    0x560330, 0x46FC7B, 0x6BABF0, 0xCFBC20, 0x9AF436, 0x1DA9E3,
    0x91615E, 0xE61B08, 0x659985, 0x5F14A0, 0x68408D, 0xFFD880,
    0x4D7327, 0x310606, 0x1556CA, 0x73A8C9, 0x60E27B, 0xC08C6B,
)
_PIo2 = (1.57079625129699707031e+00, 7.54978941586159635335e-08, 5.39030252995776476554e-15,
         3.28200341580791294123e-22, 1.27065575308067607349e-29, 1.22933308981111328932e-36,
         2.73370053816464559624e-44, 2.16741683877804819444e-51)
_two24 = 1.67772160000000000000e+07
_twon24 = 5.96046447753906250000e-08
_init_jk = (2, 3, 4, 6)


def _kernel_rem_pio2(x, e0, nx, prec):
    """k_rem_pio2.c: x is the list of nx 24-bit pieces of the argument, e0 the exponent of x[0]."""
    ipio2 = _two_over_pi
    jk = _init_jk[prec]
    jp = jk
    jx = nx - 1
    jv = (e0 - 3) // 24 if e0 - 3 >= 0 else -((-(e0 - 3)) // 24)    # C division truncates toward zero
    if jv < 0:
        jv = 0
    q0 = e0 - 24 * (jv + 1)
    f = [0.0] * (jx + jk + 1 + 20)
    j = jv - jx
    m = jx + jk
    for i in range(m + 1):
        f[i] = 0.0 if j < 0 else float(ipio2[j])
        j += 1
    q = [0.0] * (jk + 1 + 20)
    for i in range(jk + 1):
        fw = 0.0
        for j in range(jx + 1):
            fw += x[j] * f[jx + i - j]
        q[i] = fw
    jz = jk
    iq = [0] * (jk + 1 + 20)
    while True:
        i = 0
        j = jz
        z = q[jz]
        while j > 0:
            fw = float(int(_twon24 * z))
            iq[i] = int(z - _two24 * fw)
            z = q[j - 1] + fw
            i += 1
            j -= 1
        z = math.ldexp(z, q0)
        z -= 8.0 * math.floor(z * 0.125)
        n = int(z)
        z -= float(n)
        ih = 0
        if q0 > 0:
            i = iq[jz - 1] >> (24 - q0)
            n += i
            iq[jz - 1] -= i << (24 - q0)
            ih = iq[jz - 1] >> (23 - q0)
        elif q0 == 0:
            ih = iq[jz - 1] >> 23
        elif z >= 0.5:
            ih = 2
        carry = 0
        if ih > 0:
            n += 1
            for i in range(jz):
                j = iq[i]
                if carry == 0:
                    if j != 0:
                        carry = 1
                        iq[i] = 0x1000000 - j
                else:
                    iq[i] = 0xffffff - j
            if q0 > 0:
                if q0 == 1:
                    iq[jz - 1] &= 0x7fffff
                elif q0 == 2:
                    iq[jz - 1] &= 0x3fffff
            if ih == 2:
                z = 1.0 - z
                if carry != 0:
                    z -= math.ldexp(1.0, q0)
        if z == 0.0:
            j = 0
            for i in range(jz - 1, jk - 1, -1):
                j |= iq[i]
            if j == 0:
                k = 1
                while iq[jk - k] == 0:
                    k += 1
                for i in range(jz + 1, jz + k + 1):
                    f[jx + i] = float(ipio2[jv + i])
                    fw = 0.0
                    for j in range(jx + 1):
                        fw += x[j] * f[jx + i - j]
                    q[i] = fw
                jz += k
                continue
        break
    if z == 0.0:
        jz -= 1
        q0 -= 24
        while iq[jz] == 0:
            jz -= 1
            q0 -= 24
    else:
        z = math.ldexp(z, -q0)
        if z >= _two24:
            fw = float(int(_twon24 * z))
            iq[jz] = int(z - _two24 * fw)
            jz += 1
            q0 += 24
            iq[jz] = int(fw)
        else:
            iq[jz] = int(z)
    fw = math.ldexp(1.0, q0)
    for i in range(jz, -1, -1):
        q[i] = fw * float(iq[i])
        fw *= _twon24
    fq = [0.0] * (jz + 1)
    for i in range(jz, -1, -1):
        fw = 0.0
        k = 0
        while k <= jp and k <= jz - i:
            fw += _PIo2[k] * q[i + k]
            k += 1
        fq[jz - i] = fw
    # prec == 2 (double): compress fq into y
    fw = 0.0
    for i in range(jz, -1, -1):
        fw += fq[i]
    y0 = fw if ih == 0 else -fw
    fw = fq[0] - fw
    for i in range(1, jz + 1):
        fw += fq[i]
    y1 = fw if ih == 0 else -fw
    return n & 7, y0, y1


_invpio2 = 6.36619772367581382433e-01
_pio2_1 = 1.57079632673412561417e+00
_pio2_1t = 6.07710050650619224932e-11
_pio2_2 = 6.07710050630396597660e-11
_pio2_2t = 2.02226624879595063154e-21
_pio2_3 = 2.02226624871116645580e-21
_pio2_3t = 8.47842766036889956997e-32
_npio2_hw = (
    0x3FF921FB, 0x400921FB, 0x4012D97C, 0x401921FB, 0x401F6A7A, 0x4022D97C, 0x4025FDBB, 0x402921FB,
    0x402C463A, 0x402F6A7A, 0x4031475C, 0x4032D97C, 0x40346B9C, 0x4035FDBB, 0x40378FDB, 0x403921FB,
    0x403AB41B, 0x403C463A, 0x403DD85A, 0x403F6A7A, 0x40407E4C, 0x4041475C, 0x4042106C, 0x4042D97C,
    0x4043A28C, 0x40446B9C, 0x404534AC, 0x4045FDBB, 0x4046C6CB, 0x40478FDB, 0x404858EB, 0x404921FB)


def _rem_pio2(x):
    """e_rem_pio2.c: returns (n, y0, y1) with x = n*pi/2 + y0 + y1, |y0| <= pi/4."""
    hx = _hi(x)
    ix = hx & 0x7fffffff
    if ix <= 0x3fe921fb:
        return 0, x, 0.0
    if ix < 0x4002d97c:
        if hx > 0:
            z = x - _pio2_1
            if ix != 0x3ff921fb:
                y0 = z - _pio2_1t
                y1 = (z - y0) - _pio2_1t
            else:
                z -= _pio2_2
                y0 = z - _pio2_2t
                y1 = (z - y0) - _pio2_2t
            return 1, y0, y1
        z = x + _pio2_1
        if ix != 0x3ff921fb:
            y0 = z + _pio2_1t
            y1 = (z - y0) + _pio2_1t
        else:
            z += _pio2_2
            y0 = z + _pio2_2t
            y1 = (z - y0) + _pio2_2t
        return -1, y0, y1
    if ix <= 0x413921fb:
        t = abs(x)
        n = int(t * _invpio2 + 0.5)
        fn = float(n)
        r = t - fn * _pio2_1
        w = fn * _pio2_1t
        if n < 32 and ix != _npio2_hw[n - 1]:
            y0 = r - w
        else:
            j = ix >> 20
            y0 = r - w
            i = j - ((_hi(y0) >> 20) & 0x7ff)
            if i > 16:
                t = r
                w = fn * _pio2_2
                r = t - w
                w = fn * _pio2_2t - ((t - r) - w)
                y0 = r - w
                i = j - ((_hi(y0) >> 20) & 0x7ff)
                if i > 49:
                    t = r
                    w = fn * _pio2_3
                    r = t - w
                    w = fn * _pio2_3t - ((t - r) - w)
                    y0 = r - w
        y1 = (r - y0) - w
        if hx < 0:
            return -n, -y0, -y1
        return n, y0, y1
    if ix >= 0x7ff00000:
        return 0, x - x, x - x
    lx = _lo(x)
    e0 = (ix >> 20) - 1046
    z = _from_words(ix - (e0 << 20), lx)
    tx = [0.0, 0.0, 0.0]
    for i in range(2):
        tx[i] = float(int(z))
        z = (z - tx[i]) * _two24
    tx[2] = z
    nx = 3
    while tx[nx - 1] == 0.0:
        nx -= 1
    n, y0, y1 = _kernel_rem_pio2(tx, e0, nx, 2)
    if hx < 0:
        return -n, -y0, -y1
    return n, y0, y1


def _sin(x):
    ix = _hi(x) & 0x7fffffff
    if ix <= 0x3fe921fb:
        return _kernel_sin(x, 0.0, 0)
    if ix >= 0x7ff00000:
        return x - x
    n, y0, y1 = _rem_pio2(x)
    n &= 3
    if n == 0:
        return _kernel_sin(y0, y1, 1)
    if n == 1:
        return _kernel_cos(y0, y1)
    if n == 2:
        return -_kernel_sin(y0, y1, 1)
    return -_kernel_cos(y0, y1)


def _cos(x):
    ix = _hi(x) & 0x7fffffff
    if ix <= 0x3fe921fb:
        return _kernel_cos(x, 0.0)
    if ix >= 0x7ff00000:
        return x - x
    n, y0, y1 = _rem_pio2(x)
    n &= 3
    if n == 0:
        return _kernel_cos(y0, y1)
    if n == 1:
        return -_kernel_sin(y0, y1, 1)
    if n == 2:
        return -_kernel_cos(y0, y1)
    return _kernel_sin(y0, y1, 1)


def _tan(x):
    ix = _hi(x) & 0x7fffffff
    if ix <= 0x3fe921fb:
        return _kernel_tan(x, 0.0, 1)
    if ix >= 0x7ff00000:
        return x - x
    n, y0, y1 = _rem_pio2(x)
    return _kernel_tan(y0, y1, 1 - ((n & 1) << 1))


sin = _vec(_sin)
cos = _vec(_cos)
tan = _vec(_tan)

# ---------------------------------------------------------------- exp (e_exp.c)
_ln2HI = (6.93147180369123816490e-01, -6.93147180369123816490e-01)
_ln2LO = (1.90821492927058770002e-10, -1.90821492927058770002e-10)
_halF = (0.5, -0.5)
_invln2 = 1.44269504088896338700e+00
_P1 = 1.66666666666666019037e-01
_P2 = -2.77777777770155933842e-03
_P3 = 6.61375632143793436117e-05
_P4 = -1.65339022054652515390e-06
_P5 = 4.13813679705723846039e-08
_o_threshold = 7.09782712893383973096e+02
_u_threshold = -7.45133219101941108420e+02
_twom1000 = 9.33263618503218878990e-302


def _exp(x):
    hx = _hi(x)
    xsb = (hx >> 31) & 1
    hx &= 0x7fffffff
    if hx >= 0x40862E42:
        if hx >= 0x7ff00000:
            if ((hx & 0xfffff) | _lo(x)) != 0:
                return x + x
            return x if xsb == 0 else 0.0
        if x > _o_threshold:
            return _INF
        if x < _u_threshold:
            return 0.0
    if hx >= 0x3fd62e42:                            # fdlibm: `>`.  MATLAB reduces from the high word 0x3fd62e42 on
        if hx < 0x3FF0A2B2:
            hi = x - _ln2HI[xsb]
            lo = _ln2LO[xsb]
            k = 1 - xsb - xsb
        else:
            k = int(_invln2 * x + _halF[xsb])
            t = float(k)
            hi = x - t * _ln2HI[0]
            lo = t * _ln2LO[0]
        x = hi - lo
    elif hx < 0x3e300000:
        return 1.0 + x
    else:
        k = 0
        hi = lo = 0.0
    t = x * x
    c = x - t * (_P1 + t * (_P2 + t * (_P3 + t * (_P4 + t * _P5))))
    if k == 0:
        return 1.0 - ((x * c) / (c - 2.0) - x)
    y = 1.0 - ((lo - (x * c) / (2.0 - c)) - hi)
    if k >= -1021:
        return _from_words(_hi(y) + (k << 20), _lo(y))
    y = _from_words(_hi(y) + ((k + 1000) << 20), _lo(y))
    return y * _twom1000


exp = _vec(_exp)


# ---------------------------------------------------------------- expm1 (s_expm1.c)
_Q1 = -3.33333333333331316428e-02
_Q2 = 1.58730158725481460165e-03
_Q3 = -7.93650757867487942473e-05
_Q4 = 4.00821782732936239552e-06
_Q5 = -2.01099218183624371326e-07


def _expm1(x):
    hx = _hi(x)
    xsb = hx & 0x80000000
    hx &= 0x7fffffff
    if hx >= 0x4043687A:
        if hx >= 0x40862E42:
            if hx >= 0x7ff00000:
                if ((hx & 0xfffff) | _lo(x)) != 0:
                    return x + x
                return x if xsb == 0 else -1.0
            if x > _o_threshold:
                return _INF
        if xsb != 0:
            if x + _tiny < 0.0:
                return _tiny - 1.0
    c = 0.0
    if hx > 0x3fd62e42:
        if hx < 0x3FF0A2B2:
            if xsb == 0:
                hi = x - _ln2HI[0]
                lo = _ln2LO[0]
                k = 1
            else:
                hi = x + _ln2HI[0]
                lo = -_ln2LO[0]
                k = -1
        else:
            k = int(_invln2 * x + (0.5 if xsb == 0 else -0.5))
            t = float(k)
            hi = x - t * _ln2HI[0]
            lo = t * _ln2LO[0]
        x = hi - lo
        c = (hi - x) - lo
    elif hx < 0x3c900000:
        return x
    else:
        k = 0
    hfx = 0.5 * x
    hxs = x * hfx
    r1 = 1.0 + hxs * (_Q1 + hxs * (_Q2 + hxs * (_Q3 + hxs * (_Q4 + hxs * _Q5))))
    t = 3.0 - r1 * hfx
    e = hxs * ((r1 - t) / (6.0 - x * t))
    if k == 0:
        return x - (x * e - hxs)
    e = x * (e - c) - c
    e -= hxs
    if k == -1:
        return 0.5 * (x - e) - 0.5
    if k == 1:
        if x < -0.25:
            return -2.0 * (e - (x + 0.5))
        return 1.0 + 2.0 * (x - e)
    if k <= -2 or k > 56:
        y = 1.0 - (e - x)
        if k == 1024:
            y = y * 2.0 * 8.98846567431158e307
        else:
            y = _from_words(_hi(y) + (k << 20), _lo(y))
        return y - 1.0
    t = 1.0
    if k < 20:
        t = _from_words(0x3ff00000 - (0x200000 >> k), 0)
        y = t - (e - x)
        y = _from_words(_hi(y) + (k << 20), _lo(y))
    else:
        t = _from_words((0x3ff - k) << 20, 0)
        y = x - (e + t)
        y += 1.0
        y = _from_words(_hi(y) + (k << 20), _lo(y))
    return y


expm1 = _vec(_expm1)

# ---------------------------------------------------------------- log1p (s_log1p.c)
_two54 = 1.80143985094819840000e+16
_Lp = (6.666666666666735130e-01, 3.999999999940941908e-01, 2.857142874366239149e-01, 2.222219843214978396e-01,
       1.818357216161805012e-01, 1.531383769920937332e-01, 1.479819860511658591e-01)


def _log1p(x):
    """fdlibm 5.3 s_log1p.c.  Python's math.log1p differs from MATLAB's in 3 of the 8,627 cases of the edge record
    (x from 1.5 to 1.75); this transcription equals it in all of them and in the 4,000 of mlab_trig.mat.  An x below
    -1 (MATLAB's result is complex; no record) raises ValueError."""
    hx = _hi(x)
    ax = hx & 0x7fffffff
    k = 1
    f = 0.0
    c = 0.0
    hu = 0
    if hx < 0x3FDA827A:
        if ax >= 0x3ff00000:
            if x == -1.0:
                return -_INF
            if x != x:
                return x
            raise ValueError("MATLAB's log1p of %r (below -1) is complex" % x)
        if ax < 0x3e200000:
            if ax < 0x3c900000:
                return x
            return x - x * x * 0.5
        if hx > 0 or hx <= _hi(_from_words(0xbfd2bec3, 0)):
            k = 0
            f = x
            hu = 1
    if hx >= 0x7ff00000:
        return x + x
    if k != 0:
        if hx < 0x43400000:
            u = 1.0 + x
            hu = _hi(u)
            k = (hu >> 20) - 1023
            c = 1.0 - (u - x) if k > 0 else x - (u - 1.0)
            c /= u
        else:
            u = x
            hu = _hi(u)
            k = (hu >> 20) - 1023
            c = 0.0
        hu &= 0x000fffff
        if hu < 0x6a09e:
            u = _set_hi(u, hu | 0x3ff00000)
        else:
            k += 1
            u = _set_hi(u, hu | 0x3fe00000)
            hu = (0x00100000 - hu) >> 2
        f = u - 1.0
    hfsq = 0.5 * f * f
    if hu == 0:
        if f == 0.0:
            if k == 0:
                return 0.0
            c += k * _ln2LO[0]
            return k * _ln2HI[0] + c
        R = hfsq * (1.0 - 0.66666666666666666 * f)
        if k == 0:
            return f - R
        return k * _ln2HI[0] - ((R - (k * _ln2LO[0] + c)) - f)
    s = f / (2.0 + f)
    z = s * s
    R = z * (_Lp[0] + z * (_Lp[1] + z * (_Lp[2] + z * (_Lp[3] + z * (_Lp[4] + z * (_Lp[5] + z * _Lp[6]))))))
    if k == 0:
        return f - (hfsq - s * (hfsq + R))
    return k * _ln2HI[0] - ((hfsq - (s * (hfsq + R) + (k * _ln2LO[0] + c))) - f)


log1p = _vec(_log1p)


# ---------------------------------------------------------------- pow (e_pow.c), for x > 0
_bp = (1.0, 1.5)
_dp_h = (0.0, 5.84962487220764160156e-01)
_dp_l = (0.0, 1.35003920212974897128e-08)
_two53 = 9007199254740992.0
_L1 = 5.99999999999994648725e-01
_L2 = 4.28571428578550184252e-01
_L3 = 3.33333329818377432918e-01
_L4 = 2.72728123808534006489e-01
_L5 = 2.30660745775561754067e-01
_L6 = 2.06975017800338417784e-01
_lg2 = 6.93147180559945286227e-01
_lg2_h = 6.93147182464599609375e-01
_lg2_l = -1.90465429995776804525e-09
_ovt = 8.0085662595372944372e-17
_cp = 9.61796693925975554329e-01
_cp_h = 9.61796700954437255859e-01
_cp_l = -7.02846165095275826516e-09


_ivln2 = 1.44269504088896338700e+00
_ivln2_h = 1.44269502162933349609e+00
_ivln2_l = 1.92596299112661746887e-08
POW_WHOLE_MAX = 16      # the largest whole exponent the records hold (-8 ... 12 and 16): see _pow


def _is_whole(y):
    return math.isfinite(y) and y == math.floor(y)


def _odd(y):
    """True where the finite whole y is odd (a whole y of 2**53 or more is even)."""
    return abs(y) < _two53 and int(y) % 2 == 1


def _pow_whole(ax, n):
    """ax**n for a finite ax > 0 and a whole n: the correctly rounded value (exact rational arithmetic).  Measured:
    MATLAB's whole exponents are not fdlibm's (86 of 1,226 differ) but the correctly rounded power, 1,182 of 1,182
    finite positive bases with the whole exponents of the record."""
    v = Fraction(ax) ** abs(int(n))
    if n < 0:
        v = 1 / v
    try:
        return float(v)
    except OverflowError:
        return _INF


def _pow(x, y):
    """MATLAB's x.^y for real arguments with a real result; a result MATLAB returns as complex (a negative x with a
    fractional y, including x = -Inf) raises ValueError.

    Measured against ref/mlab/mlab_edge.mat (6,460 real cases, 24 complex) and mlab_trig.mat:
      * a whole y of at most POW_WHOLE_MAX in magnitude (the records: -6 ... 6 and 10 one element at a time in
        mlab_edge.mat; -8 ... 12 and 16 in mlab_powarr.mat, where the whole-array form, the array-exponent form
        and the one-element form are the same number, 7,005 bases each) and a finite x: the
        correctly rounded power of the exact x (`_pow_whole`); y = 2 and y = -1 are included;
      * every other y: fdlibm 5.3 e_pow.c, with its shortcut y = 0.5 -> sqrt(x) only when the low word of y is
        zero too (fdlibm's `ly == 0` guard; y = 0.5 + eps is the general path);
      * x = +-0, +-Inf, NaN, y = +-Inf, NaN: the IEEE rules (C99 pow) except that NaN.^0 and 1.^NaN are NaN (the
        record); 1 for y = +-0 and for x = 1; the sign of a zero or an Inf from an odd whole y; x = +-0 with y < 0
        is +-Inf (the record); (-Inf).^y for y < 0 is a real zero, for a fractional y > 0 complex.
    Not reached by any record: a whole y above POW_WHOLE_MAX in magnitude, and |y| above 2**31 (the second branch
    of fdlibm is transcribed from the source; no record shows it)."""
    if x != x or y != y:
        return _NAN                                # also NaN.^0 and 1.^NaN (the record), unlike C99
    if y == 0.0 or x == 1.0:
        return 1.0
    odd = _odd(y) if _is_whole(y) else False
    if x == 0.0:
        neg = math.copysign(1.0, x) < 0 and odd
        if y < 0:
            return -_INF if neg else _INF
        return -0.0 if neg else 0.0
    if math.isinf(y):
        ax = abs(x)
        if ax == 1.0:
            return 1.0
        return _INF if (ax > 1.0) == (y > 0) else 0.0
    if math.isinf(x):
        if x > 0:
            return _INF if y > 0 else 0.0
        if y < 0:
            return -0.0 if odd else 0.0            # real for a fractional y too (the record)
        if not _is_whole(y):
            raise ValueError("MATLAB's (-Inf).^y is complex for a fractional y > 0")
        return -_INF if odd else _INF
    if x < 0:
        if not _is_whole(y):
            raise ValueError("MATLAB's negative.^fractional is complex")
        z = _pow(-x, y)
        return -z if odd else z
    if _is_whole(y) and abs(y) <= POW_WHOLE_MAX:
        return _pow_whole(x, y)
    return _pow_fdlibm(x, y)


def _pow_fdlibm(x, y):
    """fdlibm 5.3 e_pow.c for a finite x > 0 and a finite y that is not 0."""
    hy = _hi(y)
    iy = hy & 0x7fffffff
    hx = _hi(x)
    ix = hx & 0x7fffffff
    if _lo(y) == 0:
        if iy == 0x3ff00000:                       # y is +-1
            return 1.0 / x if hy < 0 else x
        if hy == 0x40000000:
            return x * x
        if hy == 0x3fe00000:
            return math.sqrt(x)
    ax = x
    n = 0
    if iy > 0x41e00000:                            # |y| > 2**31
        if iy > 0x43f00000:                        # |y| > 2**64: over- or underflow unless x is close to 1
            if ix <= 0x3fefffff:
                return _INF if hy < 0 else 0.0
            if ix >= 0x3ff00000:
                return _INF if hy > 0 else 0.0
        if ix < 0x3fefffff:
            return _INF if hy < 0 else 0.0
        if ix > 0x3ff00000:
            return _INF if hy > 0 else 0.0
        t = ax - 1.0
        w = (t * t) * (0.5 - t * (0.3333333333333333333333 - t * 0.25))
        u = _ivln2_h * t
        v = t * _ivln2_l - w * _ivln2
        t1 = _set_lo0(u + v)
        t2 = v - (t1 - u)
    else:
        if ix < 0x00100000:
            ax *= _two53
            n -= 53
            ix = _hi(ax)
        n += (ix >> 20) - 0x3ff
        j = ix & 0x000fffff
        ix = j | 0x3ff00000
        if j <= 0x3988E:
            k = 0
        elif j < 0xBB67A:
            k = 1
        else:
            k = 0
            n += 1
            ix -= 0x00100000
        ax = _set_hi(ax, ix)
        u = ax - _bp[k]
        v = 1.0 / (ax + _bp[k])
        ss = u * v
        s_h = _set_lo0(ss)
        t_h = _from_words(((ix >> 1) | 0x20000000) + 0x00080000 + (k << 18), 0)
        t_l = ax - (t_h - _bp[k])
        s_l = v * ((u - s_h * t_h) - s_h * t_l)
        s2 = ss * ss
        r = s2 * s2 * (_L1 + s2 * (_L2 + s2 * (_L3 + s2 * (_L4 + s2 * (_L5 + s2 * _L6)))))
        r += s_l * (s_h + ss)
        s2 = s_h * s_h
        t_h = _set_lo0(3.0 + s2 + r)
        t_l = r - ((t_h - 3.0) - s2)
        u = s_h * t_h
        v = s_l * t_h + t_l * ss
        p_h = _set_lo0(u + v)
        p_l = v - (p_h - u)
        z_h = _cp_h * p_h
        z_l = _cp_l * p_h + p_l * _cp + _dp_l[k]
        t = float(n)
        t1 = _set_lo0(((z_h + z_l) + _dp_h[k]) + t)
        t2 = z_l - (((t1 - t) - _dp_h[k]) - z_h)
    y1 = _set_lo0(y)
    p_l = (y - y1) * t1 + y * t2
    p_h = y1 * t1
    z = p_l + p_h
    j = _hi(z)
    i = _lo(z)
    if j >= 0x40900000:
        if ((j - 0x40900000) | i) != 0:
            return _INF
        if p_l + _ovt > z - p_h:
            return _INF
    elif (j & 0x7fffffff) >= 0x4090cc00:
        if ((j & 0xffffffff) - 0xc090cc00 | i) != 0:
            return 0.0
        if p_l <= z - p_h:
            return 0.0
    i = j & 0x7fffffff
    k = (i >> 20) - 0x3ff
    n = 0
    if i > 0x3fe00000:
        n = j + (0x00100000 >> (k + 1))
        k = ((n & 0x7fffffff) >> 20) - 0x3ff
        t = _from_words(n & ~(0x000fffff >> k), 0)
        n = ((n & 0x000fffff) | 0x00100000) >> (20 - k)
        if j < 0:
            n = -n
        p_h -= t
    t = _set_lo0(p_l + p_h)
    u = t * _lg2_h
    v = (p_l - (t - p_h)) * _lg2 + t * _lg2_l
    z = u + v
    w = v - (z - u)
    t = z * z
    t1 = z - t * (_P1 + t * (_P2 + t * (_P3 + t * (_P4 + t * _P5))))
    r = (z * t1) / (t1 - 2.0) - (w + z * w)
    z = 1.0 - (r - z)
    j = _hi(z)
    j += n << 20
    if (j >> 20) <= 0:
        return math.ldexp(z, n)
    return _from_words(j, _lo(z))


power = _vec(_pow, 'power')

# ---------------------------------------------------------------- log (Arm optimized-routines math/log.c)
# MATLAB's log is NOT fdlibm's e_log.c and not the correctly rounded logarithm: it equals, in every recorded case
# (142,309 of ref/mlab/mlab_log.mat, 12,628 of the two earlier records), the `log` of the Linux x86-64 C library
# (glibc 2.39), which is the table-driven log of Arm's "optimized routines" (math/log.c, math/log_data.c; in glibc
# since 2.28) COMPILED WITH FUSED MULTIPLY-ADDS: the source asks for one fused operation (r = fma(z, invc, -1.0)),
# and the compiler fused every other product that feeds a sum too.  A transcription with only the source's own fma
# differs from MATLAB in 4 of the 142,309 arguments (all four within 1/16 of 1).  Which operations are fused was
# read from the machine code of that library's routine (2026-12-27), not searched for; `_log` below writes each
# sum as it is carried out there.  Against that library itself: equal in 1,000,000 of 1,000,000 random arguments.
# Several of the fusings change no result in that million (un-fusing one at a time: 0, 0, 0, 0, 0, 0, 1, 8 and 57
# arguments differ), so no record could have found them: they are as the machine code has them.  `_fma` is math.fma, or the same double by exact fractions.
#
#   Copyright (c) 2018-2019, Arm Limited.  SPDX-License-Identifier: MIT OR Apache-2.0 WITH LLVM-exception
#   Copyright (c) 1999-2022, Arm Limited (LICENSE of the optimized routines).
#   Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated
#   documentation files (the "Software"), to deal in the Software without restriction, including without
#   limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the
#   Software, and to permit persons to whom the Software is furnished to do so, subject to the following
#   conditions: The above copyright notice and this permission notice shall be included in all copies or
#   substantial portions of the Software.  THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
#   OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE
#   AND NONINFRINGEMENT.  IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR
#   OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION
#   WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
#
# LOG_TABLE_BITS = 7 (128 intervals), LOG_POLY_ORDER = 6, LOG_POLY1_ORDER = 12.  The constants are the hexadecimal
# floating-point numbers of log_data.c, read with float.fromhex.
_LOG_B = tuple(float.fromhex(h) for h in (
    '-0x1p-1', '0x1.5555555555577p-2', '-0x1.ffffffffffdcbp-3',
    '0x1.999999995dd0cp-3', '-0x1.55555556745a7p-3', '0x1.24924a344de3p-3',
    '-0x1.fffffa4423d65p-4', '0x1.c7184282ad6cap-4', '-0x1.999eb43b068ffp-4',
    '0x1.78182f7afd085p-4', '-0x1.5521375d145cdp-4'))

_LOG_A = tuple(float.fromhex(h) for h in (
    '-0x1.0000000000001p-1', '0x1.555555551305bp-2', '-0x1.fffffffeb459p-3', '0x1.999b324f10111p-3', '-0x1.55575e506c89fp-3'))

_LOG_LN2HI = float.fromhex('0x1.62e42fefa3800p-1')
_LOG_LN2LO = float.fromhex('0x1.ef35793c76730p-45')

_LOG_TAB_HEX = (
    ('0x1.734f0c3e0de9fp+0', '-0x1.7cc7f79e69000p-2'), ('0x1.713786a2ce91fp+0', '-0x1.76feec20d0000p-2'),
    ('0x1.6f26008fab5a0p+0', '-0x1.713e31351e000p-2'), ('0x1.6d1a61f138c7dp+0', '-0x1.6b85b38287800p-2'),
    ('0x1.6b1490bc5b4d1p+0', '-0x1.65d5590807800p-2'), ('0x1.69147332f0cbap+0', '-0x1.602d076180000p-2'),
    ('0x1.6719f18224223p+0', '-0x1.5a8ca86909000p-2'), ('0x1.6524f99a51ed9p+0', '-0x1.54f4356035000p-2'),
    ('0x1.63356aa8f24c4p+0', '-0x1.4f637c36b4000p-2'), ('0x1.614b36b9ddc14p+0', '-0x1.49da7fda85000p-2'),
    ('0x1.5f66452c65c4cp+0', '-0x1.445923989a800p-2'), ('0x1.5d867b5912c4fp+0', '-0x1.3edf439b0b800p-2'),
    ('0x1.5babccb5b90dep+0', '-0x1.396ce448f7000p-2'), ('0x1.59d61f2d91a78p+0', '-0x1.3401e17bda000p-2'),
    ('0x1.5805612465687p+0', '-0x1.2e9e2ef468000p-2'), ('0x1.56397cee76bd3p+0', '-0x1.2941b3830e000p-2'),
    ('0x1.54725e2a77f93p+0', '-0x1.23ec58cda8800p-2'), ('0x1.52aff42064583p+0', '-0x1.1e9e129279000p-2'),
    ('0x1.50f22dbb2bddfp+0', '-0x1.1956d2b48f800p-2'), ('0x1.4f38f4734ded7p+0', '-0x1.141679ab9f800p-2'),
    ('0x1.4d843cfde2840p+0', '-0x1.0edd094ef9800p-2'), ('0x1.4bd3ec078a3c8p+0', '-0x1.09aa518db1000p-2'),
    ('0x1.4a27fc3e0258ap+0', '-0x1.047e65263b800p-2'), ('0x1.4880524d48434p+0', '-0x1.feb224586f000p-3'),
    ('0x1.46dce1b192d0bp+0', '-0x1.f474a7517b000p-3'), ('0x1.453d9d3391854p+0', '-0x1.ea4443d103000p-3'),
    ('0x1.43a2744b4845ap+0', '-0x1.e020d44e9b000p-3'), ('0x1.420b54115f8fbp+0', '-0x1.d60a22977f000p-3'),
    ('0x1.40782da3ef4b1p+0', '-0x1.cc00104959000p-3'), ('0x1.3ee8f5d57fe8fp+0', '-0x1.c202956891000p-3'),
    ('0x1.3d5d9a00b4ce9p+0', '-0x1.b81178d811000p-3'), ('0x1.3bd60c010c12bp+0', '-0x1.ae2c9ccd3d000p-3'),
    ('0x1.3a5242b75dab8p+0', '-0x1.a45402e129000p-3'), ('0x1.38d22cd9fd002p+0', '-0x1.9a877681df000p-3'),
    ('0x1.3755bc5847a1cp+0', '-0x1.90c6d69483000p-3'), ('0x1.35dce49ad36e2p+0', '-0x1.87120a645c000p-3'),
    ('0x1.34679984dd440p+0', '-0x1.7d68fb4143000p-3'), ('0x1.32f5cceffcb24p+0', '-0x1.73cb83c627000p-3'),
    ('0x1.3187775a10d49p+0', '-0x1.6a39a9b376000p-3'), ('0x1.301c8373e3990p+0', '-0x1.60b3154b7a000p-3'),
    ('0x1.2eb4ebb95f841p+0', '-0x1.5737d76243000p-3'), ('0x1.2d50a0219a9d1p+0', '-0x1.4dc7b8fc23000p-3'),
    ('0x1.2bef9a8b7fd2ap+0', '-0x1.4462c51d20000p-3'), ('0x1.2a91c7a0c1babp+0', '-0x1.3b08abc830000p-3'),
    ('0x1.293726014b530p+0', '-0x1.31b996b490000p-3'), ('0x1.27dfa5757a1f5p+0', '-0x1.2875490a44000p-3'),
    ('0x1.268b39b1d3bbfp+0', '-0x1.1f3b9f879a000p-3'), ('0x1.2539d838ff5bdp+0', '-0x1.160c8252ca000p-3'),
    ('0x1.23eb7aac9083bp+0', '-0x1.0ce7f57f72000p-3'), ('0x1.22a012ba940b6p+0', '-0x1.03cdc49fea000p-3'),
    ('0x1.2157996cc4132p+0', '-0x1.f57bdbc4b8000p-4'), ('0x1.201201dd2fc9bp+0', '-0x1.e370896404000p-4'),
    ('0x1.1ecf4494d480bp+0', '-0x1.d17983ef94000p-4'), ('0x1.1d8f5528f6569p+0', '-0x1.bf9674ed8a000p-4'),
    ('0x1.1c52311577e7cp+0', '-0x1.adc79202f6000p-4'), ('0x1.1b17c74cb26e9p+0', '-0x1.9c0c3e7288000p-4'),
    ('0x1.19e010c2c1ab6p+0', '-0x1.8a646b372c000p-4'), ('0x1.18ab07bb670bdp+0', '-0x1.78d01b3ac0000p-4'),
    ('0x1.1778a25efbcb6p+0', '-0x1.674f145380000p-4'), ('0x1.1648d354c31dap+0', '-0x1.55e0e6d878000p-4'),
    ('0x1.151b990275fddp+0', '-0x1.4485cdea1e000p-4'), ('0x1.13f0ea432d24cp+0', '-0x1.333d94d6aa000p-4'),
    ('0x1.12c8b7210f9dap+0', '-0x1.22079f8c56000p-4'), ('0x1.11a3028ecb531p+0', '-0x1.10e4698622000p-4'),
    ('0x1.107fbda8434afp+0', '-0x1.ffa6c6ad20000p-5'), ('0x1.0f5ee0f4e6bb3p+0', '-0x1.dda8d4a774000p-5'),
    ('0x1.0e4065d2a9fcep+0', '-0x1.bbcece4850000p-5'), ('0x1.0d244632ca521p+0', '-0x1.9a1894012c000p-5'),
    ('0x1.0c0a77ce2981ap+0', '-0x1.788583302c000p-5'), ('0x1.0af2f83c636d1p+0', '-0x1.5715e67d68000p-5'),
    ('0x1.09ddb98a01339p+0', '-0x1.35c8a49658000p-5'), ('0x1.08cabaf52e7dfp+0', '-0x1.149e364154000p-5'),
    ('0x1.07b9f2f4e28fbp+0', '-0x1.e72c082eb8000p-6'), ('0x1.06ab58c358f19p+0', '-0x1.a55f152528000p-6'),
    ('0x1.059eea5ecf92cp+0', '-0x1.63d62cf818000p-6'), ('0x1.04949cdd12c90p+0', '-0x1.228fb8caa0000p-6'),
    ('0x1.038c6c6f0ada9p+0', '-0x1.c317b20f90000p-7'), ('0x1.02865137932a9p+0', '-0x1.419355daa0000p-7'),
    ('0x1.0182427ea7348p+0', '-0x1.81203c2ec0000p-8'), ('0x1.008040614b195p+0', '-0x1.0040979240000p-9'),
    ('0x1.fe01ff726fa1ap-1', '0x1.feff384900000p-9'), ('0x1.fa11cc261ea74p-1', '0x1.7dc41353d0000p-7'),
    ('0x1.f6310b081992ep-1', '0x1.3cea3c4c28000p-6'), ('0x1.f25f63ceeadcdp-1', '0x1.b9fc114890000p-6'),
    ('0x1.ee9c8039113e7p-1', '0x1.1b0d8ce110000p-5'), ('0x1.eae8078cbb1abp-1', '0x1.58a5bd001c000p-5'),
    ('0x1.e741aa29d0c9bp-1', '0x1.95c8340d88000p-5'), ('0x1.e3a91830a99b5p-1', '0x1.d276aef578000p-5'),
    ('0x1.e01e009609a56p-1', '0x1.07598e598c000p-4'), ('0x1.dca01e577bb98p-1', '0x1.253f5e30d2000p-4'),
    ('0x1.d92f20b7c9103p-1', '0x1.42edd8b380000p-4'), ('0x1.d5cac66fb5ccep-1', '0x1.606598757c000p-4'),
    ('0x1.d272caa5ede9dp-1', '0x1.7da76356a0000p-4'), ('0x1.cf26e3e6b2ccdp-1', '0x1.9ab434e1c6000p-4'),
    ('0x1.cbe6da2a77902p-1', '0x1.b78c7bb0d6000p-4'), ('0x1.c8b266d37086dp-1', '0x1.d431332e72000p-4'),
    ('0x1.c5894bd5d5804p-1', '0x1.f0a3171de6000p-4'), ('0x1.c26b533bb9f8cp-1', '0x1.067152b914000p-3'),
    ('0x1.bf583eeece73fp-1', '0x1.147858292b000p-3'), ('0x1.bc4fd75db96c1p-1', '0x1.2266ecdca3000p-3'),
    ('0x1.b951e0c864a28p-1', '0x1.303d7a6c55000p-3'), ('0x1.b65e2c5ef3e2cp-1', '0x1.3dfc33c331000p-3'),
    ('0x1.b374867c9888bp-1', '0x1.4ba366b7a8000p-3'), ('0x1.b094b211d304ap-1', '0x1.5933928d1f000p-3'),
    ('0x1.adbe885f2ef7ep-1', '0x1.66acd2418f000p-3'), ('0x1.aaf1d31603da2p-1', '0x1.740f8ec669000p-3'),
    ('0x1.a82e63fd358a7p-1', '0x1.815c0f51af000p-3'), ('0x1.a5740ef09738bp-1', '0x1.8e92954f68000p-3'),
    ('0x1.a2c2a90ab4b27p-1', '0x1.9bb3602f84000p-3'), ('0x1.a01a01393f2d1p-1', '0x1.a8bed1c2c0000p-3'),
    ('0x1.9d79f24db3c1bp-1', '0x1.b5b515c01d000p-3'), ('0x1.9ae2505c7b190p-1', '0x1.c2967ccbcc000p-3'),
    ('0x1.9852ef297ce2fp-1', '0x1.cf635d5486000p-3'), ('0x1.95cbaeea44b75p-1', '0x1.dc1bd3446c000p-3'),
    ('0x1.934c69de74838p-1', '0x1.e8c01b8cfe000p-3'), ('0x1.90d4f2f6752e6p-1', '0x1.f5509c0179000p-3'),
    ('0x1.8e6528effd79dp-1', '0x1.00e6c121fb800p-2'), ('0x1.8bfce9fcc007cp-1', '0x1.071b80e93d000p-2'),
    ('0x1.899c0dabec30ep-1', '0x1.0d46b9e867000p-2'), ('0x1.87427aa2317fbp-1', '0x1.13687334bd000p-2'),
    ('0x1.84f00acb39a08p-1', '0x1.1980d67234800p-2'), ('0x1.82a49e8653e55p-1', '0x1.1f8ffe0cc8000p-2'),
    ('0x1.8060195f40260p-1', '0x1.2595fd7636800p-2'), ('0x1.7e22563e0a329p-1', '0x1.2b9300914a800p-2'),
    ('0x1.7beb377dcb5adp-1', '0x1.3187210436000p-2'), ('0x1.79baa679725c2p-1', '0x1.377266dec1800p-2'),
    ('0x1.77907f2170657p-1', '0x1.3d54ffbaf3000p-2'), ('0x1.756cadbd6130cp-1', '0x1.432eee32fe000p-2'),
)

_LOG_TAB = tuple((float.fromhex(a), float.fromhex(b)) for a, b in _LOG_TAB_HEX)


def _fma_exact(a, b, c):
    """a*b + c with ONE rounding: the exact product and sum in Fractions, rounded once by float() (a, b, c finite).
    The same double as math.fma (Python 3.13) wherever the exact result is not zero; an exact ZERO comes out +0
    whatever the signs (IEEE gives -0 for (-0)*1 + (-0)), and an overflow raises.  `_log` never meets either: no
    table entry is a power of two, so r = z*invc - 1 is never exactly zero unless z*invc is 1 to the last bit of
    the exact product, the zero addends it passes are +0, and every magnitude stays in the normal range."""
    return float(Fraction(a) * Fraction(b) + Fraction(c))


_fma = getattr(math, 'fma', _fma_exact)

_LOG_M64 = (1 << 64) - 1
_LOG_OFF = 0x3fe6000000000000
_LOG_LO = _unpack('<Q', _pack('<d', 1.0 - 2.0 ** -4))[0]                      # asuint64(1.0 - 0x1p-4)
_LOG_HI = _unpack('<Q', _pack('<d', 1.0 + float.fromhex('0x1.09p-4')))[0]     # asuint64(1.0 + 0x1.09p-4)


def _log(x):
    """MATLAB's log for a real x >= 0: Arm's log.c (see above).  log(1) = +0, log(0) = -Inf, log(Inf) = Inf, NaN
    gives NaN, subnormals are scaled by 2**52 first.  A negative x raises ValueError (MATLAB's log of a negative real
    is complex; the module's asin and log1p raise likewise, never a silent NaN)."""
    ix = _unpack('<Q', _pack('<d', x))[0]
    top = ix >> 48
    B = _LOG_B
    if ((ix - _LOG_LO) & _LOG_M64) < _LOG_HI - _LOG_LO:      # close to 1.0
        if ix == 0x3ff0000000000000:
            return 0.0
        # The C source's sums of products, with every `a*b + c` FUSED as the machine code of the C library that
        # MATLAB's log equals carries them out (see the note above `_log`): the source's order, one rounding less
        # at each product that feeds a sum.
        r = x - 1.0
        r2 = r * r
        r3 = r * r2
        q1 = _fma(r2, B[3], _fma(r, B[2], B[1]))             # B1 + r*B2 + r2*B3
        q2 = _fma(r2, B[6], _fma(r, B[5], B[4]))             # B4 + r*B5 + r2*B6
        q3 = _fma(r3, B[10], _fma(r2, B[9], _fma(r, B[8], B[7])))        # B7 + r*B8 + r2*B9 + r3*B10
        p = _fma(_fma(q3, r3, q2), r3, q1)                   # q1 + r3*(q2 + r3*q3)
        t = _fma(r, 134217728.0, r)                          # r + w, w = r*0x1p27
        rhi = _fma(-134217728.0, r, t)                       # (r + w) - w
        rlo = r - rhi
        rr = rhi * rhi
        hi = _fma(rr, B[0], r)                               # r + w, w = rhi*rhi*B[0], B[0] == -0.5
        lo = _fma(rr, B[0], r - hi)                          # r - hi + w
        lo = _fma(B[0] * rlo, rhi + r, lo)                   # lo += B[0]*rlo*(rhi + r)
        return hi + _fma(p, r3, lo)                          # y = r3*p; y += lo; y += hi
    if ((top - 0x0010) & 0xffffffff) >= 0x7ff0 - 0x0010:     # x < 0x1p-1022, or Inf, NaN, negative
        if (ix * 2) & _LOG_M64 == 0:
            return -_INF
        if ix == 0x7ff0000000000000:
            return x
        if x != x:
            return _NAN                                      # a NaN of either sign, before the sign is looked at
        if top & 0x8000:
            raise ValueError("MATLAB's log of %r (negative) is complex" % x)
        ix = _unpack('<Q', _pack('<d', x * 4503599627370496.0))[0]       # x * 0x1p52, subnormal x
        ix = (ix - (52 << 52)) & _LOG_M64
    tmp = (ix - _LOG_OFF) & _LOG_M64
    i = (tmp >> 45) % 128
    k = tmp >> 52
    if k >= 2048:
        k -= 4096                                            # arithmetic shift of the signed value
    iz = (ix - (tmp & (0xfff << 52))) & _LOG_M64
    invc, logc = _LOG_TAB[i]
    z = _unpack('<d', _pack('<Q', iz))[0]
    r = _fma(z, invc, -1.0)
    kd = float(k)
    w = _fma(kd, _LOG_LN2HI, logc)                           # kd*Ln2hi + logc
    hi = w + r
    lo = _fma(kd, _LOG_LN2LO, (w - hi) + r)                  # w - hi + r + kd*Ln2lo
    r2 = r * r
    r3 = r * r2
    A = _LOG_A
    p = _fma(_fma(r, A[4], A[3]), r2, _fma(r, A[2], A[1]))   # A1 + r*A2 + r2*(A3 + r*A4)
    return _fma(r3, p, _fma(r2, A[0], lo)) + hi              # lo + r2*A0 + r*r2*p + hi


log = _vec(_log)

# ---------------------------------------------------------------- log2
_LN2 = _log(2.0)       # 0x1.62e42fefa39efp-1, the same double as math.log(2.0) on every machine (the nearest to ln 2)


def _log2(x):
    """MATLAB's log2 for a real x >= 0.  For 0.5 <= x < 1.5: log(x)/log(2).  Otherwise x = f*2**e with
    0.5 <= f < 1 (frexp), log2(x) = e + log(f)/log(2), `log` being this module's _log.  Found from the records: all 12,628 positive cases of
    ref/mlab/mlab_edge.mat and mlab_trig.mat (Python's math.log2 differs in 326 of the 992 cases in [1, 1.5), and the
    frexp form alone in 764 of the 8,623 of the edge record, all of them in [1, 1.5)).  The record puts the edge of
    the first range between 1.49996 (direct) and 1.50021 (frexp): 1.5 is the natural value, not measured finer."""
    if x != x or x < 0.0:
        return _NAN
    if x == 0.0:
        return -_INF
    if x == _INF:
        return _INF
    if 0.5 <= x < 1.5:
        return _log(x) / _LN2
    f, e = math.frexp(x)
    return e + _log(f) / _LN2


log2 = _vec(_log2)

# ---------------------------------------------------------------- the degree forms
# Radians to degrees: MATLAB forms  y*Ch + y*Cl  (two products and one sum, no fused multiply-add), with the
# constant 180/pi split as Ch = 57.2957795130823 (the decimal literal) and Cl = 180/pi - Ch.
_DEG_HI = 57.2957795130823
_DEG_LO = 1.9328432505745378e-14
# Degrees to radians in sind, cosd: the angle, folded into [0, 90], times pi/180 as a head (the double
# nearest pi/180) and a tail (pi/180 minus that double); the sum goes to the kernels of sin and cos with the tail
# as their second argument (fdlibm's __kernel_sin(x, y, 1), __kernel_cos(x, y)).
_RAD_HI = 0.017453292519943295
_RAD_LO = 2.9486522708701687e-19
# At a folded angle that is a multiple of 15 degrees MATLAB returns the correctly rounded value of the sine, cosine
# and tangent (the kernels above give 0.49999999999999994 at 30 degrees, for one); the table is (sin, cos, tan).
_EXACT15 = {
    15.0: (0.25881904510252074, 0.9659258262890683, 0.2679491924311227),
    30.0: (0.5, 0.8660254037844386, 0.5773502691896257),
    45.0: (0.7071067811865476, 0.7071067811865476, 1.0),
    60.0: (0.8660254037844386, 0.5, 1.7320508075688772),
    75.0: (0.9659258262890683, 0.25881904510252074, 3.732050807568877),
}


def _todeg(y):
    return y * _DEG_HI + y * _DEG_LO


def _sin_deg(f):
    """sin of f degrees, 0 < f < 45 (kernel with tail)."""
    return _kernel_sin(f * _RAD_HI, f * _RAD_LO, 1)


def _cos_deg(f):
    """cos of f degrees, 0 <= f <= 45."""
    return _kernel_cos(f * _RAD_HI, f * _RAD_LO)


def _fold(x):
    """Fold |x| degrees into [0, 90]: returns (negative, f, quadrant_flip) so that sind(x) = (-1)^negative * sin(f)
    and cosd, tand follow from the same fold."""
    neg = x < 0 or (x == 0 and math.copysign(1.0, x) < 0)
    r = math.fmod(abs(x), 360.0)
    flip = False
    if r > 180.0:
        r = 360.0 - r
        neg = not neg
    if r > 90.0:
        r = 180.0 - r
        flip = True
    return neg, r, flip


def _sind(x):
    if x != x or x in (_INF, -_INF):
        return _NAN
    neg, f, flip = _fold(x)
    if f == 0.0:
        v = 0.0
    elif f == 90.0:
        v = 1.0
    elif f in _EXACT15:
        v = _EXACT15[f][0]
    elif f < 45.0:
        v = _sin_deg(f)
    else:
        v = _cos_deg(90.0 - f)
    return -v if neg else v


def _cosd(x):
    if x != x or x in (_INF, -_INF):
        return _NAN
    neg, f, flip = _fold(x)
    if f == 90.0:
        v = 0.0
    elif f == 0.0:
        v = 1.0
    elif f in _EXACT15:
        v = _EXACT15[f][1]
    elif f <= 45.0:
        v = _cos_deg(f)
    else:
        v = _sin_deg(90.0 - f)
    return -v if flip else v


def _tand(x):
    if x != x or x in (_INF, -_INF):
        return _NAN
    neg, f, flip = _fold(x)
    neg = neg != flip       # tan changes sign with either flip of the fold, sin only with the first
    if f == 0.0:
        v = 0.0
    elif f == 90.0:
        v = _INF
    elif f in _EXACT15:
        v = _EXACT15[f][2]
    elif f < 45.0:
        v = _kernel_tan(f * _RAD_HI, f * _RAD_LO, 1)
    else:
        z = 90.0 - f
        v = -_kernel_tan(z * _RAD_HI, z * _RAD_LO, -1)
    return -v if neg else v


def _asind(x):
    return _todeg(_asin(x))


def _acosd(x):
    return _todeg(_acos(x))


def _atand(x):
    return _todeg(_atan(x))


def _atan2d(y, x):
    return _todeg(_atan2(y, x))


sind = _vec(_sind)
cosd = _vec(_cosd)
tand = _vec(_tand)
asind = _vec(_asind)
acosd = _vec(_acosd)
atand = _vec(_atand)
atan2d = _vec(_atan2d)


# ---------------------------------------------------------------- complex arithmetic
# Rules read off a record of MATLAB itself (tests/design/ref/mlab/mlab_complex.mat, made by export_mlab_complex.m:
# 6000 pairs, the first 5500 "ordinary" (sizes 1e-150 to 1e150), the last 500 "special" (zeros and signed zeros,
# Inf, NaN, 1e300, 1e-300)).  MATLAB's array and scalar forms agree in every pair of the record, and so do these
# functions (a Python scalar or a numpy array).  The special values are not forced: each docstring says how many of
# the 500 disagree, and the rule is the one the ordinary pairs show.
def _cparts(z):
    z = np.asarray(z)
    if z.dtype.kind == "c":
        return z.real, z.imag, True
    return np.asarray(z, dtype=float), None, False


def _cout(re, im):
    out = np.empty(np.shape(re), dtype=complex)
    out.real = re
    out.imag = im
    return out if out.ndim else complex(out)


def cmul(a, b):
    """MATLAB's `a.*b` (and `a*b`) for complex numbers: with both complex, re = ar*br - ai*bi and
    im = ar*bi + ai*br, each product rounded and no fused multiply-add (numpy's product differs from it in the last
    bit on a machine that fuses); with one of them real, the other's parts each times it.  Record: 5500 of 5500
    ordinary pairs equal (both complex; conj(a).*b too, with the parts of conj(a) negated; complex times real too);
    special pairs equal: 438 of 500 for a.*b, 432 of 500 for conj(a).*b, 419 of 500 for complex times real (the
    others, Inf and NaN parts and signed zeros, are not reproduced).  Returns a complex number or array."""
    ar, ai, ac = _cparts(a)
    br, bi, bc = _cparts(b)
    with np.errstate(all="ignore"):
        if ac and bc:
            return _cout(ar * br - ai * bi, ar * bi + ai * br)
        if ac:
            return _cout(ar * br, ai * br)
        if bc:
            return _cout(ar * br, ar * bi)
        return ar * br


def cdiv(a, b):
    """MATLAB's `a./b` (and `a/b`) for complex numbers.  Both complex: Smith's algorithm, with |br| >= |bi|:
    t = bi/br, d = br + bi*t, re = (ar + ai*t)/d, im = (ai - ar*t)/d; otherwise t = br/bi, d = br*t + bi,
    re = (ar*t + ai)/d, im = (ai*t - ar)/d.  A complex `a` over a real `b`: each part over `b`.  A real `a` over a
    complex `b`: with |br| >= |bi|, re = a/d, im = (-a*t)/d, otherwise re = (a*t)/d, im = -a/d (t and d as above;
    this form and not Smith's with a zero imaginary part, which differs in 2 of the 5500 ordinary pairs).  Record:
    5500 of 5500 ordinary pairs equal in each of the three forms; special pairs equal: 450 of 500 (complex over
    complex), 470 of 500 (complex over real), 469 of 500 (real over complex); the others (Inf, NaN, signed zeros,
    1e300) are not reproduced.  Returns a complex number or array."""
    ar, ai, ac = _cparts(a)
    br, bi, bc = _cparts(b)
    with np.errstate(all="ignore"):
        if not bc:
            if ac:
                return _cout(ar / br, ai / br)
            return ar / br
        big = np.abs(br) >= np.abs(bi)
        t1 = bi / br
        d1 = br + bi * t1
        t2 = br / bi
        d2 = br * t2 + bi
        if ac:
            re = np.where(big, (ar + ai * t1) / d1, (ar * t2 + ai) / d2)
            im = np.where(big, (ai - ar * t1) / d1, (ai * t2 - ar) / d2)
        else:
            re = np.where(big, ar / d1, (ar * t2) / d2)
            im = np.where(big, (-ar * t1) / d1, -ar / d2)
        return _cout(re, im)


def cabs(a):
    """MATLAB's `abs` of complex numbers: `hypot` (fdlibm's, above) of the two parts; a real argument gives |a|.
    Record: 5500 of 5500 ordinary and 500 of 500 special pairs equal (array form; the scalar form too).  Returns a
    float or array."""
    re, im, c = _cparts(a)
    if not c:
        return np.abs(re) if re.ndim else float(abs(re))
    return hypot(re, im)


def cangle(a):
    """MATLAB's `angle` of complex numbers: `atan2(imag, real)` (fdlibm's, above).  Record: 5500 of 5500 ordinary and
    500 of 500 special pairs equal.  Returns a float or array."""
    re, im, c = _cparts(a)
    return atan2(im if c else np.zeros_like(re), re)


def csum(a):
    """MATLAB's `sum` of a complex vector: the real parts and the imaginary parts each added by `mlab.msum`.
    Record: equal for the 8 lengths 1 to 4000 (of ordinary numbers)."""
    from .mlab import msum
    a = np.asarray(a, dtype=complex).reshape(-1)
    return complex(msum(a.real), msum(a.imag))


def cmean(a):
    """MATLAB's `mean` of a complex vector: `csum` with each part divided by the count.  Record: equal for the 8
    lengths 1 to 4000 (of ordinary numbers)."""
    a = np.asarray(a, dtype=complex).reshape(-1)
    s = csum(a)
    return complex(s.real / a.size, s.imag / a.size)


__all__ += ["cmul", "cdiv", "cabs", "cangle", "csum", "cmean"]
