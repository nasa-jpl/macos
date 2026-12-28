"""Step D8a: the lens chain of MATLAB's design library (app/mmacos/src/+macos/+design/): `Lens.m`, `lens_catalog.m`,
`lens_pupils.m`, `lens_emit.m`, `lens_eval.m`, and `conic_sag` of `Bench.m`.  One Python function per MATLAB function,
the same names, MATLAB's arithmetic in MATLAB's order.

Units and frames: lengths in the lens's unit (mm in every case here), wavelengths in nm, angles in degrees; light
travels along +z, surface 1's vertex at z = 0; CODE V radius signs (a radius is positive when its centre of curvature
lies on the +z side of the vertex).  Surface and element numbers are MATLAB's (1-based).

Where MATLAB's `*`, `sum`, `mean`, `norm`, `sin`, `cos`, `tan`, `atan`, `deg2rad` are used the port uses
`mlab.msum`/`mmean`, `mlinalg.norm3`, `mlmath.sin/cos/tan/atan` and `x*(pi/180)`.  Engine wrappers of `lens_eval`:
see the function.
"""
import copy
import math
import os
import re
import warnings

import numpy as np

from . import mlmath, paths, session
from .errors import DesignError, DesignWarning
from .glass import glass, _must_be_positive_arg
from .mlab import msum, mmean
from .mltext import sprintf
from .telescope.mlinalg import norm3

_MSG_INNERDIM = ("Incorrect dimensions for matrix multiplication. Check that the number of columns in the first matrix "
                 "matches the number of rows in the second matrix. To operate on each element of the matrix "
                 "individually, use TIMES (.*) for elementwise multiplication.")


def _div(a, b):
    """MATLAB's `a / b` of two doubles: IEEE (Inf and NaN for a zero divisor, no exception)."""
    with np.errstate(all="ignore"):
        return float(np.float64(a) / np.float64(b))


def _fail(msg):
    """A bare MATLAB `assert(false, msg)`: empty identifier."""
    raise DesignError("", msg)


def _scalar(x, name):
    """`(1,1) double`."""
    a = np.asarray(x)
    if a.size != 1 or a.dtype.kind not in "biuf":
        raise DesignError("MATLAB:validation:IncompatibleSize", "Invalid value for '%s' argument. Value must be a "
                          "scalar double." % name)
    return float(a.reshape(-1)[0])


def _row(x, name):
    """`(1,:) double`: a 1-D float array (a column is turned into a row, [] is empty)."""
    a = np.array(x, dtype=float)
    if a.ndim == 0:
        return a.reshape(1)
    if a.ndim == 1:
        return a
    if a.ndim == 2 and 1 in a.shape or a.size == 0:
        return a.reshape(-1)
    raise DesignError("MATLAB:validation:IncompatibleSize", "Invalid value for '%s' argument. Size must be 1-by-N."
                      % name)


def _text(x, name):
    if not isinstance(x, str):
        raise DesignError("MATLAB:validation:UnableToConvert", "Invalid value for '%s' argument. Value must be text."
                          % name)
    return x


def _copy_glass(g):
    """A glass list of a lens copied: the list, and each dict row with its own arrays (a name or a number is immutable)."""
    return [copy.deepcopy(x) if isinstance(x, dict) else x for x in g]


def _idx_err(n):
    return DesignError("MATLAB:badsubscript", "Index exceeds the number of array elements. Index must not exceed %d."
                       % n)


def conic_sag(Rmag, Kc, r):
    """MATLAB `macos.design.Bench.conic_sag(Rmag, Kc, r)` (Bench.m 1399 to 1404): the exact conic sag of a surface of
    radius magnitude `Rmag` and conic constant `Kc` at height `r`; the parabolic sag 0.5 c r^2 where the root is not
    real.  Scalars, lengths in the lens's unit."""
    c = _div(1.0, Rmag)
    with np.errstate(all="ignore"):
        rad = 1 - ((1 + Kc) * (c * c)) * (r * r)
        if rad <= 0:
            return (0.5 * c) * (r * r)
        return _div(c * (r * r), 1 + math.sqrt(rad))


def _ynu_lens(t, n_after, c, y1, u0):
    """Lens.m `ynu_`: paraxial y-nu trace (y at surface k, u after surface k)."""
    N = len(c)
    y = np.zeros(N)
    u = np.zeros(N)
    yk = y1
    uk = u0
    nk = 1.0
    for k in range(N):
        y[k] = yk
        np_ = float(n_after[k])
        uk = _div(nk * uk - (yk * float(c[k])) * (np_ - nk), np_)
        u[k] = uk
        nk = np_
        if k < N - 1:
            yk = yk + float(t[k]) * uk
    return y, u


def _ynu_pupils(t, n_after, c, y1, u0):
    """lens_pupils.m `ynu_` (the same body as Lens.m's, ported separately)."""
    N = len(c)
    y = np.zeros(N)
    u = np.zeros(N)
    yk = y1
    uk = u0
    nk = 1.0
    for k in range(N):
        y[k] = yk
        np_ = float(n_after[k])
        uk = _div(nk * uk - (yk * float(c[k])) * (np_ - nk), np_)
        u[k] = uk
        nk = np_
        if k < N - 1:
            yk = yk + float(t[k]) * uk
    return y, u


def _height(z, y, u, u0, zq):
    """lens_pupils.m `height_`: the ray's height at axial position `zq`, in the gap that contains it."""
    j = None
    for q in range(len(z) - 1, -1, -1):
        if z[q] <= zq:
            j = q
            break
    if j is None:
        return float(y[0]) + (zq - float(z[0])) * u0
    return float(y[j]) + (zq - float(z[j])) * float(u[j])


def _glass_ok(g):
    if isinstance(g, str):
        return True
    if isinstance(g, dict):
        return all(k in g for k in ("name", "B", "C"))
    if isinstance(g, (bool, np.bool_)):
        return False
    if isinstance(g, (int, float, np.integer, np.floating)):
        return bool(g >= 1)
    if isinstance(g, np.ndarray) and g.dtype.kind in "iuf" and g.size == 1:
        return bool(g.reshape(-1)[0] >= 1)
    return False


class Lens:
    """MATLAB `macos.design.Lens` (Lens.m), a VALUE class: no method changes its receiver.

    Attributes: `R` (N radii, Inf = plano), `K` (N conics), `t` (N-1 thicknesses), `glass` (list of N-1 media: a name,
    a number >= 1 or a dict `name`/`B`/`C`), `D` (clear diameter, NaN = none), `semidia` (empty or N), `surf_names`
    (empty or N names), `name`, `source`.  Properties `N`, `z` (vertex positions, z[0] = 0), `span`.
    Refusals of the constructor are MATLAB's `validate_` asserts (identifier '')."""

    def __init__(self, *, R=(math.inf, math.inf), K=None, t=1.0, glass=None, D=math.nan, semidia=None,
                 surf_names=None, name="lens", source=""):
        self.R = _row(R, "R")
        self.K = _row([] if K is None else K, "K")
        self.t = _row(t, "t")
        if glass is None:
            glass = [1.5]
        if not isinstance(glass, (list, tuple)):
            raise DesignError("MATLAB:validation:UnableToConvert", "Invalid value for 'glass' argument. Value must be "
                              "a cell array.")
        self.glass = _copy_glass(glass)
        self.D = _scalar(D, "D")
        self.semidia = _row([] if semidia is None else semidia, "semidia")
        if surf_names is None:
            surf_names = []
        if not isinstance(surf_names, (list, tuple)):
            raise DesignError("MATLAB:validation:UnableToConvert", "Invalid value for 'surf_names' argument. Value "
                              "must be a cell array.")
        self.surf_names = list(surf_names)
        self.name = _text(name, "name")
        self.source = _text(source, "source")
        if self.K.size == 0:
            self.K = np.zeros(self.R.shape)
        self.validate_()

    @classmethod
    def _raw(cls, R, K, t, glass, D, semidia, surf_names, name, source):
        """A lens from already valid parts (MATLAB's property assignment, no `validate_`)."""
        L = object.__new__(cls)
        L.R, L.K, L.t, L.glass, L.D = R, K, t, glass, D
        L.semidia, L.surf_names, L.name, L.source = semidia, surf_names, name, source
        return L

    # ---- dependent properties ------------------------------------------------------------------------------------
    @property
    def N(self):
        return int(self.R.size)

    @property
    def z(self):
        """1xN vertex positions, z[0] = 0: `[0, cumsum(t)]`."""
        return np.concatenate([[0.0], np.cumsum(self.t)])

    @property
    def span(self):
        """First to last vertex: `sum(t)`."""
        return msum(self.t)

    # ---- methods -------------------------------------------------------------------------------------------------
    def curv(self):
        """1xN signed curvatures `1/R` (0 = plano, and 0 where R is not finite)."""
        with np.errstate(all="ignore"):
            c = 1.0 / self.R
        c[~np.isfinite(self.R)] = 0.0
        return c

    def index(self, lambda_nm):
        """1x(N-1) gap indices at `lambda_nm` (nm)."""
        n = np.zeros(self.N - 1)
        for k in range(self.N - 1):
            n[k] = glass(self.glass[k], lambda_nm)[0]
        return n

    def paraxial(self, lambda_nm):
        """First-order properties at `lambda_nm` (nm): a dict `efl power bfl ffl h1 h2 n c z y u lambda_nm` (lengths
        in the lens's unit; `bfl` from the last vertex to the rear focus, `ffl` from the first vertex to the front
        focus along -z).  Refuses (identifier '') an afocal lens."""
        n = self.index(lambda_nm)
        c = self.curv()
        y, u = _ynu_lens(self.t, np.concatenate([n, [1.0]]), c, 1.0, 0.0)
        if not (u[-1] != 0):
            _fail(sprintf("Lens.paraxial: %s is afocal (u' = 0)", self.name))
        efl = -1 / u[-1]
        bfl = _div(-y[-1], u[-1])
        Lf = self.flip()
        yf, uf = _ynu_lens(Lf.t, np.concatenate([n[::-1], [1.0]]), Lf.curv(), 1.0, 0.0)
        ffl = _div(-yf[-1], uf[-1])
        return {"efl": efl, "power": _div(1, efl), "bfl": bfl, "ffl": ffl, "h1": efl - ffl, "h2": bfl - efl, "n": n,
                "c": c, "z": self.z, "y": y, "u": u, "lambda_nm": lambda_nm}

    def sag(self, k, r):
        """Signed sag of surface `k` (1-based) at height `r` (float or array; NaN past the surface's extent)."""
        kk = float(k)
        if kk != math.floor(kk) or kk < 1:
            raise DesignError("MATLAB:badsubscript", "Index in position 1 is invalid. Array indices must be positive "
                              "integers or logical values.")
        k = int(kk)
        if k > self.N:
            raise _idx_err(self.N)
        c = float(self.curv()[k - 1])
        ra = np.asarray(r, dtype=float)
        if c == 0:
            s = np.zeros(ra.shape)
            return float(s) if ra.ndim == 0 else s
        with np.errstate(all="ignore"):
            r2 = ra * ra
            a = 1 - ((1 + float(self.K[k - 1])) * (c * c)) * r2
            s = (c * r2) / (1 + np.sqrt(np.fmax(a, 0)))
            s = np.where(a < 0, np.nan, s)
        return float(s) if ra.ndim == 0 else s

    def edge_thickness(self, r=None):
        """1x(N-1) axial gap between faces k and k+1 at height `r` (scalar: every face; N values: per face, the gap
        taking the larger of its two faces' heights); default `semidia`, else D/2."""
        N = self.N
        if r is None:
            r = self.semidia if self.semidia.size else self.D / 2
        ra = np.asarray(r, dtype=float)
        if ra.size == 1:
            rr = np.full(N, float(ra.reshape(-1)[0]))
        else:
            rr = ra.reshape(-1)
        e = np.zeros(N - 1)
        for k in range(1, N):
            if k + 1 > rr.size:
                raise _idx_err(rr.size)
            rk = float(np.fmax(rr[k - 1], rr[k]))
            e[k - 1] = (float(self.t[k - 1]) - self.sag(k, rk)) + self.sag(k + 1, rk)
        return e

    def flip(self):
        """The lens used backwards (surface N first); a plano face stays +Inf.  Returns a new lens."""
        R = -self.R[::-1]
        R[np.isinf(R)] = math.inf
        return Lens._raw(R, self.K[::-1].copy(), self.t[::-1].copy(), _copy_glass(self.glass[::-1]), self.D,
                         self.semidia[::-1].copy() if self.semidia.size else self.semidia.copy(),
                         self.surf_names[::-1] if self.surf_names else [], self.name, self.source)

    def scale(self, s):
        """Every length (radii, thicknesses, D, semidia) times `s`, which must be positive (identifier ''); a new lens."""
        if not (s > 0):
            _fail("Lens.scale: the factor must be positive")
        return Lens._raw(self.R * s, self.K.copy(), self.t * s, _copy_glass(self.glass), self.D * s,
                         self.semidia * s if self.semidia.size else self.semidia.copy(), list(self.surf_names),
                         self.name, self.source)

    def names(self):
        """The element name of every surface (`surf_names`, else `<name>S<k>`)."""
        if self.surf_names:
            return list(self.surf_names)
        return [sprintf("%sS%d", self.name, k) for k in range(1, self.N + 1)]

    def powered(self):
        """1-based numbers of the surfaces with a finite radius."""
        return np.nonzero(np.isfinite(self.R))[0] + 1

    def validate_(self):
        """Lens.m `validate_`: the asserts of the constructor, in MATLAB's order."""
        N = self.R.size
        if not N >= 2:
            _fail("Lens: at least two surfaces")
        if not bool(np.all(self.R != 0)):
            _fail("Lens: a radius of 0 is not a surface (Inf = plano)")
        if not self.K.size == N:
            _fail("Lens: K needs one conic per surface")
        if not (self.t.size == N - 1 and bool(np.all(self.t > 0))):
            _fail("Lens: t needs N-1 positive thicknesses")
        if not len(self.glass) == N - 1:
            _fail("Lens: glass needs one medium per gap (N-1)")
        for k in range(1, N):
            if not _glass_ok(self.glass[k - 1]):
                _fail(sprintf("Lens: glass{%d} must be a catalog name, 'air', an index >= 1 or a Sellmeier row struct",
                              k))
        if self.semidia.size:
            if not (self.semidia.size == N and bool(np.all(self.semidia > 0))):
                _fail("Lens: semidia must be 1xN positive")
        if self.surf_names:
            if not len(self.surf_names) == N:
                _fail("Lens: surf_names needs one name per surface")

    # ---- static constructors -------------------------------------------------------------------------------------
    @staticmethod
    def plano(f, D, *, mode="focus", n=1.5, Kc=math.nan, thickness=0.0, edge_margin=2.0, name="L"):
        """MATLAB `Lens.plano(f, D, ...)`: the plano singlet `Bench.add_lens` builds ('focus': powered front;
        'collimate': flat front).  `f` is the focal length, `D` the diameter (lengths in the lens's unit).  Refusals:
        `MATLAB:validators:mustBePositive`/`mustBeNonnegative`/`mustBeMember` for the arguments, '' when the faces
        would overlap."""
        _must_be_positive_arg(_scalar(f, "f"), 1)
        _must_be_positive_arg(_scalar(D, "D"), 2)
        _text(mode, "mode")
        if mode not in ("collimate", "focus"):
            raise DesignError("MATLAB:validators:mustBeMember", "Invalid value for 'mode' argument. Value must be a "
                              "member of this set:\n    'collimate'\n    'focus'\n")
        n = _scalar(n, "n")
        if not n > 0:
            raise DesignError("MATLAB:validators:mustBePositive",
                              "Invalid value for 'n' argument. Value must be positive.")
        Kc = _scalar(Kc, "Kc")
        thickness = _scalar(thickness, "thickness")
        if not thickness >= 0:
            raise DesignError("MATLAB:validators:mustBeNonnegative",
                              "Invalid value for 'thickness' argument. Value must be nonnegative.")
        edge_margin = _scalar(edge_margin, "edge_margin")
        if not edge_margin >= 0:
            raise DesignError("MATLAB:validators:mustBeNonnegative",
                              "Invalid value for 'edge_margin' argument. Value must be nonnegative.")
        _text(name, "name")
        f = float(f)
        D = float(D)
        Rm = (n - 1) * f
        if math.isnan(Kc):
            Kc = -(n * n) if mode == "focus" else 0.0
        sag = conic_sag(Rm, Kc, D / 2)
        t = thickness
        if t == 0:
            t = sag + edge_margin
        if not t > sag:
            _fail(sprintf("Lens.plano: thickness %.3g < powered-surface sag %.3g at r=%.3g -> faces overlap in the "
                          "beam.", t, sag, D / 2))
        if mode == "focus":
            return Lens(R=[Rm, math.inf], K=[Kc, 0], t=t, glass=[n], D=D, surf_names=[name + "pow", name + "flat"],
                        name=name, source="Bench.add_lens plano singlet (focus)")
        return Lens(R=[math.inf, -Rm], K=[0, Kc], t=t, glass=[n], D=D, surf_names=[name + "flat", name + "pow"],
                    name=name, source="Bench.add_lens plano singlet (collimate)")

    @staticmethod
    def from_iodc(Li):
        """MATLAB `Lens.from_iodc(Li)`: an IODC 2010 green-lens spec (a dict with `N`, `Rk` or `R` and `sgn`, `t`,
        `glass`, `name`, optional `semidia`) as a lens.  Radii from `Rk` when it is not empty, else `sgn * R` (a
        1-D array is a MATLAB ROW, a 2-D array is as shaped; a scalar times anything is elementwise, a row times a row
        is MATLAB's `MATLAB:innerdim`) with `R(sgn == 0) = Inf`.  A missing field is `MATLAB:nonExistentField`."""
        def fld(key):
            if key not in Li:
                raise DesignError("MATLAB:nonExistentField", 'Unrecognized field name "%s".' % key)
            return Li[key]

        N = int(fld("N"))
        if "Rk" in Li and np.size(Li["Rk"]) > 0:
            R = np.array(Li["Rk"], dtype=float).reshape(-1)
        else:
            sgn = np.array(fld("sgn"), dtype=float)
            Rr = np.array(fld("R"), dtype=float)
            if sgn.ndim == 0 or Rr.ndim == 0:
                with np.errstate(all="ignore"):
                    R = sgn * Rr
            else:
                a = sgn.reshape(1, -1) if sgn.ndim == 1 else sgn
                b = Rr.reshape(1, -1) if Rr.ndim == 1 else Rr
                if a.shape[1] != b.shape[0]:
                    raise DesignError("MATLAB:innerdim", _MSG_INNERDIM)
                R = np.zeros((a.shape[0], b.shape[1]))
                for i in range(a.shape[0]):
                    for j in range(b.shape[1]):
                        s = 0.0
                        for q in range(a.shape[1]):
                            s = s + a[i, q] * b[q, j]
                        R[i, j] = s
            R = R.reshape(-1)
            mask = (np.array(fld("sgn"), dtype=float).reshape(-1) == 0)
            if bool(np.any(mask[R.size:])):
                raise _idx_err(R.size)
            R[np.nonzero(mask[:R.size])[0]] = math.inf
        sd = []
        if "semidia" in Li and np.size(Li["semidia"]) > 0 and bool(np.all(np.isfinite(np.asarray(Li["semidia"],
                                                                                                   dtype=float)))):
            sd = np.array(Li["semidia"], dtype=float).reshape(-1)
        t = np.array(fld("t"), dtype=float).reshape(-1)
        if N - 1 > t.size:
            raise _idx_err(t.size)
        g = list(fld("glass"))
        if N - 1 > len(g):
            raise _idx_err(len(g))
        name = fld("name")
        return Lens(R=R, t=t[:N - 1], glass=g[:N - 1], semidia=sd, name=name,
                    source="challenges/iodc2010 green-lens spec")


# =====================================================================================================================
# lens_catalog
# =====================================================================================================================
_NUMRE = re.compile(r'[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?')
_WS = " \t\n\v\f\r\0"


def _str2double(s):
    """MATLAB `str2double` of one text: NaN when it is not a number (leading and trailing blanks allowed; a D
    exponent is read as E)."""
    s = s.strip(_WS)
    if re.fullmatch(r'[+-]?(\d+\.?\d*|\.\d+)([eEdD][+-]?\d+)?', s):
        return float(re.sub(r'[dD]', 'e', s))
    if re.fullmatch(r'[+-]?inf', s, re.I):
        return -math.inf if s.startswith("-") else math.inf
    if re.fullmatch(r'[+-]?nan', s, re.I):
        return math.nan
    return math.nan


def _sscanf_f(s):
    """MATLAB `sscanf(s, '%f').'`: the numbers read from the start of `s`, up to the first word that is not one."""
    out = []
    pos = 0
    while True:
        while pos < len(s) and s[pos] in _WS:
            pos += 1
        if pos >= len(s):
            break
        m = _NUMRE.match(s, pos)
        if m is None:
            m2 = re.compile(r'[+-]?(inf|nan)', re.I).match(s, pos)
            if m2 is None:
                break
            out.append(float(m2.group(0).lower()))
            pos = m2.end()
            continue
        out.append(float(m.group(0)))
        pos = m.end()
    return out


def _strsplit(s, d):
    """MATLAB `strsplit(s, d)` (collapsing runs of the delimiter, the default)."""
    return re.split(re.escape(d) + "+", s)


def _catalog_default():
    return os.path.join(paths.repo(), "app", "mmacos", "src", "+macos", "+design", "lens_catalog.txt")


def lens_catalog(part="", file=""):
    """MATLAB `[L, info] = macos.design.lens_catalog(part, 'file', file)` (lens_catalog.m): a vendor lens from the
    prescription table (default: the library's own `lens_catalog.txt`).  With no `part`: `(list of part names,
    info)` with `info` = dict `glass_rows`, `file`.  Else `(Lens, info)`, `info` = dict `part vendor efl bfl
    lambda_nm source glass_rows file`; a table glass becomes a dict row, any other stays a name.  Lengths mm,
    wavelengths nm.  Refusals (identifier ''): a missing table, a bad line, an unknown part."""
    _text(part, "part")
    _text(file, "file")
    f = file
    if not f:
        f = _catalog_default()
    if not os.path.isfile(f):
        _fail(sprintf("lens_catalog: table %s not found", f))
    with open(f, "rb") as fh:
        raw = fh.read()
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError:
        text = raw.decode("latin-1")
    txt = re.split(r'\r\n|\n|\r', text)
    parts = []
    G = []
    for i, line in enumerate(txt, 1):
        s = line.strip(_WS)
        if not s or s[0] == "#":
            continue
        fld = [q.strip(_WS) for q in _strsplit(s, "|")]
        key = fld[0].lower()
        if key == "glass":
            if not len(fld) == 5:
                _fail(sprintf("lens_catalog: %s line %d: a glass line has 5 fields", f, i))
            v = _sscanf_f(fld[2])
            if not len(v) == 6:
                _fail(sprintf("lens_catalog: %s line %d: six Sellmeier coefficients", f, i))
            G.append({"name": fld[1], "B": np.array(v[0:3]), "C": np.array(v[3:6]), "nd": _str2double(fld[3]),
                      "source": fld[4]})
        elif key == "part":
            if not len(fld) == 11:
                _fail(sprintf("lens_catalog: %s line %d: a part line has 11 fields", f, i))
            parts.append((fld[1], fld))
        else:
            _fail(sprintf("lens_catalog: %s line %d: unknown record '%s'", f, i, fld[0]))
    if not part:
        return [p[0] for p in parts], {"glass_rows": G, "file": f}
    k = None
    for q, p in enumerate(parts):
        if p[0].lower() == part.lower():
            k = q
            break
    if k is None:
        _fail(sprintf("lens_catalog: part %s is not in %s (parts: %s)", part, f, ", ".join(p[0] for p in parts)))
    fld = parts[k][1]
    R = [_str2double(q) for q in _strsplit(fld[3], ";")]
    t = [_str2double(q) for q in _strsplit(fld[4], ";")]
    gn = [q.strip(_WS) for q in _strsplit(fld[5], ";")]
    gl = []
    used = []
    for name in gn:
        ig = None
        for q, g in enumerate(G):
            if g["name"].lower() == name.lower():
                ig = q
                break
        if ig is None:
            gl.append(name)
        else:
            gl.append({"name": G[ig]["name"], "B": G[ig]["B"].copy(), "C": G[ig]["C"].copy()})
            used.append(G[ig])
    D = _str2double(fld[6])
    L = Lens(R=R, t=t, glass=gl, D=D, name=fld[1], source=sprintf("%s %s: %s", fld[2], fld[1], fld[10]))
    info = {"part": fld[1], "vendor": fld[2], "efl": _str2double(fld[7]), "bfl": _str2double(fld[8]),
            "lambda_nm": _str2double(fld[9]), "source": fld[10], "glass_rows": used, "file": f}
    return L, info


# =====================================================================================================================
# lens_pupils
# =====================================================================================================================
def lens_pupils(L, lambda_nm, stop=None, epd=math.nan, object=math.inf, image=math.nan):
    """MATLAB `P = macos.design.lens_pupils(L, lambda_nm, 'stop', [z_s a_s], 'epd', D, 'object', s, 'image', z)`
    (lens_pupils.m): the first-order layout of lens `L` with its stop, by the textbook y-nu trace.  Lengths in the
    lens's unit, `z` from surface 1's vertex along +z, `lambda_nm` in nm, `cone` in radians.  `stop` is `[z_s, a_s]`
    (a_s NaN: solved from `epd`), required.  Returns a dict `efl bfl z_focus z_img z_ep D z_xp Dxp fno fno_w u_img
    yP_unit z_obj cone object n c z z_s a_s lambda_nm`.  Refusals: '' (the asserts), `MATLAB:validators:
    mustBePositive` (wavelength), `MATLAB:nonExistentField` (no `stop`)."""
    if not isinstance(L, Lens):
        raise DesignError("MATLAB:validation:UnableToConvert", "Invalid argument at position 1. Value must be a "
                          "macos.design.Lens.")
    lam = _scalar(lambda_nm, "lambda_nm")
    _must_be_positive_arg(lam, 2)
    epd = _scalar(epd, "epd")
    obj = _scalar(object, "object")
    image = _scalar(image, "image")
    n = np.concatenate([L.index(lam), [1.0]])
    c = L.curv()
    z = L.z
    t = L.t
    N = L.N
    if stop is None:
        raise DesignError("MATLAB:nonExistentField", 'Unrecognized field name "stop".')
    st = np.array(stop, dtype=float).reshape(-1)
    if st.size != 2:
        raise DesignError("MATLAB:validation:IncompatibleSize", "Invalid value for 'stop' argument. Size must be "
                          "1-by-2.")
    z_s = float(st[0])
    fin = math.isfinite(obj)
    if not (not fin or obj > 0):
        _fail("lens_pupils: the object distance must be positive (in front of surface 1)")
    Pe = L.paraxial(lam)

    # ---- the marginal ray
    if fin:
        s = obj
        ym, um = _ynu_pupils(t, n, c, s, 1.0)
        u0m = 1
    else:
        ym, um = _ynu_pupils(t, n, c, 1.0, 0.0)
        u0m = 0
    if not (um[N - 1] != 0):
        _fail("lens_pupils: the image is at infinity")
    z_focus = float(z[N - 1]) - _div(ym[N - 1], um[N - 1])
    z_img = z_focus if math.isnan(image) else image
    h_m = _height(z, ym, um, u0m, z_s)
    if not (h_m != 0):
        _fail("lens_pupils: the marginal ray crosses the axis at the stop plane")

    # ---- the chief ray
    y0, u0 = _ynu_pupils(t, n, c, 0.0, 1.0)
    h0 = _height(z, y0, u0, 1, z_s)
    y1, u1 = _ynu_pupils(t, n, c, 1.0, 1.0)
    h1 = _height(z, y1, u1, 1, z_s)
    if not (h1 != h0):
        _fail("lens_pupils: degenerate chief-ray solve")
    yb = _div(-h0, h1 - h0)
    yc, uc = _ynu_pupils(t, n, c, yb, 1.0)
    z_ep = float(z[0]) - yb

    # ---- the stop size
    a_s = float(st[1])
    if math.isnan(a_s):
        if not (math.isfinite(epd) and epd > 0):
            _fail("lens_pupils: give the stop semi-diameter or 'epd'")
        if fin:
            u_need = _div(epd / 2, z_ep + s)
            a_s = abs(h_m) * u_need
        else:
            a_s = (abs(h_m) * epd) / 2
    if fin:
        u0_edge = _div(a_s, abs(h_m))
        D = (2 * u0_edge) * (z_ep + s)
        cone = 2 * mlmath.atan(u0_edge)
        u_img = um[N - 1] * u0_edge
    else:
        D = _div(2 * a_s, abs(h_m))
        cone = math.nan
        u_img = (um[N - 1] * D) / 2
    if uc[N - 1] != 0:
        z_xp = float(z[N - 1]) - _div(yc[N - 1], uc[N - 1])
        Dxp = _div((2 * a_s) * abs(_height(z, ym, um, u0m, z_xp)), abs(h_m))
    else:
        z_xp = math.inf
        Dxp = math.inf
    yP_unit = float(yc[N - 1]) + (z_img - float(z[N - 1])) * float(uc[N - 1])

    return {"efl": Pe["efl"], "bfl": Pe["bfl"], "z_focus": z_focus, "z_img": z_img, "z_ep": z_ep, "D": D,
            "z_xp": z_xp, "Dxp": Dxp, "fno": _div(abs(Pe["efl"]), D), "fno_w": _div(1, 2 * abs(u_img)),
            "u_img": float(u_img), "yP_unit": yP_unit, "z_obj": -obj, "cone": cone, "object": obj, "n": n[:N - 1],
            "c": c, "z": z, "z_s": z_s, "a_s": a_s, "lambda_nm": lam}


# =====================================================================================================================
# lens_emit
# =====================================================================================================================
def _nm(s):
    """lens_emit's `nm`: `sprintf('%.15E', s)`."""
    return sprintf("%.15E", s)


def _medium(g):
    """lens_emit's `medium_`."""
    if isinstance(g, dict):
        return str(g["name"])
    if isinstance(g, str):
        return g
    return sprintf("n=%.6g", g)


def _stop_gap(L, P, js_in):
    """lens_emit.m `stop_gap_`: the lens surface the stop follows (0 = ahead of surface 1, N = behind the last).
    Warns `macos:design:lens_emit:stopSide` (a DesignWarning) when both sides of a vertex the stop sits on are glass."""
    TOL = 1e-9
    N = L.N
    z = L.z
    z_s = P["z_s"]
    if not math.isnan(js_in):
        js = js_in
        if not (js == np.rint(js) and js >= 0 and js <= N):
            raise DesignError("macos:design:lens_emit:stopAfter", sprintf(
                "lens_emit: stop_after must be a surface index 0 .. %d", N))
        ji = int(js)
        if not ((ji == 0 or z[ji - 1] <= z_s + TOL) and (ji == N or z_s <= z[ji] + TOL)):
            raise DesignError("macos:design:lens_emit:stopAfter", sprintf(
                "lens_emit: stop_after = %d, but the stop at z = %.9g is not between surface %d and surface %d",
                ji, z_s, ji, ji + 1))
        return ji
    js0 = int(np.count_nonzero(z < z_s - TOL))
    ntie = int(np.count_nonzero(np.abs(z - z_s) <= TOL))
    js = js0
    if ntie == 0:
        return js
    cand = list(range(js0, js0 + ntie + 1))
    n_gap = np.concatenate([[1.0], np.asarray(P["n"], dtype=float).reshape(-1), [1.0]])
    air = [abs(n_gap[q] - 1) < 1e-9 for q in cand]
    if sum(air) == 1:
        js = cand[air.index(True)]
    elif not any(air):
        warnings.warn(DesignWarning("macos:design:lens_emit:stopSide", sprintf(
            "lens_emit: the stop at z = %.9g sits on the vertex of surface %d, which has glass on both sides; "
            "it is written ahead of that surface.  Give 'stop_after' to choose the side.", z_s, js0 + 1)))
    return js


_CALIB_EMPTY_LENS = ("tol", "ray_grid", "fov_weights", "wavelengths_nm", "var_R", "var_pos")


def _any_eq(a, k):
    return bool(np.any(np.asarray(a, dtype=float).reshape(-1) == k))


def lens_emit(L, P, path, nGridpts=97, standoff=100, stop_clips=False, stop_after=math.nan, apertures=None,
              calib=None, title=""):
    """MATLAB `E = macos.design.lens_emit(L, P, path, ...)` (lens_emit.m): write the lens and its stop as a MACOS
    evaluation deck at `path` (BaseUnits mm, WaveUnits nm, light along +z, surface 1's vertex at z = 0, CODE V radii:
    KrElt = -R) and return the element map: a dict `iSurf iStop iImgRet iXP iFP nElt path z_img z_src lambda_mm D
    finite semidia standoff stop_after`.  `P` is the dict of `lens_pupils`; `calib` a dict (None or {} = no CALIB
    block); `standoff` in the lens's unit.  A refusal part-way leaves the file as MATLAB leaves it (the text written
    so far).  Refusals: '' (asserts), `macos:design:lens_emit:stopAfter`, `MATLAB:badsubscript` (apertures asked of a
    lens without `semidia`)."""
    N = L.N
    nGridpts = _scalar(nGridpts, "nGridpts")
    standoff = _scalar(standoff, "standoff")
    stop_after = _scalar(stop_after, "stop_after")
    stop_clips = bool(_scalar(stop_clips, "stop_clips"))
    _text(path, "path")
    _text(title, "title")
    cal = {} if calib is None else calib
    if not isinstance(cal, dict):
        raise DesignError("MATLAB:validation:UnableToConvert", "Invalid value for 'calib' argument. Value must be a "
                          "struct.")
    do_opt = len(cal) > 0
    if apertures is None or (hasattr(apertures, "__len__") and len(apertures) == 0):
        apert = L.semidia.size > 0
    else:
        apert = bool(apertures)
    fin = math.isfinite(P["object"])
    dflt = {"fields_deg": 0, "var_R": [], "var_pos": [], "var_fp": False, "max_iters": 30, "tol": [], "ray_grid": [],
            "fov_weights": [], "fex": True, "wavelengths_nm": []}
    if do_opt:
        for key in cal:
            if key not in dflt:
                _fail(sprintf("lens_emit: unknown calib field %s", key))
            dflt[key] = cal[key]
        for key in _CALIB_EMPTY_LENS:                     # None is MATLAB's [] ("not given")
            if dflt[key] is None:
                dflt[key] = np.zeros(0)
        cal = dflt
    if do_opt and fin and bool(np.any(np.asarray(cal["fields_deg"], dtype=float).reshape(-1) != 0)):
        _fail("lens_emit: a finite-object CALIB deck is on axis only")

    # ---- elements in the order the light meets them
    js = _stop_gap(L, P, stop_after)
    kind = [1] * js + [0] + [1] * (N - js)
    kk = list(range(1, js + 1)) + [0] + list(range(js + 1, N + 1))

    z_img = P["z_img"]
    z_xp0 = P["z_xp"]
    if not math.isfinite(z_xp0):
        z_xp0 = z_img - 1e6
    z_xp0 = z_img - abs(z_img - z_xp0)
    z_front = float(np.fmin.reduce(np.concatenate([L.z, [P["z_s"]]])))
    if fin:
        dlt = float(np.fmin(1, 0.01 * P["object"]))
        z_src = P["z_obj"] + dlt
        if not z_src < z_front:
            _fail("lens_emit: the object is inside the lens")
    else:
        if do_opt:
            standoff = float(np.fmax(standoff, z_img - z_front))
        z_src = float(np.fmin(P["z_ep"], z_front)) - standoff

    try:
        fh = open(path, "w", encoding="utf-8", newline="")
    except OSError:
        _fail(sprintf("lens_emit: cannot write %s", path))
    buf = []

    def w(fmt, *args):                                    # MATLAB: fprintf(fid, [fmt '\n'], args...)
        buf.append(sprintf(fmt + "\n", *args))

    try:
        E = _lens_emit_body(L, P, w, N, do_opt, cal, apert, fin, kind, kk, js, z_img, z_xp0, z_front, z_src, dlt if
                            fin else None, nGridpts, stop_clips, title, path)
    finally:
        fh.write("".join(buf))
        fh.close()
    return E


def _lens_emit_body(L, P, w, N, do_opt, cal, apert, fin, kind, kk, js, z_img, z_xp0, z_front, z_src, dlt, nGridpts,
                    stop_clips, title, path):
    nm = _nm
    ttl = title if title else L.name
    w("%% %s -- emitted by macos.design.lens_emit", ttl)
    w("%% Lens %s: R [%s] mm, t [%s] mm, media {%s}; stop at z = %.6g mm.", L.name,
      " ".join(sprintf("%.6g", r) for r in L.R), " ".join(sprintf("%.6g", v) for v in L.t),
      ", ".join(_medium(g) for g in L.glass), P["z_s"])
    if L.source:
        w("%% Source of the prescription: %s", L.source)
    w("%% Light travels +z, surface 1 at z = 0; CODE V radii, KrElt = -R.")
    w("%% Source Definition")
    w("        ChfRayDir=  0.0E+00  0.0E+00  1.0E+00")
    w("        ChfRayPos=  0.0E+00  0.0E+00  %s", nm(z_src))
    if fin:
        w("          zSource=  %s", nm(-dlt))
    else:
        w("          zSource=  1.0E+22")
    w("        BaseUnits=  mm")
    w("        WaveUnits=  nm")
    w("           IndRef=  1.0E+00")
    w("           Extinc=  0.0E+00")
    wl_extra = np.asarray(cal["wavelengths_nm"], dtype=float).reshape(-1) if do_opt else np.zeros(0)
    if do_opt and wl_extra.size > 0:
        wl = [P["lambda_nm"]] + [float(v) for v in wl_extra if v != P["lambda_nm"]]
        for q in wl:
            w("       OptWaveLen=  %s", nm(q))
    else:
        w("          Wavelen=  %s", nm(P["lambda_nm"]))
    w("             Flux=  1.0E+00")
    if fin:
        w("         Aperture=  %s", nm(P["cone"]))
    else:
        w("         Aperture=  %s", nm(P["D"]))
    w("         Obscratn=  0.0E+00")
    w("         GridType=  Circular")
    w("         nGridpts=  %d", nGridpts)
    w("            xGrid=  1.0E+00  0.0E+00  0.0E+00")
    w("            yGrid=  0.0E+00  1.0E+00  0.0E+00")
    nElt = N + 4
    if do_opt:
        w("        OptTarget=  WFE")
        w("         OptWFElt=  %d", N + 3)
        w("       OptMaxItrs=  %d", cal["max_iters"])
        if np.size(cal["tol"]) > 0:
            w("           OptTol=  %s", nm(np.asarray(cal["tol"], dtype=float).reshape(-1)))
        if cal["fex"]:
            w("           OptFEX=  Yes")
        else:
            w("           OptFEX=  No")
        if np.size(cal["ray_grid"]) > 0:
            w("       OptRayGrid=  %d", np.asarray(cal["ray_grid"], dtype=float).reshape(-1))
        fd = np.asarray(cal["fields_deg"], dtype=float).reshape(-1)
        fo = [float(v) for v in fd if v > 0]
        for th in fo:
            rad = th * (math.pi / 180)
            d = [0.0, float(mlmath.sin(rad)), float(mlmath.cos(rad))]
            fac = _div(P["z_ep"] - z_src, d[2])
            cp = [0 - fac * d[0], 0 - fac * d[1], P["z_ep"] - fac * d[2]]
            w("     OptChfRayDir=  %s  %s  %s", nm(d[0]), nm(d[1]), nm(d[2]))
            w("     OptChfRayPos=  %s  %s  %s", nm(cp[0]), nm(cp[1]), nm(cp[2]))
        fw = np.asarray(cal["fov_weights"], dtype=float).reshape(-1)
        if fw.size > 0:
            if not (fw.size == 1 + len(fo) and bool(np.all(fw > 0))):
                _fail(sprintf("lens_emit: fov_weights needs %d positive weights (on-axis first)", 1 + len(fo)))
            w("         OptFOVWt=  %s", "  ".join(nm(v) for v in fw))
        else:
            w("         OptFOVWt=  %s", ("1 " * (1 + len(fo))).strip())
    w("%% Element Definitions")
    w("             nElt=  %d", nElt)

    iSurf = np.zeros(N)
    iStop = 0
    ie = 0
    n_prev = 1.0
    for it in range(len(kind)):
        ie += 1
        if kind[it] == 1:
            k = kk[it]
            iSurf[k - 1] = ie
            nmk = L.names()
            w("             iElt=  %d", ie)
            w("          EltName=  %s", nmk[k - 1])
            w("          Element=  Refractor")
            if math.isfinite(L.R[k - 1]):
                w("          Surface=  Conic")
                w("            KrElt=  %s", nm(-L.R[k - 1]))
                w("            KcElt=  %s", nm(L.K[k - 1]))
            else:
                w("          Surface=  Flat")
                w("            KrElt=  -1.0E+22")
                w("            KcElt=  0.0E+00")
            w("           psiElt=  0.0E+00  0.0E+00  1.0E+00")
            w("           VptElt=  0.0E+00  0.0E+00  %s", nm(L.z[k - 1]))
            w("           RptElt=  0.0E+00  0.0E+00  %s", nm(L.z[k - 1]))
            if k < N:
                n_k, S = glass(L.glass[k - 1], P["lambda_nm"])
            else:
                n_k = 1.0
                S = {"B": np.zeros(0)}
            w("           IndRef=  %s", nm(n_k))
            if np.size(S["B"]) > 0:
                w("         GlassElt=  %s", S["name"])
                w("        GlassType=  Sellmeier")
                w("        GlassCoef=  %s", "  ".join(sprintf("%.12G", v) for v in np.concatenate([S["B"], S["C"]])))
            w("           Extinc=  0.0E+00")
            if do_opt:
                m = [0] * 8
                m[5] = int(_any_eq(cal["var_pos"], k))
                m[6] = int(_any_eq(cal["var_R"], k) and math.isfinite(L.R[k - 1]))
                if _any_eq(cal["var_R"], k) and not math.isfinite(L.R[k - 1]):
                    _fail(sprintf("lens_emit: surface %d is plano; a radius DOF needs a curved seed", k))
                if any(m):
                    w("           VarElt=  %s", " ".join(sprintf("%d", v) for v in m))
            w("            nCoat=  0")
            w("             xObs=  1.0E+00  0.0E+00  0.0E+00")
            w("             nObs=  0")
            if apert:
                w("           ApType=  Circular")
                if k > L.semidia.size:
                    raise DesignError("MATLAB:badsubscript", "Index exceeds array bounds.")
                w("            ApVec=  %s  0.0E+00  0.0E+00", nm(L.semidia[k - 1]))
            else:
                w("           ApType=  None")
            w("         PropType=  Geometric")
            w("             zElt=  1.0E+22")
            w("          nECoord=  -6")
            n_prev = n_k
        else:
            iStop = ie
            w("             iElt=  %d", ie)
            w("          EltName=  Stop")
            w("          Element=  Reference")
            w("          Surface=  Flat")
            w("            KrElt=  -1.0E+22")
            w("            KcElt=  0.0E+00")
            w("           psiElt=  0.0E+00  0.0E+00  1.0E+00")
            w("           VptElt=  0.0E+00  0.0E+00  %s", nm(P["z_s"]))
            w("           RptElt=  0.0E+00  0.0E+00  %s", nm(P["z_s"]))
            w("           IndRef=  %s", nm(n_prev))
            w("           Extinc=  0.0E+00")
            w("            nCoat=  0")
            w("             xObs=  1.0E+00  0.0E+00  0.0E+00")
            w("             nObs=  0")
            if do_opt:
                w("           ApStop=  0.0E+00  0.0E+00")
            if stop_clips:
                w("           ApType=  Circular")
                w("            ApVec=  %s  0.0E+00  0.0E+00", nm(P["a_s"]))
            else:
                w("           ApType=  None")
            w("         PropType=  Geometric")
            w("             zElt=  1.0E+22")
            w("          nECoord=  -6")
    var_fp = do_opt and bool(cal["var_fp"])
    _tail(w, nm, ie + 1, "ImgReturn", "Return", "Flat", -1e22, z_img, 1e22, 1e22, False)
    _tail(w, nm, ie + 2, "ExitPupil", "Return", "Conic", -(z_img - z_xp0), z_xp0, 1e22, abs(z_img - z_xp0), False)
    _tail(w, nm, ie + 3, "Image", "FocalPlane", "Flat", -1e22, z_img, 0, 1e22, var_fp)
    w("")
    w("         nOutCord=  5")
    w("             Tout=  1.0D+00  0.0D+00  0.0D+00  0.0D+00  0.0D+00  0.0D+00  0.0D+00")
    w("                    0.0D+00  1.0D+00  0.0D+00  0.0D+00  0.0D+00  0.0D+00  0.0D+00")
    w("                    0.0D+00  0.0D+00  0.0D+00  1.0D+00  0.0D+00  0.0D+00  0.0D+00")
    w("                    0.0D+00  0.0D+00  0.0D+00  0.0D+00  1.0D+00  0.0D+00  0.0D+00")
    w("                    0.0D+00  0.0D+00  0.0D+00  0.0D+00  0.0D+00  0.0D+00  1.0D+00")
    if not ie + 3 == nElt:
        _fail("lens_emit: element count")
    sd = L.semidia.copy() if apert else np.full(N, math.inf)
    return {"iSurf": iSurf, "iStop": iStop, "iImgRet": ie + 1, "iXP": ie + 2, "iFP": ie + 3, "nElt": nElt,
            "path": path, "z_img": z_img, "z_src": z_src, "lambda_mm": P["lambda_nm"] * 1e-6, "D": P["D"],
            "finite": fin, "semidia": sd, "standoff": z_front - z_src, "stop_after": js}


def _tail(w, nm, ie, name, elt, srf, kr, z, extinc, zelt, var_fp):
    """lens_emit.m `tail_`: one element of the deck's tail (image Return, exit-pupil Return, FocalPlane)."""
    w("             iElt=  %d", ie)
    w("          EltName=  %s", name)
    w("          Element=  %s", elt)
    w("          Surface=  %s", srf)
    w("            KrElt=  %s", nm(kr))
    w("            KcElt=  0.0E+00")
    w("           psiElt=  0.0E+00  0.0E+00  1.0E+00")
    w("           VptElt=  0.0E+00  0.0E+00  %s", nm(z))
    w("           RptElt=  0.0E+00  0.0E+00  %s", nm(z))
    w("           IndRef=  1.0E+00")
    w("           Extinc=  %s", nm(extinc))
    if var_fp:
        w("           VarElt=  0 0 0 0 0 1 0 0")
    w("            nCoat=  0")
    w("             nObs=  0")
    w("           ApType=  None")
    w("         PropType=  Geometric")
    w("             zElt=  %s", nm(zelt))
    w("          nECoord=  -6")


# =====================================================================================================================
# lens_eval
# =====================================================================================================================
def lens_eval(E, P, theta_deg, lambda_nm=math.nan, standoff=math.nan):
    """MATLAB `F = macos.design.lens_eval(E, P, theta_deg, 'lambda_nm', l, 'standoff', s)` (lens_eval.m): RMS wavefront
    error and distortion of ONE field (`theta_deg` degrees, +y; 0 for a finite object) of the deck `lens_emit`
    wrote, which must be loaded in the engine (`session.macos(size)`, then load).  `lambda_nm` in nm, `standoff` in
    the lens's unit (NaN: the deck's).  Returns a dict `xp_virtual rms_mm rms_waves rms_waves_opd W M nLaunched nLost
    yR yP dist_pct xp theta_deg` (`rms_mm` in mm, `rms_waves` in waves at the deck's wavelength, `W` and `M` as
    `macos.opd()` and `macos.opd_mask()` return them, raw orientation [x, y]; `xp` a dict `vpt psi rad`).

    Engine wrappers (MATLAB -> binding): `opd_ref('chief')` -> `opd_ref('chief')`; `set_src_fov('src_dir', d,
    'src_pos', p)` -> `src_fov()[0]` (the current zSrc) then `lib.api.set_src_fov(zSrc, p, d)` (the binding's own
    `src_fov` normalizes `d` first; MATLAB passes it as it is); `stop(i)` -> `stop(i)`; `fex(1)` ->
    `pupilq.fex(1)`; `trace(k)` -> `trace_rays(k)`; `get_ray_info(n)` -> `getRayInfo(n)`; `set_xp` ->
    `lib.api.xp_set` (the binding's `xp` normalizes psi); `opd()` -> `opd()`; `opd_mask()` -> `opd_mask()`."""
    from .pupilq import fex as _fex
    theta_deg = _scalar(theta_deg, "theta_deg")
    if not theta_deg >= 0:
        raise DesignError("MATLAB:validators:mustBeNonnegative",
                          "Invalid argument at position 3. Value must be nonnegative.")
    lambda_nm = _scalar(lambda_nm, "lambda_nm")
    standoff = _scalar(standoff, "standoff")
    m = session.engine()
    lam_mm = E["lambda_mm"]
    if math.isfinite(lambda_nm):
        lam_mm = lambda_nm * 1e-6
    with session.quiet():
        m.opd_ref("chief")
    th = theta_deg * (math.pi / 180)
    if E["finite"]:
        if not theta_deg == 0:
            _fail("lens_eval: a finite-object deck is evaluated on axis only")
    else:
        d = np.array([0.0, float(mlmath.sin(th)), float(mlmath.cos(th))])
        sb = standoff
        if math.isnan(sb):
            sb = E["standoff"]
        s_back = float(np.fmax(sb, P["z_ep"] - E["z_src"]))
        pos = np.array([0.0, 0.0, P["z_ep"]]) - s_back * d
        with session.quiet():
            zsrc = float(m.src_fov()[0])
            if not m.lib.api.set_src_fov(zsrc, pos, d):
                raise DesignError("", "MACOS execution error")
    with session.quiet():
        m.stop(int(E["iStop"]))
    vpt, psi, rad = _fex(1)
    xvpt = np.array(vpt, dtype=float).reshape(-1)
    xpsi = np.array(psi, dtype=float).reshape(-1)
    xrad = float(rad)
    with session.quiet():
        _r, n_img, _np = m.trace_rays(int(E["iImgRet"]))
        pos_i, dir_i, _o, _a, _b = m.getRayInfo(int(n_img))
    C_img = np.asarray(pos_i, dtype=float)[:, 0]
    d0 = np.asarray(dir_i, dtype=float)[:, 0]
    dz = -d0 / norm3(d0)
    xp_virtual = norm3((xvpt - xrad * xpsi) - C_img) > 1e-3 * float(np.fmax(1, abs(xrad)))
    if xp_virtual:
        r = abs(xrad)
        xvpt = C_img - r * dz
        xpsi = dz.copy()
        xrad = -r
        with session.quiet():
            if not m.lib.api.xp_set(xvpt, xpsi, xrad):
                raise DesignError("", "MACOS execution error")
    with session.quiet():
        _r, n_xp, _np = m.trace_rays(int(E["iXP"]))
        _p, _d, opl, ok_t, ok_p = m.getRayInfo(int(n_xp))
    opl = np.asarray(opl, dtype=float).reshape(-1)
    okx = np.asarray(ok_t, dtype=bool).reshape(-1) & np.asarray(ok_p, dtype=bool).reshape(-1)
    Wx = opl[okx] - opl[0]
    dd = Wx - mmean(Wx)
    rms_mm = math.sqrt(mmean(dd * dd))
    rms_waves = _div(rms_mm, lam_mm)
    with session.quiet():
        W = np.asarray(m.opd(), dtype=float)
        M = np.asarray(m.opd_mask(), dtype=bool)
    sel = M & np.isfinite(W) & (np.abs(W) < 1e30)
    v = W.ravel(order="F")[sel.ravel(order="F")]
    dv = v - mmean(v)
    rms_waves_opd = _div(math.sqrt(mmean(dv * dv)), lam_mm)
    with session.quiet():
        _r, n_fp, _np = m.trace_rays(int(E["iFP"]))
        _p, _d, _o, ok_t, ok_p = m.getRayInfo(int(n_fp))
        pos_f = np.asarray(_p, dtype=float)
    ok = np.asarray(ok_t, dtype=bool).reshape(-1) & np.asarray(ok_p, dtype=bool).reshape(-1)
    yR = float(pos_f[1, 0])
    yP = 0.0 if E["finite"] else P["yP_unit"] * float(mlmath.tan(th))
    dist_pct = _div(100 * (yR - yP), yP) if theta_deg > 0 else math.nan
    return {"xp_virtual": bool(xp_virtual), "rms_mm": rms_mm, "rms_waves": rms_waves,
            "rms_waves_opd": rms_waves_opd, "W": W, "M": M, "nLaunched": int(ok.size), "nLost": int(np.count_nonzero(~ok)),
            "yR": yR, "yP": yP, "dist_pct": dist_pct,
            "xp": {"vpt": xvpt, "psi": xpsi, "rad": xrad}, "theta_deg": theta_deg}
