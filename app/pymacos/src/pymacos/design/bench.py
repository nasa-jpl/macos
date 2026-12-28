"""Step D9a: MATLAB's `macos.design.Bench` (Bench.m): a sequential optical-bench builder.

A bench is laid out along its CHIEF RAY, one optic after another, each placed a given DISTANCE along the current chief
ray, and written as a MACOS prescription (`emit`).  The class never calls the engine: everything it computes and
every byte it writes is plain arithmetic, equal to MATLAB's on every machine.

Handle semantics.  MATLAB's `Bench` is a handle class: a method changes the bench it is called on; so does this one.
Two benches share nothing (each has its own element list and its own vectors).

Element numbers.  MATLAB's `E(k)` is `E[k - 1]` here: every index a method returns (`add_baffle`, `O['i']`, `idx`, ...)
is MATLAB's 1-BASED element number, and `elt(k)` returns the record of element number k (`E[k - 1]`).  An element
record is a dict with MATLAB's 23 fields in MATLAB's order (name, element, surface, Kr, Kc, psi, vpt, rpt, indref,
extinc, aptype, aprad, gridfile, gridn, griddx, polaxis, retard, coat, glass, glasscoef, proptype, zelt, s); vectors
are arrays of 3 floats; `coat` is an L x 3 array (0 x 3 when there is none).  A method that returns a struct returns
a dict; `add_bs_reflect` returns `(i, bs)`.  Tokens (a beamsplitter `bs`, a `plate`, a `pbs_cube`) are dicts, and a
method that is given one never changes it.

Conventions (Bench.m, header):
  * Lengths are in the bench's BaseUnits (`baseunits`, default 'mm'): every distance, radius, thickness and the
    wavelength.  The builder never converts, except to ask the glass catalogue for an index (`nm_per_unit`).
  * `aperture` is the point source's FULL cone angle in radians (N.A. 0.1 means 2*asin(0.1)).
  * The chief ray starts at `pos` along `dir` and is followed analytically: reflected at mirrors, Snell-refracted
    through flat interfaces.  Every element is centred on it (VptElt = RptElt = the chief crossing), except an
    off-axis section, whose pole (RptElt, where the beam hits) is not its parent vertex (VptElt); ask `Bench.station`
    for an element's place on the beam, never `vpt`.  `s` of a record is the chief path length at the moment the
    element is pushed (after the step that places it).
  * A mirror's (or fold's) normal is `psi = unit(out - d_in)`, facing the incoming beam; a retro mirror's is `-d_in`.
  * Curved mirrors: `Kr` is ALWAYS NEGATIVE and psi points toward the centre of curvature (the concave direction);
    a convex working side (an Offner secondary) is geometry, never a sign flip.
  * A lens surface is a Refractor with `Kr = -R` and psi along the chief (the converging-front pairing).  Lens modes
    of `add_lens`: 'collimate' = FLAT front, POWERED back, `Kr = +(n-1) f`, DIST locates the powered (back) surface;
    'focus' = POWERED front, flat back, `Kr = -(n-1) f`.  The default thickness is `sag + edge_margin`; it must
    exceed the sag or the faces cross in the beam (refused).
  * The off-axis parabola's parent has its vertex at `vpt` and its pole (the beam's hit) at `rpt`, psi is the parent
    axis; `aprad` is metadata only (ApType stays None).
  * The local frames of an element: xObs = `perp(psi)`, GridData maps use pData = vertex, zData = psi.
  * Every prescription ends with the nOutCord=5 / Tout block.
Faults of the MATLAB code are reproduced as they are; see the report of step D9a.
"""
import math
import sys

import numpy as np

from .errors import DesignError
from .glass import glass as _glass
from .lens import Lens, _copy_glass, _div, conic_sag as _conic_sag
from .mlmath import _acosd
from .mltext import sprintf
from .telescope.mlinalg import cross3, dot3, norm3, rowtimes3

__all__ = ["Bench"]

_UNITS = ("m", "cm", "mm", "um", "nm", "in", "ft")
_FIELDS = ("name", "element", "surface", "Kr", "Kc", "psi", "vpt", "rpt", "indref", "extinc", "aptype", "aprad",
           "gridfile", "gridn", "griddx", "polaxis", "retard", "coat", "glass", "glasscoef", "proptype", "zelt", "s")


# ---------------------------------------------------------------------------------------------------------------------
# argument checks with MATLAB's texts (an `arguments` block: position counts from the first argument after the object)
# ---------------------------------------------------------------------------------------------------------------------
def _where(w):
    if isinstance(w, int):
        return "Invalid argument at position %d. " % w
    return "Invalid value for '%s' argument. " % w


def _fail(msg):
    """A bare MATLAB `assert(false, msg)` or `error(msg)`: empty identifier."""
    raise DesignError("", msg)


def _dbl(x, w):
    """`(1,1) double`."""
    a = np.asarray(x)
    if a.size != 1 or a.dtype.kind not in "biuf":
        raise DesignError("MATLAB:validation:IncompatibleSize", _where(w) + "Value must be a scalar double.")
    return float(a.reshape(-1)[0])


def _positive(x, w):
    v = _dbl(x, w)
    if not v > 0:
        raise DesignError("MATLAB:validators:mustBePositive", _where(w) + "Value must be positive.")
    return v


def _nonneg(x, w):
    v = _dbl(x, w)
    if not v >= 0:
        raise DesignError("MATLAB:validators:mustBeNonnegative", _where(w) + "Value must be nonnegative.")
    return v


def _greater(x, lim, w):
    v = _dbl(x, w)
    if not v > lim:
        raise DesignError("MATLAB:validators:mustBeGreaterThan",
                          _where(w) + "Value must be greater than %g." % lim)
    return v


def _char(x, w):
    """`(1,:) char`."""
    if not isinstance(x, str):
        raise DesignError("MATLAB:validation:UnableToConvert", _where(w) + "Value must be text.")
    return x


def _member(x, members, w):
    """`mustBeMember(x, members)`: text members or numbers."""
    ok = False
    if members and isinstance(members[0], str):
        ok = isinstance(x, str) and x in members
    else:
        ok = (not isinstance(x, str)) and any(x == m for m in members)
    if not ok:
        if isinstance(members[0], str):
            lst = "".join("    '%s'\n" % m for m in members)
        else:
            lst = "".join("    %g\n" % m for m in members)
        raise DesignError("MATLAB:validators:mustBeMember",
                          _where(w) + "Value must be a member of this set:\n" + lst)
    return x


def _vec3(x, w):
    """`(3,1) double`: any vector of 3 numbers (a row is turned into a column); a scalar is expanded to three equal
    numbers, as MATLAB's argument block does."""
    a = np.asarray(x)
    if a.dtype.kind in "biuf" and a.size == 1:
        return np.full(3, float(a.reshape(-1)[0]))
    if a.dtype.kind not in "biuf" or a.size != 3 or (a.ndim > 1 and sorted(a.shape)[-2] != 1):
        raise DesignError("MATLAB:validation:IncompatibleSize", _where(w) + "Value must be a vector with 3 elements.")
    return np.array(a, dtype=float).reshape(3)


def _col(x, w):
    """`(:,1) double`: a vector of any length, as a flat array."""
    a = np.asarray(x)
    if a.dtype.kind not in "biuf" or (a.ndim > 1 and sorted(a.shape)[-2] > 1):
        raise DesignError("MATLAB:validation:IncompatibleSize", _where(w) + "Value must be a column vector.")
    return np.array(a, dtype=float).reshape(-1)


def _acosd_real(c):
    """MATLAB `acosd(c)` as `sprintf` prints it.  For |c| > 1 (a dot product of two unit vectors that came out
    1 + 2.2e-16) MATLAB's acosd is complex, 0 + 1.2e-6i, and the record's message prints one number, `0.0000`: the real
    part, which is 0 for c > 1 and 180 for c < -1 (the latter NOT PINNED)."""
    if abs(c) > 1:
        return 0.0 if c > 0 else 180.0
    return _acosd(c)


def _is_nan(x):
    return x != x


def _round(x):
    """MATLAB `round`: half away from zero."""
    if not math.isfinite(x):
        return x
    a = abs(x)
    r = math.floor(a)
    if a - r >= 0.5:
        r += 1.0
    return math.copysign(r, x) if r != 0 else math.copysign(0.0, x)


def _coat(x, w):
    """`(:,3) double`: an L x 3 array (a row of 3 is one layer, [] is none)."""
    if x is None:
        return np.zeros((0, 3))
    a = np.array(x, dtype=float)
    if a.size == 0:
        return np.zeros((0, 3))
    if a.ndim == 1:
        a = a.reshape(1, -1)
    if a.ndim != 2 or a.shape[1] != 3:
        raise DesignError("MATLAB:validation:IncompatibleSize", _where(w) + "Size must be N-by-3.")
    return a


def _need(v, name):
    """A required option that was not given: MATLAB's `opts.<name>` of a struct without the field."""
    if v is None:
        raise DesignError("MATLAB:nonExistentField", 'Unrecognized field name "%s".' % name)
    return v


def _mmax(vals):
    """MATLAB `max` of a few numbers: NaN is ignored, an all-NaN list gives NaN, the first of equals."""
    m = math.nan
    for v in vals:
        if _is_nan(v):
            continue
        if _is_nan(m) or v > m:
            m = v
    return m


def _sub_row(x, w):
    """`(1,:) double = []`: None is empty."""
    if x is None:
        return np.zeros(0)
    a = np.asarray(x)
    if a.dtype.kind not in "biuf" or (a.ndim > 1 and sorted(a.shape)[-2] > 1):
        raise DesignError("MATLAB:validation:IncompatibleSize", _where(w) + "Size must be 1-by-N.")
    return np.array(a, dtype=float).reshape(-1)


class Bench:
    """MATLAB `macos.design.Bench` (handle class; see the module text).  `Bench(name, pos=, dir=, wavelen=,
    aperture=, ngridpts=, zsource=, baseunits=)`; properties `name baseunits wavelen aperture zsource ngridpts
    src_pos src_dir pos dir path_len E` (`E`: list of element records; `E[k - 1]` is MATLAB's `E(k)`; see `elt`).
    The methods are MATLAB's, with MATLAB's names, options (keyword arguments) and defaults.

    Conventions (MATLAB's, as in the module text):
      * Units: every length (distance, radius, thickness, wavelength) is in `baseunits` (default 'mm'); `aperture` is
        the source's FULL cone angle in radians.
      * The chief ray starts at `pos` along `dir` and is followed analytically; each optic is placed a DISTANCE along
        it, centred on it (VptElt = RptElt), except an off-axis section: use `Bench.station`, never `vpt`.
      * A fold's (mirror's) normal is `psi = unit(out - d_in)`, facing the incoming beam; a retro mirror's is `-d_in`.
      * The sign of `Kr` of a curved mirror is ALWAYS NEGATIVE, `psi` pointing toward the centre of curvature; a
        convex working side is geometry, not a sign flip.  A lens surface has `Kr = -R` and `psi` along the chief.
      * The lens modes of `add_lens`: 'collimate' = flat front, powered back, `Kr = +(n-1) f`, DIST locates the
        powered (back) surface; 'focus' = powered front, flat back, `Kr = -(n-1) f`.
      * The off-axis parabola's parent has its vertex at `vpt` and its pole (where the beam hits) at `rpt`; `psi` is
        the parent axis.
      * The local frames: xObs = `perp(psi)`; GridData maps use pData = vertex, zData = psi.
      * Element numbers are MATLAB's 1-BASED numbers (`E[k - 1]` is `E(k)`; `elt(k)`).
      * A scalar given for a declared 3-vector argument is expanded to three equal numbers (MATLAB's argument block)."""

    def __init__(self, name, *, pos=None, dir=None, wavelen=6.328e-4, aperture=0.1, ngridpts=63, zsource=25,
                 baseunits="mm"):
        name = _char(name, 1)
        pos = np.zeros(3) if pos is None else _vec3(pos, "pos")
        dir_ = np.array([1.0, 0.0, 0.0]) if dir is None else _vec3(dir, "dir")
        wavelen = _positive(wavelen, "wavelen")
        aperture = _positive(aperture, "aperture")
        ng = _dbl(ngridpts, "ngridpts")
        if not (math.isfinite(ng) and ng == math.floor(ng)):
            raise DesignError("MATLAB:validators:mustBeInteger", _where("ngridpts") + "Value must be integer.")
        ng = _positive(ng, "ngridpts")
        zsource = _dbl(zsource, "zsource")
        baseunits = _char(baseunits, "baseunits")
        _member(baseunits, _UNITS, "baseunits")
        self.name = name
        self.baseunits = baseunits
        self.wavelen = 6.328e-4
        self.aperture = 0.1
        self.zsource = 25.0
        self.ngridpts = 63.0
        self.src_pos = np.zeros(3)
        self.src_dir = np.array([1.0, 0.0, 0.0])
        self.pos = np.zeros(3)
        self.dir = np.zeros(3)
        self.path_len = 0.0
        self.E = []
        self.src_pos = pos
        self.src_dir = Bench.unit(dir_)
        self.pos = self.src_pos.copy()
        self.dir = self.src_dir.copy()
        self.wavelen = wavelen
        self.aperture = aperture
        self.ngridpts = ng
        self.zsource = zsource

    def elt(self, k):
        """The record of element number k (MATLAB's `E(k)`, 1-based): `E[k - 1]`."""
        return self.E[int(k) - 1]

    # -----------------------------------------------------------------------------------------------------------------
    def add_baffle(self, dist, radius, *, name="Baffle"):
        """Circular pupil stop (Obscuration element).  Returns the element number."""
        dist = _positive(dist, 1)
        radius = _positive(radius, 2)
        name = _char(name, "name")
        P = self.step(dist)
        e = self.blank(name, "Obscuration")
        e["psi"] = self.dir.copy()
        e["vpt"] = P
        e["aptype"] = "Circular"
        e["aprad"] = radius
        return self.push(e)

    # -----------------------------------------------------------------------------------------------------------------
    def add_lens(self, dist, f, D, *, mode="focus", n=1.5, Kc=math.nan, thickness=0.0, edge_margin=2.0, name="L"):
        """Plano singlet (two refractor surfaces) on the chief ray.  DIST locates the POWERED surface.  Returns the
        dict L: i_flat i_pow Kr Kc thickness mode (the two element numbers in the order they were pushed)."""
        dist = _positive(dist, 1)
        f = _positive(f, 2)
        D = _positive(D, 3)
        _char(mode, "mode")
        _member(mode, ("collimate", "focus"), "mode")
        n = _positive(n, "n")
        Kc = _dbl(Kc, "Kc")
        thickness = _nonneg(thickness, "thickness")
        edge_margin = _nonneg(edge_margin, "edge_margin")
        name = _char(name, "name")
        R = (n - 1) * f
        if _is_nan(Kc):
            Kc = -(n * n) if mode == "focus" else 0.0
        sag = _conic_sag(R, Kc, D / 2)
        t = thickness
        if t == 0:
            t = sag + edge_margin
        if not t > sag:
            _fail(sprintf("Bench.add_lens: thickness %.3g < powered-surface sag %.3g at r=%.3g -> faces overlap in "
                          "the beam.", t, sag, D / 2))
        flt = self.blank(name + "flat", "Refractor")
        flt["psi"] = self.dir.copy()
        pow_ = self.blank(name + "pow", "Refractor")
        pow_["psi"] = self.dir.copy()
        pow_["surface"] = "Conic"
        pow_["Kc"] = Kc
        Lr = {}
        if mode == "collimate":
            if not dist > t:
                _fail(sprintf("Bench.add_lens: dist %.3g <= thickness %.3g.", dist, t))
            flt["vpt"] = self.step(dist - t)
            flt["indref"] = n
            Lr["i_flat"] = self.push(flt)
            pow_["vpt"] = self.step(t)
            pow_["indref"] = 1.0
            pow_["Kr"] = +R
            Lr["i_pow"] = self.push(pow_)
        else:
            pow_["vpt"] = self.step(dist)
            pow_["indref"] = n
            pow_["Kr"] = -R
            Lr["i_pow"] = self.push(pow_)
            flt["vpt"] = self.step(t)
            flt["indref"] = 1.0
            Lr["i_flat"] = self.push(flt)
        Lr["Kr"] = pow_["Kr"]
        Lr["Kc"] = Kc
        Lr["thickness"] = t
        Lr["mode"] = mode
        return Lr

    # -----------------------------------------------------------------------------------------------------------------
    def add_optic(self, L, dist, *, at="powered", reverse=False, apertures=None):
        """A real lens (a `Lens`) on the chief ray; DIST locates the powered surface (or the one `at` names: an
        index, 'front' or 'back').  Returns the dict O: idx i_first i_last at thickness lens n.  A lens whose faces
        cross at the clear radius is refused with `macos:design:Bench:overlap`."""
        if not isinstance(L, Lens):
            raise DesignError("MATLAB:validation:UnableToConvert", _where(1) + "Value must be a macos.design.Lens.")
        dist = _positive(dist, 2)
        if np.asarray(reverse).size != 1:
            raise DesignError("MATLAB:validation:IncompatibleSize", _where("reverse") + "Value must be a scalar.")
        reverse = bool(np.asarray(reverse).reshape(-1)[0])
        if reverse:
            L = L.flip()
        else:                                    # MATLAB's Lens is a value class: the result holds its own copy
            L = Lens._raw(L.R.copy(), L.K.copy(), L.t.copy(), _copy_glass(L.glass), L.D, L.semidia.copy(),
                          list(L.surf_names), L.name, L.source)
        N = L.N
        if isinstance(at, str):
            if at == "powered":
                kp = L.powered()
                at_ = int(kp[0]) if kp.size == 1 else 1
            elif at == "front":
                at_ = 1
            elif at == "back":
                at_ = N
            else:
                _fail("Bench.add_optic: 'at' must be 'powered', 'front', 'back' or a surface index")
        else:
            a = np.asarray(at, dtype=float)
            ok = a.size == 1
            if ok:
                av = float(a.reshape(-1)[0])
                ok = av == _round(av) and av >= 1 and av <= N
            if not ok:
                _fail(sprintf("Bench.add_optic: 'at' = %g is not a surface of %s (1..%d)",
                              float(a.reshape(-1)[0]) if a.size else math.nan, L.name, N))
            at_ = int(av)
        at = at_
        if apertures is None or np.asarray(apertures).size == 0:
            apert = L.semidia.size > 0
        else:
            apert = bool(np.asarray(apertures).reshape(-1)[0])
        if not ((not apert) or L.semidia.size > 0):
            _fail("Bench.add_optic: 'apertures' needs L.semidia")

        # the face-overlap guard at the clear radius, per gap
        if L.semidia.size > 0 or math.isfinite(L.D):
            e = L.edge_thickness()
            bad = [q for q in range(e.size) if not (e[q] > 0)]
            if bad:
                b1 = bad[0] + 1                                             # MATLAB's 1-based index
                if L.semidia.size > 0:
                    sd = L.semidia
                    r = _mmax([float(sd[b1 - 1]), float(sd[b1])])
                else:
                    r = L.D / 2
                raise DesignError("macos:design:Bench:overlap", sprintf(
                    "Bench.add_optic: %s gap %d (surfaces %d-%d) is %.4g thick at r=%.4g against %.4g on axis -> "
                    "faces overlap in the beam.", L.name, b1, b1, b1 + 1, float(e[b1 - 1]), r, float(L.t[b1 - 1])))
        z = L.z
        lead = dist - (z[at - 1] - z[0])
        if not lead > 0:
            _fail(sprintf("Bench.add_optic: dist %.3g puts surface 1 of %s %.3g behind the current point.",
                          dist, L.name, -lead))

        lam_nm = self.wavelen * Bench.nm_per_unit(self.baseunits)
        nm = L.names()
        idx = []
        ngap = []
        for k in range(1, N + 1):
            e = self.blank(nm[k - 1], "Refractor")
            e["psi"] = self.dir.copy()
            if math.isfinite(float(L.R[k - 1])):
                e["surface"] = "Conic"
                e["Kr"] = -float(L.R[k - 1])
                e["Kc"] = float(L.K[k - 1])
            if k < N:
                g = L.glass[k - 1]
                nk, S = _glass(g, lam_nm)
                ngap.append(float(nk))
                e["indref"] = float(nk)
                if np.size(S["B"]) > 0:
                    e["glass"] = S["name"]
                    e["glasscoef"] = np.concatenate([np.asarray(S["B"], dtype=float).reshape(-1),
                                                     np.asarray(S["C"], dtype=float).reshape(-1)])
            else:
                e["indref"] = 1.0
            if apert:
                e["aptype"] = "Circular"
                e["aprad"] = float(L.semidia[k - 1])
            if k == 1:
                e["vpt"] = self.step(lead)
            else:
                e["vpt"] = self.step(float(L.t[k - 2]))
            idx.append(self.push(e))
        return {"idx": np.array(idx, dtype=float), "i_first": idx[0], "i_last": idx[N - 1], "at": at,
                "thickness": L.span, "lens": L, "n": np.array(ngap, dtype=float)}

    # -----------------------------------------------------------------------------------------------------------------
    def add_bs_reflect(self, dist, out, *, thickness=10, n=1.5, name="BS"):
        """Beam-splitter REFLECT encounter: a flat mirror turning the chief to OUT.  Returns `(i, bs)`: the element
        number and the BS token (vpt psi thickness n name) for the later transmit pass."""
        dist = _positive(dist, 1)
        out = _vec3(out, 2)
        thickness = _positive(thickness, "thickness")
        n = _positive(n, "n")
        name = _char(name, "name")
        out = Bench.unit(out)
        P = self.step(dist)
        psi = Bench.unit(out - self.dir)                       # faces the incoming beam
        e = self.blank(name + "refl", "Reflector")
        e["psi"] = psi
        e["vpt"] = P
        e["extinc"] = 1e22
        i = self.push(e)
        bs = {"vpt": P.copy(), "psi": psi.copy(), "thickness": thickness, "n": n, "name": name}
        self.dir = out.copy()
        return i, bs

    # -----------------------------------------------------------------------------------------------------------------
    def add_mirror(self, dist, *, out="retro", name="M", aprad=0.0, Kr=0.0, grid_file="", grid_n=0.0, grid_dx=0.0):
        """Flat mirror; `out='retro'` (default) is normal-incidence retro-reflection, a 3-vector turns the chief.
        `Kr` nonzero makes a Conic; `grid_file` a GridData surface (needs `grid_n` > 1 and `grid_dx` > 0)."""
        dist = _positive(dist, 1)
        name = _char(name, "name")
        aprad = _dbl(aprad, "aprad")
        Kr = _dbl(Kr, "Kr")
        grid_file = _char(grid_file, "grid_file")
        grid_n = _dbl(grid_n, "grid_n")
        grid_dx = _dbl(grid_dx, "grid_dx")
        P = self.step(dist)
        if isinstance(out, str):
            if not out == "retro":
                _fail("Bench.add_mirror: out must be 'retro' or a 3-vector.")
            out = -self.dir
        else:
            a = np.asarray(out)
            if a.dtype.kind not in "biuf":
                raise DesignError("MATLAB:validation:UnableToConvert", "Invalid value for 'out' argument.")
            out = Bench.unit(a.reshape(-1))
            if out.size == 1:
                d = out[0] - self.dir
            elif out.size == 3:
                d = out - self.dir
            else:
                raise DesignError("MATLAB:sizeDimensionsMustMatch", "Arrays have incompatible sizes for this operation.")
            if not norm3(d) > 1e-9:
                _fail("Bench.add_mirror: out == incoming direction (no mirror can do that).")
        psi = Bench.unit(out - self.dir)
        e = self.blank(name, "Reflector")
        e["psi"] = psi
        e["vpt"] = P
        e["extinc"] = 1e22
        if Kr != 0:
            e["surface"] = "Conic"
            e["Kr"] = Kr
            e["Kc"] = 0.0
        if grid_file != "":
            if not (grid_n > 1 and grid_dx > 0):
                _fail("Bench.add_mirror: grid_file needs grid_n and grid_dx.")
            e["surface"] = "GridData"
            e["gridfile"] = grid_file
            e["gridn"] = grid_n
            e["griddx"] = grid_dx
        if aprad > 0:
            e["aptype"] = "Circular"
            e["aprad"] = aprad
        i = self.push(e)
        # a scalar `out` (normalised to +-1) is assigned to the (3,1) property `dir`: MATLAB expands it to three equal
        # numbers, which is NOT a unit vector (MATLAB's fault, reproduced)
        self.dir = np.full(3, out[0]) if out.size == 1 else out.copy()
        return i

    # -----------------------------------------------------------------------------------------------------------------
    def add_bs_reflect_return(self, bs, *, tag="r"):
        """Recombining reflection off the plate in token BS with its REAL glass path: back face in, internal reflect
        at the coating, back face out.  Returns the three element numbers `[i1, i2, i3]`."""
        _tok(bs, 1)
        tag = _char(tag, "tag")
        psi = bs["psi"]
        t = bs["thickness"]
        n = bs["n"]
        denom = dot3(self.dir, psi)
        if not abs(denom) > 1e-12:
            _fail("Bench.add_bs_reflect_return: chief parallel to plate.")
        vptB = bs["vpt"] - t * psi                              # back face point
        sB = _div(dot3(vptB - self.pos, psi), denom)
        if not sB > 0:
            _fail("Bench.add_bs_reflect_return: plate is behind the beam.")
        Pin = self.pos + sB * self.dir
        dg = Bench.refract(self.dir, psi, 1.0, n)
        sf = _div(dot3(bs["vpt"] - Pin, psi), dot3(dg, psi))   # to the coating
        if not sf > 0:
            _fail("Bench.add_bs_reflect_return: degenerate glass path.")
        Pr = Pin + sf * dg
        dr = Bench.reflect(dg, psi)
        sb2 = _div(dot3(vptB - Pr, psi), dot3(dr, psi))        # back out
        if not sb2 > 0:
            _fail("Bench.add_bs_reflect_return: degenerate return path.")
        Pout = Pr + sb2 * dr
        dout = Bench.refract(dr, psi, n, 1.0)

        e1 = self.blank(bs["name"] + "bin" + tag, "Refractor")
        e1["psi"] = psi.copy()
        e1["vpt"] = Pin
        e1["indref"] = n
        e1["extinc"] = 0
        self.path_len = self.path_len + sB
        i1 = self.push(e1)
        e2 = self.blank(bs["name"] + "cref" + tag, "Reflector")
        e2["psi"] = psi.copy()
        e2["vpt"] = Pr
        e2["indref"] = n
        e2["extinc"] = 1e22
        self.path_len = self.path_len + sf
        i2 = self.push(e2)
        e3 = self.blank(bs["name"] + "bout" + tag, "Refractor")
        e3["psi"] = psi.copy()
        e3["vpt"] = Pout
        e3["indref"] = 1.0
        e3["extinc"] = 0
        self.path_len = self.path_len + sb2
        i3 = self.push(e3)
        self.pos = Pout.copy()
        self.dir = dout.copy()
        return np.array([i1, i2, i3], dtype=float)

    # -----------------------------------------------------------------------------------------------------------------
    def add_oap(self, dist, out, *, mode="collimate", focus_dist=math.nan, f=math.nan, name="OAP", aprad=0.0):
        """Off-axis parabola section turning the chief to OUT: the SAME parent conic with its pole (RptElt, where the
        beam hits) at DIST along the chief and its parent vertex (VptElt) elsewhere; psi is the parent axis.  The
        parent is given by its focal length `f` or by the conjugate `focus_dist`.  Returns the dict O: i f_parent
        pole vertex focus."""
        dist = _positive(dist, 1)
        out = _vec3(out, 2)
        _char(mode, "mode")
        _member(mode, ("collimate", "focus"), "mode")
        focus_dist = _dbl(focus_dist, "focus_dist")
        f = _dbl(f, "f")
        name = _char(name, "name")
        aprad = _dbl(aprad, "aprad")
        out = Bench.unit(out)
        d_in = self.dir.copy()
        P = self.step(dist)
        cth = dot3(d_in, out)
        if not cth > -1 + 1e-9:
            _fail("Bench.add_oap: retro OAP is degenerate.")
        if not _is_nan(f):
            if not f > 0:
                _fail("Bench.add_oap: f must be positive.")
            r = _div(2 * f, 1 - cth)                           # = f/cos^2(AOI)
        elif not _is_nan(focus_dist):
            if not focus_dist > 0:
                _fail("Bench.add_oap: focus_dist must be positive.")
            r = focus_dist
        else:
            _fail("Bench.add_oap: provide 'f' (parent focal length) or 'focus_dist'.")
        f_par = (r * (1 - cth)) / 2                              # parabola polar eqn
        with np.errstate(all="ignore"):                          # Inf * 0 = NaN, silently, as MATLAB's
            if mode == "collimate":
                a = out.copy()
                Fpt = P - r * d_in
            else:
                a = -d_in
                Fpt = P + r * out
            V = Fpt - f_par * a
        e = self.blank(name, "Reflector")
        e["surface"] = "Conic"
        e["Kr"] = -2 * f_par
        e["Kc"] = -1.0
        e["psi"] = a
        e["vpt"] = V
        e["rpt"] = P.copy()
        e["extinc"] = 1e22
        e["aprad"] = aprad
        O = {"i": self.push(e)}
        O["f_parent"] = f_par
        O["pole"] = P.copy()
        O["vertex"] = V.copy()
        O["focus"] = Fpt.copy()
        self.dir = out.copy()
        return O

    # -----------------------------------------------------------------------------------------------------------------
    def add_relay(self, dist, *, type="offner", focus_dist=None, R=None, ring_offset=None, side=1, name="Relay"):
        """Concentric 3-mirror relay (Offner-type), 1:1 ring field.  `focus_dist` (the object, BACK along the incoming
        chief), `R` (the M1/M3 radius) and `ring_offset` (the ring height h) are required; `side` (+1/-1) picks the
        fold.  Returns the dict O: i (the three element numbers) image image_dist C R h."""
        dist = _positive(dist, 1)
        _char(type, "type")
        _member(type, ("offner",), "type")
        if focus_dist is not None:
            focus_dist = _positive(focus_dist, "focus_dist")
        if R is not None:
            R = _positive(R, "R")
        if ring_offset is not None:
            ring_offset = _positive(ring_offset, "ring_offset")
        side = _dbl(side, "side")
        _member(side, (-1, 1), "side")
        name = _char(name, "name")
        d_in = self.dir.copy()
        P1 = self.step(dist)
        Obj = P1 - _need(focus_dist, "focus_dist") * d_in
        R = _need(R, "R")
        h = _need(ring_offset, "ring_offset")
        Lm = focus_dist
        if not (Lm > abs(R - h) + 1e-9 and Lm < (R + h) - 1e-9):
            _fail(sprintf("Bench.add_relay: no concentric solution -- need |R-h|=%.4g < focus_dist=%.4g < "
                          "R+h=%.4g.", abs(R - h), Lm, R + h))
        # centre C: |C-Obj| = h and |C-P1| = R
        x = _div((Lm * Lm + h * h) - R * R, 2 * Lm)
        y2 = h * h - x * x
        if not y2 > 1e-12:
            _fail("Bench.add_relay: degenerate ring geometry.")
        v = Bench.perp(d_in)
        C = (Obj + x * d_in) + (side * math.sqrt(y2)) * v

        # chief by exact sphere reflections: M1 (R) -> M2 (R/2) -> M3 (R)
        n1 = Bench.unit(P1 - C)
        d2 = Bench.reflect(d_in, n1)
        P2, s2 = Bench.sphere_hit(P1, d2, C, R / 2)
        n2 = Bench.unit(P2 - C)
        d3 = Bench.reflect(d2, n2)
        P3, s3 = Bench.sphere_hit(P2, d3, C, R)
        n3 = Bench.unit(P3 - C)
        d4 = Bench.reflect(d3, n3)

        Ps = [P1, P2, P3]
        ns = [n1, n2, n3]
        Rs = [R, R / 2, R]
        ss = [0.0, s2, s3]
        tags = ["M1", "M2", "M3"]
        O = {"i": np.zeros(3)}
        for k in range(3):
            self.path_len = self.path_len + ss[k]
            e = self.blank(name + tags[k], "Reflector")
            e["surface"] = "Conic"
            e["Kr"] = -Rs[k]
            e["Kc"] = 0.0
            e["psi"] = -ns[k]                                    # toward C: the concave direction
            e["vpt"] = Ps[k].copy()
            e["extinc"] = 1e22
            O["i"][k] = self.push(e)
        self.pos = P3.copy()
        self.dir = d4.copy()

        # image: the outgoing chief meets the object/image plane through C
        t = Bench.unit(Obj - C)
        a = Bench.unit(d_in - dot3(d_in, t) * t)
        si = _div(dot3(C - P3, a), dot3(d4, a))
        O["image"] = P3 + si * d4
        O["image_dist"] = si
        O["C"] = C
        O["R"] = R
        O["h"] = h
        return O

    # -----------------------------------------------------------------------------------------------------------------
    def add_fold(self, dist, out, *, name="Fold"):
        """Fold mirror (OUT required): `add_mirror(dist, out=out, name=name)`."""
        dist = _positive(dist, 1)
        out = _vec3(out, 2)
        name = _char(name, "name")
        return self.add_mirror(dist, out=out, name=name)

    # -----------------------------------------------------------------------------------------------------------------
    def plate(self, dist, psi, *, thickness=10, n=1.5, name="Plate"):
        """A tilted plane-parallel plate token WITHOUT adding any element or touching the chief.  DIST places a
        reference point on the plate's psi-side face along the current chief; PSI is the plate normal."""
        dist = _positive(dist, 1)
        psi = _vec3(psi, 2)
        thickness = _positive(thickness, "thickness")
        n = _positive(n, "n")
        name = _char(name, "name")
        return {"vpt": self.pos + dist * self.dir, "psi": Bench.unit(psi), "thickness": thickness, "n": n,
                "name": name}

    # -----------------------------------------------------------------------------------------------------------------
    def add_bs_transmit(self, bs, *, tag=""):
        """Transmit pass through the plate in token BS, from either side: two flat refractor surfaces centred on the
        Snell-refracted chief.  Returns the two element numbers `[i_in, i_out]`."""
        _tok(bs, 1)
        tag = _char(tag, "tag")
        psi = bs["psi"]
        t = bs["thickness"]
        denom = dot3(self.dir, psi)
        if not abs(denom) > 1e-12:
            _fail("Bench.add_bs_transmit: chief parallel to plate.")
        sF = _div(dot3(bs["vpt"] - self.pos, psi), denom)    # psi-side face
        sB = _div(dot3((bs["vpt"] - t * psi) - self.pos, psi), denom)  # far face
        if _is_nan(sF) and not _is_nan(sB):                      # MATLAB sort puts NaN last
            ss = [sB, sF]
        elif sB < sF:
            ss = [sB, sF]
        else:
            ss = [sF, sB]
        if not ss[0] > 0:
            _fail("Bench.add_bs_transmit: plate is behind the beam.")
        P1 = self.pos + ss[0] * self.dir
        d1 = Bench.refract(self.dir, psi, 1.0, bs["n"])
        if sF <= sB:
            q2 = bs["vpt"] - t * psi
        else:
            q2 = bs["vpt"].copy()
        s2 = _div(dot3(q2 - P1, psi), dot3(d1, psi))
        if not s2 > 0:
            _fail("Bench.add_bs_transmit: degenerate plate crossing.")
        P2 = P1 + s2 * d1
        d2 = Bench.refract(d1, psi, bs["n"], 1.0)

        e1 = self.blank(bs["name"] + "txf" + tag, "Refractor")
        e1["psi"] = psi.copy()
        e1["vpt"] = P1
        e1["indref"] = bs["n"]
        e1["extinc"] = 0
        self.path_len = self.path_len + ss[0]                    # geometric path bookkeeping
        i1 = self.push(e1)
        e2 = self.blank(bs["name"] + "txb" + tag, "Refractor")
        e2["psi"] = psi.copy()
        e2["vpt"] = P2
        e2["indref"] = 1.0
        e2["extinc"] = 0
        self.path_len = self.path_len + s2
        i2 = self.push(e2)
        self.pos = P2.copy()
        self.dir = d2.copy()
        return np.array([i1, i2], dtype=float)

    # -----------------------------------------------------------------------------------------------------------------
    def pbs_cube(self, dist, out, *, side=60, n=1.6554, coat=None, ar=None, name="PBS"):
        """A CEMENTED polarizing beam-splitter cube token: its centre DIST along the chief, its diagonal turning the
        chief into OUT (a 90 degree turn).  No element is added and the chief does not advance.  `coat` is the
        diagonal's L x 3 stack [n k thk_waves] (outermost first), `ar` the four faces'."""
        dist = _positive(dist, 1)
        out = _vec3(out, 2)
        side = _positive(side, "side")
        n = _positive(n, "n")
        coat = _coat(coat, "coat")
        ar = _coat(ar, "ar")
        name = _char(name, "name")
        d = self.dir.copy()
        out = Bench.unit(out)
        if not abs(dot3(d, out)) < 1e-9:
            _fail(sprintf("Bench.pbs_cube: the diagonal must turn the chief by 90 deg (a cube's ports are "
                          "orthogonal); got %.4f deg.", _acosd_real(dot3(d, out))))
        return {"ctr": self.pos + dist * d, "psi": Bench.unit(out - d), "f1": d.copy(), "f2": out.copy(),
                "side": side, "n": n, "coat": coat.copy(), "ar": ar.copy(), "name": name}

    # -----------------------------------------------------------------------------------------------------------------
    def add_pbs_pass(self, tok, *, mode="transmit", tag=""):
        """One traversal of the cube in token TOK: entrance face, the coated diagonal, exit face.  `mode` 'transmit'
        (the diagonal is a coated Refractor with the same index on both sides) or 'reflect' (a coated Reflector
        turning the chief onto the other port axis).  Returns the three element numbers `[i_in, i_diag, i_out]`."""
        _tok(tok, 1)
        _char(mode, "mode")
        _member(mode, ("transmit", "reflect"), "mode")
        tag = _char(tag, "tag")
        w = self.dir.copy()
        a2 = tok["side"] / 2
        ax = np.stack([tok["f1"], -tok["f1"], tok["f2"], -tok["f2"]], axis=1)
        if not _mmax(rowtimes3(w, ax)) > 1 - 1e-9:
            _fail("Bench.add_pbs_pass: the chief is not on a cube port axis.")

        # --- entrance face (normal incidence, air -> prism glass)
        s1 = dot3((tok["ctr"] - a2 * w) - self.pos, w)
        if not s1 > 0:
            _fail("Bench.add_pbs_pass: the cube is behind the beam.")
        e1 = self.blank(tok["name"] + "in" + tag, "Refractor")
        e1["psi"] = w.copy()
        e1["vpt"] = self.step(s1)
        e1["indref"] = tok["n"]
        e1["extinc"] = 0
        e1["coat"] = tok["ar"].copy()
        i1 = self.push(e1)

        # --- the cemented diagonal
        Pd = self.step(a2)
        if mode == "transmit":
            e2 = self.blank(tok["name"] + "tx" + tag, "Refractor")
            nd = tok["psi"]
            if dot3(nd, w) < 0:
                nd = -nd                                          # along the beam
            e2["psi"] = nd.copy()
            e2["indref"] = tok["n"]                               # glass -> glass
            wout = w
        else:
            e2 = self.blank(tok["name"] + "rf" + tag, "Reflector")
            wout = Bench.reflect(w, tok["psi"])
            e2["psi"] = Bench.unit(wout - w)                      # faces the beam
            e2["indref"] = tok["n"]                               # the 2nd prism
        e2["vpt"] = Pd
        e2["extinc"] = 0
        e2["coat"] = tok["coat"].copy()
        i2 = self.push(e2)
        self.dir = wout.copy()

        # --- exit face (normal incidence, prism glass -> air)
        e3 = self.blank(tok["name"] + "out" + tag, "Refractor")
        e3["psi"] = wout.copy()
        e3["vpt"] = self.step(a2)
        e3["indref"] = 1.0
        e3["extinc"] = 0
        e3["coat"] = tok["ar"].copy()
        i3 = self.push(e3)
        return np.array([i1, i2, i3], dtype=float)

    # -----------------------------------------------------------------------------------------------------------------
    def add_reference(self, dist, name="Ref", *, surface="Flat", kr=-1e22, proptype="Geometric", zelt=0.0):
        """Passive Reference plane (e.g. a focal-mask site).  `surface` 'Flat' or 'Conic' with `kr`; `proptype` is
        PropType= for the leg FROM this element; `zelt` is zElt=."""
        dist = _positive(dist, 1)
        name = _char(name, 2)
        _char(surface, "surface")
        _member(surface, ("Flat", "Conic"), "surface")
        kr = _dbl(kr, "kr")
        proptype = _char(proptype, "proptype")
        zelt = _dbl(zelt, "zelt")
        P = self.step(dist)
        e = self.blank(name, "Reference")
        e["psi"] = self.dir.copy()
        e["vpt"] = P
        e["zelt"] = zelt
        e["surface"] = surface
        e["Kr"] = kr
        e["proptype"] = proptype
        return self.push(e)

    # -----------------------------------------------------------------------------------------------------------------
    def add_polarizer(self, dist, axis, *, name="Polarizer", substrate=None):
        """Ideal linear polarizer (TrPolarizer): AXIS is the transmission axis (3-vector, any length), DIST along the
        chief; psi is the chief direction.  `substrate=[n t]` puts it mid-glass on a slab of that index and
        thickness.  Returns the element number."""
        dist = _positive(dist, 1)
        axis = _col(axis, 2)
        name = _char(name, "name")
        sub = _sub_row(substrate, "substrate")
        if not (axis.size == 3 and norm3(axis) > 0):
            _fail("Bench.add_polarizer: axis must be a non-zero 3-vector.")
        self.substrate_face_(sub, "Bench.add_polarizer", dist, 1)
        if sub.size == 0:
            P = self.step(dist)
        else:
            P = self.step(float(sub[1]) / 2)
        e = self.blank(name, "TrPolarizer")
        e["psi"] = self.dir.copy()
        e["vpt"] = P
        e["zelt"] = 0
        e["polaxis"] = axis / norm3(axis)
        i = self.push(e)
        self.substrate_face_(sub, "Bench.add_polarizer", dist, 2)
        return i

    # -----------------------------------------------------------------------------------------------------------------
    def add_waveplate(self, dist, axis, retardance, *, name="WavePlate", substrate=None):
        """Linear retarder (WavePlate): AXIS is the fast axis, RETARDANCE is in WAVES at the bench wavelength.  See
        `add_polarizer` for `substrate`.  Returns the element number."""
        dist = _positive(dist, 1)
        axis = _col(axis, 2)
        retardance = _dbl(retardance, 3)
        name = _char(name, "name")
        sub = _sub_row(substrate, "substrate")
        if not (axis.size == 3 and norm3(axis) > 0):
            _fail("Bench.add_waveplate: axis must be a non-zero 3-vector.")
        self.substrate_face_(sub, "Bench.add_waveplate", dist, 1)
        if sub.size == 0:
            P = self.step(dist)
        else:
            P = self.step(float(sub[1]) / 2)
        e = self.blank(name, "WavePlate")
        e["psi"] = self.dir.copy()
        e["vpt"] = P
        e["zelt"] = 0
        e["polaxis"] = axis / norm3(axis)
        e["retard"] = retardance
        i = self.push(e)
        self.substrate_face_(sub, "Bench.add_waveplate", dist, 2)
        return i

    # -----------------------------------------------------------------------------------------------------------------
    def add_substrate(self, dist, n, t, *, name=""):
        """A plane-parallel window: entrance face DIST along the chief, exit face T further, both normal to the
        chief.  Faces are named `Sub<k>f` / `Sub<k>b` (never after what they bracket).  Returns `[i1, i2]`."""
        dist = _nonneg(dist, 1)
        n = _greater(n, 1, 2)
        t = _positive(t, 3)
        name = _char(name, "name")
        if name == "":
            k = 1 + math.floor(self._count_sub() / 2)
            nm = sprintf("Sub%d", k)
        else:
            nm = name
        e1 = self.blank(nm + "f", "Refractor")
        e1["psi"] = self.dir.copy()
        e1["vpt"] = self.step(dist)
        e1["indref"] = n
        e1["extinc"] = 0
        e1["zelt"] = 0
        i1 = self.push(e1)
        e2 = self.blank(nm + "b", "Refractor")
        e2["psi"] = self.dir.copy()
        e2["vpt"] = self.step(t)
        e2["indref"] = 1.0
        e2["extinc"] = 0
        e2["zelt"] = 0
        i2 = self.push(e2)
        return np.array([i1, i2], dtype=float)

    # -----------------------------------------------------------------------------------------------------------------
    def add_detector(self, dist, name="Detector"):
        """FocalPlane (terminal element).  Returns the element number."""
        dist = _positive(dist, 1)
        name = _char(name, 2)
        P = self.step(dist)
        e = self.blank(name, "FocalPlane")
        e["psi"] = self.dir.copy()
        e["vpt"] = P
        e["zelt"] = 0
        return self.push(e)

    # -----------------------------------------------------------------------------------------------------------------
    def emit(self, file):
        """Write the bench as a MACOS .in prescription (header, elements, the nOutCord/Tout terminator)."""
        if not len(self.E) > 0:
            _fail("Bench.emit: no elements.")
        d0 = self.src_dir
        xg = Bench.perp(d0)
        yg = cross3(d0, xg)

        def F(v):
            return sprintf("%.15G  %.15G  %.15G", v[0], v[1], v[2])

        ln = []
        ln.append(sprintf("%% %s -- generated by macos.design.Bench", self.name))
        ln.append(sprintf("        ChfRayDir=  %s", F(d0)))
        ln.append(sprintf("        ChfRayPos=  %s", F(self.src_pos)))
        ln.append(sprintf("          zSource=  %.10G", self.zsource))
        ln.append(sprintf("        BaseUnits=  %s", self.baseunits))
        ln.append(sprintf("        WaveUnits=  %s", self.baseunits))
        ln.append("           IndRef=  1.0D+00")
        ln.append("           Extinc=  0.0D+00")
        ln.append(sprintf("          Wavelen=  %.9E", self.wavelen))
        ln.append("             Flux=  1.0D+00")
        ln.append(sprintf("         Aperture=  %.9E", self.aperture))
        ln.append("         Obscratn=  0.0D+00")
        ln.append("         GridType=  Circular")
        ln.append(sprintf("         nGridpts=  %d", self.ngridpts))
        ln.append(sprintf("            xGrid=  %s", F(xg)))
        ln.append(sprintf("            yGrid=  %s", F(yg)))
        ln.append(sprintf("             nElt=  %d", len(self.E)))
        for k in range(1, len(self.E) + 1):
            e = self.E[k - 1]
            ln.append("")
            ln.append(sprintf("             iElt=  %d", k))
            ln.append(sprintf("          EltName=  %s", e["name"]))
            ln.append(sprintf("          Element=  %s", e["element"]))
            ln.append(sprintf("          Surface=  %s", e["surface"]))
            ln.append(sprintf("            KrElt=  %.10E", e["Kr"]))
            ln.append(sprintf("            KcElt=  %.10E", e["Kc"]))
            ln.append(sprintf("           psiElt=  %s", F(e["psi"])))
            ln.append(sprintf("           VptElt=  %s", F(e["vpt"])))
            ln.append(sprintf("           RptElt=  %s", F(e["rpt"])))
            # pol-element keywords: PolAxis= on both types, Retardance= (waves at the bench Wavelen) on WavePlate
            if e["element"] == "TrPolarizer" or e["element"] == "WavePlate":
                ln.append(sprintf("          PolAxis=  %s", F(e["polaxis"])))
            if e["element"] == "WavePlate":
                ln.append(sprintf("       Retardance=  %.10E", e["retard"]))
            ln.append(sprintf("           IndRef=  %.6E", e["indref"]))
            # a NAMED glass (add_optic): the catalogue row as GlassCoef=, after GlassElt=/GlassType=
            if len(e["glass"]) > 0:
                ln.append(sprintf("         GlassElt=  %s", e["glass"]))
                ln.append("        GlassType=  Sellmeier")
                ln.append(sprintf("        GlassCoef=  %s", "  ".join(sprintf("%.12G", v)
                                                                    for v in np.asarray(e["glasscoef"]).reshape(-1))))
            ln.append(sprintf("           Extinc=  %.6E", e["extinc"]))
            ln.append("            nCoat=  0")
            # Model-A thin-film stack: MUST follow IndRef=/Extinc= (the parser snapshots the boundary media)
            coat = e["coat"]
            if np.size(coat) > 0:
                ln.append(sprintf("          Coating=  %d", coat.shape[0]))
                for q in range(coat.shape[0]):
                    ln.append(sprintf("                    %.15E  %.15E  %.15E", coat[q, 0], coat[q, 1], coat[q, 2]))
            ln.append(sprintf("             xObs=  %s", F(Bench.perp(e["psi"]))))
            ln.append("             nObs=  0")
            if len(e["gridfile"]) > 0:
                w = Bench.perp(e["psi"])
                ln.append(sprintf("         nGridMat=  %d", e["gridn"]))
                ln.append(sprintf("         GridFile=  %s", e["gridfile"]))
                ln.append(sprintf("        GridSrfdx=  %.10E", e["griddx"]))
                ln.append(sprintf("            pData=  %s", F(e["vpt"])))
                ln.append(sprintf("            xData=  %s", F(w)))
                ln.append(sprintf("            yData=  %s", F(cross3(e["psi"], w))))
                ln.append(sprintf("            zData=  %s", F(e["psi"])))
            ln.append(sprintf("           ApType=  %s", e["aptype"]))
            if e["aptype"] == "Circular":
                ln.append(sprintf("            ApVec=  %.10E  0.0D+00  0.0D+00", e["aprad"]))
            ln.append(sprintf("         PropType=  %s", e["proptype"]))
            ln.append(sprintf("             zElt=  %.6G", e["zelt"]))
            ln.append("          nECoord=  -6")
        ln.append("")
        ln.append("         nOutCord=  5")
        ln.append("             Tout=  1.0D+00  0.0D+00  0.0D+00  0.0D+00  0.0D+00  0.0D+00  0.0D+00")
        ln.append("                    0.0D+00  1.0D+00  0.0D+00  0.0D+00  0.0D+00  0.0D+00  0.0D+00")
        ln.append("                    0.0D+00  0.0D+00  0.0D+00  1.0D+00  0.0D+00  0.0D+00  0.0D+00")
        ln.append("                    0.0D+00  0.0D+00  0.0D+00  0.0D+00  1.0D+00  0.0D+00  0.0D+00")
        ln.append("                    0.0D+00  0.0D+00  0.0D+00  0.0D+00  0.0D+00  0.0D+00  1.0D+00")
        try:
            fh = open(file, "w", encoding="utf-8", newline="")
        except OSError:
            _fail(sprintf("Bench.emit: cannot write %s", file))
        with fh:
            fh.write("".join(s + "\n" for s in ln))

    # -----------------------------------------------------------------------------------------------------------------
    def sketch(self, *, labels=(), title="", seg_len=24.0):
        """Annotated XY-plane layout schematic: the chief polyline through the source and every element's pole, a bar
        for each element (perpendicular to psi, sized by `aprad` when set, else `seg_len`), the element names (with
        MATLAB's greedy label de-clash, pushes go straight down by `rmin`), a label on every leg (`labels[k]` names
        the leg ENDING at element k+1) and the axis labels and title.  Returns a matplotlib Figure (Agg).  The
        artists carry a gid: 'chief' (the polyline), 'source', 'bar', 'name', 'leg', 'leader'."""
        labels = list(labels)
        title = _char(title, "title")
        seg_len = _positive(seg_len, "seg_len")
        n = len(self.E)
        if not n > 0:
            _fail("Bench.sketch: no elements.")
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure
        pts = np.stack([self.src_pos] + [e["rpt"] for e in self.E], axis=1)           # 3 x (n+1)
        fig = Figure(facecolor="w")
        FigureCanvasAgg(fig)
        ax = fig.add_subplot(1, 1, 1)
        ax.set_aspect("equal")
        ax.grid(True)
        rng = np.max(pts[0:2, :], axis=1) - np.min(pts[0:2, :], axis=1)
        ext = max(float(rng[0]), float(rng[1]))
        rmin = 0.022 * ext
        placed = []
        dstk = np.array([0.0, -rmin])
        orange = (0.85, 0.33, 0.1)

        def clash(p):
            return any(math.hypot(float(q[0] - p[0]), float(q[1] - p[1])) < rmin for q in placed)

        ln, = ax.plot(pts[0, :], pts[1, :], "-", color=orange, linewidth=1.2)
        ln.set_gid("chief")
        mk, = ax.plot([pts[0, 0]], [pts[1, 0]], "*", markersize=13, markerfacecolor=orange, markeredgecolor="k")
        mk.set_gid("source")
        t0 = ax.text(pts[0, 0], pts[1, 0] - 0.5 * rmin,
                     sprintf("Source: Aperture=%.4g rad (full cone), nGrid=%d", self.aperture, self.ngridpts),
                     fontsize=8, va="center")
        t0.set_gid("source_label")
        placed.append(np.array([pts[0, 0], pts[1, 0] - 0.5 * rmin]))
        prev_s = 0.0
        for k in range(1, n + 1):
            e = self.E[k - 1]
            p0 = pts[:, k - 1]
            p1 = pts[:, k]
            # optic footprint: bar perpendicular to psi, sized by aperture
            w = Bench.perp(e["psi"])
            hl = seg_len / 2
            if e["aprad"] > 0:
                hl = e["aprad"]
            bar, = ax.plot([e["rpt"][0] - hl * w[0], e["rpt"][0] + hl * w[0]],
                           [e["rpt"][1] - hl * w[1], e["rpt"][1] + hl * w[1]], "k-", linewidth=2)
            bar.set_gid("bar")
            nm = sprintf("%d:%s", k, e["name"])
            if e["aprad"] > 0:
                nm = sprintf("%s (R=%.4g)", nm, e["aprad"])
            tx = e["rpt"][0:2] + 7 * e["psi"][0:2]
            while len(placed) > 0 and clash(tx):
                tx = tx + dstk
            placed.append(tx)
            d = tx - e["rpt"][0:2]
            if math.hypot(float(d[0]), float(d[1])) > 12:
                ld, = ax.plot([e["rpt"][0], tx[0]], [e["rpt"][1], tx[1]], ":", color=(0.65, 0.65, 0.65))
                ld.set_gid("leader")
            tt = ax.text(tx[0], tx[1], nm, fontsize=8, fontweight="bold", va="center")
            tt.set_gid("name")
            # leg annotation: parameter name (if given) + length
            leg = e["s"] - prev_s
            prev_s = e["s"]
            useg = p1 - p0
            if leg > 1e-6 and math.hypot(float(useg[0]), float(useg[1])) > 1e-9:
                lbl = sprintf("%.4g", leg)
                if k <= len(labels) and not (labels[k - 1] is None or len(labels[k - 1]) == 0):
                    lbl = sprintf("%s = %.4g", labels[k - 1], leg)
                u = useg / norm3(useg)
                vperp = Bench.perp(u)
                mid = (p0[0:2] + p1[0:2]) / 2 + 6 * vperp[0:2]
                while len(placed) > 0 and clash(mid):
                    mid = mid + dstk
                placed.append(mid)
                lt = ax.text(mid[0], mid[1], lbl, fontsize=7.5, color=(0.1, 0.3, 0.7), ha="center", va="center")
                lt.set_gid("leg")
        ax.set_xlabel("X (mm)")
        ax.set_ylabel("Y (mm)")
        if title == "":
            title = sprintf("%s -- bench layout (XY plane)", self.name)
        ax.set_title(title)
        return fig

    # -----------------------------------------------------------------------------------------------------------------
    def print_chain(self):
        """One line per element: index, name, kind, chief path length, chief crossing (to standard output)."""
        out = [sprintf("%s: %d elements, chief path %.3f mm\n", self.name, len(self.E), self.path_len)]
        for k in range(1, len(self.E) + 1):
            e = self.E[k - 1]
            out.append(sprintf("  %2d  %-12s %-11s s=%9.3f  vpt=[%9.3f %9.3f %9.3f]\n",
                               k, e["name"], e["element"], e["s"], e["vpt"][0], e["vpt"][1], e["vpt"][2]))
        sys.stdout.write("".join(out))

    # =================================================================================================================
    # private
    # =================================================================================================================
    def _count_sub(self):
        """`sum(strncmp({b.E.name}, 'Sub', 3))`: the names that begin with 'Sub'."""
        c = 0
        for e in self.E:
            nm = e["name"]
            if len(nm) >= 3 and nm[0:3] == "Sub":
                c += 1
        return c

    def substrate_face_(self, sub, who, dist, which):
        """One face of a thin element's real SUBSTRATE (`sub` = [n t]: index and physical thickness).  WHICH 1 is the
        entrance face (glass), 2 the exit face (back to air).  The ideal element sits mid-glass: the caller steps to
        `dist - t/2` for the entrance face, `t/2` to the element, `t/2` to the exit face.  Normal incidence only."""
        if np.size(sub) == 0:
            return
        if not (np.size(sub) == 2 and sub[0] > 1 and sub[1] > 0):
            _fail(sprintf("%s: substrate must be [n t] with n > 1 and t > 0.", who))
        if not dist > sub[1] / 2:
            _fail(sprintf("%s: dist %g is inside the %g-thick substrate.", who, dist, float(sub[1])))
        k = 1 + math.floor(self._count_sub() / 2)
        if which == 1:
            P = self.step(dist - float(sub[1]) / 2)
            e = self.blank(sprintf("Sub%df", k), "Refractor")
            e["psi"] = self.dir.copy()
            e["vpt"] = P
            e["indref"] = float(sub[0])
            e["extinc"] = 0
        else:
            P = self.step(float(sub[1]) / 2)
            e = self.blank(sprintf("Sub%db", k), "Refractor")
            e["psi"] = self.dir.copy()
            e["vpt"] = P
            e["indref"] = 1.0
            e["extinc"] = 0
        e["zelt"] = 0
        self.push(e)

    def step(self, dist):
        """Move along the chief by DIST; returns the new point."""
        self.pos = self.pos + dist * self.dir
        self.path_len = self.path_len + dist
        return self.pos.copy()

    def blank(self, name, element):
        """A fresh element record (MATLAB's 23 fields in MATLAB's order)."""
        return {"name": name, "element": element, "surface": "Flat", "Kr": -1e22, "Kc": 0.0, "psi": self.dir.copy(),
                "vpt": self.pos.copy(), "rpt": np.array([math.nan, math.nan, math.nan]), "indref": 1.0,
                "extinc": 0.0, "aptype": "None", "aprad": 0, "gridfile": "", "gridn": 0, "griddx": 0,
                "polaxis": np.array([1.0, 0.0, 0.0]), "retard": 0.0, "coat": np.zeros((0, 3)), "glass": "",
                "glasscoef": np.zeros(0), "proptype": "Geometric", "zelt": 1e22, "s": self.path_len}

    def push(self, e):
        """Append the record (its `s` the chief path length now; a NaN `rpt` is resolved to `vpt`); returns its
        1-based element number."""
        e["s"] = self.path_len
        if any(_is_nan(float(v)) for v in e["rpt"]):
            e["rpt"] = np.array(e["vpt"], dtype=float)
        self.E.append(e)
        return len(self.E)

    # =================================================================================================================
    # statics
    # =================================================================================================================
    @staticmethod
    def station(e):
        """Where element E sits ON THE BEAM: its pole (RptElt) when that is finite and set; else its vertex."""
        p = np.asarray(e["vpt"], dtype=float).reshape(-1)
        if "rpt" in e and np.size(e["rpt"]) == 3:
            r = np.asarray(e["rpt"], dtype=float).reshape(-1)
            if bool(np.all(np.isfinite(r))) and (bool(np.any(r != 0)) or bool(np.all(p == 0))):
                p = r
        return p.copy()

    @staticmethod
    def unit(v):
        """`v(:)/norm(v)`; refuses a zero vector."""
        a = np.asarray(v, dtype=float).reshape(-1)
        n = norm3(a) if a.size == 3 else math.hypot(*[float(x) for x in a])
        if not n > 0:
            _fail("Bench: zero vector.")
        return a / n

    @staticmethod
    def perp(d):
        """A unit vector perpendicular to D (z-cross convention)."""
        d = Bench.unit(d)
        x = cross3(np.array([0.0, 0.0, 1.0]), d)
        if norm3(x) < 1e-9:
            x = cross3(np.array([0.0, 1.0, 0.0]), d)
        return Bench.unit(x)

    @staticmethod
    def reflect(d, nh):
        """Mirror reflection of direction D about unit normal NH."""
        d = Bench.unit(d)
        nh = Bench.unit(nh)
        return d - (2 * dot3(d, nh)) * nh

    @staticmethod
    def sphere_hit(p0, d, C, rho):
        """Nearest forward intersection `(P, s)` of the ray (P0, D) with the sphere of radius RHO about C."""
        p0 = np.asarray(p0, dtype=float).reshape(-1)
        C = np.asarray(C, dtype=float).reshape(-1)
        d = Bench.unit(d)
        oc = p0 - C
        bq = dot3(d, oc)
        cq = dot3(oc, oc) - rho * rho
        disc = bq * bq - cq
        if not disc > 0:
            _fail("Bench.sphere_hit: ray misses the sphere.")
        sq = math.sqrt(disc)
        roots = [r for r in (-bq - sq, -bq + sq) if r > 1e-9]
        if len(roots) == 0:
            _fail("Bench.sphere_hit: sphere is behind the ray.")
        s = min(roots)
        return p0 + s * d, s

    @staticmethod
    def refract(d, nh, n1, n2):
        """Vector Snell refraction of unit direction D at a flat interface with unit normal NH, from index N1 into
        N2 (a unit vector)."""
        d = Bench.unit(d)
        nh = Bench.unit(nh)
        cosi = -dot3(d, nh)
        if cosi < 0:                                               # orient the normal against d
            nh = -nh
            cosi = -cosi
        eta = _div(n1, n2)
        k = 1 - (eta * eta) * (1 - cosi * cosi)
        if not k > 0:
            _fail("Bench.refract: total internal reflection.")
        t = eta * d + (eta * cosi - math.sqrt(k)) * nh
        return Bench.unit(t)

    @staticmethod
    def nm_per_unit(u):
        """Nanometres per bench length unit (the glass resolver's wavelength)."""
        table = {"m": 1e9, "cm": 1e7, "mm": 1e6, "um": 1e3, "nm": 1.0, "in": 2.54e7, "ft": 3.048e8}
        if isinstance(u, str) and u in table:
            return table[u]
        _fail(sprintf("Bench.nm_per_unit: unknown unit %s", u))

    @staticmethod
    def conic_sag(Rmag, Kc, r):
        """Exact conic sag; the parabolic fallback past the real extent (`pymacos.design.lens.conic_sag`)."""
        return _conic_sag(Rmag, Kc, r)


def _tok(t, position):
    """`(1,1) struct`."""
    if not isinstance(t, dict):
        raise DesignError("MATLAB:validation:UnableToConvert", _where(position) + "Value must be a struct.")
