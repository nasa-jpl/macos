"""Reports of a built design (step D6, part H1): where the field wall comes from, the angles of incidence, the
launch-shroud envelope and the stations where a fold fits.  Each function is the port of one MATLAB file of the
design library (`app/mmacos/design/src/`): `wfe_field_diag`, `aoi_report`, `packaging_report`,
`fold_station_report`; the local functions of a file keep their names (`ternary_`, `ycross_`).

The engine calls MATLAB makes (`macos.draw_rays`) are the functions of the binding `pymacos.macos`, reached through
`pymacos.design.session`, every one inside `session.quiet()`.  Element numbers given to the engine, held in results and
printed are MATLAB's (1-based); lists and arrays are 0-based.  Lengths are metres, angles degrees where a name
says `_deg`, field offsets radians."""
import math

import numpy as np

from . import mlmath, session
from .errors import DesignError
from .fields import field_ring
from .mlab import linspace, lsq, mmean, mstd, mtimes
from .mltext import sprintf
from .telescope import Telescope
from .telescope.mlinalg import dot3, norm3
from .telescope.trace import _fields_nx2


def _fan(b):
    """A fan of `draw_rays`: U, V floats (nDE x nRay), `elt` and `nper` integers, `nray` an int."""
    return {"U": np.asarray(b["U"], dtype=float), "V": np.asarray(b["V"], dtype=float),
            "elt": np.asarray(b["elt"]).astype(np.int64), "nper": np.asarray(b["nper"]).astype(np.int64).reshape(-1),
            "nray": int(b["nray"])}


def _draw(plane, nE):
    """MATLAB `macos.draw_rays(plane, 0, nE)`: the DRAW meridian fan of the loaded design."""
    with session.quiet():
        b = session.engine().draw_rays(plane, 0, int(nE))
    return _fan(b)


def _cm(a):
    """The elements of a 2-D array in MATLAB's order (column by column), as a 1-D array."""
    return np.asarray(a).T.reshape(-1)


def _mean(x):
    """MATLAB's `mean` of a vector: `pymacos.design.mlab.mmean` (the order of summing MATLAB measured)."""
    return mmean(x)


def _fmt(spec, x):
    """MATLAB's `sprintf(spec, x)` of one number (`pymacos.design.mltext.sprintf`: NaN, Inf and -Inf as MATLAB prints
    them)."""
    return sprintf(spec, float(x))


def _std1(res):
    """MATLAB `std(res, 0, 1)` of a matrix: the sample standard deviation of each column (`pymacos.design.mlab.mstd`)."""
    return np.array([mstd(res[:, c]) for c in range(res.shape[1])], dtype=float)


def _check_logical(v, name):
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, (int, float, np.integer, np.floating)) and v in (0, 1):
        return bool(v)
    raise DesignError("MATLAB:validation:UnableToConvert", "%s must be a logical scalar." % name)


def _check_scalar(v, name):
    a = np.asarray(v)
    if a.dtype.kind not in "biuf" or a.size != 1:
        raise DesignError("MATLAB:validation:IncompatibleSize", "%s must be a scalar." % name)
    return float(a.reshape(-1)[0])


# ------------------------------------------------------------------------------------------------------------
def wfe_field_diag(t, F, *, lambda_=0.0, quiet=False):
    """WFE_FIELD_DIAG (wfe_field_diag.m): per-field wavefront decomposition -- WHAT is the field wall?

    `diag = wfe_field_diag(t, F)` reads the design `t` (a Telescope, already built/optimized) at each field offset
    in `F` (K x 2, rad, as from `field_ring` / `field_grid`) and decomposes each field's OPD.  A dict:
      `fields` (K x 2, rad), `lambda` (the wavelength, m: `lambda_` of the call, or `t.spec['wavelength']` when
      that is not positive), `rms_raw` (RMS WFE, piston removed), `rms_tilt` (after piston + tip/tilt),
      `rms_focus` (after also defocus), `rms_astig` (after also astigmatism), `pv_raw`, `pv_tilt`, `pv_focus`,
      `pv_astig` (peak to valley, max - min, of the same residual over the same rays), all in waves, K vectors;
      `z4` (fitted defocus coefficient, m, K vector) and `z56` (fitted astigmatism coefficients [Z5 Z6], m, K x 2).

    Reading the ladder tells which correction can fix the field: `rms_focus` << `rms_tilt`: field curvature;
    `rms_astig` << `rms_focus`: field-dependent astigmatism; `rms_astig` still high: coma / higher order.

    Fits are least squares on the lit-footprint-normalized pupil (unit circle over the illuminated samples).
    Keyword-only: `lambda_` (MATLAB's 'lambda'; a Python keyword cannot be `lambda`), wavelength for the waves
    scaling, default `t.spec['wavelength']`; `quiet` suppresses the printed table.  The wavefront is read on the
    exit pupil's reference sphere, centred by FEX on each field's chief ray (`Telescope.wavefront`); the nominal
    field is restored after every read.  A field with fewer than 6 lit samples gives NaN in every number."""
    F = _fields_nx2(F, "F")
    lam = _check_scalar(lambda_, "lambda")
    quiet = _check_logical(quiet, "quiet")
    if lam <= 0:
        lam = t.spec["wavelength"]
    nF = F.shape[0]
    z = np.zeros((nF, 4))
    z4 = np.zeros(nF)
    z56 = np.zeros((nF, 2))
    pv = np.zeros((nF, 4))                                       # beside each rms
    for j in range(nF):
        W, M, _rms = t.wavefront(field=F[j])                     # exit pupil, FEX
        W = np.asarray(W, dtype=float)
        M = np.asarray(M).astype(bool)
        ny, nx = W.shape
        X, Y = np.meshgrid(linspace(-1.0, 1.0, nx), linspace(-1.0, 1.0, ny))
        m = M & np.isfinite(W) & (np.abs(W) < 1e30)              # 9.9999e36 = the all-lost sentinel
        if int(np.count_nonzero(m)) < 6:                         # field loses all rays: report NaN
            z[j, :] = np.nan
            z4[j] = np.nan
            z56[j, :] = np.nan
            pv[j, :] = np.nan
            continue
        mf = m.ravel(order="F")
        x = X.ravel(order="F")[mf]
        y = Y.ravel(order="F")[mf]
        w = W.ravel(order="F")[mf]
        n = x.size
        x = x - mmean(x)
        y = y - mmean(y)
        s = float(np.max(mlmath.hypot(x, y)))
        x = x / s
        y = y / s
        B_t = np.column_stack([np.ones(x.size), x, y])           # piston + tilt
        B_f = np.column_stack([B_t, 2 * ((x * x) + (y * y)) - 1])  # + defocus
        B_a = np.column_stack([B_f, (x * x) - (y * y), 2 * x * y])  # + astig
        c_t = lsq(B_t, w)
        c_f = lsq(B_f, w)
        c_a = lsq(B_a, w)
        res = np.column_stack([w, w - mtimes(B_t, c_t), w - mtimes(B_f, c_f), w - mtimes(B_a, c_a)])   # 4 residuals
        z[j, :] = _std1(res)
        pv[j, :] = np.max(res, axis=0) - np.min(res, axis=0)
        z4[j] = c_f[3]
        z56[j, :] = c_a[4:6]
    diag = {"fields": F, "lambda": float(lam),
            "rms_raw": z[:, 0] / lam, "rms_tilt": z[:, 1] / lam,
            "rms_focus": z[:, 2] / lam, "rms_astig": z[:, 3] / lam,
            "pv_raw": pv[:, 0] / lam, "pv_tilt": pv[:, 1] / lam,
            "pv_focus": pv[:, 2] / lam, "pv_astig": pv[:, 3] / lam,
            "z4": z4, "z56": z56}
    if not quiet:
        print(sprintf("\n field(arcmin x,y)     raw    -tilt   -focus  -astig   Z4(nm)  |Z5,6|(nm)"))
        k = 180.0 / math.pi                                      # rad2deg
        for j in range(nF):
            print(sprintf(" (%+6.2f,%+6.2f)    %7.4f %7.4f %7.4f %7.4f  %+7.1f   %7.1f",
                          k * F[j, 0] * 60, k * F[j, 1] * 60,
                          z[j, 0] / lam, z[j, 1] / lam, z[j, 2] / lam, z[j, 3] / lam,
                          z4[j] * 1e9, mlmath.hypot(z56[j, 0], z56[j, 1]) * 1e9))
        print(sprintf(" worst:              %7.4f %7.4f %7.4f %7.4f  (waves @ %.3g um)",
                      _nanmax(z[:, 0]) / lam, _nanmax(z[:, 1]) / lam, _nanmax(z[:, 2]) / lam,
                      _nanmax(z[:, 3]) / lam, lam * 1e6))
    return diag


def _nanmax(v):
    """MATLAB `max(v)` of a vector: NaNs are skipped; NaN only when every element is NaN (or v is empty -> []
    prints as nothing; not reached: a report has at least one field)."""
    v = np.asarray(v, dtype=float)
    ok = ~np.isnan(v)
    if not np.any(ok):
        return float("nan")
    return float(np.max(v[ok]))


# ------------------------------------------------------------------------------------------------------------
def aoi_report(t, *, fields=None, limit_deg=15.0, quiet=False):
    """AOI_REPORT (aoi_report.m): per-mirror angle-of-incidence report -- the polarization constraint check for
    coronagraph-facing designs.

    `rep = aoi_report(t)` traces the design `t` (a Telescope, already built) and reports, for every reflecting
    element that bends the beam, the CHIEF-ray angle of incidence and its VARIATION across the pupil (marginal
    rays) and, optionally, across the field.  The spread over the rays of the beam at each mirror (max - min over
    the pupil, and over the field patch) is the polarization metric, < 15 deg preferred.

    MEASUREMENT: a mirror turns the beam by 180 deg - 2*AOI (normal incidence REVERSES it), so
    AOI = 90 deg - acos(din.dout)/2 per ray, taken from the two DRAW meridian fans (`draw_rays`, data-only).

    Returns a list of dicts, one per reflecting element with a finite spread: `name`, `elt` (MATLAB's element
    number), `aoi_chief_deg` (chief-ray AOI, deg: the fan's middle ray at the nominal field), `aoi_min_deg`,
    `aoi_max_deg` (over the pupil and the fields), `aoi_spread_deg` (max - min), `ok` (bool: the spread is at most
    `limit_deg`).  Keyword-only: `fields` (K x 2, rad offsets to include, default none: the nominal field only;
    uses `Telescope.trace_at_field`), `limit_deg` (default 15), `quiet` (suppress the table).  The nominal field
    is restored whatever the way out."""
    Fo = _fields_nx2(np.zeros((0, 2)) if fields is None else fields, "fields")
    limit_deg = _check_scalar(limit_deg, "limit_deg")
    quiet = _check_logical(quiet, "quiet")
    spec = t.spec
    elts = spec["elt"]
    nE = len(elts)
    is_mir = [e["kind"] == "Reflector" for e in elts]

    # field list: nominal + any requested offsets
    F = np.vstack([np.array([[np.nan, np.nan]]), Fo])           # NaN row = nominal (no re-point)
    aoi_min = [math.inf] * nE
    aoi_max = [-math.inf] * nE
    aoi_chief = [math.nan] * nE
    try:                                                         # MATLAB's onCleanup: nominal field on the way out
        for j in range(F.shape[0]):
            if bool(np.any(np.isnan(F[j]))):
                t.trace_at_field(None)                           # nominal (also (re)builds + traces)
            else:
                t.trace_at_field(F[j])
            # per-element beam centers from BOTH fans (as check_clipping): each DRAW fan is a plane curve; its
            # off-plane coordinate is the beam center at that element
            byz = _draw("YZ", nE)                                # V=Y, U=Z (x ~ center)
            bxz = _draw("XZ", nE)                                # V=X, U=Z (y ~ center)
            cx = [0.0] * nE
            cy = [0.0] * nE
            for k in range(1, nE + 1):
                mx = bxz["elt"] == k
                my = byz["elt"] == k
                if bool(np.any(mx)):
                    cx[k - 1] = _mean(_cm(bxz["V"])[_cm(mx)])
                if bool(np.any(my)):
                    cy[k - 1] = _mean(_cm(byz["V"])[_cm(my)])
            for pss in (1, 2):
                b = byz if pss == 1 else bxz
                isy = pss == 1
                for r in range(b["nray"]):
                    npr = int(b["nper"][r])
                    for i in range(1, npr - 1):                  # MATLAB i = 2:npr-1
                        k = int(b["elt"][i, r])
                        if k < 1 or k > nE or not is_mir[k - 1]:
                            continue
                        P = np.zeros((3, 3))                     # 3-D points i-1, i, i+1
                        for q in (-1, 0, 1):
                            e2 = int(b["elt"][i + q, r])
                            if 1 <= e2 <= nE:
                                oc_x = cx[e2 - 1]
                                oc_y = cy[e2 - 1]
                            else:
                                oc_x = cx[k - 1]
                                oc_y = cy[k - 1]
                            if isy:
                                P[:, q + 1] = [oc_x, b["V"][i + q, r], b["U"][i + q, r]]
                            else:
                                P[:, q + 1] = [b["V"][i + q, r], oc_y, b["U"][i + q, r]]
                        d1 = P[:, 1] - P[:, 0]
                        d2 = P[:, 2] - P[:, 1]
                        n1 = norm3(d1)
                        n2 = norm3(d2)
                        if n1 < 1e-12 or n2 < 1e-12:
                            continue
                        c = max(-1.0, min(1.0, dot3(d1, d2) / (n1 * n2)))
                        aoi = max(0.0, 90.0 - 0.5 * mlmath.acosd(c))
                        aoi_min[k - 1] = min(aoi_min[k - 1], aoi)
                        aoi_max[k - 1] = max(aoi_max[k - 1], aoi)
                        # chief ray: DRAW's fan includes the chief as the middle ray; approximate it as the
                        # fan-median at the nominal field on the first pass
                        if j == 0 and pss == 1 and r == int(math.ceil(b["nray"] / 2.0)) - 1:
                            aoi_chief[k - 1] = aoi

        rep = []
        for k in range(1, nE + 1):
            if not is_mir[k - 1] or not math.isfinite(aoi_max[k - 1]):
                continue
            spread = aoi_max[k - 1] - aoi_min[k - 1]
            rep.append({"name": elts[k - 1]["name"], "elt": k,
                        "aoi_chief_deg": float(aoi_chief[k - 1]), "aoi_min_deg": float(aoi_min[k - 1]),
                        "aoi_max_deg": float(aoi_max[k - 1]), "aoi_spread_deg": float(spread),
                        "ok": bool(spread <= limit_deg)})
        if not quiet:
            print(sprintf("\naoi_report  (limit %g deg, %d field(s))", limit_deg, F.shape[0]))
            print(sprintf("  %-8s %10s %10s %10s %12s   %s", "mirror", "chief(deg)", "min", "max", "SPREAD(deg)", "ok"))
            for r in rep:
                print(sprintf("  %-8s %10.2f %10.2f %10.2f %12.2f   %s",
                              r["name"], r["aoi_chief_deg"], r["aoi_min_deg"], r["aoi_max_deg"],
                              r["aoi_spread_deg"], ternary_(r["ok"], "yes", "** >limit")))
    finally:
        t.trace_at_field(None)
    return rep


def ternary_(c, a, b):
    """aoi_report.m's local `ternary_`: `a` if `c` else `b`."""
    return a if c else b


# ------------------------------------------------------------------------------------------------------------
def packaging_report(t, *, quiet=False):
    """PACKAGING_REPORT (packaging_report.m): launch-shroud envelope of a design -- the packaging metric.

    A space telescope must fit a CYLINDRICAL launch shroud, so what matters is the radial extent of every body
    and beam about the INCOMING-BEAM axis, plus the train length.  `rep = packaging_report(t)` measures, about the
    incoming chief-ray axis (x = 0, y = the aperture decenter, direction +z), a dict:
      `shroud_radius_m` (max radial extent over all beams and bodies, m), `shroud_over_D` (2*radius / D),
      `length_m` (axial extent, the z span of bodies and beams, m), `elts` (a list of dicts, one per element:
      `name`, `r_body`, `r_beam`, m).
    Beams come from the two DRAW meridian fans (data-only); bodies from the realized clear apertures
    (`Telescope.aperture_center`) when present, else the element's beam footprint: run `realize_apertures` first
    for honest body sizes.  Keyword-only: `quiet` (default False)."""
    quiet = _check_logical(quiet, "quiet")
    spec = t.spec
    elts = spec["elt"]
    nE = len(elts)
    dy = 0.0
    if "aperture_decenter" in spec:
        dy = spec["aperture_decenter"]

    byz = _draw("YZ", nE)                                        # V=Y, U=Z (x ~ 0 for the section)
    bxz = _draw("XZ", nE)                                        # V=X, U=Z (y ~ per-elt center)

    # per-element beam center (for the x-fan's off-plane y)
    cy = [0.0] * nE
    for k in range(1, nE + 1):
        my = byz["elt"] == k
        if bool(np.any(my)):
            cy[k - 1] = _mean(_cm(byz["V"])[_cm(my)])

    # beams: radial extent about the axis (x=0, y=dy)
    r_beam = [0.0] * nE
    zlo = math.inf
    zhi = -math.inf
    for k in range(1, nE + 1):
        my = byz["elt"] == k
        mx = bxz["elt"] == k
        r = 0.0
        if bool(np.any(my)):
            r = max(r, float(np.max(np.abs(_cm(byz["V"])[_cm(my)] - dy))))        # x ~ 0
            zlo = min(zlo, float(np.min(_cm(byz["U"])[_cm(my)])))
            zhi = max(zhi, float(np.max(_cm(byz["U"])[_cm(my)])))
        if bool(np.any(mx)):
            v = _cm(bxz["V"])[_cm(mx)]
            r = max(r, float(np.max(mlmath.hypot(v, cy[k - 1] - dy))))
            zlo = min(zlo, float(np.min(_cm(bxz["U"])[_cm(mx)])))
            zhi = max(zhi, float(np.max(_cm(bxz["U"])[_cm(mx)])))
        r_beam[k - 1] = r

    # bodies: the realized clear aperture -- a disc of radius hw, or the detector's square of half-width hw --
    # about its centre in SPACE; its radial extent is the farthest rim point from the axis.  Where no aperture is
    # realized: the beam footprint.
    r_body = [0.0] * nE
    a = linspace(0.0, 2 * math.pi, 73)
    ca = [float(v) for v in mlmath.cos(a)]
    sa = [float(v) for v in mlmath.sin(a)]
    for k in range(1, nE + 1):
        c, hw, xo, yo = t.aperture_center(k)
        if c is None:
            r_body[k - 1] = r_beam[k - 1]
            continue
        if elts[k - 1]["kind"] == "FocalPlane":
            sx = (1.0, 1.0, -1.0, -1.0)
            sy = (1.0, -1.0, 1.0, -1.0)
            rim1 = [c[0] + hw * (xo[0] * s1 + yo[0] * s2) for s1, s2 in zip(sx, sy)]
            rim2 = [c[1] + hw * (xo[1] * s1 + yo[1] * s2) for s1, s2 in zip(sx, sy)]
        else:
            rim1 = [c[0] + hw * (xo[0] * ca[i] + yo[0] * sa[i]) for i in range(len(ca))]
            rim2 = [c[1] + hw * (xo[1] * ca[i] + yo[1] * sa[i]) for i in range(len(ca))]
        r_body[k - 1] = float(np.max(mlmath.hypot(np.array(rim1), np.array(rim2) - dy)))

    D = spec["in"]["D"]
    rs = max(max(r_beam), max(r_body))
    rep = {"shroud_radius_m": float(rs), "shroud_over_D": 2 * rs / D, "length_m": zhi - zlo,
           "elts": [{"name": elts[k]["name"], "r_body": float(r_body[k]), "r_beam": float(r_beam[k])}
                    for k in range(nE)]}
    if not quiet:
        print(sprintf("\npackaging_report  (axis at y=%.3f m; D=%.3f m)", dy, D))
        print(sprintf("  %-8s %12s %12s", "element", "r_body(m)", "r_beam(m)"))
        for k in range(nE):
            print(sprintf("  %-8s %12.3f %12.3f", elts[k]["name"], r_body[k], r_beam[k]))
        print(sprintf("  shroud radius %.3f m (diameter %.2f x D), train length %.2f m",
                      rs, rep["shroud_over_D"], rep["length_m"]))
    return rep


# ------------------------------------------------------------------------------------------------------------
def fold_station_report(t, *, mirror="", z=None, quiet=False, noload=False):
    """FOLD_STATION_REPORT (fold_station_report.m): where can a fold mirror live?

    For the leg INTO and the leg OUT OF a named powered mirror (default: the last powered Reflector), scan
    z-stations and report each bundle's lateral y-interval (from the YZ meridian DRAW fan) and the DAYLIGHT GAP
    between them.  A fold picking off the OUT leg needs gap > its body extent beyond the OUT bundle, or it also
    clips the IN leg.  Run it on the UNFOLDED design (stations parameterize global z); after choosing a station,
    insert the fold with `add_fold` and verify with `check_clipping`.

    Keyword-only: `mirror` (name of the mirror whose legs are scanned; default the last powered Reflector, `Kr`
    below 1e21 in size), `z` (station list, global z, m; default 12 stations across the z-overlap of the two
    legs), `quiet` (suppress the table), `noload` (skip build/reload when the design is already loaded).

    Returns a list of dicts, one per station where both legs cross (empty when none): `z`, `c_in`, `hw_in`
    (feed-leg bundle centre and half-width, y, m), `c_out`, `hw_out` (return leg), `gap` (daylight between the
    intervals, m; > 0: a fold fits between them).  Errors (`DesignError`): 'macos:design:fold_station_report:'
    + `noMirror`, `mirror`, `legs`, `trace`, `overlap`."""
    if not isinstance(t, Telescope):
        raise DesignError("MATLAB:validation:UnableToConvert",
                          "Invalid argument at position 1. Value must be a Telescope.")
    if not isinstance(mirror, str):
        raise DesignError("MATLAB:validation:UnableToConvert", "mirror must be text.")
    zz = np.zeros(0) if z is None else np.asarray(z, dtype=float)
    # `opts.z (1,:)`: MATLAB's `arguments` block makes a column vector a row; two rows and two columns or more are
    # refused
    if zz.ndim > 2 or (zz.ndim == 2 and min(zz.shape) != 1 and zz.size > 0):
        raise DesignError("MATLAB:validation:IncompatibleSize", "z must be 1 x n.")
    zz = zz.reshape(-1)
    quiet = _check_logical(quiet, "quiet")
    noload = _check_logical(noload, "noload")

    if not noload:
        if not t.has_rx_():
            t.build()
        else:
            t.build("", init=False)
    e = t.spec["elt"]
    nE = len(e)

    # the mirror whose legs we scan
    if len(mirror) == 0:
        cand = [i + 1 for i, x in enumerate(e) if x["kind"] == "Reflector" and abs(x["Kr"]) < 1e21]
        if len(cand) == 0:
            raise DesignError("macos:design:fold_station_report:noMirror", "no powered Reflector in the chain.")
        m = cand[-1]
    else:
        cand = [i + 1 for i, x in enumerate(e) if x["name"] == mirror]
        if len(cand) == 0:
            raise DesignError("macos:design:fold_station_report:mirror", "mirror '%s' not found." % mirror)
        m = cand[0]
    if m < 2 or m >= nE:
        raise DesignError("macos:design:fold_station_report:legs",
                          "'%s' needs both an IN leg and an OUT leg." % e[m - 1]["name"])

    # YZ meridian fan -> polyline segments of the two legs
    byz = _draw("YZ", nE)
    segin = []
    segout = []                                                  # [z1 y1 z2 y2]
    for r in range(byz["nray"]):
        for i in range(int(byz["nper"][r]) - 1):
            ea = int(byz["elt"][i, r])
            eb = int(byz["elt"][i + 1, r])
            s = (byz["U"][i, r], byz["V"][i, r], byz["U"][i + 1, r], byz["V"][i + 1, r])
            if ea == m - 1 and eb == m:
                segin.append(s)
            if ea == m and eb == m + 1:
                segout.append(s)
    if len(segin) == 0 or len(segout) == 0:
        raise DesignError("macos:design:fold_station_report:trace",
                          "DRAW fan has no rays on the %s legs -- is the design loaded?" % e[m - 1]["name"])

    # default stations: across the z-overlap of the two legs
    if zz.size == 0:
        si = np.array(segin)
        so = np.array(segout)
        zin = (float(np.min(si[:, [0, 2]])), float(np.max(si[:, [0, 2]])))
        zout = (float(np.min(so[:, [0, 2]])), float(np.max(so[:, [0, 2]])))
        lo = max(zin[0], zout[0])
        hi = min(zin[1], zout[1])
        if not (hi > lo):
            raise DesignError("macos:design:fold_station_report:overlap",
                              "the two legs share no z-range (already folded?).")
        pad = 0.02 * (hi - lo)
        zz = linspace(lo + pad, hi - pad, 12)

    rep = []
    for j in range(zz.size):
        yi = ycross_(segin, zz[j])
        yo = ycross_(segout, zz[j])
        if len(yi) == 0 or len(yo) == 0:
            continue
        ci = 0.5 * (min(yi) + max(yi))
        hi_ = 0.5 * (max(yi) - min(yi))
        co = 0.5 * (min(yo) + max(yo))
        ho_ = 0.5 * (max(yo) - min(yo))
        g = max(min(yi) - max(yo), min(yo) - max(yi))
        rep.append({"z": float(zz[j]), "c_in": float(ci), "hw_in": float(hi_), "c_out": float(co),
                    "hw_out": float(ho_), "gap": float(g)})

    if not quiet:
        print(sprintf("fold_station_report  (legs %s->%s and %s->%s)",
                      e[m - 2]["name"], e[m - 1]["name"], e[m - 1]["name"], e[m]["name"]))
        print(sprintf("  %8s | %9s %8s | %9s %8s | %9s", "z (m)", "feed ctr", "halfw", "ret ctr", "halfw", "gap"))
        for r in rep:
            mark = ""
            if r["gap"] > 0:
                mark = "  <- fold fits"
            print(sprintf("  %8.3f | %9.4f %8.4f | %9.4f %8.4f | %9.4f%s",
                          r["z"], r["c_in"], r["hw_in"], r["c_out"], r["hw_out"], r["gap"], mark))
        if len(rep) == 0:
            print("  (no station where both legs cross -- widen 'z')")
        elif all(r["gap"] <= 0 for r in rep):
            print("  => NO daylight at any station: increase the field bias and/or move %s back (longer spacing "
                  "pulls the exit pupil behind the primary)." % e[m - 1]["name"])
    return rep


def ycross_(seg, z0):
    """fold_station_report.m's local `ycross_`: the y values where the segments `seg` (rows [z1 y1 z2 y2]) cross
    the station z0 (strictly between their ends), as a list."""
    yy = []
    for s in seg:
        z1, y1, z2, y2 = s
        if (z0 - z1) * (z0 - z2) < 0:
            yy.append(y1 + (z0 - z1) / (z2 - z1) * (y2 - y1))
    return yy


# ------------------------------------------------------------------------------------------------------------
def _max_first(v):
    """MATLAB `[m, i] = max(v)` of a vector: the largest element with NaNs skipped and the 0-based index of its
    first occurrence (`NaN` and 0 where every element is NaN)."""
    v = np.asarray(v, dtype=float).reshape(-1)
    best = math.nan
    idx = 0
    for i in range(v.size):
        if not math.isnan(v[i]) and (math.isnan(best) or v[i] > best):
            best = float(v[i])
            idx = i
    return best, idx


def _row_double(v, name):
    """`(1,:) double`: a vector.  MATLAB's `arguments` block takes a column vector for a `(1,:)` argument and makes
    it a row (the elements in order); a matrix of two rows and two columns or more is refused."""
    a = np.asarray([] if v is None else v)
    if a.size == 0:
        return np.zeros(0)
    if a.dtype.kind not in "biuf" or a.ndim > 2 or (a.ndim == 2 and min(a.shape) != 1):
        raise DesignError("MATLAB:validation:IncompatibleSize", "%s must be 1 x n." % name)
    return a.astype(float).reshape(-1)


def design_report(t, *, rings_arcmin=(0.25, 0.5, 1.0), align=None, yardstick_m=None, dl_waves=0.071,
                  strehl=True, file="", quiet=False):
    """DESIGN_REPORT (design_report.m): one-page design report -- identity, first-order optical properties, field
    performance, focal-plane geometry, exit pupil, and packaging.

    `rep = design_report(t)` measures everything live on the built design `t` (a Telescope) and prints the
    report; `rep['text']` carries the formatted block (lines joined by newlines, one at the end).

    Keyword-only (MATLAB's name-value): `rings_arcmin` WFE-ladder ring radii, arcmin, about the (biased) field
    centre (default (0.25, 0.5, 1.0)); the centre point is always the first row.  `align` an `align_focal_plane`
    result (dict) or None: adds the defocus-removed / field-curvature-sag / best-focus blur lines (the FP tilt
    itself is measured live from the trace either way).  `yardstick_m` extra wavelength, m, for a second waves
    column (None or empty: the design wavelength only).  `dl_waves` diffraction-limit threshold, waves RMS
    (default 0.071, Marechal).  `strehl` add a Strehl column (default True; needs `add_pupil`, so the OPD is
    exit-pupil-referenced): the far-field intensity peak over the unaberrated-aperture peak, the coherent sum over
    the de-tilted OPD, at the worst-WFE point of each ring.  `file` also write `rep['text']` to this path.
    `quiet` suppress printing (default False; the AOI table of `aoi_report` is printed all the same, as MATLAB's
    does).

    Returns a dict: `D_m`, `lambda_m`, `EFL_m` (the plate-scale EFL at the field point, m), `EFL_sys_m` (the
    engine's system EFL, SYSPROP, m), `fno_m1`, `fno_fp`, `plate_um_per_arcsec`, `lamD_mas`, `bias_arcmin`,
    `rings_arcmin` (the rows, centre first), `wfe_raw`, `wfe_tilt` (per row, waves at the design wavelength),
    `wfe_pv_raw`, `wfe_pv_tilt` (per row: the peak to valley of the same wavefront, over the same rays, at the ring
    point of that rms), `strehl` (per row; NaN rows where disabled or no pupil), `fp_tilt_deg`, `pupil` (the
    spec's pupil dict, or None), `shroud_over_D`, `train_length_m`, `clear_ok` (bool), `obstructors` (list of
    names), `aoi` (list of dicts: the rows of `aoi_report`), `text`."""
    rings = _row_double(rings_arcmin, "rings_arcmin")
    if align is None or (isinstance(align, (list, tuple)) and len(align) == 0):
        align = None
    elif not isinstance(align, dict):
        raise DesignError("MATLAB:validation:UnableToConvert", "align must be a struct.")
    ys = _row_double(yardstick_m, "yardstick_m")
    dl_waves = _check_scalar(dl_waves, "dl_waves")
    strehl = _check_logical(strehl, "strehl")
    if not isinstance(file, str):
        raise DesignError("MATLAB:validation:UnableToConvert", "file must be text.")
    quiet = _check_logical(quiet, "quiet")

    spec = t.spec
    e = spec["elt"]
    lam = spec["wavelength"]
    D = spec["in"]["D"]
    L = []                                                       # report lines

    # ---- identity + mirror list ----------------------------------------------------------------------------
    L.append("==================== DESIGN REPORT ====================")
    L.append(sprintf(" family %s | D = %.3f m | lambda = %g um | %d elements",
                     spec["family"].upper(), D, lam * 1e6, len(e)))
    for k in range(len(e)):
        v = e[k]["Vpt"]
        if abs(e[k]["Kr"]) < 1e21:
            L.append(sprintf("   %-10s R = %9.4f m  K = %+9.5f  Vpt=[%7.3f %7.3f %7.3f]",
                             e[k]["name"], abs(e[k]["Kr"]), e[k]["Kc"], v[0], v[1], v[2]))
        else:
            L.append(sprintf("   %-10s %-10s (flat)        Vpt=[%7.3f %7.3f %7.3f]",
                             e[k]["name"], e[k]["kind"], v[0], v[1], v[2]))

    # ---- first-order properties ----------------------------------------------------------------------------
    # EFL measured LIVE: chief-ray image displacement per field angle (spec.derived.EFL is the Seidel-seed
    # 3rd-order estimate -- known unreliable for convex-secondary reimagers and folded chains).
    fk = None
    for i in range(len(e)):
        if e[i]["kind"] == "FocalPlane":
            fk = i + 1                                           # find(..., 1, 'last')
    EFL = math.nan
    try:
        dl = 0.1 * math.pi / 180 / 60                            # 0.1' probe
        t.trace_at_field([0.0, dl])
        n1 = _trace_n(fk)
        b1 = _first_pos(n1)
        t.trace_at_field([0.0, -dl])
        _trace_n(fk)
        b2 = _first_pos(n1)
        t.trace_at_field(None)
        EFL = norm3(b1 - b2) / (2 * dl)
    except Exception:
        if "derived" in spec and "EFL" in spec["derived"]:
            EFL = spec["derived"]["EFL"]
    EFLs = math.nan                                              # the engine's system EFL (SYSPROP)
    try:
        m = session.engine()
        with session.quiet():
            # MATLAB's `macos.first_order_properties(fk)`: an empty `fk` (no focal plane) is the last element
            fo = m.first_order_properties(int(m.num_elt()) if fk is None else fk)
            ok, cbm = m.lib.api.base_unit_to_metres()            # MATLAB's macos.cbm
        if not ok:
            raise RuntimeError("base_unit_to_metres failed")
        EFLs = fo["efl_baseunits"] * float(cbm)
        t.trace_at_field(None)
    except Exception:
        pass
    ip = None
    for i in range(len(e)):
        if abs(e[i]["Kr"]) < 1e21:
            ip = i
            break
    if ip is None:                                               # `e(ip).Kr` of an empty `ip`: abs() of nothing
        raise DesignError("MATLAB:minrhs", "Not enough input arguments.")
    fno_m1 = abs(e[ip]["Kr"]) / 2 / D
    fno_fp = EFL / D                                             # working f/# at the FP
    plate = EFL * 4.8481368e-6 * 1e6                             # um per arcsec
    lamD = lam / D * 206264.806 * 1e3                            # mas
    L.append(" -- first order --")
    L.append(sprintf("   plate-scale EFL at the field point %.2f m (system EFL %.2f m) | f/# at M1 %.2f | f/# at FP %.2f",
                     EFL, EFLs, fno_m1, fno_fp))
    L.append(sprintf("   plate scale %.1f um/arcsec | lambda/D %.2f mas", plate, lamD))

    # ---- field performance (WFE ladder + Strehl) -----------------------------------------------------------
    bias = 0.0                                                   # stored in radians
    if "field_bias" in spec:
        bias = spec["field_bias"] * 180 * 60 / math.pi
    pupil_given = "pupil" in spec and spec["pupil"] is not None and len(spec["pupil"]) > 0
    doS = strehl and pupil_given
    L.append(" -- field performance (RMS WFE about the field center) --")
    ycol = ""
    if ys.size > 0:
        ycol = sprintf("  -tilt @%.3gum", ys[0] * 1e6)
    scol = ""
    if doS:
        scol = "    Strehl"
    L.append(sprintf("   bias %+.1f' | %8s %9s %9s %9s %9s%s%s", bias, "field", "raw", "PV", "-tilt", "PV", ycol, scol))
    rows = np.concatenate([[0.0], rings])
    wr = np.zeros(rows.size)
    wt = np.zeros(rows.size)
    pr = np.zeros(rows.size)
    pt = np.zeros(rows.size)                                     # PV beside each rms
    sr = np.full(rows.size, np.nan)
    for i in range(rows.size):
        if rows[i] == 0:
            F1 = np.array([[0.0, 0.0]])
            tag = "center"
        else:
            F1 = field_ring(float(rows[i]), units="arcmin")
            tag = sprintf("%.2f' ring", rows[i])
        d = wfe_field_diag(t, F1, quiet=True)
        wr[i], iw = _max_first(d["rms_raw"])
        wt[i], it = _max_first(d["rms_tilt"])
        pr[i] = d["pv_raw"][iw]
        pt[i] = d["pv_tilt"][it]                                 # same point, same rays
        yv = ""
        if ys.size > 0:
            w2 = wt[i] * lam / ys[0]
            dls = ""
            if w2 < dl_waves:
                dls = "  <- DL"
            yv = sprintf("  %9.3f%s", w2, dls)
        sv = ""
        if doS:
            sr[i] = strehl_(t, F1[iw], lam)
            sv = sprintf("  %8.3f", sr[i])
        L.append(sprintf("   %13s %9.3f %9.3f %9.3f %9.3f%s%s", tag, wr[i], pr[i], wt[i], pt[i], yv, sv))
    L.append("   (waves; the wavefront on the exit pupil's reference sphere, centered on each")
    L.append("    field's chief ray.  raw: mean removed; -tilt: mean and tilt removed.  PV: the")
    L.append("    peak to valley over the same rays as the rms to its left.  A ring's row is")
    L.append("    its worst point by that rms.)")
    if doS:
        L.append("   (Strehl = far-field peak / unaberrated-aperture peak, exact coherent sum over the")
        L.append("    EP-referenced OPD, tilt removed; worst ring point.  PSF products: INT at the FP.)")

    # ---- focal-plane geometry ------------------------------------------------------------------------------
    tilt = math.nan
    if fk is not None and fk > 1:
        n_a = _trace_n(fk - 1)
        a = _first_pos(n_a)
        _trace_n(fk)
        b = _first_pos(n_a)
        dch = b - a
        nd = norm3(dch)
        dch = np.array([dch[0] / nd, dch[1] / nd, dch[2] / nd])
        psi = np.asarray(e[fk - 1]["psi"], dtype=float).reshape(-1)
        x = abs(dot3(psi, dch))
        tilt = mlmath.acosd(x if x < 1.0 else 1.0)               # min(1, x): a NaN gives 1
    L.append(" -- focal plane --")
    L.append(sprintf("   FP tilt %.3f deg wrt the arriving chief ray", tilt))
    if align is not None:
        fa = align
        L.append(sprintf("   aligned from %d field foci: defocus removed %+.3f mm; field-curvature",
                         np.asarray(fa["foci"]).shape[1], fa["defocus_m"] * 1e3))
        sag = np.asarray(fa["sag_m"], dtype=float).reshape(-1)
        L.append(sprintf("   sag %+.1f to %+.1f um (rms %.1f um); best-focus blur %.2e m (center)",
                         _nanmin(sag) * 1e6, _nanmax(sag) * 1e6, fa["fit_rms_m"] * 1e6,
                         np.asarray(fa["spot_rms_m"]).reshape(-1)[0]))

    # ---- exit pupil ----------------------------------------------------------------------------------------
    pup = None
    if pupil_given:
        pup = spec["pupil"]
        L.append(" -- exit pupil (add_pupil / FEX) --")
        pv = np.asarray(pup["ep_vpt"], dtype=float).reshape(-1)
        L.append(sprintf("   %.3f m from the image, at [%7.3f %7.3f %7.3f] (elt %d)",
                         pup["ep_radius"], pv[0], pv[1], pv[2], int(pup["ep_elt"])))
    else:
        L.append(" -- exit pupil: not placed (run add_pupil) --")

    # ---- packaging + clearance -----------------------------------------------------------------------------
    pk = packaging_report(t, quiet=True)
    # quiet: this report states the verdict itself, below.  The check's own table is not printed.
    cc = t.check_clipping(noload=True, quiet=True)
    obs = [c["name"] for c in cc if c["obstructs"] > 0]
    note = ""
    if pup is not None:
        note = sprintf(" (%s vs its own pupil-retrace legs excluded)", e[fk - 1]["name"])
    aoi = aoi_report(t)                                          # not quiet: MATLAB's table prints
    L.append(" -- packaging / clearance --")
    L.append(sprintf("   shroud %.2f x D | train length %.2f m", pk["shroud_over_D"], pk["length_m"]))
    if len(obs) == 0:
        L.append("   clearance: every body CLEAR of every beam" + note)
    else:
        L.append("   clearance: body-in-beam at %s%s" % (", ".join(obs), note))
    for k in range(len(aoi)):
        L.append(sprintf("   %-10s AOI %5.1f deg (spread %.1f deg across the beam)",
                         aoi[k]["name"], aoi[k]["aoi_chief_deg"], aoi[k]["aoi_spread_deg"]))
    L.append("=======================================================")

    rep = {"D_m": float(D), "lambda_m": float(lam), "EFL_m": float(EFL), "EFL_sys_m": float(EFLs),
           "fno_m1": float(fno_m1), "fno_fp": float(fno_fp),
           "plate_um_per_arcsec": float(plate), "lamD_mas": float(lamD),
           "bias_arcmin": float(bias), "rings_arcmin": rows,
           "wfe_raw": wr, "wfe_tilt": wt, "wfe_pv_raw": pr, "wfe_pv_tilt": pt,
           "strehl": sr,
           "fp_tilt_deg": float(tilt),
           "pupil": pup, "shroud_over_D": pk["shroud_over_D"],
           "train_length_m": pk["length_m"], "clear_ok": len(obs) == 0,
           "obstructors": obs, "aoi": aoi,
           "text": "".join(x + "\n" for x in L)}
    if not quiet:
        print(rep["text"], end="")
    if len(file) > 0:
        with open(file, "w", newline="") as fh:
            fh.write(rep["text"])
    return rep


def _trace_n(srf):
    """MATLAB `s = macos.trace(srf)` then `s.nRays`: the ray count of a trace to element `srf` (MATLAB's number).
    `srf` None (no focal plane) raises, as MATLAB's validateattributes does."""
    if srf is None:
        raise ValueError("trace: no element")
    with session.quiet():
        _rms, n_rays, _n_pts = session.engine().trace_rays(int(srf))
    return int(n_rays)


def _first_pos(n):
    """MATLAB `macos.get_ray_info(n).pos(:,1)`: the position of the first ray of the last trace."""
    with session.quiet():
        pos, _dr, _opl, _ok_trace, _ok_pass = session.engine().getRayInfo(int(n))
    return np.asarray(pos, dtype=float)[:, 0].copy()


def _nanmin(v):
    """MATLAB `min(v)` of a vector: NaNs skipped; NaN only when every element is NaN."""
    v = np.asarray(v, dtype=float)
    ok = ~np.isnan(v)
    if not np.any(ok):
        return float("nan")
    return float(np.min(v[ok]))


def strehl_(t, fxy, lam):
    """design_report.m's local `strehl_`: the Strehl ratio at one field point, the far-field intensity peak over
    the unaberrated-aperture peak, computed EXACTLY as the coherent sum over the exit-pupil-referenced OPD
    (piston + tip/tilt removed -- field tilt is distortion, not blur; the same judgment as the -tilt WFE
    column):  S = |mean(exp(i*2*pi/lambda * W_detilted))|^2.  `fxy` the field offset [thx thy], rad (restored
    after the read); `lam` the wavelength, m.  NaN where fewer than 6 samples are lit.  The wavefront is read on
    the exit pupil's reference sphere (`Telescope.wavefront`)."""
    W, M, _rms = t.wavefront(field=fxy)                          # restores the field
    W = np.asarray(W, dtype=float)
    M = np.asarray(M).astype(bool)
    m = M & np.isfinite(W) & (np.abs(W) < 1e30)                  # exclude the all-lost 9.9999e36 sentinel
    if int(np.count_nonzero(m)) < 6:
        return math.nan
    rx, ry = np.nonzero(m.T)                                     # [ry, rx] = find(m): column-major order
    rx = rx.astype(float) + 1.0
    ry = ry.astype(float) + 1.0
    ux = rx - mmean(rx)
    uy = ry - mmean(ry)
    r = float(np.max(mlmath.hypot(ux, uy)))
    A = np.column_stack([np.ones(ux.size), ux / r, uy / r])
    w = W.ravel(order="F")[m.ravel(order="F")]
    Wd = w - mtimes(A, lsq(A, w))                                # de-tilted OPD (m): A*(A \ W(m))
    ph = 2 * math.pi / lam * Wd                                  # ((1i*2)*pi)/lam*Wd: the imaginary part
    z = complex(mmean(mlmath.cos(ph)), mmean(mlmath.sin(ph)))    # exp(1i*ph) = cos(ph) + 1i*sin(ph)
    a = mlmath.hypot(z.real, z.imag)                             # abs of a complex number
    return a * a
