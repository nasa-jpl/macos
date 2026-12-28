"""Ports of macos.design.seidel_seed, seidel_seed_nflip and tma_layout (first-order seeds of mirror trains).

Units: seidel_seed and seidel_seed_nflip take radii, spacings and diameter in one consistent length unit (metres
in the design layer) and return conic constants (dimensionless, MACOS KcElt convention) and lengths in that unit.
tma_layout takes metres.  Frames: light travels along +z into the first mirror; a mirror number is its place in
the train, counted from 1."""
import math
import warnings

import numpy as np
from scipy.optimize import brentq

from .errors import DesignError
from . import mlsolve
from .mlmath import power as _pw           # MATLAB's `x^n`: the exactly rounded whole power
from .mlab import linspace, mtimes
from .mltext import sprintf


def _is_int(x):
    try:
        return float(x) == round(float(x))
    except (TypeError, ValueError, OverflowError):
        return False


def _vec(x, name):
    """MATLAB (1,:) double: a 1-D array of floats (a scalar is one element)."""
    a = np.atleast_1d(np.asarray(x, dtype=float))
    if a.ndim != 1:
        raise ValueError(f"{name} must be a vector")
    return a


def _positive(x, name):
    if np.ndim(x) != 0 or not float(x) > 0:
        raise ValueError(f"{name} must be a positive scalar")
    return float(x)


# =====================================================================
def seidel_seed(R, t_between, D, convex=None, stop=1):
    """Port of +macos/+design/seidel_seed.m.  Third-order anastigmat conic seed for a coaxial mirror train.

    R: N vertex radii (positive magnitudes; a negative entry marks a convex mirror), t_between: N-1 vertex
    spacings along the light (positive), D: aperture diameter (the marginal ray starts at y = D/2, u = 0); all in
    one length unit (metres in the design layer).  convex: N booleans, the actual curvature sense of each mirror
    (True = convex to the light); None or all False means the alternation concave, convex, concave, ...  stop: the
    mirror that carries the aperture stop, 1-BASED as in MATLAB and as the engine counts elements.
    Returns (K, t_focus, EFL, S): K the N conic constants (dimensionless), t_focus the distance mirror N to the
    image along the light (length unit, positive downstream), EFL the absolute focal length (length unit), S a
    dict of the Seidel sums SI, SII, SIII, SIV of the seeded train (units not stated in the source).
    Raises DesignError (identifiers macos:design:seidel_seed:zeroR, :dims, :convexdims, :stop) as MATLAB does,
    ValueError where the MATLAB arguments block refuses a value.
    Measured, not proved: in MATLAB's stored cases K, t_focus, EFL and the sums are the same for every stop to
    round-off (korsch_f8 / _stop2 / _stop3; rc_f8 / rc_f8_stop2; four / four_stop2)."""
    R = _vec(R, "R")
    t_between = _vec(t_between, "t_between")
    D = _positive(D, "D")
    if np.ndim(stop) != 0 or not _is_int(stop) or not float(stop) > 0:
        raise ValueError("stop must be a positive integer")
    stop = int(round(float(stop)))
    N = R.size
    if convex is None:
        convex = np.zeros(N, dtype=bool)
    else:
        convex = np.atleast_1d(np.asarray(convex)).astype(bool)
        if convex.ndim != 1:
            raise ValueError("convex must be a vector")
    # An all-false CONVEX (the 3-argument call) means the classical alternation; any true flag makes the vector
    # the ACTUAL sense of every mirror.
    neg = R < 0
    R = np.abs(R)                                  # a signed radius marks a convex mirror
    if np.any(neg):
        convex = convex | neg
    if np.any(R == 0):
        raise DesignError('macos:design:seidel_seed:zeroR', 'a mirror radius of 0 has no meaning here.')
    if not np.any(convex):
        convex = (np.arange(N) % 2).astype(bool)
    if t_between.size != N - 1:
        raise DesignError('macos:design:seidel_seed:dims',
                          't_between must have N-1 = %d entries (got %d).' % (N - 1, t_between.size))
    if convex.size != N:
        raise DesignError('macos:design:seidel_seed:convexdims',
                          'convex must have N = %d entries (got %d).' % (N, convex.size))
    if stop > N:
        raise DesignError('macos:design:seidel_seed:stop', 'stop mirror %d > N = %d.' % (stop, N))
    th = 0.05 * (math.pi / 180.0)                  # small field for the chief ray (deg2rad(0.05))

    # --- geometry in the fixed frame: travel direction, signed curvature, vertex z
    d = (-1.0) ** np.arange(N)                     # direction of the light REACHING mirror k
    c = -d / R
    c[convex] = -c[convex]                         # concave: centre on the incoming side
    dz = np.concatenate([-d[:N - 1] * t_between, [0.0]])    # z(k+1) - z(k) along the light after mirror k
    n = d.copy()
    np_ = -d

    # --- chief ray through the stop mirror's vertex: linear in its height at M1
    yb1 = chief_height_(c, dz, n, np_, th, stop)

    # --- base sums (spheres) and the conic sensitivities
    base, g, img = sums_(c, dz, n, np_, D / 2, 0.0, yb1, th, np.zeros(N))
    b = -np.array([base['SI'], base['SII'], base['SIII']])
    if N == 1:
        K = np.array([-base['SI'] / g[0, 0]])
    elif N == 2:
        K = mlsolve.solve(g[0:2, :], b[0:2])              # MATLAB's backslash, to the last bit
    elif N == 3:
        K = mlsolve.solve(g, b)                           # MATLAB's backslash, to the last bit
    else:
        K = mtimes(np.linalg.pinv(g), b)                  # (pinv(g) * b).': pinv is an SVD, not reproduced
    S, _, img = sums_(c, dz, n, np_, D / 2, 0.0, yb1, th, K)
    return K, img['t_focus'], img['EFL'], S


def chief_height_(c, dz, n, np_, th, s):
    """Port of chief_height_ in seidel_seed.m.  Height at M1 of the chief ray (slope th) that crosses mirror s
    (1-based) on axis; length unit of the train."""
    if s == 1:
        return 0.0
    y0 = height_at_(c, dz, n, np_, 0.0, th, s)
    y1 = height_at_(c, dz, n, np_, 1.0, th, s)
    return -y0 / (y1 - y0)                         # y(s) is affine in y(1)


def height_at_(c, dz, n, np_, y, u, s):
    """Port of height_at_ in seidel_seed.m.  Ray height at mirror s (1-based) for a ray of height y and slope u at
    mirror 1."""
    for k in range(s - 1):
        up = (n[k] * u - y * c[k] * (np_[k] - n[k])) / np_[k]
        y = y + dz[k] * up
        u = up
    return y


def sums_(c, dz, n, np_, y, u, yb, ub, K):
    """Port of sums_ in seidel_seed.m.  Welford's Seidel sums over the train, the conic sensitivities g (3 x N)
    and the image: returns (S, g, img) with S a dict SI, SII, SIII, SIV, img a dict t_focus, EFL (length unit)."""
    N = c.size
    y1 = y
    SI = 0.0
    SII = 0.0
    SIII = 0.0
    SIV = 0.0
    H = n[0] * (ub * y - u * yb)                   # Lagrange invariant
    g = np.zeros((3, N))
    for k in range(N):
        A = n[k] * (y * c[k] + u)
        Ab = n[k] * (yb * c[k] + ub)
        up = (n[k] * u - y * c[k] * (np_[k] - n[k])) / np_[k]
        ubp = (n[k] * ub - yb * c[k] * (np_[k] - n[k])) / np_[k]
        dun = up / np_[k] - u / n[k]
        gI = _pw(c[k], 3.0) * (np_[k] - n[k]) * _pw(y, 4.0)  # dS_I/dK of this mirror
        rho = 0.0
        if y != 0:
            rho = yb / y
        g[:, k] = [gI, gI * rho, gI * (rho * rho)]
        SI = SI - A * A * y * dun + K[k] * gI
        SII = SII - A * Ab * y * dun + K[k] * gI * rho
        SIII = SIII - Ab * Ab * y * dun + K[k] * gI * (rho * rho)
        SIV = SIV - H * H * c[k] * (1 / np_[k] - 1 / n[k])
        if k < N - 1:
            y = y + dz[k] * up
            yb = yb + dz[k] * ubp
        u = up
        ub = ubp
    S = dict(SI=float(SI), SII=float(SII), SIII=float(SIII), SIV=float(SIV))
    # image: y + t u = 0 along the light leaving mirror N (direction -n(N) = np(N))
    img = dict(t_focus=float((-y / u) * np_[N - 1]), EFL=float(abs(y1 / u)))
    return S, g, img


# =====================================================================
def seidel_seed_nflip(R, t_between, D, convex=None):
    """Port of +macos/+design/seidel_seed_nflip.m: the 2026-06 n-flip Seidel seed, kept for the record (the MATLAB
    says: do not call).  R: N >= 3 positive radii, t_between: N-1 spacings, D: aperture diameter (one length unit,
    metres in the design layer); convex: N booleans or None.  When any mirror is flagged convex it returns the
    unfolded paraxial focus and K = 0.  Returns (K, t_focus, EFL): conic constants (dimensionless), focus distance
    and absolute focal length (length unit).  Raises DesignError (macos:design:seidel_seed:tooFew, :dims,
    :convexdims) as MATLAB does."""
    R = _vec(R, "R")
    t_between = _vec(t_between, "t_between")
    D = _positive(D, "D")
    N = R.size
    if convex is None:
        convex = np.zeros(N, dtype=bool)
    else:
        convex = np.atleast_1d(np.asarray(convex)).astype(bool)
        if convex.ndim != 1:
            raise ValueError("convex must be a vector")
    if N < 3:
        raise DesignError('macos:design:seidel_seed:tooFew',
                          'need >= 3 mirrors for the Seidel anastigmat seed (got %d).' % N)
    if t_between.size != N - 1:
        raise DesignError('macos:design:seidel_seed:dims',
                          't_between must have N-1 = %d entries (got %d).' % (N - 1, t_between.size))
    if convex.size != N:
        raise DesignError('macos:design:seidel_seed:convexdims',
                          'convex must have N = %d entries (got %d).' % (N, convex.size))

    # --- Convex secondary: bail out of the n-flip closed form (unfolded paraxial focus, K = 0)
    if np.any(convex):
        cc = 1.0 / R
        cc[convex] = -cc[convex]                   # signed curvature
        yy = D / 2
        uu = 0.0
        for k in range(N - 1):
            uu = uu - 2.0 * cc[k] * yy
            yy = yy + t_between[k] * uu
        uu = uu - 2.0 * cc[N - 1] * yy
        t_focus = -yy / uu
        EFL = abs((D / 2) / uu)
        return np.zeros(N), float(t_focus), float(EFL)

    th = 0.05 * (math.pi / 180.0)                  # small field for coma/astig scaling

    # --- paraxial marginal focus after the last mirror -> t_focus ---
    n = 1.0
    y = D / 2
    u = 0.0
    for k in range(N - 1):
        c = 1 / R[k]
        np_ = -n
        u = (n * u - y * ((np_ - n) * c)) / np_
        y = y + t_between[k] * u
        n = np_
    c = 1 / R[N - 1]
    np_ = -n
    u = (n * u - y * ((np_ - n) * c)) / np_
    t_focus = -y / u
    t = np.concatenate([t_between, [t_focus]])     # full spacing list (last = focus)

    # --- base trace (all spheres) for S_I/II/III ---
    base = seidel_trace_(R, np.zeros(N), t, D / 2, 0.0, 0.0, th)

    # --- aspheric sensitivities g_j = [dS_I; dS_II; dS_III]/dK_j ---
    n = 1.0
    y = D / 2
    u = 0.0
    yb = 0.0
    ub = th
    g = np.zeros((3, N))
    for k in range(N):
        c = 1 / R[k]
        np_ = -n
        gI = (np_ - n) * _pw(c, 3.0) * _pw(y, 4.0)
        rho = 0.0
        if y != 0:
            rho = yb / y
        g[:, k] = [gI, gI * rho, gI * rho * rho]
        phi = (np_ - n) * c
        up = (n * u - y * phi) / np_
        ubp = (n * ub - yb * phi) / np_
        y = y + t[k] * up
        yb = yb + t[k] * ubp
        u = up
        ub = ubp
        n = np_

    b = -np.array([base['SI'], base['SII'], base['SIII']])
    if N == 3:
        K = mlsolve.solve(g, b)                    # exact 3x3: MATLAB's backslash, to the last bit
    else:
        K = mtimes(np.linalg.pinv(g), b)           # min-norm seed for N>3 (pinv: an SVD, not reproduced)

    r = seidel_trace_(R, K, t, D / 2, 0.0, 0.0, th)
    EFL = abs(r['EFL'])
    return K, float(t_focus), float(EFL)


def seidel_trace_(R, K, t, y1, u1, yb1, ub1):
    """Port of seidel_trace_ in seidel_seed_nflip.m.  n-flip unfolded paraxial trace and Seidel sums for coaxial
    mirrors; marginal ray (y1, u1), chief ray (yb1, ub1).  Returns a dict SI, SII, SIII, SIV, EFL = -y1/u_final
    (length unit; math.inf when the final slope is 0)."""
    n = 1.0
    y = y1
    u = u1
    yb = yb1
    ub = ub1
    SI = 0.0
    SII = 0.0
    SIII = 0.0
    SIV = 0.0
    H = n * (ub * y - u * yb)                      # Lagrange invariant (constant)
    for k in range(R.size):
        c = 1 / R[k]
        np_ = -n
        phi = (np_ - n) * c
        A = n * (y * c + u)                        # marginal refraction invariant
        Ab = n * (yb * c + ub)                     # chief refraction invariant
        up = (n * u - y * phi) / np_
        ubp = (n * ub - yb * phi) / np_
        dun = up / np_ - u / n
        sI = -A * A * y * dun
        sII = -A * Ab * y * dun
        sIII = -Ab * Ab * y * dun
        sIV = -H * H * c * (1.0 / np_ - 1.0 / n)
        A4 = K[k] * _pw(c, 3.0) / 8.0              # 4th-order conic departure
        sIa = 8.0 * (np_ - n) * A4 * _pw(y, 4.0)
        rho = 0.0
        if y != 0:
            rho = yb / y
        SI = SI + sI + sIa
        SII = SII + sII + sIa * rho
        SIII = SIII + sIII + sIa * rho * rho
        SIV = SIV + sIV
        y = y + t[k] * up
        yb = yb + t[k] * ubp
        u = up
        ub = ubp
        n = np_
    EFL = math.inf
    if u != 0:
        EFL = -y1 / u
    return dict(SI=SI, SII=SII, SIII=SIII, SIV=SIV, EFL=EFL)


# =====================================================================
def tma_layout(D, primary_fnum, system_fnum, secondary_mag=8.0, int_focus_m=None, m3_behind_m=None,
               telecentric=False, stop='M1'):
    """Port of +macos/+design/tma_layout.m.  On-axis Korsch three-mirror first-order layout with the intermediate
    focus where int_focus_m puts it.  D: aperture diameter (m); primary_fnum, system_fnum: f/numbers;
    secondary_mag: Cassegrain feed magnification (> 1); int_focus_m: intermediate-focus z (m, negative = before M1;
    None = -0.125*D); m3_behind_m: M3 vertex z behind the primary (m; None = 0.6*D; used only as a seed when
    telecentric); telecentric: place M3 so the exit pupil is at infinity; stop: 'M1' or 'M2', the element the chief
    is traced from for the telecentric condition.
    Returns (R, t, info): R = [R1 R2 R3] radii (m, magnitudes), t = [t1 t2] vertex spacings (m), info a dict f1,
    R1, R2, R3, t1, t2, m2, m3, EFL, fnum, int_focus_z, int_focus_z_check, m3_z (m), chief_exit_slope (paraxial,
    per unit field slope at the stop; 0 = telecentric), exit_pupil_from_m3 (m along the exit beam, math.inf when
    telecentric), telecentric (bool), stop (str).  The MATLAB local function tern_ is never called and is not ported.
    Raises DesignError (macos:design:tma_layout:mag, :cass, :order, :telecentric, :m3); ValueError where the MATLAB
    arguments block refuses a value."""
    D = _positive(D, "D")
    primary_fnum = _positive(primary_fnum, "primary_fnum")
    system_fnum = _positive(system_fnum, "system_fnum")
    if np.ndim(secondary_mag) != 0:
        raise ValueError("secondary_mag must be a scalar")
    if stop not in ('M1', 'M2'):
        raise ValueError("stop must be 'M1' or 'M2'")
    telecentric = bool(telecentric)
    kstop = 1 + (1 if stop == 'M2' else 0)
    m2 = float(secondary_mag)
    with np.errstate(all='ignore'):
        if m2 <= 1:
            raise DesignError('macos:design:tma_layout:mag',
                              sprintf('secondary_mag must be > 1 (Cassegrain feed); got %.4g.', m2))
        f1 = primary_fnum * D
        R1 = 2 * f1
        zint = int_focus_m
        if zint is None or math.isnan(zint):
            zint = -0.125 * D
        m3b = m3_behind_m
        if m3b is None or math.isnan(m3b):
            m3b = 0.600 * D
        zint = float(zint)
        m3b = float(m3b)

        # --- Cassegrain feed: intermediate focus at z = zint ---
        t1 = (m2 * f1 - zint) / (m2 + 1)
        d_int = zint + t1                          # M2 -> intermediate focus (> 0)
        if not (t1 > 0 and t1 < f1 and d_int > 0):
            raise DesignError('macos:design:tma_layout:cass',
                              sprintf('Cassegrain infeasible (t1=%.4g, f1=%.4g, d_int=%.4g): adjust '
                                      'secondary_mag / int_focus_m.', t1, f1, d_int))
        R2 = 2 * d_int / (m2 - 1)
        if not (zint < m3b) and not telecentric:
            raise DesignError('macos:design:tma_layout:order',
                              sprintf('intermediate focus (z=%.4g) must be BEFORE M3 (z=%.4g) -- raise '
                                      'm3_behind_m or move int_focus_m earlier.', zint, m3b))
        if telecentric:
            # M3 position from the telecentric condition: the chief from the stop centre leaves M3 with zero
            # slope.  R3 follows the f/# at each candidate m3b (m3_solve_), so g(m3b) is one smooth function;
            # bracket on a scan of M3 positions, then the root finder.
            def g(z):
                return chief_slope_(R1, R2, m3_solve_(R1, R2, t1, z + t1, D, system_fnum), t1, z + t1, kstop)

            zs = linspace(-t1 + 0.05 * D, 4 * D, 320)
            gv = np.full(zs.shape, np.nan)
            for i in range(zs.size):
                try:
                    gv[i] = g(zs[i])
                except Exception:                  # MATLAB: try, gv(i) = g(zs(i)); catch, end
                    pass
            prod = gv[:-1] * gv[1:]
            hit = np.nonzero(prod < 0)[0]
            if hit.size == 0:
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    gmin, gmax = np.nanmin(gv), np.nanmax(gv)
                raise DesignError('macos:design:tma_layout:telecentric',
                                  sprintf('no M3 position behind the intermediate focus makes the exit pupil '
                                          'telecentric for this feed (chief exit slope %.3g..%.3g over z %.3g..%.3g '
                                          'm); adjust secondary_mag / int_focus_m.', gmin, gmax, zs[0], zs[-1]))
            i0 = int(hit[0])
            m3b = float(brentq(g, zs[i0], zs[i0 + 1], xtol=1e-12))
        t2 = m3b + t1                              # z_M3 = -t1 + t2 = m3b
        R3 = m3_solve_(R1, R2, t1, t2, D, system_fnum)
        uc = chief_slope_(R1, R2, R3, t1, t2, kstop)
        xp = chief_xp_(R1, R2, R3, t1, t2, kstop)
        info = dict(f1=f1, R1=R1, R2=R2, R3=R3, t1=t1, t2=t2, m2=m2, m3=system_fnum / (primary_fnum * m2),
                    EFL=system_fnum * D, fnum=system_fnum, int_focus_z=zint,
                    int_focus_z_check=-t1 + cassfocus_(R1, R2, t1, D), m3_z=m3b, chief_exit_slope=uc,
                    exit_pupil_from_m3=xp, telecentric=telecentric, stop=stop)
    return np.array([R1, R2, R3]), np.array([t1, t2]), info


def m3_solve_(R1, R2, t1, t2, D, system_fnum):
    """Port of m3_solve_ in tma_layout.m.  R3 (m) from the system-f/# constraint at a given M3 position: the exit
    marginal slope is linear in c3 = 1/R3; solve it = +-1/(2*system_fnum) and take the concave root (c3 > 0).
    Raises DesignError macos:design:tma_layout:m3 when none exists."""
    umA = tma_marg_(R1, R2, 1e30, t1, t2, D)       # M3 flat
    umB = tma_marg_(R1, R2, R1, t1, t2, D)         # M3 = R1 (probe slope)
    dum_dc3 = (umB - umA) * R1                     # d(um)/d(c3), c3 = 1/R3
    R3 = math.nan
    with np.errstate(all='ignore'):
        for s in (1, -1):
            c3 = np.float64((s / (2 * system_fnum) - umA)) / np.float64(dum_dc3)
            if c3 > 0:
                R3 = float(1 / c3)
                break                              # concave M3
    if math.isnan(R3) or not math.isfinite(R3):
        raise DesignError('macos:design:tma_layout:m3',
                          sprintf('no concave M3 reaches f/%.2f for this feed (adjust m3_behind_m / mag).', system_fnum))
    return R3


def chief_slope_(R1, R2, R3, t1, t2, kstop):
    """Port of chief_slope_ in tma_layout.m.  Unfolded paraxial CHIEF ray (y = 0 at mirror kstop (1-based), unit
    slope): its exit slope after M3; zero = exit pupil at infinity."""
    c = [1 / R1, -1 / R2, 1 / R3]
    tk = [t1, t2, 0.0]
    y = 0.0
    u = 1.0
    for k in range(kstop - 1, 3):
        u = u - 2.0 * c[k] * y
        y = y + tk[k] * u
    return u


def chief_xp_(R1, R2, R3, t1, t2, kstop):
    """Port of chief_xp_ in tma_layout.m.  Exit-pupil distance from M3 along the exit beam (m): the chief's axis
    crossing after M3; math.inf when telecentric."""
    c = [1 / R1, -1 / R2, 1 / R3]
    tk = [t1, t2, 0.0]
    y = 0.0
    u = 1.0
    for k in range(kstop - 1, 3):
        u = u - 2.0 * c[k] * y
        if k < 2:
            y = y + tk[k] * u
    if u == 0:
        return math.inf
    return -y / u


def tma_marg_(R1, R2, R3, t1, t2, D):
    """Port of tma_marg_ in tma_layout.m.  Unfolded paraxial marginal-ray final slope through M1, M2, M3 (the
    secondary convex, signed curvature negative); EFL = -(D/2)/um."""
    c = [1 / R1, -1 / R2, 1 / R3]                  # M1 concave, M2 CONVEX, M3 concave
    tk = [t1, t2, 0.0]
    y = D / 2
    u = 0.0
    for k in range(3):
        u = u - 2.0 * c[k] * y
        y = y + tk[k] * u
    return u


def cassfocus_(R1, R2, t1, D):
    """Port of cassfocus_ in tma_layout.m.  M1+M2 marginal-ray axis crossing past M2 (intermediate-focus
    distance, m), magnitude; unfolded signed curvature, M2 convex."""
    c = [1 / R1, -1 / R2]
    tk = [t1, 0.0]
    y = D / 2
    u = 0.0
    for k in range(2):
        u = u - 2.0 * c[k] * y
        y = y + tk[k] * u
    return abs(-y / u)
