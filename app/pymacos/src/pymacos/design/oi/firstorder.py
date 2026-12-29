"""Ports of oi_paraxial.m, oi_seed.m and oi_close.m (template folder offset_imager/): the first-order properties of
the three-mirror chain, the seed design, and the first-order closure (which traces chief rays in the engine).

Conventions (oi_paraxial.m): SIGNED CODE V radii R = [R1 R2 R3] (m, positive = centre of curvature at +z of the
vertex), SIGNED thicknesses t = [t_m1_m2, t_m2_m3] (m, negative = beam travels -z; the stop plane carries no power, so
only the NET m1->m2 spacing enters); paraxial trace in reduced angles w = n*u with n = +1 flipping sign at each
mirror; EFL = -y_in/w_out, BFD = -y_last*n_out/w_out (signed CODE V thickness).  Element numbers passed to the
engine are the engine's, 1-BASED (the train is M1 = 1, Stop = 2, M2 = 3, M3 = 4, FP = 5).

Engine calls, MATLAB to pymacos (the direction of a ray read from the engine is the direction LEAVING the element):
  macos.load_rx(path)         -> macos.load(path)            returns the number of elements
  macos.has_rx()              -> macos.num_elt() > 0
  macos.stop(2, [0 0])        -> macos.stop(2, [0.0, 0.0])   element 2, offset (dx, dy) in m
  macos.trace(k)              -> macos.trace_rays(k)         returns (rms, n_rays, n_pts); MATLAB's .nRays = n_rays
  macos.get_ray_info(nRays)   -> macos.getRayInfo(nRays)     returns (pos 3xN m, dir 3xN, opl, ok_trace, ok_pass)
                                 (MATLAB's .pos(:,1) = pos[:, 0]; ray 1 is the chief ray)"""
import copy
import math
import os
import re
import tempfile

import numpy as np

from .. import session
from ..errors import DesignError
from ..mlab import msum, msum_dim
from ..mlsolve import solve as _mlsolve
from ..telescope.mlinalg import dot3, norm3, normv
from .deck import deck_text, write
from .geometry import atan2d, mround, oi_standoff, sin2_, tand
from .geometry import nonempty as _nonempty




# ---------------------------------------------------------------------------------------------------------------
# oi_paraxial.m
def oi_paraxial(R, t, req=None):
    """oi_paraxial.m (lines 33 to 60).  oi_paraxial(R, t): first-order properties of the chain with radii R (3, m)
    and thicknesses t (2, m): dict EFL_m (m), BFD_m (m, signed), petzval (c1 - c2 + c3, 1/m), R (3,).
    oi_paraxial(R1, t, req): SEED SOLVE; R1 (m) is the first element of the first argument, t the spacings (2, m),
    req a dict EFL_m (m) and optional BFD_m (m; then c1, c2, c3 are solved), c0 ([c2 c3], 1/m, the Newton start of
    the no-BFD form).  Returns the same dict with the solved radii in 'R'."""
    if req is None:
        return props_(R, t)

    R1 = float(np.atleast_1d(R)[0])
    if _nonempty(req.get("BFD_m")):
        x0 = np.array([1 / R1, -1.0, -1.0])
        f = lambda c: np.array([efl_([c[0], c[1], c[2]], t) - req["EFL_m"],
                                c[0] - c[1] + c[2],
                                bfd_([c[0], c[1], c[2]], t) - req["BFD_m"]])
    else:
        c1 = 1 / R1
        x0 = np.array([-1.0, -1.0])
        if _nonempty(req.get("c0")):
            x0 = np.asarray(req["c0"], float).ravel()
        f = lambda c: np.array([efl_([c1, c[0], c[1]], t) - req["EFL_m"],
                                c1 - c[0] + c[1]])
    x = newton_(f, x0)
    if len(x) == 3:
        c = np.asarray(x, float).ravel()
    else:
        c = np.array([1 / R1, x[0], x[1]])
    out = props_(1.0 / c, t)
    out["R"] = 1.0 / c
    return out


def props_(R, t):
    """props_ (oi_paraxial.m lines 63 to 68): first-order properties of radii R (3, m) and spacings t (2, m): dict
    EFL_m (m), BFD_m (m), petzval (1/m), R (3, m, a copy)."""
    R = np.asarray(R, float).ravel()
    c = 1.0 / R
    EFL, BFD = trace_(c, t)
    return dict(EFL_m=EFL, BFD_m=BFD, petzval=c[0] - c[1] + c[2], R=R.copy())


def efl_(c, t):
    """efl_ (oi_paraxial.m line 70): EFL (m) of curvatures c (3, 1/m) and spacings t (2, m)."""
    return trace_(c, t)[0]


def bfd_(c, t):
    """bfd_ (oi_paraxial.m line 71): BFD (m, signed) of curvatures c (3, 1/m) and spacings t (2, m)."""
    return trace_(c, t)[1]


def trace_(c, t):
    """trace_ (oi_paraxial.m lines 73 to 88): y-w paraxial trace of the 3-mirror chain, infinite conjugate, unit
    input height; returns (EFL_m, BFD_m)."""
    y = 1.0
    w = 0.0
    n = 1.0
    tt = [t[0], t[1]]
    for i in range(3):
        np_ = -n                          # mirror flips the index sign
        phi = c[i] * (np_ - n)
        w = w - y * phi
        if i < 2:
            y = y + (tt[i] / np_) * w
        n = np_
    EFL = -1 / w                          # y_in = 1
    BFD = -y * n / w
    return EFL, BFD


def newton_(f, x0):
    """newton_ (oi_paraxial.m lines 90 to 114): damped Newton with a forward-difference Jacobian (step 1e-9),
    at most 60 iterations, halving the step until the residual shrinks (at most 20 halvings).  A singular Jacobian
    (MATLAB's backslash warns and returns Inf or NaN; so does `mlsolve.solve`) gives a non-finite step and the loop
    goes on, as MATLAB's does: the iterate becomes non-finite, `normv` of a vector with a NaN is NaN (as numpy's norm), no
    comparison with it is true, the 60 iterations run out and the final check (NaN > 1e-9 is false) raises nothing: x is
    returned non-finite."""
    x = np.array(x0, float)
    h = 1e-9
    for _it in range(60):
        r = f(x)
        if normv(r) < 1e-14:
            return x
        J = np.zeros((len(r), len(x)))
        for j in range(len(x)):
            xp = x.copy()
            xp[j] = xp[j] + h
            J[:, j] = (f(xp) - r) / h
        dx = _mlsolve(-J, r)                          # MATLAB: -J\r is (-J)\r; a singular J warns and gives Inf or NaN (no LinAlgError can come)
        s = 1.0
        for _k in range(20):
            if normv(f(x + s * dx)) < normv(r):
                break
            s = s / 2
        x = x + s * dx
    if normv(f(x)) > 1e-9:
        raise DesignError("oi_paraxial:seed", "first-order seed did not converge (residual %g)"
                          % normv(f(x)))
    return x


# ---------------------------------------------------------------------------------------------------------------
# oi_seed.m
def oi_seed(P):
    """oi_seed.m (lines 14 to 42): the first-order seed design X (dict, fields as in `deck_text`) from the
    parameter set P alone: radii from the seed solve (EFL = P['EFL_m'] exactly, Petzval = 0, M1 radius =
    P['seed_R1_m'] or P['seed_R_m'][0]; P['bfd_m'] swaps the M1 seed for a back-focus requirement), K = 0, no
    aspheres, no tilts or decenters, stop on axis.  The focal-plane pose is a placeholder (posed by oi_close).
    P['spacings_m'] = [m1->stop, stop->m2, m2->m3] (m, signed)."""
    sp = np.asarray(P["spacings_m"], float).ravel()
    tnet = [sp[0] + sp[1], sp[2]]
    req = dict(EFL_m=P["EFL_m"])
    R1s = P["seed_R1_m"]
    if _nonempty(P.get("seed_R_m")):
        R1s = P["seed_R_m"][0]
        req["c0"] = 1.0 / np.asarray(P["seed_R_m"][1:3], float)
    if _nonempty(P.get("bfd_m")):
        req["BFD_m"] = P["bfd_m"]
    fo = oi_paraxial(R1s, tnet, req)

    X = {}
    X["R"] = fo["R"]
    X["K"] = np.zeros(3)
    X["asph"] = np.zeros((3, 3))
    X["zern"] = [None, None, None]
    X["yde"] = np.zeros(3)
    X["ade"] = np.zeros(3)
    X["z_m1"] = P["z_m1_m"]
    X["spacings"] = sp.copy()
    X["stopC"] = np.array([0.0, 0.0, P["z_m1_m"] + sp[0]])
    X["fpa"] = dict(Vpt=np.zeros(3), psi=np.array([0.0, 0.0, 1.0]))      # posed by oi_close
    X["fpa_refit"] = np.zeros(2)
    X["EPD_m"] = P["EPD_m"]
    X["WL_m"] = P["lambda_m"]
    X["sampling"] = P["sampling"]
    X["name"] = P["name"]
    return X


# ---------------------------------------------------------------------------------------------------------------
# oi_close.m
def oi_close(X, P, offset_deg=None, repose_fpa=True, repose_stop=True):
    """oi_close.m (lines 1 to 122): first-order closure of a candidate design; returns (X, G, fo) with X a closed
    COPY (MATLAB passes structs by value).  Uses the engine (`session.engine()`, started by the caller).
    1  EFL = P['EFL_m'] exactly: R3 eliminated by secant (X['eliminate'] absent or 'R3'), or R2 and R3 eliminated
       with Petzval = 0 ('R2R3').
    2  stop pose (unless X['stop_fixed'] is true: then only stopC[2] is set to the stop plane's z).  On-axis box
       (|offset| < 1e-12 deg): stopC = [0 0 z_stop].  Offset box: the entrance-pupil construction (fo['EP'] = the
       crossing of two traced chiefs, the box-centre chief launched through it, stopC = its crossing at the stop
       plane), and with P['exit_dir'] set the secant on stopC[1] (stop_for_exit_).
    3  the focal plane posed on the traced box-centre exit chief, |BFD| along it, normal to it.
    offset_deg: box-centre YAN (deg; default P['offset_deg']).  repose_fpa / repose_stop: False keeps X['fpa'] /
    X['stopC'].  X holds: R (3, m), spacings (3, m), z_m1 (m), stopC (3, m), fpa, eliminate, stop_fixed.
    fo: EFL_m (m), BFD_m (m, signed), petzval (1/m), R, [EP (3, m)], stop_semi_m (m), plate_um_per_amin (um per
    arcmin).  G: stopC, z_m1, fpa, EPD_m (the scorer's geometry)."""
    X = copy.deepcopy(X)
    if offset_deg is None or offset_deg != offset_deg:
        offset_deg = P["offset_deg"]
    X["R"] = np.array(X["R"], float).ravel()
    X["spacings"] = np.asarray(X["spacings"], float).ravel()

    # ---- 1. first-order identities
    tnet = [X["spacings"][0] + X["spacings"][1], X["spacings"][2]]
    elim = "R3"
    if _nonempty(X.get("eliminate")):
        elim = X["eliminate"]
    if elim == "R2R3":
        rq = dict(EFL_m=P["EFL_m"])
        if _nonempty(P.get("seed_R_m")):
            rq["c0"] = 1.0 / X["R"][1:3]            # stay on the seeded branch (two roots)
        fo0 = oi_paraxial(X["R"][0], tnet, rq)
        X["R"][1:3] = fo0["R"][1:3]
    else:
        c3 = secant_(lambda c3: efl_err_(X["R"][0], X["R"][1], 1 / c3, tnet, P["EFL_m"]), 1 / X["R"][2])
        X["R"][2] = 1 / c3
    fo = oi_paraxial(X["R"], tnet)

    # ---- stations
    z_stop = X["z_m1"] + X["spacings"][0]

    # ---- 2. stop pose
    if X.get("stop_fixed"):
        X["stopC"] = np.array(X["stopC"], float).ravel()
        X["stopC"][2] = z_stop
    elif repose_stop:
        if abs(offset_deg) < 1e-12:
            X["stopC"] = np.array([0.0, 0.0, z_stop])
        else:
            X0 = copy.deepcopy(X)
            X0["stopC"] = np.array([0.0, 0.0, z_stop])
            X0["fpa"] = far_fpa_(X0, fo)
            EP = ep_measure_(X0, P)
            cdir = tancomp_(0, offset_deg)
            X["stopC"] = stop_from_ep_(X0, P, EP, cdir, z_stop)
            fo["EP"] = EP
            if _nonempty(P.get("exit_dir")):
                X["stopC"][1] = stop_for_exit_(X, P, cdir, fo, z_stop)

    # ---- 3. FP pose
    if repose_fpa:
        cdir = tancomp_(0, offset_deg)
        pc, dc = exit_chief_(X, P, cdir, fo)
        X["fpa"] = dict(Vpt=pc + abs(fo["BFD_m"]) * dc, psi=-dc)

    # ---- scorer geometry + first-order extras
    G = dict(stopC=np.array(X["stopC"], float).copy(), z_m1=X["z_m1"], fpa=copy.deepcopy(X["fpa"]),
             EPD_m=P["EPD_m"])
    fo["stop_semi_m"] = stop_semi_(X, P)
    fo["plate_um_per_amin"] = abs(fo["EFL_m"]) * tand(1 / 60) * 1e6
    return X, G, fo


def efl_err_(R1, R2, R3, tnet, EFLt):
    """efl_err_ (oi_close.m lines 125 to 128): EFL (m) of the chain R1, R2, R3 (m) with spacings tnet (2, m)
    minus the target EFLt (m)."""
    o = oi_paraxial([R1, R2, R3], tnet)
    return o["EFL_m"] - EFLt


def secant_(f, c0):
    """secant_ (oi_close.m lines 130 to 144): secant iteration on the curvature c = 1/R3 (1/m), f the EFL error
    (m).  Raises DesignError('oi_close:efl') if the final error exceeds 1e-9 m."""
    c1 = c0 * (1 + 1e-6) + 1e-9
    f0 = f(1 / (1 / c0))
    f1 = f(c1)
    f0 = f(c0)
    f1 = f(c1)
    for _it in range(60):
        if abs(f1 - f0) < np.finfo(float).eps:
            break
        c2 = c1 - f1 * (c1 - c0) / (f1 - f0)
        c0 = c1
        f0 = f1
        c1 = c2
        f1 = f(c1)
        if abs(f1) < 1e-15:
            break
    if abs(f1) > 1e-9:
        raise DesignError("oi_close:efl", "EFL closure did not converge (err %g m)" % f1)
    return c1


def far_fpa_(X, fo):
    """far_fpa_ (oi_close.m lines 146 to 150): a crude axial FP (m), only used while measuring chiefs."""
    z_m3 = X["z_m1"] + msum(np.asarray(X["spacings"], float))
    return dict(Vpt=np.array([0.0, 0.0, z_m3 - abs(fo["BFD_m"])]), psi=np.array([0.0, 0.0, 1.0]))


def ep_measure_(X0, P, dth=0.5):
    """ep_measure_ (oi_close.m lines 152 to 159): entrance-pupil centre (3, m, global): the crossing in object
    space of two near-axis chiefs (YAN = +dth and -dth, deg) aimed through the axial stop."""
    p1, d1 = obj_chief_(X0, P, tancomp_(0, +dth))
    p2, d2 = obj_chief_(X0, P, tancomp_(0, -dth))
    return fex_cross_(p1, d1, p2, d2)


def obj_chief_(X, P, cdir):
    """obj_chief_ (oi_close.m lines 161 to 174): aim the chief (direction cdir, unit) through the stop (element 2),
    return its intersection with M1 (m) and cdir: the object-space line is (pm1, cdir)."""
    m = session.engine()
    txt = deck_text(deck_fill_(X, P))
    with tempfile.TemporaryDirectory() as td:
        tmp = os.path.join(td, "closure.in")
        emit_src_(txt, tmp, seed_pos_(X, cdir), cdir)
        with session.quiet():
            n = m.load(tmp)
            if not has_rx_(m, n):
                raise DesignError("oi_close:load", "closure deck failed to load")
            m.stop(2, np.array([0.0, 0.0]))
            _rms, nrays, _npts = m.trace_rays(1)
            pos, _d, _opl, _ok, _ps = m.getRayInfo(int(nrays))
    pm1 = np.asarray(pos, float)[:, 0].copy()
    return pm1, cdir


def stop_from_ep_(X0, P, EP, cdir, z_stop):
    """stop_from_ep_ (oi_close.m lines 176 to 193): launch the box-centre chief (direction cdir) through the EP
    centre (UNAIMED: the EP defines it), trace to M1, extrapolate the ray leaving M1 to the stop plane z_stop (m).
    Returns stopC (3, m)."""
    m = session.engine()
    txt = deck_text(deck_fill_(X0, P))
    p0 = EP - (oi_standoff(P["EPD_m"]) / cdir[2]) * cdir
    with tempfile.TemporaryDirectory() as td:
        tmp = os.path.join(td, "closure.in")
        emit_src_(txt, tmp, p0, cdir)
        with session.quiet():
            n = m.load(tmp)
            if not has_rx_(m, n):
                raise DesignError("oi_close:load", "closure deck failed to load")
            _rms, nrays, _npts = m.trace_rays(1)
            pos, d, _opl, _ok, _ps = m.getRayInfo(int(nrays))
    p = np.asarray(pos, float)[:, 0]
    d = np.asarray(d, float)[:, 0]
    t = (z_stop - p[2]) / d[2]
    q = p + d * t
    return np.array([q[0], q[1], z_stop])


def stop_for_exit_(X, P, cdir, fo, z_stop):
    """stop_for_exit_ (oi_close.m lines 195 to 222): solve the stop decenter (y, m) for the exit-pointing identity:
    the aimed box-centre chief must exit along P['exit_dir'].  Signed error = Y-Z exit angle minus the pin's (deg);
    secant from the EP-construction seed X['stopC'][1] (step -0.02 m), at most 12 iterations, stop when the error is
    below 1e-5 deg.  If the final error exceeds 1e-2 deg, or is NaN, the function returns the seed (NON-FATAL, as MATLAB)."""
    ed = np.asarray(P["exit_dir"], float).ravel() / norm3(P["exit_dir"])
    tgt = atan2d(ed[1], ed[2])
    f = lambda yy: exit_ang_(X, P, cdir, fo, yy, z_stop) - tgt
    y0 = X["stopC"][1]
    y0seed = y0
    y1 = y0 - 0.02
    f0 = f(y0)
    f1 = f(y1)
    y = y1
    for _it in range(12):
        if abs(f1) < 1e-5:
            return y
        if abs(f1 - f0) < np.finfo(float).eps:
            break
        y2 = y1 - f1 * (y1 - y0) / (f1 - f0)
        y0 = y1
        f0 = f1
        y1 = y2
        f1 = f(y1)
        y = y1
    if not (abs(f1) <= 1e-2):                                 # also true for a NaN exit angle
        y = y0seed
    return y


def exit_ang_(X, P, cdir, fo, yy, z_stop):
    """exit_ang_ (oi_close.m lines 224 to 232): Y-Z angle (deg) of the exit chief with the stop decentred to y = yy
    (m), unwrapped into the branch of the pin's angle."""
    Xt = copy.deepcopy(X)
    Xt["stopC"] = np.array([0.0, yy, z_stop])
    _pc, dc = exit_chief_(Xt, P, cdir, fo)
    a = atan2d(dc[1], dc[2])
    ed = np.asarray(P["exit_dir"], float).ravel() / norm3(P["exit_dir"])
    tgt = atan2d(ed[1], ed[2])
    a = a - 360 * mround((a - tgt) / 360)
    return a


def exit_chief_(X, P, cdir, fo):
    """exit_chief_ (oi_close.m lines 234 to 249): the aimed box-centre chief (direction cdir) at M3 (element 4):
    position (3, m, global) and direction (3, unit, LEAVING M3).  The deck carries a far axial FP."""
    m = session.engine()
    Xf = dict(X)
    Xf["fpa"] = far_fpa_(X, fo)
    txt = deck_text(deck_fill_(Xf, P))
    with tempfile.TemporaryDirectory() as td:
        tmp = os.path.join(td, "closure.in")
        emit_src_(txt, tmp, seed_pos_(X, cdir), cdir)
        with session.quiet():
            n = m.load(tmp)
            if not has_rx_(m, n):
                raise DesignError("oi_close:load", "closure deck failed to load")
            m.stop(2, np.array([0.0, 0.0]))
            _rms, nrays, _npts = m.trace_rays(4)          # M3 is element 4 in the template train
            pos, d, _opl, _ok, _ps = m.getRayInfo(int(nrays))
    pc = np.asarray(pos, float)[:, 0].copy()
    dc = np.asarray(d, float)[:, 0].copy()
    return pc, dc


def stop_semi_(X, P):
    """stop_semi_ (oi_close.m lines 251 to 266): traced beam semi-diameter at the stop plane for the box centre
    (m): the largest distance of a traced ray's (x, y) at element 2 from the mean (x, y) of the rays that traced and
    passed, the chief ray (ray 1) left out.  NaN when no prescription is loaded; None (MATLAB's [])
    when no ray but the chief is left."""
    m = session.engine()
    txt = deck_text(deck_fill_(X, P))
    cdir = tancomp_(0, P["offset_deg"])
    with tempfile.TemporaryDirectory() as td:
        tmp = os.path.join(td, "closure.in")
        emit_src_(txt, tmp, seed_pos_(X, cdir), cdir)
        with session.quiet():
            n = m.load(tmp)
            if not has_rx_(m, n):
                return float("nan")
            m.stop(2, np.array([0.0, 0.0]))
            _rms, nrays, _npts = m.trace_rays(2)
            pos, _d, _opl, ok_trace, ok_pass = m.getRayInfo(int(nrays))
    ok = np.asarray(ok_trace, bool).ravel() & np.asarray(ok_pass, bool).ravel()
    ok[0] = False
    Q = np.asarray(pos, float)[0:2, ok]
    if Q.shape[1] == 0:                # MATLAB: max of an empty vecnorm is [] and the closure goes on
        return None
    Qc = Q - (msum_dim(Q, 2) / Q.shape[1]).reshape(-1, 1)         # Q - mean(Q, 2)
    return float(np.max([normv(c) for c in Qc.T]))      # max(vecnorm(., 2, 1)), 2-vectors


def delete_(p):
    """delete_ (oi_close.m line 314): delete the file p if it exists.  The functions above use a temporary folder
    that is removed on leaving the `with` block (MATLAB's onCleanup), so nothing in this package calls it."""
    if os.path.exists(p):
        os.remove(p)


def has_rx_(m, n=None):
    """macos.has_rx: True iff a prescription is loaded (the engine's element count is above 0).  n = the count
    that load returned, when the caller has it."""
    try:
        return (m.num_elt() if n is None else n) > 0
    except Exception:
        return False


def deck_fill_(X, P):
    """deck_fill_ (oi_close.m lines 268 to 272): a copy of X with the deck's aperture (m), wavelength (m), sampling
    and name taken from P."""
    D = dict(X)
    D["EPD_m"] = P["EPD_m"]
    D["WL_m"] = P["lambda_m"]
    D["sampling"] = P["sampling"]
    D["name"] = P["name"]
    return D


def seed_pos_(X, cdir):
    """seed_pos_ (oi_close.m lines 274 to 281): launch point (3, m, global) of the chief of direction cdir: the point
    on the line through the stop centre, mirrored in z, at M1's z, then a stand-off back along cdir."""
    z_stop = X["z_m1"] + X["spacings"][0]
    sC = X.get("stopC")
    if not _nonempty(sC):
        sC = np.array([0.0, 0.0, z_stop])
    sC = np.asarray(sC, float).ravel()
    cdR = np.array([cdir[0], cdir[1], -cdir[2]])
    tq = (X["z_m1"] - sC[2]) / cdir[2]
    q = sC - tq * cdR
    p = q - (standoff_(X) / cdir[2]) * cdir
    return p


def standoff_(S):
    """standoff_ (oi_close.m lines 283 to 291): oi_standoff off the aperture the struct carries; the legacy 0.75 m
    when it carries none."""
    if _nonempty(S.get("EPD_m")):
        return oi_standoff(S["EPD_m"])
    return 0.75


def emit_src_(txt0, tmp, p0, cdir):
    """emit_src_ (oi_close.m lines 293 to 298): write the deck text txt0 to the file tmp with its ChfRayDir= and
    ChfRayPos= lines replaced by direction cdir (unit) and position p0 (m)."""
    v3 = lambda v: "%.16E  %.16E  %.16E" % (v[0], v[1], v[2])
    s = re.sub(r"(?m)^(\s*ChfRayDir=\s*)[^\n]*", lambda mo: mo.group(1) + v3(cdir), txt0)
    s = re.sub(r"(?m)^(\s*ChfRayPos=\s*)[^\n]*", lambda mo: mo.group(1) + v3(p0), s)
    write(tmp, s)


def tancomp_(xan_deg, yan_deg):
    """tancomp_ (oi_close.m lines 300 to 303): unit direction (3,) of the field angles (deg): [tand(x), tand(y), 1]
    normalized."""
    d = np.array([tand(xan_deg), tand(yan_deg), 1.0])
    return d / norm3(d)


def fex_cross_(p1, d1, p2, d2):
    """fex_cross_ (oi_close.m lines 305 to 312): the point (3, m) midway between the closest points of two lines
    (position p, direction d); p1 when the lines are parallel to 1e-14."""
    d1 = d1 / norm3(d1)
    d2 = d2 / norm3(d2)
    w0 = p1 - p2
    b = dot3(d1, d2)
    den = sin2_(d1, d2)
    if abs(den) < 1e-14:
        return p1
    s1 = (b * dot3(d2, w0) - dot3(d1, w0)) / den
    s2 = (dot3(d2, w0) - b * dot3(d1, w0)) / den
    return 0.5 * ((p1 + d1 * s1) + (p2 + d2 * s2))
