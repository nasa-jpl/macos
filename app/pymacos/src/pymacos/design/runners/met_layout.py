"""Metrology stage, the part that needs no engine: edge-sensor model, truss geometry and text, analytic gauge
Jacobian, and the estimator algebra.  Everything here is numpy; `met.py` adds the engine calls and the runner.

Each function names the MATLAB file and lines it ports (paths from the repository root).

Ported here:
  read_hx / edge_sensors      app/mmacos/src/+macos/+design/edge_sensors.m (the Hx.m sidecar is an assignment script; it is read by a
                              small parser, not evaluated)
  seg_boundary                app/mmacos/src/+macos/+design/seg_boundary.m, SOURCE "rxpoly" only (the polygon the prescription
                              declares, grown outward by `off`).  The tiling reconstructions ("hex", "pie") and the
                              PolyObsVec subtraction are NOT ported: they raise NotImplementedError.
  add_met                     app/mmacos/src/+macos/+design/add_met.m (the text spliced into the .in)
  dldx_analytic               app/mmacos/src/+macos/+design/dldx_analytic.m
  post, wem_pair, ...         the local functions and the [3] block of app/mmacos/design/runners/run_met.m

Not ported: the layout SEARCH (app/mmacos/src/+macos/+design/met_layout_opt.m), the benchmark layouts it returns, the figures."""
import math
import re
import warnings

import numpy as np


# ======================================================================================================== Hx sidecar
_ASSIGN = re.compile(r"(\w+)\s*\(([^)]*)\)\s*=\s*(\[[^\]]*\]|[^;\s]+)\s*;")
_SCALAR = re.compile(r"^\s*(\w+)\s*=\s*([^;]+);")


def _num(s):
    return float(s.replace("D", "E").replace("d", "e"))


def _idx(spec, cur):
    """One MATLAB index ('7', '7:12', ':') -> (first, last) 1-based; ':' = the current extent."""
    spec = spec.strip()
    if spec == ":":
        return 1, max(cur, 1)
    if ":" in spec:
        a, b = spec.split(":")
        return int(a), int(b)
    return int(spec), int(spec)


def _assign(store, name, specs, vals):
    """MATLAB indexed assignment into a growing zero-filled 2-D array: name(r0:r1, c0:c1) = vals."""
    a = store.get(name)
    if a is None:
        a = np.zeros((0, 0))
    r0, r1 = _idx(specs[0], a.shape[0])
    c0, c1 = (_idx(specs[1], a.shape[1]) if len(specs) > 1 else (1, 1))
    nr, nc = max(a.shape[0], r1), max(a.shape[1], c1)
    if (nr, nc) != a.shape:
        b = np.zeros((nr, nc))
        b[:a.shape[0], :a.shape[1]] = a
        a = b
    blk = np.asarray(vals, float).reshape(-1)
    shape = (r1 - r0 + 1, c1 - c0 + 1)
    a[r0 - 1:r1, c0 - 1:c1] = blk.reshape(shape) if blk.size == shape[0] * shape[1] else blk[0]   # scalar broadcast
    store[name] = a


def read_hx(path):
    """Evaluate the Hx.m assignment script (app/mmacos/src/+macos/+design/edge_sensors.m:96-104 `load_hx_`, `run(hx_path)` at line 100) without MATLAB.  Lines look like
    `Hx(i,a:b)=[v v ...];`, `MeasToSeg(1:2,k)=[a;b];`, `MeasAxis(k)= 1; MeasLoc(k)= 1;`, `SensorPos(1:3,k)=[x y z];`,
    `nMeas= 72;`.  Returns a dict Hx, nMeas, nState, MeasToSeg (2 x n), MeasAxis, MeasLoc, SensorPos (3 x n)."""
    store, scal = {}, {}
    with open(path) as fh:
        for line in fh:
            line = line.split("%")[0]
            hit = False
            for m in _ASSIGN.finditer(line):
                hit = True
                specs = m.group(2).split(",")
                body = m.group(3).strip()
                if body.startswith("["):
                    vals = [_num(v) for v in re.split(r"[\s;,]+", body[1:-1].strip()) if v]
                else:
                    vals = [_num(body)]
                _assign(store, m.group(1), specs, vals)
            if not hit:
                m = _SCALAR.match(line)
                if m:
                    scal[m.group(1)] = _num(m.group(2))
    out = dict(Hx=store.get("Hx", np.zeros((0, 0))), nMeas=scal.get("nMeas", float("nan")),
               nState=scal.get("nState", float("nan")),
               MeasToSeg=store.get("MeasToSeg", np.zeros((2, 0))),
               MeasAxis=store["MeasAxis"].ravel() if "MeasAxis" in store else np.zeros(0),
               MeasLoc=store["MeasLoc"].ravel() if "MeasLoc" in store else np.zeros(0),
               SensorPos=store.get("SensorPos", np.zeros((3, 0))))
    # a 1-D name(k) assignment lands in column 1 of a k-row array: keep MATLAB's 'row k' meaning
    return out


def edge_sensors(hx_path):
    """Port of app/mmacos/src/+macos/+design/edge_sensors.m (the whole function, lines 43-104).  Returns a dict with the MATLAB field
    names: dedx (nmeas x nstate), nmeas, nstate, dof, nseg, meas_to_seg (2 x nmeas), axis, loc (1 x nmeas),
    sensor_pos (3 x nmeas, NaN where not given), has_anchor, dof_names.
    Rows are DIFFERENTIAL edge readings (relative motion of the two adjacent segments at the sensor point); per
    segment s the columns (s-1)*dof+(1..dof) are [rot.xhat rot.yhat rot.zhat trans.xhat trans.yhat trans.zhat] in
    that segment's face triad (app/mmacos/src/+macos/+design/edge_sensors.m:24-27).  Readings in BaseUnits per rad / per BaseUnit.
    hx_path: the Hx.m sidecar."""
    import os
    if not os.path.isfile(hx_path):
        raise FileNotFoundError(f"Hx file not found: {hx_path}")
    s = read_hx(hx_path)
    if s["Hx"].size == 0 or math.isnan(s["nMeas"]) or math.isnan(s["nState"]):
        raise ValueError(f"{hx_path} did not define Hx/nMeas/nState")
    nm, ns = int(s["nMeas"]), int(s["nState"])
    dedx = np.zeros((nm, ns))
    h = s["Hx"]
    dedx[:h.shape[0], :h.shape[1]] = h
    m2s = np.zeros((2, nm))
    mt = s["MeasToSeg"]
    m2s[:, :mt.shape[1]] = mt[:2, :]
    axis_ = np.zeros(nm)
    loc_ = np.zeros(nm)
    spos = np.full((3, nm), np.nan)
    if s["MeasAxis"].size:
        axis_[:s["MeasAxis"].size] = s["MeasAxis"]
        loc_[:s["MeasLoc"].size] = s["MeasLoc"]
    if s["SensorPos"].size:
        spos[:, :s["SensorPos"].shape[1]] = s["SensorPos"]
    has_anchor = bool(m2s[0, 0] == m2s[1, 0] and m2s[0, 0] > 0 and np.all(axis_ == 0))
    nseg = int(m2s.max())
    if nseg <= 0 or ns % nseg != 0:
        raise ValueError(f"nState={ns} not divisible by the {nseg} segments MeasToSeg references")
    dof = ns // nseg
    if dof == 6:
        names = ["rot_x", "rot_y", "rot_z", "trans_x", "trans_y", "trans_z"]
    elif dof == 3:
        names = ["rot_x", "rot_y", "trans_z"]
    else:
        raise ValueError(f"unexpected DOF/segment: {dof}")
    return dict(dedx=dedx, nmeas=nm, nstate=ns, dof=dof, nseg=nseg, meas_to_seg=m2s, axis=axis_, loc=loc_,
                sensor_pos=spos, has_anchor=has_anchor, dof_names=names)


# ================================================================================================ boundary + launchers
def _read_poly(lines, tl, b0, b1, key):
    """app/mmacos/src/+macos/+design/seg_boundary.m readpoly_ (lines 188-200): the 3 x nv vertices of `key=` in block [b0, b1], or None."""
    ip = None
    for k in range(b0, b1 + 1):
        if tl[k].startswith(key):
            ip = k
            break
    if ip is None:
        return None
    m = re.match(r"\s*(\d+)", re.sub(r".*=", "", lines[ip]))
    if not m:
        return None
    nv = int(m.group(1))
    if nv < 3 or ip + nv >= len(lines):
        return None
    P = np.zeros((3, nv))
    for q in range(nv):
        r = lines[ip + 1 + q].split()
        if len(r) < 3:
            return None
        P[:, q] = [_num(x) for x in r[:3]]
    return P


def _block_starts(tl):
    return [i for i, t in enumerate(tl) if t.startswith("iElt=")]


def rx_polys(seg):
    """app/mmacos/src/+macos/+design/seg_boundary.m rxpolys_ (lines 168-186): per-segment (PolyApVec, PolyObsVec) vertex arrays from seg['in'];
    None unless EVERY segment block carries a 3-D PolyApVec."""
    with open(seg["in"]) as fh:
        lines = fh.read().split("\n")
    tl = [x.strip() for x in lines]
    starts = _block_starts(tl)
    if not starts or max(seg["seg_elts"]) > len(starts):
        return None
    out = []
    for k in seg["seg_elts"]:
        b0 = starts[k - 1]
        b1 = (starts[k] - 1) if k < len(starts) else len(lines) - 1
        ap = _read_poly(lines, tl, b0, b1, "PolyApVec=")
        if ap is None:
            return None
        out.append(dict(ap=ap, ob=_read_poly(lines, tl, b0, b1, "PolyObsVec=")))
    return out


_EXACT_LOWEST = True


def offset_polygon(P, off, arc_step_deg=2.0):
    """Grow the simple polygon P (2 x n, either orientation, not closed) outward by `off` with ROUND joins at convex
    corners (a circular arc of radius off about the vertex, one point per `arc_step_deg` or less) and a mitre where
    the corner is reflex (valid while `off` is small against the polygon's features).  Returns a 2 x m polygon, CLOCKWISE
    (MATLAB polyshape orders solid boundaries clockwise: seen on the committed truss, `test_runners_met.py`).
    Stands in for polyshape + polybuffer (app/mmacos/src/+macos/+design/seg_boundary.m:70-75, default JointType 'round'); the arc discretisation is
    not MATLAB's, so the perimeter differs by a few parts in 1e6."""
    P = np.asarray(P, float)
    n = P.shape[1]
    area2 = np.sum(P[0] * np.roll(P[1], -1) - np.roll(P[0], -1) * P[1])
    Q = P if area2 > 0 else P[:, ::-1]                     # counterclockwise
    if off == 0:
        return _start_lowest(Q[:, ::-1])
    e = np.roll(Q, -1, axis=1) - Q
    ln = np.hypot(e[0], e[1])
    keep = ln > 1e-12 * max(ln.max(), 1.0)                 # drop repeated vertices
    Q, e, ln = Q[:, keep], e[:, keep], ln[keep]
    n = Q.shape[1]
    nrm = np.vstack([e[1] / ln, -e[0] / ln])               # outward normals of a CCW polygon
    out = []
    for i in range(n):
        a = nrm[:, i - 1]
        b = nrm[:, i]
        cr = a[0] * b[1] - a[1] * b[0]
        dt = a[0] * b[0] + a[1] * b[1]
        if cr > 1e-14 or (abs(cr) <= 1e-14 and dt < 0):    # convex corner: arc a -> b
            turn = math.atan2(cr, dt)
            if turn < 0:
                turn += 2 * math.pi
            k = max(1, int(math.ceil(math.degrees(turn) / arc_step_deg)))
            th0 = math.atan2(a[1], a[0])
            ths = [th0 + turn * q / k for q in range(k + 1)]
            dn = math.fmod(-math.pi / 2 - th0, 2 * math.pi)      # the arc's lowest point (normal = -v), if spanned
            dn = dn + 2 * math.pi if dn < 0 else dn
            if _EXACT_LOWEST and 1e-9 < dn < turn - 1e-9:
                ths.append(th0 + dn)
                ths.sort()
            for th in ths:
                out.append(Q[:, i] + off * np.array([math.cos(th), math.sin(th)]))
        else:                                              # reflex (or straight): mitre
            out.append(Q[:, i] + off * (a + b) / (1.0 + dt))
    out = np.array(out).T[:, ::-1]                         # clockwise
    return _start_lowest(out)


def _start_lowest(Q):
    """Start the closed polygon at its lowest point (smallest second coordinate; ties: smallest first).  This is the
    start vertex MATLAB's boundary(polybuffer(...)) gave on all seven segments of the committed e2e_pie_met.in: the
    point at -90 degrees on the arc of the lowest corner (inferred from the committed launchers, not from MATLAB
    documentation: `test_runners_met.py` holds the residual)."""
    tol = 1e-12 * max(1.0, float(np.abs(Q).max()))
    lo = Q[1].min()
    cand = np.nonzero(Q[1] <= lo + tol)[0]
    j = int(cand[np.argmin(Q[0, cand])])
    return np.roll(Q, -j, axis=1)


def arcsample(poly, npts, phase):
    """app/mmacos/src/+macos/+design/seg_boundary.m arcsample_ (lines 203-215): `npts` points equally spaced by arc length along the closed
    polyline `poly` (3 x m, first point repeated at the end), starting at fraction `phase` of the perimeter."""
    poly = np.asarray(poly, float)
    d = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(poly, axis=1), axis=0))])
    L = d[-1]
    t = np.mod(phase * L + np.arange(npts) * L / npts, L)
    P = np.zeros((3, npts))
    for q in range(npts):
        j = int(np.nonzero(d <= t[q])[0][-1])              # last index with d <= t   (MATLAB find(...,'last'))
        j = min(j, poly.shape[1] - 2)
        f = (t[q] - d[j]) / max(d[j + 1] - d[j], np.finfo(float).eps)
        P[:, q] = poly[:, j] + f * (poly[:, j + 1] - poly[:, j])
    return P


def seg_boundary(seg, off=0.0, source="auto", arc_step_deg=2.0):
    """Port of app/mmacos/src/+macos/+design/seg_boundary.m for the 'rxpoly' source (lines 56-95): each segment's boundary is its
    declared PolyApVec polygon, projected into the tiling plane (u = center segment x-hat, normal = its z-hat,
    v = n x u, origin = mean of the segment pivots), grown outward by `off`, and mapped back into that plane.
    Returns dict poly (list of 3 x m closed arrays, global), u, v, n, c0, kind, and sample(s, npts, phase)
    (s is 0-based here; MATLAB's is 1-based).  seg: as `add_met`'s.
    NOT ported: source 'tiling' (hex / pie reconstruction, app/mmacos/src/+macos/+design/seg_boundary.m:97-165) and a PolyObsVec obscuration
    (subtract, lines 71-74): both raise NotImplementedError.
    arc_step_deg: the discretisation of the round joins (2 degrees = the default every earlier check was made with; the
    layout search uses 0.5, which puts its launcher points within 4.3e-8 m of MATLAB's on the record's deck; at 2 the
    as-built launchers are within 2.1e-7 m on five segments and 7.2e-5 m on two)."""
    fr = seg["frames"]
    n = len(fr)
    u = np.asarray(fr[0]["xhat"], float)
    vN = np.asarray(fr[0]["zhat"], float)
    v = np.cross(vN, u)
    c0 = np.mean(np.array([f["rpt"] for f in fr]), axis=0)
    V = rx_polys(seg) if (source != "tiling" and seg.get("in")) else None
    if source == "rxpoly" and V is None:
        raise ValueError(f"source='rxpoly' but not every segment block of {seg.get('in')} carries a PolyApVec")
    if V is None:
        raise NotImplementedError("seg_boundary: the hex/pie tiling reconstruction is not ported; the prescription "
                                  "must declare PolyApVec for every segment")
    basis = np.vstack([u, v])
    poly = []
    for s in range(n):
        if V[s]["ob"] is not None:
            raise NotImplementedError("seg_boundary: PolyObsVec subtraction is not ported")
        P2 = basis @ (V[s]["ap"] - c0[:, None])
        Q = offset_polygon(P2, off, arc_step_deg)
        if np.any(np.abs(Q[:, 0] - Q[:, -1]) > 1e-9):
            Q = np.hstack([Q, Q[:, :1]])
        poly.append(c0[:, None] + np.outer(u, Q[0]) + np.outer(v, Q[1]))
    B = dict(poly=poly, u=u, v=v, n=vN, c0=c0, kind="rxpoly")
    B["sample"] = lambda s, npts, phase: arcsample(B["poly"][s], npts, phase)
    return B


# ======================================================================================================== add_met
def _vec3(lines, tl, starts, k, key):
    """app/mmacos/src/+macos/+design/add_met.m vec3_ (lines 59-66): the 3 numbers after `key=` in element block k (1-based)."""
    b1 = (starts[k] - 1) if k < len(starts) else len(lines) - 1
    for i in range(starts[k - 1], b1 + 1):
        if tl[i].startswith(key + "="):
            m = re.search(key + r"=\s*(\S+)\s+(\S+)\s+(\S+)", tl[i])
            return np.array([_num(x) for x in m.groups()])
    raise ValueError(f"element {k} has no {key}=")


def _eltrad(lines, tl, starts, k):
    """app/mmacos/src/+macos/+design/add_met.m eltrad_ (lines 67-86): circular ApVec radius if present, else lMon, else NaN."""
    b1 = (starts[k] - 1) if k < len(starts) else len(lines) - 1
    b = tl[starts[k - 1]:b1 + 1]
    r = float("nan")
    for t in b:
        if t.startswith("ApVec="):
            m = re.match(r"ApVec=\s*(\S+)", t)
            r = _num(m.group(1))
            break
    if not math.isfinite(r):
        for t in b:
            if t.startswith("lMon="):
                m = re.match(r"lMon=\s*(\S+)", t)
                r = _num(m.group(1))
                break
    return r


def _pts_rows(P):
    return ["  %.15E  %.15E  %.15E" % tuple(P[:, q]) for q in range(P.shape[1])]


def _met_block(L, hub, nf, pr):
    flg = []
    for q in range(6):
        row = [0] * nf
        row[int(pr[q]) - 1] = 1
        flg.append("  " + "  ".join(str(x) for x in row))
    return ["          nMetPos=  6"] + _pts_rows(L) + ["          tMetElt=  %d  %d" % (hub, nf)] + flg


def add_met(in_path, seg, hub, r_fid, nf=3, extra_sources=(), r_extra=None, r_launch_frac=None, edge_off=5.0,
            launch_clock=math.pi / 6, extra_clock=None, extra_pair_map=None, fid_clock=0.0, launch_pts=None,
            pair_map=None, out_in=None):
    """Port of app/mmacos/src/+macos/+design/add_met.m (all of it, lines 54-225): append the engine's metrology keywords
    (nMetPos / tMetElt / metBeamFlg) to a segmented prescription.  6 launchers on each segment (equal arc-length
    points on the segment's boundary grown by edge_off, phased by launch_clock) beamed to nf fiducials on the hub
    element; 6 launchers ringed about each extra_sources element beamed to the same fiducials.  One gauge per
    launcher.  The text is spliced after each element's EltName line.
    seg: dict nseg, seg_elts (1-based element numbers), frames (rpt, xhat, yhat, zhat, lmon), in.  Element indices
    are 1-based as in MATLAB.  r_launch_frac (legacy interior ring, fraction of lMon) is ported; the default is the
    boundary route, which here needs PolyApVec in every segment (see seg_boundary).
    Returns dict in, n_beams, src_pts, tgt_pts (3 x n_beams, global, BaseUnits, engine buffer order), hub_pv, hub_ps,
    hub_rad.
    in_path: the segmented prescription; out_in: the deck written; r_fid: the fiducial ring's radius; fid_clock: its
    clocking (rad); r_extra: the extra rings' radius (None: each element's own radius plus edge_off); launch_pts: the
    launchers per segment (a list of 3 x 6, None: placed on the boundary); pair_map: the fiducial each launcher
    beams to, per segment (nseg x 6, 1-based); extra_clock, extra_pair_map: the clocking and the map of the extra ring."""
    if nf not in (3, 4, 5, 6):
        raise ValueError("nf must be 3, 4, 5 or 6")
    with open(in_path) as fh:
        lines = fh.read().split("\n")
    if lines and lines[-1] == "":
        lines = lines[:-1]                                  # MATLAB readlines gives no empty last element
    tl = [x.strip() for x in lines]
    starts = _block_starts(tl)
    pv = _vec3(lines, tl, starts, hub, "VptElt")
    ps = _vec3(lines, tl, starts, hub, "psiElt")
    ps = ps / np.linalg.norm(ps)
    hub_rad = _eltrad(lines, tl, starts, hub)
    if math.isfinite(hub_rad) and r_fid > hub_rad:
        warnings.warn(f"fiducial ring r_fid={r_fid:g} exceeds the hub element's semi-diameter {hub_rad:g} -- no "
                      f"structure to mount on")
    imin = int(np.argmin(np.abs(ps)))
    e = np.zeros(3)
    e[imin] = 1.0
    xh = np.cross(ps, e)
    xh /= np.linalg.norm(xh)
    yh = np.cross(ps, xh)
    th = fid_clock + 2 * math.pi * np.arange(nf) / nf
    fid = pv[:, None] + r_fid * (np.outer(xh, np.cos(th)) + np.outer(yh, np.sin(th)))      # 3 x nf

    nseg = seg["nseg"]
    if pair_map is not None and np.size(pair_map):
        pm = np.asarray(pair_map, int)
        if pm.ndim == 1 or 1 in pm.shape:
            pm = np.tile(pm.reshape(1, -1), (nseg, 1))
        if pm.shape != (nseg, 6) or np.any(pm < 1) or np.any(pm > nf):
            raise ValueError("pair_map must be 1x6 (shared) or nseg x 6 (per-segment rotational assignment) "
                             "fiducial indices in 1..nf")
    elif nf == 3:
        pm = np.tile(np.array([1, 2, 2, 3, 3, 1]), (nseg, 1))
    else:
        pm = np.tile((np.arange(6) % nf) + 1, (nseg, 1))
    pair = pm[0]

    src_pts = np.zeros((3, 0))
    tgt_pts = np.zeros((3, 0))
    ins = {}
    tl6 = launch_clock + 2 * math.pi * np.arange(6) / 6
    use_edge = r_launch_frac is None
    Boff = None
    if use_edge and not launch_pts:
        Boff = seg_boundary(seg, edge_off)                  # raises NotImplementedError when not 'rxpoly'
    frac = 0.7 if r_launch_frac is None else r_launch_frac
    for s in range(nseg):
        k = seg["seg_elts"][s]
        f = seg["frames"][s]
        if launch_pts:
            L = np.asarray(launch_pts[s], float)
        elif Boff is not None:
            L = Boff["sample"](s, 6, launch_clock / (2 * math.pi))
        else:
            r = frac * f["lmon"]
            L = np.asarray(f["rpt"])[:, None] + r * (np.outer(f["xhat"], np.cos(tl6)) + np.outer(f["yhat"], np.sin(tl6)))
        ins[k] = _met_block(L, hub, nf, pm[s])
        src_pts = np.hstack([src_pts, L])
        tgt_pts = np.hstack([tgt_pts, fid[:, pm[s] - 1]])
    xclk = launch_clock if extra_clock is None else extra_clock
    xpair = pair if (extra_pair_map is None or not np.size(extra_pair_map)) else np.asarray(extra_pair_map, int)
    if np.size(xpair) != 6 or np.any(np.asarray(xpair) < 1) or np.any(np.asarray(xpair) > nf):
        raise ValueError("extra_pair_map must be 1x6 fiducial indices in 1..nf")
    xpair = np.asarray(xpair, int).ravel()
    tx6 = xclk + 2 * math.pi * np.arange(6) / 6
    for k in extra_sources:
        pvk = _vec3(lines, tl, starts, k, "VptElt")
        psk = _vec3(lines, tl, starts, k, "psiElt")
        psk = psk / np.linalg.norm(psk)
        e = np.zeros(3)
        e[int(np.argmin(np.abs(psk)))] = 1.0
        xk = np.cross(psk, e)
        xk /= np.linalg.norm(xk)
        yk = np.cross(psk, xk)
        rk = r_extra
        if rk is None or (np.size(rk) == 0):
            rk = _eltrad(lines, tl, starts, k) + edge_off
            if not math.isfinite(rk):
                raise ValueError(f"element {k} has no ApVec/lMon to size its launcher ring -- pass r_extra")
        L = pvk[:, None] + rk * (np.outer(xk, np.cos(tx6)) + np.outer(yk, np.sin(tx6)))
        ins[k] = _met_block(L, hub, nf, xpair)
        src_pts = np.hstack([src_pts, L])
        tgt_pts = np.hstack([tgt_pts, fid[:, xpair - 1]])
    ins[hub] = ["          nMetPos=  %d" % nf] + _pts_rows(fid)          # hub target points: no tMetElt

    for k in range(len(starts), 0, -1):                     # bottom-up so line indices stay valid
        if k not in ins:
            continue
        b0 = starts[k - 1]
        b1 = (starts[k] - 1) if k < len(starts) else len(lines) - 1
        ie = None
        for i in range(b0, b1 + 1):
            if tl[i].startswith("EltName="):
                ie = i
                break
        if ie is None:
            raise ValueError(f"element {k} has no EltName= line")
        lines = lines[:ie + 1] + ins[k] + lines[ie + 1:]
        tl = [x.strip() for x in lines]
    if not out_in:
        import os
        d, b = os.path.split(in_path)
        stem, ext = os.path.splitext(b)
        out_in = os.path.join(d, stem + "_met" + ext)
    with open(out_in, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return dict(**{"in": str(out_in)}, n_beams=src_pts.shape[1], src_pts=src_pts, tgt_pts=tgt_pts, hub_pv=pv,
                hub_ps=ps, hub_rad=hub_rad)


# ===================================================================================================== dldx_analytic
def dldx_analytic(bodies, src_pts, tgt_pts, src_body, tgt_body, unit_to_m=1e-3):
    """Port of app/mmacos/src/+macos/+design/dldx_analytic.m (lines 40-60).  Closed-form Jacobian of straight-line gauge lengths
    l = |s - t| to the rigid DOFs of the bodies that carry the endpoints.

        dl = u.(ds - dt),  u = (s - t)/|s - t|;  a body point p moves by T*del + (T*th) x (p - rpt)
        trans columns   sgn * u' T                       (per metre)
        rot columns     sgn * u . (T(:,d) x arm),  arm = (p - rpt)*unit_to_m     (per rad)

    bodies: list of dict(rpt (3,), T (3x3, columns = the body's local axes)); src_body / tgt_body: 1-based body index
    per beam (0 = ground).  Columns per body: [rot_x rot_y rot_z trans_x trans_y trans_z].  src_pts, tgt_pts: the
    beams' end points (3 x n, BaseUnits).  Returns the Jacobian (n beams x 6 bodies).
    (MATLAB's default unit_to_m is 1e-3, the mm heritage; the e2e decks pass the deck's metres-per-BaseUnit.)"""
    src_pts = np.asarray(src_pts, float)
    tgt_pts = np.asarray(tgt_pts, float)
    nb = src_pts.shape[1]
    out = np.zeros((nb, 6 * len(bodies)))
    for q in range(nb):
        d = src_pts[:, q] - tgt_pts[:, q]
        u = d / np.linalg.norm(d)
        out[q] += _row(bodies, int(src_body[q]), src_pts[:, q], u, +1, unit_to_m)
        out[q] += _row(bodies, int(tgt_body[q]), tgt_pts[:, q], u, -1, unit_to_m)
    return out


def _row(bodies, b, p, u, sgn, unit_to_m):
    r = np.zeros(6 * len(bodies))
    if b == 0:
        return r
    T = np.asarray(bodies[b - 1]["T"], float)
    arm = (p - np.asarray(bodies[b - 1]["rpt"], float)) * unit_to_m
    c = (b - 1) * 6
    for d in range(3):
        r[c + d] = sgn * np.dot(u, np.cross(T[:, d], arm))
    r[c + 3:c + 6] = sgn * (u @ T)
    return r


# ===================================================================================================== estimator algebra
def prior_cov(nb, sig_rot, sig_trans):
    """app/mmacos/design/runners/run_met.m:285: X = diag(repmat([sig_rot^2*ones(1,3), sig_trans^2*ones(1,3)], 1, nb))."""
    sig_rot2 = sig_rot * sig_rot
    sig_trans2 = sig_trans * sig_trans
    return np.diag(np.tile(np.r_[np.full(3, sig_rot2), np.full(3, sig_trans2)], nb))


def post(X, H, R):
    """app/mmacos/design/runners/run_met.m:310 / :690: posterior covariance  P = X - X H' (H X H' + R)^-1 H X  (the Gram-side object; the
    wavefront-side product is always trace(P*G) with G = D'D, never D*P*D')."""
    return X - X @ H.T @ np.linalg.solve(H @ X @ H.T + R, H @ X)


def gain(X, H, R):
    """app/mmacos/design/runners/run_met.m:392: K = (X H') / (H X H' + R)."""
    return np.linalg.solve((H @ X @ H.T + R).T, (X @ H.T).T).T


def wem_pair(X, H, R, G, nw, sig_ref):
    """app/mmacos/design/runners/run_met.m:686-695 (wem_pair_): two-point WEM / floor decomposition on a wavefront Gram G (nw rows):
    r^2 = flr^2 + (wem*sig_ref)^2 from the posterior at R and at R/100 (all noises scaled together);
        r   = sqrt(trace(post(R) G)/nw);  r10 = sqrt(trace(post(R/100) G)/nw)
        wem = sqrt(max(0, (r^2 - r10^2)*100/99)) / sig_ref;  flr = sqrt(max(0, (100 r10^2 - r^2)/99)).
    Returns (wem, flr, r)."""
    r = math.sqrt(max(np.trace(post(X, H, R) @ G), 0.0) / nw)
    r10 = math.sqrt(max(np.trace(post(X, H, R / 100.0) @ G), 0.0) / nw)
    rr = r * r
    rr10 = r10 * r10
    wem = math.sqrt(max(0.0, (rr - rr10) * 100.0 / 99.0)) / sig_ref
    flr = math.sqrt(max(0.0, (100.0 * rr10 - rr) / 99.0))
    return wem, flr, r


def piston_removed(D, groups):
    """macos.piston(M, 'remove', GROUPS) for a plain matrix (app/mmacos/src/+macos/piston.m:76-84 remove_rows_): each column loses its mean
    over the finite rows of each group."""
    D = np.array(D, float, copy=True)
    ok = np.all(np.isfinite(D), axis=1)
    for k in np.unique(groups):
        r = (groups == k)
        sel = r & ok
        if sel.any():
            D[r] -= D[sel].mean(axis=0)
    return D


def detilt_gram(D, row_field, ri, ci, w2_count=None, tilt_split=None, info=None):
    """app/mmacos/design/runners/run_met.m:747-806 (detilt_gram_): split the Gram of the sensed columns D (rows stacked over fields) into the
    NON-TILT part Gdt (per field, the columns' projection on [1, ri-mean, ci-mean] taken OUT) and the TILT part Gt (the
    projection ONTO it), summed over fields; nwdt = rows used.  Rows with any non-finite entry are dropped (per field,
    as MATLAB's `ok`).  ri, ci: each row's pupil grid indices (any common offset per field; only differences matter).
    w2_count: per field, the number of pupil coordinates MATLAB's `per_field_indx` returns for the harvest: the nonzero
    pixels of the field's valid-ray mask (per_field_mask_2d), else of its nominal map (per_field_w_nom_2d); None for a
    Python harvest.  MATLAB (app/mmacos/design/runners/run_met.m:774-792) compares, per field, `numel(pix.i)` with the
    rows of the field's Jacobian block, `size(Bf, 1)`; when they differ it FALLS BACK to piston-only removal
    (T = ones) and reports 'piston-only' (`counts = [numel(ri), size(Bf, 1)]`), so the tilt part is zero; otherwise
    `T = [1, ri - mean(ri), ci - mean(ci)]` ('pupil').  The automatic choice (tilt_split None) applies that same
    condition to w2_count and the rows.  None (no counts) uses the row indices.
    tilt_split: "projection" = the true removal of piston + tip + tilt (default for a Python harvest, w2_count None);
    "matlab_fallback" = piston-only removal in every field (what app/mmacos/design/runners/run_met.m:787-792 does when the coordinate count
    differs from the field's rows; the tilt part is then zero and the "non-tilt" Gram is the full one);
    None = automatic: per field, fallback exactly when w2_count is given and differs from that field's row count.
    info (dict, filled): tilt_split_ran ('projection'|'matlab_fallback'|'mixed'), w2_count, rows (per field), why.
    Returns (Gdt, Gt, nwdt).  G_full = Gdt + Gt by orthogonality."""
    nz = D.shape[1]
    Gdt = np.zeros((nz, nz))
    Gt = np.zeros((nz, nz))
    nwdt = 0
    used, rows = [], []
    for f in np.unique(row_field):
        sel = row_field == f
        Bf = D[sel]
        if tilt_split == "matlab_fallback":
            fallback = True
        elif tilt_split == "projection":
            fallback = False
        elif tilt_split is None:
            fallback = w2_count is not None and int(w2_count[int(f)]) != Bf.shape[0]
        else:
            raise ValueError("tilt_split must be 'projection', 'matlab_fallback' or None")
        used.append(fallback)
        rows.append(int(Bf.shape[0]))
        ok = np.all(np.isfinite(Bf), axis=1)
        r = np.asarray(ri, float)[sel][ok]
        c = np.asarray(ci, float)[sel][ok]
        Bf = Bf[ok]
        T = np.ones((r.size, 1)) if fallback else np.column_stack([np.ones(r.size), r - r.mean(), c - c.mean()])
        Bp = T @ np.linalg.lstsq(T, Bf, rcond=None)[0]
        Bt = Bf - Bp
        Gdt += Bt.T @ Bt
        Gt += Bp.T @ Bp
        nwdt += Bt.shape[0]
    if info is not None:
        ran = "matlab_fallback" if all(used) else ("projection" if not any(used) else "mixed")
        info.update(tilt_split_ran=ran, w2_count=None if w2_count is None else [int(x) for x in w2_count], rows=rows,
                    why=("forced by the caller" if tilt_split in ("projection", "matlab_fallback") else
                         ("pupil coordinates %s differ from the field rows %s" % (list(w2_count), rows)
                          if any(used) else "automatic: counts agree or are unknown (Python harvest)")))
    return Gdt, Gt, nwdt
