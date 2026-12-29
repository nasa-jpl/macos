"""The grid-influence channel (dw/dgrid) of the Python runners.

Ports, from the library `app/mmacos` (read only):
  channel   app/mmacos/src/+macos/+channels/GridChannel.m (apply/restore/name, whole file) and app/mmacos/src/+macos/+channels/grid_channels.m:25-54 (the channel
            list: grid-bearing elements, restricted to those the per-segment basis covers, element-major and
            map-minor);  app/mmacos/src/+macos/find_grid_elts.m (an element with a grid size > 0)
  harvest   app/mmacos/src/+macos/dw_dgrid_multi.m -> app/mmacos/src/+macos/private/dw_multi_core.m:274-392 (the field loop) -> app/mmacos/src/+macos/dw_dgrid.m:94-135
            (channels, wf_func = trace(nElt-1) + opd, the central difference of app/mmacos/src/+macos/dwdz_for_current_source.m)
Python does NOT rewrite the field loop: as for dwdz, the package's driver `drivers.dw_dz_zernike_multi.main` runs it (the
same fields, the same stacking, the same finite difference) and this module only hands it the grid channels in place
of the MonZernike ones (see `sensitivities._grid_channels_in_dwdz_driver`).  Differences from MATLAB, all by
construction: the valid-ray mask of a block is the non-zero pixels of the nominal OPD (the driver's m2v), MATLAB's is
macos.opd_mask (equal on the e2e deck: the rows and pixel indices are checked against the record).

Orientation of a map.  MATLAB's `mmacos('elt_srf_grid_data_add', srf, M, Nx, Ny)` hands M(r, c) to the engine as the
Fortran array A(r, c).  The binding's `elt_grid_add(srf, G)` transposes: it hands G[r, c] over as A(c, r) (its doc:
grid_dz[y-axis, x-axis]).  The same engine grid therefore needs G = M.T; `GridChannel` does that (`orient="matlab"`).
`orient="binding"` (G = M) is the deliberate break of the tests.

The influence basis `sgb` (MATLAB's macos.segment_grid_basis output) is a dict {"seg": [ {"iElt": int, "B": N x N x K},
... ]}; `sgb_from_ref` reads the record's, `segment_grid_basis` (below) builds one."""
import numpy as np

from ..mlmath import power as _pw          # MATLAB's `x^n`: the exactly rounded whole power

DEFAULT_DELTA = 1e-6        # app/mmacos/src/+macos/dw_dgrid_multi.m:119 opts.delta default; the runner passes none (app/mmacos/design/runners/run_sensitivities.m:470-514)


class GridChannel:
    """app/mmacos/src/+macos/+channels/GridChannel.m: one influence map on one grid element.  apply(v) sets the ABSOLUTE amplitude v (the grid gets
    the increment v - applied times the map); restore() takes the applied amplitude off.  `kind` and `mode` are the
    sort keys of the driver's channel list (kind 'Grid' sorts after the Zernike kinds; mode = the map index)."""
    kind = "Grid"

    def __init__(self, m, iElt, map_, idx, orient="matlab"):
        self.macos, self.iElt, self.mode = m, int(iElt), int(idx)
        self.map = np.asarray(map_, float)
        if orient not in ("matlab", "binding"):
            raise ValueError("orient must be 'matlab' or 'binding'")
        self.orient = orient
        self.applied = 0.0

    @property
    def name(self):                                     # app/mmacos/src/+macos/+channels/GridChannel.m: sprintf('Elt %d Grid%d', iElt, idx)
        return f"Elt {self.iElt} Grid{self.mode}"

    def _add(self, amp):
        g = amp * self.map
        try:
            self.macos.elt_grid_add(self.iElt, g.T if self.orient == "matlab" else g)
        except Exception as e:
            from .. import session
            raise RuntimeError(f"{self.name}: the engine refused the grid add ({e}); engine messages: "
                               f"{session.engine().messages(False)}") from e

    def apply(self, increment):                         # app/mmacos/src/+macos/+channels/GridChannel.m apply
        d = float(increment) - self.applied
        if d != 0:
            self._add(d)
        self.applied = float(increment)
        self.macos.modify()

    def restore(self):                                  # app/mmacos/src/+macos/+channels/GridChannel.m restore
        if self.applied != 0:
            self._add(-self.applied)
            self.applied = 0.0
            self.macos.modify()


def find_grid_elts(m):
    """app/mmacos/src/+macos/find_grid_elts.m: the elements with a grid (grid size > 0), ascending.

    `m` is the binding.  Returns a list of int element numbers."""
    return [int(e) for e in m.elt_grid_fnd()]


def grid_channels(m, sgb, elts=None, orient="matlab"):
    """app/mmacos/src/+macos/+channels/grid_channels.m:25-54 for a per-segment basis: the grid elements the basis covers (the order of
    find_grid_elts), restricted to `elts` when given; one channel per map, element-major, map-minor."""
    g = find_grid_elts(m)
    if elts is not None:
        g = [e for e in g if e in set(int(x) for x in elts)]
    by = {int(s["iElt"]): s for s in sgb["seg"]}
    g = [e for e in g if e in by]
    out = []
    for ie in g:
        n = int(np.asarray(m.elt_grid_npts(ie)).squeeze())
        B = np.asarray(by[ie]["B"], float)
        if B.shape[0] != n or B.shape[1] != n:
            raise ValueError(f"influence is {B.shape[0]}x{B.shape[1]} but elt {ie} grid is {n}x{n}")
        for kk in range(B.shape[2]):
            out.append(GridChannel(m, ie, B[:, :, kk], kk + 1, orient))
    if not out:
        raise ValueError("no grid-bearing elements found in the loaded prescription")
    return out


def sgb_from_ref(path, prefix="og_sgb"):
    """The influence basis of a record file (tests/design/ref/chain/s4_ref.mat, flattened og.sgb): {"seg": [...], plus the
    scalars}.  Per segment: iElt, B (N x N x K), mask, pMon, xData, yData."""
    import scipy.io
    M = scipy.io.loadmat(str(path), squeeze_me=True)
    seg, k = [], 1
    while f"{prefix}_seg_{k}_iElt" in M:
        p = f"{prefix}_seg_{k}_"
        seg.append(dict(iElt=int(M[p + "iElt"]), B=np.asarray(M[p + "B"], float), mask=np.asarray(M[p + "mask"], bool),
                        pMon=np.asarray(M[p + "pMon"], float).ravel(), xData=np.asarray(M[p + "xData"], float).ravel(),
                        yData=np.asarray(M[p + "yData"], float).ravel()))
        k += 1
    out = dict(seg=seg)
    for key in ("N", "gdx"):
        if f"{prefix}_{key}" in M:
            out[key] = float(M[f"{prefix}_{key}"])
    if f"{prefix}_seg_elts" in M:
        out["seg_elts"] = np.atleast_1d(M[f"{prefix}_seg_elts"]).astype(int)
    return out


def sgb_to_arrays(sgb, prefix="dwdgrid_sgb_"):
    """The influence basis as plain arrays (stored in the sensitivity file beside the Jacobian, as MATLAB persists og.sgb:
    app/mmacos/design/runners/run_sensitivities.m:505-510): <prefix>iElt (nseg,), B (nseg, N, N, K), mask (nseg, N, N), pMon / xData / yData
    (nseg, 3), N, gdx."""
    sg = sgb["seg"]
    return {prefix + "iElt": np.array([int(s["iElt"]) for s in sg], np.int64),
            prefix + "B": np.stack([np.asarray(s["B"], float) for s in sg]),
            prefix + "mask": np.stack([np.asarray(s["mask"], bool) for s in sg]),
            prefix + "pMon": np.stack([np.asarray(s["pMon"], float).ravel() for s in sg]),
            prefix + "xData": np.stack([np.asarray(s["xData"], float).ravel() for s in sg]),
            prefix + "yData": np.stack([np.asarray(s["yData"], float).ravel() for s in sg]),
            prefix + "N": np.array(float(sgb["N"])), prefix + "gdx": np.array(float(sgb["gdx"]))}


def sgb_from_arrays(d, prefix="dwdgrid_sgb_"):
    """Inverse of sgb_to_arrays (d: the dict of a sensitivity file); None when the file holds no basis."""
    if prefix + "iElt" not in d:
        return None
    ie = np.atleast_1d(d[prefix + "iElt"]).astype(int)
    seg = [dict(iElt=int(ie[k]), B=np.asarray(d[prefix + "B"][k], float), mask=np.asarray(d[prefix + "mask"][k], bool),
                pMon=np.asarray(d[prefix + "pMon"][k], float), xData=np.asarray(d[prefix + "xData"][k], float),
                yData=np.asarray(d[prefix + "yData"][k], float)) for k in range(ie.size)]
    return dict(seg=seg, N=float(d[prefix + "N"]), gdx=float(d[prefix + "gdx"]))


# ====================================================================================================== the basis
import contextlib
import os
import re
from math import factorial

_ANSI_NORM = [1, 2, 2, np.sqrt(6), np.sqrt(3), np.sqrt(6), np.sqrt(8), np.sqrt(8), np.sqrt(8), np.sqrt(8),
              np.sqrt(10), np.sqrt(10), np.sqrt(5), np.sqrt(10), np.sqrt(10)]


def _dnum(s):
    """dnum_: Fortran D exponent -> float (app/mmacos/src/+macos/segment_grid_basis.m, end of file)."""
    return float(re.sub(r"[dD]", "e", s.strip()))


def _blocks(txt):
    """block_ / local_block_: the text of each element block, from one '\\n <spaces> EltName=' to the next."""
    ep = [mm.start() for mm in re.finditer(r"\n\s*EltName=", txt)]
    return [txt[ep[k]:(ep[k + 1] if k + 1 < len(ep) else len(txt))] for k in range(len(ep))]


def _vec(blk, key, ie):
    t = re.search(key + r"=\s*([-\d.eEdD+]+)\s+([-\d.eEdD+]+)\s+([-\d.eEdD+]+)", blk)
    if not t:
        raise ValueError(f"key {key} not found in elt {ie}")
    return np.array([_dnum(t.group(1)), _dnum(t.group(2)), _dnum(t.group(3))])


def _vec_or(blk, key, alt, ie):
    return _vec(blk, key, ie) if re.search(key + "=", blk) else _vec(blk, alt, ie)


def _grid_dx(blk):
    t = re.search(r"(?<=GridSrfdx=)\s*[\d.eEdD+-]+", blk)
    return _dnum(t.group(0))


def _elt_name(blk):
    t = re.search(r"(?m)(?<=EltName=).*", blk)
    return t.group(0).strip() if t else ""


def ansi_zernike(j, rho, th):
    """ansi_zernike_ (app/mmacos/src/+macos/segment_grid_basis.m): the engine's un-normalized ANSI mode j times its NormANSI factor."""
    jj = j - 1
    n = int(np.ceil((-3 + np.sqrt(9 + 8 * jj)) / 2))
    m = 2 * jj - n * (n + 2)
    am = abs(m)
    R = np.zeros_like(rho)
    for s in range((n - am) // 2 + 1):
        c = (-1) ** s * factorial(n - s) / (factorial(s) * factorial((n + am) // 2 - s) * factorial((n - am) // 2 - s))
        R = R + c * _pw(rho, n - 2 * s)
    ang = np.cos(m * th) if m >= 0 else np.sin(am * th)
    if j > len(_ANSI_NORM):
        raise ValueError(f"NORM_RMS_PARAM_ANSI tabulated to mode 15 (got {j})")
    return _ANSI_NORM[j - 1] * R * ang


def _seg_modes(mask, GU, GV, modes, ortho, rrb):
    """seg_modes_ (app/mmacos/src/+macos/segment_grid_basis.m): the K-mode basis over `mask` (ANSI, Gram-Schmidt over the aperture with the
    rigid-body lead removed when `rrb`), unit RMS over the mask.  Sums run in column-major order as MATLAB's mask(:)."""
    mv = mask.ravel(order="F")
    gu, gv = GU[mask], GV[mask]
    cu, cv = gu.mean(), gv.mean()
    du, dv = gu - cu, gv - cv
    Rseg = float(np.max(np.sqrt(du * du + dv * dv)))
    dU, dV = GU - cu, GV - cv
    rho = np.sqrt(dU * dU + dV * dV) / Rseg
    th = np.arctan2(GV - cv, GU - cu)
    rb = [k for k in (1, 2, 3) if k not in modes] if (ortho and rrb) else []
    allmodes = rb + list(modes)
    raw = [ansi_zernike(k, rho, th) * mask for k in allmodes]
    flat = lambda a: a.ravel(order="F")[mv]            # noqa: E731
    if ortho:
        Ball = []
        for k in range(len(allmodes)):
            zk = raw[k]
            for j in range(k):
                bj = Ball[j]
                fbj = flat(bj)
                zk = zk - (np.sum(flat(zk) * fbj) / np.sum(fbj * fbj)) * bj
            zk = zk * mask
            fzk = flat(zk)
            Ball.append(zk / np.sqrt(np.mean(fzk * fzk)))
        B = np.stack(Ball[len(rb):], axis=2)
    else:
        fr = [flat(r) for r in raw]
        B = np.stack([raw[k] / np.sqrt(np.mean(fr[k] * fr[k])) for k in range(len(modes))], axis=2)
    return B, Rseg


def _inpolygon_convex(GU, GV, hx, hy):
    """inpolygon for a CONVEX polygon given counter-clockwise (hx, hy): inside or on the boundary."""
    inside = np.ones(GU.shape, bool)
    n = len(hx)
    for k in range(n):
        x0, y0, x1, y1 = hx[k], hy[k], hx[(k + 1) % n], hy[(k + 1) % n]
        inside &= ((x1 - x0) * (GV - y0) - (y1 - y0) * (GU - x0)) >= 0
    return inside


@contextlib.contextmanager
def _in_dir(d):
    old = os.getcwd()
    os.chdir(d)
    try:
        yield
    finally:
        os.chdir(old)


def _load(m, path):
    """macos.load_rx: the binding's load (the engine's console output silenced).  The binding mangles a file name with
    a dot in its stem, so refuse one."""
    from .. import session
    stem = os.path.splitext(os.path.basename(path))[0]
    if "." in stem:
        raise ValueError(f"{path}: the binding's load mangles a dot in the file stem; rename it")
    with session.quiet():
        return m.load(os.path.abspath(path))


def segment_grid_basis(m, rx_path, pm_ref_elt=1, modes=(4, 5, 6, 7, 8, 9), orthogonalize=True, remove_rigid_body=True,
                       seg_elts=None, center_elts=None):
    """app/mmacos/src/+macos/segment_grid_basis.m (all of it, the 'ansi' modes; zern_type 'noll' is not ported): per grid-bearing
    segment a bespoke aperture mask and `modes` as N x N maps in the segment's own clocked (xData, yData) frame, unit RMS
    over the mask.  Loads rx_path in the engine (the grid-augmented deck).  Footprint rays: this port handles the
    pm_ref_elt that IS a Segment (ray-position history at each ray's own segment, app/mmacos/src/+macos/segment_grid_basis.m:96-106, the e2e
    case); a Reference as target (the other branch, :107-110) raises NotImplementedError.
    Returns {"N", "gdx", "modes", "seg_elts", "center_elts", "seg": [ {iElt, name, mask, B, pMon, xData, yData, mask_px,
    n_rays, R_seg} ]} (arrays in MATLAB's layout, first index = first grid axis).
    `orthogonalize`: Gram-Schmidt the modes over the aperture; `remove_rigid_body`: with it, take the lead modes
    1 to 3 (piston, tip, tilt) out first."""
    from .. import session
    from scipy.spatial import ConvexHull
    rx_path = os.path.abspath(str(rx_path))
    with _in_dir(os.path.dirname(rx_path)):
        _load(m, rx_path)
    with open(rx_path) as f:
        txt = f.read()
    blks = _blocks(txt)
    if center_elts is None:                                            # find_segment_elts_
        center_elts = [k + 1 for k, b in enumerate(blks) if re.search(r"Element=\s*Segment", b)]
    center_elts = [int(c) for c in center_elts]
    if seg_elts is None:                                               # intersect(find_grid_elts, center_elts, 'stable')
        seg_elts = [e for e in find_grid_elts(m) if e in center_elts]
    seg_elts = [int(e) for e in seg_elts]
    C = np.stack([_vec(blks[e - 1], "RptElt", e) for e in center_elts], axis=1)
    if str(m.elt_info(int(pm_ref_elt))["type"]) != "Segment":
        raise NotImplementedError("segment_grid_basis: pm_ref_elt must be a Segment element in this port "
                                  "(app/mmacos/src/+macos/segment_grid_basis.m:107-110, the Reference branch, is not ported)")
    with session.quiet():
        m.ray_hist("on")
        _, nrays, _ = m.trace_rays(int(m.num_elt()))
        h = m.ray_pos_hist(int(nrays))
        m.ray_hist("off")
    nrays = int(nrays)
    P = np.full((3, nrays), np.nan)
    ok = np.zeros(nrays, bool)
    for e in seg_elts:
        mm = np.asarray(h["ok"][:, e], bool)
        P[:, mm] = h["P"][:, mm, e]
        ok |= mm
    out = dict(N=None, gdx=None, modes=list(modes), orthogonalize=bool(orthogonalize),
               remove_rigid_body=bool(remove_rigid_body), seg_elts=seg_elts, center_elts=center_elts, seg=[])
    for e in seg_elts:
        blk = blks[e - 1]
        pMon = _vec(blk, "pMon", e)
        xData = _vec_or(blk, "xData", "xMon", e)
        yData = _vec_or(blk, "yData", "yMon", e)
        N = int(np.asarray(m.elt_grid_npts(e)).squeeze())
        gdx = _grid_dx(blk)
        u = xData @ (P - pMon[:, None])
        v = yData @ (P - pMon[:, None])
        cu = xData @ (C - pMon[:, None])
        cv = yData @ (C - pMon[:, None])
        if e not in center_elts:
            raise ValueError(f"seg elt {e} is not among center_elts")
        ic = center_elts.index(e)
        du, dv = u[None, :] - cu[:, None], v[None, :] - cv[:, None]
        d = du * du + dv * dv
        d = np.where(np.isnan(d), np.inf, d)
        near = np.argmin(d, axis=0)
        sel = ok & (near == ic)
        us, vs = u[sel], v[sel]
        c = (N + 1) / 2
        I, J = np.meshgrid(np.arange(1, N + 1), np.arange(1, N + 1), indexing="ij")
        GU, GV = (I - c) * gdx, (J - c) * gdx
        half = (N - 1) / 2 * gdx
        nout = int(np.count_nonzero((np.abs(us) > half) | (np.abs(vs) > half)))
        if nout > 0:
            import warnings
            warnings.warn(f"segment_grid_basis: seg elt {e}: {nout} of {us.size} footprint rays fall OUTSIDE the grid span "
                          f"(max extent {max(np.abs(us).max(), np.abs(vs).max()):.4g} vs half-span {half:.4g}) -- enlarge "
                          f"GridSrfdx")
        hull = ConvexHull(np.column_stack([us, vs]))
        hv = hull.vertices                                             # counter-clockwise for 2-D
        mask = _inpolygon_convex(GU, GV, us[hv], vs[hv])
        B, Rseg = _seg_modes(mask, GU, GV, list(modes), orthogonalize, remove_rigid_body)
        out["seg"].append(dict(iElt=e, name=_elt_name(blk), mask=mask, B=B, pMon=pMon, xData=xData, yData=yData,
                               mask_px=int(mask.sum()), n_rays=int(us.size), R_seg=Rseg))
        out["N"], out["gdx"] = N, gdx
    return out


# ====================================================================================================== the deck
_GRID_KEYS = ("nGridMat", "GridFile", "GridSrfdx", "GridType", "pData", "xData", "yData", "zData", "lData")


def _parse_num(s):
    """parse_num_: the first number of a prescription value, Fortran D exponents included (sscanf('%g'))."""
    t = re.sub(r"([dD])([+-]?\d)", r"e\2", s.strip())
    mm = re.match(r"[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?", t)
    return float(mm.group(0)) if mm else float("nan")


def write_grid_file(path, M):
    """app/mmacos/src/+macos/write_grid_file.m: N values per line, '%16.8E' each, line j = column j of M (MATLAB's fprintf walks M
    column-major), so M.T is written row by row.  `path` is the file to write; M is square."""
    M = np.asarray(M, float)
    if M.ndim != 2 or M.shape[0] != M.shape[1]:
        raise ValueError("write_grid_file: M must be square")
    with open(path, "w") as f:
        for col in M.T:
            f.write("".join("%16.8E" % v for v in col) + "\n")


def augment_rx(rx_in, rx_out, ng=256, span_frac=1.0, gdx=None, gridfile=None, write_grid=True):
    """app/mmacos/src/+macos/+design/grid_augment_rx.m (all of it): rewrite every `Element= Segment` block of rx_in with a flat
    grid-data channel in the segment's own clocked Mon frame (pData..zData = pMon..zMon), stale grid lines REPLACED;
    GridSrfdx = span_frac * Aperture / (ng - 1) ('%.6E') unless gdx is given (scalar or per segment); the flat grid file
    (ng x ng zeros, `flat<ng>.txt` by default) is written beside rx_out when missing.  Like MATLAB's, the file ends with
    one extra blank line (splitlines keeps the empty last element).  Returns dict rx_out, nseg, ng, gdx (per segment), lmon,
    replaced, gridfile."""
    rx_in, rx_out = os.fspath(rx_in), os.fspath(rx_out)
    if not os.path.isfile(rx_in):
        raise FileNotFoundError(f"grid_augment_rx: {rx_in} not found")
    if not gridfile:
        gridfile = f"flat{int(ng)}.txt"
    with open(rx_in) as f:
        text = f.read()
    if gdx is None:
        ap = re.search(r"Aperture=\s*([\d.eEdD+-]+)", text)
        if not ap:
            raise ValueError("grid_augment_rx: no Aperture= in the Rx header -- pass gdx explicitly")
        gdx = span_frac * float(ap.group(1).upper().replace("D", "E")) / (ng - 1)
    L = re.split(r"\r\n|\n|\r", text)
    # pre_scan_lmon_: the first lMon= of each Segment block
    lmon_pre, inseg, n = [], False, 0
    for ln in L:
        tl = ln.strip()
        if tl.startswith("Element="):
            inseg = "Segment" in tl
            if inseg:
                n += 1
                lmon_pre.append(float("nan"))
        elif inseg and tl.startswith("lMon=") and n > 0 and np.isnan(lmon_pre[n - 1]):
            lmon_pre[n - 1] = _parse_num(re.sub(r"^\s*\w+=", "", tl))
    outL, inseg, monf, segn = [], False, {}, 0
    lmon, gdx_out, replaced = [], [], []
    for ln in L:
        tl = ln.strip()
        is_new = tl.startswith("Element=")
        if is_new:
            inseg = "Segment" in tl
            if inseg:
                segn += 1
                monf = {}
                replaced.append(False)
        if inseg and not is_new:
            if "=" in tl and tl.split("=", 1)[0].strip() in _GRID_KEYS:
                replaced[segn - 1] = True
                continue                                               # REPLACED, not kept
            for k in ("lMon", "pMon", "xMon", "yMon", "zMon"):
                if tl.startswith(k + "="):
                    monf[k] = re.sub(r"^\s*\w+=", "", tl)
        outL.append(ln)
        if inseg and tl.startswith("zMon=") and len(monf) >= 4:
            for k in ("pMon", "xMon", "yMon", "zMon"):
                if k not in monf:
                    raise ValueError(f"grid_augment_rx: segment {segn} lacks a full clocked Mon frame")
            lm = _parse_num(monf["lMon"]) if "lMon" in monf else float("nan")
            if not (np.isfinite(lm) and lm > 0) and segn <= len(lmon_pre):
                lm = lmon_pre[segn - 1]
            if not (np.isfinite(lm) and lm > 0):
                raise ValueError(f"grid_augment_rx: segment {segn} has no usable lMon (need span)")
            lmon.append(lm)
            g = float(gdx) if np.isscalar(gdx) else float(np.asarray(gdx).ravel()[segn - 1])
            gdx_out.append(g)
            outL += ["         nGridMat=  %d" % int(ng),
                     "         GridFile=  " + gridfile,
                     "        GridSrfdx=%.6E" % g,
                     "            pData=" + monf["pMon"],
                     "            xData=" + monf["xMon"],
                     "            yData=" + monf["yMon"],
                     "            zData=" + monf["zMon"]]
    if segn == 0:
        raise ValueError(f"grid_augment_rx: no Element= Segment blocks in {rx_in}")
    with open(rx_out, "w") as f:
        f.write("".join(l + "\n" for l in outL))
    gf = os.path.join(os.path.dirname(os.path.abspath(rx_out)), gridfile)
    if write_grid and not os.path.isfile(gf):
        write_grid_file(gf, np.zeros((int(ng), int(ng))))
    return dict(rx_out=rx_out, nseg=segn, ng=int(ng), gdx=gdx_out, lmon=lmon, replaced=replaced, gridfile=gf)
