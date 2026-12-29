"""Port of +macos/+design zern_jacobian_solve.m: a linear least-squares Zernike figure solve on a built telescope.

The wavefront Jacobian of the Zernike coefficients of the given mirrors is assembled by one poke each (one trace of
the field set per poke), piston and tip/tilt are projected out of the residual and of the Jacobian columns, and the
step is a Tikhonov-damped, truncated-SVD minimum-norm solve, applied with a short line search.  The coefficients
are seeded from and written back to the telescope's `spec['elt'][k-1]['freeform']`, the contract of
`Telescope.optimize_freeform`.

Arithmetic: sums, means and standard deviations through `mlab`, the 3 x 3 solve of the projector through `mlsolve`,
the printed text through `mltext.sprintf`.  The singular-value decomposition is `numpy.linalg.svd`: it is not
MATLAB's to the last bit, so everything after the first decomposition (the later rows of `wfe`, `sv`, `coef`, the
freeform state and the printed numbers that depend on them) can differ from MATLAB in the last bits.  The first
row of `wfe` (before any solve) is not bit-equal to MATLAB's either.  Four operations on the way to it are NOT held
to MATLAB's last bit by any record: `P*W0` (projector times the wavefront column, more than 257 columns: no rule in
`mlab.mtimes`; numpy's product is used), `A*X` (n by 3 times 3 by n, written as three plain sums), `mtimes(...,
transposed=True)` used for MATLAB's `A.'*A` (that rule was measured for `X*X.'` only), and `mlsolve.solve` used for a
3 by n right-hand side, column by column (measured for vectors only).
Not ported: MATLAB does not check `weights` for sign (a negative weight goes complex there); here a negative weight
raises `DesignError` 'pydesign:zern_jacobian_solve:weights'.
Element numbers are MATLAB's 1-based ones."""
import math

import numpy as np

from . import mlsolve, session
from .errors import DesignError
from .mlab import mmean, mstd, mtimes
from .mltext import sprintf
from .reports import _check_logical
from .telescope.freeform import _int_positive_row
from .telescope.optimize import _row, _rows_of, _scalar_of, _text

_NAN = float("nan")
_MODES = (3, 4, 5, 9, 10, 11, 12, 13, 19, 20, 21, 22, 23, 24, 25)
_ALPHAS = (1, 0.5, 0.25, 0.1)


def _fail(msg):
    """A bare MATLAB `assert(false, msg)` or `error(msg)`: empty identifier."""
    raise DesignError("", msg)


def _scalar(x, name):
    """`(1,1) double`."""
    a = np.asarray(x)
    if a.size != 1 or a.dtype.kind not in "biuf":
        raise DesignError("MATLAB:validation:IncompatibleSize", "%s must be a scalar double (1x1)." % name)
    return float(a.reshape(-1)[0])


def _int_positive_scalar(x, name):
    v = _scalar(x, name)
    if not (math.isfinite(v) and v == math.floor(v)):
        raise DesignError("MATLAB:validators:mustBeInteger", "%s must be integer-valued." % name)
    if not (v > 0):
        raise DesignError("MATLAB:validators:mustBePositive", "%s must be positive." % name)
    return int(v)


def _nanmax(x):
    """MATLAB `max` of a vector: NaN is skipped, NaN when every element is NaN."""
    x = np.asarray(x, dtype=float).reshape(-1)
    x = x[~np.isnan(x)]
    return float(np.max(x)) if x.size else _NAN


def _projector(ii, ny):
    """The piston + tip/tilt projector `eye(n) - A*((A.'*A)\\A.')` over the lit samples `ii` (0-based, column-major
    positions in an ny-row map); pupil coordinates from the OPD grid indices."""
    n = ii.size
    ry = (ii % ny + 1).astype(float)
    rx = (ii // ny + 1).astype(float)
    A = np.column_stack([np.ones(n), rx - mmean(rx), ry - mmean(ry)])
    # MATLAB `A.'*A`: the rule for a transpose written in the product was measured for `X*X.'` (X of 3 rows) and is
    # used here for X = A.', outside what its record covers
    AtA = mtimes(A.T, A, transposed=True)
    # (A.'*A) \ A.' : `mlsolve.solve` column by column; its record covers a vector right-hand side only
    X = np.empty((3, n))
    for j in range(n):
        X[:, j] = mlsolve.solve(AtA, A[j, :])
    # A*X, n x 3 times 3 x n: the three products added left to right; no record for this shape
    AX = A[:, 0:1] * X[0:1, :] + A[:, 1:2] * X[1:2, :] + A[:, 2:3] * X[2:3, :]
    return np.eye(n) - AX


def zern_jacobian_solve(t, elts, *, modes=_MODES, type="BornWolf", lmon=_NAN, fields=((0.0, 0.0),), weights=None,
                        iters=2, svd_rel=1e-4, lambda_rel=3e-3, alphas=_ALPHAS, dstep=1.25e-7, quiet=False):
    """Port of zern_jacobian_solve.m.  `t`: a built Telescope; `elts`: the mirrors (MATLAB's numbers).
    Keyword-only: `modes` the Zernike mode list; `type` the Zernike type text; `lmon` the normalization radius (a
    scalar, or one per entry of `elts`; NaN inherits the one stored on the element's freeform, else the body
    radius); `fields` (K, 2) [thx thy] offsets in rad (the center is not implicit); `weights` per field (default
    ones); `iters` the number of linearize-solve-apply passes; `svd_rel` the relative singular-value cutoff;
    `lambda_rel` the Tikhonov damping relative to the largest singular value; `alphas` the line-search step
    fractions; `dstep` the poke size (m); `quiet` suppresses the prints.
    Returns a dict: `wfe` ((iters+1) x K, tilt-removed rms WFE per field in meters; row 0 before, row i after pass
    i), `sv` (singular values of the last pass), `rank`, `modes`, `elts`, `fields`, `lmon`, `coef` (a list, one
    array per entry of `elts`).  The coefficients are written to the elements' `freeform`; the telescope is
    rebuilt with them.  Refusals: the argument checks (`MATLAB:validators:*`, `MATLAB:validation:*`) and '' for
    the asserts and the zero-Jacobian error."""
    elts = _int_positive_row(elts, "elts")
    modes = _row(modes, "modes")
    type = _text(type, "type")
    lmon = _row(lmon, "lmon")
    fields = _rows_of(fields, 2, "fields")
    weights = _row(weights, "weights")
    iters = _int_positive_scalar(iters, "iters")
    svd_rel = _scalar(svd_rel, "svd_rel")
    lambda_rel = _scalar(lambda_rel, "lambda_rel")
    alphas = _row(alphas, "alphas")
    dstep = _scalar(dstep, "dstep")
    quiet = _check_logical(quiet, "quiet")

    nm = modes.size
    if lmon.size == 1:
        lmon = np.full(elts.size, lmon[0])
    if lmon.size != elts.size:
        _fail("zern_jacobian_solve: lmon must be scalar or one per ELTS entry")
    lmon = lmon.copy()
    F = fields
    K = F.shape[0]
    w = weights if weights.size > 0 else np.ones(K)
    if w.size != K:
        _fail("weights must match fields")
    if bool(np.any(w < 0)):
        raise DesignError("pydesign:zern_jacobian_solve:weights", "weights must not be negative.")
    ne = elts.size
    nc = ne * nm
    ek = [int(v) for v in elts]

    # declare/keep the Zernike surfaces (seeds from existing freeform)
    for j in range(ne):
        k = ek[j]
        seed = np.zeros(nm)
        sp = t.spec
        if k > len(sp["elt"]):
            raise DesignError("MATLAB:badsubscript", "Index exceeds the number of array elements. Index must not "
                              "exceed %d." % len(sp["elt"]))
        ff = sp["elt"][k - 1].get("freeform")
        if isinstance(ff, dict) and len(ff) > 0 and "modes" in ff:
            fm = np.asarray(ff["modes"], dtype=float).reshape(-1)
            fc = np.asarray(ff["coef"], dtype=float).reshape(-1)
            for i in range(nm):
                for kk in range(fm.size):                         # find(ff.modes == modes(i), 1)
                    if fm[kk] == modes[i]:
                        seed[i] = fc[kk]
                        break
            if math.isnan(lmon[j]) and "lmon" in ff and not math.isnan(_scalar_of(ff["lmon"])):
                lmon[j] = _scalar_of(ff["lmon"])                  # lMon continuity (see optimize_freeform)
        t.set_freeform(k, modes, seed, type=type, lmon=float(lmon[j]))
    tok = t.wavefront_open()                                      # the exit-pupil pair, for the solve
    try:
        t.build("", init=False)

        wfe = np.zeros((iters + 1, K))
        sv = np.zeros(0)
        rankk = 0

        def coef_(k):
            ff = t.spec["elt"][k - 1]["freeform"]
            fm = np.asarray(ff["modes"], dtype=float).reshape(-1)
            fc = np.asarray(ff["coef"], dtype=float).reshape(-1)
            c = np.zeros(nm)
            for i2 in range(nm):
                for kk2 in range(fm.size):
                    if fm[kk2] == modes[i2]:
                        c[i2] = fc[kk2]
                        break
            return c

        def poke_(k, mode, val):
            m = session.engine()
            with session.quiet():
                m.elt_zrn_coef(int(k), np.array([int(mode)], dtype=np.int32), np.array([float(val)]))
                m.modify()                                        # invalidate the trace caches

        def opd_():
            Wm, Mm = t.wavefront_loaded()
            Wm = np.asarray(Wm, dtype=float)
            Mm = np.asarray(Mm, dtype=bool)
            v = Wm.reshape(-1, order="F")
            ii = np.flatnonzero(Mm.reshape(-1, order="F"))
            if ii.size == 0:
                _fail("zern_jacobian_solve: no rays")
            W = v[ii]
            P = _projector(ii, Wm.shape[0])
            return W, P, ii

        def opd_at_(ii, W0):
            Wm, Mm = t.wavefront_loaded()
            Wm = np.asarray(Wm, dtype=float).reshape(-1, order="F")
            Mm = np.asarray(Mm, dtype=bool).reshape(-1, order="F")
            W = Wm[ii].copy()
            lost = ~Mm[ii]
            W[lost] = W0[lost]
            return W

        def at_field(f):
            if bool(np.any(np.abs(F[f, :]) > 1e-15)):
                t.trace_at_field(F[f, :])
            else:
                t.trace_at_field(None)

        for pas in range(1, iters + 1):
            # ---- assemble residual + Jacobian over the field set
            rows_r = []
            rows_J = []
            for f in range(K):
                at_field(f)
                W0, P, ii = opd_()
                PW0 = P @ W0                                  # no rule for this shape (see the docstring)
                if pas == 1:
                    wfe[0, f] = mstd(PW0)
                Jf = np.zeros((W0.size, nc))
                c = 0
                for j in range(ne):
                    k = ek[j]
                    base = coef_(k)
                    for mm in range(nm):
                        poke_(k, modes[mm], base[mm] + dstep)
                        Wp = opd_at_(ii, W0)
                        Jf[:, c] = (Wp - W0) / dstep
                        poke_(k, modes[mm], base[mm])
                        c += 1
                sw = math.sqrt(w[f])
                rows_r.append(sw * PW0)
                rows_J.append(sw * (P @ Jf))
            t.trace_at_field(None)
            r = np.concatenate(rows_r)
            J = np.vstack(rows_J)

            # ---- truncated-SVD minimum-norm solve
            U, sv, Vt = np.linalg.svd(J, full_matrices=False)
            V = Vt.T
            if sv[0] <= 0:
                _fail("zern_jacobian_solve: zero Jacobian -- the pokes did not reach the trace (MODIFY missing?)")
            keep = sv >= svd_rel * sv[0]
            rankk = int(np.count_nonzero(keep))
            lam = lambda_rel * sv[0]
            svk = sv[keep]
            g = svk / (svk * svk + lam * lam)
            dc = mtimes(-V[:, keep], g * (U[:, keep].T @ r))
            if not quiet:
                print(sprintf('[jacobian] pass %d: %d rows x %d dofs, rank %d/%d (sv %.2e..%.2e, lambda %.1e)\n',
                              pas, r.size, nc, rankk, nc, sv[0], sv[-1], lam), end="")

            # ---- damped step with a short line search
            base_all = [coef_(ek[j]) for j in range(ne)]
            worst0 = _nanmax(wfe[pas - 1, :])
            best_alpha, best_worst, best_wfe = 0.0, worst0, wfe[pas - 1, :].copy()
            for a in alphas:
                c = 0
                for j in range(ne):
                    newc = base_all[j] + a * dc[c:c + nm]
                    c += nm
                    t.set_freeform(ek[j], modes, newc, type=type, lmon=float(lmon[j]))
                t.build("", init=False)
                wa = np.zeros(K)
                for f in range(K):
                    at_field(f)
                    W0, P, _ii = opd_()
                    wa[f] = mstd(P @ W0)
                t.trace_at_field(None)
                if _nanmax(wa) < best_worst:
                    best_alpha, best_worst, best_wfe = float(a), _nanmax(wa), wa
            # leave the best state applied (alpha = 0 -> restore the base)
            c = 0
            for j in range(ne):
                newc = base_all[j] + best_alpha * dc[c:c + nm]
                c += nm
                t.set_freeform(ek[j], modes, newc, type=type, lmon=float(lmon[j]))
            t.build("", init=False)
            wfe[pas, :] = best_wfe
            if not quiet:
                lam_w = t.spec["wavelength"]
                print(sprintf('[jacobian] pass %d WFE (waves @ %g nm): worst %.4f -> %.4f (alpha %.2f)\n',
                              pas, lam_w * 1e9, _nanmax(wfe[pas - 1, :]) / lam_w, best_worst / lam_w, best_alpha),
                      end="")
            if best_alpha == 0:
                break                                             # no improving step -- stop

        out = {"wfe": wfe, "sv": sv, "rank": rankk, "modes": modes, "elts": elts, "fields": F, "lmon": lmon}
        sp = t.spec
        out["coef"] = [np.asarray(sp["elt"][k - 1]["freeform"]["coef"], dtype=float).copy() for k in ek]
        return out
    finally:
        t.wavefront_close(tok)
