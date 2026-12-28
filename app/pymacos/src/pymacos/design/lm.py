"""The damped Gauss-Newton core of a study's own solver (an .m file), as a generic routine (no study name, no optics).

What it ports (the MATLAB solver it was ported from, not in this repository; its lines cited; each constant is a field of `LMOptions`):
  * the variables are SCALED: the routine works on u (dimensionless, "scaled deltas about the start"); the caller's
    residual function maps u to the physical variables (line 87, 320-321);
  * forward-difference Jacobian in u, step `du_fd` = 1e-2 (line 107, 120-122), one column per variable;
  * chord Gauss-Newton: one Jacobian is reused for up to `reuse` = 3 ACCEPTED steps (lines 129-131, 165-166);
  * Levenberg damping `A = J'J + lam*diag(dJ)` with the diagonal floored at 1e-6*max + 1e-12 (lines 133-137), the
    step from `numpy.linalg.solve(A, J'r)` (MATLAB's `-A\\(J.'*r)`; the normal equations, not a least-squares routine
    on J); damping starts at `lam0` = 1e-3 (line 107);
  * up to `ntry` = 8 tries a Jacobian (line 136); accepted: lam = max(lam/3, 1e-7) (line 164); rejected:
    lam = 8*lam (line 168), and a rejection after an acceptance ends the chord (line 169);
  * trust radius 30 in the scaled space (lines 142, 155): 'clip' shortens a longer step to the radius (line 155);
    'fit' first raises lam by 4 until the step fits, at most 24 times (lines 142-154), then clips what is left;
  * acceptance: the quadratic mean of the residual vector must fall (line 162);
  * stopping rules, in the order of the MATLAB (lines 183-196): 'no_step' (no try of the iteration was accepted),
    'target' (the caller's human-readable merit reached `target`), 'stall' (from the third iteration, the merit fell
    by less than 1e-3 of itself; the merit is the caller's `rq` unless `merit_stall`, then the quadratic mean of the
    residual vector), and 'cap' (the iteration cap).

The residual function `rfun(u)` returns an `Ev`: r (the residual vector), rq (the caller's human-readable merit of
the same point: the MATLAB solver's wavefront rms in nm), aux (anything the caller wants back for the best point).  A wall is
a residual vector of the base length of 1e9 and rq = 1e9, made by the caller.

Units: whatever the caller's: u is dimensionless; rq and the residuals carry the caller's unit."""
from collections import namedtuple
from dataclasses import dataclass

import math

import numpy as np
import scipy.linalg

from .mlab import mmean
from .telescope.mlinalg import normv

Ev = namedtuple("Ev", "r rq aux")


@dataclass(frozen=True)
class LMOptions:
    """The constants of the damped Gauss-Newton, with the line of the MATLAB solver (not in this repository) each comes from."""
    lam0: float = 1e-3          # starting damping                                 (line 107: lamLM = 1e-3)
    du_fd: float = 1e-2         # forward-difference step in the scaled space      (line 107: du_fd = 1e-2)
    radius: float = 30.0        # trust radius, scaled units                       (lines 142, 152, 155)
    ntry: int = 8               # tries a Jacobian                                 (line 136: for k = 1:8)
    reuse: int = 3              # accepted steps on one Jacobian                   (line 166: nacc >= 3)
    lam_down: float = 3.0       # accepted: lam = max(lam/lam_down, lam_min)       (line 164)
    lam_min: float = 1e-7       # floor of the damping                             (line 164)
    lam_up: float = 8.0         # rejected: lam = lam*lam_up                       (line 168)
    fit_up: float = 4.0         # 'fit': lam = lam*fit_up until the step fits      (line 148)
    fit_tries: int = 24         # 'fit': at most this many raises                  (line 147)
    stall_after: int = 2        # the stall rule reads from iteration stall_after+1 (line 191: it > 2)
    stall_rel: float = 1e-3     # stall: fall below this fraction of the merit     (lines 191, 195)
    dj_rel: float = 1e-6        # floor of diag(J'J): dj_rel*max + dj_abs          (line 134)
    dj_abs: float = 1e-12
    solver: str = "solve"       # the normal equations: 'solve' = numpy.linalg.solve (LU); 'cholesky' = scipy.linalg.solve
                                # (assume_a='pos'), which is what MATLAB's backslash uses on a symmetric positive-
                                # definite matrix (falls back to LU, as MATLAB does, if the matrix is not positive definite)


def qmean(r):
    """qmean_ (line 463): quadratic mean of a vector, sqrt(mean(r.^2)); NaN stays NaN."""
    r = np.asarray(r, float)
    if r.size == 0:
        return float("nan")
    return math.sqrt(mmean(r * r))


def _step(JTJ, dJ, JTr, lam, solver="solve"):
    """du = -(J'J + lam*diag(dJ)) \\ (J'r); None if the matrix is singular (MATLAB warns and returns Inf).  solver
    'solve': LU (numpy.linalg.solve); 'cholesky': Cholesky (scipy.linalg.solve, assume_a='pos'), LU if the matrix is
    not positive definite."""
    A = JTJ + lam * np.diag(dJ)
    if solver not in ("solve", "cholesky"):
        raise ValueError(f"lm: solver must be solve or cholesky (got {solver})")
    try:
        if solver == "cholesky":
            try:
                return -scipy.linalg.solve(A, JTr, assume_a="pos")
            except np.linalg.LinAlgError:
                pass                                   # not positive definite: MATLAB's backslash goes to LU
        return -np.linalg.solve(A, JTr)
    except np.linalg.LinAlgError:
        return None


def lm_solve(rfun, nvar, iters, opts=None, *, trust="clip", target=None, merit_stall=False, rfun_fd=None, lazy=None,
             start=None, on_iter=None):
    """The loop of the MATLAB solver (not in this repository) lines 106-200.

    rfun(u) -> Ev, u a length-nvar array of scaled deltas.  iters: the cap (0 = evaluate the start and return).
    trust: 'clip' or 'fit'.  target: stop once the merit rq of the best point is <= target (None = off).
    merit_stall: the stall rule reads the quadratic mean of the whole residual vector instead of rq.
    rfun_fd, lazy: a cheaper residual function for the finite-difference columns, used while lazy(best_aux) is
    true at the start of the Jacobian (None = never).  start: the Ev at u = 0 if the caller has it already.
    on_iter(rec): called after every iteration with a dict (it, rms, merit, lam, nd_gn, ok, nacc, aux).
    Returns (u, best, hist): u the accepted point, best the Ev there, hist a dict: rms0, iters, accepted, rms_path
    (the merit rq at the start and after every iteration, rejected ones included as the unchanged best), mpath (the
    quadratic mean of the residual vector alongside), lam_path (lam after every iteration), rms (final rq), lam
    (the damping at exit), stop ('cap', 'target', 'stall' or 'no_step'), tries (one dict per try: it, k, lam_in,
    lam_used (after a 'fit' raise), step (norm after the trust rule), accepted, lam_out)."""
    o = opts if opts is not None else LMOptions()
    if trust not in ("clip", "fit"):
        raise ValueError(f"lm_solve: trust must be clip or fit (got {trust})")
    u = np.zeros(int(nvar))
    ev = start if start is not None else rfun(u)
    r = np.asarray(ev.r, float)
    best = ev
    rmsb = ev.rq
    lam = o.lam0
    hist = dict(rms0=ev.rq, iters=0, accepted=0, rms_path=[ev.rq], mpath=[qmean(r)], lam_path=[], stop="cap", tries=[])
    for it in range(1, int(iters) + 1):
        J = np.zeros((r.size, int(nvar)))
        lz = bool(lazy is not None and rfun_fd is not None and lazy(best.aux))
        f = rfun_fd if lz else rfun
        for j in range(int(nvar)):
            up = u.copy()
            up[j] = up[j] + o.du_fd
            rj = np.asarray(f(up).r, float)
            J[:, j] = (rj - r) / o.du_fd
        ok = False
        JTJ = J.T @ J
        dJ = np.diag(JTJ).copy()
        dJ = np.maximum(dJ, o.dj_rel * np.max(dJ) + o.dj_abs)
        nacc = 0
        nd_gn = float("nan")
        for k in range(1, o.ntry + 1):
            JTr = J.T @ r
            lam_in = lam
            du = _step(JTJ, dJ, JTr, lam, o.solver)
            if du is None:                          # singular: a rejected try, nothing to evaluate
                lam = lam * o.lam_up
                hist["tries"].append(dict(it=it, k=k, lam_in=lam_in, lam_used=lam_in, step=float("nan"),
                                          accepted=False, lam_out=lam))
                if ok:
                    break
                continue
            nd = normv(du)
            if k == 1:
                nd_gn = nd
            if nd > o.radius and trust == "fit":
                for _ in range(o.fit_tries):
                    lam = lam * o.fit_up
                    du = _step(JTJ, dJ, JTr, lam, o.solver)
                    if du is None:
                        du = np.full(int(nvar), np.inf)
                    nd = normv(du)
                    if nd <= o.radius:
                        break
            lam_used = lam
            if nd > o.radius:
                du = du * (o.radius / nd)
            evn = rfun(u + du)
            acc = qmean(evn.r) < qmean(r)
            hist["tries"].append(dict(it=it, k=k, lam_in=lam_in, lam_used=lam_used, step=normv(du),
                                      accepted=bool(acc), lam_out=None))
            if acc:
                u = u + du
                r = np.asarray(evn.r, float)
                best = evn
                rmsb = evn.rq
                lam = max(lam / o.lam_down, o.lam_min)
                hist["tries"][-1]["lam_out"] = lam
                ok = True
                nacc += 1
                if nacc >= o.reuse:
                    break
            else:
                lam = lam * o.lam_up
                hist["tries"][-1]["lam_out"] = lam
                if ok:
                    break
        hist["iters"] = it
        hist["rms_path"].append(rmsb)
        hist["mpath"].append(qmean(r))
        hist["lam_path"].append(lam)
        if ok:
            hist["accepted"] += 1
        if on_iter is not None:
            on_iter(dict(it=it, rms=rmsb, merit=hist["mpath"][-1], lam=lam, nd_gn=nd_gn, ok=ok, nacc=nacc,
                         aux=best.aux))
        if not ok:
            hist["stop"] = "no_step"
            break
        if target is not None and rmsb <= target:
            hist["stop"] = "target"
            break
        if not merit_stall:
            p = hist["rms_path"]
            if it > o.stall_after and (p[-2] - rmsb) < o.stall_rel * rmsb:
                hist["stop"] = "stall"
                break
        else:
            p = hist["mpath"]
            if it > o.stall_after and (p[-2] - p[-1]) < o.stall_rel * p[-1]:
                hist["stop"] = "stall"
                break
    hist["rms"] = rmsb
    hist["lam"] = lam
    return u, best, hist
