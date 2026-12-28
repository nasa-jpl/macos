"""Slice S4 of step D5: load a telescope's deck into the ray-trace engine and trace it.  TEL is
app/mmacos/src/+macos/+design/Telescope.m of the MATLAB library.

The engine wrappers MATLAB calls (`macos.init`, `load_rx`, `has_rx`, `trace`, `get_ray_info`) are the functions of
the binding `pymacos.macos` here, reached through `pymacos.design.session`; every engine call is inside
`session.quiet()`.  Engine element numbers are MATLAB's (1-based); lists are 0-based."""
import math
import os
import tempfile
import warnings

import numpy as np

from .. import session
from ..errors import DesignError, DesignWarning
from ..mlab import rowsum
from ..mlmath import hypot as ml_hypot
from .mlinalg import norm3


def _fields_nx2(F, name):
    """MATLAB's `(:,2) double`: an N x 2 float array (a list of pairs or an array; one pair is 1 x 2)."""
    a = np.asarray(F, dtype=float)
    if a.ndim == 1 and a.size == 2:
        a = a.reshape(1, 2)
    elif a.ndim == 1 and a.size == 0:
        a = a.reshape(0, 2)
    if a.ndim != 2 or a.shape[1] != 2:
        raise DesignError("MATLAB:validation:IncompatibleSize", "%s must be N x 2." % name)
    return a.copy()


class TelescopeTrace:
    """Slice S4.  Loads the deck into the engine (`build`, `ensure_loaded_`) and traces it (`trace_at_field`,
    `ray_bundle`, `image_points`, `center_focal_plane`, `exit_chief_`)."""

    # --------------------------------------------------------------------------------------------------------
    def has_rx_(self):
        """MATLAB `macos.has_rx()`: True when the engine is started and the binding says a deck is loaded."""
        if session.size() is None:
            return False
        return bool(session.engine().has_rx())

    def _trace_(self, k):
        """MATLAB `macos.trace(k)` then the count: returns `(nRays, rmsWFE)`.  `k` is MATLAB's element number."""
        m = session.engine()
        with session.quiet():
            rms, n_rays, _n_pts = m.trace_rays(k)
        return int(n_rays), float(rms)

    def _ray_info_(self, n):
        """MATLAB `macos.get_ray_info(n)`: `(pos, dir, opl, ok_trace, ok_pass)`; pos, dir 3 x n."""
        m = session.engine()
        with session.quiet():
            pos, dr, opl, ok_trace, ok_pass = m.getRayInfo(int(n))
        return (np.asarray(pos, dtype=float), np.asarray(dr, dtype=float), np.asarray(opl, dtype=float).reshape(-1),
                np.asarray(ok_trace, dtype=bool).reshape(-1), np.asarray(ok_pass, dtype=bool).reshape(-1))

    # --------------------------------------------------------------------------------------------------------
    def build(self, path="", *, validate=True, init=True, check=False):
        """TEL 658 to 705: emit the prescription, write it, validate it by loading it into the engine; return its
        path and set `spec['rx_path']`.  `path=''` writes a new temporary file (suffix `.in`) at every call and
        leaves it.  An N-mirror layout is resolved first when `elt` is empty.

        `init=True` (MATLAB: `macos.init(model_size)`): the engine is put at `spec['model_size']`, started if
        this process has not started it and re-initialized otherwise, as MATLAB does at every build.  The size
        matters: traced rays do not depend on it (the grid is the deck's `nGridpts`), but the engine's DRAWN fans
        do (65 rays at 128, 101 at 256), and `check_clipping`, `set_offaxis` and `realize_apertures` read those.
        At an unchanged size the engine's `init` keeps the loaded deck, the stop and the modes (it zeroes its
        work arrays only); the load that follows is what replaces the deck and the stop.  `init=False` uses the
        engine as it is, at whatever size it has (RuntimeError if it was never started).

        A deck the engine refuses: the binding's own exception comes through, as MATLAB's `load_rx` lets its own
        error out; `DesignError('macos:design:Telescope:loadFailed')` only when the load returns and no deck is
        loaded.  `rx_path` is not set in either case.
        `check=True` runs `check_clipping` after the load and warns (`DesignWarning`, identifier
        `macos:design:Telescope:clipping`) when a body stands in a beam that is not its own.  `check` does nothing
        when `validate` is False."""
        if self.is_nmirror_() and ("elt" not in self._spec or len(self._spec["elt"]) == 0):
            self.resolve_nmirror_()                               # derive layout + conics once
        txt = self.emit_()
        path = os.fspath(path)
        if len(path) == 0:                                        # MATLAB: [tempname '.in']
            fd, path = tempfile.mkstemp(suffix=".in")
            os.close(fd)
        try:
            fh = open(path, "wb")
        except OSError:
            raise DesignError("macos:design:Telescope:write", "cannot open %s" % path)
        with fh:
            fh.write(txt.encode("utf-8"))                         # bytes: no newline translation
        if validate:
            if init:
                if session.size() is None:
                    m = session.macos(self._spec["model_size"])   # starts the engine at that size
                else:
                    session.restart(self._spec["model_size"])     # MATLAB's macos.init(model_size) at every build
                    m = session.engine()
            else:
                m = session.engine()
            with session.quiet():
                m.load(path)                                      # a refused deck: the binding's own exception
            if not self.has_rx_():
                raise DesignError("macos:design:Telescope:loadFailed",
                                  "emitted Rx failed to load via SMACOS: %s" % path)
            if check:
                rep = self.check_clipping(noload=True, quiet=True)
                if not all(r["ok"] for r in rep):
                    bad = [r["name"] for r in rep if not r["ok"]]
                    warnings.warn(DesignWarning(
                        "macos:design:Telescope:clipping",
                        "layout has body-in-beam / vignetting conflicts at: %s  (run check_clipping() for the "
                        "report)" % ", ".join(bad)))
        self._spec["rx_path"] = path
        return path

    # --------------------------------------------------------------------------------------------------------
    def ensure_loaded_(self):
        """TEL 2950 to 2957: make sure the CURRENT design is loaded in the engine."""
        if not self.has_rx_():
            self.build()
        else:
            self.build("", init=False)

    def restore_trace_field_(self, saved):
        """TEL 3207 to 3219: undo the transient per-field-point source re-pointing and re-emit and reload the
        nominal design.  `saved` is the earlier `trace_field` (rad) or `None` (MATLAB's `[]`)."""
        if saved is None or np.size(saved) == 0:
            if "trace_field" in self._spec:
                del self._spec["trace_field"]
        else:
            self._spec["trace_field"] = np.array(saved, dtype=float).reshape(-1)
        self.build("", init=False)

    def trace_at_field(self, fxy=None):
        """TEL 2024 to 2053: re-emit, reload and trace the design at one field OFFSET `fxy = [thx, thy]` (rad, about
        any field bias); the chief ray is re-aimed.  `None` or `[]` (MATLAB's `[]`) restores the nominal field
        (and re-traces).  Traces to the last element."""
        f = None if fxy is None else np.asarray(fxy, dtype=float)
        if f is None or f.size == 0:
            self.restore_trace_field_(None)                       # rebuilds nominal
        else:
            if f.size != 2:
                raise DesignError("macos:design:Telescope:trace_at_field:fxy",
                                  "fxy must be [thx thy] (rad) or [] for nominal.")
            f = f.reshape(-1)
            by = 0.0
            if "field_bias" in self._spec:
                by = self._spec["field_bias"]
            self._spec["trace_field"] = np.array([f[0], by + f[1]], dtype=float)
            self.build("", init=False)
        self._trace_(len(self._spec["elt"]))

    def ray_bundle(self, *, fields=None):
        """TEL 1961 to 2022: the position of EVERY grid ray at EVERY element, per field point.  `fields` is N x 2
        (rad offsets about the bias; default [[0, 0]]).  Returns a dict: `nelt` (int); `fields` (N x 2); `pos`
        (list of N arrays, 3 x nray x nelt, metres, global); `ok` (list of N bool arrays, nray x nelt, traced AND
        passed); `pup` (2 x nray: the entrance footprint centred on its mean and normalized to its largest
        radius; unitless); `nray` (int)."""
        fields = _fields_nx2([[0.0, 0.0]] if fields is None else fields, "fields")
        self.ensure_loaded_()
        nE = len(self._spec["elt"])
        nF = fields.shape[0]
        B = {"nelt": nE, "fields": fields, "pos": [None] * nF, "ok": [None] * nF}
        for f in range(nF):
            fxy = fields[f]
            moved = bool(np.any(np.abs(fxy) > 1e-15))
            if moved:
                self.trace_at_field(fxy)
            n_rays, _ = self._trace_(1)
            pos, _dr, _opl, ok_trace, ok_pass = self._ray_info_(n_rays)
            nR = pos.shape[1]
            P = np.full((3, nR, nE), np.nan)
            OK = np.zeros((nR, nE), dtype=bool)
            P[:, :, 0] = pos
            OK[:, 0] = ok_trace & ok_pass
            if f == 0:
                # pupil coords from the entrance footprint (elt 1), centred on its mean (mlab.rowsum: MATLAB mean(.., 2), as
                # above), normalized to the largest radius
                ok1 = OK[:, 0]
                nok = int(np.count_nonzero(ok1))
                c = np.array([rowsum(pos[0, ok1]) / nok, rowsum(pos[1, ok1]) / nok])      # mean(pos(1:2, ok), 2)
                q = pos[0:2, :] - c.reshape(2, 1)
                mx = float(np.max(ml_hypot(q[0, ok1], q[1, ok1])))          # max(hypot(q(1,OK), q(2,OK)))
                B["pup"] = q / mx
                B["nray"] = nR
            for k in range(2, nE + 1):
                self._trace_(k)
                pos, _dr, _opl, ok_trace, ok_pass = self._ray_info_(nR)
                P[:, :, k - 1] = pos
                OK[:, k - 1] = ok_trace & ok_pass
            B["pos"][f] = P
            B["ok"][f] = OK
            if moved:
                self.trace_at_field(None)
        return B

    def image_points(self, F):
        """TEL 2055 to 2090: where each field's chief ray (ray 1) meets the last element: the design as it stands
        at each field OFFSET in `F` (K x 2, rad, about any field bias).  Returns 3 x K, global metres, NaN for a
        field whose chief ray is lost.  The design's own field is restored."""
        F = _fields_nx2(F, "F")
        if self.is_nmirror_() and ("elt" not in self._spec or len(self._spec["elt"]) == 0):
            self.resolve_nmirror_()                               # layout not resolved yet
        saved = None
        if "trace_field" in self._spec:
            saved = np.array(self._spec["trace_field"], dtype=float)
        by = 0.0
        if "field_bias" in self._spec:
            by = self._spec["field_bias"]
        nE = len(self._spec["elt"])
        T = np.full((3, F.shape[0]), np.nan)
        for j in range(F.shape[0]):
            self._spec["trace_field"] = np.array([F[j, 0], by + F[j, 1]], dtype=float)
            self.build("", init=False)
            n_rays, _ = self._trace_(nE)
            pos, _dr, _opl, ok_trace, ok_pass = self._ray_info_(n_rays)
            if ok_trace[0] and ok_pass[0]:
                T[:, j] = pos[:, 0]
        self.restore_trace_field_(saved)
        return T

    def center_focal_plane(self):
        """TEL 340 to 373: move the focal-plane body (the LAST element of kind FocalPlane) to the traced beam
        centroid at it (engine-truth global landings of the rays that traced and passed).  Returns the offset
        applied (m, a float).  Leaves a full trace behind."""
        self.ensure_loaded_()
        e = self._spec["elt"]
        nE = len(e)
        fk = None
        for i, el in enumerate(e):
            if el["kind"] == "FocalPlane":
                fk = i + 1                                        # MATLAB's find(..., 1, 'last'), 1-based
        if fk is None:
            raise DesignError("macos:design:Telescope:center_fp:none", "no FocalPlane element.")
        n_rays, _ = self._trace_(fk)
        pos, _dr, _opl, ok_trace, ok_pass = self._ray_info_(n_rays)
        ok = ok_trace & ok_pass
        if not bool(np.any(ok)):
            raise DesignError("macos:design:Telescope:center_fp:trace", "no rays reach the focal plane.")
        nok = int(np.count_nonzero(ok))
        ctr = np.array([rowsum(pos[i, ok]) / nok for i in range(3)])      # mean(pos(:, ok), 2)
        old = np.asarray(e[fk - 1]["Vpt"], dtype=float).reshape(-1)
        d = norm3(ctr - old)
        self._spec["elt"][fk - 1]["Vpt"] = ctr.copy()
        self._trace_(nE)                                          # leave a full trace behind
        return float(d)

    def exit_chief_(self, ielt, fxy):
        """TEL 3221 to 3233: the chief ray's position (3,) and unit direction (3,) AT element `ielt` (MATLAB's
        1-based number) for a field OFFSET `fxy` (rad, about any field bias).  Ray 1 of the grid is the chief;
        the direction is where it is going (get_ray_info), normalized.  Re-emits the deck per field."""
        self.trace_at_field(fxy)
        n_rays, _ = self._trace_(ielt)
        pos, dr, _opl, _okt, _okp = self._ray_info_(n_rays)
        p = pos[:, 0].copy()
        d = dr[:, 0].copy()
        n = norm3(d)
        d = np.array([d[0] / n, d[1] / n, d[2] / n])
        return p, d
