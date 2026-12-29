"""The exit-pupil step of the comparison runners: the Python counterpart of
`app/mmacos/design/runners/harvest_exit_pupil.m` (all of it, lines 33-88).

A harvest made with `reset_xp` reads each field's wavefront on the exit-pupil sphere the finder (FEX) placed for that
field's chief ray, and holds the sphere while the optics are poked.  The engine side of a comparison has to read on the same
sphere, so after each load of a prescription and before the baseline trace the runner calls `harvest_exit_pupil`: it
re-issues the aperture stop, so that the chief ray goes through it, and calls the finder once.  MATLAB's `run_compare.m`
calls it after the load of the poked deck (:259) and again after the load of the grid deck (:435).

`harvest_exit_pupil(m, ox, who, rx_path)` takes the engine binding `m` (as MATLAB passes its session), the harvest's stamps
`ox` (a dictionary: a channel dictionary of `compare.load_jac_compare`, or any dictionary with the keys below), the caller's
name `who` (the prefix of the warning identifier) and the path of the prescription just loaded.  The keys read, as the
harvest (MATLAB's `dw_multi_core.m:577-581`, or `run_sensitivities` here) stamps them:
  reset_xp         True | False | 'no-effect' (the finder moved the pupil of no field); missing or empty: no stamp
  reset_xp_method  'fex' (default) | 'pupil_find' | ...
  fex_axis         'chief' (default) | 'centroid'
  stop_elt         the explicit stop element the harvest set, or None / empty
  stop_obj_pos     the explicit stop object position (3 numbers), or None / empty; both empty: the deck's own `ApStop=`

It returns `how`, which says what was done, for the report:
  'finder'  the finder placed the sphere, on the harvest's axis
  'file'    the prescription's own sphere is used, because the harvest did not move it: `reset_xp` false, 'no-effect', or
            no stamp
  'file (...)'  the harvest moved it but this call could not: the harvest used pupil_find, or the finder found no pupil
            element or no stop here.  A `DesignWarning` with the identifier `<who>:exitPupil` says which; the comparison
            then mixes two spheres.

The stop is the harvest's (`stop_elt` or `stop_obj_pos`), else the prescription's own `ApStop=` line, resolved as
`app/mmacos/src/+macos/private/field_stop_reaim.m:22-50` resolves it (`sensitivities._deck_stop`, the resolution the harvest
itself uses).  `xp_text(how)` gives the report's words (run_compare.m:671-678)."""
import warnings

import numpy as np

from .. import session
from ..errors import DesignWarning
from .sensitivities import _deck_stop, _fex_failure


def _empty(v):
    return v is None or (hasattr(v, "__len__") and len(v) == 0) or (isinstance(v, np.ndarray) and v.size == 0)


def harvest_exit_pupil(m, ox, who, rx_path):
    """See the module docstring.  Returns `how`: 'finder' | 'file' | 'file (...)'."""
    how = "file"
    v = ox.get("reset_xp")
    if _empty(v):
        return how
    if isinstance(v, str):
        if v.lower() == "no-effect":                   # the harvest's finder wrote nothing
            return how
    elif not bool(v):
        return how
    meth = ox.get("reset_xp_method")
    meth = "fex" if _empty(meth) else str(meth)
    if meth == "pupil_find":
        how = "file (the harvest used pupil_find)"
        warnings.warn(DesignWarning(who + ":exitPupil", "%s: the harvest placed its exit pupil with pupil_find, which this "
                                    "runner does not repeat -- the engine side reads on the prescription's own sphere" % who))
        return how
    # the stop, re-issued as the harvest re-issued it for each field
    with session.quiet():
        if not _empty(ox.get("stop_elt")):
            m.stop(int(np.asarray(ox["stop_elt"]).ravel()[0]))
        elif not _empty(ox.get("stop_obj_pos")):
            p = [float(x) for x in np.asarray(ox["stop_obj_pos"], float).ravel()]
            m.stop_obj(p[0], p[1], p[2])
        else:
            with open(str(rx_path)) as fh:
                st = _deck_stop(fh.read())
            if st is not None:
                if st[0] == "obj":
                    m.stop_obj(*st[1])
                else:
                    m.stop(int(st[1]))
        ax = 0 if str(ox.get("fex_axis", "chief")) == "centroid" else 1     # the chief-ray axis
        m.modify()                                    # the loaded state, no cached trace
        try:
            m.fex(ax)
        except Exception as e:
            kind = _fex_failure(m)
            if kind is None:
                raise
            how = "file (the finder could not run here)"
            warnings.warn(DesignWarning(who + ":exitPupil", "%s: the harvest read on the exit pupil the finder placed, but "
                                        "the finder cannot run on this prescription (%s: %s) -- the engine side reads on the "
                                        "prescription's own sphere" % (who, kind, e)))
            return how
        m.modify()                                    # the moved sphere takes effect
    return "finder"


def xp_text(how):
    """The report's words for `harvest_exit_pupil`'s verdict (run_compare.m:671-678)."""
    if how == "finder":
        return "placed by the finder, as in the harvest"
    return "the prescription's own" + how[4:]
