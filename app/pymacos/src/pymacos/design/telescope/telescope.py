"""`Telescope`: the class a user imports.  Later slices of step D5 add their base classes here."""
from .apertures import TelescopeApertures
from .core import TelescopeCore
from .emit import TelescopeEmit
from .figures import TelescopeFigures
from .freeform import TelescopeFreeform
from .layout import TelescopeLayout
from .offaxis import TelescopeOffaxis
from .optimize import TelescopeOptimize
from .pupil import TelescopePupil
from .trace import TelescopeTrace


class Telescope(TelescopeFigures, TelescopeFreeform, TelescopeApertures, TelescopeOffaxis, TelescopeOptimize,
                TelescopePupil, TelescopeTrace, TelescopeEmit, TelescopeLayout, TelescopeCore):
    """macos.design.Telescope of the MATLAB library, ported in slices (see design/README.md, Step D5).

    Slice S1: a telescope's description: the constructor, the two-mirror families' first order, the methods that
    add mirrors, a focal plane, an afocal exit, folds and holes, the setters, the saved spec, and the two-mirror
    branch of `describe`.  No ray is traced and the engine is never started.

    Slice S2 (TelescopeLayout): the N-mirror layout (coaxial, tilted, afocal, flat folds) and its `describe`.

    Slice S3 (TelescopeEmit): the deck writer: `emit_`, `surf_frame_`, `save`.

    Slice S4 (TelescopeTrace): the engine: `build` (writes the deck and loads it), `ensure_loaded_`,
    `trace_at_field`, `ray_bundle`, `image_points`, `center_focal_plane`, `exit_chief_`.

    Slice S5 (TelescopePupil): the exit pupil and the wavefront: `add_pupil`, `wavefront`, `wavefront_rms`,
    `wavefront_open`, `wavefront_loaded`, `wavefront_close`, `align_exit_reference`, `exit_pupil`.

    Slice S6 (TelescopeOptimize): the multi-field solve by the engine's CALIB: `optimize`, with `enclosing_radius_`,
    `hold_image_`, `chief_at_detector_`, `image_moved_`.

    Slice S7 (TelescopeFreeform): `set_freeform`, `optimize_freeform` (the engine's CALIB on Zernike coefficients) and
    `optimize_aspheres` (a simplex search on even asphere terms).

    Slice S8 (TelescopeOffaxis): `check_clipping`, `set_offaxis` (with `clearance_solve_`, `probe_clearance_`,
    `clear_targets_`, `restore_decenter_`, `resolve_section_poles_`), `align_focal_plane`, and the `check` option
    of `build`.

    Slice S9 (TelescopeApertures): the clear apertures: `aperture_full_field`, `apply_full_field_apertures`,
    `realize_apertures`, `aperture_center`, `clear_realized_apertures`, `obs_frame_`.

    Slice S10 (TelescopeFigures): the figures: `diagram`, `view_layout`, `view_orthoviews`, `view_field_map`, drawn
    with matplotlib from a scene that the tests compare with MATLAB's."""
