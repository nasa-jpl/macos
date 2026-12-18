"""
PROPER-only sanity check: a diffraction-limited circular pupil brought
to an on-axis focus gives a centered Airy pattern at the expected
sampling.

The macos-vs-PROPER comparisons are in the Cassegrain far-field and
coronagraph suites of this folder; this file checks only that the
PROPER side of the harness runs.
"""
from __future__ import absolute_import

import numpy as np
import pytest

from .geometries.circular_pupil_focus import DEFAULT, proper_run

pytestmark = pytest.mark.proper_compare


def test_proper_circular_psf_runs():
    """Sanity check: PROPER produces a non-degenerate Airy PSF."""
    intensity, sampling = proper_run(DEFAULT)

    assert intensity.ndim == 2
    assert intensity.shape == (DEFAULT.grid_n, DEFAULT.grid_n)
    assert np.all(np.isfinite(intensity))
    assert intensity.max() > 0
    # PSF peak should sit at the array center (within 1 pixel)
    peak = np.unravel_index(np.argmax(intensity), intensity.shape)
    center = (DEFAULT.grid_n // 2, DEFAULT.grid_n // 2)
    assert abs(peak[0] - center[0]) <= 1
    assert abs(peak[1] - center[1]) <= 1
    # Sampling at the focal plane: roughly lambda * F / grid_size_at_pupil
    expected = DEFAULT.wavelength_m * DEFAULT.focal_length_m / DEFAULT.grid_size_m
    assert np.isclose(sampling, expected, rtol=0.1), \
        f"focal-plane sampling {sampling:.3e} vs expected {expected:.3e}"
