"""calib_set_beam_pos_fov: set and clear the per-field beam position targets.

The compiled wrapper takes the 3 x n array alone (n is read from its shape), and the
binding used to pass the count as a second argument too, so every call raised TypeError.
There is no getter; the engine writes the targets back as ``OptBeamPosFov=`` rows when the
Rx is saved with a beam-position row on, so the set values are read from a saved Rx.
Rx_AsphCalib.in: a meter paraboloid and its focal plane (element 2).
"""
import numpy as np
import pytest
from context import pymacos as m
from context import rx_path


def _pos_fov_rows(tmp_path):
    out = tmp_path / 'saved'
    m.save(out)
    rows = []
    for line in (tmp_path / 'saved.in').read_text().splitlines():
        if line.strip().startswith('OptBeamPosFov='):
            rows.append([float(v) for v in line.split('=')[1].split()])
    return np.array(rows)


def test_set_and_clear_the_per_field_beam_positions(tmp_path):
    m.init(128)
    m.load(str(rx_path('Rx_AsphCalib.in')))
    m.calib_set_beam('pos', 2, target=[0.0, 0.0, 0.0])
    want = np.array([[1e-3, 2e-3, 3e-3], [4e-3, 5e-3, 6e-3]])      # field 1, field 2: one row each
    try:
        m.calib_set_beam_pos_fov(want.T)                            # 3 x n
        np.testing.assert_allclose(_pos_fov_rows(tmp_path), want, rtol=1e-12)
        m.calib_set_beam_pos_fov(want)                              # n x 3 gives the same table
        np.testing.assert_allclose(_pos_fov_rows(tmp_path), want, rtol=1e-12)
        m.calib_set_beam_pos_fov([])                                # an empty pos clears it
        assert _pos_fov_rows(tmp_path).size == 0
    finally:
        m.calib_set_beam_pos_fov([])


def test_more_than_twelve_fields_is_refused():
    m.init(128)
    m.load(str(rx_path('Rx_AsphCalib.in')))
    with pytest.raises(ValueError):
        m.calib_set_beam_pos_fov(np.zeros((3, 13)))
