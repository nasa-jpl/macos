"""Ports of macos.design.field_grid, field_cross and field_ring: sets of field points.

Every function returns an array (m, 2) of (thx, thy) field angles in RADIANS.  `fov` and `radius` are half-fields in
radians by default; with units='arcmin' they are read in arcmin and still returned in radians."""
import math

import numpy as np

from .mlab import linspace
from .mlmath import cos as ml_cos, sin as ml_sin


def _pos_scalar(x, name):
    if np.ndim(x) != 0 or not float(x) > 0:
        raise ValueError(f"{name} must be a positive scalar")
    return float(x)


def _int_arg(x, name, minimum):
    """MATLAB {mustBeInteger, mustBePositive (minimum 1) or mustBeNonnegative (minimum 0)}."""
    if np.ndim(x) != 0 or not float(x) == round(float(x)) or float(x) < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")
    return int(round(float(x)))


def _units(units):
    if units not in ('rad', 'arcmin'):
        raise ValueError("units must be 'rad' or 'arcmin'")
    return units


def field_grid(fov, n=3, origin=True, units='rad'):
    """Port of +macos/+design/field_grid.m.  n x n grid of (thx, thy) field points spanning [-fov, +fov] in both
    axes (an (n*n, 2) array, radians); fov is a half-field (radians, or arcmin when units='arcmin').  Row order is
    MATLAB's meshgrid column order: thx changes slowest.  origin=False drops the (0, 0) center."""
    fov = _pos_scalar(fov, "fov")
    n = _int_arg(n, "n", 1)
    units = _units(units)
    if units == 'arcmin':
        fov = fov / 60 * (math.pi / 180)
    a = linspace(-fov, fov, n)
    X, Y = np.meshgrid(a, a)
    F = np.column_stack([X.ravel(order='F'), Y.ravel(order='F')])
    if not origin:
        F = F[np.any(np.abs(F) > 1e-12, axis=1), :]  # drop the (0,0) center
    return F


def field_cross(fov, n=5, origin=True, units='rad'):
    """Port of +macos/+design/field_cross.m.  Field-angle cross: n samples along x then n along y through the
    origin, spanning [-fov, +fov] (radians; arcmin input with units='arcmin'); the shared center appears once
    (first met).  origin=False drops the (0, 0) center.  Returns an (m, 2) array."""
    fov = _pos_scalar(fov, "fov")
    n = _int_arg(n, "n", 1)
    units = _units(units)
    if units == 'arcmin':
        fov = fov / 60 * (math.pi / 180)
    a = linspace(-fov, fov, n)
    F = np.vstack([np.column_stack([a, np.zeros(n)]), np.column_stack([np.zeros(n), a])])
    seen = set()
    keep = []
    for row in F:                                   # unique(F, 'rows', 'stable')
        key = (float(row[0]), float(row[1]))
        if key not in seen:
            seen.add(key)
            keep.append(row)
    F = np.array(keep).reshape(-1, 2)
    if not origin:
        F = F[np.any(np.abs(F) > 1e-12, axis=1), :]  # drop the (0,0) center
    return F


def field_ring(radius, n=8, inner=0.5, n_inner=2, units='rad'):
    """Port of +macos/+design/field_ring.m.  Ring of n equally spaced azimuths at the field radius (radians, or
    arcmin when units='arcmin'), then an inner ring of n_inner azimuths at inner*radius (inner = 0 or n_inner = 0
    skips it).  The (0, 0) center is not included.  Returns an (m, 2) array of radians."""
    radius = _pos_scalar(radius, "radius")
    n = _int_arg(n, "n", 1)
    if np.ndim(inner) != 0 or not float(inner) >= 0:
        raise ValueError("inner must be a nonnegative scalar")
    inner = float(inner)
    n_inner = _int_arg(n_inner, "n_inner", 0)
    units = _units(units)
    if units == 'arcmin':
        radius = radius / 60 * (math.pi / 180)
    az = np.arange(n) * (2 * math.pi / n)
    F = radius * np.column_stack([ml_cos(az), ml_sin(az)])
    if inner > 0 and n_inner > 0:
        azi = np.arange(n_inner) * (2 * math.pi / n_inner)
        F = np.vstack([F, inner * radius * np.column_stack([ml_cos(azi), ml_sin(azi)])])
    return F
