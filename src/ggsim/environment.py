"""Environment models used by the P3 torques: Earth magnetic field (tilted dipole rotating with the
Earth), atmospheric density (NRLMSIS 2.1 band-mean tables) and the co-rotating relative wind."""
from __future__ import annotations

import numpy as np

from .screening import rho as _rho

WE = 7.2921159e-5            # rad/s
M_EARTH = 7.7e22             # A m^2, dipole moment (~2025)
MU0_4PI = 1e-7


def dipole_axis_I(t, tilt_deg=11.0, lon0_deg=-72.0):
    """Unit vector of the geomagnetic north-pole direction in the inertial frame (rotates with Earth)."""
    tilt, lon = np.radians(tilt_deg), np.radians(lon0_deg) + WE * t
    return np.array([np.sin(tilt) * np.cos(lon), np.sin(tilt) * np.sin(lon), np.cos(tilt)])


def b_field_I(r_I, t, tilt_deg=11.0):
    """Tilted-dipole field (T) at inertial position r_I. Earth's dipole moment points to geographic south."""
    m = -M_EARTH * dipole_axis_I(t, tilt_deg)
    r = np.linalg.norm(r_I)
    rh = r_I / r
    return MU0_4PI * (3.0 * (m @ rh) * rh - m) / r**3


def density(alt_km, case="nominal"):
    return _rho(alt_km * 1e3, case)


def wind_I(r_I, v_I, corotation=True):
    """Velocity of the spacecraft relative to the atmosphere (inertial components)."""
    if not corotation:
        return v_I
    return v_I - np.cross(np.array([0.0, 0.0, WE]), r_I)
