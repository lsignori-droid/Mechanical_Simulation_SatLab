"""Circular two-body orbit (P1). J2 and eccentric orbits are phase P3."""
from __future__ import annotations

import numpy as np

MU = 3.986004418e14   # m^3/s^2
RE = 6378.137e3       # m


class CircularOrbit:
    def __init__(self, alt_km: float, inc_deg: float, raan_deg: float = 0.0, u0_deg: float = 0.0):
        self.r = RE + alt_km * 1e3
        self.n = np.sqrt(MU / self.r**3)
        self.v = self.n * self.r
        self.period = 2 * np.pi / self.n
        i, O = np.radians(inc_deg), np.radians(raan_deg)
        self.u0 = np.radians(u0_deg)
        # perifocal-like basis: P toward the ascending node, Q 90 deg ahead in the orbit plane
        self.P = np.array([np.cos(O), np.sin(O), 0.0])
        self.Q = np.array([-np.sin(O) * np.cos(i), np.cos(O) * np.cos(i), np.sin(i)])

    def state(self, t: float):
        u = self.u0 + self.n * t
        r = self.r * (np.cos(u) * self.P + np.sin(u) * self.Q)
        v = self.v * (-np.sin(u) * self.P + np.cos(u) * self.Q)
        return r, v
