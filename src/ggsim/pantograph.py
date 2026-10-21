"""Pantograph (lazy-tongs) kinematics with the link angle alpha as the generalized coordinate.

Topology (Rev C, ACT-01): N identical stages in the pantograph plane (bus x-z plane before mount
tilt). Each stage has two links of length l crossing at their midpoints, at +alpha and -alpha
from the extension axis. Stage k spans z in [k h, (k+1) h] with h = l cos(alpha), measured from
the pantograph root. All "+alpha" links lie in one plane and all "-alpha" links in a parallel
plane offset out-of-plane by the link thickness. The actuator squeezes the two root pins together
(base-pin actuation); its coordinate is the root pin spacing x_act = l sin(alpha).
"""
from __future__ import annotations

import numpy as np


class Pantograph:
    def __init__(self, stages: int, link_len: float, link_w: float, link_t: float,
                 density: float, pin_mass: float = 0.0):
        self.N = int(stages)
        self.l = float(link_len)
        self.w = float(link_w)
        self.t = float(link_t)
        n_pins = 3 * self.N + 2
        self.m_link = density * link_len * link_w * link_t + pin_mass * n_pins / (2 * self.N)
        self.n_links = 2 * self.N
        self.mass = self.m_link * self.n_links

    # ---- scalar kinematics ----
    def length(self, a):
        return self.N * self.l * np.cos(a)

    def dlength(self, a):
        return -self.N * self.l * np.sin(a)

    def x_act(self, a):
        return self.l * np.sin(a)

    def dx_act(self, a):
        return self.l * np.cos(a)

    def alpha_for_length(self, L):
        return float(np.arccos(np.clip(L / (self.N * self.l), -1.0, 1.0)))

    def static_squeeze_force(self, a, F_tip):
        """Ideal frictionless base-pin squeeze force holding an axial tip load F_tip (eq. 12)."""
        return F_tip * (-self.dlength(a)) / self.dx_act(a)

    # ---- link geometry in the pantograph frame P (z = extension axis, origin at root) ----
    def links(self, a):
        """Return (centers [2N,3], unit axes [2N,3], spin sign [2N]) in frame P.

        Link spin about P's y axis relative to the bus is sign * alpha_dot."""
        h = self.l * np.cos(a)
        zc = (np.arange(self.N) + 0.5) * h
        centers = np.zeros((self.n_links, 3))
        centers[0::2, 2] = zc
        centers[1::2, 2] = zc
        e_plus = np.array([np.sin(a), 0.0, np.cos(a)])
        e_minus = np.array([-np.sin(a), 0.0, np.cos(a)])
        axes = np.zeros((self.n_links, 3))
        axes[0::2] = e_plus
        axes[1::2] = e_minus
        spin = np.empty(self.n_links)
        spin[0::2] = 1.0
        spin[1::2] = -1.0
        # out-of-plane layer offset for the two link planes
        centers[0::2, 1] = +0.5 * self.t
        centers[1::2, 1] = -0.5 * self.t
        return centers, axes, spin

    def link_center_rates(self, a):
        """d(center)/d(alpha) in frame P."""
        dh = -self.l * np.sin(a)
        dz = (np.arange(self.N) + 0.5) * dh
        out = np.zeros((self.n_links, 3))
        out[0::2, 2] = dz
        out[1::2, 2] = dz
        return out

    # ---- packaging (stowed) ----
    def min_stow_gap(self, a):
        """Perpendicular gap between parallel same-plane links of adjacent stages, minus link width."""
        return self.l * np.cos(a) * np.sin(a) - self.w


class QuinticProfile:
    """alpha(t) moving from a0 to a1 over [t0, t0 + T] with zero rate and acceleration at both ends."""

    def __init__(self, a0: float, a1: float, t0: float, T: float):
        self.a0, self.a1, self.t0, self.T = a0, a1, t0, T

    def __call__(self, t):
        T, d = self.T, self.a1 - self.a0
        tau = np.clip((t - self.t0) / T, 0.0, 1.0)
        inside = 0.0 < (t - self.t0) < T
        s = 10 * tau**3 - 15 * tau**4 + 6 * tau**5
        ds = (30 * tau**2 - 60 * tau**3 + 30 * tau**4) / T if inside else 0.0
        dds = (60 * tau - 180 * tau**2 + 120 * tau**3) / T**2 if inside else 0.0
        return self.a0 + d * s, d * ds, d * dds

    def active(self, t):
        return self.t0 < t < self.t0 + self.T


class FixedProfile:
    def __init__(self, a: float):
        self.a = a

    def __call__(self, t):
        return self.a, 0.0, 0.0

    def active(self, t):
        return False
