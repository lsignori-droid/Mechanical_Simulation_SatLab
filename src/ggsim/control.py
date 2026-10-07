"""Magnetorquer attitude control (cross-product PD law) to hold the boom on the local vertical.

Magnetic-only control is weak and slow (torque only perpendicular to B), so the default gains are
low: gravity gradient supplies the stiffness and the magnetorquers mostly damp the swing.

Target frame T: LVLH with +Z_B toward zenith ("boom_up": the bottom of the bus faces Earth) or
toward nadir ("boom_down"). Desired torque tau = -Kp e - Kd w_rel; the magnetorquers can only make
torque perpendicular to B, so the commanded dipole is m = (B x tau) / |B|^2, clipped to m_max per axis.
"""
from __future__ import annotations

import numpy as np

from . import frames as F


class MagnetorquerPD:
    def __init__(self, ccfg: dict, I_ref: np.ndarray, n: float):
        self.m_max = float(ccfg["m_max_Am2"])
        Id = np.diag(np.diag(I_ref))
        kp, kd = float(ccfg["kp_orbit_mult"]), float(ccfg["kd_orbit_mult"])
        self.Kp = Id * (kp * n) ** 2          # proportional: stiffness equal to a (kp n)^2 oscillator
        self.Kd = Id * (kd * n)               # derivative: rate damping time constant 1 / (kd n)
        flip = F.rot(0, np.pi) if ccfg["target"] == "boom_up" else np.eye(3)
        self.C_TL = F.rot(2, np.radians(ccfg["target_yaw_deg"])) @ flip   # yaw about the boom
        self.n = n
        self.law = ccfg["law"]
        self.up = ccfg["target"] == "boom_up"

    def dipole(self, C_BL, w, B_B):
        w_rel = w - C_BL @ np.array([0.0, -self.n, 0.0])
        if self.law == "boom_axis":
            # point only the boom: rotate +Z_B toward the target vertical, damp the two transverse rates
            d = C_BL @ np.array([0.0, 0.0, -1.0 if self.up else 1.0])   # target direction in B
            zb = np.array([0.0, 0.0, 1.0])
            ax = F.cross3(zb, d)
            s_, c_ = np.linalg.norm(ax), zb @ d
            e = -(ax / s_) * np.arctan2(s_, c_) if s_ > 1e-12 else np.zeros(3)
            w_rel = w_rel - np.array([0.0, 0.0, w_rel[2]])
        else:
            C_BT = C_BL @ self.C_TL.T
            q = F.dcm_to_q(C_BT.T)              # rotation from T to B, scalar first, q0 >= 0
            e = 2.0 * q[1:]                     # small-angle error vector (rad) in B
        tau = -self.Kp @ e - self.Kd @ w_rel
        b2 = B_B @ B_B
        if b2 <= 0:
            return np.zeros(3)
        m = F.cross3(B_B, tau) / b2
        peak = np.max(np.abs(m))
        if peak > self.m_max:
            m *= self.m_max / peak
        return m
