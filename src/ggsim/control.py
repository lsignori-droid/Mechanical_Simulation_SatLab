"""Magnetorquer attitude control (cross-product PD law) to hold the boom on the local vertical.

Magnetic-only control is weak and slow (torque only perpendicular to B), so the default gains are
low: gravity gradient supplies the stiffness and the magnetorquers mostly damp the swing.

Target frame T: LVLH with +Z_B toward zenith ("boom_up": the bottom of the bus faces Earth) or
toward nadir ("boom_down"). Desired torque tau = -Kp e - Kd w_rel; the magnetorquers can only make
torque perpendicular to B, so the commanded dipole is m = (B x tau) / |B|^2. If any axis exceeds m_max
the whole vector is scaled down so the largest axis equals m_max (this keeps its direction; v0.3 docs
said "clipped per axis", diagnostic G04). control.kd_boom_axis_mult (v0.6.2) sets the rate damping about the
boom as a multiple of the transverse damping.

Residual-dipole compensation: `control.dipole_comp_Am2` is the controller's estimate of the
spacecraft's residual dipole (from a ground measurement or in-flight estimation). It is subtracted
from every command before saturation, so a perfect estimate cancels the residual-dipole torque.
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
        # v0.6.2: damping about the boom (body z) scaled from the transverse axes instead of the boom's own small
        # inertia. The magnetorquers cannot make pure transverse torque (only torque normal to B), so the leftover
        # z torque spins the craft about the boom (seen up to 8 deg/s after deployment); None keeps the old gain.
        sm = ccfg.get("kd_boom_axis_mult")
        self.damp_z = sm is not None   # boom_axis law: damp the spin about the boom (v0.6.3), no stiffness about it
        if sm is not None:
            self.Kd[2, 2] = float(sm) * 0.5 * (self.Kd[0, 0] + self.Kd[1, 1])
        # v0.6.3: the same, but only once the boom is within near_tilt_deg of its target, so capture keeps the fast
        # pull-up and the spin about the boom is damped afterwards (it otherwise never dies out)
        self.Kd_near = None
        sn = ccfg.get("kd_boom_axis_mult_near")
        if sn is not None:
            self.Kd_near = self.Kd.copy()
            self.Kd_near[2, 2] = float(sn) * 0.5 * (self.Kd[0, 0] + self.Kd[1, 1])
        self.near = np.radians(float(ccfg.get("near_tilt_deg", 15.0)))
        flip = F.rot(0, np.pi) if ccfg["target"] == "boom_up" else np.eye(3)
        self.C_TL = F.rot(2, np.radians(ccfg["target_yaw_deg"])) @ flip   # yaw about the boom
        self.n = n
        self.law = ccfg["law"]
        self.up = ccfg["target"] == "boom_up"
        self.m_comp = np.asarray(ccfg.get("dipole_comp_Am2", [0.0, 0.0, 0.0]), float)

    def dipole(self, C_BL, w, B_B):
        w_rel = w - C_BL @ np.array([0.0, -self.n, 0.0])
        if self.law == "boom_axis":
            # point only the boom: rotate +Z_B toward the target vertical, damp the two transverse rates
            d = C_BL @ np.array([0.0, 0.0, -1.0 if self.up else 1.0])   # target direction in B
            zb = np.array([0.0, 0.0, 1.0])
            ax = F.cross3(zb, d)
            s_, c_ = np.linalg.norm(ax), zb @ d
            e = -(ax / s_) * np.arctan2(s_, c_) if s_ > 1e-12 else np.zeros(3)
            if not self.damp_z:   # without kd_boom_axis_mult the spin about the boom is left alone, as before
                w_rel = w_rel - np.array([0.0, 0.0, w_rel[2]])
        else:
            C_BT = C_BL @ self.C_TL.T
            q = F.dcm_to_q(C_BT.T)              # rotation from T to B, scalar first, q0 >= 0
            e = 2.0 * q[1:]                     # small-angle error vector (rad) in B
        Kd = self.Kd
        if self.Kd_near is not None:
            dz = C_BL @ np.array([0.0, 0.0, -1.0 if self.up else 1.0])
            if np.arccos(np.clip(dz[2], -1.0, 1.0)) < self.near:
                Kd = self.Kd_near
        tau = -self.Kp @ e - Kd @ w_rel
        b2 = B_B @ B_B
        if b2 <= 0:
            return np.zeros(3)
        m = F.cross3(B_B, tau) / b2 - self.m_comp
        peak = np.max(np.abs(m))
        if peak > self.m_max:
            m *= self.m_max / peak
        return m
