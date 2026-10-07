"""Linearized gravity-gradient model (Rev C eq. 2-7), with B aligned to LVLH at equilibrium:
x = roll (along-track), y = pitch (negative orbit normal), z = yaw (boom, nadir)."""
from __future__ import annotations

import numpy as np


def sigmas(I):
    Ix, Iy, Iz = np.diag(I)
    return (Iy - Iz) / Ix, (Ix - Iz) / Iy, (Iy - Ix) / Iz


def frequencies(I, n):
    """Return pitch angular frequency and the two roll/yaw angular frequencies (rad/s)."""
    s1, s2, s3 = sigmas(I)
    w_pitch = n * np.sqrt(3 * s2) if s2 > 0 else float("nan")
    b = (1 + 3 * s1 + s1 * s3) * n * n
    c = 4 * s1 * s3 * n**4
    roots = np.roots([1.0, b, c])            # in s^2
    w_ry = np.sort(np.sqrt(np.clip(-roots.real, 0, None)))
    return w_pitch, w_ry


def stability(I):
    s1, s2, s3 = sigmas(I)
    pitch_ok = s2 > 0
    ry_ok = (s1 * s3 > 0) and (1 + 3 * s1 + s1 * s3 > 4 * np.sqrt(abs(s1 * s3)))
    Ix, Iy, Iz = np.diag(I)
    region = "Lagrange" if (Iy > Ix > Iz) else ("DeBra-Delp candidate" if (pitch_ok and ry_ok) else "not strictly stable")
    if abs(s3) < 1e-9:
        region = "marginal (sigma3 = 0: no yaw stiffness)"
    return {"sigma1": s1, "sigma2": s2, "sigma3": s3, "pitch_stable": bool(pitch_ok),
            "roll_yaw_stable": bool(ry_ok), "region": region}
