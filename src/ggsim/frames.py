"""Quaternions, direction cosines, LVLH frame, Euler 3-2-1 and boom tilt.

Conventions
- Quaternion q = [w, x, y, z] (scalar first), Hamilton product.
- q_IB rotates bus-frame vectors into the inertial frame: v_I = C(q_IB) v_B.
- LVLH (L): x along velocity, z toward nadir, y = z cross x (negative orbit normal).
- C_AB maps components in B to components in A.
"""
from __future__ import annotations

import numpy as np


def cross3(a, b):
    """Fast cross product for 3-vectors (np.cross has large per-call overhead)."""
    return np.array([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]])


def cross_rows(a, b):
    """Row-wise cross product of (n, 3) arrays."""
    return np.stack([a[:, 1] * b[:, 2] - a[:, 2] * b[:, 1], a[:, 2] * b[:, 0] - a[:, 0] * b[:, 2],
                     a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]], axis=1)


def qmul(p, q):
    pw, px, py, pz = p
    qw, qx, qy, qz = q
    return np.array([
        pw * qw - px * qx - py * qy - pz * qz,
        pw * qx + px * qw + py * qz - pz * qy,
        pw * qy - px * qz + py * qw + pz * qx,
        pw * qz + px * qy - py * qx + pz * qw,
    ])


def qnorm(q):
    return q / np.linalg.norm(q)


def q_to_dcm(q):
    """DCM C such that v_I = C @ v_B for q = q_IB."""
    w, x, y, z = q / np.linalg.norm(q)
    return np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
        [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
        [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
    ])


def dcm_to_q(C):
    """Inverse of q_to_dcm (Shepperd's method)."""
    tr = np.trace(C)
    K = np.array([tr, C[0, 0], C[1, 1], C[2, 2]])
    i = int(np.argmax(K))
    if i == 0:
        w = 0.5 * np.sqrt(1 + tr)
        x, y, z = (C[2, 1] - C[1, 2]) / (4 * w), (C[0, 2] - C[2, 0]) / (4 * w), (C[1, 0] - C[0, 1]) / (4 * w)
    elif i == 1:
        x = 0.5 * np.sqrt(1 + 2 * C[0, 0] - tr)
        w, y, z = (C[2, 1] - C[1, 2]) / (4 * x), (C[0, 1] + C[1, 0]) / (4 * x), (C[0, 2] + C[2, 0]) / (4 * x)
    elif i == 2:
        y = 0.5 * np.sqrt(1 + 2 * C[1, 1] - tr)
        w, x, z = (C[0, 2] - C[2, 0]) / (4 * y), (C[0, 1] + C[1, 0]) / (4 * y), (C[1, 2] + C[2, 1]) / (4 * y)
    else:
        z = 0.5 * np.sqrt(1 + 2 * C[2, 2] - tr)
        w, x, y = (C[1, 0] - C[0, 1]) / (4 * z), (C[0, 2] + C[2, 0]) / (4 * z), (C[1, 2] + C[2, 1]) / (4 * z)
    q = np.array([w, x, y, z])
    return q if q[0] >= 0 else -q


def rot(axis: int, ang: float):
    """Frame-rotation DCM R_axis(ang): components in the old frame -> components in the rotated frame."""
    c, s = np.cos(ang), np.sin(ang)
    if axis == 0:
        return np.array([[1, 0, 0], [0, c, s], [0, -s, c]])
    if axis == 1:
        return np.array([[c, 0, -s], [0, 1, 0], [s, 0, c]])
    return np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])


def euler321_to_C_BL(yaw, pitch, roll):
    """C_BL (components in L -> components in B) for a 3-2-1 (yaw, pitch, roll) sequence."""
    return rot(0, roll) @ rot(1, pitch) @ rot(2, yaw)


def C_BL_to_euler321(C):
    """Return (yaw, pitch, roll) in radians from C_BL."""
    pitch = -np.arcsin(np.clip(C[0, 2], -1.0, 1.0))
    roll = np.arctan2(C[1, 2], C[2, 2])
    yaw = np.arctan2(C[0, 1], C[0, 0])
    return yaw, pitch, roll


def lvlh_dcm(r_I, v_I):
    """C_IL: columns are the LVLH unit vectors expressed in the inertial frame."""
    z = -r_I / np.linalg.norm(r_I)
    h = np.cross(r_I, v_I)
    y = -h / np.linalg.norm(h)
    x = np.cross(y, z)
    return np.column_stack([x, y, z])


def boom_tilt(C_BL):
    """Boom (+Z_B) tilt off the local vertical, azimuth in LVLH, and tip-to-nadir flag."""
    b_L = C_BL.T @ np.array([0.0, 0.0, 1.0])
    tilt = np.arccos(np.clip(abs(b_L[2]), 0.0, 1.0))
    azimuth = np.arctan2(b_L[1], b_L[0])
    return tilt, azimuth, bool(b_L[2] > 0.0)


def boom_components(C_BL):
    """Boom tilt split into the orbit plane (about LVLH y) and cross-track (about LVLH x), measured
    from whichever vertical (nadir or zenith) the tip is nearer. Independent of spin about the boom."""
    b = C_BL.T @ np.array([0.0, 0.0, 1.0])
    s = 1.0 if b[2] >= 0 else -1.0
    inplane = np.arctan2(s * b[0], s * b[2])
    cross = np.arcsin(np.clip(s * b[1], -1.0, 1.0))
    return inplane, cross
