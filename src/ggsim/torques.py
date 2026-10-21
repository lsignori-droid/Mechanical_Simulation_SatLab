"""External torque helpers: gravity gradient and solar radiation pressure (flat-plate boxes).

Drag and magnetic torques are assembled in dynamics.Model.torque_parts."""
from __future__ import annotations

import numpy as np

from .frames import cross3

from .orbit import MU


def gravity_gradient(r_B: np.ndarray, I: np.ndarray) -> np.ndarray:
    """Rev C eq. 1: T = 3 mu / r^3 * rhat x (I rhat), r_B = Earth-center-to-satellite vector in B."""
    r = np.linalg.norm(r_B)
    rh = r_B / r
    return 3.0 * MU / r**3 * cross3(rh, I @ rh)


def gg_potential_dalpha(r_B: np.ndarray, dI: np.ndarray) -> float:
    """d/d(alpha) of the gravity-gradient potential (mu / 2r^3)(3 rhat'I rhat - tr I) for a shape change."""
    r = np.linalg.norm(r_B)
    rh = r_B / r
    return MU / (2.0 * r**3) * (3.0 * rh @ dI @ rh - np.trace(dI))


_FACES = np.array([[1.0, 0, 0], [-1.0, 0, 0], [0, 1.0, 0], [0, -1.0, 0], [0, 0, 1.0], [0, 0, -1.0]])


def srp_box_forces(boxes, s_B, pressure, spec, diff):
    """Solar radiation pressure on the outer faces of axis-aligned boxes (v0.5, ported from gg_sim.py).

    boxes: iterable of (center_B, dims_B); s_B: unit vector to the Sun in B. Each lit face of area A and
    outward normal n feels F = -P A cos(th) [(1 - spec) s + 2 (spec cos(th) + diff / 3) n]
    (Wertz / Vallado flat plate; spec + diff <= 1, the rest absorbed). Faces shadowed by other boxes are
    not removed (no self-shadowing), as in gg_sim.py. Returns a list of (face_center_B, force_B).
    """
    out = []
    for c, d in boxes:
        c = np.asarray(c, float); d = np.asarray(d, float)
        areas = np.array([d[1] * d[2], d[1] * d[2], d[0] * d[2], d[0] * d[2], d[0] * d[1], d[0] * d[1]])
        for k in range(6):
            n = _FACES[k]
            ct = float(n @ s_B)
            if ct <= 0.0:
                continue
            F = -pressure * areas[k] * ct * ((1.0 - spec) * s_B + 2.0 * (spec * ct + diff / 3.0) * n)
            out.append((c + 0.5 * d * n, F))
    return out
