"""External torques. P1 implements gravity gradient only; drag, magnetic and SRP are phase P3."""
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
