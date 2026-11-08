"""Demonstrated reliability from pass/fail runs (v0.6).

Clopper-Pearson one-sided lower bound: with s successes in n independent runs, the reliability is at least
R_L with confidence C, where R_L = Beta^-1(1 - C; s, n - s + 1). With no failures this is the success-run
result R_L = (1 - C)^(1/n): 59 runs for 95/95, 299 for 99/95. Plain Monte Carlo (independent samples) is
needed for these statistics to hold; Latin hypercube samples are not independent.
"""
from __future__ import annotations

import math

from scipy.stats import beta


def lower_bound(n: int, s: int, conf: float = 0.95) -> float:
    if s <= 0:
        return 0.0
    if s >= n:
        return (1 - conf) ** (1.0 / n)
    return float(beta.ppf(1 - conf, s, n - s + 1))


def runs_needed(R: float, conf: float = 0.95) -> int:
    return int(math.ceil(math.log(1 - conf) / math.log(R)))
