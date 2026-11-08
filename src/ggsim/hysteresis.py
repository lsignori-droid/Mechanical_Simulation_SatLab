"""Flatley-Henretty hysteresis-rod model (NASA CP-3299, 1995), v0.6.

Limiting loop: B_lim(H) = (2 Bs / pi) atan(k (H -/+ Hc)), k = tan(pi Br / (2 Bs)) / Hc
(minus for the branch traced while H rises, plus while it falls). Inside the loop the flux density moves
with slope dB/dH = ((B - B_other) / (B_this - B_other))^2 dB_this/dH, so a reversal starts flat and joins the
limiting branch, which traces minor loops when the rod is not driven to saturation (CubeSat rods usually are not).
Rod dipole m = B V / mu0 along the rod axis.
"""
from __future__ import annotations

import numpy as np

MU0 = 4e-7 * np.pi


def k_param(Hc, Br, Bs):
    return np.tan(np.pi * Br / (2 * Bs)) / Hc


def dB_dt(B, H, Hd, Hc, Bs, k):
    f = lambda x: (2 * Bs / np.pi) * np.arctan(k * x)
    fp = lambda x: (2 * Bs / np.pi) * k / (1 + (k * x) ** 2)
    Bup, Bdn = f(H - Hc), f(H + Hc)
    up = Hd >= 0
    num = np.where(up, B - Bdn, B - Bup)
    den = np.where(up, Bup - Bdn, Bdn - Bup)
    den = np.where(np.abs(den) < 1e-15, 1e-15, den)
    ratio = np.clip(num / den, 0.0, 1.0)
    return ratio**2 * np.where(up, fp(H - Hc), fp(H + Hc)) * Hd


def loop(H_amp, Hc=12.0, Br=0.004, Bs=0.025, cycles=3, n=4000):
    """B(H) response to a sinusoidal field; returns H, B and the energy dissipated per unit volume per cycle (J/m^3)."""
    from scipy.integrate import solve_ivp
    k = k_param(Hc, Br, Bs)
    w = 2 * np.pi
    Hf = lambda t: H_amp * np.sin(w * t)
    Hdf = lambda t: H_amp * w * np.cos(w * t)
    sol = solve_ivp(lambda t, y: dB_dt(y, Hf(t), Hdf(t), Hc, Bs, k), (0, cycles), [0.0], max_step=1.0 / n * cycles,
                    rtol=1e-9, atol=1e-12, dense_output=True)
    t = np.linspace(cycles - 1, cycles, n)
    H, B = Hf(t), sol.sol(t)[0]
    E = -np.trapezoid(H, B) if hasattr(np, "trapezoid") else -np.trapz(H, B)     # closed-loop area of H dB
    return H, B, abs(E)
