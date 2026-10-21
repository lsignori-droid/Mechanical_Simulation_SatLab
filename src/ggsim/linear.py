"""Linearized gravity-gradient model (Rev C eq. 2-7), with B aligned to LVLH at equilibrium:
x = roll (along-track), y = pitch (negative orbit normal), z = yaw (boom, nadir).

The equations need the inertia expressed in the equilibrium frame. With axes="principal" (the default)
the inertia is diagonalized first and its principal axes are assigned to the equilibrium a passive
gravity-gradient satellite settles into: largest moment on the orbit normal (pitch), smallest on the
local vertical (yaw), the middle one along-track (roll). That is the Lagrange configuration, which
is always stable when the three moments differ. Products of inertia are therefore accounted for.
With axes="body" the diagonal of I is used as given (body x, y, z = roll, pitch, yaw), which is what
a test of a specific mounted orientation needs.
"""
from __future__ import annotations

import numpy as np


def equilibrium_inertia(I, axes="principal"):
    """Return (Ix, Iy, Iz) = (roll, pitch, yaw) moments for the chosen axis convention."""
    I = np.asarray(I, float)
    if axes == "body":
        return tuple(np.diag(I))
    if axes != "principal":
        raise ValueError("axes must be 'principal' or 'body'")
    lam = np.sort(np.linalg.eigvalsh(0.5 * (I + I.T)))     # ascending
    return float(lam[1]), float(lam[2]), float(lam[0])


def sigmas(I, axes="principal"):
    Ix, Iy, Iz = equilibrium_inertia(I, axes)
    return (Iy - Iz) / Ix, (Ix - Iz) / Iy, (Iy - Ix) / Iz


def frequencies(I, n, axes="principal"):
    """Return pitch angular frequency and the two roll/yaw angular frequencies (rad/s).

    Unstable or marginal motion is returned as NaN instead of a frequency: pitch when sigma2 <= 0,
    roll/yaw when the characteristic roots in s^2 are complex or positive (growing motion)."""
    s1, s2, s3 = sigmas(I, axes)
    w_pitch = n * np.sqrt(3 * s2) if s2 > 0 else float("nan")
    b = (1 + 3 * s1 + s1 * s3) * n * n
    c = 4 * s1 * s3 * n**4
    roots = np.roots([1.0, b, c])            # in s^2; stable oscillation needs both real and negative
    scale = max(abs(b), abs(c) ** 0.5, 1e-300)
    if np.any(np.abs(roots.imag) > 1e-9 * scale) or np.any(roots.real > 1e-12 * scale):
        return w_pitch, np.array([float("nan"), float("nan")])
    w_ry = np.sort(np.sqrt(np.clip(-roots.real, 0.0, None)))    # a zero root = neutral (thin rod yaw)
    return w_pitch, w_ry


def stability(I, axes="principal"):
    s1, s2, s3 = sigmas(I, axes)
    pitch_ok = s2 > 0
    ry_ok = (s1 * s3 > 0) and (1 + 3 * s1 + s1 * s3 > 4 * np.sqrt(abs(s1 * s3)))
    Ix, Iy, Iz = equilibrium_inertia(I, axes)
    region = "Lagrange" if (Iy > Ix > Iz) else ("DeBra-Delp candidate" if (pitch_ok and ry_ok) else "not strictly stable")
    if abs(s3) < 1e-9:
        region = "marginal (sigma3 = 0: no yaw stiffness)"
    out = {"sigma1": s1, "sigma2": s2, "sigma3": s3, "pitch_stable": bool(pitch_ok),
           "roll_yaw_stable": bool(ry_ok), "region": region, "axes": axes}
    if axes == "principal":
        lam, vec = np.linalg.eigh(0.5 * (np.asarray(I, float) + np.asarray(I, float).T))
        # body axis closest to each equilibrium direction: roll = middle, pitch = largest, yaw = smallest
        names = "xyz"
        pick = lambda v: ("+" if v[np.argmax(np.abs(v))] > 0 else "-") + names[int(np.argmax(np.abs(v)))]
        out["pitch_axis_body"] = pick(vec[:, 2])
        out["yaw_axis_body"] = pick(vec[:, 0])
    return out


# ---- v0.5: quick planar checks ported from Mechanical_Simulation_SatLab/gg_sim.py ----------------
def gg_pitch_stiffness(I, n, axes="principal"):
    """1.5 n^2 (Ix - Iz): the gravity-gradient pitch torque is this times sin(2 theta)."""
    Ix, Iy, Iz = equilibrium_inertia(I, axes)
    return 1.5 * n * n * (Ix - Iz)


def static_offset_deg(I, n, T, axes="principal"):
    """Steady pitch tilt (deg) at which gravity gradient balances a constant torque T (N m).

    NaN when T exceeds the largest restoring torque (the boom cannot hold against it)."""
    ratio = T / gg_pitch_stiffness(I, n, axes)
    return float(np.degrees(0.5 * np.arcsin(ratio))) if abs(ratio) < 1.0 else float("nan")


def pitch_1dof(I, n, theta0_deg=5.0, thetadot0_degps=0.0, T_const=0.0, damping=0.0, t_end=None,
               dt_out=10.0, axes="principal"):
    """Planar pitch libration: Iy th'' = -1.5 n^2 (Ix - Iz) sin(2 th) + T_const - c th'.

    A fast check of the full model's pitch period and of static offsets; returns t (s), theta and
    omega (deg, deg/s)."""
    from scipy.integrate import solve_ivp
    Ix, Iy, Iz = equilibrium_inertia(I, axes)
    k = gg_pitch_stiffness(I, n, axes)
    t_end = 3 * 2 * np.pi / n if t_end is None else t_end

    def f(t, s):
        return [s[1], (-k * np.sin(2 * s[0]) + T_const - damping * s[1]) / Iy]

    t_eval = np.arange(0.0, t_end, dt_out)
    sol = solve_ivp(f, (0.0, t_end), [np.radians(theta0_deg), np.radians(thetadot0_degps)],
                    t_eval=t_eval, rtol=1e-10, atol=1e-12)
    return {"t": sol.t, "theta": np.degrees(sol.y[0]), "omega": np.degrees(sol.y[1])}
