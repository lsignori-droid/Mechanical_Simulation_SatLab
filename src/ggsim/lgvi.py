"""Lie group variational integrator (Lee, Leok and McClamroch 2005) for a rigid body in a circular orbit
under gravity gradient, v0.6. A reference for code-to-code verification of the conservative case only:
it keeps the attitude on SO(3) exactly and has bounded energy error, so long DOP853 runs can be checked
against it (Jacobi-integral drift, attitude after many orbits). Not used for production runs (no flex,
no deployment, no other torques).

Discrete equations (body angular momentum Pi = J w, attitude R = C_IB, step h, moment M from the potential):
  h (Pi_k + h/2 M_k)^ = F_k Jd - Jd F_k^T,  Jd = tr(J)/2 I - J      (solved for F_k with a Cayley/Newton step)
  R_{k+1} = R_k F_k
  Pi_{k+1} = F_k^T Pi_k + h/2 F_k^T M_k + h/2 M_{k+1}
"""
from __future__ import annotations

import numpy as np

from . import frames as F

MU = 3.986004418e14


def hat(v):
    return np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])


def gg_moment(R, r_I, J):
    r = np.linalg.norm(r_I)
    rb = R.T @ (r_I / r)
    return 3.0 * MU / r**3 * np.cross(rb, J @ rb)


def solve_F(g, J, tol=1e-15, it=30):
    """F in SO(3) with g^ = F Jd - Jd F^T, via the Cayley parameter f: F = (I + f^)(I - f^)^-1,
    which satisfies g + g x f + f (g . f) - 2 J f = 0 (Newton)."""
    f = np.linalg.solve(2 * J, g)        # first-order guess
    for _ in range(it):
        G = g + np.cross(g, f) + f * (g @ f) - 2 * J @ f
        dG = hat(g) + (g @ f) * np.eye(3) + np.outer(f, g) - 2 * J
        df = np.linalg.solve(dG, -G)
        f = f + df
        if np.linalg.norm(df) < tol * (1 + np.linalg.norm(f)):
            break
    fh = hat(f)
    return (np.eye(3) + fh) @ np.linalg.inv(np.eye(3) - fh)


def integrate(J, R0, w0, orbit, t_end, h):
    """Returns times, attitude matrices C_IB and body rates."""
    n = int(np.ceil(t_end / h))
    R, Pi = R0.copy(), J @ w0
    ts, Rs, ws = [0.0], [R.copy()], [w0.copy()]
    M = gg_moment(R, orbit.state(0.0)[0], J)
    for k in range(n):
        t = k * h
        Fk = solve_F(h * (Pi + 0.5 * h * M), J)
        R = R @ Fk
        M1 = gg_moment(R, orbit.state(t + h)[0], J)
        Pi = Fk.T @ Pi + 0.5 * h * Fk.T @ M + 0.5 * h * M1
        M = M1
        ts.append(t + h); Rs.append(R.copy()); ws.append(np.linalg.solve(J, Pi))
    return np.array(ts), np.array(Rs), np.array(ws)
