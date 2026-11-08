"""Orbit models.

- CircularOrbit: circular two-body orbit (the verification baseline; the Jacobi integral and the analytic
  libration frequencies hold only here).
- PropagatedOrbit (v0.6): two-body + J2 with an optional eccentricity, integrated once per run with DOP853
  and served from dense output. J2 regresses the node (about -4.6 deg/day at 550 km, 51.6 deg) and turns the
  apsides, which moves the Sun and magnetic-field geometry over multi-day runs; eccentricity e adds a pitch
  forcing of order e radians.
- TLEOrbit (v0.6): SGP4 from a two-line element set (needs the sgp4 package), for a real launch orbit.

All share the interface used by the dynamics: state(t) -> (r_I, v_I) in m and m/s, and the attributes
r (mean radius, m), n (mean motion, rad/s), period (s). The inertial frame is the same equatorial frame as
the magnetic field and the Sun model (Greenwich on +x at t = 0).
"""
from __future__ import annotations

import numpy as np

MU = 3.986004418e14   # m^3/s^2
RE = 6378.137e3       # m
J2 = 1.08262668e-3


class CircularOrbit:
    def __init__(self, alt_km: float, inc_deg: float, raan_deg: float = 0.0, u0_deg: float = 0.0):
        self.r = RE + alt_km * 1e3
        self.n = np.sqrt(MU / self.r**3)
        self.v = self.n * self.r
        self.period = 2 * np.pi / self.n
        i, O = np.radians(inc_deg), np.radians(raan_deg)
        self.u0 = np.radians(u0_deg)
        # perifocal-like basis: P toward the ascending node, Q 90 deg ahead in the orbit plane
        self.P = np.array([np.cos(O), np.sin(O), 0.0])
        self.Q = np.array([-np.sin(O) * np.cos(i), np.cos(O) * np.cos(i), np.sin(i)])
        self.kind = "circular"

    def state(self, t: float):
        u = self.u0 + self.n * t
        r = self.r * (np.cos(u) * self.P + np.sin(u) * self.Q)
        v = self.v * (-np.sin(u) * self.P + np.cos(u) * self.Q)
        return r, v


def kepler_to_rv(a, e, inc, raan, argp, nu):
    """Classical elements (m, -, rad) to inertial position and velocity."""
    p = a * (1 - e * e)
    r_pf = np.array([np.cos(nu), np.sin(nu), 0.0]) * p / (1 + e * np.cos(nu))
    v_pf = np.array([-np.sin(nu), e + np.cos(nu), 0.0]) * np.sqrt(MU / p)
    cO, sO, ci, si, cw, sw = np.cos(raan), np.sin(raan), np.cos(inc), np.sin(inc), np.cos(argp), np.sin(argp)
    R = np.array([[cO * cw - sO * sw * ci, -cO * sw - sO * cw * ci, sO * si],
                  [sO * cw + cO * sw * ci, -sO * sw + cO * cw * ci, -cO * si],
                  [sw * si, cw * si, ci]])
    return R @ r_pf, R @ v_pf


def accel_j2(r, j2=True):
    x, y, z = r
    rn = np.linalg.norm(r)
    a = -MU * r / rn**3
    if j2:
        k = 1.5 * J2 * MU * RE**2 / rn**5
        f = 5.0 * z * z / (rn * rn)
        a = a + k * np.array([x * (f - 1), y * (f - 1), z * (f - 3)])
    return a


class PropagatedOrbit:
    """Two-body + J2 orbit, optional eccentricity. alt_km is the semi-major axis altitude; u0_deg the
    argument of latitude at t = 0 (true anomaly = u0 - argp)."""

    def __init__(self, alt_km, inc_deg, raan_deg=0.0, u0_deg=0.0, ecc=0.0, argp_deg=0.0, j2=True,
                 t_end_s=86400.0, rtol=1e-11, atol=1e-6):
        from scipy.integrate import solve_ivp
        a = RE + alt_km * 1e3
        inc, raan, argp = np.radians(inc_deg), np.radians(raan_deg), np.radians(argp_deg)
        nu0 = np.radians(u0_deg) - argp
        r0, v0 = kepler_to_rv(a, ecc, inc, raan, argp, nu0)
        self.a, self.e, self.j2 = a, ecc, j2
        self.r = a                                 # mean radius (IGRF shell, density tables)
        self.n = np.sqrt(MU / a**3)
        self.period = 2 * np.pi / self.n
        self.kind = "j2" if j2 else "two_body"
        f = lambda t, y: np.concatenate([y[3:], accel_j2(y[:3], j2)])
        T = max(float(t_end_s), self.period) * 1.02 + 600.0
        sol = solve_ivp(f, (0.0, T), np.concatenate([r0, v0]), method="DOP853", rtol=rtol, atol=atol,
                        dense_output=True, max_step=self.period / 20)
        if not sol.success:
            raise RuntimeError(sol.message)
        self._sol, self._T = sol.sol, T

    def state(self, t):
        if t > self._T:
            raise ValueError(f"orbit propagated to {self._T:.0f} s only; raise run length at model build")
        y = self._sol(t)
        return y[:3].copy(), y[3:].copy()

    def node_rate_degpday(self):
        """Analytic secular J2 nodal rate (deg/day) for comparison."""
        p = self.a * (1 - self.e**2)
        r0, v0 = self.state(0.0)
        h = np.cross(r0, v0); inc = np.arccos(h[2] / np.linalg.norm(h))
        return float(np.degrees(-1.5 * self.n * J2 * (RE / p) ** 2 * np.cos(inc)) * 86400.0)


class TLEOrbit:
    """SGP4 propagation of a two-line element set (TEME frame used as the inertial frame; the small
    TEME-to-J2000 difference is below the other model errors here). t = 0 is the TLE epoch + t0_s."""

    def __init__(self, line1: str, line2: str, t0_s: float = 0.0):
        from sgp4.api import Satrec
        self.sat = Satrec.twoline2rv(line1, line2)
        self.t0 = float(t0_s)
        self.n = self.sat.no_kozai / 60.0                  # rad/s
        self.period = 2 * np.pi / self.n
        self.r = (MU / self.n**2) ** (1 / 3)
        self.kind = "tle"

    def state(self, t):
        jd, fr = self.sat.jdsatepoch, self.sat.jdsatepochF + (t + self.t0) / 86400.0
        e, r, v = self.sat.sgp4(jd, fr)
        if e != 0:
            raise RuntimeError(f"SGP4 error {e}")
        return np.array(r) * 1e3, np.array(v) * 1e3


def make_orbit(o: dict, t_end_s: float = 86400.0):
    """Orbit from the config section. orbit.model: circular (default) | j2 | two_body | tle."""
    kind = o.get("model", "circular")
    if kind == "circular":
        return CircularOrbit(o["alt_km"], o["inc_deg"], o.get("raan_deg", 0.0), o.get("u0_deg", 0.0))
    if kind in ("j2", "two_body"):
        return PropagatedOrbit(o["alt_km"], o["inc_deg"], o.get("raan_deg", 0.0), o.get("u0_deg", 0.0),
                               ecc=float(o.get("ecc", 0.0)), argp_deg=float(o.get("argp_deg", 0.0)),
                               j2=(kind == "j2"), t_end_s=t_end_s)
    if kind == "tle":
        l1, l2 = o["tle"]
        return TLEOrbit(l1, l2, o.get("tle_t0_s", 0.0))
    raise KeyError("orbit.model must be circular, j2, two_body or tle")
