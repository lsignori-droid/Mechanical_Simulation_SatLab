"""Environment models used by the P3 torques: Earth magnetic field, atmospheric density
(NRLMSIS 2.1 band-mean tables), the co-rotating relative wind, and the Sun direction and Earth's
shadow for solar radiation pressure.

Sun and shadow (v0.5, ported from Mechanical_Simulation_SatLab/gg_sim.py and made date-aware):
- `sun_I(t, epoch)`: unit vector to the Sun in the inertial frame, low-precision solar ephemeris
  (Astronomical Almanac, about 0.01 deg) at `environment.field_epoch` + t. The inertial frame here is
  treated as equatorial J2000-like with Greenwich on +x at t = 0, as for the magnetic field, so the
  Sun's right ascension relative to the orbit's RAAN is only as meaningful as `orbit.raan_deg`.
- `in_shadow(r_I, s_I)`: cylindrical Earth shadow (no penumbra).

Magnetic field, `environment.field_model`:
- "igrf" (default): full IGRF-14 (degree 13, via ppigrf) at the epoch `environment.field_epoch`,
  tabulated once per run on a 1 deg grid over the orbit's sphere (the orbit is circular, so the
  radius is fixed) and interpolated bilinearly. Earth-fixed frame = inertial frame rotated by
  WE * t about z (Greenwich on inertial +x at t = 0).
- "dipole": tilted centered dipole with the IGRF-14 2025.0 moment, tilt and pole longitude
  (v0.3 used an older 11 deg tilt; diagnostic B04). Kept for speed and for the dashboard port,
  which uses the same dipole. A dipole misses up to ~70% of the local field near the South
  Atlantic Anomaly (diagnostic B05).
"""
from __future__ import annotations

import datetime as _dt

import numpy as np

from .screening import rho as _rho

WE = 7.2921159e-5            # rad/s
# IGRF-14, 2025.0: g10 = -29350.0, g11 = -1410.3, h11 = 4545.5 nT (Beggan et al. 2026, Table 2)
M_EARTH = 7.690e22           # A m^2, M = 4 pi a^3 B0 / mu0, a = 6371.2 km
DIPOLE_TILT_DEG = 9.21       # colatitude of the geomagnetic north pole
DIPOLE_LON_DEG = -72.76      # longitude of the geomagnetic north pole
MU0_4PI = 1e-7


def dipole_axis_I(t, tilt_deg=DIPOLE_TILT_DEG, lon0_deg=DIPOLE_LON_DEG):
    """Unit vector of the geomagnetic north-pole direction in the inertial frame (rotates with Earth)."""
    tilt, lon = np.radians(tilt_deg), np.radians(lon0_deg) + WE * t
    return np.array([np.sin(tilt) * np.cos(lon), np.sin(tilt) * np.sin(lon), np.cos(tilt)])


def b_field_I(r_I, t, tilt_deg=DIPOLE_TILT_DEG, lon0_deg=DIPOLE_LON_DEG, moment=M_EARTH):
    """Tilted-dipole field (T) at inertial position r_I. Earth's dipole moment points to geographic south."""
    m = -moment * dipole_axis_I(t, tilt_deg, lon0_deg)
    r = np.linalg.norm(r_I)
    rh = r_I / r
    return MU0_4PI * (3.0 * (m @ rh) * rh - m) / r**3


class IGRFShell:
    """IGRF-14 field on a sphere of radius r_m, tabulated on a regular colatitude/longitude grid."""

    def __init__(self, r_m: float, epoch: str = "2027-01-01", step_deg: float = 1.0):
        import ppigrf
        self.r = float(r_m)
        self.step = float(step_deg)
        self.th = np.arange(0.0, 180.0 + 1e-9, step_deg)
        self.ph = np.arange(-180.0, 180.0 + 1e-9, step_deg)
        TH, PH = np.meshgrid(self.th, self.ph, indexing="ij")
        date = _dt.datetime.fromisoformat(str(epoch))
        # ppigrf divides by sin(theta): evaluate the pole rows a hair off the pole
        Br, Bt, Bp = ppigrf.igrf_gc(self.r / 1e3, np.clip(TH, 1e-3, 180.0 - 1e-3).ravel(), PH.ravel(), date)
        shp = TH.shape
        self.Br = np.asarray(Br).reshape(shp) * 1e-9
        self.Bt = np.asarray(Bt).reshape(shp) * 1e-9
        self.Bp = np.asarray(Bp).reshape(shp) * 1e-9
        # bicubic splines on the 1 deg grid: 0.0x nT against direct IGRF; bilinear (v0.6) erred up to 6 nT (verification G8)
        from scipy.interpolate import RectBivariateSpline
        self._sp = [RectBivariateSpline(self.th, self.ph, A, kx=3, ky=3) for A in (self.Br, self.Bt, self.Bp)]

    def _interp(self, A, i, j, fi, fj):
        return ((1 - fi) * (1 - fj) * A[i, j] + fi * (1 - fj) * A[i + 1, j]
                + (1 - fi) * fj * A[i, j + 1] + fi * fj * A[i + 1, j + 1])

    def b_field_I(self, r_I, t):
        th_e = WE * t
        c, s = np.cos(th_e), np.sin(th_e)
        x, y, z = c * r_I[0] + s * r_I[1], -s * r_I[0] + c * r_I[1], r_I[2]      # inertial -> Earth-fixed
        r = np.sqrt(x * x + y * y + z * z)
        theta = np.degrees(np.arccos(np.clip(z / r, -1.0, 1.0)))
        phi = np.degrees(np.arctan2(y, x))
        br, bt, bp = (float(sp(theta, phi, grid=False)) for sp in self._sp)
        st, ct = np.sin(np.radians(theta)), np.cos(np.radians(theta))
        sp, cp = np.sin(np.radians(phi)), np.cos(np.radians(phi))
        # spherical unit vectors in the Earth-fixed frame
        BE = (br * np.array([st * cp, st * sp, ct]) + bt * np.array([ct * cp, ct * sp, -st])
              + bp * np.array([-sp, cp, 0.0]))
        if r > 0 and abs(r - self.r) > 1.0:
            BE = BE * (self.r / r) ** 3          # off the tabulated shell: dipole-like radial scaling
        return np.array([c * BE[0] - s * BE[1], s * BE[0] + c * BE[1], BE[2]])          # back to inertial


_SHELLS: dict = {}       # tabulated IGRF shells, reused across runs at the same radius and epoch


def make_field(env_cfg: dict, orbit_radius_m: float):
    """Return a callable B(r_I, t) -> field in T (inertial) for the configured field model."""
    model = env_cfg.get("field_model", "igrf")
    if model == "dipole":
        tilt, lon, mom = env_cfg["dipole_tilt_deg"], env_cfg["dipole_lon_deg"], env_cfg["dipole_moment_Am2"]
        return lambda r_I, t: b_field_I(r_I, t, tilt, lon, mom)
    if model == "igrf":
        key = (round(float(orbit_radius_m)), str(env_cfg["field_epoch"]))
        if key not in _SHELLS:
            _SHELLS[key] = IGRFShell(orbit_radius_m, env_cfg["field_epoch"])
        return _SHELLS[key].b_field_I
    raise KeyError("environment.field_model must be 'igrf' or 'dipole'")


R_EARTH = 6.371e6           # m, mean radius (shadow cylinder)
P_SUN = 4.56e-6             # N/m^2, solar radiation pressure at 1 AU


def sun_I(t, epoch="2027-01-01", lambda_deg=None):
    """Unit vector to the Sun (inertial). lambda_deg fixes the ecliptic longitude instead of the date."""
    eps = np.radians(23.439)
    if lambda_deg is None:
        d0 = _dt.datetime.fromisoformat(str(epoch))
        n = (d0 - _dt.datetime(2000, 1, 1, 12)).total_seconds() / 86400.0 + t / 86400.0
        L = np.radians((280.460 + 0.9856474 * n) % 360.0)
        g = np.radians((357.528 + 0.9856003 * n) % 360.0)
        lam = L + np.radians(1.915) * np.sin(g) + np.radians(0.020) * np.sin(2 * g)
        eps = np.radians(23.439 - 4e-7 * n)
    else:
        lam = np.radians(lambda_deg)
    return np.array([np.cos(lam), np.sin(lam) * np.cos(eps), np.sin(lam) * np.sin(eps)])


def in_shadow(r_I, s_I):
    """True when the spacecraft is inside Earth's cylindrical shadow."""
    d = float(r_I @ s_I)
    return d < 0.0 and float(np.linalg.norm(r_I - d * s_I)) < R_EARTH


def density(alt_km, case="nominal"):
    return _rho(alt_km * 1e3, case)


def wind_I(r_I, v_I, corotation=True):
    """Velocity of the spacecraft relative to the atmosphere (inertial components)."""
    if not corotation:
        return v_I
    return np.array([v_I[0] + WE * r_I[1], v_I[1] - WE * r_I[0], v_I[2]])       # v - (WE z) x r


# ---------------------------------------------------------------- v0.6: NRLMSIS 2.1 along the orbit
# Space-weather cases for a 2027-28 flight. NASA's Oct 2026 solar-cycle forecast puts the smoothed F10.7 at
# 118.5 (Nov 2026), 97.6 (Dec 2027) and 83.1 (Dec 2028); "storm" is a severe geomagnetic storm (Ap 200) at
# F10.7 130. Override with environment.f107 / f107a / ap numbers.
SPACE_WEATHER = {"low": (80.0, 80.0, 8.0), "mid": (100.0, 100.0, 10.0), "high": (130.0, 130.0, 15.0),
                 "storm": (130.0, 130.0, 200.0)}
_RE_EQ, _FLAT = 6378.137e3, 1.0 / 298.257223563


def msis_density_table(orbit, t_grid, epoch, f107=100.0, f107a=100.0, ap=10.0, version=2.1):
    """Total mass density (kg/m^3) from NRLMSIS 2.1 (pymsis) at the spacecraft position for each time.
    Earth-fixed position = inertial rotated by -WE t; geodetic altitude from the WGS84 ellipsoid."""
    from pymsis import msis
    t_grid = np.asarray(t_grid, float)
    R = np.array([orbit.state(t)[0] for t in t_grid])
    th = WE * t_grid
    x = np.cos(th) * R[:, 0] + np.sin(th) * R[:, 1]
    y = -np.sin(th) * R[:, 0] + np.cos(th) * R[:, 1]
    z = R[:, 2]
    # exact geodetic latitude and height above the WGS84 ellipsoid (Bowring iteration; converges to < 1 mm in
    # 5 passes). The surface-point approximation used before (v0.6) put the height 23 m off and the density
    # 0.07% off (verification G8).
    e2 = _FLAT * (2 - _FLAT)
    p = np.hypot(x, y)
    lat = np.arctan2(z, p * (1 - e2))
    for _ in range(6):
        Nn = _RE_EQ / np.sqrt(1 - e2 * np.sin(lat) ** 2)
        h = p / np.cos(lat) - Nn
        lat = np.arctan2(z, p * (1 - e2 * Nn / (Nn + h)))
    Nn = _RE_EQ / np.sqrt(1 - e2 * np.sin(lat) ** 2)
    alt_km = (p / np.cos(lat) - Nn) / 1e3
    lat_g = lat
    lon = np.degrees(np.arctan2(y, x))
    d0 = np.datetime64(_dt.datetime.fromisoformat(str(epoch)))
    dates = d0 + (t_grid * 1e3).astype("timedelta64[ms]")
    n = len(t_grid)
    out = msis.calculate(dates, lon, np.degrees(lat_g), alt_km, f107s=np.full(n, f107), f107as=np.full(n, f107a),
                         aps=np.full((n, 7), ap), version=version)
    return np.asarray(out)[:, 0], alt_km


def space_weather(e: dict):
    """(F10.7, F10.7 81-day mean, Ap) from environment.space_weather (case name) or explicit numbers."""
    f, fa, ap = SPACE_WEATHER[e.get("space_weather", "mid")]
    return (float(e["f107"]) if e.get("f107") is not None else f,
            float(e["f107a"]) if e.get("f107a") is not None else fa,
            float(e["ap"]) if e.get("ap") is not None else ap)
