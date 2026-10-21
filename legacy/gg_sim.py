"""
Gravity-gradient boom attitude simulation for a 2U CubeSat.

Frames / conventions
--------------------
Body frame B : origin at composite CM, +z along the boom (boom points to nadir),
               x = roll, y = pitch, z = yaw.
LVLH frame L : z = nadir, y = -orbit normal, x = y cross z (roughly along velocity).
Attitude     : quaternion q_BI (scalar last), rotating inertial -> body.
Euler angles : 3-2-1 (yaw, pitch, roll) of B relative to L, reported in degrees.

Levels
------
Level 1 : pitch_1dof()     planar pitch libration
Level 2 : simulate()       full 3-DOF attitude with GG + aero + SRP + magnetic + damper
Linear  : linear_stability()  eigenvalues of the GG-only linearised dynamics
"""
from dataclasses import dataclass, field

import numpy as np
from scipy.integrate import solve_ivp

MU_EARTH = 3.986e14        # [m^3/s^2]  (matches boom_calc.ipynb)
R_EARTH = 6.371e6          # [m]
W_EARTH = 7.2921159e-5     # [rad/s] Earth rotation rate
B0_EARTH = 3.12e-5         # [T] equatorial surface field of the tilted-dipole model
P_SR = 4.5e-6              # [N/m^2] solar radiation pressure


# ---------------------------------------------------------------------------
# Parameters
# ---------------------------------------------------------------------------
@dataclass
class Params:
    # --- orbit ---
    altitude: float = 400e3          # [m]
    inc_deg: float = 51.6            # [deg]
    # --- bus (2U) ---
    bus_mass: float = 2.0            # [kg]  consistent with BUS_IZ = 3.33e-3 for a 0.1 m square section
    bus_I: tuple = (8.33e-3, 8.33e-3, 3.33e-3)   # [kg m^2] Ix, Iy, Iz about bus CM
    bus_dims: tuple = (0.1, 0.1, 0.227)          # [m] x, y, z
    # --- boom ---
    boom_len: float = 2.6            # [m] boom length measured from the bus +z face   <-- EDIT
    boom_mass: float = 0.2           # [kg] distributed boom mass                      <-- EDIT
    boom_width: float = 0.02         # [m] projected width (for drag / SRP)            <-- EDIT
    tip_mass: float = 1.0            # [kg]                                            <-- EDIT
    tip_spread: float = 0.0          # [m] crossbar half-width: tip mass split into two halves at +/- x (gives Iy > Ix)
    # --- surface / environment ---
    rho: float = 3e-12               # [kg/m^3] atmospheric density
    cd: float = 2.2
    spec: float = 0.6                # specular reflectivity
    diff: float = 0.2                # diffuse reflectivity
    sun_lambda_deg: float = 0.0      # ecliptic longitude of the sun (held fixed)
    m_res: tuple = (0.0, 0.0, 0.01)  # [A m^2] residual dipole in body frame
    # --- passive damper (placeholder: viscous on rate relative to LVLH) ---
    damping: float = 1e-3            # [N m s/rad]
    # --- which disturbances are on ---
    aero: bool = True
    srp: bool = True
    mag: bool = True

    # derived -----------------------------------------------------------
    def __post_init__(self):
        self._build()

    def _build(self):
        self.a = R_EARTH + self.altitude
        self.n = np.sqrt(MU_EARTH / self.a**3)
        self.v = np.sqrt(MU_EARTH / self.a)
        self.inc = np.radians(self.inc_deg)
        self.mass, self.r_cm, self.I = self._mass_properties()
        self.panels = self._panels()
        lam, eps = np.radians(self.sun_lambda_deg), np.radians(23.44)
        self.sun_I = np.array([np.cos(lam), np.sin(lam) * np.cos(eps), np.sin(lam) * np.sin(eps)])

    def update(self, **kw):
        """Return a copy with some fields changed (derived values rebuilt)."""
        d = {k: getattr(self, k) for k in self.__dataclass_fields__}
        d.update(kw)
        return Params(**d)

    def _mass_properties(self):
        """Composite CM and inertia tensor (about CM) of bus + boom rod + tip mass."""
        zb = self.bus_dims[2] / 2
        bodies = []                                   # (mass, position of its CM, inertia about its CM)
        bodies.append((self.bus_mass, np.zeros(3), np.diag(self.bus_I)))
        Lr, mr = self.boom_len, self.boom_mass
        bodies.append((mr, np.array([0, 0, zb + Lr / 2]), np.diag([mr * Lr**2 / 12, mr * Lr**2 / 12, 0.0])))
        for sx in (+self.tip_spread, -self.tip_spread):
            bodies.append((self.tip_mass / 2, np.array([sx, 0.0, zb + Lr]), np.zeros((3, 3))))
        m = sum(b[0] for b in bodies)
        r_cm = sum(b[0] * b[1] for b in bodies) / m
        I = np.zeros((3, 3))
        for mi, ri, Ii in bodies:
            d = ri - r_cm
            I += Ii + mi * (d @ d * np.eye(3) - np.outer(d, d))
        return m, r_cm, I

    def _panels(self):
        """Flat-plate model: arrays of area, outward normal, centroid (rel. composite CM)."""
        bx, by, bz = self.bus_dims
        zb = bz / 2
        L, w = self.boom_len, self.boom_width
        plates = [
            (by * bz, [1, 0, 0], [bx / 2, 0, 0]), (by * bz, [-1, 0, 0], [-bx / 2, 0, 0]),
            (bx * bz, [0, 1, 0], [0, by / 2, 0]), (bx * bz, [0, -1, 0], [0, -by / 2, 0]),
            (bx * by, [0, 0, 1], [0, 0, zb]), (bx * by, [0, 0, -1], [0, 0, -zb]),
            (L * w, [1, 0, 0], [0, 0, zb + L / 2]), (L * w, [-1, 0, 0], [0, 0, zb + L / 2]),
            (L * w, [0, 1, 0], [0, 0, zb + L / 2]), (L * w, [0, -1, 0], [0, 0, zb + L / 2]),
        ]
        A = np.array([p[0] for p in plates])
        N = np.array([p[1] for p in plates], float)
        C = np.array([p[2] for p in plates], float) - self.r_cm
        return A, N, C

    # convenience -------------------------------------------------------
    @property
    def principal_moments(self):
        return np.linalg.eigvalsh(self.I)

    @property
    def pitch_period_min(self):
        """Small-angle pitch libration period (about body y) in minutes."""
        Ix, Iy, Iz = self.I[0, 0], self.I[1, 1], self.I[2, 2]
        w = self.n * np.sqrt(3 * (Ix - Iz) / Iy)
        return 2 * np.pi / w / 60


# ---------------------------------------------------------------------------
# Rotation helpers
# ---------------------------------------------------------------------------
def skew(v):
    return np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])


def quat_to_dcm(q):
    qv, q4 = q[:3], q[3]
    return (q4**2 - qv @ qv) * np.eye(3) + 2 * np.outer(qv, qv) - 2 * q4 * skew(qv)


def dcm_to_quat(A):
    """Shepperd's method, scalar-last, q4 >= 0."""
    tr = np.trace(A)
    cands = [tr, A[0, 0], A[1, 1], A[2, 2]]
    k = int(np.argmax(cands))
    if k == 0:
        q4 = 0.5 * np.sqrt(1 + tr)
        qv = np.array([A[1, 2] - A[2, 1], A[2, 0] - A[0, 2], A[0, 1] - A[1, 0]]) / (4 * q4)
    else:
        i, j, l = k - 1, k % 3, (k + 1) % 3
        qi = 0.5 * np.sqrt(1 + 2 * A[i, i] - tr)
        qv = np.zeros(3)
        qv[i] = qi
        qv[j] = (A[i, j] + A[j, i]) / (4 * qi)
        qv[l] = (A[i, l] + A[l, i]) / (4 * qi)
        q4 = (A[j, l] - A[l, j]) / (4 * qi)
    q = np.r_[qv, q4]
    return q if q[3] >= 0 else -q


def euler321_to_dcm(roll, pitch, yaw):
    c, s = np.cos, np.sin
    R1 = np.array([[1, 0, 0], [0, c(roll), s(roll)], [0, -s(roll), c(roll)]])
    R2 = np.array([[c(pitch), 0, -s(pitch)], [0, 1, 0], [s(pitch), 0, c(pitch)]])
    R3 = np.array([[c(yaw), s(yaw), 0], [-s(yaw), c(yaw), 0], [0, 0, 1]])
    return R1 @ R2 @ R3


def dcm_to_euler321(A):
    """Returns roll, pitch, yaw [rad]."""
    return np.arctan2(A[1, 2], A[2, 2]), -np.arcsin(np.clip(A[0, 2], -1, 1)), np.arctan2(A[0, 1], A[0, 0])


def q_dot(q, w):
    return 0.5 * np.r_[q[3] * w + np.cross(q[:3], w), -w @ q[:3]]


# ---------------------------------------------------------------------------
# Orbit and environment
# ---------------------------------------------------------------------------
def orbit_state(P, t, u0=0.0):
    """Circular inclined orbit (RAAN = 0). Returns r_I, v_I [m, m/s]."""
    u = u0 + P.n * t
    ci, si = np.cos(P.inc), np.sin(P.inc)
    r = P.a * np.array([np.cos(u), np.sin(u) * ci, np.sin(u) * si])
    v = P.v * np.array([-np.sin(u), np.cos(u) * ci, np.cos(u) * si])
    return r, v


def lvlh_dcm(r, v):
    """A_LI: rows are the LVLH axes in inertial coordinates."""
    z = -r / np.linalg.norm(r)
    h = np.cross(r, v)
    y = -h / np.linalg.norm(h)
    x = np.cross(y, z)
    return np.array([x, y, z])


def in_eclipse(r, sun):
    return (r @ sun < 0) and (np.linalg.norm(r - (r @ sun) * sun) < R_EARTH)


def mag_field_inertial(P, r, t, lon0=0.0):
    """Tilted-dipole field [T] in inertial coords (z = rotation axis)."""
    tilt, lon = np.radians(11.5), lon0 + W_EARTH * t
    m_hat = np.array([np.sin(tilt) * np.cos(lon), np.sin(tilt) * np.sin(lon), -np.cos(tilt)])
    R = np.linalg.norm(r)
    rh = r / R
    return B0_EARTH * (R_EARTH / R) ** 3 * (3 * (m_hat @ rh) * rh - m_hat)


# ---------------------------------------------------------------------------
# Torque models (all in body frame)
# ---------------------------------------------------------------------------
def gg_torque(P, c_B):
    """c_B: unit nadir (or zenith) vector in body frame."""
    return 3 * P.n**2 * np.cross(c_B, P.I @ c_B)


def aero_torque(P, v_hat_B, speed):
    A, N, C = P.panels
    cosa = np.clip(N @ v_hat_B, 0, None)
    F = -0.5 * P.rho * speed**2 * P.cd * (A * cosa)[:, None] * v_hat_B[None, :]
    return np.cross(C, F).sum(axis=0)


def srp_torque(P, s_B):
    A, N, C = P.panels
    cosa = np.clip(N @ s_B, 0, None)
    coef = (2 * P.spec * cosa + 2 / 3 * P.diff)[:, None]
    F = -P_SR * (A * cosa)[:, None] * ((1 - P.spec) * s_B[None, :] + coef * N)
    return np.cross(C, F).sum(axis=0)


def mag_torque(P, B_B):
    return np.cross(np.asarray(P.m_res), B_B)


# ---------------------------------------------------------------------------
# Level 2: full 3-DOF attitude simulation
# ---------------------------------------------------------------------------
def _rhs(t, s, P):
    q, w = s[:4], s[4:]
    q = q / np.linalg.norm(q)
    A = quat_to_dcm(q)
    r, v = orbit_state(P, t)
    c_B = A @ (r / P.a)
    tau = gg_torque(P, c_B)

    A_LI = lvlh_dcm(r, v)
    w_ref = A @ (A_LI.T @ np.array([0, -P.n, 0]))          # LVLH rate expressed in body
    tau = tau - P.damping * (w - w_ref)

    if P.aero:
        v_rel = v - np.cross([0, 0, W_EARTH], r)
        sp = np.linalg.norm(v_rel)
        tau = tau + aero_torque(P, A @ v_rel / sp, sp)
    if P.srp and not in_eclipse(r, P.sun_I):
        tau = tau + srp_torque(P, A @ P.sun_I)
    if P.mag:
        tau = tau + mag_torque(P, A @ mag_field_inertial(P, r, t))

    wdot = np.linalg.solve(P.I, tau - np.cross(w, P.I @ w))
    return np.r_[q_dot(q, w), wdot]


def simulate(P, euler0_deg=(0, 0, 0), rate0_deg_s=(0, 0, 0), t_end=None, n_orbits=5,
             dt_out=30.0, rtol=1e-9, atol=1e-12):
    """
    Integrate the 3-DOF attitude.
      euler0_deg   : initial roll, pitch, yaw of body relative to LVLH [deg]
      rate0_deg_s  : initial body rate relative to LVLH, in body axes [deg/s] (tip-off)
    Returns a dict with time [s], quaternion, rates, Euler angles [deg], boom error [deg].
    """
    T_orbit = 2 * np.pi / P.n
    t_end = t_end if t_end is not None else n_orbits * T_orbit
    r0, v0 = orbit_state(P, 0.0)
    A_LI0 = lvlh_dcm(r0, v0)
    A_BL0 = euler321_to_dcm(*np.radians(euler0_deg))
    A_BI0 = A_BL0 @ A_LI0
    w_ref0 = A_BL0 @ np.array([0, -P.n, 0])
    w0 = np.radians(rate0_deg_s) + w_ref0
    s0 = np.r_[dcm_to_quat(A_BI0), w0]

    t_eval = np.arange(0, t_end, dt_out)
    sol = solve_ivp(_rhs, (0, t_end), s0, t_eval=t_eval, args=(P,), method="DOP853", rtol=rtol, atol=atol)

    q = sol.y[:4].T / np.linalg.norm(sol.y[:4].T, axis=1, keepdims=True)
    w = sol.y[4:].T
    eul = np.zeros((len(sol.t), 3))
    w_rel = np.zeros_like(w)
    boom_err = np.zeros(len(sol.t))
    for k, t in enumerate(sol.t):
        r, v = orbit_state(P, t)
        A_BL = quat_to_dcm(q[k]) @ lvlh_dcm(r, v).T
        eul[k] = np.degrees(dcm_to_euler321(A_BL))
        w_rel[k] = w[k] - A_BL @ np.array([0, -P.n, 0])
        boom_err[k] = np.degrees(np.arccos(np.clip(A_BL[2, 2], -1, 1)))
    return dict(t=sol.t, q=q, w=w, w_rel=np.degrees(w_rel), roll=eul[:, 0], pitch=eul[:, 1],
                yaw=eul[:, 2], boom_err=boom_err, T_orbit=T_orbit, success=sol.success)


# ---------------------------------------------------------------------------
# Level 1: planar pitch libration
# ---------------------------------------------------------------------------
def pitch_1dof(P, theta0_deg=5.0, thetadot0_deg_s=0.0, T_const=0.0, damping=None, t_end=None,
               dt_out=10.0):
    """
    Iy*theta'' = -1.5 n^2 (Ix - Iz) sin(2 theta) + T_const - c*theta'
    theta is pitch relative to LVLH (the orbit rate is constant so theta'' is the same in both).
    """
    Ix, Iy, Iz = P.I[0, 0], P.I[1, 1], P.I[2, 2]
    c = P.damping if damping is None else damping
    t_end = t_end if t_end is not None else 3 * 2 * np.pi / P.n

    def f(t, s):
        th, om = s
        return [om, (-1.5 * P.n**2 * (Ix - Iz) * np.sin(2 * th) + T_const - c * om) / Iy]

    t_eval = np.arange(0, t_end, dt_out)
    sol = solve_ivp(f, (0, t_end), [np.radians(theta0_deg), np.radians(thetadot0_deg_s)],
                    t_eval=t_eval, rtol=1e-10, atol=1e-12)
    return dict(t=sol.t, theta=np.degrees(sol.y[0]), omega=np.degrees(sol.y[1]))


def static_offset_deg(P, T):
    """Equilibrium pitch offset for a constant disturbance torque T [N m]."""
    ratio = T / (1.5 * P.n**2 * (P.I[0, 0] - P.I[2, 2]))
    return np.degrees(0.5 * np.arcsin(ratio)) if abs(ratio) < 1 else np.nan


# ---------------------------------------------------------------------------
# Linear stability (replaces the graphical DeBra-Delp check)
# ---------------------------------------------------------------------------
def _rhs_lvlh(x, P):
    """GG + damper dynamics written relative to LVLH; autonomous. x = [q_BL vector part (3), w_BL (3)]."""
    qv, w = x[:3], x[3:]
    q = np.r_[qv, np.sqrt(max(1 - qv @ qv, 0.0))]
    A = quat_to_dcm(q)
    c_B = A[:, 2]
    w_ref = A @ np.array([0, -P.n, 0])
    w_BI = w + w_ref
    tau = gg_torque(P, c_B) - P.damping * w
    wdot_BI = np.linalg.solve(P.I, tau - np.cross(w_BI, P.I @ w_BI))
    wdot = wdot_BI + np.cross(w, w_ref)
    return np.r_[q_dot(q, w)[:3], wdot]


def linear_stability(P, damping=None):
    """Eigenvalues of the linearised attitude dynamics about the nadir-pointing equilibrium."""
    if damping is not None:
        P = P.update(damping=damping)
    h = 1e-7
    J = np.zeros((6, 6))
    for k in range(6):
        e = np.zeros(6)
        e[k] = h
        J[:, k] = (_rhs_lvlh(e, P) - _rhs_lvlh(-e, P)) / (2 * h)
    ev = np.linalg.eigvals(J)
    return ev[np.argsort(-ev.real)]


# ---------------------------------------------------------------------------
# Disturbance budget (time-averaged magnitude, for comparison with boom_calc.ipynb)
# ---------------------------------------------------------------------------
def worst_case_torques(P, v=7800.0):
    """Reproduces the boom_calc.ipynb style scalar disturbance estimate using this model's panels."""
    out = {}
    A, N, C = P.panels
    out["aero_max"] = max(np.linalg.norm(aero_torque(P, d, v)) for d in np.vstack([np.eye(3), -np.eye(3)]))
    out["srp_max"] = max(np.linalg.norm(srp_torque(P, d)) for d in np.vstack([np.eye(3), -np.eye(3)]))
    out["mag_max"] = np.linalg.norm(P.m_res) * B0_EARTH * (R_EARTH / P.a) ** 3 * 2
    return out
