"""G1-G12: ggsim attitude simulator against exact solutions, conservation laws, reference codes and datasets."""
import json, math, pathlib, sys
import numpy as np
from scipy.integrate import solve_ivp
from vlib import record, rel

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ggsim import config, frames as F, torques, linear, orbit as O, environment as env, hysteresis, flex  # noqa: E402
from ggsim.dynamics import Model, ShapeState, integrate  # noqa: E402

MU = O.MU


class Fixed(Model):
    """Model with a prescribed constant inertia (for the closed-form checks)."""
    def __init__(self, cfg, I):
        super().__init__(cfg)
        self.I_fixed = np.array(I, float)

    def shape(self, t):
        z3 = np.zeros(3)
        return ShapeState(0.0, 0.0, 0.0, self.I_fixed, np.zeros((3, 3)), z3, z3)


def base_cfg(**over):
    cfg = config.load(str(ROOT / "config" / "prototype_assembly1.yaml"))
    cfg["orbit"]["model"] = "circular"; cfg["orbit"]["ecc"] = 0.0
    for k in ("aero", "magnetic", "srp"):
        cfg["torques"][k] = False
    cfg["control"]["type"] = "none"
    for k, v in over.items():
        sec, key = k.split(".")
        cfg[sec][key] = v
    return cfg


def lvlh_coords(m, t, y):
    r, v = m.orbit.state(t)
    C_BL = F.q_to_dcm(y[:4]).T @ F.lvlh_dcm(r, v)
    return np.concatenate([F.C_BL_to_euler321(C_BL), y[4:] - C_BL @ np.array([0, -m.orbit.n, 0])])


def from_coords(m, t, x):
    r, v = m.orbit.state(t)
    C_BL = F.euler321_to_C_BL(*x[:3])
    return np.concatenate([F.dcm_to_q(F.lvlh_dcm(r, v) @ C_BL.T), x[3:] + C_BL @ np.array([0, -m.orbit.n, 0])])


def exact_gg(ms, pts, R):
    """Torque about the CM from the inverse-square field on every point mass, in 40-digit arithmetic (the
    double-precision sum loses ~1e-6 to cancellation, larger than the term being measured)."""
    import mpmath as mp
    mp.mp.dps = 40
    T = [mp.mpf(0)] * 3
    M = sum(mp.mpf(float(m)) for m in ms)
    cm = [sum(mp.mpf(float(m)) * mp.mpf(float(p[k])) for m, p in zip(ms, pts)) / M for k in range(3)]   # exact CM
    for m, p in zip(ms, pts):
        q = [mp.mpf(float(p[k])) - cm[k] for k in range(3)]
        rr = [mp.mpf(float(R[k])) + q[k] for k in range(3)]
        n3 = (rr[0] ** 2 + rr[1] ** 2 + rr[2] ** 2) ** mp.mpf(1.5)
        Fv = [-mp.mpf(MU) * mp.mpf(float(m)) * rr[k] / n3 for k in range(3)]
        T = [T[0] + q[1] * Fv[2] - q[2] * Fv[1], T[1] + q[2] * Fv[0] - q[0] * Fv[2], T[2] + q[0] * Fv[1] - q[1] * Fv[0]]
    return np.array([float(x) for x in T])


def run():
    res = []
    rng = np.random.default_rng(7)

    # ---- G1 gravity-gradient torque: formula vs exact sum over point masses (no expansion). The formula is the
    # leading term of a series in (size / r); the dropped term must shrink in proportion to the body size.
    ratios = []; worst = 0.0
    for _ in range(20):
        pts0 = rng.normal(size=(8, 3)) * 0.3; ms = rng.uniform(0.1, 1.0, 8)
        pts0 -= (ms[:, None] * pts0).sum(0) / ms.sum()
        R = rng.normal(size=3); R = R / np.linalg.norm(R) * (O.RE + 550e3)
        errs = []
        for scale in (1.0, 0.5):
            pts = pts0 * scale
            I = sum(m * ((p @ p) * np.eye(3) - np.outer(p, p)) for m, p in zip(ms, pts))
            T_exact = exact_gg(ms, pts, R)
            T_formula = torques.gravity_gradient(R, I)
            # normalised by the torque scale 3 mu / r^3 |I| (a relative error is meaningless where the torque
            # itself passes through zero near an equilibrium orientation)
            errs.append(np.linalg.norm(T_formula - T_exact) / (3 * MU / np.linalg.norm(R) ** 3 * np.linalg.norm(I, 2)))
        worst = max(worst, errs[0]); ratios.append(errs[0] / errs[1])
    rmin, rmax = min(ratios), max(ratios)
    res.append(record("G1", "Gravity-gradient torque vs exact point-mass sum", worst, 1e-6,
                      ok=(abs(rmin - 2) < 1e-4 and abs(rmax - 2) < 1e-4 and worst < 1e-6),
                      note=f"20 random bodies up to ~1 m across at 550 km: largest difference {worst:.1e} of the torque scale 3 mu |I| / r^3, and halving the body size halves it "
                           f"(ratio {rmin:.3f} to {rmax:.3f}), so the formula is the exact leading term and only the O(size/r) term is dropped; "
                           "Basilisk's gravity-gradient effector agrees to 4e-12 deg over 3 orbits (G10)", level=1))

    # ---- G2 small-angle libration frequencies of the nonlinear model vs closed form (Hughes)
    cfg = base_cfg(**{"initial.euler321_deg": [0, 0, 0]})
    m0 = Model(cfg); I = m0.shape(0).I
    m = Fixed(cfg, np.diag(np.linalg.eigvalsh(I)[[1, 2, 0]]))      # principal axes in roll, pitch, yaw order
    tau, eps = 600.0, 1e-6
    Phi = np.zeros((6, 6))
    for j in range(6):
        cols = []
        for sgn in (1, -1):
            x0 = np.zeros(6); x0[j] = sgn * eps * (1.0 if j < 3 else m.orbit.n)
            sol = solve_ivp(m.rhs, (0, tau), from_coords(m, 0.0, x0), method="DOP853", rtol=1e-12, atol=1e-14)
            cols.append(lvlh_coords(m, tau, sol.y[:, -1]))
        Phi[:, j] = (cols[0] - cols[1]) / (2 * eps * (1.0 if j < 3 else m.orbit.n))
    lam = np.log(np.linalg.eigvals(Phi).astype(complex)) / tau
    w_num = np.sort(np.abs(lam.imag))[::2]
    wp, wry = linear.frequencies(m.I_fixed, m.orbit.n, axes="body")
    w_lin = np.sort(np.concatenate([[wp], wry]))
    e = float(np.max(np.abs(w_num - w_lin) / w_lin))
    res.append(record("G2", "Libration frequencies: nonlinear model vs closed form", e, 5e-3,
                      note=f"deployed prototype inertia; periods {', '.join(f'{2*np.pi/w/60:.1f}' for w in w_lin)} min (closed form) vs "
                           f"{', '.join(f'{2*np.pi/w/60:.1f}' for w in w_num)} min (simulated)", detail={"w_num": w_num.tolist(), "w_lin": w_lin.tolist()}))

    # ---- G3 Jacobi integral, circular orbit, gravity gradient only, 10 orbits
    cfg = base_cfg(**{"initial.euler321_deg": [3.0, 8.0, 5.0], "initial.rates_rel_lvlh_degps": [0.01, -0.01, 0.005], "run.orbits": 10})
    m = Model(cfg); y0 = m.initial_state()
    t, Y = integrate(m, (0, 10 * m.orbit.period), y0, 120.0, 60.0, 1e-12, 1e-14)
    J = np.array([m.jacobi(ti, y) for ti, y in zip(t, Y)])
    drift = float(np.max(np.abs(J - J[0])) / abs(J[0]))
    res.append(record("G3", "Jacobi integral conserved (circular orbit, gravity gradient)", drift, 1e-8,
                      note=f"10 orbits, deployed prototype, large libration; relative drift {drift:.1e}"))

    # ---- G4 torque-free rigid body: axisymmetric closed form; energy and |H| for an asymmetric body
    cfg = base_cfg(**{"torques.gravity_gradient": False})
    I1, I3 = 1.0, 0.4
    m = Fixed(cfg, np.diag([I1, I1, I3]))
    w0 = np.array([0.01, 0.0, 0.05]); q0 = np.array([1.0, 0, 0, 0])
    sol = solve_ivp(m.rhs, (0, 2000), np.concatenate([q0, w0]), method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
    lam_ = (I3 - I1) / I1 * w0[2]
    tt = np.linspace(0, 2000, 50); errw = 0.0
    for ti in tt:
        # Euler: w1' = -lam w2, w2' = lam w1 with lam = (I3 - I1) w3 / I1  ->  rotation of (w1, w2) by lam t
        w_ex = np.array([w0[0] * math.cos(lam_ * ti) - w0[1] * math.sin(lam_ * ti),
                         w0[0] * math.sin(lam_ * ti) + w0[1] * math.cos(lam_ * ti), w0[2]])
        errw = max(errw, np.linalg.norm(sol.sol(ti)[4:] - w_ex) / np.linalg.norm(w0))
    Ia = np.diag([0.9, 1.1, 0.3]); m2 = Fixed(cfg, Ia)
    y0 = np.concatenate([q0, [0.02, 0.01, 0.04]])
    s2 = solve_ivp(m2.rhs, (0, 5000), y0, method="DOP853", rtol=1e-12, atol=1e-14)
    E = [0.5 * y[4:] @ Ia @ y[4:] for y in s2.y.T]; H = [F.q_to_dcm(y[:4]) @ (Ia @ y[4:]) for y in s2.y.T]
    eE = float(np.max(np.abs(np.array(E) - E[0])) / E[0]); eH = float(np.max(np.linalg.norm(np.array(H) - H[0], axis=1)) / np.linalg.norm(H[0]))
    res.append(record("G4", "Torque-free rigid body: exact solution and conservation", max(errw, eE, eH), 1e-8,
                      note=f"axisymmetric closed form {errw:.1e}; asymmetric body energy {eE:.1e}, inertial angular momentum {eH:.1e}"))

    # ---- G5 quaternion kinematics: spherical body spins at constant rate, exact rotation
    m = Fixed(cfg, np.eye(3) * 0.5)
    w = np.array([0.03, -0.02, 0.05]); q0 = F.qnorm(np.array([0.9, 0.1, -0.2, 0.3]))
    s5 = solve_ivp(m.rhs, (0, 1000), np.concatenate([q0, w]), method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True)
    e5 = 0.0
    for ti in np.linspace(0, 1000, 21):
        ang = np.linalg.norm(w) * ti; ax = w / np.linalg.norm(w)
        dq = np.concatenate([[math.cos(ang / 2)], math.sin(ang / 2) * ax])
        q_ex = F.qmul(q0, dq); q_num = s5.sol(ti)[:4]
        e5 = max(e5, min(np.linalg.norm(q_num - q_ex), np.linalg.norm(q_num + q_ex)))
    res.append(record("G5", "Quaternion kinematics vs exact constant-rate rotation", e5, 1e-10, note=f"1000 s at 3.5 deg/s; {e5:.1e}"))

    # ---- G6 deployment with changing inertia: angular momentum conserved with no external torque
    cfg = base_cfg(**{"torques.gravity_gradient": False})
    cfg["deploy"].update({"enabled": True, "t_start_s": 10.0, "duration_s": 200.0})
    cfg["initial"]["rates_rel_lvlh_degps"] = [0.2, -0.1, 0.3]
    m = Model(cfg); y0 = m.initial_state()
    t6, Y6 = integrate(m, (0, 400), y0, 2.0, 0.5, 1e-12, 1e-14)
    Hs = np.array([m.angular_momentum_inertial(ti, y) for ti, y in zip(t6, Y6)])
    e6 = float(np.max(np.linalg.norm(Hs - Hs[0], axis=1)) / np.linalg.norm(Hs[0]))
    I_ratio = m.shape(400).I[0, 0] / m.shape(0).I[0, 0]
    res.append(record("G6", "Deployment with changing inertia: angular momentum conserved", e6, 1e-8,
                      note=f"200 s deployment, roll inertia grows x{I_ratio:.0f}; drift {e6:.1e}"))

    # ---- G7 orbit: two-body invariants, circular orbit radius, J2 node rate
    po = O.PropagatedOrbit(550, 51.6, ecc=0.01, argp_deg=30, j2=False, t_end_s=86400)
    r0, v0 = po.state(0.0); eps0 = v0 @ v0 / 2 - MU / np.linalg.norm(r0); h0 = np.cross(r0, v0)
    eI = 0.0
    for ti in np.linspace(0, 86400, 97):
        r, v = po.state(ti)
        eI = max(eI, abs((v @ v / 2 - MU / np.linalg.norm(r)) - eps0) / abs(eps0), np.linalg.norm(np.cross(r, v) - h0) / np.linalg.norm(h0))
    pj = O.PropagatedOrbit(550, 51.6, ecc=0.0, j2=True, t_end_s=10 * 86400)
    def node(t):
        r, v = pj.state(t); h = np.cross(r, v); return math.atan2(h[0], -h[1])
    ts = np.linspace(0, 10 * 86400, 400); nodes = np.unwrap([node(t) for t in ts])
    rate = np.degrees(np.polyfit(ts, nodes, 1)[0]) * 86400
    e_node = rel(rate, pj.node_rate_degpday())
    ok = eI < 1e-9 and e_node < 5e-3
    res.append(record("G7", "Orbit: two-body invariants and J2 node rate", max(eI, e_node), 5e-3, ok=ok,
                      note=f"two-body energy and angular momentum over 1 day {eI:.1e}; J2 node drift {rate:.3f} deg/day vs secular formula {pj.node_rate_degpday():.3f} ({e_node*100:.2f}%)"))

    # ---- G8 environment: IGRF shell vs direct IGRF-14; MSIS table vs direct NRLMSIS with exact geodetic; flat-plate drag and SRP
    import ppigrf, datetime as dt
    from pymsis import msis
    sh = env.IGRFShell(O.RE + 550e3, "2027-01-01")
    eB = 0.0
    for _ in range(300):
        th, ph = rng.uniform(5, 175), rng.uniform(-180, 180)
        rE = sh.r * np.array([math.sin(math.radians(th)) * math.cos(math.radians(ph)), math.sin(math.radians(th)) * math.sin(math.radians(ph)), math.cos(math.radians(th))])
        B = sh.b_field_I(rE, 0.0)
        Br, Bt, Bp = ppigrf.igrf_gc(sh.r / 1e3, th, ph, dt.datetime(2027, 1, 1))
        st, ct, sp, cp = math.sin(math.radians(th)), math.cos(math.radians(th)), math.sin(math.radians(ph)), math.cos(math.radians(ph))
        Bref = 1e-9 * (np.ravel(Br)[0] * np.array([st * cp, st * sp, ct]) + np.ravel(Bt)[0] * np.array([ct * cp, ct * sp, -st]) + np.ravel(Bp)[0] * np.array([-sp, cp, 0]))
        eB = max(eB, np.linalg.norm(B - Bref))
    # density: table at grid points vs pymsis with an exact (iterative) geodetic conversion, and between grid points
    cfgd = config.load(str(ROOT / "config" / "prototype_assembly1.yaml")); cfgd["run"]["orbits"] = 1
    md = Model(cfgd)
    def geodetic(r):
        a, f = 6378.137e3, 1 / 298.257223563; e2 = f * (2 - f); x, y, z = r; p = math.hypot(x, y)
        lat = math.atan2(z, p * (1 - e2))
        for _ in range(10):
            Nn = a / math.sqrt(1 - e2 * math.sin(lat) ** 2); h = p / math.cos(lat) - Nn
            lat = math.atan2(z, p * (1 - e2 * Nn / (Nn + h)))
        return math.degrees(lat), h / 1e3
    eRho = eRhoMid = 0.0
    f107, f107a, ap = env.space_weather(md.env)
    for ti in rng.uniform(200, md.orbit.period, 30):
        r_I = md.orbit.state(ti)[0]; thE = env.WE * ti
        xE = np.array([math.cos(thE) * r_I[0] + math.sin(thE) * r_I[1], -math.sin(thE) * r_I[0] + math.cos(thE) * r_I[1], r_I[2]])
        lat, alt = geodetic(xE); lon = math.degrees(math.atan2(xE[1], xE[0]))
        date = np.datetime64(dt.datetime(2027, 1, 1)) + np.timedelta64(int(ti * 1e3), "ms")
        rho_ref = float(np.asarray(msis.calculate(date, lon, lat, alt, f107s=[f107], f107as=[f107a], aps=[[ap] * 7], version=2.1)).ravel()[0])
        eRhoMid = max(eRhoMid, abs(md.rho_at(ti) - rho_ref) / rho_ref)
    # flat plate (single thin box, no shadowing) panel model vs the Schaaf-Chambre formula summed over its lit faces
    from ggsim.aeropanel import PanelAero
    box = [(np.zeros(3), np.array([0.1, 0.2, 0.002]))]
    pa = PanelAero(box, sigma=0.85)
    eAero = 0.0
    for az, el in [(30, 20), (45, -40), (0, 85), (120, 10)]:          # on the 5 deg table grid
        vh = np.array([math.cos(math.radians(el)) * math.cos(math.radians(az)), math.cos(math.radians(el)) * math.sin(math.radians(az)), math.sin(math.radians(el))])
        Fp = pa.forces(vh, 1.0)[0][1]
        Fr = np.zeros(3); c, d = box[0]
        for nrm, A in [((1, 0, 0), d[1] * d[2]), ((-1, 0, 0), d[1] * d[2]), ((0, 1, 0), d[0] * d[2]), ((0, -1, 0), d[0] * d[2]), ((0, 0, 1), d[0] * d[1]), ((0, 0, -1), d[0] * d[1])]:
            n = np.array(nrm, float); g = n @ vh
            if g <= 0:
                continue
            Cn = 2 * (2 - 0.85) * g * g + 0.85 * math.sqrt(math.pi) * g / pa.s_w; Ct = 2 * 0.85 * g * math.sqrt(1 - g * g)
            tang = -vh - (-vh @ n) * n
            Fr += A * (-Cn * n + (Ct * tang / np.linalg.norm(tang) if np.linalg.norm(tang) > 0 else 0))
        eAero = max(eAero, np.linalg.norm(Fp - Fr) / np.linalg.norm(Fr))
    # SRP flat plate: Vallado's formula by hand for one face
    s = np.array([0.6, 0.0, 0.8]); P = 4.56e-6
    out = torques.srp_box_forces([(np.zeros(3), np.array([0.1, 0.1, 0.1]))], s, P, 0.3, 0.2)
    Fsum = sum(fb for _, fb in out)
    Fhand = np.zeros(3)
    for n in [np.array([1.0, 0, 0]), np.array([0, 0, 1.0])]:
        ct = n @ s; Fhand += -P * 0.01 * ct * ((1 - 0.3) * s + 2 * (0.3 * ct + 0.2 / 3) * n)
    eSRP = np.linalg.norm(Fsum - Fhand) / np.linalg.norm(Fhand)
    ok = eB < 5e-9 and eRhoMid < 1e-3 and eAero < 1e-9 and eSRP < 1e-12
    res.append(record("G8", "Environment models vs IGRF-14, NRLMSIS 2.1 and flat-plate formulas", eRhoMid, 1e-3, ok=ok, level=3,
                      note=f"IGRF shell vs direct IGRF-14 (ppigrf) {eB*1e9:.3f} nT max; MSIS table vs direct NRLMSIS with exact geodetic altitude {eRhoMid*100:.3f}%; "
                           f"panel drag vs Schaaf-Chambre by hand {eAero:.1e}; SRP vs Vallado flat plate {eSRP:.1e}",
                      detail={"igrf_nT": eB * 1e9, "rho": eRhoMid, "aero": eAero, "srp": eSRP}))

    # ---- G9 integrators: Lie-group variational integrator vs DOP853, and the LGVI's 2nd-order convergence
    from ggsim import lgvi
    cfg = base_cfg(**{"initial.euler321_deg": [4.0, 8.0, 6.0]})
    m = Model(cfg); y0 = m.initial_state(); J_ = m.shape(0).I
    T9 = 4.0 * math.floor(3 * m.orbit.period / 4.0)          # a whole number of steps for every h below
    tD, YD = integrate(m, (0, T9), y0, 60.0, 30.0, 1e-12, 1e-14)
    R0 = F.q_to_dcm(y0[:4])
    errs = []
    for h in (4.0, 2.0, 1.0):
        tl, Rl, wl = lgvi.integrate(J_, R0, y0[4:7], m.orbit, T9, h)
        k = int(round(T9 / h)); Rend = Rl[k]; RD = F.q_to_dcm(YD[-1][:4])
        errs.append(np.degrees(np.arccos(np.clip((np.trace(Rend.T @ RD) - 1) / 2, -1, 1))))
    order = math.log2(errs[1] / errs[2]) if errs[2] > 0 else float("nan")
    ok = errs[2] < 0.05 and abs(order - 2) < 0.5
    errs = errs[1:]
    res.append(record("G9", "Independent geometric integrator (LGVI) vs DOP853", errs[1], 0.05, ok=ok,
                      note=f"3 orbits: attitude difference {errs[0]:.2e} deg at h = 2 s, {errs[1]:.2e} deg at h = 1 s; observed order {order:.2f} (nominal 2)"))

    # ---- G10 Basilisk (read the cross-check result)
    bj = json.loads((ROOT / "studies" / "results" / "basilisk_crosscheck.json").read_text())
    worst = max(max(s["max_abs_diff_deg"].values()) for s in bj)
    res.append(record("G10", "Whole simulator vs Basilisk 2.12 (gravity gradient; + residual dipole)", worst, 0.1, level=3,
                      note="; ".join(f"{s['scenario']}: {max(s['max_abs_diff_deg'].values()):.1e} deg max over {s['orbits']:.1f} orbits (Basilisk step {s.get('basilisk_step_s', 0.5)} s)" for s in bj) +
                           ". Earlier 2.5% gap: sample-time misalignment in the comparison script, ggsim's linear field table, and Basilisk's once-per-step field update (error proportional to its step)",
                      detail={"scenarios": bj}))

    # ---- G11 beam elements: cantilever modes vs Euler-Bernoulli, mesh convergence
    E_, rho_, b_, t_, L_ = 2.5e9, 1240.0, 0.01, 0.005, 1.5
    A_, Iz_ = b_ * t_, b_ * t_ ** 3 / 12; Iy_ = t_ * b_ ** 3 / 12; G_ = E_ / 2.6; Jt = flex.rect_torsion_J(b_, t_)
    def cant(nel):
        n = 6 * (nel + 1); K = np.zeros((n, n)); M = np.zeros((n, n)); le = L_ / nel
        ke = flex.beam_stiffness(E_, G_, A_, Iy_, Iz_, Jt, le); me = flex.beam_mass(rho_, A_, Iy_, Iz_, le)
        for e in range(nel):
            ix = slice(6 * e, 6 * e + 12); K[ix, ix] += ke; M[ix, ix] += me
        free = slice(6, n)
        from scipy.linalg import eigh
        w2 = eigh(K[free, free], M[free, free], eigvals_only=True)
        return np.sqrt(np.sort(w2[w2 > 0]))
    w_ex = [1.875104068711961 ** 2 * math.sqrt(E_ * Iz_ / (rho_ * A_ * L_ ** 4)), 4.694091132974175 ** 2 * math.sqrt(E_ * Iz_ / (rho_ * A_ * L_ ** 4))]
    wf = cant(20); wc = cant(10)
    def nearest(ws, w): return ws[np.argmin(np.abs(ws - w))]
    e11 = max(abs(nearest(wf, w) - w) / w for w in w_ex)
    conv = abs(nearest(wf, w_ex[0]) - nearest(wc, w_ex[0])) / w_ex[0]
    res.append(record("G11", "Beam finite elements: cantilever modes vs Euler-Bernoulli", e11, 1e-2, ok=(e11 < 1e-2 and conv < 1e-3),
                      note=f"first two bending modes, 20 elements: {e11:.1e}; 10 vs 20 elements first mode {conv:.1e}; first mode {w_ex[0]/2/math.pi:.4f} Hz"))

    # ---- G12 hysteresis rod: limiting loop crosses B = 0 at +/-Hc and H = 0 at +/-Br
    Hc, Br, Bs = 12.0, 0.004, 0.025
    H, B, Eh = hysteresis.loop(400.0, Hc, Br, Bs, cycles=4, n=200000)
    def crossings(x, y):
        idx = np.where(np.sign(y[:-1]) != np.sign(y[1:]))[0]
        return [x[i] - y[i] * (x[i + 1] - x[i]) / (y[i + 1] - y[i]) for i in idx]
    hc = np.abs(crossings(H, B)); br = np.abs(crossings(B, H))
    e12 = max(abs(np.mean(hc) - Hc) / Hc, abs(np.mean(br) - Br) / Br)
    res.append(record("G12", "Hysteresis rod (Flatley-Henretty): coercive field and remanence", e12, 1e-2,
                      note=f"large-amplitude loop: H at B = 0 {np.mean(hc):.3f} A/m (Hc {Hc}), B at H = 0 {np.mean(br)*1e3:.4f} mT (Br {Br*1e3} mT); energy per cycle {Eh:.3f} J/m^3"))
    return res


if __name__ == "__main__":
    for r in run():
        print(("PASS" if r["pass"] else "FAIL"), r["id"], r["name"], f"{r['measured']:.3e} / {r['tolerance']:.0e}", "|", r["note"])
