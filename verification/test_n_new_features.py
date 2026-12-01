"""N1-N10: features added 18-28 Nov 2026 (v0.6.2): stowing limit and stowed length, pins in caps, kickoff spring,
solar shards (Lab and ggsim), shading, albedo view factor, B-dot detumble, the mission integrator and momentum
through a deployment that starts while tumbling. Every reference is built here without the code under test."""
import math, sys, pathlib
import numpy as np
from vlib import js, record, rel

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))


# ---------------------------------------------------------------- geometry helpers (independent)
def rect(cx, cz, ax, L, W):
    """Corners of a link outline (rect ends) centred at (cx, cz) with unit axis ax in the x-z plane."""
    n = np.array([ax[1], -ax[0]])
    c = np.array([cx, cz]); a = np.asarray(ax) * L / 2; b = n * W / 2
    return np.array([c - a - b, c + a - b, c + a + b, c - a + b])


def overlap(P, Q):
    """Separating-axis test for two convex polygons; True if their interiors overlap."""
    for poly in (P, Q):
        for i in range(len(poly)):
            e = poly[(i + 1) % len(poly)] - poly[i]
            n = np.array([-e[1], e[0]])
            a, b = P @ n, Q @ n
            if a.max() <= b.min() + 1e-15 or b.max() <= a.min() + 1e-15:
                return False
    return True


def point_in_poly(x, y, poly):
    inside = np.zeros_like(x, bool)
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i]; x2, y2 = poly[(i + 1) % n]
        cond = ((y1 > y) != (y2 > y)) & (x < (x2 - x1) * (y - y1) / (y2 - y1 + 1e-300) + x1)
        inside ^= cond
    return inside


# ---------------------------------------------------------------- Lab
def n1_stow():
    p = js("return D.params({});", defaults=True)
    info = js("const p = D.params({}); return D.stowInfo(p);", defaults=True)
    l, L, W, clr = p["pitch"], p["link_len"], p["link_w"], p["stow_clear"]

    def touches(aDeg):        # two same-layer links of neighbouring stages, each grown by half the clearance
        a = math.radians(aDeg); h = l * math.cos(a); ax = (math.sin(a), math.cos(a))
        return overlap(rect(0, 0.5 * h, ax, L + clr, W + clr), rect(0, 1.5 * h, ax, L + clr, W + clr))
    lo, hi = 45.0, 89.99
    assert not touches(lo) and touches(hi)
    for _ in range(80):
        m = (lo + hi) / 2
        if touches(m): hi = m
        else: lo = m
    e1 = abs(lo - info["aMax"])
    # stowed length: z extent of every link outline at the limit + top + base
    a = math.radians(info["aMax"]); h = l * math.cos(a); zmin, zmax = 1e9, -1e9
    for k in range(p["N"]):
        for s in (1, -1):
            c = rect(0, (k + 0.5) * h, (s * math.sin(a), math.cos(a)), L, W)
            zmin, zmax = min(zmin, c[:, 1].min()), max(zmax, c[:, 1].max())
    Lref = zmax - zmin + p["top_dims"][2] + p["base_w"]
    e2 = rel(info["Lmin"], Lref)
    return record("N1", "Closest stow angle (polygon contact search) and stowed length (outline extent)", max(e1 / 90, e2), 1e-9,
                  note=f"contact at {lo:.6f} deg vs Lab {info['aMax']:.6f} deg; stowed length {Lref * 1e3:.3f} mm vs "
                       f"{info['Lmin'] * 1e3:.3f} mm; {p['N']} stages need {info['Lmin'] * 1e3:.0f} mm, {info['nFit']} fit in {info['env'] * 1e3:.0f} mm",
                  detail={"a_contact": lo, "a_lab": info["aMax"], "L_ref": Lref, "L_lab": info["Lmin"], "nFit": info["nFit"]})


def n2_pin():
    """Pin across the gap between caps: Hermite-beam FE, clamped at one cap, guided (no rotation) at the other."""
    p = js("return D.params({});", defaults=True)
    lab = js("const p = D.params({}); return Object.assign(D.pinBend(p, 1.0), {E: p.pin_E, d: p.pin_d, gap: p.layer_gap, pr: p.cap_protrude});", defaults=True)
    Lb, E, d = lab["clear"], lab["E"], lab["d"]
    I = math.pi * d ** 4 / 64; n = 40; le = Lb / n
    K = np.zeros((2 * n + 2, 2 * n + 2))
    k = E * I / le ** 3 * np.array([[12, 6 * le, -12, 6 * le], [6 * le, 4 * le * le, -6 * le, 2 * le * le],
                                    [-12, -6 * le, 12, -6 * le], [6 * le, 2 * le * le, -6 * le, 4 * le * le]])
    for e in range(n):
        idx = [2 * e, 2 * e + 1, 2 * e + 2, 2 * e + 3]
        K[np.ix_(idx, idx)] += k
    f = np.zeros(2 * n + 2); f[2 * n] = 1.0
    free = [i for i in range(2 * n + 2) if i not in (0, 1, 2 * n + 1)]
    u = np.zeros(2 * n + 2); u[free] = np.linalg.solve(K[np.ix_(free, free)], f[free])
    delta = u[2 * n]
    M0 = (k @ u[0:4])[1]                 # end moment on the clamped element
    sig = abs(M0) * (d / 2) / I
    errs = [rel(lab["delta"], delta), rel(lab["M"], abs(M0)), rel(lab["sigma"], sig), rel(lab["k"], 1 / delta)]
    return record("N2", "Pin bending between the caps vs a beam finite-element model (clamped / guided)", max(errs), 1e-9,
                  note=f"gap {Lb * 1e3:.1f} mm, {d * 1e3:.1f} mm pin, E {E / 1e9:.2f} GPa: deflection {delta * 1e6:.3f} um/N, "
                       f"end moment {abs(M0) * 1e3:.3f} N mm/N, stiffness {1 / delta:.4g} N/m (all match to {max(errs):.1e})")


def n3_kick():
    r = js("""const p = D.params({alpha_stow_deg: D.stowInfo(D.params({})).aMax});
      const k = D.kickNeeded(p);
      const run = (F) => { const q = D.finalize(Object.assign({}, p, {kick_F: F, mu_pin: p.mu_hi, mu_slot: p.mu_hi,
            mu_pin_s: p.mu_hi * p.mu_pin_s / p.mu_pin, mu_slot_s: p.mu_hi * p.mu_slot_s / p.mu_slot}));
          const s = D.simulate(q, {quick: true, hmax: 0.5, record: 0, Fscale: 1 - p.spring_tol, tooSlowAt: p.t_deploy_max, t_max: 1.05 * p.t_deploy_max});
          return s.deployed && s.latchT <= p.t_deploy_max; };
      return {F: k.F, needed: k.needed, above: k.F ? run(1.03 * k.F) : null, below: k.F ? run(0.97 * k.F) : null,
              f0: D.kickForce(p.pitch * Math.sin(p.alpha_stow_deg * Math.PI / 180), Object.assign({}, p, {kick_F: 1})),
              fhalf: D.kickForce(p.pitch * Math.sin(p.alpha_stow_deg * Math.PI / 180) - p.kick_stroke / 2, Object.assign({}, p, {kick_F: 1})),
              fend: D.kickForce(p.pitch * Math.sin(p.alpha_stow_deg * Math.PI / 180) - p.kick_stroke, Object.assign({}, p, {kick_F: 1}))};""", defaults=True)
    ok = (r["needed"] and r["above"] is True and r["below"] is False and abs(r["f0"] - 1) < 1e-12
          and abs(r["fhalf"] - 0.5) < 1e-12 and abs(r["fend"]) < 1e-12)
    return record("N3", "Kickoff spring: linear over its stroke, and the sized force is the threshold (3% above deploys, 3% below does not)",
                  0.0, 0.0, ok=ok, note=f"needed {r['F'] * 1e3:.3f} mN at the stow limit with the weakest spring and highest friction; "
                                        f"+3%: {'deploys' if r['above'] else 'stalls'}, -3%: {'deploys' if r['below'] else 'stalls'}; force at 0, 1/2, 1 stroke {r['f0']:.3f}, {r['fhalf']:.3f}, {r['fend']:.3f}")


def n4_shards():
    from ggsim.solar import free_area
    p = js("return D.params({});", defaults=True)
    worst_area, worst_out, overlaps, fills = 0.0, 0, 0, []
    for seed in (1, 7, 11, 23, 40):
        lay = js(f"return D.shardLayout(D.params({{}}), {seed});", defaults=True)
        L, W, l, kp, edge = p["link_len"], p["link_w"], p["pitch"], p["solar_keep"], 0.0005
        g = 2.5e-5
        X, Y = np.meshgrid(np.arange(-L / 2, L / 2, g) + g / 2, np.arange(-W / 2, W / 2, g) + g / 2)
        cover = np.zeros_like(X, int)
        for s in lay["shards"]:
            P = np.array(s["poly"])
            m = point_in_poly(X, Y, P)
            cover += m
            worst_area = max(worst_area, rel(m.sum() * g * g, s["area"]) if s["area"] > 2e-6 else 0)
            for x, y in P:     # every corner in the face, outside every hole keep-out
                if abs(y) > W / 2 - edge + 1e-12 or abs(x) > L / 2 - edge + 1e-12 or min(abs(x - xh) for xh in (-l / 2, 0, l / 2)) < kp / 2 - 1e-12:
                    worst_out += 1
        overlaps += int((cover > 1).sum())
        fills.append((lay["area"], lay["free"], max(s["area"] for s in lay["shards"])))
    fp = free_area(p["link_len"], p["pitch"], p["link_w"], p["solar_keep"])
    fill_ok = all(a >= p["solar_fill"] * f - 1e-15 and a < p["solar_fill"] * f + mx for a, f, mx in fills)
    ok = worst_area < 0.01 and worst_out == 0 and overlaps == 0 and fill_ok and rel(fp, fills[0][1]) < 1e-12
    return record("N4", "Shard layout: areas by rasterising, inside the face and keep-outs, no overlaps, fill reached; free area in ggsim = Lab",
                  worst_area, 0.01, ok=ok, note=f"5 layouts: worst area error {worst_area:.1e} (25 um raster), corners outside {worst_out}, "
                                                f"overlapping raster cells {overlaps}; free area {fills[0][1] * 1e6:.1f} mm2 in both programs")


def n5_solar():
    from ggsim import config
    from ggsim.massprops import MassModel
    from ggsim.solar import BoomSolar
    r = js("""const p = D.params({}); const o = [[0,0],[0,90],[80,90],[30,0],[55,45]].map(([b,y]) => D.solarEstimate(p, b, y));
              return {o, alt: p.solar_alt_km, area: D.shardLayout(p, 11).area, N: p.N};""", defaults=True)
    e0 = r["o"][0]; Pn = e0["Pnormal"]
    R = 6378.137e3 + r["alt"] * 1e3; phi = math.asin(6371e3 / R)
    exact0 = Pn * (4 - 2 * (1 - math.cos(phi))) / (2 * math.pi)       # beta 0, yaw 0: |sin u| outside the shadow
    exact80 = Pn * math.sin(math.radians(80))                       # beta 80, yaw 90: constant, no eclipse
    errs = {"beta0_yaw0": rel(e0["avg"], exact0), "beta0_yaw90": abs(r["o"][1]["avg"]), "beta80_yaw90": rel(r["o"][2]["avg"], exact80)}
    # ggsim, no shading and no albedo, same cell area per face: must reproduce the Lab estimate
    cfg = config.load(pathlib.Path(__file__).resolve().parents[1] / "config" / "prototype_assembly1.yaml")
    bs = BoomSolar(MassModel(cfg), {**cfg["solar"], "cell_area_per_face_m2": r["area"]}, r["alt"] * 1e3)
    cross = max(abs(bs.ideal_orbit(b, y, r["alt"] * 1e3, shading=False, albedo=0.0)["avg_direct_W"] - o["avg"]) / Pn
                for (b, y), o in zip([(0, 0), (0, 90), (80, 90), (30, 0), (55, 45)], r["o"]))
    worst = max(errs["beta0_yaw0"] / 2e-3, errs["beta0_yaw90"] / 1e-12, errs["beta80_yaw90"] / 1e-12, cross / 1e-9)
    return record("N5", "Orbit-average boom power vs closed forms (beta 0 and 80) and Lab vs ggsim at five Sun/yaw cases",
                  worst, 1.0, note=f"beta 0 yaw 0: {e0['avg']:.4f} W vs exact {exact0:.4f} W ({errs['beta0_yaw0']:.1e}, 720-point orbit); "
                                   f"beta 80 yaw 90 {errs['beta80_yaw90']:.1e}; yaw 90 at beta 0 gives {errs['beta0_yaw90']:.1e} W; "
                                   f"ggsim = Lab to {cross:.1e} of full-Sun power. Measured is the worst error over its own limit",
                  detail={"errs": errs, "cross": cross})


def n6_shading_albedo():
    from ggsim import config
    from ggsim.massprops import MassModel
    from ggsim.solar import BoomSolar, view_factor_table, R_EARTH_MEAN
    cfg = config.load(pathlib.Path(__file__).resolve().parents[1] / "config" / "prototype_assembly1.yaml")
    mm = MassModel(cfg); bs = BoomSolar(mm, cfg["solar"])
    n, pts, boxes = bs.faces(mm.a_final)
    # Sun along -x_B: the faces turned to the Sun look at the body; a point is shaded iff it lies beside the body
    # (its y and z inside the body's box: the ray runs straight along -x into it). Sun along +x_B: nothing in the way.
    (cb, hb) = boxes[0]
    s = np.array([-1.0, 0.0, 0.0]); on = n @ s > 0
    P = pts[on].reshape(-1, 3)
    beside = (np.abs(P[:, 1] - cb[1]) <= hb[1]) & (np.abs(P[:, 2] - cb[2]) <= hb[2]) & (P[:, 0] > cb[0] + hb[0])
    (tc, th) = boxes[1]
    beside |= (np.abs(P[:, 1] - tc[1]) <= th[1]) & (np.abs(P[:, 2] - tc[2]) <= th[2]) & (P[:, 0] > tc[0] + th[0])
    exp_lit = 1 - beside.mean()
    d1, _, sh1 = bs.power(s, mm.a_final, False)
    _, _, sh2 = bs.power(-s, mm.a_final, False)
    e_sh = max(abs(sh1 - exp_lit), abs(sh2 - 1.0))
    H = 1 + 550e3 / R_EARTH_MEAN
    lams, Fv = view_factor_table(550e3)
    F0, F90 = 1 / H ** 2, (math.atan(1 / math.sqrt(H * H - 1)) - math.sqrt(H * H - 1) / H ** 2) / math.pi
    e_vf = max(rel(Fv[0], F0), rel(Fv[90], F90), abs(Fv[-1]))
    ok = e_sh < 1e-12 and e_vf < 1e-4
    return record("N6", "Shading by the body (ray cast vs box geometry by hand) and the albedo view factor vs closed forms",
                  e_vf, 1e-4, ok=ok, note=f"Sun from the body side: {sh1:.4f} of the faces' points lit vs {exp_lit:.4f} by hand; from the other side {sh2:.4f}; "
                                          f"view factor facing nadir {Fv[0]:.6f} vs 1/H^2 {F0:.6f}, edge-on {Fv[90]:.6f} vs {F90:.6f}, facing zenith {Fv[-1]:.1e}")


# ---------------------------------------------------------------- ggsim mission
def _mission(over_cfg, mo):
    from ggsim import config
    from ggsim.mission import Mission
    cfg = config.load(pathlib.Path(__file__).resolve().parents[1] / "config" / "prototype_assembly1.yaml")
    for k, v in over_cfg.items():
        config.set_dotted(cfg, k, v)
    return Mission(cfg, mo)


def n7_bdot():
    """Torque-free body, constant inertial field: B-dot torque m x B is perpendicular to B, so the angular momentum
    along B is conserved exactly and the rest decays; kinetic energy falls."""
    from ggsim import frames as F
    M = _mission({"torques.gravity_gradient": False, "torques.aero": False, "torques.srp": False,
                  "environment.residual_dipole_Am2": [0, 0, 0]},
                 {"tipoff_rate_degps": 8.0, "seed": 3, "deploy_at_s": 1e9, "t_max_orbits": 0.5, "record_s": 60.0, "bdot_gain_mult": 4.0})
    B0 = np.array([1.5e-5, -2.0e-5, 3.0e-5])
    M.model.field = lambda r, t: B0
    r = M.run(with_power=False)
    I = M.model.mm.props(M.a_stow).I
    H = np.array([F.q_to_dcm(q) @ (I @ w) for q, w in zip(r["q"], np.array(r["w"]))])
    bh = B0 / np.linalg.norm(B0)
    Hpar = H @ bh; Hperp = np.linalg.norm(H - np.outer(Hpar, bh), axis=1)
    T = np.array([0.5 * w @ I @ w for w in r["w"]])
    e_par = np.max(np.abs(Hpar - Hpar[0])) / np.linalg.norm(H[0])
    ok = e_par < 1e-8 and Hperp[-1] < 0.05 * Hperp[0] and T[-1] < T[0]
    return record("N7", "B-dot in a constant field: momentum along B conserved, momentum across B removed", e_par, 1e-8, ok=ok,
                  note=f"along B drifts {e_par:.1e} of |H|; across B {Hperp[0]:.2e} -> {Hperp[-1]:.2e} N m s in half an orbit; "
                       f"energy {T[0]:.2e} -> {T[-1]:.2e} J")


def n8_integrator():
    """Mission RK4 (torquers off) vs ggsim's DOP853 run of the same equations, gravity gradient on, 3000 s."""
    from ggsim.dynamics import integrate
    from ggsim import frames as F
    M = _mission({"torques.aero": False, "torques.srp": False, "environment.residual_dipole_Am2": [0, 0, 0]},
                 {"tipoff_rate_degps": 5.0, "seed": 5, "m_max_Am2": 0.0, "deploy_at_s": 1e9})
    y0 = M.initial_state()
    y = y0.copy(); t = 0.0
    while t < 3000.0 - 1e-9:
        y = M._rk4(t, t + 1.0, y); t += 1.0
    _, Y = integrate(M.model, (0.0, 3000.0), y0, 3000.0, 1.0, 1e-12, 1e-14)
    dq = F.q_to_dcm(y[:4]).T @ F.q_to_dcm(Y[-1][:4])
    ang = math.acos(max(-1, min(1, (np.trace(dq) - 1) / 2)))
    dw = np.linalg.norm(y[4:7] - Y[-1][4:7]) / np.linalg.norm(Y[-1][4:7])
    return record("N8", "Mission integrator (fixed-step RK4) vs DOP853, 3000 s tumbling at 5 deg/s with gravity gradient", max(ang, dw), 1e-6,
                  note=f"attitude differs by {math.degrees(ang) * 3600:.2e} arcsec, rate by {dw:.1e} relative")


def n9_deploy_tumbling():
    """Deploying while tumbling, no external torque: inertial angular momentum conserved through the deployment;
    the rate falls by about the ratio of the inertias."""
    from ggsim import frames as F
    M = _mission({"torques.gravity_gradient": False, "torques.aero": False, "torques.srp": False,
                  "environment.residual_dipole_Am2": [0, 0, 0]},
                 {"tipoff_rate_degps": 10.0, "seed": 2, "m_max_Am2": 0.0, "deploy_at_s": 30.0, "deploy_duration_s": 110.0,
                  "t_max_orbits": 0.04, "record_s": 1.0, "step_rad": 0.01})
    r = M.run(with_power=False)
    m = M.model
    from ggsim.pantograph import QuinticProfile
    m.profile = QuinticProfile(M.a_stow, M.a_final, r["t_deploy_s"], 110.0)      # the run left the final shape in place
    H = []
    for t, q, w in zip(r["t"], r["q"], r["w"]):
        s = m.shape(t); H.append(F.q_to_dcm(q) @ (s.I @ w + s.h))
    H = np.array(H); e = np.max(np.linalg.norm(H - H[0], axis=1)) / np.linalg.norm(H[0])
    w0, w1 = r["rate"][0], r["rate"][-1]
    return record("N9", "Momentum through a deployment that starts while tumbling (10 deg/s, no torques)", e, 1e-8,
                  note=f"|H| constant to {e:.1e} with 0.01 rad steps (2e-8 at the 0.03 rad default, RK4 error); body rate {w0:.2f} -> {w1:.2f} deg/s as the boom opens (inertia grows)")


def n10_spin_deploy():
    """Lab deployment starting while the craft turns (orbit, frictionless, constant spring force): latch speed and
    time vs energy quadrature with the reference mechanism. Momentum fixed in the body: the rotation hands the
    mechanism V(a0) - V(a), V = 1/2 H^T IL^-1 H, IL the locked inertia from the reference's kinetic-energy form."""
    import json
    from scipy.integrate import quad
    from ref_mech import Mechanism
    F = 0.0136
    worst, notes = 0.0, []
    for ax, rate in (("x", 10.0), ("y", 10.0), ("z", 10.0), ("x", 2.0)):
        over = {"env": "orbit", "mu_pin": 0, "mu_slot": 0, "mu_pin_s": 0, "mu_slot_s": 0, "spring_curve": [[0.0, F], [10.0, F]],
                "spring_retract": 1.0, "t_max": 2000, "rtol": 1e-10, "atol": 1e-13, "spin_degps": rate, "spin_axis": ax}
        sim = js(f"""const p = D.params({json.dumps(over)}); const r = D.simulate(p, {{record: 0, hmax: 0.05, t_max: 2000}});
                     return {{latchT: r.latchT, latchSpeed: r.latchSpeed, spin: r.spin, p}};""")
        pp = sim["p"]; Rm = Mechanism(pp)
        def IL(a):
            A, _, _ = Rm.orbit_quadratic(a)
            return A[3:, 3:] - A[3:, :3] @ np.linalg.solve(A[:3, :3], A[:3, 3:])
        l = pp["pitch"]; a0, af = math.radians(pp["alpha_stow_deg"]), math.radians(pp["alpha_final_deg"])
        e = {"x": [1, 0, 0], "y": [0, 1, 0], "z": [0, 0, 1]}[ax]
        H = IL(a0) @ (math.radians(rate) * np.array(e, float))
        V = lambda a: 0.5 * H @ np.linalg.solve(IL(a), H)
        Mf = lambda a: Rm.M_orbit(a)[0]
        Wt = lambda a: F * l * (math.sin(a0) - math.sin(a)) + V(a0) - V(a)
        adf = lambda a: -math.sqrt(2 * Wt(a) / Mf(a))
        X = math.sqrt(a0 - af)
        dV0 = (V(a0 - 1e-6) - V(a0)) / 1e-6
        tq, _ = quad(lambda x: 2 * x / abs(adf(a0 - x * x)) if x > 0 else 2 / math.sqrt(2 * (F * l * math.cos(a0) + dV0) / Mf(a0)),
                     0, X, limit=400, epsabs=1e-12, epsrel=1e-12)
        vq = abs(pp["N"] * l * math.sin(af) * adf(af))
        released = V(a0) - V(af)
        err = max(rel(sim["latchT"], tq), rel(sim["latchSpeed"], vq), rel(sim["spin"]["released"], released))
        worst = max(worst, err)
        notes.append(f"{ax} {rate:.0f} deg/s: {sim['latchT']:.2f} s / {sim['latchSpeed'] * 100:.3f} cm/s vs {tq:.2f} s / {vq * 100:.3f} cm/s, "
                     f"{released * 1e3:.3f} mJ from the rotation")
    return record("N10", "Deploying while turning: latch time, speed and energy from the rotation vs energy quadrature (reference inertia)",
                  worst, 1e-3, note="; ".join(notes))


def run():
    return [n1_stow(), n2_pin(), n3_kick(), n4_shards(), n5_solar(), n6_shading_albedo(), n7_bdot(), n8_integrator(), n9_deploy_tumbling(),
            n10_spin_deploy()]


if __name__ == "__main__":
    for r in run():
        print(("PASS" if r["pass"] else "FAIL"), r["id"], r["name"], f"{r['measured']:.3e} / {r['tolerance']:.0e}", "|", r["note"])
