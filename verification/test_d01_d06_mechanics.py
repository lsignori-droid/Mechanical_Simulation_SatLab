"""D1-D6: kinematics, Jacobians, generalized mass (ground and free-floating), equation of motion, energy, momentum."""
import json, math
import numpy as np
from scipy.integrate import solve_ivp, quad
from vlib import js, record, rel
from ref_mech import Mechanism

DEG = math.pi / 180


def engine_state_dump(over, alphas):
    return js(f"""
      const p = D.params({json.dumps(over)}); const bodies = D.build(p); const out = {{p, rows: []}};
      for (const a of {json.dumps(list(alphas))}) {{
        const o = {{}}, row = {{a, joints: {{}}, bodies: {{}}}};
        for (const j of D.jointNames(p)) row.joints[j] = D.jointPos(j, a, p);
        for (const b of bodies) {{ D.kin(b, a, p, o); row.bodies[b.name] = [o.u, o.v, o.Ju, o.Jv, o.Hu, o.Hv, o.kth, b.m, b.I, b.dx]; }}
        row.Mg = D.genMassGround(bodies, a, p);
        if (p.env === 'orbit') {{ const T = D.orbitTerms(bodies, a, p); row.Meff = T.Meff; row.g = T.g; row.Jc = T.Jc; row.h = T.h;
           const S = D.makeModel(p); const gm = D.genMass(S.bodies, a, p, S); row.Mtab = gm.M; row.dMtab = gm.dM; }}
        out.rows.push(row);
      }}
      return out;""")


def run():
    res = []
    alphas = np.linspace(10.0, 77.73, 41) * DEG
    over_g = {"env": "ground_horizontal", "table_mu": 0}
    E = engine_state_dump(over_g, alphas)
    p = E["p"]
    R = Mechanism(p)

    # ---- D1 kinematics: every joint, closed-form chain vs Lab; stack height L = N l cos(alpha) vs CAD stowed/deployed
    err = 0.0
    for row in E["rows"]:
        for j, xy in row["joints"].items():
            err = max(err, float(np.max(np.abs(R.joint(j, row["a"]) - np.array(xy)))))
    Lst = p["N"] * p["pitch"] * math.cos(77.73 * DEG); Ldp = p["N"] * p["pitch"] * math.cos(10 * DEG)
    res.append(record("D1", "Joint positions, constraint construction vs Lab", err, 1e-9,
                      note=f"max error over 62 joints x 41 angles; stack {Lst*1e3:.1f} mm stowed, {Ldp*1e3:.1f} mm deployed (CAD 329 / 1523 mm)",
                      level=2, detail={"max_err_m": err}))

    # ---- D2 Jacobians: link CM velocity and acceleration coefficients and link rotation rate
    errJ = errH = errk = errcm = 0.0
    for row in E["rows"]:
        a = row["a"]
        for n in R.bodies:
            u, v, Ju, Jv, Hu, Hv, kth, m, I, dx = row["bodies"][n]
            cm = R.link_cm(n, a); J = R.link_cm_J(n, a); H = R.link_cm_H(n, a)
            errcm = max(errcm, float(np.max(np.abs(cm - [u, v]))))
            errJ = max(errJ, float(np.max(np.abs(J - [Ju, Jv]))) / p["pitch"])
            errH = max(errH, float(np.max(np.abs(H - [Hu, Hv]))) / p["pitch"])
            errk = max(errk, abs(R.kth[n] - kth))
        # finite-difference check of the reference itself (5-point stencil), so the reference is also verified
    h = 1e-4; a0 = 40 * DEG
    fd = (-R.link_cm("P7", a0 + 2 * h) + 8 * R.link_cm("P7", a0 + h) - 8 * R.link_cm("P7", a0 - h) + R.link_cm("P7", a0 - 2 * h)) / (12 * h)
    fd_err = float(np.max(np.abs(fd - R.link_cm_J("P7", a0)))) / p["pitch"]
    worst = max(errJ, errH, errk, errcm / p["pitch"])
    res.append(record("D2", "Velocity and acceleration Jacobians of every body", worst, 1e-9,
                      note=f"relative to pitch; J {errJ:.1e}, H {errH:.1e}, link rate {errk:.1e}; reference self-check by 5-point differences {fd_err:.1e}",
                      detail={"J": errJ, "H": errH, "kth": errk, "cm": errcm, "fd_selfcheck": fd_err}))

    # ---- D3 generalized mass, base fixed and free floating
    eM = edM = 0.0; mass_err = 0.0
    for row in E["rows"]:
        a = row["a"]
        eM = max(eM, rel(row["Mg"]["M"], R.M_ground(a)))
        edM = max(edM, abs(row["Mg"]["dM"] - R.dM_ground(a)) / R.M_ground(a))
    for n, b in R.bodies.items():
        m_lab, I_lab = E["rows"][0]["bodies"][n][7], E["rows"][0]["bodies"][n][8]
        mass_err = max(mass_err, rel(m_lab, b["m"]), rel(I_lab, b["I"]))
    Eo = engine_state_dump({"env": "orbit"}, alphas)
    Ro = Mechanism(Eo["p"])
    eMo = eMt = edMt = 0.0
    for row in Eo["rows"]:
        a = row["a"]; Mref, q = Ro.M_orbit(a)
        eMo = max(eMo, rel(row["Meff"], Mref))
        eMt = max(eMt, rel(row["Mtab"], Mref))
        hh = 1e-5; dref = (Ro.M_orbit(a + hh)[0] - Ro.M_orbit(a - hh)[0]) / (2 * hh)
        edMt = max(edMt, abs(row["dMtab"] - dref) / Mref)
    worst = max(eM, edM, mass_err, eMo)
    res.append(record("D3", "Generalized mass M(alpha) and dM/dalpha", worst, 1e-9,
                      note=(f"base fixed: M {eM:.1e}, dM {edM:.1e}; link mass and inertia {mass_err:.1e}; "
                            f"free floating (independent energy minimisation over bus velocities) {eMo:.1e}; "
                            f"Lab's interpolation table {eMt:.1e} (M), {edMt:.1e} (dM)"),
                      detail={"M_ground": eM, "dM_ground": edM, "mass": mass_err, "M_orbit": eMo, "M_table": eMt, "dM_table": edMt}))

    # ---- D6 free floating: total momentum with the Lab's bus rate and the CM constraint
    worstP = worstH = 0.0
    for row in Eo["rows"][::5]:
        a = row["a"]
        g = np.array(row["g"]); Jc = np.array(row["Jc"])
        # Lab: Omega_bus = -g alpha_dot. Linear momentum zero <=> V_bus = -(Jc + Omega x rc) ... use reference minimiser for V
        _, qref = Ro.M_orbit(a)
        Om = -g
        # with the Lab's Omega, the V that zeroes linear momentum is unique; the reference's V must give zero momentum
        A, b, c = Ro.orbit_quadratic(a)
        V = np.linalg.solve(A[:3, :3], -(b[:3] + A[:3, 3:] @ Om))
        P, H, sc = Ro.momentum(a, np.concatenate([V, Om]))
        worstP = max(worstP, np.linalg.norm(P) / sc); worstH = max(worstH, np.linalg.norm(H) / sc)
    res.append(record("D6", "Free floating: total linear and angular momentum stay zero", max(worstP, worstH), 1e-9,
                      note=f"Lab bus rate in the reference momentum sum; linear {worstP:.1e}, angular {worstH:.1e} of the largest part momentum",
                      detail={"P": worstP, "H": worstH}))

    # ---- D4 and D5: frictionless deployment, constant force (measured-curve input so no ramp), base fixed and orbit
    F = 0.0136
    for env, Mfun, dMfun, tag in [("ground_horizontal", R.M_ground, R.dM_ground, "base fixed"), ("orbit", None, None, "free floating")]:
        over = {"env": env, "table_mu": 0, "mu_pin": 0, "mu_slot": 0, "mu_pin_s": 0, "mu_slot_s": 0,
                "spring_curve": [[0.0, F], [10.0, F]], "spring_retract": 1.0, "t_max": 2000, "rtol": 1e-10, "atol": 1e-13}
        sim = js(f"""const p = D.params({json.dumps(over)}); const r = D.simulate(p, {{record: 0.5, hmax: 0.05, t_max: 2000}});
                     return {{t: r.H.t, a: r.H.a, ad: r.H.ad, KE: r.H.KE, Wsp: r.H.Wsp, Wfr: r.H.Wfr, latchT: r.latchT, latchSpeed: r.latchSpeed, latchAdot: r.latchAdot, p}};""")
        pp = sim["p"]; Rm = Mechanism(pp)
        if env == "orbit":
            Mfun = lambda a: Rm.M_orbit(a)[0]
            dMfun = lambda a: (Rm.M_orbit(a + 1e-6)[0] - Rm.M_orbit(a - 1e-6)[0]) / 2e-6
        l = pp["pitch"]; a0, af = pp["alpha_stow_deg"] * DEG, pp["alpha_final_deg"] * DEG
        # D5: energy quadrature. Work by the spring as B moves from l sin a0 to l sin a: W = F l (sin a0 - sin a)
        W = lambda a: F * l * (math.sin(a0) - math.sin(a))
        ad_of = lambda a: -math.sqrt(2 * W(a) / Mfun(a))
        # t = int_af^a0 da / |ad|; substitute a = a0 - x^2 to remove the 1/sqrt singularity at the start
        X = math.sqrt(a0 - af)
        tq, _ = quad(lambda x: 2 * x / abs(ad_of(a0 - x * x)) if x > 0 else 2 / math.sqrt(2 * F * l * math.cos(a0) / Mfun(a0)), 0, X, limit=400, epsabs=1e-12, epsrel=1e-12)
        vq = abs(pp["N"] * l * math.sin(af) * ad_of(af))          # the Lab reports the top-section speed at the latch
        e_t, e_v = rel(sim["latchT"], tq), rel(sim["latchSpeed"], vq)
        # energy along the Lab's own trajectory, judged with the reference mass and the reference spring work
        ta, aa, ada = np.array(sim["t"]), np.array(sim["a"]), np.array(sim["ad"])
        keep = ta < sim["latchT"]
        KEr = np.array([0.5 * Mfun(x) * y * y for x, y in zip(aa[keep], ada[keep])])
        Wr = np.array([W(x) for x in aa[keep]])
        drift = float(np.max(np.abs(KEr - Wr))) / W(af)
        res.append(record("D5" + ("a" if env != "orbit" else "b"), f"Energy and deploy time, no friction, {tag}", max(e_t, e_v), 1e-3,
                          note=f"quadrature {tq:.4f} s, top {vq*100:.5f} cm/s; Lab {sim['latchT']:.4f} s, {sim['latchSpeed']*100:.5f} cm/s; energy error along the Lab trajectory {drift:.1e} of the final energy",
                          ok=(max(e_t, e_v) <= 1e-3 and drift <= 1e-6),
                          detail={"t_ref": tq, "v_ref": vq, "t_lab": sim["latchT"], "v_lab": sim["latchSpeed"], "energy_drift": drift}))
        # D4: Lagrange ODE integrated independently with SciPy (DOP853, tight tolerances)
        def rhs(t, y):
            a, ad = y
            Q = -F * l * math.cos(a)
            return [ad, (Q - 0.5 * dMfun(a) * ad * ad) / Mfun(a)]
        ev = lambda t, y: y[0] - af; ev.terminal = True
        sol = solve_ivp(rhs, (0, 4 * tq), [a0, 0.0], method="DOP853", rtol=1e-11, atol=1e-13, events=ev, dense_output=True)
        tl = np.array(sim["t"]); al = np.array(sim["a"])
        mask = tl < sol.t_events[0][0]
        da = float(np.max(np.abs(sol.sol(tl[mask])[0] - al[mask])))
        res.append(record("D4" + ("a" if env != "orbit" else "b"), f"Equation of motion vs SciPy integration of the reference Lagrangian, {tag}", da, 1e-6,
                          note=f"max |alpha_lab - alpha_ref| over {mask.sum()} samples; latch time ref {sol.t_events[0][0]:.4f} s",
                          detail={"max_dalpha": da, "t_latch_ode": float(sol.t_events[0][0])}))
    return res


if __name__ == "__main__":
    for r in run():
        print(("PASS" if r["pass"] else "FAIL"), r["id"], r["name"], f"{r['measured']:.3e} / {r['tolerance']:.0e}", "|", r["note"])
