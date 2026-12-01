"""D7-D11: pin forces (Newton-Euler vs Lab sweep), friction virtual work, Coulomb solve, breakaway, self-locking."""
import json, math
import numpy as np
from scipy.optimize import brentq
from vlib import js, record, rel
from ref_ne import NE

DEG = math.pi / 180
STATES = [(77.0, -1e-3), (60.0, -5e-3), (40.0, -1e-2), (20.0, -2e-2), (11.0, -3e-2)]


def lab_sweep(over, a, ad, add, tq, fB, fD, extB):
    return js(f"""const p = D.params({json.dumps(over)}); const S = D.makeModel(p); S.dir = -1;
      const r = D.sweep(S, {a}, {ad}, {add}, {{tq: {json.dumps(tq)}, slotB: {fB}, slotD: {fD}}}, {extB}, [0, 0]);
      const F = {{}}; for (const j of S.joints) F[j] = r.F[j]; return {{F, NB: r.NB, ND: r.ND, resid: r.resid}};""")


def lab_accel(over, a, ad):
    return js(f"""const p = D.params({json.dumps(over)}); const S = D.makeModel(p);
      const r = D.accel(S, {a}, {ad}, false, 1); const F = {{}}; for (const j of S.joints) F[j] = r.res.F[j];
      return {{add: r.add, stuck: !!r.stuck, jam: !!r.jam, Qd: r.Qd, Qf: r.Qf, F, NB: r.res.NB, ND: r.res.ND, p}};""")


def virtual_work_Q(ne, a, tq, fB, fD):
    """Generalized friction force from the virtual-work principle: sum tau |relative rate per alpha_dot| + slot f |slide rate|."""
    R = ne.R; q = 0.0
    for j, t in tq.items():
        on, other = (f"P{R.N - 1}", "top") if j == "D" else ne.owner[j]
        q += t * abs(ne._rate(on) - ne._rate(other))
    q += fB * abs(R.jac("B", a)[0]) + fD * abs(R.jac("D", a)[0])
    return q


def run():
    res = []
    for env in ["ground_vertical", "ground_horizontal"]:
        over = {"env": env, "table_mu": 0, "mu_pin": 0.3, "mu_slot": 0.3, "mu_pin_s": 0.345, "mu_slot_s": 0.345}
        p = lab_accel(over, 1.0, -1e-3)["p"]
        ne = NE(p)
        # ---- D7 linear: forces with a fixed set of friction couples, NE add -> Lab sweep forces
        worstF = worstR = worstVW = 0.0; scale = 0.0
        rng = np.random.default_rng(1)
        for adeg, ad in STATES:
            a = adeg * DEG; extB = -0.0136
            tq = {j: float(rng.uniform(0, 2e-5)) for j in ne.joints + ["D"]}
            fB, fD = float(rng.uniform(0, 2e-3)), float(rng.uniform(0, 2e-3))
            x, cond = ne.solve_linear(a, ad, tq, fB, fD, extB, sgn=np.sign(ad))
            add = x[0]; F = ne.forces(x)
            L = lab_sweep(over, a, ad, add, tq, fB, fD, extB)
            for j in ne.joints:
                worstF = max(worstF, float(np.max(np.abs(np.array(L["F"][j]) - F[j]))))
                scale = max(scale, float(np.hypot(*F[j])))
            worstR = max(worstR, abs(L["resid"]))
            # D8 virtual work: Lagrange with Q_f from virtual work must give the NE alpha_ddot
            M = ne.R.M_ground(a); dM = ne.R.dM_ground(a)
            Qd = extB * ne.R.jac("B", a)[0] + sum(b["m"] * (ne.g @ ne.R.link_cm_J(n, a)) for n, b in ne.R.bodies.items()) \
                 + ne.R.slider_m * (ne.g @ ne.R.jac("B", a)) + (ne.R.top_m * (ne.g @ ne.R.jac("C", a)) if ne.R.has_top else 0)
            Qf = virtual_work_Q(ne, a, tq, fB, fD)
            addL = (Qd - Qf * np.sign(ad) - 0.5 * dM * ad * ad) / M
            worstVW = max(worstVW, rel(addL, add))
        res.append(record("D7" + ("a" if env == "ground_vertical" else "b"), f"Pin forces, global Newton-Euler vs Lab sweep ({env.replace('_', ' ')})",
                          max(worstF / scale, worstR / scale), 1e-9,
                          note=f"125 equations solved at once vs the Lab's stage-by-stage sweep; force error {worstF/scale:.1e} of the largest pin load, slider closure residual {worstR/scale:.1e}",
                          detail={"force": worstF / scale, "resid": worstR / scale}))
        res.append(record("D8" + ("a" if env == "ground_vertical" else "b"), f"Friction generalized force by virtual work ({env.replace('_', ' ')})", worstVW, 1e-9,
                          note="Lagrange alpha_ddot with Q_f = sum tau |relative rotation| + slot force |slide rate| equals the Newton-Euler alpha_ddot", detail={"rel": worstVW}))
        # ---- D9 full Coulomb solve vs Lab accel
        worstA = worstFc = 0.0; rows = []
        for adeg, ad in STATES:
            a = adeg * DEG
            L = lab_accel(over, a, ad)
            x, r_, ok = ne.solve_coulomb(a, ad, 0.3, 0.3, extB=-0.0136 * 0.9, sgn=np.sign(ad))
            F = ne.forces(x); sc = max(np.hypot(*F[j]) for j in ne.joints)
            if L["jam"] or r_ > 1e-9 * sc:
                # Lab says no sliding solution (jam). The reference must agree: no root from 12 starts (least squares)
                from scipy.optimize import least_squares
                def resid(z):
                    tq, fB, fD = ne.friction_from(z, 0.3, 0.3)
                    A_, b_ = ne.equations(a, ad, tq, fB, fD, -0.0136 * 0.9, np.sign(ad)); return A_ @ z - b_
                x0, _ = ne.solve_linear(a, ad, extB=-0.0136 * 0.9, sgn=np.sign(ad))
                g = np.random.default_rng(0); best = np.inf
                for kk in range(12):
                    sol = least_squares(resid, x0 * (1 + g.normal(0, 0.5 * (kk > 0), x0.size)), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
                    best = min(best, float(np.max(np.abs(sol.fun))))
                agree = bool(L["jam"]) and best > 1e-6 * sc
                rows.append({"alpha_deg": adeg, "lab": "jam", "ref_min_residual": best / sc, "agree": agree})
                if not agree:
                    worstA = np.inf
                continue
            ea = rel(L["add"], x[0]); worstA = max(worstA, ea)
            ef = max(float(np.max(np.abs(np.array(L["F"][j]) - F[j]))) for j in ne.joints) / sc
            worstFc = max(worstFc, ef)
            rows.append({"alpha_deg": adeg, "add_lab": L["add"], "add_ref": x[0], "rel": ea, "force_rel": ef, "ref_residual": r_})
        res.append(record("D9" + ("a" if env == "ground_vertical" else "b"), f"Coulomb friction, full nonlinear solve vs Lab ({env.replace('_', ' ')}, mu 0.3)",
                          max(worstA, worstFc), 1e-6,
                          note=(f"Newton on all 125 equations with continuation in mu vs the Lab's Anderson iteration; alpha_ddot {worstA:.1e}, forces {worstFc:.1e}"
                                + "".join(f"; at {r_['alpha_deg']} deg both find no sliding solution (Painleve jam, reference residual floor {r_['ref_min_residual']:.1e})" for r_ in rows if r_.get('lab') == 'jam')),
                          detail={"rows": rows}))
    # ---- D10 breakaway threshold with pin preload (base fixed, no gravity): limit equilibrium
    pre, mus = 0.002, 0.345
    over = {"env": "ground_horizontal", "table_mu": 0, "mu_pin": 0.3, "mu_slot": 0.3, "mu_pin_s": mus, "mu_slot_s": mus, "pin_preload_N": pre}
    p = lab_accel(over, 1.0, -1e-3)["p"]; ne = NE(p); a0 = p["alpha_stow_deg"] * DEG
    lab_F = js(f"""const base = {json.dumps(over)}; let lo = 1e-4, hi = 50;
       const stuck = (F) => {{ const p = D.params(Object.assign({{}}, base, {{spring_F: F}})); const S = D.makeModel(p); return D.accel(S, {a0}, 0, false, 1).stuck; }};
       for (let i = 0; i < 60; i++) {{ const m = Math.sqrt(lo * hi); if (stuck(m)) lo = m; else hi = m; }} return Math.sqrt(lo * hi);""")
    retract = p["spring_retract"]
    def add_at(F):
        x, r_, ok = ne.solve_coulomb(a0, 0.0, mus, mus, extB=-F * retract, sgn=-1.0, preload=pre, steps=8)
        return x[0]
    # alpha decreases on deployment: add < 0 means it moves; the threshold is add = 0
    ref_F = brentq(add_at, 1e-3, 50, xtol=1e-12, rtol=1e-12)
    res.append(record("D10", "Breakaway threshold with static friction and pin preload (limit equilibrium)", rel(lab_F, ref_F), 5e-3,
                      note=f"smallest spring that breaks away at the stowed angle, 2 mN preload per pin, static mu 0.345: Lab {lab_F*1e3:.2f} mN, reference {ref_F*1e3:.2f} mN",
                      detail={"lab_F": lab_F, "ref_F": ref_F}))

    # ---- D11 friction share phi = Q_friction / Q_spring along the stroke and the self-locking friction
    over = {"env": "ground_horizontal", "table_mu": 0}
    worst = 0.0; table = []
    for mu in [0.1, 0.3, 0.5]:
        o2 = dict(over, mu_pin=mu, mu_slot=mu, mu_pin_s=mu, mu_slot_s=mu)
        for adeg in [77.0, 60.0, 40.0, 20.0]:
            a = adeg * DEG; L = lab_accel(o2, a, -2e-5); pp = L["p"]
            phi_lab = abs(L["Qf"]) / abs(L["Qd"])
            x, r_, ok = ne.solve_coulomb(a, -2e-5, mu, mu, extB=-pp["spring_F"] * pp["spring_retract"], sgn=-1.0, steps=10)
            tq, fB, fD = ne.friction_from(x, mu, mu)
            phi_ref = virtual_work_Q(ne, a, tq, fB, fD) / abs(L["Qd"])
            worst = max(worst, abs(phi_lab - phi_ref)); table.append((mu, adeg, phi_lab, phi_ref))
    mu_lab = js(f"""const p = D.params({json.dumps(over)}); return D.muForPhi(p, 0.999);""")
    res.append(record("D11", "Friction share along the stroke and the self-locking friction", worst, 1e-6,
                      note="phi = friction / spring generalized force, Lab vs reference at mu 0.1, 0.3, 0.5 and four angles; " +
                           ", ".join(f"mu {m} at {d:.0f} deg: {pl:.4f}" for m, d, pl, pr in table if d == 77.0) + f"; Lab self-locking mu (phi 0.999) {mu_lab:.3f}",
                      detail={"table": table, "mu_lock_lab": mu_lab}))
    return res


if __name__ == "__main__":
    for r in run():
        print(("PASS" if r["pass"] else "FAIL"), r["id"], r["name"], f"{r['measured']:.3e} / {r['tolerance']:.0e}", "|", r["note"])
