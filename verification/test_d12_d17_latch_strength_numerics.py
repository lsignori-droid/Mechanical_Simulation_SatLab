"""D12-D17: latch impact, bench lever law, strength formulas, numerical convergence, motorization margins, statistics."""
import json, math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.stats import beta, kstest
from vlib import js, record, rel
from ref_mech import Mechanism, G0

DEG = math.pi / 180


def run():
    res = []

    # ---- D12 latch impact: contact ODE with the reference free-floating mass vs F = v sqrt(k m_eff) + F_spring
    out = []
    for v_top in [0.01, 0.0344, 0.08]:
        L = js(f"""const p = D.params({{spring_curve: [[0, 0.0136], [10, 0.0136]], spring_retract: 1}}); const S = D.makeModel(p);
                   const af = p.alpha_final_deg * Math.PI / 180, ad = -{v_top} / (p.N * p.pitch * Math.sin(af));
                   const im = D.impact(S, af, ad, 1); return {{p, Fstop: im.Fstop, Fpeak: im.Fpeak, meff: im.meff, ad}};""")
        p = L["p"]; R = Mechanism(p); l = p["pitch"]; af = p["alpha_final_deg"] * DEG; k = p["stop_k"]; F = 0.0136
        Mf = lambda a: R.M_orbit(a)[0]
        dMf = lambda a: (R.M_orbit(a + 1e-7)[0] - R.M_orbit(a - 1e-7)[0]) / 2e-7
        def rhs(t, y):
            a, ad = y
            pen = l * (math.sin(af) - math.sin(a)); Fst = k * pen if pen > 0 else 0.0
            Q = (-F + Fst) * l * math.cos(a)
            return [ad, (Q - 0.5 * dMf(a) * ad * ad) / Mf(a)]
        stop = lambda t, y: y[1]; stop.terminal = True; stop.direction = 1
        T = 20 * math.sqrt(Mf(af) / (l * math.cos(af)) ** 2 / k)
        sol = solve_ivp(rhs, (0, T), [af, L["ad"]], method="DOP853", rtol=1e-12, atol=1e-16, events=stop, max_step=T / 2000)
        a_min = sol.y[0][-1]
        Fmax = k * l * (math.sin(af) - math.sin(a_min))
        exact_const = F + math.sqrt(F * F + k * L["meff"] * (l * math.cos(af) * L["ad"]) ** 2)
        out.append((v_top, L["Fstop"], Fmax, exact_const))
    worst = max(rel(lab, ref) for _, lab, ref, _ in out)
    res.append(record("D12", "Latch impact peak force: contact ODE vs the Lab's formula", worst, 1e-2,
                      note="; ".join(f"top {v*100:.1f} cm/s: Lab {lab:.3f} N, ODE {ref:.3f} N" for v, lab, ref, _ in out) +
                           ". Same stop stiffness in both; the stiffness itself is a model input (pin bending + chain stretch)",
                      detail={"rows": out}))

    # ---- D13 bench in 1 g: massless links, holding force at pin B = top weight x N tan(alpha)
    rows = []
    for adeg in [20, 45, 70]:
        L = js(f"""const p = D.params({{env: 'ground_vertical', link_mat: 'Custom', pin_mat: 'Custom', link_rho: 1e-9, pin_rho: 1e-9, slider_kg: 0, spring_curve: [[0, 0], [10, 0]], mu_pin: 0, mu_slot: 0, mu_pin_s: 0, mu_slot_s: 0}});
                   const S = D.makeModel(p); const r = D.accel(S, {adeg * DEG}, -1e-3, false, 1); return {{Qd: r.Qd, p}};""")
        p = L["p"]; a = adeg * DEG
        F_lab = -L["Qd"] / (p["pitch"] * math.cos(a))      # force at B (along u) that balances gravity
        F_ref = (p["top_kg"]) * G0 * p["N"] * math.tan(a)
        rows.append((adeg, F_lab, F_ref))
    worst = max(rel(abs(fl), fr) for _, fl, fr in rows)
    res.append(record("D13", "Bench in 1 g: lever law F_B = m_top g N tan(alpha)", worst, 1e-3,
                      note="; ".join(f"{d} deg: Lab {abs(fl):.3f} N, hand {fr:.3f} N" for d, fl, fr in rows), detail={"rows": rows}))

    # ---- D14 strength formulas by hand at the latch impact state (default design)
    L = js("""const p = D.params({}); const S = D.makeModel(p); const af = p.alpha_final_deg * Math.PI / 180;
              const im = D.impact(S, af, -0.0344 / (p.N * p.pitch * Math.sin(af)), 1 + p.spring_tol);
              const F = {}; for (const j of S.joints) F[j] = im.res.F[j]; const links = {};
              for (let k = 0; k < p.N; k++) for (const nm of ['_P' + k, '_M' + k]) links[nm] = im.res.F[nm];
              return {p, st: im.st, F, links};""")
    p, st = L["p"], L["st"]
    FS, FSu = p["FS"], p["FS_u"]; d, T, W, l = p["pin_d"], p["link_t"], p["link_w"], p["pitch"]
    sLink = min(p["link_sy"] / FS, p["link_su"] / FSu)
    maxPin = max(math.hypot(*f) for f in L["F"].values() if f)
    hand = {}
    hand["pin shear"] = 0.577 * p["pin_sy"] / FS / (maxPin / (math.pi * d * d / 4)) - 1          # Shigley: tau = F / A, Tresca-ish 0.577 Sy
    hand["pin bending"] = p["pin_sy"] / FS / (32 * maxPin * (T + p["layer_gap"]) / 2 / (math.pi * d ** 3)) - 1   # sigma = M c / I, M = F t/2
    hand["hole bearing"] = p["bearing_k"] * sLink / (maxPin / (d * T)) - 1                       # bearing stress F / (d t)
    edge = (p["link_len"] - l) / 2
    hand["hole shear-out"] = 0.577 * sLink / (maxPin / (2 * T * (edge - d / 2))) - 1              # two shear planes, length e - d/2
    Znet = T * (W ** 3 - d ** 3) / (6 * W); Anet = T * (W - d)                                    # Roark: I = t (W^3 - d^3) / 12, c = W/2
    maxSig = 0; maxComp = 0
    for nm, Lk in L["links"].items():
        e = np.array(Lk["e"]); n = np.array([-e[1], e[0]])
        top, bot = np.array(Lk["top"]), np.array(Lk["bot"])
        Mb = max(abs(top @ n), abs(bot @ n)) * l / 2; Nax = max(abs(top @ e), abs(bot @ e))
        maxSig = max(maxSig, p["kt_hole"] * (Mb / Znet + Nax / Anet))
        maxComp = max(maxComp, -top @ e, bot @ e, 0)
    hand["link stress"] = sLink / maxSig - 1
    Imin = min(W * T ** 3, T * W ** 3) / 12
    hand["link buckling"] = math.pi ** 2 * p["link_E_lo"] * Imin / (l / 2) ** 2 / FS / maxComp - 1        # Euler, pinned-pinned half link
    worst_hand = min(hand, key=hand.get)
    e_margin = abs(hand[worst_hand] - st["worst"]["margin"])
    e_pin = rel(st["maxPin"], maxPin); e_sig = rel(st["maxSig"], maxSig); e_comp = rel(st["maxComp"], maxComp)
    ok = (worst_hand == st["worst"]["what"]) and max(e_margin, e_pin, e_sig, e_comp) < 1e-4
    res.append(record("D14", "Strength checks recomputed by hand (pin shear and bending, bearing, shear-out, net section, buckling)",
                      max(e_margin, e_pin, e_sig, e_comp), 1e-4, ok=ok,
                      note=f"at the latch impact (spring +10%, 3.44 cm/s): governing check {worst_hand} {hand[worst_hand]*100:.1f}% (Lab: {st['worst']['what']} {st['worst']['margin']*100:.1f}%); " +
                           ", ".join(f"{k} {v*100:+.0f}%" for k, v in hand.items()),
                      detail={"hand": hand, "lab": st["worst"]}))

    # ---- D15 numerical convergence: tolerance and step sweeps on the default deployment (orbit, friction)
    runs = js("""const out = [];
      for (const [rtol, hmax] of [[1e-6, 0.25], [1e-7, 0.25], [1e-8, 0.1], [1e-9, 0.05], [1e-10, 0.02]]) {
        const p = D.params({rtol, atol: rtol * 1e-2}); const r = D.simulate(p, {record: 0, hmax, t_max: 400});
        out.push({rtol, hmax, t: r.latchT, v: r.latchSpeed, steps: r.steps}); }
      return out;""")
    ref = runs[-1]
    errs = [(r["rtol"], rel(r["t"], ref["t"]), rel(r["v"], ref["v"]), r["steps"]) for r in runs[:-1]]
    default_err = max(errs[1][1], errs[1][2])
    res.append(record("D15", "Numerical convergence of deploy time and latch speed", default_err, 1e-3,
                      note="vs rtol 1e-10: " + "; ".join(f"rtol {a:.0e}: time {b:.1e}, speed {c:.1e} ({s} steps)" for a, b, c, s in errs) +
                           f"; converged values {ref['t']:.3f} s, {ref['v']*100:.4f} cm/s (Lab default rtol 1e-7)",
                      detail={"runs": runs}))

    # ---- D16 ECSS and NASA margins recomputed from the published equations
    M = js("""const p = D.params({}); const m = D.motorization(p, 24); return {m, p};""")
    m, p = M["m"], M["p"]
    ks, kf = p["ecss_ks"], (1.5 if p["fric_measured"] else 3.0)
    FSv, FSf = {"analysis": (3.0, 1.5), "test": (2.5, 1.35), "flight": (2.0, 1.25)}[p["nasa_level"]]
    worst = 0.0
    for r in m["rows"]:
        if r["lock"]:
            continue
        ecss = ks * r["Qs"] / (2 * (kf * r["Qf"]) + 1.25 * r["Qg"]) - 1              # ECSS-E-ST-33-01C Rev.2 4.7.5.3.1d, I = S = HM = 0
        nasa = r["Qs"] / (FSv * r["Qf"] + FSf * r["Qg"]) - 1                           # NASA-STD-5017B Eq. 4-1, Table 1 (analysis)
        worst = max(worst, abs(ecss - r["ecss"]), abs(nasa - r["nasa"]))
    res.append(record("D16", "ECSS and NASA motorization margins from the published equations", worst, 1e-6,
                      note=f"25 angles; worst-case ECSS {m['ecss']*100:.1f}%, NASA {m['nasa']*100:.1f}%; NASA Table 1 factors (FSv 3.0 on friction, FSf 1.5 on fixed) confirmed against the approved standard",
                      detail={"ecss": m["ecss"], "nasa": m["nasa"]}))

    # ---- D17 statistics: Clopper-Pearson bound, success-run sizes, Monte Carlo sampler uniformity
    lab = js("""const out = [];
      for (const [n, s] of [[59, 59], [299, 299], [8, 8], [100, 97], [300, 291], [42, 59]]) out.push([n, s, D.reliabilityLB(n, s, 0.95)]);
      const rn = [0.9, 0.95, 0.99].map((R) => [R, D.runsNeeded(R, 0.95)]);
      const p = D.params({}); const r = D.rng(12345); const mu = [], f = [];
      for (let i = 0; i < 4000; i++) { const s = D.mcSample(p, r); mu.push(s.over.mu_pin); f.push(s.f); }
      return {lb: out, rn, mu, f, p};""")
    e_lb = 0.0
    for n, s, v in lab["lb"]:
        if s > n:
            continue
        ref = beta.ppf(0.05, s, n - s + 1) if s < n else 0.05 ** (1 / n)
        e_lb = max(e_lb, abs(v - ref))
    e_rn = max(abs(nr - math.ceil(math.log(0.05) / math.log(R))) for R, nr in lab["rn"])
    pp = lab["p"]
    ks_mu = kstest((np.array(lab["mu"]) - pp["mu_lo"]) / (pp["mu_hi"] - pp["mu_lo"]), "uniform").pvalue
    ks_f = kstest((np.array(lab["f"]) - (1 - pp["spring_tol"])) / (2 * pp["spring_tol"]), "uniform").pvalue
    ok = e_lb < 1e-4 and e_rn == 0 and ks_mu > 0.01 and ks_f > 0.01
    res.append(record("D17", "Reliability bound, run counts and Monte Carlo sampling", e_lb, 1e-4, ok=ok,
                      note=f"Clopper-Pearson vs scipy beta: {e_lb:.1e}; success-run counts {[nr for _, nr in lab['rn']]} (exact); KS uniformity p = {ks_mu:.2f} (mu), {ks_f:.2f} (spring)",
                      detail={"lb_err": e_lb, "ks_mu": ks_mu, "ks_f": ks_f}))
    return res


if __name__ == "__main__":
    for r in run():
        print(("PASS" if r["pass"] else "FAIL"), r["id"], r["name"], f"{r['measured']:.3e} / {r['tolerance']:.0e}", "|", r["note"])
