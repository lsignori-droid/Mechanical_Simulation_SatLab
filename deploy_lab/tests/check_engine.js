// Quick engine checks: node deploy_lab/tests/check_engine.js  (exit code 1 on failure)
const path = require("path");
const D = require(path.join(__dirname, "..", "src", "engine.js"));
// These checks were built on the Assembly 1 prototype (steel pins in printed holes, no caps); run them on it.
const P = (o) => {
  const base = Object.assign({}, D.PRESETS["Assembly 1 (7 Nov 2026)"]);
  if (o && ["mu_pin", "mu_pin_s", "mu_slot", "mu_slot_s", "mu_lo", "mu_hi"].some((k) => k in o)) delete base.joint;   // explicit friction wins
  return D.params(Object.assign(base, o || {}));
};
let fail = 0;
const check = (name, ok, info) => { console.log((ok ? "PASS " : "FAIL ") + name + (info ? "  (" + info + ")" : "")); if (!ok) fail++; };

// 1. link mass properties match Assembly 1.step (unit density)
const pl = D.linkPlate(P({ link_rho: 1, link_mat: "Custom" }));
check("link volume vs CAD", Math.abs(pl.m * 1e9 / 4393.971 - 1) < 1e-4, (pl.m * 1e9).toFixed(3) + " mm3");
check("link inertia vs CAD", Math.abs(pl.Iww * 1e15 / 2969288.6 - 1) < 1e-4, (pl.Iww * 1e15).toFixed(1) + " mm5");

// 2. bench run: force balance closes exactly, energy balance holds
const g = D.simulate(P({ env: "ground_horizontal" }), { hmax: 0.25, record: 0 });
check("bench run deploys", g.deployed, "latch " + (g.latchT || 0).toFixed(2) + " s");
check("bench slider force balance", g.maxResid < 1e-9, g.maxResid.toExponential(2));
const H = g.H, i = H.t.length - 2, err = Math.abs(H.Wsp[i] - H.KE[i] - H.Wfr[i] - H.PE[i]) / H.Wsp[i];
check("bench energy balance", err < 0.01, (err * 100).toFixed(3) + "%");

// 3. orbit run at the recommended spring
const o = D.simulate(P({ spring_F: 0.0136 }), { quick: true });
check("orbit 13.6 mN deploys within 300 s (nominal friction)", o.deployed && o.latchT < 300, (o.latchT || 0).toFixed(1) + " s, " + ((o.latchSpeed || 0) * 100).toFixed(2) + " cm/s");

// 4. step-size independence of the latch speed
const a = D.simulate(P({}), { quick: true, hmax: 0.25 }), b = D.simulate(P({}), { quick: true, hmax: 3 });
const dv = Math.abs(a.latchSpeed / b.latchSpeed - 1);
check("latch speed vs step size", dv < 1e-3, (dv * 100).toFixed(4) + "%");

// 5. golden states: regression against the stored reference (also checked by the Python twin in test_golden.py)
const gold = require(path.join(__dirname, "golden_states.json"));
let worstG = 0;
for (const r of gold) {
  const p = P(Object.assign({ spring_tol: 0, spring_retract: 1, top_off: [0, 0.01, 0] }, r.case));
  const res = D.accel(D.makeModel(p), r.adeg * Math.PI / 180, r.ad, false, 1);
  worstG = Math.max(worstG, Math.abs(res.add - r.add) / Math.max(Math.abs(r.add), 1e-9));
}
check("golden states reproduce", worstG < 1e-7, "worst relative " + worstG.toExponential(1));

// 6. observed order of the Dormand-Prince stepper (frictionless bench, fixed steps): expect about 5
const pf = P({ env: "ground_horizontal", spring_F: 2, top_kg: 0, mu_pin: 0, mu_slot: 0, mu_pin_s: 0, mu_slot_s: 0 });
const aAt = (h) => {           // alpha at t = 1.6 s (before the latch)
  const r = D.simulate(pf, { fixedH: h, record: 0, t_max: 1.7 });
  let i = 0, b = 1e9; r.H.t.forEach((t, k) => { if (Math.abs(t - 1.6) < b) { b = Math.abs(t - 1.6); i = k; } });
  return r.H.a[i];
};
const ref = aAt(0.00625), e1 = Math.abs(aAt(0.1) - ref), e2 = Math.abs(aAt(0.05) - ref);
const order = Math.log(e1 / e2) / Math.log(2);
check("integrator observed order about 5", order > 4.3 && order < 6, "order " + order.toFixed(2));

// 7. motorization: ECSS Rev.2 and NASA-STD-5017B at nominal friction (orbit, prototype)
const mot = D.motorization(P({}), 24, { nominal: true });
check("motorization computed (ECSS < NASA, both finite)", isFinite(mot.ecss) && isFinite(mot.nasa) && mot.ecss < mot.nasa, "ECSS " + (mot.ecss * 100).toFixed(0) + "%, NASA " + (mot.nasa * 100).toFixed(0) + "%");

// 8. reliability bound: 299 failure-free runs demonstrate 99% at 95% confidence
check("success-run reliability bound", Math.abs(D.reliabilityLB(299, 299) - 0.99) < 1e-3 && D.runsNeeded(0.99) === 299, D.reliabilityLB(299, 299).toFixed(4));
// 9. materials and joint presets are selectable and flow through
const pa = D.params({ link_mat: "Aluminium 6061-T6", pin_mat: "Hardened steel dowel", joint: "PTFE bushing" });
check("metal link, pin and joint presets apply", pa.link_sy === 276e6 && pa.link_metal && pa.FS_u === 1.4 && pa.pin_sy === 1100e6 && pa.mu_pin === 0.10 && pa.mu_hi === 0.20,
  "6061 " + pa.link_sy / 1e6 + " MPa, FS_u " + pa.FS_u + ", pin " + pa.pin_sy / 1e6 + " MPa, mu " + pa.mu_pin + " (" + pa.mu_lo + "-" + pa.mu_hi + ")");
const pc = D.params({ mu_pin: 0.07 });
check("explicit friction overrides the joint preset", pc.joint === "Custom" && pc.mu_pin === 0.07 && D.finalize(Object.assign({}, pc, { mu_pin: 0.4 })).mu_pin === 0.4, "joint " + pc.joint);
// 10. breakaway: spring-independent resistance (pin clamp preload) stops a weak spring, a strong one starts
const sim0 = (o) => D.simulate(P(o), { hmax: 0.5, record: 0, t_max: 5 });
const weak = sim0({ pin_preload_N: 0.002, spring_F: 0.1 }), strong = sim0({ pin_preload_N: 0.002, spring_F: 1.0 });
check("weak spring does not break away against pin preload", weak.outcome === "never_started" && strong.stopDeg < 77.7, "0.1 N: " + weak.outcome + ", 1 N: moved to " + strong.stopDeg.toFixed(2) + " deg");
process.exit(fail ? 1 : 0);
