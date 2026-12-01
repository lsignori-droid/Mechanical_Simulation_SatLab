// Writes golden_states.json: accelerations and pin forces at fixed states, the shared reference for the JS
// engine (check_engine.js regression) and the independent Python twin (test_golden.py).
const D = require(require('path').join(__dirname, '..', 'src', 'engine.js'));
// These checks were built on the Assembly 1 prototype (steel pins in printed holes, no caps); run them on it.
const P = (o) => {
  const base = Object.assign({}, D.PRESETS["Assembly 1 (7 Nov 2026)"]);
  if (o && ["mu_pin", "mu_pin_s", "mu_slot", "mu_slot_s", "mu_lo", "mu_hi"].some((k) => k in o)) delete base.joint;   // explicit friction wins
  return D.params(Object.assign(base, o || {}));
};
const cases = [
  { env: 'ground_vertical', top_kg: 0.6, spring_F: 40, mu_pin: 0.3, mu_slot: 0.3 },
  { env: 'ground_horizontal', top_kg: 0, spring_F: 2, mu_pin: 0.3, mu_slot: 0.25 },
  { env: 'offload', top_kg: 0.6, counterweight_kg: 0.5, spring_F: 10, mu_pin: 0.2, mu_slot: 0.2 },
  { env: 'ground_horizontal', top_kg: 0.3, spring_F: 1, mu_pin: 0.0, mu_slot: 0.0, link_mat: 'Aluminium 6061-T6', end_shape: 'round', N: 12, pitch: 0.096, link_len: 0.102, link_w: 0.006, link_t: 0.0015, hole_d: 0.002, pin_d: 0.002 },
];
const out = [];
for (const c of cases) {
  const p = P(Object.assign({ spring_tol: 0, spring_retract: 1, top_off: [0, 0.01, 0] }, c));
  for (const [adeg, ad] of [[70, -0.4], [40, -1.2], [15, -2.5]]) {
    const S = D.makeModel(p);
    const a = adeg * Math.PI / 180;
    const r = D.accel(S, a, ad, false, 1, 10);
    const F = {}; for (const j of S.joints) if (r.res.F[j]) F[j] = r.res.F[j];
    out.push({ case: c, p: { N: p.N, pitch: p.pitch, link_len: p.link_len, link_w: p.link_w, link_t: p.link_t, hole_d: p.hole_d, end_shape: p.end_shape, link_rho: p.link_rho, pin_d: p.pin_d, pin_len: p.pin_len, pin_rho: p.pin_rho, washer_kg: p.washer_kg, env: p.env, top_kg: p.top_kg, top_off: [0, 0.01], slider_kg: p.slider_kg, counterweight_kg: p.counterweight_kg, table_mu: 0, spring_F: p.spring_F, spring_tol: 0, spring_retract: 1, spring_D: p.spring_D, drum_off: p.drum_off, mu_pin: p.mu_pin, mu_slot: p.mu_slot, damper_c: 0, alpha_final_deg: p.alpha_final_deg, stop_k: p.stop_k, stop_e: p.stop_e, latch: true }, adeg, ad, add: r.add, F, NB: r.res.NB, ND: r.res.ND, resid: r.res.resid });
  }
}
require('fs').writeFileSync(require('path').join(__dirname, 'golden_states.json'), JSON.stringify(out));
console.log('wrote', out.length);
