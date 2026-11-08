// Export the prototype linkage for an external multibody code (MotionSolve, Adams, Simscape Multibody, Chrono):
//   node deploy_lab/tools/export_mbd.js [params.json] > linkage_mbd.json
// Bodies with mass, CM and inertia at the stowed angle (frame P: u across A->B, v along the boom, w layer normal),
// revolute joints with positions and which bodies they connect, the slider and slot at B and D, the spring,
// friction coefficients and the expected results of this engine for the same inputs (for comparison).
const path = require("path"), fs = require("fs");
const D = require(path.join(__dirname, "..", "src", "engine.js"));
const over = process.argv[2] ? JSON.parse(fs.readFileSync(process.argv[2], "utf8")) : {};
const p = D.params(over), S = D.makeModel(p), a = p.alpha_stow_deg * Math.PI / 180, o = {};
const bodies = S.bodies.map((b) => { D.kin(b, a, p, o); return { name: b.name, mass_kg: b.m, cm_P_m: [o.u, o.v, b.w || 0], Izz_kgm2: b.I || b.Izz || null }; });
const joints = S.joints.map((j) => ({ name: j, pos_P_m: D.jointPos(j, a, p) }));
const bench = D.simulate(D.params(Object.assign({}, over, { env: "ground_horizontal" })), { quick: true });
const benchFree = D.simulate(D.params(Object.assign({}, over, { env: "ground_horizontal", mu_pin: 0, mu_slot: 0, mu_pin_s: 0, mu_slot_s: 0 })), { quick: true });
console.log(JSON.stringify({
  note: "Prototype linkage for cross-checking in a multibody code. Units SI. Frame P: u across (pin A to pin B), v along the boom, w out of the link plane. Pin A fixed at the origin; pin B slides along u; the top section pivots on C and slides on D.",
  angles_deg: { stowed: p.alpha_stow_deg, latched: p.alpha_final_deg },
  geometry: { N: p.N, pitch_m: p.pitch, link: [p.link_len, p.link_w, p.link_t], hole_d_m: p.hole_d, pin_d_m: p.pin_d, pin_len_m: p.pin_len, layer_gap_m: p.layer_gap },
  bodies, joints,
  spring: { model: p.spring_curve ? "measured curve" : "constant force with ramp", rated_N: p.spring_F, delivered_factor: p.spring_retract, drum_D_m: p.spring_D, drum_offset_m: p.drum_off, curve: p.spring_curve },
  friction: { pin_mu_sliding: p.mu_pin, pin_mu_static: p.mu_pin_s, slot_mu_sliding: p.mu_slot, slot_mu_static: p.mu_slot_s, law: "torque = mu * r_pin * |radial load| at every pin (internal pins counted twice: relative rotation 2 alpha_dot); slot force = mu * |normal force|" },
  expected_results_this_engine: {
    bench_frictionless: { latch_time_s: benchFree.latchT, latch_speed_m_s: benchFree.latchSpeed },
    bench_with_friction: { latch_time_s: bench.latchT, latch_speed_m_s: bench.latchSpeed },
  },
}, null, 1));
