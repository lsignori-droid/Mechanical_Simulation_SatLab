/* Pantograph Deployment Lab: physics engine.
 * One coordinate (alpha, the link angle from the extension axis) drives the whole linkage.
 * Motion: Lagrange's equation with the exact generalized mass of every link, pin, slider and top section.
 *   Ground modes: base fixed.  Orbit: free-floating with zero total momentum (exact 3D reduction:
 *   M_eff = M_rel - h' I_lock^-1 h, bus angular velocity = -I_lock^-1 h alpha_dot).
 * Pin forces: stage-by-stage Newton-Euler sweep from the top down; they set the pin friction torques
 *   (mu r |R|) and slot friction (mu |N|), which feed back into the motion (iterated each step).
 * Frame P: u across (pin A -> pin B), v along the extension, w normal (layer stacking). Pin A at origin.
 * SI units throughout. Works in the browser, in a Web Worker and in Node (module.exports).
 */
(function (root) {
  "use strict";
  const G0 = 9.80665;
  const MATERIALS = {
    // Printed polymers: strength in the weakest raster direction (yield = ultimate, brittle) and a modulus band.
    // PLA: 31.5-38.2 MPa UTS and 1.2-2.5 GPa flexural modulus measured on 100% infill prints (AIMS Mater. Sci. 2025);
    // the band is widened to 3.5 GPa (datasheet) so the stiff end stays conservative for impact.
    "PLA (3D printed)": { rho: 1240, E: 2.5e9, E_lo: 1.2e9, E_hi: 3.5e9, sy: 31.5e6, su: 31.5e6, bearing_k: 1.0 },
    "PETG (3D printed)": { rho: 1270, E: 1.9e9, E_lo: 1.2e9, E_hi: 2.2e9, sy: 30e6, su: 30e6, bearing_k: 1.0 },
    "Acrylic (laser cut)": { rho: 1180, E: 3.0e9, E_lo: 2.8e9, E_hi: 3.3e9, sy: 60e6, su: 65e6, bearing_k: 1.0 },
    "Carbon fibre plate": { rho: 1550, E: 70e9, sy: 600e6, su: 600e6, bearing_k: 1.2 },
    // Metals: handbook minimums (MMPDS / ASM). metal: true selects the metallic factor on ultimate.
    "Aluminium 6061-T6": { rho: 2700, E: 68.9e9, sy: 276e6, su: 310e6, bearing_k: 1.5, metal: true },
    "Aluminium 5052-H32 (sheet)": { rho: 2680, E: 70.3e9, sy: 193e6, su: 228e6, bearing_k: 1.5, metal: true },
    "Aluminium 7075-T6": { rho: 2810, E: 71.7e9, sy: 503e6, su: 572e6, bearing_k: 1.5, metal: true },
    "Stainless 304 (annealed)": { rho: 8000, E: 193e9, sy: 215e6, su: 505e6, bearing_k: 1.5, metal: true },
    "Mild steel 1018": { rho: 7870, E: 205e9, sy: 370e6, su: 440e6, bearing_k: 1.5, metal: true },
    "Brass C360": { rho: 8500, E: 97e9, sy: 124e6, su: 338e6, bearing_k: 1.5, metal: true },
    "Titanium Ti-6Al-4V": { rho: 4430, E: 113.8e9, sy: 880e6, su: 950e6, bearing_k: 1.5, metal: true },
  };
  const PIN_MATERIALS = {
    "Stainless 304": { rho: 8000, sy: 215e6, E: 193e9 },
    "Stainless 316": { rho: 8000, sy: 205e6, E: 193e9 },
    "Stainless 416/420 dowel (hardened)": { rho: 7750, sy: 1000e6, E: 200e9 },
    "Hardened steel dowel": { rho: 7850, sy: 1100e6, E: 205e9 },
    "Mild steel 1018": { rho: 7870, sy: 370e6, E: 205e9 },
    "Titanium Ti-6Al-4V": { rho: 4430, sy: 880e6, E: 113.8e9 },
    "Brass": { rho: 8500, sy: 200e6, E: 100e9 },
    "Aluminium 7075-T6": { rho: 2810, sy: 503e6, E: 71.7e9 },
    // polymers (room temperature, typical data-sheet values; PTFE creeps under sustained load)
    "PTFE": { rho: 2200, sy: 10e6, E: 0.5e9 },
    "Acetal (Delrin)": { rho: 1410, sy: 65e6, E: 2.9e9 },
    "PEEK": { rho: 1310, sy: 95e6, E: 3.6e9 },
    "PLA (3D printed)": { rho: 1240, sy: 31.5e6, E: 2.5e9 },
  };
  // caps: the sleeves pressed into the link holes that hold the pins (team design, Nov 2026)
  const CAP_MATERIALS = {
    "PLA (3D printed)": { rho: 1240, sy: 31.5e6, E: 2.5e9 },
    "PETG (3D printed)": { rho: 1270, sy: 40e6, E: 2.0e9 },
    "PTFE": { rho: 2200, sy: 10e6, E: 0.5e9 },
    "Acetal (Delrin)": { rho: 1410, sy: 65e6, E: 2.9e9 },
    "PEEK": { rho: 1310, sy: 95e6, E: 3.6e9 },
    "Aluminium 6061-T6": { rho: 2700, sy: 276e6, E: 68.9e9 },
    "Brass": { rho: 8500, sy: 200e6, E: 100e9 },
    "Stainless 304": { rho: 8000, sy: 215e6, E: 193e9 },
  };

  // Joint type sets the friction coefficient and its band (typical handbook ranges; replace with the pin-pull test).
  // mu = sliding nominal, lo/hi = band for sizing and Monte Carlo, s = static / sliding ratio.
  const JOINTS = {
    "PTFE pin in cap, dry": { mu: 0.10, lo: 0.04, hi: 0.20, s: 1.10 },
    "Steel pin in printed hole, dry": { mu: 0.30, lo: 0.20, hi: 0.50, s: 1.15 },
    "Metal pin in metal hole, dry": { mu: 0.50, lo: 0.35, hi: 0.80, s: 1.30 },
    "Metal pin in metal hole, greased": { mu: 0.12, lo: 0.06, hi: 0.20, s: 1.20 },
    "PTFE bushing": { mu: 0.10, lo: 0.04, hi: 0.20, s: 1.10 },
    "Oil-impregnated bronze bushing": { mu: 0.12, lo: 0.08, hi: 0.20, s: 1.20 },
    "MoS2 dry film on metal": { mu: 0.08, lo: 0.03, hi: 0.15, s: 1.20 },
    "Miniature ball bearing": { mu: 0.006, lo: 0.002, hi: 0.02, s: 1.30 },
  };

  /* Solar cells embedded on the outward face of every link (team request, Nov 2026). eta = efficiency in space
   * sunlight (AM0, 1361 W/m^2) at 25 C, tc = power change per kelvin. Shard sizes vary, so the layout below
   * works from the fraction of free link face covered by working pieces. */
  const SOLAR_CELLS = {
    "Silicon scrap shards": { eta: 0.155, tc: -0.0045, note: "Broken mono/poly offcuts sold by weight, 0.5-0.6 V per piece whatever its size; about 17% at AM1.5, about 15.5% in space; test each piece" },
    "Spectrolab TASC (triple junction)": { eta: 0.26, tc: -0.0022, note: "Triangular offcut cells, 2.277 cm2, 190 um, 0.234 g, 27% at AM1.5 (2.19 V, 28 mA)" },
    "ANYSOLAR SolarBIT KXOB25-05X3F": { eta: 0.155, tc: -0.0045, note: "23 x 8 x 1.8 mm, 30.7 mW at 1000 W/m2" },
  };
  const S_SUN = 1361;

  /* Shard layout on one link face, in link coordinates (x along the link from its centre, y across), metres.
   * Free bands lie between the hole keep-outs; each band is cut into irregular pieces (deterministic) and pieces
   * are dropped until the covered share matches solar_fill. Returns polygons and their exact total area. */
  function shardLayout(p, seed) {
    const L = p.link_len, W = p.link_w, l = p.pitch, k = p.solar_keep, edge = 0.0005, gap = 0.0004;
    const cuts = [[-L / 2 + edge, -l / 2 - k / 2], [-l / 2 + k / 2, -k / 2], [k / 2, l / 2 - k / 2], [l / 2 + k / 2, L / 2 - edge]].filter((b) => b[1] - b[0] > 0.003);
    const r = rng(seed || 7), y0 = -W / 2 + edge, y1 = W / 2 - edge;
    const pieces = [];
    for (const [a, b] of cuts) {
      let x = a; const xs = [a];
      while (x < b - 0.003) { x += 0.004 + 0.005 * r(); xs.push(Math.min(x, b)); }
      if (xs[xs.length - 1] < b) xs.push(b);
      // each cut is a bent line (bottom, kink, top) shared by the pieces on both sides; the band ends are straight
      const cl = xs.map((v, i) => {
        if (i === 0 || i === xs.length - 1) return { b: v, t: v, m: v, ym: (y0 + y1) / 2 };
        const b = v - 0.0012 + 0.0024 * r(), t = v - 0.0012 + 0.0024 * r();
        return { b, t, m: (b + t) / 2 - 0.0004 + 0.0008 * r(), ym: y0 + (y1 - y0) * (0.35 + 0.3 * r()) };
      });
      for (let i = 0; i + 1 < cl.length; i++) {
        const c0 = cl[i], c1 = cl[i + 1], g = gap / 2;
        const xb0 = c0.b + g, xt0 = c0.t + g, xb1 = c1.b - g, xt1 = c1.t - g;
        const poly = [[xb0, y0 + gap], [xb1, y0 + gap], [c1.m - g, c1.ym], [xt1, y1 - gap], [xt0, y1 - gap], [c0.m + g, c0.ym]];
        let A = 0; for (let j = 0; j < poly.length; j++) { const P = poly[j], Q = poly[(j + 1) % poly.length]; A += P[0] * Q[1] - Q[0] * P[1]; }
        if (xb1 > xb0 && xt1 > xt0) pieces.push({ poly, area: Math.abs(A) / 2 });
      }
    }
    const free = cuts.reduce((s, b) => s + (b[1] - b[0]) * (y1 - y0), 0);
    const order = pieces.map((q, i) => [r(), i]).sort((u, v) => u[0] - v[0]).map((u) => u[1]);
    const keep = new Set(); let A = 0;
    for (const i of order) { if (A >= p.solar_fill * free) break; keep.add(i); A += pieces[i].area; }
    const shards = pieces.filter((_, i) => keep.has(i));
    return { shards, area: shards.reduce((s, q) => s + q.area, 0), free };
  }
  /* Quick orbit estimate with an ideal attitude: boom to zenith, the link faces (normal along body x) yawed by
   * yawDeg from the flight direction. Sun at beta from the orbit plane; cylindrical Earth shadow. No shading by
   * the body or the top section (ggsim's solar model adds that and the simulated attitude). Both layers' outward
   * faces carry cells, so one side or the other faces the Sun. */
  function solarEstimate(p, betaDeg, yawDeg) {
    const N = p.N, lay = shardLayout(p, 11), Aside = N * lay.area;            // one layer = N links, one outward face each
    const Pd = S_SUN * p.solar_eta * (1 + p.solar_tc * (p.solar_T - 25));       // W per m^2 of cell at normal sun
    const b = (betaDeg === undefined ? p.solar_beta_deg : betaDeg) * Math.PI / 180, y = (yawDeg === undefined ? p.solar_yaw_deg : yawDeg) * Math.PI / 180;
    const R = 6378.137e3 + p.solar_alt_km * 1e3, RE = 6371e3, sv = [Math.cos(b), 0, Math.sin(b)];
    let sum = 0, peak = 0, lit = 0; const n = 720, trace = [];
    for (let i = 0; i < n; i++) {
      const u = 2 * Math.PI * i / n, rh = [Math.cos(u), Math.sin(u), 0], th = [-Math.sin(u), Math.cos(u), 0];
      const d = rh[0] * sv[0] + rh[1] * sv[1], dark = d < 0 && R * Math.sqrt(Math.max(0, 1 - d * d)) < RE;
      const xB = [Math.cos(y) * th[0], Math.cos(y) * th[1], Math.sin(y)];
      const c = xB[0] * sv[0] + xB[1] * sv[1] + xB[2] * sv[2];
      const P = dark ? 0 : Aside * Pd * Math.abs(c);
      sum += P; peak = Math.max(peak, P); if (!dark) lit++; trace.push(P);
    }
    return { avg: sum / n, peak, eclipse: 1 - lit / n, Aside, Atotal: 2 * Aside, perLinkArea: lay.area, Pnormal: Aside * Pd, Pd, trace };
  }

  // Named configurations. "Assembly 1" is the 7 Nov 2026 prototype the CAD checks, golden states and the
  // verification suite were built on (steel pins straight in 3 mm printed holes, no caps, no layer gap).
  const PRESETS = {
    // The two earlier designs keep their own geometry so the tests that use them stay fixed.
    "Assembly 1 (7 Nov 2026)": { N: 10, pitch: 0.0773, link_len: 0.090, link_w: 0.010, link_t: 0.005, hole_d: 0.003, layer_gap: 0.007, link_mat: "PLA (3D printed)", pin_d: 0.0035, pin_mat: "PTFE", cap_on: true, joint: "PTFE pin in cap, dry", alpha_stow_deg: 77.73, N: 20, cap_on: false, hole_d: 0.003, pin_d: 0.003, pin_len: 0.012, pin_mat: "Stainless 304", layer_gap: 0.0,
      joint: "Steel pin in printed hole, dry" },
    "PTFE pins in caps (18 Nov 2026)": { N: 10, pitch: 0.0773, link_len: 0.090, link_w: 0.010, link_t: 0.005, hole_d: 0.003, layer_gap: 0.007, link_mat: "PLA (3D printed)", pin_d: 0.0035, pin_mat: "PTFE", cap_on: true, joint: "PTFE pin in cap, dry", alpha_stow_deg: 77.73 },
    "Demo boom, aluminium (1 Dec 2026)": {},
  };
  const MU_KEYS = ["mu_pin", "mu_pin_s", "mu_slot", "mu_slot_s", "mu_lo", "mu_hi", "mu_unc"];
  const LINK_KEYS = ["link_rho", "link_E", "link_E_lo", "link_E_hi", "link_sy", "link_su", "bearing_k"];
  const PIN_KEYS = ["pin_rho", "pin_sy", "pin_E"];

  const DEFAULTS = {
    // linkage: the demo boom (1 Dec 2026): 12 stages of aluminium sheet links, PTFE pins with e-clips, no caps.
    // Same outline and holes as the acrylic links of Assembly 1 (90 x 10 mm, 77.3 mm pin to pin, 3 mm holes);
    // the sheet thickness and alloy are estimates from photos.
    N: 12, pitch: 0.0773, link_len: 0.090, link_w: 0.010, link_t: 0.0015, hole_d: 0.003, end_shape: "rect",
    layer_gap: 0.0005, link_mat: "Aluminium 6061-T6", link_rho: 2700, link_E: 68.9e9, link_E_lo: 68.9e9, link_E_hi: 68.9e9, link_sy: 276e6, link_su: 310e6, bearing_k: 1.5,
    pin_d: 0.003, pin_len: null, pin_mat: "PTFE", pin_rho: 2200, pin_sy: 10e6, pin_E: 0.5e9, washer_kg: 0,
    // caps (Nov 2026 design): a sleeve pressed into each link hole holds the pin; the link hole is the cap's outside
    // diameter. Sizes and material are still being tuned, so these are placeholders.
    cap_on: false, cap_mat: "PLA (3D printed)", cap_rho: 1240, cap_sy: 31.5e6, cap_E: 2.5e9,
    cap_od: 0.006, cap_len: 0.004, cap_protrude: 0.0,
    rot_at: "pin",           // "pin": the pin turns inside its caps; "cap": the caps turn inside the links
    alpha_stow_deg: 79.0, alpha_final_deg: 10.0,   // demo boom: folded length about 222 mm, fills 2U
    // stowing: envelope the folded boom must fit (2U = 227 mm) and the clearance kept between parallel links
    env_len: 0.227, stow_clear: 0.0005,
    // kickoff spring at pin B: force at the stowed position falling linearly to zero over its stroke
    kick_F: 0.0, kick_stroke: 0.005,
    // solar shards on the outward face of each link (both layers): cell type, share of the free face covered by
    // working pieces, keep-out around each hole (cap plus margin), cell temperature, orbit for the quick estimate
    solar_on: true, solar_cell: "Silicon scrap shards", solar_eta: 0.155, solar_tc: -0.0045, solar_fill: 0.6, solar_keep: null,
    solar_T: 40, solar_alt_km: 550, solar_beta_deg: 30, solar_yaw_deg: 0,
    // body rotation when the deployment starts (orbit only): rate and axis in the body frame. x = normal to the
    // scissor plane (the boom swings end over end in its own plane), y = across the boom in the plane (end over end
    // out of the plane), z = along the boom (spin about it). The spin axis is held fixed in the body (exact for a
    // principal axis; ignores nutation otherwise) and the angular momentum is conserved.
    spin_degps: 0, spin_axis: "x",
    // base bar (prototype)
    base_len: 0.100, base_w: 0.0127, base_t: 0.010, base_u0: -0.00635,
    // environment and loads
    env: "orbit", top_kg: 0.6, top_dims: [0.10, 0.10, 0.02], top_off: null,     // top_off [u, v, w] from pin C; null = centred on the body
    base_kg: 2.5, bus_dims: [0.10, 0.10, 0.227], mount: null,                   // mount = pin A in the body frame; null = default side mount
    slider_kg: 0.002, counterweight_kg: 0.0, table_mu: 0.0,
    // constant-force spring: drum behind pin A, strip to pin B
    spring_F: 0.0136, spring_tol: 0.10, spring_retract: 0.90, spring_D: 0.010, drum_off: 0.015, spring_len: 0.25, spring_kg: 0.0,
    // friction (assumed until measured)
    // static 15% above sliding (stick-slip data for PLA on steel: 5.6-17.6% higher); band for sizing and Monte Carlo
    joint: "PTFE bushing",   // PTFE pin turning in the aluminium hole; preset that fills the six friction values below; "Custom" keeps them
    mu_pin: 0.10, mu_pin_s: 0.11, mu_slot: 0.10, mu_slot_s: 0.11, mu_lo: 0.04, mu_hi: 0.20,
    pin_fric_k: 1.0,            // 1 = new pin, 4/pi = worn pin (load spread over the contact arc)
    pin_fric_bend: false,       // add a friction term from pin bending (MotionSolve-style), sensitivity case
    pin_preload_N: 0.0,         // axial clamping preload per pin (washer/head face friction)
    spring_curve: null,         // measured [[extension m, force N], ...] replaces the rated force and ramp
    // end stop and latch
    stop_k: null, stop_e: 0.30, latch: true, damper_c: 0.0,
    // strength
    FS: 2.0, FS_u: null,   // null = auto: 2.0 non-metals (NASA-STD-5001B, discontinuities), 1.4 metals (ultimate)
    kt_hole: 1.0, latch_v_limit: null, t_deploy_max: 300,
    // motorization: ECSS-E-ST-33-01C Rev.2 4.7.5.3 and NASA-STD-5017B 4.3
    ecss_ks: 0.8, fric_measured: false, nasa_level: "analysis", hyst_frac: 0.0, harness_N: 0.0,
    // run
    t_max: 330, rtol: 1e-7, atol: 1e-9,
  };

  function params(over) {
    const p = JSON.parse(JSON.stringify(DEFAULTS));
    Object.assign(p, over || {});
    // The joint preset is applied here, once, from the user's choice. Explicit friction values without a joint
    // mean Custom. finalize() never re-applies it, so internal sweeps (Monte Carlo, sizer, motorization) keep their mu.
    if (over && MU_KEYS.some((k) => k in over) && !("joint" in over)) p.joint = "Custom";
    // Same rule for materials: an explicit property without a material name means Custom (before, the preset
    // silently replaced it; found by verification D13).
    if (over && LINK_KEYS.some((k) => k in over) && !("link_mat" in over)) p.link_mat = "Custom";
    if (over && PIN_KEYS.some((k) => k in over) && !("pin_mat" in over)) p.pin_mat = "Custom";
    if (over && ["cap_rho", "cap_sy", "cap_E"].some((k) => k in over) && !("cap_mat" in over)) p.cap_mat = "Custom";
    if (over && ["solar_eta", "solar_tc"].some((k) => k in over) && !("solar_cell" in over)) p.solar_cell = "Custom";
    if (p.joint && JOINTS[p.joint]) {
      const j = JOINTS[p.joint];
      p.mu_pin = p.mu_slot = j.mu; p.mu_pin_s = p.mu_slot_s = +(j.mu * j.s).toFixed(4); p.mu_lo = j.lo; p.mu_hi = j.hi;
    }
    return finalize(p);
  }

  function finalize(p) {
    if (p.link_mat && MATERIALS[p.link_mat] && !p._link_custom) {
      const m = MATERIALS[p.link_mat]; p.link_rho = m.rho; p.link_E = m.E; p.link_sy = m.sy; p.bearing_k = m.bearing_k;
      p.link_su = m.su || m.sy; p.link_E_lo = m.E_lo || m.E; p.link_E_hi = m.E_hi || m.E; p.link_metal = !!m.metal;
    }
    if (!(p.FS_u > 0)) p.FS_u = p.link_metal ? 1.4 : 2.0;
    if (p.pin_mat && PIN_MATERIALS[p.pin_mat] && !p._pin_custom) {
      const m = PIN_MATERIALS[p.pin_mat]; p.pin_rho = m.rho; p.pin_sy = m.sy; p.pin_E = m.E;
    }
    if (p.cap_mat && CAP_MATERIALS[p.cap_mat] && !p._cap_custom) {
      const m = CAP_MATERIALS[p.cap_mat]; p.cap_rho = m.rho; p.cap_sy = m.sy; p.cap_E = m.E;
    }
    if (p.cap_on) p.hole_d = p.cap_od;                       // the link hole carries the cap
    if (p.solar_cell && SOLAR_CELLS[p.solar_cell] && !p._solar_custom) { const c = SOLAR_CELLS[p.solar_cell]; p.solar_eta = c.eta; p.solar_tc = c.tc; }
    if (!(p.solar_keep > 0)) p.solar_keep = p.hole_d + 0.002;
    if (!(p.pin_len > 0)) p.pin_len = 2 * p.link_t + p.layer_gap;
    if (!(p.link_su > 0)) p.link_su = p.link_sy;
    if (!(p.link_E_lo > 0)) p.link_E_lo = p.link_E;
    if (!(p.link_E_hi > 0)) p.link_E_hi = p.link_E;
    if (!p.mount) {
      const sa = Math.sin(p.alpha_stow_deg * Math.PI / 180);
      p.mount = [p.bus_dims[0] / 2 + p.base_t + p.link_t + p.layer_gap / 2, -p.pitch * sa / 2, -p.bus_dims[2] / 2];
    }
    if (!p.top_off) p.top_off = [-p.mount[1], p.top_dims[2] / 2, -p.mount[0]];
    if (!(p.stop_k > 0)) p.stop_k = derivedStopK(p);
    if (p.mu_unc !== undefined && p.mu_lo === undefined) { p.mu_lo = p.mu_pin * (1 - p.mu_unc); p.mu_hi = p.mu_pin * (1 + p.mu_unc); }
    return p;
  }

  /* End-stop stiffness seen at pin B (rigid-link model, so the compliance is put back here):
   * pin B bending as a cantilever across one link thickness, in series with the axial stretch of the whole
   * chain (2 links per stage in parallel, N stages in series, along the extension) reflected to pin B
   * through the linkage lever N tan(alpha_final). */
  function derivedStopK(p) {
    const I = Math.PI * Math.pow(p.pin_d, 4) / 64, Lc = Math.max(p.link_t, 1e-3);
    // with caps the pin bends across the clear gap between them (fixed-guided); without, as a cantilever over one link
    const kPin = p.cap_on ? pinBend(p, 1).k : 3 * p.pin_E * I / (Lc * Lc * Lc);
    const af = p.alpha_final_deg * Math.PI / 180;
    const kLink = (p.link_E_hi || p.link_E) * (p.link_w - p.hole_d) * p.link_t / p.pitch;   // stiff end: conservative for impact
    const kChainV = 2 * kLink * Math.cos(af) * Math.cos(af) / p.N;
    const lever = p.N * Math.tan(af);
    const kChainB = kChainV * lever * lever;
    return 1 / (1 / kPin + 1 / kChainB);
  }

  // ------------------------------------------------------------- mass properties
  function linkPlate(p) {
    const L = p.link_len, W = p.link_w, T = p.link_t, d = p.hole_d, l = p.pitch, rho = p.link_rho;
    let A, Iarea;
    if (p.end_shape === "rect") { A = L * W; Iarea = A * (L * L + W * W) / 12; }
    else {
      const s = L - W, Ar = s * W, Ac = Math.PI * (W / 2) * (W / 2);
      // two semicircular ends of radius R = W/2 whose flat edges sit s/2 from the centre: each has polar moment
      // pi R^4/4 about its flat-edge centre and centroid 4R/(3 pi) outboard, so together
      // Ac R^2/2 + Ac (s/2)^2 + 2 Ac (s/2) 4R/(3 pi)   (the last term was missing before; verification D3c)
      const R = W / 2, d2 = s / 2;
      A = Ar + Ac; Iarea = Ar * (s * s + W * W) / 12 + Ac * R * R / 2 + Ac * d2 * d2 + 2 * Ac * d2 * 4 * R / (3 * Math.PI);
    }
    const ah = Math.PI * (d / 2) * (d / 2);
    const Ih = 3 * ah * (d / 2) * (d / 2) / 2 + 2 * ah * (l / 2) * (l / 2);
    const m = rho * T * (A - 3 * ah), Iww = rho * T * (Iarea - Ih);
    const Iee = m * (W * W + T * T) / 12, Ipp = m * (L * L + T * T) / 12;   // out-of-plane (holes neglected)
    return { m, Iww, Iee, Ipp, area: A - 3 * ah };
  }
  function capMass(p) { return p.cap_on ? p.cap_rho * Math.PI / 4 * (p.cap_od * p.cap_od - p.pin_d * p.pin_d) * p.cap_len : 0; }
  // everything that rides on one joint: the pin, its two caps (one in each link) and any washers
  function pinMass(p) { return p.pin_rho * Math.PI * (p.pin_d / 2) * (p.pin_d / 2) * p.pin_len + 2 * capMass(p) + p.washer_kg; }

  /* Pin between its caps. The two links push the pin in opposite directions through their caps, so the pin
   * bends across the gap between the cap faces. Caps grip the pin (press fit), so each end is held square:
   * fixed-guided beam, relative offset delta = F L^3 / (12 E I) over the clear span L, end moment F L / 2.
   * Without caps the older single-shear model applies (loads at the centre of each link). */
  function pinSpan(p) {
    if (!p.cap_on) return { clear: Math.max(p.layer_gap, 0), arm: (p.link_t + p.layer_gap) / 2 };
    const clear = Math.max(p.layer_gap - 2 * p.cap_protrude, 0);
    return { clear, arm: Math.max(clear, 0.2e-3) / 2 + 0 };
  }
  function pinBend(p, F) {
    const I = Math.PI * Math.pow(p.pin_d, 4) / 64, sp = pinSpan(p), L = Math.max(sp.clear, 0.2e-3);
    const delta = F * L * L * L / (12 * p.pin_E * I);
    const M = F * sp.arm, sigma = 32 * M / (Math.PI * Math.pow(p.pin_d, 3));
    return { delta, M, sigma, clear: sp.clear, k: 12 * p.pin_E * I / (L * L * L) };
  }

  /* Stowing: within one layer the links of neighbouring stages are parallel, l sin(a) cos(a) apart (centre line to
   * centre line). They touch when that equals the link width plus a clearance, which sets the closest stow angle.
   * Stowed length = linkage height + link overhang and half-width at both ends + top section + base bar. */
  function stowLength(p, aDeg) {
    const a = aDeg * Math.PI / 180, s = Math.sin(a), c = Math.cos(a), e = (p.link_len - p.pitch) / 2;
    return p.N * p.pitch * c + 2 * (e * c + p.link_w / 2 * s) + p.top_dims[2] + p.base_w;
  }
  function stowInfo(p) {
    const x = Math.min(1, 2 * (p.link_w + p.stow_clear) / p.pitch);
    const aMax = 90 - 0.5 * Math.asin(x) * 180 / Math.PI;
    const L = stowLength(p, p.alpha_stow_deg), Lmin = stowLength(p, aMax);
    let aFit = null;
    if (Lmin <= p.env_len) {                                   // smallest stow angle that fits the envelope
      let lo = 1, hi = aMax;
      if (stowLength(p, lo) <= p.env_len) aFit = lo;
      else { for (let i = 0; i < 60; i++) { const m = (lo + hi) / 2; if (stowLength(p, m) > p.env_len) lo = m; else hi = m; } aFit = hi; }
    }
    // stages that fit at the collision limit with everything else unchanged
    let nFit = 0;
    for (let n = 1; n <= 200; n++) { if (stowLength(Object.assign({}, p, { N: n }), aMax) <= p.env_len) nFit = n; else break; }
    return { aMax, L, Lmin, aFit, fits: L <= p.env_len, collides: p.alpha_stow_deg > aMax + 1e-9, nFit, env: p.env_len };
  }

  function build(p) {
    const N = p.N, l = p.pitch, mp = pinMass(p), pl = linkPlate(p), hasTop = p.top_kg > 0;
    const bodies = [];
    for (let k = 0; k < N; k++) {
      for (const sgn of [1, -1]) {
        const bot = sgn > 0 ? (k === 0 ? "A" : "L" + k) : (k === 0 ? "B" : "R" + k);
        const top = sgn > 0 ? (k + 1 < N ? "R" + (k + 1) : "D") : (k + 1 < N ? "L" + (k + 1) : "C");
        const pts = [[0, mp / 2]];
        if (bot !== "A" && bot !== "B") pts.push([-l / 2, mp / 2]);
        if (top === "D") pts.push([l / 2, mp]);
        else if (top === "C") { if (!hasTop) pts.push([l / 2, mp]); }
        else pts.push([l / 2, mp / 2]);
        let m = pl.m, sx = 0;
        for (const [x, q] of pts) { m += q; sx += x * q; }
        sx /= m;
        let Iww = pl.Iww + pl.m * sx * sx, Ipp = pl.Ipp + pl.m * sx * sx, Iee = pl.Iee;
        for (const [x, q] of pts) { Iww += q * (x - sx) * (x - sx); Ipp += q * (x - sx) * (x - sx); }
        const wl = (sgn > 0 ? -1 : 1) * (p.link_t + p.layer_gap) / 2;
        bodies.push({ name: (sgn > 0 ? "P" : "M") + k, kind: sgn > 0 ? 1 : -1, k, m, I: Iww, Iee, Ipp, dx: sx, w: wl, bot, top });
      }
    }
    bodies.push({ name: "slider", kind: 2, k: -1, m: p.slider_kg + mp + p.spring_kg, I: 0, Iee: 0, Ipp: 0, dx: 0, w: 0 });
    if (hasTop) {
      const [a, b, c] = p.top_dims, m = p.top_kg + mp;
      bodies.push({ name: "top", kind: 3, k: -1, m, I: 0, box: [m * (b * b + c * c) / 12, m * (a * a + c * c) / 12, m * (a * a + b * b) / 12], dx: 0, w: p.top_off[2] });
    }
    return bodies;
  }

  // CM position (u, v), J = d/dalpha, H = d2/dalpha2, kth = dtheta/dalpha
  function kin(b, a, p, out) {
    const l = p.pitch, N = p.N, s = Math.sin(a), c = Math.cos(a);
    if (b.kind === 1 || b.kind === -1) {
      const sg = b.kind, kk = b.k + 0.5, x = b.dx;
      out.u = l * s / 2 + x * sg * s; out.v = kk * l * c + x * c;
      out.Ju = l * c / 2 + x * sg * c; out.Jv = -kk * l * s - x * s;
      out.Hu = -l * s / 2 - x * sg * s; out.Hv = -kk * l * c - x * c;
      out.kth = -sg;
    } else if (b.kind === 2) {
      out.u = l * s; out.v = 0; out.Ju = l * c; out.Jv = 0; out.Hu = -l * s; out.Hv = 0; out.kth = 0;
    } else {
      out.u = p.top_off[0]; out.v = N * l * c + p.top_off[1]; out.Ju = 0; out.Jv = -N * l * s; out.Hu = 0; out.Hv = -N * l * c; out.kth = 0;
    }
    return out;
  }

  function jointPos(name, a, p) {
    const l = p.pitch, N = p.N, s = Math.sin(a), c = Math.cos(a);
    if (name === "A") return [0, 0];
    if (name === "B") return [l * s, 0];
    if (name === "C") return [0, N * l * c];
    if (name === "D") return [l * s, N * l * c];
    const t = name[0], k = +name.slice(1);
    if (t === "X") return [l * s / 2, (k + 0.5) * l * c];
    return [t === "L" ? 0 : l * s, k * l * c];
  }

  function jointNames(p) {
    const names = ["A", "B"];
    for (let k = 0; k < p.N; k++) names.push("X" + k);
    for (let k = 1; k < p.N; k++) { names.push("L" + k); names.push("R" + k); }
    if (p.top_kg > 0) { names.push("C"); names.push("D"); }
    return names;
  }

  // ------------------------------------------------------------- generalized mass
  function genMassGround(bodies, a, p) {
    let M = 0, dM = 0;
    const o = {};
    for (const b of bodies) {
      kin(b, a, p, o);
      M += b.m * (o.Ju * o.Ju + o.Jv * o.Jv) + b.I * o.kth * o.kth;
      dM += 2 * b.m * (o.Ju * o.Hu + o.Jv * o.Hv);
    }
    if (p.env === "offload" && p.counterweight_kg > 0) {
      const l = p.pitch, Jv = -p.N * l * Math.sin(a), Hv = -p.N * l * Math.cos(a);
      M += p.counterweight_kg * Jv * Jv; dM += 2 * p.counterweight_kg * Jv * Hv;
    }
    return { M, dM };
  }

  // 3D: P (u, v, w) -> body frame B (x = w, y = u, z = v), offset by the mount point
  function toB(p, u, v, w) { return [p.mount[0] + w, p.mount[1] + u, p.mount[2] + v]; }
  function cross(a, b) { return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]; }
  function solve3(A, b) {
    const [a, bb, c] = A, d = a[0] * (bb[1] * c[2] - bb[2] * c[1]) - a[1] * (bb[0] * c[2] - bb[2] * c[0]) + a[2] * (bb[0] * c[1] - bb[1] * c[0]);
    const inv = [
      [(bb[1] * c[2] - bb[2] * c[1]) / d, (a[2] * c[1] - a[1] * c[2]) / d, (a[1] * bb[2] - a[2] * bb[1]) / d],
      [(bb[2] * c[0] - bb[0] * c[2]) / d, (a[0] * c[2] - a[2] * c[0]) / d, (a[2] * bb[0] - a[0] * bb[2]) / d],
      [(bb[0] * c[1] - bb[1] * c[0]) / d, (a[1] * c[0] - a[0] * c[1]) / d, (a[0] * bb[1] - a[1] * bb[0]) / d]];
    return [inv[0][0] * b[0] + inv[0][1] * b[1] + inv[0][2] * b[2], inv[1][0] * b[0] + inv[1][1] * b[1] + inv[1][2] * b[2], inv[2][0] * b[0] + inv[2][1] * b[1] + inv[2][2] * b[2]];
  }

  // body inertia tensor in B (3x3) for a link at angle: link axes e (along), n (in-plane across), z (w)
  function bodyInertiaB(b, a) {
    if (b.kind === 2) return [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    if (b.kind === 3) return [[b.box[1], 0, 0], [0, b.box[0], 0], [0, 0, b.box[2]]];  // top box: dims (u, w, v) -> B (x=w, y=u, z=v)
    const sg = b.kind, s = Math.sin(a), c = Math.cos(a);
    const eB = [0, sg * s, c], nB = [0, -c, sg * s], zB = [1, 0, 0];
    const I = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    for (const [ax, val] of [[eB, b.Iee], [nB, b.Ipp], [zB, b.I]])
      for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) I[i][j] += val * ax[i] * ax[j];
    return I;
  }

  // free-floating quantities: system CM, locked inertia, shape momentum h, M_rel and M_eff
  function orbitTerms(bodies, a, p) {
    const o = {};
    let Mt = p.base_kg, rc = [0, 0, 0], Jc = [0, 0, 0];
    const items = [];
    for (const b of bodies) {
      kin(b, a, p, o);
      const r = toB(p, o.u, o.v, b.w), J = [0, o.Ju, o.Jv], H = [0, o.Hu, o.Hv];
      items.push({ b, r, J, H, kth: o.kth });
      Mt += b.m;
      for (let i = 0; i < 3; i++) { rc[i] += b.m * r[i]; Jc[i] += b.m * J[i]; }
    }
    for (let i = 0; i < 3; i++) { rc[i] /= Mt; Jc[i] /= Mt; }
    const [bx, by, bz] = p.bus_dims, mb = p.base_kg;
    const IL = [[mb * (by * by + bz * bz) / 12, 0, 0], [0, mb * (bx * bx + bz * bz) / 12, 0], [0, 0, mb * (bx * bx + by * by) / 12]];
    const addPoint = (m, r) => {
      const d = [r[0] - rc[0], r[1] - rc[1], r[2] - rc[2]], dd = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
      for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) IL[i][j] += m * ((i === j ? dd : 0) - d[i] * d[j]);
    };
    addPoint(mb, [0, 0, 0]);
    let h = [0, 0, 0], Mrel = 0;
    for (const it of items) {
      const Ib = bodyInertiaB(it.b, a);
      for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) IL[i][j] += Ib[i][j];
      addPoint(it.b.m, it.r);
      const d = [it.r[0] - rc[0], it.r[1] - rc[1], it.r[2] - rc[2]];
      const Jr = [it.J[0] - Jc[0], it.J[1] - Jc[1], it.J[2] - Jc[2]];
      const x = cross(d, Jr);
      for (let i = 0; i < 3; i++) h[i] += it.b.m * x[i] + Ib[i][0] * it.kth;    // link spin about B x (= P w)
      Mrel += it.b.m * (Jr[0] * Jr[0] + Jr[1] * Jr[1] + Jr[2] * Jr[2]) + Ib[0][0] * it.kth * it.kth;
    }
    // base (bus) moves too: its CM is at the origin with J = 0, relative velocity -Jc
    Mrel += mb * (Jc[0] * Jc[0] + Jc[1] * Jc[1] + Jc[2] * Jc[2]);
    { const d = [-rc[0], -rc[1], -rc[2]], x = cross(d, [-Jc[0], -Jc[1], -Jc[2]]); for (let i = 0; i < 3; i++) h[i] += mb * x[i]; }
    const g = solve3(IL, h);                     // omega_bus = -g * alpha_dot
    const Meff = Mrel - (h[0] * g[0] + h[1] * g[1] + h[2] * g[2]);
    return { Mt, rc, Jc, IL, h, g, Mrel, Meff, items };
  }

  /* Orbit terms tabulated once per model over the travel, read back with 4-point cubic (Lagrange) interpolation:
   * Meff and its slope, Jc and Hc (system CM rate terms, for the base acceleration), g (body rate per alpha_dot).
   * Slopes by 4th-order central differences. Interpolation error is O(da^4): about 1e-12 relative on 2001 points
   * (verification D3/D5; linear interpolation gave 3e-6). */
  function orbitTable(bodies, p) {
    const lo = (p.alpha_final_deg - 3) * Math.PI / 180, hi = (Math.max(p.alpha_stow_deg, p.alpha_final_deg) + 2) * Math.PI / 180;
    const n = 2001, da = (hi - lo) / (n - 1);
    const Meff = new Float64Array(n), Jc = [], g = [], rc = [], IL = [];
    for (let i = 0; i < n; i++) { const T = orbitTerms(bodies, lo + i * da, p); Meff[i] = T.Meff; Jc.push(T.Jc); g.push(T.g); rc.push(T.rc); if (p.spin_degps > 0) IL.push(T.IL.flat()); }
    const d1 = (f, i) => {                       // 4th-order central difference, 3rd-order one-sided at the ends
      if (i >= 2 && i <= n - 3) return (f(i - 2) - 8 * f(i - 1) + 8 * f(i + 1) - f(i + 2)) / (12 * da);
      if (i < 2) return (-11 * f(i) + 18 * f(i + 1) - 9 * f(i + 2) + 2 * f(i + 3)) / (6 * da);
      return (11 * f(i) - 18 * f(i - 1) + 9 * f(i - 2) - 2 * f(i - 3)) / (6 * da);
    };
    const dM = new Float64Array(n), Hc = [], dIL = [];
    for (let i = 0; i < n; i++) {
      dM[i] = d1((j) => Meff[j], i);
      Hc.push([0, 1, 2].map((q) => d1((j) => Jc[j][q], i)));
      if (IL.length) dIL.push([0, 1, 2, 3, 4, 5, 6, 7, 8].map((q) => d1((j) => IL[j][q], i)));
    }
    return { lo, da, n, Meff, dM, Jc, Hc, g, rc, IL: IL.length ? IL : null, dIL: IL.length ? dIL : null };       // IL only when spinning
  }
  function tabAt(T, a) {
    let x = (a - T.lo) / T.da;
    x = Math.min(Math.max(x, 0), T.n - 1.000001);
    const i = Math.min(Math.max(Math.floor(x), 1), T.n - 3), f = x - i;
    // Lagrange weights on nodes i-1, i, i+1, i+2
    const w0 = -f * (f - 1) * (f - 2) / 6, w1 = (f + 1) * (f - 1) * (f - 2) / 2, w2 = -(f + 1) * f * (f - 2) / 2, w3 = (f + 1) * f * (f - 1) / 6;
    const L = (arr) => w0 * arr[i - 1] + w1 * arr[i] + w2 * arr[i + 1] + w3 * arr[i + 2];
    const V = (arr) => [0, 1, 2].map((q) => w0 * arr[i - 1][q] + w1 * arr[i][q] + w2 * arr[i + 1][q] + w3 * arr[i + 2][q]);
    const V9 = (arr) => { const v = [0, 1, 2, 3, 4, 5, 6, 7, 8].map((q) => w0 * arr[i - 1][q] + w1 * arr[i][q] + w2 * arr[i + 1][q] + w3 * arr[i + 2][q]); return [v.slice(0, 3), v.slice(3, 6), v.slice(6, 9)]; };
    return { M: L(T.Meff), dM: L(T.dM), Jc: V(T.Jc), Hc: V(T.Hc), g: V(T.g), rc: V(T.rc), IL: T.IL ? V9(T.IL) : null, dIL: T.dIL ? V9(T.dIL) : null };
  }
  function genMass(bodies, a, p, S) {
    if (p.env !== "orbit") return genMassGround(bodies, a, p);
    const T = S && S.otab ? S.otab : (bodies._otab || (bodies._otab = orbitTable(bodies, p)));
    const r = tabAt(T, a);
    return { M: r.M, dM: r.dM };
  }

  // ------------------------------------------------------------- applied forces
  function smooth(x) { x = Math.min(Math.max(x, 0), 1); return x * x * (3 - 2 * x); }
  // kickoff spring: pushes pin B toward pin A only over the first kick_stroke of slider travel, linear to zero
  function kickForce(uB, p) {
    if (!(p.kick_F > 0)) return 0;
    const travel = p.pitch * Math.sin(p.alpha_stow_deg * Math.PI / 180) - uB;
    return travel >= p.kick_stroke ? 0 : p.kick_F * (1 - Math.max(travel, 0) / Math.max(p.kick_stroke, 1e-9));
  }
  function springForce(uB, p, scale) {
    const e = uB + p.drum_off;
    if (p.spring_curve && p.spring_curve.length > 1) {      // measured curve (force while the strip winds in)
      const c = p.spring_curve; let F;
      if (e <= c[0][0]) F = c[0][1] * Math.max(e, 0) / Math.max(c[0][0], 1e-9);
      else if (e >= c[c.length - 1][0]) F = c[c.length - 1][1];
      else { let i = 0; while (c[i + 1][0] < e) i++; const f = (e - c[i][0]) / (c[i + 1][0] - c[i][0]); F = c[i][1] + f * (c[i + 1][1] - c[i][1]); }
      return F * (scale === undefined ? 1 : scale) + kickForce(uB, p);
    }
    const ramp = smooth(e / (1.25 * p.spring_D));
    const over = e > p.spring_len ? 0 : 1;                    // strip fully paid out: no extra force model, flagged instead
    return p.spring_F * (scale === undefined ? 1 : scale) * p.spring_retract * ramp * over + kickForce(uB, p);
  }
  function gravity(p) {
    return (p.env === "ground_vertical" || p.env === "offload") ? [0, -G0] : [0, 0];
  }

  /* Smallest kickoff force (at the given stroke) for which the boom leaves the stowed position and reaches the
   * latch within the deadline at the high end of the friction band. Bisection on full simulations. */
  function kickNeeded(p0, opts) {
    const o = opts || {};
    const ok = (F) => {
      const p = finalize(Object.assign({}, p0, { kick_F: F, mu_pin: p0.mu_hi, mu_slot: p0.mu_hi, mu_pin_s: p0.mu_hi * (p0.mu_pin_s / Math.max(p0.mu_pin, 1e-9)), mu_slot_s: p0.mu_hi * (p0.mu_slot_s / Math.max(p0.mu_slot, 1e-9)) }));
      const r = simulate(p, { quick: true, hmax: 0.5, record: 0, Fscale: 1 - p0.spring_tol, tooSlowAt: p0.t_deploy_max, t_max: 1.05 * p0.t_deploy_max });
      return r.deployed && r.latchT <= p0.t_deploy_max;
    };
    if (ok(0)) return { F: 0, needed: false };
    let lo = 0, hi = o.hi || 2.0;
    if (!ok(hi)) return { F: null, needed: true };
    for (let i = 0; i < (o.iters || 18); i++) { const m = (lo + hi) / 2; if (ok(m)) hi = m; else lo = m; }
    return { F: hi, needed: true };
  }

  // ------------------------------------------------------------- 2D helpers
  function solveN(A, b) {                       // Gaussian elimination with partial pivoting (small systems)
    const n = b.length;
    for (let i = 0; i < n; i++) {
      let mx = i;
      for (let r = i + 1; r < n; r++) if (Math.abs(A[r][i]) > Math.abs(A[mx][i])) mx = r;
      if (mx !== i) { const t = A[i]; A[i] = A[mx]; A[mx] = t; const tb = b[i]; b[i] = b[mx]; b[mx] = tb; }
      const piv = A[i][i] || 1e-300;
      for (let r = i + 1; r < n; r++) {
        const f = A[r][i] / piv;
        if (f === 0) continue;
        for (let c = i; c < n; c++) A[r][c] -= f * A[i][c];
        b[r] -= f * b[i];
      }
    }
    const x = new Array(n).fill(0);
    for (let i = n - 1; i >= 0; i--) {
      let s = b[i];
      for (let c = i + 1; c < n; c++) s -= A[i][c] * x[c];
      x[i] = s / (A[i][i] || 1e-300);
    }
    return x;
  }
  const crs = (r, F) => r[0] * F[1] - r[1] * F[0];

  /* Pin-force sweep. Inputs: alpha, alpha_dot, alpha_ddot, friction torques per joint (tq), slot friction
   * magnitudes, the force on the slider from spring/stop/damper (Fext_u), base acceleration (orbit).
   * Returns forces (on the "first" member) per joint, N_B, N_D and the slider u-residual. */
  function sweep(S, a, ad, add, fr, extB, aBase) {
    S.nSweep = (S.nSweep || 0) + 1;
    const p = S.p, bodies = S.bodies, N = p.N, l = p.pitch, g = S.g;
    const s = Math.sin(a), c = Math.cos(a), sgn = ad !== 0 ? Math.sign(ad) : S.dir;
    const o = {};
    const sp = S.HB ? spinState(S, a, ad) : null;
    const acc = (b) => {
      kin(b, a, p, o);
      const out = [o.Ju * add + o.Hu * ad * ad + aBase[0], o.Jv * add + o.Hv * ad * ad + aBase[1], o.kth * add, o.u, o.v, o.kth, 0];
      if (sp) {     // rotation: wd x d + w x (w x d) + 2 w x d_dot about the system CM; P (u, v) = B (y, z). Links: Euler torque about B x
        const w = sp.w, wd = sp.wd, r = toB(p, o.u, o.v, b.w), d = [r[0] - sp.rc[0], r[1] - sp.rc[1], r[2] - sp.rc[2]];
        const vd = [-sp.Jc[0] * ad, (o.Ju - sp.Jc[1]) * ad, (o.Jv - sp.Jc[2]) * ad];
        const a1 = cross(wd, d), a2 = cross(w, cross(w, d)), a3 = cross(w, vd);
        const ws = sp.ws, a4 = cross(w, cross(ws, d)), a5 = cross(ws, cross(w, d));     // cross terms with the shape-driven body rate
        out[0] += a1[1] + a2[1] + 2 * a3[1] + a4[1] + a5[1]; out[1] += a1[2] + a2[2] + 2 * a3[2] + a4[2] + a5[2];
        if (b.kind !== 2) {
          const Ib = bodyInertiaB(b, a), mv = (M, v) => [0, 1, 2].map((i) => M[i][0] * v[0] + M[i][1] * v[1] + M[i][2] * v[2]);
          const t1 = mv(Ib, wd), t2 = cross(w, mv(Ib, w)), t3 = cross(w, mv(Ib, [1, 0, 0]));
          const t4 = cross(sp.ws, mv(Ib, w)), t5 = cross(w, mv(Ib, sp.ws));
          out[6] = t1[0] + t2[0] + o.kth * ad * t3[0] + t4[0] + t5[0];
        }
      }
      return out;
    };
    const F = S.F;   // reuse
    let FPtop = [0, 0], FMtop = [0, 0], ND = 0, fD = 0;
    // top section (C pivot, D in a slot)
    if (S.top) {
      const t = S.top, at = acc(t);
      const cm = [at[3], at[4]], rC = [-cm[0], N * l * c - cm[1]], rD = [l * s - cm[0], N * l * c - cm[1]];
      fD = -(fr.slotD || 0) * sgn;      // friction on the link end at D (opposes u_D = l c a_dot)
      // unknowns: FC (force on link M_{N-1} at C from the top) x,y ; ND (on link: (fD, -ND); on top: (-fD, +ND))
      // top: m a = -FC + (-fD, ND) + m g + offload ; 0 = rC x (-FC) + rD x (-fD, ND) + friction torques on top
      const off = (p.env === "offload" && p.counterweight_kg > 0) ? p.counterweight_kg * G0 : 0;
      const tqTop = (fr.tq.C || 0) * Math.sign(S.kthM * sgn) + (fr.tq.D || 0) * Math.sign(S.kthP * sgn);
      const mcw = off > 0 ? p.counterweight_kg : 0;   // rope tension m_cw (g - a_v): counterweight inertia rides with the top
      const A = [[-1, 0, 0], [0, -1, 1], [rC[1], -rC[0], rD[0]]];
      const bb = [t.m * at[0] - t.m * g[0] + fD, (t.m + mcw) * at[1] - t.m * g[1] - off, -crs(rD, [-fD, 0]) - tqTop + at[6]];
      const x = solveN(A, bb);
      F.C = [x[0], x[1]]; ND = x[2];
      FMtop = F.C; FPtop = [fD, -ND];
    } else { F.C = [0, 0]; }
    for (let k = N - 1; k >= 0; k--) {
      const P = bodies[2 * k], M = bodies[2 * k + 1];
      const aP = acc(P), aM = acc(M);
      const ctr = [l * s / 2, (k + 0.5) * l * c];
      const eP = [s, c], eM = [-s, c];
      const cmP = [aP[3], aP[4]], cmM = [aM[3], aM[4]];
      const r = (pt, cm) => [pt[0] - cm[0], pt[1] - cm[1]];
      const pPbot = [ctr[0] - eP[0] * l / 2, ctr[1] - eP[1] * l / 2], pPtop = [ctr[0] + eP[0] * l / 2, ctr[1] + eP[1] * l / 2];
      const pMbot = [ctr[0] - eM[0] * l / 2, ctr[1] - eM[1] * l / 2], pMtop = [ctr[0] + eM[0] * l / 2, ctr[1] + eM[1] * l / 2];
      // friction torques on each link (oppose its own angular velocity sign; same sign for all its joints)
      const sP = Math.sign(aP[5] * sgn), sM = Math.sign(aM[5] * sgn);
      const tP = -((fr.tq["X" + k] || 0) + (fr.tq[P.bot] || 0) + (fr.tq[P.top] || 0)) * sP;
      const tM = -((fr.tq["X" + k] || 0) + (fr.tq[M.bot] || 0) + (fr.tq[M.top] || 0)) * sM;
      // table friction (ground horizontal) opposing each link's velocity
      const tf = (b, aa) => {
        if (p.env !== "ground_horizontal" || !(p.table_mu > 0)) return [0, 0];
        kin(b, a, p, o); const vu = o.Ju * ad, vv = o.Jv * ad, vn = Math.hypot(vu, vv);
        return vn > 1e-12 ? [-p.table_mu * b.m * G0 * vu / vn, -p.table_mu * b.m * G0 * vv / vn] : [0, 0];
      };
      const tfP = tf(P, aP), tfM = tf(M, aM);
      // unknowns x = [FXu, FXv, FBLu, FBLv, FBRu, FBRv]
      const rPX = r(ctr, cmP), rPB = r(pPbot, cmP), rPT = r(pPtop, cmP);
      const rMX = r(ctr, cmM), rMB = r(pMbot, cmM), rMT = r(pMtop, cmM);
      const A = [
        [1, 0, 1, 0, 0, 0],
        [0, 1, 0, 1, 0, 0],
        [-rPX[1], rPX[0], -rPB[1], rPB[0], 0, 0],
        [-1, 0, 0, 0, 1, 0],
        [0, -1, 0, 0, 0, 1],
        [rMX[1], -rMX[0], 0, 0, -rMB[1], rMB[0]],
      ];
      const bb = [
        P.m * aP[0] - FPtop[0] - P.m * g[0] - tfP[0],
        P.m * aP[1] - FPtop[1] - P.m * g[1] - tfP[1],
        P.I * aP[2] + aP[6] - crs(rPT, FPtop) - tP,
        M.m * aM[0] - FMtop[0] - M.m * g[0] - tfM[0],
        M.m * aM[1] - FMtop[1] - M.m * g[1] - tfM[1],
        M.I * aM[2] + aM[6] - crs(rMT, FMtop) - tM,
      ];
      const x = solveN(A, bb);
      F["X" + k] = [x[0], x[1]];
      F[P.bot] = [x[2], x[3]];
      F[M.bot] = [x[4], x[5]];
      F["_P" + k] = { bot: [x[2], x[3]], top: FPtop, X: [x[0], x[1]], e: eP, tq: tP };
      F["_M" + k] = { bot: [x[4], x[5]], top: FMtop, X: [-x[0], -x[1]], e: eM, tq: tM };
      // forces on the stage below from these bottom joints (third law)
      FPtop = [-x[4], -x[5]];          // R_k joins P_{k-1} top and M_k bottom
      FMtop = [-x[2], -x[3]];          // L_k joins M_{k-1} top and P_k bottom
    }
    // slider: m a = -F_B + (extB + slot friction, N_B) + m g
    const sl = S.slider, as = acc(sl);
    const FB = F.B;
    const uBd = l * c * ad;
    const fslot = -(fr.slotB || 0) * (Math.abs(uBd) > 1e-12 ? Math.sign(uBd) : -sgn);
    const NB = sl.m * as[1] + FB[1] - sl.m * g[1];
    const resid = sl.m * as[0] + FB[0] - (extB + fslot) - sl.m * g[0];
    if (S.top) F.D = [fD, -ND];
    return { F, NB, ND, resid };
  }

  // ------------------------------------------------------------- the model object
  function makeModel(p) {
    const bodies = build(p);
    const S = { p, bodies, g: gravity(p), dir: -1, F: {}, joints: jointNames(p) };
    S.slider = bodies.find((b) => b.kind === 2);
    S.top = bodies.find((b) => b.kind === 3) || null;
    S.kthM = 1; S.kthP = -1;
    S.tq = {}; S.slotB = 0; S.slotD = 0;
    S.mp = pinMass(p);
    S.innerTol = 1e-9; S.outerTol = 1e-9; S.plainIters = 6;   // outer 1e-9: Coulomb pin forces to 3e-9 of the largest load (verification D9)
    S.plate = linkPlate(p);
    if (p.env === "orbit") { S.otab = orbitTable(bodies, p); bodies._otab = S.otab; }
    S.HB = null;
    if (p.env === "orbit" && p.spin_degps > 0) {
      const ax = { x: [1, 0, 0], y: [0, 1, 0], z: [0, 0, 1] }[p.spin_axis] || [1, 0, 0], w0 = p.spin_degps * Math.PI / 180;
      const IL0 = tabAt(S.otab, p.alpha_stow_deg * Math.PI / 180).IL;
      S.HB = [0, 1, 2].map((i) => w0 * (IL0[i][0] * ax[0] + IL0[i][1] * ax[1] + IL0[i][2] * ax[2]));
    }
    return S;
  }

  /* Body rotation carried through the deployment (orbit, spin_degps > 0). Angular momentum H_B is conserved and
   * held fixed in the body, so omega = IL(a)^-1 H_B, d(omega)/dt = -IL^-1 (dIL/da a_dot) omega. Reduced to the one
   * shape coordinate this adds the amended potential V = 1/2 H^T IL^-1 H: generalized force
   * -dV/da = 1/2 omega^T (dIL/da) omega (the centrifugal pull that opens the boom), and the energy
   * V(a0) - V(a) taken from the rotation goes into the mechanism. */
  function spinState(S, a, ad) {
    if (!S.HB) return null;
    const T = tabAt(S.otab, a), w = solve3(T.IL, S.HB);
    const Iw = [0, 1, 2].map((i) => T.dIL[i][0] * w[0] + T.dIL[i][1] * w[1] + T.dIL[i][2] * w[2]);
    const wd = solve3(T.IL, Iw).map((x) => -x * ad);
    const Q = 0.5 * (w[0] * Iw[0] + w[1] * Iw[1] + w[2] * Iw[2]);
    const V = 0.5 * (S.HB[0] * w[0] + S.HB[1] * w[1] + S.HB[2] * w[2]);
    const ws = [-T.g[0] * ad, -T.g[1] * ad, -T.g[2] * ad];          // body rate from the shape change (zero-momentum part)
    return { w, wd, Q, V, rc: T.rc, Jc: T.Jc, ws };
  }

  // stop force on the slider (positive = pushes B away from A, i.e. resists deployment)
  function stopForce(S, a, ad, latched) {
    const p = S.p, l = p.pitch, af = p.alpha_final_deg * Math.PI / 180;
    const pen = l * (Math.sin(af) - Math.sin(a));
    if (pen <= 0 && !(p.latch && latched)) return 0;
    const e = Math.min(Math.max(p.stop_e, 1e-3), 0.999), zeta = -Math.log(e) / Math.sqrt(Math.PI * Math.PI + Math.log(e) * Math.log(e));
    const gm = genMass(S.bodies, a, p).M, meff = gm / Math.pow(l * Math.cos(a), 2);
    const cst = 2 * zeta * Math.sqrt(p.stop_k * meff), uBd = l * Math.cos(a) * ad;
    let F = p.stop_k * pen - cst * uBd;
    if (!(p.latch && latched)) F = Math.max(F, 0);
    return F;
  }

  function aBaseOrbit(S, a, ad, add) {
    if (S.p.env !== "orbit") return [0, 0];
    const T = tabAt(S.otab, a);
    // base origin acceleration (B axes ~ inertial over a deployment): -(Jc add + Hc ad^2); in P: (u, v) = (y, z)
    return [-(T.Jc[1] * add + T.Hc[1] * ad * ad), -(T.Jc[2] * add + T.Hc[2] * ad * ad)];
  }

  // generalized forces from everything except friction
  function drive(S, a, ad, latched, Fscale) {
    const p = S.p, l = p.pitch, s = Math.sin(a), c = Math.cos(a), o = {};
    const Fs = springForce(l * s, p, Fscale);
    const Fstop = 0;          // the latch is handled as an impact event in simulate()
    const Fd = -p.damper_c * l * c * ad;
    const extB = -Fs + Fstop + Fd;
    let Q = extB * l * c;
    const sp = spinState(S, a, ad);
    if (sp) Q += sp.Q;
    S._spin = sp;
    const g = S.g;
    if (g[1] !== 0 || g[0] !== 0) for (const b of S.bodies) { kin(b, a, p, o); Q += b.m * (g[0] * o.Ju + g[1] * o.Jv); }
    if (p.env === "ground_horizontal" && p.table_mu > 0) {
      let qt = 0;
      for (const b of S.bodies) { kin(b, a, p, o); qt += p.table_mu * b.m * G0 * Math.hypot(o.Ju, o.Jv); }
      S._table = qt;                        // resistive magnitude, applied with friction
    } else S._table = 0;
    S._harness = (p.harness_N || 0) * l * Math.abs(c);   // constant drag at pin B (harness, wiper): resistive, applied with friction
    return { Q, extB, Fs, Fstop, Qspin: sp ? sp.Q : 0 };
  }

  function offloadQ(S, a) {
    const p = S.p;
    if (!(p.env === "offload" && p.counterweight_kg > 0)) return 0;
    return p.counterweight_kg * G0 * (-p.N * p.pitch * Math.sin(a));
  }

  // friction generalized force magnitude from the current friction state (always resists motion)
  function frictionQ(S, a, fr) {
    let q = 0;
    for (const j in fr.tq) q += fr.tq[j] * ((j === "A" || j === "B" || j === "C" || j === "D") ? 1 : 2);
    q += (fr.slotB + (fr.slotD || 0)) * S.p.pitch * Math.cos(a);
    return q + (S._table || 0) + (S._harness || 0);
  }

  function frictionFrom(S, res, mu_pin, mu_slot) {
    const p = S.p, r = (p.cap_on && p.rot_at === "cap" ? p.cap_od : p.pin_d) / 2, tq = {};   // radius of the sliding surface
    const kpin = p.pin_fric_k > 0 ? p.pin_fric_k : 1;
    // bending term: the pin is loaded in single shear across the layer interface; the couple R (t+gap)/2 is reacted
    // by an extra contact pair over the hole length t, adding R (t+gap)/(2t) of normal force
    const kb = p.pin_fric_bend ? (p.link_t + p.layer_gap) / (2 * p.link_t) : 0;
    const preTq = (p.pin_preload_N || 0) * 0.75 * p.pin_d;      // washer face, mean radius about 0.75 d
    for (const j of S.joints) { const f = res.F[j]; if (f) tq[j] = mu_pin * (kpin * r * Math.hypot(f[0], f[1]) * (1 + kb) + preTq); }
    return { tq, slotB: mu_slot * Math.abs(res.NB), slotD: S.top ? mu_slot * Math.abs(res.ND) : 0 };
  }

  /* Largest resisting generalized force static friction can supply while the mechanism is held still
   * (limit equilibrium): pin loads with alpha_ddot = 0, every joint at its static limit opposing motion in
   * direction dir. Friction loads the pins, which raises friction, so this is a fixed point; if it keeps
   * growing past the drive the mechanism is self-locking and holds. */
  function holdCapacity(S, a, d, Qd, dir, muP, muS) {
    S.dir = dir;
    const need = Math.abs(Qd);
    let f = { tq: {}, slotB: 0, slotD: 0 }, Q = 0, r = null;
    for (let it = 0; it < 60; it++) {
      r = sweep(S, a, 0, 0, f, d.extB, aBaseOrbit(S, a, 0, 0));
      const f2 = frictionFrom(S, r, muP, muS), Q2 = frictionQ(S, a, f2);
      f = f2;
      if (Q2 >= need * (1 + 1e-9)) return { Qcap: Q2, holds: true, fr: f, res: r };
      if (Math.abs(Q2 - Q) <= 1e-12 * need + 1e-300) { Q = Q2; break; }
      Q = Q2;
    }
    return { Qcap: Q, holds: Q >= need, fr: f, res: r };
  }

  /* alpha_ddot at a state, with friction iteration and stick-slip.
   * Returns {add, res (pin forces), fr, stuck, jam, Q parts}.
   * At rest (|alpha_dot| < vth) the Coulomb stick test is limit equilibrium with the STATIC coefficients: hold the
   * mechanism still (pin loads from the spring, gravity and preloads) and compare what static friction can resist
   * with the drive. If it can resist it all, it sticks; otherwise it breaks away and slides with the KINETIC
   * coefficients. Spring-independent resistance (pin preload, harness drag, bench table friction, gravity)
   * is why a spring that is too weak never starts; in orbit with none of these, pin loads scale with the spring,
   * so breakaway depends on the static mu and the geometry, not on the spring size. */
  function accel(S, a, ad, latched, Fscale) {
    const p = S.p;
    const d = drive(S, a, ad, latched, Fscale);
    const Qd = d.Q + offloadQ(S, a);
    const gm = genMass(S.bodies, a, p);
    const vth = 1e-5;
    if (Math.abs(ad) < vth) {
      const dTry = Math.sign(Qd) || -1;
      const h = holdCapacity(S, a, d, Qd, dTry, p.mu_pin_s, p.mu_slot_s);
      if (h.holds || !(Math.abs(Qd) > 0)) {
        S.fr = null;
        return { add: -ad / 1e-3, res: h.res, fr: h.fr, stuck: true, Qd, Qf: -Qd, Qcap: h.Qcap, d, M: gm.M };
      }
      S.dir = dTry;
      S.fr = null;                 // breakaway: start the kinetic solve fresh (continuation from mu = 0)
    }
    const dir = Math.abs(ad) >= vth ? Math.sign(ad) : S.dir;
    S.dir = dir;
    const r = solveFriction(S, a, ad, d, Qd, gm, dir, p.mu_pin, p.mu_slot, S.fr);
    S.fr = r.fr;
    if (r.jam) return { add: -ad / 1e-3, res: r.res, fr: r.fr, stuck: true, jam: true, Qd, Qf: r.Qf, d, M: gm.M, converged: false };
    return { add: r.add, res: r.res, fr: r.fr, stuck: false, Qd, Qf: r.Qf, d, M: gm.M, converged: r.converged };
  }

  /* Coupled fixed point: friction depends on pin forces, which depend on alpha_ddot and on friction.
   * Unknown vector z = [M*add, friction terms as generalized forces]; one map evaluation is one sweep.
   * Anderson acceleration (depth 5); warm start from the carried-over friction state keeps the solution on
   * its physical branch. jam = no consistent sliding solution (residual stays large). */
  function solveFriction(S, a, ad, d, Qd, gm, dir, muP, muS, frStart) {
    const p = S.p;
    if (!frStart && (muP > 0 || muS > 0)) {
      // cold start: continuation in mu from frictionless, so the solution found is the branch connected to mu = 0
      // (Coulomb friction can admit a second, high-friction solution near self-locking angles)
      let f = null;
      for (const sc of [0, 0.25, 0.5, 0.75]) { const r = solveFriction(S, a, ad, d, Qd, gm, dir, muP * sc, muS * sc, f || { tq: {}, slotB: 0, slotD: 0 }); f = r.fr; if (r.jam) break; }
      frStart = f;
    }
    const frInit = frStart || { tq: {}, slotB: 0, slotD: 0 };
    const J = S.joints, nJ = J.length, lc = p.pitch * Math.cos(a);
    const wj = J.map((j) => (j === "A" || j === "B" || j === "C" || j === "D") ? 1 : 2);
    const n = nJ + 3;
    const scale = (Math.abs(Qd) + Math.abs(0.5 * gm.dM * ad * ad)) / gm.M + 1e-300;   // size of the driving acceleration
    const tolA = S.outerTol * scale, tolZ = tolA * gm.M;
    const pack = (x, f) => { const z = new Float64Array(n); z[0] = x * gm.M; for (let i = 0; i < nJ; i++) z[i + 1] = (f.tq[J[i]] || 0) * wj[i]; z[nJ + 1] = (f.slotB || 0) * lc; z[nJ + 2] = (f.slotD || 0) * lc; return z; };
    const unpackF = (z) => { const tq = {}; for (let i = 0; i < nJ; i++) tq[J[i]] = Math.max(z[i + 1], 0) / wj[i]; return { tq, slotB: Math.max(z[nJ + 1], 0) / lc, slotD: Math.max(z[nJ + 2], 0) / lc }; };
    const xOf = (f) => (Qd - frictionQ(S, a, f) * dir - 0.5 * gm.dM * ad * ad) / gm.M;
    const phi = (z) => {
      const x = z[0] / gm.M, f = unpackF(z);
      const r = sweep(S, a, ad, x, f, d.extB, aBaseOrbit(S, a, ad, x));
      const f2 = frictionFrom(S, r, muP, muS);
      const x2 = xOf(f2);
      return { z: pack(x2, f2), r, f: f2, x: x2, Qf: -frictionQ(S, a, f2) * dir };
    };
    let z = pack(xOf(frInit), frInit), converged = false, out = null, best = null;
    const mA = 5, Zh = [], Gh = [];
    for (let it = 0; it < 40; it++) {
      out = phi(z);
      const gv = new Float64Array(n); let gmax = 0;
      for (let i = 0; i < n; i++) { gv[i] = out.z[i] - z[i]; gmax = Math.max(gmax, Math.abs(gv[i])); }
      if (!best || gmax < best.g) best = { g: gmax, out };
      if (gmax <= tolZ) { converged = true; best = { g: gmax, out }; break; }
      if (!isFinite(gmax)) break;
      Zh.push(out.z); Gh.push(gv);
      if (Zh.length > mA + 1) { Zh.shift(); Gh.shift(); }
      const k = Gh.length - 1;
      // plain fixed-point steps first: they converge to the stable (lowest-friction) branch when Coulomb friction
      // admits more than one solution; Anderson then only accelerates toward that branch
      if (k === 0 || it < S.plainIters) { z = out.z; continue; }
      const dG = [], dZ = [];
      for (let i = 0; i < k; i++) { const c1 = new Float64Array(n), c2 = new Float64Array(n); for (let q = 0; q < n; q++) { c1[q] = Gh[i + 1][q] - Gh[i][q]; c2[q] = Zh[i + 1][q] - Zh[i][q]; } dG.push(c1); dZ.push(c2); }
      const AtA = [], Atb = [];
      for (let i = 0; i < k; i++) { AtA.push(new Array(k).fill(0)); let sb = 0; for (let q = 0; q < n; q++) sb += dG[i][q] * gv[q]; Atb.push(sb); for (let j2 = 0; j2 < k; j2++) { let sa = 0; for (let q = 0; q < n; q++) sa += dG[i][q] * dG[j2][q]; AtA[i][j2] = sa; } }
      let tr = 0; for (let i = 0; i < k; i++) tr += AtA[i][i];
      for (let i = 0; i < k; i++) AtA[i][i] += 1e-12 * tr + 1e-300;
      const gam = solveN(AtA, Atb);
      const zn = new Float64Array(n);
      for (let q = 0; q < n; q++) { let v = out.z[q]; for (let i = 0; i < k; i++) v -= gam[i] * dZ[i][q]; zn[q] = v; }
      let ok = true; for (let q = 0; q < n; q++) if (!isFinite(zn[q])) ok = false;
      z = ok ? zn : out.z;
      if (!ok) { Zh.length = 0; Gh.length = 0; }
    }
    // not converged but close enough: accept; far off: no sliding solution (friction locks it this way)
    const jam = !converged && best.g > 1e-3 * scale * gm.M;
    return { add: best.out.x, res: best.out.r, fr: best.out.f, Qf: best.out.Qf, converged, jam };
  }

  // ------------------------------------------------------------- strength
  function strength(S, a, res) {
    const p = S.p, FS = p.FS, l = p.pitch;
    const Apin = Math.PI * p.pin_d * p.pin_d / 4, tauA = 0.577 * p.pin_sy / FS;
    const FSu = p.FS_u > 0 ? p.FS_u : 2.0;
    const sLink = Math.min(p.link_sy / FS, (p.link_su || p.link_sy) / FSu);   // NASA-STD-5001B: 2.0 on ultimate at discontinuities (non-metals)
    const brA = p.bearing_k * sLink, sA = sLink, tauLink = 0.577 * sLink;
    const W = p.link_w, T = p.link_t, d = p.hole_d;
    const Znet = T * (W * W * W - d * d * d) / (6 * W), Anet = T * (W - d);
    const Imin = Math.min(W * T * T * T, T * W * W * W) / 12;
    const Pcr = Math.PI * Math.PI * (p.link_E_lo || p.link_E) * Imin / Math.pow(l / 2, 2);   // soft end: conservative for buckling
    const edge = p.end_shape === "rect" ? (p.link_len - p.pitch) / 2 : (p.link_len - p.pitch) / 2;
    const Aso = 2 * T * Math.max(edge - d / 2, 1e-6);                      // shear-out (tear-out) planes at the end holes
    let worst = { margin: Infinity, what: "", where: "" };
    let maxPin = 0, maxPinName = "";
    const pinLoad = {};
    for (const j of S.joints) {
      const f = res.F[j]; if (!f) continue;
      const R = Math.hypot(f[0], f[1]); pinLoad[j] = R;
      if (R > maxPin) { maxPin = R; maxPinName = j; }
    }
    const upd = (m, what, where) => { if (m < worst.margin) worst = { margin: m, what, where }; };
    upd(tauA / (maxPin / Apin + 1e-30) - 1, "pin shear", maxPinName);
    // pin bending across the gap (pinBend: fixed-guided between caps, or single shear without caps)
    const pb = pinBend(p, maxPin), sigPin = pb.sigma;
    upd(p.pin_sy / FS / (sigPin + 1e-30) - 1, "pin bending", maxPinName);
    const brLen = p.cap_on ? Math.min(T, p.cap_len) : T;                 // the cap bears on the link over its engaged length
    upd(brA / (maxPin / (d * brLen) + 1e-30) - 1, "hole bearing", maxPinName);
    if (p.cap_on) upd(p.cap_sy / FS / (maxPin / (p.pin_d * p.cap_len) + 1e-30) - 1, "cap bearing (pin on cap)", maxPinName);
    upd(tauLink / (maxPin / Aso + 1e-30) - 1, "hole shear-out", maxPinName);
    let maxSig = 0, maxSigLink = "", maxComp = 0, maxCompLink = "";
    for (let k = 0; k < p.N; k++) for (const nm of ["_P" + k, "_M" + k]) {
      const L = res.F[nm]; if (!L) continue;
      const e = L.e, n = [-e[1], e[0]];
      const topAx = L.top[0] * e[0] + L.top[1] * e[1], botAx = L.bot[0] * e[0] + L.bot[1] * e[1];
      const topTr = L.top[0] * n[0] + L.top[1] * n[1], botTr = L.bot[0] * n[0] + L.bot[1] * n[1];
      const Mb = Math.max(Math.abs(topTr), Math.abs(botTr)) * l / 2;
      const Nax = Math.max(Math.abs(topAx), Math.abs(botAx));
      const sig = (p.kt_hole || 1) * (Mb / Znet + Nax / Anet);
      if (sig > maxSig) { maxSig = sig; maxSigLink = nm.slice(1); }
      // compression in the half-links: force pushing the end toward the centre
      const comp = Math.max(-topAx, botAx, 0);
      if (comp > maxComp) { maxComp = comp; maxCompLink = nm.slice(1); }
    }
    upd(sA / (maxSig + 1e-30) - 1, "link stress", maxSigLink);
    upd(Pcr / FS / (maxComp + 1e-30) - 1, "link buckling", maxCompLink);
    const brL = p.cap_on ? Math.min(T, p.cap_len) : T;
    return { worst, maxPin, maxPinName, maxSig, maxComp, pinLoad, pinDefl: pb.delta, capClear: pb.clear,
      allow: { tau: tauA, Apin, br: brA, s: sA, Pcr: Pcr / FS, Znet, Anet,
        pinLoad: Math.min(tauA * Apin, brA * d * brL, tauLink * Aso, p.pin_sy / FS * Math.PI * Math.pow(p.pin_d, 3) / 32 / Math.max(pinSpan(p).arm, 1e-9),
          p.cap_on ? p.cap_sy / FS * p.pin_d * p.cap_len : Infinity) } };
  }

  // ------------------------------------------------------------- energies and observables
  function observe(S, a, ad) {
    const p = S.p, l = p.pitch, s = Math.sin(a), c = Math.cos(a);
    const gm = genMass(S.bodies, a, p);
    const L = p.N * l * c, Ldot = -p.N * l * s * ad;
    let topSpeed = Math.abs(Ldot);
    if (p.env === "orbit") {
      const T = tabAt(S.otab, a);
      return { KE: 0.5 * gm.M * ad * ad, L, Ldot, topSpeed, omega: [-T.g[0] * ad, -T.g[1] * ad, -T.g[2] * ad], M: gm.M };
    }
    return { KE: 0.5 * gm.M * ad * ad, L, Ldot, topSpeed, omega: [0, 0, 0], rc: null, M: gm.M };
  }

  function gravityPE(S, a) {
    const p = S.p, g = S.g; if (!g[1]) return 0;
    let pe = 0; const o = {};
    for (const b of S.bodies) { kin(b, a, p, o); pe += -b.m * (g[0] * o.u + g[1] * o.v); }
    if (p.env === "offload" && p.counterweight_kg > 0) pe -= p.counterweight_kg * G0 * (p.N * p.pitch * Math.cos(a));
    return pe;
  }

  /* Latch impact. Rigid links; the stop on pin B has stiffness stop_k (default: bending of pin B).
   * Peak stop force F = v_B sqrt(k m_eff,B) + spring preload, m_eff,B = M / (l cos a)^2.
   * Pin forces at the instant of peak compression (alpha_dot = 0) from the same force sweep. */
  function impact(S, a, ad, Fscale) {
    const p = S.p, l = p.pitch, c = Math.cos(a), s = Math.sin(a);
    const gm = genMass(S.bodies, a, p, S);
    const meff = gm.M / Math.pow(l * c, 2), vB = Math.abs(l * c * ad);
    const Fs = springForce(l * s, p, Fscale);
    const sp = spinState(S, a, 0), Fspin = sp ? -sp.Q / (l * c) : 0;      // centrifugal pull reflected to pin B
    const Fpeak = vB * Math.sqrt(p.stop_k * meff);
    const Fstop = Fpeak + Math.max(Fs + Fspin, 0);
    const extB = -Fs + Fstop;
    let Q = extB * l * c + (sp ? sp.Q : 0); const o = {};
    for (const b of S.bodies) { kin(b, a, p, o); Q += b.m * (S.g[0] * o.Ju + S.g[1] * o.Jv); }
    Q += offloadQ(S, a);
    const add = Q / gm.M;
    const res = sweep(S, a, 0, add, { tq: {}, slotB: 0, slotD: 0 }, extB, aBaseOrbit(S, a, 0, add));
    const st = strength(S, a, res);
    const vTop = Math.abs(p.N * l * s * ad);
    return { Fpeak, Fstop, vB, vTop, meff, res, st, add, comp: Fpeak / p.stop_k, Fspin };
  }

  // ------------------------------------------------------------- integrator (Dormand-Prince 5(4))
  const DP = {
    c: [0, 1 / 5, 3 / 10, 4 / 5, 8 / 9, 1, 1],
    a: [[], [1 / 5], [3 / 40, 9 / 40], [44 / 45, -56 / 15, 32 / 9], [19372 / 6561, -25360 / 2187, 64448 / 6561, -212 / 729],
      [9017 / 3168, -355 / 33, 46732 / 5247, 49 / 176, -5103 / 18656], [35 / 384, 0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84]],
    b: [35 / 384, 0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84, 0],
    e: [71 / 57600, 0, -71 / 16695, 71 / 1920, -17253 / 339200, 22 / 525, -1 / 40],
  };

  /* Run a deployment. opts: {Fscale, record (s between samples), onProgress, a0, ad0, t_max, quick}
   * Returns a result with time histories, events and verdict inputs. */
  function simulate(p, opts) {
    opts = opts || {};
    const S = makeModel(p);
    S.quick = !!opts.quick;
    const Fscale = opts.Fscale === undefined ? 1 : opts.Fscale;
    const af = p.alpha_final_deg * Math.PI / 180;
    let a = opts.a0 !== undefined ? opts.a0 : p.alpha_stow_deg * Math.PI / 180, ad = opts.ad0 || 0, t = 0;
    let latched = opts.latched0 || false, latchT = null, latchSpeed = null, latchAdot = null, tooSlow = false;
    const tMax = opts.t_max || p.t_max;
    let h = 1e-4, hmax = opts.hmax || (opts.quick ? 3 : 0.05);
    const rtol = opts.quick ? Math.max(p.rtol, 1e-6) : p.rtol;
    const rec = opts.record === undefined ? 0.004 : opts.record;
    const H = { t: [], a: [], ad: [], L: [], v: [], Fs: [], Fstop: [], NB: [], Qf: [], KE: [], Wsp: [], Wfr: [], Wst: [], PE: [], margin: [], maxPin: [], att: [], wbus: [], resid: [], pins: [], stuck: [], rc: [] };
    let Wsp = 0, Wfr = 0, Wst = 0, Wdmp = 0;
    let lastRec = -1e9, stuckFor = 0, settled = 0, minMargin = Infinity, minWhat = null, peakPin = 0, peakPinName = "", peakSig = 0, peakFstop = 0;
    let startOK = null, impactRes = null;
    const PE0 = gravityPE(S, a);
    const sp0 = spinState(S, a, 0);
    let q = [1, 0, 0, 0];   // body attitude quaternion (orbit), scalar first
    let maxResid = 0;
    const rhs = (aa, aad) => { const r = accel(S, aa, aad, latched, Fscale); return r; };
    let cur = rhs(a, ad);
    if (cur.stuck && Math.abs(ad) < 1e-9) startOK = false;
    let steps = 0, rejects = 0, maxPhi = 0, jammed = false;
    const fixedH = opts.fixedH > 0 ? opts.fixedH : 0;      // fixed-step mode for convergence-order checks
    if (fixedH) h = fixedH;
    const recordNow = (r) => {
      const ob = observe(S, a, ad), st = strength(S, a, r.res);
      H.t.push(t); H.a.push(a); H.ad.push(ad); H.L.push(ob.L); H.v.push(ob.topSpeed);
      H.Fs.push(r.d.Fs); H.Fstop.push(r.d.Fstop); H.NB.push(r.res.NB); H.Qf.push(Math.abs(r.Qf));
      H.KE.push(ob.KE); H.Wsp.push(Wsp); H.Wfr.push(Wfr); H.Wst.push(Wst); H.PE.push(gravityPE(S, a) - PE0);
      H.margin.push(st.worst.margin); H.maxPin.push(st.maxPin);
      H.att.push(quatToEulerDeg(q)); H.wbus.push(ob.omega.map((x) => x * 180 / Math.PI));
      H.resid.push(r.res.resid); H.stuck.push(r.stuck ? 1 : 0);
      H.rc.push(p.env === "orbit" ? tabAt(S.otab, a).rc : [0, 0, 0]);
      if (!opts.quick) H.pins.push(S.joints.map((j) => st.pinLoad[j] || 0));
    };
    if (!opts.quick) recordNow(cur);
    let started = false;
    while (t < tMax) {
      if (steps++ > (opts.maxSteps || 400000)) break;
      // DP45 step on y = [a, ad]
      const y0 = [a, ad];
      let k, yn, hUsed = h, hNext = h, last = null;
      for (let attempt = 0; attempt < 40; attempt++) {
        k = [[ad, cur.add]];
        for (let i = 1; i < 7; i++) {
          const yi = [y0[0], y0[1]];
          for (let j = 0; j < i; j++) { yi[0] += h * DP.a[i][j] * k[j][0]; yi[1] += h * DP.a[i][j] * k[j][1]; }
          const rr = rhs(yi[0], yi[1]);
          if (i === 6) last = rr;
          k.push([yi[1], rr.add]);
        }
        yn = [y0[0], y0[1]]; const err = [0, 0];
        for (let i = 0; i < 7; i++) { yn[0] += h * DP.b[i] * k[i][0]; yn[1] += h * DP.b[i] * k[i][1]; err[0] += h * DP.e[i] * k[i][0]; err[1] += h * DP.e[i] * k[i][1]; }
        const sc0 = p.atol + rtol * Math.max(Math.abs(y0[0]), Math.abs(yn[0]));
        const sc1 = p.atol * 100 + rtol * Math.max(Math.abs(y0[1]), Math.abs(yn[1]));
        const en = Math.sqrt(((err[0] / sc0) ** 2 + (err[1] / sc1) ** 2) / 2);
        const fac = en === 0 ? 5 : Math.min(5, Math.max(0.2, 0.9 * Math.pow(en, -0.2)));
        if (fixedH) { hUsed = h; hNext = fixedH; break; }
        if (en <= 1 || h <= 1e-8) { hUsed = h; hNext = Math.max(1e-8, Math.min(hmax, h * fac)); break; }
        h = Math.max(1e-8, h * fac); rejects++;
      }
      h = hNext;
      const aOld = a, adOld = ad, rOld = cur;
      a = yn[0]; ad = yn[1];
      const dtStep = hUsed;
      t += dtStep;
      if (!latched && a <= af) {
        // the slider reaches the stop during this step: interpolate to the latch angle, evaluate the impact
        // cubic Hermite dense output: a(tau) from (a, ad) at both ends, ad(tau) from (ad, add) at both ends
        const hh = dtStep, addN = last ? last.add : rOld.add, addO = rOld.add;
        const herm = (y0, y1, d0, d1, x) => { const x2 = x * x, x3 = x2 * x; return (2 * x3 - 3 * x2 + 1) * y0 + (x3 - 2 * x2 + x) * hh * d0 + (-2 * x3 + 3 * x2) * y1 + (x3 - x2) * hh * d1; };
        let fl = 0, fh = 1;
        for (let it = 0; it < 60; it++) { const fm = 0.5 * (fl + fh); if (herm(aOld, a, adOld, ad, fm) > af) fl = fm; else fh = fm; }
        const f = 0.5 * (fl + fh);
        const adL = herm(adOld, ad, addO, addN, f);
        t = t - dtStep + f * dtStep; ad = adL; a = af;
        latched = true; latchT = t; latchAdot = ad;
        latchSpeed = Math.abs(p.N * p.pitch * Math.sin(a) * ad);
        cur = rhs(a, ad);
        Wsp += 0.5 * (rOld.d.Fs + cur.d.Fs) * p.pitch * Math.cos(0.5 * (aOld + a)) * -(a - aOld);
        Wfr += 0.5 * (Math.abs(rOld.Qf) + Math.abs(cur.Qf)) * Math.abs(a - aOld);
        if (!opts.quick) recordNow(cur);
        impactRes = impact(S, a, ad, Fscale);
        const st = impactRes.st;
        if (st.worst.margin < minMargin) { minMargin = st.worst.margin; minWhat = Object.assign({ phase: "latch impact" }, st.worst); }
        if (st.maxPin > peakPin) { peakPin = st.maxPin; peakPinName = st.maxPinName; }
        if (st.maxSig > peakSig) peakSig = st.maxSig;
        peakFstop = impactRes.Fstop;
        Wst = 0.5 * genMass(S.bodies, a, p, S).M * ad * ad;      // kinetic energy absorbed by the latch
        if (!opts.quick) {
          H.t.push(t + 1e-4); H.a.push(a); H.ad.push(0); H.L.push(p.N * p.pitch * Math.cos(a)); H.v.push(0);
          H.Fs.push(impactRes.Fstop - impactRes.Fpeak); H.Fstop.push(impactRes.Fstop); H.NB.push(impactRes.res.NB); H.Qf.push(0);
          H.KE.push(0); H.Wsp.push(Wsp); H.Wfr.push(Wfr); H.Wst.push(Wst); H.PE.push(gravityPE(S, a) - PE0);
          H.margin.push(st.worst.margin); H.maxPin.push(st.maxPin); H.att.push(quatToEulerDeg(q)); H.wbus.push([0, 0, 0]);
          H.resid.push(impactRes.res.resid); H.stuck.push(0); H.pins.push(S.joints.map((j) => st.pinLoad[j] || 0));
          H.rc.push(p.env === "orbit" ? tabAt(S.otab, a).rc : [0, 0, 0]);
        }
        if (p.env === "orbit") { const T = tabAt(S.otab, a); q = quatStep(q, [-T.g[0] * ad, -T.g[1] * ad, -T.g[2] * ad], f * dtStep); }
        break;
      }
      cur = last || rhs(a, ad);          // FSAL: the 7th stage is the new state
      const powSp = 0.5 * (rOld.d.Fs + cur.d.Fs) * p.pitch * Math.cos(0.5 * (aOld + a)) * -(a - aOld);
      Wsp += powSp;
      Wfr += 0.5 * (Math.abs(rOld.Qf) + Math.abs(cur.Qf)) * Math.abs(a - aOld);
      Wst += 0.5 * (rOld.d.Fstop + cur.d.Fstop) * p.pitch * Math.cos(0.5 * (aOld + a)) * (a - aOld);
      if (!cur.stuck) maxResid = Math.max(maxResid, Math.abs(cur.res.resid) / (Math.abs(cur.d.Fs) + 1e-9));
      { const qs = cur.d.Fs * p.pitch * Math.cos(a); if (qs > 0 && !cur.stuck) maxPhi = Math.max(maxPhi, Math.abs(cur.Qf) / qs); }
      if (cur.jam) jammed = true;
      // body attitude (orbit): integrate omega = -g * ad (body frame)
      if (p.env === "orbit") {
        const T = tabAt(S.otab, a);
        const w = [-T.g[0] * ad, -T.g[1] * ad, -T.g[2] * ad];
        q = quatStep(q, w, dtStep);
      }
      if (!cur.stuck) started = true;
      if (startOK === null) startOK = !cur.stuck || started;
      const st = strength(S, a, cur.res);
      if (st.worst.margin < minMargin) { minMargin = st.worst.margin; minWhat = st.worst; }
      if (st.maxPin > peakPin) { peakPin = st.maxPin; peakPinName = st.maxPinName; }
      if (st.maxSig > peakSig) peakSig = st.maxSig;
      if (cur.d.Fstop > peakFstop) peakFstop = cur.d.Fstop;
      if (t - lastRec >= rec) { if (!opts.quick) recordNow(cur); lastRec = t; }
      // termination
      if (cur.stuck) stuckFor += dtStep; else stuckFor = 0;
      if (!latched && stuckFor > 0.5) break;                 // stalled or never started
      if (!latched && opts.tooSlowAt && t > opts.tooSlowAt) { tooSlow = true; break; }
      if (opts.onProgress && steps % 500 === 0) opts.onProgress(Math.min(0.99, (p.alpha_stow_deg * Math.PI / 180 - a) / (p.alpha_stow_deg * Math.PI / 180 - af)));
    }
    if (!opts.quick && !latched) recordNow(cur);
    const deployed = latched;
    if (!deployed && t >= tMax - 1e-9) tooSlow = true;
    const stallDeg = deployed || tooSlow ? null : a * 180 / Math.PI;
    const neverStarted = !deployed && Math.abs(a - p.alpha_stow_deg * Math.PI / 180) < 1e-6;
    const outcome = deployed ? (opts.tooSlowAt && latchT > opts.tooSlowAt ? "too_slow" : "deployed") : neverStarted ? "never_started" : tooSlow ? "too_slow" : (jammed ? "jammed" : "stalled");
    const ob = observe(S, a, ad);
    const att = quatToEulerDeg(q);
    const sp1 = spinState(S, a, 0);
    const spin = sp0 ? { w0: sp0.w.map((x) => x * 180 / Math.PI), w1: sp1.w.map((x) => x * 180 / Math.PI), released: sp0.V - sp1.V,
      rate0: Math.hypot(...sp0.w) * 180 / Math.PI, rate1: Math.hypot(...sp1.w) * 180 / Math.PI } : null;
    return {
      spin,
      p, H, deployed, neverStarted, stallDeg, tooSlow, outcome, maxPhi, jammed, stopDeg: a * 180 / Math.PI, latchT, latchSpeed, latchAdot, tEnd: t, steps, rejects,
      minMargin, minWhat, peakPin, peakPinName, peakSig, peakFstop, maxResid, impact: impactRes ? { comp: impactRes.comp, Fpeak: impactRes.Fpeak, Fstop: impactRes.Fstop, vB: impactRes.vB, meff: impactRes.meff, worst: impactRes.st.worst, maxPin: impactRes.st.maxPin, maxPinName: impactRes.st.maxPinName, pinLoad: impactRes.st.pinLoad } : null,
      attitudeDeg: att, finalL: ob.L, Wsp, Wfr, Wst, joints: S.joints,
      mass: massReport(p, a),
    };
  }
  function quatStep(q, w, dt) {
    const wn = Math.hypot(w[0], w[1], w[2]);
    if (wn * dt < 1e-15) return q;
    const th = wn * dt / 2, s = Math.sin(th) / wn, dq = [Math.cos(th), w[0] * s, w[1] * s, w[2] * s];
    const r = [q[0] * dq[0] - q[1] * dq[1] - q[2] * dq[2] - q[3] * dq[3],
      q[0] * dq[1] + q[1] * dq[0] + q[2] * dq[3] - q[3] * dq[2],
      q[0] * dq[2] - q[1] * dq[3] + q[2] * dq[0] + q[3] * dq[1],
      q[0] * dq[3] + q[1] * dq[2] - q[2] * dq[1] + q[3] * dq[0]];
    const n = Math.hypot(r[0], r[1], r[2], r[3]);
    return r.map((x) => x / n);
  }
  function quatToEulerDeg(q) {   // body x, y, z rotation (small-angle friendly: rotation vector)
    const s = Math.hypot(q[1], q[2], q[3]);
    if (s < 1e-15) return [0, 0, 0];
    const ang = 2 * Math.atan2(s, q[0]);
    return [q[1] / s * ang * 180 / Math.PI, q[2] / s * ang * 180 / Math.PI, q[3] / s * ang * 180 / Math.PI];
  }

  // ------------------------------------------------------------- mass report (inertial points)
  function massReport(p, a, withBody) {
    const bodies = build(p), o = {}, hasBody = withBody || p.env === "orbit";
    const groups = { links: 0, pins: 0, top: 0, slider: 0, body: hasBody ? p.base_kg : 0 };
    const pl = linkPlate(p), mp = pinMass(p);
    groups.links = 2 * p.N * pl.m;
    groups.pins = (3 * p.N + 2) * mp;
    groups.top = p.top_kg; groups.slider = p.slider_kg + p.spring_kg;
    // system (or deployable) CM and inertia in the body frame B
    const pts = [];
    for (const b of bodies) { kin(b, a, p, o); pts.push({ m: b.m, r: toB(p, o.u, o.v, b.w), I: bodyInertiaB(b, a), name: b.name }); }
    if (hasBody) pts.push({ m: p.base_kg, r: [0, 0, 0], I: [[p.base_kg * (p.bus_dims[1] ** 2 + p.bus_dims[2] ** 2) / 12, 0, 0], [0, p.base_kg * (p.bus_dims[0] ** 2 + p.bus_dims[2] ** 2) / 12, 0], [0, 0, p.base_kg * (p.bus_dims[0] ** 2 + p.bus_dims[1] ** 2) / 12]], name: "body" });
    // pin A sits on the base
    pts.push({ m: mp, r: toB(p, 0, 0, 0), I: [[0, 0, 0], [0, 0, 0], [0, 0, 0]], name: "pinA" });
    let M = 0, rc = [0, 0, 0];
    for (const q of pts) { M += q.m; for (let i = 0; i < 3; i++) rc[i] += q.m * q.r[i]; }
    for (let i = 0; i < 3; i++) rc[i] /= M;
    const I = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    for (const q of pts) {
      const d = [q.r[0] - rc[0], q.r[1] - rc[1], q.r[2] - rc[2]], dd = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
      for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) I[i][j] += q.I[i][j] + q.m * ((i === j ? dd : 0) - d[i] * d[j]);
    }
    return { M, rc, I, groups, plate: pl, pin: mp, points: pts.map((q) => ({ name: q.name, m: q.m, r: q.r })) };
  }

  /* Mass properties along the travel (body included), for the inertia charts and the 3D ellipsoid. */
  function massTrack(p, n) {
    n = n || 40;
    const a0 = p.alpha_stow_deg * Math.PI / 180, af = p.alpha_final_deg * Math.PI / 180, out = [];
    for (let i = 0; i <= n; i++) {
      const a = a0 + (af - a0) * i / n, r = massReport(p, a, true), e = eigSym3(r.I);
      // boom-only CM (everything that deploys)
      let mb = 0; const cb = [0, 0, 0];
      for (const q of r.points) if (q.name !== "body") { mb += q.m; for (let k = 0; k < 3; k++) cb[k] += q.m * q.r[k]; }
      for (let k = 0; k < 3; k++) cb[k] /= mb;
      out.push({ a, deg: a * 180 / Math.PI, L: p.N * p.pitch * Math.cos(a), M: r.M, rc: r.rc, I: r.I, eig: e, boomM: mb, boomC: cb });
    }
    return out;
  }

  // eigen-decomposition of a symmetric 3x3 (Jacobi), for the inertia ellipsoid
  function eigSym3(A) {
    const a = A.map((r) => r.slice()), V = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    for (let sweepI = 0; sweepI < 50; sweepI++) {
      let off = Math.abs(a[0][1]) + Math.abs(a[0][2]) + Math.abs(a[1][2]);
      if (off < 1e-18) break;
      for (const [pI, qI] of [[0, 1], [0, 2], [1, 2]]) {
        if (Math.abs(a[pI][qI]) < 1e-20) continue;
        const th = 0.5 * Math.atan2(2 * a[pI][qI], a[qI][qI] - a[pI][pI]), c = Math.cos(th), s = Math.sin(th);
        for (let k = 0; k < 3; k++) { const x = a[k][pI], y = a[k][qI]; a[k][pI] = c * x - s * y; a[k][qI] = s * x + c * y; }
        for (let k = 0; k < 3; k++) { const x = a[pI][k], y = a[qI][k]; a[pI][k] = c * x - s * y; a[qI][k] = s * x + c * y; }
        for (let k = 0; k < 3; k++) { const x = V[k][pI], y = V[k][qI]; V[k][pI] = c * x - s * y; V[k][qI] = s * x + c * y; }
      }
    }
    return { vals: [a[0][0], a[1][1], a[2][2]], vecs: V };
  }

  // ------------------------------------------------------------- latch speed limit from strength
  /* Speed of the top section at the latch that brings the weakest part to its allowable (FS applied).
   * Impact runs: start just above the final angle at a given speed, no spring, no friction. */
  function deriveLatchLimit(p0) {
    const p = finalize(Object.assign({}, p0));
    const S = makeModel(p);
    const af = p.alpha_final_deg * Math.PI / 180, k = p.N * p.pitch * Math.sin(af);
    const marginAt = (v) => impact(S, af, -v / k, 1 + p.spring_tol).st.worst.margin;
    let lo = 0, hi = 20;
    if (marginAt(0) < 0) return 0;
    if (marginAt(hi) > 0) return hi;
    for (let i = 0; i < 50; i++) { const mid = 0.5 * (lo + hi); if (marginAt(mid) > 0) lo = mid; else hi = mid; }
    return lo;
  }

  // ------------------------------------------------------------- motorization margins (ECSS Rev.2 and NASA-STD-5017B)
  /* Per angle along the full stroke, from (near) rest, so kinetic energy is not counted (ECSS 4.7.5.3.1f):
   *   Qs  minimum available spring drive (spring at -tol), FR friction, HY hysteresis, HA harness, TL gravity load
   *   ECSS-E-ST-33-01C Rev.2 4.7.5.3.1d:  required = 2 (1.1 I + 3 FR + 3 HY + 3 HA) + 1.25 TL, theoretical factors;
   *     friction, hysteresis and harness factors drop to 1.5 only with measurements from an approved test (4.7.5.3.1c);
   *     spring output derated by 0.8 without ageing data (4.7.5.3.2e).  I = 0: no acceleration is specified.
   *   NASA-STD-5017B Eq. 4-1: TM = Tavail / (FSv (FR + HY + HA) + FSf TL + FSa Ta) - 1, Table 1 factors by data source.
   * Friction is taken at the worst case of the friction band (mu_hi, ECSS 4.7.5.3.1b) and also reported at nominal.
   * Gravity only appears in ground-test environments (a separate test case, not the flight margin).
   * In orbit, pin loads come from the spring itself, so friction is a fraction phi of the drive (geometry and mu). */
  const NASA_FS = { analysis: [3.0, 1.5, 1.25], test: [2.5, 1.35, 1.15], flight: [2.0, 1.25, 1.1] };
  function motorization(p, nPts, opts) {
    opts = opts || {};
    const n = nPts || 40;
    const a0 = p.alpha_stow_deg * Math.PI / 180, af = p.alpha_final_deg * Math.PI / 180, l = p.pitch;
    const ks = p.ecss_ks > 0 ? p.ecss_ks : 0.8, kf = p.fric_measured ? 1.5 : 3.0;
    const [FSv, FSf] = NASA_FS[p.nasa_level] || NASA_FS.analysis;
    const ratio = p.mu_slot / Math.max(p.mu_pin, 1e-12), rs = p.mu_pin_s / Math.max(p.mu_pin, 1e-12);
    const muW = opts.nominal ? p.mu_pin : Math.max(p.mu_hi || p.mu_pin, p.mu_pin);
    const pw = finalize(Object.assign({}, p, { mu_pin: muW, mu_pin_s: muW * rs, mu_slot: muW * ratio, mu_slot_s: muW * ratio * rs }));
    const Sw = makeModel(pw), Sn = muW === p.mu_pin ? Sw : makeModel(p);
    const Fscale = 1 - p.spring_tol, o = {};
    let worst = { ecss: Infinity, nasa: Infinity, atE: null, atN: null }, phiMax = 0, phiAt = null, phiNomMax = 0;
    const rows = [];
    const fricAt = (S, a) => {
      S.fr = null; S.dir = -1;
      let r = accel(S, a, -2e-5, false, Fscale);
      for (let k = 0; k < 2 && !r.stuck; k++) r = accel(S, a, -2e-5, false, Fscale);
      const lock = r.jam || r.stuck || r.add >= 0;
      return { Qf: Math.abs(r.Qf), lock };
    };
    for (let i = 0; i <= n; i++) {
      const a = a0 + (af - a0) * i / n;
      const Fs = springForce(l * Math.sin(a), p, Fscale), lc = l * Math.cos(a);
      const Qs = Fs * lc;
      let Qg = 0;
      for (const b of Sw.bodies) { kin(b, a, p, o); Qg += b.m * (Sw.g[0] * o.Ju + Sw.g[1] * o.Jv); }
      Qg += offloadQ(Sw, a);
      const TL = Math.max(Qg, 0);
      const fw = fricAt(Sw, a), fn = Sn === Sw ? fw : fricAt(Sn, a);
      const HY = (p.hyst_frac || 0) * Qs, HA = 0;   // harness drag is already inside fw.Qf (frictionQ), same factors as friction
      let mE, mN;
      if (fw.lock || !(Qs > 0)) { mE = -1; mN = -1; }
      else {
        mE = ks * Qs / Math.max(2 * (kf * fw.Qf + kf * HY + kf * HA) + 1.25 * TL, 1e-30) - 1;
        mN = Qs / Math.max(FSv * (fw.Qf + HY + HA) + FSf * TL, 1e-30) - 1;
      }
      const phi = fw.lock ? Infinity : (Qs > 0 ? fw.Qf / Qs : 0), phiN = fn.lock ? Infinity : (Qs > 0 ? fn.Qf / Qs : 0);
      if (phi > phiMax) { phiMax = phi; phiAt = a * 180 / Math.PI; }
      if (phiN > phiNomMax) phiNomMax = phiN;
      rows.push({ deg: a * 180 / Math.PI, Qs, Qf: fw.Qf, QfNom: fn.Qf, Qg, phi, phiNom: phiN, ecss: mE, nasa: mN, margin: mE, lock: fw.lock });
      if (mE < worst.ecss) { worst.ecss = mE; worst.atE = a * 180 / Math.PI; }
      if (mN < worst.nasa) { worst.nasa = mN; worst.atN = a * 180 / Math.PI; }
    }
    return { margin: worst.ecss, atDeg: worst.atE, ecss: worst.ecss, nasa: worst.nasa, atN: worst.atN, phiMax, phiAt, phiNomMax,
      kf, ks, FSv, FSf, muWorst: muW, nasaLevel: p.nasa_level || "analysis", rows,
      // spring multiple needed to pass (friction scales with the spring in orbit, so this is only meaningful on the ground)
      allowPhiEcss: ks / (2 * kf), allowPhiNasa: 1 / FSv };
  }

  /* Friction coefficient at which the worst friction share along the stroke reaches phiTarget
   * (1 = the spring can no longer move it at all, in orbit for any spring size). */
  function muForPhi(p, phiTarget) {
    const ratio = p.mu_slot / Math.max(p.mu_pin, 1e-12), rs = p.mu_pin_s / Math.max(p.mu_pin, 1e-12);
    const phi = (mu) => motorization(finalize(Object.assign({}, p, { mu_pin: mu, mu_pin_s: mu * rs, mu_slot: mu * ratio, mu_slot_s: mu * ratio * rs, mu_hi: mu })), 12).phiMax;
    let lo = 1e-3, hi = 1.0;
    if (phi(hi) < phiTarget) return hi;
    for (let i = 0; i < 16; i++) { const mid = Math.sqrt(lo * hi); if (phi(mid) < phiTarget) lo = mid; else hi = mid; }
    return lo;
  }

  /* Friction coefficient (pins and slot scaled together) at which the motorization margin reaches zero. */
  function muForMotorization(p) {
    const ratio = p.mu_slot / Math.max(p.mu_pin, 1e-12);
    const m = (mu) => motorization(finalize(Object.assign({}, p, { mu_pin: mu, mu_pin_s: mu, mu_slot: mu * ratio, mu_slot_s: mu * ratio, mu_hi: mu })), 12).margin;
    if (m(1e-4) < 0) return 0;
    let lo = 1e-4, hi = Math.max(p.mu_pin, 0.01);
    if (m(hi) >= 0) return hi;
    for (let i = 0; i < 14; i++) { const mid = Math.sqrt(lo * hi); if (m(mid) >= 0) lo = mid; else hi = mid; }
    return lo;
  }

  /* Friction coefficient (pins and slot scaled together, static = kinetic) at which the linkage locks
   * somewhere along the stroke when started from rest with the nominal spring. In orbit this does not depend
   * on the spring size. */
  function lockMu(p, nPts) {
    const n = nPts || 12, a0 = p.alpha_stow_deg * Math.PI / 180, af = p.alpha_final_deg * Math.PI / 180;
    const ratio = p.mu_slot / Math.max(p.mu_pin, 1e-12);
    const locks = (mu) => {
      const q = finalize(Object.assign({}, p, { mu_pin: mu, mu_pin_s: mu, mu_slot: mu * ratio, mu_slot_s: mu * ratio }));
      const S = makeModel(q);
      for (let i = 0; i <= n; i++) {
        const a = a0 + (af - a0) * i / n;
        S.fr = null; S.dir = -1;
        let r = accel(S, a, -1e-6, false, 1);
        for (let k = 0; k < 2 && !r.stuck; k++) r = accel(S, a, -1e-6, false, 1);
        if (r.stuck || r.add > 0) return a * 180 / Math.PI;
      }
      return null;
    };
    if (locks(0) !== null) return { mu: 0, atDeg: locks(0) };
    let lo = 0, hi = 0.5, at = locks(hi);
    while (at === null && hi < 4) { lo = hi; hi *= 2; at = locks(hi); }
    if (at === null) return { mu: Infinity, atDeg: null };
    for (let i = 0; i < 18; i++) { const mid = 0.5 * (lo + hi), w = locks(mid); if (w === null) lo = mid; else { hi = mid; at = w; } }
    return { mu: hi, atDeg: at };
  }

  // ------------------------------------------------------------- spring sizer and Monte Carlo
  /* One spring force, evaluated at both ends of its tolerance band:
   *  weak end (1 - tol): must start, must not stall, must latch within t_deploy_max
   *  strong end (1 + tol): latch speed within the limit, no part over its allowable (latch impact included) */
  function sizerPoint(p, F, vlim) {
    const fric = (mu) => { const k = mu / Math.max(p.mu_pin, 1e-12); return { mu_pin: p.mu_pin * k, mu_pin_s: p.mu_pin_s * k, mu_slot: p.mu_slot * k, mu_slot_s: p.mu_slot_s * k }; };
    const qLo = finalize(Object.assign({}, p, { spring_F: F }, fric(Math.max(p.mu_hi, p.mu_pin))));     // weak end: high friction
    const qHi = finalize(Object.assign({}, p, { spring_F: F }, fric(Math.min(p.mu_lo, p.mu_pin))));     // strong end: low friction
    const tm = Math.max(p.t_max, 1.02 * p.t_deploy_max);
    const lo = simulate(qLo, { quick: true, Fscale: 1 - p.spring_tol, tooSlowAt: p.t_deploy_max, t_max: tm });
    const hi = simulate(qHi, { quick: true, Fscale: 1 + p.spring_tol, tooSlowAt: p.t_deploy_max, t_max: tm });
    const weakOK = lo.deployed && lo.latchT <= p.t_deploy_max;
    const strongOK = hi.deployed && (hi.latchSpeed || 0) <= vlim * (1 + 1e-9) && hi.minMargin >= 0;
    return {
      F, deployLo: lo.deployed, tLo: lo.latchT, stallLo: lo.stallDeg, neverLo: lo.neverStarted, slowLo: lo.tooSlow, stopLo: lo.stopDeg,
      deployHi: hi.deployed, tHi: hi.latchT, vHi: hi.latchSpeed, adHi: hi.latchAdot, marginHi: hi.minMargin, whatHi: hi.minWhat,
      vLo: lo.latchSpeed, marginLo: lo.minMargin, steps: lo.steps + hi.steps, weakOK, strongOK, ok: weakOK && strongOK,
    };
  }

  /* Stop stiffness (N/m at pin B) that keeps the latch impact of a given run inside the allowables. */
  function stopKFor(p, adLatch, Fscale) {
    const af = p.alpha_final_deg * Math.PI / 180;
    const marginAt = (k) => { const q = finalize(Object.assign({}, p, { stop_k: k })); return impact(makeModel(q), af, adLatch, Fscale).st.worst.margin; };
    let lo = 1, hi = p.stop_k;
    if (marginAt(hi) >= 0) return hi;
    if (marginAt(lo) < 0) return 0;
    for (let i = 0; i < 40; i++) { const mid = Math.sqrt(lo * hi); if (marginAt(mid) >= 0) lo = mid; else hi = mid; }
    return lo;
  }

  /* Combine grid points (and refinements) into the window: the weakest spring that always deploys in time,
   * the strongest that never overloads the latch, the recommended value between them (geometric centre),
   * and, when there is no window, what latch stiffness would open one. */
  function sizerSummary(p, rows, vlim) {
    rows = rows.slice().sort((x, y) => x.F - y.F);
    const weak = rows.filter((r) => r.weakOK), strong = rows.filter((r) => r.strongOK);
    const Fmin = weak.length ? weak[0].F : null;
    const Fmax = strong.length ? strong[strong.length - 1].F : null;
    let window = null, recommended = null, fix = null;
    if (Fmin !== null && Fmax !== null && Fmin <= Fmax) { window = [Fmin, Fmax]; recommended = Math.sqrt(Fmin * Fmax); }
    else if (Fmin !== null) recommended = Fmin;            // gentlest spring that still deploys every time
    // no window, or a thin one: what latch stiffness lets a spring 3x the weakest reliable one pass at its strong end
    if (Fmin !== null && (!window || Fmax / Fmin < 1.5)) {
      const target = 3 * Fmin, cands = rows.filter((r) => r.deployHi && r.adHi);
      const r = cands.length ? cands.reduce((a, c) => Math.abs(Math.log(c.F / target)) < Math.abs(Math.log(a.F / target)) ? c : a) : null;
      const kNeed = r ? stopKFor(p, r.adHi, 1 + p.spring_tol) : null;
      fix = { kind: "latch", F: r ? r.F : null, Fmin, vHi: weak[0].vHi, marginHi: weak[0].marginHi, stopKNeed: kNeed, stopKNow: p.stop_k, thin: !!window };
    }
    return { rows, vlim, Fmin, Fmax, window, recommended, fix };
  }

  // brackets between neighbouring grid points that change verdict: refine by log-bisection
  function sizerBrackets(rows) {
    rows = rows.slice().sort((x, y) => x.F - y.F);
    const out = [];
    for (let i = 0; i + 1 < rows.length; i++) {
      if (rows[i].weakOK !== rows[i + 1].weakOK) out.push({ key: "weakOK", lo: rows[i], hi: rows[i + 1] });
      if (rows[i].strongOK !== rows[i + 1].strongOK) out.push({ key: "strongOK", lo: rows[i], hi: rows[i + 1] });
    }
    return out;
  }

  /* Grid of spring forces to test, centred on estimates from one pilot run: deploy time goes as F^-1/2 and
   * latch speed as F^1/2 when friction scales with the spring (orbit, horizontal bench). */
  function sizerGrid(p, n, vlim) {
    n = n || 12;
    const F0 = p.spring_F > 0 ? p.spring_F : 0.1;
    const r = simulate(finalize(Object.assign({}, p, { spring_F: F0 })), { quick: true, t_max: Math.max(p.t_max, 1.02 * p.t_deploy_max) });
    let lo, hi;
    if (r.deployed) {
      const fT = F0 * Math.pow(r.latchT / p.t_deploy_max, 2) / (1 - p.spring_tol);
      const fV = F0 * Math.pow(vlim / Math.max(r.latchSpeed, 1e-9), 2) / (1 + p.spring_tol);
      lo = 0.3 * Math.min(fT, fV); hi = 3.5 * Math.max(fT, fV);
    } else { lo = F0; hi = F0 * 1000; }
    lo = Math.max(lo, 1e-4); if (hi < 4 * lo) hi = 4 * lo;
    const out = [];
    for (let i = 0; i < n; i++) out.push(+(lo * Math.pow(hi / lo, i / (n - 1))).toPrecision(3));
    return out;
  }

  function sizer(p, forces, onProgress, refine) {
    const vlim = p.latch_v_limit > 0 ? p.latch_v_limit : deriveLatchLimit(p);
    if (!forces) forces = sizerGrid(p, 10, vlim);
    const rows = [];
    forces.forEach((F, i) => { rows.push(sizerPoint(p, F, vlim)); if (onProgress) onProgress((i + 1) / forces.length); });
    const nref = refine === undefined ? 5 : refine;
    for (const b of sizerBrackets(rows)) {
      let lo = b.lo, hi = b.hi;
      for (let k = 0; k < nref; k++) {
        const r = sizerPoint(p, Math.sqrt(lo.F * hi.F), vlim); rows.push(r);
        if (r[b.key] === lo[b.key]) lo = r; else hi = r;
      }
    }
    return sizerSummary(p, rows, vlim);
  }

  function rng(seed) { let s = seed >>> 0 || 1; return () => { s ^= s << 13; s >>>= 0; s ^= s >> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; }; }

  /* One-sided lower confidence bound on reliability after s successes in n independent trials (Clopper-Pearson).
   * With zero failures this is the success-run result (1 - conf)^(1/n): 299 runs for 99% at 95% confidence. */
  function lnBinomCdf(k, n, pr) {       // ln P(X <= k), X ~ Bin(n, pr)
    if (k < 0) return -Infinity; if (k >= n) return 0;
    let lt = n * Math.log1p(-pr), acc = lt;          // term for x = 0
    for (let x = 1; x <= k; x++) { lt += Math.log((n - x + 1) / x) + Math.log(pr) - Math.log1p(-pr); acc = acc + Math.log1p(Math.exp(lt - acc)); }
    return acc;
  }
  function reliabilityLB(n, s, conf) {
    conf = conf || 0.95;
    if (s <= 0) return 0;
    if (s >= n) return Math.pow(1 - conf, 1 / n);
    // find R with P(X >= s | R) = 1 - conf  <=>  P(X <= s-1 | R) = conf
    let lo = 0, hi = 1;
    for (let i = 0; i < 60; i++) { const m = 0.5 * (lo + hi); if (Math.exp(lnBinomCdf(s - 1, n, m)) > conf) lo = m; else hi = m; }
    return 0.5 * (lo + hi);
  }
  function runsNeeded(R, conf) { return Math.ceil(Math.log(1 - (conf || 0.95)) / Math.log(R)); }

  /* Monte Carlo: spring uniform inside its tolerance, friction uniform over the band [mu_lo, mu_hi]
   * (static/sliding ratio kept). Independent samples (plain Monte Carlo) so the success-run statistics hold. */
  function mcSample(p, r) {
    const f = 1 + p.spring_tol * (2 * r() - 1);
    const mu = p.mu_lo + (p.mu_hi - p.mu_lo) * r(), k = mu / Math.max(p.mu_pin, 1e-12);
    return { f, over: { mu_pin: mu, mu_slot: p.mu_slot * k, mu_pin_s: p.mu_pin_s * k, mu_slot_s: p.mu_slot_s * k } };
  }
  function monteCarlo(p, n, seed, onProgress) {
    n = n || 300; seed = seed || 12345;
    const r = rng(seed), vlim = p.latch_v_limit > 0 ? p.latch_v_limit : deriveLatchLimit(p);
    let ok = 0, dep = 0; const runs = [];
    for (let i = 0; i < n; i++) {
      const smp = mcSample(p, r), q = finalize(Object.assign({}, p, smp.over));
      const res = simulate(q, { quick: true, Fscale: smp.f, tooSlowAt: p.t_deploy_max, t_max: Math.max(p.t_max, 1.02 * p.t_deploy_max) });
      const inTime = res.deployed && res.latchT <= p.t_deploy_max;
      const pass = inTime && (res.latchSpeed || 0) <= vlim && res.minMargin >= 0;
      if (inTime) dep++; if (pass) ok++;
      runs.push({ f: smp.f, mu: smp.over.mu_pin, outcome: res.outcome, t: res.latchT, v: res.latchSpeed, margin: res.minMargin });
      if (onProgress && i % 5 === 0) onProgress((i + 1) / n);
    }
    return { n, seed, deployed: dep / n, pass: ok / n, relDeploy95: reliabilityLB(n, dep), relPass95: reliabilityLB(n, ok), runs, vlim };
  }

  const API = { DEFAULTS, PRESETS, SOLAR_CELLS, spinState, shardLayout, solarEstimate, MATERIALS, PIN_MATERIALS, CAP_MATERIALS, JOINTS, capMass, pinSpan, pinBend, stowLength, stowInfo, kickForce, kickNeeded, params, finalize, linkPlate, pinMass, build, kin, jointPos, jointNames,
    genMass, genMassGround, orbitTerms, orbitTable, tabAt, springForce, makeModel, sweep, accel, strength, simulate, massReport, massTrack, eigSym3,
    deriveLatchLimit, impact, motorization, muForMotorization, muForPhi, lockMu, sizer, sizerPoint, sizerSummary, sizerGrid, sizerBrackets, stopKFor, monteCarlo, mcSample, reliabilityLB, runsNeeded, rng, derivedStopK, NASA_FS, toB, G0 };
  if (typeof module !== "undefined" && module.exports) module.exports = API;
  root.DeployLab = API;
})(typeof self !== "undefined" ? self : this);
