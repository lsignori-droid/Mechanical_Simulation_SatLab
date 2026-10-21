/* ggsim-lite: JavaScript port of ggsim (CMU 18-873 boom team) for the side-pocket pantograph.
   Deployed boom, fixed shape: gravity gradient + drag (flat boxes) + residual dipole + magnetorquer PD.
   Mirrors ggsim/src/ggsim: pantograph.py, massprops.py, dynamics.py, control.py, environment.py,
   outcomes.py, structures.py, linear.py and studies/side_pantograph.py build(). */
(function (root) {
  "use strict";
  const MU = 3.986004418e14, RE = 6378.137e3, WE = 7.2921159e-5, M_EARTH = 7.690e22, G0 = 9.80665;
  const MATERIALS = {
    Al6061: { rho: 2700, E: 68.9e9, sy: 276e6 },
    Ti6Al4V: { rho: 4430, E: 113.8e9, sy: 880e6 },
    steel: { rho: 7850, E: 200e9, sy: 350e6 },
    CFRP: { rho: 1550, E: 70e9, sy: 600e6 },
  };
  // NRLMSIS 2.1 band means, same table as ggsim screening.py (250-950 km)
  const ALT_KM = [250, 300, 350, 400, 450, 500, 550, 600, 650, 700, 750, 800, 850, 900, 950];
  const RHO = {
    low: [3.154e-11, 7.911e-12, 2.300e-12, 7.322e-13, 2.506e-13, 9.278e-14, 3.812e-14, 1.794e-14, 9.843e-15, 6.196e-15, 4.315e-15, 3.204e-15, 2.473e-15, 1.954e-15, 1.569e-15],
    nominal: [7.916e-11, 2.785e-11, 1.104e-11, 4.710e-12, 2.112e-12, 9.837e-13, 4.732e-13, 2.349e-13, 1.207e-13, 6.454e-14, 3.620e-14, 2.147e-14, 1.354e-14, 9.098e-15, 6.483e-15],
    high: [1.560e-10, 6.598e-11, 3.075e-11, 1.524e-11, 7.875e-12, 4.202e-12, 2.300e-12, 1.286e-12, 7.334e-13, 4.261e-13, 2.522e-13, 1.523e-13, 9.395e-14, 5.935e-14, 3.850e-14],
  };

  // ---------------------------------------------------------------- defaults (every lever)
  const DEFAULTS = {
    // geometry (team: pocket; assumed: the rest)
    pocket_h_mm: 200, pocket_w_mm: 100, pocket_d_mm: 10, wall_clear_mm: 1.0,
    envelope_h_mm: 227, top_h_mm: 20,
    stages: 12, link_len_mm: 96, link_w_mm: 6, stack_mm: 4, hardware_mm: 1.0,
    pin_d_mm: 2.0, pin_mass_g: 0.5, alpha_final_deg: 10, material: "Al6061", stow_clear_mm: 0.5,
    // masses
    body_kg: 2.5, top_kg: 0.6, body_cg_dz_cm: 0,
    // orbit and environment
    alt_km: 550, inc_deg: 51.6, density_case: "nominal", cd: 2.2, drag_area: "links", res_dipole: 0.01,
    // tilted dipole, IGRF-14 2025.0 (the Python model defaults to the full IGRF-14 field)
    dipole_tilt_deg: 9.21, dipole_lon_deg: -72.76, m_earth: 7.690e22,
    // control
    mtq_on: true, m_max: 0.2, kp_mult: 2.0, kd_mult: 4.0,
    // initial condition and run
    init_pitch_deg: 15, init_roll_deg: 15, init_rate_degps: 0.05, orbits: 8, eval_from_orbit: 3,
    // requirements
    theta_req_deg: 10, p_req: 0.95, max_mass_kg: 4.0, ground_factor: 1.5, fos: 2.0,
    launch_g: 20, min_link_t_mm: 0.8, min_pin_d_mm: 1.5,
  };

  // ---------------------------------------------------------------- small linear algebra
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const norm = (a) => Math.sqrt(dot(a, a));
  const scale = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
  const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
  const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const mv = (M, v) => [M[0][0] * v[0] + M[0][1] * v[1] + M[0][2] * v[2], M[1][0] * v[0] + M[1][1] * v[1] + M[1][2] * v[2], M[2][0] * v[0] + M[2][1] * v[1] + M[2][2] * v[2]];
  const mtv = (M, v) => [M[0][0] * v[0] + M[1][0] * v[1] + M[2][0] * v[2], M[0][1] * v[0] + M[1][1] * v[1] + M[2][1] * v[2], M[0][2] * v[0] + M[1][2] * v[1] + M[2][2] * v[2]];
  const T = (M) => [[M[0][0], M[1][0], M[2][0]], [M[0][1], M[1][1], M[2][1]], [M[0][2], M[1][2], M[2][2]]];
  const mm3 = (A, B) => { const C = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]; for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) C[i][j] = A[i][0] * B[0][j] + A[i][1] * B[1][j] + A[i][2] * B[2][j]; return C; };
  const zeros3 = () => [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  function inv3(M) {
    const [a, b, c] = M[0], [d, e, f] = M[1], [g, h, i] = M[2];
    const A = e * i - f * h, B = -(d * i - f * g), C = d * h - e * g;
    const det = a * A + b * B + c * C;
    return [[A / det, -(b * i - c * h) / det, (b * f - c * e) / det], [B / det, (a * i - c * g) / det, -(a * f - c * d) / det], [C / det, -(a * h - b * g) / det, (a * e - b * d) / det]];
  }
  function rot(axis, ang) {
    const c = Math.cos(ang), s = Math.sin(ang);
    if (axis === 0) return [[1, 0, 0], [0, c, s], [0, -s, c]];
    if (axis === 1) return [[c, 0, -s], [0, 1, 0], [s, 0, c]];
    return [[c, s, 0], [-s, c, 0], [0, 0, 1]];
  }
  function qToDcm(q) {
    const n = Math.hypot(q[0], q[1], q[2], q[3]);
    const w = q[0] / n, x = q[1] / n, y = q[2] / n, z = q[3] / n;
    return [[1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
      [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
      [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)]];
  }
  function dcmToQ(C) {
    const tr = C[0][0] + C[1][1] + C[2][2];
    const K = [tr, C[0][0], C[1][1], C[2][2]];
    let i = 0; for (let k = 1; k < 4; k++) if (K[k] > K[i]) i = k;
    let w, x, y, z;
    if (i === 0) { w = 0.5 * Math.sqrt(1 + tr); x = (C[2][1] - C[1][2]) / (4 * w); y = (C[0][2] - C[2][0]) / (4 * w); z = (C[1][0] - C[0][1]) / (4 * w); }
    else if (i === 1) { x = 0.5 * Math.sqrt(1 + 2 * C[0][0] - tr); w = (C[2][1] - C[1][2]) / (4 * x); y = (C[0][1] + C[1][0]) / (4 * x); z = (C[0][2] + C[2][0]) / (4 * x); }
    else if (i === 2) { y = 0.5 * Math.sqrt(1 + 2 * C[1][1] - tr); w = (C[0][2] - C[2][0]) / (4 * y); x = (C[0][1] + C[1][0]) / (4 * y); z = (C[1][2] + C[2][1]) / (4 * y); }
    else { z = 0.5 * Math.sqrt(1 + 2 * C[2][2] - tr); w = (C[1][0] - C[0][1]) / (4 * z); x = (C[0][2] + C[2][0]) / (4 * z); y = (C[1][2] + C[2][1]) / (4 * z); }
    return w >= 0 ? [w, x, y, z] : [-w, -x, -y, -z];
  }
  const qmul = (p, q) => [p[0] * q[0] - p[1] * q[1] - p[2] * q[2] - p[3] * q[3], p[0] * q[1] + p[1] * q[0] + p[2] * q[3] - p[3] * q[2],
    p[0] * q[2] - p[1] * q[3] + p[2] * q[0] + p[3] * q[1], p[0] * q[3] + p[1] * q[2] - p[2] * q[1] + p[3] * q[0]];
  function lvlh(r, v) {
    const rn = norm(r); const z = scale(r, -1 / rn);
    const h = cross(r, v); const y = scale(h, -1 / norm(h));
    const x = cross(y, z);
    return [[x[0], y[0], z[0]], [x[1], y[1], z[1]], [x[2], y[2], z[2]]];  // C_IL (columns)
  }
  function rhoAt(alt, c) {
    const L = RHO[c].map(Math.log);
    if (alt <= ALT_KM[0]) return Math.exp(L[0]);
    if (alt >= ALT_KM[ALT_KM.length - 1]) return Math.exp(L[L.length - 1]);
    let k = 0; while (ALT_KM[k + 1] < alt) k++;
    const f = (alt - ALT_KM[k]) / (ALT_KM[k + 1] - ALT_KM[k]);
    return Math.exp(L[k] + f * (L[k + 1] - L[k]));
  }

  // ---------------------------------------------------------------- geometry + mass model
  function build(p) {
    const P = Object.assign({}, DEFAULTS, p);
    const mat = MATERIALS[P.material];
    const N = Math.round(P.stages), l = P.link_len_mm / 1e3, w = P.link_w_mm / 1e3;
    const t = (P.stack_mm - P.hardware_mm) / 2 / 1e3;
    const Hp = P.pocket_h_mm / 1e3, Wp = P.pocket_w_mm / 1e3, Dp = P.pocket_d_mm / 1e3;
    const Henv = P.envelope_h_mm / 1e3, ht = P.top_h_mm / 1e3, hb = Henv - ht;
    const cosS = Hp / (N * l);
    const feasible = cosS < 1 && t > 0;
    const aS = Math.acos(Math.min(cosS, 1)), aF = P.alpha_final_deg * Math.PI / 180;
    const nPins = 3 * N + 2;
    const mLink = mat.rho * l * w * Math.max(t, 0) + (P.pin_mass_g / 1e3) * nPins / (2 * N);
    const pgMass = mLink * 2 * N;
    const zBody = -Henv / 2 + hb / 2;
    const busC = [0, 0, zBody];                         // geometric center of the main body
    const busM = [0, 0, zBody + P.body_cg_dz_cm / 100];  // its center of mass
    const zRoot = Henv / 2 - ht - Hp;
    const ox = 0.05 - Dp / 2;                            // pantograph axis inside the +X pocket
    const root = [ox, 0, zRoot];
    const R = [[0, -1, 0], [1, 0, 0], [0, 0, 1]];        // scissor plane yawed 90 deg: P-x -> B-y
    const tipDims = [0.1, 0.1, ht], tipOff = [-ox, 0, 0];
    const boxI = (m, a, b, c) => [[m / 12 * (b * b + c * c), 0, 0], [0, m / 12 * (a * a + c * c), 0], [0, 0, m / 12 * (a * a + b * b)]];
    const Ibus = boxI(P.body_kg, 0.1, 0.1, hb), Itip = boxI(P.top_kg, ...tipDims);
    function props(a) {
      const h = l * Math.cos(a);
      const pos = [], m = [], Iown = [];
      pos.push(busM); m.push(P.body_kg); Iown.push(Ibus);
      const eP = [[Math.sin(a), 0, Math.cos(a)], [-Math.sin(a), 0, Math.cos(a)]];
      for (let k = 0; k < N; k++) {
        for (let s = 0; s < 2; s++) {
          const cP = [0, s === 0 ? 0.5 * t : -0.5 * t, (k + 0.5) * h];
          pos.push(add(root, mv(R, cP))); m.push(mLink);
          const e = mv(R, eP[s]); const f = mLink * l * l / 12;
          Iown.push([[f * (1 - e[0] * e[0]), -f * e[0] * e[1], -f * e[0] * e[2]], [-f * e[1] * e[0], f * (1 - e[1] * e[1]), -f * e[1] * e[2]], [-f * e[2] * e[0], -f * e[2] * e[1], f * (1 - e[2] * e[2])]]);
        }
      }
      const tipB = add(add(root, mv(R, [0, 0, N * l * Math.cos(a) + ht / 2])), tipOff);
      pos.push(tipB); m.push(P.top_kg); Iown.push(Itip);
      let M = 0, cm = [0, 0, 0];
      for (let i = 0; i < m.length; i++) { M += m[i]; cm = add(cm, scale(pos[i], m[i])); }
      cm = scale(cm, 1 / M);
      const I = zeros3();
      for (let i = 0; i < m.length; i++) {
        const r = sub(pos[i], cm), r2 = dot(r, r);
        for (let a1 = 0; a1 < 3; a1++) for (let b1 = 0; b1 < 3; b1++)
          I[a1][b1] += Iown[i][a1][b1] + m[i] * ((a1 === b1 ? r2 : 0) - r[a1] * r[b1]);
      }
      return { mass: M, cm, I, tip: tipB };
    }
    function dragBoxes(a) {
      const Pp = props(a);
      const z0 = busC[2] + hb / 2, z1 = Pp.tip[2] - ht / 2;
      let wf = l * Math.sin(a) + w * Math.cos(a);
      if (P.drag_area === "links") wf = Math.min(wf, 2 * w / Math.cos(a));
      const out = [[busC, [0.1, 0.1, hb]], [Pp.tip, tipDims]];
      if (z1 > z0) out.push([[root[0], root[1], 0.5 * (z0 + z1)], [2 * t, wf, z1 - z0]]);  // |R| @ [wf, 2t, L]
      return out;
    }
    return { P, mat, N, l, w, t, Hp, Wp, Dp, ht, hb, aS, aF, feasible, mLink, pgMass, busC, root, R, props, dragBoxes,
      totalMass: P.body_kg + P.top_kg + pgMass };
  }

  // ---------------------------------------------------------------- static outputs and checks
  function linear(I, n) {
    const Ix = I[0][0], Iy = I[1][1], Iz = I[2][2];
    const s1 = (Iy - Iz) / Ix, s2 = (Ix - Iz) / Iy, s3 = (Iy - Ix) / Iz;
    const wp = s2 > 0 ? n * Math.sqrt(3 * s2) : NaN;
    const b = (1 + 3 * s1 + s1 * s3) * n * n, c = 4 * s1 * s3 * n ** 4;
    const disc = b * b - 4 * c;
    let wry = [NaN, NaN];
    if (disc >= 0) { const r1 = (-b - Math.sqrt(disc)) / 2, r2 = (-b + Math.sqrt(disc)) / 2; wry = [Math.sqrt(Math.max(-r2, 0)), Math.sqrt(Math.max(-r1, 0))]; }
    const ryOk = s1 * s3 > 0 && 1 + 3 * s1 + s1 * s3 > 4 * Math.sqrt(Math.abs(s1 * s3));
    return { s1, s2, s3, wp, wry, pitchOk: s2 > 0, ryOk };
  }
  function structures(G) {
    const { P, mat, N, l, w, t } = G;
    const d = P.pin_d_mm / 1e3, A = w * t, Iin = t * w ** 3 / 12, Imin = w * t ** 3 / 12;
    const Pload = P.top_kg * G0 * P.ground_factor;
    const at = (a) => {
      const Fs = Pload * N * Math.tan(a);
      const Fperp = Fs * Math.cos(a), Fax = Fs * Math.sin(a), M = Fperp * l / 2;
      const sigma = Fax / A + M * (w / 2) / Iin;
      const Pcr = Math.PI ** 2 * mat.E * Imin / (1.0 * l / 2) ** 2;
      return { Fs, sigma, bm: Fax > 0 ? Pcr / Fax : Infinity, tauC: 2 * Fperp / (Math.PI * d * d / 4), tauB: Fs / (Math.PI * d * d / 4), bear: Math.max(2 * Fperp, Fs) / (d * t) };
    };
    const S = at(G.aS), D = at(G.aF);
    const allow = mat.sy / P.fos, allowT = 0.577 * mat.sy / P.fos;
    const worst = (k) => Math.max(S[k], D[k]);
    const terms = {
      "link bending + axial stress": allow / worst("sigma"), "base pin shear": allowT / worst("tauB"),
      "center pin shear": allowT / worst("tauC"), "pin bearing": allow / worst("bear"), "link buckling": Math.min(S.bm, D.bm) / 2.0,
    };
    let lim = null, sc = Infinity; for (const k in terms) if (terms[k] < sc) { sc = terms[k]; lim = k; }
    return { squeezeStow1g: S.Fs, capacityN: Pload * sc, needN: Pload, limitedBy: lim, launchLockN: P.launch_g * G0 * (P.top_kg + G.pgMass) };
  }
  function dragBalance(G, alt) {
    const a = G.aF, Pp = G.props(a), boxes = G.dragBoxes(a);
    const cps = [], areas = [];
    for (const ax of [0, 1]) {
      let As = 0, Az = 0;
      for (const [c, d] of boxes) { const Ai = ax === 0 ? d[1] * d[2] : d[0] * d[2]; As += Ai; Az += Ai * c[2]; }
      cps.push(Az / As); areas.push(As);
    }
    const cp = (cps[0] + cps[1]) / 2, A = (areas[0] + areas[1]) / 2;
    const r = RE + alt * 1e3, n = Math.sqrt(MU / r ** 3);
    const q = 0.5 * rhoAt(alt, G.P.density_case) * (n * r) ** 2 * G.P.cd;
    const dI = 0.5 * (Pp.I[0][0] + Pp.I[1][1]) - Pp.I[2][2];
    const dz = Pp.cm[2] - cp;
    return { cm: Pp.cm[2], cp, dz, area: A, dragTiltDeg: q * A * dz / (3 * n * n * dI) * 180 / Math.PI };
  }
  function staticReport(p) {
    const G = build(p), P = G.P;
    const r = RE + P.alt_km * 1e3, n = Math.sqrt(MU / r ** 3);
    const Pf = G.props(G.aF), Ps = G.props(G.aS);
    const lin = linear(Pf.I, n);
    const st = structures(G);
    const db = dragBalance(G, P.alt_km);
    const stowW = G.l * Math.sin(G.aS) + G.w * Math.cos(G.aS);
    const depW = G.l * Math.sin(G.aF) + G.w * Math.cos(G.aF);
    const gap = G.N * G.l * (Math.cos(G.aF) - Math.cos(G.aS));
    return {
      G, n, periodMin: 2 * Math.PI / n / 60,
      alphaStowDeg: G.aS * 180 / Math.PI, gapM: gap, pgLenDeployedM: G.N * G.l * Math.cos(G.aF), pgLenStowedM: G.N * G.l * Math.cos(G.aS),
      stowWidthMm: stowW * 1e3, depWidthMm: depW * 1e3, linkTmm: G.t * 1e3, pgMassKg: G.pgMass, totalKg: G.totalMass,
      stowCgCm: Ps.cm.map((x) => x * 100), inertiaRatio: Pf.I[1][1] / Ps.I[1][1],
      Idep: [Pf.I[0][0], Pf.I[1][1], Pf.I[2][2]], lin,
      pitchPeriodMin: 2 * Math.PI / lin.wp / 60,
      stowGapMm: (G.l * Math.cos(G.aS) * Math.sin(G.aS) - G.w) * 1e3,
      forceRatioStow: G.N * Math.tan(G.aS), st, db,
    };
  }

  // ---------------------------------------------------------------- dynamics
  function makeModel(p, yawTargetDeg) {
    const S = staticReport(p), G = S.G, P = G.P;
    const r0 = RE + P.alt_km * 1e3, n = Math.sqrt(MU / r0 ** 3), v0 = n * r0;
    const inc = P.inc_deg * Math.PI / 180;
    const Pv = [1, 0, 0], Qv = [0, Math.cos(inc), Math.sin(inc)];
    const orbit = (tt) => { const u = n * tt; return [add(scale(Pv, r0 * Math.cos(u)), scale(Qv, r0 * Math.sin(u))), add(scale(Pv, -v0 * Math.sin(u)), scale(Qv, v0 * Math.cos(u)))]; };
    const Pf = G.props(G.aF), I = Pf.I, Iinv = inv3(I), cm = Pf.cm;
    const boxes = G.dragBoxes(G.aF);
    const rho = rhoAt(P.alt_km, P.density_case);
    const mres = [P.res_dipole, 0, 0];
    const Kp = [I[0][0], I[1][1], I[2][2]].map((x) => x * (P.kp_mult * n) ** 2);
    const Kd = [I[0][0], I[1][1], I[2][2]].map((x) => x * (P.kd_mult * n));
    const C_TL = mm3(rot(2, yawTargetDeg * Math.PI / 180), rot(0, Math.PI));
    const tilt = P.dipole_tilt_deg * Math.PI / 180, lon0 = P.dipole_lon_deg * Math.PI / 180, ME = P.m_earth;
    function bField(rI, tt) {
      const lon = lon0 + WE * tt;
      const ax = [Math.sin(tilt) * Math.cos(lon), Math.sin(tilt) * Math.sin(lon), Math.cos(tilt)];
      const m = scale(ax, -ME), rr = norm(rI), rh = scale(rI, 1 / rr);
      return scale(sub(scale(rh, 3 * dot(m, rh)), m), 1e-7 / rr ** 3);
    }
    function torques(tt, C_IB, w) {
      const [rI, vI] = orbit(tt);
      const out = {};
      const rB = mtv(C_IB, rI), rr = norm(rB), rh = scale(rB, 1 / rr);
      out.gg = scale(cross(rh, mv(I, rh)), 3 * MU / rr ** 3);
      const wind = sub(vI, cross([0, 0, WE], rI));
      const vw = mtv(C_IB, wind), vn = norm(vw), vh = scale(vw, 1 / vn);
      const q = 0.5 * rho * vn * vn * P.cd;
      let Ta = [0, 0, 0];
      for (const [c, d] of boxes) {
        const area = Math.abs(vh[0]) * d[1] * d[2] + Math.abs(vh[1]) * d[0] * d[2] + Math.abs(vh[2]) * d[0] * d[1];
        Ta = add(Ta, cross(sub(c, cm), scale(vh, -q * area)));
      }
      out.aero = Ta;
      const B = mtv(C_IB, bField(rI, tt));
      out.res = cross(mres, B);
      let mcmd = [0, 0, 0];
      if (P.mtq_on) {
        const C_BL = mtv3(C_IB, lvlh(rI, vI));
        const wrel = sub(w, mv(C_BL, [0, -n, 0]));
        const C_BT = mm3(C_BL, T(C_TL));
        const qe = dcmToQ(T(C_BT));
        const e = [2 * qe[1], 2 * qe[2], 2 * qe[3]];
        const tau = [-Kp[0] * e[0] - Kd[0] * wrel[0], -Kp[1] * e[1] - Kd[1] * wrel[1], -Kp[2] * e[2] - Kd[2] * wrel[2]];
        const b2 = dot(B, B);
        if (b2 > 0) {
          mcmd = scale(cross(B, tau), 1 / b2);
          const pk = Math.max(Math.abs(mcmd[0]), Math.abs(mcmd[1]), Math.abs(mcmd[2]));
          if (pk > P.m_max) mcmd = scale(mcmd, P.m_max / pk);
        }
        out.mtq = cross(mcmd, B);
      }
      return { out, mcmd, rI, vI };
    }
    function mtv3(A, B) { return mm3(T(A), B); }  // A^T B
    function rhs(tt, y) {
      const q = [y[0], y[1], y[2], y[3]], w = [y[4], y[5], y[6]];
      const C = qToDcm(q);
      const { out } = torques(tt, C, w);
      let Tt = [0, 0, 0]; for (const k in out) Tt = add(Tt, out[k]);
      const wd = mv(Iinv, sub(Tt, cross(w, mv(I, w))));
      const qd = qmul(q, [0, w[0], w[1], w[2]]).map((x) => 0.5 * x);
      return [...qd, ...wd];
    }
    function initial() {
      const yaw = (10 + yawTargetDeg) * Math.PI / 180, pitch = P.init_pitch_deg * Math.PI / 180, roll = (180 + P.init_roll_deg) * Math.PI / 180;
      const C_BL = mm3(mm3(rot(0, roll), rot(1, pitch)), rot(2, yaw));
      const [rI, vI] = orbit(0);
      const C_IB = mm3(lvlh(rI, vI), T(C_BL));
      const rate = P.init_rate_degps * Math.PI / 180;
      const w = add([rate, -rate, rate], mv(C_BL, [0, -n, 0]));
      return [...dcmToQ(C_IB), ...w];
    }
    return { S, G, P, n, orbit, rhs, torques, initial, period: 2 * Math.PI / n, mtv3 };
  }

  // Dormand-Prince 5(4), output forced onto a fixed grid
  function integrate(f, t0, t1, y0, dtOut, maxStep, rtol, atol) {
    const a21 = 1 / 5, a31 = 3 / 40, a32 = 9 / 40, a41 = 44 / 45, a42 = -56 / 15, a43 = 32 / 9,
      a51 = 19372 / 6561, a52 = -25360 / 2187, a53 = 64448 / 6561, a54 = -212 / 729,
      a61 = 9017 / 3168, a62 = -355 / 33, a63 = 46732 / 5247, a64 = 49 / 176, a65 = -5103 / 18656,
      b1 = 35 / 384, b3 = 500 / 1113, b4 = 125 / 192, b5 = -2187 / 6784, b6 = 11 / 84,
      e1 = 71 / 57600, e3 = -71 / 16695, e4 = 71 / 1920, e5 = -17253 / 339200, e6 = 22 / 525, e7 = -1 / 40;
    const n = y0.length; let t = t0, y = y0.slice(), h = Math.min(10, maxStep);
    const ts = [t0], ys = [y0.slice()];
    let k1 = f(t, y), nextOut = t0 + dtOut, steps = 0;
    const lin = (yy, kk, c) => yy.map((v, i) => v + c(i));
    while (t < t1 - 1e-9) {
      let hh = Math.min(h, maxStep, nextOut - t);
      if (hh <= 0) break;
      for (;;) {
        const y2 = lin(y, null, (i) => hh * a21 * k1[i]); const k2 = f(t + hh / 5, y2);
        const y3 = lin(y, null, (i) => hh * (a31 * k1[i] + a32 * k2[i])); const k3 = f(t + 3 * hh / 10, y3);
        const y4 = lin(y, null, (i) => hh * (a41 * k1[i] + a42 * k2[i] + a43 * k3[i])); const k4 = f(t + 4 * hh / 5, y4);
        const y5 = lin(y, null, (i) => hh * (a51 * k1[i] + a52 * k2[i] + a53 * k3[i] + a54 * k4[i])); const k5 = f(t + 8 * hh / 9, y5);
        const y6 = lin(y, null, (i) => hh * (a61 * k1[i] + a62 * k2[i] + a63 * k3[i] + a64 * k4[i] + a65 * k5[i])); const k6 = f(t + hh, y6);
        const yn = lin(y, null, (i) => hh * (b1 * k1[i] + b3 * k3[i] + b4 * k4[i] + b5 * k5[i] + b6 * k6[i]));
        const k7 = f(t + hh, yn);
        let err = 0;
        for (let i = 0; i < n; i++) {
          const ei = hh * (e1 * k1[i] + e3 * k3[i] + e4 * k4[i] + e5 * k5[i] + e6 * k6[i] + e7 * k7[i]);
          const sc = atol + rtol * Math.max(Math.abs(y[i]), Math.abs(yn[i]));
          err += (ei / sc) ** 2;
        }
        err = Math.sqrt(err / n);
        steps++;
        if (err <= 1 || hh < 1e-6) {
          t += hh; y = yn; k1 = k7;
          const fac = err === 0 ? 5 : Math.min(5, Math.max(0.2, 0.9 * err ** -0.2));
          if (Math.abs(t - nextOut) < 1e-6) {
            const yo = y.slice(); const qn = Math.hypot(yo[0], yo[1], yo[2], yo[3]); for (let i = 0; i < 4; i++) yo[i] /= qn;
            ts.push(t); ys.push(yo); nextOut = Math.min(nextOut + dtOut, t1);
          }
          h = Math.max(hh * fac, 1e-3);
          break;
        }
        hh *= Math.max(0.2, 0.9 * err ** -0.2);
      }
    }
    return { ts, ys, steps };
  }

  function simulate(p, yawTargetDeg) {
    const M = makeModel(p, yawTargetDeg || 0), P = M.P;
    if (!M.G.feasible) return { error: "infeasible geometry", S: M.S };
    const T1 = P.orbits * M.period;
    const tol = (p && p.rtol) || 1e-7;
    const { ts, ys, steps } = integrate(M.rhs, 0, T1, M.initial(), 60, 60, tol, tol * 1e-2);
    const t0e = P.eval_from_orbit * M.period;
    const hist = { t: [], tilt: [], inplane: [], cross: [], nadir: [], tqgg: [], tqaero: [], tqres: [], tqmtq: [], mdip: [], wtr: [], wspin: [] };
    for (let i = 0; i < ts.length; i++) {
      const [rI, vI] = M.orbit(ts[i]);
      const C_BL = M.mtv3(qToDcm(ys[i]), lvlh(rI, vI));
      // torque magnitudes (N m), magnetorquer command (fraction of max) and body rate relative to LVLH (deg/s)
      const tqi = M.torques(ts[i], qToDcm(ys[i]), ys[i].slice(4));
      hist.tqgg.push(norm(tqi.out.gg)); hist.tqaero.push(norm(tqi.out.aero)); hist.tqres.push(norm(tqi.out.res));
      hist.tqmtq.push(tqi.out.mtq ? norm(tqi.out.mtq) : 0);
      hist.mdip.push(P.mtq_on ? Math.max(...tqi.mcmd.map(Math.abs)) / P.m_max : 0);
      const wr = sub(ys[i].slice(4), mv(C_BL, [0, -M.n, 0]));
      hist.wtr.push(Math.hypot(wr[0], wr[1]) * 180 / Math.PI);   // tumbling the boom off vertical
      hist.wspin.push(Math.abs(wr[2]) * 180 / Math.PI);           // spinning about the boom
      const b = [C_BL[2][0], C_BL[2][1], C_BL[2][2]];  // C_BL^T e3
      const tl = Math.acos(Math.min(1, Math.abs(b[2])));
      const s = b[2] >= 0 ? 1 : -1;
      hist.t.push(ts[i]); hist.tilt.push(tl * 180 / Math.PI);
      hist.inplane.push(Math.atan2(s * b[0], s * b[2]) * 180 / Math.PI);
      hist.cross.push(Math.asin(Math.max(-1, Math.min(1, s * b[1]))) * 180 / Math.PI);
      hist.nadir.push(b[2] > 0);
    }
    const idx = hist.t.map((x, i) => (x >= t0e ? i : -1)).filter((i) => i >= 0);
    const tl = idx.map((i) => hist.tilt[i]);
    const nd = idx.map((i) => hist.nadir[i]);
    const captured = nd.every((x) => x) || nd.every((x) => !x);
    const rms = (a) => Math.sqrt(a.reduce((s, x) => s + x * x, 0) / a.length);
    let duty = [], sat = 0, tq = { gg: 0, aero: 0, res: 0, mtq: 0 }, nt = 0;
    for (let j = 0; j < idx.length; j += 4) {
      const i = idx[j];
      const r = M.torques(ts[i], qToDcm(ys[i]), ys[i].slice(4));
      for (const k in r.out) tq[k] += norm(r.out[k]);
      nt++;
      if (P.mtq_on) { const d = Math.max(...r.mcmd.map(Math.abs)) / P.m_max; duty.push(d); if (d > 0.999) sat++; }
    }
    for (const k in tq) tq[k] /= nt;
    return {
      S: M.S, hist, steps, periodS: M.period, evalFromS: t0e,
      metrics: {
        tiltRms: rms(tl), tiltMax: Math.max(...tl), frac: tl.filter((x) => x <= P.theta_req_deg).length / tl.length, captured,
        tipUp: captured && !nd[0], inplaneRms: rms(idx.map((i) => hist.inplane[i])), crossRms: rms(idx.map((i) => hist.cross[i])),
        duty: duty.length ? duty.reduce((a, b) => a + b, 0) / duty.length : 0, satFrac: duty.length ? sat / duty.length : 0, torques: tq,
      },
    };
  }

  const api = { DEFAULTS, MATERIALS, build, staticReport, simulate, rhoAt, makeModel };
  if (typeof module !== "undefined" && module.exports) module.exports = api; else root.GGSim = api;
})(typeof self !== "undefined" ? self : this);
