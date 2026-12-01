/* Pantograph Deployment Lab: app. Engine = window.DeployLab (same source runs in the worker pool). */
(function () {
"use strict";
const DL = window.DeployLab;
const $ = (s, r) => (r || document).querySelector(s);
const $$ = (s, r) => Array.from((r || document).querySelectorAll(s));
const D2R = Math.PI / 180, R2D = 180 / Math.PI;

// ------------------------------------------------------------------ formatting
function sig(v, n) {
  if (v === null || v === undefined || !isFinite(v)) return "-";
  if (v === 0) return "0";
  const a = Math.abs(v), d = Math.max(0, (n || 3) - 1 - Math.floor(Math.log10(a)));
  return v.toFixed(Math.min(d, 6));
}
function fx(v, d) { if (v === null || v === undefined || !isFinite(v)) return "-"; const s = v.toFixed(d); return /^-0(\.0*)?$/.test(s) ? s.slice(1) : s; }
function pct(v) { if (!isFinite(v)) return "-"; const r = Math.round(v * 100); return r === 0 ? "0%" : (r > 0 ? "+" : "−") + Math.abs(r) + "%"; }
function esc(s) { return String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c])); }
function jointLabel(j, N) {
  if (j === "A") return "pin A (fixed root)";
  if (j === "B") return "pin B (spring slider)";
  if (j === "C") return "pin C (top section pivot)";
  if (j === "D") return "pin D (top section slot)";
  const k = +j.slice(1);
  if (j[0] === "X") return "centre pin, stage " + (k + 1);
  if (j[0] === "L") return "left joint, stages " + k + "/" + (k + 1);
  if (j[0] === "R") return "right joint, stages " + k + "/" + (k + 1);
  if (j[0] === "P") return "link " + (k + 1) + "+ (base-side layer)";
  if (j[0] === "M") return "link " + (k + 1) + "- (outer layer)";
  return j;
}
function whatLabel(w) {
  if (!w) return "-";
  return w.what + ", " + jointLabel(w.where || "") + (w.phase ? " (" + w.phase + ")" : " (during travel)");
}
function envLabel(e) { return { orbit: "In orbit, free-floating", ground_horizontal: "On the bench, flat on an air table", ground_vertical: "On the bench, vertical in 1 g", offload: "Vertical with a counterweight" }[e] || e; }
function cssv(name) { return getComputedStyle(document.documentElement).getPropertyValue(name).trim(); }
function allowPin(p) {        // smallest pin load any check allows (mirrors engine strength())
  const tau = 0.577 * p.pin_sy / p.FS * Math.PI * p.pin_d * p.pin_d / 4;
  const sLink = Math.min(p.link_sy / p.FS, (p.link_su || p.link_sy) / (p.FS_u || 2));
  const br = p.bearing_k * sLink * p.hole_d * p.link_t;
  const so = 0.577 * sLink * 2 * p.link_t * Math.max((p.link_len - p.pitch) / 2 - p.hole_d / 2, 1e-6);
  const bend = p.pin_sy / p.FS * Math.PI * Math.pow(p.pin_d, 3) / 32 / Math.max((p.link_t + p.layer_gap) / 2, 1e-9);
  return Math.min(tau, br, so, bend);
}

// ------------------------------------------------------------------ worker pool
const ENGINE_SRC = document.getElementById("engine-src").textContent;
const WORKER_SRC = `
self.onmessage = function (e) {
  const m = e.data, D = self.DeployLab;
  try {
    let out;
    const p = m.p, a = m.args || {};
    switch (m.cmd) {
      case "sim": { const r = D.simulate(p, a.opts || {}); delete r.p; out = r; break; }
      case "vlim": out = D.deriveLatchLimit(p); break;
      case "mot": out = D.motorization(p, a.n || 24); break;
      case "lock": out = D.lockMu(p); break;
      case "mumot": out = D.muForMotorization(p); break;
      case "mumove": out = D.muForPhi(p, 0.999); break;
      case "kick": out = D.kickNeeded(p); break;
      case "track": out = D.massTrack(p, a.n || 40); break;
      case "grid": out = D.sizerGrid(p, a.n, a.vlim); break;
      case "point": out = D.sizerPoint(p, a.F, a.vlim); break;
      case "refine": {
        let lo = a.lo, hi = a.hi; const rows = [];
        for (let k = 0; k < a.n; k++) { const r = D.sizerPoint(p, Math.sqrt(lo.F * hi.F), a.vlim); rows.push(r); if (r[a.key] === lo[a.key]) lo = r; else hi = r; }
        out = rows; break;
      }
      case "summary": out = D.sizerSummary(p, a.rows, a.vlim); break;
      case "mc": {
        const q = D.finalize(Object.assign({}, p, a.over));
        const r = D.simulate(q, { quick: true, Fscale: a.f, tooSlowAt: p.t_deploy_max, t_max: Math.max(p.t_max, 1.02 * p.t_deploy_max) });
        out = { deployed: r.deployed, t: r.latchT, v: r.latchSpeed, margin: r.minMargin, stall: r.stallDeg }; break;
      }
      default: throw new Error("unknown command " + m.cmd);
    }
    self.postMessage({ id: m.id, out });
  } catch (err) { self.postMessage({ id: m.id, err: String(err && err.stack || err) }); }
};`;
const Pool = (function () {
  const n = Math.min(6, Math.max(2, (navigator.hardwareConcurrency || 4) - 1));
  let url = null, workers = [], ok = true;
  try { url = URL.createObjectURL(new Blob([ENGINE_SRC + "\n" + WORKER_SRC], { type: "text/javascript" })); } catch (e) { ok = false; }
  const queue = [], pending = new Map(); let seq = 0;
  function spawn() {
    for (let i = 0; i < n; i++) {
      try {
        const w = new Worker(url); w.busy = false;
        w.onmessage = (e) => { const job = pending.get(e.data.id); pending.delete(e.data.id); w.busy = false; if (job) { if (e.data.err) job.rej(new Error(e.data.err)); else job.res(e.data.out); } pump(); };
        w.onerror = (e) => { w.busy = false; console.error(e.message); pump(); };
        workers.push(w);
      } catch (e) { ok = false; break; }
    }
  }
  function pump() {
    busyUI();
    for (const w of workers) {
      if (w.busy || !queue.length) continue;
      queue.sort((a, b) => a.pri - b.pri || a.id - b.id);
      const job = queue.shift(); w.busy = true; pending.set(job.id, job);
      w.postMessage({ id: job.id, cmd: job.cmd, p: job.p, args: job.args });
    }
  }
  // fallback: run on the main thread when workers are unavailable
  function runInline(job) {
    setTimeout(() => {
      try {
        const fn = new Function("self", ENGINE_SRC + "\n" + WORKER_SRC + "\nreturn self.onmessage;");
        const fake = { postMessage: (m) => { if (m.err) job.rej(new Error(m.err)); else job.res(m.out); } };
        fn(fake)({ data: { id: job.id, cmd: job.cmd, p: job.p, args: job.args } });
      } catch (e) { job.rej(e); }
    }, 0);
  }
  if (ok) spawn();
  function run(cmd, p, args, pri) {
    return new Promise((res, rej) => {
      const job = { id: ++seq, cmd, p: JSON.parse(JSON.stringify(p)), args, pri: pri || 0, res, rej };
      if (!ok || !workers.length) { runInline(job); return; }
      queue.push(job); pump();
    });
  }
  function load() { return queue.length + workers.filter((w) => w.busy).length; }
  return { run, load, size: () => Math.max(1, workers.length) };
})();
function busyUI() {
  const n = Pool.load(), b = $("#busy");
  b.classList.toggle("on", n > 0);
  $("#busyText").textContent = n > 0 ? "simulating, " + n + " job" + (n > 1 ? "s" : "") : "ready";
}

// ------------------------------------------------------------------ state
const STATE = {
  U: {},                 // user overrides of DL.DEFAULTS (SI)
  main: null,            // current run bundle for the Deploy view
  active: null,          // bundle shown in the 3D view
  size: null, sizeKey: null, sizing: null,
  gen: 0,
};
function curParams() { return DL.params(STATE.U); }
function keyOf(p) { const q = Object.assign({}, p); delete q.mount; delete q.top_off; delete q.stop_k; return JSON.stringify(q); }

/* Run everything the Deploy view needs for a parameter set. Callback fires as parts arrive. */
const bundleCache = new Map();
function runBundle(p, onPart) {
  const key = keyOf(p) + "|" + p.stop_k;
  if (bundleCache.has(key)) { const b = bundleCache.get(key); if (onPart) b.listeners.push(onPart); if (onPart) setTimeout(() => onPart(b, "all"), 0); return b; }
  const B = { p, key, sim: null, vlim: null, mot: null, lock: null, mumot: null, mumove: null, track: null, err: null, listeners: onPart ? [onPart] : [] };
  bundleCache.set(key, B);
  if (bundleCache.size > 30) bundleCache.delete(bundleCache.keys().next().value);
  const fire = (part) => B.listeners.forEach((f) => f(B, part));
  const tmax = Math.max(p.t_max, 1.05 * p.t_deploy_max);
  Pool.run("sim", p, { opts: { hmax: 0.25, record: 0, t_max: tmax } }, 0).then((r) => { B.sim = r; fire("sim"); }).catch((e) => { B.err = e; fire("err"); console.error(e); });
  if (p.latch_v_limit > 0) { B.vlim = p.latch_v_limit; setTimeout(() => fire("vlim"), 0); }
  else Pool.run("vlim", p, {}, 0).then((r) => { B.vlim = r; fire("vlim"); });
  Pool.run("track", p, { n: 40 }, 0).then((r) => { B.track = r; fire("track"); });
  Pool.run("mot", p, { n: 24 }, 1).then((r) => { B.mot = r; fire("mot"); });
  Pool.run("lock", p, {}, 1).then((r) => { B.lock = r; fire("lock"); });
  Pool.run("mumot", p, {}, 2).then((r) => { B.mumot = r; fire("mot"); });
  Pool.run("mumove", p, {}, 2).then((r) => { B.mumove = r; fire("mot"); });
  return B;
}

// interpolation in a recorded history
function locate(T, t) {
  let lo = 0, hi = T.length - 1;
  if (t <= T[0]) return { i: 0, f: 0 };
  if (t >= T[hi]) return { i: Math.max(hi - 1, 0), f: hi > 0 ? 1 : 0 };
  while (hi - lo > 1) { const m = (lo + hi) >> 1; if (T[m] <= t) lo = m; else hi = m; }
  return { i: lo, f: (t - T[lo]) / Math.max(T[lo + 1] - T[lo], 1e-12) };
}
function lerpAt(arr, L) { const a = arr[L.i], b = arr[Math.min(L.i + 1, arr.length - 1)]; return a + (b - a) * L.f; }
function alphaAt(H, t) {
  const L = locate(H.t, t), i = L.i, j = Math.min(i + 1, H.t.length - 1);
  if (i === j) return H.a[i];
  const h = H.t[j] - H.t[i], x = L.f, x2 = x * x, x3 = x2 * x;
  return (2 * x3 - 3 * x2 + 1) * H.a[i] + (x3 - 2 * x2 + x) * h * H.ad[i] + (-2 * x3 + 3 * x2) * H.a[j] + (x3 - x2) * h * H.ad[j];
}
function trackAt(track, a) {
  if (!track) return null;
  // track runs from stowed (high a) to deployed (low a)
  const n = track.length - 1, a0 = track[0].a, a1 = track[n].a;
  let x = (a0 - a) / (a0 - a1) * n; x = Math.min(Math.max(x, 0), n - 1e-9);
  const i = Math.floor(x), f = x - i, A = track[i], B = track[Math.min(i + 1, n)];
  const mix = (u, v) => u + (v - u) * f;
  return { rc: [0, 1, 2].map((k) => mix(A.rc[k], B.rc[k])), I: A.I.map((r, ii) => r.map((v, jj) => mix(v, B.I[ii][jj]))), M: A.M, boomC: [0, 1, 2].map((k) => mix(A.boomC[k], B.boomC[k])) };
}
