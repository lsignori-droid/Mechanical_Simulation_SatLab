const E = require("./engine.js"); const fs = require("fs");
const grid = JSON.parse(fs.readFileSync(process.argv[2] || __dirname + "/../studies/results/side_pantograph_grid.json")).rows;
const res = { 510: [], 590: [] }; let agree = 0, tot = 0, t0 = Date.now(); const dis = [];
for (const r of grid) {
  const m = E.simulate({ stages: r.N, body_kg: r.body, top_kg: r.top, stack_mm: r.stack_mm, alt_km: r.alt }, r.yaw).metrics;
  res[r.alt].push(Math.abs(m.tiltRms - r.tilt_rms));
  const pp = r.frac10 >= 0.95, pj = m.frac >= 0.95; tot++; if (pp === pj) agree++; else dis.push([r.alt, r.body, r.top, r.stack_mm, r.tilt_rms.toFixed(1), m.tiltRms.toFixed(1), r.frac10.toFixed(3), m.frac.toFixed(3)]);
}
const q = (a, p) => { const s = [...a].sort((x, y) => x - y); return s[Math.floor(p * (s.length - 1))]; };
for (const k in res) console.log(k, "km n", res[k].length, "|RMS diff| median", q(res[k], 0.5).toFixed(2), "p90", q(res[k], 0.9).toFixed(2), "max", Math.max(...res[k]).toFixed(2));
console.log("pass/fail agreement", agree, "/", tot, "time", (Date.now() - t0) / 1000, "s"); console.log(JSON.stringify(dis));
