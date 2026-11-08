// Batch runner: node deploy_lab/tools/run_cases.js cases.json out.json
// cases.json: [{ "over": {param overrides, SI}, "Fscale": 1.0 }, ...]. Each case is one quick simulation.
// Lets Python studies (Sobol, reliability) drive the same engine the app uses.
const fs = require("fs"), path = require("path");
const D = require(path.join(__dirname, "..", "src", "engine.js"));
const [inp, out] = process.argv.slice(2);
const cases = JSON.parse(fs.readFileSync(inp, "utf8"));
const res = cases.map((c) => {
  const p = D.params(c.over || {});
  const r = D.simulate(p, { quick: true, Fscale: c.Fscale === undefined ? 1 : c.Fscale, tooSlowAt: p.t_deploy_max, t_max: Math.max(p.t_max, 1.02 * p.t_deploy_max) });
  return { outcome: r.outcome, t: r.latchT, v: r.latchSpeed, margin: r.minMargin, what: r.minWhat ? r.minWhat.what : null, maxPhi: r.maxPhi };
});
fs.writeFileSync(out, JSON.stringify(res));
