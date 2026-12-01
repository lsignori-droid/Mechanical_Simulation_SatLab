// Verification bridge: runs a JavaScript snippet against the Deployment Lab engine and prints JSON.
// Usage: node bridge.js < request.json   where request = {"code": "<JS body that returns a value>"}
// The snippet sees D (the engine). Used only by the verification suite; the references live in Python.
const path = require("path");
const D = require(path.join(__dirname, "..", "deploy_lab", "src", "engine.js"));
// The D1-D17 references model the Assembly 1 linkage (pins straight in the link holes, no caps). Run the engine on
// that configuration unless a test asks for the current default (request field "defaults": true).
const P0 = D.params;
let buf = "";
process.stdin.on("data", (c) => (buf += c));
process.stdin.on("end", () => {
  const req = JSON.parse(buf);
  if (!req.defaults) D.params = (o) => {
    const base = Object.assign({}, D.PRESETS["Assembly 1 (7 Nov 2026)"]);
    if (o && ["mu_pin", "mu_pin_s", "mu_slot", "mu_slot_s", "mu_lo", "mu_hi"].some((k) => k in o)) delete base.joint;   // explicit friction wins
    return P0(Object.assign(base, o || {}));
  };
  const fn = new Function("D", req.code);
  const out = fn(D);
  process.stdout.write(JSON.stringify(out, (k, v) => (v instanceof Float64Array ? Array.from(v) : v)));
});
