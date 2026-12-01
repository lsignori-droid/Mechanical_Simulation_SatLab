// ------------------------------------------------------------------ playback
const PL = { t: 0, playing: false, speed: "fit", B: null, lastTS: 0, builtKey: null };
function tEnd(B) { return B && B.sim ? B.sim.H.t[B.sim.H.t.length - 1] : 0; }
function frameAt(B, t) {
  const H = B.sim.H, L = locate(H.t, t), a = alphaAt(H, t);
  const i = L.f < 0.5 ? L.i : Math.min(L.i + 1, H.t.length - 1);
  const tr = trackAt(B.track, a);
  return {
    a, t, ext: lerpAt(H.L, L) - H.L[0], v: lerpAt(H.v, L), Fs: lerpAt(H.Fs, L), Qf: lerpAt(H.Qf, L),
    pins: H.pins[i], joints: B.sim.joints, att: [0, 1, 2].map((k) => H.att[L.i][k] + ((H.att[Math.min(L.i + 1, H.t.length - 1)][k]) - H.att[L.i][k]) * L.f),
    tr, rc: tr ? tr.rc : null, rc0: B.track ? B.track[0].rc : null, i, aAhead: alphaAt(H, Math.min(t + (PL.playing ? rate() * 1.0 : 0), H.t[H.t.length - 1])),
  };
}
function showBundle(B, opts) {
  opts = opts || {};
  PL.B = B; STATE.active = B;
  if (!B.sim) return;
  const joints = B.sim.joints;
  if (PL.builtKey !== B.key) { buildCraft(B.p, joints); PL.builtKey = B.key; }
  PL.t = Math.min(opts.t !== undefined ? opts.t : 0, tEnd(B));
  PL.playing = opts.play !== false;
  updatePlayUI();
  drawFrame();
}
function rate() { const T = tEnd(PL.B); return PL.speed === "fit" ? Math.max(T / 12, 0.05) : +PL.speed; }
function tick(ts) {
  const dt = PL.lastTS ? Math.min((ts - PL.lastTS) / 1000, 0.1) : 0; PL.lastTS = ts;
  if (PL.playing && PL.B && PL.B.sim) {
    PL.t += dt * rate();
    const T = tEnd(PL.B);
    if (PL.t >= T) { PL.t = T; PL.playing = false; updatePlayUI(); }
    drawFrame();
  }
  renderGL();
  requestAnimationFrame(tick);
}
function drawFrame() {
  const B = PL.B; if (!B || !B.sim) return;
  const f = frameAt(B, PL.t), p = B.p;
  poseCraft(f.a, f);
  $("#hT").textContent = fx(f.t, 1) + " s";
  $("#hA").textContent = fx(f.a * R2D, 2) + "°";
  $("#hL").textContent = fx((p.N * p.pitch * Math.cos(f.a) - p.N * p.pitch * Math.cos(p.alpha_stow_deg * D2R)) * 1e3, 0) + " mm";
  $("#hV").textContent = fx(f.v * 100, 2) + " cm/s";
  $("#hF").textContent = sig(f.Fs * 1e3, 3) + " mN";
  const qs = f.Fs * p.pitch * Math.cos(f.a);
  $("#hPhi").textContent = qs > 0 ? fx(100 * f.Qf / qs, 0) + "%" : "-";
  const T = tEnd(B);
  $("#timeRead").textContent = fx(PL.t, 1) + " / " + fx(T, 1) + " s";
  if (!PL.scrubbing) $("#scrub").value = T > 0 ? Math.round(PL.t / T * 1000) : 0;
  // chart cursors
  const H = B.sim.H, a0 = p.alpha_stow_deg * D2R;
  for (const el of $$(".chart")) {
    if (!el._spec || el._spec.cursorKind === undefined || el.offsetParent === null) continue;
    if (el._spec.cursorKind === "t") setCursor(el, PL.t);
    else if (el._spec.cursorKind === "stroke") setCursor(el, p.pitch * (Math.sin(a0) - Math.sin(f.a)) * 1e3);
    else if (el._spec.cursorKind === "ext") setCursor(el, (p.N * p.pitch * Math.cos(f.a)) * 1e3);
  }
}
function updatePlayUI() { const b = $("#playBtn"); b.textContent = PL.playing ? "Pause" : "Play"; b.setAttribute("aria-label", PL.playing ? "Pause" : "Play"); }
function togglePlay() {
  if (!PL.B || !PL.B.sim) return;
  if (!PL.playing && PL.t >= tEnd(PL.B) - 1e-9) PL.t = 0;
  PL.playing = !PL.playing; updatePlayUI();
}

// ------------------------------------------------------------------ verdicts
function verdictList(B) {
  const p = B.p, s = B.sim, out = [];
  if (!s) return [{ st: "pending", lab: "Simulating", val: "..." }];
  const vlim = B.vlim;
  out.push(s.neverStarted ? { st: "bad", lab: "Starts from stowed", val: "No", note: p.env === "ground_vertical" ? "Gravity on the top section beats the spring at the stowed angle." : "Friction holds it at the stowed angle." }
    : { st: "good", lab: "Starts from stowed", val: "Yes" });
  if (s.deployed) out.push({ st: s.latchT <= p.t_deploy_max ? "good" : "bad", lab: "Reaches the latch", val: fx(s.latchT, 1) + " s", note: "Nominal spring and friction. Requirement: within " + sig(p.t_deploy_max, 3) + " s" });
  else if (s.tooSlow) out.push({ st: "bad", lab: "Reaches the latch", val: "Not within " + fx(s.tEnd, 0) + " s", note: "Still moving at " + fx(s.stopDeg, 1) + "°; too slow." });
  else if (!s.neverStarted) out.push({ st: "bad", lab: "Reaches the latch", val: (s.outcome === "jammed" ? "Jams at " : "Stalls at ") + fx(s.stallDeg, 1) + "°", note: s.outcome === "jammed" ? "No sliding solution: friction self-locks the linkage here." : "Friction or gravity beats the spring here." });
  if (s.deployed) {
    const v = s.latchSpeed;
    out.push(vlim === null ? { st: "pending", lab: "Speed at the latch", val: fx(v * 100, 2) + " cm/s", note: "Working out the limit..." }
      : { st: v <= vlim ? (v <= 0.8 * vlim ? "good" : "warn") : "bad", lab: "Speed at the latch", val: fx(v * 100, 2) + " cm/s", note: "Limit " + fx(vlim * 100, 2) + " cm/s (weakest part at its allowable, FS " + p.FS + ")" });
  }
  out.push({ st: s.minMargin >= 0.2 ? "good" : s.minMargin >= 0 ? "warn" : "bad", lab: "Weakest part", val: "margin " + pct(s.minMargin), note: whatLabel(s.minWhat) });
  { const si = DL.stowInfo(p);
    out.push({ st: si.collides ? "bad" : si.fits ? "good" : "bad", lab: "Fits when stowed", val: fx(si.L * 1e3, 0) + " mm", note: si.collides ? "Links in the same layer overlap above " + fx(si.aMax, 2) + "°" : "Envelope " + fx(si.env * 1e3, 0) + " mm. " + (si.aFit !== null ? "Fits from " + fx(si.aFit, 2) + "°" : p.N + " stages never fit (links touch at " + fx(si.aMax, 2) + "°, " + fx(si.Lmin * 1e3, 0) + " mm); " + si.nFit + " stages would") }); }
  if (s.impact && p.cap_on) { const pb = DL.pinBend(p, s.impact.maxPin);
    out.push({ st: "info", lab: "Pin bending at the latch", val: sig(pb.delta * 1e6, 3) + " µm", note: "Offset between the two layers over the " + fx(pb.clear * 1e3, 1) + " mm gap between caps (" + esc(p.pin_mat) + " Ø" + fx(p.pin_d * 1e3, 2) + " mm, " + sig(s.impact.maxPin, 3) + " N)" }); }
  if (s.impact) out.push({ st: "info", lab: "Latch impact", val: sig(s.impact.Fstop, 3) + " N at pin B", note: "Peak pin load " + sig(s.impact.maxPin, 3) + " N, " + jointLabel(s.impact.maxPinName) + ". Stop " + sig(p.stop_k / 1e3, 3) + " kN/m gives " + sig(s.impact.comp * 1e6, 2) + " µm" });
  if (B.mot) {
    out.push({ st: B.mot.ecss >= 0 ? "good" : "bad", lab: "Motorization, ECSS-E-ST-33-01C Rev.2", val: pct(B.mot.ecss), note: B.mot.ks + " × weakest spring vs 2 × (" + B.mot.kf + " × friction at μ " + B.mot.muWorst + "). Friction share peaks at " + fx(B.mot.phiNomMax * 100, 0) + "% (nominal μ)" + (B.mumot !== null && B.mumot !== undefined ? ". Passes below μ " + fx(B.mumot, 3) : "") });
    out.push({ st: B.mot.nasa >= 0 ? "good" : "bad", lab: "Motorization, NASA-STD-5017B", val: pct(B.mot.nasa), note: "Weakest spring vs " + B.mot.FSv + " × friction at μ " + B.mot.muWorst + " (" + B.mot.nasaLevel + " factors)" });
  } else out.push({ st: "pending", lab: "Motorization margins", val: "..." });
  if (B.lock) {
    const mu = B.lock.mu, cur = Math.max(p.mu_pin, p.mu_slot);
    out.push({ st: !isFinite(mu) ? "good" : cur < mu / 1.5 ? "good" : cur < mu ? "warn" : "bad", lab: "Restart after a stop", val: isFinite(mu) ? "fails above μ " + fx(mu, 3) : "always restarts", note: isFinite(mu) ? "If it stopped near " + fx(B.lock.atDeg, 0) + "°, the spring could not restart it above that friction. Assumed μ " + fx(cur, 2) : "" });
  } else out.push({ st: "pending", lab: "Restart after a stop", val: "..." });
  if (s.spin) {
    const sp = s.spin, share = s.Wsp > 0 ? sp.released / s.Wsp : 0, axl = { x: "end over end in the boom's plane", y: "end over end across the boom's plane", z: "about the boom" }[p.spin_axis] || p.spin_axis;
    out.push({ st: "info", lab: "Turning when it starts", val: fx(sp.rate0, 1) + " °/s", note: "Turning " + axl + ". The rotation hands the mechanism " + sig(sp.released * 1e3, 3) + " mJ (" + fx(share * 100, 0) + "% of the spring's work) and slows to " + sig(sp.rate1, 3) + " °/s as the boom opens. The turn axis is held fixed in the body (no nutation)." });
  }
  if (p.env === "orbit" && s.attitudeDeg) {
    const a = s.attitudeDeg;
    out.push({ st: "info", lab: "Body rotation during deploy", val: fx(Math.hypot(a[0], a[1], a[2]), 2) + "°", note: "x " + fx(a[0], 2) + "°, y " + fx(a[1], 2) + "°, z " + fx(a[2], 2) + "° (momentum conserved)" + (s.spin ? ". From the opening alone; the turning it started with comes on top" : "") });
  }
  return out;
}
function bannerFor(B) {
  const s = B.sim, p = B.p;
  if (!s) return { cls: "", t: "Simulating", d: "Running the full deployment..." };
  if (s.neverStarted) return { cls: "bad", t: "Does not start", d: p.env === "ground_vertical" ? "In a vertical 1 g test the spring cannot lift the stack from the stowed angle." : "Friction holds the linkage at the stowed angle." };
  if (!s.deployed) return { cls: "bad", t: s.tooSlow ? "Too slow" : "Stalls before the latch", d: s.tooSlow ? "Still moving after " + fx(s.tEnd, 0) + " s. A stronger spring is needed." : "Stops at " + fx(s.stallDeg, 1) + "°." };
  const slow = s.latchT > p.t_deploy_max, fast = B.vlim !== null && s.latchSpeed > B.vlim, weak = s.minMargin < 0;
  if (weak || fast) return { cls: "bad", t: "Deploys, latch overloaded", d: "Arrives at " + fx(s.latchSpeed * 100, 1) + " cm/s; " + whatLabel(s.minWhat) + " at margin " + pct(s.minMargin) + ". Use a weaker spring or a softer latch." };
  if (slow) return { cls: "warn", t: "Deploys, but too slowly", d: fx(s.latchT, 0) + " s against " + p.t_deploy_max + " s required." };
  if (B.mot && (B.mot.ecss < 0 || B.mot.nasa < 0)) return { cls: "warn", t: "Deploys, friction margin short", d: "Latches in " + fx(s.latchT, 0) + " s at " + fx(s.latchSpeed * 100, 2) + " cm/s within strength limits (nominal spring and friction), but the motorization margins are " + pct(B.mot.ecss) + " (ECSS) and " + pct(B.mot.nasa) + " (NASA). Friction has to come down." };
  return { cls: "good", t: "Deploys and latches safely", d: fx(s.latchT, 0) + " s to latch at " + fx(s.latchSpeed * 100, 2) + " cm/s. Weakest part margin " + pct(s.minMargin) + "." };
}
function renderVerdicts(B) {
  const bn = bannerFor(B), el = $("#banner");
  el.className = "banner " + bn.cls; el.innerHTML = `<b>${esc(bn.t)}</b><span>${esc(bn.d)}</span>`;
  $("#verdicts").innerHTML = verdictList(B).map((v) => `<li><span class="chip ${v.st}" aria-label="${v.st}">${{ good: "✓", bad: "!", warn: "!", info: "i", pending: "" }[v.st]}</span><span class="lab">${esc(v.lab)}</span><span class="val">${esc(v.val)}</span>${v.note ? `<span class="note">${esc(v.note)}</span>` : ""}</li>`).join("");
}

// ------------------------------------------------------------------ deploy charts
const DC = {};
function initDeployCharts() {
  const host = $("#deployCharts");
  host.innerHTML = ["ext", "spd", "drv", "en", "pin", "rot"].map((k) => `<div class="panel chart" id="dc-${k}"></div>`).join("");
  makeChart($("#dc-ext"), "Extension", "Top section travel from stowed");
  makeChart($("#dc-spd"), "Top section speed", "Relative to the spacecraft body");
  makeChart($("#dc-drv"), "Drive vs friction at pin B", "Along the slider stroke");
  makeChart($("#dc-en"), "Where the spring energy goes", "Cumulative");
  makeChart($("#dc-pin"), "Highest pin load", "Any joint, with its allowable");
  makeChart($("#dc-rot"), "Spacecraft body rotation", "Reaction to the boom motion");
}
function renderDeployCharts(B) {
  const s = B.sim; if (!s) return;
  const H = s.H, p = B.p, l = p.pitch, a0 = p.alpha_stow_deg * D2R, pick = (x) => { PL.t = x; PL.playing = false; updatePlayUI(); drawFrame(); };
  const L0 = H.L[0];
  const tAx = { label: "time (s)", tipLabel: "t =", unit: "s" };
  drawChart($("#dc-ext"), { x: tAx, y: { label: "mm", unit: "mm" }, series: [{ name: "extension", x: H.t, y: H.L.map((v) => (v - L0) * 1e3), color: "--s1" }], hlines: [{ y: (p.N * l * Math.cos(p.alpha_final_deg * D2R) - L0) * 1e3, label: "latched", color: "--muted" }], cursorKind: "t", onPick: pick });
  const vh = B.vlim ? [{ y: B.vlim * 100, label: "latch speed limit " + fx(B.vlim * 100, 2) + " cm/s", color: "--bad" }] : [];
  drawChart($("#dc-spd"), { x: tAx, y: { label: "cm/s", unit: "cm/s" }, series: [{ name: "speed", x: H.t, y: H.v.map((v) => v * 100), color: "--s1" }], hlines: vh, cursorKind: "t", onPick: pick });
  const stroke = H.a.map((a) => l * (Math.sin(a0) - Math.sin(a)) * 1e3);
  const fric = H.a.map((a, i) => H.Qf[i] / (l * Math.cos(a)) * 1e3);
  const n = H.t.length - (s.deployed ? 1 : 0);
  drawChart($("#dc-drv"), { x: { label: "pin B stroke (mm)", tipLabel: "stroke", unit: "mm" }, y: { label: "mN", unit: "mN", min: 0 }, series: [
    { name: "spring force", x: stroke.slice(0, n), y: H.Fs.slice(0, n).map((v) => v * 1e3), color: "--s2" },
    { name: "friction felt at B", x: stroke.slice(0, n), y: fric.slice(0, n), color: "--s1" }], cursorKind: "stroke" });
  const en = [{ name: "spring work", x: H.t, y: H.Wsp.map((v) => v * 1e3), color: "--s2" }, { name: "kinetic", x: H.t, y: H.KE.map((v) => v * 1e3), color: "--s1" }, { name: "friction loss", x: H.t, y: H.Wfr.map((v) => v * 1e3), color: "--s3" }];
  if (H.PE.some((v) => Math.abs(v) > 1e-9)) en.push({ name: "gravity", x: H.t, y: H.PE.map((v) => v * 1e3), color: "--s4" });
  drawChart($("#dc-en"), { x: tAx, y: { label: "mJ", unit: "mJ" }, series: en, cursorKind: "t", onPick: pick });
  const lim = allowPin(p);
  drawChart($("#dc-pin"), { x: tAx, y: { label: "N", unit: "N", log: true }, series: [{ name: "highest pin load", x: H.t, y: H.maxPin.map((v) => Math.max(v, 1e-6)), color: "--s1" }], hlines: [{ y: lim, label: "allowable " + sig(lim, 3) + " N", color: "--bad" }], cursorKind: "t", onPick: pick });
  setSub($("#dc-pin"), s.impact ? "Spike at the end = latch impact, " + sig(s.impact.maxPin, 3) + " N" : "Any joint, with its allowable");
  if (p.env === "orbit") {
    drawChart($("#dc-rot"), { x: tAx, y: { label: "deg", unit: "°" }, series: ["x", "y", "z"].map((ax, k) => ({ name: "about " + ax, x: H.t, y: H.att.map((r) => r[k]), color: ["--s1", "--s2", "--s3"][k] })), cursorKind: "t", onPick: pick });
    setSub($("#dc-rot"), "x out of the boom face, y across the base, z along the boom");
  } else {
    drawChart($("#dc-rot"), { x: tAx, y: { label: "margin", unit: "", fmt: (v) => fx(v * 100, 0) + "%" }, series: [{ name: "weakest margin", x: H.t, y: H.margin.map((v) => Math.min(v, 5)), color: "--s1" }], hlines: [{ y: 0, label: "allowable", color: "--bad" }], cursorKind: "t", onPick: pick });
    $("#dc-rot h4").textContent = "Strength margin"; setSub($("#dc-rot"), "Body is fixed on the bench; weakest part shown instead");
  }
  if (p.env === "orbit") $("#dc-rot h4").textContent = "Spacecraft body rotation";
  drawFrame();
}

// ------------------------------------------------------------------ quick controls
const FMIN = 1e-3, FMAX = 5;
const f2s = (F) => Math.round(Math.log(F / FMIN) / Math.log(FMAX / FMIN) * 1000);
const s2f = (v) => FMIN * Math.pow(FMAX / FMIN, v / 1000);
function syncQuick() {
  const p = curParams();
  $("#qFslider").value = f2s(p.spring_F); $("#qF").value = +sig(p.spring_F * 1e3, 4); $("#qFread").textContent = sig(p.spring_F * 1e3, 3);
  $("#qEnv").value = p.env; $("#qMu").value = p.mu_pin; $("#qTop").value = +(p.top_kg * 1e3).toFixed(1);
  const fill = (sel, keys, cur) => {
    const opts = keys.concat(keys.includes(cur) ? [] : [cur]);
    $(sel).innerHTML = opts.map((k) => `<option value="${esc(k)}" ${k === cur ? "selected" : ""}>${esc(k)}</option>`).join("");
  };
  fill("#qLink", Object.keys(DL.MATERIALS), p.link_mat);
  fill("#qPin", Object.keys(DL.PIN_MATERIALS), p.pin_mat);
  fill("#qJoint", Object.keys(DL.JOINTS), p.joint || "Custom");
  fill("#qCap", Object.keys(DL.CAP_MATERIALS), p.cap_on ? p.cap_mat : "No caps");
  $("#qStow").value = +p.alpha_stow_deg.toFixed(2); $("#qKick").value = +(p.kick_F * 1e3).toFixed(1);
  const si = DL.stowInfo(p);
  $("#qStowNote").innerHTML = `Stowed length <b>${fx(si.L * 1e3, 0)} mm</b> vs ${fx(si.env * 1e3, 0)} mm envelope (${si.fits ? "fits" : "over by " + fx((si.L - si.env) * 1e3, 0) + " mm"}). `
    + (si.collides ? `<b>Links collide</b> above ${fx(si.aMax, 2)}°. ` : `Links touch at ${fx(si.aMax, 2)}° (${fx(si.Lmin * 1e3, 0)} mm). `)
    + (si.aFit !== null ? `Fits from ${fx(si.aFit, 2)}°.` : `${p.N} stages cannot fit; ${si.nFit} would at the limit.`)
    + (STATE.kickMsg ? " " + STATE.kickMsg : "");
  $("#qMatNote").textContent = `Friction band μ ${p.mu_lo} to ${p.mu_hi}. Link ${sig(p.link_sy / 1e6, 3)} MPa yield, factor ${p.FS_u} on ultimate${p.link_metal ? " (metal)" : " (non-metal)"}. Defaults are assumptions: pick what you built.`;
}
let runTimer = null;
function scheduleRun(ms) { clearTimeout(runTimer); runTimer = setTimeout(runMain, ms === undefined ? 300 : ms); }
function setU(over) {
  for (const k in over) {
    if (over[k] === undefined) delete STATE.U[k];
    else if (JSON.stringify(over[k]) === JSON.stringify(DL.DEFAULTS[k])) delete STATE.U[k];
    else STATE.U[k] = over[k];
  }
  try { localStorage.setItem("deploylab-U", JSON.stringify(STATE.U)); } catch (e) { /* storage unavailable */ }
}
function bindQuick() {
  $("#qFslider").addEventListener("input", (e) => { const F = +sig(s2f(+e.target.value), 3); $("#qFread").textContent = sig(F * 1e3, 3); $("#qF").value = +sig(F * 1e3, 4); setU({ spring_F: F }); scheduleRun(350); });
  $("#qF").addEventListener("change", (e) => { const v = +e.target.value; if (!(v > 0)) return; setU({ spring_F: v / 1e3 }); syncQuick(); scheduleRun(0); });
  $("#qEnv").addEventListener("change", (e) => { setU({ env: e.target.value }); scheduleRun(0); });
  $("#qMu").addEventListener("change", (e) => {
    const v = +e.target.value; if (!(v >= 0)) return;
    // typing a value makes the joint Custom; static ratio and band keep the current joint's proportions
    const p = curParams(), r = p.mu_pin > 0 ? p.mu_pin_s / p.mu_pin : 1.15, lo = p.mu_pin > 0 ? p.mu_lo / p.mu_pin : 0.67, hi = p.mu_pin > 0 ? p.mu_hi / p.mu_pin : 1.67;
    setU({ joint: "Custom", mu_pin: v, mu_pin_s: +(v * r).toFixed(4), mu_slot: v, mu_slot_s: +(v * r).toFixed(4), mu_lo: +(v * lo).toFixed(4), mu_hi: +(v * hi).toFixed(4) }); scheduleRun(0);
  });
  const LINK_PROPS = ["link_rho", "link_E", "link_E_lo", "link_E_hi", "link_sy", "link_su", "bearing_k", "link_metal"], PIN_PROPS = ["pin_sy", "pin_rho", "pin_E"];
  const clear = (keys) => Object.fromEntries(keys.map((k) => [k, undefined]));
  $("#qLink").addEventListener("change", (e) => { if (e.target.value === "Custom") return; setU(Object.assign(clear(LINK_PROPS), { link_mat: e.target.value })); if (typeof renderDesign === "function") renderDesign(); scheduleRun(0); });
  $("#qPin").addEventListener("change", (e) => { if (e.target.value === "Custom") return; setU(Object.assign(clear(PIN_PROPS), { pin_mat: e.target.value })); if (typeof renderDesign === "function") renderDesign(); scheduleRun(0); });
  $("#qJoint").addEventListener("change", (e) => { if (e.target.value === "Custom") return; setU(Object.assign(clear(["mu_pin", "mu_pin_s", "mu_slot", "mu_slot_s", "mu_lo", "mu_hi"]), { joint: e.target.value })); if (typeof renderDesign === "function") renderDesign(); scheduleRun(0); });
  $("#qCap").addEventListener("change", (e) => { const v = e.target.value; if (v === "No caps") return; setU(Object.assign(clear(["cap_rho", "cap_E", "cap_sy"]), { cap_mat: v, cap_on: true })); if (typeof renderDesign === "function") renderDesign(); scheduleRun(0); });
  $("#qStow").addEventListener("change", (e) => { const v = +e.target.value; if (!(v > 0 && v < 90)) return; STATE.kickMsg = ""; setU({ alpha_stow_deg: v }); if (typeof renderDesign === "function") renderDesign(); scheduleRun(0); });
  $("#qKick").addEventListener("change", (e) => { const v = +e.target.value; if (!(v >= 0)) return; setU({ kick_F: v / 1e3 }); if (typeof renderDesign === "function") renderDesign(); scheduleRun(0); });
  $("#qStowMax").addEventListener("click", () => { const si = DL.stowInfo(curParams()); STATE.kickMsg = ""; setU({ alpha_stow_deg: Math.floor(si.aMax * 100) / 100 }); if (typeof renderDesign === "function") renderDesign(); scheduleRun(0); });
  $("#qKickSize").addEventListener("click", () => {
    const p = curParams(); STATE.kickMsg = "Sizing the kickoff spring..."; syncQuick(p);
    Pool.run("kick", p, {}, 0).then((r) => {
      STATE.kickMsg = r.F === null ? "No kickoff force up to 2 N gets it to the latch in time at the high-friction end." : !r.needed ? "No kickoff spring needed: it starts and latches in time at μ " + p.mu_hi + " with the weakest spring." : "Kickoff needed: " + sig(r.F * 1e3, 3) + " mN over " + fx(p.kick_stroke * 1e3, 1) + " mm (μ " + p.mu_hi + ", weakest spring). Set it above to use it.";
      syncQuick(curParams());
    });
  });
  $("#qTop").addEventListener("change", (e) => { const v = +e.target.value; if (!(v >= 0)) return; setU({ top_kg: v / 1e3 }); scheduleRun(0); });
  $("#playBtn").addEventListener("click", togglePlay);
  $("#restartBtn").addEventListener("click", () => { $("#tgFollow").checked = true; PL.t = 0; PL.playing = true; updatePlayUI(); drawFrame(); });
  const sc = $("#scrub");
  sc.addEventListener("input", () => { PL.scrubbing = true; PL.playing = false; updatePlayUI(); PL.t = +sc.value / 1000 * tEnd(PL.B); drawFrame(); });
  sc.addEventListener("change", () => { PL.scrubbing = false; });
  $$("#speedSeg button").forEach((b) => b.addEventListener("click", () => { PL.speed = b.dataset.speed; $$("#speedSeg button").forEach((x) => x.setAttribute("aria-pressed", x === b ? "true" : "false")); }));
  ["#tgLabels", "#tgCM", "#tgEll", "#tgPins", "#tgBus", "#tgFollow"].forEach((id) => $(id).addEventListener("change", () => { drawFrame(); }));
  document.addEventListener("keydown", (e) => {
    if (e.target.matches("input, select, textarea")) return;
    if (e.code === "Space" && (VIEW === "deploy" || VIEW === "present")) { e.preventDefault(); togglePlay(); }
    if (VIEW === "present" && (e.key === "ArrowRight" || e.key === "PageDown")) { e.preventDefault(); gotoScene(SC.i + 1); }
    if (VIEW === "present" && (e.key === "ArrowLeft" || e.key === "PageUp")) { e.preventDefault(); gotoScene(SC.i - 1); }
  });
}
function runMain() {
  const p = curParams();
  syncQuick();
  const B = runBundle(p, onMainPart);
  STATE.main = B;
  if (VIEW !== "present") { if (B.sim) showBundle(B); renderVerdicts(B); }
}
function onMainPart(B, part) {
  if (B !== STATE.main) return;
  if (VIEW !== "present") {
    if (part === "sim" || part === "all") { showBundle(B); renderDeployCharts(B); }
    if (part === "track") drawFrame();
    if (part === "vlim" && B.sim) renderDeployCharts(B);
    renderVerdicts(B);
  }
  if (VIEW === "mass" && (part === "track" || part === "all")) renderMass();
  if (VIEW === "solar" && part === "all") renderSolar();
  if (VIEW === "validation") renderValidation();
  if (VIEW === "spring") { renderSizeReq(); if (part === "mot" || part === "lock" || part === "all") renderFriction(); }
}
