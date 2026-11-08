// ------------------------------------------------------------------ spring sizer
function sizeProgress(f, txt) { $("#sizeProg").style.width = Math.round(f * 100) + "%"; if (txt !== undefined) $("#sizeInfo").textContent = txt; }
const sizeCache = new Map();
/* Size the spring for a parameter set (cached). onProg(fraction, text, partialRows) for the UI. */
function sizeDesign(p, onProg) {
  const key = keyOf(p) + "|" + p.stop_k;
  if (sizeCache.has(key)) return sizeCache.get(key);
  const prog = onProg || (() => {});
  const pr = (async () => {
    const t0 = performance.now();
    prog(0.03, "Working out the latch speed limit...");
    const vlim = p.latch_v_limit > 0 ? p.latch_v_limit : await Pool.run("vlim", p, {}, 1);
    prog(0.08, "Pilot run to place the test grid...");
    const grid = await Pool.run("grid", p, { n: 10, vlim }, 1);
    const total = grid.length * 2 + 12; let done = 0; const rows = [];
    const bump = () => { done++; prog(0.1 + 0.85 * Math.min(done / total, 1), "Simulated " + done + " springs at both tolerance ends"); };
    await Promise.all(grid.map((F) => Pool.run("point", p, { F, vlim }, 1).then((r) => { rows.push(r); bump(); prog(undefined, undefined, { rows: rows.slice(), vlim, partial: true }); })));
    const br = DL.sizerBrackets(rows);
    const extra = await Promise.all(br.map((b) => Pool.run("refine", p, { lo: b.lo, hi: b.hi, key: b.key, n: 5, vlim }, 1).then((r) => { done += 5; bump(); return r; })));
    const all = rows.concat(...extra);
    const sum = await Pool.run("summary", p, { rows: all, vlim }, 1);
    if (sum.recommended) sum.recRow = await Pool.run("point", p, { F: +sig(sum.recommended, 3), vlim }, 1);
    sum.p = p; sum.seconds = (performance.now() - t0) / 1000; sum.nsim = all.length * 2 + (sum.recRow ? 2 : 0);
    return sum;
  })();
  sizeCache.set(key, pr);
  pr.catch(() => sizeCache.delete(key));
  return pr;
}
function runSizer() {
  const p = curParams(), key = keyOf(p) + "|" + p.stop_k;
  if (STATE.sizeKey === key && STATE.size) return Promise.resolve(STATE.size);
  if (STATE.sizing && STATE.sizing.key === key) return STATE.sizing.promise;
  const job = { key }; STATE.sizing = job;
  $("#sizeRun").disabled = true;
  job.promise = sizeDesign(p, (f, txt, partial) => {
    if (STATE.sizing !== job) return;
    if (f !== undefined) sizeProgress(f, txt);
    if (partial && VIEW === "spring") renderSizer(partial, p);
  }).then((sum) => {
    if (STATE.sizing === job) { STATE.size = sum; STATE.sizeKey = key; STATE.sizing = null; }
    sizeProgress(1, sum.nsim + " full simulations in " + fx(sum.seconds, 1) + " s on " + Pool.size() + " threads");
    $("#sizeRun").disabled = false;
    if (VIEW === "spring" && STATE.size === sum) renderSizer(sum, p);
    return sum;
  }).catch((e) => { console.error(e); sizeProgress(0, "Sizer failed: " + e.message); $("#sizeRun").disabled = false; STATE.sizing = null; throw e; });
  return job.promise;
}
function rowStatus(r, vlim) { return r.ok ? "good" : (!r.weakOK ? "warn" : "bad"); }
function renderSizer(sum, p) {
  p = p || curParams();
  const rows = sum.rows.slice().sort((a, b) => a.F - b.F), vlim = sum.vlim, mN = (F) => F * 1e3;
  const band = sum.window ? { x0: mN(sum.window[0]), x1: mN(sum.window[1]), label: "works", color: "--good-bg" } : null;
  const vl = sum.recommended ? [{ x: mN(sum.recommended), label: "recommended " + sig(mN(sum.recommended), 3) + " mN", color: "--accent" }] : [];
  const cur = { x: mN(p.spring_F), label: "current", color: "--muted", dash: true };
  const Fall = rows.map((r) => mN(r.F)).concat([mN(p.spring_F)]);
  const xAx = { label: "spring force (mN)", log: true, tipLabel: "spring", fmtTip: (v) => sig(v, 3) + " mN", min: Math.min(...Fall) / 1.25, max: Math.max(...Fall) * 1.25 };
  const okT = rows.filter((r) => r.deployLo);
  drawChart($("#cSizeT"), { x: xAx, y: { label: "s", log: true, unit: "s" }, series: [{ name: "deploy time, weak end", x: okT.map((r) => mN(r.F)), y: okT.map((r) => r.tLo), color: "--s1", points: true, status: okT.map((r) => r.weakOK ? "good" : "bad") }],
    hlines: [{ y: p.t_deploy_max, label: "requirement " + p.t_deploy_max + " s", color: "--bad" }], band, vlines: vl.concat([cur]), legend: true });
  setSub($("#cSizeT"), "Spring −" + Math.round(p.spring_tol * 100) + "%, friction μ " + p.mu_hi + ". Must sit under the line.");
  const okV = rows.filter((r) => r.deployHi && r.vHi);
  drawChart($("#cSizeV"), { x: xAx, y: { label: "cm/s", log: true, unit: "cm/s" }, series: [{ name: "latch speed, strong end", x: okV.map((r) => mN(r.F)), y: okV.map((r) => r.vHi * 100), color: "--s2", points: true, status: okV.map((r) => r.strongOK ? "good" : "bad") }],
    hlines: [{ y: vlim * 100, label: "limit " + fx(vlim * 100, 2) + " cm/s", color: "--bad" }], band, vlines: vl.concat([cur]), legend: true });
  setSub($("#cSizeV"), "Spring +" + Math.round(p.spring_tol * 100) + "%, friction μ " + p.mu_lo + ". Must sit under the line.");
  // table
  $("#sizeTable tbody").innerHTML = rows.map((r) => {
    const st = rowStatus(r, vlim), near = sum.recommended && Math.abs(Math.log(r.F / sum.recommended)) < 0.04;
    return `<tr class="${near ? "rec" : ""}"><td>${sig(mN(r.F), 3)}</td><td>${r.deployLo ? "yes" : r.neverLo ? "no start" : r.slowLo ? "too slow" : "stalls " + fx(r.stallLo, 0) + "°"}</td><td>${r.deployLo ? fx(r.tLo, 1) : "-"}</td><td>${r.vHi ? fx(r.vHi * 100, 2) : "-"}</td><td>${r.deployHi ? pct(r.marginHi) : "-"}</td><td style="text-align:left">${r.whatHi && r.deployHi ? esc(r.whatHi.what + ", " + jointLabel(r.whatHi.where)) : "-"}</td><td><span class="pill ${st}">${r.ok ? "works" : !r.weakOK ? "too weak" : "too strong"}</span></td></tr>`;
  }).join("");
  // result card
  const out = $("#sizeResult");
  if (sum.partial) { out.innerHTML = `<p class="muted">Collecting results: ${rows.length} springs so far.</p>`; return; }
  let h = "";
  if (sum.window) {
    const rr = sum.recRow;
    const thin = sum.window[1] / sum.window[0] < 1.05;
    h += `<div class="big">${sig(mN(sum.recommended), 3)}<small>mN recommended</small></div>
      ${thin ? `<p>Only about <b class="mono">${sig(mN(sum.recommended), 3)} mN</b> works with the current latch, with no room either way once the ±${Math.round(p.spring_tol * 100)}% spring tolerance and the friction band μ ${p.mu_lo} to ${p.mu_hi} are applied. A weaker spring is too slow at high friction; a stronger one overloads the parts at the latch at low friction.</p>` : ""}
      <p ${thin ? "hidden" : ""}>Works from <b class="mono">${sig(mN(sum.window[0]), 3)}</b> to <b class="mono">${sig(mN(sum.window[1]), 3)} mN</b>, with the ±${Math.round(p.spring_tol * 100)}% spring tolerance and the friction band μ ${p.mu_lo} to ${p.mu_hi} applied against it at both ends. The recommendation sits in the middle of that range on a log scale.</p>`;
    if (rr) h += `<dl class="kv"><dt>Weak end deploys in</dt><dd>${fx(rr.tLo, 0)} s</dd><dt>Strong end latch speed</dt><dd>${fx(rr.vHi * 100, 2)} cm/s (limit ${fx(vlim * 100, 2)})</dd><dt>Weakest part margin, strong end</dt><dd>${pct(rr.marginHi)}</dd><dt>Gram-force equivalent</dt><dd>${sig(sum.recommended / 9.80665 * 1e3, 3)} gf</dd></dl>`;
    h += `<div class="actions"><button class="btn primary" data-act="use">Use this spring</button><button class="btn" data-act="weak">Show a too-weak spring</button><button class="btn" data-act="strong">Show a too-strong spring</button></div>`;
  } else if (sum.Fmin) {
    h += `<div class="big">none<small>no spring fits</small></div><p>The gentlest spring that always deploys in time (<b class="mono">${sig(mN(sum.Fmin), 3)} mN</b>) still reaches the latch too hard: ${fx((sum.fix.vHi || 0) * 100, 2)} cm/s, margin ${pct(sum.fix.marginHi)}.</p>
      <div class="actions"><button class="btn" data-act="usemin">Use ${sig(mN(sum.Fmin), 3)} mN anyway</button></div>`;
  }
  if (sum.fix && sum.fix.stopKNeed > 0) {
    h += `<div class="note-box">${sum.fix.thin ? "The window is thin, so a small change in friction or spring could close it." : "No spring fits with this latch."} The latch is the limit: the stop on pin B is ${sig(sum.fix.stopKNow / 1e3, 3)} kN/m now (pin bending plus chain stretch). A bumper that softens it to <b>${sig(sum.fix.stopKNeed / 1e3, 2)} kN/m</b> or less lets springs up to about ${sig(mN(sum.fix.F), 2)} mN pass. A damper on the slider also works; set either under Design.</div>
      <div class="actions"><button class="btn primary" data-act="soft">Try a ${sig(sum.fix.stopKNeed * 0.7 / 1e3, 2)} kN/m bumper</button></div>`;
  }
  if (!sum.Fmin) {
    const mv = STATE.main && STATE.main.mumove;
    h += `<div class="big">none<small>no spring deploys</small></div><p>No spring in the tested range deploys within ${p.t_deploy_max} s at the high end of the friction band (μ ${p.mu_hi}). ${p.env === "ground_vertical" ? "A vertical 1 g test has to lift the whole stack at a lever of " + fx(p.N * Math.tan(p.alpha_stow_deg * D2R), 0) + ":1 at the start. Test flat on an air table or with a counterweight." : `Friction grows with the spring, so near the stowed angle it takes ${STATE.main && STATE.main.mot && isFinite(STATE.main.mot.phiMax) ? fx(STATE.main.mot.phiMax * 100, 0) + "%" : "all"} of the drive whatever the spring size.${mv ? ` The spring can move the linkage at all only while μ stays below about <b class="mono">${fx(mv, 3)}</b>, and needs margin below that to finish in time.` : ""} Lower the friction (bushings, PTFE washers, dry lubricant), or narrow the band with measured values.`}</p>`;
  }
  out.innerHTML = h;
  out.querySelectorAll("button[data-act]").forEach((b) => b.addEventListener("click", () => {
    const act = b.dataset.act;
    if (act === "use") setU({ spring_F: +sig(sum.recommended, 3) });
    if (act === "weak") setU({ spring_F: +sig(sum.window[0] / 3, 3) });
    if (act === "strong") setU({ spring_F: +sig(sum.window[1] * 4, 3) });
    if (act === "usemin") setU({ spring_F: +sig(sum.Fmin, 3) });
    if (act === "soft") { setU({ stop_k: +sig(sum.fix.stopKNeed * 0.7, 2) }); runMain(); renderSizeReq(); $("#sizeResult").innerHTML = '<p class="muted">Sizing with the bumper...</p>'; runSizer(); return; }
    location.hash = "#deploy"; runMain();
  }));
  $("#scF").value = +sig(mN(sum.recommended || p.spring_F), 3); calcStrip();
}
function renderSizeReq() {
  const p = curParams(), B = STATE.main;
  $("#sizeReq").innerHTML = `<dt>Environment</dt><dd>${esc($("#qEnv option[value='" + p.env + "']").textContent)}</dd>
    <dt>Deploy within</dt><dd>${p.t_deploy_max} s</dd><dt>Spring tolerance</dt><dd>±${Math.round(p.spring_tol * 100)}%</dd>
    <dt>Delivered force factor</dt><dd>${Math.round(p.spring_retract * 100)}%</dd>
    <dt>Latch speed limit</dt><dd>${p.latch_v_limit > 0 ? fx(p.latch_v_limit * 100, 2) + " cm/s (set)" : B && B.vlim ? fx(B.vlim * 100, 2) + " cm/s (from strength)" : "from strength"}</dd>
    <dt>Factor of safety</dt><dd>${p.FS}</dd><dt>Joint</dt><dd>${esc(p.joint || "Custom")}</dd><dt>Pin / slot friction μ</dt><dd>${p.mu_pin} / ${p.mu_slot}</dd><dt>Friction band</dt><dd>μ ${p.mu_lo} to ${p.mu_hi} (high end at the weak end, low end at the strong end)</dd><dt>Latch stop stiffness</dt><dd>${sig(p.stop_k / 1e3, 3)} kN/m${STATE.U.stop_k ? " (set)" : " (pin bending + chain)"}</dd>`;
}
function renderFriction() {
  const B = STATE.main; if (!B) return;
  const p = B.p, m = B.mot, L = B.lock;
  if (m) {
    const rows = m.rows.slice().sort((a, b) => a.deg - b.deg);
    const fin = (v) => (isFinite(v) ? v * 100 : NaN);
    drawChart($("#cPhi"), { x: { label: "link angle (deg), 90 = folded", tipLabel: "angle", fmtTip: (v) => fx(v, 1) + "°" }, y: { label: "% of spring work", unit: "%", min: 0 },
      series: [{ name: "friction share at μ " + p.mu_pin + " (nominal)", x: rows.map((r) => r.deg), y: rows.map((r) => fin(r.phiNom)), color: "--s1" },
        { name: "at μ " + m.muWorst + " (band high end)", x: rows.map((r) => r.deg), y: rows.map((r) => fin(r.phi)), color: "--s2" }],
      hlines: [{ y: 100, label: "locks (friction = drive)", color: "--bad" }, { y: m.allowPhiNasa * 100, label: "NASA-STD-5017B limit " + fx(m.allowPhiNasa * 100, 0) + "%", color: "--warn" }, { y: m.allowPhiEcss * 100, label: "ECSS limit " + fx(m.allowPhiEcss * 100, 0) + "%", color: "--warn" }] });
  }
  $("#cPhi").querySelector("h4").textContent = "Friction share of the spring's work";
  setSub($("#cPhi"), "Slow motion at each angle, " + envLabel(p.env).toLowerCase() + ". A gap in the orange line means the linkage locks there.");
  $("#motKV").innerHTML = m ? `<dt>ECSS-E-ST-33-01C Rev.2 margin</dt><dd>${pct(m.ecss)} at ${fx(m.atDeg, 0)}°</dd><dt>NASA-STD-5017B margin</dt><dd>${pct(m.nasa)} at ${fx(m.atN, 0)}°</dd>
    <dt>ECSS factors</dt><dd>2 × (${m.kf} friction${p.hyst_frac ? ", " + m.kf + " hysteresis" : ""}${p.harness_N ? ", " + m.kf + " harness" : ""}), spring × ${m.ks}</dd><dt>NASA factors (${esc(m.nasaLevel)})</dt><dd>variable ${m.FSv}, fixed ${m.FSf}</dd>
    <dt>Worst-case friction used</dt><dd>μ ${m.muWorst} (band high end)</dd><dt>Peak friction share</dt><dd>${fx(m.phiNomMax * 100, 0)}% nominal, ${isFinite(m.phiMax) ? fx(m.phiMax * 100, 0) + "%" : "locks"} worst case</dd>
    <dt>A stop could not restart above</dt><dd>${L ? (isFinite(L.mu) ? "μ = " + fx(L.mu, 3) + " (near " + fx(L.atDeg, 0) + "°)" : "none up to μ 4") : "..."}</dd>` : "<dt>Running</dt><dd>...</dd>";
  if (m) {
    const muTxt = B.mumot !== null && B.mumot !== undefined ? `cut the friction band to below <b class="mono">μ ${fx(B.mumot, 3)}</b>` : "cut friction (working out the value...)";
    $("#motNote").innerHTML = m.ecss >= 0 && m.nasa >= 0 ? `Passes both: ECSS ${pct(m.ecss)}, NASA ${pct(m.nasa)}.` :
      `Fails: ECSS ${pct(m.ecss)}, NASA ${pct(m.nasa)}. In orbit friction scales with the spring, so a bigger spring does not help. To pass ECSS: ${muTxt} (PTFE or bronze bushings, polished pins, dry film lubricant), or measure friction under an approved procedure (factor 3 to 1.5), or change the geometry (smaller stowed angle, larger latched angle, rollers in the slots). ECSS also asks for redundant springs (4.7.5.3.2f) and NASA-STD-5017B for kickoff springs (DDMR 59).`;
  }
}
function calcStrip() {
  const F = (+$("#scF").value) / 1e3, b = (+$("#scB").value) / 1e3, Dn = (+$("#scD").value) / 1e3;
  const [E, UTS] = $("#scM").value.split(",").map(Number); const Ep = E * 1e9, U = UTS * 1e6;
  if (!(F > 0 && b > 0 && Dn > 0)) { $("#scOut").innerHTML = ""; return; }
  const t = Math.cbrt(6.6 * F * Dn * Dn / (Ep * b)), sigma = Ep * t / Dn;
  const stock = [0.025, 0.038, 0.05, 0.064, 0.076, 0.1, 0.127].map((x) => x / 1e3);
  const near = stock.reduce((a, c) => Math.abs(Math.log(c / t)) < Math.abs(Math.log(a / t)) ? c : a, stock[0]);
  const bNear = 6.6 * F * Dn * Dn / (Ep * near * near * near), sNear = Ep * near / Dn;
  $("#scOut").innerHTML = `<dt>Strip thickness for that force</dt><dd>${fx(t * 1e6, 1)} µm</dd><dt>Bending stress in the coil</dt><dd>${fx(sigma / 1e6, 0)} MPa (${fx(sigma / U * 100, 0)}% of UTS)</dd>
    <dt>Nearest stock strip</dt><dd>${fx(near * 1e3, 3)} mm</dd><dt>Width for the target at that stock</dt><dd>${fx(bNear * 1e3, 2)} mm</dd><dt>Stress at that stock</dt><dd>${fx(sNear / 1e6, 0)} MPa (${fx(sNear / U * 100, 0)}% of UTS)</dd>`;
}
// Monte Carlo
async function runMC() {
  const p = curParams(), n = Math.max(10, Math.min(3000, +$("#mcN").value || 300)), seed = Math.max(1, Math.round(+$("#mcS").value || 12345));
  const btn = $("#mcRun"); btn.disabled = true;
  const vlim = p.latch_v_limit > 0 ? p.latch_v_limit : (STATE.main && STATE.main.vlim) || await Pool.run("vlim", p, {}, 1);
  const r = DL.rng(seed);
  let done = 0; const res = [];
  const jobs = [];
  for (let i = 0; i < n; i++) {
    const smp = DL.mcSample(p, r);
    jobs.push(Pool.run("mc", p, { over: smp.over, f: smp.f }, 2).then((o) => { o.f = smp.f; o.mu = smp.over.mu_pin; res.push(o); done++; $("#mcProg").style.width = Math.round(done / n * 100) + "%"; }));
  }
  await Promise.all(jobs);
  btn.disabled = false;
  const inTime = res.filter((o) => o.deployed && o.t <= p.t_deploy_max).length, pass = res.filter((o) => o.deployed && o.t <= p.t_deploy_max && o.v <= vlim && o.margin >= 0).length;
  const lb = (s) => DL.reliabilityLB(n, s, 0.95);
  $("#mcOut").innerHTML = `<dl class="kv"><dt>Spring tested</dt><dd>${sig(p.spring_F * 1e3, 3)} mN ±${Math.round(p.spring_tol * 100)}%, μ uniform ${p.mu_lo} to ${p.mu_hi}, seed ${seed}</dd>
    <dt>Deploys within ${p.t_deploy_max} s</dt><dd>${inTime} of ${n} (${fx(inTime / n * 100, 1)}%)</dd><dt>Demonstrated at 95% confidence</dt><dd>≥ ${fx(lb(inTime) * 100, 1)}%</dd>
    <dt>Deploys and latches within limits</dt><dd>${pass} of ${n} (${fx(pass / n * 100, 1)}%)</dd><dt>Demonstrated at 95% confidence</dt><dd>≥ ${fx(lb(pass) * 100, 1)}%</dd>
    <dt>Runs needed for 99% / 95% confidence</dt><dd>${DL.runsNeeded(0.99)} with no failures</dd></dl>`;
  const vs = res.filter((o) => o.deployed).map((o) => o.v * 100);
  if (vs.length) {
    const lo = Math.min(...vs, vlim * 100) * 0.95, hi = Math.max(...vs, vlim * 100) * 1.05, nb = 18, w = (hi - lo) / nb, cnt = new Array(nb).fill(0);
    for (const v of vs) cnt[Math.min(nb - 1, Math.floor((v - lo) / w))]++;
    if (!$("#cMC")._cv) makeChart($("#cMC"), "Latch speed spread", "");
    drawChart($("#cMC"), { x: { label: "latch speed (cm/s)", min: lo, max: hi, tipLabel: "speed" }, y: { label: "runs", min: 0, unit: "runs" }, series: [{ name: "runs", x: cnt.map((c, i) => lo + (i + 0.5) * w), y: cnt, bars: true, bw: Math.max(4, 200 / nb), color: "--s1" }], hlines: [], vlines: [{ x: vlim * 100, label: "limit", color: "--bad" }] });
    setSub($("#cMC"), vs.length + " runs that latched");
  }
}
function bindSpring() {
  makeChart($("#cSizeT"), "Deploy time, weak end", "");
  makeChart($("#cSizeV"), "Latch speed, strong end", "");
  makeChart($("#cPhi"), "Friction share of the spring's work", "");
  $("#sizeRun").addEventListener("click", () => runSizer());
  ["#scF", "#scB", "#scD", "#scM"].forEach((id) => $(id).addEventListener("input", calcStrip));
  $("#mcRun").addEventListener("click", runMC);
}
function enterSpring() {
  renderSizeReq(); renderFriction();
  const p = curParams();
  if (!$("#scD").value) $("#scD").value = +(p.spring_D * 1e3).toFixed(2);
  if (!$("#scF").value) $("#scF").value = +sig(p.spring_F * 1e3, 3);
  calcStrip();
  const key = keyOf(p) + "|" + p.stop_k;
  if (STATE.size && STATE.sizeKey === key) renderSizer(STATE.size, p);
  else if (!STATE.sizing) { $("#sizeResult").innerHTML = '<p class="muted">Sizing this design...</p>'; runSizer(); }
}
