// ------------------------------------------------------------------ present
const SC = { i: 0, token: 0, n: 7 };
function startForceVertical(U) {
  const p = DL.params(Object.assign({}, U, { env: "ground_vertical" })), S = DL.makeModel(p), a = p.alpha_stow_deg * D2R, o = {};
  let Q = 0; for (const b of S.bodies) { DL.kin(b, a, p, o); Q += b.m * (S.g[0] * o.Ju + S.g[1] * o.Jv); }
  return Q / (p.pitch * Math.cos(a));
}
function waitSim(B) { return new Promise((res) => { if (B.sim && B.track) return res(B); const f = (bb) => { if (bb.sim && bb.track) res(bb); }; B.listeners.push(f); }); }
function waitAll(B) { return new Promise((res) => { const ok = () => B.sim && B.track && B.vlim !== null && B.mot && B.lock; if (ok()) return res(B); B.listeners.push(() => { if (ok()) res(B); }); }); }
async function sceneData(i) {
  const U = STATE.U, base = curParams();
  const size = await runSizer();
  const rec = size.recommended || base.spring_F;
  const bundleF = (F, extra) => runBundle(DL.params(Object.assign({}, U, { spring_F: +sig(F, 3) }, extra || {})));
  const N = base.N, Ls = N * base.pitch * Math.cos(base.alpha_stow_deg * D2R), Ld = N * base.pitch * Math.cos(base.alpha_final_deg * D2R);
  const mN = (F) => sig(F * 1e3, 3) + " mN", env = envLabel(base.env).toLowerCase();
  const tol = Math.round(base.spring_tol * 100);
  const Fhi = size.window ? size.window[1] : (size.Fmin || rec);
  if (i === 0) {
    const B = await waitAll(bundleF(rec));
    return { B, title: "The prototype", lede: `${N} scissor stages of ${fx(base.link_len * 1e3, 0)} × ${fx(base.link_w * 1e3, 0)} × ${fx(base.link_t * 1e3, 0)} mm links. One constant-force spring pulls pin B toward pin A and the whole stack rises.`,
      list: [`Stack grows from <b>${fx(Ls * 1e3, 0)} mm</b> to <b>${fx(Ld * 1e3, 0)} mm</b>`, `${2 * N} links, ${3 * N + 2} pins, slider and a ${fx(base.top_kg * 1e3, 0)} g top section, each simulated as its own body`, `Friction at every pin and in both slots, fed back into the motion at every step`, `Shown with the recommended <b>${mN(rec)}</b> spring, ${env}`] };
  }
  if (i === 1) {
    const F = Math.max(Fhi * 8, 0.1), B = await waitAll(bundleF(F)), s = B.sim;
    return { B, title: "Too strong", lede: `A ${mN(F)} spring. It deploys fast and slams into the latch.`,
      list: [`Latches after <b>${fx(s.latchT, 0)} s</b> at <b>${fx(s.latchSpeed * 100, 1)} cm/s</b>; the parts can take ${fx(B.vlim * 100, 2)} cm/s`, `Impact puts <b>${sig(s.impact ? s.impact.Fstop : 0, 3)} N</b> on pin B`, `Weakest part: ${esc(whatLabel(s.minWhat))}, margin <b>${pct(s.minMargin)}</b>`, `Watch the pins turn red at the end of the travel`] };
  }
  if (i === 2) {
    const F = (size.Fmin || rec) / 3, B = await waitAll(bundleF(F)), s = B.sim, Fv = startForceVertical(U);
    return { B, title: "Too weak", lede: base.env === "orbit" ? `A ${mN(F)} spring. In orbit nothing resists except friction, so it still moves, just too slowly.` : `A ${mN(F)} spring, ${env}.`,
      list: [s.deployed ? `Takes <b>${fx(s.latchT, 0)} s</b> to latch; the requirement is ${base.t_deploy_max} s` : s.neverStarted ? "<b>Never starts</b>: friction holds it at the stowed angle" : `Not latched after <b>${fx(s.tEnd, 0)} s</b>; the requirement is ${base.t_deploy_max} s`, `Friction takes the same share of a weak spring's work as of a strong one`, `A vertical 1 g bench test needs about <b>${sig(Fv, 3)} N</b> just to lift the stack at the start: test flat on an air table instead`] };
  }
  if (i === 3) {
    const B = await waitAll(bundleF(rec)), s = B.sim, rr = size.recRow;
    const lede = size.window && size.window[1] / size.window[0] < 1.05 ? `${mN(rec)}, the only spring that passes with the current latch once tolerances are applied.` : size.window && size.window[1] / size.window[0] >= 1.5 ? `${mN(rec)}, the middle of the working range ${mN(size.window[0])} to ${mN(size.window[1])}.` : size.window ? `${mN(rec)}. With the current latch the working range is thin: ${mN(size.window[0])} to ${mN(size.window[1])}.` : `${mN(rec)}, the gentlest spring that always deploys. The latch needs softening to give a true window.`;
    return { B, title: "Just right", lede,
      list: [`Nominal spring and friction: latches after <b>${fx(s.latchT, 0)} s</b> at <b>${fx(s.latchSpeed * 100, 2)} cm/s</b>`, rr ? `Weak end (spring −${tol}%, μ ${base.mu_hi}): latches in ${fx(rr.tLo, 0)} s` : "", rr ? `Strong end (spring +${tol}%, μ ${base.mu_lo}): ${fx(rr.vHi * 100, 2)} cm/s, weakest part margin ${pct(rr.marginHi)}` : "", base.env === "orbit" ? `The body turns <b>${fx(Math.hypot(...s.attitudeDeg), 1)}°</b> in reaction; momentum stays zero` : ""].filter(Boolean) };
  }
  if (i === 4) {
    const list = [size.window ? (size.window[1] / size.window[0] < 1.05 ? `Current latch: only about <b>${mN(size.recommended)}</b> works, with no room either way` : `Current latch: works from <b>${mN(size.window[0])}</b> to <b>${mN(size.window[1])}</b>`) : "Current latch: no spring fits",
      `Lower bound: spring −${tol}% at μ ${base.mu_hi} must latch within ${base.t_deploy_max} s`, `Upper bound: spring +${tol}% at μ ${base.mu_lo} must not overload the weakest part at the latch`];
    if (size.fix && size.fix.stopKNeed > 0) {
      const kb = +sig(size.fix.stopKNeed * 0.7, 2), soft = await sizeDesign(DL.params(Object.assign({}, U, { stop_k: kb })));
      if (soft.window) list.push(`With a <b>${sig(kb / 1e3, 2)} kN/m</b> bumper on the latch: works from <b>${mN(soft.window[0])}</b> to <b>${mN(soft.window[1])}</b>, recommended ${mN(soft.recommended)}`);
    } else list.push(`Recommended <b>${mN(rec)}</b>, the geometric middle`);
    return { charts: "window", size, title: "The spring window", lede: "Every point is two full deployments, one at each end of the tolerance band. The green band is where both ends pass.", list };
  }
  if (i === 5) {
    const B = await waitAll(bundleF(rec)), ms = DL.massReport(base, base.alpha_stow_deg * D2R, true), md = DL.massReport(base, base.alpha_final_deg * D2R, true);
    const es = sortedEig(ms.I), ed = sortedEig(md.I);
    return { B, ell: true, title: "Mass and inertia", lede: "The orange ellipsoid has the same inertia as the whole spacecraft. Deploying stretches it along the boom, which is what lets gravity gradient hold the attitude.",
      list: [`Inertia ratio grows from <b>${fx(es.vals[2] / es.vals[0], 1)}:1</b> to <b>${fx(ed.vals[2] / ed.vals[0], 0)}:1</b>`, `Minimum-inertia axis lies along the boom, as gravity-gradient stability needs`, `System CM moves <b>${fx(Math.hypot(...[0, 1, 2].map((k) => md.rc[k] - ms.rc[k])) * 1e3, 0)} mm</b> toward the top section`, `Full tensors and every point mass are in the Mass &amp; inertia view`] };
  }
  const B = await waitAll(STATE.main), m = B.mot, L = B.lock, s = B.sim;
  const overall = s && s.deployed ? s.Wfr / Math.max(s.Wsp, 1e-30) : null;
  return { charts: "friction", B, title: "Friction decides if it moves", lede: "The pin loads come from the spring itself, so friction scales with the spring. The spring sets the speed; friction sets whether it moves at all.",
    list: [`Friction takes <b>${fx(m.phiNomMax * 100, 0)}%</b> of the spring's work at the stowed angle${overall !== null ? ` and <b>${fx(overall * 100, 0)}%</b> over the whole stroke` : ""}`, isFinite(L.mu) ? `A stop near ${fx(L.atDeg, 0)}° could not restart above <b>μ ≈ ${fx(L.mu, 2)}</b>; we assume ${base.mu_pin}` : "No friction level stops a restart", `Motorization margin <b>${pct(m.ecss)}</b> (ECSS Rev.2) and <b>${pct(m.nasa)}</b> (NASA-STD-5017B)${B.mumot ? `; ECSS passes only below μ ${fx(B.mumot, 3)}` : ""}`, `Next: measure μ on the prototype, confirm the link material, then re-run this lab`] };
}
async function gotoScene(i) {
  i = Math.max(0, Math.min(SC.n - 1, i)); SC.i = i; const tok = ++SC.token;
  $("#scStep").textContent = "Scene " + (i + 1) + " of " + SC.n;
  $("#scDots").innerHTML = Array.from({ length: SC.n }, (_, k) => `<button aria-label="Scene ${k + 1}" aria-current="${k === i}"></button>`).join("");
  $$("#scDots button").forEach((b, k) => b.addEventListener("click", () => gotoScene(k)));
  $("#scPrev").disabled = i === 0; $("#scNext").disabled = i === SC.n - 1;
  $("#scTitle").textContent = "Loading"; $("#scLede").textContent = STATE.size ? "Simulating this scene..." : "Sizing the spring first (about 10 s)..."; $("#scList").innerHTML = "";
  let d;
  try { d = await sceneData(i); } catch (e) { if (tok === SC.token) { $("#scTitle").textContent = "Could not load"; $("#scLede").textContent = e.message; } return; }
  if (tok !== SC.token || VIEW !== "present") return;
  $("#scTitle").textContent = d.title; $("#scLede").textContent = d.lede;
  $("#scList").innerHTML = d.list.map((x) => `<li>${x}</li>`).join("");
  const st = $("#stagePresent");
  st.classList.toggle("chartmode", !!d.charts);
  $("#tgEll").checked = !!d.ell; $("#tgCM").checked = true; $("#tgPins").checked = true;
  if (d.charts) {
    const host = $("#stageCharts");
    if (!host._built) { host.innerHTML = '<div class="chart" id="pc1"></div><div class="chart" id="pc2"></div>'; makeChart($("#pc1"), "", ""); makeChart($("#pc2"), "", ""); host._built = true; }
    PL.playing = false; updatePlayUI();
    requestAnimationFrame(() => {
      if (d.charts === "window") {
        const src1 = $("#cSizeT"), src2 = $("#cSizeV");
        renderSizer(d.size, d.size.p || curParams());
        $("#pc1 h4").textContent = "Deploy time, weak end"; setSub($("#pc1"), src1.querySelector(".sub").innerHTML);
        $("#pc2 h4").textContent = "Latch speed, strong end"; setSub($("#pc2"), src2.querySelector(".sub").innerHTML);
        drawChart($("#pc1"), Object.assign({}, src1._spec)); drawChart($("#pc2"), Object.assign({}, src2._spec));
      } else {
        renderFriction();
        $("#pc1 h4").textContent = "Friction share of the spring's work"; setSub($("#pc1"), $("#cPhi .sub").innerHTML);
        drawChart($("#pc1"), Object.assign({}, $("#cPhi")._spec));
        const B = d.B, H = B.sim.H, l = B.p.pitch, a0 = B.p.alpha_stow_deg * D2R, n = H.t.length - (B.sim.deployed ? 1 : 0);
        const stroke = H.a.map((a) => l * (Math.sin(a0) - Math.sin(a)) * 1e3);
        $("#pc2 h4").textContent = "Drive vs friction at pin B"; setSub($("#pc2"), "Current design, " + sig(B.p.spring_F * 1e3, 3) + " mN spring");
        drawChart($("#pc2"), { x: { label: "pin B stroke (mm)", tipLabel: "stroke" }, y: { label: "mN", min: 0, unit: "mN" }, series: [{ name: "spring force", x: stroke.slice(0, n), y: H.Fs.slice(0, n).map((v) => v * 1e3), color: "--s2" }, { name: "friction felt at B", x: stroke.slice(0, n), y: H.a.slice(0, n).map((a, k) => H.Qf[k] / (l * Math.cos(a)) * 1e3), color: "--s1" }] });
      }
    });
  } else {
    showBundle(d.B, { t: d.ell ? tEnd(d.B) * 0 : 0, play: true });
  }
}
function enterPresent() { attachGL($("#glHostP")); gotoScene(SC.i); }

// ------------------------------------------------------------------ routing and boot
let VIEW = "deploy";
const VIEWS = ["deploy", "spring", "mass", "solar", "design", "validation", "present"];
function route() {
  const h = (location.hash || "#deploy").slice(1), v = VIEWS.includes(h) ? h : "deploy";
  const prev = VIEW; VIEW = v;
  $$("section.view").forEach((s) => { s.hidden = s.dataset.viewname !== v; });
  $$(".tabs a").forEach((a) => { if (a.dataset.view === v) a.setAttribute("aria-current", "page"); else a.removeAttribute("aria-current"); });
  if (v === "deploy") {
    attachGL($("#glHost"));
    const B = STATE.main;
    if (B) { if (B.sim && (PL.B !== B || prev === "present")) { showBundle(B, { play: false, t: 0 }); } renderVerdicts(B); }
    requestAnimationFrame(() => { if (B && B.sim) renderDeployCharts(B); redrawAllCharts(); });
  }
  if (v === "spring") requestAnimationFrame(enterSpring);
  if (v === "mass") requestAnimationFrame(renderMass);
  if (v === "solar") requestAnimationFrame(renderSolar);
  if (v === "design") renderDesign();
  if (v === "validation") renderValidation();
  if (v === "present") enterPresent();
  if (v !== "present") { const st = $("#stagePresent"); st.classList.remove("chartmode"); }
}
function boot() {
  try { const s = localStorage.getItem("deploylab-U"); if (s) STATE.U = JSON.parse(s) || {}; } catch (e) { STATE.U = {}; }
  const glOK = initGL();
  if (!glOK) $$(".stage-host").forEach((h) => { h.innerHTML = '<div class="nogl"><p>The 3D view needs WebGL and the three.js library. The simulation, charts and verdicts still work.</p></div>'; });
  initDeployCharts(); bindQuick(); bindSpring(); bindMass(); bindSolar(); bindDesign();
  $("#scPrev").addEventListener("click", () => gotoScene(SC.i - 1));
  $("#scNext").addEventListener("click", () => gotoScene(SC.i + 1));
  window.addEventListener("hashchange", route);
  const reTheme = () => { applyThemeGL(); redrawAllCharts(); };
  try { matchMedia("(prefers-color-scheme: dark)").addEventListener("change", reTheme); } catch (e) { /* old browser */ }
  new MutationObserver(reTheme).observe(document.documentElement, { attributes: true, attributeFilter: ["data-theme"] });
  route();
  runMain();
  // size the spring in the background once the first run is in
  waitSim(STATE.main).then(() => runSizer().catch(() => {}));
  requestAnimationFrame(tick);
}
boot();
})();
