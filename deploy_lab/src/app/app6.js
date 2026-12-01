// ------------------------------------------------------------------ mass and inertia
function bindMass() {
  makeChart($("#cInertia"), "Principal moments of inertia", "Whole spacecraft about its CM, as the boom extends");
  makeChart($("#cCum"), "Weight distribution along the boom", "Cumulative mass of everything that deploys, from pin A upward");
}
function sortedEig(I) { const e = DL.eigSym3(I); const idx = [0, 1, 2].sort((a, b) => e.vals[a] - e.vals[b]); return { vals: idx.map((i) => e.vals[i]), vecs: idx.map((i) => [e.vecs[0][i], e.vecs[1][i], e.vecs[2][i]]) }; }
function renderMass() {
  const B = STATE.main; if (!B) return;
  const p = B.p, a0 = p.alpha_stow_deg * D2R, af = p.alpha_final_deg * D2R;
  const ms = DL.massReport(p, a0, true), md = DL.massReport(p, af, true);
  const es = sortedEig(ms.I), ed = sortedEig(md.I);
  const g = md.groups, dep = g.links + g.pins + g.top + g.slider;
  const Ls = p.N * p.pitch * Math.cos(a0), Ld = p.N * p.pitch * Math.cos(af);
  const axisName = (v) => { const k = [0, 1, 2].reduce((a, c) => Math.abs(v[c]) > Math.abs(v[a]) ? c : a, 0); return ["x", "y", "z"][k]; };
  const minAxis = axisName(ed.vecs[0]);
  const dcm = [0, 1, 2].map((k) => (md.rc[k] - ms.rc[k]) * 1e3);
  $("#massTop").innerHTML = `
    <div class="panel card"><h3>Deployable mass</h3><div class="big">${fx(dep * 1e3, 0)}<small>g</small></div>
      <dl class="kv"><dt>${2 * p.N} links</dt><dd>${fx(g.links * 1e3, 1)} g</dd><dt>${3 * p.N + 2} pins</dt><dd>${fx(g.pins * 1e3, 1)} g</dd><dt>Top section</dt><dd>${fx(g.top * 1e3, 0)} g</dd><dt>Slider and spring</dt><dd>${fx(g.slider * 1e3, 1)} g</dd><dt>Spacecraft body</dt><dd>${fx(g.body * 1e3, 0)} g</dd></dl></div>
    <div class="panel card"><h3>Length and centre of mass</h3><div class="big">${fx(Ls * 1e3, 0)} → ${fx(Ld * 1e3, 0)}<small>mm stack height</small></div>
      <dl class="kv"><dt>System CM, stowed (x, y, z)</dt><dd>${ms.rc.map((v) => fx(v * 1e3, 1)).join(", ")} mm</dd><dt>System CM, deployed</dt><dd>${md.rc.map((v) => fx(v * 1e3, 1)).join(", ")} mm</dd><dt>CM moves</dt><dd>${fx(Math.hypot(...dcm), 1)} mm, mostly along ${axisName(dcm)}</dd></dl></div>
    <div class="panel card"><h3>Gravity-gradient check</h3><div class="big">${fx(ed.vals[2] / ed.vals[0], 0)}<small>: 1 inertia ratio deployed</small></div>
      <dl class="kv"><dt>Principal moments, stowed</dt><dd>${es.vals.map((v) => v.toExponential(2)).join(", ")}</dd><dt>Principal moments, deployed</dt><dd>${ed.vals.map((v) => v.toExponential(2)).join(", ")}</dd><dt>Minimum-inertia axis, deployed</dt><dd>${minAxis} ${minAxis === "z" ? '<span class="pill good">along the boom</span>' : '<span class="pill bad">not the boom</span>'}</dd></dl>
      <p class="muted" style="font-size:12.5px">Gravity gradient holds the minimum-inertia axis toward nadir, so that axis has to be the boom. Restoring torque scales with I<sub>max</sub> − I<sub>min</sub>: ${fx(ed.vals[2] - ed.vals[0], 3)} kg·m² deployed vs ${fx(es.vals[2] - es.vals[0], 4)} stowed.</p></div>`;
  const tr = B.track;
  if (tr) {
    const ext = tr.map((r) => r.L * 1e3), ev = tr.map((r) => sortedEig(r.I).vals);
    drawChart($("#cInertia"), { x: { label: "stack height (mm)", tipLabel: "height", unit: "mm" }, y: { label: "kg·m²", log: true, unit: "kg·m²", fmtTip: (v) => v.toExponential(3) },
      series: [{ name: "I max", x: ext, y: ev.map((v) => v[2]), color: "--s2" }, { name: "I mid", x: ext, y: ev.map((v) => v[1]), color: "--s3", dash: true }, { name: "I min (boom axis)", x: ext, y: ev.map((v) => v[0]), color: "--s1" }], cursorKind: "ext" });
  }
  const cum = (rep) => { const pts = rep.points.filter((q) => q.name !== "body").map((q) => [q.r[2] - p.mount[2], q.m]).sort((a, b) => a[0] - b[0]); let c = 0; return { x: pts.map((q) => q[0] * 1e3), y: pts.map((q) => (c += q[1]) * 1e3) }; };
  const cs = cum(ms), cd = cum(md);
  drawChart($("#cCum"), { x: { label: "height above pin A (mm)", tipLabel: "height", unit: "mm" }, y: { label: "g", unit: "g", min: 0 }, series: [{ name: "stowed", x: cs.x, y: cs.y, color: "--s4" }, { name: "deployed", x: cd.x, y: cd.y, color: "--s1" }] });
  const tens = (rep, e, name) => `<table><thead><tr><th>${name}</th><th>x</th><th>y</th><th>z</th></tr></thead><tbody>${["x", "y", "z"].map((ax, i) => `<tr><td>${ax}</td>${rep.I[i].map((v) => `<td>${v.toExponential(4)}</td>`).join("")}</tr>`).join("")}<tr><td>principal</td>${e.vals.map((v) => `<td>${v.toExponential(4)}</td>`).join("")}</tr></tbody></table>`;
  $("#tensors").innerHTML = tens(ms, es, "Stowed") + "<div style='height:10px'></div>" + tens(md, ed, "Deployed") + `<p class="muted" style="font-size:12px;margin-top:8px">Body frame: x out of the face the boom sits on, y across the base bar (pin A to pin B), z along the boom. Origin at the centre of the ${p.bus_dims.map((v) => fx(v * 1e3, 0)).join(" × ")} mm body.</p>`;
  const tot = md.M;
  const rows = [["Links", 2 * p.N, md.plate.m, g.links], [p.cap_on ? "Pins with 2 caps each" : "Pins", 3 * p.N + 2, md.pin, g.pins], ["Top section", 1, g.top, g.top], ["Slider and spring", 1, g.slider, g.slider], ["Spacecraft body", 1, g.body, g.body]];
  $("#massBreak").innerHTML = `<table><thead><tr><th>Part</th><th>Count</th><th>Each (g)</th><th>Total (g)</th><th>Share</th></tr></thead><tbody>${rows.map((r) => `<tr><td>${r[0]}</td><td>${r[1]}</td><td>${fx(r[2] * 1e3, 3)}</td><td>${fx(r[3] * 1e3, 1)}</td><td>${fx(r[3] / tot * 100, 1)}%</td></tr>`).join("")}<tr><td><b>Total</b></td><td></td><td></td><td>${fx(tot * 1e3, 1)}</td><td>100%</td></tr></tbody></table>
    <p class="muted" style="font-size:12px;margin-top:8px">Link ${fx(p.link_len * 1e3, 1)} × ${fx(p.link_w * 1e3, 1)} × ${fx(p.link_t * 1e3, 1)} mm, ${esc(p.link_mat)}, three Ø${fx(p.hole_d * 1e3, 2)} mm holes. Pin Ø${fx(p.pin_d * 1e3, 2)} × ${fx(p.pin_len * 1e3, 1)} mm ${esc(p.pin_mat)}.</p>`;
  $("#pointsTbl").innerHTML = `<table><thead><tr><th>Body</th><th>Mass (g)</th><th>x (mm)</th><th>y (mm)</th><th>z (mm)</th></tr></thead><tbody>${md.points.map((q) => `<tr><td>${esc(q.name.length < 4 && /^[PM]\d/.test(q.name) ? jointLabel(q.name) : q.name)}</td><td>${fx(q.m * 1e3, 3)}</td>${q.r.map((v) => `<td>${fx(v * 1e3, 2)}</td>`).join("")}</tr>`).join("")}</tbody></table>`;
}

// ------------------------------------------------------------------ solar shards
function bindSolar() {
  makeChart($("#cSolarBeta"), "Orbit-average power vs Sun angle", "Boom cells only, ideal attitude, by yaw of the link faces from the flight direction");
  makeChart($("#cSolarOrbit"), "Power around one orbit", "At the Sun angle and yaw set under Design, Solar");
}
function linkSVG(p, lay) {
  const L = p.link_len, W = p.link_w, l = p.pitch, k = p.solar_keep, sc = 640 / (L * 1.08), ox = 320, oy = 46;
  const X = (x) => (ox + x * sc).toFixed(1), Y = (y) => (oy - y * sc).toFixed(1);
  const holes = [-l / 2, 0, l / 2];
  return `<svg viewBox="0 0 640 92" style="width:100%;max-width:760px;display:block" role="img" aria-label="Link face with solar shards">
    <rect x="${X(-L / 2)}" y="${Y(W / 2)}" width="${(L * sc).toFixed(1)}" height="${(W * sc).toFixed(1)}" rx="${p.end_shape === "rect" ? 2 : (W * sc / 2).toFixed(1)}" fill="var(--panel-2)" stroke="var(--ink-3)" stroke-width="1"/>
    ${holes.map((x) => `<circle cx="${X(x)}" cy="${Y(0)}" r="${(k / 2 * sc).toFixed(1)}" fill="none" stroke="var(--ink-3)" stroke-dasharray="3 3" stroke-width="0.8"/><circle cx="${X(x)}" cy="${Y(0)}" r="${(p.hole_d / 2 * sc).toFixed(1)}" fill="var(--bg)" stroke="var(--ink-2)"/>`).join("")}
    ${lay.shards.map((s) => `<polygon points="${s.poly.map((q) => X(q[0]) + "," + Y(q[1])).join(" ")}" fill="#1f3b73" stroke="#7fa2d9" stroke-width="0.6"/>`).join("")}
  </svg>`;
}
function renderSolar() {
  const p = curParams();
  const lay = DL.shardLayout(p, 11), e = DL.solarEstimate(p);
  const cell = DL.SOLAR_CELLS[p.solar_cell];
  $("#solarTop").innerHTML = `
    <div class="panel card"><h3>Cells</h3><div class="big">${fx(e.Atotal * 1e4, 1)}<small>cm² on the boom</small></div>
      <dl class="kv"><dt>Per link face</dt><dd>${fx(lay.area * 1e6, 0)} mm² of ${fx(lay.free * 1e6, 0)} mm² free (${fx(lay.area / lay.free * 100, 0)}%)</dd><dt>Faces</dt><dd>${2 * p.N} (one per link, ${p.N} each way)</dd><dt>Cell</dt><dd>${esc(p.solar_cell)}</dd><dt>Efficiency in space</dt><dd>${fx(p.solar_eta * 100, 1)}% at 25 °C, ${fx(p.solar_T, 0)} °C used</dd></dl>
      ${cell ? `<p class="muted" style="font-size:12px">${esc(cell.note)}</p>` : ""}</div>
    <div class="panel card"><h3>Full Sun on one side</h3><div class="big">${fx(e.Pnormal, 2)}<small>W</small></div>
      <dl class="kv"><dt>Power density</dt><dd>${fx(e.Pd, 0)} W/m² of cell</dd><dt>Both sides can't face the Sun at once</dt><dd>one layer's cells at a time</dd></dl></div>
    <div class="panel card"><h3>Orbit average</h3><div class="big">${fx(e.avg, 2)}<small>W</small></div>
      <dl class="kv"><dt>Sun angle (beta)</dt><dd>${fx(p.solar_beta_deg, 0)}°</dd><dt>Yaw of the faces</dt><dd>${fx(p.solar_yaw_deg, 0)}°</dd><dt>Peak</dt><dd>${fx(e.peak, 2)} W</dd><dt>In Earth's shadow</dt><dd>${fx(e.eclipse * 100, 0)}% of the orbit</dd></dl></div>`;
  $("#solarLink").innerHTML = linkSVG(p, lay);
  $("#solarLinkNote").textContent = `Dashed circles: ${fx(p.solar_keep * 1e3, 1)} mm keep-out around each hole (cap plus margin). Blue: working shards covering ${fx(p.solar_fill * 100, 0)}% of the free face (set under Design). Shapes are illustrative; the area is what the power uses.`;
  const betas = []; for (let b = 0; b <= 80; b += 2.5) betas.push(b);
  const yaws = [0, 30, 60, 90];
  drawChart($("#cSolarBeta"), { x: { label: "Sun angle beta (°)", unit: "°" }, y: { label: "W", unit: "W", min: 0 },
    series: yaws.map((y, i) => ({ name: "yaw " + y + "°", x: betas, y: betas.map((b) => DL.solarEstimate(p, b, y).avg), color: "--s" + (i + 1) })) });
  const ang = e.trace.map((_, i) => i * 360 / e.trace.length);
  drawChart($("#cSolarOrbit"), { x: { label: "position in orbit (° from the Sun-side noon)", unit: "°" }, y: { label: "W", unit: "W", min: 0 }, series: [{ name: "boom power", x: ang, y: e.trace, color: "--s1" }] });
}

// ------------------------------------------------------------------ design form
const MM = 1e-3, G = 1e-3;
const FIELDS = [
  ["Linkage", [
    ["N", "Stages", "", 1, 1], ["pitch", "Pin pitch, hole to hole", "mm", MM, 0.01], ["link_len", "Link length", "mm", MM, 0.1], ["link_w", "Link width", "mm", MM, 0.1],
    ["link_t", "Link thickness", "mm", MM, 0.1], ["hole_d", "Hole diameter", "mm", MM, 0.01], ["end_shape", "Link ends", "select", null, null, { rect: "Square", round: "Rounded" }],
    ["layer_gap", "Gap between the two layers", "mm", MM, 0.1, null, "Rough estimate 5 to 9 mm"], ["alpha_stow_deg", "Stowed link angle", "deg", 1, 0.01, null, "From the boom axis; 90 is flat"], ["alpha_final_deg", "Deployed (latched) angle", "deg", 1, 0.1],
    ["env_len", "Envelope the stowed boom must fit", "mm", MM, 1, null, "2U = 227 mm"], ["stow_clear", "Clearance between parallel links", "mm", MM, 0.1, null, "Sets the closest stow angle"],
  ]],
  ["Link material", [
    ["link_mat", "Preset", "select", null, null, "MAT"], ["link_rho", "Density", "kg/m³", 1, 1], ["link_E", "Young's modulus, nominal", "GPa", 1e9, 0.1], ["link_E_lo", "Modulus, low end (buckling)", "GPa", 1e9, 0.1], ["link_E_hi", "Modulus, high end (latch stiffness)", "GPa", 1e9, 0.1],
    ["link_sy", "Yield strength, weakest direction", "MPa", 1e6, 0.1], ["link_su", "Ultimate strength, weakest direction", "MPa", 1e6, 0.1], ["bearing_k", "Bearing allowable / yield", "×", 1, 0.05],
  ]],
  ["Pins", [
    ["pin_d", "Pin diameter", "mm", MM, 0.01], ["pin_len", "Pin length", "mm", MM, 0.1, null, "Blank = 2 link thicknesses + gap"], ["pin_mat", "Pin material", "select", null, null, "PMAT"], ["pin_sy", "Pin yield strength", "MPa", 1e6, 1], ["pin_rho", "Pin density", "kg/m³", 1, 1], ["pin_E", "Pin Young's modulus", "GPa", 1e9, 1], ["washer_kg", "Washers and clips per pin", "g", G, 0.01],
  ]],
  ["Caps (sleeves holding the pins)", [
    ["cap_on", "Caps", "select", null, null, { "true": "On: link hole holds a cap", "false": "Off: pin straight in the link hole" }],
    ["cap_mat", "Cap material", "select", null, null, "CMAT"], ["cap_od", "Cap outside diameter", "mm", MM, 0.1, null, "Also the link hole size"], ["cap_len", "Cap length in the link", "mm", MM, 0.1],
    ["cap_protrude", "Cap sticks out into the gap", "mm", MM, 0.1, null, "Each side; the clear gap between caps is the layer gap minus twice this"],
    ["cap_sy", "Cap yield strength", "MPa", 1e6, 0.1], ["cap_E", "Cap Young's modulus", "GPa", 1e9, 0.01], ["cap_rho", "Cap density", "kg/m³", 1, 1],
    ["rot_at", "Where it slides", "select", null, null, { pin: "Pin turns inside its caps", cap: "Caps turn inside the links" }],
  ]],
  ["Solar shards", [
    ["solar_on", "Show on the boom", "select", null, null, { "true": "On", "false": "Off" }], ["solar_cell", "Cell type", "select", null, null, "SCELL"],
    ["solar_eta", "Efficiency in space (AM0, 25 °C)", "%", 0.01, 0.1], ["solar_tc", "Power change per °C", "%/°C", 0.01, 0.01], ["solar_T", "Cell temperature", "°C", 1, 1],
    ["solar_fill", "Free face covered by working shards", "%", 0.01, 1, null, "Shards are irregular and some don't work"], ["solar_keep", "Keep-out around each hole", "mm", MM, 0.1, null, "Diameter; blank = cap + 2 mm"],
    ["solar_alt_km", "Orbit altitude", "km", 1, 1], ["solar_beta_deg", "Sun angle to the orbit plane (beta)", "deg", 1, 1, null, "Changes over the year; unknown until the launch is"], ["solar_yaw_deg", "Yaw of the link faces from the flight direction", "deg", 1, 1],
  ]],
  ["Kickoff spring", [
    ["kick_F", "Force at the stowed position", "mN", 1e-3, 1, null, "Pushes pin B toward pin A, falling to zero over its stroke"], ["kick_stroke", "Stroke", "mm", MM, 0.1],
  ]],
  ["Top section and body", [
    ["top_kg", "Top section mass", "g", G, 1], ["top_dims.0", "Top section width (y)", "mm", MM, 1], ["top_dims.1", "Top section depth (x)", "mm", MM, 1], ["top_dims.2", "Top section thickness (z)", "mm", MM, 1],
    ["base_kg", "Spacecraft body mass", "kg", 1, 0.1], ["bus_dims.0", "Body size x", "mm", MM, 1], ["bus_dims.1", "Body size y", "mm", MM, 1], ["bus_dims.2", "Body size z", "mm", MM, 1],
  ]],
  ["Environment", [
    ["env", "Where it deploys", "select", null, null, { orbit: "In orbit, free-floating", ground_horizontal: "Bench, flat on air table", ground_vertical: "Bench, vertical in 1 g", offload: "Vertical with counterweight" }],
    ["table_mu", "Table friction (flat bench)", "μ", 1, 0.01, null, "0 for an air table"], ["counterweight_kg", "Counterweight", "g", G, 1, null, "For the counterweight option"],
    ["spin_degps", "Body turning when deployment starts", "°/s", 1, 0.1, null, "In orbit only. 0 = still (after detumble). Up to 10 °/s at release"],
    ["spin_axis", "Turning about", "select", null, null, { x: "x: boom swings end over end in its own plane", y: "y: boom swings end over end across its plane", z: "z: spin about the boom" }],
  ]],
  ["Constant-force spring", [
    ["spring_F", "Rated force", "mN", 1e-3, 0.1], ["spring_tol", "Force tolerance (±)", "%", 0.01, 1], ["spring_retract", "Delivered force factor", "%", 0.01, 1, null, "Hysteresis and drum friction"],
    ["spring_D", "Drum diameter", "mm", MM, 0.1, null, "Force ramps to full over 1.25 diameters"], ["drum_off", "Drum behind pin A", "mm", MM, 0.1], ["spring_len", "Usable strip length", "mm", MM, 1], ["spring_kg", "Moving spring mass", "g", G, 0.01], ["slider_kg", "Slider mass", "g", G, 0.1],
    ["spring_curve", "Measured force curve", "curve", null, null, null, "One pair per line: strip extension (mm), force while winding in (mN). Replaces the rated force and ramp. Leave empty to use the rated force."],
  ]],
  ["Friction", [
    ["joint", "Joint type", "select", null, null, "JOINT", "Fills the six values below from typical ranges; editing any of them makes it Custom"],
    ["mu_pin", "Pin friction, sliding", "μ", 1, 0.01], ["mu_pin_s", "Pin friction, static", "μ", 1, 0.01], ["mu_slot", "Slot friction, sliding", "μ", 1, 0.01], ["mu_slot_s", "Slot friction, static", "μ", 1, 0.01], ["mu_lo", "Friction band, low end", "μ", 1, 0.01, null, "Strong-end sizing and Monte Carlo"], ["mu_hi", "Friction band, high end", "μ", 1, 0.01, null, "Weak-end sizing, Monte Carlo and the motorization worst case"],
    ["pin_fric_k", "Pin contact model", "select", null, null, { "1": "New pin (μ r R)", "1.2732": "Worn pin (4/π μ r R)" }], ["pin_fric_bend", "Pin bending friction term", "select", null, null, { "false": "Off", "true": "On (sensitivity)" }],
    ["pin_preload_N", "Axial clamp preload per pin", "N", 1, 0.01, null, "Washer or head face friction"],
  ]],
  ["Latch", [
    ["stop_k", "Stop stiffness at pin B", "N/m", 1, 1, null, "Blank = pin bending plus chain stretch"], ["damper_c", "Damper on the slider", "N·s/m", 1, 0.01], ["latch_v_limit", "Latch speed limit", "cm/s", 0.01, 0.01, null, "Blank = from strength"],
  ]],
  ["Requirements and factors", [
    ["FS", "Factor of safety on yield", "×", 1, 0.1], ["kt_hole", "Stress concentration at holes", "×", 1, 0.1, null, "1 = net-section yield; about 2.2 for brittle prints"], ["t_deploy_max", "Must latch within", "s", 1, 1], ["FS_u", "Factor on ultimate, links at holes", "×", 1, 0.1, null, "Blank = auto: 2.0 non-metals at discontinuities, 1.4 metals (NASA-STD-5001B)"],
    ["ecss_ks", "Spring derating (ECSS 4.7.5.3.2e)", "×", 1, 0.05, null, "0.8 without ageing data"], ["fric_measured", "Friction data source (ECSS)", "select", null, null, { "false": "Theoretical (factor 3)", "true": "Measured, approved test (factor 1.5)" }],
    ["nasa_level", "Torque data source (NASA-STD-5017B)", "select", null, null, { analysis: "Analysis (3.0 / 1.5 / 1.25)", test: "Development or qualification test (2.5 / 1.35 / 1.15)", flight: "Flight acceptance at extremes (2.0 / 1.25 / 1.1)" }],
    ["hyst_frac", "Hysteresis resistance", "% of drive", 0.01, 1], ["harness_N", "Harness drag at pin B", "mN", 1e-3, 0.1],
  ]],
];
function getK(obj, key) { const [k, i] = key.split("."); return i === undefined ? obj[k] : (obj[k] || [])[+i]; }
function renderDesign() {
  const p = curParams(), D = DL.params({}), host = $("#designForm");
  host.innerHTML = FIELDS.map(([grp, fl]) => `<fieldset><legend>${grp}</legend>${fl.map((f) => {
    const [key, label, unit, scale, step, opts, hint] = f, id = "f-" + key.replace(".", "_");
    const val = getK(p, key), def = getK(D, key);
    const changed = key.split(".")[0] in STATE.U;
    if (unit === "curve") {
      const txt = Array.isArray(val) ? val.map((r) => `${+(r[0] * 1e3).toFixed(3)}, ${+(r[1] * 1e3).toFixed(4)}`).join("\n") : "";
      return `<div class="fld wide ${changed ? "changed" : ""}" style="grid-template-columns:1fr"><label for="${id}">${label}</label><textarea id="${id}" data-key="${key}" data-orig="${esc(txt)}" rows="4" style="font-family:var(--f-mono);background:var(--panel-2);border:1px solid var(--rule);border-radius:4px;padding:5px 7px;width:100%">${esc(txt)}</textarea>${hint ? `<span class="hint">${hint}</span>` : ""}</div>`;
    }
    if (unit === "select") {
      const o = opts === "JOINT" ? Object.assign({}, ...Object.keys(DL.JOINTS).map((k) => ({ [k]: k })), { Custom: "Custom" }) : opts === "MAT" ? Object.assign({}, ...Object.keys(DL.MATERIALS).map((k) => ({ [k]: k })), { Custom: "Custom" }) : opts === "PMAT" ? Object.assign({}, ...Object.keys(DL.PIN_MATERIALS).map((k) => ({ [k]: k })), { Custom: "Custom" }) : opts === "CMAT" ? Object.assign({}, ...Object.keys(DL.CAP_MATERIALS).map((k) => ({ [k]: k })), { Custom: "Custom" }) : opts === "SCELL" ? Object.assign({}, ...Object.keys(DL.SOLAR_CELLS).map((k) => ({ [k]: k })), { Custom: "Custom" }) : opts;
      return `<div class="fld wide ${changed ? "changed" : ""}"><label for="${id}">${label}${hint ? `<span class="hint" style="display:block">${hint}</span>` : ""}</label><select id="${id}" data-key="${key}" data-orig="${esc(String(val))}">${Object.entries(o).map(([v, t]) => `<option value="${esc(v)}" ${String(v) === String(val) ? "selected" : ""}>${esc(t)}</option>`).join("")}</select></div>`;
    }
    const nullable = key === "stop_k" || key === "latch_v_limit" || key === "FS_u" || key === "pin_len" || key === "solar_keep";
    const shown = nullable && !(STATE.U[key] > 0) ? "" : +((val / scale).toPrecision(6));
    return `<div class="fld ${changed ? "changed" : ""}"><label for="${id}">${label}</label><input id="${id}" type="number" step="${step}" data-key="${key}" data-scale="${scale}" data-orig="${shown}" value="${shown}" ${nullable ? `placeholder="auto ${key === "stop_k" ? sig(p.stop_k, 3) : key === "FS_u" ? p.FS_u : key === "pin_len" ? fx(p.pin_len * 1e3, 1) : key === "solar_keep" ? fx(p.solar_keep * 1e3, 1) : ""}"` : ""}><span class="u">${unit}</span>${hint ? `<span class="hint">${hint}</span>` : ""}</div>`;
  }).join("")}</fieldset>`).join("");
  host.querySelectorAll("[data-key]").forEach((el) => el.addEventListener("change", () => { el.closest(".fld").classList.add("changed"); $("#dMsg").textContent = "Changed. Press Run this design."; }));
}
function readDesign() {
  const over = {};
  $$("#designForm [data-key]").forEach((el) => {
    const key = el.dataset.key, [k, i] = key.split(".");
    if (el.value === el.dataset.orig) return;
    let v;
    if (el.tagName === "TEXTAREA") {
      const rows = el.value.split(/\n/).map((l) => l.split(/[,;\s\t]+/).filter(Boolean).map(Number)).filter((r) => r.length >= 2 && r.every(isFinite));
      over[k] = rows.length >= 2 ? rows.map((r) => [r[0] / 1e3, r[1] / 1e3]).sort((x, y) => x[0] - y[0]) : null;
      if (over[k] === null) over[k] = undefined;
      return;
    }
    if (el.tagName === "SELECT") v = el.value === "true" ? true : el.value === "false" ? false : (key === "pin_fric_k" ? +el.value : el.value);
    else if (el.value === "" ) v = (k === "stop_k" || k === "latch_v_limit" || k === "FS_u" || k === "pin_len" || k === "solar_keep") ? null : undefined;
    else v = (+el.value) * (+el.dataset.scale);
    if (v === undefined || (typeof v === "number" && !isFinite(v))) return;
    if (k === "N") v = Math.max(1, Math.round(v));
    if (i !== undefined) { over[k] = over[k] || getK(curParams(), k).slice(); over[k][+i] = v; }
    else over[k] = v;
  });
  // editing a material property switches the preset to Custom
  const p = curParams();
  for (const [mk, props] of [["link_mat", ["link_rho", "link_E", "link_E_lo", "link_E_hi", "link_sy", "link_su", "bearing_k", "link_metal"]], ["pin_mat", ["pin_sy", "pin_rho", "pin_E"]], ["cap_mat", ["cap_sy", "cap_rho", "cap_E"]], ["solar_cell", ["solar_eta", "solar_tc"]], ["joint", ["mu_pin", "mu_pin_s", "mu_slot", "mu_slot_s", "mu_lo", "mu_hi"]]]) {
    const mat = over[mk] !== undefined ? over[mk] : p[mk];
    if (mat !== p[mk] && mat !== "Custom") { props.forEach((q) => { over[q] = undefined; }); continue; }   // new preset: its own values
    if (props.some((q) => over[q] !== undefined) || mat === "Custom") {
      over[mk] = "Custom";
      props.forEach((q) => { if (over[q] === undefined) over[q] = p[q]; });   // keep the values in use, not the PLA defaults
    }
  }
  if (over.stop_k === null) over.stop_k = undefined;
  if (over.latch_v_limit === null) over.latch_v_limit = undefined;
  if (over.FS_u === null) over.FS_u = undefined;
  if (over.pin_len === null) over.pin_len = undefined;
  if (over.solar_keep === null) over.solar_keep = undefined;
  return over;
}
function bindDesign() {
  $("#dApply").addEventListener("click", () => {
    const over = readDesign();
    const POS = ["spring_F", "top_kg", "base_kg", "link_len", "link_w", "link_t", "pitch", "pin_d", "hole_d", "cap_od", "cap_len", "spring_D", "spring_len", "t_deploy_max", "FS", "stop_k"];
    const NONNEG = ["mu_pin", "mu_pin_s", "mu_slot", "mu_slot_s", "mu_lo", "mu_hi", "layer_gap", "kick_F", "kick_stroke", "slider_kg", "spring_kg", "counterweight_kg", "table_mu", "spin_degps", "solar_fill", "stow_clear", "cap_protrude"];
    const badK = Object.keys(over).find((k) => typeof over[k] === "number" && ((POS.includes(k) && !(over[k] > 0)) || (NONNEG.includes(k) && over[k] < 0)));
    if (badK) { const el = $(`#designForm [data-key="${badK}"]`); const lab = el ? el.closest(".fld").querySelector("label").textContent : badK;
      $("#dMsg").textContent = lab + " must be " + (POS.includes(badK) ? "above 0" : "0 or more") + ". Nothing was changed."; if (el) { el.setAttribute("aria-invalid", "true"); el.focus(); } return; }
    if (typeof over.solar_fill === "number" && over.solar_fill > 1) { $("#dMsg").textContent = "Shard coverage can't be above 100%. Nothing was changed."; return; }
    const sa = over.alpha_stow_deg !== undefined ? over.alpha_stow_deg : curParams().alpha_stow_deg;
    if (!(sa > 0 && sa < 90)) { $("#dMsg").textContent = "The stowed angle must be below 90° (links flat). Nothing was changed."; return; }
    if (["mu_pin", "mu_slot"].some((k) => typeof over[k] === "number" && over[k] > 1)) { $("#dMsg").textContent = "Friction μ above 1 is outside any dry pin joint. Nothing was changed."; return; }
    const keep = {}; for (const k in over) keep[k] = over[k];
    setU(keep);
    if (STATE.U.link_mat === "Custom") STATE.U.link_mat = "Custom";
    const p = curParams();
    if (p.pitch > p.link_len - p.hole_d) { $("#dMsg").textContent = "Pin pitch must be shorter than the link minus one hole."; return; }
    if (!(p.alpha_final_deg < p.alpha_stow_deg)) { $("#dMsg").textContent = "The deployed angle must be smaller than the stowed angle."; return; }
    $("#dMsg").textContent = "Running...";
    renderDesign(); runMain(); location.hash = "#deploy";
  });
  $("#dImport").addEventListener("change", async (e) => {
    const f = e.target.files && e.target.files[0]; if (!f) return;
    try {
      const obj = JSON.parse(await f.text());
      const known = Object.keys(obj).filter((k) => k in DL.DEFAULTS);
      if (!known.length) throw new Error("no Deployment Lab parameters in this file");
      const over = {}; for (const k of known) over[k] = obj[k];
      if (["mu_pin", "mu_pin_s", "mu_slot", "mu_slot_s", "mu_lo", "mu_hi"].some((k) => k in over) && !("joint" in over)) over.joint = "Custom";
      setU(over); renderDesign(); runMain();
      $("#dMsg").textContent = "Loaded " + known.length + " measured values from " + f.name + ": " + known.join(", ") + ".";
    } catch (err) { $("#dMsg").textContent = "Could not load " + f.name + ": " + err.message; }
    e.target.value = "";
  });
  $("#dReset").addEventListener("click", () => { STATE.U = {}; try { localStorage.removeItem("deploylab-U"); } catch (e) { /* storage unavailable */ } renderDesign(); runMain(); $("#dMsg").textContent = "Back to the prototype."; });
}

// ------------------------------------------------------------------ validation
function renderValidation() {
  const B = STATE.main, s = B && B.sim;
  const proto = DL.params({}), pl = DL.linkPlate(Object.assign({}, proto, { link_rho: 1 }));
  const vol = pl.m * 1e9, izz = pl.Iww * 1e15;
  const items = [
    ["CAD", "Link mass properties match Assembly 1.step", `Volume ${fx(vol, 3)} mm³ (CAD 4393.971), in-plane inertia ${fx(izz, 1)} mm⁵ (CAD 2,969,288.6) for the 90 × 10 × 5 mm link with three Ø3 mm holes.`, Math.abs(vol / 4393.971 - 1) < 1e-4 ? "good" : "warn"],
    ["Physics", "Pin forces agree with the equation of motion", "On the bench, the stage-by-stage Newton-Euler sweep gives the same link acceleration as Lagrange's equation with the exact generalized mass, to 6 decimal places, with and without friction. In orbit see the live force-balance check.", "good"],
    ["Physics", "Static lever law", "With gravity on the top section only, the force needed at pin B equals the top-section weight times N·tan α, as the hand calculation predicts.", "good"],
    ["Code", "Verification suite (Nov 2026)", "verification/run_all.py: 36 tests against references written separately from this code. Joint positions, Jacobians and the generalized mass (base fixed and free floating) match a SymPy derivation to 1e-15; a 125-equation Newton-Euler solve matches the pin forces to 1e-14 and, with Coulomb friction, the acceleration to 2e-9; frictionless deploy time and latch speed match energy quadrature to 1e-8; breakaway, friction share, latch impact, lever law, strength checks and ECSS/NASA margins match hand or independent calculations. It found and fixed: linear interpolation of the orbit mass table (3e-6), a loose friction-iteration tolerance, a rounded-link inertia term (2.3%), and material properties being overwritten by the preset.", "good"],
    ["Code", "Independent Python twin", "A separate Python implementation that solves all pin forces in one simultaneous system (with its own Newton-type friction solve) matches this engine on 12 shared golden states: 1e-14 without friction, 3e-6 with friction. The shared states caught a non-converged friction iteration in the Python twin near 15°, now fixed.", "good"],
    ["Code", "Whole deployment, two codes", "Bench case, 2 N spring, no top section: link angle over time agrees within 0.011°, latch time 5.504 s here vs 5.489 s in Python (fixed-step RK4, 0.3%).", "good"],
    ["Numerics", "Step-size independence and order", "Latch speed changes by less than 0.01% between maximum steps of 0.25 s and 3 s. With fixed steps the Dormand-Prince stepper shows an observed order of 4.7 (theory 5).", "good"],
    ["Numerics", "Friction solver", "Coupled friction and acceleration are solved by Anderson-accelerated iteration; it matches the slower reference secant solver to 1e-8 relative across angles and environments.", "good"],
  ];
  if (s && s.deployed) {
    const H = s.H, i = H.t.length - 2, wsp = H.Wsp[i], rest = H.KE[i] + H.Wfr[i] + H.PE[i];
    const err = Math.abs(wsp - rest) / Math.max(Math.abs(wsp), 1e-30);
    items.unshift(["Live", "Energy balance on the current run", `Spring work ${sig(wsp * 1e3, 4)} mJ = kinetic ${sig(H.KE[i] * 1e3, 4)} + friction ${sig(H.Wfr[i] * 1e3, 4)} + gravity ${sig(H.PE[i] * 1e3, 4)} mJ at the latch. Mismatch ${fx(err * 100, 3)}%.`, err < 0.01 ? "good" : "warn"]);
    const orb = B.p.env === "orbit";
    items.unshift(["Live", "Force balance at the slider", `The pin-force sweep runs from the top section down and closes on the slider; the leftover force there is at most ${orb ? fx(s.maxResid * 100, 2) + "%" : (s.maxResid * 100).toExponential(1) + "%"} of the spring force on this run.${orb ? " In orbit the pin forces leave out the body's slow rotation (a few degrees over the deploy); the motion itself uses the exact free-floating equations." : ""}`, s.maxResid < (orb ? 0.03 : 1e-6) ? "good" : "warn"]);
  }
  const cred = [
    ["Data pedigree", "Link geometry and mass from Assembly 1.step (exact match); link and pin strength from handbook or published coupon values", "Friction, spring curve, link material confirmed (coupons if printed), residual dipole", "warn"],
    ["Verification", "36 independent tests pass (verification/run_all.py): exact derivations to 1e-15, Newton-Euler forces to 1e-14, deploy time to 1e-8 against energy quadrature; Python twin and golden states in both suites", "None blocking", "good"],
    ["Validation", "None against hardware", "Flat deployment test with video and latch accelerometer, compared with ASME V&V 20", "bad"],
    ["Development technical review", "Independent code review (2026-11-07), fixes applied", "Review by a mechanisms engineer", "warn"],
    ["Development process and product management", "Source in git, tests (node check, pytest), versioned builds", "Formal defect log", "warn"],
    ["Use assessment", "Used inside its range: one-DOF rigid linkage, Coulomb friction, single latch impact", "Stated limits shown with each result", "good"],
    ["Input pedigree", "Inputs from CAD, datasheets and literature", "Measured friction band, spring curve and stop stiffness", "bad"],
    ["Uncertainty characterization", "Spring tolerance and friction band in the sizer; Monte Carlo with demonstrated reliability; Sobol indices", "Distributions fitted to test data instead of assumed uniform", "warn"],
    ["Results robustness", "Sweeps of friction, modulus, stop stiffness; step-size independence", "Clearance and link flex effects (beam model in ggsim only)", "warn"],
    ["Use and analysis technical review", "Results reviewed with the team", "Sign-off on the margins used for the design decision", "warn"],
    ["Use process and product management", "Units and frames stated in every view; runs reproducible from parameters", "Archive of the exact parameter set behind each presented number", "warn"],
  ];
  $("#cred tbody").innerHTML = cred.map(([f, e, m, st]) => `<tr><td>${esc(f)}</td><td style="text-align:left;white-space:normal;font-family:var(--f-body)">${esc(e)}</td><td style="text-align:left;white-space:normal;font-family:var(--f-body)">${esc(m)}</td><td><span class="pill ${st}">${{ good: "met", warn: "partial", bad: "open" }[st]}</span></td></tr>`).join("");
  $("#checks").innerHTML = items.map(([tag, t, d, st]) => `<li><div><span class="pill ${st}">${tag}</span></div><div><b>${esc(t)}</b><p class="muted" style="font-size:13px">${esc(d)}</p></div></li>`).join("");
  const p = curParams();
  const asum = [
    ["Assumed", "Link material: " + p.link_mat, `Density ${p.link_rho} kg/m³, E ${sig(p.link_E_lo / 1e9, 3)} to ${sig(p.link_E_hi / 1e9, 3)} GPa, yield ${sig(p.link_sy / 1e6, 3)} MPa, ultimate ${sig(p.link_su / 1e6, 3)} MPa, factor ${p.FS_u} on ultimate at holes (${p.link_metal ? "metal" : "non-metal"}). ${p.link_metal ? "Handbook minimums; confirm the alloy and temper." : "For a print, confirm material, infill and orientation, then replace with coupon results."}`],
    ["Assumed", "Pin material: " + p.pin_mat, `Yield ${sig(p.pin_sy / 1e6, 3)} MPa, Ø${fx(p.pin_d * 1e3, 2)} mm. Check against the supplier's data for the pins you bought.`],
    ["Assumed", "Friction: " + (p.joint || "Custom"), `Pins μ ${p.mu_pin} sliding / ${p.mu_pin_s} static, slot ${p.mu_slot} / ${p.mu_slot_s}, sized over the band μ ${p.mu_lo} to ${p.mu_hi}. Joint presets are typical handbook ranges at much higher loads than this mechanism's millinewtons. These drive every result; measure them on the prototype by pulling pin B slowly with a force gauge on an air table.`],
    ["Assumed", "Top section and body masses", `${fx(p.top_kg * 1e3, 0)} g top section, ${fx(p.base_kg, 2)} kg body. Placeholders until the payload is fixed.`],
    ["Model", "Rigid links, compliant latch", `Links and pins are rigid during travel. At the latch, pin bending and chain stretch give a stop stiffness of ${sig(p.stop_k / 1e3, 3)} kN/m, and the impact force grows with its square root. Hole bearing, the latch part itself and clearance would all soften it, so the latch speed limit is on the safe side; a measured value can be set under Design.`],
    ["Model", "Strength checks", `Pin shear and pin bending (single shear plane between the layers), hole bearing, link bending plus axial stress on the net section (stress concentration ×${p.kt_hole}), and Euler buckling of half-links, all at FS ${p.FS} on yield and ${p.FS_u} on ultimate.${p.link_metal ? "" : " For prints, layer adhesion can be much lower than the listed strength."}`],
    ["Model", "Pin forces in orbit", "The motion uses the exact free-floating equations. The pin-force sweep leaves out the body's slow rotation, so pin loads in orbit carry up to about 1% error (see the live force-balance check)."],
    ["Model", "Coulomb friction", `Pin friction torque is μ × pin radius × pin load at every joint, with relative rotation counted; slot friction is μ × normal force at pins B and D. At rest the static μ (${p.mu_pin_s}) is checked by limit equilibrium; once moving the kinetic μ (${p.mu_pin}) applies. In orbit with no pin preload the pin loads come from the spring itself, so friction scales with the spring and breakaway does not depend on spring size; pin clamp preload (${p.pin_preload_N} N) and harness drag (${fx((p.harness_N || 0) * 1e3, 1)} mN), set under Design, are what stop a weak spring.`],
    ["Model", "Spring", "Constant force after the strip leaves the drum (smooth ramp over 1.25 drum diameters), scaled by the tolerance and the delivered force factor."],
    ["Model", "Latch holds", "The latch catches on first contact; rebound and post-latch vibration are not modelled."],
  ];
  $("#assumptions").innerHTML = asum.map(([tag, t, d]) => `<li><div><span class="pill ${tag === "Assumed" ? "warn" : "info"}">${tag}</span></div><div><b>${esc(t)}</b><p class="muted" style="font-size:13px">${esc(d)}</p></div></li>`).join("");
}
