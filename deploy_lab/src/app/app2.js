// ------------------------------------------------------------------ 3D view
/* three.js frames: boom group local axes = P frame (X = u across, Y = v along the boom, Z = w out of the face).
 * Craft group = body frame B mapped to (X, Y, Z) = (By, Bz, Bx). */
const G3 = { ok: false };
function mapB(r) { return [r[1], r[2], r[0]]; }
function initGL() {
  if (!window.THREE) return false;
  const T = THREE;
  try {
    G3.renderer = new T.WebGLRenderer({ antialias: true, preserveDrawingBuffer: false });
  } catch (e) { return false; }
  G3.renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
  G3.renderer.domElement.className = "gl";
  G3.scene = new T.Scene();
  G3.camera = new T.PerspectiveCamera(32, 1, 0.003, 60);
  G3.controls = T.OrbitControls ? new T.OrbitControls(G3.camera, G3.renderer.domElement) : null;
  if (G3.controls) { G3.controls.enableDamping = true; G3.controls.dampingFactor = 0.12; G3.controls.minDistance = 0.08; G3.controls.maxDistance = 8;
    G3.controls.addEventListener("start", () => { const f = document.getElementById("tgFollow"); if (f) f.checked = false; }); }
  G3.scene.add(new T.HemisphereLight(0xf2f5ff, 0x30363e, 0.75));
  const d1 = new T.DirectionalLight(0xffffff, 0.85); d1.position.set(1.2, 2.2, 2.0); G3.scene.add(d1);
  const d2 = new T.DirectionalLight(0x9fc1ff, 0.35); d2.position.set(-2, 0.5, -1); G3.scene.add(d2);
  // stars (orbit) and floor grid (bench)
  const sg = new T.BufferGeometry(), pts = [];
  let s = 7; const rnd = () => { s = (s * 16807) % 2147483647; return s / 2147483647; };
  for (let i = 0; i < 900; i++) { const u = rnd() * 2 - 1, th = rnd() * Math.PI * 2, r = 9 + rnd() * 3, q = Math.sqrt(1 - u * u); pts.push(r * q * Math.cos(th), r * u, r * q * Math.sin(th)); }
  sg.setAttribute("position", new T.Float32BufferAttribute(pts, 3));
  G3.stars = new T.Points(sg, new T.PointsMaterial({ color: 0xc8d4e6, size: 0.022, sizeAttenuation: true, transparent: true, opacity: 0.8 }));
  G3.scene.add(G3.stars);
  G3.grid = new T.GridHelper(2, 40, 0x8899aa, 0x8899aa); G3.grid.material.transparent = true; G3.grid.material.opacity = 0.25;
  G3.scene.add(G3.grid);
  G3.craft = new T.Group(); G3.scene.add(G3.craft);
  G3.ok = true;
  G3.ro = new ResizeObserver(() => resizeGL());
  applyThemeGL();
  return true;
}
function applyThemeGL() {
  if (!G3.ok) return;
  const c = cssv("--scene") || "#0a0f14";
  G3.scene.background = new THREE.Color(c);
  const dark = new THREE.Color(c).getHSL({}).l < 0.4;
  G3.stars.material.opacity = dark ? 0.8 : 0.0;
  G3.grid.material.color = new THREE.Color(dark ? 0x7d8b99 : 0x6a7886);
}
function attachGL(host) {
  if (!G3.ok) return;
  if (G3.host === host) return;
  if (G3.host) G3.ro.unobserve(G3.host);
  G3.host = host; host.appendChild(G3.renderer.domElement); G3.ro.observe(host);
  resizeGL();
}
function resizeGL() {
  if (!G3.ok || !G3.host) return;
  const w = G3.host.clientWidth || 600, h = G3.host.clientHeight || 400;
  G3.renderer.setSize(w, h, false); G3.camera.aspect = w / h; G3.camera.updateProjectionMatrix();
  G3.dirty = true;
}
function disposeGroup(g) {
  g.traverse((o) => { if (o.geometry) o.geometry.dispose(); if (o.material) { (Array.isArray(o.material) ? o.material : [o.material]).forEach((m) => m.dispose()); } });
  while (g.children.length) g.remove(g.children[0]);
}
function linkGeometry(p) {
  const T = THREE, L = p.link_len, W = p.link_w, l = p.pitch, r = p.hole_d / 2;
  const sh = new T.Shape();
  if (p.end_shape === "rect") { sh.moveTo(-L / 2, -W / 2); sh.lineTo(L / 2, -W / 2); sh.lineTo(L / 2, W / 2); sh.lineTo(-L / 2, W / 2); sh.lineTo(-L / 2, -W / 2); }
  else { const s = L / 2 - W / 2; sh.moveTo(-s, -W / 2); sh.lineTo(s, -W / 2); sh.absarc(s, 0, W / 2, -Math.PI / 2, Math.PI / 2, false); sh.lineTo(-s, W / 2); sh.absarc(-s, 0, W / 2, Math.PI / 2, 3 * Math.PI / 2, false); }
  for (const x of [-l / 2, 0, l / 2]) { const h = new T.Path(); h.absarc(x, 0, r, 0, Math.PI * 2, true); sh.holes.push(h); }
  const g = new T.ExtrudeGeometry(sh, { depth: p.link_t, bevelEnabled: false, curveSegments: 18 });
  g.translate(0, 0, -p.link_t / 2);
  return g;
}
function buildCraft(p, joints) {
  if (!G3.ok) return;
  const T = THREE;
  disposeGroup(G3.craft);
  G3.p = p;
  const metal = (c, r, m) => new T.MeshStandardMaterial({ color: c, roughness: r === undefined ? 0.5 : r, metalness: m === undefined ? 0.5 : m });
  // spacecraft body
  const bd = p.bus_dims;
  const bus = new T.Mesh(new T.BoxGeometry(bd[1], bd[2], bd[0]), metal(0x9aa4ae, 0.6, 0.25));
  const busEdges = new T.LineSegments(new T.EdgesGeometry(bus.geometry), new T.LineBasicMaterial({ color: 0x2b3440 }));
  bus.add(busEdges);
  // a few solar-cell panels on the faces that are not the boom face
  const cellMat = new T.MeshStandardMaterial({ color: 0x1d2a4a, roughness: 0.3, metalness: 0.6 });
  for (const sx of [-1]) { const c = new T.Mesh(new T.PlaneGeometry(bd[1] * 0.86, bd[2] * 0.9), cellMat); c.position.set(0, 0, sx * (bd[0] / 2 + 0.0004)); c.rotation.y = Math.PI; bus.add(c); }
  for (const sx of [-1, 1]) { const c = new T.Mesh(new T.PlaneGeometry(bd[0] * 0.86, bd[2] * 0.9), cellMat); c.position.set(sx * (bd[1] / 2 + 0.0004), 0, 0); c.rotation.y = sx * Math.PI / 2; bus.add(c); }
  G3.bus = bus; G3.craft.add(bus);
  // boom group at pin A
  const boom = new T.Group(); boom.position.set(p.mount[1], p.mount[2], p.mount[0]); G3.boom = boom; G3.craft.add(boom);
  const t = p.link_t, gap = p.layer_gap, wBase = -(t + gap / 2) - p.base_t / 2;
  const base = new T.Mesh(new T.BoxGeometry(p.base_len, p.base_w, p.base_t), metal(0x5d6873, 0.45, 0.7));
  base.position.set(p.base_u0 + p.base_len / 2, 0, wBase); boom.add(base);
  const lg = linkGeometry(p);
  const isMetal = !!p.link_metal || /Carbon/.test(p.link_mat || "");
  const matP = new T.MeshStandardMaterial({ color: isMetal ? 0xb7c0c9 : 0xe4e7ea, roughness: isMetal ? 0.35 : 0.75, metalness: isMetal ? 0.7 : 0.0 });
  const matM = new T.MeshStandardMaterial({ color: isMetal ? 0x8fa3b8 : 0x8fb0cf, roughness: isMetal ? 0.35 : 0.75, metalness: isMetal ? 0.7 : 0.0 });
  G3.links = [];
  const shardMat = new T.MeshStandardMaterial({ color: 0x1f3b73, roughness: 0.25, metalness: 0.55, side: T.DoubleSide });
  const shardGeo = (seed) => {        // one link face's shards as a single geometry (layout from the engine)
    const lay = DL.shardLayout(p, seed), gs = lay.shards.map((s) => { const sh = new T.Shape(); s.poly.forEach((q, i) => i ? sh.lineTo(q[0], q[1]) : sh.moveTo(q[0], q[1])); return new T.ShapeGeometry(sh); });
    return gs;
  };
  for (let k = 0; k < p.N; k++) for (const sg of [1, -1]) {
    const m = new T.Mesh(lg, sg > 0 ? matP : matM); m.userData = { k, sg };
    m.position.z = (sg > 0 ? -1 : 1) * (t + gap) / 2; boom.add(m); G3.links.push(m);
    if (p.solar_on) for (const g of shardGeo(1 + 2 * k + (sg > 0 ? 0 : 1))) {     // outward face: away from the other layer
      const s = new T.Mesh(g, shardMat); s.position.z = (sg > 0 ? -1 : 1) * (t / 2 + 0.0002); m.add(s);
    }
  }
  const pg = new T.CylinderGeometry(p.pin_d / 2, p.pin_d / 2, p.pin_len, 14); pg.rotateX(Math.PI / 2);
  G3.pins = {};
  for (const j of joints) { const m = new T.Mesh(pg, metal(0x9aa5b1, 0.3, 0.8)); m.position.z = (j === "A" || j === "B") ? -p.base_t / 2 : 0; boom.add(m); G3.pins[j] = m; }
  // slider
  const sl = new T.Mesh(new T.BoxGeometry(0.009, Math.max(p.base_w * 0.8, 0.006), p.base_t * 0.7), metal(0x3f4a55, 0.4, 0.7));
  sl.position.z = wBase + p.base_t * 0.2; boom.add(sl); G3.slider = sl;
  // constant-force spring: drum + strip (kapton gold)
  const springMat = new T.MeshStandardMaterial({ color: 0xd8962e, roughness: 0.35, metalness: 0.6 });
  const drum = new T.Mesh(new T.CylinderGeometry(p.spring_D / 2, p.spring_D / 2, 0.005, 28), springMat); drum.rotation.x = Math.PI / 2;
  drum.position.set(-p.drum_off, 0, -(t + gap / 2) + 0.0025); boom.add(drum); G3.drum = drum;
  const strip = new T.Mesh(new T.BoxGeometry(1, 0.0006, 0.004), springMat); strip.position.z = drum.position.z; boom.add(strip); G3.strip = strip;
  // top section
  if (p.top_kg > 0) {
    const td = p.top_dims, top = new T.Mesh(new T.BoxGeometry(td[0], td[2], td[1]), metal(0xa9b4bf, 0.4, 0.6));
    top.add(new T.LineSegments(new T.EdgesGeometry(top.geometry), new T.LineBasicMaterial({ color: 0x2b3440 })));
    boom.add(top); G3.top = top;
  } else G3.top = null;
  // CM markers (craft frame)
  const cmMat = new T.MeshBasicMaterial({ color: 0xe49a3c, depthTest: false, transparent: true });
  const cm = new T.Group();
  cm.add(new T.Mesh(new T.SphereGeometry(0.005, 16, 12), cmMat));
  const ring = new T.Mesh(new T.TorusGeometry(0.011, 0.0012, 8, 40), cmMat); cm.add(ring);
  const ring2 = ring.clone(); ring2.rotation.y = Math.PI / 2; cm.add(ring2);
  cm.renderOrder = 10; G3.craft.add(cm); G3.cm = cm;
  const bcm = new T.Mesh(new T.OctahedronGeometry(0.0055), new T.MeshBasicMaterial({ color: 0x3987e5, depthTest: false, transparent: true }));
  bcm.renderOrder = 10; G3.craft.add(bcm); G3.bcm = bcm;
  const ell = new T.Mesh(new T.SphereGeometry(1, 36, 18), new T.MeshBasicMaterial({ color: 0xe49a3c, wireframe: true, transparent: true, opacity: 0.28, depthWrite: false }));
  G3.craft.add(ell); G3.ell = ell;
  // spring force arrow at B
  G3.arrow = new T.ArrowHelper(new T.Vector3(-1, 0, 0), new T.Vector3(), 0.03, 0xd8962e, 0.008, 0.005); boom.add(G3.arrow);
  // environment props
  const orbit = p.env === "orbit";
  G3.stars.visible = orbit; G3.grid.visible = !orbit;
  if (!orbit) {
    if (p.env === "ground_horizontal") { G3.grid.rotation.set(Math.PI / 2, 0, 0); G3.grid.position.set(p.mount[1], p.mount[2] + 0.6, p.mount[0] - t - p.base_t - 0.002); }
    else { G3.grid.rotation.set(0, 0, 0); G3.grid.position.set(0, -bd[2] / 2 - 0.002, 0); }
  }
  G3.craft.position.set(0, 0, 0); G3.craft.quaternion.set(0, 0, 0, 1);
  const gk = JSON.stringify([p.N, p.pitch, p.alpha_stow_deg, p.alpha_final_deg, p.bus_dims, p.mount, p.env]);
  if (G3.gk !== gk) { frameCamera(p); G3.gk = gk; G3.snap = true; }
  G3.dirty = true;
}
function frameCamera(p) {
  if (!G3.ok) return;
  const Ld = p.N * p.pitch * Math.cos(p.alpha_final_deg * D2R), Ls = p.N * p.pitch * Math.cos(p.alpha_stow_deg * D2R);
  const ymid = p.mount[2] + Math.max(Ld, Ls) * 0.5 - 0.02;
  const target = new THREE.Vector3(p.mount[1] + 0.02, ymid, p.mount[0] * 0.4);
  const dist = Math.max(Ld, Ls, p.bus_dims[2]) * 2.25 + 0.15;
  G3.camera.position.set(target.x + dist * 0.42, target.y + dist * 0.12, target.z + dist * 0.9);
  if (G3.controls) { G3.controls.target.copy(target); G3.controls.update(); }
  else G3.camera.lookAt(target);
  G3.baseTarget = target.clone();
}
const loadColor = (x) => {
  // 0 -> steel blue, 0.5 -> amber, 1+ -> red
  const c0 = [0x6f, 0x8f, 0xae], c1 = [0xe0, 0xa2, 0x1a], c2 = [0xef, 0x4f, 0x4f];
  x = Math.max(0, Math.min(1, x));
  const [A, B, f] = x < 0.5 ? [c0, c1, x / 0.5] : [c1, c2, (x - 0.5) / 0.5];
  return new THREE.Color((A[0] + (B[0] - A[0]) * f) / 255, (A[1] + (B[1] - A[1]) * f) / 255, (A[2] + (B[2] - A[2]) * f) / 255);
};
/* Pose everything for link angle a. fr: {pins: [] loads, joints, Fs, rc, att (deg rotation vector), rc0} */
function poseCraft(a, fr) {
  if (!G3.ok || !G3.p) return;
  const p = G3.p, l = p.pitch, s = Math.sin(a), c = Math.cos(a), N = p.N;
  for (const m of G3.links) {
    const { k, sg } = m.userData;
    m.position.x = l * s / 2; m.position.y = (k + 0.5) * l * c;
    m.rotation.z = sg > 0 ? Math.PI / 2 - a : Math.PI / 2 + a;
  }
  const lim = allowPin(p), showLoads = $("#tgPins").checked;
  for (const j in G3.pins) {
    const P = DL.jointPos(j, a, p), m = G3.pins[j]; m.position.x = P[0]; m.position.y = P[1];
    if (showLoads && fr && fr.pins && fr.joints) { const idx = fr.joints.indexOf(j); m.material.color = loadColor(idx >= 0 ? fr.pins[idx] / lim : 0); }
    else m.material.color.setHex(0x9aa5b1);
  }
  G3.slider.position.x = l * s; G3.slider.position.y = 0;
  const len = l * s + p.drum_off;
  G3.strip.scale.x = Math.max(len, 1e-4); G3.strip.position.x = (l * s - p.drum_off) / 2; G3.strip.position.y = -p.spring_D / 2 + 0.0003;
  if (G3.top) G3.top.position.set(p.top_off[0], N * l * c + p.top_off[1], p.top_off[2]);
  const Fs = fr && fr.Fs !== undefined ? fr.Fs : 0;
  G3.arrow.visible = Fs > 0;
  if (Fs > 0) { G3.arrow.position.set(l * s + 0.012, 0.0, 0.004); G3.arrow.setLength(0.012 + 0.012 * Math.log10(1 + Fs / 0.001), 0.007, 0.0045); }
  // craft motion (orbit): CM fixed in space, body rotates
  if (p.env === "orbit" && fr && fr.att && fr.rc && fr.rc0) {
    const rv = mapB(fr.att.map((x) => x * D2R)), ang = Math.hypot(rv[0], rv[1], rv[2]);
    const q = new THREE.Quaternion(); if (ang > 1e-12) q.setFromAxisAngle(new THREE.Vector3(rv[0] / ang, rv[1] / ang, rv[2] / ang), ang);
    G3.craft.quaternion.copy(q);
    const rc = new THREE.Vector3(...mapB(fr.rc)).applyQuaternion(q), rc0 = new THREE.Vector3(...mapB(fr.rc0));
    G3.craft.position.copy(rc0.sub(rc));
  } else { G3.craft.position.set(0, 0, 0); G3.craft.quaternion.set(0, 0, 0, 1); }
  // CM markers and ellipsoid
  const tr = fr && fr.tr;
  const showCM = $("#tgCM").checked && !!tr;
  G3.cm.visible = showCM; G3.bcm.visible = showCM;
  if (tr) {
    G3.cm.position.set(...mapB(tr.rc)); G3.bcm.position.set(...mapB(tr.boomC));
    const E = DL.eigSym3(tr.I), M = tr.M;
    const ax = [0, 1, 2].map((i) => { const j = (i + 1) % 3, k = (i + 2) % 3; return Math.sqrt(Math.max(5 / (2 * M) * (E.vals[j] + E.vals[k] - E.vals[i]), 1e-10)); });
    const v = [0, 1, 2].map((i) => new THREE.Vector3(...mapB([E.vecs[0][i], E.vecs[1][i], E.vecs[2][i]])));
    if (v[0].clone().cross(v[1]).dot(v[2]) < 0) v[2].negate();
    const mtx = new THREE.Matrix4().makeBasis(v[0], v[1], v[2]);
    G3.ell.quaternion.setFromRotationMatrix(mtx);
    G3.ell.scale.set(ax[0], ax[1], ax[2]);
    G3.ell.position.set(...mapB(tr.rc));
  }
  G3.ell.visible = $("#tgEll").checked && !!tr;
  G3.bus.visible = $("#tgBus").checked;
  // auto camera goal: frame the current stack
  {
    const cA = fr && fr.aAhead !== undefined ? Math.max(c, Math.cos(fr.aAhead)) : c;
    const h = N * l * cA + (G3.top ? p.top_dims[2] : 0), span = Math.max(h, p.bus_dims[2] * 1.1, 0.25);
    const ctr = new THREE.Vector3(p.mount[1] + l * s / 2 - 0.02, p.mount[2] + Math.max(h, p.bus_dims[2]) / 2 - 0.03, p.mount[0] * 0.5).add(G3.craft.position);
    G3.goal = { target: ctr, dist: span * 2.05 + 0.14 };
  }
  G3.dirty = true;
}
const VIEWDIR = () => new THREE.Vector3(0.46, 0.16, 0.87).normalize();
function renderGL() {
  if (!G3.ok || !G3.host || G3.host.offsetParent === null) return;
  if (G3.goal && $("#tgFollow").checked && G3.controls) {
    const k = G3.snap ? 1 : 0.12; G3.snap = false;
    G3.controls.target.lerp(G3.goal.target, k);
    const want = G3.controls.target.clone().add(VIEWDIR().multiplyScalar(G3.goal.dist));
    G3.camera.position.lerp(want, k);
  }
  if (G3.controls) G3.controls.update();
  G3.renderer.render(G3.scene, G3.camera);
  placeTags();
}
function placeTags() {
  const box = document.getElementById("tags");
  const host = G3.host; if (!host) return;
  if (box.parentElement !== host.parentElement) host.parentElement.appendChild(box);
  if (!$("#tgLabels").checked || !G3.p || host.parentElement.classList.contains("chartmode")) { box.innerHTML = ""; return; }
  const W = host.clientWidth, Hh = host.clientHeight, items = [];
  const add = (obj, text) => { if (!obj || !obj.visible) return; const v = new THREE.Vector3(); obj.getWorldPosition(v); v.project(G3.camera); if (v.z > 1) return; items.push([(v.x + 1) / 2 * W, (1 - v.y) / 2 * Hh, text]); };
  add(G3.pins.A, "pin A, fixed");
  add(G3.slider, "pin B on slider");
  add(G3.drum, "constant-force spring");
  if (G3.top) add(G3.top, "top section");
  if (G3.cm.visible) add(G3.cm, "system CM");
  if (G3.bcm.visible) add(G3.bcm, "boom CM");
  box.innerHTML = items.map(([x, y, t]) => `<span class="tag3d" style="left:${x.toFixed(0)}px;top:${y.toFixed(0)}px">${t}</span>`).join("");
}
