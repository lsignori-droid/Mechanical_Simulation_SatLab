// ------------------------------------------------------------------ charts (canvas, theme tokens, hover, cursor)
function tickFmt(v) { if (v === 0) return "0"; const a = Math.abs(v); if (a >= 1e5 || a < 1e-3) return v.toExponential(0); return String(+(+v.toPrecision(3)).toFixed(6)); }
function niceTicks(lo, hi, n) {
  if (!(hi > lo)) { hi = lo + 1; }
  const span = hi - lo, step0 = span / (n || 5), mag = Math.pow(10, Math.floor(Math.log10(step0))), r = step0 / mag;
  const step = (r < 1.5 ? 1 : r < 3 ? 2 : r < 7 ? 5 : 10) * mag;
  const out = []; for (let v = Math.ceil(lo / step) * step; v <= hi + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
  return out;
}
function logTicks(lo, hi) {
  const out = [];
  if (!(lo > 0) || !(hi > lo) || !isFinite(hi) || hi / lo > 1e12) return out;
  for (let e = Math.floor(Math.log10(lo)); e <= Math.ceil(Math.log10(hi)); e++) for (const m of [1, 2, 5]) { const v = m * Math.pow(10, e); if (v >= lo * 0.999 && v <= hi * 1.001) out.push(v); }
  return out;
}
function makeChart(el, title, sub) {
  el.innerHTML = `<h4>${title}</h4><div class="why" hidden></div><div class="sub">${sub || ""}</div><canvas></canvas><div class="lg"></div><div class="tip" hidden></div>`;
  const cv = el.querySelector("canvas"), tip = el.querySelector(".tip");
  el._cv = cv; el._tip = tip;
  cv.addEventListener("mousemove", (e) => hoverChart(el, e));
  cv.addEventListener("mouseleave", () => { tip.hidden = true; el._hover = null; paintChart(el); });
  cv.addEventListener("click", (e) => { const s = el._spec; if (!s || !s.onPick || !el._geo) return; const x = el._geo.inv(e.offsetX); s.onPick(x); });
  new ResizeObserver(() => { if (el._spec) drawChart(el, el._spec); }).observe(cv);
  return el;
}
// answer line under a chart's question: st good / bad / warn / info, text says why, with the numbers
function setWhy(el, st, text) {
  const w = el.querySelector(".why"); if (!w) return;
  const ans = { good: "Yes", bad: "No", warn: "Barely", info: "" }[st];
  w.hidden = false; w.className = "why " + st;
  w.innerHTML = `<span class="chip ${st}" aria-hidden="true">${{ good: "✓", bad: "!", warn: "!", info: "i" }[st]}</span><span>${ans ? `<b>${ans}.</b> ` : ""}${text}</span>`;
}
function setSub(el, html) { const s = el.querySelector(".sub"); if (s) s.innerHTML = html; }
function drawChart(el, spec) {
  el._spec = spec;
  const cv = el._cv, dpr = Math.min(window.devicePixelRatio || 1, 2);
  const W = cv.clientWidth, H = cv.clientHeight; if (!W || !H) return;
  if (!el._base) el._base = document.createElement("canvas");
  const base = el._base; base.width = cv.width = Math.round(W * dpr); base.height = cv.height = Math.round(H * dpr);
  const g = base.getContext("2d"); g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, W, H);
  const ink2 = cssv("--ink-2"), muted = cssv("--muted"), grid = cssv("--grid"), rule = cssv("--rule");
  const series = (spec.series || []).filter((s) => s.x && s.x.length);
  // ranges
  let xmin = spec.x.min, xmax = spec.x.max, ymin = spec.y.min, ymax = spec.y.max;
  const allx = [], ally = [];
  for (const s of series) for (let i = 0; i < s.x.length; i++) { if (isFinite(s.x[i]) && isFinite(s.y[i]) && (!spec.x.log || s.x[i] > 0) && (!spec.y.log || s.y[i] > 0)) { allx.push(s.x[i]); ally.push(s.y[i]); } }
  for (const h of spec.hlines || []) if (isFinite(h.y) && h.inRange !== false) ally.push(h.y);
  if (xmin === undefined) xmin = allx.length ? Math.min(...allx) : 0;
  if (xmax === undefined) xmax = allx.length ? Math.max(...allx) : 1;
  if (ymin === undefined) ymin = ally.length ? Math.min(0, ...ally) : 0;
  if (ymax === undefined) ymax = ally.length ? Math.max(...ally) : 1;
  if (spec.y.log) { ymin = spec.y.min || (ally.length ? Math.min(...ally.filter((v) => v > 0)) / 1.4 : 0.1); ymax = spec.y.max || (ally.length ? Math.max(...ally) * 1.4 : 1); }
  else { const pad = (ymax - ymin) * 0.08 || Math.abs(ymax) * 0.1 || 1; if (spec.y.min === undefined && ymin < 0) ymin -= pad; if (spec.y.max === undefined) ymax += pad; }
  if (spec.x.log) { if (!(xmin > 0)) xmin = 1e-3; if (spec.x.min === undefined) xmin /= 1.25; if (spec.x.max === undefined) xmax *= 1.25; if (!(xmax > xmin)) xmax = xmin * 10; }
  if (spec.y.log) { if (!(ymin > 0)) ymin = 1e-3; if (!(ymax > ymin)) ymax = ymin * 10; }
  if (xmax <= xmin) xmax = xmin + 1; if (ymax <= ymin) ymax = ymin + 1;
  const m = { l: 50, r: 12, t: 18, b: 30 };
  const fxs = spec.x.log ? (v) => (Math.log(v) - Math.log(xmin)) / (Math.log(xmax) - Math.log(xmin)) : (v) => (v - xmin) / (xmax - xmin);
  const fys = spec.y.log ? (v) => (Math.log(v) - Math.log(ymin)) / (Math.log(ymax) - Math.log(ymin)) : (v) => (v - ymin) / (ymax - ymin);
  const X = (v) => m.l + fxs(v) * (W - m.l - m.r), Y = (v) => H - m.b - fys(v) * (H - m.t - m.b);
  const inv = (px) => { const f = (px - m.l) / (W - m.l - m.r); return spec.x.log ? Math.exp(Math.log(xmin) + f * (Math.log(xmax) - Math.log(xmin))) : xmin + f * (xmax - xmin); };
  el._geo = { X, Y, inv, m, W, H, xmin, xmax, ymin, ymax };
  g.font = "11px " + cssv("--f-mono"); g.textBaseline = "middle";
  // band
  if (spec.band && isFinite(spec.band.x0) && isFinite(spec.band.x1)) {
    g.fillStyle = cssv(spec.band.color || "--good-bg"); const x0 = Math.max(X(spec.band.x0), m.l), x1 = Math.min(X(spec.band.x1), W - m.r);
    g.fillRect(x0, m.t, Math.max(x1 - x0, 2), H - m.t - m.b);
    if (spec.band.label) { g.fillStyle = cssv("--good"); g.textAlign = "center"; g.fillText(spec.band.label, (x0 + x1) / 2, m.t + 9); }
  }
  // grid + ticks
  const yt = spec.y.log ? logTicks(ymin, ymax) : niceTicks(ymin, ymax, 4), xt = spec.x.log ? logTicks(xmin, xmax) : niceTicks(xmin, xmax, 5);
  g.strokeStyle = grid; g.lineWidth = 1; g.fillStyle = muted;
  g.textAlign = "right";
  for (const v of yt) { const y = Math.round(Y(v)) + 0.5; g.beginPath(); g.moveTo(m.l, y); g.lineTo(W - m.r, y); g.stroke(); g.fillText((spec.y.fmt || tickFmt)(v), m.l - 6, y); }
  g.textAlign = "center"; g.textBaseline = "top";
  const xtShow = xt.length > 9 ? xt.filter((v, i) => i % 2 === 0) : xt;
  for (const v of xtShow) { const x = Math.round(X(v)) + 0.5; g.beginPath(); g.moveTo(x, H - m.b); g.lineTo(x, H - m.b + 4); g.strokeStyle = rule; g.stroke(); g.fillText((spec.x.fmt || tickFmt)(v), x, H - m.b + 6); }
  g.strokeStyle = rule; g.beginPath(); g.moveTo(m.l, H - m.b + 0.5); g.lineTo(W - m.r, H - m.b + 0.5); g.stroke();
  g.fillStyle = muted; g.textAlign = "right"; g.textBaseline = "bottom"; g.fillText(spec.x.label || "", W - m.r, H - 1);
  g.textAlign = "left"; g.textBaseline = "top"; g.fillText(spec.y.label || "", 2, 1);
  // threshold lines
  for (const h of spec.hlines || []) {
    if (!isFinite(h.y) || h.y < ymin || h.y > ymax) continue;
    const y = Y(h.y); g.strokeStyle = cssv(h.color || "--ink-2"); g.setLineDash([5, 4]); g.lineWidth = 1.2;
    g.beginPath(); g.moveTo(m.l, y); g.lineTo(W - m.r, y); g.stroke(); g.setLineDash([]);
    g.fillStyle = cssv(h.color || "--ink-2"); g.textAlign = "left"; g.textBaseline = "bottom"; g.fillText(h.label || "", m.l + 6, y - 2);
  }
  for (const v of spec.vlines || []) {
    if (!isFinite(v.x) || v.x < xmin || v.x > xmax) continue;
    const x = X(v.x); g.strokeStyle = cssv(v.color || "--accent"); g.lineWidth = 1.5; g.setLineDash(v.dash ? [4, 3] : []);
    g.beginPath(); g.moveTo(x, m.t); g.lineTo(x, H - m.b); g.stroke(); g.setLineDash([]);
    g.fillStyle = cssv(v.color || "--accent"); g.textAlign = x > W * 0.7 ? "right" : "left"; g.textBaseline = "bottom"; g.fillText(v.label || "", x + (x > W * 0.7 ? -5 : 5), H - m.b - 4);
  }
  // series
  g.save(); g.beginPath(); g.rect(m.l, m.t - 2, W - m.l - m.r, H - m.t - m.b + 4); g.clip();
  for (const s of series) {
    const col = cssv(s.color || "--s1");
    if (s.bars) {
      g.fillStyle = col;
      const bw = s.bw || 6;
      for (let i = 0; i < s.x.length; i++) { const x = X(s.x[i]), y = Y(Math.max(s.y[i], spec.y.log ? ymin : 0)), y0 = Y(spec.y.log ? ymin : Math.max(ymin, 0)); g.beginPath(); g.roundRect ? g.roundRect(x - bw / 2, y, bw, y0 - y, [3, 3, 0, 0]) : g.rect(x - bw / 2, y, bw, y0 - y); g.fill(); }
      continue;
    }
    g.strokeStyle = col; g.lineWidth = s.width || 2; g.setLineDash(s.dash ? [6, 4] : []); g.lineJoin = "round";
    g.beginPath(); let pen = false;
    for (let i = 0; i < s.x.length; i++) {
      const ok = isFinite(s.x[i]) && isFinite(s.y[i]) && (!spec.y.log || s.y[i] > 0) && (!spec.x.log || s.x[i] > 0);
      if (!ok) { pen = false; continue; }
      const x = X(s.x[i]), y = Y(s.y[i]); if (!pen) { g.moveTo(x, y); pen = true; } else g.lineTo(x, y);
    }
    g.stroke(); g.setLineDash([]);
    if (s.points) {
      for (let i = 0; i < s.x.length; i++) {
        if (!isFinite(s.y[i]) || (spec.y.log && s.y[i] <= 0)) continue;
        const st = s.status ? s.status[i] : null;
        g.fillStyle = st ? cssv("--" + st) : col; g.strokeStyle = cssv("--panel"); g.lineWidth = 2;
        g.beginPath(); g.arc(X(s.x[i]), Y(s.y[i]), 4.5, 0, Math.PI * 2); g.fill(); g.stroke();
      }
    }
  }
  g.restore();
  // legend
  const lg = el.querySelector(".lg");
  if (lg) lg.innerHTML = series.length > 1 || spec.legend ? series.filter((s) => s.name).map((s) => `<span><i style="background:var(${s.color || "--s1"})"></i>${esc(s.name)}</span>`).join("") : "";
  paintChart(el);
}
function paintChart(el) {
  const cv = el._cv, base = el._base, spec = el._spec, geo = el._geo; if (!cv || !base || !geo) return;
  const g = cv.getContext("2d"), dpr = cv.width / geo.W;
  g.setTransform(1, 0, 0, 1, 0, 0); g.clearRect(0, 0, cv.width, cv.height); g.drawImage(base, 0, 0);
  g.setTransform(dpr, 0, 0, dpr, 0, 0);
  const curs = [];
  if (spec.cursor !== undefined && spec.cursor !== null && isFinite(spec.cursor)) curs.push([spec.cursor, cssv("--accent"), 1.5]);
  if (el._hover !== null && el._hover !== undefined) curs.push([el._hover, cssv("--ink-2"), 1]);
  for (const [x0, col, w] of curs) {
    if (x0 < geo.xmin || x0 > geo.xmax) continue;
    const x = geo.X(x0); g.strokeStyle = col; g.lineWidth = w; g.beginPath(); g.moveTo(x, geo.m.t); g.lineTo(x, geo.H - geo.m.b); g.stroke();
    for (const s of spec.series || []) {
      if (s.bars || !s.x || !s.x.length) continue;
      const y = interpXY(s.x, s.y, x0); if (!isFinite(y) || (spec.y.log && y <= 0) || y < geo.ymin || y > geo.ymax) continue;
      g.fillStyle = cssv(s.color || "--s1"); g.strokeStyle = cssv("--panel"); g.lineWidth = 2; g.beginPath(); g.arc(x, geo.Y(y), 4, 0, Math.PI * 2); g.fill(); g.stroke();
    }
  }
}
function interpXY(xs, ys, x) {
  const n = xs.length; if (!n) return NaN;
  const inc = xs[n - 1] >= xs[0];
  if (inc ? x <= xs[0] : x >= xs[0]) return ys[0];
  if (inc ? x >= xs[n - 1] : x <= xs[n - 1]) return ys[n - 1];
  let lo = 0, hi = n - 1;
  while (hi - lo > 1) { const m = (lo + hi) >> 1; if ((xs[m] <= x) === inc) lo = m; else hi = m; }
  const f = (x - xs[lo]) / ((xs[hi] - xs[lo]) || 1e-30); return ys[lo] + (ys[hi] - ys[lo]) * f;
}
function hoverChart(el, e) {
  const spec = el._spec, geo = el._geo; if (!spec || !geo) return;
  const x = geo.inv(e.offsetX); if (x < geo.xmin || x > geo.xmax) { el._tip.hidden = true; el._hover = null; paintChart(el); return; }
  el._hover = x; paintChart(el);
  const rows = (spec.series || []).filter((s) => s.x && s.x.length && s.name !== undefined).map((s) => {
    let y;
    if (s.bars || s.points) { let bi = 0, bd = Infinity; for (let i = 0; i < s.x.length; i++) { const d = Math.abs(geo.X(s.x[i]) - e.offsetX); if (d < bd) { bd = d; bi = i; } } y = s.y[bi]; }
    else y = interpXY(s.x, s.y, x);
    return `<div><i style="background:var(${s.color || "--s1"})"></i>${esc(s.name || "value")}: ${(spec.y.fmtTip || sig)(y, 4)} ${spec.y.unit || ""}</div>`;
  });
  el._tip.innerHTML = `<div>${esc(spec.x.tipLabel || spec.x.label || "")} ${(spec.x.fmtTip || sig)(x, 4)}</div>` + rows.join("");
  el._tip.hidden = false;
  const bw = el.clientWidth, left = e.offsetX + el._cv.offsetLeft + 14;
  el._tip.style.left = Math.min(left, bw - el._tip.offsetWidth - 6) + "px"; el._tip.style.top = (e.offsetY + el._cv.offsetTop - 10) + "px";
}
function setCursor(el, x) { if (!el._spec) return; el._spec.cursor = x; paintChart(el); }
function redrawAllCharts() { $$(".chart").forEach((el) => { if (el._spec && el.offsetParent !== null) drawChart(el, el._spec); }); }
