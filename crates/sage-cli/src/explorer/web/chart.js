/* Figures: an SVG drawn from a spec, a canvas under it when there are many
   points, hover and click, brushing, the figure editor's settings, and SVG,
   PNG and CSV export. A figure is rebuilt from its builder whenever its
   settings or the data change.

   A figure takes the size its content needs (`spec.size`): a heat map's
   rows and columns keep readable sizes, a chart with many samples keeps
   room for each. What does not fit scrolls inside the figure, under a
   header (and beside an axis) that stays in view. */

const FIG_DEFAULT = {
  title: null, xLabel: null, yLabel: null, font: "", fontSize: 12, pointSize: 3.2, opacity: 0.85, lineWidth: 1.6,
  height: 0, grid: true, legend: true, exportWidth: 0, exportHeight: 0, exportBg: "white",
};
const FONTS = [["", "Interface (Inter / Segoe UI)"], ["Arial, Helvetica, sans-serif", "Arial / Helvetica"], ["'Times New Roman', Times, serif", "Times New Roman"], ["Georgia, serif", "Georgia"], ["Calibri, Carlito, sans-serif", "Calibri"], ["'Courier New', monospace", "Courier New"]];
const FIGS = {};   // id -> Figure

function figStyle(id, defaults) { return { ...FIG_DEFAULT, ...(defaults || {}), ...(S.figures[id] || {}) }; }
function setFigStyle(id, patch) { S.figures[id] = { ...(S.figures[id] || {}), ...patch }; save(); }
/* a long label with its middle left out: 20210203_QExHFX3…mainlib_rep1 */
function shorten(text, n = 30) {
  const s = String(text == null ? "" : text);
  if (s.length <= n) return s;
  const head = Math.ceil((n - 1) * 0.55), tail = n - 1 - head;
  return s.slice(0, head) + "…" + s.slice(s.length - tail);
}

/* ---------- scales and ticks ---------- */
function niceStep(span, count) {
  const raw = span / Math.max(1, count), mag = Math.pow(10, Math.floor(Math.log10(raw))), err = raw / mag;
  return (err >= 7.5 ? 10 : err >= 3.5 ? 5 : err >= 1.5 ? 2 : 1) * mag;
}
function linearTicks(a, b, count) {
  if (!(b > a)) return [a];
  const step = niceStep(b - a, count), out = [];
  for (let v = Math.ceil(a / step - 1e-9) * step; v <= b + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : +v.toPrecision(12));
  return out;
}
function tickFormat(ticks) {
  const step = ticks.length > 1 ? Math.abs(ticks[1] - ticks[0]) : 1, big = Math.max(...ticks.map(Math.abs));
  if (big >= 1e6) return sci;
  const d = Math.max(0, Math.min(6, -Math.floor(Math.log10(step) + 1e-9)));
  return v => (big >= 1e4 ? NF.format(+v.toFixed(d)) : v.toFixed(d));
}
const SUP = { "-": "⁻", 0: "⁰", 1: "¹", 2: "²", 3: "³", 4: "⁴", 5: "⁵", 6: "⁶", 7: "⁷", 8: "⁸", 9: "⁹" };
/* 3000000000 as 3×10⁹ */
function sci(v) {
  if (!isNum(v) || v === 0) return "0";
  const e = Math.floor(Math.log10(Math.abs(v))), m = +(v / Math.pow(10, e)).toPrecision(3);
  return `${m === 1 ? "" : m + "×"}10${String(e).split("").map(c => SUP[c]).join("")}`;
}
function scale(axis, range) {
  const [r0, r1] = range;
  if (axis.type === "band") {
    const cats = axis.domain, n = Math.max(1, cats.length), pad = axis.padding == null ? 0.2 : axis.padding;
    const step = (r1 - r0) / n, bw = step * (1 - pad), index = new Map(cats.map((c, i) => [c, i]));
    const f = c => r0 + (index.has(c) ? index.get(c) : 0) * step + (step - bw) / 2;
    f.bandwidth = bw; f.step = step; f.type = "band"; f.domain = cats; f.range = range; f.index = index;
    f.invert = px => cats[clamp(Math.floor((px - r0) / step), 0, n - 1)];
    f.ticks = () => cats; f.format = c => String(c);
    return f;
  }
  let [d0, d1] = axis.domain;
  if (axis.type === "log") {
    d0 = Math.log10(Math.max(1e-300, d0)); d1 = Math.log10(Math.max(1e-300, d1));
    if (!(d1 > d0)) d1 = d0 + 1;
    const f = v => r0 + (Math.log10(Math.max(1e-300, v)) - d0) / (d1 - d0) * (r1 - r0);
    f.invert = px => Math.pow(10, d0 + (px - r0) / (r1 - r0) * (d1 - d0));
    f.type = "log"; f.domain = axis.domain; f.range = range;
    f.ticks = () => { const out = []; for (let e = Math.ceil(d0); e <= Math.floor(d1); e++) out.push(Math.pow(10, e)); return out.length >= 2 ? out : [Math.pow(10, d0), Math.pow(10, d1)]; };
    f.format = v => { const e = Math.round(Math.log10(v)); return "10" + String(e).split("").map(c => SUP[c]).join(""); };
    return f;
  }
  if (!(d1 > d0)) { d0 -= 1; d1 += 1; }
  const f = v => r0 + (v - d0) / (d1 - d0) * (r1 - r0);
  f.invert = px => d0 + (px - r0) / (r1 - r0) * (d1 - d0);
  f.type = axis.type || "linear"; f.domain = [d0, d1]; f.range = range;
  const count = axis.ticks || Math.max(2, Math.round(Math.abs(r1 - r0) / (axis.type === "time" ? 110 : 70)));
  if (axis.type === "time") {
    f.ticks = () => timeTicks(d0, d1, count);
    f.format = timeFormat(d0, d1, count);
  } else {
    f.ticks = () => linearTicks(d0, d1, count);
    f.format = axis.format || tickFormat(f.ticks());
  }
  return f;
}
const TIME_STEPS = [60e3, 5 * 60e3, 15 * 60e3, 30 * 60e3, 3600e3, 3 * 3600e3, 6 * 3600e3, 12 * 3600e3, 864e5, 2 * 864e5, 7 * 864e5, 30 * 864e5, 91 * 864e5, 182 * 864e5, 365 * 864e5];
function timeStep(a, b, count) { return TIME_STEPS.find(s => (b - a) / s <= count) || TIME_STEPS[TIME_STEPS.length - 1]; }
function timeTicks(a, b, count) {
  const step = timeStep(a, b, count), out = [];
  if (step >= 30 * 864e5) {
    const d = new Date(a); d.setDate(1); d.setHours(0, 0, 0, 0);
    const months = Math.round(step / (30 * 864e5));
    while (d.getTime() <= b) { if (d.getTime() >= a) out.push(d.getTime()); d.setMonth(d.getMonth() + months); }
    return out;
  }
  if (step >= 864e5) {
    const d = new Date(a); d.setHours(0, 0, 0, 0);
    while (d.getTime() <= b) { if (d.getTime() >= a) out.push(d.getTime()); d.setDate(d.getDate() + Math.round(step / 864e5)); }
    return out;
  }
  // from the day's midnight, so that ticks fall on whole hours of the day
  const d = new Date(a); d.setHours(0, 0, 0, 0);
  let t = d.getTime();
  while (t < a) t += step;
  for (; t <= b; t += step) out.push(t);
  return out;
}
function timeFormat(a, b, count) {
  const step = timeStep(a, b, count), first = timeTicks(a, b, count)[0];
  return t => {
    const d = new Date(t);
    if (step >= 30 * 864e5) return `${MONTHS[d.getMonth()]} ${d.getFullYear()}`;
    if (step >= 864e5) return `${d.getDate()} ${MONTHS[d.getMonth()]}`;
    const hm = `${String(d.getHours()).padStart(2, "0")}:${String(d.getMinutes()).padStart(2, "0")}`;
    // midnight and the first tick name the day
    return d.getHours() === 0 && d.getMinutes() === 0 ? `${d.getDate()} ${MONTHS[d.getMonth()]}` : t === first ? `${d.getDate()} ${MONTHS[d.getMonth()]} ${hm}` : hm;
  };
}
/* a domain around values, padded */
function extent(values, pad = 0.04, zero = false) {
  let lo = Infinity, hi = -Infinity;
  for (const v of values) if (isNum(v)) { if (v < lo) lo = v; if (v > hi) hi = v; }
  if (!isFinite(lo)) return [0, 1];
  if (zero) { lo = Math.min(0, lo); hi = Math.max(0, hi); }
  if (lo === hi) { lo -= Math.abs(lo) * 0.1 || 1; hi += Math.abs(hi) * 0.1 || 1; }
  const span = hi - lo;
  return [zero && lo === 0 ? 0 : lo - span * pad, zero && hi === 0 ? 0 : hi + span * pad];
}
/* the width a chart with `n` bands on its x axis needs: `min` px each, more
   than the card scrolls sideways; past `most` bands they share the width */
function bandWidth(n, avail, min = 16, extra = 110, most = 800) {
  const need = n * min + extra;
  return need > avail && n <= most ? need : avail;
}

/* ---------- colours for the screen or an exported figure ---------- */
function figColors(forExport, bg) {
  if (forExport && bg !== "theme") return { text: "#111111", muted: "#444444", faint: "#777777", grid: "#e6e6e6", axis: "#9a9a9a", ns: "rgba(0,0,0,0.28)", bg: bg === "white" ? "#ffffff" : null, band: "rgba(33,45,188,0.08)", hl: "#111111", panel: "#ffffff" };
  return { text: cssVar("--text"), muted: cssVar("--muted"), faint: cssVar("--faint"), grid: cssVar("--grid"), axis: cssVar("--axis"), ns: cssVar("--ns"), bg: forExport ? (document.body.dataset.theme === "light" ? "#ffffff" : "#16070b") : null, band: cssVar("--band"), hl: cssVar("--text"), panel: cssVar("--solid") };
}

/* ---------- rendering a spec ---------- */
function textWidth(text, size) { return String(text).length * size * 0.56; }
/* label placement: each label beside its point, moved away from labels already placed */
function placeLabels(items, size, box) {
  const placed = [], out = [];
  const offsets = [[1, -1], [1, 1], [-1, -1], [-1, 1], [0, -1.6], [0, 1.6], [2, 0], [-2, 0], [2.2, -2], [-2.2, -2], [2.2, 2], [-2.2, 2]];
  for (const it of items) {
    const w = textWidth(it.text, size) + 4, h = size + 2;
    let done = false;
    for (const scaleBy of [1, 1.8, 2.8]) {
      for (const [ox, oy] of offsets) {
        const dx = ox * 7 * scaleBy, dy = oy * 7 * scaleBy;
        const x = it.x + dx + (ox < 0 ? -w : ox === 0 ? -w / 2 : 0), y = it.y + dy - h / 2;
        if (x < box.x0 || x + w > box.x1 || y < box.y0 - 4 || y + h > box.y1) continue;
        if (placed.some(p => x < p.x + p.w && x + w > p.x && y < p.y + p.h && y + h > p.y)) continue;
        placed.push({ x, y, w, h });
        out.push({ ...it, lx: x + 2, ly: y + h - 3, leader: scaleBy > 1 || Math.abs(oy) > 1.5 || Math.abs(ox) > 1.5 });
        done = true; break;
      }
      if (done) break;
    }
  }
  return out;
}
const BIG = 4000;   // points drawn on a canvas beyond this
/* the parts of a figure: `svg` (everything), `axes` (labels, titles and
   annotations only: the header and side that stay in view when it scrolls),
   the layers drawn on a canvas, the layers to hit-test, and the geometry */
function renderFigure(spec, W, H, opt) {
  const st = opt.style, col = figColors(opt.export, st.exportBg), fs = st.fontSize, font = st.font || cssVar("--font") || "sans-serif";
  const x = spec.x || { type: "linear", domain: [0, 1] }, y = spec.y || { type: "linear", domain: [0, 1] };
  const xTop = x.position === "top", yRight = y.position === "right";
  const xLabel = st.xLabel != null && st.xLabel !== "" ? st.xLabel : (x.label || ""), yLabel = st.yLabel != null && st.yLabel !== "" ? st.yLabel : (y.label || "");
  const title = opt.export ? (st.title != null ? st.title : spec.title || "") : "";
  const lim = x.labelChars || 32, xfs = x.labelSize || fs - 1, yfs = y.labelSize || fs - 1;
  // margins from the tick labels
  const yProbe = y.type === "band" ? null : scale(y, [H, 0]);
  const yTickText = y.type === "band" ? y.domain.map(c => shorten(y.labels ? y.labels(c) : String(c), y.labelChars || 32)) : yProbe.ticks().map(yProbe.format);
  const yw = y.hide ? 0 : Math.min(260, Math.max(16, ...yTickText.map(t => textWidth(t, y.type === "band" ? yfs : fs - 1))));
  const xCats = x.type === "band" ? x.domain.map(c => shorten(x.labels ? x.labels(c) : String(c), lim)) : [];
  const xCatW = xCats.length ? Math.max(10, ...xCats.map(c => textWidth(c, xfs))) : 0;
  const rotate = x.type === "band" && !x.hide && (x.rotate || xCats.length * (xCatW + 8) > (W - yw - 60));
  const xTickH = x.hide ? 0 : rotate ? Math.min(220, xCatW * (xTop ? 0.82 : 0.72) + 12) : fs + 6;
  const shownLegend = spec.legend ? spec.legend.filter(e => !e.off) : [];
  const legendH = opt.export && st.legend && shownLegend.length ? Math.ceil(shownLegend.length / Math.max(1, Math.floor((W - 40) / 170))) * (fs + 10) + 8 : 0;
  const mm = spec.margin || {}, dendro = spec.dendrogram ? spec.dendrogram.width || 64 : 0;
  const yAxisW = y.hide ? 8 : yw + (yLabel ? fs + 14 : 8) + 6;
  const m = {
    l: mm.l != null ? mm.l : (yRight ? 8 + dendro : yAxisW),
    r: mm.r != null ? mm.r : (yRight ? yAxisW : 14),
    t: (mm.t != null ? mm.t : (xTop ? xTickH + (xLabel ? fs + 12 : 6) + (spec.colBar ? 10 : 0) : 8)) + (title ? fs + 14 : 0),
    b: (mm.b != null ? mm.b : (xTop ? 8 : xTickH + (xLabel ? fs + 14 : 6) + 6)) + legendH,
  };
  const pw = Math.max(20, W - m.l - m.r), ph = Math.max(20, H - m.t - m.b);
  const sx = scale(x, [m.l, m.l + pw]), sy = scale(y, y.type === "band" ? [m.t, m.t + ph] : [m.t + ph, m.t]);
  const grid = [], axes = [], data = [], canvasLayers = [], hits = [];
  const T = (px, py, text, o = {}) => `<text x="${px.toFixed(1)}" y="${py.toFixed(1)}" font-size="${o.size || fs - 1}" fill="${o.color || col.muted}"${o.anchor ? ` text-anchor="${o.anchor}"` : ""}${o.weight ? ` font-weight="${o.weight}"` : ""}${o.rotate ? ` transform="rotate(${o.rotate} ${px.toFixed(1)} ${py.toFixed(1)})"` : ""}>${esc(text)}</text>`;
  if (title) axes.push(T(m.l, fs + 6, title, { size: fs + 2, color: col.text, weight: 600 }));
  // grid and ticks
  if (!x.hide && x.type !== "band") for (const t of sx.ticks()) {
    const px = sx(t);
    if (px < m.l - 0.5 || px > m.l + pw + 0.5) continue;
    if (st.grid) grid.push(`<line x1="${px.toFixed(1)}" x2="${px.toFixed(1)}" y1="${m.t}" y2="${m.t + ph}" stroke="${col.grid}"/>`);
    axes.push(T(px, xTop ? m.t - 6 : m.t + ph + fs + 3, sx.format(t), { anchor: "middle" }));
  }
  if (!y.hide && y.type !== "band") for (const t of sy.ticks()) {
    const py = sy(t);
    if (py < m.t - 0.5 || py > m.t + ph + 0.5) continue;
    if (st.grid) grid.push(`<line x1="${m.l}" x2="${m.l + pw}" y1="${py.toFixed(1)}" y2="${py.toFixed(1)}" stroke="${col.grid}"/>`);
    axes.push(yRight ? T(m.l + pw + 6, py + fs * 0.35, sy.format(t), { anchor: "start" }) : T(m.l - 6, py + fs * 0.35, sy.format(t), { anchor: "end" }));
  }
  if (!x.hide && x.type === "band") {
    const room = rotate ? xfs + 1 : Math.max(40, xCatW + 8);
    const every = Math.max(1, Math.ceil(x.domain.length / Math.max(1, pw / room)));
    const barGap = spec.colBar ? 10 : 0;
    x.domain.forEach((c, i) => {
      if (i % every) return;
      const px = sx(c) + sx.bandwidth / 2, label = xCats[i];
      if (xTop) axes.push(rotate ? T(px + xfs * 0.3, m.t - 6 - barGap, label, { anchor: "start", rotate: -55, size: xfs }) : T(px, m.t - 6 - barGap, label, { anchor: "middle", size: xfs }));
      else axes.push(rotate ? T(px + xfs * 0.3, m.t + ph + 10, label, { anchor: "end", rotate: -45, size: xfs }) : T(px, m.t + ph + fs + 3, label, { anchor: "middle", size: xfs }));
    });
  }
  if (!y.hide && y.type === "band") {
    const every = Math.max(1, Math.ceil(y.domain.length / Math.max(1, ph / (yfs + 0.5))));
    y.domain.forEach((c, i) => {
      if (i % every) return;
      const py = sy(c) + sy.bandwidth / 2 + yfs * 0.35;
      axes.push(yRight ? T(m.l + pw + 6, py, yTickText[i], { anchor: "start", size: yfs }) : T(m.l - 6, py, yTickText[i], { anchor: "end", size: yfs }));
    });
  }
  if (!x.hide && !x.noAxis) axes.push(`<line x1="${m.l}" x2="${m.l + pw}" y1="${xTop ? m.t : m.t + ph}" y2="${xTop ? m.t : m.t + ph}" stroke="${col.axis}"/>`);
  if (!y.hide && y.type !== "band" && !y.noAxis) axes.push(`<line x1="${yRight ? m.l + pw : m.l}" x2="${yRight ? m.l + pw : m.l}" y1="${m.t}" y2="${m.t + ph}" stroke="${col.axis}"/>`);
  if (xLabel) axes.push(xTop ? T(m.l + pw / 2, (title ? fs + 14 : 0) + fs + 2, xLabel, { anchor: "middle", size: fs, color: col.text }) : T(m.l + pw / 2, m.t + ph + xTickH + fs + 8, xLabel, { anchor: "middle", size: fs, color: col.text }));
  if (yLabel) axes.push(yRight ? T(W - fs * 0.4, m.t + ph / 2, yLabel, { anchor: "middle", size: fs, color: col.text, rotate: -90 }) : T(fs, m.t + ph / 2, yLabel, { anchor: "middle", size: fs, color: col.text, rotate: -90 }));
  const ctx = { sx, sy, m, pw, ph, st, col, fs, uid: opt.uid, W, H };
  // a colour bar along the columns (a heat map's conditions)
  if (spec.colBar && x.type === "band") x.domain.forEach(c => axes.push(`<rect x="${sx(c).toFixed(2)}" y="${(m.t - 8).toFixed(1)}" width="${(sx.bandwidth + 0.4).toFixed(2)}" height="5" fill="${spec.colBar(c)}"/>`));
  // the data, clipped to the plot area
  data.push(`<defs><clipPath id="clip-${opt.uid}"><rect x="${m.l - 6}" y="${m.t - 6}" width="${pw + 12}" height="${ph + 12}"/></clipPath></defs><g clip-path="url(#clip-${opt.uid})">`);
  for (const L of spec.layers || []) {
    if (!L || L.hidden) continue;
    const big = !opt.export && ((L.type === "points" && L.data.length > BIG) || (L.type === "heat" && L.rows * L.cols > 40000));
    if (big) canvasLayers.push(L); else data.push(layerSvg(L, ctx));
    if (L.hover !== false && (L.tip || L.click)) hits.push(L);
  }
  data.push("</g>");
  if (spec.dendrogram) data.push(dendrogramSvg(spec.dendrogram, ctx));
  for (const L of spec.layers || []) if (L && !L.hidden && L.labels) data.push(labelsSvg(L, ctx));
  for (const L of spec.layers || []) if (L && !L.hidden && L.type === "text") data.push(textSvg(L, ctx));
  if (spec.annotate) axes.push(spec.annotate(ctx));
  if (legendH) axes.push(legendSvg(shownLegend, m.l, H - legendH + 6, W, fs, col, opt.uid));
  const bg = col.bg ? `<rect x="0" y="0" width="${W}" height="${H}" fill="${col.bg}"/>` : "";
  const open = `<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" font-family="${esc(font)}">`;
  return { svg: open + bg + grid.join("") + data.join("") + axes.join("") + "</svg>", axes: axes.join(""), font, canvasLayers, hits, ctx };
}
/* the legend drawn into an exported figure, rows of 170 px */
function legendSvg(entries, x0, y0, W, fs, col, uid) {
  const per = Math.max(1, Math.floor((W - 40) / 170)), out = [];
  entries.forEach((e, i) => {
    const lx = x0 + (i % per) * 170, ly = y0 + Math.floor(i / per) * (fs + 10) + fs;
    if (e.gradient) {
      const gid = `g-${uid}-${i}`;
      out.push(`<defs><linearGradient id="${gid}">${e.gradient.map((c, k) => `<stop offset="${(100 * k / Math.max(1, e.gradient.length - 1)).toFixed(1)}%" stop-color="${c}"/>`).join("")}</linearGradient></defs>`);
      out.push(`<text x="${lx}" y="${ly}" font-size="${fs - 1}" fill="${col.text}">${esc(e.min)}</text><rect x="${lx + textWidth(e.min, fs - 1) + 4}" y="${ly - fs * 0.75}" width="70" height="${fs * 0.8}" fill="url(#${gid})"/><text x="${lx + textWidth(e.min, fs - 1) + 78}" y="${ly}" font-size="${fs - 1}" fill="${col.text}">${esc(e.max)} ${esc(e.label || "")}</text>`);
      return;
    }
    out.push(e.shape === "line" ? `<line x1="${lx}" x2="${lx + 14}" y1="${ly - fs * 0.35}" y2="${ly - fs * 0.35}" stroke="${e.color}" stroke-width="3"/>` : `<circle cx="${lx + 5}" cy="${ly - fs * 0.35}" r="5" fill="${e.color}"/>`);
    out.push(`<text x="${lx + 18}" y="${ly}" font-size="${fs - 1}" fill="${col.text}">${esc(shorten(e.label, 26))}</text>`);
  });
  return out.join("");
}
/* a dendrogram of the rows, left of the cells: `tree` from hclust */
function dendrogramSvg(d, ctx) {
  const { sy, m, col } = ctx, width = d.width || 64, x1 = m.l - 4, x0 = Math.max(2, x1 - width + 6);
  const tree = d.tree;
  if (!tree || !tree.length) return "";
  const maxH = Math.max(1e-9, ...tree.map(n => n.height));
  const pos = new Map(), lines = [];
  d.order.forEach((leaf, i) => pos.set("l" + leaf, { y: sy(d.keys[i]) + sy.bandwidth / 2, h: 0 }));
  const xOf = h => x1 - (h / maxH) * (x1 - x0);
  tree.forEach((n, k) => {
    const a = pos.get(n.a), b = pos.get(n.b);
    if (!a || !b) return;
    const xn = xOf(n.height);
    lines.push(`M${xOf(a.h).toFixed(1)},${a.y.toFixed(1)}H${xn.toFixed(1)}V${b.y.toFixed(1)}H${xOf(b.h).toFixed(1)}`);
    pos.set("n" + k, { y: (a.y + b.y) / 2, h: n.height });
  });
  return `<path d="${lines.join("")}" fill="none" stroke="${col.muted}" stroke-width="0.8"/>`;
}
function pointAt(L, d, ctx) {
  const bx = ctx.sx.type === "band" ? ctx.sx.bandwidth : 0;
  const px = ctx.sx(L.x(d)) + (bx ? (L.jitter ? (0.5 + L.jitter(d)) * bx : bx / 2) : 0);
  const py = ctx.sy(L.y(d)) + (ctx.sy.type === "band" ? ctx.sy.bandwidth / 2 : 0);
  return [px, py];
}
function layerSvg(L, ctx) {
  const { sx, sy, m, pw, ph, st, col } = ctx, out = [];
  const r0 = st.pointSize, op = st.opacity;
  switch (L.type) {
    case "rect": {
      const x0 = L.x0 == null ? m.l : sx(L.x0), x1 = L.x1 == null ? m.l + pw : sx(L.x1), y0 = L.y0 == null ? m.t + ph : sy(L.y0), y1 = L.y1 == null ? m.t : sy(L.y1);
      out.push(`<rect x="${Math.min(x0, x1).toFixed(1)}" y="${Math.min(y0, y1).toFixed(1)}" width="${Math.abs(x1 - x0).toFixed(1)}" height="${Math.abs(y1 - y0).toFixed(1)}" fill="${L.fill || col.band}"${L.opacity != null ? ` fill-opacity="${L.opacity}"` : ""}${L.stroke ? ` stroke="${L.stroke}"` : ""}/>`);
      break;
    }
    case "hline": case "vline": {
      for (const v of [].concat(L.values || [L.value])) {
        if (!isNum(v)) continue;
        const dash = L.dash ? ` stroke-dasharray="${L.dash}"` : "";
        out.push(L.type === "hline" ? `<line x1="${m.l}" x2="${m.l + pw}" y1="${sy(v).toFixed(1)}" y2="${sy(v).toFixed(1)}" stroke="${L.color || col.axis}" stroke-width="${L.width || 1}"${dash}/>`
          : `<line x1="${sx(v).toFixed(1)}" x2="${sx(v).toFixed(1)}" y1="${m.t}" y2="${m.t + ph}" stroke="${L.color || col.axis}" stroke-width="${L.width || 1}"${dash}/>`);
      }
      break;
    }
    case "line": {
      const pts = L.points.filter(p => isNum(p[0]) || typeof p[0] === "string").filter(p => isNum(p[1]));
      if (pts.length < 2) break;
      const xy = pts.map(p => [sx(p[0]) + (sx.type === "band" ? sx.bandwidth / 2 : 0), sy(p[1])]);
      const d = "M" + xy.map(p => p[0].toFixed(1) + "," + p[1].toFixed(1)).join("L") + (L.closed ? "Z" : "");
      if (L.area) {
        const base = sy(isNum(L.base) ? L.base : sy.domain[0]);
        out.push(`<path d="${d}L${xy[xy.length - 1][0].toFixed(1)},${base.toFixed(1)}L${xy[0][0].toFixed(1)},${base.toFixed(1)}Z" fill="${L.color}" fill-opacity="${L.areaOpacity || 0.15}"/>`);
      }
      if (L.fill) out.push(`<path d="${d}" fill="${L.fill}" fill-opacity="${L.fillOpacity || 0.12}" stroke="none"/>`);
      out.push(`<path d="${d}" fill="none" stroke="${L.color || col.text}" stroke-width="${((L.width || 1) * st.lineWidth).toFixed(2)}"${L.dash ? ` stroke-dasharray="${L.dash}"` : ""}${L.opacity != null ? ` stroke-opacity="${L.opacity}"` : ""} stroke-linejoin="round" stroke-linecap="round"/>`);
      break;
    }
    case "points": {
      for (const d of L.data) {
        const [px, py] = pointAt(L, d, ctx);
        if (!isNum(px) || !isNum(py)) continue;
        const r = (L.r ? L.r(d) : 1) * r0, fill = L.fill(d), o = (L.opacity ? L.opacity(d) : 1) * op;
        const stroke = L.stroke ? L.stroke(d) : null;
        if (L.shape && L.shape(d) === "square") out.push(`<rect x="${(px - r).toFixed(1)}" y="${(py - r).toFixed(1)}" width="${(2 * r).toFixed(1)}" height="${(2 * r).toFixed(1)}" fill="${fill}" fill-opacity="${o.toFixed(2)}"${stroke ? ` stroke="${stroke}" stroke-width="1.5"` : ""}/>`);
        else out.push(`<circle cx="${px.toFixed(1)}" cy="${py.toFixed(1)}" r="${r.toFixed(2)}" fill="${fill}" fill-opacity="${o.toFixed(2)}"${stroke ? ` stroke="${stroke}" stroke-width="1.5"` : ""}/>`);
      }
      break;
    }
    case "bars": {
      const horizontal = sy.type === "band", bw = sx.type === "band" ? sx.bandwidth : (L.width || 6);
      for (const d of L.data) {
        const v = L.y(d), base = L.y0 ? L.y0(d) : 0;
        if (!isNum(v)) continue;
        const fill = L.fill(d), o = (L.opacity ? L.opacity(d) : 1).toFixed(2);
        if (horizontal) {
          const yy = sy(L.x(d)), x0 = sx(base), x1 = sx(v);
          out.push(`<rect x="${Math.min(x0, x1).toFixed(1)}" y="${yy.toFixed(1)}" width="${Math.abs(x1 - x0).toFixed(1)}" height="${sy.bandwidth.toFixed(1)}" fill="${fill}" fill-opacity="${o}" rx="2"/>`);
        } else {
          const xx = sx.type === "band" ? sx(L.x(d)) : sx(L.x(d)) - bw / 2, y0 = sy(base), y1 = sy(v);
          out.push(`<rect x="${xx.toFixed(1)}" y="${Math.min(y0, y1).toFixed(1)}" width="${Math.max(0.6, bw).toFixed(1)}" height="${Math.max(0.5, Math.abs(y1 - y0)).toFixed(1)}" fill="${fill}" fill-opacity="${o}" rx="${Math.min(3, bw / 4).toFixed(1)}"/>`);
        }
      }
      break;
    }
    case "box": {
      for (const d of L.data) {
        const v = d.values;
        if (!v || !v.length) continue;
        const cx = sx(d.key) + sx.bandwidth / 2, half = sx.bandwidth / 2;
        const q1 = quantileSorted(v, 0.25), q2 = quantileSorted(v, 0.5), q3 = quantileSorted(v, 0.75), iqr = q3 - q1;
        let lo = v[0], hi = v[v.length - 1];
        for (const x of v) if (x >= q1 - 1.5 * iqr) { lo = x; break; }
        for (let i = v.length - 1; i >= 0; i--) if (v[i] <= q3 + 1.5 * iqr) { hi = v[i]; break; }
        if (L.violin && v.length >= 5) {
          const grid = [], n = 48, a = v[0], b = v[v.length - 1];
          for (let i = 0; i <= n; i++) grid.push(a + (b - a) * i / n);
          const sample = v.length > 3000 ? Array.from(v).filter((_, i) => i % Math.ceil(v.length / 3000) === 0) : Array.from(v);
          const dens = d.density || (d.density = kde(sample, grid)), mx = Math.max(...dens) || 1;
          const right = grid.map((g, i) => [cx + dens[i] / mx * half * 0.95, sy(g)]), left = right.map(([px, py]) => [2 * cx - px, py]).reverse();
          out.push(`<path d="M${[...right, ...left].map(p => p[0].toFixed(1) + "," + p[1].toFixed(1)).join("L")}Z" fill="${d.color}" fill-opacity="${(0.35 * st.opacity + 0.08).toFixed(2)}" stroke="${d.color}" stroke-width="1"/>`);
          const bw = Math.max(2.5, half * 0.14);
          out.push(`<line x1="${cx.toFixed(1)}" x2="${cx.toFixed(1)}" y1="${sy(lo).toFixed(1)}" y2="${sy(hi).toFixed(1)}" stroke="${col.text}" stroke-width="1"/>`);
          out.push(`<rect x="${(cx - bw).toFixed(1)}" y="${sy(q3).toFixed(1)}" width="${(2 * bw).toFixed(1)}" height="${Math.max(1, sy(q1) - sy(q3)).toFixed(1)}" fill="${col.text}" fill-opacity="0.75" rx="1.5"/>`);
          out.push(`<circle cx="${cx.toFixed(1)}" cy="${sy(q2).toFixed(1)}" r="2.2" fill="${col.bg || col.panel || "#fff"}"/>`);
        } else {
          const bw = half * 0.7;
          out.push(`<line x1="${cx.toFixed(1)}" x2="${cx.toFixed(1)}" y1="${sy(lo).toFixed(1)}" y2="${sy(hi).toFixed(1)}" stroke="${d.color}" stroke-width="1.2"/>`);
          out.push(`<rect x="${(cx - bw).toFixed(1)}" y="${sy(q3).toFixed(1)}" width="${(2 * bw).toFixed(1)}" height="${Math.max(1, sy(q1) - sy(q3)).toFixed(1)}" fill="${d.color}" fill-opacity="${(0.3 * st.opacity + 0.1).toFixed(2)}" stroke="${d.color}" stroke-width="1.2" rx="2"/>`);
          out.push(`<line x1="${(cx - bw).toFixed(1)}" x2="${(cx + bw).toFixed(1)}" y1="${sy(q2).toFixed(1)}" y2="${sy(q2).toFixed(1)}" stroke="${d.color}" stroke-width="2"/>`);
        }
      }
      break;
    }
    case "heat": {
      const cw = sx.bandwidth || sx.step, chh = sy.bandwidth || sy.step;
      for (let i = 0; i < L.rows; i++) for (let j = 0; j < L.cols; j++) {
        const v = L.value(i, j);
        if (!isNum(v) && !L.missing) continue;
        out.push(`<rect x="${sx(L.colKey(j)).toFixed(2)}" y="${sy(L.rowKey(i)).toFixed(2)}" width="${(cw + 0.4).toFixed(2)}" height="${(chh + 0.4).toFixed(2)}" fill="${isNum(v) ? L.color(v) : L.missing}"/>`);
      }
      break;
    }
  }
  return out.join("");
}
function labelsSvg(L, ctx) {
  const { m, pw, ph, st, col } = ctx, size = st.fontSize - 1;
  const items = L.labels.items.map(d => { const [x, y] = pointAt(L, d, ctx); return { x, y, text: L.labels.text(d), color: L.labels.color ? L.labels.color(d) : col.text }; }).filter(it => isNum(it.x) && isNum(it.y));
  const placed = placeLabels(items, size, { x0: m.l, x1: m.l + pw, y0: m.t, y1: m.t + ph });
  return placed.map(p => (p.leader ? `<line x1="${p.x.toFixed(1)}" y1="${p.y.toFixed(1)}" x2="${(p.lx < p.x ? p.lx + textWidth(p.text, size) : p.lx - 2).toFixed(1)}" y2="${(p.ly - size * 0.35).toFixed(1)}" stroke="${col.muted}" stroke-width="0.7"/>` : "") +
    `<text x="${p.lx.toFixed(1)}" y="${p.ly.toFixed(1)}" font-size="${size}" font-weight="600" fill="${p.color}">${esc(p.text)}</text>`).join("");
}
function textSvg(L, ctx) {
  return L.items.map(t => `<text x="${(t.px != null ? t.px : ctx.sx(t.x)).toFixed(1)}" y="${(t.py != null ? t.py : ctx.sy(t.y)).toFixed(1)}" font-size="${t.size || ctx.st.fontSize - 1}" fill="${t.color || ctx.col.muted}"${t.anchor ? ` text-anchor="${t.anchor}"` : ""}${t.weight ? ` font-weight="${t.weight}"` : ""}>${esc(t.text)}</text>`).join("");
}
function canvasDraw(cv, layers, ctx, W, H) {
  const dpr = Math.min(2, devicePixelRatio || 1);
  cv.width = W * dpr; cv.height = H * dpr; cv.style.width = W + "px"; cv.style.height = H + "px";
  const g = cv.getContext("2d");
  g.setTransform(dpr, 0, 0, dpr, 0, 0);
  g.clearRect(0, 0, W, H);
  g.save(); g.beginPath(); g.rect(ctx.m.l - 6, ctx.m.t - 6, ctx.pw + 12, ctx.ph + 12); g.clip();
  for (const L of layers) {
    if (L.type === "points") {
      const r0 = ctx.st.pointSize, op = ctx.st.opacity;
      for (const d of L.data) {
        const [px, py] = pointAt(L, d, ctx);
        if (!isNum(px) || !isNum(py)) continue;
        g.globalAlpha = (L.opacity ? L.opacity(d) : 1) * op;
        g.fillStyle = L.fill(d);
        g.beginPath(); g.arc(px, py, (L.r ? L.r(d) : 1) * r0, 0, Math.PI * 2); g.fill();
      }
    } else if (L.type === "heat") {
      const cw = ctx.sx.bandwidth || ctx.sx.step, ch = ctx.sy.bandwidth || ctx.sy.step;
      g.globalAlpha = 1;
      for (let i = 0; i < L.rows; i++) for (let j = 0; j < L.cols; j++) {
        const v = L.value(i, j);
        if (!isNum(v)) { if (!L.missing) continue; g.fillStyle = L.missing; } else g.fillStyle = L.color(v);
        g.fillRect(ctx.sx(L.colKey(j)), ctx.sy(L.rowKey(i)), cw + 0.5, ch + 0.5);
      }
    }
  }
  g.restore();
}

/* ---------- a figure on the page ---------- */
class Figure {
  constructor(host, id, opts = {}) {
    this.id = id; this.opts = opts; this.uid = "f" + uid();
    this.root = el("div", { class: "fig" });
    this.root.innerHTML = `<div class="fbar"><div class="ftitle"></div><span class="spacer"></span><div class="tools"><button class="btn sm icon ghost" data-a="edit" title="Edit the figure: text, fonts, sizes, colours, export">${ICONS.edit}</button><button class="btn sm icon ghost" data-a="png" title="Download as PNG (2x); more formats in the editor">${ICONS.download}</button><button class="btn sm icon ghost" data-a="pop" title="In a window of its own, as large as the window">${ICONS.popout}</button></div></div>
      <div class="fscroll"><div class="plotbox"></div></div><div class="fnote hidden"></div><div class="legend"></div>`;
    host.appendChild(this.root);
    this.scroller = this.root.querySelector(".fscroll");
    this.box = this.root.querySelector(".plotbox");
    this.root.querySelector('[data-a="edit"]').onclick = () => openFigureEditor(this);
    this.root.querySelector('[data-a="png"]').onclick = () => this.export("png", 2);
    this.root.querySelector('[data-a="pop"]').onclick = () => popOutFigure(this);
    this.width = 0; this.avail = 0;
    this.ro = new ResizeObserver(debounce(() => { const w = this.scroller.clientWidth; if (w && Math.abs(w - this.avail) > 2) this.redraw(); }, 120));
    this.ro.observe(this.scroller);
    this.bindMouse();
    FIGS[id] = this;
  }
  style() { return figStyle(this.id, this.defaults); }
  set(builder, defaults) { this.builder = builder; this.defaults = defaults || {}; this.redraw(); return this; }
  redraw() {
    if (!this.builder || !this.root.isConnected) return;
    const st = this.style();
    const avail = Math.max(160, this.scroller.clientWidth || this.root.clientWidth || 600);
    this.avail = avail;
    this.spec = this.builder(st, avail);
    if (!this.spec) return;
    let W = avail, H = st.height || this.spec.height || this.opts.height || 340;
    if (this.spec.size) { const s = this.spec.size(avail, st); W = Math.max(160, Math.round(s.width || avail)); H = Math.max(80, Math.round(st.height && !s.fixedHeight ? st.height : s.height || H)); }
    const r = renderFigure(this.spec, W, H, { style: st, export: false, uid: this.uid });
    this.width = W; this.height = H; this.r = r;
    // what does not fit scrolls, under a header and beside an axis that stay in view
    const maxH = this.spec.viewHeight || Math.max(320, Math.round(innerHeight * 0.72));
    const scrollY = H > maxH + 4, scrollX = W > avail + 2, m = r.ctx.m;
    this.scroller.style.maxHeight = scrollY ? maxH + "px" : "";
    this.scroller.classList.toggle("scrolls", scrollX || scrollY);
    const sticky = [];
    if (scrollY && m.t > 4) {
      const corner = scrollX && m.l > 4 ? `<div class="stk-corner" style="width:${m.l}px;height:${m.t}px"><svg width="${m.l}" height="${m.t}" viewBox="0 0 ${m.l} ${m.t}" font-family="${esc(r.font)}">${r.axes}</svg></div>` : "";
      sticky.push(`<div class="stk stk-top" style="width:${W}px;height:${m.t}px;--corner:${corner ? m.l : 0}px">${corner}<svg width="${W}" height="${m.t}" viewBox="0 0 ${W} ${m.t}" font-family="${esc(r.font)}">${r.axes}</svg></div>`);
    }
    if (scrollX && m.l > 4) sticky.push(`<div class="stk stk-left" style="width:${m.l}px;height:${H - (scrollY && m.t > 4 ? m.t : 0)}px"><svg width="${m.l}" height="${H}" viewBox="0 0 ${m.l} ${H}" font-family="${esc(r.font)}" style="margin-top:${scrollY && m.t > 4 ? -m.t : 0}px">${r.axes}</svg></div>`);
    this.box.style.width = W + "px"; this.box.style.height = H + "px";
    this.box.innerHTML = sticky.join("") + r.svg.replace("<svg ", '<svg class="plot" ') + `<canvas class="layer"></canvas><svg class="over" width="${W}" height="${H}"></svg>`;
    const ft = this.root.querySelector(".ftitle");
    ft.textContent = st.title != null && st.title !== "" ? st.title : "";
    const cv = this.box.querySelector("canvas.layer");
    if (r.canvasLayers.length) canvasDraw(cv, r.canvasLayers, r.ctx, W, H); else cv.style.display = "none";
    this.box.querySelector("svg.over").innerHTML = this.selectionSvg();
    this.index();
    const note = this.root.querySelector(".fnote");
    note.textContent = this.spec.note || (scrollY || scrollX ? `Scroll inside the figure to see all of it${scrollY && scrollX ? " (both ways)" : ""}; the download holds all of it.` : "");
    note.classList.toggle("hidden", !note.textContent);
    const lg = this.root.querySelector(".legend");
    lg.innerHTML = st.legend && this.spec.legend ? this.spec.legend.map((e, i) => e.gradient
      ? `<span class="grad" title="${esc(e.hint || "")}">${esc(e.min)}<i style="background:linear-gradient(90deg,${e.gradient.join(",")})"></i>${esc(e.max)} <em>${esc(e.label || "")}</em></span>`
      : `<span data-i="${i}" class="${e.off ? "off" : ""}" title="${esc(e.hint || (this.spec.onLegend ? "Show or hide" : e.label))}"><i class="${e.shape === "line" ? "ln" : ""}" style="background:${e.color}"></i>${esc(shorten(e.label, 40))}</span>`).join("") : "";
    lg.querySelectorAll("span[data-i]").forEach(s => s.onclick = () => { const e = this.spec.legend[+s.dataset.i]; if (this.spec.onLegend) this.spec.onLegend(e.key, e); });
  }
  /* the hover index: points bucketed on a 24-px grid */
  index() {
    this.grid = new Map();
    const ctx = this.r.ctx;
    this.r.hits.forEach((L, li) => {
      if (L.type !== "points") return;
      L.data.forEach((d, i) => {
        const [px, py] = pointAt(L, d, ctx);
        if (!isNum(px) || !isNum(py)) return;
        const k = Math.floor(px / 24) + "," + Math.floor(py / 24);
        let list = this.grid.get(k);
        if (!list) this.grid.set(k, list = []);
        list.push([li, i, px, py]);
      });
    });
  }
  hit(mx, my) {
    const ctx = this.r.ctx;
    let best = null, bd = Infinity;
    const gx = Math.floor(mx / 24), gy = Math.floor(my / 24);
    for (let a = -1; a <= 1; a++) for (let b = -1; b <= 1; b++) for (const e of this.grid.get((gx + a) + "," + (gy + b)) || []) {
      const dd = (e[2] - mx) ** 2 + (e[3] - my) ** 2;
      if (dd < bd) { bd = dd; best = e; }
    }
    if (best && bd <= Math.max(64, (ctx.st.pointSize + 5) ** 2)) { const L = this.r.hits[best[0]]; return { L, d: L.data[best[1]], px: best[2], py: best[3] }; }
    if (mx < ctx.m.l || mx > ctx.m.l + ctx.pw || my < ctx.m.t || my > ctx.m.t + ctx.ph) return null;
    for (const L of [...this.r.hits].reverse()) {
      if (L.type === "bars" || L.type === "box") {
        const band = ctx.sy.type === "band" ? ctx.sy : ctx.sx;
        if (band.type !== "band") continue;
        const key = band.invert(band === ctx.sy ? my : mx);
        const d = L.data.find(e => (L.type === "box" ? e.key : L.x(e)) === key);
        if (d) return { L, d, px: mx, py: my };
      } else if (L.type === "heat") {
        const ck = ctx.sx.invert(mx), rk = ctx.sy.invert(my), j = ctx.sx.index.get(ck), i = ctx.sy.index.get(rk);
        if (i != null && j != null) return { L, d: { i, j }, px: mx, py: my };
      } else if (L.type === "line" && L.tip) {
        let bi = -1, bdist = Infinity;
        L.points.forEach((p, i) => { const dd = Math.abs(ctx.sx(p[0]) - mx); if (dd < bdist) { bdist = dd; bi = i; } });
        if (bi >= 0 && bdist < 30) return { L, d: L.points[bi], px: ctx.sx(L.points[bi][0]), py: ctx.sy(L.points[bi][1]) };
      }
    }
    return null;
  }
  selectionSvg(hover) {
    const out = [], ctx = this.r && this.r.ctx;
    if (!ctx) return "";
    const ring = (px, py, r, color, w = 2) => `<circle cx="${px.toFixed(1)}" cy="${py.toFixed(1)}" r="${r.toFixed(1)}" fill="none" stroke="${color}" stroke-width="${w}"/>`;
    for (const L of this.r.hits) {
      if (L.type !== "points" || !L.selected) continue;
      for (const d of L.data) if (L.selected(d)) { const [px, py] = pointAt(L, d, ctx); if (isNum(px) && isNum(py)) out.push(ring(px, py, ctx.st.pointSize * (L.r ? L.r(d) : 1) + 4, ctx.col.hl, 1.8)); }
    }
    if (hover && hover.L.type === "points") out.push(ring(hover.px, hover.py, ctx.st.pointSize * (hover.L.r ? hover.L.r(hover.d) : 1) + 3, ctx.col.hl, 1.5));
    if (hover && hover.L.type === "line") out.push(ring(hover.px, hover.py, 4, ctx.col.hl, 1.5));
    if (hover && hover.L.type === "heat") {
      const { sx, sy } = ctx, L = hover.L, x0 = sx(L.colKey(hover.d.j)), y0 = sy(L.rowKey(hover.d.i));
      out.push(`<rect x="${x0.toFixed(1)}" y="${y0.toFixed(1)}" width="${(sx.bandwidth || sx.step).toFixed(1)}" height="${(sy.bandwidth || sy.step).toFixed(1)}" fill="none" stroke="${ctx.col.hl}" stroke-width="1.5"/>`);
    }
    if (this.brushRect) { const b = this.brushRect; out.push(`<rect x="${Math.min(b[0], b[2])}" y="${Math.min(b[1], b[3])}" width="${Math.abs(b[2] - b[0])}" height="${Math.abs(b[3] - b[1])}" fill="${cssVar("--sel")}" stroke="${cssVar("--accent")}" stroke-dasharray="4 3"/>`); }
    return out.join("");
  }
  bindMouse() {
    const box = this.box;
    let down = null;
    const pos = ev => { const r = box.getBoundingClientRect(); return [ev.clientX - r.left, ev.clientY - r.top]; };
    const over = () => box.querySelector("svg.over");
    const onSticky = ev => ev.target.closest && ev.target.closest(".stk");
    box.addEventListener("mousemove", ev => {
      if (!this.r) return;
      if (onSticky(ev)) { tip.hide(); return; }
      const [mx, my] = pos(ev);
      if (down && this.spec.onBrush) {
        if (Math.abs(mx - down[0]) + Math.abs(my - down[1]) > 6) { this.brushRect = [down[0], down[1], mx, my]; over().innerHTML = this.selectionSvg(); tip.hide(); }
        return;
      }
      const h = this.hit(mx, my);
      over().innerHTML = this.selectionSvg(h);
      box.style.cursor = h && h.L.click ? "pointer" : (this.spec.onBrush ? "crosshair" : "default");
      if (h && h.L.tip) tip.show(h.L.tip(h.d), ev.clientX, ev.clientY); else tip.hide();
    });
    box.addEventListener("mouseleave", () => { tip.hide(); down = null; this.brushRect = null; if (this.r && over()) over().innerHTML = this.selectionSvg(); });
    box.addEventListener("mousedown", ev => { if (ev.button === 0 && !onSticky(ev)) { down = pos(ev); if (this.spec && this.spec.onBrush) ev.preventDefault(); } });
    box.addEventListener("mouseup", ev => {
      if (!this.r || !down) return;
      const [mx, my] = pos(ev), start = down; down = null;
      if (this.brushRect && this.spec.onBrush) {
        const b = this.brushRect; this.brushRect = null;
        const x0 = Math.min(b[0], b[2]), x1 = Math.max(b[0], b[2]), y0 = Math.min(b[1], b[3]), y1 = Math.max(b[1], b[3]);
        const picked = [];
        for (const L of this.r.hits) if (L.type === "points") for (const d of L.data) { const [px, py] = pointAt(L, d, this.r.ctx); if (px >= x0 && px <= x1 && py >= y0 && py <= y1) picked.push(d); }
        this.spec.onBrush(picked);
        over().innerHTML = this.selectionSvg();
        return;
      }
      if (Math.abs(mx - start[0]) + Math.abs(my - start[1]) > 6) return;
      const h = this.hit(mx, my);
      if (h && h.L.click) h.L.click(h.d, ev);
      else if (this.spec.onEmptyClick) this.spec.onEmptyClick();
    });
  }
  /* the whole figure at its natural size (or the size set in the editor) */
  svgText() {
    const st = this.style(), spec = this.builder(st, this.avail || this.width || 800);
    let W = this.width || 800, H = this.height || 400;
    if (spec.size) { const s = spec.size(Math.max(W, this.avail || 0), st); W = s.width || W; H = s.height || H; }
    W = st.exportWidth || W; H = st.exportHeight || H;
    return { svg: renderFigure(spec, W, H, { style: st, export: true, uid: this.uid + "x" }).svg, W, H };
  }
  export(kind, scaleBy = 2) {
    const name = String(this.style().title || (this.spec && this.spec.title) || this.id).replace(/[^\w.-]+/g, "_").slice(0, 60) || "figure";
    if (kind === "svg") return download(name + ".svg", '<?xml version="1.0" encoding="UTF-8"?>\n' + this.svgText().svg, "image/svg+xml");
    if (kind === "csv") {
      const rows = this.spec && this.spec.csv ? this.spec.csv() : null;
      if (!rows || !rows.length) return toast("This figure has no table to export.");
      return download(name + ".csv", toCsv(rows), "text/csv");
    }
    const { svg, W, H } = this.svgText();
    const img = new Image();
    img.onload = () => {
      const c = document.createElement("canvas"); c.width = W * scaleBy; c.height = H * scaleBy;
      const g = c.getContext("2d"); g.scale(scaleBy, scaleBy); g.drawImage(img, 0, 0);
      c.toBlob(b => download(name + ".png", b, "image/png"), "image/png");
    };
    img.onerror = () => toast("The PNG could not be made; try SVG.");
    img.src = "data:image/svg+xml;charset=utf-8," + encodeURIComponent(svg);
  }
}
function download(name, content, type) {
  const blob = content instanceof Blob ? content : new Blob([content], { type });
  const a = el("a", { href: URL.createObjectURL(blob), download: name });
  document.body.appendChild(a); a.click();
  setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 1000);
}
function toCsv(rows) {
  const keys = Object.keys(rows[0]);
  const cell = v => { const s = v == null || (typeof v === "number" && !isFinite(v)) ? "" : String(v); return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s; };
  return [keys.join(","), ...rows.map(r => keys.map(k => cell(r[k])).join(","))].join("\n");
}
/* a figure in a host element: made once, rebuilt on later calls */
function figure(host, id, builder, defaults, opts) {
  let f = FIGS[id];
  if (!f || !f.root.isConnected || f.root.parentElement !== host) { if (f) f.ro.disconnect(); host.innerHTML = ""; f = new Figure(host, id, opts); }
  return f.set(builder, defaults);
}
function redrawFigures() { for (const f of Object.values(FIGS)) if (f.root.isConnected) f.redraw(); }

/* ---------- heat maps ---------- */
/* A heat map's spec: rows and columns of readable size (the editor sets
   them), column labels on top with a colour bar, row labels on the right
   with a dendrogram on the left, a colour key; tall ones scroll under their
   header. `cells`: { rows: [keys], cols: [keys], value(i, j), color(v),
   rowLabel(key), colLabel(key), colColor(key), tree, tip, click, key }. */
const HEAT_DEFAULTS = { cellHeight: 0, cellWidth: 0, dendrogram: true };
function heatmapSpec(st, c, avail = 900) {
  const nr = c.rows.length, nc = c.cols.length, fs = st.fontSize;
  const dendro = c.tree && st.dendrogram !== false && nr > 2 ? 70 : 0;
  let ch = st.cellHeight || (nr <= 40 ? 18 : nr <= 200 ? 14 : nr <= 1000 ? 11 : Math.max(2, Math.round(9000 / nr)));
  const rowLabels = ch >= 9;
  const rowW = rowLabels ? Math.min(240, Math.max(30, ...c.rows.map(k => textWidth(shorten(c.rowLabel(k), 32), clamp(ch - 1.5, 7, fs - 1))))) + 16 : 10;
  const room = avail - dendro - 8 - rowW - 8;
  let cw = st.cellWidth || clamp(room / nc, nc > 600 ? 1 : 3, 46);
  if (c.square && !st.cellWidth && !st.cellHeight) { cw = clamp(room / nc, 2, 28); ch = cw; }
  const colLabels = cw >= 9;
  const colLabelH = colLabels ? Math.min(200, Math.max(20, ...c.cols.map(k => textWidth(shorten(c.colLabel(k), 28), fs - 1))) * 0.82 + 14) : 6;
  const top = colLabelH + (c.colColor ? 10 : 0) + (c.xLabel ? fs + 12 : 0) + 6;
  const width = Math.round(dendro + 8 + nc * cw + rowW + 8), height = Math.round(top + nr * ch + 10);
  const hidden = [!colLabels ? "column names (narrow columns)" : "", !(ch >= 9) ? "row names (thin rows)" : ""].filter(Boolean);
  return {
    title: c.title,
    note: c.note || (hidden.length ? `Hover for the ${hidden.join(" and ")}; set the row height or column width in the editor to show them.` : ""),
    size: () => ({ width, height, fixedHeight: true }),
    margin: { l: dendro + 8, r: rowW + 8, t: top, b: 10 },
    x: { type: "band", domain: c.cols, padding: 0, position: "top", labels: k => c.colLabel(k), labelChars: 28, rotate: true, hide: !colLabels, noAxis: true, label: c.xLabel || "", labelSize: clamp(cw - 1, 7, fs - 1) },
    y: { type: "band", domain: c.rows, padding: 0, position: "right", labels: k => c.rowLabel(k), labelChars: 32, hide: !(ch >= 9), label: "", labelSize: clamp(ch - 1.5, 7, fs - 1) },
    colBar: c.colColor || null,
    dendrogram: dendro ? { tree: c.tree, order: c.order, keys: c.rows, width: dendro } : null,
    layers: [{ type: "heat", rows: nr, cols: nc, value: c.value, color: c.color, rowKey: i => c.rows[i], colKey: j => c.cols[j], missing: c.missing || cssVar("--input"), tip: c.tip, click: c.click }],
    legend: c.legend,
    annotate: c.annotate,
    extras: [
      { key: "cellHeight", label: "Row height (px, 0: automatic)", min: 0, max: 40, step: 1 },
      { key: "cellWidth", label: "Column width (px, 0: automatic)", min: 0, max: 120, step: 1 },
      ...(c.tree ? [{ key: "dendrogram", label: "Dendrogram of the rows", type: "check" }] : []),
      ...(c.extras || []),
    ],
    csv: c.csv,
  };
}

/* ---------- the figure editor ---------- */
function openFigureEditor(fig) {
  const st = fig.style(), d = $("figdrawer"), spec = fig.spec || {};
  const extras = spec.extras || [];
  const conds = spec.legend ? spec.legend.filter(e => e.condition) : [];
  const series = spec.legend ? spec.legend.filter(e => e.styleKey) : [];
  const fontOpts = FONTS.map(([v, l]) => `<option value="${esc(v)}"${st.font === v ? " selected" : ""}>${esc(l)}</option>`).join("");
  const range = (key, label, min, max, step) => `<label class="field"><span>${label} <b class="muted" data-v="${key}">${st[key]}</b></span><input type="range" data-k="${key}" min="${min}" max="${max}" step="${step}" value="${st[key]}"></label>`;
  d.innerHTML = `<div class="dhead"><h2>Edit the figure</h2><span class="spacer"></span><button class="btn sm icon ghost" data-a="close" title="Close">${ICONS.close}</button></div>
    <p class="dsub">Changes show at once and are kept in this browser. Downloads use the size and background below, for a journal's column width.</p>
    <div class="group"><h4>Text</h4>
      <label class="field full"><span>Title</span><input class="input" data-k="title" value="${esc(st.title != null ? st.title : spec.title || "")}"></label>
      <label class="field full"><span>x axis</span><input class="input" data-k="xLabel" value="${esc(st.xLabel != null ? st.xLabel : (spec.x && spec.x.label) || "")}"></label>
      <label class="field full"><span>y axis</span><input class="input" data-k="yLabel" value="${esc(st.yLabel != null ? st.yLabel : (spec.y && spec.y.label) || "")}"></label>
      <label class="field full"><span>Font</span><select class="input" data-k="font">${fontOpts}</select></label>
      ${range("fontSize", "Font size", 7, 22, 0.5)}
    </div>
    <div class="group"><h4>Marks</h4>
      ${range("pointSize", "Point size", 0.5, 12, 0.1)}${range("opacity", "Opacity", 0.05, 1, 0.05)}
      ${range("lineWidth", "Line width", 0.3, 5, 0.1)}${spec.size ? "" : range("height", "Height on the page (0: auto)", 0, 1000, 10)}
      <label class="check"><input type="checkbox" data-k="grid"${st.grid ? " checked" : ""}> Grid lines</label>
      <label class="check"><input type="checkbox" data-k="legend"${st.legend ? " checked" : ""}> Legend</label>
    </div>
    ${extras.length ? `<div class="group"><h4>This figure</h4>${extras.map(e => e.type === "color" ? `<label class="field"><span>${esc(e.label)}</span><input type="color" data-k="${e.key}" value="${esc(toHex(st[e.key] || e.value))}"></label>`
      : e.type === "check" ? `<label class="check full"><input type="checkbox" data-k="${e.key}"${st[e.key] ? " checked" : ""}> ${esc(e.label)}</label>`
      : e.type === "select" ? `<label class="field full"><span>${esc(e.label)}</span><select class="input" data-k="${e.key}">${e.options.map(([v, l]) => `<option value="${esc(v)}"${String(st[e.key]) === String(v) ? " selected" : ""}>${esc(l)}</option>`).join("")}</select></label>`
      : range(e.key, e.label, e.min, e.max, e.step)).join("")}</div>` : ""}
    ${conds.length ? `<div class="group"><h4>Condition colours (every figure)</h4>${conds.map(e => `<label class="field"><span>${esc(shorten(e.label, 28))}</span><input type="color" data-cond="${esc(e.key)}" value="${toHex(e.color)}"></label>`).join("")}</div>` : ""}
    ${series.length ? `<div class="group"><h4>Series colours</h4>${series.map(e => `<label class="field"><span>${esc(e.label)}</span><input type="color" data-series="${esc(e.styleKey)}" value="${toHex(e.color)}"></label>`).join("")}</div>` : ""}
    <div class="group"><h4>Download</h4>
      <label class="field"><span>Width (px, 0: as shown)</span><input class="input" type="number" min="0" step="10" data-k="exportWidth" value="${st.exportWidth}"></label>
      <label class="field"><span>Height (px, 0: as shown)</span><input class="input" type="number" min="0" step="10" data-k="exportHeight" value="${st.exportHeight}"></label>
      <div class="full row"><span class="muted" style="font-size:12px">Journal width:</span><button class="btn sm" data-preset="1">1 column (89 mm)</button><button class="btn sm" data-preset="2">2 columns (183 mm)</button></div>
      <label class="field full"><span>Background</span><select class="input" data-k="exportBg"><option value="white"${st.exportBg === "white" ? " selected" : ""}>White, dark text (print)</option><option value="transparent"${st.exportBg === "transparent" ? " selected" : ""}>Transparent, dark text</option><option value="theme"${st.exportBg === "theme" ? " selected" : ""}>As shown on screen</option></select></label>
      <div class="full row"><button class="btn sm" data-x="svg">SVG</button><button class="btn sm" data-x="png2">PNG 2x</button><button class="btn sm" data-x="png4">PNG 4x</button><button class="btn sm" data-x="csv">Data (CSV)</button></div>
    </div>
    <div class="row" style="margin-top:14px"><button class="btn sm danger" data-a="reset">Reset this figure</button></div>`;
  d.classList.add("on");
  d.querySelector('[data-a="close"]').onclick = () => d.classList.remove("on");
  d.querySelector('[data-a="reset"]').onclick = () => { delete S.figures[fig.id]; save(); fig.redraw(); openFigureEditor(fig); };
  d.querySelectorAll("[data-k]").forEach(inp => {
    const handler = () => {
      const k = inp.dataset.k;
      let v = inp.type === "checkbox" ? inp.checked : inp.type === "range" || inp.type === "number" ? +inp.value : inp.value;
      if (["title", "xLabel", "yLabel"].includes(k) && v === "") v = null;
      setFigStyle(fig.id, { [k]: v });
      const shown = d.querySelector(`[data-v="${k}"]`); if (shown) shown.textContent = inp.value;
      fig.redraw();
    };
    inp.addEventListener(inp.tagName === "SELECT" || inp.type === "checkbox" ? "change" : "input", debounce(handler, inp.type === "range" ? 30 : 200));
  });
  d.querySelectorAll("[data-cond]").forEach(inp => inp.addEventListener("input", debounce(() => {
    const c = condition(inp.dataset.cond); if (!c) return;
    c.color = inp.value; designChanged("colour");
  }, 120)));
  d.querySelectorAll("[data-series]").forEach(inp => inp.addEventListener("input", debounce(() => { setFigStyle(fig.id, { [inp.dataset.series]: inp.value }); fig.redraw(); }, 80)));
  d.querySelectorAll("[data-preset]").forEach(b => b.onclick = () => {
    // 89 or 183 mm at 96 px per inch, in the figure's own proportion
    const w = b.dataset.preset === "1" ? 336 : 692, h = Math.round(w * (fig.height / Math.max(1, fig.width)));
    setFigStyle(fig.id, { exportWidth: w, exportHeight: Math.max(220, h), fontSize: b.dataset.preset === "1" ? 8 : 9 });
    fig.redraw(); openFigureEditor(fig);
  });
  d.querySelectorAll("[data-x]").forEach(b => b.onclick = () => { const x = b.dataset.x; fig.export(x === "svg" ? "svg" : x === "csv" ? "csv" : "png", x === "png4" ? 4 : 2); });
}
function toHex(c) {
  if (/^#[0-9a-f]{6}$/i.test(c || "")) return c;
  const ctx = document.createElement("canvas").getContext("2d"); ctx.fillStyle = c || "#888888"; const v = ctx.fillStyle;
  return /^#[0-9a-f]{6}$/i.test(v) ? v : "#888888";
}

/* ---------- small inline charts and colour scales ---------- */
function sparkBars(values, color) {
  const v = values.filter(isNum);
  if (!v.length) return "";
  const max = Math.max(...v) || 1, n = values.length, w = 100 / n;
  return `<svg class="spark" viewBox="0 0 100 28" preserveAspectRatio="none">${values.map((x, i) => isNum(x) ? `<rect x="${(i * w + w * 0.15).toFixed(2)}" y="${(28 - x / max * 26).toFixed(2)}" width="${(w * 0.7).toFixed(2)}" height="${Math.max(0.5, x / max * 26).toFixed(2)}" rx="1" fill="${color}" fill-opacity="${(0.35 + 0.65 * i / Math.max(1, n - 1)).toFixed(2)}"/>` : "").join("")}</svg>`;
}
/* blue - neutral - red, for log ratios and z-scores */
function divergingColor(v, lim) {
  const t = clamp(v / (lim || 1), -1, 1), light = document.body.dataset.theme === "light";
  const neutral = light ? [246, 244, 244] : [44, 20, 27], hi = light ? [203, 69, 55] : [255, 92, 122], lo = light ? [33, 45, 188] : [92, 184, 255];
  const c = t >= 0 ? hi : lo, a = Math.abs(t);
  return `rgb(${Math.round(neutral[0] + (c[0] - neutral[0]) * a)},${Math.round(neutral[1] + (c[1] - neutral[1]) * a)},${Math.round(neutral[2] + (c[2] - neutral[2]) * a)})`;
}
/* dark violet to warm yellow, for correlations and intensities */
function sequentialColor(t) {
  t = clamp(t, 0, 1);
  const stops = [[30, 10, 50], [95, 18, 110], [199, 45, 120], [255, 120, 110], [255, 222, 150]];
  const at = t * (stops.length - 1), i = Math.min(stops.length - 2, Math.floor(at)), f = at - i;
  const c = stops[i].map((v, k) => Math.round(v + (stops[i + 1][k] - v) * f));
  return `rgb(${c[0]},${c[1]},${c[2]})`;
}
/* a colour scale's key for a legend: `n` colours from `fn(t)`, t 0 to 1 */
function gradientOf(fn, n = 7) { return Array.from({ length: n }, (_, k) => fn(k / (n - 1))); }
