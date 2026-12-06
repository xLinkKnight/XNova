"use strict";
// Figures of the viewer's graphs and panels: SVG and PDF (vector, written
// here; heat maps are embedded as images) and PNG (300 dpi). Each graph is
// drawn by its own code (`paintTo`) into a writer that takes the same calls as
// a canvas. A whole panel keeps its titles, details, graphs and notes where
// they are on screen, without its controls. Figures are always in XNova's
// light colours, ready for print, even when the page is dark.

const FIG_FONT = "Arial, Helvetica, sans-serif";
const LIGHT_COLORS = { INK: "#2d3036", MUTED: "#686460", LINE: "#eae2e6", ACCENT: "#da0078", PANEL: "#ffffff", MS2C: "#b45309", OKC: "#197837", DIAC: "#3b9ad9" };
const PNG_DPI = 300;

// run `fn` (synchronously) with the light colours
function inLightColors(fn) {
  const saved = { INK, MUTED, LINE, ACCENT, PANEL, MS2C, OKC, DIAC };
  ({ INK, MUTED, LINE, ACCENT, PANEL, MS2C, OKC, DIAC } = LIGHT_COLORS);
  try {
    return fn();
  } finally {
    ({ INK, MUTED, LINE, ACCENT, PANEL, MS2C, OKC, DIAC } = saved);
  }
}

// ---------------------------------------------------------------- shared helpers

function parseColor(c) {
  const text = String(c || "#000").trim();
  if (text[0] === "#") {
    const [r, g, b] = rgbOf(text);
    return { r, g, b, a: 1 };
  }
  const m = text.match(/rgba?\(([^)]+)\)/);
  if (m) {
    const p = m[1].split(",").map((s) => parseFloat(s));
    return { r: p[0], g: p[1], b: p[2], a: p.length > 3 ? p[3] : 1 };
  }
  return { r: 0, g: 0, b: 0, a: 1 };
}

function parseFont(font) {
  const m = String(font).match(/(\d+(?:\.\d+)?)px/);
  return { size: m ? parseFloat(m[1]) : 11, bold: /\b(bold|[6-9]00)\b/.test(font) };
}

const measurer = document.createElement("canvas").getContext("2d");
function measure(text, font) {
  const f = parseFont(font);
  measurer.font = `${f.bold ? "bold " : ""}${f.size}px ${FIG_FONT}`;
  return measurer.measureText(text);
}

// the canvas text baselines, as offsets to the alphabetic baseline
function baselineShift(baseline, size) {
  switch (baseline) {
    case "top": case "hanging": return 0.78 * size;
    case "middle": return 0.32 * size;
    case "bottom": case "ideographic": return -0.21 * size;
    default: return 0;
  }
}
function alignShift(align, width) {
  return align === "center" ? -width / 2 : align === "right" || align === "end" ? -width : 0;
}

// matrix product (a b c d e f, as canvas transforms)
function mul(m, n) {
  return [m[0] * n[0] + m[2] * n[1], m[1] * n[0] + m[3] * n[1], m[0] * n[2] + m[2] * n[3], m[1] * n[2] + m[3] * n[3],
    m[0] * n[4] + m[2] * n[5] + m[4], m[1] * n[4] + m[3] * n[5] + m[5]];
}
const num = (v) => (Math.round(v * 100) / 100).toString();

// What both writers share: the canvas state they understand, and the
// transform, applied to every coordinate (the viewer only translates, and
// rotates its y-axis labels)
class FigureWriter {
  constructor(w, h) {
    this.w = w; this.h = h;
    this.fillStyle = "#000"; this.strokeStyle = "#000"; this.lineWidth = 1; this.font = AXIS_FONT;
    this.textAlign = "start"; this.textBaseline = "alphabetic"; this.globalAlpha = 1; this.imageSmoothingEnabled = true;
    this.dash = []; this.m = [1, 0, 0, 1, 0, 0]; this.stack = []; this.path = [];
  }
  save() {
    this.stack.push({ fillStyle: this.fillStyle, strokeStyle: this.strokeStyle, lineWidth: this.lineWidth, font: this.font,
      textAlign: this.textAlign, textBaseline: this.textBaseline, dash: this.dash.slice(), m: this.m.slice(), clip: this.clipId });
    this.pushState();
  }
  restore() {
    const s = this.stack.pop();
    if (!s) return;
    Object.assign(this, { fillStyle: s.fillStyle, strokeStyle: s.strokeStyle, lineWidth: s.lineWidth, font: s.font,
      textAlign: s.textAlign, textBaseline: s.textBaseline, dash: s.dash, m: s.m, clipId: s.clip });
    this.popState();
  }
  pushState() {}
  popState() {}
  translate(x, y) { this.m = mul(this.m, [1, 0, 0, 1, x, y]); }
  rotate(a) { const c = Math.cos(a), s = Math.sin(a); this.m = mul(this.m, [c, s, -s, c, 0, 0]); }
  scale(x, y) { this.m = mul(this.m, [x, 0, 0, y, 0, 0]); }
  setTransform() {}
  clearRect() {}
  setLineDash(d) { this.dash = d ? d.slice() : []; }
  getLineDash() { return this.dash.slice(); }
  measureText(text) { return measure(text, this.font); }
  pt(x, y) { const m = this.m; return [m[0] * x + m[2] * y + m[4], m[1] * x + m[3] * y + m[5]]; }
  scaleOf() { return Math.hypot(this.m[0], this.m[1]); }
  beginPath() { this.path = []; }
  moveTo(x, y) { this.path.push(["M", ...this.pt(x, y)]); }
  lineTo(x, y) { this.path.push(["L", ...this.pt(x, y)]); }
  closePath() { this.path.push(["Z"]); }
  rect(x, y, w, h) {
    this.moveTo(x, y); this.lineTo(x + w, y); this.lineTo(x + w, y + h); this.lineTo(x, y + h); this.closePath();
  }
  // full circles (the only arcs the viewer draws)
  arc(x, y, r) {
    const [cx, cy] = this.pt(x, y);
    this.path.push(["O", cx, cy, r * this.scaleOf()]);
  }
}

// ---------------------------------------------------------------- SVG

class SvgWriter extends FigureWriter {
  constructor(w, h) {
    super(w, h);
    this.out = []; this.defs = []; this.ids = 0; this.clipId = null;
  }
  d() {
    return this.path.map((p) => {
      if (p[0] === "Z") return "Z";
      if (p[0] === "O") {
        const [, x, y, r] = p;
        return `M${num(x + r)} ${num(y)}A${num(r)} ${num(r)} 0 1 0 ${num(x - r)} ${num(y)}A${num(r)} ${num(r)} 0 1 0 ${num(x + r)} ${num(y)}Z`;
      }
      return `${p[0]}${num(p[1])} ${num(p[2])}`;
    }).join("");
  }
  paint(c, kind) {
    const rgb = `rgb(${Math.round(c.r)},${Math.round(c.g)},${Math.round(c.b)})`;
    const a = c.a * this.globalAlpha;
    return `${kind}="${rgb}"${a < 1 ? ` ${kind}-opacity="${num(a)}"` : ""}`;
  }
  clipAttr() { return this.clipId ? ` clip-path="url(#${this.clipId})"` : ""; }
  stroke() {
    if (!this.path.length) return;
    const dash = this.dash.length ? ` stroke-dasharray="${this.dash.map((v) => num(v * this.scaleOf())).join(" ")}"` : "";
    this.out.push(`<path d="${this.d()}" fill="none" ${this.paint(parseColor(this.strokeStyle), "stroke")} stroke-width="${num(this.lineWidth * this.scaleOf())}"${dash}${this.clipAttr()}/>`);
  }
  fill() {
    if (!this.path.length) return;
    this.out.push(`<path d="${this.d()}" ${this.paint(parseColor(this.fillStyle), "fill")}${this.clipAttr()}/>`);
  }
  fillRect(x, y, w, h) { const keep = this.path; this.beginPath(); this.rect(x, y, w, h); this.fill(); this.path = keep; }
  strokeRect(x, y, w, h) { const keep = this.path; this.beginPath(); this.rect(x, y, w, h); this.stroke(); this.path = keep; }
  clip() {
    const id = `clip${++this.ids}`;
    this.defs.push(`<clipPath id="${id}"><path d="${this.d()}"/></clipPath>`);
    this.clipId = id;
  }
  fillText(text, x, y) {
    if (text === null || text === undefined || text === "") return;
    text = String(text);
    const f = parseFont(this.font);
    const width = measure(text, this.font).width;
    const [px, py] = this.pt(x + alignShift(this.textAlign, width), y + baselineShift(this.textBaseline, f.size));
    const angle = (Math.atan2(this.m[1], this.m[0]) * 180) / Math.PI;
    const rotate = Math.abs(angle) > 0.01 ? ` transform="rotate(${num(angle)} ${num(px)} ${num(py)})"` : "";
    const esc = text.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
    this.out.push(`<text x="${num(px)}" y="${num(py)}" font-family="${FIG_FONT}" font-size="${num(f.size * this.scaleOf())}"${f.bold ? ' font-weight="bold"' : ""} ${this.paint(parseColor(this.fillStyle), "fill")}${rotate}${this.clipAttr()}>${esc}</text>`);
  }
  drawImage(img, x, y, w, h) {
    const [px, py] = this.pt(x, y);
    const s = this.scaleOf();
    const data = img.toDataURL("image/png");
    this.out.push(`<image x="${num(px)}" y="${num(py)}" width="${num(w * s)}" height="${num(h * s)}" preserveAspectRatio="none" image-rendering="optimizeSpeed" style="image-rendering:pixelated" href="${data}" xlink:href="${data}"${this.clipAttr()}/>`);
  }
  toString() {
    return `<?xml version="1.0" encoding="UTF-8"?>\n<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="${num(this.w)}" height="${num(this.h)}" viewBox="0 0 ${num(this.w)} ${num(this.h)}">\n` +
      `<defs>${this.defs.join("")}</defs>\n${this.out.join("\n")}\n</svg>\n`;
  }
}

// ---------------------------------------------------------------- PDF

// characters of the standard fonts' encoding (WinAnsi), and stand-ins
const WIN_ANSI = { "€": 0x80, "…": 0x85, "‘": 0x91, "’": 0x92, "“": 0x93, "”": 0x94, "•": 0x95, "–": 0x96, "—": 0x97, "™": 0x99, "μ": 0xb5 };
const STAND_IN = { "≤": "<=", "≥": ">=", "→": "->", "←": "<-", "⁺": "+", "⁻": "-", "⁰": "0", "⁴": "4", "⁵": "5", "⁶": "6", "⁷": "7", "⁸": "8", "⁹": "9", "Δ": "D", "▾": "v", "▼": "v", "▲": "^", "√": "sqrt", "∞": "inf" };
function pdfString(text) {
  let out = "(";
  for (const ch of String(text)) {
    let code = ch.codePointAt(0);
    if (WIN_ANSI[ch] !== undefined) code = WIN_ANSI[ch];
    else if (code > 0xff) {
      const s = STAND_IN[ch] || "?";
      for (const c of s) out += c === "(" || c === ")" || c === "\\" ? "\\" + c : c;
      continue;
    }
    if (ch === "(" || ch === ")" || ch === "\\") out += "\\" + ch;
    else if (code < 32 || code > 126) out += "\\" + code.toString(8).padStart(3, "0");
    else out += ch;
  }
  return out + ")";
}

class PdfWriter extends FigureWriter {
  // the page is w x h CSS pixels: 0.75 pt each, y up
  constructor(w, h) {
    super(w, h);
    this.k = 0.75;
    this.ops = [];
    this.alphas = new Map();
    this.images = [];
  }
  X(x) { return num(x * this.k); }
  Y(y) { return num((this.h - y) * this.k); }
  pushState() { this.ops.push("q"); }
  popState() { this.ops.push("Q"); }
  color(c, stroke) {
    const rgb = `${num(c.r / 255)} ${num(c.g / 255)} ${num(c.b / 255)} ${stroke ? "RG" : "rg"}`;
    const a = Math.round(c.a * this.globalAlpha * 100) / 100;
    if (!this.alphas.has(a)) this.alphas.set(a, `GA${this.alphas.size}`);
    this.ops.push(`/${this.alphas.get(a)} gs ${rgb}`);
  }
  pathOps() {
    const kappa = 0.5522847498;
    return this.path.map((p) => {
      if (p[0] === "Z") return "h";
      if (p[0] === "O") {
        const [, x, y, r] = p;
        const c = r * kappa;
        const P = (a, b) => `${this.X(a)} ${this.Y(b)}`;
        return `${P(x + r, y)} m ${P(x + r, y + c)} ${P(x + c, y + r)} ${P(x, y + r)} c ${P(x - c, y + r)} ${P(x - r, y + c)} ${P(x - r, y)} c ` +
          `${P(x - r, y - c)} ${P(x - c, y - r)} ${P(x, y - r)} c ${P(x + c, y - r)} ${P(x + r, y - c)} ${P(x + r, y)} c h`;
      }
      return `${this.X(p[1])} ${this.Y(p[2])} ${p[0] === "M" ? "m" : "l"}`;
    }).join(" ");
  }
  stroke() {
    if (!this.path.length) return;
    this.color(parseColor(this.strokeStyle), true);
    const s = this.scaleOf() * this.k;
    this.ops.push(`${num(this.lineWidth * s)} w [${this.dash.map((v) => num(v * s)).join(" ")}] 0 d ${this.pathOps()} S`);
  }
  fill() {
    if (!this.path.length) return;
    this.color(parseColor(this.fillStyle), false);
    this.ops.push(`${this.pathOps()} f`);
  }
  fillRect(x, y, w, h) { const keep = this.path; this.beginPath(); this.rect(x, y, w, h); this.fill(); this.path = keep; }
  strokeRect(x, y, w, h) { const keep = this.path; this.beginPath(); this.rect(x, y, w, h); this.stroke(); this.path = keep; }
  clip() { this.ops.push(`${this.pathOps()} W n`); }
  fillText(text, x, y) {
    if (text === null || text === undefined || text === "") return;
    text = String(text);
    const f = parseFont(this.font);
    const width = measure(text, this.font).width;
    const [px, py] = this.pt(x + alignShift(this.textAlign, width), y + baselineShift(this.textBaseline, f.size));
    // the canvas turns clockwise (y down), the page counter-clockwise (y up)
    const angle = -Math.atan2(this.m[1], this.m[0]);
    const c = num(Math.cos(angle)), s = num(Math.sin(angle)), ns = num(-Math.sin(angle));
    this.color(parseColor(this.fillStyle), false);
    this.ops.push(`BT /${f.bold ? "F2" : "F1"} ${num(f.size * this.scaleOf() * this.k)} Tf ${c} ${s} ${ns} ${c} ${this.X(px)} ${this.Y(py)} Tm ${pdfString(text)} Tj ET`);
  }
  drawImage(img, x, y, w, h) {
    const [px, py] = this.pt(x, y);
    const s = this.scaleOf();
    const data = img.getContext("2d").getImageData(0, 0, img.width, img.height).data;
    const rgb = new Uint8Array(img.width * img.height * 3);
    for (let i = 0, j = 0; i < data.length; i += 4, j += 3) {
      // over white, in case of transparent pixels
      const a = data[i + 3] / 255;
      rgb[j] = data[i] * a + 255 * (1 - a); rgb[j + 1] = data[i + 1] * a + 255 * (1 - a); rgb[j + 2] = data[i + 2] * a + 255 * (1 - a);
    }
    const name = `Im${this.images.length}`;
    this.images.push({ name, w: img.width, h: img.height, rgb });
    this.ops.push(`q ${num(w * s * this.k)} 0 0 ${num(h * s * this.k)} ${this.X(px)} ${this.Y(py + h * s)} cm /${name} Do Q`);
  }

  async toPdf() {
    const enc = new TextEncoder();
    const deflate = async (bytes) => new Uint8Array(await new Response(new Blob([bytes]).stream().pipeThrough(new CompressionStream("deflate"))).arrayBuffer());
    const content = await deflate(enc.encode(this.ops.join("\n")));
    const images = [];
    for (const im of this.images) images.push({ ...im, data: await deflate(im.rgb) });
    const W = num(this.w * this.k), H = num(this.h * this.k);
    const objects = [];
    const add = (head, stream) => { objects.push({ head, stream }); return objects.length; };
    const catalog = add("<< /Type /Catalog /Pages 2 0 R >>");
    add("<< /Type /Pages /Kids [3 0 R] /Count 1 >>");
    const pageIndex = objects.push(null); // the page, once its resources are known
    const f1 = add("<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>");
    const f2 = add("<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>");
    const contents = add(`<< /Length ${content.length} /Filter /FlateDecode >>`, content);
    const xobjects = images.map((im) => `/${im.name} ${add(`<< /Type /XObject /Subtype /Image /Width ${im.w} /Height ${im.h} /ColorSpace /DeviceRGB /BitsPerComponent 8 /Length ${im.data.length} /Filter /FlateDecode >>`, im.data)} 0 R`);
    const states = [...this.alphas].map(([a, n]) => `/${n} << /ca ${a} /CA ${a} >>`).join(" ");
    objects[pageIndex - 1] = { head: `<< /Type /Page /Parent 2 0 R /MediaBox [0 0 ${W} ${H}] /Contents ${contents} 0 R /Resources << /Font << /F1 ${f1} 0 R /F2 ${f2} 0 R >> /ExtGState << ${states} >> /XObject << ${xobjects.join(" ")} >> >> >>` };
    const parts = [enc.encode("%PDF-1.4\n%\xe2\xe3\xcf\xd3\n")];
    let offset = parts[0].length;
    const offsets = [];
    objects.forEach((o, i) => {
      offsets.push(offset);
      const head = enc.encode(`${i + 1} 0 obj\n${o.head}\n`);
      const tail = enc.encode(o.stream ? "\nendstream\nendobj\n" : "endobj\n");
      const chunk = o.stream ? [head, enc.encode("stream\n"), o.stream, tail] : [head, tail];
      for (const c of chunk) { parts.push(c); offset += c.length; }
    });
    const xref = `xref\n0 ${objects.length + 1}\n0000000000 65535 f \n` + offsets.map((o) => `${String(o).padStart(10, "0")} 00000 n \n`).join("") +
      `trailer\n<< /Size ${objects.length + 1} /Root ${catalog} 0 R >>\nstartxref\n${offset}\n%%EOF\n`;
    parts.push(enc.encode(xref));
    return new Blob(parts, { type: "application/pdf" });
  }
}

// ---------------------------------------------------------------- PNG (300 dpi)

const CRC_TABLE = (() => {
  const t = new Uint32Array(256);
  for (let n = 0; n < 256; n++) {
    let c = n;
    for (let k = 0; k < 8; k++) c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1;
    t[n] = c >>> 0;
  }
  return t;
})();
function crc32(bytes) {
  let c = 0xffffffff;
  for (const b of bytes) c = CRC_TABLE[(c ^ b) & 0xff] ^ (c >>> 8);
  return (c ^ 0xffffffff) >>> 0;
}
// the PNG with its resolution (a pHYs chunk after IHDR)
function withDpi(png, dpi) {
  const perMetre = Math.round(dpi / 0.0254);
  const chunk = new Uint8Array(21);
  const v = new DataView(chunk.buffer);
  v.setUint32(0, 9);
  chunk.set([0x70, 0x48, 0x59, 0x73], 4); // "pHYs"
  v.setUint32(8, perMetre); v.setUint32(12, perMetre); chunk[16] = 1;
  v.setUint32(17, crc32(chunk.subarray(4, 17)));
  const at = 8 + 25; // signature + IHDR
  const out = new Uint8Array(png.length + chunk.length);
  out.set(png.subarray(0, at)); out.set(chunk, at); out.set(png.subarray(at), at + chunk.length);
  return out;
}

// ---------------------------------------------------------------- figures

// the object drawing a canvas
function graphOf(canvas) {
  return HeatMap.all.find((m) => m.canvas === canvas) || Plot.all.find((p) => p.canvas === canvas) || null;
}

// A whole panel as on screen: titles, details, graphs and notes in their
// places, without the controls (and the gaps they leave closed up)
function panelFigure(card) {
  const base = card.getBoundingClientRect();
  const items = [];
  const at = (r) => ({ x: r.left - base.left, y: r.top - base.top, w: r.width, h: r.height });
  const shown = (el) => el && el.offsetParent !== null && el.getClientRects().length > 0;
  const text = (el) => (el.innerText || el.textContent || "").replace(/\s+/g, " ").trim();
  const push = (el, style) => {
    if (!shown(el) || !text(el)) return;
    items.push({ type: "text", ...at(el.getBoundingClientRect()), text: text(el), ...style });
  };
  const h2 = card.querySelector("h2");
  if (h2) {
    const node = [...h2.childNodes].find((n) => n.nodeType === 3 && n.textContent.trim());
    if (node) {
      const range = document.createRange();
      range.selectNodeContents(node);
      items.push({ type: "text", ...at(range.getBoundingClientRect()), w: base.width, text: node.textContent.trim().toUpperCase(), size: 10, bold: true, color: "ACCENT" });
    }
    h2.querySelectorAll(".h2-status, .lvl, .pill").forEach((el) => push(el, { size: 11, color: "MUTED" }));
  }
  card.querySelectorAll(".acq-name, .m-title").forEach((el) => push(el, { size: 14, bold: true, color: "INK" }));
  card.querySelectorAll(".meta > div").forEach((div) => {
    push(div.querySelector("span"), { size: 10, color: "MUTED" });
    push(div.querySelector("b"), { size: 12, bold: true, color: "INK" });
  });
  card.querySelectorAll(".specmeta").forEach((el) => push(el, { size: 12, color: "MUTED" }));
  card.querySelectorAll("h3").forEach((el) => push(el, { size: 11, bold: true, color: "MUTED" }));
  card.querySelectorAll(".note").forEach((el) => push(el, { size: 10.5, color: "MUTED" }));
  card.querySelectorAll("canvas").forEach((cv) => {
    const g = graphOf(cv);
    if (g && shown(cv) && !cv.classList.contains("off")) items.push({ type: "graph", ...at(cv.getBoundingClientRect()), graph: g });
  });
  // close the gaps: vertical stretches no item covers shrink to 12 px
  const spans = items.map((i) => [i.y, i.y + i.h]).sort((a, b) => a[0] - b[0]);
  const merged = [];
  for (const s of spans) {
    if (merged.length && s[0] <= merged[merged.length - 1][1] + 1) merged[merged.length - 1][1] = Math.max(merged[merged.length - 1][1], s[1]);
    else merged.push(s.slice());
  }
  const shifts = [];
  let cut = 0, last = merged.length ? merged[0][0] - 18 : 0;
  for (const [a, b] of merged) {
    const gap = a - last;
    if (gap > 12) cut += gap - 12;
    shifts.push([a, cut]);
    last = b;
  }
  const shiftOf = (y) => { let s = 0; for (const [a, c] of shifts) if (y >= a - 0.5) s = c; return s; };
  for (const i of items) i.y -= shiftOf(i.y);
  const height = Math.max(...items.map((i) => i.y + i.h), 40) + 18;
  return { w: base.width, h: height, items };
}

function graphFigure(canvas) {
  const w = canvas.clientWidth, h = canvas.clientHeight;
  return { w, h, items: [{ type: "graph", x: 0, y: 0, w, h, graph: graphOf(canvas), bare: true }] };
}

const COLOR_OF = { INK: () => INK, MUTED: () => MUTED, ACCENT: () => ACCENT };

function drawFigure(ctx, fig) {
  ctx.fillStyle = "#ffffff";
  ctx.fillRect(0, 0, fig.w, fig.h);
  for (const it of fig.items) {
    if (it.type === "graph") {
      ctx.save();
      ctx.translate(it.x, it.y);
      ctx.fillStyle = PANEL; ctx.fillRect(0, 0, it.w, it.h);
      it.graph.paintTo(ctx, it.w, it.h);
      if (!it.bare) { ctx.strokeStyle = LINE; ctx.lineWidth = 1; ctx.strokeRect(0.5, 0.5, it.w - 1, it.h - 1); }
      ctx.restore();
      continue;
    }
    // text, wrapped to its place's width
    const font = `${it.bold ? "bold " : ""}${it.size}px ${FIG_FONT}`;
    ctx.font = font; ctx.fillStyle = COLOR_OF[it.color](); ctx.textAlign = "left"; ctx.textBaseline = "top";
    const words = it.text.split(" ");
    const lines = [];
    let line = "";
    for (const word of words) {
      const next = line ? line + " " + word : word;
      if (line && measure(next, font).width > it.w + 2) { lines.push(line); line = word; } else line = next;
    }
    if (line) lines.push(line);
    lines.forEach((l, k) => ctx.fillText(l, it.x, it.y + k * it.size * 1.35));
  }
}

function download(blob, name) {
  const a = el("a", { href: URL.createObjectURL(blob), download: name });
  document.body.append(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(a.href), 5000);
}

async function saveFigure(fig, format, name) {
  if (format === "svg") {
    const svg = inLightColors(() => { const w = new SvgWriter(fig.w, fig.h); drawFigure(w, fig); return w.toString(); });
    download(new Blob([svg], { type: "image/svg+xml" }), name + ".svg");
  } else if (format === "pdf") {
    const writer = inLightColors(() => { const w = new PdfWriter(fig.w, fig.h); drawFigure(w, fig); return w; });
    download(await writer.toPdf(), name + ".pdf");
  } else {
    const s = PNG_DPI / 96;
    const c = document.createElement("canvas");
    c.width = Math.round(fig.w * s); c.height = Math.round(fig.h * s);
    const ctx = c.getContext("2d");
    ctx.scale(s, s);
    inLightColors(() => drawFigure(ctx, fig));
    const blob = await new Promise((r) => c.toBlob(r, "image/png"));
    download(new Blob([withDpi(new Uint8Array(await blob.arrayBuffer()), PNG_DPI)], { type: "image/png" }), name + ".png");
  }
}

// ---------------------------------------------------------------- the buttons: outside each panel, bottom right

const FIG_GRAPHS = {
  "acq-card": [["tic", "TIC"]],
  "heat-card": [["heat", "Heat map"]],
  "sel-card": [["xic", "XIC"], ["heat-im", "RT × 1/K0 map"], ["mob", "Mobilogram"]],
  "spectrum-card": [["plot", "Spectrum"]],
  "match-card": [["m-ms1", "Precursor in MS1"], ["m-mob", "Mobilogram"], ["m-xic", "XIC of its isotopes"], ["m-ms2", "MS2, annotated"]],
  "table-card": [["tbl-hist", "Distribution"]],
};

const FIG_ICON = '<svg viewBox="0 0 16 16" aria-hidden="true"><path d="M8 2v8m0 0l-3-3m3 3l3-3M3 12.5h10" fill="none" stroke="currentColor" stroke-width="1.6" stroke-linecap="round" stroke-linejoin="round"/></svg>';

function figureName(card, graph) {
  const run = (S.run ? S.run.name : "").replace(/\.d$/i, "");
  const part = {
    "acq-card": "acquisition",
    "heat-card": "heatmap_" + S.map.axes,
    "sel-card": "selection" + (S.sel ? "_mz" + S.sel.mz.toFixed(3) : ""),
    "spectrum-card": "spectrum" + (S.spectrum ? "_" + S.spectrum.index : ""),
    "match-card": "match" + (matchView && matchView.panel ? "_" + matchView.panel.match.file.replace(/\.d$/i, "") + "_" + matchView.panel.match.scan : ""),
    "table-card": "distribution_" + ($("tbl-hist-col").value || ""),
  }[card.id];
  const name = ["XNova", part, card.id === "match-card" ? "" : run, graph && graph !== "panel" ? graph : ""].filter(Boolean).join("_");
  return name.replace(/[^A-Za-z0-9._-]+/g, "_").slice(0, 120);
}

function figureMenu(button, card, graphs, format) {
  document.querySelectorAll(".popover").forEach((p) => p.remove());
  const pop = el("div", { class: "popover figmenu" });
  pop.append(el("div", { class: "figmenu-head", text: "Save as " + format.toUpperCase() + (format === "png" ? " (300 dpi)" : "") }));
  const choices = [];
  if (card.id !== "table-card") choices.push(["panel", "Whole panel"]);
  for (const [id, label] of graphs) {
    const cv = $(id);
    if (cv && cv.offsetParent !== null && !cv.classList.contains("off") && graphOf(cv)) choices.push([id, label]);
  }
  if (!choices.length) pop.append(el("p", { class: "muted", text: "Nothing to draw yet." }));
  for (const [id, label] of choices) {
    pop.append(el("button", {
      class: "figitem", text: label,
      onclick: async () => {
        pop.remove();
        try {
          const fig = id === "panel" ? panelFigure(card) : graphFigure($(id));
          await saveFigure(fig, format, figureName(card, id === "panel" ? "panel" : id));
          status(`Saved ${label.toLowerCase()} as ${format.toUpperCase()}: your browser puts it in its downloads folder.`, "ok");
        } catch (e) {
          status("The figure could not be made: " + e.message, "err");
        }
      },
    }));
  }
  document.body.append(pop);
  const r = button.getBoundingClientRect();
  pop.style.left = Math.max(8, r.left + window.scrollX - pop.offsetWidth - 8) + "px";
  pop.style.top = Math.max(8, r.bottom + window.scrollY - pop.offsetHeight) + "px";
}

function addFigureButtons() {
  for (const [cardId, graphs] of Object.entries(FIG_GRAPHS)) {
    const card = $(cardId);
    if (!card) continue;
    const rail = el("div", { class: "figrail", role: "group", "aria-label": "Save figures" });
    for (const format of ["svg", "pdf", "png"]) {
      const b = el("button", {
        class: "figbtn", type: "button", "data-pops": "1",
        title: `Save this panel, or one of its graphs, as ${format.toUpperCase()}`,
        onclick: (e) => figureMenu(e.currentTarget, card, graphs, format),
      });
      b.innerHTML = FIG_ICON;
      b.append(el("span", { text: format.toUpperCase() }));
      rail.append(b);
    }
    card.append(rail);
  }
}
