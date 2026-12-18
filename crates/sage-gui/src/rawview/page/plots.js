"use strict";
// Line and stick plots on a canvas: axes with nice ticks, a hover readout,
// drag to zoom along x, double-click to zoom out. Sticks keep only the
// tallest per pixel column (a spectrum has far more peaks than columns), so
// they stay crisp one-pixel lines.

// (colours: XNova's, from util.js)
class Plot {
  constructor(canvas, opts = {}) {
    this.canvas = canvas;
    this.opts = Object.assign({ xLabel: "", yLabel: "", zoom: true, margin: { l: 58, r: 14, t: 12, b: 32 }, yZero: true }, opts);
    this.data = null;
    this.view = null; // [x0, x1]
    this.hover = null;
    this.drag = null;
    canvas.addEventListener("mousemove", (e) => this.onMove(e));
    canvas.addEventListener("mouseleave", () => { this.hover = null; if (!this.drag) this.draw(); });
    canvas.addEventListener("mousedown", (e) => this.onDown(e));
    window.addEventListener("mouseup", (e) => this.onUp(e));
    canvas.addEventListener("dblclick", () => { if (this.data) { this.view = this.data.x.slice(); this.draw(); } });
    Plot.all.push(this);
  }

  // data: {x: [lo, hi], y: [lo, hi] (optional), series: [...], marks: [...], spans: [...], texts: [...]}
  set(data, keepView = false) {
    const old = this.view;
    this.data = data;
    this.view = keepView && old ? old : data.x.slice();
    this.draw();
  }

  clear(message) {
    this.data = null;
    this.message = message || "";
    this.draw();
  }

  size() {
    const dpr = Math.min(2, window.devicePixelRatio || 1);
    const w = this.canvas.clientWidth, h = this.canvas.clientHeight;
    if (this.canvas.width !== Math.round(w * dpr) || this.canvas.height !== Math.round(h * dpr)) {
      this.canvas.width = Math.round(w * dpr);
      this.canvas.height = Math.round(h * dpr);
    }
    const ctx = this.canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    return { ctx, w, h };
  }

  frame(w = this.canvas.clientWidth, h = this.canvas.clientHeight) {
    const { l, r, t, b } = this.opts.margin;
    return { x: l, y: t, w: Math.max(10, w - l - r), h: Math.max(10, h - t - b) };
  }

  yRange() {
    if (this.data.y) return this.data.y;
    const [x0, x1] = this.view;
    let top = 0, bottom = Infinity;
    for (const s of this.data.series) {
      for (let i = 0; i < s.x.length; i++) {
        const x = s.x[i];
        if (x < x0 || x > x1) continue;
        const y = s.y[i];
        if (y > top) top = y;
        if (y < bottom) bottom = y;
      }
    }
    if (!(top > 0)) top = 1;
    return [this.opts.yZero ? 0 : Math.min(bottom, top), top * 1.1];
  }

  draw() {
    const { ctx, w, h } = this.size();
    ctx.clearRect(0, 0, w, h);
    this.paintTo(ctx, w, h, true);
  }

  // Draw the plot as it is in view into any 2D context (the screen, or a
  // figure: SVG, PDF, PNG); `live` adds the hover readout and the drag box
  paintTo(ctx, w, h, live = false) {
    const f = this.frame(w, h);
    if (!this.data) {
      ctx.fillStyle = MUTED;
      ctx.font = AXIS_FONT;
      ctx.textAlign = "center";
      ctx.fillText(this.message || "", w / 2, h / 2);
      return;
    }
    const [x0, x1] = this.view;
    const [y0, y1] = this.yRange();
    const X = (v) => f.x + ((v - x0) / (x1 - x0)) * f.w;
    // a mirror (opts.invert): zero at the top, values downwards
    const Y = this.opts.invert ? (v) => f.y + ((v - y0) / (y1 - y0)) * f.h : (v) => f.y + f.h - ((v - y0) / (y1 - y0)) * f.h;
    const yr = [y0, y1];
    if (live) { this.X = X; this.Y = Y; this.yr = yr; }

    // spans (shaded x ranges) under everything
    for (const s of this.data.spans || []) {
      const a = Math.max(f.x, X(s.x0)), b = Math.min(f.x + f.w, X(s.x1));
      if (b > a) { ctx.fillStyle = themed(s.color) || alpha(ACCENT, 0.1); ctx.fillRect(a, f.y, b - a, f.h); }
      // edges (DIA windows: adjacent ones stay apart)
      if (s.edge && b > a) {
        ctx.strokeStyle = themed(s.edge); ctx.lineWidth = 1;
        ctx.beginPath();
        for (const x of [X(s.x0), X(s.x1)]) {
          if (x < f.x || x > f.x + f.w) continue;
          const px = Math.round(x) + 0.5;
          ctx.moveTo(px, f.y); ctx.lineTo(px, f.y + f.h);
        }
        ctx.stroke();
      }
    }
    // axes and ticks
    ctx.strokeStyle = LINE; ctx.lineWidth = 1; ctx.font = AXIS_FONT; ctx.fillStyle = MUTED;
    const xt = niceTicks(x0, x1, Math.max(2, Math.floor(f.w / 90)));
    ctx.textAlign = "center"; ctx.textBaseline = "top";
    for (const v of xt) {
      const px = Math.round(X(v)) + 0.5;
      ctx.beginPath(); ctx.moveTo(px, f.y + f.h); ctx.lineTo(px, f.y + f.h + 4); ctx.stroke();
      ctx.fillText(tickText(v, xt), px, f.y + f.h + 6);
    }
    const yt = niceTicks(y0, y1, Math.max(2, Math.floor(f.h / 40)));
    ctx.textAlign = "right"; ctx.textBaseline = "middle";
    for (const v of yt) {
      const py = Math.round(Y(v)) + 0.5;
      ctx.beginPath(); ctx.moveTo(f.x - 4, py); ctx.lineTo(f.x, py); ctx.stroke();
      ctx.fillText(Math.abs(y1) >= 1e4 ? fmtSi(v) : tickText(v, yt), f.x - 6, py);
    }
    ctx.beginPath(); ctx.moveTo(f.x + 0.5, f.y); ctx.lineTo(f.x + 0.5, f.y + f.h + 0.5); ctx.lineTo(f.x + f.w, f.y + f.h + 0.5); ctx.stroke();
    ctx.textAlign = "center"; ctx.textBaseline = "bottom"; ctx.fillStyle = MUTED;
    if (this.opts.xLabel) ctx.fillText(this.opts.xLabel, f.x + f.w / 2, h - 1);
    if (this.opts.yLabel) {
      ctx.save(); ctx.translate(11, f.y + f.h / 2); ctx.rotate(-Math.PI / 2); ctx.fillText(this.opts.yLabel, 0, 0); ctx.restore();
    }

    ctx.save();
    ctx.beginPath(); ctx.rect(f.x, f.y - 2, f.w + 1, f.h + 2); ctx.clip();
    for (const s of this.data.series) {
      if (s.kind === "sticks") this.drawSticks(ctx, s, f, X, Y, yr, live);
      else this.drawLine(ctx, s, X, Y, yr);
    }
    // vertical marks
    for (const m of this.data.marks || []) {
      if (m.x < x0 || m.x > x1) continue;
      const px = Math.round(X(m.x)) + 0.5;
      ctx.strokeStyle = themed(m.color) || ACCENT; ctx.lineWidth = m.width || 1;
      ctx.setLineDash(m.dash || [4, 3]);
      ctx.beginPath(); ctx.moveTo(px, f.y); ctx.lineTo(px, f.y + f.h); ctx.stroke();
      ctx.setLineDash([]);
    }
    ctx.restore();
    // texts (peak labels) above everything
    this.drawTexts(ctx, f, X, Y);
    // legend
    const legend = this.data.series.filter((s) => s.label);
    if (legend.length > 1 || this.data.legend) {
      ctx.font = AXIS_FONT; ctx.textAlign = "left"; ctx.textBaseline = "middle";
      let lx = f.x + 8;
      for (const s of legend) {
        ctx.fillStyle = themed(s.color) || ACCENT; ctx.fillRect(lx, f.y + 6, 10, 3);
        ctx.fillStyle = MUTED; ctx.fillText(s.label, lx + 14, f.y + 8);
        lx += 22 + ctx.measureText(s.label).width;
      }
    }
    if (!live) return;
    // selection being dragged
    if (this.drag && this.drag.x1 !== undefined) {
      const a = Math.min(this.drag.x0, this.drag.x1), b = Math.max(this.drag.x0, this.drag.x1);
      ctx.fillStyle = alpha(ACCENT, 0.12); ctx.fillRect(a, f.y, b - a, f.h);
      ctx.strokeStyle = ACCENT; ctx.strokeRect(a + 0.5, f.y + 0.5, b - a, f.h);
    }
    // hover readout
    if (this.hover) {
      ctx.font = AXIS_FONT; ctx.textAlign = "right"; ctx.textBaseline = "top";
      ctx.fillStyle = alpha(PANEL, 0.85);
      const text = this.hover.text;
      const tw = ctx.measureText(text).width;
      ctx.fillRect(f.x + f.w - tw - 10, f.y, tw + 10, 16);
      ctx.fillStyle = INK; ctx.fillText(text, f.x + f.w - 5, f.y + 2);
      if (this.hover.px !== undefined) {
        ctx.strokeStyle = alpha(INK, 0.35); ctx.setLineDash([2, 2]);
        ctx.beginPath(); ctx.moveTo(this.hover.px + 0.5, f.y); ctx.lineTo(this.hover.px + 0.5, f.y + f.h); ctx.stroke();
        ctx.setLineDash([]);
      }
    }
  }

  drawLine(ctx, s, X, Y, yr) {
    ctx.strokeStyle = themed(s.color) || ACCENT;
    ctx.lineWidth = s.width || 1.25;
    ctx.setLineDash(s.dash || []);
    ctx.beginPath();
    let started = false;
    for (let i = 0; i < s.x.length; i++) {
      const v = s.y[i];
      if (v === null || v === undefined || Number.isNaN(v)) { started = false; continue; }
      const px = X(s.x[i]), py = Y(v);
      if (!started) { ctx.moveTo(px, py); started = true; } else ctx.lineTo(px, py);
    }
    ctx.stroke();
    ctx.setLineDash([]);
    if (s.fill) {
      ctx.fillStyle = themed(s.fill);
      ctx.beginPath();
      ctx.moveTo(X(s.x[0]), Y(yr[0]));
      for (let i = 0; i < s.x.length; i++) ctx.lineTo(X(s.x[i]), Y(s.y[i] || 0));
      ctx.lineTo(X(s.x[s.x.length - 1]), Y(yr[0]));
      ctx.fill();
    }
    if (s.dots) {
      ctx.fillStyle = themed(s.color) || ACCENT;
      for (let i = 0; i < s.x.length; i++) {
        ctx.beginPath(); ctx.arc(X(s.x[i]), Y(s.y[i]), 2.5, 0, 2 * Math.PI); ctx.fill();
      }
    }
  }

  drawSticks(ctx, s, f, X, Y, yr, live = true) {
    // a figure: every stick, when there are not too many
    if (!live && s.x.length <= 20000) {
      const [x0, x1] = this.view;
      const base = Y(yr[0]);
      ctx.lineWidth = s.width || 0.8;
      for (let i = 0; i < s.x.length; i++) {
        const x = s.x[i];
        if (x < x0 || x > x1 || !(s.y[i] > 0)) continue;
        ctx.strokeStyle = themed((s.colors && s.colors[i]) || s.color) || INK;
        ctx.beginPath(); ctx.moveTo(X(x), base); ctx.lineTo(X(x), Y(s.y[i])); ctx.stroke();
      }
      return;
    }
    // the tallest stick per pixel column (and its colour)
    const cols = Math.ceil(f.w) + 1;
    const top = new Float64Array(cols).fill(-1);
    const color = new Array(cols);
    const [x0, x1] = this.view;
    for (let i = 0; i < s.x.length; i++) {
      const x = s.x[i];
      if (x < x0 || x > x1) continue;
      const c = Math.round(X(x) - f.x);
      if (c < 0 || c >= cols) continue;
      if (s.y[i] > top[c]) { top[c] = s.y[i]; color[c] = s.colors ? s.colors[i] : null; }
    }
    const base = Y(yr[0]);
    ctx.lineWidth = s.width || 1;
    let current = null;
    ctx.beginPath();
    for (let c = 0; c < cols; c++) {
      if (top[c] < 0) continue;
      const col = themed(color[c] || s.color) || INK;
      if (col !== current) { ctx.stroke(); ctx.beginPath(); ctx.strokeStyle = col; current = col; }
      const px = Math.round(f.x + c) + 0.5;
      ctx.moveTo(px, base); ctx.lineTo(px, Y(top[c]));
    }
    ctx.stroke();
  }

  drawTexts(ctx, f, X, Y) {
    const texts = this.data.texts;
    if (!texts || !texts.length) return;
    const [x0, x1] = this.view;
    ctx.font = "10.5px -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif";
    const inv = !!this.opts.invert;
    ctx.textAlign = "center"; ctx.textBaseline = inv ? "top" : "bottom";
    const placed = [];
    const sorted = texts.filter((t) => t.x >= x0 && t.x <= x1).sort((a, b) => b.y - a.y);
    for (const t of sorted.slice(0, 400)) {
      const px = X(t.x), py = inv ? Math.min(f.y + f.h - 12, Y(t.y) + 2) : Math.max(f.y + 12, Y(t.y) - 2);
      const w = ctx.measureText(t.text).width + 4;
      const box = inv ? [px - w / 2, py, px + w / 2, py + 12] : [px - w / 2, py - 12, px + w / 2, py];
      if (placed.some((b) => !(box[2] < b[0] || box[0] > b[2] || box[3] < b[1] || box[1] > b[3]))) continue;
      placed.push(box);
      ctx.fillStyle = themed(t.color) || INK;
      ctx.fillText(t.text, px, py);
      if (placed.length > 60) break;
    }
  }

  pos(e) {
    const r = this.canvas.getBoundingClientRect();
    return { x: e.clientX - r.left, y: e.clientY - r.top };
  }

  valueAt(px) {
    const f = this.frame();
    const [x0, x1] = this.view;
    return x0 + ((px - f.x) / f.w) * (x1 - x0);
  }

  onMove(e) {
    if (!this.data) return;
    const p = this.pos(e);
    const f = this.frame();
    if (this.drag) { this.drag.x1 = Math.max(f.x, Math.min(f.x + f.w, p.x)); this.draw(); return; }
    if (p.x < f.x || p.x > f.x + f.w || p.y < f.y || p.y > f.y + f.h) { this.hover = null; this.draw(); return; }
    const x = this.valueAt(p.x);
    // the nearest point of any series within 6 px
    let best = null;
    for (const s of this.data.series) {
      for (let i = 0; i < s.x.length; i++) {
        const d = Math.abs(this.X(s.x[i]) - p.x);
        if (d <= 6 && (!best || (s.kind === "sticks" ? s.y[i] > best.y && d <= 3 : d < best.d))) {
          best = { d, x: s.x[i], y: s.y[i], s, i };
        }
      }
    }
    const fx = this.opts.formatX || ((v) => fmt(v, 4));
    let text = this.opts.xLabel.split(" ")[0] + " " + fx(x);
    if (best) {
      text = fx(best.x) + "   " + fmtSi(best.y);
      if (best.s.labels && best.s.labels[best.i]) text += "   " + best.s.labels[best.i];
      else if (best.s.label) text = best.s.label + ": " + text;
    }
    this.hover = { text, px: best ? this.X(best.x) : p.x };
    this.draw();
  }

  onDown(e) {
    if (!this.data || e.button !== 0) return;
    const p = this.pos(e);
    const f = this.frame();
    if (p.x < f.x || p.x > f.x + f.w) return;
    this.drag = { x0: p.x, at: p };
    e.preventDefault();
  }

  onUp(e) {
    if (!this.drag) return;
    const d = this.drag;
    this.drag = null;
    if (d.x1 !== undefined && Math.abs(d.x1 - d.x0) > 4 && this.opts.zoom) {
      const a = this.valueAt(Math.min(d.x0, d.x1)), b = this.valueAt(Math.max(d.x0, d.x1));
      this.view = [a, b];
      this.draw();
      if (this.opts.onZoom) this.opts.onZoom(this.view);
    } else {
      this.draw();
      if (this.opts.onClick) this.opts.onClick(this.valueAt(d.x0), e);
    }
  }
}
Plot.all = [];

let resizeTimer = null;
window.addEventListener("resize", () => {
  clearTimeout(resizeTimer);
  resizeTimer = setTimeout(() => { for (const p of Plot.all) if (p.canvas.offsetParent) p.draw(); }, 120);
});
